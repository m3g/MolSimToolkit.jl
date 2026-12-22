#
# Metropolis Monte-Carlo sampling of a structure-based model.
#
# Three moves are used: the displacement of a single bead, the crankshaft
# rotation of a short internal segment around the axis that joins its ends, and
# the pivot rotation of a terminal segment. Because the energy terms that only
# involve beads that move rigidly together do not change, the energy difference
# of every move is computed from the terms that cross the boundary of the moved
# set, at a cost of O(N) per move instead of O(N²).
#

"""
    SBMSimulation(sbm::StructureBasedModel, x0::AbstractVector; title="", temperature=120.0, kargs...)

A Monte-Carlo simulation of the structure-based model `sbm`, starting from the
configuration `x0` (a vector of 3D positions, in Å). Run it with
[`simulate!`](@ref).

## Keyword arguments

- `title`: a label for what this simulation is of (default: `""`). It is
  carried into the [`SBMTrajectory`](@ref) that [`simulate!`](@ref) returns,
  and is what names the files written from it, so a campaign of several
  conditions needs no parallel array of labels to keep them apart. Give it the
  condition: `"urea4"`, `"tmao2"`.
- `temperature`: temperature, in the reduced units of the model (K with
  energies in kJ/mol). Default: `120.0`.
- `cosolvent`: an [`SBMCosolvent`](@ref) model to add the osmolyte transfer free
  energy to the Hamiltonian, or `nothing` (the default).
- `cutoff`: cutoff of the non-native repulsion, in Å (default: `Inf`, i.e. all
  pairs).
- `displacement`: maximum displacement of a single-bead move, in Å (default:
  `0.15`; the bonds of the model are stiff, so larger displacements are almost
  always rejected).
- `rotation`: maximum angle of the crankshaft and pivot rotations, in radians
  (default: `0.2`).
- `move_probabilities`: relative frequencies of the displacement, crankshaft and
  pivot moves (default: `(0.2, 0.7, 0.1)`). The crankshaft rotation preserves
  every bond length exactly and is therefore the efficient move of a model with
  stiff bonds; the single-bead displacements are the only moves that change the
  bond lengths, and are needed for ergodicity.

  !!! note "Cost of the pivot moves for large models"
      A displacement or crankshaft move costs `O(N)`, so a step of those costs
      `O(N²)`. A pivot move rotates half of the chain and costs `O(N²)`, so a
      step that contains a fixed fraction of pivot moves costs `O(N³)`: with
      the default probabilities, a step takes 1.2 ms for 125 beads but 2.0 s
      for 2000, while without pivot moves it goes from 0.65 ms to 0.11 s.
      For models of more than a few hundred beads, set the pivot probability to
      zero or to a value of the order of `1/N`.
- `max_crankshaft`: maximum number of beads moved by a crankshaft move
  (default: `4`).
- `seed`: seed of the random number generator, or `nothing` for a random seed.

## Example

```julia-repl
julia> atoms = read_pdb("native.pdb", "protein");

julia> sbm = StructureBasedModel(atoms);

julia> x = [SVector{3,Float64}(position(at)) for at in atoms if PDBTools.name(at) == "CA"];

julia> sim = SBMSimulation(sbm, x; temperature=120.0)

julia> traj = simulate!(sim; nsteps=10^4)
```

"""
mutable struct SBMSimulation{C,R<:Random.AbstractRNG} <: SBMSampler
    const title::String
    const sbm::StructureBasedModel
    const index::SBMIndex
    const x::Vector{SVector{3,Float64}}
    energy::Float64
    temperature::Float64
    β::Float64
    const cutoff::Float64
    const cosolvent::C
    displacement::Float64
    rotation::Float64
    const move_probabilities::NTuple{3,Float64}
    const max_crankshaft::Int
    const rng::R
    # statistics, per move type (displacement, crankshaft, pivot)
    const nattempts::Vector{Int}
    const naccepted::Vector{Int}
    # scratch space
    const inmoved::Vector{Bool}
    const moved::Vector{Int32}
    const xold::Vector{SVector{3,Float64}}
end

function SBMSimulation(
    sbm::StructureBasedModel, x0::AbstractVector;
    title::AbstractString="",
    temperature::Real=120.0,
    cosolvent=nothing,
    cutoff::Real=Inf,
    displacement::Real=0.15,
    rotation::Real=0.2,
    move_probabilities=(0.2, 0.7, 0.1),
    max_crankshaft::Integer=4,
    seed=nothing,
    index::SBMIndex=SBMIndex(sbm),
)
    n = natoms(sbm)
    x = _initial_configuration(sbm, x0)
    β = _inverse_temperature(temperature)
    if length(move_probabilities) != 3 || any(<(0), move_probabilities) || sum(move_probabilities) <= 0
        throw(ArgumentError("""\n
            `move_probabilities` must be three non-negative numbers, for the displacement,
            crankshaft and pivot moves, not all zero. Got $move_probabilities.

        """))
    end
    max_crankshaft >= 1 || throw(ArgumentError("max_crankshaft must be at least 1, got $max_crankshaft"))
    p = NTuple{3,Float64}(move_probabilities ./ sum(move_probabilities))
    rng = isnothing(seed) ? Random.Xoshiro() : Random.Xoshiro(seed)
    sim = SBMSimulation(
        String(title), sbm, index, x, 0.0, Float64(temperature),
        β, Float64(cutoff), _init_cosolvent(cosolvent, sbm, x),
        Float64(displacement), Float64(rotation), p, Int(max_crankshaft), rng,
        zeros(Int, 3), zeros(Int, 3),
        fill(false, n), Int32[], Vector{SVector{3,Float64}}(undef, n),
    )
    sim.energy = total_energy(sim)
    return sim
end

"""
    acceptance_ratio(sim::SBMSimulation)

Fraction of the attempted Monte-Carlo moves that were accepted, as a named tuple
with the overall ratio and the ratio of each move type.

"""
function acceptance_ratio(sim::SBMSimulation)
    ratio(i) = sim.nattempts[i] == 0 ? NaN : sim.naccepted[i] / sim.nattempts[i]
    total = sum(sim.nattempts) == 0 ? NaN : sum(sim.naccepted) / sum(sim.nattempts)
    return (total=total, displacement=ratio(1), crankshaft=ratio(2), pivot=ratio(3))
end

function Base.show(io::IO, ::MIME"text/plain", sim::SBMSimulation)
    a = acceptance_ratio(sim)
    print(io, chomp("""
    SBMSimulation$(_title_label(sim.title)) of $(natoms(sim.sbm)) beads with $(ncontacts(sim.sbm)) native contacts.
        temperature: $(sim.temperature)
        energy: $(sim.energy) kJ/mol
        cosolvent: $(_cosolvent_label(sim.cosolvent))
        attempted moves: $(sum(sim.nattempts))
        acceptance ratio: $(a.total) (displacement: $(a.displacement), crankshaft: $(a.crankshaft), pivot: $(a.pivot))
    """))
end

#
# Is `i` the first bead of the term that belongs to the moved set? Used to visit
# each term exactly once while iterating over the terms of every moved bead,
# without needing a list of the terms already visited.
#
_first_moved(inmoved, i, js...) = !any(j -> inmoved[j] & (j < i), js)

#
# Energy of the terms that cross the boundary of the set of moved beads, marked
# in `sim.inmoved`. The terms whose beads are all inside, or all outside, the
# moved set do not change when the moved set is displaced or rotated rigidly.
#
# Only the terms of the beads that moved are visited (through the per-bead lists
# of `sim.index`), so that the cost of a move that displaces a few beads does not
# depend on the total number of bonded terms of the model.
#
function boundary_energy(sim::SBMSimulation)
    (; sbm, index, x, inmoved) = sim
    e = 0.0
    for i in sim.moved
        # a bond that crosses the boundary has exactly one bead in the moved
        # set, so it is visited exactly once (the same for a native contact)
        for ib in index.bonds[i]
            b = sbm.bonds[ib]
            inmoved[b.i] == inmoved[b.j] && continue
            e += _bond_energy(b, norm(x[b.j] - x[b.i]))
        end
        for ic in index.contacts[i]
            c = sbm.contacts[ic]
            inmoved[c.i] == inmoved[c.j] && continue
            dx = x[c.j] - x[c.i]
            e += _contact_energy(c, dot(dx, dx), sbm.contact_exponent)
        end
        # angles and dihedrals may have more than one bead in the moved set
        for ia in index.angles[i]
            a = sbm.angles[ia]
            (inmoved[a.i] == inmoved[a.j] == inmoved[a.k]) && continue
            _first_moved(inmoved, i, a.i, a.j, a.k) || continue
            e += _angle_energy(a, _angle(x[a.i], x[a.j], x[a.k]))
        end
        for id in index.dihedrals[i]
            d = sbm.dihedrals[id]
            (inmoved[d.i] == inmoved[d.j] == inmoved[d.k] == inmoved[d.l]) && continue
            _first_moved(inmoved, i, d.i, d.j, d.k, d.l) || continue
            e += _dihedral_energy(d, _dihedral(x[d.i], x[d.j], x[d.k], x[d.l]))
        end
    end
    # non-native repulsion between the moved and the fixed beads
    c2 = isinf(sim.cutoff) ? Inf : sim.cutoff^2
    for i in sim.moved
        exc = index.excluded[i]
        xi = x[i]
        for j in eachindex(x)
            inmoved[j] && continue
            insorted(Int32(j), exc) && continue
            dx = xi - x[j]
            d2 = dot(dx, dx)
            d2 > c2 && continue
            e += _repulsion_energy(sbm.εnc, sbm.σnc, d2)
        end
    end
    return e
end

# Mark the beads of the moved set, for the boundary energy
function _set_moved!(sim::SBMSimulation, beads)
    empty!(sim.moved)
    for i in beads
        push!(sim.moved, Int32(i))
        sim.inmoved[i] = true
    end
    return sim
end

function _unset_moved!(sim::SBMSimulation)
    for i in sim.moved
        sim.inmoved[i] = false
    end
    empty!(sim.moved)
    return sim
end

# Rotation of `v` by `θ` around the unit vector `u` (Rodrigues' formula)
function _rotate(v::SVector{3,Float64}, u::SVector{3,Float64}, θ::Real)
    s, c = sincos(θ)
    return v * c + cross(u, v) * s + u * (dot(u, v) * (1 - c))
end

function _random_unit_vector(rng)
    while true
        v = SVector(2 * rand(rng) - 1, 2 * rand(rng) - 1, 2 * rand(rng) - 1)
        n2 = dot(v, v)
        if 1e-6 < n2 <= 1
            return v / sqrt(n2)
        end
    end
end

#
# The three moves. Each one sets the moved set, saves the old positions,
# modifies `sim.x` in place, and returns the number of the move type, under
# which the attempt is counted. The acceptance test and the rollback are done by
# `_attempt!`.
#
function _displacement_move!(sim::SBMSimulation)
    i = rand(sim.rng, 1:natoms(sim.sbm))
    _set_moved!(sim, i:i)
    sim.xold[1] = sim.x[i]
    δ = sim.displacement
    sim.x[i] += SVector(
        δ * (2 * rand(sim.rng) - 1), δ * (2 * rand(sim.rng) - 1), δ * (2 * rand(sim.rng) - 1),
    )
    return 1
end

function _crankshaft_move!(sim::SBMSimulation)
    n = natoms(sim.sbm)
    n < 3 && return 2 # there is no internal segment to rotate
    nseg = rand(sim.rng, 1:min(sim.max_crankshaft, n - 2))
    i = rand(sim.rng, 1:(n-nseg-1))
    j = i + nseg + 1 # the two pivots are i and j; the beads between them move
    _set_moved!(sim, (i+1):(j-1))
    for (k, b) in enumerate(sim.moved)
        sim.xold[k] = sim.x[b]
    end
    axis = sim.x[j] - sim.x[i]
    n2 = dot(axis, axis)
    n2 < 1e-12 && return 2 # degenerate axis: the trial move does nothing
    u = axis / sqrt(n2)
    θ = sim.rotation * (2 * rand(sim.rng) - 1)
    origin = sim.x[i]
    for (k, b) in enumerate(sim.moved)
        sim.x[b] = origin + _rotate(sim.x[b] - origin, u, θ)
    end
    return 2
end

function _pivot_move!(sim::SBMSimulation)
    n = natoms(sim.sbm)
    n < 3 && return 3
    i = rand(sim.rng, 2:(n-1))
    # rotate the shorter of the two tails, to keep the move O(N/2)
    beads = (i <= n ÷ 2) ? (1:(i-1)) : ((i+1):n)
    _set_moved!(sim, beads)
    u = _random_unit_vector(sim.rng)
    θ = sim.rotation * (2 * rand(sim.rng) - 1)
    origin = sim.x[i]
    for (k, b) in enumerate(sim.moved)
        sim.xold[k] = sim.x[b]
        sim.x[b] = origin + _rotate(sim.x[b] - origin, u, θ)
    end
    return 3
end

# Undo the last trial move
function _rollback!(sim::SBMSimulation)
    for (k, b) in enumerate(sim.moved)
        sim.x[b] = sim.xold[k]
    end
    return sim
end

# Attempts one move, of a type drawn from the move probabilities, and returns
# whether it was accepted. A step of the simulation is `natoms` of these.
function _attempt_move!(sim::SBMSimulation)
    r = rand(sim.rng)
    p = sim.move_probabilities
    if r < p[1]
        return _attempt!(sim, _displacement_move!)
    elseif r < p[1] + p[2]
        return _attempt!(sim, _crankshaft_move!)
    else
        return _attempt!(sim, _pivot_move!)
    end
end

#
# A move is executed as: choose and apply the move (which marks the moved set
# and saves the old positions), compute the boundary energy with the old and
# with the new positions, and test. The cosolvent contribution, which is not
# pairwise, is handled by its own incremental machinery.
#
function _attempt!(sim::SBMSimulation, mover::F) where {F<:Function}
    itype = mover(sim)
    # back to the positions before the move, which were kept in `sim.xold`
    for (k, b) in enumerate(sim.moved)
        sim.x[b], sim.xold[k] = sim.xold[k], sim.x[b]
    end
    e_before = boundary_energy(sim)
    # and again to the positions after it
    for (k, b) in enumerate(sim.moved)
        sim.x[b], sim.xold[k] = sim.xold[k], sim.x[b]
    end
    e_after = boundary_energy(sim)
    # the cosolvent term is not pairwise: its change is computed incrementally
    # from the new positions in `sim.x` and the old ones in `sim.xold`
    Δ = (e_after - e_before) + cosolvent_delta!(sim)
    sim.nattempts[itype] += 1
    accepted = Δ <= 0 || rand(sim.rng) < exp(-sim.β * Δ)
    if accepted
        sim.naccepted[itype] += 1
        sim.energy += Δ
        cosolvent_accept!(sim)
    else
        _rollback!(sim)
        cosolvent_reject!(sim)
    end
    _unset_moved!(sim)
    return accepted
end

# Without a cosolvent model there is nothing to add or to update
cosolvent_delta!(sim::SBMSimulation{Nothing}) = 0.0
cosolvent_accept!(sim::SBMSimulation{Nothing}) = nothing
cosolvent_reject!(sim::SBMSimulation{Nothing}) = nothing

"""
    step!(sim::SBMSimulation, nsteps::Integer=1)

Advances a Monte-Carlo simulation by `nsteps` steps. **One step is as many
attempted moves as the model has beads**, each accepted or rejected by the
Metropolis criterion, so that every bead is given one attempt per step on
average (what the Monte-Carlo literature calls a *sweep*). Returns `sim`.

"""
function step!(sim::SBMSimulation, nsteps::Integer=1)
    for _ in 1:nsteps, _ in 1:natoms(sim.sbm)
        _attempt_move!(sim)
    end
    return sim
end

# Reset of the acceptance statistics, after equilibration
function _reset_statistics!(sim::SBMSimulation)
    fill!(sim.nattempts, 0)
    fill!(sim.naccepted, 0)
    return sim
end

"""
    simulate!(sim::SBMSimulation;
        nsteps=10^4, nequil=0, save_positions=10, trajectory_file=nothing,
        adapt=nequil > 0, target_acceptance=0.4, show_progress=false,
    )

Runs `nsteps` Monte-Carlo steps of `sim`, saving a configuration every
`save_positions` steps, and returns a [`Simulation`](@ref) of kind
[`SBMSimulationType`](@ref) whose frames are those configurations.

One step is as many attempted moves as the model has beads: `nsteps=1000` for a
model of 69 beads is 69000 attempted moves. `nequil` and `save_positions` are
counted in the same steps.

The first `nequil` steps, run before those `nsteps`, are discarded as
equilibration. If `adapt` is `true`, the maximum displacement and rotation of
the moves are adjusted during the equilibration to approach
`target_acceptance`; no adaptation is done after it, so that the production run
satisfies detailed balance.

What was sampled is in the frames, and nothing else is stored: the energy, the
fraction of native contacts, the radius of gyration and the accessible areas
are recovered from them with [`total_energy`](@ref),
[`fraction_of_native_contacts`](@ref), [`radius_of_gyration`](@ref) and
`sasa_particles`.

Pass `trajectory_file` a file name to write the frames to disk as they are
sampled, in the format its extension names (`.dcd`, `.xtc`, `.pdb`, ...). The
run still returns them in memory; the file is how they outlive the session. The
condition of the run goes in a companion file, so that `Simulation(sbm, file)`
reads it back as the same kind of run. See
[`save_trajectory`](@ref MolSimToolkit.save_trajectory) to write one out
afterwards instead. An existing file of that name is overwritten.

!!! note "Use `.dcd` for a run that may be killed"
    An interrupted run (`Ctrl-C`, or an error) closes its files, and what it had
    sampled is on disk whatever the format. A process that is *killed* does not
    get to: a `.dcd` file is then still readable, except possibly for its last
    one or two frames, which may be torn -- read it with
    `Simulation(sbm, file; last=n)` -- while an `.xtc` file is not.

!!! note "`save_positions` is what a run costs in memory"
    A frame of an `N`-bead model costs `24N` bytes, so `nsteps/save_positions` frames
    of a 100-bead model at `save_positions=200` over `10⁶` steps come to 12 MB per
    run -- fine for one ladder, 1.4 GB for a campaign of five conditions on 24
    rungs. Set `save_positions` to what the analysis needs: samples closer together
    than the correlation time of the slowest observable add memory and no
    information.

"""
function simulate!(
    sim::SBMSimulation;
    nsteps::Integer=10^4,
    nequil::Integer=0,
    save_positions::Integer=10,
    trajectory_file::Union{Nothing,AbstractString}=nothing,
    adapt::Bool=nequil > 0,
    target_acceptance::Real=0.4,
    show_progress::Bool=false,
)
    _check_sampling(nsteps, save_positions)
    progress = Progress(nequil + nsteps; enabled=show_progress, desc="Running SBM MC: ")
    # equilibration, with optional adaptation of the move sizes
    nadapt = max(1, nequil ÷ 20)
    for istep in 1:nequil
        step!(sim)
        if adapt && istep % nadapt == 0
            _adapt_moves!(sim, target_acceptance)
        end
        next!(progress)
    end
    _reset_statistics!(sim)
    return _produce!(sim, nsteps, save_positions, trajectory_file, progress)
end

#
# Scale the move sizes to approach the target acceptance ratio, and reset the
# statistics for the next adaptation interval.
#
function _adapt_moves!(sim::SBMSimulation, target::Real)
    a = acceptance_ratio(sim)
    sim.displacement = _adapted_displacement(sim.displacement, a.displacement, target)
    sim.rotation = _adapted_rotation(sim.rotation, a.crankshaft, a.pivot, target)
    return _reset_statistics!(sim)
end

# The size of a move after one adaptation interval: changed by at most 25%, and
# not at all if no move of the type was attempted. Shared with the GPU sampler.
_adapted_size(size, ratio, target, lo, hi) =
    isnan(ratio) ? size : clamp(size * clamp(ratio / target, 0.8, 1.25), lo, hi)
_adapted_displacement(displacement, ratio, target) =
    _adapted_size(displacement, ratio, target, 1e-3, 5.0)
# crankshaft and pivot moves share one maximum angle, set by the crankshafts
_adapted_rotation(rotation, crankshaft, pivot, target) =
    _adapted_size(rotation, isnan(crankshaft) ? pivot : crankshaft, target, 1e-4, π)

@testitem "SBM Monte Carlo" begin
    using MolSimToolkit.StructureBasedModels: energy
    using MolSimToolkit
    using MolSimToolkit.StructureBasedModels: SBMIndex, total_energy, step!,
        acceptance_ratio, boundary_energy, natoms, boltzmann_constant, temperature!
    using PDBTools
    using LazyArtifacts
    using StaticArrays: SVector

    ats = read_pdb(PDBTools.test_file("1MJC_native.pdb"), "protein")
    sbm = StructureBasedModel(ats)
    x0 = [SVector{3,Float64}(position(at)) for at in ats if name(at) == "CA"]

    # The running energy must follow the energy computed from scratch
    sim = SBMSimulation(sbm, x0; temperature=120.0, seed=1234)
    @test sim.energy ≈ -1.0 * length(sbm.contacts) atol = 1.0
    step!(sim, 50)
    @test sim.energy ≈ total_energy(sim) rtol = 1e-8
    a = acceptance_ratio(sim)
    @test 0 < a.total < 1
    @test a.displacement > 0
    @test occursin("SBMSimulation", repr(MIME"text/plain"(), sim))

    # Every move type keeps the running energy consistent
    for p in ((1.0, 0.0, 0.0), (0.0, 1.0, 0.0), (0.0, 0.0, 1.0))
        s = SBMSimulation(sbm, x0; temperature=120.0, seed=42, move_probabilities=p)
        step!(s, 20)
        @test s.energy ≈ total_energy(s) rtol = 1e-8
    end

    # setting the temperature sets β with it
    @test temperature!(sim, 100.0).β ≈ 1 / (boltzmann_constant * 100.0)
    @test_throws ArgumentError temperature!(sim, -1.0)
    @test sim.temperature == 100.0

    # A chain too short to have an internal segment is still sampled, and with a
    # cosolvent the moves that do nothing leave its state alone
    short = StructureBasedModel(x0[1:2], ["ALA", "ALA"])
    for cosolvent in (nothing, SBMCosolvent("urea" => 2.0))
        s = SBMSimulation(short, x0[1:2]; seed=1, cosolvent)
        step!(s, 20)
        @test s.energy ≈ total_energy(s) rtol = 1e-8
    end

    # settings that cannot be sampled with are refused
    @test_throws ArgumentError SBMSimulation(sbm, x0; move_probabilities=(0.0, 0.0, 0.0))
    @test_throws ArgumentError SBMSimulation(sbm, x0; move_probabilities=(1.0, -0.5, 0.5))
    @test_throws ArgumentError SBMSimulation(sbm, x0; max_crankshaft=0)

    # Low temperature: the native state is kept; high temperature: it unfolds
    cold = SBMSimulation(sbm, x0; temperature=50.0, seed=1)
    traj_cold = simulate!(cold; nsteps=300, nequil=100, save_positions=10)
    hot = SBMSimulation(sbm, x0; temperature=400.0, seed=1)
    traj_hot = simulate!(hot; nsteps=300, nequil=100, save_positions=10)
    @test length(traj_cold) == 30
    qcold = sum(fraction_of_native_contacts(traj_cold)) / length(traj_cold)
    qhot = sum(fraction_of_native_contacts(traj_hot)) / length(traj_hot)
    @test qcold > 0.8
    @test qhot < qcold
    @test sum(radius_of_gyration(traj_hot)) / length(traj_hot) >
          sum(radius_of_gyration(traj_cold)) / length(traj_cold)
    @test occursin("SBMTrajectory with 30 frames",
        repr(MIME"text/plain"(), sbm_trajectory(traj_cold)))

    # Saving positions
    s = SBMSimulation(sbm, x0; temperature=120.0, seed=7)
    traj = simulate!(s; nsteps=20, save_positions=10)
    @test length(traj) == 2
    @test length(positions(first_frame!(traj))) == natoms(sbm)

    # Adaptation changes the move sizes but is confined to the equilibration
    s = SBMSimulation(sbm, x0; temperature=120.0, seed=3, displacement=5.0)
    simulate!(s; nsteps=10, nequil=200, save_positions=10)
    @test s.displacement < 5.0
end
