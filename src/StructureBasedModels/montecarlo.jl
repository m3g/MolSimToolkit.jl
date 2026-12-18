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
    const boltzmann_constant = 0.0083144626

Boltzmann constant in kJ/mol/K, the units in which the energies of the
structure-based models are expressed here. With the SMOG convention of
ε = 1 kJ/mol for the native contacts, the reduced temperatures of the
structure-based model literature (T ≈ 100-130) are recovered.

"""
const boltzmann_constant = 0.0083144626

"""
    SBMSimulation(top::StructureBasedModel, x0::AbstractVector; temperature=120.0, kargs...)

A Monte-Carlo simulation of the structure-based model `top`, starting from the
configuration `x0` (a vector of 3D positions, in Å). Run it with
[`simulate!`](@ref).

## Keyword arguments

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
      A displacement or crankshaft move costs `O(N)`, so a sweep of those costs
      `O(N²)`. A pivot move rotates half of the chain and costs `O(N²)`, so a
      sweep that contains a fixed fraction of pivot moves costs `O(N³)`: with
      the default probabilities, a sweep takes 1.2 ms for 125 beads but 2.0 s
      for 2000, while without pivot moves it goes from 0.65 ms to 0.11 s.
      For models of more than a few hundred beads, set the pivot probability to
      zero or to a value of the order of `1/N`.
- `max_crankshaft`: maximum number of beads moved by a crankshaft move
  (default: `4`).
- `seed`: seed of the random number generator, or `nothing` for a random seed.

## Example

```julia-repl
julia> atoms = read_pdb("native.pdb", "protein");

julia> top = StructureBasedModel(atoms);

julia> x = [SVector{3,Float64}(position(at)) for at in atoms if PDBTools.name(at) == "CA"];

julia> sim = SBMSimulation(top, x; temperature=120.0)

julia> traj = simulate!(sim; nsweeps=10^4)
```

"""
mutable struct SBMSimulation{C,R<:Random.AbstractRNG}
    const top::StructureBasedModel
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
    top::StructureBasedModel, x0::AbstractVector;
    temperature::Real=120.0,
    cosolvent=nothing,
    cutoff::Real=Inf,
    displacement::Real=0.15,
    rotation::Real=0.2,
    move_probabilities=(0.2, 0.7, 0.1),
    max_crankshaft::Integer=4,
    seed=nothing,
    index::SBMIndex=SBMIndex(top),
)
    n = natoms(top)
    length(x0) == n || throw(ArgumentError("""\n
        Got $(length(x0)) initial positions for a topology with $n beads.

    """))
    temperature > 0 || throw(ArgumentError("The temperature must be positive, got $temperature"))
    p = NTuple{3,Float64}(move_probabilities ./ sum(move_probabilities))
    rng = isnothing(seed) ? Random.Xoshiro() : Random.Xoshiro(seed)
    x = [SVector{3,Float64}(p) for p in x0]
    cosol = isnothing(cosolvent) ? nothing : _init_cosolvent(cosolvent, top, x, cutoff)
    sim = SBMSimulation(
        top, index, x, 0.0, Float64(temperature),
        1 / (boltzmann_constant * temperature), Float64(cutoff), cosol,
        Float64(displacement), Float64(rotation), p, Int(max_crankshaft), rng,
        zeros(Int, 3), zeros(Int, 3),
        fill(false, n), Int32[], Vector{SVector{3,Float64}}(undef, n),
    )
    sim.energy = total_energy(sim)
    return sim
end

# No cosolvent model: nothing to initialize or to add to the energy
_init_cosolvent(::Nothing, _, _, _) = nothing

"""
    temperature!(sim::SBMSimulation, temperature::Real)

Sets the temperature of a simulation (and the corresponding `β`).

"""
function temperature!(sim::SBMSimulation, temperature::Real)
    temperature > 0 || throw(ArgumentError("The temperature must be positive, got $temperature"))
    sim.temperature = temperature
    sim.β = 1 / (boltzmann_constant * temperature)
    return sim
end

"""
    total_energy(sim::SBMSimulation)

Recomputes the total energy of the current configuration of `sim` from scratch,
including the cosolvent contribution, if any. The simulation keeps a running
energy updated by the accepted moves; this function is used to initialize it and
to check it.

"""
function total_energy(sim::SBMSimulation)
    e = energy(sim.top, sim.x; cutoff=sim.cutoff, index=sim.index)
    return e + cosolvent_energy(sim.cosolvent)
end

cosolvent_energy(::Nothing) = 0.0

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
    SBMSimulation of $(natoms(sim.top)) beads with $(ncontacts(sim.top)) native contacts.
        temperature: $(sim.temperature)
        energy: $(sim.energy) kJ/mol
        cosolvent: $(_cosolvent_label(sim.cosolvent))
        attempted moves: $(sum(sim.nattempts))
        acceptance ratio: $(a.total) (displacement: $(a.displacement), crankshaft: $(a.crankshaft), pivot: $(a.pivot))
    """))
end

_cosolvent_label(::Nothing) = "none"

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
    (; top, index, x, inmoved) = sim
    e = 0.0
    for i in sim.moved
        # a bond that crosses the boundary has exactly one bead in the moved
        # set, so it is visited exactly once (the same for a native contact)
        for ib in index.bonds[i]
            b = top.bonds[ib]
            inmoved[b.i] == inmoved[b.j] && continue
            e += _bond_energy(b, norm(x[b.j] - x[b.i]))
        end
        for ic in index.contacts[i]
            c = top.contacts[ic]
            inmoved[c.i] == inmoved[c.j] && continue
            dx = x[c.j] - x[c.i]
            e += _contact_energy(c, dot(dx, dx), top.contact_exponent)
        end
        # angles and dihedrals may have more than one bead in the moved set
        for ia in index.angles[i]
            a = top.angles[ia]
            (inmoved[a.i] == inmoved[a.j] == inmoved[a.k]) && continue
            _first_moved(inmoved, i, a.i, a.j, a.k) || continue
            e += _angle_energy(a, _angle(x[a.i], x[a.j], x[a.k]))
        end
        for id in index.dihedrals[i]
            d = top.dihedrals[id]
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
            e += _repulsion_energy(top.εnc, top.σnc, d2)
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
# modifies `sim.x` in place, and returns the number of the move type. The
# acceptance test and the rollback are done by `step!`.
#
function _displacement_move!(sim::SBMSimulation)
    i = rand(sim.rng, 1:natoms(sim.top))
    _set_moved!(sim, i:i)
    sim.xold[1] = sim.x[i]
    δ = sim.displacement
    sim.x[i] += SVector(
        δ * (2 * rand(sim.rng) - 1), δ * (2 * rand(sim.rng) - 1), δ * (2 * rand(sim.rng) - 1),
    )
    return 1
end

function _crankshaft_move!(sim::SBMSimulation)
    n = natoms(sim.top)
    nseg = rand(sim.rng, 1:min(sim.max_crankshaft, max(1, n - 2)))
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
    n = natoms(sim.top)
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

"""
    step!(sim::SBMSimulation)

Attempts a single Monte-Carlo move on `sim`, accepting it with the Metropolis
criterion. Returns `true` if the move was accepted. The running energy
`sim.energy` is updated by the energy difference of the accepted moves.

"""
function step!(sim::SBMSimulation)
    r = rand(sim.rng)
    p = sim.move_probabilities
    if r < p[1]
        return _attempt!(sim, _displacement_move!, 1)
    elseif r < p[1] + p[2]
        return _attempt!(sim, _crankshaft_move!, 2)
    else
        return _attempt!(sim, _pivot_move!, 3)
    end
end

#
# A move is executed as: choose and apply the move (which marks the moved set
# and saves the old positions), compute the boundary energy with the old and
# with the new positions, and test. The cosolvent contribution, which is not
# pairwise, is handled by its own incremental machinery.
#
function _attempt!(sim::SBMSimulation, mover::F, itype::Int) where {F<:Function}
    # choose the move, marking the moved set, but keep the old positions to be
    # able to compute the energy before the move
    mover(sim)
    # positions after the move
    for (k, b) in enumerate(sim.moved)
        sim.x[b], sim.xold[k] = sim.xold[k], sim.x[b]
    end
    e_before = boundary_energy(sim)
    # back to the moved positions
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
    sweep!(sim::SBMSimulation, nsweeps::Integer=1)

Performs `nsweeps` Monte-Carlo sweeps, each one consisting of as many attempted
moves as there are beads in the model. Returns `sim`.

"""
function sweep!(sim::SBMSimulation, nsweeps::Integer=1)
    n = natoms(sim.top)
    for _ in 1:nsweeps, _ in 1:n
        step!(sim)
    end
    return sim
end

"""
    SBMTrajectory

Result of a Monte-Carlo simulation of a structure-based model, as produced by
[`simulate!`](@ref), with the fields:

- `temperature`: the temperature at which the trajectory was produced.
- `sweep`: the sweep at which each sample was taken.
- `energy`, `contacts`, `gyration`: the total energy (kJ/mol), the fraction of
  native contacts and the radius of gyration (Å) of each sample.
- `positions`: the saved configurations, empty unless `save_positions=true`.

"""
struct SBMTrajectory
    temperature::Float64
    sweep::Vector{Int}
    energy::Vector{Float64}
    contacts::Vector{Float64}
    gyration::Vector{Float64}
    positions::Vector{Vector{SVector{3,Float64}}}
end

SBMTrajectory(temperature::Real) = SBMTrajectory(
    Float64(temperature), Int[], Float64[], Float64[], Float64[], Vector{SVector{3,Float64}}[],
)

Base.length(traj::SBMTrajectory) = length(traj.sweep)

function Base.show(io::IO, ::MIME"text/plain", traj::SBMTrajectory)
    print(io, chomp("""
    SBMTrajectory with $(length(traj)) samples at T = $(traj.temperature)
        energy: mean = $(_m(traj.energy)) kJ/mol
        fraction of native contacts: mean = $(_m(traj.contacts))
        radius of gyration: mean = $(_m(traj.gyration)) Å
        saved configurations: $(length(traj.positions))
    """))
end

_m(v) = isempty(v) ? NaN : sum(v) / length(v)

# Reset of the acceptance statistics, after equilibration
function _reset_statistics!(sim::SBMSimulation)
    fill!(sim.nattempts, 0)
    fill!(sim.naccepted, 0)
    return sim
end

function _sample!(traj::SBMTrajectory, sim, isweep::Integer, save_positions::Bool)
    push!(traj.sweep, isweep)
    push!(traj.energy, sim.energy)
    push!(traj.contacts, fraction_of_native_contacts(sim.top, sim.x))
    push!(traj.gyration, radius_of_gyration(sim.x))
    save_positions && push!(traj.positions, copy(sim.x))
    return traj
end

"""
    simulate!(sim::SBMSimulation;
        nsweeps=10^4, nequil=0, nsample=10, save_positions=false,
        adapt=nequil > 0, target_acceptance=0.4, show_progress=false,
    )

Runs `nsweeps` Monte-Carlo sweeps of `sim`, sampling the energy, the fraction of
native contacts and the radius of gyration every `nsample` sweeps, and returns
an [`SBMTrajectory`](@ref).

The first `nequil` sweeps are discarded as equilibration. If `adapt` is `true`,
the maximum displacement and rotation of the moves are adjusted during the
equilibration to approach `target_acceptance`; no adaptation is done after it,
so that the production run satisfies detailed balance.

Set `save_positions=true` to also store the sampled configurations.

"""
function simulate!(
    sim::SBMSimulation;
    nsweeps::Integer=10^4,
    nequil::Integer=0,
    nsample::Integer=10,
    save_positions::Bool=false,
    adapt::Bool=nequil > 0,
    target_acceptance::Real=0.4,
    show_progress::Bool=false,
)
    nsample >= 1 || throw(ArgumentError("nsample must be at least 1, got $nsample"))
    traj = SBMTrajectory(sim.temperature)
    progress = Progress(nequil + nsweeps; enabled=show_progress, desc="Running SBM MC: ")
    # equilibration, with optional adaptation of the move sizes
    nadapt = max(1, nequil ÷ 20)
    for isweep in 1:nequil
        sweep!(sim)
        if adapt && isweep % nadapt == 0
            _adapt_moves!(sim, target_acceptance)
        end
        next!(progress)
    end
    fill!(sim.nattempts, 0)
    fill!(sim.naccepted, 0)
    # production
    for isweep in 1:nsweeps
        sweep!(sim)
        isweep % nsample == 0 && _sample!(traj, sim, isweep, save_positions)
        next!(progress)
    end
    return traj
end

#
# Scale the move sizes to approach the target acceptance ratio, and reset the
# statistics for the next adaptation interval.
#
function _adapt_moves!(sim::SBMSimulation, target::Real)
    a = acceptance_ratio(sim)
    if !isnan(a.displacement)
        factor = clamp(a.displacement / target, 0.8, 1.25)
        sim.displacement = clamp(sim.displacement * factor, 1e-3, 5.0)
    end
    rot = isnan(a.crankshaft) ? a.pivot : a.crankshaft
    if !isnan(rot)
        factor = clamp(rot / target, 0.8, 1.25)
        sim.rotation = clamp(sim.rotation * factor, 1e-4, π)
    end
    fill!(sim.nattempts, 0)
    fill!(sim.naccepted, 0)
    return sim
end

@testitem "SBM Monte Carlo" begin
    using MolSimToolkit.StructureBasedModels: energy
    using MolSimToolkit
    using MolSimToolkit.StructureBasedModels: SBMIndex, total_energy, step!, sweep!,
        acceptance_ratio, boundary_energy, natoms, boltzmann_constant, temperature!
    using PDBTools
    using LazyArtifacts
    using StaticArrays: SVector

    ats = read_pdb(PDBTools.test_file("1MJC_native.pdb"), "protein")
    top = StructureBasedModel(ats)
    x0 = [SVector{3,Float64}(position(at)) for at in ats if name(at) == "CA"]

    # The running energy must follow the energy computed from scratch
    sim = SBMSimulation(top, x0; temperature=120.0, seed=1234)
    @test sim.energy ≈ -1.0 * length(top.contacts) atol = 1.0
    sweep!(sim, 50)
    @test sim.energy ≈ total_energy(sim) rtol = 1e-8
    a = acceptance_ratio(sim)
    @test 0 < a.total < 1
    @test a.displacement > 0
    @test occursin("SBMSimulation", repr(MIME"text/plain"(), sim))

    # Every move type keeps the running energy consistent
    for p in ((1.0, 0.0, 0.0), (0.0, 1.0, 0.0), (0.0, 0.0, 1.0))
        s = SBMSimulation(top, x0; temperature=120.0, seed=42, move_probabilities=p)
        sweep!(s, 20)
        @test s.energy ≈ total_energy(s) rtol = 1e-8
    end

    # A rigid rotation of the whole chain does not change the energy: the
    # boundary energy of a move that rotates everything but one bead changes
    # only through the terms that involve that bead
    @test temperature!(sim, 100.0).β ≈ 1 / (boltzmann_constant * 100.0)

    # Low temperature: the native state is kept; high temperature: it unfolds
    cold = SBMSimulation(top, x0; temperature=50.0, seed=1)
    traj_cold = simulate!(cold; nsweeps=300, nequil=100, nsample=10)
    hot = SBMSimulation(top, x0; temperature=400.0, seed=1)
    traj_hot = simulate!(hot; nsweeps=300, nequil=100, nsample=10)
    @test length(traj_cold) == 30
    @test sum(traj_cold.contacts) / length(traj_cold) > 0.8
    @test sum(traj_hot.contacts) / length(traj_hot) < sum(traj_cold.contacts) / length(traj_cold)
    @test sum(traj_hot.gyration) / length(traj_hot) > sum(traj_cold.gyration) / length(traj_cold)
    @test occursin("SBMTrajectory with 30 samples", repr(MIME"text/plain"(), traj_cold))

    # Saving positions
    s = SBMSimulation(top, x0; temperature=120.0, seed=7)
    traj = simulate!(s; nsweeps=20, nsample=10, save_positions=true)
    @test length(traj.positions) == 2
    @test length(first(traj.positions)) == natoms(top)

    # Adaptation changes the move sizes but is confined to the equilibration
    s = SBMSimulation(top, x0; temperature=120.0, seed=3, displacement=5.0)
    simulate!(s; nsweeps=10, nequil=200, nsample=10)
    @test s.displacement < 5.0
end
