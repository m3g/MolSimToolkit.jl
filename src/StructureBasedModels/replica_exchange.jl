#
# Replica-exchange Monte-Carlo of structure-based models: a set of simulations
# of the same model at different temperatures, which periodically attempt to
# exchange their configurations, so that the replicas at low temperature are fed
# with conformations equilibrated at high temperature.
#

#
# Internal. Geometric ladder of `nreplicas` temperatures between `tmin` and
# `tmax`, the usual choice for replica exchange, for which the acceptance of
# the exchanges is approximately uniform along the ladder. Reached through
# `SBMReplicaExchange(model, x0, tmin, tmax, nreplicas)`, which is where a user
# meets it; a custom ladder goes in as a vector instead.
#
function temperature_ladder(tmin::Real, tmax::Real, nreplicas::Integer)
    nreplicas >= 2 || throw(ArgumentError("At least two replicas are needed, got $nreplicas"))
    0 < tmin < tmax || throw(ArgumentError("Expected 0 < tmin < tmax, got tmin=$tmin and tmax=$tmax"))
    r = (tmax / tmin)^(1 / (nreplicas - 1))
    return [tmin * r^(i - 1) for i in 1:nreplicas]
end

"""
    SBMReplicaExchange(top::StructureBasedModel, x0::AbstractVector, temperatures; kargs...)

A replica-exchange Monte-Carlo simulation of the structure-based model `top`,
with one replica at each of the `temperatures`, all starting from the
configuration `x0`. Run it with [`simulate!`](@ref).

## Keyword arguments

- `title`: a label for the condition this ladder runs (default: `""`). It is
  given to every replica and carried into each [`SBMTrajectory`](@ref) the run
  returns, and is what names the files written from them. In a campaign of
  several ladders it is what tells them apart afterwards, so set it: `"urea4"`,
  `"tmao2"`.
- `nexchange`: number of sweeps between exchange attempts (default: `10`).
- `parallel`: run the replicas in parallel (default: `true`; requires starting
  Julia with multiple threads to have any effect).
- `seed`: seed of the random number generators; each replica is given a
  different one, derived from it.
- every keyword argument of [`SBMSimulation`](@ref) (`cosolvent`, `cutoff`,
  `displacement`, `rotation`, `move_probabilities`, `max_crankshaft`), applied
  to all replicas.

## Example

```julia-repl
julia> atoms = read_pdb("native.pdb", "protein");

julia> top = StructureBasedModel(atoms);

julia> x = [SVector{3,Float64}(position(at)) for at in atoms if PDBTools.name(at) == "CA"];

julia> remd = SBMReplicaExchange(top, x, 100, 250, 8)

julia> trajectories = simulate!(remd; nsweeps=10^4, nequil=10^3)
```

"""
struct SBMReplicaExchange{S,R<:Random.AbstractRNG}
    title::String
    replicas::Vector{S}
    temperatures::Vector{Float64}
    nexchange::Int
    parallel::Bool
    rng::R
    # exchange statistics of each pair of neighboring replicas
    nattempts::Vector{Int}
    naccepted::Vector{Int}
    # `walker[i]` is which walker currently sits at rung `i`. An exchange moves
    # configurations between rungs, which keep their temperature, so without
    # this the identity of a walker is lost at the first swap and the
    # replica-continuous paths can never be recovered. `exchange_history` keeps
    # a copy after every call to `attempt_exchanges!`; it is the exchange matrix
    # of a Gromacs REMD log, one row per attempt.
    walker::Vector{Int}
    exchange_history::Vector{Vector{Int}}
end

function SBMReplicaExchange(
    top::StructureBasedModel, x0::AbstractVector, temperatures::AbstractVector{<:Real};
    title::AbstractString="",
    nexchange::Integer=10,
    parallel::Bool=true,
    seed=nothing,
    index::SBMIndex=SBMIndex(top),
    sampler=SBMSimulation,
    kargs...
)
    nreplicas = length(temperatures)
    nreplicas >= 2 || throw(ArgumentError("At least two replicas are needed, got $nreplicas"))
    issorted(temperatures) || throw(ArgumentError("The temperatures must be sorted in increasing order."))
    allunique(temperatures) || throw(ArgumentError("The temperatures must all be different."))
    base = isnothing(seed) ? rand(Random.RandomDevice(), UInt32) : UInt32(seed)
    replicas = [
        sampler(top, x0; title, temperature=T, seed=base + UInt32(i), index, kargs...)
        for (i, T) in enumerate(temperatures)
    ]
    return SBMReplicaExchange(
        String(title), replicas, collect(Float64, temperatures), Int(nexchange), parallel,
        Random.Xoshiro(base), zeros(Int, nreplicas - 1), zeros(Int, nreplicas - 1),
        collect(Int, 1:nreplicas), Vector{Vector{Int}}(),
    )
end

"""
    SBMReplicaExchange(top::StructureBasedModel, x0, tmin::Real, tmax::Real, nreplicas::Integer; kargs...)

Builds the ladder from its ends: `nreplicas` temperatures spaced geometrically
between `tmin` and `tmax`, which is the usual choice for replica exchange
because it makes the acceptance of the exchanges roughly uniform along the
ladder.

This is the form to use unless there is a reason not to. Pass a vector of
temperatures instead to set the ladder yourself -- a ladder refined around a
transition, for instance, or one produced by an adaptive scheme.

## Example

```julia-repl
julia> remd = SBMReplicaExchange(model, x, 100, 250, 8);

julia> remd.temperatures
8-element Vector{Float64}:
 100.0
 ⋮
 250.0
```

"""
function SBMReplicaExchange(
    top::StructureBasedModel, x0::AbstractVector,
    tmin::Real, tmax::Real, nreplicas::Integer; kargs...
)
    return SBMReplicaExchange(top, x0, temperature_ladder(tmin, tmax, nreplicas); kargs...)
end

nreplicas(remd::SBMReplicaExchange) = length(remd.replicas)

"""
    exchange_ratio(remd::SBMReplicaExchange)

Fraction of the attempted exchanges that were accepted between each pair of
neighboring replicas.

"""
function exchange_ratio(remd::SBMReplicaExchange)
    return [
        remd.nattempts[i] == 0 ? NaN : remd.naccepted[i] / remd.nattempts[i]
        for i in eachindex(remd.nattempts)
    ]
end

function Base.show(io::IO, ::MIME"text/plain", remd::SBMReplicaExchange)
    r = exchange_ratio(remd)
    print(io, chomp("""
    SBMReplicaExchange$(isempty(remd.title) ? "" : " \"" * remd.title * "\"") with $(nreplicas(remd)) replicas of $(natoms(first(remd.replicas).top)) beads.
        temperatures: $(round.(remd.temperatures; digits=2))
        sweeps between exchange attempts: $(remd.nexchange)
        exchange attempts: $(sum(remd.nattempts))
        exchange ratios: $(round.(r; digits=3))
    """))
end

#
# Exchange the configurations (and the running energies) of two replicas. The
# temperatures stay with the replicas, so that each one samples a fixed
# temperature.
#
function _exchange!(a, b)
    for i in eachindex(a.x)
        a.x[i], b.x[i] = b.x[i], a.x[i]
    end
    a.energy, b.energy = b.energy, a.energy
    _exchange_cosolvent!(a, b)
    # the Monte-Carlo sampler keeps no state that depends on the configuration
    # beyond the energy; the dynamics has to recompute its forces
    _after_exchange!(a)
    _after_exchange!(b)
    return nothing
end

_after_exchange!(::SBMSimulation) = nothing

_exchange_cosolvent!(::SBMSimulation{Nothing}, ::SBMSimulation{Nothing}) = nothing

"""
    attempt_exchanges!(remd::SBMReplicaExchange, parity::Integer)

Attempts the exchange of the configurations of the pairs of neighboring replicas
`(i, i+1)` with `i % 2 == parity`, with the replica-exchange criterion

`Δ = (βᵢ - βⱼ)*(Eᵢ - Eⱼ)`, accepted with probability `min(1, exp(Δ))`.

Alternating the parity between calls is what makes every replica able to walk
along the whole temperature ladder.

"""
function attempt_exchanges!(remd::SBMReplicaExchange, parity::Integer)
    for i in 1:nreplicas(remd)-1
        i % 2 == parity % 2 || continue
        a = remd.replicas[i]
        b = remd.replicas[i+1]
        Δ = (a.β - b.β) * (a.energy - b.energy)
        remd.nattempts[i] += 1
        if Δ >= 0 || rand(remd.rng) < exp(Δ)
            remd.naccepted[i] += 1
            _exchange!(a, b)
            remd.walker[i], remd.walker[i+1] = remd.walker[i+1], remd.walker[i]
        end
    end
    push!(remd.exchange_history, copy(remd.walker))
    return remd
end

"""
    exchange_matrix(remd::SBMReplicaExchange)

Which walker sat at each rung after every exchange attempt: one row per
attempt, one column per rung, in the convention of the `exchange_matrix` of
[`remd_data`](@ref MolSimToolkit.remd_data) for Gromacs.

Returns an empty `0 x nreplicas` matrix before the first attempt.
"""
function exchange_matrix(remd::SBMReplicaExchange)
    h = remd.exchange_history
    m = Matrix{Int}(undef, length(h), nreplicas(remd))
    for (i, row) in enumerate(h)
        m[i, :] .= row
    end
    return m
end

"""
    replica_path(remd::SBMReplicaExchange, walker::Integer; stride::Integer=1)

The rung occupied by `walker` after each exchange attempt: its path up and down
the temperature ladder. The counterpart of [`remd_replica_path`](@ref MolSimToolkit.remd_replica_path) for
Gromacs, except that rungs are counted from 1.

A walker that does not traverse the whole ladder is a ladder that is not
mixing, whatever its acceptance ratios say.
"""
function replica_path(remd::SBMReplicaExchange, walker::Integer; stride::Integer=1)
    1 <= walker <= nreplicas(remd) ||
        throw(ArgumentError("walker $walker out of range 1:$(nreplicas(remd))"))
    h = remd.exchange_history
    return [findfirst(==(Int(walker)), h[i])::Int for i in 1:stride:length(h)]
end

"""
    occupancy_matrix(remd::SBMReplicaExchange)

The fraction of the exchange attempts that each walker spent at each rung:
`occupancy_matrix(remd)[w, i]` for walker `w` at rung `i`. Rows and columns both sum
to one. The counterpart of the `probability_matrix` of [`remd_data`](@ref MolSimToolkit.remd_data).

A well mixed ladder tends to `1/nreplicas` everywhere; a walker trapped at one
end shows up as a row concentrated on a few rungs.
"""
function occupancy_matrix(remd::SBMReplicaExchange)
    n = nreplicas(remd); h = remd.exchange_history
    p = zeros(Float64, n, n)
    for row in h, (i, w) in enumerate(row)
        p[w, i] += 1
    end
    isempty(h) || (p ./= length(h))
    return p
end

# Run `nsweeps` sweeps of every replica, in parallel if requested
function _sweep_replicas!(remd::SBMReplicaExchange, nsweeps::Integer)
    if remd.parallel && Threads.nthreads() > 1
        Threads.@threads for ireplica in eachindex(remd.replicas)
            propagate!(remd.replicas[ireplica], nsweeps)
        end
    else
        for replica in remd.replicas
            propagate!(replica, nsweeps)
        end
    end
    return remd
end

"""
    simulate!(remd::SBMReplicaExchange;
        nsweeps=10^4, nequil=0, save_positions=10, trajectory_file=nothing,
        adapt=nequil > 0, target_acceptance=0.4, show_progress=false,
        checkpoint=nothing, checkpoint_every=0, restart=false,
    )

Runs a replica-exchange Monte-Carlo simulation of `nsweeps` sweeps per replica,
attempting exchanges between neighboring replicas every `remd.nexchange` sweeps,
and returns a vector of [`Simulation`](@ref) of kind
[`SBMReplicaExchangeType`](@ref), one per temperature, in the order of
`remd.temperatures`. Each is a sample of the canonical ensemble at the
temperature of its rung.

The arguments have the same meaning as in the single-temperature
[`simulate!`](@ref) method. The exchange statistics accumulated during the
equilibration are reset at the end of it.

`trajectory_file` is one name for the whole ladder, and the rung index is added
to it: `"run.dcd"` writes `run_1.dcd` to `run_4.dcd` for four rungs, zero-padded
to the width of the count. Each file carries its own rung's temperature in its
companion file, so a rung read back knows which one it is.

## Checkpointing

Pass `checkpoint` a file name and `checkpoint_every` a number of sweeps to save
the state of the run as it goes, with [`write_checkpoint`](@ref). A checkpoint
is also written when the production ends. The equilibration is not checkpointed.

With `restart=true`, and if that file exists, the state is read back with
[`read_checkpoint!`](@ref), the equilibration is skipped, and the run continues
from the sweep at which the checkpoint was taken until `nsweeps` is reached.
The returned simulations then hold only the frames sampled after the restart:
the ones from before it are in whatever the first run did with them, and a
checkpoint that has already reached `nsweeps` is an error rather than a run of
no frames. A run long enough to be worth restarting is usually better written
to disk as it goes, with a loop over [`attempt_exchanges!`](@ref), than
accumulated in memory here.

If `restart=true` and the file does not exist, the run starts from the
beginning, equilibration included, which is what makes a single script usable
both for the first launch and for every continuation of it.

"""
function simulate!(
    remd::SBMReplicaExchange;
    nsweeps::Integer=10^4,
    nequil::Integer=0,
    save_positions::Integer=10,
    trajectory_file::Union{Nothing,AbstractString}=nothing,
    adapt::Bool=nequil > 0,
    target_acceptance::Real=0.4,
    show_progress::Bool=false,
    checkpoint::Union{Nothing,AbstractString}=nothing,
    checkpoint_every::Integer=0,
    restart::Bool=false,
)
    _check_sampling(nsweeps, save_positions)
    checkpoint_every >= 0 || throw(ArgumentError("checkpoint_every must not be negative, got $checkpoint_every"))
    if restart && isnothing(checkpoint)
        throw(ArgumentError("restart=true needs a checkpoint file name in `checkpoint`."))
    end
    nex = max(1, remd.nexchange)
    samples = [SBMSamples() for _ in remd.replicas]
    files = _rung_files(trajectory_file, length(remd.replicas))
    parity = 0
    isweep = 0
    resuming = restart && isfile(checkpoint)
    if resuming
        info = read_checkpoint!(remd, checkpoint)
        isweep = info.sweep
        parity = info.parity
        isweep < nsweeps || throw(ArgumentError("""\n
            The checkpoint in $checkpoint is already at sweep $isweep, so a run of
            $nsweeps sweeps has nothing left to sample. Raise `nsweeps` to continue it.

        """))
    end
    progress = Progress((resuming ? 0 : nequil) + nsweeps - isweep;
        enabled=show_progress, desc="Running SBM REMD: ")
    nadapt = max(1, nequil ÷ 20)
    # equilibration: skipped on a restart, since the state read back is already
    # equilibrated and carries the adapted move sizes
    if !resuming
        iequil = 0
        while iequil < nequil
            n = min(nex, nequil - iequil)
            _sweep_replicas!(remd, n)
            iequil += n
            attempt_exchanges!(remd, parity)
            parity += 1
            if adapt && iequil % nadapt < n
                for replica in remd.replicas
                    _adapt_moves!(replica, target_acceptance)
                end
            end
            next!(progress, step=n)
        end
        fill!(remd.nattempts, 0)
        fill!(remd.naccepted, 0)
        for replica in remd.replicas
            _reset_statistics!(replica)
        end
    end
    # production
    last_checkpoint = isweep
    writers = [_open_writer(f, remd.replicas[k].top) for (k, f) in enumerate(files)]
    try
        while isweep < nsweeps
            n = min(nex, nsweeps - isweep)
            _sweep_replicas!(remd, n)
            before = isweep
            isweep += n
            attempt_exchanges!(remd, parity)
            parity += 1
            # sample at every multiple of save_positions contained in the interval just run
            for s in (before+1):isweep
                s % save_positions == 0 || continue
                for (ireplica, replica) in enumerate(remd.replicas)
                    _sample!(samples[ireplica], replica, s)
                    _write_sample!(writers[ireplica], replica.x)
                end
            end
            if !isnothing(checkpoint) && checkpoint_every > 0 && isweep - last_checkpoint >= checkpoint_every
                write_checkpoint(checkpoint, remd; sweep=isweep, parity)
                last_checkpoint = isweep
            end
            next!(progress, step=n)
        end
        if !isnothing(checkpoint) && isweep > last_checkpoint
            write_checkpoint(checkpoint, remd; sweep=isweep, parity)
        end
    finally
        foreach(_close_writer, writers)
    end
    simulations = [
        MolSimToolkit.Simulation{SBMReplicaExchangeType}(SBMTrajectory(replica, s))
        for (replica, s) in zip(remd.replicas, samples)
    ]
    for (simulation, file) in zip(simulations, files)
        isnothing(file) || MolSimToolkit._save_trajectory_metadata(simulation, file)
    end
    return simulations
end

@testitem "SBM replica exchange" begin
    using MolSimToolkit.StructureBasedModels: energy
    using MolSimToolkit
    using MolSimToolkit.StructureBasedModels: total_energy, attempt_exchanges!,
        nreplicas, exchange_ratio, temperature_ladder
    using PDBTools
    using LazyArtifacts
    using StaticArrays: SVector

    # Temperature ladder
    t = temperature_ladder(100, 200, 5)
    @test length(t) == 5
    @test first(t) ≈ 100.0
    @test last(t) ≈ 200.0
    @test all(t[i+1] / t[i] ≈ t[2] / t[1] for i in 1:4) # geometric
    @test_throws ArgumentError temperature_ladder(100, 200, 1)
    @test_throws ArgumentError temperature_ladder(200, 100, 5)

    ats = read_pdb(PDBTools.test_file("1MJC_native.pdb"), "protein")
    top = StructureBasedModel(ats)
    x0 = [SVector{3,Float64}(position(at)) for at in ats if name(at) == "CA"]

    # a narrow ladder, so that the energy distributions overlap and the
    # exchanges are accepted often enough for a short test
    temperatures = temperature_ladder(140, 170, 4)
    remd = SBMReplicaExchange(top, x0, temperatures; nexchange=5, parallel=false, seed=11)
    @test nreplicas(remd) == 4
    @test all(r.temperature == T for (r, T) in zip(remd.replicas, temperatures))
    @test occursin("SBMReplicaExchange with 4 replicas", repr(MIME"text/plain"(), remd))
    @test_throws ArgumentError SBMReplicaExchange(top, x0, [200.0, 100.0])
    @test_throws ArgumentError SBMReplicaExchange(top, x0, [100.0])
    @test_throws ArgumentError SBMReplicaExchange(top, x0, [100.0, 100.0])

    trajectories = simulate!(remd; nsweeps=1000, nequil=200, save_positions=50)
    @test length(trajectories) == 4
    @test all(length(t) == 20 for t in trajectories)
    @test all(t isa Simulation{SBMReplicaExchangeType} for t in trajectories)
    @test [temperature(t) for t in trajectories] == temperatures
    # the running energies survived the exchanges
    @test all(r.energy ≈ total_energy(r) for r in remd.replicas)
    # exchanges were attempted and some were accepted
    @test sum(remd.nattempts) > 0
    @test sum(remd.naccepted) > 0
    @test all(0 <= r <= 1 for r in exchange_ratio(remd) if !isnan(r))
    # the ladder is ordered: colder replicas are more native and more compact
    m(v) = sum(v) / length(v)
    @test m(total_energy(first(trajectories))) < m(total_energy(last(trajectories)))
    @test m(fraction_of_native_contacts(first(trajectories))) >
          m(fraction_of_native_contacts(last(trajectories)))
    @test m(radius_of_gyration(first(trajectories))) <
          m(radius_of_gyration(last(trajectories)))

    # an exchange of two replicas swaps their configurations and energies
    a, b = remd.replicas[1], remd.replicas[2]
    xa, xb = copy(a.x), copy(b.x)
    ea, eb = a.energy, b.energy
    before = sum(remd.naccepted)
    wbefore = copy(remd.walker)
    attempt_exchanges!(remd, 1)
    if sum(remd.naccepted) > before
        @test a.x == xb && b.x == xa
        @test a.energy == eb && b.energy == ea
    else
        @test a.x == xa && b.x == xb
    end

    # --- walkers and the paths they take
    n = length(temperatures)
    # a walker is at exactly one rung, and every rung has exactly one walker
    @test sort(remd.walker) == 1:n
    # the configurations and the walkers move together: a swap of rungs 1 and 2
    # either moved both or neither
    @test (remd.walker[1:2] == wbefore[1:2]) == (a.x == xa)

    xm = exchange_matrix(remd)
    @test size(xm) == (length(remd.exchange_history), n)
    @test all(sort(xm[i, :]) == 1:n for i in axes(xm, 1))
    @test xm[end, :] == remd.walker

    # a path is one rung per attempt, and it moves by at most one rung at a
    # time, since only neighbours exchange
    for w in 1:n
        p = replica_path(remd, w)
        @test length(p) == size(xm, 1)
        @test all(1 .<= p .<= n)
        @test all(abs(p[i+1] - p[i]) <= 1 for i in 1:length(p)-1)
    end
    @test replica_path(remd, 1; stride=2) == replica_path(remd, 1)[1:2:end]
    @test_throws ArgumentError replica_path(remd, 0)
    @test_throws ArgumentError replica_path(remd, n + 1)

    # the occupancy is a doubly stochastic matrix: each walker is somewhere at
    # every attempt, and each rung holds someone
    o = occupancy_matrix(remd)
    @test size(o) == (n, n)
    @test all(>=(0), o)
    @test all(≈(1), sum(o; dims=1))
    @test all(≈(1), sum(o; dims=2))

    # a fresh ladder has walker k at rung k and no history
    fresh = SBMReplicaExchange(top, x0, temperatures; parallel=false, seed=3)
    @test fresh.walker == 1:length(temperatures)
    @test isempty(fresh.exchange_history)
    @test size(exchange_matrix(fresh)) == (0, length(temperatures))

    # the ladder can be given as its ends and its size instead of as a vector
    ends = SBMReplicaExchange(top, x0, first(temperatures), last(temperatures),
        length(temperatures); parallel=false, seed=3)
    @test ends.temperatures ≈ temperatures
    @test nreplicas(ends) == length(temperatures)
end

@testitem "SBM title" begin
    using MolSimToolkit
    using MolSimToolkit.StructureBasedModels: natoms
    using PDBTools
    using LazyArtifacts
    using StaticArrays: SVector

    ats = read_pdb(PDBTools.test_file("1MJC_native.pdb"), "protein")
    top = StructureBasedModel(ats)
    x0 = [SVector{3,Float64}(position(at)) for at in ats if name(at) == "CA"]

    # A title is optional, and its absence is what it was before it existed.
    plain = SBMSimulation(top, x0; temperature=140.0, seed=1)
    @test plain.title == ""
    @test title(simulate!(plain; nsweeps=100, save_positions=50)) == ""
    @test occursin("SBMTrajectory with",
        repr(MIME"text/plain"(), sbm_trajectory(simulate!(plain; nsweeps=100, save_positions=50))))

    # Given one, it reaches the trajectory: that is the whole point of it, since
    # the trajectory is all the caller still holds when it comes time to write.
    sim = SBMSimulation(top, x0; title="urea4", temperature=140.0, seed=1)
    traj = simulate!(sim; nsweeps=100, save_positions=50)
    @test title(traj) == "urea4"
    @test occursin("SBMTrajectory \"urea4\"", repr(MIME"text/plain"(), sbm_trajectory(traj)))
    @test occursin("SBM run \"urea4\"", repr(MIME"text/plain"(), traj))

    dyn = SBMDynamics(top, x0; title="tmao2", temperature=140.0, seed=1)
    @test title(simulate!(dyn; nsteps=100, save_positions=50)) == "tmao2"
    @test occursin("SBMDynamics \"tmao2\"", repr(MIME"text/plain"(), dyn))

    # In a ladder it must reach every replica and every one of its trajectories,
    # the rungs being told apart by temperature and the ladders by title.
    ramp = range(140.0, 170.0, 4)
    remd = SBMReplicaExchange(top, x0, ramp; title="urea4", nexchange=5, parallel=false, seed=1)
    @test remd.title == "urea4"
    @test all(r.title == "urea4" for r in remd.replicas)
    @test occursin("SBMReplicaExchange \"urea4\"", repr(MIME"text/plain"(), remd))
    trajs = simulate!(remd; nsweeps=100, save_positions=50)
    @test all(title(t) == "urea4" for t in trajs)
    @test [temperature(t) for t in trajs] == collect(ramp)

    # and it must survive the constructor that builds the ladder from its ends
    ends = SBMReplicaExchange(top, x0, 140, 170, 4; title="none", parallel=false, seed=1)
    @test ends.title == "none"
    @test all(r.title == "none" for r in ends.replicas)

    # A campaign is what the title is for: the trajectories say which condition
    # they came from without a parallel array of labels kept alongside them.
    scan = [
        SBMReplicaExchange(top, x0, ramp; title="none", parallel=false, seed=1),
        SBMReplicaExchange(top, x0, ramp; title="urea4", parallel=false, seed=2,
            cosolvent=SBMCosolvent("urea" => 4.0)),
    ]
    out = simulate!(scan; nsweeps=100, save_positions=50)
    @test [title(first(t)) for t in out] == ["none", "urea4"]
end
