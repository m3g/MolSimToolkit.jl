#
# What a run of a structure-based model produces: a `Simulation`, the same
# object every analysis of the package is written against, whose frames come
# from an `SBMTrajectory`.
#
# `SBMTrajectory` is a *source* of frames, in the sense of `Trajectory`: it
# wraps whatever holds the coordinates -- `PlainCoordinates` for a run that was
# just made in this session, a file for one that was written out -- and adds
# what the coordinates alone do not say: which condition the run is of, at what
# temperature, and of which model. Nothing is computed and stored at sampling
# time: the energy, the fraction of native contacts, the radius of gyration and
# the areas are functions of a configuration, and are recovered from the frames
# by the functions in `analysis.jl`.
#
export AbstractSBMSimulationType, SBMSimulationType, SBMReplicaExchangeType
export model_atoms, sbm_trajectory, title, temperature

"""
    AbstractSBMSimulationType

Supertype of the kinds of [`Simulation`](@ref) produced by a structure-based
model run: [`SBMSimulationType`](@ref) and [`SBMReplicaExchangeType`](@ref). An
analysis that only needs the frames to have come from a coarse-grained model,
and does not care which sampler produced them, dispatches on this.

"""
abstract type AbstractSBMSimulationType <: MolSimToolkit.AbstractSimulationType end

"""
    SBMSimulationType

Kind of a [`Simulation`](@ref) produced by a single-temperature run of a
structure-based model -- an [`SBMSimulation`](@ref) or an [`SBMDynamics`](@ref).
Its frames are consecutive in time.

"""
struct SBMSimulationType <: AbstractSBMSimulationType end

"""
    SBMReplicaExchangeType

Kind of a [`Simulation`](@ref) produced by one rung of an
[`SBMReplicaExchange`](@ref) ladder. It is distinct from
[`SBMSimulationType`](@ref) because a rung is not a plain Markov chain: its
configurations are exchanged with its neighbours, so consecutive frames are not
consecutive in time and anything that reads them as a time series has to say so.
The frames are nevertheless a correct sample of the canonical ensemble at the
temperature of the rung, which is what an average over them needs.

"""
struct SBMReplicaExchangeType <: AbstractSBMSimulationType end

# Every simulation whose frames came from a structure-based model run, whatever
# the sampler: what the analysis functions of `analysis.jl` are written for.
const SBMSimulationResult = MolSimToolkit.Simulation{<:AbstractSBMSimulationType}

"""
    model_atoms(top::StructureBasedModel)

Builds the vector of `PDBTools.Atom` that describes the beads of `top`: one
atom per bead, carrying its name, residue name and number, and chain. It is
what gives a [`Simulation`](@ref) of a structure-based model the topology that
the selection syntax and the analyses expect.

"""
function model_atoms(top::StructureBasedModel)
    return [
        PDBTools.Atom(;
            index=i,
            index_pdb=i,
            name=top.names[i],
            resname=top.resnames[i],
            resnum=Int(top.resnums[i]),
            residue=Int(top.resnums[i]),
            chain=top.chains[i],
            x=0.0, y=0.0, z=0.0,
        )
        for i in eachindex(top.names)
    ]
end

"""
    SBMTrajectory

The frames of a structure-based model run, and what the coordinates alone do
not say about them. It is a source of frames for a [`Trajectory`](@ref MolSimToolkit.Trajectory), not a
container of results: [`simulate!`](@ref) returns a [`Simulation`](@ref) built
on one, and the observables are recovered from the frames with
[`total_energy`](@ref), [`fraction_of_native_contacts`](@ref),
[`radius_of_gyration`](@ref) and `sasa_particles`.

Fields:

- `title`: the `title` of the simulation that produced it (`""` if none was
  given). It says which condition the trajectory belongs to, and is the name to
  write it out under.
- `temperature`: the temperature of the run, in the reduced units of the model.
- `top`: the [`StructureBasedModel`](@ref) that was simulated, which is what
  lets the analyses recompute anything that is a function of a configuration.
- `cosolvent`: the [`SBMCosolvent`](@ref) model that was in the Hamiltonian, or
  `nothing`.
- `cutoff`: the cutoff of the non-native repulsion that was used, in Å.
- `sweep`: the sweep (or step, for a dynamics) at which each frame was taken.
- `coordinates`: the source the frames are read from. In memory, that is a
  [`PlainCoordinates`](@ref MolSimToolkit.PlainCoordinates); the wrapper exists
  so that the same metadata can be carried over a different representation --
  frames written to disk, or a Gromacs trajectory of the same model -- without
  anything above it changing.

Use [`sbm_trajectory`](@ref) to reach it from the `Simulation` it is inside.

"""
struct SBMTrajectory{C,S}
    title::String
    temperature::Float64
    top::StructureBasedModel
    cosolvent::S
    cutoff::Float64
    sweep::Vector{Int}
    coordinates::C
end

function Base.show(io::IO, ::MIME"text/plain", t::SBMTrajectory)
    print(io, chomp("""
    SBMTrajectory$(isempty(t.title) ? "" : " \"" * t.title * "\"") with $(length(t)) frames at T = $(t.temperature)
        model: $(natoms(t.top)) beads with $(ncontacts(t.top)) native contacts
        cosolvent: $(_cosolvent_label(t.cosolvent))
        frames: $(MolSimToolkit._nparticles(t)) beads, read from $(MolSimToolkit._path(t))
    """))
end

Base.length(t::SBMTrajectory) = MolSimToolkit._nframes(t)

# The label of a cosolvent *specification*: the same text the label of a running
# state gives, without the energy, which belongs to a configuration and not to
# the condition.
_cosolvent_label(c::SBMCosolvent) =
    join(("$name at $molarity M" for (name, molarity) in c.components), " + ")

#
# The source interface of `Trajectory`, delegated to whatever holds the
# coordinates. The frame itself is the inner source's, so a trajectory read
# through Chemfiles behaves exactly as it would without the wrapper.
#
MolSimToolkit._nframes(t::SBMTrajectory) = MolSimToolkit._nframes(t.coordinates)
MolSimToolkit._nparticles(t::SBMTrajectory) = natoms(t.top)
MolSimToolkit._close(t::SBMTrajectory) = MolSimToolkit._close(t.coordinates)
MolSimToolkit._path(t::SBMTrajectory) = MolSimToolkit._path(t.coordinates)
MolSimToolkit._frame(t::SBMTrajectory) = MolSimToolkit._frame(t.coordinates)
MolSimToolkit._read_step!(t::SBMTrajectory, istep::Integer, f::MolSimToolkit.Frame) =
    MolSimToolkit._read_step!(t.coordinates, istep, f)

#
# Where a run accumulates its samples while it runs. The `SBMTrajectory` is
# built from it at the end, when the number of frames is known: a source does
# not have to answer questions about a trajectory that is still growing.
#
struct SBMSamples
    sweep::Vector{Int}
    coordinates::Vector{Vector{SVector{3,Float64}}}
end
SBMSamples() = SBMSamples(Int[], Vector{SVector{3,Float64}}[])
Base.length(s::SBMSamples) = length(s.sweep)

_sample!(s::SBMSamples, sim, isweep::Integer) = _sample!(s, isweep, sim.x)
function _sample!(s::SBMSamples, isweep::Integer, x::AbstractVector)
    push!(s.sweep, isweep)
    push!(s.coordinates, [SVector{3,Float64}(xi) for xi in x])
    return s
end

_cosolvent_spec(::Nothing) = nothing
_cosolvent_spec(s::SBMCosolventState) = s.spec

# The trajectory of a run that has finished, from the sampler it came from.
function SBMTrajectory(sim, samples::SBMSamples)
    isempty(samples.sweep) && throw(ArgumentError("""\n
        The run took no samples, so there are no frames to return.
        `save_positions` must not be larger than the number of sweeps (or steps) run.

    """))
    return SBMTrajectory(
        sim.title, Float64(sim.temperature), sim.top, _cosolvent_spec(sim.cosolvent),
        Float64(sim.cutoff), samples.sweep,
        MolSimToolkit.PlainCoordinates(samples.coordinates),
    )
end

"""
    Simulation(trajectory::SBMTrajectory; kargs...)
    Simulation{Kind}(trajectory::SBMTrajectory; kargs...)

Wraps the frames of a structure-based model run in a [`Simulation`](@ref), so
that every analysis that iterates a trajectory works on it unchanged. This is
what [`simulate!`](@ref) returns; it is only called directly to re-wrap a
trajectory, for instance with a different frame range.

The atoms are built from the topology the trajectory carries, with
[`model_atoms`](@ref). The kind defaults to [`SBMSimulationType`](@ref); pass
[`SBMReplicaExchangeType`](@ref) for a rung of a replica-exchange ladder.

`frames`, `first`, `last`, `step` and `unitcell` have the same meaning as in
the other constructors of `Simulation`.

## Example

```julia-repl
julia> s = simulate!(SBMSimulation(top, x0; title="urea4"); nsweeps=10^5, save_positions=100);

julia> second_half = Simulation(sbm_trajectory(s); first=501);
```

"""
function MolSimToolkit.Simulation{Kind}(
    trajectory::SBMTrajectory; kargs...
) where {Kind<:MolSimToolkit.AbstractSimulationType}
    return MolSimToolkit.Simulation{Kind}(
        model_atoms(trajectory.top), MolSimToolkit.Trajectory(trajectory); kargs...
    )
end

MolSimToolkit.Simulation(trajectory::SBMTrajectory; kargs...) =
    MolSimToolkit.Simulation{SBMSimulationType}(trajectory; kargs...)

"""
    sbm_trajectory(simulation::Simulation)

The [`SBMTrajectory`](@ref) the frames of `simulation` are read from: the
topology that was simulated, the condition, the temperature and the sweep at
which each frame was taken.

"""
function sbm_trajectory(simulation::MolSimToolkit.Simulation)
    sources = simulation.trajectory.trajectories
    all(s -> s isa SBMTrajectory, sources) || throw(ArgumentError("""\n
        This simulation was not produced by a structure-based model run.

    """))
    length(sources) == 1 || throw(ArgumentError("""\n
        This simulation joins $(length(sources)) runs, which do not share a single
        title, temperature or model. Take them apart before asking for one.

    """))
    return only(sources)
end

"""
    title(simulation::Simulation)

The `title` of the run that produced `simulation`: the label given to the
[`SBMSimulation`](@ref) or [`SBMReplicaExchange`](@ref) it came from, which
says which condition it is of. `""` if none was given.

"""
title(simulation::MolSimToolkit.Simulation) = sbm_trajectory(simulation).title

"""
    temperature(simulation::Simulation)

The temperature of the run that produced `simulation`, in the reduced units of
the model. For a rung of a replica-exchange ladder, the temperature of that
rung.

"""
temperature(simulation::MolSimToolkit.Simulation) = sbm_trajectory(simulation).temperature

# What a structure-based model simulation adds to the display of a `Simulation`:
# which condition it is of, and at what temperature.
function MolSimToolkit._show_extra(simulation::SBMSimulationResult)
    t = sbm_trajectory(simulation)
    label = isempty(t.title) ? "" : " \"$(t.title)\""
    return "\n    SBM run$label at T = $(t.temperature), cosolvent: $(_cosolvent_label(t.cosolvent))"
end

@testitem "SBM trajectory and Simulation" begin
    using MolSimToolkit
    using MolSimToolkit.StructureBasedModels: natoms, SBMTrajectory
    using PDBTools
    using LazyArtifacts
    using StaticArrays: SVector

    ats = read_pdb(PDBTools.test_file("1MJC_native.pdb"), "protein")
    top = StructureBasedModel(ats)
    x0 = [SVector{3,Float64}(position(at)) for at in ats if name(at) == "CA"]

    # the atoms built from the topology describe the same chain as the input
    ma = model_atoms(top)
    @test length(ma) == natoms(top) == length(x0)
    @test [resname(a) for a in ma] == [resname(at) for at in ats if name(at) == "CA"]
    @test [resnum(a) for a in ma] == [resnum(at) for at in ats if name(at) == "CA"]

    # a run returns a Simulation whose frames are the sampled configurations
    sim = SBMSimulation(top, x0; title="none", temperature=140.0, seed=1)
    s = simulate!(sim; nsweeps=200, save_positions=50)
    @test s isa Simulation{SBMSimulationType}
    @test simulation_kind(s) == SBMSimulationType
    @test length(s) == 4
    @test path_trajectory(s) == "<in memory>"
    @test isnothing(unitcell(first_frame!(s)))
    @test title(s) == "none"
    @test temperature(s) == 140.0

    t = sbm_trajectory(s)
    @test t isa SBMTrajectory
    @test t.sweep == [50, 100, 150, 200]
    @test t.top === top
    @test isnothing(t.cosolvent)
    @test length(t) == 4
    @test occursin("SBMTrajectory \"none\" with 4 frames", repr(MIME"text/plain"(), t))
    # the display of the simulation says which condition it is of
    @test occursin("SBM run \"none\" at T = 140.0", repr(MIME"text/plain"(), s))

    # the frames are the configurations, in order
    @test positions(first_frame!(s)) ≈ t.coordinates.coordinates[1]
    @test positions(get_frame!(s, 3)) ≈ t.coordinates.coordinates[3]
    @test [positions(f)[1] for f in s] ≈ [x[1] for x in t.coordinates.coordinates]

    # re-wrapping with a frame range, and with another kind
    @test length(Simulation(t; step=2)) == 2
    @test simulation_kind(Simulation{SBMReplicaExchangeType}(t)) == SBMReplicaExchangeType

    # a run that samples nothing says so, instead of returning a simulation with no frames
    @test_throws ArgumentError simulate!(SBMSimulation(top, x0; seed=1); nsweeps=10, save_positions=50)

    # and a simulation that did not come from a run has no SBM trajectory to give
    other = Simulation(
        MolSimToolkit.Testing.test_file("popc_membrane.pdb"),
        MolSimToolkit.Testing.test_file("popc_membrane.dcd"),
    )
    @test_throws ArgumentError sbm_trajectory(other)
    @test_throws ArgumentError title(other)
end
