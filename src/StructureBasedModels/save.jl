#
# Frames of a structure-based model run on disk.
#
# The frames go to an ordinary trajectory file, written by Chemfiles in the
# format its extension names, so that anything that reads trajectories reads
# them. What no trajectory format has anywhere to put -- which condition the
# run was of, at what temperature, with which cosolvent, and at which sweep
# each frame was taken -- goes in a small companion file next to it, which is
# what lets the run be read back as a structure-based model run and not merely
# as a set of coordinates.
#
export sbm_metadata_file

const _SBM_METADATA_VERSION = 1

"""
    sbm_metadata_file(trajectory_file::AbstractString)

Name of the companion file that carries the metadata of a structure-based model
trajectory written to `trajectory_file`: the same name with `.sbm` appended.

"""
sbm_metadata_file(trajectory_file::AbstractString) = String(trajectory_file) * ".sbm"

_kind_name(::Type{SBMSimulationType}) = "SBMSimulationType"
_kind_name(::Type{SBMReplicaExchangeType}) = "SBMReplicaExchangeType"
_kind_from_name(name::AbstractString) =
    name == "SBMReplicaExchangeType" ? SBMReplicaExchangeType : SBMSimulationType

function _cosolvent_dict(c::SBMCosolvent)
    return Dict{String,Any}(
        "components" => [[name, molarity] for (name, molarity) in c.components],
        "parameters" => Dict{String,Any}(
            String(f) => getfield(c.params, f) for f in fieldnames(SBMAccessibilityParameters)
        ),
    )
end

function _cosolvent_from_dict(d::AbstractDict)
    params = SBMAccessibilityParameters(;
        (Symbol(k) => v for (k, v) in d["parameters"])...
    )
    return SBMCosolvent((String(c[1]) => Float64(c[2]) for c in d["components"])...; params)
end
_cosolvent_from_dict(::Nothing) = nothing

#
# The companion file. `run` is whatever holds the condition of the run, by the
# same names: the sampler, while the run is going, or the `SBMTrajectory` that
# came out of it.
#
function _write_metadata(
    trajectory_file::AbstractString, kind::Type{<:AbstractSBMSimulationType},
    run, cosolvent::Union{Nothing,SBMCosolvent}, sweep::AbstractVector{<:Integer},
)
    metadata = Dict{String,Any}(
        "format" => "MolSimToolkit structure-based model trajectory",
        "version" => _SBM_METADATA_VERSION,
        "kind" => _kind_name(kind),
        "title" => run.title,
        "temperature" => run.temperature,
        "cutoff" => run.cutoff,
        "nbeads" => natoms(run.top),
        "sweep" => sweep,
    )
    isnothing(cosolvent) || (metadata["cosolvent"] = _cosolvent_dict(cosolvent))
    file = sbm_metadata_file(trajectory_file)
    open(io -> TOML.print(io, metadata), file, "w")
    return file
end

# Written next to the frames by `save_trajectory`, for a simulation that came
# from a run of a structure-based model.
function MolSimToolkit._save_trajectory_metadata(simulation::SBMSimulationResult, filename::AbstractString)
    t = sbm_trajectory(simulation)
    return _write_metadata(
        filename, MolSimToolkit.simulation_kind(simulation), t, t.cosolvent,
        t.sweep[MolSimToolkit.frame_range(simulation)],
    )
end

"""
    Simulation(top::StructureBasedModel, trajectory_file::AbstractString; kargs...)

Reads back a structure-based model run written to disk with
[`save_trajectory`](@ref MolSimToolkit.save_trajectory) or by the `trajectory_file` argument of
[`simulate!`](@ref), as a [`Simulation`](@ref) of the kind the run had, on
which every analysis works exactly as on a run still in memory.

`top` is the model the frames are of; it is not in the trajectory file, and the
analyses need it. The number of beads is checked against the file.

The condition of the run is read from the companion file that
[`sbm_metadata_file`](@ref) names, if it is there. Pass `title`,
`temperature`, `cutoff`, `cosolvent` or `kind` to set them instead, which is
also how a trajectory that was not written by this package -- a GROMACS run of
the same model, say -- is given the metadata it never had. Without either, the
title is empty and the temperature is `NaN`: unknown, rather than quietly
assumed. The frames of a run that was killed before it finished are numbered
from 1, since the sweeps they were taken at are written when the run ends.

`frames`, `first`, `last`, `step` and `unitcell` have the same meaning as in
the other constructors of `Simulation`.

## Example

```julia-repl
julia> s = simulate!(sim; nsweeps=10^5, save_positions=100, trajectory_file="urea4.dcd");

julia> back = Simulation(top, "urea4.dcd")
Simulation{SBMSimulationType}
    ⋮
    SBM run "urea4" at T = 150.0, cosolvent: urea at 4.0 M

julia> mean(fraction_of_native_contacts(back)) ≈ mean(fraction_of_native_contacts(s))
true
```

"""
function MolSimToolkit.Simulation(
    top::StructureBasedModel, trajectory_file::AbstractString;
    kind=nothing, title=nothing, temperature=nothing, cutoff=nothing, cosolvent=nothing,
    kargs...
)
    isfile(trajectory_file) || throw(ArgumentError("Trajectory file not found: $trajectory_file"))
    metadata = _read_metadata(sbm_metadata_file(trajectory_file))
    source = Chemfiles.Trajectory(String(trajectory_file))
    nbeads = MolSimToolkit._nparticles(source)
    if nbeads != natoms(top)
        MolSimToolkit._close(source)
        throw(ArgumentError("""\n
            $trajectory_file holds $nbeads particles per frame,
            but the model has $(natoms(top)) beads.

        """))
    end
    nframes = MolSimToolkit._nframes(source)
    sweep = get(metadata, "sweep", nothing)
    trajectory = SBMTrajectory(
        String(something(title, get(metadata, "title", ""))),
        Float64(something(temperature, get(metadata, "temperature", NaN))),
        top,
        something(cosolvent, _cosolvent_from_dict(get(metadata, "cosolvent", nothing)), Some(nothing)),
        Float64(something(cutoff, get(metadata, "cutoff", Inf))),
        isnothing(sweep) || length(sweep) != nframes ? collect(1:nframes) : collect(Int, sweep),
        source,
    )
    k = isnothing(kind) ? _kind_from_name(get(metadata, "kind", "")) : kind
    return MolSimToolkit.Simulation{k}(trajectory; kargs...)
end

function _read_metadata(file::AbstractString)
    isfile(file) || return Dict{String,Any}()
    metadata = TOML.parsefile(file)
    version = get(metadata, "version", 0)
    version <= _SBM_METADATA_VERSION || throw(ArgumentError("""\n
        $file was written by a newer version of MolSimToolkit (metadata version
        $version, this one reads up to $_SBM_METADATA_VERSION).

    """))
    return metadata
end

#
# Where a run accumulates its frames, in memory and -- if a file was asked for --
# on disk as they come. The `Simulation` is built from it at the end, when the
# number of frames is known: a source does not have to answer questions about a
# trajectory that is still growing.
#
# The companion file is written when the trajectory file is opened, with no
# sweeps, and again with them when the run ends. A run that is killed then leaves
# frames that say what they are of, and frames written over those of a previous
# run are never left beside the metadata of that one.
#
struct SBMSamples{Kind<:AbstractSBMSimulationType,S<:SBMSampler}
    sampler::S
    sweep::Vector{Int}
    coordinates::Vector{Vector{SVector{3,Float64}}}
    file::Union{Nothing,String}
    writer::Union{Nothing,MolSimToolkit.TrajectoryWriter}
end

function SBMSamples{Kind}(
    sampler::S, file::Union{Nothing,AbstractString}=nothing,
) where {Kind<:AbstractSBMSimulationType,S<:SBMSampler}
    writer = nothing
    if !isnothing(file)
        writer = MolSimToolkit.TrajectoryWriter(file, model_atoms(sampler.top))
        _write_metadata(file, Kind, sampler, _cosolvent_spec(sampler.cosolvent), Int[])
    end
    return SBMSamples{Kind,S}(sampler, Int[], Vector{SVector{3,Float64}}[], file, writer)
end

_cosolvent_spec(::Nothing) = nothing
_cosolvent_spec(s::SBMCosolventState) = s.spec

# Records the configuration `x`, sampled at `isweep`
function _sample!(s::SBMSamples, isweep::Integer, x::AbstractVector)
    push!(s.sweep, isweep)
    push!(s.coordinates, copy(x))
    isnothing(s.writer) || MolSimToolkit._write_frame!(s.writer, x)
    return s
end

Base.close(s::SBMSamples) = isnothing(s.writer) ? nothing : close(s.writer)

# What a finished run returns
function MolSimToolkit.Simulation(s::SBMSamples{Kind}) where {Kind}
    (; title, temperature, top, cosolvent, cutoff) = s.sampler
    trajectory = SBMTrajectory(
        title, temperature, top, _cosolvent_spec(cosolvent), cutoff,
        s.sweep, MolSimToolkit.PlainCoordinates(s.coordinates),
    )
    simulation = MolSimToolkit.Simulation{Kind}(trajectory)
    isnothing(s.file) || MolSimToolkit._save_trajectory_metadata(simulation, s.file)
    return simulation
end

# The file each trajectory of a run is written to, derived from the one stem the
# caller gives: a ladder tags each rung with its index, a campaign tags each
# ladder with its title first, so that one name settles a whole campaign. A
# ladder with no title is tagged with its position in the campaign.
function _tagged_file(stem::AbstractString, tags...)
    base, extension = splitext(stem)
    isempty(extension) && (extension = ".dcd")
    return string(base, ("_" * string(t) for t in tags)..., extension)
end

_rung_files(::Nothing, n::Integer, tags...) = fill(nothing, n)
function _rung_files(stem::AbstractString, n::Integer, tags...)
    width = ndigits(n)
    return [_tagged_file(stem, tags..., lpad(k, width, '0')) for k in 1:n]
end

# The files of a ladder that is continued from a checkpoint: those of the name
# given, or of the first `restartN` of it that would not overwrite anything
_restart_files(::Nothing, n::Integer) = _rung_files(nothing, n)
function _restart_files(stem::AbstractString, n::Integer)
    files = _rung_files(stem, n)
    irestart = 0
    while any(isfile, files)
        irestart += 1
        files = _rung_files(_tagged_file(stem, "restart$irestart"), n)
    end
    irestart > 0 && @info "Continuing the run: its frames are written to $(first(files)) and following."
    return files
end

_ladder_files(::Nothing, remds::AbstractVector) = fill(nothing, length(remds))
function _ladder_files(stem::AbstractString, remds::AbstractVector)
    tags = [isempty(remd.title) ? string(i) : remd.title for (i, remd) in enumerate(remds)]
    allunique(tags) || throw(ArgumentError("""\n
        The titles of the ladders name the files the campaign writes, and they are not
        all different: $(join(repr.(tags), ", ")).
        Ladders with the same title would write over one another.

    """))
    return [_tagged_file(stem, tag) for tag in tags]
end

@testitem "SBM trajectories on disk" begin
    using MolSimToolkit
    using MolSimToolkit.StructureBasedModels: natoms, sbm_trajectory
    using PDBTools
    using LazyArtifacts
    using StaticArrays: SVector
    using Statistics: mean

    dir = mktempdir()
    ats = read_pdb(PDBTools.test_file("1MJC_native.pdb"), "protein")
    top = StructureBasedModel(ats)
    x0 = [SVector{3,Float64}(position(at)) for at in ats if name(at) == "CA"]

    # a run that writes as it goes, and the same run read back from the file
    sim = SBMSimulation(top, x0; title="urea4", temperature=150.0, seed=1,
        cosolvent=SBMCosolvent("urea" => 4.0))
    file = joinpath(dir, "urea4.dcd")
    s = simulate!(sim; nsweeps=400, save_positions=100, trajectory_file=file)
    @test isfile(file)
    @test isfile(sbm_metadata_file(file))

    back = Simulation(top, file)
    @test back isa Simulation{SBMSimulationType}
    @test length(back) == length(s) == 4
    @test title(back) == "urea4"
    @test temperature(back) == 150.0
    @test sbm_trajectory(back).sweep == sbm_trajectory(s).sweep == [100, 200, 300, 400]
    @test sbm_trajectory(back).cosolvent.components == [("urea" => 4.0)]
    # the analyses give the same answers on the file as on the frames in memory
    @test fraction_of_native_contacts(back) ≈ fraction_of_native_contacts(s)
    @test radius_of_gyration(back) ≈ radius_of_gyration(s)
    @test total_energy(back) ≈ total_energy(s) rtol = 1e-5
    @test sasa_particles(back).total ≈ sasa_particles(s).total rtol = 1e-5

    # the same by saving afterwards, to a PDB this time
    pdb = joinpath(dir, "urea4.pdb")
    save_trajectory(s, pdb)
    frompdb = Simulation(top, pdb)
    @test length(frompdb) == 4
    @test title(frompdb) == "urea4"
    @test fraction_of_native_contacts(frompdb) ≈ fraction_of_native_contacts(s)
    # the names and residues of the model reached the PDB
    written = read_pdb(pdb)
    @test [resname(a) for a in written[1:natoms(top)]] == [resname(a) for a in model_atoms(top)]

    # a file with no metadata beside it: unknown rather than assumed, and settable
    rm(sbm_metadata_file(file))
    bare = Simulation(top, file)
    @test title(bare) == ""
    @test isnan(temperature(bare))
    @test sbm_trajectory(bare).sweep == [1, 2, 3, 4]
    named = Simulation(top, file; title="urea4", temperature=150.0,
        cosolvent=SBMCosolvent("urea" => 4.0), kind=SBMReplicaExchangeType)
    @test title(named) == "urea4"
    @test named isa Simulation{SBMReplicaExchangeType}
    @test total_energy(named) ≈ total_energy(s) rtol = 1e-5

    # a model of the wrong size is refused
    @test_throws ArgumentError Simulation(StructureBasedModel(ats[1:end-20]), file)
    @test_throws ArgumentError Simulation(top, joinpath(dir, "absent.dcd"))

    # a ladder writes one file per rung, a campaign one per rung per condition
    ramp = range(140.0, 170.0, 4)
    remd = SBMReplicaExchange(top, x0, ramp; title="none", nexchange=5, parallel=false, seed=1)
    stem = joinpath(dir, "ladder.dcd")
    rungs = simulate!(remd; nsweeps=100, save_positions=50, trajectory_file=stem)
    @test all(isfile(joinpath(dir, "ladder_$k.dcd")) for k in 1:4)
    r2 = Simulation(top, joinpath(dir, "ladder_2.dcd"))
    @test temperature(r2) == ramp[2]
    @test r2 isa Simulation{SBMReplicaExchangeType}
    @test fraction_of_native_contacts(r2) ≈ fraction_of_native_contacts(rungs[2])

    scan = [
        SBMReplicaExchange(top, x0, ramp; title="none", nexchange=5, parallel=false, seed=1),
        SBMReplicaExchange(top, x0, ramp; title="urea4", nexchange=5, parallel=false, seed=2,
            cosolvent=SBMCosolvent("urea" => 4.0)),
    ]
    simulate!(scan; nsweeps=100, save_positions=50, trajectory_file=joinpath(dir, "scan.dcd"))
    @test isfile(joinpath(dir, "scan_none_1.dcd"))
    @test isfile(joinpath(dir, "scan_urea4_4.dcd"))
    @test title(Simulation(top, joinpath(dir, "scan_urea4_4.dcd"))) == "urea4"

    # two ladders of the same title would write to the same files
    twice = [SBMReplicaExchange(top, x0, ramp; title="urea4", parallel=false) for _ in 1:2]
    @test_throws ArgumentError simulate!(twice; nsweeps=100, trajectory_file=joinpath(dir, "twice.dcd"))
    @test !any(startswith("twice"), readdir(dir))

    # a run that never gets to its end says what it was of, and does not inherit
    # the metadata of the run whose file it is written over
    using MolSimToolkit.StructureBasedModels: SBMSamples, _sample!
    other = SBMSimulation(top, x0; title="tmao2", temperature=130.0, seed=1,
        cosolvent=SBMCosolvent("tmao" => 2.0))
    save_trajectory(s, file)
    samples = SBMSamples{SBMSimulationType}(other, file)
    _sample!(samples, 10, other.x)
    close(samples)
    killed = Simulation(top, file)
    @test (title(killed), temperature(killed)) == ("tmao2", 130.0)
    @test sbm_trajectory(killed).cosolvent.components == [("tmao" => 2.0)]
    @test sbm_trajectory(killed).cutoff == Inf
    @test length(killed) == 1

    # the frames of a subset keep the sweeps they were taken at
    part = joinpath(dir, "part.dcd")
    save_trajectory(Simulation(sbm_trajectory(s); step=2), part)
    @test sbm_trajectory(Simulation(top, part)).sweep == [100, 300]

    # and nothing is written when no file is asked for
    before = length(readdir(dir))
    simulate!(SBMSimulation(top, x0; seed=1); nsweeps=100, save_positions=50)
    @test length(readdir(dir)) == before
end
