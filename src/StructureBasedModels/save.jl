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

_cosolvent_dict(::Nothing) = nothing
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

# Written next to the frames by `save_trajectory`, for a simulation that came
# from a run of a structure-based model.
function MolSimToolkit._save_trajectory_metadata(
    simulation::MolSimToolkit.Simulation{<:AbstractSBMSimulationType}, filename::AbstractString
)
    t = sbm_trajectory(simulation)
    frames = MolSimToolkit.frame_range(simulation)
    metadata = Dict{String,Any}(
        "format" => "MolSimToolkit structure-based model trajectory",
        "version" => _SBM_METADATA_VERSION,
        "kind" => _kind_name(MolSimToolkit.simulation_kind(simulation)),
        "title" => t.title,
        "temperature" => t.temperature,
        # TOML has no infinity, and `Inf` is the default cutoff
        "cutoff" => string(t.cutoff),
        "nbeads" => natoms(t.top),
        "sweep" => length(t.sweep) == MolSimToolkit._nframes(t) ? t.sweep[frames] : collect(frames),
    )
    cosolvent = _cosolvent_dict(t.cosolvent)
    isnothing(cosolvent) || (metadata["cosolvent"] = cosolvent)
    open(sbm_metadata_file(filename), "w") do io
        TOML.print(io, metadata)
    end
    return sbm_metadata_file(filename)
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
assumed.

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
        Float64(something(cutoff, parse(Float64, get(metadata, "cutoff", "Inf")))),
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
# Writing the frames of a run as it goes. The file is opened before the
# production loop and closed when it ends, so that a run that is killed leaves
# behind every frame it had sampled up to then.
#
_open_writer(::Nothing, _) = nothing
_open_writer(file::AbstractString, top::StructureBasedModel) =
    MolSimToolkit.TrajectoryWriter(file, model_atoms(top))

_write_sample!(::Nothing, _) = nothing
_write_sample!(w::MolSimToolkit.TrajectoryWriter, x::AbstractVector) =
    MolSimToolkit._write_frame!(w, x)

_close_writer(::Nothing) = nothing
_close_writer(w::MolSimToolkit.TrajectoryWriter) = close(w)

# The file each trajectory of a run is written to, derived from the one stem the
# caller gives: a ladder tags each rung with its index, a campaign tags each
# ladder with its title first, so that one name settles a whole campaign.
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

_ladder_tag(remd, i::Integer) = isempty(remd.title) ? string(i) : remd.title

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

    # and nothing is written when no file is asked for
    before = length(readdir(dir))
    simulate!(SBMSimulation(top, x0; seed=1); nsweeps=100, save_positions=50)
    @test length(readdir(dir)) == before
end
