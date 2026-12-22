#
# Checkpointing: saving the complete mutable state of a simulation to a file,
# and restoring it, so that a run killed by a crash, a reboot, or a queue limit
# can be continued from where it stopped instead of from the beginning.
#
# What has to be saved is everything that the next sweep depends on and that
# cannot be recomputed: the configuration, the velocities of a dynamics, the
# state of every random number generator, the Monte-Carlo move sizes (which are
# adapted during equilibration and would otherwise be lost), the running energy
# and the acceptance statistics. The cosolvent state is *not* saved: the burial
# coordinates and the virtual Cβ positions are a deterministic function of the
# configuration, and are recomputed on restart by the same code that initializes
# them, which keeps the file small and removes a way for it to be inconsistent.
#
# The file is binary and little-endian, with a magic string and a format
# version, and it ends with the same magic string: a file whose end marker is
# missing was truncated and is rejected rather than read into a corrupt state.
# Writing goes to a temporary file in the same directory which is then renamed
# over the destination, so an interrupted checkpoint cannot destroy the previous
# good one.
#

const _CHECKPOINT_MAGIC = b"SBMCKPT\0"
const _CHECKPOINT_VERSION = Int32(1)

const _CHECKPOINT_MC = Int32(1)
const _CHECKPOINT_MD = Int32(2)

_checkpoint_kind(::SBMSimulation) = _CHECKPOINT_MC
_checkpoint_kind(::SBMDynamics) = _CHECKPOINT_MD
_checkpoint_kind(remd::SBMReplicaExchange) = _checkpoint_kind(first(remd.replicas))

_sampler_name(kind::Int32) = kind == _CHECKPOINT_MC ? "Monte Carlo" : "dynamics"

# Scalars are written in a fixed byte order, so that a checkpoint written on one
# machine can be read on another.
_wr(io::IO, x::Union{Int32,Int64,Float64,UInt64}) = write(io, htol(x))
_rd(io::IO, ::Type{T}) where {T} = ltoh(read(io, T))

function _wr(io::IO, v::Vector{SVector{3,Float64}})
    for p in v, c in p
        _wr(io, c)
    end
    return nothing
end

function _rd!(io::IO, v::Vector{SVector{3,Float64}})
    for i in eachindex(v)
        v[i] = SVector{3,Float64}(_rd(io, Float64), _rd(io, Float64), _rd(io, Float64))
    end
    return v
end

_wr(io::IO, v::Vector{Int}) = (_wr(io, Int64(length(v))); for x in v; _wr(io, Int64(x)); end)

function _rd!(io::IO, v::Vector{Int})
    n = _rd(io, Int64)
    n == length(v) || throw(ArgumentError(
        "Checkpoint holds $n values where the simulation has $(length(v))."
    ))
    for i in eachindex(v)
        v[i] = _rd(io, Int64)
    end
    return v
end

#
# Random number generators. The state is written as a count followed by that
# many 64-bit words, so a generator with a different number of words (a future
# Xoshiro, say) is detected on reading rather than silently misread.
#
function _wr_rng(io::IO, rng::Random.AbstractRNG)
    fields = fieldnames(typeof(rng))
    all(fieldtype(typeof(rng), f) === UInt64 for f in fields) || throw(ArgumentError("""\n
        Cannot checkpoint a random number generator of type $(typeof(rng)): only
        generators whose state is a set of UInt64 fields are supported.

    """))
    _wr(io, Int64(length(fields)))
    for f in fields
        _wr(io, getfield(rng, f))
    end
    return nothing
end

function _rd_rng!(io::IO, rng::Random.AbstractRNG)
    fields = fieldnames(typeof(rng))
    n = _rd(io, Int64)
    n == length(fields) || throw(ArgumentError("""\n
        The checkpoint stores $n words of random-generator state, but
        $(typeof(rng)) has $(length(fields)). The checkpoint was probably
        written by a different version of Julia.

    """))
    for f in fields
        setfield!(rng, f, _rd(io, UInt64))
    end
    return rng
end

#
# The per-replica state. The configuration comes last so that the scalars of
# every replica sit together at the front of the file.
#
function _wr_replica(io::IO, sim::SBMSimulation)
    _wr(io, sim.energy)
    _wr(io, sim.temperature)
    _wr(io, sim.displacement)
    _wr(io, sim.rotation)
    _wr(io, sim.nattempts)
    _wr(io, sim.naccepted)
    _wr_rng(io, sim.rng)
    _wr(io, sim.x)
    return nothing
end

function _rd_replica!(io::IO, sim::SBMSimulation)
    sim.energy = _rd(io, Float64)
    temperature!(sim, _rd(io, Float64))
    sim.displacement = _rd(io, Float64)
    sim.rotation = _rd(io, Float64)
    _rd!(io, sim.nattempts)
    _rd!(io, sim.naccepted)
    _rd_rng!(io, sim.rng)
    _rd!(io, sim.x)
    # a function of the configuration, so recomputed rather than stored
    _refresh_cosolvent!(sim.cosolvent, sim.x)
    return sim
end

function _wr_replica(io::IO, dyn::SBMDynamics)
    _wr(io, dyn.energy)
    _wr(io, dyn.temperature)
    _wr(io, Int64(dyn.nsteps))
    _wr_rng(io, dyn.rng)
    _wr(io, dyn.x)
    _wr(io, dyn.v)
    return nothing
end

function _rd_replica!(io::IO, dyn::SBMDynamics)
    dyn.energy = _rd(io, Float64)
    temperature!(dyn, _rd(io, Float64))
    dyn.nsteps = Int(_rd(io, Int64))
    _rd_rng!(io, dyn.rng)
    _rd!(io, dyn.x)
    _rd!(io, dyn.v)
    # the forces, and with them the cosolvent state, belong to the configuration
    # that was just read
    _forces!(dyn)
    return dyn
end

_hascosolvent(sim) = isnothing(sim.cosolvent) ? Int64(0) : Int64(1)

"""
    write_checkpoint(path, sim; sweep=0, parity=0)

Writes the complete mutable state of `sim`, which may be an [`SBMSimulation`](@ref),
an [`SBMDynamics`](@ref) or an [`SBMReplicaExchange`](@ref), to `path`, so that
the run can be continued later with [`read_checkpoint!`](@ref).

`sweep` is the number of sweeps (or steps, for a dynamics) completed so far: it
is stored in the file and returned by `read_checkpoint!`, which is what lets a
restarted run know where to pick up. For a replica exchange, `parity` is the
parity of the next exchange attempt.

The file records the configuration, the velocities of a dynamics, the state of
every random number generator, the Monte-Carlo move sizes, the running energies
and the acceptance statistics. It does not record the topology, the temperature
ladder or any of the simulation settings: `read_checkpoint!` restores the state
into a simulation that the caller has built in the same way as the original one,
and checks that it matches.

The write is atomic. It goes to a temporary file in the same directory, which is
renamed over `path` only once it is complete and flushed, so a run killed while
checkpointing leaves the previous checkpoint intact.

## Example

```julia-repl
julia> remd = SBMReplicaExchange(top, x0, 130, 210, 16);

julia> write_checkpoint("run.ckp", remd; sweep=100_000)

julia> info = read_checkpoint!(remd, "run.ckp")
(sweep = 100000, parity = 0)
```

"""
function write_checkpoint(path::AbstractString, sim::Union{SBMSampler,SBMReplicaExchange};
    sweep::Integer=0, parity::Integer=0,
)
    dir = dirname(abspath(path))
    isdir(dir) || throw(ArgumentError("Cannot write a checkpoint to $path: $dir does not exist."))
    tmp = tempname(dir; cleanup=false)
    try
        open(tmp, "w") do io
            _write_checkpoint(io, sim, Int64(sweep), Int64(parity))
        end
        mv(tmp, path; force=true)
    catch
        rm(tmp; force=true)
        rethrow()
    end
    return path
end

function _write_checkpoint(io::IO, sim, sweep::Int64, parity::Int64)
    replicas, temperatures, nexchange = _checkpoint_parts(sim)
    write(io, _CHECKPOINT_MAGIC)
    _wr(io, _CHECKPOINT_VERSION)
    _wr(io, _checkpoint_kind(sim))
    _wr(io, Int64(length(replicas)))
    _wr(io, Int64(natoms(first(replicas).top)))
    _wr(io, sweep)
    _wr(io, parity)
    _wr(io, Int64(nexchange))
    _wr(io, _hascosolvent(first(replicas)))
    for T in temperatures
        _wr(io, Float64(T))
    end
    if sim isa SBMReplicaExchange
        _wr(io, sim.nattempts)
        _wr(io, sim.naccepted)
        # which walker sits at each rung: a restart that did not carry this
        # would renumber the walkers, and the paths across the restart would be
        # the paths of different things before and after it. The history itself
        # is not stored, being a diagnostic of one run rather than state.
        _wr(io, sim.walker)
        _wr_rng(io, sim.rng)
    end
    for replica in replicas
        _wr_replica(io, replica)
    end
    write(io, _CHECKPOINT_MAGIC)
    flush(io)
    return nothing
end

_checkpoint_parts(sim::SBMSampler) = ([sim], [sim.temperature], 0)
_checkpoint_parts(remd::SBMReplicaExchange) = (remd.replicas, remd.temperatures, remd.nexchange)

"""
    read_checkpoint!(sim, path)

Restores into `sim` the state written to `path` by [`write_checkpoint`](@ref),
and returns `(; sweep, parity)`, the position in the run at which the checkpoint
was taken.

`sim` must be built exactly as the simulation that wrote the file was: same
topology, same temperatures, same sampler, same cosolvent. What is read back is
the state, not the model; the number of replicas, the number of beads, the
sampler, the temperature ladder and the presence of a cosolvent are checked
against `sim` and a mismatch is an error. Anything else that differs — the
contact map, the cosolvent identity or its concentration — cannot be detected
here and would silently continue the run under a different Hamiltonian.

After reading, the running energy of every replica is the one that was saved;
the cosolvent burial coordinates and the forces of a dynamics are recomputed
from the restored configuration.

"""
function read_checkpoint!(sim::Union{SBMSampler,SBMReplicaExchange}, path::AbstractString)
    isfile(path) || throw(ArgumentError("Checkpoint file not found: $path"))
    return open(path, "r") do io
        try
            _read_checkpoint!(io, sim, path)
        catch e
            # a file cut short by a crash runs out of bytes part way through
            e isa EOFError || rethrow()
            throw(ArgumentError("""\n
                $path is truncated: it ends in the middle of the state. The run
                it came from was probably killed while the checkpoint was being
                written; use the previous checkpoint instead.

            """))
        end
    end
end

function _read_checkpoint!(io::IO, sim, path::AbstractString)
    magic = read(io, length(_CHECKPOINT_MAGIC))
    magic == _CHECKPOINT_MAGIC || throw(ArgumentError("$path is not an SBM checkpoint file."))
    version = _rd(io, Int32)
    version == _CHECKPOINT_VERSION || throw(ArgumentError(
        "$path is a version $version checkpoint; this is version $(_CHECKPOINT_VERSION)."
    ))
    kind = _rd(io, Int32)
    kind == _checkpoint_kind(sim) || throw(ArgumentError("""\n
        $path was written by a $(_sampler_name(kind)) simulation, but it is being
        read into a $(_sampler_name(_checkpoint_kind(sim))) one.

    """))
    replicas, temperatures, nexchange = _checkpoint_parts(sim)
    nrep = _rd(io, Int64)
    nrep == length(replicas) || throw(ArgumentError("""\n
        $path holds $nrep replicas, but this simulation has $(length(replicas)).

    """))
    n = _rd(io, Int64)
    n == natoms(first(replicas).top) || throw(ArgumentError("""\n
        $path holds $n beads, but this topology has $(natoms(first(replicas).top)).

    """))
    sweep = _rd(io, Int64)
    parity = _rd(io, Int64)
    nex = _rd(io, Int64)
    nex == nexchange || throw(ArgumentError("""\n
        $path was written with $nex sweeps between exchange attempts, but this
        simulation uses $nexchange.

    """))
    hascosolvent = _rd(io, Int64)
    hascosolvent == _hascosolvent(first(replicas)) || throw(ArgumentError("""\n
        $path was written $(hascosolvent == 1 ? "with" : "without") a cosolvent,
        but this simulation has $(hascosolvent == 1 ? "none" : "one").

    """))
    for (i, T) in enumerate(temperatures)
        Tfile = _rd(io, Float64)
        Tfile ≈ T || throw(ArgumentError("""\n
            Replica $i is at temperature $T, but $path has it at $Tfile. The
            temperature ladder must be the same as the one that was checkpointed.

        """))
    end
    if sim isa SBMReplicaExchange
        _rd!(io, sim.nattempts)
        _rd!(io, sim.naccepted)
        _rd!(io, sim.walker)
        _rd_rng!(io, sim.rng)
    end
    for replica in replicas
        _rd_replica!(io, replica)
    end
    # the end marker is the only evidence that the file was written completely
    tail = read(io, length(_CHECKPOINT_MAGIC))
    tail == _CHECKPOINT_MAGIC || throw(ArgumentError("""\n
        $path is truncated: it is missing its end marker. The run it came from
        was probably killed while the checkpoint was being written; use the
        previous checkpoint instead.

    """))
    return (; sweep=Int(sweep), parity=Int(parity))
end

@testitem "SBM checkpointing" begin
    using MolSimToolkit.StructureBasedModels: sweep!, step!
    using MolSimToolkit
    using MolSimToolkit.StructureBasedModels: total_energy, attempt_exchanges!,
        temperature_ladder, propagate!, write_checkpoint, read_checkpoint!
    using PDBTools
    using LazyArtifacts
    using StaticArrays: SVector

    ats = read_pdb(PDBTools.test_file("1MJC_native.pdb"), "protein")
    top = StructureBasedModel(ats)
    x0 = [SVector{3,Float64}(position(at)) for at in ats if name(at) == "CA"]
    dir = mktempdir()

    # --- a single Monte-Carlo simulation: stopping and restarting is the same
    # --- as never having stopped
    whole = SBMSimulation(top, x0; temperature=150.0, seed=7)
    sweep!(whole, 400)

    piece = SBMSimulation(top, x0; temperature=150.0, seed=7)
    sweep!(piece, 150)
    file = joinpath(dir, "mc.ckp")
    write_checkpoint(file, piece; sweep=150)
    # a fresh object, built the same way, that knows nothing of the run
    restored = SBMSimulation(top, x0; temperature=150.0, seed=7)
    info = read_checkpoint!(restored, file)
    @test info.sweep == 150
    @test info.parity == 0
    @test restored.x == piece.x
    @test restored.energy == piece.energy
    @test restored.displacement == piece.displacement
    @test restored.nattempts == piece.nattempts
    sweep!(restored, 250)
    @test restored.x == whole.x                 # bit-identical trajectory
    @test restored.energy ≈ total_energy(restored)
    @test restored.nattempts == whole.nattempts

    # --- replica exchange, with the move sizes adapted during an equilibration
    # --- so that the restored state is not the one a fresh object would have
    temperatures = temperature_ladder(140, 170, 4)
    mkremd() = SBMReplicaExchange(top, x0, temperatures; nexchange=5, parallel=false, seed=11)
    ref = mkremd()
    simulate!(ref; nsweeps=200, nequil=100, save_positions=50)
    run = mkremd()
    simulate!(run; nsweeps=200, nequil=100, save_positions=50)
    rfile = joinpath(dir, "remd.ckp")
    write_checkpoint(rfile, run; sweep=200, parity=1)

    back = mkremd()
    @test back.replicas[1].displacement != run.replicas[1].displacement  # not yet adapted
    info = read_checkpoint!(back, rfile)
    @test info == (sweep=200, parity=1)
    @test back.nattempts == run.nattempts
    @test back.naccepted == run.naccepted
    for (a, b) in zip(back.replicas, run.replicas)
        @test a.x == b.x
        @test a.energy == b.energy
        @test a.displacement == b.displacement && a.rotation == b.rotation
        @test a.energy ≈ total_energy(a)
    end
    # continuing from the checkpoint reproduces the uninterrupted run
    for remd in (ref, back)
        for block in 1:10
            for r in remd.replicas
                propagate!(r, 5)
            end
            attempt_exchanges!(remd, block % 2)
        end
    end
    for (a, b) in zip(back.replicas, ref.replicas)
        @test a.x == b.x
        @test a.energy == b.energy
    end
    @test back.nattempts == ref.nattempts && back.naccepted == ref.naccepted

    # --- a cosolvent: the burial coordinates are recomputed, not stored
    cos_sim = SBMSimulation(top, x0; temperature=150.0, seed=3,
        cosolvent=SBMCosolvent("urea"; concentration=2.0))
    sweep!(cos_sim, 200)
    cfile = joinpath(dir, "cos.ckp")
    write_checkpoint(cfile, cos_sim; sweep=200)
    cos_back = SBMSimulation(top, x0; temperature=150.0, seed=3,
        cosolvent=SBMCosolvent("urea"; concentration=2.0))
    read_checkpoint!(cos_back, cfile)
    @test cos_back.x == cos_sim.x
    @test cos_back.cosolvent.energy ≈ cos_sim.cosolvent.energy
    @test cos_back.energy ≈ total_energy(cos_back)
    sweep!(cos_sim, 100); sweep!(cos_back, 100)
    @test cos_back.x == cos_sim.x

    # --- dynamics: the velocities have to survive too
    dyn = SBMDynamics(top, x0; temperature=150.0, seed=5)
    step!(dyn, 300)
    dfile = joinpath(dir, "md.ckp")
    write_checkpoint(dfile, dyn; sweep=300)
    dyn_back = SBMDynamics(top, x0; temperature=150.0, seed=5)
    read_checkpoint!(dyn_back, dfile)
    @test dyn_back.x == dyn.x
    @test dyn_back.v == dyn.v
    @test dyn_back.nsteps == dyn.nsteps
    step!(dyn, 100); step!(dyn_back, 100)
    @test dyn_back.x == dyn.x

    # --- simulate! writes checkpoints and resumes from them: a run split in
    # --- two is the same as the run done in one go
    sfile = joinpath(dir, "sim.ckp")
    full = mkremd()
    tfull = simulate!(full; nsweeps=400, nequil=100, save_positions=50)
    first_half = mkremd()
    simulate!(first_half; nsweeps=200, nequil=100, save_positions=50,
        checkpoint=sfile, checkpoint_every=50)
    second_half = mkremd()
    thalf = simulate!(second_half; nsweeps=400, nequil=100, save_positions=50,
        checkpoint=sfile, restart=true)
    for (a, b) in zip(second_half.replicas, full.replicas)
        @test a.x == b.x
        @test a.energy == b.energy
    end
    @test second_half.nattempts == full.nattempts
    # the restarted run holds only what it sampled itself: sweeps 250 to 400
    @test length(first(thalf)) == 4
    @test length(first(tfull)) == 8
    @test sbm_trajectory(first(thalf)).sweep == [250, 300, 350, 400]
    # restarting a run that already reached nsweeps has nothing left to sample
    done = mkremd()
    @test_throws ArgumentError simulate!(done; nsweeps=400, nequil=100, checkpoint=sfile, restart=true)
    # nor does one whose remaining sweeps reach no sample, which is found out
    # before running them
    @test_throws ArgumentError simulate!(mkremd(); nsweeps=420, save_positions=50, checkpoint=sfile, restart=true)
    # the frames of the first part are not written over by the next ones: each
    # restart goes to a name of its own, and the same call serves all of them
    tfile = joinpath(dir, "run.dcd")
    cfile2 = joinpath(dir, "run.ckp")
    for nsweeps in (100, 200, 300)
        simulate!(mkremd(); nsweeps, save_positions=50, checkpoint=cfile2, restart=true, trajectory_file=tfile)
    end
    sweeps(name) = sbm_trajectory(Simulation(top, joinpath(dir, name))).sweep
    @test sweeps("run_1.dcd") == [50, 100]
    @test sweeps("run_restart1_1.dcd") == [150, 200]
    @test sweeps("run_restart2_4.dcd") == [250, 300]
    # a name that is free is used as given
    simulate!(mkremd(); nsweeps=400, save_positions=50,
        checkpoint=cfile2, restart=true, trajectory_file=joinpath(dir, "other.dcd"))
    @test sweeps("other_1.dcd") == [350, 400]
    # restarting from a file that is not there yet starts from the beginning
    fresh = mkremd()
    simulate!(fresh; nsweeps=400, nequil=100, save_positions=50,
        checkpoint=joinpath(dir, "absent.ckp"), restart=true)
    for (a, b) in zip(fresh.replicas, full.replicas)
        @test a.x == b.x
    end
    @test_throws ArgumentError simulate!(mkremd(); nsweeps=10, save_positions=10, restart=true)
    @test_throws ArgumentError simulate!(mkremd(); nsweeps=10, save_positions=10, checkpoint=sfile, checkpoint_every=-1)

    # --- mismatches are caught instead of corrupting the run
    @test_throws ArgumentError read_checkpoint!(SBMDynamics(top, x0), file)
    @test_throws ArgumentError read_checkpoint!(mkremd(), file)
    @test_throws ArgumentError read_checkpoint!(
        SBMSimulation(top, x0; temperature=150.0,
            cosolvent=SBMCosolvent("urea"; concentration=2.0)), file)
    other = SBMReplicaExchange(top, x0, temperature_ladder(140, 175, 4); nexchange=5, parallel=false)
    @test_throws ArgumentError read_checkpoint!(other, rfile)
    @test_throws ArgumentError read_checkpoint!(restored, joinpath(dir, "missing.ckp"))

    # --- a truncated file is rejected rather than half-read, whether what is
    # --- missing is only the end marker or part of the state as well
    whole_file = read(file)
    for ncut in (8, 16, length(whole_file) ÷ 2)
        cut = joinpath(dir, "cut$ncut.ckp")
        write(cut, whole_file[1:end-ncut])
        @test_throws ArgumentError read_checkpoint!(SBMSimulation(top, x0; temperature=150.0), cut)
    end
    # a failed write leaves the previous checkpoint untouched
    before = read(file)
    @test_throws ArgumentError write_checkpoint(joinpath(dir, "nodir", "x.ckp"), piece)
    @test read(file) == before
    @test isempty(filter(f -> startswith(f, "jl_"), readdir(dir)))  # no temporary left behind
    # and a write that fails while it is being written leaves none either: the
    # checkpoint is built in a temporary file and moved into place only once
    @test_throws InexactError write_checkpoint(file, piece; sweep=big(2)^63)
    @test read(file) == before
    @test isempty(filter(f -> startswith(f, "jl_"), readdir(dir)))
end
