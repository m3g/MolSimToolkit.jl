#
# Host-side entry points of the batched GPU sampler. The implementation lives in
# the `StructureBasedModelsCUDA` package extension and is loaded with CUDA.jl;
# without it, these throw a message that says what to do.
#
# Why a batch rather than a device flag on `SBMReplicaExchange`: a 69-bead model
# uses about 1.5% of a modern GPU, so one replica per kernel launch is pure
# launch latency. The win comes from advancing *every* replica of *every*
# condition in a single kernel, one thread block each. A batch is therefore the
# natural unit: it owns the replicas of several `SBMReplicaExchange` objects at
# once, which must all share one topology.
#
# The user-facing form of this is `simulate!(remds; gpu=true)`: the batch, its
# size and the device query are all internal.
#

#
# Filled in by the extension's `__init__`. A `Ref` rather than a method the
# extension adds, because redefining a method that the package itself defines is
# not allowed while the extension precompiles.
#
const _gpu_functional = Ref{Any}(nothing)

#
# Internal. `true` if a GPU batch can be built: CUDA.jl is loaded and
# `CUDA.functional()`. Answers `false` rather than throwing when CUDA.jl is
# absent, so it can be used in a condition; `_gpu_require()` is what turns a
# request for the GPU into an error that says which of the two is missing.
#
gpu_available() = _gpu_functional[] === nothing ? false : _gpu_functional[]()::Bool

#
# Internal. Throws if a GPU run was asked for and cannot be given, telling the
# two failures apart: CUDA.jl not loaded is a missing `using`, while a loaded
# CUDA.jl that is not functional is a driver or device problem. Conflating them
# sends the user to fix the wrong thing.
#
function _gpu_require()
    if _gpu_functional[] === nothing
        throw(ArgumentError("""\n
            A GPU run was requested (`gpu=true`), but CUDA.jl is not loaded.
            Load it before MolSimToolkit, or in the same session:

                using CUDA, MolSimToolkit

            With `gpu=false` (the default) the same run goes to the CPU sampler.

        """))
    elseif !(_gpu_functional[]()::Bool)
        throw(ArgumentError("""\n
            A GPU run was requested (`gpu=true`) and CUDA.jl is loaded, but
            `CUDA.functional()` returned false: no usable device was found.
            Check `CUDA.versioninfo()` for the driver and the device.

            With `gpu=false` (the default) the same run goes to the CPU sampler.

        """))
    end
    return nothing
end

#
# Internal. How a campaign maps onto the device. Built by the extension, which
# is where the CUDA attributes are; printed here, which is where the reader of
# the report is. `ladders_per_batch` is the only field `simulate!` acts on --
# the rest exists to be shown, because the question "is this campaign the right
# size for this GPU?" is answerable only with numbers.
#
struct SBMGPUPlan
    device::String
    nsm::Int
    nladders::Int
    nreplicas::Int
    nblocks::Int
    nthreads::Int
    shmem::Int
    blocks_per_sm::Int
    ladders_per_batch::Int
    nbatches::Int
    batch_bytes::Int
    free_bytes::Int
    total_bytes::Int
end

# resident blocks the device can hold at once: one full wave
_resident_capacity(p::SBMGPUPlan) = p.nsm * p.blocks_per_sm

# Blocks of one kernel launch. A batch is the unit of work the device sees:
# when the campaign is split, the batches run one after another, so the wave
# arithmetic is about the batch and not about the campaign.
_blocks_per_batch(p::SBMGPUPlan) = p.ladders_per_batch * p.nreplicas

_mib(b) = @sprintf("%.1f MiB", b / 1024^2)

#
# Ladder counts that end on a full wave. The device runs `capacity` blocks at a
# time, so a campaign of `nblocks` blocks takes `ceil(nblocks/capacity)` waves
# however full the last one is: 1.01 waves costs the same as 2.00. The useful
# number is therefore not "how many blocks fit" but "how many ladders end on a
# wave boundary", which is what this returns, below and above the current size.
#
function _wave_advice(p::SBMGPUPlan)
    cap = _resident_capacity(p)
    per_wave = cap / p.nreplicas
    k = max(1, ceil(Int, _blocks_per_batch(p) / cap))
    below = fld(k * cap, p.nreplicas)
    above = fld((k + 1) * cap, p.nreplicas)
    return (below=below, above=above, per_wave=per_wave)
end

function Base.show(io::IO, ::MIME"text/plain", p::SBMGPUPlan)
    cap = _resident_capacity(p)
    waves = _blocks_per_batch(p) / cap
    nwaves = ceil(Int, waves)
    tail = waves - (nwaves - 1)
    each = p.nbatches == 1 ? "this runs" : "each batch runs"
    print(io, chomp("""
    GPU plan: $(p.nladders) ladders x $(p.nreplicas) replicas = $(p.nblocks) blocks of $(p.nthreads) threads
        device: $(p.device), $(p.nsm) SMs, $(_mib(p.free_bytes)) free of $(_mib(p.total_bytes))
        shared memory: $(p.shmem) B per block, so $(p.blocks_per_sm) blocks fit per SM
        resident capacity: $cap blocks, so $each in $nwaves wave$(nwaves == 1 ? "" : "s"), the last $(@sprintf("%.0f%%", 100tail)) full
        batches: $(p.nbatches) of $(p.ladders_per_batch) ladder$(p.ladders_per_batch == 1 ? "" : "s"), $(_mib(p.batch_bytes)) on the device
    """))
end

# A campaign that ends on a mostly empty wave is the wrong size, and says so
function _warn_partial_wave(p::SBMGPUPlan)
    waves = _blocks_per_batch(p) / _resident_capacity(p)
    nwaves = ceil(Int, waves)
    tail = waves - (nwaves - 1)
    # A wave is paid for whether or not it is full, so a campaign is the wrong
    # size when its last wave is mostly empty -- which is how 50 ladders came
    # out 15% faster per replica-sweep than 40 on a 4060 Ti.
    if tail < 0.8
        a = _wave_advice(p)
        @warn chomp("""
        The last of $(p.nbatches == 1 ? "this campaign's" : "each batch's") $nwaves wave$(nwaves == 1 ? "" : "s") is only $(@sprintf("%.0f%%", 100tail)) full, and a
        wave costs the same whether it is full or not: $(a.below) ladders would run in the
        same wall time as these $(p.ladders_per_batch), and $(a.above) in one more wave. This device holds
        $(@sprintf("%.1f", a.per_wave)) ladders of $(p.nreplicas) replicas per wave.
        """)
    end
    return nothing
end

#
# Internal. Built by the extension, which knows the device.
#
function _gpu_plan end

#
# Internal. The batched sampler itself. `simulate!(remds; gpu=true)` builds it,
# runs it and writes back; there is no reason for a user to hold one.
#
function sbm_gpu_batch(args...; kargs...)
    _gpu_require()
    throw(ArgumentError("sbm_gpu_batch: no method for these arguments."))
end

#
# Internal. Recomputes, exactly and in Float64, the virtual Cβ positions, the
# burial coordinates and the total energy of every replica of a GPU batch from
# its current coordinates, and stores them back in the batch's working
# precision. `simulate!` calls it before every exchange attempt, which is what
# bounds the single-precision error of the Monte-Carlo inner loop: the running
# quantities are never carried for more than `nexchange` sweeps.
#
function resync! end

"""
    simulate!(remds::AbstractVector{<:SBMReplicaExchange}; gpu=false, kargs...)

Runs a whole campaign: several replica-exchange simulations of one
[`StructureBasedModel`](@ref), typically one ladder per cosolvent condition.
Returns a vector of vectors of [`Simulation`](@ref), one inner vector per
ladder, in the order of `remds`, exactly as the single-ladder [`simulate!`](@ref)
returns one vector.

The keyword arguments of the single-ladder [`simulate!`](@ref) are accepted and
apply to all of them, except the checkpointing ones: a checkpoint is the state of
one ladder, so a campaign to be checkpointed is a loop over its ladders, each
with a file of its own. `trajectory_file` is one name for the whole campaign: the
title of each ladder and the index of each rung are added to it, so `"scan.dcd"`
writes `scan_urea4_01.dcd` and the rest, and one name settles where a campaign of
any size goes. The titles must then be all different.

## `gpu=true`

With `gpu=true` the whole campaign runs on one CUDA device in a single kernel:
every replica of every ladder is one thread block, and all of them advance
their own Markov chain at once. This needs CUDA.jl to be loaded.

*The vector is the unit of work on purpose.* One ladder of 24 replicas of a
69-bead model leaves a modern GPU about 98% idle, so `gpu=true` on a single
`SBMReplicaExchange` is not offered: there is nothing to gain. What makes the
device worth using is having many conditions to run at once, which is exactly
the shape of a cosolvent campaign.

The size of the batch is not something to get right by hand. It is chosen from
the device: the ladders are split into as few batches as fit in device memory,
and each batch is run in turn. With `verbose=true` (the default when `gpu=true`)
the plan is printed before the run -- blocks, resident capacity of the device,
memory -- and a campaign too small to fill the device says so, with the number
of ladders that would fill it. Growing the campaign to that size is nearly free:
in our tests 40 ladders of 24 replicas ran at 8.53 µs per replica-sweep and 50
ladders at 7.28 µs, 15% *better* for 25% more work, because the smaller one was
not saturating the device.

Two further keyword arguments are accepted with `gpu=true`:

- `precision`: the type of the Monte-Carlo inner loop (default: `Float32`).
  `Float32` is the reason to use a GPU at all: consumer cards run double
  precision at 1/64 of the single-precision rate. Accuracy is not left to
  chance -- the running energy and the burial coordinates are recomputed
  exactly, in `Float64`, before every exchange attempt.
- `resync_every`: exchange intervals between those exact recomputations
  (default: 1, i.e. every exchange).

On return the final state of every replica is written back into the
`SBMSimulation` objects of `remds`, so a checkpoint and every analysis function
work unchanged on a run that was produced on the GPU.

## Example

```julia
using MolSimToolkit, CUDA, PDBTools, StaticArrays

atoms = read_pdb("native.pdb", "protein")
model = StructureBasedModel(atoms)
x = [SVector{3,Float64}(position(at)) for at in atoms if PDBTools.name(at) == "CA"]
ladder = range(120, 150; length=24)

remds = [
    SBMReplicaExchange(model, x, ladder; title="urea\$c", cosolvent=SBMCosolvent("urea" => c))
    for c in 0.0:0.5:8.0
]

trajectories = simulate!(remds; gpu=true, nsweeps=10^6, nequil=10^5, save_positions=200)
```

"""
function simulate!(
    remds::AbstractVector{<:SBMReplicaExchange};
    gpu::Bool=false,
    verbose::Bool=gpu,
    precision::Type=Float32,
    threads_per_block::Integer=32,
    resync_every::Integer=1,
    memory_fraction::Real=0.5,
    trajectory_file::Union{Nothing,AbstractString}=nothing,
    checkpoint=nothing,
    restart::Bool=false,
    kargs...
)
    isempty(remds) && throw(ArgumentError("Got an empty vector of replica-exchange objects."))
    isnothing(checkpoint) && !restart || throw(ArgumentError("""\n
        A campaign cannot be checkpointed: the checkpoint is the state of one ladder.
        Run the ladders one by one, each with a `checkpoint` file of its own.

    """))
    # one stem per ladder, tagged with its title, so that the ladders of a
    # campaign do not write over one another
    stems = _ladder_files(trajectory_file, remds)
    if !gpu
        return [simulate!(remd; trajectory_file=stem, kargs...) for (remd, stem) in zip(remds, stems)]
    end
    _gpu_require()
    plan = _gpu_plan(remds; precision, threads_per_block, memory_fraction)
    if verbose
        show(stdout, MIME"text/plain"(), plan)
        println()
        _warn_partial_wave(plan)
    end
    trajectories = Vector{Vector{MolSimToolkit.Simulation{SBMReplicaExchangeType}}}(undef, length(remds))
    for first_ladder in 1:plan.ladders_per_batch:length(remds)
        last_ladder = min(first_ladder + plan.ladders_per_batch - 1, length(remds))
        group = @view remds[first_ladder:last_ladder]
        batch = sbm_gpu_batch(group; precision, threads_per_block)
        trajectories[first_ladder:last_ladder] = simulate!(
            batch; resync_every, trajectory_files=stems[first_ladder:last_ladder], kargs...
        )
    end
    return trajectories
end

@testitem "SBM GPU entry points" begin
    using MolSimToolkit
    using MolSimToolkit.StructureBasedModels: gpu_available, _gpu_require, sbm_gpu_batch
    # `gpu_available` must answer without CUDA, not throw
    @test gpu_available() isa Bool
    if !gpu_available()
        # and a request for the GPU must say what is missing rather than fail
        # obscurely, telling "CUDA.jl not loaded" from "no functional device"
        @test_throws ArgumentError _gpu_require()
        msg = try
            _gpu_require()
        catch e
            sprint(showerror, e)
        end
        @test occursin("CUDA.jl is not loaded", msg) || occursin("returned false", msg)
        @test_throws ArgumentError sbm_gpu_batch(nothing)
    end
    # the vector form must reject an empty campaign whatever the device
    @test_throws ArgumentError simulate!(MolSimToolkit.SBMReplicaExchange[]; gpu=false)

    # and with `gpu=false` it is the loop over the ladders, on any machine
    using PDBTools
    using LazyArtifacts
    using StaticArrays: SVector
    using MolSimToolkit.StructureBasedModels: temperature_ladder
    ats = read_pdb(PDBTools.test_file("1MJC_native.pdb"), "protein")
    top = StructureBasedModel(ats)
    x = [SVector{3,Float64}(position(at)) for at in ats if name(at) == "CA"]
    remds = [
        SBMReplicaExchange(top, x, temperature_ladder(140.0, 160.0, 2);
            nexchange=10, parallel=false, seed=s)
        for s in 1:2
    ]
    trajs = simulate!(remds; gpu=false, nsweeps=200, nequil=100, save_positions=50)
    @test length(trajs) == 2
    @test all(t -> length(t) == 2, trajs)

    # The plan is printed on the host, so it must be readable without a device.
    # A campaign that ends on a full wave is reported and left alone;
    using MolSimToolkit.StructureBasedModels: SBMGPUPlan, _resident_capacity,
        _wave_advice, _blocks_per_batch, _warn_partial_wave
    full = SBMGPUPlan("test device", 34, 17, 8, 136, 32, 4096, 2, 17, 1, 10^8, 10^9, 8 * 10^9)
    @test _resident_capacity(full) == 68
    @test _blocks_per_batch(full) == 136
    report = sprint(show, MIME"text/plain"(), full)
    @test occursin("17 ladders x 8 replicas = 136 blocks", report)
    @test occursin("resident capacity: 68 blocks, so this runs in 2 waves", report)
    @test occursin("MiB", report)
    # one that ends on a nearly empty wave warns, and says what would fill it
    thin = SBMGPUPlan("test device", 34, 3, 24, 72, 32, 4096, 2, 3, 1, 10^8, 10^9, 8 * 10^9)
    advice = _wave_advice(thin)
    @test advice.below == 5   # 5 ladders of 24 cost the same 2 waves as these 3
    @test advice.above == 8
    @test advice.per_wave ≈ 68 / 24
    @test_logs (:warn,) _warn_partial_wave(thin)
    @test_logs _warn_partial_wave(full)

    # one checkpoint file cannot hold the state of several ladders
    @test_throws ArgumentError simulate!(remds; nsweeps=100, checkpoint=tempname())
    @test_throws ArgumentError simulate!(remds; nsweeps=100, restart=true)

    # When the campaign is split, the waves are counted per batch: the device
    # runs one batch at a time, so the whole campaign is never in flight.
    split = SBMGPUPlan("test device", 34, 40, 8, 320, 32, 4096, 2, 10, 4, 10^8, 10^9, 8 * 10^9)
    @test _blocks_per_batch(split) == 80
    sreport = sprint(show, MIME"text/plain"(), split)
    @test occursin("40 ladders x 8 replicas = 320 blocks", sreport)
    @test occursin("so each batch runs in 2 waves", sreport)
    @test occursin("batches: 4 of 10 ladders", sreport)
    @test _wave_advice(split).below == 17   # per batch, not for the campaign
end
