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

"""
    sbm_gpu_batch(remds; precision=Float32, threads_per_block=32)

Builds a batched GPU sampler from a vector of [`SBMReplicaExchange`](@ref)
objects that share a single [`StructureBasedModel`](@ref), typically one per cosolvent
condition. Requires CUDA.jl to be loaded and a functional device.

Every replica of every ladder becomes one CUDA thread block, and all of them
advance their own Markov chain in a single kernel, so the whole campaign runs in
one process on one device. The replicas may differ in temperature, in cosolvent
identity and concentration, and in starting configuration; they may not differ
in topology.

`precision` is the type used for the Monte-Carlo inner loop. `Float32` is the
reason to use a GPU at all: consumer cards run double precision at 1/64 of the
single-precision rate, and in `Float64` a batched kernel is *slower* than a
many-core CPU on a model this small. Accuracy is not left to chance -- see
[`resync!`](@ref): the running energy and the burial coordinates are recomputed
exactly, in `Float64`, before every exchange attempt, so single-precision error
can accumulate over at most `nexchange` sweeps.

`threads_per_block` should be left at its default: one warp needs no barrier,
and the kernel is barrier-bound, so 32 measures faster than 64, 128 or 256.

`simulate!` on the result takes the same arguments as it does on an
[`SBMReplicaExchange`](@ref), plus `resync_every`, the number of exchange
intervals between exact recomputations (default 1, i.e. every exchange).

## Example

```julia
using MolSimToolkit, CUDA

remds = [SBMReplicaExchange(top, x0, ladder; cosolvent=c) for c in conditions]
batch = sbm_gpu_batch(remds)
trajs = simulate!(batch; nsweeps=10^6, nequil=10^5, nsample=200)
```

On return the final state of every replica is written back into the
`SBMSimulation` objects of `remds`, so [`write_checkpoint`](@ref) and every
analysis function work unchanged on a run that was produced on the GPU.

"""
function sbm_gpu_batch(args...; kargs...)
    throw(ArgumentError("""\n
        sbm_gpu_batch requires CUDA.jl. Load it first:

            using CUDA, MolSimToolkit

        and check that `CUDA.functional()` returns true.

    """))
end

"""
    resync!(batch)

Recomputes, exactly and in `Float64`, the virtual Cβ positions, the burial
coordinates and the total energy of every replica of a GPU `batch` from its
current coordinates, and stores them back in the batch's working precision.

[`simulate!`](@ref) calls this before every exchange attempt, which is what
bounds the single-precision error of the Monte-Carlo inner loop: the running
quantities are never carried for more than `nexchange` sweeps. It costs a small
fraction of one exchange interval, so there is no reason to call it less often.

"""
function resync! end

#
# Filled in by the extension's `__init__`. A `Ref` rather than a method the
# extension adds, because redefining a method that the package itself defines is
# not allowed while the extension precompiles.
#
const _gpu_functional = Ref{Any}(nothing)

"""
    gpu_available()

Returns `true` if a GPU batch can be built: CUDA.jl is loaded and
`CUDA.functional()`.

"""
gpu_available() = _gpu_functional[] === nothing ? false : _gpu_functional[]()::Bool

@testitem "SBM GPU entry points" begin
    using MolSimToolkit
    # `gpu_available` must answer without CUDA, not throw
    @test gpu_available() isa Bool
    if !gpu_available()
        # and the entry point must say what is missing rather than fail obscurely
        @test_throws ArgumentError sbm_gpu_batch(nothing)
        @test_throws ArgumentError sbm_gpu_batch([1, 2, 3]; precision=Float32)
    end
end
