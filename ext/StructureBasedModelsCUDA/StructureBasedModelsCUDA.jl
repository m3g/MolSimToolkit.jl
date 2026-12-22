"""
    StructureBasedModelsCUDA

Batched GPU sampler for the structure-based models of MolSimToolkit: replica
exchange Monte Carlo in which every replica of every condition is one CUDA
thread block, so a whole campaign of small models runs in a single kernel.

Loaded automatically when CUDA.jl is available. The entry point is
`simulate!(remds; gpu=true)`; the batch it builds is internal.

"""
module StructureBasedModelsCUDA

using CUDA: CUDA, CuDynamicSharedArray, blockIdx, threadIdx, blockDim,
    sync_threads, @cuda
using StaticArrays: SVector
using Random: Random

import MolSimToolkit
const SBM = MolSimToolkit.StructureBasedModels

include("pack.jl")
include("kernels.jl")
include("batch.jl")
include("run.jl")

__init__() = (SBM._gpu_functional[] = () -> CUDA.functional())

end # module
