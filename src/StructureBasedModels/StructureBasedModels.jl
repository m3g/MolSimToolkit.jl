"""
    StructureBasedModels

Simulation of structure-based (Gō-like) models of proteins: generation of the
model from a native structure, Monte-Carlo and Langevin-dynamics sampling with
replica exchange, and cosolvent (osmolyte) effects through a coarse-grained
accessibility approximation to the Tanford transfer model.

Internally, lengths are in Å, energies in kJ/mol and angles in radians. The
contact energy scale of the SMOG Cα model, ε = 1 kJ/mol, is preserved, so the
reduced temperatures of the structure-based model literature (T ≈ 100-130 K
with the Boltzmann constant in kJ/mol/K) are recovered.

"""
module StructureBasedModels

import ..MolSimToolkit
import ..MolSimToolkit: radius_of_gyration
using ..MolSimToolkit: native_contacts, reconstruct_structure!, _pairs_within, _unwrapped, _fixed_unitcell
import PDBTools
import CellListMap
import Chemfiles
import TOML
import Random

using StaticArrays: SVector, SMatrix, @SMatrix
using LinearAlgebra: norm, dot, cross, I
using OrderedCollections: OrderedDict
using Printf: @printf, @sprintf
using TestItems: @testitem
using ProgressMeter: Progress, next!

# What a user of this module does: build a model, build a simulation of it,
# run it, read the trajectories. Everything that only the implementation or a
# development script needs -- the energy and force kernels, the move and step
# primitives, the checkpoint readers and writers, the GPU batch, the
# coarse-grained accessibility internals -- is reachable as
# `StructureBasedModels.name` and is not exported.
export StructureBasedModel
export fraction_of_native_contacts
export SBMSimulation, SBMTrajectory, simulate!, acceptance_ratio
export SBMDynamics
export SBMReplicaExchange, exchange_ratio
export exchange_matrix, replica_path, occupancy_matrix
export SBMAccessibility, SBMAccessibilityParameters, SBMCosolvent

include("./topology.jl")
include("./GromacsInterface.jl")
include("./construction.jl")
include("./energy.jl")
include("./sampler.jl")
include("./montecarlo.jl")
include("./accessibility.jl")
include("./trajectory.jl")
include("./forces.jl")
include("./dynamics.jl")
include("./replica_exchange.jl")
include("./checkpoint.jl")
include("./gpu.jl")
include("./analysis.jl")
include("./save.jl")

end # module StructureBasedModels
