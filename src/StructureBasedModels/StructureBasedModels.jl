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
import PDBTools
import CellListMap
import Random

using StaticArrays: SVector, SMatrix, @SMatrix
using LinearAlgebra: norm, dot, cross, I
using OrderedCollections: OrderedDict
using Printf: @printf, @sprintf
using TestItems: @testitem
using ProgressMeter: Progress, next!

# The model is the entry point: SBMBond, SBMAngle, SBMDihedral and SBMContact
# are storage inside it and are never built by hand, and `contact_form` is a
# keyword of its constructor.
export StructureBasedModel, native_contacts
export read_smog_topology, write_smog_topology, read_gro, write_gro
export energy, energy_components, fraction_of_native_contacts, radius_of_gyration
export forces, forces!
export SBMSimulation, SBMTrajectory, simulate!, sweep!, acceptance_ratio
export SBMDynamics, step!, kinetic_energy, instantaneous_temperature
export SBMReplicaExchange, temperature_ladder, exchange_ratio
export exchange_matrix, replica_path, occupancy_matrix
export write_checkpoint, read_checkpoint!
export sbm_gpu_batch, gpu_available, resync!
export SBMAccessibility, SBMAccessibilityParameters, SBMCosolvent
export accessible_areas, virtual_cb, fit_accessibility, all_atom_areas

include("./topology.jl")
include("./smog.jl")
include("./native_contacts.jl")
include("./energy.jl")
include("./montecarlo.jl")
include("./accessibility.jl")
include("./forces.jl")
include("./dynamics.jl")
include("./replica_exchange.jl")
include("./checkpoint.jl")
include("./gpu.jl")

end # module StructureBasedModels
