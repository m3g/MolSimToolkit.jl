"""
    StructureBasedModels

Simulation of structure-based (Gō-like) models of proteins: generation of the
model from a native structure, Monte-Carlo and replica-exchange sampling, and
cosolvent (osmolyte) effects through a coarse-grained accessibility
approximation to the Tanford transfer model.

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

using StaticArrays: SVector
using LinearAlgebra: norm, dot, cross
using OrderedCollections: OrderedDict
using Printf: @printf, @sprintf
using TestItems: @testitem
using ProgressMeter: Progress, next!

export SBMTopology, SBMBond, SBMAngle, SBMDihedral, SBMContact
export sbm_topology, native_contacts
export read_smog_topology, write_smog_topology, read_gro, write_gro
export energy, energy_components, fraction_of_native_contacts, radius_of_gyration
export SBMSimulation, SBMTrajectory, simulate!, sweep!, acceptance_ratio
export SBMReplicaExchange, temperature_ladder, exchange_ratio
export SBMAccessibility, SBMAccessibilityParameters, SBMCosolvent
export accessible_areas, virtual_cb, fit_accessibility, all_atom_areas

include("./topology.jl")
include("./smog.jl")
include("./native_contacts.jl")
include("./energy.jl")
include("./montecarlo.jl")
include("./accessibility.jl")
include("./replica_exchange.jl")

end # module StructureBasedModels
