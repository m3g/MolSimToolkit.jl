module MolSimToolkit

import Chemfiles
import PDBTools
import OffsetArrays
import LaTeXStrings # only because Aqua complains: used in the Plotting extensions

# Names and functions shared between different packages (defined in PDBToolsBase) and that
# are extended here
import PDBToolsBase: Atom, 
                     center_of_mass,
                     distances,
                     coordination_number,
                     wrap,
                     rmsd,
                     positions,
                     get_atoms

# These are only used within this package, not extended
using PDBToolsBase: alignment_movements,
                    apply_alignment_transformation!,
                    wrap_to_first,
                    align,
                    align!,
                    dihedral,
                    dihedrals

# The unit cell and structure types of PDBTools (UnitCell is reexported)
using PDBToolsBase: UnitCell, Structure

using TestItems: @testitem
using StaticArrays: FieldVector, SMatrix, MMatrix, MVector, SVector
using LinearAlgebra: norm, cross, dot, diag
using Reexport: @reexport
using ProgressMeter: Progress, next!, @showprogress
import Statistics: mean
using Statistics: std
using Printf: @sprintf, @printf

export Atom
export wrap, wrap_to_first
export distances
export dihedral, dihedrals, average_dihedrals
export align, align!, rmsd, rmsd_matrix
export reconstruct_structure!
export intermittent_correlation
export intermittent_correlation_profile, CorrelationProfile
export residence_time
export occupancy, Occupancy
export mean_square_displacement, self_diffusion_coefficient
export read_namd_pressure_tensor, green_kubo_viscosity
export mean
export bulk_coordination
export coordination_number
export center_of_mass
export dihedral, dihedrals

# PDBTools.hydrogen_bonds is overloaded and reexported here
import PDBTools.hydrogen_bonds
export hydrogen_bonds
export hydrogen_bond_occupancy, HydrogenBondOccupancy, HBond

# PDBTools.sasa_particles is overloaded for the coarse-grained structure-based
# model (see StructureBasedModels) and reexported here, for the same reason
# hydrogen_bonds is: a method added to someone else's function is only usable if
# the function is in scope.
import PDBTools.sasa_particles
export sasa_particles

# Reexported from ProteinSecondaryStructures for convenience
using ProteinSecondaryStructures: dssp_run, stride_run, 
    ss_code, ss_number, ss_name
export dssp_run, stride_run, ss_code, ss_number, ss_name
# SS trajectory functions
export ss_map, ss_mean, ss_heatmap

# Version of the package: used for printing in some places
const version = pkgversion(@__MODULE__)

# Testing module
include("../test/Testing.jl")

# Data structures
include("./datastructures/Frame.jl")
include("./datastructures/PlainCoordinates.jl")
include("./datastructures/Trajectory.jl")
include("./datastructures/Simulation.jl")
include("./datastructures/write_trajectory.jl")

# Structural properties
include("./miscellaneous_functions/distances.jl")
include("./miscellaneous_functions/dihedrals.jl")
include("./miscellaneous_functions/center_of_mass.jl")
include("./miscellaneous_functions/native_contacts.jl")
include("./miscellaneous_functions/radius_of_gyration.jl")
include("./miscellaneous_functions/most_representative_structure.jl")
include("./secondary_structure/secondary_structure.jl")
include("./hydrogen_bonds/hydrogen_bonds.jl")
include("./nmr/karplus.jl")

# Dynamical properties
include("./time_dependent/occupancy.jl")
include("./time_dependent/intermittent_correlation.jl")
include("./time_dependent/self_diffusion.jl")
include("./time_dependent/viscosity.jl")

# Solvation and interactions
include("./miscellaneous_functions/bulk_coordination.jl")
include("./miscellaneous_functions/coordination_number.jl")
include("./transfer_free_energies/transfer_free_energies.jl")

#  Structural alignment
include("./structural_alignment/standard.jl")
include("./structural_alignment/mdlovofit.jl")

# Analysis functions and modules
include("./BlockAverages.jl")
@reexport using .BlockAverages
include("./MolecularMinimumDistances/MolecularMinimumDistances.jl")
@reexport using .MolecularMinimumDistances
include("./gromacs/remd.jl")
include("./Reweighting/Reweighting.jl")
@reexport using .Reweighting
include("./StructureBasedModels/StructureBasedModels.jl")
@reexport using .StructureBasedModels

# Cluster management
include("./Coaraci/Coaraci.jl")

# Structure for plotting styles
struct MolSimStyle end
export MolSimStyle

end
