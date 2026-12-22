MolSimToolkit.jl Changelog
===========================
  
[badge-breaking]: https://img.shields.io/badge/BREAKING-red.svg
[badge-deprecation]: https://img.shields.io/badge/Deprecation-orange.svg
[badge-feature]: https://img.shields.io/badge/Feature-green.svg
[badge-experimental]: https://img.shields.io/badge/Experimental-yellow.svg
[badge-enhancement]: https://img.shields.io/badge/Enhancement-blue.svg
[badge-bugfix]: https://img.shields.io/badge/Bugfix-purple.svg
[badge-fix]: https://img.shields.io/badge/Fix-purple.svg
[badge-info]: https://img.shields.io/badge/Info-gray.svg

Version 3.0.5-DEV
-------------
- ![FEATURE][badge-feature] A `Simulation` has a kind, its first type parameter, on which an analysis can dispatch: `StandardSimulationType` by default, returned by `simulation_kind`.
- ![FEATURE][badge-feature] `PlainCoordinates` holds the frames of a trajectory in memory, and can be given to `Simulation` in place of a trajectory file. A single vector of positions is a trajectory of one frame.
- ![FEATURE][badge-feature] `native_contacts` computes the residue-residue contact map of a structure, with the shadow map or with a distance cutoff. A structure broken by periodic boundary conditions is reconstructed if its `unitcell` is given.
- ![FEATURE][badge-feature] `radius_of_gyration` of frames held in memory (`PlainCoordinates`). Frames with a unit cell are reconstructed first.
- ![FEATURE][badge-feature] `Simulation(atoms, trajectory)` accepts any combination of its inputs: a PDB or mmCIF file or a vector of atoms, with one or more trajectory files or frames in memory.
- ![FEATURE][badge-feature] `save_trajectory` writes the frames of a `Simulation` to a trajectory file.
- ![EXPERIMENTAL][badge-experimental] The interface of `StructureBasedModels` is the construction of a model and the simulation of it. The energy and force kernels, the move and step primitives, the checkpoint reader and writer, the GPU batch and device query, and the coarse-grained accessibility internals are reachable as `StructureBasedModels.name` and documented under Internals, but are not exported: 45 exported names became 17. The fitting of the accessibility parameters against all-atom areas left the package altogether -- it is development code, run once, and ships as supporting information of the work the parameters come from. Langevin dynamics is documented last, after replica exchange: it is the only path to a kinetic quantity, and Monte Carlo with replica exchange is the sampler for everything thermodynamic.
- ![EXPERIMENTAL][badge-experimental] New `StructureBasedModels` submodule, for structure-based (Gō-like) models of proteins. `StructureBasedModel` builds a one-bead-per-residue model from a native structure, with the native contacts determined by `native_contacts` and the contact energy given either by the usual 12-10 form or, with `contact_form=6`, by a 12-6 one. The bonded terms and the contacts are stored in the model and are not built by hand, so the model is the only type of its own that the interface exposes. `fraction_of_native_contacts` evaluates a configuration. Models and configurations are exchanged with SMOG and GROMACS through the `StructureBasedModels.GromacsInterface` submodule, which is deliberately outside the package's interface and carries no API stability guarantee: it is interoperability with two file formats this package does not own. Lengths are in Å and energies in kJ/mol, keeping the SMOG convention of `ε = 1` kJ/mol for the native contacts.
- ![EXPERIMENTAL][badge-experimental] Three samplers for these models: `SBMSimulation` (Metropolis Monte Carlo), `SBMDynamics` (Langevin dynamics with analytic forces, checked against finite differences) and `SBMReplicaExchange` (temperature replica exchange). The length of a run is given in steps for all of them (`nsteps`): one Monte-Carlo step is as many attempted moves as the model has beads. A run returns a `Simulation` whose frames are the sampled configurations, so every analysis of the package applies to it; nothing else is stored, and `total_energy`, `fraction_of_native_contacts`, `radius_of_gyration` and `sasa_particles` recover the observables from the frames. The `title` of a run, its temperature and its model are carried with them. The frames are also written to disk as the run goes with `trajectory_file`, or afterwards with `save_trajectory`, and read back with `Simulation(model, file)`. A run is checkpointed through `simulate!`, with `checkpoint`, `checkpoint_every` and `restart`, which is where the frequency belongs; a checkpoint verifies the number of beads, the temperature ladder, the sampler and the presence of a cosolvent, so a restart cannot silently continue a different simulation. `SBMReplicaExchange(model, x0, tmin, tmax, nreplicas)` builds a geometric temperature ladder from its ends, which is the usual choice; a vector of temperatures sets a custom one.
- ![EXPERIMENTAL][badge-experimental] `simulate!(remds::AbstractVector{<:SBMReplicaExchange}; gpu=true)` runs a whole campaign as a single CUDA kernel, which saturates the GPU with the set of conditions rather than with one ladder at a time: one ladder of a small model leaves a modern GPU about 98% idle, so the vector is the unit of work. The size of the batch is taken from the device rather than from the user -- the ladders are split into as few batches as fit in device memory -- and the plan is printed before the run, with a warning when the campaign does not end on a full wave of resident blocks, since a wave costs the same whether it is full or not. The CPU path is the same call with `gpu=false`. The energies are accumulated in double precision independently of the precision of the coordinates, since the single-precision accumulation drifted beyond the tolerance of the exchange criterion over a production interval.
- ![EXPERIMENTAL][badge-experimental] An exchange of a replica-exchange run moves the configurations between rungs, which keep their temperature, so the identity of a walker was lost at the first swap. `SBMReplicaExchange` now follows it: `walker[i]` is which walker sits at rung `i`, swapped with the configurations and carried through checkpoints, and the history of it is the exchange matrix of the run. `exchange_matrix`, `replica_path` and `occupancy_matrix` read it, in the convention of `remd_data`, `remd_replica_path` and the `probability_matrix` of the Gromacs (H)REMD analysis of this package, except that rungs are counted from 1. The batched GPU run tracks the walkers in the exchange kernel and writes them back with the rest of the state, where the history gains one row per write-back rather than one per attempt. A walker that does not traverse the ladder is a ladder that is not mixing, which acceptance ratios alone do not show.
- ![EXPERIMENTAL][badge-experimental] `SBMAccessibility` estimates the accessible surface area of the backbone and of the side chain of each residue from the Cα trace alone, through the local density of neighbouring beads. The side chain is represented by a virtual Cβ, placed from the positions of the two neighbouring residues, with the offset, the direction and the switching distance measured per residue type. Both burial coordinates count **every** sequence neighbour: what the model estimates is the accessible area of a structure, and an all-atom area is occluded by the `i ± 1` residues whatever reference state the transfer model normalises by. `A_bb` and `A_sc` are amplitudes in Å² -- the area the model gives a residue of that type with no neighbours at all -- fitted along with `n0` and `p`, so the estimator is self-contained: it borrows no reference area from the transfer model's tabulations, and nothing in it has to be revisited if those are revised. The `pertype=false` option is gone with them, its type dependence having come entirely from the reference area it was paired with. `r0_bb` was refitted with the rest, to 4.5 Å: with the neighbours counted it sets how much of the coordinate is a constant pedestal, and carrying over the value that suited the convention which excluded them costs a factor of twenty in the backbone m-value. Against the all-atom areas the change is an improvement everywhere and a large one at the chain termini, which is where the two conventions genuinely differ -- the per-residue backbone error there falls from 33.0 to 20.4 Å², while interior residues go from 6.70 to 6.32 Å² and their bias from +0.41 to +0.04 Å². `PDBTools.sasa_particles` is extended to dispatch on these models, as `PDBTools` already does for `SIRAH`, and returns the per-residue `total`, `backbone` and `sidechain` areas, so a coarse-grained estimate and an all-atom calculation are obtained from one function. Fitted to 1062 CATH domains, the per-type mean absolute deviation from the all-atom areas is 2.9% for the backbone and 2.1% for the side chains, and the m-value of unfolding is reproduced to 0.3% in the backbone channel.
- ![EXPERIMENTAL][badge-experimental] `SBMCosolvent` adds the transfer free energy of the conformation to the Hamiltonian, so that the folding equilibrium can be simulated in a denaturant or in a protecting osmolyte; `transfer_free_energy` evaluates it for a configuration, from the coarse-grained areas and the coefficients of the `PDBTools.Accessibility` transfer model. Any number of `name => molarity` pairs may be given instead of a single cosolvent, which simulates a **mixture** and so allows counteracting or reinforcing cosolvents to be studied. The transfer model is linear in each concentration and additive over components, so a mixture is folded into one effective coefficient per bead when the state is built, and costs nothing at run time. Note that additivity is an assumption of the transfer model and not a result of the simulation: these models cannot test whether real cosolvents add, only what additive energetics imply for the ensemble, which is not itself additive.

Version 3.0.4
-------------
- ![ENHANCEMENT][badge-enhancement] `Coaraci.simulate` distinguishes, in the log file, a task whose command failed from a task whose command exited without errors but which `task_finished` does not recognize as finished. Both were reported as `finished with errors`, which gave no hint that the task script had in fact run to its end, and that what was wrong was the file that marks the task as finished. The new case is reported per task, and counted in the final report of the log file.

Version 3.0.3
-------------
- ![BUGFIX][badge-bugfix] `Coaraci.simulate`: if the command of a task failed (for example, a simulation script returning a nonzero exit status), the node used by the task was never made available again, and the remaining tasks could wait forever for a free node. Now the node is always returned, and the error is reported in the log file.
- ![BUGFIX][badge-bugfix] `Coaraci.simulate`: if a task is finished (`task_finished` returns `true`), but its command does not exit `Coaraci.options.close_delay` seconds (default: 30) later, the connection to the node is closed, the event is reported in the log file, and the node is used for the next tasks. Previously, a process left running in the node (keeping the `ssh` connection open) could hold the node indefinitely, and prevent the remaining tasks from running.

Version 3.0.2
-------------
- ![EXPERIMENTAL][badge-experimental] New `j_couplings` function, computing the ³J(HN,Hα) scalar coupling constants of the residues of a protein or peptide for every frame of a simulation, through a Karplus equation. The coefficients are given as a `KarplusParameters` object, with the sets of the literature collected in `KarplusHNHA`, and user-defined coefficients supported. Glycine residues yield two couplings each, with the branch of the Karplus curve of each Hα assigned from the geometry. The `karplus` function evaluates the equation on its own, for a single torsion angle. `KarplusHNHA` collects nine sets of coefficients: six empirical ones (Pardi 1984, Ludvigsen 1991, Vuister & Bax 1993, Hu & Bax 1997 for both the X-ray and the solution φ angles, and the flavodoxin set) and three static, \"zero-motion\" ones (Brüschweiler & Case 1994, and the two DFT curves of Case et al. 2000). The distinction matters when averaging over a trajectory, since the empirical curves have motional averaging absorbed into their coefficients, and is documented.
- ![BUGFIX][badge-bugfix] `block_average` no longer returns a negative characteristic decay time `tau`. `tau` is obtained with a non-linear fit of a single exponential, started from a random initial guess, and the fit occasionally diverged from it, returning a large negative value for about one call in 250. The fit is now repeated when it returns a non-positive `tau`.

Version 3.0.1
-------------
- ![BUGFIX][badge-bugfix] `Coaraci.simulate` never releases the node that runs the job script (the batch host), which terminated the job, and with it all running tasks, when that node became idle before the others.
- ![BUGFIX][badge-bugfix] `Coaraci.simulate` keeps running if the cluster refuses to release idle nodes: the failure is reported in the log file and the nodes are kept until the end of the job (previously the error terminated the job).
- ![BUGFIX][badge-bugfix] Coaraci with SLURM: the trailing newline of the node list is removed before updating the job, and the `SLURM_NNODES` and `SLURM_JOB_NUM_NODES` environment variables are also updated when nodes are released.
- ![BUGFIX][badge-bugfix] Coaraci with PBS: releasing more than one node at once failed, because the node names were passed to `pbs_release_nodes` as a single argument. The list of nodes is read from `$PBS_NODEFILE` (instead of a fixed spool path), and nodes are no longer released twice.

Version 3.0.0
-------------
- ![INFO][badge-info] Supports OrderedCollections 2.
- ![INFO][badge-info] DocStringExtensions is no longer a dependency. The docstrings of `BlockAverageData` and `BlockDistribution` are written explicitly, now describing all their fields.
- ![BREAKING][badge-breaking] The `PackmolInputCreator` submodule (`SolutionBoxUS`, `SolutionBoxUSC`, `write_packmol_input`, `convert_concentration`, `convert_density_table!`, `density_pure_solvent`, `density_pure_cossolvent`) and the "System setup" documentation page were removed. These system setup tools are now available, extended, in the `Recipes` module of [Packmol.jl](https://m3g.github.io/Packmol.jl/).

Version 2.8.0
-------------
- ![FEATURE][badge-feature] A `Simulation` can be built from multiple trajectory files, which are considered sequential parts of the same simulation: `Simulation(pdb_file, traj_file1, traj_file2, ...)` or `Simulation(pdb_file, [traj_file1, traj_file2, ...])` ([#93](https://github.com/m3g/MolSimToolkit.jl/issues/93)).
- ![FEATURE][badge-feature] A `Simulation` can hold any `AbstractVector` of atoms, such as the `Structure` returned by `read_pdb` in PDBTools 4 (which keeps its unit cell).
- ![FEATURE][badge-feature] `get_atoms(simulation)` returns a `PDBTools.Structure` carrying the unit cell of the current frame, such that it is written by `write_pdb` and used by the PDBTools functions that accept `unitcell=true`.
- ![FEATURE][badge-feature] The new `unitcell` keyword of the `Simulation` constructor sets a fixed unit cell for all frames, overriding that of the trajectory (e.g. for trajectories without unit cell information): `unitcell=true` uses the unit cell of the PDB file, and `unitcell=uc` the given `UnitCell` (other values are converted with `UnitCell(uc)`).
- ![ENHANCEMENT][badge-enhancement] `UnitCell` is the unit cell type of PDBTools (`PDBToolsBase.UnitCell`), such that it no longer conflicts with the one exported by PDBTools. `unitcell(frame)` returns a `UnitCell`, or `nothing` if the frame does not have a unit cell (instead of a cell with the `valid` and `orthorhombic` fields, which were removed). Unit cells are passed as matrices to CellListMap, which requires CellListMap 0.10.7 or later. For non-periodic trajectories, `nothing` is passed as the unit cell to CellListMap, and `reconstruct_structure!` does not modify the coordinates.
- ![INFO][badge-info] The default `model` of `transfer_free_energy(::Simulation, ...)` and `transfer_free_energy_frames` remains `PDBTools.AutonBolen`, while the default of `PDBTools.transfer_free_energy` is `PDBTools.Accessibility` since PDBTools 4.0.1. Set `model` explicitly to compare results of the two packages.
- ![INFO][badge-info] Depends on PDBTools 4, built on [PDBToolsBase.jl](https://github.com/m3g/PDBToolsBase.jl). The shared functions (`center_of_mass`, `distances`, `coordination_number`, `wrap`, `rmsd`, `positions`, `get_atoms`, ...) are those of PDBToolsBase, instead of MolSimToolkitShared, which is no longer a dependency. `bulk_coordination` is defined in MolSimToolkit. Requires Julia 1.11 or later.
- ![INFO][badge-info] The test files are no longer part of the package installation: they are lazy artifacts (from [MolSimTestFiles](https://github.com/m3g/MolSimTestFiles)), downloaded when needed. They are accessed with `test_file(name)`, exported by `MolSimToolkit.Testing` and available after `using LazyArtifacts` (a package extension, so LazyArtifacts is not loaded with the package). It replaces the path variables of that module (e.g. `Testing.namd_pdb` is now `test_file("popc_membrane.pdb")`; the files are listed in `test/Testing.jl`). The `MolSimToolkit.gmx2019_4_log` and `MolSimToolkit.gmx5_0_4_log` constants are replaced by `test_file("remd_gmx-2019.4.log")` and `test_file("remd_gmx-5.0.4.log")`.

Version 2.7.0
-------------
- ![FEATURE][badge-feature] `read_namd_pressure_tensor` reads the pressure tensors printed in NAMD log files (with `outputPressure`), and `green_kubo_viscosity` computes the shear viscosity from their autocorrelations using the Green-Kubo relation.

Version 2.6.0
-------------
- ![FEATURE][badge-feature] `mean_square_displacement` now subtracts, at each frame, the motion of the center of mass of the complete system from the centers of mass of the molecules. This is controlled by the new `subtract_system_com` keyword, `true` by default.

Version 2.5.0
--------------
- ![FEATURE][badge-feature] `unwrap` is a now a keyword parameter for `mean_square_displacement`, `true` by default, but that can be skipped if the coordinates are already unwrapped. 
- ![ENHANCEMEMENT][badge-enhancement] Parallelize more steps of `mean_square_displacement`.
- ![INFO][badge-info] Improve progress indicator for `mean_square_displacement`. 

Version 2.4.1
--------------
- ![BUGFIX][badge-bugfix] The default reference atom of `center_of_mass` was taken as a *position within* the `indices` vector instead of an atom index, thus using an arbitrary atom of the system as the reference for the minimum-image wrapping. Molecules straddling the boundary of the box centered at that atom were split into different periodic images, resulting in wrong centers of mass. This affected, in particular, `mean_square_displacement` and the resulting `self_diffusion_coefficient`, which could be overestimated by an order of magnitude.
- ![ENHANCEMEMENT][badge-enhancement] `mean_square_displacement` now warns if any molecule is reconstructed as displacing by about half a unit cell vector between two consecutive frames, in which case the unwrapping of the coordinates is ambiguous and the MSD is not reliable.
- ![INFO][badge-info] Document the units of the output of `self_diffusion_coefficient`. 

Version 2.4.0
--------------
- ![FEATURE][badge-feature] `mean_square_displacement` computes the mean square displacement of the centers of mass of a set of molecules, reconstructing (per molecule) the unwrapped trajectory across periodic boundary crossings by choosing, at each frame, the periodic image closest to that molecule's position in the previous frame. `self_diffusion_coefficient` estimates the self-diffusion coefficient from the linear regime of that curve, via the Einstein relation.
- ![FEATURE][badge-feature] `intermittent_correlation_profile` computes the intermittent correlation function of a site `occupancy` resolved by the distance between the site and the solvent molecules, using overlapping distance bins of width `delta_r` displaced by `step_r`.
- ![FEATURE][badge-feature] `residence_time` returns the time at which an intermittent correlation function falls below a threshold (by default `0.5`, thus the 50% residence time). Applied to a `CorrelationProfile`, it returns the residence time as a function of the distance to the site.
- ![ENHANCEMEMENT][badge-enhancement] The `Occupancy` object now stores, in the `distances` field, the minimum distance between the site and each of the solvent molecules found at the site, and, in the `dmax` field, the cutoff used in the calculation.

Version 2.3.0
--------------
- ![FEATURE][badge-feature] Implement `hydrogen_bond_occupancy` and corresponding intermmitent correlation function to compute the survival probability of hbonds. 

Version 2.2.2
--------------
- ![ENHANCEMEMENT][badge-enhancement] Remove temporary PDB file created on `_ss_frame!` after computation.
- ![INFO][badge-info] Require EasyFit.jl v1 to compute `fitexpdecay` in the example of intermittent correlation functions.

Version 2.2.1
--------------
- ![ENHANCEMEMENT][badge-enhancement] Implement show method for `Occupancy` object.

Version 2.2.0
--------------
- ![FEATURE][badge-feature] Provide `occupancy`, `mean(::Occupancy)` and `intermittent_correlation(::Occupancy)` functions.

Version 2.1.0
--------------
- ![FEATURE][badge-feature] `reconstruct_structure!` is an exported function now.
- ![ENHANCEMEMENT][badge-enhancement] new tree-based implementation of `reconstruct_structure!` that is robbuts for non-continuous chains. 

Version 2.0.3
--------------
- ![FEATURE][badge-experimental] Add `transfer_free_energy_frames` function to compute the transfer free energy throughout a simulation, frame by frame.
- ![FIX][badge-fix] fix the protein reconstruction in `transfer_free_energy` when the protein is a non-contiguous subset of atoms.
- ![INFO][badge-info] Defaults to `protein and not element H` in the selection of atoms of transfer free energy calculations. 
- ![INFO][badge-info] Simplify `mvalue` example code.

Version 2.0.2
--------------
- ![FEATURE][badge-experimental] Add `transfer_free_energy` function to compute the average transfer free energy throughout a simulation.

Version 2.0.1
--------------
- ![INFO][badge-info] Requires CellListMap 0.10.0 (and thus PDBTools 3.25.2)

Version 2.0.0
--------------
- ![FEATURE][badge-feature] `goto_frame!(sim, iframe)` function goes to the desired frame and returns the `Simulation` object.
- ![BREAKING][badge-breaking] `atoms` function was removed in favor of `get_atoms`. Use `get_atoms(goto_frame!(sim, 5))` for example to retrieve the vector of atoms with positions of frame 5.
- ![BREAKING][badge-breaking] `get_frame` was renamed `get_frame!` and returns a `Frame` object, not anymore a vector of atoms. Use `get_atoms` instead.
- ![BREAKING][badge-breaking] PDBTools 3.21.0 renames `coor` to `positions`/`position` — all MolSimToolkit functions and documentation now use the new names.
- ![BREAKING][badge-breaking] `first_frame!` returns the `Frame` object, not a `Simulation` object, as before. It mutates, as before, the `Simulation` object, to place it in the first frame.
- ![BREAKING][badge-breaking] The `frame_index` of a simulation is always an integer now (`nothing` is not possible anymore), corresponding to the frame in the `simulation.frame` buffer.
- ![BREAKING][badge-breaking] `FramePositions` object was removed, and the positions are stored in the `Frame` object and returned as a `Vector{Point3D}`.
- ![ENHANCEMEMENT][badge-enhancement] fix possible concurrency of Chemfiles C-pointers of coordinates, by storing positions and unitcell copies of data in the `Frame` object.
- ![INFO][badge-info] The internal representation of frames and trajectories is done by new `MolSimToolkit` structs `Frame` and `Trajectory`. `Chemfiles` objects are not exposed anymore to the user. 
- ![INFO][badge-info] Import `get_atoms` and `positions` from `MolSimToolkitShared`. 
- ![INFO][badge-info] Require PDBTools v3.21.0.

Version 1.33.0
--------------
- ![FEATURE][badge-feature] Introduce the option to compute the RMSD of a structure, given the alignment of other structure (or parts of); i. e. the `rmsd_of` option of `rmsd`. 
- ![FEATURE][badge-feature] Support string selections in `rmsd` and `rmsd_matrix` functions.
- ![ENHANCEMENT][badge-enhancement] Reconstruct polymer and complex structure before computing rmsds, to avoid issues with broken molecule coordinates through PBCs.

Version 1.32.3
--------------
- ![FIX][badge-fix] fix units of autocorrelation plot in block average plotting.
- ![INFO][badge-info]: add reference to the section about computing the number of effective samples.
- ![INFO][badge-info]: add space on top of title of block average plot to improve figure, adjust the number of digits of plotted mean according to effective standard error.

Version 1.32.2
--------------
- ![FIX][badge-fix] fix plot of t95 data in block-average plotting extension.

Version 1.32.1
--------------
- ![FIX][badge-fix] all BlockAverage plots are now printed with correct time units, and the use of fractional time units (fractional delays between samples) is properly handled.

Version 1.32.0
--------------
- ![FEATURE][badge-feature] Support units in data values of block-average functions, and add the `dt` keyword parameter to define the time-step, also supporting units. 

Version 1.31.2
--------------
- ![ENHANCEMENT][badge-enhancement] Add safeguard for rounding errors in angle computation in hydrogen-bonds.

Version 1.31.1
--------------
- ![INFO][badge-info] Fix tests for compatibility with PDBTools. 3.11.0 (removed mvalue-related functions).
- ![INFO][badge-info] Explicit imports for all PDBTools functions. 

Version 1.31.0
--------------
- ![FEATURE][badge-feature] Compute integrated correlation time and effective number of samples in BlockAverage, to plot. The exponential fit is new performed for the set of data in the 95% confidence interval. 
- ![ENHANCEMENT][badge-enhancement] Reconstruct structure before computing secondary structure.

Version 1.30.1
--------------
- ![ENHANCEMENT][badge-enhancement] Computation of hydrogen bonds faster after adding function barriers.
- ![INFO][badge-info] Organize `hydrogen_bonds` code.

Version 1.30.0
--------------
- ![FEATURE][badge-feature] Make `hydrogen_bonds` a stable interface, and it accepts a multiple selections and pairs of selections, to compute many h-bond data at once.

Version 1.29.15
---------------
- ![ENHANCEMENT][badge-enhancement] Computation of hydrogen bonds is much faster when running in parallel.

Version 1.29.14
---------------
- ![FEATURE][badge-experimental] Add `hydrogen_bonds` function.

Version 1.29.13
---------------
- ![FEATURE][badge-experimental] Support for PBCs in `delta_sasa_per_residue` with the `unitcell` keyword.
- ![FEATURE][badge-experimental] Changed interface of `mvalue` functions: the functions now receive vectors of atoms, and thus the keyword `pdbname`  was renamed to `atoms`. 

Version 1.29.12
---------------
- ![FEATURE][badge-experimental] Add backbone and sidechain selection functions, `n_dots` and `ignore_hydrogen` as optional parameters to `[gmx_]delta_sasa_per_residue` functions.

Version 1.29.11
---------------
- ![FEATURE][badge-experimental] Implement `delta_sasa_per_restype` to compute SASAs using PDBTools.
- ![INFO][badge-info] Requires PDBTools 3.5.5

Version 1.29.10
---------------
- ![INFO][badge-info] Support EasyFit 0.7.1+

Version 1.29.9
--------------
- ![BUGFIX][badge-bugfix] Fix call to custom `gmx` executable in `gmx_sasa_per_restype`. 

Version 1.29.8
-------------
- ![FEATURE][badge-experimental] Rename `gmx_sasa` to `gmx_delta_sasa_per_restype` for clarity (and also the currently internal `gmx_sasa_single` to `gmx_sasa_per_restype`).
- ![FEATURE][badge-experimental] Support providing the `gmx` executable to `gmx_delta_sasa_per_restype` function as a keyword argument.
- ![BUGFIX][badge-bugfix] On `mvalue`, run over residue names and convert to types internally, because the `sasas` data will be based on residue names.

Version 1.29.7
-------------
- ![INFO][badge-experimental] use `threeletter` to convert from residue names to residue types when computing mvalues, thus supporting all alternate names `PDBTools.protein_residues` define.

Version 1.29.6
-------------
- ![INFO][badge-info] use `dihedral` and `dihedrals` from MolSimToolkitShared.

Version 1.29.5
-------------
- ![INFO][badge-experimental] renamed `run_gmx_delta_sasa_per_restype` to `gmx_delta_sasa_per_restype`.
- ![INFO][badge-info] documentation updated for mvalue.

Version 1.29.4
-------------
- ![FEATURE][badge-experimental] Support for the AutoBolen model of mvalue calculation.
- ![FEATURE][badge-experimental] Code support for other cosolvents than urea in the calculation of m-values.
- ![INFO][badge-info] removed `atomic_mass` overload (with piracy) of PDBTools function.

Version 1.29.3
-------------
- ![INFO][badge-experimental] renamed `parse_server_output` to `parse_mvalue_server_sasa`, for clarity.
- ![INFO][badge-info] updated mvalue docs.

Version 1.29.2
-------------
- ![FEATURE][badge-experimental] Experimental: mvalue calculator.
- ![INFO][badge-info] document the fields of the `UnitCell` type.
- ![INFO][badge-info] increase PDBTools.jl compat bound to 3.2.
- ![INFO][badge-info] install gromacs on CI runs on Linux, to test mvalue SASA computations.

Version 1.29.1
-------------
- ![BUGFIX][badge-bugfix] fix diagonal unitcell test for when cell is not orthorhombic and contains negative vector entries.

