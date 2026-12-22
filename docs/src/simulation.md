```@meta
CollapsedDocStrings = true
```

# Simulation

The `Simulation` object is the central data structure of MolSimToolkit. It holds
the atom data, the trajectory, and the current frame. Most analysis functions
in MolSimToolkit accept a `Simulation` as their primary argument.

## Iterating over frames

The standard way to process a trajectory is to iterate over all frames with a `for` loop:

```@example simulation_iterate
using MolSimToolkit, MolSimToolkit.Testing, LazyArtifacts

sim = Simulation(test_file("popc_membrane.pdb"), test_file("popc_membrane.dcd"); first=2, step=2, last=4)

for frame in sim
    @show frame_index(sim)
    @show positions(frame)[1]
end
```

The `pairs` iterator yields `(frame_index, frame)` tuples — useful when you
need the actual frame number in the trajectory:

```@example simulation_iterate
for (i, frame) in pairs(sim)
    @show i, frame_index(sim)
end
```

`enumerate` yields `(counter, frame)` tuples — useful when you just need a
sequential count:

```@example simulation_iterate
for (i, frame) in enumerate(sim)
    @show i, frame_index(sim)
end
```

## Example: end-to-end distance

As a simple illustration, we compute the end-to-end distance of the protein (distance between
the C$_\alpha$ atoms of the first and last residues) across all frames, applying periodic
boundary conditions when wrapping the second atom position.

```@example end_to_end
using MolSimToolkit, MolSimToolkit.Testing, LazyArtifacts
using PDBTools
using Plots: plot

sim = Simulation(test_file("popc_membrane.pdb"), test_file("popc_membrane.dcd"))

# Indices of the Cα atoms of the first and last residues
ats = get_atoms(sim)
protein_ca = findall(sel"protein and name CA", ats)
i1, i2 = first(protein_ca), last(protein_ca)

# Iterate over frames and compute end-to-end distances
end_to_end = Float64[]
for frame in sim
    p = positions(frame)
    p1 = p[i1]
    p2 = wrap(p[i2], p1, unitcell(frame))  # apply PBC
    push!(end_to_end, distance(p2,  p1))
end

end_to_end
```

We can plot the result as a function of the frame number:

```@example end_to_end
plot(MolSimStyle,
    frame_range(sim), end_to_end;
    xlabel="frame",
    ylabel="end-to-end distance / Å",
    label=nothing,
)
```

## Creating a Simulation

A `Simulation` is created from the atoms of the system and from its trajectory:

```julia
Simulation(atoms, trajectory)
```

| | can be |
|:--|:--|
| `atoms` | the name of a PDB or mmCIF file, or a vector of atoms |
| `trajectory` | the name of a trajectory file, several file names, or frames in memory |

```@docs
Simulation
```

### From a vector of atoms

Instead of a PDB or mmCIF file name, the first argument can be a vector of atoms. This is
useful when the atoms come from a different source, or were modified after being read
(the atoms must be in the same order as in the trajectory files):

```@example simulation_atoms
using MolSimToolkit, MolSimToolkit.Testing, LazyArtifacts
using PDBTools

atoms = read_pdb(test_file("popc_membrane.pdb"))
sim = Simulation(atoms, test_file("popc_membrane.dcd"))
```

Multiple trajectory files can be given as well, as in `Simulation(atoms, "run1.xtc", "run2.xtc")`.
Since there is no PDB file associated with the simulation, `path_pdb` returns `nothing`:

```@example simulation_atoms
path_pdb(sim) === nothing
```

### Multiple trajectory files

A simulation split into several trajectory files (for example, sequential runs of the
same system) can be loaded as a single `Simulation`, by providing all files in order:

```julia
sim = Simulation("system.pdb", "run1.xtc", "run2.xtc", "run3.xtc")
# or
sim = Simulation("system.pdb", ["run1.xtc", "run2.xtc", "run3.xtc"])
```

The frames are numbered continuously across files, so all functions and analyses
operate on the concatenated trajectory. The `frames`, `first`, `last`, and `step`
keyword arguments refer to this global frame numbering. All files must contain the
same number of atoms.

### Frames held in memory

The frames can be coordinates that are already in memory, with no file behind them,
wrapped in [`PlainCoordinates`](@ref). A simulation produced in the current session is
thus analysed with the same functions as one read from disk:

```@example simulation_memory
using MolSimToolkit, StaticArrays
using PDBTools: Atom

atoms = [Atom(; name="CA", index=i) for i in 1:2]
frames = [[SVector(0.0, 0.0, Float64(i)), SVector(1.0, 0.0, 0.0)] for i in 1:10]
sim = Simulation(atoms, PlainCoordinates(frames))
```

The frames have no unit cell, unless one is given with the `unitcell` keyword. The runs of
[structure-based models](@ref structure_based_models) return simulations of this sort.

```@docs
PlainCoordinates
```

### The kind of a simulation

Every `Simulation` has a *kind*, its first type parameter, which says what sort of
simulation the frames come from. It is `StandardSimulationType` by default:

```@example simulation_kind
using MolSimToolkit, MolSimToolkit.Testing, LazyArtifacts
sim = Simulation(test_file("popc_membrane.pdb"), test_file("popc_membrane.dcd"))
simulation_kind(sim)
```

With it, an analysis can say what it is for:

| signature | accepts |
|:--|:--|
| `f(sim::Simulation)` | any simulation |
| `f(sim::Simulation{StandardSimulationType})` | only a conventional simulation, for an analysis that assumes an atomic model, a unit cell, or a solvent |
| `f(sim::Simulation{MyKind})` | only the simulations of the kind `MyKind` |

A new kind is a subtype of `AbstractSimulationType`, which is given to the constructor:

```@example simulation_kind
struct MyKind <: AbstractSimulationType end
sim = Simulation{MyKind}(test_file("popc_membrane.pdb"), test_file("popc_membrane.dcd"))
simulation_kind(sim)
```

The [structure-based models](@ref structure_based_models) define two of them.

```@docs
AbstractSimulationType
StandardSimulationType
simulation_kind
```

### Writing frames out

Frames held in memory vanish with the session. [`save_trajectory`](@ref) writes
them to a file, in the format the extension names, through the same library
that reads one; what is written is the current frame range, in order, so it is
also how a long trajectory is thinned or cut down to a part worth keeping.

```julia
sim = Simulation("system.pdb", "trajectory.dcd"; step=10)
save_trajectory(sim, "every_tenth.dcd")
```

```@docs
save_trajectory
```

## Moving around the simulation

The `Simulation` object keeps track of a *current frame*. The functions below
allow you to navigate the trajectory without necessarily iterating over every frame.

```@docs
first_frame!
current_frame
next_frame!
goto_frame!
get_frame!
restart!
set_frame_range!
```

## Querying the simulation

```@docs
frame_range
frame_index
Base.length(::Simulation)
raw_length
get_atoms
path_pdb
path_trajectory
Base.close(::Simulation)
```

## Frames and positions

Each iteration step returns a `Frame` object. The functions below give access to
atomic positions and the unit cell from a frame.

The unit cell of a frame is a `UnitCell` (the unit cell type of PDBTools), or `nothing` if
the trajectory does not contain unit cell information. A fixed unit cell, used for all frames,
can be set with the `unitcell` keyword of the `Simulation` constructor: `unitcell=true` uses
the unit cell of the PDB file (`CRYST1` field), and `unitcell=uc` uses the given `UnitCell`
(see the [PDBTools documentation](https://m3g.github.io/PDBTools.jl/stable/) for its constructors). The atoms returned by `get_atoms` are 
a `PDBTools.Structure` carrying the unit cell of the current frame, which is thus written by 
`write_pdb` and used by PDBTools functions that accept `unitcell=true`.

`Frame` and `Trajectory` have a type parameter too, but it is the type of the *source* of
the coordinates (trajectory files, or coordinates in memory), and not the kind of the
simulation, which only the `Simulation` carries. The functions are the same for all of them.

```@docs
Frame
Point3D
positions
unitcell
Trajectory
```

## Periodic boundary conditions

The functions for periodic boundary conditions (and other functions shared by the packages of
the ecosystem, such as `center_of_mass`, `rmsd` and `align`) are defined in `PDBToolsBase`:

```@docs
PDBToolsBase
```

```@autodocs
Modules = [ PDBToolsBase ]
Pages = [ "wrap.jl" ]
```
## Test files

The examples use the test files of the package, which are obtained with the `test_file`
function of the `MolSimToolkit.Testing` module, available after `using LazyArtifacts`. They
are not part of the package installation: they are downloaded the first time they are used.
