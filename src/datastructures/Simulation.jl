export Simulation
export AbstractSimulationType, StandardSimulationType
export simulation_kind
export Trajectory
export Frame
export UnitCell
export frame_range
export frame_index
export length
export raw_length
export close
export restart!
export first_frame! 
export current_frame
export next_frame!
export set_frame_range!
export unitcell
export path_pdb
export path_trajectory
export get_frame!
export goto_frame!
export get_atoms

"""
    AbstractSimulationType

Supertype of the kinds a [`Simulation`](@ref) can be. The kind says which sort of
simulation the frames come from, and is the first type parameter of a
`Simulation`, so that an analysis can dispatch on it.
[`StandardSimulationType`](@ref) is the default.

"""
abstract type AbstractSimulationType end

"""
    StandardSimulationType

Default kind of a [`Simulation`](@ref): a topology and a conventional
trajectory, read from a file on disk or held in memory as
[`PlainCoordinates`](@ref). An analysis written for a conventional trajectory,
and making no assumption beyond it, dispatches on this.

"""
struct StandardSimulationType <: AbstractSimulationType end

"""
    Simulation(atoms, trajectory; frames=nothing, first=1, last=nothing, step=1, unitcell=nothing)
    Simulation{Kind}(atoms, trajectory; kargs...)

Creates a `Simulation`: the atoms of a system and the frames of its trajectory,
which can be iterated over, and are read one at a time.

## Arguments

`atoms` can be:

- **the name of a PDB or mmCIF file**, which is read with `PDBTools.read_pdb`.
- **a vector of atoms**, when they come from a different source or were modified
  after being read. Atom types other than `PDBTools.Atom` are supported, if
  `MolSimToolkit.atomic_mass(::AtomType)` is defined for them.

`trajectory` can be:

- **the name of a trajectory file**.
- **several file names**, as a vector or as additional arguments. They are
  consecutive parts of one trajectory: the frames are numbered continuously
  across the files, in the order given, and all must have the same number of atoms.
- **[`PlainCoordinates`](@ref)**, for frames held in memory.

`Kind` is the kind of the simulation, on which analyses can dispatch. It is
[`StandardSimulationType`](@ref) if not given, and is what
[`simulation_kind`](@ref) returns.

## Keyword arguments

- `frames`: the indices of the frames to iterate over, as in `frames=[1,2,3,5]`
  or `frames=9:2:20`.
- `first`, `last`, `step`: the same as a range, instead of `frames`. By default,
  all frames.
- `unitcell`: a fixed unit cell for all frames, used instead of the one of the
  trajectory. Useful if the trajectory has no unit cell, or for simulations at
  constant volume. With `unitcell=true` it is the unit cell of the PDB file (or of
  `atoms`, if they are a `PDBTools.Structure` with a unit cell). Anything else is
  a `UnitCell` or is converted to one: the sides of an orthorhombic box, as in
  `unitcell=[10.0, 10.0, 10.0]`, the matrix of lattice vectors, or the lattice
  parameters (see the
  [`UnitCell` documentation of PDBTools](https://m3g.github.io/PDBTools.jl/stable/)).

## Using a `Simulation`

Iterating over it gives its frames. `pairs(simulation)` gives each frame with its
index in the trajectory, and `enumerate(simulation)` with a counter.

These functions query it:

- `length`: number of frames to be iterated over, in the current range
- `raw_length`: total number of frames of the trajectory
- `frame_range`: indices of the frames to be iterated over
- `frame_index`: index of the current frame in the trajectory
- `get_atoms`: the atoms, with the positions and the unit cell of the current
  frame, as a `PDBTools.Structure`
- `path_pdb`, `path_trajectory`: where the atoms and the frames were read from
- `simulation_kind`: the kind of the simulation

and these move it to another frame, or change it:

- `current_frame`: returns the current frame
- `first_frame!`, `next_frame!`: move to the first or to the next frame
- `get_frame!`, `goto_frame!`: move to the frame of the given index, returning the
  frame or the simulation, respectively
- `restart!`: restarts the iteration
- `set_frame_range!`: changes the frames to be iterated over
- `close`: closes the trajectory

The positions and the unit cell of a [`Frame`](@ref) are obtained with
[`positions`](@ref) and [`unitcell`](@ref).

# Examples

```julia-repl # to be doctest
julia> using MolSimToolkit, MolSimToolkit.Testing, LazyArtifacts

julia> simulation = Simulation(
           test_file("popc_membrane.pdb"), test_file("popc_membrane.dcd"); 
           first = 2, step = 2, last = 4,
           # or frames = [2,4]
       );

julia> for frame in simulation 
           @show frame_index(simulation)
           # show x coordinate of first atom 
           @show positions(frame)[1].x
       end
frame_index(simulation) = 2
((positions(frame))[1]).x = 2.001203775405884
frame_index(simulation) = 4
((positions(frame))[1]).x = -0.39684221148490906 

julia> for (i, frame) in pairs(simulation)
           @show i, frame_index(simulation)
       end
(i, frame_index(simulation)) = (2, 2)
(i, frame_index(simulation)) = (4, 4)  

julia> for (i, frame) in enumerate(simulation)
           @show i, frame_index(simulation)
       end
(i, frame_index(simulation)) = (1, 2)
(i, frame_index(simulation)) = (2, 4)

```
"""
mutable struct Simulation{
    Kind<:AbstractSimulationType,
    AtomType,
    V<:AbstractVector{<:AtomType},
    F<:Frame,
    T<:Trajectory,
    L<:ReentrantLock
}
    pdb_file::Union{Nothing,String}
    atoms::V
    frame_range::Vector{Int}
    frame::F
    frame_index::Int
    trajectory::T
    unitcell::Union{Nothing,UnitCell}
    read_lock::L
end

@views function _print_frame_range(simulation) 
    if length(simulation) <= 6 
        join(frame_range(simulation), ", ")
    else
        join(frame_range(simulation)[1:3], ", ") * ", ... , " * join(frame_range(simulation)[end-2:end], ", ")
    end
end

import Base: show
function show(io::IO, sim::Simulation)
    compact = get(io, :compact, false)::Bool
    if compact
        isnothing(path_pdb(sim)) ? pdb = "-" : pdb = basename(path_pdb(sim))
        print(io, "Simulation($pdb, $(join(basename.(_trajectory_files(sim)), ", ")))")
    else
        print(io, chomp("""
        Simulation{$(simulation_kind(sim))}
            Atom type: $(eltype(sim.atoms))
            PDB file: $(isnothing(sim.pdb_file) ? "-" : path_pdb(sim))
            $(_print_trajectory_files(sim))
            Total number of frames: $(raw_length(sim))
            Frames to consider: $(_print_frame_range(sim))
            Number of frames to consider: $(length(sim))
            Current frame: $(frame_index(sim))
        """))
        isnothing(sim.unitcell) || print(io, "\n    Fixed unit cell: $(sim.unitcell)")
        print(io, _show_extra(sim))
    end
end

#
# What a kind of simulation has to say about itself beyond the trajectory and
# the frames: the extension point by which a `Simulation` of a kind defined
# elsewhere adds its own lines to the display. The default is to add nothing.
#
_show_extra(::Simulation) = ""

_trajectory_files(sim::Simulation) = vcat(path_trajectory(sim))

function _print_trajectory_files(sim::Simulation)
    files = _trajectory_files(sim)
    length(files) == 1 && return "Trajectory file: $(only(files))"
    return "Trajectory files:\n" * join(("        " * file for file in files), "\n")
end

import Base: lock
lock(f::F, simulation::Simulation) where {F<:Function} = lock(f, simulation.read_lock)

function _set_range(trajectory::Trajectory, frames, first, last, step)
    if isnothing(frames)
        isnothing(first) && (first = 1)
        isnothing(step) && (step = 1)
        isnothing(last) && (last = length(trajectory))
        frame_range = first:step:last
    else
        if any(!isnothing, (first, last, step))
            throw(ArgumentError("""\n
                The `frames` argument cannot be used with `first`, `last`, or `step` arguments. 

            """))
        end
        frame_range = frames
    end
    if frame_range isa AbstractRange
        frame_range = collect(frame_range)
    end
    if !issorted(frame_range)
        sort!(frame_range)
    end
    return frame_range
end

"""
    set_frame_range!(simulation::Simulation; first=1, last=nothing, step=1)

Resets the frame range to be iterated over. This function will restart the iteration of the simulation trajectory.

"""
function set_frame_range!(simulation::Simulation; frames=nothing, first=nothing, last=nothing, step=nothing)
    lock(simulation) do
        simulation.frame_range = _set_range(simulation.trajectory, frames, first, last, step)
        restart!(simulation)
    end
    return simulation
end

#
# The one constructor of a `Simulation` from its atoms and its trajectory. What each
# of the two can be is settled by `_read_atoms` and `_open_trajectory`.
#
function Simulation{Kind}(
    atoms::Union{AbstractString,AbstractVector}, trajectory, more_files::AbstractString...;
    frames=nothing, first=nothing, last=nothing, step=nothing, unitcell=nothing,
) where {Kind<:AbstractSimulationType}
    pdb_file, ats = _read_atoms(atoms)
    uc = _fixed_unitcell(ats, unitcell)
    traj = _open_trajectory(trajectory, more_files...)
    range = _set_range(traj, frames, first, last, step)
    frame = read(traj)
    read_lock = ReentrantLock()
    simulation = Simulation{Kind,eltype(ats),typeof(ats),typeof(frame),typeof(traj),typeof(read_lock)}(
        pdb_file, ats, range, frame, 1, traj, uc, read_lock,
    )
    restart!(simulation)
    return simulation
end
Simulation(
    atoms::Union{AbstractString,AbstractVector}, trajectory, more_files::AbstractString...; kargs...
) = Simulation{StandardSimulationType}(atoms, trajectory, more_files...; kargs...)

# The name of the file the atoms were read from, if any, and the atoms
_read_atoms(pdb_file::AbstractString) = (String(pdb_file), PDBTools.read_pdb(pdb_file))
_read_atoms(atoms::AbstractVector) = (nothing, atoms)

_open_trajectory(file::AbstractString, more_files::AbstractString...) = Trajectory([file, more_files...])
_open_trajectory(trajectory::Trajectory) = trajectory
_open_trajectory(source) = Trajectory(source) # file names, or frames in memory

# Fixed unit cell of the simulation, from the `unitcell` keyword of the constructor
_fixed_unitcell(_, ::Nothing) = nothing
function _fixed_unitcell(atoms, unitcell::Bool)
    unitcell || return nothing
    uc = atoms isa Structure ? atoms.unitcell : nothing
    if isnothing(uc)
        throw(ArgumentError("""\n
            unitcell=true requires the atoms to have a unit cell (e. g. read from the CRYST1 field of a PDB file).
            Provide the unit cell with `unitcell=...` instead.

        """))
    end
    return uc
end
_fixed_unitcell(_, unitcell) = UnitCell(unitcell)

# Replaces the unit cell read from the trajectory by the fixed unit cell, if any
function _set_fixed_unitcell!(simulation::Simulation)
    uc = simulation.unitcell
    isnothing(uc) || (simulation.frame.unitcell_matrix .= uc)
    return simulation
end

"""
    simulation_kind(simulation::Simulation)

Returns the kind of a simulation, which is its first type parameter:
[`StandardSimulationType`](@ref), unless another one was given to the constructor
or set by the function that produced the simulation.

## Example

```julia-repl
julia> simulation_kind(Simulation("system.pdb", "traj.dcd"))
StandardSimulationType
```

"""
simulation_kind(::Simulation{Kind}) where {Kind<:AbstractSimulationType} = Kind

"""
    frame_range(simulation::Simulation)

Returns the list of frames to be iterated over.

"""
frame_range(simulation::Simulation) = simulation.frame_range

"""
    frame_index(simulation::Simulation)

Returns the index of the current frame in the trajectory. 

"""
frame_index(simulation::Simulation) = simulation.frame_index

"""
    close(simulation::Simulation)

Closes the trajectory.

"""
Base.close(simulation::Simulation) = close(simulation.trajectory)

"""
    raw_length(simulation::Simulation)

Returns the total number of frames of the trajectory, considering all files if there is
more than one, and independently of the current frame range.

"""
raw_length(simulation::Simulation) = raw_length(simulation.trajectory)

"""
    length(simulation::Simulation)

Returns the number of frames to be iterated over, considering the current frame range.

"""
Base.length(simulation::Simulation) = length(simulation.frame_range)

"""
    get_atoms(simulation::Simulation)

Returns the atoms of the simulation, with the positions of the current frame, as a `PDBTools.Structure`
carrying the unit cell of the current frame (`nothing` if the system is not periodic). 

The unit cell is thus written by `PDBTools.write_pdb`, and used by the PDBTools functions that 
support periodic boundary conditions with `unitcell=true`.

"""
function get_atoms(simulation::Simulation)
    ats = copy.(simulation.atoms)
    PDBTools.set_position!.(ats, positions(current_frame(simulation)))
    return Structure(ats; unitcell=unitcell(current_frame(simulation)))
end

@testitem "get_atoms" begin
    using MolSimToolkit
    import PDBTools
    using MolSimToolkit.Testing, LazyArtifacts
    simulation = Simulation(test_file("popc_membrane.pdb"), test_file("popc_membrane.dcd"); first = 2, step = 2, last = 4)
    ats = get_atoms(goto_frame!(simulation, 2))
    @test position(ats[1]) ≈ [2.0012038, 7.035769, 43.272514]
    ats = get_atoms(goto_frame!(simulation, 4))
    @test position(ats[1]) ≈ [-0.3968422, 12.047887, 37.44127] 
    ats = get_atoms(simulation)
    @test position(ats[1]) ≈ [-0.3968422, 12.047887, 37.44127] 
    # The structure carries the unit cell of the current frame
    @test ats isa PDBTools.Structure
    @test ats.unitcell ≈ unitcell(current_frame(simulation))
    sim = Simulation(test_file("short_nopbc.pdb"), test_file("short_nopbc.dcd"))
    @test isnothing(get_atoms(sim).unitcell)
end

@testitem "fixed unit cell" begin
    using MolSimToolkit
    using MolSimToolkit.Testing, LazyArtifacts
    using PDBTools
    using ShowMethodTesting: parse_show
    # Unit cell of the PDB file
    sim = Simulation(test_file("popc_membrane.pdb"), test_file("popc_membrane.dcd"); unitcell=true)
    uc_pdb = read_pdb(test_file("popc_membrane.pdb")).unitcell
    @test all(unitcell(frame) == uc_pdb for frame in sim)
    @test get_atoms(goto_frame!(sim, 3)).unitcell == uc_pdb
    @test parse_show(sim; repl=Dict("MolSimToolkit." => "", r"(PDB file:).*" => s"\1", r"(Trajectory file:).*" => s"\1", r"PDBTools(Base)?\." => "")) ≈ """
    Simulation{StandardSimulationType}
    Atom type: Atom{Nothing}
    PDB file:
    Trajectory file:
    Total number of frames: 5
    Frames to consider: 1, 2, 3, 4, 5
    Number of frames to consider: 5
    Current frame: 3
    Fixed unit cell: UnitCell(a=47.467, b=47.467, c=87.903, α=90.00, β=90.00, γ=90.00)
    """
    # The unit cell of the trajectory is used by default
    sim = Simulation(test_file("popc_membrane.pdb"), test_file("popc_membrane.dcd"))
    @test !(unitcell(first_frame!(sim)) ≈ uc_pdb)
    # Unit cell given explicitly, for a trajectory without unit cell
    sim = Simulation(test_file("short_nopbc.pdb"), test_file("short_nopbc.dcd"); unitcell=[100.0, 100.0, 100.0])
    @test all(unitcell(frame) == UnitCell(100.0, 100.0, 100.0) for frame in sim)
    sim = Simulation(read_pdb(test_file("short_nopbc.pdb")), test_file("short_nopbc.dcd"); unitcell=UnitCell(100.0, 100.0, 100.0))
    @test unitcell(first_frame!(sim)) == UnitCell(100.0, 100.0, 100.0)
    # unitcell=true requires a unit cell in the atoms
    ats = read_pdb(test_file("popc_membrane.pdb"))
    ats.unitcell = nothing
    @test_throws ArgumentError Simulation(ats, test_file("popc_membrane.dcd"); unitcell=true)
    @test_throws ArgumentError Simulation(collect(ats), test_file("popc_membrane.dcd"); unitcell=true)
end

"""
    path_pdb(simulation::Simulation)

Returns the path to the pdb file of the simulation.

"""
path_pdb(simulation::Simulation) = isnothing(simulation.pdb_file) ? nothing : normpath(simulation.pdb_file)

"""
    path_trajectory(simulation::Simulation)

Returns the path to the trajectory file of the simulation. If the simulation was built from
multiple trajectory files, returns a vector with the paths to all files.

"""
path_trajectory(simulation::Simulation) = path_trajectory(simulation.trajectory)

"""
    restart!(simulation::Simulation)

Restarts the iteration over the trajectory file, placing the simulation at the first frame.
Similar to `first_frame!`, but returning the `Simulation` object.

"""
function restart!(simulation::Simulation)
    lock(simulation) do
        first_frame!(simulation)
        simulation.frame_index = first(simulation.frame_range)
    end # release lock
    return simulation
end

"""
    current_frame(simulation::Simulation)

Returns the current frame in the trajectory.

"""
current_frame(simulation::Simulation) = simulation.frame

"""
    first_frame!(simulation::Simulation)

Restarts the trajectory buffer, and places the current frame at the first frame in the simulation frame range.
Similar to `restart!`, but returning the `Frame` object.

# Example

```jldoctest
julia> using MolSimToolkit, MolSimToolkit.Testing, LazyArtifacts

julia> simulation = Simulation(test_file("popc_membrane.pdb"), test_file("popc_membrane.dcd"); first=3); # note first=3

julia> first_frame!(simulation) 
Frame{Chemfiles.Frame} - first atom position: [7.346549034118652, 2.396179437637329, 40.05739974975586]

julia> frame_index(simulation)
3
```

"""
function first_frame!(simulation::Simulation)
    lock(simulation) do
        ifirst = first(simulation.frame_range)
        simulation.frame_index = ifirst
        read_step!(simulation.trajectory, ifirst, simulation.frame)
        _set_fixed_unitcell!(simulation)
    end
    return simulation.frame
end

"""
    next_frame!(simulation::Simulation)

Reads the next frame in the trajectory file and returns it. Moves the current
frame to the next one in the range to be considered (given by `frame_range(simulation)`).

"""
function next_frame!(simulation::Simulation)
    lock(simulation) do
        i_frame_in_range = searchsortedfirst(frame_range(simulation), frame_index(simulation))
        if i_frame_in_range + 1 > length(frame_range(simulation))
            throw(ArgumentError("""\n
                Next frame out of range.
                Current frame: $(frame_index(simulation)) is the last in selected frames $(_print_frame_range(simulation)).
                
            """))
        end
        i_next_frame = frame_range(simulation)[i_frame_in_range + 1]
        read_step!(simulation.trajectory, i_next_frame, simulation.frame)
        _set_fixed_unitcell!(simulation)
        simulation.frame_index = i_next_frame
    end
    return current_frame(simulation)
end

import Base: firstindex, lastindex
firstindex(simulation::Simulation) = first(frame_range(simulation))
lastindex(simulation::Simulation) = last(frame_range(simulation))

import Base: keys
keys(simulation::Simulation) = frame_range(simulation)

import Base: eachindex
eachindex(simulation::Simulation) = frame_range(simulation)

import Base: iterate
function iterate(simulation::Simulation, iframe=nothing)
    if iframe == last(frame_range(simulation))
        return nothing
    end
    if isnothing(iframe)
        restart!(simulation)
    else
        next_frame!(simulation)
    end
    return (current_frame(simulation), frame_index(simulation))
end

"""
    get_frame!(simulation::Simulation, iframe::Integer)

Returns the frame at the given index in the trajectory, and places the trajectory at that frame.

## Example

```jldoctest
julia> using MolSimToolkit, MolSimToolkit.Testing, LazyArtifacts, PDBTools

julia> sim = Simulation(test_file("popc_membrane.pdb"), test_file("popc_membrane.dcd"));

julia> frame4 = get_frame!(sim, 4)
Frame{Chemfiles.Frame} - first atom position: [-0.39684221148490906, 12.047886848449707, 37.44126892089844]
```

!!! note
    The `get_frame!` function will read the frames in the trajectory until the desired frame is reached. 
    This can be slow for large trajectories. If the required frame is before the current frame of the 
    simulation, the simulation will be restarted. The simulation object is returned positioned in the
    required frame. 

"""
function get_frame!(simulation::Simulation, iframe::Integer)
    lock(simulation) do
        if !(iframe in frame_range(simulation))
            throw(ArgumentError("get_frame!: Index $iframe selected, but available frames are: $(frame_range(simulation))."))
        end
        i_current_frame = frame_index(simulation)
        if iframe < i_current_frame
            first_frame!(simulation)
        end
        while frame_index(simulation) < iframe
            next_frame!(simulation)
        end
    end
    return current_frame(simulation)
end

"""
    goto_frame!(simulation::Simulation, iframe::Integer)

Returns the simulation placed at the given index in the trajectory.

## Example

```jldoctest
julia> using MolSimToolkit, MolSimToolkit.Testing, LazyArtifacts, PDBTools

julia> sim = Simulation(test_file("popc_membrane.pdb"), test_file("popc_membrane.dcd"));

julia> goto_frame!(sim, 4)
Simulation{StandardSimulationType}
    Atom type: Atom{Nothing}
    PDB file: /home/leandro/.julia/artifacts/86db7e8c748e1097601a090dcc7304f11dc08e7a/popc_membrane.pdb
    Trajectory file: /home/leandro/.julia/artifacts/86db7e8c748e1097601a090dcc7304f11dc08e7a/popc_membrane.dcd
    Total number of frames: 5
    Frames to consider: 1, 2, 3, 4, 5
    Number of frames to consider: 5
    Current frame: 4



```

!!! note
    The `goto_frame!` function will read the frames in the trajectory until the desired frame is reached. 
    This can be slow for large trajectories. If the required frame is before the current frame of the 
    simulation, the simulation will be restarted. The simulation object is returned positioned in the
    required frame. 

"""
function goto_frame!(simulation::Simulation, iframe::Integer)
    get_frame!(simulation, iframe)
    return simulation
end

@testitem "Simulation" begin
    import Chemfiles
    using MolSimToolkit.Testing, LazyArtifacts

    #
    # Test iterator by reading coordinates
    #

    # Read coordinates with Chemfiles interface
    t = Chemfiles.Trajectory(test_file("popc_membrane.dcd"))
    c = zeros(Chemfiles.length(t))
    f = Chemfiles.read(t)
    c = [Chemfiles.positions(f)[1, 1]]
    for i in 2:Chemfiles.length(t)
        Chemfiles.read!(t, f)
        push!(c, Chemfiles.positions(f)[1, 1])
    end
    Chemfiles.close(t)

    # Read coordinates with the Simulation interface
    simulation = Simulation(test_file("popc_membrane.pdb"), test_file("popc_membrane.dcd"))
    c2 = Float64[]
    for frame in simulation
        push!(c2, positions(frame)[1].x)
    end
    close(simulation)
    @test c == c2
end

@testitem "no-pdb construct" begin
    import PDBTools
    using MolSimToolkit.Testing, LazyArtifacts
    pdb = PDBTools.read_pdb(test_file("popc_membrane.pdb"))
    simulation = Simulation(pdb, test_file("popc_membrane.dcd"))
    first_frame!(simulation)
    @test positions(current_frame(simulation))[1].x == 5.912472724914551
    @test isnothing(path_pdb(simulation))
end

@testitem "get_frame!" begin
    using MolSimToolkit, MolSimToolkit.Testing, LazyArtifacts, PDBTools
    sim = Simulation(test_file("popc_membrane.pdb"), test_file("popc_membrane.dcd"))
    frames = [ copy(positions(frame)) for frame in sim ]
    @test all(positions(get_frame!(sim, i)) ≈ frames[i] for i in eachindex(sim))
    @test positions(get_frame!(sim, 5)) ≈ frames[5]
    @test positions(get_frame!(sim, 1)) ≈ frames[1]
    @test positions(get_frame!(sim, 2)) ≈ frames[2]
    ats = read_pdb(test_file("popc_membrane.pdb"))
    sim = Simulation(ats, test_file("popc_membrane.dcd"))
    @test all(positions(get_frame!(sim, i)) ≈ frames[i] for i in eachindex(sim))
    @test_throws ArgumentError get_frame!(sim, 100)
    sim2 = Simulation(test_file("popc_membrane.pdb"), test_file("popc_membrane.dcd"); frames=[1,2,5])
    @test positions(get_frame!(sim2, 1)) ≈ frames[1]
    @test positions(get_frame!(sim2, 2)) ≈ frames[2]
    @test positions(get_frame!(sim2, 5)) ≈ frames[5]
    @test_throws ArgumentError get_frame!(sim2, 4)
    first_frame!(sim2)
    @test frame_index(sim2) == 1
    next_frame!(sim2)
    @test frame_index(sim2) == 2
    next_frame!(sim2)
    @test frame_index(sim2) == 5
    @test_throws ArgumentError next_frame!(sim2)
    set_frame_range!(sim2; frames=1:3)
    @test frame_range(sim2) == [1,2,3]
    set_frame_range!(sim2; first=2, last=4)
    @test frame_range(sim2) == [2,3,4]

    simulation = Simulation(test_file("popc_membrane.pdb"), test_file("popc_membrane.dcd"); first = 2, step = 2, last = 4)
    @test first(positions(get_frame!(simulation, 2))) ≈ [2.001203775405884, 7.035768985748291, 43.27251434326172]
    @test first(positions(get_frame!(simulation, 4))) ≈ [-0.39684221148490906, 12.047886848449707, 37.44126892089844]
    @test_throws "get_frame!: Index 1 selected, but available frames are: [2, 4]" get_frame!(simulation, 1)

end

@testitem "Simulation - show" begin
    using MolSimToolkit
    using MolSimToolkit.Testing, LazyArtifacts
    using PDBTools
    using ShowMethodTesting: parse_show
    sim = Simulation(test_file("popc_membrane.pdb"), test_file("popc_membrane.dcd"))
    # replacement to avoid errors associated to type names
    repl = Dict(
        "MolSimToolkit." => "", 
        r"PDBTools(Base)?\." => "",
        r"(PDB file:).*" => s"\1",
        r"(Trajectory file:).*" => s"\1",
    )
    @test parse_show(sim; repl=repl) ≈ """
    Simulation{StandardSimulationType}
    Atom type: Atom{Nothing}
    PDB file:
    Trajectory file:
    Total number of frames: 5
    Frames to consider: 1, 2, 3, 4, 5
    Number of frames to consider: 5
    Current frame: 1
    """
    @test parse_show(repr(sim; context= :compact => true), repl=repl) ≈ "Simulation(popc_membrane.pdb, popc_membrane.dcd)"
end

@testitem "Simulation - multiple trajectories" begin
    using MolSimToolkit, MolSimToolkit.Testing, LazyArtifacts
    using PDBTools
    using ShowMethodTesting: parse_show
    pdb, dcd = test_file("popc_membrane.pdb"), test_file("popc_membrane.dcd")
    sim1 = Simulation(pdb, dcd)
    frames = [copy(positions(frame)) for frame in sim1]
    sim = Simulation(pdb, dcd, dcd)
    @test raw_length(sim) == 10
    @test length(sim) == 10
    @test path_trajectory(sim) == [normpath(dcd), normpath(dcd)]
    @test all(positions(frame) ≈ frames[mod1(i, 5)] for (i, frame) in pairs(sim))
    @test positions(get_frame!(sim, 7)) ≈ frames[2]
    @test positions(get_frame!(sim, 3)) ≈ frames[3]
    sim = Simulation(pdb, [dcd, dcd, dcd]; first=4, step=3)
    @test frame_range(sim) == [4, 7, 10, 13]
    @test [copy(positions(frame)) for frame in sim] ≈ frames[[4, 2, 5, 3]]
    sim = Simulation(read_pdb(pdb), dcd, dcd)
    @test raw_length(sim) == 10
    @test positions(get_frame!(sim, 10)) ≈ frames[5]
    sim = Simulation(read_pdb(pdb), [dcd, dcd]; last=7)
    @test isnothing(path_pdb(sim))
    @test frame_range(sim) == 1:7
    @test positions(get_frame!(sim, 7)) ≈ frames[2]
    @test_throws ArgumentError Simulation(pdb, dcd, test_file("short_nopbc.dcd"))
    @test_throws ArgumentError Simulation(pdb, String[])
    sim = Simulation(pdb, dcd, dcd; unitcell=true)
    @test all(unitcell(frame) == read_pdb(pdb).unitcell for frame in sim)
    repl = Dict(
        "MolSimToolkit." => "", 
        r"PDBTools(Base)?\." => "",
        r"(PDB file:).*" => s"\1",
        r"\S*[\\/]popc_membrane\.dcd" => "popc_membrane.dcd",
    )
    sim = Simulation(pdb, dcd, dcd)
    @test parse_show(sim; repl=repl) ≈ """
    Simulation{StandardSimulationType}
    Atom type: Atom{Nothing}
    PDB file:
    Trajectory files:
        popc_membrane.dcd
        popc_membrane.dcd
    Total number of frames: 10
    Frames to consider: 1, 2, 3, ... , 8, 9, 10
    Number of frames to consider: 10
    Current frame: 1
    """
    @test parse_show(repr(sim; context= :compact => true), repl=repl) ≈ "Simulation(popc_membrane.pdb, popc_membrane.dcd, popc_membrane.dcd)"
    close(sim)
end
