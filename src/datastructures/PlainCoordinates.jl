export PlainCoordinates

"""
    PlainCoordinates(frames; unitcell=nothing)
    PlainCoordinates(positions; unitcell=nothing)

An in-memory source of frames for a [`Trajectory`](@ref): the coordinates of
every frame, held as a vector of vectors of 3D points, with no file behind
them. It is what lets a simulation produced in this session -- a
structure-based model run, a reconstruction, a set of frames built by hand --
be wrapped in a [`Simulation`](@ref) and passed to the same analyses as a
trajectory read from disk.

`frames[i][j]` is the position of particle `j` in frame `i`. Every frame must hold
the same number of particles. A single vector of `positions` is a trajectory of one
frame.

`unitcell` is the cell of the system, if it is periodic; the default,
`nothing`, marks it as non-periodic, which is the usual case for the coarse
models this is for.

## Example

```julia-repl
julia> using MolSimToolkit, StaticArrays

julia> frames = [[SVector(0.0, 0.0, Float64(i)), SVector(1.0, 0.0, 0.0)] for i in 1:10];

julia> simulation = Simulation(atoms, PlainCoordinates(frames));

julia> one_frame = PlainCoordinates(frames[1])
PlainCoordinates with 1 frames of 2 particles
    unit cell: none (non-periodic)
```

"""
struct PlainCoordinates{V<:AbstractVector{<:AbstractVector}}
    coordinates::V
    unitcell::Union{Nothing,UnitCell}
end

function PlainCoordinates(coordinates::AbstractVector{<:AbstractVector}; unitcell=nothing)
    if isempty(coordinates)
        throw(ArgumentError("At least one frame of coordinates must be provided."))
    end
    n = length(first(coordinates))
    if !all(==(n) ∘ length, coordinates)
        throw(ArgumentError("""\n
            All frames must have the same number of particles.
            Got lengths from $(minimum(length, coordinates)) to $(maximum(length, coordinates)).

        """))
    end
    uc = isnothing(unitcell) ? nothing : (unitcell isa UnitCell ? unitcell : UnitCell(unitcell))
    return PlainCoordinates{typeof(coordinates)}(coordinates, uc)
end

# The positions of a single frame: a vector of points, and not of vectors of points
PlainCoordinates(positions::AbstractVector{<:AbstractVector{<:Real}}; unitcell=nothing) =
    PlainCoordinates([positions]; unitcell)

function Base.show(io::IO, pc::PlainCoordinates)
    print(io, chomp("""
    PlainCoordinates with $(_nframes(pc)) frames of $(_nparticles(pc)) particles
        unit cell: $(isnothing(pc.unitcell) ? "none (non-periodic)" : pc.unitcell)
    """))
end

#
# The source interface that `Trajectory` is written against. A source must say
# how many frames and particles it holds, hand out a `Frame`, refill one at a
# given step, name itself, and close. Chemfiles files and these in-memory
# coordinates are the two implementations; a new one needs only these six.
#
_nframes(pc::PlainCoordinates) = length(pc.coordinates)
_nparticles(pc::PlainCoordinates) = length(first(pc.coordinates))
_close(::PlainCoordinates) = nothing
_path(::PlainCoordinates) = "<in memory>"

_unitcell_matrix(::Nothing) = zero(MMatrix{3,3,Float64,9})
_unitcell_matrix(uc::UnitCell) = MMatrix{3,3,Float64,9}(uc.matrix)

function _frame(pc::PlainCoordinates)
    positions = Vector{Point3D{Float64}}(undef, _nparticles(pc))
    f = Frame(pc, positions, _unitcell_matrix(pc.unitcell))
    return _read_step!(pc, 1, f)
end

# Coordinates held in memory say whether they are periodic, rather than leaving it to
# be guessed from a zero cell matrix: `nothing` here is a statement that the system has
# no cell, not a missing record, so it must not warn the way a trajectory file does. The
# matrix is what is read, since a `Simulation` may have set a fixed cell on it.
unitcell(f::Frame{<:PlainCoordinates}) =
    all(==(0), f.unitcell_matrix) ? nothing : UnitCell(f.unitcell_matrix)

function _read_step!(pc::PlainCoordinates, istep::Integer, f::Frame)
    x = pc.coordinates[istep]
    for i in eachindex(f.positions, x)
        f.positions[i] = Point3D{Float64}(x[i][1], x[i][2], x[i][3])
    end
    return f
end

@testitem "PlainCoordinates" begin
    using MolSimToolkit
    using StaticArrays
    using PDBTools: UnitCell, Atom

    frames = [[SVector(0.0, 0.0, Float64(i)), SVector(1.0, 0.0, 0.0)] for i in 1:4]
    pc = PlainCoordinates(frames)
    @test MolSimToolkit._nframes(pc) == 4
    @test MolSimToolkit._nparticles(pc) == 2
    @test MolSimToolkit._path(pc) == "<in memory>"
    @test isnothing(pc.unitcell)

    # a frame is handed out already filled with the first step, and refilled in place
    f = MolSimToolkit._frame(pc)
    @test positions(f)[1] ≈ [0.0, 0.0, 1.0]
    MolSimToolkit._read_step!(pc, 3, f)
    @test positions(f)[1] ≈ [0.0, 0.0, 3.0]
    # non-periodic by default, and said so without the warning a file would raise
    @test all(==(0), f.unitcell_matrix)
    @test isnothing(unitcell(f))

    # and periodic when asked for
    pcu = PlainCoordinates(frames; unitcell=[10.0, 10.0, 10.0])
    @test pcu.unitcell isa UnitCell
    @test unitcell(MolSimToolkit._frame(pcu)) ≈ UnitCell([10.0, 10.0, 10.0])

    # or when the simulation is given a fixed cell
    atoms = [Atom(; name="CA", index=i) for i in 1:2]
    fixed = Simulation(atoms, pc; unitcell=[20.0, 20.0, 20.0])
    @test all(unitcell(frame) ≈ UnitCell([20.0, 20.0, 20.0]) for frame in fixed)
    @test all(isnothing(unitcell(frame)) for frame in Simulation(atoms, pc))

    # the atoms can be given as a file name as well, as for any other trajectory
    using MolSimToolkit.Testing, LazyArtifacts
    popc = Simulation(test_file("popc_membrane.pdb"), test_file("popc_membrane.dcd"))
    x = [copy(positions(frame)) for frame in popc]
    memory = Simulation(test_file("popc_membrane.pdb"), PlainCoordinates(x); first=2)
    @test memory isa Simulation{StandardSimulationType}
    @test path_pdb(memory) == path_pdb(popc)
    @test length(memory) == 4
    @test positions(first_frame!(memory)) == x[2]
    # and the kind can be given with every type of input
    struct OtherKind <: AbstractSimulationType end
    @test simulation_kind(Simulation{OtherKind}(atoms, pc)) == OtherKind
    dcd = test_file("popc_membrane.dcd")
    for files in ((dcd, dcd), ([dcd, dcd],)), ats in (path_pdb(popc), popc.atoms)
        sim = Simulation{OtherKind}(ats, files...)
        @test simulation_kind(sim) == OtherKind
        @test raw_length(sim) == 10
    end

    # one set of positions is one frame
    one_frame = PlainCoordinates(frames[3]; unitcell=[10.0, 10.0, 10.0])
    @test MolSimToolkit._nframes(one_frame) == 1
    @test MolSimToolkit._nparticles(one_frame) == 2
    @test positions(MolSimToolkit._frame(one_frame)) ≈ frames[3]
    @test one_frame.unitcell isa UnitCell

    # the two ways to be malformed
    @test_throws ArgumentError PlainCoordinates(Vector{Vector{SVector{3,Float64}}}())
    @test_throws ArgumentError PlainCoordinates([[SVector(0.0, 0.0, 0.0)], frames[1]])
end
