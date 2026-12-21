"""
    Trajectory{T}

Structure that contains the data stream of one or more trajectory sources. If more than one
source is provided, they are considered sequential parts of the same trajectory, and
the frames are indexed continuously across them.

The type parameter is the source: `Chemfiles.Trajectory` for trajectory files
on disk, [`PlainCoordinates`](@ref) for frames held in memory. A source is used
through five internal functions -- `_nframes`, `_nparticles`, `_frame`,
`_read_step!` and `_close`, plus `_path` for reporting -- and everything below
is written against those, so a new kind of source needs nothing else.

All methods dispatching on `Trajectory` are considered internal.

"""
struct Trajectory{T}
    trajectories::Vector{T}
    # number of frames in the sources preceding each source
    offsets::Vector{Int}
end
Trajectory(filename::AbstractString) = Trajectory([filename])
function Trajectory(filenames::AbstractVector{<:AbstractString})
    if isempty(filenames)
        throw(ArgumentError("At least one trajectory file must be provided."))
    end
    return Trajectory([Chemfiles.Trajectory(String(file)) for file in filenames])
end

# From any set of sources: the offsets, and the check that they describe one
# system. Every constructor above funnels here, and so does a source held in
# memory, which is how the two kinds share the indexing across parts.
function Trajectory(sources::AbstractVector)
    if isempty(sources)
        throw(ArgumentError("At least one trajectory source must be provided."))
    end
    lengths = [_nframes(s) for s in sources]
    offsets = cumsum(lengths) .- lengths
    if length(sources) > 1
        nparticles = [_nparticles(s) for s in sources if _nframes(s) > 0]
        if !allequal(nparticles)
            # the names have to be read before closing: a closed source cannot say
            # where it came from, and this message is the only place it is asked
            names = join(_path.(sources), ", ")
            foreach(_close, sources)
            throw(ArgumentError("""\n
                All parts of a trajectory must have the same number of atoms.
                Got number of atoms: $(join(nparticles, ", ")) for: $names.

            """))
        end
    end
    return Trajectory(collect(sources), offsets)
end
Trajectory(source) = Trajectory([source])

Base.length(t::Trajectory) = last(t.offsets) + _nframes(last(t.trajectories))
Base.read(t::Trajectory) = _frame(first(t.trajectories))
Base.close(t::Trajectory) = foreach(_close, t.trajectories)
function path_trajectory(t::Trajectory)
    paths = [_path(traj) for traj in t.trajectories]
    return length(paths) == 1 ? only(paths) : paths
end
raw_length(t::Trajectory) = length(t)
function read_step!(t::Trajectory, i_next_frame::Int, f::Frame)
    ifile = searchsortedlast(t.offsets, i_next_frame - 1)
    return _read_step!(t.trajectories[ifile], i_next_frame - t.offsets[ifile], f)
end

#
# The source interface, for trajectory files read through Chemfiles.
#
_nframes(t::Chemfiles.Trajectory) = Int(Chemfiles.length(t))
_nparticles(t::Chemfiles.Trajectory) = Int(Chemfiles.length(Chemfiles.read_step(t, 0)))
_close(t::Chemfiles.Trajectory) = Chemfiles.close(t)
_path(t::Chemfiles.Trajectory) = normpath(Chemfiles.path(t))
_frame(t::Chemfiles.Trajectory) = Frame(Chemfiles.read(t))
function _read_step!(t::Chemfiles.Trajectory, istep::Integer, f::Frame)
    Chemfiles.read_step!(t, istep - 1, f.frame)   # Chemfiles counts from zero
    copyto!(f.positions, reinterpret(Point3D{Float64}, Chemfiles.positions(f.frame)))
    f.unitcell_matrix .= transpose(Chemfiles.matrix(Chemfiles.UnitCell(f.frame)))
    return f
end

@testitem "Trajectory" begin
    using MolSimToolkit, MolSimToolkit.Testing, LazyArtifacts
    dcd = test_file("popc_membrane.dcd")
    # single file
    t = Trajectory(dcd)
    @test t isa Trajectory
    @test length(t) == raw_length(t) == 5
    @test path_trajectory(t) == normpath(dcd)
    f = read(t)
    sim = Simulation(test_file("popc_membrane.pdb"), dcd)
    @test positions(MolSimToolkit.read_step!(t, 3, f)) ≈ positions(get_frame!(sim, 3))
    close(t)
    # multiple files
    t = Trajectory([dcd, dcd])
    @test length(t) == raw_length(t) == 10
    @test t.offsets == [0, 5]
    @test path_trajectory(t) == [normpath(dcd), normpath(dcd)]
    @test positions(MolSimToolkit.read_step!(t, 8, f)) ≈ positions(get_frame!(sim, 3))
    close(t)
    @test_throws ArgumentError Trajectory(String[])
end
