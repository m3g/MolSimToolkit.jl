#
# Writing frames out: the counterpart of reading them. A `Simulation` whose
# frames are in memory -- produced in this session by a structure-based model
# run, a reconstruction, or any other source -- is written to a file through
# Chemfiles, in the format its extension names, so that whatever reads a
# trajectory can read it, this package included.
#
export save_trajectory

#
# A trajectory open for writing, with the frame it writes through. The topology
# is built once, from the atoms of the simulation, so that a format that
# records names and residues (PDB, for instance) carries them, and one that
# does not (DCD) simply ignores them.
#
struct TrajectoryWriter
    trajectory::Chemfiles.Trajectory
    frame::Chemfiles.Frame
    path::String
end

function TrajectoryWriter(filename::AbstractString, atoms::AbstractVector; format::AbstractString="")
    dir = dirname(abspath(filename))
    isdir(dir) || mkpath(dir)
    chemfiles_trajectory = Chemfiles.Trajectory(String(filename), 'w', String(format))
    frame = Chemfiles.Frame()
    Chemfiles.resize!(frame, length(atoms))
    Chemfiles.set_topology!(frame, _chemfiles_topology(atoms))
    return TrajectoryWriter(chemfiles_trajectory, frame, String(filename))
end

function _chemfiles_topology(atoms::AbstractVector)
    topology = Chemfiles.Topology()
    for at in atoms
        Chemfiles.add_atom!(topology, Chemfiles.Atom(String(PDBTools.name(at))))
    end
    # one residue per (chain, residue number) run, in the order the atoms come in
    ifirst = 1
    for i in eachindex(atoms)
        last_of_residue = i == lastindex(atoms) ||
            PDBTools.resnum(atoms[i+1]) != PDBTools.resnum(atoms[i]) ||
            PDBTools.chain(atoms[i+1]) != PDBTools.chain(atoms[i])
        last_of_residue || continue
        residue = Chemfiles.Residue(String(PDBTools.resname(atoms[i])), PDBTools.resnum(atoms[i]))
        for j in ifirst:i
            Chemfiles.add_atom!(residue, j - 1)   # Chemfiles counts from zero
        end
        Chemfiles.add_residue!(topology, residue)
        ifirst = i + 1
    end
    return topology
end

# `unitcell_matrix` is the transpose of the Chemfiles one (see `_read_step!`), and
# an all-zero matrix is how a non-periodic frame is recorded.
function _write_frame!(w::TrajectoryWriter, x::AbstractVector, unitcell_matrix=nothing)
    p = Chemfiles.positions(w.frame)
    size(p, 2) == length(x) || throw(ArgumentError("""\n
        Got $(length(x)) positions to write for $(size(p, 2)) atoms.

    """))
    for i in eachindex(x)
        p[1, i], p[2, i], p[3, i] = x[i][1], x[i][2], x[i][3]
    end
    if !isnothing(unitcell_matrix)
        # set for every frame, also when there is none: `w.frame` still holds the
        # cell of the previous one
        cell = all(==(0), unitcell_matrix) ? Chemfiles.UnitCell([0.0, 0.0, 0.0]) :
            Chemfiles.UnitCell(Matrix{Float64}(transpose(unitcell_matrix)))
        Chemfiles.set_cell!(w.frame, cell)
    end
    Chemfiles.write(w.trajectory, w.frame)
    return w
end

Base.close(w::TrajectoryWriter) = Chemfiles.close(w.trajectory)

"""
    save_trajectory(simulation::Simulation, filename::AbstractString; format="")

Writes the frames of `simulation` -- those of its current frame range, in
order -- to `filename`, and returns the file name. The format is taken from the
extension (`.dcd`, `.xtc`, `.pdb`, ...), or from `format` if it is given;
anything Chemfiles can write is accepted. A file written under an extension
Chemfiles does not recognise has to be read back with the matching `format`
too, so an extension that names the format is the simpler choice.

This is how a simulation held in memory is kept: the frames of a run made in
this session are in RAM and vanish with the session, and this writes them where
a later one -- or another program -- can read them back with
`Simulation(pdb_file, filename)`.

The atoms of the simulation supply the names, residues and chains, so a format
that records them does. A frame with no unit cell is written as such. An existing
file is overwritten, except the one the simulation itself is reading its frames
from, which is an error.

For a simulation produced by a structure-based model run, the condition the run
was of -- its title, temperature, cosolvent and the sweep of each frame -- is
written alongside the frames in a small companion file, since no trajectory
format has anywhere to put it; see the structure-based models documentation.

## Example

```julia-repl
julia> sim = Simulation("system.pdb", "trajectory.dcd"; step=10);

julia> save_trajectory(sim, "every_tenth.dcd")
"every_tenth.dcd"
```

"""
function save_trajectory(simulation::Simulation, filename::AbstractString; format::AbstractString="")
    if isfile(filename) && any(f -> isfile(f) && samefile(f, filename), _trajectory_files(simulation))
        throw(ArgumentError("Cannot write to $filename: it is the file the frames are being read from."))
    end
    writer = TrajectoryWriter(filename, simulation.atoms; format)
    try
        for frame in simulation
            _write_frame!(writer, positions(frame), frame.unitcell_matrix)
        end
    finally
        close(writer)
        restart!(simulation)
    end
    _save_trajectory_metadata(simulation, filename)
    return filename
end

# Only a simulation whose kind has something further to record writes anything here.
_save_trajectory_metadata(::Simulation, ::AbstractString) = nothing

@testitem "save_trajectory" begin
    using MolSimToolkit, MolSimToolkit.Testing, LazyArtifacts
    using PDBTools
    import Chemfiles

    dir = mktempdir()
    sim = Simulation(test_file("popc_membrane.pdb"), test_file("popc_membrane.dcd"))
    out = save_trajectory(sim, joinpath(dir, "copy.dcd"))
    @test isfile(out)

    back = Simulation(test_file("popc_membrane.pdb"), out)
    @test length(back) == length(sim)
    @test positions(first_frame!(back)) ≈ positions(first_frame!(sim))
    @test positions(get_frame!(back, 3)) ≈ positions(get_frame!(sim, 3))
    # the unit cell survives the round trip
    @test unitcell(get_frame!(back, 3)) ≈ unitcell(get_frame!(sim, 3))

    # only the frames of the range are written, and the simulation is left usable
    part = Simulation(test_file("popc_membrane.pdb"), test_file("popc_membrane.dcd"); step=2)
    out2 = save_trajectory(part, joinpath(dir, "part.dcd"))
    back2 = Simulation(test_file("popc_membrane.pdb"), out2)
    @test length(back2) == 3
    @test positions(first_frame!(back2)) ≈ positions(first_frame!(part))
    @test frame_index(part) == 1

    # a trajectory is not written over itself
    @test_throws ArgumentError save_trajectory(back2, out2)
    @test length(Simulation(test_file("popc_membrane.pdb"), out2)) == 3

    # a frame with no cell does not inherit the cell of the one before it
    writer = MolSimToolkit.TrajectoryWriter(joinpath(dir, "cells.dcd"), [Atom(; name="CA")])
    for cell in ([10.0 0 0; 0 10.0 0; 0 0 10.0], zeros(3, 3))
        MolSimToolkit._write_frame!(writer, [[1.0, 2.0, 3.0]], cell)
    end
    close(writer)
    cells = Simulation([Atom(; name="CA")], joinpath(dir, "cells.dcd"))
    @test unitcell(get_frame!(cells, 1)) ≈ UnitCell([10.0, 10.0, 10.0])
    @test all(==(0), get_frame!(cells, 2).unitcell_matrix)

    # the format can be asked for instead of being read off the extension; an
    # extension Chemfiles does not know is only writable that way
    out3 = save_trajectory(part, joinpath(dir, "part.traj"); format="DCD")
    @test filesize(out3) == filesize(out2)
    @test_throws Chemfiles.ChemfilesError save_trajectory(part, joinpath(dir, "part.unknown"))
end
