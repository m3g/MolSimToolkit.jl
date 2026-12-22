export native_contacts

"""
    native_contacts(atoms::AbstractVector{<:PDBTools.Atom};
        method=:shadow, cutoff=6.0, shadowing_radius=1.0, min_sequence_distance=4,
        unitcell=nothing,
    )

Computes the native residue-residue contact map of a structure, returning a
sorted vector of `(i,j)` tuples of *residue indices* (1-based, in the order in
which the residues appear in `atoms`).

Hydrogen atoms are always ignored. Two residues are in contact if any pair of
their heavy atoms satisfies the criterion of `method`:

- `:shadow`: the shadow map of Noel, Whitford and Onuchic
  (https://doi.org/10.1021/jp300852d), the default of SMOG 2: atoms closer than
  `cutoff` are in contact unless a third atom lies within `shadowing_radius` of
  the segment that joins them. Atoms of residues closer in sequence than
  `min_sequence_distance` do not form contacts, but do cast shadows.
- `:cutoff`: any two heavy atoms closer than `cutoff` are in contact (the
  "CSU-like" cutoff map).

Only residue pairs separated by at least `min_sequence_distance` positions in
the sequence are returned.

If the structure comes from a simulation with periodic boundary conditions, give its
`unitcell`: the structure is then made whole with [`reconstruct_structure!`](@ref),
without modifying `atoms`. It can be `unitcell=true`, to use the cell that `atoms`
carry (as those returned by [`get_atoms`](@ref) do), or a unit cell, as in the
constructor of [`Simulation`](@ref).

!!! warning
    This function is meant for a **single chain**. With more than one:

    - the sequence is the order of the residues in `atoms`, whatever their chain, so
      `min_sequence_distance` also excludes pairs between the end of one chain and the
      beginning of the next;
    - with `unitcell`, a chain can be placed at a periodic image that is not the one
      in contact with the others, and the contacts between chains are then wrong. The
      same can happen, though rarely, to the parts of a chain with missing residues
      (see [`reconstruct_structure!`](@ref)).

    The unit cell carried by `atoms` is not used unless asked for because the PDB files
    of crystal structures have one as well, and are already whole.

These are the native contacts of a [`StructureBasedModel`](@ref).

## Example

```jldoctest
julia> using MolSimToolkit, PDBTools, LazyArtifacts

julia> atoms = read_pdb(PDBTools.test_file("1MJC_native.pdb"), "protein");

julia> contacts = native_contacts(atoms);

julia> length(contacts)
224

julia> length(native_contacts(atoms; method=:cutoff))
237
```

"""
function native_contacts(
    atoms::AbstractVector{<:PDBTools.Atom};
    method::Symbol=:shadow,
    cutoff::Real=6.0,
    shadowing_radius::Real=1.0,
    min_sequence_distance::Integer=4,
    unitcell=nothing,
)
    method in (:shadow, :cutoff) || throw(ArgumentError("""\n
        Unknown contact map method: :$method. Use :shadow or :cutoff.

    """))
    # the heavy atoms, and the index in the sequence of the residue of each one
    x = SVector{3,Float64}[]
    iresidue = Int32[]
    for (ires, residue) in enumerate(PDBTools.eachresidue(atoms)), at in residue
        PDBTools.element(at) == "H" && continue
        push!(x, SVector{3,Float64}(PDBTools.position(at)))
        push!(iresidue, ires)
    end
    isempty(x) && throw(ArgumentError("No heavy atoms found in the given structure."))

    x = _unwrapped(x, _fixed_unitcell(atoms, unitcell))

    # candidate pairs of heavy atoms within the cutoff
    pairs = _pairs_within(x, cutoff)
    neighbors = method == :shadow ? _neighbor_lists(pairs, length(x)) : Vector{Int32}[]

    contacts = Set{Tuple{Int32,Int32}}()
    for (i, j) in pairs
        ri, rj = iresidue[i], iresidue[j]
        abs(ri - rj) >= min_sequence_distance || continue
        if method == :cutoff || !_is_shadowed(x, i, j, neighbors, shadowing_radius)
            push!(contacts, minmax(ri, rj))
        end
    end
    return sort!(collect(contacts))
end

#
# All pairs (i,j), i<j, with |x[i]-x[j]| < cutoff. Uses CellListMap for large
# systems and the direct O(N²) loop for small ones, where it is faster.
#
function _pairs_within(x::AbstractVector{<:SVector{3}}, cutoff::Real)
    n = length(x)
    pairs = Tuple{Int32,Int32}[]
    if n < 500
        c2 = cutoff^2
        for i in 1:n-1, j in i+1:n
            d = x[i] - x[j]
            dot(d, d) < c2 && push!(pairs, (Int32(i), Int32(j)))
        end
    else
        sys = CellListMap.ParticleSystem(;
            xpositions=x, cutoff=cutoff, output=pairs, output_name=:pairs, parallel=false,
        )
        CellListMap.pairwise!(
            function (pair, pairs)
                push!(pairs, (Int32(min(pair.i, pair.j)), Int32(max(pair.i, pair.j))))
                return pairs
            end,
            sys,
        )
        sort!(pairs)
    end
    return pairs
end

# Neighbor lists (within cutoff) of every atom, for the shadowing test
function _neighbor_lists(pairs::AbstractVector{<:Tuple{Integer,Integer}}, n::Integer)
    neighbors = [Int32[] for _ in 1:n]
    for (i, j) in pairs
        push!(neighbors[i], j)
        push!(neighbors[j], i)
    end
    return neighbors
end

#
# Shadowing test: atom k shadows the i-j contact if its center lies within
# `radius` of the segment joining i and j (excluding the segment ends).
#
function _is_shadowed(
    x::AbstractVector{<:SVector{3}}, i::Integer, j::Integer,
    neighbors::Vector{Vector{Int32}}, radius::Real,
)
    xi, xj = x[i], x[j]
    v = xj - xi
    v2 = dot(v, v)
    v2 ≈ 0 && return false
    r2 = radius^2
    # a shadowing atom must be a neighbor of i (it has to be within the segment,
    # which is itself shorter than the cutoff)
    for k in neighbors[i]
        (k == i || k == j) && continue
        w = x[k] - xi
        t = dot(w, v) / v2
        (t <= 0 || t >= 1) && continue # projects outside the segment
        p = w - t * v
        dot(p, p) < r2 && return true
    end
    return false
end

@testitem "native_contacts" begin
    using MolSimToolkit
    using MolSimToolkit: _pairs_within
    using PDBTools
    using PDBToolsBase: Structure
    using LazyArtifacts
    using StaticArrays: SVector
    using Random: MersenneTwister

    ats = read_pdb(PDBTools.test_file("1MJC_native.pdb"), "protein")

    # The shadow map is a subset of the cutoff map with the same cutoff
    cm_cut = native_contacts(ats; method=:cutoff, cutoff=6.0)
    cm_shadow = native_contacts(ats; method=:shadow, cutoff=6.0)
    @test length(cm_shadow) < length(cm_cut)
    @test issubset(cm_shadow, cm_cut)
    @test native_contacts(ats) == cm_shadow
    # each pair of residues appears once, in order
    @test issorted(cm_shadow) && allunique(cm_shadow)
    @test all(1 <= i < j <= length(eachresidue(ats)) for (i, j) in cm_shadow)
    # Sequence separation is respected
    @test all(j - i >= 4 for (i, j) in cm_shadow)
    @test any(j - i == 3 for (i, j) in native_contacts(ats; min_sequence_distance=3))
    # A larger cutoff finds more contacts
    @test length(native_contacts(ats; method=:cutoff, cutoff=8.0)) > length(cm_cut)
    # Hydrogen atoms do not count
    @test native_contacts(select(ats, "not element H")) == cm_shadow

    # A structure broken by the periodic boundaries has the same contacts as the
    # whole one if the unit cell is given, and is not modified
    box = [60.0, 60.0, 60.0]
    broken = copy.(collect(ats))
    xmean = sum(position(at)[1] for at in ats) / length(ats)
    foreach(at -> set_position!(at, position(at) + SVector(position(at)[1] > xmean ? -60.0 : 0.0, 0.0, 0.0)), broken)
    @test native_contacts(broken) != cm_shadow
    @test native_contacts(broken; unitcell=box) == cm_shadow
    @test native_contacts(broken) != cm_shadow
    @test native_contacts(Structure(broken; unitcell=UnitCell(box)); unitcell=true) == cm_shadow
    @test native_contacts(Structure(broken; unitcell=UnitCell(box))) != cm_shadow
    @test_throws ArgumentError native_contacts(broken; unitcell=true)

    @test_throws ArgumentError native_contacts(ats; method=:unknown)
    @test_throws ArgumentError native_contacts(empty(ats))

    # The pair search has two implementations, chosen by size, and they must
    # agree: the direct loop below 500 particles and CellListMap above it.
    rng = MersenneTwister(1)
    brute(p, c) = Set((i, j) for i in 1:length(p)-1, j in 1:length(p)
                      if j > i && sum(abs2, p[i] - p[j]) < c^2)
    for n in (200, 600)   # below and above the threshold, the two branches
        p = [30 * SVector{3,Float64}(rand(rng, 3)) for _ in 1:n]
        @test Set(_pairs_within(p, 6.0)) == brute(p, 6.0)
    end
end
