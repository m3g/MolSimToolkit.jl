#
# Generation of the native contact map and of the topology of a Cα
# structure-based model from a native structure.
#

"""
    native_contacts(atoms::AbstractVector{<:PDBTools.Atom};
        method=:shadow, cutoff=6.0, shadowing_radius=1.0, min_sequence_distance=4,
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

"""
function native_contacts(
    atoms::AbstractVector{<:PDBTools.Atom};
    method::Symbol=:shadow,
    cutoff::Real=6.0,
    shadowing_radius::Real=1.0,
    min_sequence_distance::Integer=4,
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

"""
    StructureBasedModel(atoms::AbstractVector{<:PDBTools.Atom}; kargs...)
    StructureBasedModel(pdbfile::AbstractString; kargs...)
    StructureBasedModel(positions::AbstractVector{<:AbstractVector}, resnames::AbstractVector{<:AbstractString}; kargs...)

Builds the topology of a Cα structure-based (Gō-like) model from a native
structure, returning a [`StructureBasedModel`](@ref).

The bond lengths, angles and dihedral angles of the model are those of the
native structure, and the native contacts are those of its
[`native_contacts`](@ref), with the minima of the 12-10 contact potentials set at
the native Cα-Cα distances.

Given a vector of positions instead of a structure, the positions are taken as
the Cα beads themselves and the contact map is computed from the Cα-Cα
distances: `method` and `shadowing_radius` do not apply, the default `cutoff` is
8 Å, and the `chains` and residue numbers (`resnums`) of the beads can be given
as keyword arguments (default: a single chain, numbered from 1).

## Keyword arguments

- `method`, `cutoff`, `shadowing_radius`, `min_sequence_distance`: forwarded to
  [`native_contacts`](@ref).
- `kb`, `kθ`, `kϕ`: force constants of the bonds (kJ/mol/Å²), angles
  (kJ/mol/rad²) and dihedrals (kJ/mol). Default to the SMOG Cα values of
  200.0, 40.0 and 1.0.
- `ε`: depth of the native contact wells, in kJ/mol (default: 1.0).
- `contact_form`: attractive exponent of the native-contact potential: `10` for
  the SMOG 12-10 form (the default) or `6` for the 12-6 form. Both have their
  minimum at the native distance with depth `ε`, and differ in the width of the
  well. The 12-6 form is what a general-purpose molecular dynamics engine runs
  without tabulated potentials.
- `εnc`, `σnc`: non-native repulsion parameters (default: 1.0 kJ/mol and 4.0 Å).
- `warn_chain_breaks`: warn if the chain had to be broken because consecutive
  beads are not consecutive residues of the same chain, as happens when the
  structure has a gap (default: `true`).

## Example

```julia-repl
julia> using MolSimToolkit, PDBTools, LazyArtifacts

julia> top = StructureBasedModel(read_pdb(PDBTools.test_file("1MJC_native.pdb"), "protein"))
```

"""
function StructureBasedModel(
    atoms::AbstractVector{<:PDBTools.Atom};
    method::Symbol=:shadow,
    cutoff::Real=6.0,
    shadowing_radius::Real=1.0,
    min_sequence_distance::Integer=4,
    kargs...
)
    cas = filter(at -> PDBTools.name(at) == "CA", atoms)
    isempty(cas) && throw(ArgumentError("No CA atoms found in the given structure."))
    nres = length(PDBTools.eachresidue(atoms))
    length(cas) == nres || throw(ArgumentError("""\n
        Found $(length(cas)) CA atoms for $nres residues: the structure must have
        exactly one CA atom per residue to be coarse-grained into a Cα model.

    """))
    contact_map = native_contacts(atoms; method, cutoff, shadowing_radius, min_sequence_distance)
    positions = [SVector{3,Float64}(PDBTools.position(at)) for at in cas]
    return _structure_based_model(
        positions,
        [PDBTools.resname(at) for at in cas],
        [PDBTools.chain(at) for at in cas],
        Int32[PDBTools.resnum(at) for at in cas],
        contact_map;
        kargs...
    )
end

StructureBasedModel(pdbfile::AbstractString; kargs...) =
    StructureBasedModel(PDBTools.read_pdb(pdbfile, "protein"); kargs...)

function StructureBasedModel(
    positions::AbstractVector{<:AbstractVector},
    resnames::AbstractVector{<:AbstractString};
    chains::AbstractVector{<:AbstractString}=fill("A", length(positions)),
    resnums::AbstractVector{<:Integer}=collect(Int32, 1:length(positions)),
    cutoff::Real=8.0,
    min_sequence_distance::Integer=4,
    kargs...
)
    x = [SVector{3,Float64}(p) for p in positions]
    for (what, v) in (("residue names", resnames), ("chains", chains), ("residue numbers", resnums))
        length(v) == length(x) || throw(ArgumentError("Got $(length(v)) $what for $(length(x)) beads."))
    end
    contact_map = filter(((i, j),) -> j - i >= min_sequence_distance, _pairs_within(x, cutoff))
    return _structure_based_model(x, resnames, chains, Int32.(resnums), contact_map; kargs...)
end

function _structure_based_model(
    x::Vector{SVector{3,Float64}},
    resnames::AbstractVector{<:AbstractString},
    chains::AbstractVector{<:AbstractString},
    resnums::AbstractVector{Int32},
    contact_map::AbstractVector{<:Tuple{Integer,Integer}};
    kb::Real=SMOG_CA_DEFAULTS.kb,
    kθ::Real=SMOG_CA_DEFAULTS.kθ,
    kϕ::Real=SMOG_CA_DEFAULTS.kϕ,
    ε::Real=SMOG_CA_DEFAULTS.ε,
    εnc::Real=SMOG_CA_DEFAULTS.εnc,
    σnc::Real=SMOG_CA_DEFAULTS.σnc,
    contact_form::Integer=10,
    warn_chain_breaks::Bool=true,
)
    contact_form in (6, 10) || throw(ArgumentError("""\n
        The contact form must be 10 (12-10 potential) or 6 (12-6 potential), got $contact_form.

    """))
    n = length(x)
    #
    # Two beads are bonded only if they are consecutive residues of the same
    # chain: a gap in the residue numbering (a disordered region missing from
    # the structure), or residues given out of order, must not produce a bond,
    # which would otherwise be a bond of tens of Å between the two sides of the
    # gap. The chain of the model is broken at every such position.
    #
    bonded(i) = i < n && chains[i] == chains[i+1] && resnums[i+1] == resnums[i] + 1
    if warn_chain_breaks
        breaks = [i for i in 1:n-1 if !bonded(i)]
        if !isempty(breaks)
            @warn """

                The chain of the structure-based model was broken at $(length(breaks)) position(s),
                where consecutive beads are not consecutive residues of the same chain:
                $(join(["$(chains[i])$(resnums[i])->$(chains[i+1])$(resnums[i+1])" for i in breaks], ", ")).
                No bonds, angles or dihedrals were created across those positions. Gaps in a
                structure used to build a structure-based model are usually best filled in
                beforehand.

            """
        end
    end
    bonds = SBMBond[]
    for i in 1:n-1
        bonded(i) || continue
        push!(bonds, SBMBond(i, i + 1, norm(x[i+1] - x[i]), kb))
    end
    angles = SBMAngle[]
    for i in 1:n-2
        (bonded(i) && bonded(i + 1)) || continue
        push!(angles, SBMAngle(i, i + 1, i + 2, _angle(x[i], x[i+1], x[i+2]), kθ))
    end
    dihedrals = SBMDihedral[]
    for i in 1:n-3
        (bonded(i) && bonded(i + 1) && bonded(i + 2)) || continue
        ϕ = _dihedral(x[i], x[i+1], x[i+2], x[i+3])
        # the SMOG Cα model uses two terms per dihedral, with n = 1 and n = 3
        push!(dihedrals, SBMDihedral(i, i + 1, i + 2, i + 3, ϕ, kϕ, 1))
        push!(dihedrals, SBMDihedral(i, i + 1, i + 2, i + 3, ϕ, kϕ / 2, 3))
    end
    contacts = SBMContact[]
    for (i, j) in contact_map
        push!(contacts, SBMContact(i, j, ε, norm(x[j] - x[i])))
    end
    exclusions = Tuple{Int32,Int32}[(c.i, c.j) for c in contacts]
    append!(exclusions, _bonded_exclusions(bonds, n, SMOG_CA_DEFAULTS.nrexcl))
    return StructureBasedModel(
        fill("CA", n), collect(String, resnames), collect(Int32, resnums),
        collect(String, chains), fill(1.0, n),
        bonds, angles, dihedrals, contacts, exclusions, εnc, σnc, Int(contact_form),
    )
end

@testitem "contact map and topology generation" begin
    using MolSimToolkit
    using MolSimToolkit.StructureBasedModels: native_contacts, natoms, ncontacts
    using PDBTools
    using LazyArtifacts
    using StaticArrays: SVector

    ats = read_pdb(PDBTools.test_file("1MJC_native.pdb"), "protein")

    # The shadow map is a subset of the cutoff map with the same cutoff
    cm_cut = native_contacts(ats; method=:cutoff, cutoff=6.0)
    cm_shadow = native_contacts(ats; method=:shadow, cutoff=6.0)
    @test length(cm_shadow) <= length(cm_cut)
    @test issubset(cm_shadow, cm_cut)
    # Sequence separation is respected
    @test all(abs(j - i) >= 4 for (i, j) in cm_shadow)
    # A larger cutoff finds more contacts
    @test length(native_contacts(ats; method=:cutoff, cutoff=8.0)) >= length(cm_cut)

    top = StructureBasedModel(ats)
    @test natoms(top) == length(eachresidue(ats))
    @test length(top.bonds) == natoms(top) - 1
    @test length(top.angles) == natoms(top) - 2
    @test length(top.dihedrals) == 2 * (natoms(top) - 3)
    @test ncontacts(top) == length(cm_shadow)
    # bond lengths are the native Cα-Cα distances, ≈ 3.8 Å
    @test all(3.7 < b.r0 < 3.95 for b in top.bonds)

    # Two chains: no bonded terms across the chain break
    ats2 = read_pdb(PDBTools.test_file("dimer.pdb"), "protein")
    nchains = length(unique(chain.(ats2)))
    if nchains > 1 && length(filter(at -> name(at) == "CA", ats2)) == length(eachresidue(ats2))
        top2 = StructureBasedModel(ats2; warn_chain_breaks=false)
        @test length(top2.bonds) <= natoms(top2) - nchains
    end

    # A structure with gaps in the residue numbering must not produce bonds
    # across the gaps: 2RN2_native has ten of them (and residues out of order),
    # while 2RN2_clean has none. Without the chain-break test, the gaps would
    # produce "bonds" tens of Å long.
    gapped = read_pdb(PDBTools.test_file("2RN2_native.pdb"), "protein")
    clean = read_pdb(PDBTools.test_file("2RN2_clean.pdb"), "protein")
    top_gapped = @test_logs (:warn,) match_mode = :any StructureBasedModel(gapped)
    top_clean = StructureBasedModel(clean)
    @test natoms(top_gapped) == natoms(top_clean)
    @test length(top_gapped.bonds) < length(top_clean.bonds)
    @test length(top_clean.bonds) == natoms(top_clean) - 1
    # every bond is a real peptide-bond Cα-Cα distance (the shortest ones are
    # the cis peptide bonds of the prolines, at ≈ 2.9 Å)
    @test all(2.8 < b.r0 < 3.95 for b in top_gapped.bonds)
    @test all(2.8 < b.r0 < 3.95 for b in top_clean.bonds)
    # and every such structure warns, not only the first one of the session
    @test_logs (:warn,) match_mode = :any StructureBasedModel(gapped)
    # the warning can be silenced
    @test_logs StructureBasedModel(gapped; warn_chain_breaks=false)

    # the model can be built from a file as well as from the atoms
    from_file = StructureBasedModel(PDBTools.test_file("1MJC_native.pdb"))
    @test natoms(from_file) == natoms(top)
    @test ncontacts(from_file) == ncontacts(top)

    # The pair search has two implementations, chosen by size, and they must
    # agree: the direct loop below 500 particles and CellListMap above it.
    using MolSimToolkit.StructureBasedModels: _pairs_within
    using Random: MersenneTwister
    rng = MersenneTwister(1)
    brute(p, c) = Set((i, j) for i in 1:length(p)-1, j in 1:length(p)
                      if j > i && sum(abs2, p[i] - p[j]) < c^2)
    for n in (200, 600)   # below and above the threshold, the two branches
        p = [30 * SVector{3,Float64}(rand(rng, 3)) for _ in 1:n]
        @test Set(_pairs_within(p, 6.0)) == brute(p, 6.0)
    end

    # the positions-and-names constructor finds the contacts of a chain long
    # enough to have any: a four-bead square has none at a separation of 4.
    # This is an α-helical Cα trace: 100° and 1.5 Å per residue, on a 2.3 Å
    # radius, which puts i,i+4 at about 6 Å.
    coords = [SVector(2.3 * cos(deg2rad(100k)), 2.3 * sin(deg2rad(100k)), 1.5k) for k in 1:20]
    helix = StructureBasedModel(coords, fill("ALA", 20))
    @test natoms(helix) == 20
    @test ncontacts(helix) > 0
    @test all(c.j - c.i >= 4 for c in helix.contacts)
    @test_throws ArgumentError StructureBasedModel(coords, fill("ALA", 19))
    @test_throws ArgumentError StructureBasedModel(coords, fill("ALA", 20); chains=["A"])
end
