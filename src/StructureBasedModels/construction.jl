#
# Construction of a Cα structure-based model from a native structure.
#

"""
    StructureBasedModel(atoms::AbstractVector{<:PDBTools.Atom}; kargs...)
    StructureBasedModel(pdbfile::AbstractString; kargs...)
    StructureBasedModel(positions::AbstractVector{<:AbstractVector}, resnames::AbstractVector{<:AbstractString}; kargs...)

Builds a Cα structure-based (Gō-like) model from a native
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
- `unitcell`: the unit cell of the structure, if it is broken by periodic boundary
  conditions, as in [`native_contacts`](@ref) (default: `nothing`).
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

julia> sbm = StructureBasedModel(read_pdb(PDBTools.test_file("1MJC_native.pdb"), "protein"))
```

"""
function StructureBasedModel(
    atoms::AbstractVector{<:PDBTools.Atom};
    method::Symbol=:shadow,
    cutoff::Real=6.0,
    shadowing_radius::Real=1.0,
    min_sequence_distance::Integer=4,
    unitcell=nothing,
    kargs...
)
    cas = filter(at -> PDBTools.name(at) == "CA", atoms)
    isempty(cas) && throw(ArgumentError("No CA atoms found in the given structure."))
    nres = length(PDBTools.eachresidue(atoms))
    length(cas) == nres || throw(ArgumentError("""\n
        Found $(length(cas)) CA atoms for $nres residues: the structure must have
        exactly one CA atom per residue to be coarse-grained into a Cα model.

    """))
    cell = _fixed_unitcell(atoms, unitcell)
    contact_map = native_contacts(atoms; method, cutoff, shadowing_radius, min_sequence_distance, unitcell=cell)
    positions = _unwrapped([SVector{3,Float64}(PDBTools.position(at)) for at in cas], cell)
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

@testitem "SBM construction" begin
    using MolSimToolkit
    using MolSimToolkit.StructureBasedModels: natoms, ncontacts
    using PDBTools
    using LazyArtifacts
    using StaticArrays: SVector

    ats = read_pdb(PDBTools.test_file("1MJC_native.pdb"), "protein")

    sbm = StructureBasedModel(ats)
    @test natoms(sbm) == length(eachresidue(ats))
    @test length(sbm.bonds) == natoms(sbm) - 1
    @test length(sbm.angles) == natoms(sbm) - 2
    @test length(sbm.dihedrals) == 2 * (natoms(sbm) - 3)
    @test [(c.i, c.j) for c in sbm.contacts] == native_contacts(ats)
    # bond lengths are the native Cα-Cα distances, ≈ 3.8 Å
    @test all(3.7 < b.r0 < 3.95 for b in sbm.bonds)

    # Two chains: no bonded terms across the chain break
    ats2 = read_pdb(PDBTools.test_file("dimer.pdb"), "protein")
    nchains = length(unique(chain.(ats2)))
    if nchains > 1 && length(filter(at -> name(at) == "CA", ats2)) == length(eachresidue(ats2))
        sbm2 = StructureBasedModel(ats2; warn_chain_breaks=false)
        @test length(sbm2.bonds) <= natoms(sbm2) - nchains
    end

    # A structure with gaps in the residue numbering must not produce bonds
    # across the gaps: 2RN2_native has ten of them (and residues out of order),
    # while 2RN2_clean has none. Without the chain-break test, the gaps would
    # produce "bonds" tens of Å long.
    gapped = read_pdb(PDBTools.test_file("2RN2_native.pdb"), "protein")
    clean = read_pdb(PDBTools.test_file("2RN2_clean.pdb"), "protein")
    sbm_gapped = @test_logs (:warn,) match_mode = :any StructureBasedModel(gapped)
    sbm_clean = StructureBasedModel(clean)
    @test natoms(sbm_gapped) == natoms(sbm_clean)
    @test length(sbm_gapped.bonds) < length(sbm_clean.bonds)
    @test length(sbm_clean.bonds) == natoms(sbm_clean) - 1
    # every bond is a real peptide-bond Cα-Cα distance (the shortest ones are
    # the cis peptide bonds of the prolines, at ≈ 2.9 Å)
    @test all(2.8 < b.r0 < 3.95 for b in sbm_gapped.bonds)
    @test all(2.8 < b.r0 < 3.95 for b in sbm_clean.bonds)
    # and every such structure warns, not only the first one of the session
    @test_logs (:warn,) match_mode = :any StructureBasedModel(gapped)
    # the warning can be silenced
    @test_logs StructureBasedModel(gapped; warn_chain_breaks=false)

    # and from a structure broken by periodic boundary conditions
    xmean = sum(position(at)[1] for at in ats) / length(ats)
    broken = copy.(collect(ats))
    foreach(at -> set_position!(at, position(at) + SVector(position(at)[1] > xmean ? -60.0 : 0.0, 0.0, 0.0)), broken)
    whole = StructureBasedModel(broken; unitcell=[60.0, 60.0, 60.0])
    @test [(c.i, c.j) for c in whole.contacts] == [(c.i, c.j) for c in sbm.contacts]
    @test all(a.r0 ≈ b.r0 for (a, b) in zip(whole.bonds, sbm.bonds))
    @test all(a.σ ≈ b.σ for (a, b) in zip(whole.contacts, sbm.contacts))

    # the model can be built from a file as well as from the atoms
    from_file = StructureBasedModel(PDBTools.test_file("1MJC_native.pdb"))
    @test natoms(from_file) == natoms(sbm)
    @test ncontacts(from_file) == ncontacts(sbm)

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
