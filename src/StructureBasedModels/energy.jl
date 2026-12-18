#
# Energy of a structure-based model.
#
# All functions take the positions as a vector of 3D vectors, in Å, and return
# energies in kJ/mol.
#

# Angle, in radians, defined by three positions
function _angle(x1::AbstractVector, x2::AbstractVector, x3::AbstractVector)
    v1 = x1 - x2
    v2 = x3 - x2
    c = dot(v1, v2) / (norm(v1) * norm(v2))
    return acos(clamp(c, -one(c), one(c)))
end

#
# Dihedral angle, in radians, in the IUPAC/GROMACS sign convention (the same as
# `PDBToolsBase.dihedral`). The sign matters: the reference angles of a SMOG
# topology file follow this convention.
#
function _dihedral(x1::AbstractVector, x2::AbstractVector, x3::AbstractVector, x4::AbstractVector)
    b1 = x2 - x1
    b2 = x3 - x2
    b3 = x4 - x3
    n1 = cross(b1, b2)
    n2 = cross(b2, b3)
    m = cross(b2 / norm(b2), n1)
    return atan(dot(m, n2), dot(n1, n2))
end

# Individual terms, as functions of the distance/angle
_bond_energy(b::SBMBond, r) = (b.k / 2) * (r - b.r0)^2
_angle_energy(a::SBMAngle, θ) = (a.kθ / 2) * (θ - a.θ0)^2
_dihedral_energy(d::SBMDihedral, ϕ) = d.kϕ * (1 - cos(d.n * (ϕ - d.ϕ0)))

#
# Native contact with its minimum of depth ε at σ, for a repulsive exponent of
# 12 and an attractive exponent m:
#
#   E = ε [ (m/(12-m)) (σ/r)^12 - (12/(12-m)) (σ/r)^m ]
#
# which for m = 10 is the SMOG form ε[5(σ/r)^12 - 6(σ/r)^10] and for m = 6 the
# Lennard-Jones form ε[(σ/r)^12 - 2(σ/r)^6].
#
function _contact_energy(c::SBMContact, r2, m::Integer=10)
    s2 = (c.σ^2) / r2
    sm = s2^(m ÷ 2)
    s12 = s2^6
    a = m / (12 - m)
    b = 12 / (12 - m)
    return c.ε * (a * s12 - b * sm)
end

_repulsion_energy(εnc, σnc, r2) = εnc * ((σnc^2 / r2)^6)

"""
    energy_components(top::StructureBasedModel, x::AbstractVector; cutoff=Inf, index=SBMIndex(top))

Computes the energy of the configuration `x` (a vector of 3D positions, in Å)
of the structure-based model `top`, returning a named tuple with the
contributions of each term and the total, in kJ/mol:

`(; bonds, angles, dihedrals, contacts, repulsion, total)`

The `repulsion` term (the non-native excluded volume) is computed for every pair
of beads that is not in the exclusion list of the topology. With `cutoff=Inf`
(the default) all pairs are considered, which for the small systems typical of
structure-based models is faster than building cell lists; set a finite `cutoff`
(in Å) to use cell lists instead.

## Example

```julia-repl
julia> atoms = read_pdb("native.pdb", "protein");

julia> top = StructureBasedModel(atoms);

julia> x = [SVector{3,Float64}(position(at)) for at in atoms if PDBTools.name(at) == "CA"];

julia> energy_components(top, x)
```

"""
function energy_components(
    top::StructureBasedModel, x::AbstractVector;
    cutoff::Real=Inf, index::SBMIndex=SBMIndex(top),
)
    length(x) == natoms(top) || throw(ArgumentError("""\n
        Got $(length(x)) positions for a topology with $(natoms(top)) beads.

    """))
    ebonds = 0.0
    for b in top.bonds
        ebonds += _bond_energy(b, norm(x[b.j] - x[b.i]))
    end
    eangles = 0.0
    for a in top.angles
        eangles += _angle_energy(a, _angle(x[a.i], x[a.j], x[a.k]))
    end
    edihedrals = 0.0
    for d in top.dihedrals
        edihedrals += _dihedral_energy(d, _dihedral(x[d.i], x[d.j], x[d.k], x[d.l]))
    end
    econtacts = 0.0
    for c in top.contacts
        dx = x[c.j] - x[c.i]
        econtacts += _contact_energy(c, dot(dx, dx), top.contact_exponent)
    end
    erep = _repulsion(top, x, index, cutoff)
    return (
        bonds=ebonds, angles=eangles, dihedrals=edihedrals,
        contacts=econtacts, repulsion=erep,
        total=ebonds + eangles + edihedrals + econtacts + erep,
    )
end

"""
    energy(top::StructureBasedModel, x::AbstractVector; cutoff=Inf, index=SBMIndex(top))

Total energy, in kJ/mol, of the configuration `x` of the structure-based model
`top`. See [`energy_components`](@ref) for the individual contributions.

"""
energy(top::StructureBasedModel, x::AbstractVector; kargs...) = energy_components(top, x; kargs...).total

# Non-native repulsion over all non-excluded pairs
function _repulsion(top::StructureBasedModel, x::AbstractVector, index::SBMIndex, cutoff::Real)
    n = natoms(top)
    e = 0.0
    if isinf(cutoff)
        for i in 1:n-1
            exc = index.excluded[i]
            for j in i+1:n
                insorted(Int32(j), exc) && continue
                dx = x[i] - x[j]
                e += _repulsion_energy(top.εnc, top.σnc, dot(dx, dx))
            end
        end
    else
        sys = CellListMap.ParticleSystem(;
            xpositions=x, cutoff=cutoff, output=0.0, output_name=:energy, parallel=false,
        )
        e = CellListMap.pairwise!(
            function (pair, e)
                i, j = minmax(pair.i, pair.j)
                insorted(Int32(j), index.excluded[i]) && return e
                return e + _repulsion_energy(top.εnc, top.σnc, pair.d2)
            end,
            sys,
        )
    end
    return e
end

"""
    bead_energy(top::StructureBasedModel, x::AbstractVector, i::Integer; cutoff=Inf, index=SBMIndex(top))

Sum of all the energy terms that involve bead `i`: the bonds, angles, dihedrals
and native contacts in which it participates, and its non-native repulsion with
every other non-excluded bead. This is the quantity needed to compute the energy
change of a Monte-Carlo move that displaces a single bead.

"""
function bead_energy(
    top::StructureBasedModel, x::AbstractVector, i::Integer;
    cutoff::Real=Inf, index::SBMIndex=SBMIndex(top),
)
    e = 0.0
    for ib in index.bonds[i]
        b = top.bonds[ib]
        e += _bond_energy(b, norm(x[b.j] - x[b.i]))
    end
    for ia in index.angles[i]
        a = top.angles[ia]
        e += _angle_energy(a, _angle(x[a.i], x[a.j], x[a.k]))
    end
    for id in index.dihedrals[i]
        d = top.dihedrals[id]
        e += _dihedral_energy(d, _dihedral(x[d.i], x[d.j], x[d.k], x[d.l]))
    end
    for ic in index.contacts[i]
        c = top.contacts[ic]
        dx = x[c.j] - x[c.i]
        e += _contact_energy(c, dot(dx, dx), top.contact_exponent)
    end
    # non-native repulsion of bead i with all the others
    exc = index.excluded[i]
    c2 = isinf(cutoff) ? Inf : cutoff^2
    xi = x[i]
    for j in eachindex(x)
        j == i && continue
        insorted(Int32(j), exc) && continue
        dx = xi - x[j]
        d2 = dot(dx, dx)
        d2 > c2 && continue
        e += _repulsion_energy(top.εnc, top.σnc, d2)
    end
    return e
end

"""
    fraction_of_native_contacts(top::StructureBasedModel, x::AbstractVector; γ=1.2)

Fraction `Q` of the native contacts of `top` that are formed in the
configuration `x`: a contact is formed if the distance between its beads is
smaller than `γ` times the distance of its minimum.

"""
function fraction_of_native_contacts(top::StructureBasedModel, x::AbstractVector; γ::Real=1.2)
    ncontacts(top) == 0 && return 0.0
    nformed = 0
    for c in top.contacts
        dx = x[c.j] - x[c.i]
        dot(dx, dx) < (γ * c.σ)^2 && (nformed += 1)
    end
    return nformed / ncontacts(top)
end

"""
    radius_of_gyration(x::AbstractVector)

Radius of gyration, in Å, of a set of positions of equal mass.

"""
function radius_of_gyration(x::AbstractVector)
    isempty(x) && throw(ArgumentError("Empty set of positions."))
    c = sum(x) / length(x)
    return sqrt(sum(p -> dot(p - c, p - c), x) / length(x))
end

@testitem "SBM energy" begin
    using MolSimToolkit
    using MolSimToolkit.StructureBasedModels: SBMIndex, energy, energy_components,
        bead_energy, fraction_of_native_contacts, radius_of_gyration, _angle, _dihedral,
        natoms
    using PDBTools
    using LazyArtifacts
    import PDBToolsBase
    using StaticArrays: SVector
    using Random: Xoshiro

    # Analytical checks of the geometry functions
    @test _angle(SVector(1.0, 0, 0), SVector(0.0, 0, 0), SVector(0.0, 1, 0)) ≈ π / 2
    @test _angle(SVector(1.0, 0, 0), SVector(0.0, 0, 0), SVector(-1.0, 0, 0)) ≈ π
    # trans dihedral
    @test abs(_dihedral(SVector(0.0, 1, 0), SVector(0.0, 0, 0), SVector(1.0, 0, 0), SVector(1.0, -1, 0))) ≈ π
    # cis dihedral
    @test abs(_dihedral(SVector(0.0, 1, 0), SVector(0.0, 0, 0), SVector(1.0, 0, 0), SVector(1.0, 1, 0))) < 1e-10
    # The sign convention must be the one of PDBToolsBase.dihedral, which is the
    # one of the reference angles stored in a SMOG topology file: getting it
    # wrong leaves the dihedrals of a structure read from such a file far from
    # their minima, without any other symptom.
    let rng = Xoshiro(0xBAD)
        for _ in 1:200
            p = [SVector{3,Float64}(randn(rng), randn(rng), randn(rng)) for _ in 1:4]
            @test mod(rad2deg(_dihedral(p...)) - PDBToolsBase.dihedral(p...) + 180, 360) - 180 ≈ 0 atol = 1e-6
        end
    end

    ats = read_pdb(PDBTools.test_file("1MJC_native.pdb"), "protein")
    top = StructureBasedModel(ats)
    x = [SVector{3,Float64}(position(at)) for at in ats if name(at) == "CA"]

    # In the native structure every bonded term is at its minimum and every
    # contact is at the bottom of its well: E = -ε*ncontacts + repulsion
    e = energy_components(top, x)
    @test e.bonds < 1e-18
    @test e.angles < 1e-18
    @test e.dihedrals < 1e-18
    @test e.contacts ≈ -1.0 * length(top.contacts)
    @test e.repulsion >= 0
    @test e.total ≈ e.bonds + e.angles + e.dihedrals + e.contacts + e.repulsion
    @test energy(top, x) ≈ e.total
    @test fraction_of_native_contacts(top, x) == 1.0

    # The cell-list and the naive evaluations of the repulsion agree
    e_cut = energy_components(top, x; cutoff=30.0)
    @test e_cut.repulsion ≈ e.repulsion rtol = 1e-6

    # bead_energy accounts for every term that involves a bead: displacing a bead
    # changes the total energy by exactly the change of its bead_energy
    index = SBMIndex(top)
    i = 10
    e0 = energy(top, x; index)
    eb0 = bead_energy(top, x, i; index)
    x2 = copy(x)
    x2[i] += SVector(0.7, -0.3, 0.2)
    e1 = energy(top, x2; index)
    eb1 = bead_energy(top, x2, i; index)
    @test (e1 - e0) ≈ (eb1 - eb0) rtol = 1e-8

    # radius of gyration of a cube of side 2 centered at the origin
    corners = [SVector(x, y, z) for x in (-1.0, 1.0), y in (-1.0, 1.0), z in (-1.0, 1.0)]
    @test radius_of_gyration(vec(corners)) ≈ sqrt(3.0)
    @test radius_of_gyration(x) > 0
end
