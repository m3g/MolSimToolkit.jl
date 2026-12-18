#
# Structure-Based Model (SBM) topology: the parameters of a Cα (or, in general,
# one-bead-per-site) Gō-like model, in the functional form used by SMOG.
#
# Internal units
# --------------
# - lengths: Å
# - energies: kJ/mol  (SMOG sets ε = 1 kJ/mol for the contacts, such that the
#   reduced temperatures of the SBM literature, T ≈ 100-130, are recovered with
#   the Boltzmann constant in kJ/mol/K)
# - angles: radians (converted from the degrees used in the GROMACS/SMOG files)
#

"""
    SBMBond

Harmonic bond of a structure-based model: `E = (k/2)*(r - r0)^2`, with `r0` in Å
and `k` in kJ/mol/Å².

"""
struct SBMBond
    i::Int32
    j::Int32
    r0::Float64
    k::Float64
end

"""
    SBMAngle

Harmonic angle of a structure-based model: `E = (k/2)*(θ - θ0)^2`, with `θ0` in
radians and `k` in kJ/mol/rad².

"""
struct SBMAngle
    i::Int32
    j::Int32
    k::Int32
    θ0::Float64
    kθ::Float64
end

"""
    SBMDihedral

Periodic dihedral of a structure-based model: `E = kϕ*(1 - cos(n*(ϕ - ϕ0)))`,
with `ϕ0` in radians and `kϕ` in kJ/mol. The standard SMOG Cα model assigns to
each dihedral two terms, with `n = 1` and `n = 3`, the second with half the
force constant of the first.

"""
struct SBMDihedral
    i::Int32
    j::Int32
    k::Int32
    l::Int32
    ϕ0::Float64
    kϕ::Float64
    n::Int32
end

"""
    SBMContact

Native contact of a structure-based model, with the 12-10 functional form:

`E = ε*(5*(σ/r)^12 - 6*(σ/r)^10)`

such that the minimum is `-ε` at `r = σ`. `σ` is in Å and `ε` in kJ/mol.

"""
struct SBMContact
    i::Int32
    j::Int32
    ε::Float64
    σ::Float64
end

"""
    StructureBasedModel

Parameters of a structure-based (Gō-like) model. Construct it from a structure
with [`StructureBasedModel`](@ref), or read it from a SMOG/GROMACS topology
file with `read_smog_topology`, from
[`StructureBasedModels.GromacsInterface`](@ref).

## Fields

- `names`, `resnames`, `resnums`, `chains`, `masses`: per-bead identification.
- `bonds`, `angles`, `dihedrals`: bonded terms, as vectors of `SBMBond`,
  `SBMAngle` and `SBMDihedral`. These hold the indices and the parameters of
  one term each; they are built with the model and are not constructed by hand.
- `contacts`: native contacts, as a vector of `SBMContact`.
- `exclusions`: pairs excluded from the non-native repulsion (the native
  contacts and the bonded neighbors within `nrexcl` bonds).
- `εnc`, `σnc`: the non-native repulsion `E = εnc*(σnc/r)^12`, applied to every
  pair that is not excluded.
- `contact_exponent`: attractive exponent of the native-contact potential, `10`
  for the standard SMOG 12-10 form (the default) or `6` for the 12-6 variant;
  set it with the `contact_form` keyword of the constructor.

Lengths are in Å, energies in kJ/mol and angles in radians.

"""
struct StructureBasedModel
    names::Vector{String}
    resnames::Vector{String}
    resnums::Vector{Int32}
    chains::Vector{String}
    masses::Vector{Float64}
    bonds::Vector{SBMBond}
    angles::Vector{SBMAngle}
    dihedrals::Vector{SBMDihedral}
    contacts::Vector{SBMContact}
    exclusions::Vector{Tuple{Int32,Int32}}
    εnc::Float64
    σnc::Float64
    # attractive exponent of the native-contact potential: 10 for the standard
    # SMOG 12-10 form, 6 for the 12-6 variant. The repulsive exponent is 12 in
    # both cases, and both have their minimum at σ with depth ε.
    contact_exponent::Int
end

# Keeps the 12-10 form as the default, so that every existing call is unchanged
StructureBasedModel(
    names, resnames, resnums, chains, masses,
    bonds, angles, dihedrals, contacts, exclusions, εnc, σnc,
) = StructureBasedModel(
    names, resnames, resnums, chains, masses,
    bonds, angles, dihedrals, contacts, exclusions, εnc, σnc, 10,
)

"""
    natoms(top::StructureBasedModel)

Number of beads (sites) of the model.

"""
natoms(top::StructureBasedModel) = length(top.names)

"""
    ncontacts(top::StructureBasedModel)

Number of native contacts of the model.

"""
ncontacts(top::StructureBasedModel) = length(top.contacts)

function Base.show(io::IO, ::MIME"text/plain", top::StructureBasedModel)
    print(io, chomp("""
    StructureBasedModel with $(natoms(top)) beads and $(ncontacts(top)) native contacts.
        bonds: $(length(top.bonds))
        angles: $(length(top.angles))
        dihedrals: $(length(top.dihedrals))
        exclusions: $(length(top.exclusions))
        non-native repulsion: εnc = $(top.εnc) kJ/mol, σnc = $(top.σnc) Å
    """))
end

#
# Per-bead lookup tables, used to compute local energy changes in Monte-Carlo
# moves and to skip excluded pairs in the non-bonded loop. Built once from the
# topology, and shared (read-only) by all replicas.
#
struct SBMIndex
    bonds::Vector{Vector{Int32}}       # indices of the bonds that involve each bead
    angles::Vector{Vector{Int32}}
    dihedrals::Vector{Vector{Int32}}
    contacts::Vector{Vector{Int32}}
    excluded::Vector{Vector{Int32}}    # sorted list of beads excluded from the repulsion
end

#
# Pairs excluded from the non-native repulsion: every pair of beads separated by
# at most `nrexcl` bonds. Lives here rather than in the GROMACS interface
# because it defines the model itself -- the SMOG writer only reports it.
#
#
# All pairs separated by up to `nrexcl` bonds, which GROMACS excludes implicitly
# from the non-bonded interactions.
#
function _bonded_exclusions(bonds::AbstractVector{SBMBond}, n::Integer, nrexcl::Integer)
    exclusions = Tuple{Int32,Int32}[]
    nrexcl < 1 && return exclusions
    neighbors = [Int32[] for _ in 1:n]
    for b in bonds
        push!(neighbors[b.i], b.j)
        push!(neighbors[b.j], b.i)
    end
    # breadth-first search up to nrexcl bonds from each bead
    reached = Int32[]
    frontier = Int32[]
    next = Int32[]
    for i in 1:n
        empty!(reached)
        empty!(frontier)
        push!(frontier, Int32(i))
        push!(reached, Int32(i))
        for _ in 1:nrexcl
            empty!(next)
            for a in frontier, b in neighbors[a]
                if !(b in reached)
                    push!(reached, b)
                    push!(next, b)
                end
            end
            isempty(next) && break
            copy!(frontier, next)
        end
        for j in reached
            j > i && push!(exclusions, (Int32(i), j))
        end
    end
    return exclusions
end

function SBMIndex(top::StructureBasedModel)
    n = natoms(top)
    bonds = [Int32[] for _ in 1:n]
    angles = [Int32[] for _ in 1:n]
    dihedrals = [Int32[] for _ in 1:n]
    contacts = [Int32[] for _ in 1:n]
    excluded = [Int32[] for _ in 1:n]
    for (ib, b) in enumerate(top.bonds)
        push!(bonds[b.i], ib)
        push!(bonds[b.j], ib)
    end
    for (ia, a) in enumerate(top.angles)
        push!(angles[a.i], ia)
        push!(angles[a.j], ia)
        push!(angles[a.k], ia)
    end
    for (id, d) in enumerate(top.dihedrals)
        push!(dihedrals[d.i], id)
        push!(dihedrals[d.j], id)
        push!(dihedrals[d.k], id)
        push!(dihedrals[d.l], id)
    end
    for (ic, c) in enumerate(top.contacts)
        push!(contacts[c.i], ic)
        push!(contacts[c.j], ic)
    end
    for (i, j) in top.exclusions
        push!(excluded[i], j)
        push!(excluded[j], i)
    end
    for e in excluded
        sort!(e)
        unique!(e)
    end
    return SBMIndex(bonds, angles, dihedrals, contacts, excluded)
end

"""
    isexcluded(index::SBMIndex, i::Integer, j::Integer)

Returns `true` if the pair `(i,j)` is excluded from the non-native repulsion.

"""
isexcluded(index::SBMIndex, i::Integer, j::Integer) = insorted(Int32(j), index.excluded[i])

#
# Default parameters of the SMOG Cα model (converted to the Å/kJ/mol units used
# here from the nm/kJ/mol units of the SMOG topology files).
#
"""
    StructureBasedModels.contact_form(model::StructureBasedModel, m::Integer)

Internal: reached as the `contact_form` keyword of
[`StructureBasedModel`](@ref). A copy of `model` with the attractive exponent of the native-contact potential set
to `m`: `10` for the standard SMOG 12-10 form or `6` for the 12-6 variant. Both
have their minimum at σ with depth ε, so the native-state energy is unchanged;
only the width of the wells differs.

The 12-6 variant is what a general-purpose molecular dynamics engine can run
without tabulated potentials, and is provided so that a model can be compared
against one.

"""
contact_form(top::StructureBasedModel, m::Integer) = StructureBasedModel(
    top.names, top.resnames, top.resnums, top.chains, top.masses,
    top.bonds, top.angles, top.dihedrals, top.contacts, top.exclusions,
    top.εnc, top.σnc, Int(m),
)

const SMOG_CA_DEFAULTS = (
    kb=200.0,          # 20000 kJ/mol/nm² = 200 kJ/mol/Å²
    kθ=40.0,           # kJ/mol/rad²
    kϕ=1.0,            # kJ/mol (the n=3 term gets kϕ/2)
    ε=1.0,             # kJ/mol per native contact
    εnc=1.0,           # kJ/mol
    σnc=4.0,           # Å  (c12 = εnc*σnc^12 = 1.6777e-5 kJ/mol nm^12)
    nrexcl=3,
)

@testitem "StructureBasedModel basics" begin
    using MolSimToolkit
    using MolSimToolkit.StructureBasedModels: SBMBond, SBMAngle, SBMDihedral, SBMContact,
        StructureBasedModel, SBMIndex, isexcluded, natoms, ncontacts
    top = StructureBasedModel(
        ["CA", "CA", "CA", "CA"],
        ["ALA", "GLY", "LEU", "SER"],
        Int32[1, 2, 3, 4],
        ["A", "A", "A", "A"],
        [1.0, 1.0, 1.0, 1.0],
        [SBMBond(1, 2, 3.8, 200.0), SBMBond(2, 3, 3.8, 200.0), SBMBond(3, 4, 3.8, 200.0)],
        [SBMAngle(1, 2, 3, 1.7, 40.0), SBMAngle(2, 3, 4, 1.7, 40.0)],
        [SBMDihedral(1, 2, 3, 4, 0.5, 1.0, 1), SBMDihedral(1, 2, 3, 4, 1.5, 0.5, 3)],
        [SBMContact(1, 4, 1.0, 6.0)],
        [(Int32(1), Int32(4))],
        1.0, 4.0,
    )
    @test natoms(top) == 4
    @test ncontacts(top) == 1
    index = SBMIndex(top)
    @test index.bonds[2] == Int32[1, 2]
    @test index.angles[2] == Int32[1, 2]
    @test index.dihedrals[1] == Int32[1, 2]
    @test index.contacts[4] == Int32[1]
    @test isexcluded(index, 1, 4)
    @test !isexcluded(index, 1, 3)
    @test occursin("4 beads and 1 native contacts", repr(MIME"text/plain"(), top))
end

@testitem "SBM contact form" begin
    using MolSimToolkit.StructureBasedModels: energy
    using MolSimToolkit, PDBTools, LazyArtifacts, StaticArrays, Random
    using MolSimToolkit.StructureBasedModels: SBMIndex, energy_components, forces,
        contact_form

    ats = read_pdb(PDBTools.test_file("1MJC_native.pdb"), "protein")
    t10 = StructureBasedModel(ats; warn_chain_breaks=false)
    t6 = contact_form(t10, 6)
    x = [SVector{3,Float64}(position(at)) for at in ats if PDBTools.name(at) == "CA"]

    @test t10.contact_exponent == 10
    @test t6.contact_exponent == 6
    # the constructor keyword is the public way in, and gives the same model
    kw6 = StructureBasedModel(ats; warn_chain_breaks=false, contact_form=6)
    @test kw6.contact_exponent == 6
    @test kw6.contacts == t6.contacts && kw6.bonds == t6.bonds
    @test StructureBasedModel(ats; warn_chain_breaks=false, contact_form=10).contact_exponent == 10
    # everything other than the exponent is carried over unchanged
    @test t6.contacts === t10.contacts
    @test t6.bonds === t10.bonds
    @test t6.εnc == t10.εnc && t6.σnc == t10.σnc

    # both forms have their minimum at σ with depth ε, so a structure in which
    # every contact is at its own σ has the same energy either way
    e10 = energy_components(t10, x)
    e6 = energy_components(t6, x)
    @test e10.contacts ≈ -length(t10.contacts) rtol = 1e-8
    @test e6.contacts ≈ -length(t6.contacts) rtol = 1e-8
    # the bonded terms cannot depend on the contact form
    @test e10.bonds == e6.bonds
    @test e10.angles == e6.angles
    @test e10.dihedrals == e6.dihedrals
    # away from the minimum the two differ: the 12-6 well is wider
    rng = Xoshiro(5)
    xp = [xi + 0.3 * SVector(randn(rng), randn(rng), randn(rng)) for xi in x]
    @test energy_components(t10, xp).contacts != energy_components(t6, xp).contacts

    # forces of the 12-6 form agree with finite differences of its own energy
    idx = SBMIndex(t6)
    f = forces(t6, xp; index=idx)
    for i in (2, 18, 40, 68), c in 1:3
        d = SVector(ntuple(k -> k == c ? 1e-6 : 0.0, 3))
        xm = copy(xp); xm[i] -= d
        xq = copy(xp); xq[i] += d
        num = -(energy(t6, xq; index=idx) - energy(t6, xm; index=idx)) / 2e-6
        @test num ≈ f[i][c] rtol = 1e-5 atol = 1e-6
    end
end
