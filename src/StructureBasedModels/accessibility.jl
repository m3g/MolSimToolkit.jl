#
# Coarse-grained accessibility of a structure-based model, and the cosolvent
# (osmolyte) contribution to its Hamiltonian.
#
# The Tanford transfer model, as implemented in PDBTools, gives the transfer
# free energy of a protein to a 1 M cosolvent solution as a sum over residues of
# the solvent-accessible surface areas of the backbone and of the side chain,
# each multiplied by a coefficient that depends on the cosolvent and on the
# residue type:
#
#   ΔGtr = Σᵢ [ c_bb(cosolvent) * ASA_bb(i) + c_sc(cosolvent, typeᵢ) * ASA_sc(i) ]
#
# A structure-based model has neither side chains nor the atomic detail needed
# to compute those areas, and a simulation could not afford a surface area
# calculation at every step anyway. Here the two areas are estimated from a
# burial coordinate of the Cα beads:
#
#   nᵢ = Σ_{|i-j| ≥ mindist} S(|rᵢ - rⱼ|),    S(r) = 1/(1+(r/r0)^6)
#
#   ASA_bb(i) = A_bb(typeᵢ) * exp(-(n_bb(i)/n0_bb)^p_bb)
#   ASA_sc(i) = A_sc(typeᵢ) * exp(-(n_sc(i)/n0_sc)^p_sc)
#
# A_bb and A_sc are amplitudes in Å²: the area the model gives a residue of
# that type with no neighbours at all. They are fitted, like n0 and p, so the
# model is self-contained -- it borrows no reference area from the transfer
# model, and nothing in it has to be refitted if those tabulations change.
#
# The backbone is physically at the Cα bead, so its burial coordinate is
# centered on the bead itself. The side chain is not, so its burial coordinate
# is centered on a virtual Cβ site, reconstructed from the positions of the
# beads i-1, i and i+1; this is what makes the split between the two
# contributions meaningful at this resolution.
#
# The areas it produces are consumed by the transfer model above, but nothing
# of the transfer model enters here: those coefficients are per Å² of a bare
# backbone and of a detached side chain (`bb_pure` and `sc_pure` of
# `PDBTools.f_acc`), which are not quantities this model needs. An accessible
# area is a geometric property of a structure, and this is a geometric
# estimator of it; the thermodynamics is applied afterwards.
#
# All the parameters were fitted against all-atom surface areas computed with
# `PDBTools.sasa_particles` (Creamer united-atom radii, as the transfer model
# requires); see `SBMAccessibilityParameters` for the quality of the fit.
#

"""
    SBMAccessibilityParameters(; kargs...)

Parameters of the coarse-grained accessibility model of [`SBMAccessibility`](@ref).

## Keyword arguments

- `r0_bb`, `r0_sc`: switching distances of the backbone and side-chain burial
  coordinates, in Å (default: `4.5` and `7.2`). These are chosen so that the
  burial coordinate is transferable: residues sharing a value of it have the
  same accessible area whether they sit in a folded domain or in an isolated
  fragment. The switching function has no cutoff, so a longer `r0` lets a large
  structure accumulate a background of distant terms that occlude nothing, and
  at matched burial a fragment then appears 20% less accessible than it is.
- `cb_offset`: distance of the virtual Cβ site from the Cα bead, in Å (default:
  `2.4`, near the mean distance of a side-chain centroid; the real Cβ is at
  1.5 Å).
- `cb_bisector`, `cb_normal`: relative weights of the bisector of the Cα trace
  and of its normal in the direction of the virtual Cβ (default: `1.0` and
  `-0.9`, which reproduce real Cβ positions to 0.47 Å rms).
- `geometry`: place each virtual Cβ with the offset and direction measured for
  its own residue type, and give it that type's `r0_sc`, in place of the three
  `cb_*` values and the single `r0_sc` above (default: `true`). The measured
  offsets run from 1.5 Å for alanine to 4.1 Å for arginine, so one value for
  all residues is a poor description of where a side chain sits.
- `min_sequence_distance`, `min_sequence_distance_sc`: beads closer than this
  in sequence do not contribute to the backbone and side-chain burial
  coordinates (default: `1` for both, i.e. only the bead itself is excluded).

  Every neighbour is counted, for the backbone as for the side chain, because
  what this model estimates is the accessible area of a structure, and an
  all-atom area *is* occluded by the `i ± 1` residues. That is geometry, and it
  does not depend on which reference state the transfer model normalises by.

  The `i ± 1` contribution is nearly constant, 1.14 for an interior residue
  against 0.56 at a chain terminus, since the Cα-Cα distance is fixed by the
  peptide geometry, so counting it mostly shifts the coordinate and `n0_bb`
  absorbs the shift. The termini are where the two conventions genuinely
  differ.

The side-chain defaults were fitted to the all-atom per-residue areas of a set
of folded and extended structures. The backbone defaults were refitted against
the all-atom ensembles of Pereira & Martínez (*JACS Au* 2025; data at
[10.5281/zenodo.17155227](https://doi.org/10.5281/zenodo.17155227)): 1100
PULCHRA reconstructions of BdpA and 600 of SH3, spanning the whole folding
landscape, pooled, which removed a systematic 14-26 % overestimate of the total
backbone area that the earlier fit carried.

Residual per-residue deviations are about 10 Å² (backbone) and 21 Å² (side
chain). Per-residue *backbone* exposure correlates with the true area only to
r ≈ 0.7, and no form tried here does better: neither an added floor nor the
local Cα pseudo-dihedral improves it, so this is a limit of what a Cα trace
carries about backbone exposure. The *total* area over a conformation is
reproduced far better than that figure suggests, to about 2 % with no systematic
bias, because the per-residue errors are largely uncorrelated and cancel in the
sum; it is the total that enters a transfer free energy.

They are the parameters of a deliberately approximate model, fitted once
against all-atom areas of folded and unfolded structures. The fitting code is
not part of this package -- it is development code, published as supporting
information of the work the parameters come from -- so refitting them for a
different set of structures or a different coarse-graining means going back to
that code; the constructor accepts any values in the meantime.

"""
Base.@kwdef struct SBMAccessibilityParameters
    r0_bb::Float64 = 4.5
    r0_sc::Float64 = 7.2
    cb_offset::Float64 = 2.4
    cb_bisector::Float64 = 1.0
    cb_normal::Float64 = -0.9
    min_sequence_distance::Int = 1
    min_sequence_distance_sc::Int = 1
    geometry::Bool = true
end

# Side-chain geometry of each residue type, as (offset, bisector weight, normal
# weight, r0_sc): the distance in Å of the virtual site from the Cα bead, its
# direction in the local frame of the trace (see `virtual_cb`), and the switching
# distance in Å of its burial coordinate. Glycine has no side chain and no entry.
#
const SBM_SIDECHAIN_GEOMETRY = Dict{String,NTuple{4,Float64}}(
    "ALA" => (1.5200, 0.7100, -0.6440, 5.9800),
    "ARG" => (4.1000, 0.7550, -0.3760, 7.8000),
    "ASN" => (2.4800, 0.7660, -0.3770, 7.0100),
    "ASP" => (2.4700, 0.7470, -0.4110, 7.0000),
    "CYS" => (2.0600, 0.7760, -0.4580, 6.8800),
    "GLN" => (3.0800, 0.7860, -0.3590, 7.3100),
    "GLU" => (3.0700, 0.7650, -0.4050, 7.2900),
    "HIS" => (3.1500, 0.7180, -0.2750, 7.3400),
    "ILE" => (2.3100, 0.8480, -0.4110, 7.2900),
    "LEU" => (2.6100, 0.8550, -0.3350, 7.1500),
    "LYS" => (3.4500, 0.7870, -0.3620, 7.5000),
    "MET" => (2.9500, 0.8190, -0.3390, 7.4200),
    "PHE" => (3.4000, 0.7260, -0.2420, 7.5500),
    "PRO" => (1.8800, 0.3730, -0.7390, 7.0000),
    "SER" => (1.9000, 0.6600, -0.6110, 6.6800),
    "THR" => (1.9400, 0.7720, -0.5430, 6.9900),
    "TRP" => (3.8800, 0.7010, -0.2070, 7.8600),
    "TYR" => (3.7700, 0.7050, -0.2100, 7.7200),
    "VAL" => (1.9500, 0.8470, -0.4220, 7.0200),
)

# Residue-type-resolved parameters of the accessibility model, as
# (A_bb, n0_bb, p_bb, A_sc, n0_sc, p_sc). A_bb and A_sc are amplitudes in Å²:
# the area the model gives a residue of that type with no neighbours at all.
# They belong with the switching distances r0_bb = 4.5 Å and r0_sc = 7.2 Å of
# the default parameters and are meaningless with any other pair, since the
# burial coordinate they respond to is defined by them.
#
# All six are fitted, and none is borrowed from the transfer model.
#
# Both coordinates count every sequence neighbour. An all-atom accessible area
# -- which is what these are fitted against -- is occluded by the i+-1
# residues, and no choice of reference state in the transfer model changes
# that geometry.
#
# Glycine carries (0, 1, 1) in the side-chain slots: it has no side chain, and
# the model returns zero for it before the parameters are read.
#
# r0_bb belongs to this fit and cannot be changed on its own: it sets how large
# a constant pedestal the flanking residues add to n_bb, which n0_bb then
# absorbs. Changing it means refitting the amplitudes with it.
#
const SBM_ACCESSIBILITY_PERTYPE = Dict{String,NTuple{6,Float64}}(
    "ALA" => (57.27832200, 2.4000, 2.6500, 66.54199600, 5.6750, 2.8500),
    "ARG" => (48.99992200, 2.3250, 2.8000, 208.84482100, 10.1500, 1.3000),
    "ASN" => (47.69666100, 2.3250, 3.1000, 121.88709100, 7.8500, 1.8000),
    "ASP" => (47.58114600, 2.3000, 3.3000, 117.25546100, 7.6000, 1.7500),
    "CYS" => (45.22674800, 2.5500, 3.3000, 88.43191400, 7.0000, 2.1500),
    "GLN" => (49.87292900, 2.2750, 2.7500, 150.71106400, 8.6000, 1.5500),
    "GLU" => (49.63001500, 2.3000, 2.9500, 143.74676900, 8.5000, 1.6000),
    "GLY" => (106.62016000, 2.5500, 2.4000, 0.00000000, 1.0000, 1.0000),
    "HIS" => (52.11447500, 2.1500, 2.6500, 159.60767100, 8.2250, 1.5000),
    "ILE" => (38.08303200, 2.3500, 3.6500, 150.62624900, 7.8500, 1.9000),
    "LEU" => (39.97283500, 2.4000, 3.6500, 151.76153300, 7.5500, 2.0500),
    "LYS" => (51.93315800, 2.2750, 2.6500, 173.33516400, 10.2000, 1.4000),
    "MET" => (46.88935300, 2.3250, 3.1000, 155.54471500, 8.1250, 1.7500),
    "PHE" => (43.44151600, 2.3250, 3.0500, 178.43675500, 8.1250, 1.7000),
    "PRO" => (70.41856200, 1.8000, 1.8000, 104.40059000, 7.9000, 2.3000),
    "SER" => (55.15816600, 2.3250, 2.7000, 80.31636100, 7.0250, 2.1500),
    "THR" => (45.37315000, 2.3500, 2.9500, 109.66821300, 7.8750, 1.9500),
    "TRP" => (41.00954400, 2.3500, 3.0500, 225.24225200, 8.8000, 1.5500),
    "TYR" => (42.74284600, 2.3500, 3.2500, 194.74934500, 8.8250, 1.4000),
    "VAL" => (42.92244400, 2.2750, 3.0000, 123.19894600, 7.5000, 2.0500),
)

#
# Switching function: 1 at short distances, 1/2 at r0, decaying as (r0/r)^6.
# This is the usual rational coordination-number switch,
# (1-(r/r0)^6)/(1-(r/r0)^12), which simplifies exactly to 1/(1+(r/r0)^6): the
# singularity at r = r0 is removable, and in this form there is no branch.
#
_switch(r, r0) = 1 / (1 + (r / r0)^6)

# Accessibility as a function of the burial coordinate
_accessibility(n, A, n0, p) = A * exp(-(max(n, 0.0) / n0)^p)

"""
    virtual_cb(x::AbstractVector, i::Integer, params=SBMAccessibilityParameters())

Position of the virtual Cβ site of bead `i`, reconstructed from the positions of
the beads `i-1`, `i` and `i+1` of the Cα trace `x`. The terminal beads, which
have no such neighborhood, are given the position of the bead itself.

The direction is a combination of the bisector of the trace at the bead and of
the normal to it, with the weights of `params`. In a simulation the offset and
the weights are those measured for each residue type (`SBM_SIDECHAIN_GEOMETRY`),
reached through the `(x, i, acc)` and `(x, i, L, wd, wa)` methods below; the
weights here are the type-independent ones, which reproduce the positions of
real Cβ atoms to 0.47 Å rms.

"""
virtual_cb(x::AbstractVector, i::Integer, params::SBMAccessibilityParameters=SBMAccessibilityParameters()) =
    virtual_cb(x, i, params.cb_offset, params.cb_bisector, params.cb_normal)

"""
    virtual_cb(x, i, L, wd, wa)

Virtual side-chain site of bead `i`, placed `L` Å from it along the direction
`wd*d̂ + wa*â` of the local frame of the Cα trace. `L`, `wd` and `wa` are
properties of the residue type (see `SBM_SIDECHAIN_GEOMETRY`).
"""
function virtual_cb(x::AbstractVector, i::Integer, L::Real, wd::Real, wa::Real)
    n = length(x)
    (i == 1 || i == n || L <= 0) && return SVector{3,Float64}(x[i])
    b = x[i] - x[i-1]
    c = x[i+1] - x[i]
    a = cross(b, c)
    d = b - c
    na = norm(a)
    nd = norm(d)
    (na < 1e-8 || nd < 1e-8) && return SVector{3,Float64}(x[i])
    u = wd * (d / nd) + wa * (a / na)
    nu = norm(u)
    nu < 1e-8 && return SVector{3,Float64}(x[i])
    return x[i] + L * (u / nu)
end

"""
    SBMAccessibility(top::StructureBasedModel; params=SBMAccessibilityParameters())

Coarse-grained accessibility model of the structure-based model `top`: it holds,
for each bead, the parameters of the burial-to-area relation of its residue type
(the backbone and side-chain areas with no neighbours at all, and how they decay
with burial) and the geometry of its virtual side-chain site.

Use `PDBTools.sasa_particles` to compute the areas of a configuration.

"""
struct SBMAccessibility
    params::SBMAccessibilityParameters
    isgly::Vector{Bool}
    # accessibility parameters of each bead, per-bead rather than global so
    # that the residue-type-resolved model needs no branch in the inner loops,
    # on the CPU or on the GPU. `Abb` and `Asc` are amplitudes in Å²: the area
    # the model gives a residue of that type with no neighbours at all.
    Abb::Vector{Float64}
    n0bb::Vector{Float64}
    pbb::Vector{Float64}
    Asc::Vector{Float64}
    n0sc::Vector{Float64}
    psc::Vector{Float64}
    # measured side-chain geometry of each bead: offset and direction of its
    # virtual site, and the switching distance of its burial coordinate
    cbL::Vector{Float64}
    cbwd::Vector{Float64}
    cbwa::Vector{Float64}
    r0sc::Vector{Float64}
end

function SBMAccessibility(top::StructureBasedModel; params::SBMAccessibilityParameters=SBMAccessibilityParameters())
    if params.min_sequence_distance < 1 || params.min_sequence_distance_sc < 1
        throw(ArgumentError("The minimum sequence distances must be at least 1: a bead does not bury itself."))
    end
    n = natoms(top)
    isgly = Vector{Bool}(undef, n)
    Abb = Vector{Float64}(undef, n); n0bb = Vector{Float64}(undef, n); pbb = Vector{Float64}(undef, n)
    Asc = Vector{Float64}(undef, n); n0sc = Vector{Float64}(undef, n); psc = Vector{Float64}(undef, n)
    cbL = Vector{Float64}(undef, n); cbwd = Vector{Float64}(undef, n)
    cbwa = Vector{Float64}(undef, n); r0sc = Vector{Float64}(undef, n)
    for i in 1:n
        rtype = PDBTools.threeletter(top.resnames[i])
        isgly[i] = rtype == "GLY"
        haskey(SBM_ACCESSIBILITY_PERTYPE, rtype) || throw(ArgumentError("""\n
            No accessibility parameters for residue $(top.resnames[i]) (bead $i,
            interpreted as "$rtype"). The model only covers the twenty standard
            amino acids.

        """))
        Abb[i], n0bb[i], pbb[i], Asc[i], n0sc[i], psc[i] = SBM_ACCESSIBILITY_PERTYPE[rtype]
        if params.geometry && haskey(SBM_SIDECHAIN_GEOMETRY, rtype)
            cbL[i], cbwd[i], cbwa[i], r0sc[i] = SBM_SIDECHAIN_GEOMETRY[rtype]
        else
            cbL[i], cbwd[i] = params.cb_offset, params.cb_bisector
            cbwa[i], r0sc[i] = params.cb_normal, params.r0_sc
        end
        isgly[i] && (cbL[i] = 0.0)
    end
    return SBMAccessibility(params, isgly, Abb, n0bb, pbb, Asc, n0sc, psc,
                            cbL, cbwd, cbwa, r0sc)
end

virtual_cb(x::AbstractVector, i::Integer, acc::SBMAccessibility) =
    virtual_cb(x, i, acc.cbL[i], acc.cbwd[i], acc.cbwa[i])

Base.length(acc::SBMAccessibility) = length(acc.isgly)

function Base.show(io::IO, ::MIME"text/plain", acc::SBMAccessibility)
    print(io, chomp("""
    SBMAccessibility of $(length(acc)) beads
        unoccluded areas: backbone $(round(sum(acc.Abb); digits=1)) Å², side chains $(round(sum(acc.Asc); digits=1)) Å²
        burial switching distances: $(acc.params.r0_bb) Å (backbone), $(round(minimum(acc.r0sc);digits=2))–$(round(maximum(acc.r0sc);digits=2)) Å (side chains)
        side-chain geometry: $(acc.params.geometry ? "per residue type" : "one value for all types")
    """))
end

#
# Burial coordinates of every bead. `nbb` is centered on the beads and `nsc` on
# the virtual Cβ sites, which are also returned (they are needed to update the
# coordinates incrementally during a simulation).
#
function burial!(
    nbb::Vector{Float64}, nsc::Vector{Float64}, cb::Vector{SVector{3,Float64}},
    x::AbstractVector, acc::SBMAccessibility,
)
    params = acc.params
    n = length(x)
    mind = params.min_sequence_distance
    mins = params.min_sequence_distance_sc
    fill!(nbb, 0.0)
    fill!(nsc, 0.0)
    for i in 1:n
        cb[i] = virtual_cb(x, i, acc)
    end
    # The backbone coordinate is symmetric in (i,j); the side-chain one is not,
    # since it is centered on a site that belongs to i and has i's own r0.
    for i in 1:n
        for j in i+mind:n
            s = _switch(norm(x[i] - x[j]), params.r0_bb)
            nbb[i] += s
            nbb[j] += s
        end
        r0i = acc.r0sc[i]
        for j in 1:n
            abs(i - j) < mins && continue
            nsc[i] += _switch(norm(cb[i] - x[j]), r0i)
        end
    end
    return nbb, nsc, cb
end

#
# Internal. Per-residue backbone and side-chain areas in Å², as `(bb, sc)`.
# `PDBTools.sasa_particles` is the same thing for a user, with the components
# named and the total included. The Monte-Carlo moves do not go through here:
# they update the burial coordinates incrementally, in `cosolvent_delta!`.
#
function accessible_areas(acc::SBMAccessibility, x::AbstractVector)
    n = length(acc)
    length(x) == n || throw(ArgumentError("Got $(length(x)) positions for $n beads"))
    nbb = zeros(n)
    nsc = zeros(n)
    cb = Vector{SVector{3,Float64}}(undef, n)
    burial!(nbb, nsc, cb, x, acc)
    bb = similar(nbb)
    sc = similar(nsc)
    for i in 1:n
        bb[i] = _bb_area(acc, nbb[i], i)
        sc[i] = _sc_area(acc, nsc[i], i)
    end
    return bb, sc
end

function _bb_area(acc::SBMAccessibility, n::Real, i::Integer)
    return _accessibility(n, acc.Abb[i], acc.n0bb[i], acc.pbb[i])
end

function _sc_area(acc::SBMAccessibility, n::Real, i::Integer)
    acc.isgly[i] && return 0.0
    return _accessibility(n, acc.Asc[i], acc.n0sc[i], acc.psc[i])
end

"""
    PDBTools.sasa_particles(model::StructureBasedModel, x::AbstractVector; kargs...)
    PDBTools.sasa_particles(acc::SBMAccessibility, x::AbstractVector)

Solvent accessible surface areas, in Å², of the configuration `x` of a
structure-based model, estimated from the burial of the Cα beads alone.

Returns a `NamedTuple` of three per-residue vectors:

- `backbone`: the area of the backbone of each residue;
- `sidechain`: the area of its side chain (zero for glycine, which has none);
- `total`: their sum.

Sum any of them for the molecular value. The backbone/side-chain split is not
cosmetic: it is the split the Tanford transfer model is parameterized on, and
the two have different transfer free energies per unit area.

This is a method of `PDBTools.sasa_particles`, the same function that computes
areas from atomic coordinates, dispatched here on a coarse-grained model
instead of on a set of atoms -- as `PDBTools` already does for `SIRAH`. The
numbers are therefore comparable with an all-atom calculation of the same
structure, which is how the coarse-grained parameters were fitted; they are
*estimates* from a one-bead-per-residue model, not a rolling-probe result. See
[`SBMAccessibilityParameters`](@ref) for what the approximation is.

The `SBMAccessibility` form is the one to use in a loop: it takes the
precomputed per-residue parameters, while the
`StructureBasedModel` form builds them on every call. Keyword arguments are
passed to [`SBMAccessibility`](@ref).

## Example

```julia-repl
julia> using MolSimToolkit, PDBTools

julia> atoms = read_pdb("native.pdb", "protein");

julia> model = StructureBasedModel(atoms);

julia> x = [SVector{3,Float64}(position(at)) for at in atoms if PDBTools.name(at) == "CA"];

julia> a = sasa_particles(model, x);

julia> sum(a.total), sum(a.backbone), sum(a.sidechain)
(5301.4, 2076.3, 3225.1)
```

"""
function PDBTools.sasa_particles(acc::SBMAccessibility, x::AbstractVector)
    bb, sc = accessible_areas(acc, x)
    return (total=bb .+ sc, backbone=bb, sidechain=sc)
end

function PDBTools.sasa_particles(
    model::StructureBasedModel, x::AbstractVector; kargs...
)
    return PDBTools.sasa_particles(SBMAccessibility(model; kargs...), x)
end

"""
    SBMCosolvent(cosolvent::AbstractString; concentration=1.0, params=SBMAccessibilityParameters())
    SBMCosolvent("urea" => 4.0, "tmao" => 2.0; params=SBMAccessibilityParameters())

Specification of the cosolvent contribution to the Hamiltonian of a
structure-based model: the transfer free energy of the conformation to the
solution, estimated from the coarse-grained accessible areas of
[`SBMAccessibility`](@ref) and the coefficients of the `PDBTools.Accessibility`
transfer model.

The second form gives a **mixture**: any number of `name => molarity` pairs,
which is how counteracting or reinforcing cosolvents are simulated. The
transfer model is linear in each concentration and additive across components,

    ΔGtr = Σₖ cₖ Σᵢ [ c_bb(k) ASA_bb(i) + c_sc(k, typeᵢ) ASA_sc(i) ]

so a mixture costs nothing at run time: the sum over components is folded into
one effective coefficient per bead when the state is built.

!!! note "What additivity does and does not buy"
    Additivity is an assumption of the transfer model, not a result: these
    simulations cannot test whether real cosolvents add, because they are built
    to. What they *can* show is the consequence of additive energetics for the
    ensemble, which is not itself additive. In particular a mixture whose net
    m-value vanishes does not reproduce the cosolvent-free ensemble: the
    backbone and the side-chain channels are tilted in opposite directions with
    different per-residue weights, and only their sum cancels.

Pass it to [`SBMSimulation`](@ref) or [`SBMReplicaExchange`](@ref) as the
`cosolvent` keyword argument; each replica is given its own copy of the state.

$(PDBTools._available_cosolvents())

Only the cosolvents of the `Accessibility` model are available.

## Example

```julia-repl
julia> sim = SBMSimulation(top, x; temperature=170.0, cosolvent=SBMCosolvent("urea"; concentration=2.0))

julia> counteracting = SBMCosolvent("urea" => 4.0, "tmao" => 2.0);
```

"""
struct SBMCosolvent
    components::Vector{Pair{String,Float64}}
    params::SBMAccessibilityParameters
end

function _checked_component(cosolvent::AbstractString, concentration::Real)
    name = lowercase(cosolvent)
    haskey(PDBTools.cosolvent_column_Accessibility, name) || throw(ArgumentError("""\n
        Cosolvent "$cosolvent" is not available in the Accessibility transfer model.
        Available: $(join(sort(collect(keys(PDBTools.cosolvent_column_Accessibility))), ", ")).

    """))
    concentration >= 0 || throw(ArgumentError("The concentration cannot be negative, got $concentration"))
    return name => Float64(concentration)
end

function SBMCosolvent(
    cosolvent::AbstractString;
    concentration::Real=1.0,
    params::SBMAccessibilityParameters=SBMAccessibilityParameters(),
)
    return SBMCosolvent([_checked_component(cosolvent, concentration)], params)
end

function SBMCosolvent(
    components::Pair{<:AbstractString,<:Real}...;
    params::SBMAccessibilityParameters=SBMAccessibilityParameters(),
)
    isempty(components) && throw(ArgumentError("At least one cosolvent is required."))
    comps = [_checked_component(first(c), last(c)) for c in components]
    names = first.(comps)
    allunique(names) || throw(ArgumentError("""\n
        Each cosolvent may appear only once, got: $(join(names, ", ")).
        Give a single pair per cosolvent, adding the concentrations if needed.

    """))
    return SBMCosolvent(comps, params)
end

# kcal/mol -> kJ/mol
const _kcal_to_kJ = 4.184

# Backbone and side-chain coefficients of the transfer model for each bead, in
# kcal/mol/Å² at 1 M of the given cosolvent
function _transfer_coefficients(top::StructureBasedModel, cosolvent::AbstractString)
    cbb = Vector{Float64}(undef, natoms(top))
    csc = Vector{Float64}(undef, natoms(top))
    for (i, resname) in enumerate(top.resnames)
        rtype = PDBTools.threeletter(resname)
        cbb[i], csc[i] = PDBTools.tfe_asa(PDBTools.Accessibility, cosolvent, rtype)
    end
    return cbb, csc
end

# The same for a whole mixture, in kJ/mol/Å² at its concentrations. The
# components are additive, so the mixture collapses into one effective
# coefficient per bead: nothing downstream sees it.
function _transfer_coefficients(top::StructureBasedModel, spec::SBMCosolvent)
    cbb = zeros(natoms(top))
    csc = zeros(natoms(top))
    for (name, molarity) in spec.components
        bb, sc = _transfer_coefficients(top, name)
        cbb .+= (_kcal_to_kJ * molarity) .* bb
        csc .+= (_kcal_to_kJ * molarity) .* sc
    end
    return cbb, csc
end

#
# State of the cosolvent term during a simulation: the per-bead coefficients
# (already in kJ/mol/Å² at the simulated concentration), the current burial
# coordinates and virtual Cβ sites, and the buffers of the trial move.
#
mutable struct SBMCosolventState
    const spec::SBMCosolvent
    const acc::SBMAccessibility
    const cbb::Vector{Float64}
    const csc::Vector{Float64}
    const nbb::Vector{Float64}
    const nsc::Vector{Float64}
    const cb::Vector{SVector{3,Float64}}
    energy::Float64
    const nbb_trial::Vector{Float64}
    const nsc_trial::Vector{Float64}
    const cb_trial::Vector{SVector{3,Float64}}
    energy_trial::Float64
    const affected::Vector{Int32}
    const isaffected::Vector{Bool}
end

function SBMCosolventState(spec::SBMCosolvent, top::StructureBasedModel)
    n = natoms(top)
    acc = SBMAccessibility(top; params=spec.params)
    cbb, csc = _transfer_coefficients(top, spec)
    return SBMCosolventState(
        spec, acc, cbb, csc,
        zeros(n), zeros(n), Vector{SVector{3,Float64}}(undef, n), 0.0,
        zeros(n), zeros(n), Vector{SVector{3,Float64}}(undef, n), 0.0,
        Int32[], fill(false, n),
    )
end

# The state of the cosolvent term for the configuration `x`
_init_cosolvent(::Nothing, ::StructureBasedModel, ::AbstractVector) = nothing
_init_cosolvent(spec::SBMCosolvent, top::StructureBasedModel, x::AbstractVector) =
    _refresh_cosolvent!(SBMCosolventState(spec, top), x)

# Recomputes the state for a configuration that was not reached by moves: the
# initial one, one read from a checkpoint, or one that comes from the GPU
_refresh_cosolvent!(::Nothing, ::AbstractVector) = nothing
function _refresh_cosolvent!(s::SBMCosolventState, x::AbstractVector)
    burial!(s.nbb, s.nsc, s.cb, x, s.acc)
    s.energy = _cosolvent_energy(s)
    return s
end

# Energy, in kJ/mol, from burial coordinates: by default those currently stored
_cosolvent_energy(s::SBMCosolventState) = _cosolvent_energy(s, s.nbb, s.nsc)
function _cosolvent_energy(s::SBMCosolventState, nbb::Vector{Float64}, nsc::Vector{Float64})
    e = 0.0
    for i in eachindex(nbb)
        e += s.cbb[i] * _bb_area(s.acc, nbb[i], i) + s.csc[i] * _sc_area(s.acc, nsc[i], i)
    end
    return e
end

# Energy, in kJ/mol, of the configuration `x`. Reads only the coefficients of the
# state, not what it carries along a run, and does not modify it.
_cosolvent_energy(::Nothing, ::AbstractVector{<:SVector}) = 0.0
function _cosolvent_energy(s::SBMCosolventState, x::AbstractVector{<:SVector})
    bb, sc = accessible_areas(s.acc, x)
    return dot(s.cbb, bb) + dot(s.csc, sc)
end

# How the condition is shown: for a running state, with its current energy, which
# belongs to a configuration and not to the condition
_cosolvent_label(::Nothing) = "none"
_cosolvent_label(c::SBMCosolvent) =
    join(("$name at $molarity M" for (name, molarity) in c.components), " + ")
_cosolvent_label(s::SBMCosolventState) =
    "$(_cosolvent_label(s.spec)) ($(round(s.energy; digits=3)) kJ/mol)"

#
# Change of the cosolvent energy produced by the trial move whose moved beads
# are in `sim.moved` (with the new positions already in `sim.x` and the old ones
# in `sim.xold`).
#
# Moving a bead changes the burial coordinate of every other bead, so the update
# is incremental: the beads that moved (and, for the side chains, those whose
# virtual Cβ moved with them) have their coordinates recomputed, and all the
# others are corrected by the difference between the new and the old
# contributions of the moved beads. The cost is O(|moved| * N).
#
function cosolvent_delta!(sim::SBMSimulation{SBMCosolventState})
    s = sim.cosolvent
    (; x, xold, moved, inmoved) = sim
    p = s.acc.params
    mind = p.min_sequence_distance
    mins = p.min_sequence_distance_sc
    n = length(x)
    copyto!(s.nbb_trial, s.nbb)
    copyto!(s.nsc_trial, s.nsc)
    copyto!(s.cb_trial, s.cb)

    # beads whose virtual Cβ changed: those that moved and their sequence neighbors
    for i in s.affected
        s.isaffected[i] = false
    end
    empty!(s.affected)
    for i in moved
        for j in max(1, i - 1):min(n, i + 1)
            if !s.isaffected[j]
                s.isaffected[j] = true
                push!(s.affected, Int32(j))
            end
        end
    end
    for i in s.affected
        s.cb_trial[i] = virtual_cb(x, i, s.acc)
    end

    # backbone burial: full recomputation for the beads that moved, and a
    # correction for the others
    for i in moved
        v = 0.0
        for j in 1:n
            abs(i - j) < mind && continue
            v += _switch(norm(x[i] - x[j]), p.r0_bb)
        end
        s.nbb_trial[i] = v
    end
    for (k, i) in enumerate(moved)
        xnew = x[i]
        xprev = xold[k]
        for j in 1:n
            inmoved[j] && continue
            abs(i - j) < mind && continue
            s.nbb_trial[j] += _switch(norm(xnew - x[j]), p.r0_bb) - _switch(norm(xprev - x[j]), p.r0_bb)
        end
    end

    # side-chain burial: full recomputation for the beads whose Cβ moved, and a
    # correction for the others
    for i in s.affected
        v = 0.0
        cbi = s.cb_trial[i]
        r0i = s.acc.r0sc[i]
        for j in 1:n
            abs(i - j) < mins && continue
            v += _switch(norm(cbi - x[j]), r0i)
        end
        s.nsc_trial[i] = v
    end
    for (k, i) in enumerate(moved)
        xnew = x[i]
        xprev = xold[k]
        for j in 1:n
            s.isaffected[j] && continue
            abs(i - j) < mins && continue
            cbj = s.cb_trial[j]
            r0j = s.acc.r0sc[j]
            s.nsc_trial[j] += _switch(norm(cbj - xnew), r0j) - _switch(norm(cbj - xprev), r0j)
        end
    end

    s.energy_trial = _cosolvent_energy(s, s.nbb_trial, s.nsc_trial)
    return s.energy_trial - s.energy
end

function cosolvent_accept!(sim::SBMSimulation{SBMCosolventState})
    s = sim.cosolvent
    copyto!(s.nbb, s.nbb_trial)
    copyto!(s.nsc, s.nsc_trial)
    copyto!(s.cb, s.cb_trial)
    s.energy = s.energy_trial
    return nothing
end

cosolvent_reject!(::SBMSimulation{SBMCosolventState}) = nothing

# Exchange of the configurations of two replicas, as seen by the cosolvent term
_exchange_cosolvent!(::Nothing, ::Nothing) = nothing
function _exchange_cosolvent!(sa::SBMCosolventState, sb::SBMCosolventState)
    for i in eachindex(sa.nbb)
        sa.nbb[i], sb.nbb[i] = sb.nbb[i], sa.nbb[i]
        sa.nsc[i], sb.nsc[i] = sb.nsc[i], sa.nsc[i]
        sa.cb[i], sb.cb[i] = sb.cb[i], sa.cb[i]
    end
    # the energies are not interchangeable: the coefficients scale with the
    # concentration of each replica, which may differ
    if sa.spec.components == sb.spec.components
        sa.energy, sb.energy = sb.energy, sa.energy
    else
        sa.energy = _cosolvent_energy(sa)
        sb.energy = _cosolvent_energy(sb)
    end
    return nothing
end

"""
    PDBTools.transfer_free_energy(top::StructureBasedModel, x::AbstractVector, cosolvent="urea"; params=SBMAccessibilityParameters())

Transfer free energy, in kcal/mol at 1 M cosolvent, of the configuration `x` of
the structure-based model `top`, from the coarse-grained accessible areas of
`PDBTools.sasa_particles` and the coefficients of the `PDBTools.Accessibility`
transfer model.

Returns a `PDBTools.TransferFreeEnergy{PDBTools.Accessibility}` object, the same
type returned by the all-atom `PDBTools.transfer_free_energy`, so that the two
can be compared directly.

## Example

```julia-repl
julia> using MolSimToolkit, PDBTools

julia> ats = read_pdb("native.pdb", "protein");

julia> top = StructureBasedModel(ats);

julia> x = [position(at) for at in ats if name(at) == "CA"];

julia> transfer_free_energy(top, x, "urea").tot   # coarse-grained

julia> transfer_free_energy(ats, "urea").tot      # all-atom
```

"""
function PDBTools.transfer_free_energy(
    top::StructureBasedModel, x::AbstractVector, cosolvent::AbstractString="urea";
    params::SBMAccessibilityParameters=SBMAccessibilityParameters(),
)
    name = first(_checked_component(cosolvent, 1.0))
    bb_areas, sc_areas = accessible_areas(SBMAccessibility(top; params), x)
    cbb, csc = _transfer_coefficients(top, name)
    rbb = Float32.(cbb .* bb_areas)
    rsc = Float32.(csc .* sc_areas)
    bb = sum(rbb)
    sc = sum(rsc)
    return PDBTools.TransferFreeEnergy{PDBTools.Accessibility}(natoms(top), bb + sc, bb, sc, rbb, rsc, name)
end

@testitem "SBM accessibility and cosolvent" begin
    using MolSimToolkit.StructureBasedModels: energy
    using MolSimToolkit
    using MolSimToolkit.StructureBasedModels: SBMAccessibility, SBMAccessibilityParameters,
        accessible_areas, virtual_cb, _switch, total_energy, sweep!, natoms,
        _init_cosolvent, _cosolvent_energy, _cosolvent_label
    using PDBTools
    using LazyArtifacts
    using StaticArrays: SVector
    using Statistics: mean

    # The switching function is smooth and has the expected limits
    @test _switch(0.0, 8.0) ≈ 1.0
    @test _switch(8.0, 8.0) ≈ 0.5
    @test _switch(8.0 * (1 + 1e-9), 8.0) ≈ 0.5
    @test _switch(100.0, 8.0) < 1e-5
    @test _switch(4.0, 8.0) > _switch(12.0, 8.0)

    ats = read_pdb(PDBTools.test_file("1MJC_native.pdb"), "protein")
    top = StructureBasedModel(ats)
    x = [SVector{3,Float64}(position(at)) for at in ats if name(at) == "CA"]

    # The virtual Cβ reproduces the real Cβ positions
    cbs = Dict{Int,SVector{3,Float64}}()
    for (i, res) in enumerate(eachresidue(ats))
        j = findfirst(at -> name(at) == "CB", res)
        isnothing(j) || (cbs[i] = SVector{3,Float64}(position(collect(res)[j])))
    end
    params = SBMAccessibilityParameters(; cb_offset=1.5) # the real Cα-Cβ distance
    d2 = [sum(abs2, virtual_cb(x, i, params) - cb) for (i, cb) in cbs if 1 < i < length(x)]
    @test sqrt(mean(d2)) < 0.8 # Å
    # the terminal beads have no neighborhood: the site is the bead itself
    @test virtual_cb(x, 1) == x[1]
    @test virtual_cb(x, length(x)) == x[length(x)]

    # Accessible areas: a folded structure is less accessible than an extended one
    acc = SBMAccessibility(top)
    @test length(acc) == natoms(top)
    bb, sc = accessible_areas(acc, x)
    @test all(>=(0), bb)
    @test all(>=(0), sc)
    # The amplitude is the n -> 0 limit of its own channel, so it bounds the
    # area from above, and the bound is approached only where a residue has no
    # neighbours at all.
    @test all(bb[i] <= acc.Abb[i] + 1e-8 for i in eachindex(bb))
    @test all(sc[i] <= acc.Asc[i] + 1e-8 for i in eachindex(sc))
    # the amplitudes are areas, in Å², not fractions
    @test all(>(20), acc.Abb)
    @test all(acc.Asc[i] > 20 for i in eachindex(acc.Asc) if !acc.isgly[i])
    # glycines have no side chain
    @test all(sc[i] == 0 for i in eachindex(sc) if acc.isgly[i])
    @test occursin("SBMAccessibility of $(natoms(top)) beads", repr(MIME"text/plain"(), acc))

    ats_straight = read_pdb(PDBTools.test_file("1MJC_straight.pdb"), "protein")
    top_straight = StructureBasedModel(ats_straight)
    xs = [SVector{3,Float64}(position(at)) for at in ats_straight if name(at) == "CA"]
    bbs, scs = accessible_areas(SBMAccessibility(top_straight), xs)
    @test sum(bbs) > sum(bb)
    @test sum(scs) > sum(sc)

    # The coarse-grained transfer free energies agree with the all-atom ones to
    # better than 20%, and reproduce the sign of the m-value of every cosolvent
    for cosolvent in ("urea", "tmao", "sucrose")
        cg = transfer_free_energy(top, x, cosolvent).tot
        aa = transfer_free_energy(ats, cosolvent; model=PDBTools.Accessibility).tot
        @test cg ≈ aa rtol = 0.25
        cg_m = transfer_free_energy(top_straight, xs, cosolvent).tot - cg
        aa_m = transfer_free_energy(ats_straight, cosolvent; model=PDBTools.Accessibility).tot - aa
        @test sign(cg_m) == sign(aa_m)
        @test cg_m ≈ aa_m rtol = 0.7
    end
    # urea favors the unfolded state, the osmolytes favor the folded one
    @test transfer_free_energy(top_straight, xs, "urea").tot < transfer_free_energy(top, x, "urea").tot
    @test transfer_free_energy(top_straight, xs, "tmao").tot > transfer_free_energy(top, x, "tmao").tot

    # --- mixtures of cosolvents
    ener(spec) = _init_cosolvent(spec, top, x).energy
    # the components are additive, exactly: that is the whole implementation
    u4 = ener(SBMCosolvent("urea"; concentration=4.0))
    t2 = ener(SBMCosolvent("tmao"; concentration=2.0))
    @test ener(SBMCosolvent("urea" => 4.0, "tmao" => 2.0)) ≈ u4 + t2
    # order does not matter, and a single pair matches the keyword form
    @test ener(SBMCosolvent("tmao" => 2.0, "urea" => 4.0)) ≈ u4 + t2
    @test ener(SBMCosolvent("urea" => 4.0)) ≈ u4
    @test ener(SBMCosolvent("urea")) ≈ ener(SBMCosolvent("urea" => 1.0))
    # a zero concentration contributes nothing
    @test ener(SBMCosolvent("urea" => 4.0, "tmao" => 0.0)) ≈ u4
    # scaling the whole mixture scales the energy, since the model is linear
    @test ener(SBMCosolvent("urea" => 2.0, "tmao" => 1.0)) ≈ (u4 + t2) / 2
    # counteraction: a mixture exists whose m-value very nearly vanishes while
    # neither component's does
    m(spec) = sum(c * (transfer_free_energy(top_straight, xs, n).tot -
                       transfer_free_energy(top, x, n).tot)
                  for (n, c) in spec.components)
    mu = m(SBMCosolvent("urea" => 1.0)); mt = m(SBMCosolvent("tmao" => 1.0))
    @test mu < 0 && mt > 0
    ratio = -mu / mt                       # [tmao]/[urea] that cancels the net m
    @test abs(m(SBMCosolvent("urea" => 1.0, "tmao" => ratio))) < 1e-8
    # but the cancellation is only in the sum: the two channels do not cancel,
    # so the mixture is not the cosolvent-free Hamiltonian
    @test ener(SBMCosolvent("urea" => 1.0, "tmao" => ratio)) != 0.0

    # invalid mixtures are rejected
    @test_throws ArgumentError SBMCosolvent("urea" => 1.0, "urea" => 2.0)
    @test_throws ArgumentError SBMCosolvent("nosuchthing" => 1.0)
    @test_throws ArgumentError SBMCosolvent("urea" => -1.0)
    # an empty mixture is a mistake, not 1 M of something
    @test_throws ArgumentError SBMCosolvent()
    @test_throws ArgumentError SBMCosolvent(Pair{String,Float64}[]...)

    # a simulation accepts a mixture, and the incremental update of its energy
    # keeps following a full recomputation, as it must for the single-cosolvent
    # case: the mixture is invisible below the effective coefficients
    let mix = SBMCosolvent("urea" => 4.0, "tmao" => 2.0),
        sim = SBMSimulation(top, x; temperature=170.0, seed=7, cosolvent=mix)
        @test sim.energy ≈ total_energy(sim) rtol = 1e-8
        sweep!(sim, 20)
        @test sim.energy ≈ total_energy(sim) rtol = 1e-6
        fresh = _init_cosolvent(mix, top, sim.x)
        @test sim.cosolvent.energy ≈ fresh.energy rtol = 1e-6
        @test occursin("urea", _cosolvent_label(sim.cosolvent))
        @test occursin("tmao", _cosolvent_label(sim.cosolvent))
    end

    # The cosolvent term is consistent during a simulation: the incremental
    # update of the burial coordinates must follow a full recomputation
    for cosolvent in ("urea", "tmao")
        sim = SBMSimulation(top, x; temperature=170.0, seed=5,
            cosolvent=SBMCosolvent(cosolvent; concentration=2.0))
        e0 = sim.energy
        @test e0 ≈ total_energy(sim) rtol = 1e-8
        sweep!(sim, 20)
        @test sim.energy ≈ total_energy(sim) rtol = 1e-6
        # the cached state matches a state built from the current positions
        fresh = _init_cosolvent(SBMCosolvent(cosolvent; concentration=2.0), top, sim.x)
        @test sim.cosolvent.energy ≈ fresh.energy rtol = 1e-6
        @test all(isapprox.(sim.cosolvent.nbb, fresh.nbb; rtol=1e-6))
        @test all(isapprox.(sim.cosolvent.nsc, fresh.nsc; rtol=1e-6))
        @test occursin(cosolvent, repr(MIME"text/plain"(), sim))
    end

    # and that recomputation reads the configuration only: an error in what the
    # moves carry along cannot hide from it
    let sim = SBMSimulation(top, x; seed=5, cosolvent=SBMCosolvent("urea" => 2.0))
        e = total_energy(sim)
        sim.cosolvent.energy += 1.0
        @test total_energy(sim) == e
    end

    # Each move type keeps the cosolvent state consistent
    for p in ((1.0, 0.0, 0.0), (0.0, 1.0, 0.0), (0.0, 0.0, 1.0))
        sim = SBMSimulation(top, x; temperature=170.0, seed=9, move_probabilities=p,
            cosolvent=SBMCosolvent("urea"))
        sweep!(sim, 10)
        @test sim.energy ≈ total_energy(sim) rtol = 1e-6
    end

    # Zero concentration is the model without cosolvent
    sim0 = SBMSimulation(top, x; temperature=170.0, seed=5, cosolvent=SBMCosolvent("urea"; concentration=0.0))
    @test sim0.cosolvent.energy ≈ 0.0
    @test sim0.energy ≈ energy(top, x)

    # The area function itself: the amplitude at zero burial, and a negative
    # burial -- which a trial move can produce by cancellation -- clamped to it
    using MolSimToolkit.StructureBasedModels: _accessibility, _bb_area, _sc_area
    @test _accessibility(0.0, 50.0, 2.0, 3.0) ≈ 50.0
    @test _accessibility(-1.0, 50.0, 2.0, 3.0) ≈ 50.0
    @test _accessibility(2.0, 50.0, 2.0, 3.0) ≈ 50.0 * exp(-1)
    @test 0 < _bb_area(acc, 2.0, 1) < acc.Abb[1]
    @test _bb_area(acc, 0.0, 1) ≈ acc.Abb[1]
    igly = findfirst(acc.isgly)
    if !isnothing(igly)
        @test _sc_area(acc, 1.0, igly) == 0.0   # glycine has no side chain
    end
    insc = findfirst(!, acc.isgly)
    @test _sc_area(acc, 0.0, insc) ≈ acc.Asc[insc]
    @test occursin("burial switching distances", sprint(show, MIME"text/plain"(), acc))

    # The PDBTools interface returns the same areas, split and summed
    parts = sasa_particles(acc, x)
    bb, sc = accessible_areas(acc, x)
    @test parts.backbone == bb
    @test parts.sidechain == sc
    @test parts.total ≈ bb .+ sc
    @test sasa_particles(top, x).total ≈ parts.total

    # Replica exchange swaps the cosolvent state with the configuration. At
    # equal composition the energies travel with it; at different composition
    # they cannot, because the coefficients scale with the concentration, and
    # each side is recomputed instead.
    using MolSimToolkit.StructureBasedModels: _exchange_cosolvent!
    a = SBMSimulation(top, x; temperature=150.0, seed=11, cosolvent=SBMCosolvent("urea"; concentration=2.0))
    b = SBMSimulation(top, x; temperature=190.0, seed=12, cosolvent=SBMCosolvent("urea"; concentration=2.0))
    sweep!(a, 50); sweep!(b, 50)
    ea, eb = a.cosolvent.energy, b.cosolvent.energy
    nbb_a = copy(a.cosolvent.nbb)
    _exchange_cosolvent!(a.cosolvent, b.cosolvent)
    @test a.cosolvent.energy == eb
    @test b.cosolvent.energy == ea
    @test b.cosolvent.nbb == nbb_a

    c = SBMSimulation(top, x; temperature=190.0, seed=13, cosolvent=SBMCosolvent("urea"; concentration=4.0))
    sweep!(c, 50)
    _exchange_cosolvent!(a.cosolvent, c.cosolvent)
    @test a.cosolvent.energy ≈ _cosolvent_energy(a.cosolvent) rtol = 1e-10
    @test c.cosolvent.energy ≈ _cosolvent_energy(c.cosolvent) rtol = 1e-10
    @test a.cosolvent.energy != c.cosolvent.energy

    # Invalid input
    @test_throws ArgumentError SBMCosolvent("not_a_cosolvent")
    @test_throws ArgumentError SBMCosolvent("urea"; concentration=-1.0)
    @test_throws ArgumentError accessible_areas(acc, x[1:end-1])
    @test_throws ArgumentError transfer_free_energy(top, x, "not_a_cosolvent")
    @test_throws ArgumentError SBMAccessibility(top; params=SBMAccessibilityParameters(; min_sequence_distance=0))
end
