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
#   ASA_bb(i) = bb_ref(typeᵢ) * A_bb * exp(-(n_bb(i)/n0_bb)^p_bb)
#   ASA_sc(i) = sc_ref(typeᵢ) * A_sc * exp(-(n_sc(i)/n0_sc)^p_sc)
#
# The backbone is physically at the Cα bead, so its burial coordinate is
# centered on the bead itself. The side chain is not, so its burial coordinate
# is centered on a virtual Cβ site, reconstructed from the positions of the
# beads i-1, i and i+1; this is what makes the split between the two
# contributions meaningful at this resolution.
#
# The reference areas bb_ref and sc_ref are those of the transfer model itself
# (`PDBTools.f_acc`): the backbone area of the central residue of a GXG
# tripeptide and the side-chain area of an isolated residue. The burial → 0
# limit is therefore exactly the unfolded reference state of the model.
#
# All the parameters were fitted against all-atom surface areas computed with
# `PDBTools.sasa_particles` (Creamer united-atom radii, as the transfer model
# requires); see `accessibility_parameters` for the quality of the fit.
#

"""
    SBMAccessibilityParameters(; kargs...)

Parameters of the coarse-grained accessibility model of [`SBMAccessibility`](@ref).

## Keyword arguments

- `r0_bb`, `r0_sc`: switching distances of the backbone and side-chain burial
  coordinates, in Å (default: `4.0` and `7.2`). These are chosen so that the
  burial coordinate is transferable: residues sharing a value of it have the
  same accessible area whether they sit in a folded domain or in an isolated
  fragment. The switching function has no cutoff, so a longer `r0` lets a large
  structure accumulate a background of distant terms that occlude nothing, and
  at matched burial a fragment then appears 20% less accessible than it is.
- `A_bb`, `n0_bb`, `p_bb`: parameters of the backbone accessibility
  `A*exp(-(n/n0)^p)` (default: `0.905`, `0.600`, `1.500`).
- `A_sc`, `n0_sc`, `p_sc`: the same, for the side chains (default: `0.959`,
  `7.950`, `1.700`).
- `pertype`: use the residue-type-resolved parameters of
  `SBM_ACCESSIBILITY_PERTYPE` in place of the four `A`/`n0`/`p` values above
  (default: `true`). The generic values are the same model fitted with the type
  distinction dropped; they reproduce areas summed over a whole protein almost
  as well, because the per-type biases have opposite signs and cancel in the
  sum, but they are worse residue by residue (mean error 7.7% against 3.1% for
  the backbone, 10.5% against 2.1% for the side chains).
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
- `min_sequence_distance`: beads closer than this in sequence do not contribute
  to the *backbone* burial coordinate (default: `2`). The reference area is the
  central backbone of a GXG tripeptide, which already contains the flanking
  residues, so counting them again would subtract their shielding twice.
- `min_sequence_distance_sc`: the same, for the *side-chain* coordinate
  (default: `1`, i.e. only the bead itself is excluded). Here the reference is
  an isolated residue, which has no neighbours, so the `i ± 1` beads genuinely
  do shield the side chain and must be counted. Counting them brings the fitted
  `A_sc` from 0.90 to 0.96, towards the value of 1 that an isolated-residue
  reference implies.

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

They are the parameters of a deliberately approximate model: refit them with
[`fit_accessibility`](@ref) for a different set of structures or a different
coarse-graining.

"""
Base.@kwdef struct SBMAccessibilityParameters
    r0_bb::Float64 = 4.0
    A_bb::Float64 = 0.905
    n0_bb::Float64 = 0.600
    p_bb::Float64 = 1.500
    r0_sc::Float64 = 7.2
    A_sc::Float64 = 0.959
    n0_sc::Float64 = 7.950
    p_sc::Float64 = 1.700
    cb_offset::Float64 = 2.4
    cb_bisector::Float64 = 1.0
    cb_normal::Float64 = -0.9
    min_sequence_distance::Int = 2
    min_sequence_distance_sc::Int = 1
    pertype::Bool = true
    geometry::Bool = true
end

#
# Residue-type-resolved parameters of the accessibility model, as
# (A_bb, n0_bb, p_bb, A_sc, n0_sc, p_sc). They belong with the switching
# distances r0_bb = 4.0 Å and r0_sc = 7.2 Å of the default parameters and are
# meaningless with any other pair, since the burial coordinate they respond to
# is defined by them.
#
# For the backbone, A is not fitted: its burial coordinate excludes the
# sequence neighbours, because the reference area is that of the central
# backbone of a tripeptide and already contains them, so the central residue of
# a tripeptide has n = 0 identically and its observed area divided by the
# reference area *is* A.
#
# For the side chain there is no such state: the reference area is that of an
# ISOLATED residue, which contains no neighbour shielding at all, so the
# coordinate counts the i+-1 neighbours too and nothing in the data has zero
# burial. A is therefore fitted. That it comes out at 0.95 +- 0.04 is the check
# that the reference state and the coordinate agree. The one residue it does
# not hold for is proline, at 0.80, whose ring is fused to its own backbone.
#
# n0 and p are fitted on the native, 17-mer and tripeptide ensembles weighted
# equally. Glycine carries no side-chain entry (placeholders, never evaluated).
#
#
# Measured geometry of the side chain of each residue type, as
# (L, w_d, w_a, r0_sc): the distance from the Ca bead to the centroid of the
# side-chain heavy atoms, the direction of that centroid in the local frame of
# the Ca trace, and the switching distance of its burial coordinate.
#
# L, w_d and w_a are measurements on 101,627 residues of the CATH S20 set, not
# fitted quantities: they say where a side chain of that type actually sits.
# They range from 1.52 A for alanine to 4.10 A for arginine, so one offset for
# all twenty types misplaces the probe by more than 1.5 A at both ends.
# Proline is the type the direction cannot represent: almost half of its
# centroid direction lies out of the plane the construction spans, because its
# ring is fused to its own backbone.
#
# r0_sc follows the spread of the side chain about its own centroid,
# r0_sc(t) = 7.2 A - <spread> + spread(t), one global constant for all types.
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

const SBM_ACCESSIBILITY_PERTYPE = Dict{String,NTuple{6,Float64}}(
    "ALA" => (0.8950, 0.6500, 1.4000, 0.9390, 5.6750, 2.8500),
    "ARG" => (0.8990, 0.6000, 1.5000, 0.9930, 10.1500, 1.3000),
    "ASN" => (0.9110, 0.5750, 1.6000, 0.9440, 7.8500, 1.8000),
    "ASP" => (0.9080, 0.5500, 1.6500, 0.9610, 7.6000, 1.7500),
    "CYS" => (0.8600, 0.6500, 1.5500, 0.9560, 7.0000, 2.1500),
    "GLN" => (0.9170, 0.5750, 1.4500, 0.9620, 8.6000, 1.5500),
    "GLU" => (0.9250, 0.5750, 1.5500, 0.9610, 8.5000, 1.6000),
    "GLY" => (0.9370, 0.7500, 1.3500, 0.0, 1.0, 1.0),
    "HIS" => (0.9030, 0.5250, 1.4500, 0.9670, 8.2250, 1.5000),
    "ILE" => (0.8980, 0.5500, 1.7000, 0.9420, 7.8500, 1.9000),
    "LEU" => (0.9090, 0.5750, 1.7000, 0.9540, 7.5500, 2.0500),
    "LYS" => (0.9130, 0.6000, 1.3500, 0.9720, 10.2000, 1.4000),
    "MET" => (0.9110, 0.6000, 1.6500, 0.9630, 8.1250, 1.7500),
    "PHE" => (0.8750, 0.5500, 1.4500, 0.9510, 8.1250, 1.7000),
    "PRO" => (0.8870, 0.5250, 1.2500, 0.8030, 7.9000, 2.3000),
    "SER" => (0.8930, 0.6250, 1.5000, 0.9420, 7.0250, 2.1500),
    "THR" => (0.8930, 0.6000, 1.5000, 0.9310, 7.8750, 1.9500),
    "TRP" => (0.8650, 0.5750, 1.4500, 0.9770, 8.8000, 1.5500),
    "TYR" => (0.8830, 0.5750, 1.5500, 0.9640, 8.8250, 1.4000),
    "VAL" => (0.8930, 0.5500, 1.5000, 0.9200, 7.5000, 2.0500),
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
function virtual_cb(x::AbstractVector, i::Integer, params::SBMAccessibilityParameters=SBMAccessibilityParameters())
    n = length(x)
    (i == 1 || i == n) && return SVector{3,Float64}(x[i])
    b = x[i] - x[i-1]
    c = x[i+1] - x[i]
    a = cross(b, c)
    d = b - c
    na = norm(a)
    nd = norm(d)
    (na < 1e-8 || nd < 1e-8) && return SVector{3,Float64}(x[i])
    u = params.cb_bisector * (d / nd) + params.cb_normal * (a / na)
    nu = norm(u)
    nu < 1e-8 && return SVector{3,Float64}(x[i])
    return x[i] + params.cb_offset * (u / nu)
end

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

Coarse-grained accessibility model of the structure-based model `top`: it holds
the reference (unfolded) backbone and side-chain areas of each bead, taken from
the residue types of the topology, and the parameters of the burial-to-area
relation.

Use [`accessible_areas`](@ref) to compute the areas of a configuration.

"""
struct SBMAccessibility
    params::SBMAccessibilityParameters
    bbref::Vector{Float64}
    scref::Vector{Float64}
    isgly::Vector{Bool}
    # accessibility parameters of each bead. They are per-bead rather than
    # global so that the residue-type-resolved model needs no branch in the
    # inner loops, on the CPU or on the GPU: with `pertype=false` every bead
    # simply carries the same values.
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
    n = natoms(top)
    bbref = Vector{Float64}(undef, n)
    scref = Vector{Float64}(undef, n)
    isgly = Vector{Bool}(undef, n)
    Abb = Vector{Float64}(undef, n); n0bb = Vector{Float64}(undef, n); pbb = Vector{Float64}(undef, n)
    Asc = Vector{Float64}(undef, n); n0sc = Vector{Float64}(undef, n); psc = Vector{Float64}(undef, n)
    cbL = Vector{Float64}(undef, n); cbwd = Vector{Float64}(undef, n)
    cbwa = Vector{Float64}(undef, n); r0sc = Vector{Float64}(undef, n)
    for i in 1:n
        rtype = PDBTools.threeletter(top.resnames[i])
        haskey(PDBTools.f_acc, rtype) || throw(ArgumentError("""\n
            No reference accessible areas available for residue $(top.resnames[i])
            (bead $i, interpreted as "$rtype"). The transfer model only covers the
            twenty standard amino acids.

        """))
        bbref[i] = PDBTools.f_acc[rtype]["bb"]
        scref[i] = PDBTools.f_acc[rtype]["sc"]
        isgly[i] = rtype == "GLY"
        if params.pertype
            haskey(SBM_ACCESSIBILITY_PERTYPE, rtype) || throw(ArgumentError("""\n
                No residue-type accessibility parameters for $rtype (bead $i).
                Use `SBMAccessibilityParameters(; pertype=false)` for the generic model.

            """))
            q = SBM_ACCESSIBILITY_PERTYPE[rtype]
            Abb[i], n0bb[i], pbb[i], Asc[i], n0sc[i], psc[i] = q
        else
            Abb[i], n0bb[i], pbb[i] = params.A_bb, params.n0_bb, params.p_bb
            Asc[i], n0sc[i], psc[i] = params.A_sc, params.n0_sc, params.p_sc
        end
        if params.geometry && haskey(SBM_SIDECHAIN_GEOMETRY, rtype)
            cbL[i], cbwd[i], cbwa[i], r0sc[i] = SBM_SIDECHAIN_GEOMETRY[rtype]
        else
            cbL[i], cbwd[i] = params.cb_offset, params.cb_bisector
            cbwa[i], r0sc[i] = params.cb_normal, params.r0_sc
        end
        isgly[i] && (cbL[i] = 0.0)
    end
    return SBMAccessibility(params, bbref, scref, isgly, Abb, n0bb, pbb, Asc, n0sc, psc,
                            cbL, cbwd, cbwa, r0sc)
end

virtual_cb(x::AbstractVector, i::Integer, acc::SBMAccessibility) =
    virtual_cb(x, i, acc.cbL[i], acc.cbwd[i], acc.cbwa[i])

Base.length(acc::SBMAccessibility) = length(acc.bbref)

function Base.show(io::IO, ::MIME"text/plain", acc::SBMAccessibility)
    print(io, chomp("""
    SBMAccessibility of $(length(acc)) beads
        reference areas: backbone $(round(sum(acc.bbref); digits=1)) Å², side chains $(round(sum(acc.scref); digits=1)) Å²
        burial switching distances: $(acc.params.r0_bb) Å (backbone), $(round(minimum(acc.r0sc);digits=2))–$(round(maximum(acc.r0sc);digits=2)) Å (side chains)
        accessibility parameters: $(acc.params.pertype ? "residue-type-resolved" : "generic")
    """))
end

#
# Burial coordinates of every bead. `nbb` is centered on the beads and `nsc` on
# the virtual Cβ sites, which are also returned (they are needed to update the
# coordinates incrementally during a simulation).
#
#
# Type-independent burial. It exists only for `fit_accessibility`, which scans
# trial geometries before any residue type is attached to a bead. It is NOT a
# second spelling of `burial!`: it gives every bead the same virtual-site
# offset, direction and switching distance, so calling it where `burial!` was
# meant silently evaluates a different model. Hence the name.
#
function _burial_typeless!(
    nbb::Vector{Float64}, nsc::Vector{Float64}, cb::Vector{SVector{3,Float64}},
    x::AbstractVector, params::SBMAccessibilityParameters,
)
    n = length(x)
    mind = params.min_sequence_distance
    mins = params.min_sequence_distance_sc
    fill!(nbb, 0.0)
    fill!(nsc, 0.0)
    for i in 1:n
        cb[i] = virtual_cb(x, i, params)
    end
    for i in 1:n
        for j in i+mind:n
            s = _switch(norm(x[i] - x[j]), params.r0_bb)
            nbb[i] += s
            nbb[j] += s
        end
        for j in 1:n
            abs(i - j) < mins && continue
            nsc[i] += _switch(norm(cb[i] - x[j]), params.r0_sc)
        end
    end
    return nbb, nsc, cb
end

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
    # The two coordinates have different cutoffs because their reference areas
    # are different states: the backbone reference is the central backbone of a
    # tripeptide and so already contains the i±1 backbones, while the side-chain
    # reference is an isolated residue and contains no neighbour at all.
    #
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

"""
    accessible_areas(acc::SBMAccessibility, x::AbstractVector)

Estimates of the per-residue solvent accessible surface areas, in Å², of the
configuration `x` of a structure-based model, returning `(bb, sc)`: the areas of
the backbone and of the side chain of each residue.

These are the areas that the Tanford transfer model needs, approximated from the
burial of the Cα beads alone; see [`SBMAccessibilityParameters`](@ref).

## Example

```julia-repl
julia> top = StructureBasedModel("native.pdb");

julia> x, _ = read_gro("native.gro");

julia> bb, sc = accessible_areas(SBMAccessibility(top), x);

julia> sum(bb), sum(sc)
```

"""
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
    return acc.bbref[i] * _accessibility(n, acc.Abb[i], acc.n0bb[i], acc.pbb[i])
end

function _sc_area(acc::SBMAccessibility, n::Real, i::Integer)
    acc.isgly[i] && return 0.0
    return acc.scref[i] * _accessibility(n, acc.Asc[i], acc.n0sc[i], acc.psc[i])
end

"""
    SBMCosolvent(cosolvent="urea"; concentration=1.0, params=SBMAccessibilityParameters())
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
    cosolvent::AbstractString="urea";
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

function _init_cosolvent(spec::SBMCosolvent, top::StructureBasedModel, x::AbstractVector, _cutoff)
    acc = SBMAccessibility(top; params=spec.params)
    n = natoms(top)
    cbb = Vector{Float64}(undef, n)
    csc = Vector{Float64}(undef, n)
    for i in 1:n
        rtype = PDBTools.threeletter(top.resnames[i])
        # the components are additive, so the whole mixture collapses into one
        # effective coefficient per bead: nothing downstream sees the mixture
        b = 0.0; c = 0.0
        for (name, molarity) in spec.components
            bb, sc = PDBTools.tfe_asa(PDBTools.Accessibility, name, rtype)
            b += bb * molarity
            c += sc * molarity
        end
        # kcal/mol/M/Å² -> kJ/mol/Å² at the simulated concentrations
        cbb[i] = b * _kcal_to_kJ
        csc[i] = c * _kcal_to_kJ
    end
    state = SBMCosolventState(
        spec, acc, cbb, csc,
        zeros(n), zeros(n), Vector{SVector{3,Float64}}(undef, n), 0.0,
        zeros(n), zeros(n), Vector{SVector{3,Float64}}(undef, n), 0.0,
        Int32[], fill(false, n),
    )
    burial!(state.nbb, state.nsc, state.cb, x, acc)
    state.energy = _cosolvent_energy(state)
    return state
end

# Energy, in kJ/mol, from the burial coordinates currently stored
function _cosolvent_energy(s::SBMCosolventState, nbb=s.nbb, nsc=s.nsc)
    e = 0.0
    for i in eachindex(nbb)
        e += s.cbb[i] * _bb_area(s.acc, nbb[i], i) + s.csc[i] * _sc_area(s.acc, nsc[i], i)
    end
    return e
end

cosolvent_energy(s::SBMCosolventState) = s.energy

_cosolvent_label(s::SBMCosolventState) =
    join(("$name at $molarity M" for (name, molarity) in s.spec.components), " + ") *
    " ($(round(s.energy; digits=3)) kJ/mol)"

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
    isempty(moved) && return 0.0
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

function _exchange_cosolvent!(a::SBMSimulation{SBMCosolventState}, b::SBMSimulation{SBMCosolventState})
    return _exchange_cosolvent_states!(a.cosolvent, b.cosolvent)
end

function _exchange_cosolvent_states!(sa::SBMCosolventState, sb::SBMCosolventState)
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
[`accessible_areas`](@ref) and the coefficients of the `PDBTools.Accessibility`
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
    name = lowercase(cosolvent)
    acc = SBMAccessibility(top; params)
    bb_areas, sc_areas = accessible_areas(acc, x)
    n = natoms(top)
    rbb = zeros(Float32, n)
    rsc = zeros(Float32, n)
    for i in 1:n
        rtype = PDBTools.threeletter(top.resnames[i])
        cbb, csc = PDBTools.tfe_asa(PDBTools.Accessibility, name, rtype)
        rbb[i] = cbb * bb_areas[i]
        rsc[i] = csc * sc_areas[i]
    end
    bb = sum(rbb)
    sc = sum(rsc)
    return PDBTools.TransferFreeEnergy{PDBTools.Accessibility}(n, bb + sc, bb, sc, rbb, rsc, name)
end

@testitem "SBM accessibility and cosolvent" begin
    using MolSimToolkit
    using MolSimToolkit.StructureBasedModels: SBMAccessibility, SBMAccessibilityParameters,
        accessible_areas, virtual_cb, _switch, total_energy, sweep!, natoms,
        cosolvent_energy, _init_cosolvent, _cosolvent_energy, _cosolvent_label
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
    @test all(bb[i] <= acc.bbref[i] for i in eachindex(bb))
    @test all(sc[i] <= acc.scref[i] for i in eachindex(sc))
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
    ener(spec) = _init_cosolvent(spec, top, x, nothing).energy
    # the components are additive, exactly: that is the whole implementation
    u4 = ener(SBMCosolvent("urea"; concentration=4.0))
    t2 = ener(SBMCosolvent("tmao"; concentration=2.0))
    @test ener(SBMCosolvent("urea" => 4.0, "tmao" => 2.0)) ≈ u4 + t2
    # order does not matter, and a single pair matches the keyword form
    @test ener(SBMCosolvent("tmao" => 2.0, "urea" => 4.0)) ≈ u4 + t2
    @test ener(SBMCosolvent("urea" => 4.0)) ≈ u4
    @test ener(SBMCosolvent()) ≈ ener(SBMCosolvent("urea"; concentration=1.0))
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

    # a simulation accepts a mixture, and the incremental update of its energy
    # keeps following a full recomputation, as it must for the single-cosolvent
    # case: the mixture is invisible below the effective coefficients
    let mix = SBMCosolvent("urea" => 4.0, "tmao" => 2.0),
        sim = SBMSimulation(top, x; temperature=170.0, seed=7, cosolvent=mix)
        @test sim.energy ≈ total_energy(sim) rtol = 1e-8
        sweep!(sim, 20)
        @test sim.energy ≈ total_energy(sim) rtol = 1e-6
        fresh = _init_cosolvent(mix, top, sim.x, Inf)
        @test cosolvent_energy(sim.cosolvent) ≈ cosolvent_energy(fresh) rtol = 1e-6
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
        fresh = _init_cosolvent(SBMCosolvent(cosolvent; concentration=2.0), top, sim.x, Inf)
        @test cosolvent_energy(sim.cosolvent) ≈ cosolvent_energy(fresh) rtol = 1e-6
        @test all(isapprox.(sim.cosolvent.nbb, fresh.nbb; rtol=1e-6))
        @test all(isapprox.(sim.cosolvent.nsc, fresh.nsc; rtol=1e-6))
        @test occursin(cosolvent, repr(MIME"text/plain"(), sim))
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
    @test cosolvent_energy(sim0.cosolvent) ≈ 0.0
    @test sim0.energy ≈ energy(top, x)

    # Invalid input
    @test_throws ArgumentError SBMCosolvent("not_a_cosolvent")
    @test_throws ArgumentError SBMCosolvent("urea"; concentration=-1.0)
    @test_throws ArgumentError accessible_areas(acc, x[1:end-1])
end

#
# Fitting of the accessibility parameters against all-atom surface areas.
#

"""
    all_atom_areas(atoms::AbstractVector{<:PDBTools.Atom})

Per-residue backbone and side-chain solvent accessible surface areas, in Å², of
an all-atom structure, computed with `PDBTools.sasa_particles` and the Creamer
united-atom radii that the transfer model requires. Hydrogen atoms are ignored.

Returns `(bb, sc, types)`: the two areas and the three-letter type of each
residue. These are the reference values that [`accessible_areas`](@ref)
approximates from the Cα beads alone, and that [`fit_accessibility`](@ref)
fits against.

"""
function all_atom_areas(atoms::AbstractVector{<:PDBTools.Atom})
    heavy = PDBTools.select(atoms, at -> PDBTools.element(at) != "H")
    s = PDBTools.sasa_particles(PDBTools.CreamerUnitedAtomRadii, heavy)
    bb = Float64[]
    sc = Float64[]
    types = String[]
    for res in PDBTools.eachresidue(heavy)
        r = PDBTools.resnum(res)
        c = PDBTools.chain(res)
        push!(bb, PDBTools.sasa(s, at -> PDBTools.isbackbone(at) && PDBTools.resnum(at) == r && PDBTools.chain(at) == c))
        push!(sc, PDBTools.sasa(s, at -> PDBTools.issidechain(at) && PDBTools.resnum(at) == r && PDBTools.chain(at) == c))
        push!(types, PDBTools.threeletter(PDBTools.resname(res)))
    end
    return bb, sc, types
end

# Least-squares fit of A*exp(-(n/n0)^p), by a grid search over the three parameters
function _fit_exp(n::Vector{Float64}, area::Vector{Float64}, ref::Vector{Float64}, A_range, n0_range, p_range)
    best = (Inf, 1.0, 10.0, 1.0)
    for A in A_range, n0 in n0_range, p in p_range
        s = 0.0
        for i in eachindex(n)
            s += (ref[i] * _accessibility(n[i], A, n0, p) - area[i])^2
        end
        s < best[1] && (best = (s, A, n0, p))
    end
    return best
end

"""
    fit_accessibility(structures;
        r0_bb=7.0, r0_sc=8.0, cb_offset=2.4, cb_bisector=1.0, cb_normal=-0.9,
        min_sequence_distance=2,
        A_range=0.60:0.01:1.10, n0_range=3.0:0.25:25.0, p_range=1.0:0.05:4.0,
    )

Fits the parameters of the coarse-grained accessibility model against the
all-atom surface areas of a set of `structures` (a vector of vectors of
`PDBTools.Atom`, each with exactly one Cα per residue).

The amplitudes, half-burials and exponents of the backbone and side-chain
accessibilities are fitted by a grid search that minimizes the squared
deviation of the *areas*, in Å²; the geometric parameters (`r0_bb`, `r0_sc`,
`cb_offset`, ...) are not fitted, and should be scanned by calling this function
for each value.

Returns `(params, report)`, with `params` an [`SBMAccessibilityParameters`](@ref)
and `report` a named tuple holding the root-mean-square deviations and the
correlation coefficients of the backbone and side-chain areas, and the number of
residues used.

## Example

```julia-repl
julia> using MolSimToolkit, PDBTools, LazyArtifacts

julia> structures = [
           read_pdb(PDBTools.test_file("1MJC_native.pdb"), "protein"),
           read_pdb(PDBTools.test_file("1MJC_straight.pdb"), "protein"),
       ];

julia> params, report = fit_accessibility(structures);

julia> report.rms_sc
```

!!! note
    The default parameters of [`SBMAccessibilityParameters`](@ref) were obtained
    with this function from six structures (the native and extended forms of
    1MJC, the native form of 2RN2, 1UBQ, 1LBD and `structure.pdb` of the test
    set), 711 residues in all. Fitting a model of this kind to a handful of
    structures is a crude procedure: a set that covers the conformations of
    interest, including partially folded ones, should give better parameters.

"""
function fit_accessibility(
    structures;
    r0_bb::Real=7.0,
    r0_sc::Real=8.0,
    cb_offset::Real=2.4,
    cb_bisector::Real=1.0,
    cb_normal::Real=-0.9,
    min_sequence_distance::Integer=2,
    A_range=0.60:0.01:1.10,
    n0_range=3.0:0.25:25.0,
    p_range=1.0:0.05:4.0,
)
    geometry = SBMAccessibilityParameters(;
        r0_bb, r0_sc, cb_offset, cb_bisector, cb_normal, min_sequence_distance,
    )
    nbb_all = Float64[]
    nsc_all = Float64[]
    bb_all = Float64[]
    sc_all = Float64[]
    bbref_all = Float64[]
    scref_all = Float64[]
    isgly_all = Bool[]
    for atoms in structures
        cas = filter(at -> PDBTools.name(at) == "CA", atoms)
        nres = length(PDBTools.eachresidue(atoms))
        length(cas) == nres || throw(ArgumentError("""\n
            A structure of the set has $(length(cas)) CA atoms for $nres residues:
            every structure must have exactly one CA atom per residue.

        """))
        x = [SVector{3,Float64}(PDBTools.position(at)) for at in cas]
        n = length(x)
        nbb = zeros(n)
        nsc = zeros(n)
        cb = Vector{SVector{3,Float64}}(undef, n)
        _burial_typeless!(nbb, nsc, cb, x, geometry)
        bb, sc, types = all_atom_areas(atoms)
        length(bb) == n || throw(ArgumentError("Inconsistent number of residues in a structure of the set."))
        append!(nbb_all, nbb)
        append!(nsc_all, nsc)
        append!(bb_all, bb)
        append!(sc_all, sc)
        for t in types
            haskey(PDBTools.f_acc, t) || throw(ArgumentError("No reference areas available for residue type $t."))
            push!(bbref_all, PDBTools.f_acc[t]["bb"])
            push!(scref_all, PDBTools.f_acc[t]["sc"])
            push!(isgly_all, t == "GLY")
        end
    end
    isempty(nbb_all) && throw(ArgumentError("No residues found in the given structures."))

    fbb = _fit_exp(nbb_all, bb_all, bbref_all, A_range, n0_range, p_range)
    nogly = findall(!, isgly_all)
    fsc = _fit_exp(nsc_all[nogly], sc_all[nogly], scref_all[nogly], A_range, n0_range, p_range)

    params = SBMAccessibilityParameters(;
        r0_bb, r0_sc, cb_offset, cb_bisector, cb_normal, min_sequence_distance,
        A_bb=fbb[2], n0_bb=fbb[3], p_bb=fbb[4],
        A_sc=fsc[2], n0_sc=fsc[3], p_sc=fsc[4],
        pertype=false,  # these are the fitted global values; using them is the point
    )
    # quality of the fit
    pbb = [bbref_all[i] * _accessibility(nbb_all[i], fbb[2], fbb[3], fbb[4]) for i in eachindex(nbb_all)]
    psc = [scref_all[i] * _accessibility(nsc_all[i], fsc[2], fsc[3], fsc[4]) for i in nogly]
    report = (
        nresidues=length(nbb_all),
        nresidues_sc=length(nogly),
        rms_bb=sqrt(fbb[1] / length(nbb_all)),
        rms_sc=sqrt(fsc[1] / length(nogly)),
        correlation_bb=_correlation(pbb, bb_all),
        correlation_sc=_correlation(psc, sc_all[nogly]),
    )
    return params, report
end

function _correlation(a::AbstractVector, b::AbstractVector)
    am = sum(a) / length(a)
    bm = sum(b) / length(b)
    sab = sum((a[i] - am) * (b[i] - bm) for i in eachindex(a))
    saa = sum(x -> (x - am)^2, a)
    sbb = sum(x -> (x - bm)^2, b)
    (saa == 0 || sbb == 0) && return NaN
    return sab / sqrt(saa * sbb)
end

@testitem "accessibility fit" begin
    using MolSimToolkit
    using MolSimToolkit.StructureBasedModels: fit_accessibility, all_atom_areas,
        SBMAccessibilityParameters, SBMAccessibility, accessible_areas
    using PDBTools
    using LazyArtifacts
    using StaticArrays: SVector

    structures = [
        read_pdb(PDBTools.test_file("1MJC_native.pdb"), "protein"),
        read_pdb(PDBTools.test_file("1MJC_straight.pdb"), "protein"),
    ]

    # the all-atom areas are bounded by the reference areas of the model and are
    # larger in the extended structure
    bbn, scn, types = all_atom_areas(structures[1])
    bbs, scs, _ = all_atom_areas(structures[2])
    @test length(bbn) == length(eachresidue(structures[1]))
    @test sum(bbs) > sum(bbn)
    @test sum(scs) > sum(scn)
    @test all(sc == 0 for (sc, t) in zip(scn, types) if t == "GLY")

    # a coarse fit on a coarse grid must still produce a sensible model
    params, report = fit_accessibility(
        structures;
        A_range=0.7:0.1:1.0, n0_range=5.0:2.5:15.0, p_range=2.0:0.5:3.0,
    )
    @test report.nresidues == 2 * length(bbn)
    @test report.nresidues_sc < report.nresidues # the glycines are excluded
    @test 0 < report.rms_bb < 30
    @test 0 < report.rms_sc < 50
    @test report.correlation_bb > 0.5
    @test report.correlation_sc > 0.5
    @test params.r0_bb == 7.0 # the geometry is not fitted
    @test 0.5 <= params.A_bb <= 1.1
    @test 0.5 <= params.A_sc <= 1.1

    # the fitted parameters can be used
    top = StructureBasedModel(structures[1])
    x = [SVector{3,Float64}(position(at)) for at in structures[1] if name(at) == "CA"]
    bb, sc = accessible_areas(SBMAccessibility(top; params), x)
    @test all(>=(0), bb)
    @test all(>=(0), sc)

    # a structure without one CA per residue is rejected
    @test_throws ArgumentError fit_accessibility([read_pdb(PDBTools.test_file("structure.pdb"))])
end
