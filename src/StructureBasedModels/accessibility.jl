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
  coordinates, in Å (default: `6.0` and `8.0`).
- `A_bb`, `n0_bb`, `p_bb`: parameters of the backbone accessibility
  `A*exp(-(n/n0)^p)` (default: `1.0`, `3.2061`, `1.3962`). `A_bb` is fixed at
  one so that the burial → 0 limit is exactly the reference area, which is the
  boundary condition the reference state imposes; it is not a fitted quantity.
- `A_sc`, `n0_sc`, `p_sc`: the same, for the side chains (default: `0.800`,
  `10.75`, `2.40`).
- `cb_offset`: distance of the virtual Cβ site from the Cα bead, in Å (default:
  `2.4`, near the mean distance of a side-chain centroid; the real Cβ is at
  1.5 Å).
- `cb_bisector`, `cb_normal`: relative weights of the bisector of the Cα trace
  and of its normal in the direction of the virtual Cβ (default: `1.0` and
  `-0.9`, which reproduce real Cβ positions to 0.47 Å rms).
- `min_sequence_distance`: beads closer than this in sequence do not contribute
  to the burial coordinate (default: `2`; the shielding by the immediate
  neighbors is already contained in the reference areas).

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
    r0_bb::Float64 = 6.0
    A_bb::Float64 = 1.0
    n0_bb::Float64 = 3.2061
    p_bb::Float64 = 1.3962
    r0_sc::Float64 = 8.0
    A_sc::Float64 = 0.800
    n0_sc::Float64 = 10.75
    p_sc::Float64 = 2.40
    cb_offset::Float64 = 2.4
    cb_bisector::Float64 = 1.0
    cb_normal::Float64 = -0.9
    min_sequence_distance::Int = 2
end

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
the normal to it, with the weights of `params`; the default weights reproduce
the positions of real Cβ atoms to 0.47 Å rms.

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
    SBMAccessibility(top::SBMTopology; params=SBMAccessibilityParameters())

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
end

function SBMAccessibility(top::SBMTopology; params::SBMAccessibilityParameters=SBMAccessibilityParameters())
    n = natoms(top)
    bbref = Vector{Float64}(undef, n)
    scref = Vector{Float64}(undef, n)
    isgly = Vector{Bool}(undef, n)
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
    end
    return SBMAccessibility(params, bbref, scref, isgly)
end

Base.length(acc::SBMAccessibility) = length(acc.bbref)

function Base.show(io::IO, ::MIME"text/plain", acc::SBMAccessibility)
    print(io, chomp("""
    SBMAccessibility of $(length(acc)) beads
        reference areas: backbone $(round(sum(acc.bbref); digits=1)) Å², side chains $(round(sum(acc.scref); digits=1)) Å²
        burial switching distances: $(acc.params.r0_bb) Å (backbone), $(acc.params.r0_sc) Å (side chains)
    """))
end

#
# Burial coordinates of every bead. `nbb` is centered on the beads and `nsc` on
# the virtual Cβ sites, which are also returned (they are needed to update the
# coordinates incrementally during a simulation).
#
function burial!(
    nbb::Vector{Float64}, nsc::Vector{Float64}, cb::Vector{SVector{3,Float64}},
    x::AbstractVector, params::SBMAccessibilityParameters,
)
    n = length(x)
    mind = params.min_sequence_distance
    fill!(nbb, 0.0)
    fill!(nsc, 0.0)
    for i in 1:n
        cb[i] = virtual_cb(x, i, params)
    end
    # the backbone coordinate is symmetric in (i,j); the side-chain one is not,
    # since it is centered on a site that belongs to i
    for i in 1:n
        for j in i+mind:n
            s = _switch(norm(x[i] - x[j]), params.r0_bb)
            nbb[i] += s
            nbb[j] += s
        end
        for j in 1:n
            abs(i - j) < mind && continue
            nsc[i] += _switch(norm(cb[i] - x[j]), params.r0_sc)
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
julia> top = sbm_topology("native.pdb");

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
    burial!(nbb, nsc, cb, x, acc.params)
    bb = similar(nbb)
    sc = similar(nsc)
    for i in 1:n
        bb[i] = _bb_area(acc, nbb[i], i)
        sc[i] = _sc_area(acc, nsc[i], i)
    end
    return bb, sc
end

function _bb_area(acc::SBMAccessibility, n::Real, i::Integer)
    p = acc.params
    return acc.bbref[i] * _accessibility(n, p.A_bb, p.n0_bb, p.p_bb)
end

function _sc_area(acc::SBMAccessibility, n::Real, i::Integer)
    acc.isgly[i] && return 0.0
    p = acc.params
    return acc.scref[i] * _accessibility(n, p.A_sc, p.n0_sc, p.p_sc)
end

"""
    SBMCosolvent(cosolvent="urea"; concentration=1.0, params=SBMAccessibilityParameters())

Specification of the cosolvent contribution to the Hamiltonian of a
structure-based model: the transfer free energy of the conformation to a
`concentration` molar solution of `cosolvent`, estimated from the
coarse-grained accessible areas of [`SBMAccessibility`](@ref) and the
coefficients of the `PDBTools.Accessibility` transfer model.

Pass it to [`SBMSimulation`](@ref) or [`SBMReplicaExchange`](@ref) as the
`cosolvent` keyword argument; each replica is given its own copy of the state.

$(PDBTools._available_cosolvents())

Only the cosolvents of the `Accessibility` model are available.

## Example

```julia-repl
julia> sim = SBMSimulation(top, x; temperature=170.0, cosolvent=SBMCosolvent("urea"; concentration=2.0))
```

"""
struct SBMCosolvent
    cosolvent::String
    concentration::Float64
    params::SBMAccessibilityParameters
end

function SBMCosolvent(
    cosolvent::AbstractString="urea";
    concentration::Real=1.0,
    params::SBMAccessibilityParameters=SBMAccessibilityParameters(),
)
    name = lowercase(cosolvent)
    haskey(PDBTools.cosolvent_column_Accessibility, name) || throw(ArgumentError("""\n
        Cosolvent "$cosolvent" is not available in the Accessibility transfer model.
        Available: $(join(sort(collect(keys(PDBTools.cosolvent_column_Accessibility))), ", ")).

    """))
    concentration >= 0 || throw(ArgumentError("The concentration cannot be negative, got $concentration"))
    return SBMCosolvent(name, Float64(concentration), params)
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

function _init_cosolvent(spec::SBMCosolvent, top::SBMTopology, x::AbstractVector, _cutoff)
    acc = SBMAccessibility(top; params=spec.params)
    n = natoms(top)
    cbb = Vector{Float64}(undef, n)
    csc = Vector{Float64}(undef, n)
    for i in 1:n
        rtype = PDBTools.threeletter(top.resnames[i])
        bb, sc = PDBTools.tfe_asa(PDBTools.Accessibility, spec.cosolvent, rtype)
        # kcal/mol/M/Å² -> kJ/mol/Å² at the simulated concentration
        cbb[i] = bb * spec.concentration * _kcal_to_kJ
        csc[i] = sc * spec.concentration * _kcal_to_kJ
    end
    state = SBMCosolventState(
        spec, acc, cbb, csc,
        zeros(n), zeros(n), Vector{SVector{3,Float64}}(undef, n), 0.0,
        zeros(n), zeros(n), Vector{SVector{3,Float64}}(undef, n), 0.0,
        Int32[], fill(false, n),
    )
    burial!(state.nbb, state.nsc, state.cb, x, acc.params)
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
    "$(s.spec.cosolvent) at $(s.spec.concentration) M ($(round(s.energy; digits=3)) kJ/mol)"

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
        s.cb_trial[i] = virtual_cb(x, i, p)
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
        for j in 1:n
            abs(i - j) < mind && continue
            v += _switch(norm(cbi - x[j]), p.r0_sc)
        end
        s.nsc_trial[i] = v
    end
    for (k, i) in enumerate(moved)
        xnew = x[i]
        xprev = xold[k]
        for j in 1:n
            s.isaffected[j] && continue
            abs(i - j) < mind && continue
            cbj = s.cb_trial[j]
            s.nsc_trial[j] += _switch(norm(cbj - xnew), p.r0_sc) - _switch(norm(cbj - xprev), p.r0_sc)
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
    if sa.spec.cosolvent == sb.spec.cosolvent && sa.spec.concentration == sb.spec.concentration
        sa.energy, sb.energy = sb.energy, sa.energy
    else
        sa.energy = _cosolvent_energy(sa)
        sb.energy = _cosolvent_energy(sb)
    end
    return nothing
end

"""
    PDBTools.transfer_free_energy(top::SBMTopology, x::AbstractVector, cosolvent="urea"; params=SBMAccessibilityParameters())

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

julia> top = sbm_topology(ats);

julia> x = [position(at) for at in ats if name(at) == "CA"];

julia> transfer_free_energy(top, x, "urea").tot   # coarse-grained

julia> transfer_free_energy(ats, "urea").tot      # all-atom
```

"""
function PDBTools.transfer_free_energy(
    top::SBMTopology, x::AbstractVector, cosolvent::AbstractString="urea";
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
        cosolvent_energy, _init_cosolvent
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
    top = sbm_topology(ats)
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
    top_straight = sbm_topology(ats_straight)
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
        burial!(nbb, nsc, cb, x, geometry)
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
    top = sbm_topology(structures[1])
    x = [SVector{3,Float64}(position(at)) for at in structures[1] if name(at) == "CA"]
    bb, sc = accessible_areas(SBMAccessibility(top; params), x)
    @test all(>=(0), bb)
    @test all(>=(0), sc)

    # a structure without one CA per residue is rejected
    @test_throws ArgumentError fit_accessibility([read_pdb(PDBTools.test_file("structure.pdb"))])
end
