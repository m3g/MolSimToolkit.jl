#
# Analytic forces of a structure-based model, in kJ/mol/Å.
#
# Every term of `energy_components` has a counterpart here, and the two are
# pinned to each other by a finite-difference test. The forces are what makes
# molecular dynamics possible; the Monte-Carlo sampler does not need them.
#
# The cosolvent (osmolyte) term is differentiable as well: the burial
# coordinate is a smooth switching function of the bead distances, and the
# virtual Cβ site is a smooth function of three consecutive beads, so the
# transfer free energy has a well-defined gradient. The only non-smooth point
# is the `max(n, 0)` of `_accessibility`, which is never reached for a
# non-negative burial coordinate.
#

# Derivative of each term with respect to the distance/angle
_bond_dedr(b::SBMBond, r) = b.k * (r - b.r0)
_angle_dedθ(a::SBMAngle, θ) = a.kθ * (θ - a.θ0)
_dihedral_dedϕ(d::SBMDihedral, ϕ) = d.kϕ * d.n * sin(d.n * (ϕ - d.ϕ0))

# dE/dr of the contact potential of `_contact_energy`, for attractive exponent m
function _contact_dedr(c::SBMContact, r, m::Integer=10)
    s2 = (c.σ / r)^2
    sm = s2^(m ÷ 2)
    s12 = s2^6
    return (12 * m * c.ε / ((12 - m) * r)) * (sm - s12)
end

_repulsion_dedr(εnc, σnc, r) = -12 * εnc * (σnc / r)^12 / r

# Cross-product matrix: _cpm(p) * q == cross(p, q)
_cpm(p::SVector{3}) = @SMatrix [
    0.0 -p[3] p[2]
    p[3] 0.0 -p[1]
    -p[2] p[1] 0.0
]

# Jacobian of v/|v| with respect to v
function _normalize_jacobian(v::SVector{3,Float64})
    nv = norm(v)
    u = v / nv
    return (SMatrix{3,3,Float64}(I) - u * u') / nv
end

"""
    forces!(f::Vector{<:SVector{3}}, top::StructureBasedModel, x::AbstractVector;
            cutoff=Inf, index=SBMIndex(top))

Fills `f` with the forces, in kJ/mol/Å, acting on each bead of the
configuration `x` of the structure-based model `top`, and returns the total
energy in kJ/mol.

The forces are the negative gradient of [`energy`](@ref), and are tested
against its finite differences.

"""
function forces!(
    f::Vector{SVector{3,Float64}}, top::StructureBasedModel, x::AbstractVector;
    cutoff::Real=Inf, index::SBMIndex=SBMIndex(top),
)
    n = natoms(top)
    (length(x) == n && length(f) == n) || throw(ArgumentError("""\n
        Got $(length(x)) positions and $(length(f)) force slots for a topology
        with $n beads.

    """))
    fill!(f, zero(SVector{3,Float64}))
    e = 0.0

    # bonds
    for b in top.bonds
        dx = x[b.j] - x[b.i]
        r = norm(dx)
        e += _bond_energy(b, r)
        g = _bond_dedr(b, r) * (dx / r)
        f[b.i] += g
        f[b.j] -= g
    end

    # angles
    for a in top.angles
        v1 = x[a.i] - x[a.j]
        v2 = x[a.k] - x[a.j]
        n1 = norm(v1)
        n2 = norm(v2)
        c = clamp(dot(v1, v2) / (n1 * n2), -1.0, 1.0)
        θ = acos(c)
        e += _angle_energy(a, θ)
        s = sqrt(max(1 - c^2, 1e-12))
        dedθ = _angle_dedθ(a, θ)
        # dθ/dv = -(1/sinθ) * dcosθ/dv
        dcos_dv1 = v2 / (n1 * n2) - c * v1 / n1^2
        dcos_dv2 = v1 / (n1 * n2) - c * v2 / n2^2
        fi = (dedθ / s) * dcos_dv1
        fk = (dedθ / s) * dcos_dv2
        f[a.i] += fi
        f[a.k] += fk
        f[a.j] -= fi + fk
    end

    # dihedrals
    for d in top.dihedrals
        b1 = x[d.j] - x[d.i]
        b2 = x[d.k] - x[d.j]
        b3 = x[d.l] - x[d.k]
        m1 = cross(b1, b2)
        m2 = cross(b2, b3)
        nb2 = norm(b2)
        n1sq = dot(m1, m1)
        n2sq = dot(m2, m2)
        (n1sq < 1e-14 || n2sq < 1e-14) && continue
        ϕ = atan(dot(cross(b2 / nb2, m1), m2), dot(m1, m2))
        e += _dihedral_energy(d, ϕ)
        dedϕ = _dihedral_dedϕ(d, ϕ)
        # gradients of ϕ with respect to the four positions
        # ∂ϕ/∂x of the four beads. The coefficients of g2 follow the GROMACS
        # decomposition; the opposite signs (which appear in some references
        # written with the reverse convention for b1) are wrong here and are
        # caught by the finite-difference test.
        g1 = -(nb2 / n1sq) * m1
        g4 = (nb2 / n2sq) * m2
        g2 = -(1 + dot(b1, b2) / nb2^2) * g1 + (dot(b3, b2) / nb2^2) * g4
        g3 = -(g1 + g2 + g4)
        f[d.i] -= dedϕ * g1
        f[d.j] -= dedϕ * g2
        f[d.k] -= dedϕ * g3
        f[d.l] -= dedϕ * g4
    end

    # native contacts
    for c in top.contacts
        dx = x[c.j] - x[c.i]
        r2 = dot(dx, dx)
        e += _contact_energy(c, r2, top.contact_exponent)
        r = sqrt(r2)
        g = _contact_dedr(c, r, top.contact_exponent) * (dx / r)
        f[c.i] += g
        f[c.j] -= g
    end

    # non-native repulsion
    e += _repulsion_forces!(f, top, x, index, cutoff)
    return e
end

function _repulsion_forces!(
    f::Vector{SVector{3,Float64}}, top::StructureBasedModel, x::AbstractVector,
    index::SBMIndex, cutoff::Real,
)
    n = natoms(top)
    e = 0.0
    if isinf(cutoff)
        for i in 1:n-1
            exc = index.excluded[i]
            xi = x[i]
            for j in i+1:n
                insorted(Int32(j), exc) && continue
                dx = x[j] - xi
                r2 = dot(dx, dx)
                e += _repulsion_energy(top.εnc, top.σnc, r2)
                r = sqrt(r2)
                g = _repulsion_dedr(top.εnc, top.σnc, r) * (dx / r)
                f[i] += g
                f[j] -= g
            end
        end
    else
        # the forces accumulate into `f` through the closure: only the energy
        # is carried as the reduction output, which keeps the output type one
        # that CellListMap can copy
        sys = CellListMap.ParticleSystem(;
            xpositions=x, cutoff=cutoff, output=0.0, output_name=:energy, parallel=false,
        )
        e = CellListMap.pairwise!(
            function (pair, e)
                i, j = minmax(pair.i, pair.j)
                insorted(Int32(j), index.excluded[i]) && return e
                r = sqrt(pair.d2)
                dx = x[j] - x[i]
                g = _repulsion_dedr(top.εnc, top.σnc, r) * (dx / r)
                f[i] += g
                f[j] -= g
                return e + _repulsion_energy(top.εnc, top.σnc, pair.d2)
            end,
            sys,
        )
    end
    return e
end

#
# Jacobians of the virtual Cβ site of bead `i` with respect to the positions of
# the beads i-1, i and i+1. Returns `(Jprev, Jself, Jnext)`; for a terminal or
# degenerate bead the site is the bead itself and only `Jself` is the identity.
#
_cb_jacobians(x::AbstractVector, i::Integer, params::SBMAccessibilityParameters) =
    _cb_jacobians(x, i, params.cb_offset, params.cb_bisector, params.cb_normal)

function _cb_jacobians(x::AbstractVector, i::Integer, Lcb::Real, wd::Real, wa::Real)
    Id = SMatrix{3,3,Float64}(I)
    Z = zero(SMatrix{3,3,Float64})
    n = length(x)
    (i == 1 || i == n || Lcb <= 0) && return (Z, Id, Z)
    b = SVector{3,Float64}(x[i] - x[i-1])
    c = SVector{3,Float64}(x[i+1] - x[i])
    a = cross(b, c)
    d = b - c
    na = norm(a)
    nd = norm(d)
    (na < 1e-8 || nd < 1e-8) && return (Z, Id, Z)
    u = wd * (d / nd) + wa * (a / na)
    nu = norm(u)
    nu < 1e-8 && return (Z, Id, Z)
    # d = 2x_i - x_{i-1} - x_{i+1}
    dd_prev = -Id
    dd_self = 2 * Id
    dd_next = -Id
    # a = b × c, with b = x_i - x_{i-1} and c = x_{i+1} - x_i
    cpb = _cpm(b)
    cpc = _cpm(c)
    da_prev = cpc
    da_self = -cpc - cpb
    da_next = cpb
    Nd = _normalize_jacobian(d)
    Na = _normalize_jacobian(a)
    du_prev = wd * (Nd * dd_prev) + wa * (Na * da_prev)
    du_self = wd * (Nd * dd_self) + wa * (Na * da_self)
    du_next = wd * (Nd * dd_next) + wa * (Na * da_next)
    Nu = _normalize_jacobian(u)
    return (Lcb * (Nu * du_prev), Id + Lcb * (Nu * du_self), Lcb * (Nu * du_next))
end

# Derivative of the switching function with respect to the distance
function _switch_dr(r, r0)
    t = (r / r0)^6
    s = 1 / (1 + t)
    return -(6 / r) * t * s^2
end

# Derivative of the accessibility factor with respect to the burial coordinate
function _accessibility_dn(n, A, n0, p)
    n <= 0 && return 0.0
    q = (n / n0)^p
    return -A * exp(-q) * p * q / n
end

"""
    cosolvent_forces!(f::Vector{<:SVector{3}}, s::SBMCosolventState, x::AbstractVector)

Adds to `f` the forces of the cosolvent (transfer free energy) term, in
kJ/mol/Å, and returns its energy in kJ/mol. The burial coordinates stored in
`s` are recomputed for `x`.

"""
function cosolvent_forces!(
    f::Vector{SVector{3,Float64}}, s::SBMCosolventState, x::AbstractVector,
)
    p = s.acc.params
    n = length(x)
    mind = p.min_sequence_distance
    mins = p.min_sequence_distance_sc
    burial!(s.nbb, s.nsc, s.cb, x, s.acc)
    e = _cosolvent_energy(s)
    # dE/dn of each bead
    gbb = s.nbb_trial  # reuse scratch
    gsc = s.nsc_trial
    for i in 1:n
        gbb[i] = s.cbb[i] *
                 _accessibility_dn(s.nbb[i], s.acc.Abb[i], s.acc.n0bb[i], s.acc.pbb[i])
        gsc[i] = s.acc.isgly[i] ? 0.0 :
                 s.csc[i] *
                 _accessibility_dn(s.nsc[i], s.acc.Asc[i], s.acc.n0sc[i], s.acc.psc[i])
    end
    # backbone: symmetric pair term, both ends feel (gbb[i] + gbb[j])
    for i in 1:n
        xi = SVector{3,Float64}(x[i])
        for j in i+mind:n
            dx = xi - SVector{3,Float64}(x[j])
            r = norm(dx)
            g = (gbb[i] + gbb[j]) * _switch_dr(r, p.r0_bb) * (dx / r)
            f[i] -= g
            f[j] += g
        end
    end
    # side chains: the coordinate of i is centered on its own virtual Cβ, so the
    # gradient has a part acting on x[j] directly and a part acting on the three
    # beads that define the site of i
    for i in 1:n
        gsc[i] == 0.0 && continue
        cbi = s.cb[i]
        dEdcb = zero(SVector{3,Float64})
        for j in 1:n
            abs(i - j) < mins && continue
            dx = cbi - SVector{3,Float64}(x[j])
            r = norm(dx)
            g = gsc[i] * _switch_dr(r, s.acc.r0sc[i]) * (dx / r)
            dEdcb += g
            f[j] += g
        end
        Jprev, Jself, Jnext = _cb_jacobians(x, i, s.acc.cbL[i], s.acc.cbwd[i], s.acc.cbwa[i])
        f[i] -= Jself' * dEdcb
        if 1 < i < n
            f[i-1] -= Jprev' * dEdcb
            f[i+1] -= Jnext' * dEdcb
        end
    end
    return e
end

"""
    forces(top::StructureBasedModel, x::AbstractVector; cutoff=Inf, index=SBMIndex(top))

Forces, in kJ/mol/Å, acting on each bead of the configuration `x` of the
structure-based model `top`. See [`forces!`](@ref) for the in-place version,
which also returns the energy.

## Example

```julia-repl
julia> atoms = read_pdb("native.pdb", "protein");

julia> top = StructureBasedModel(atoms);

julia> x = [SVector{3,Float64}(position(at)) for at in atoms if PDBTools.name(at) == "CA"];

julia> f = forces(top, x);
```

"""
function forces(top::StructureBasedModel, x::AbstractVector; kargs...)
    f = [zero(SVector{3,Float64}) for _ in 1:natoms(top)]
    forces!(f, top, x; kargs...)
    return f
end

@testitem "SBM forces" begin
    using MolSimToolkit
    using MolSimToolkit.StructureBasedModels: SBMIndex, StructureBasedModel, forces, forces!,
        cosolvent_forces!, _init_cosolvent, natoms, energy
    using PDBTools
    using LazyArtifacts
    using StaticArrays: SVector
    using LinearAlgebra: norm
    using Random: Xoshiro

    ats = read_pdb(PDBTools.test_file("1MJC_native.pdb"), "protein")
    top = StructureBasedModel(ats)
    xnat = [SVector{3,Float64}(position(at)) for at in ats if name(at) == "CA"]
    n = length(xnat)
    index = SBMIndex(top)

    # A perturbed configuration: at the native structure every bonded term sits
    # at its minimum and the forces would vanish for trivial reasons.
    rng = Xoshiro(1234)
    x = [xi + 0.25 * SVector(randn(rng), randn(rng), randn(rng)) for xi in xnat]

    f = forces(top, x; index)
    @test length(f) == n
    # the forces of an isolated system sum to zero
    @test maximum(abs, sum(f)) < 1e-9 * maximum(norm, f)

    # central finite differences of the energy
    function numerical(top, x, i, c, index; h=1e-6)
        d = SVector(ntuple(k -> k == c ? h : 0.0, 3))
        xp = copy(x); xp[i] += d
        xm = copy(x); xm[i] -= d
        return -(energy(top, xp; index) - energy(top, xm; index)) / (2h)
    end
    for i in (1, 2, 3, 17, 34, n - 2, n - 1, n), c in 1:3
        @test numerical(top, x, i, c, index) ≈ f[i][c] rtol = 1e-5
    end

    # every term separately, so that an error in one cannot be hidden by the others
    reduced(which) = StructureBasedModel(
        top.names, top.resnames, top.resnums, top.chains, top.masses,
        which == :bonds ? top.bonds : similar(top.bonds, 0),
        which == :angles ? top.angles : similar(top.angles, 0),
        which == :dihedrals ? top.dihedrals : similar(top.dihedrals, 0),
        which == :contacts ? top.contacts : similar(top.contacts, 0),
        top.exclusions, which == :repulsion ? top.εnc : 0.0, top.σnc,
    )
    for which in (:bonds, :angles, :dihedrals, :contacts, :repulsion)
        t = reduced(which)
        idx = SBMIndex(t)
        ft = forces(t, x; index=idx)
        for i in (2, 18, 40, n - 1), c in 1:3
            @test numerical(t, x, i, c, idx) ≈ ft[i][c] rtol = 1e-5 atol = 1e-8
        end
    end

    # the cell-list and the all-pairs evaluations give the same forces
    fcut = forces(top, x; cutoff=30.0, index)
    for i in eachindex(f)
        @test fcut[i] ≈ f[i] rtol = 1e-6
    end

    # cosolvent term: the gradient has to follow the virtual Cβ sites through
    # the chain geometry, which is where it is easiest to get wrong
    for cname in ("urea", "tmao")
        spec = SBMCosolvent(cname; concentration=2.0)
        state = _init_cosolvent(spec, top, x, Inf)
        fc = [zero(SVector{3,Float64}) for _ in 1:n]
        e = cosolvent_forces!(fc, state, x)
        @test e ≈ _init_cosolvent(spec, top, x, Inf).energy
        @test maximum(abs, sum(fc)) < 1e-6
        for i in (1, 2, 5, 25, n - 1, n), c in 1:3
            h = 1e-5
            d = SVector(ntuple(k -> k == c ? h : 0.0, 3))
            xp = copy(x); xp[i] += d
            xm = copy(x); xm[i] -= d
            num = -(_init_cosolvent(spec, top, xp, Inf).energy -
                    _init_cosolvent(spec, top, xm, Inf).energy) / (2h)
            @test num ≈ fc[i][c] rtol = 1e-4 atol = 1e-6
        end
    end

    # The Cβ Jacobians can be asked for with the parameter set rather than with
    # the three geometric constants unpacked; both must give the same matrices,
    # and a terminal bead has no Cβ to displace.
    using MolSimToolkit.StructureBasedModels: _cb_jacobians, SBMAccessibilityParameters
    using LinearAlgebra: I
    par = SBMAccessibilityParameters()
    @test _cb_jacobians(xnat, 2, par) ===
          _cb_jacobians(xnat, 2, par.cb_offset, par.cb_bisector, par.cb_normal)
    Jprev, Jself, Jnext = _cb_jacobians(xnat, 1, par)
    @test Jprev == zero(Jprev)
    @test Jnext == zero(Jnext)
    @test Jself == I
end
