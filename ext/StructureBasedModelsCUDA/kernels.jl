#
# Device-side potentials and kernels.
#
# The functional forms below are transcriptions of `energy.jl` and
# `accessibility.jl`. They are deliberately written to be read side by side with
# those files: any divergence is a bug, and `test/gpu/validate.jl` checks each
# of them against the CPU implementation term by term.
#
# Parallel decomposition: one thread block per replica. The sequential
# dependency of a Metropolis chain is *within* a chain, so independent chains
# batch perfectly; a block cooperates on the energy of one trial move at a time.
#

# ------------------------------------------------------------------ RNG
# xoshiro256++, one stream per replica, advanced only by thread 1.
@inline _rotl(x::UInt64, k::Integer) = (x << k) | (x >> (64 - k))

@inline function _xo(s0::UInt64, s1::UInt64, s2::UInt64, s3::UInt64)
    r = _rotl(s0 + s3, 23) + s0
    t = s1 << 17
    s2 ⊻= s0
    s3 ⊻= s1
    s1 ⊻= s2
    s0 ⊻= s3
    s2 ⊻= t
    s3 = _rotl(s3, 45)
    return s0, s1, s2, s3, r
end

# Uniform in [0,1), with the full mantissa of the working type
@inline _u01(r::UInt64, ::Type{Float64}) = Float64(r >> 11) * (1 / 9007199254740992.0)
@inline _u01(r::UInt64, ::Type{Float32}) = Float32(r >> 40) * (1.0f0 / 16777216.0f0)

# ------------------------------------------------------------------ potentials
@inline _bond_e(k, r0, r) = (k / 2) * (r - r0)^2
@inline _angle_e(kt, t0, t) = (kt / 2) * (t - t0)^2
@inline _dih_e(kp, p0, n, p) = kp * (1 - cos(n * (p - p0)))

# E = ε(ca*(σ/r)^12 - cb*(σ/r)^m); ca, cb precomputed on the host
@inline function _contact_e(eps, sig2, d2, m::Int32, ca::T, cb::T) where {T}
    s2 = sig2 / d2
    s3 = s2 * s2 * s2
    s12 = s3 * s3
    sm = m == Int32(10) ? s2 * s2 * s2 * s2 * s2 : (m == Int32(6) ? s3 : s2^(m ÷ Int32(2)))
    return eps * (ca * s12 - cb * sm)
end

@inline function _rep_e(epsnc, signc2, d2)
    s2 = signc2 / d2
    s6 = s2 * s2 * s2
    return epsnc * s6 * s6
end

# Switch and accessibility, from accessibility.jl. `_switch` is written on the
# squared distance: 1/(1+(r/r0)^6) == 1/(1+(r2/r0^2)^3), with no sqrt.
@inline function _switch2(d2, r02)
    u = d2 / r02
    return one(d2) / (one(d2) + u * u * u)
end
@inline _access(n, A, n0, p) = A * exp(-(max(n, zero(n)) / n0)^p)

# Angle and dihedral, in the same sign convention as energy.jl
@inline function _angle3(x1, y1, z1, x2, y2, z2, x3, y3, z3, ::Type{T}) where {T}
    ux = x1 - x2; uy = y1 - y2; uz = z1 - z2
    vx = x3 - x2; vy = y3 - y2; vz = z3 - z2
    nu = sqrt(ux * ux + uy * uy + uz * uz)
    nv = sqrt(vx * vx + vy * vy + vz * vz)
    c = (ux * vx + uy * vy + uz * vz) / (nu * nv)
    return acos(min(max(c, -one(T)), one(T)))
end

@inline function _dihedral4(x1, y1, z1, x2, y2, z2, x3, y3, z3, x4, y4, z4, ::Type{T}) where {T}
    b1x = x2 - x1; b1y = y2 - y1; b1z = z2 - z1
    b2x = x3 - x2; b2y = y3 - y2; b2z = z3 - z2
    b3x = x4 - x3; b3y = y4 - y3; b3z = z4 - z3
    n1x = b1y * b2z - b1z * b2y; n1y = b1z * b2x - b1x * b2z; n1z = b1x * b2y - b1y * b2x
    n2x = b2y * b3z - b2z * b3y; n2y = b2z * b3x - b2x * b3z; n2z = b2x * b3y - b2y * b3x
    nb2 = sqrt(b2x * b2x + b2y * b2y + b2z * b2z)
    # m = cross(b2/|b2|, n1)  -- the order of the arguments fixes the sign
    ex = b2x / nb2; ey = b2y / nb2; ez = b2z / nb2
    mx = ey * n1z - ez * n1y; my = ez * n1x - ex * n1z; mz = ex * n1y - ey * n1x
    return atan(mx * n2x + my * n2y + mz * n2z, n1x * n2x + n1y * n2y + n1z * n2z)
end

# Virtual Cβ of bead i, from accessibility.jl
@inline function _vcb(sx, i::Int32, nb::Int32, lcb::T, wd::T, wa::T) where {T}
    @inbounds begin
        if i == Int32(1) || i == nb || lcb <= zero(T)
            return sx[3i-2], sx[3i-1], sx[3i]
        end
        bx = sx[3i-2] - sx[3i-5]; by = sx[3i-1] - sx[3i-4]; bz = sx[3i] - sx[3i-3]
        cx = sx[3i+1] - sx[3i-2]; cy = sx[3i+2] - sx[3i-1]; cz = sx[3i+3] - sx[3i]
        ax = by * cz - bz * cy; ay = bz * cx - bx * cz; az = bx * cy - by * cx
        dx = bx - cx; dy = by - cy; dz = bz - cz
        na = sqrt(ax * ax + ay * ay + az * az)
        nd = sqrt(dx * dx + dy * dy + dz * dz)
        if na < T(1e-8) || nd < T(1e-8)
            return sx[3i-2], sx[3i-1], sx[3i]
        end
        ux = wd * (dx / nd) + wa * (ax / na)
        uy = wd * (dy / nd) + wa * (ay / na)
        uz = wd * (dz / nd) + wa * (az / na)
        nu = sqrt(ux * ux + uy * uy + uz * uz)
        if nu < T(1e-8)
            return sx[3i-2], sx[3i-1], sx[3i]
        end
        return sx[3i-2] + lcb * (ux / nu), sx[3i-1] + lcb * (uy / nu),
               sx[3i] + lcb * (uz / nu)
    end
end

# ------------------------------------------------------------------ reduction
@inline function _breduce(sred, v::T, tid, nt) where {T}
    @inbounds sred[tid] = v
    sync_threads()
    s = nt >> 1
    while s > 0
        @inbounds if tid <= s
            sred[tid] += sred[tid+s]
        end
        sync_threads()
        s >>= 1
    end
    @inbounds r = sred[1]
    sync_threads()
    return r
end

# ------------------------------------------------------------------ boundary energy
#
# Energy of the terms that cross the boundary of the moved set, exactly as
# `boundary_energy` in montecarlo.jl: only the terms of the beads that moved are
# visited, through the padded per-bead index lists, and each term is counted
# once. The (moved x all) repulsion loop carries most of the work and is the
# part that is split over the threads of the block.
#
@inline function _boundary(sx, sin, smoved, nm::Int32, Ai, Af, mask,
                           L::SBMLayout, P::SBMPhys{T}, sred, tid, nt) where {T}
    e = zero(T)
    nb = L.nb
    @inbounds begin
        # --- bonds: exactly one bead inside the moved set, so visited once
        tot = Int(nm) * Int(L.maxb)
        t = tid
        while t <= tot
            q = Int32((t - 1) ÷ Int(L.maxb) + 1)
            s = Int32(t - (Int(q) - 1) * Int(L.maxb))
            ib = list_at(Ai, L.oblist, L.maxb, smoved[q], s)
            if ib != Int32(0)
                bi = ti(Ai, L.obi, ib); bj = ti(Ai, L.obj, ib)
                if sin[bi] != sin[bj]
                    dx = sx[3bj-2] - sx[3bi-2]; dy = sx[3bj-1] - sx[3bi-1]; dz = sx[3bj] - sx[3bi]
                    e += _bond_e(tf(Af, L.obk, ib), tf(Af, L.obr0, ib), sqrt(dx * dx + dy * dy + dz * dz))
                end
            end
            t += nt
        end
        # --- angles
        tot = Int(nm) * Int(L.maxa)
        t = tid
        while t <= tot
            q = Int32((t - 1) ÷ Int(L.maxa) + 1)
            s = Int32(t - (Int(q) - 1) * Int(L.maxa))
            i0 = smoved[q]
            ia = list_at(Ai, L.oalist, L.maxa, i0, s)
            if ia != Int32(0)
                p1 = ti(Ai, L.oai, ia); p2 = ti(Ai, L.oaj, ia); p3 = ti(Ai, L.oak, ia)
                allin = sin[p1] == sin[p2] == sin[p3]
                # visit the term only from its lowest-numbered moved bead
                first = !((sin[p1] & (p1 < i0)) | (sin[p2] & (p2 < i0)) | (sin[p3] & (p3 < i0)))
                if !allin && first
                    th = _angle3(sx[3p1-2], sx[3p1-1], sx[3p1], sx[3p2-2], sx[3p2-1], sx[3p2],
                                 sx[3p3-2], sx[3p3-1], sx[3p3], T)
                    e += _angle_e(tf(Af, L.oakk, ia), tf(Af, L.oat0, ia), th)
                end
            end
            t += nt
        end
        # --- dihedrals
        tot = Int(nm) * Int(L.maxd)
        t = tid
        while t <= tot
            q = Int32((t - 1) ÷ Int(L.maxd) + 1)
            s = Int32(t - (Int(q) - 1) * Int(L.maxd))
            i0 = smoved[q]
            id = list_at(Ai, L.odlist, L.maxd, i0, s)
            if id != Int32(0)
                p1 = ti(Ai, L.odi, id); p2 = ti(Ai, L.odj, id)
                p3 = ti(Ai, L.odk, id); p4 = ti(Ai, L.odl, id)
                allin = sin[p1] == sin[p2] == sin[p3] == sin[p4]
                first = !((sin[p1] & (p1 < i0)) | (sin[p2] & (p2 < i0)) |
                          (sin[p3] & (p3 < i0)) | (sin[p4] & (p4 < i0)))
                if !allin && first
                    ph = _dihedral4(sx[3p1-2], sx[3p1-1], sx[3p1], sx[3p2-2], sx[3p2-1], sx[3p2],
                                    sx[3p3-2], sx[3p3-1], sx[3p3], sx[3p4-2], sx[3p4-1], sx[3p4], T)
                    e += _dih_e(tf(Af, L.odkk, id), tf(Af, L.odphi, id), T(ti(Ai, L.odn, id)), ph)
                end
            end
            t += nt
        end
        # --- native contacts: like the bonds, exactly one bead inside
        tot = Int(nm) * Int(L.maxc)
        t = tid
        while t <= tot
            q = Int32((t - 1) ÷ Int(L.maxc) + 1)
            s = Int32(t - (Int(q) - 1) * Int(L.maxc))
            ic = list_at(Ai, L.oclist, L.maxc, smoved[q], s)
            if ic != Int32(0)
                p1 = ti(Ai, L.oci, ic); p2 = ti(Ai, L.ocj, ic)
                if sin[p1] != sin[p2]
                    dx = sx[3p2-2] - sx[3p1-2]; dy = sx[3p2-1] - sx[3p1-1]; dz = sx[3p2] - sx[3p1]
                    e += _contact_e(tf(Af, L.oceps, ic), tf(Af, L.ocsig2, ic),
                                    dx * dx + dy * dy + dz * dz, P.cm, P.ca, P.cb)
                end
            end
            t += nt
        end
        # --- non-native repulsion between the moved and the fixed beads
        tot = Int(nm) * Int(nb)
        t = tid
        while t <= tot
            q = Int32((t - 1) ÷ Int(nb) + 1)
            j = Int32(t - (Int(q) - 1) * Int(nb))
            i0 = smoved[q]
            if !sin[j] && !is_excluded(mask, L.nw, i0, j)
                dx = sx[3i0-2] - sx[3j-2]; dy = sx[3i0-1] - sx[3j-1]; dz = sx[3i0] - sx[3j]
                d2 = dx * dx + dy * dy + dz * dz
                if d2 <= P.cutoff2
                    e += _rep_e(P.epsnc, P.signc2, d2)
                end
            end
            t += nt
        end
    end
    return _breduce(sred, e, tid, nt)
end

# ------------------------------------------------------------------ burial delta
#
# Change of the cosolvent energy produced by the trial move, mirroring
# `cosolvent_delta!`: the beads that moved have their burial coordinate
# recomputed from scratch, and every other bead is corrected by the difference
# between the new and the old contribution of the moved beads. Cost O(|moved|*N).
#
# The energy change is accumulated as a sum of *per-bead differences* rather than
# as the difference of two totals. The two are algebraically identical, but the
# totals are of order 10^3 kJ/mol while their difference is of order 1, so in
# single precision the difference of totals loses the Metropolis test to
# cancellation while this form does not.
#
@inline function _burial_delta(sx, sxold, scb, scbt, snbb, snsc, stbb, stsc,
                               sin, saff, smoved, nm::Int32, Ai, Af, cbb, csc, cbase,
                               L::SBMLayout, P::SBMPhys{T}, sred, tid, nt) where {T}
    nb = L.nb
    mind = P.mind
    mins = P.mins
    @inbounds begin
        # the virtual Cβ of a bead depends on its sequence neighbours, so the
        # affected set is the moved set grown by one in each direction
        q = tid
        while q <= Int(nm)
            b = smoved[q]
            saff[b] = true
            if b > Int32(1); saff[b-Int32(1)] = true; end
            if b < nb; saff[b+Int32(1)] = true; end
            q += nt
        end
        sync_threads()
        i = Int32(tid)
        while i <= nb
            if saff[i]
                cx, cy, cz = _vcb(sx, i, nb, tf(Af, L.ocbL, i), tf(Af, L.ocbwd, i), tf(Af, L.ocbwa, i))
                scbt[3i-2] = cx; scbt[3i-1] = cy; scbt[3i] = cz
            else
                scbt[3i-2] = scb[3i-2]; scbt[3i-1] = scb[3i-1]; scbt[3i] = scb[3i]
            end
            i += Int32(nt)
        end
        sync_threads()
        # backbone burial
        i = Int32(tid)
        while i <= nb
            if sin[i]
                v = zero(T)
                j = Int32(1)
                while j <= nb
                    if abs(i - j) >= mind
                        dx = sx[3i-2] - sx[3j-2]; dy = sx[3i-1] - sx[3j-1]; dz = sx[3i] - sx[3j]
                        v += _switch2(dx * dx + dy * dy + dz * dz, P.r0bb2)
                    end
                    j += Int32(1)
                end
                stbb[i] = v
            else
                v = snbb[i]
                q2 = 1
                while q2 <= Int(nm)
                    b = smoved[q2]
                    if abs(i - b) >= mind
                        dx = sx[3i-2] - sx[3b-2]; dy = sx[3i-1] - sx[3b-1]; dz = sx[3i] - sx[3b]
                        ox = sx[3i-2] - sxold[3q2-2]; oy = sx[3i-1] - sxold[3q2-1]; oz = sx[3i] - sxold[3q2]
                        v += _switch2(dx * dx + dy * dy + dz * dz, P.r0bb2) -
                             _switch2(ox * ox + oy * oy + oz * oz, P.r0bb2)
                    end
                    q2 += 1
                end
                stbb[i] = v
            end
            i += Int32(nt)
        end
        # side-chain burial, from the virtual Cβ
        i = Int32(tid)
        while i <= nb
            r0s2 = tf(Af, L.or0sc2, i)
            if saff[i]
                v = zero(T)
                j = Int32(1)
                while j <= nb
                    if abs(i - j) >= mins
                        dx = scbt[3i-2] - sx[3j-2]; dy = scbt[3i-1] - sx[3j-1]; dz = scbt[3i] - sx[3j]
                        v += _switch2(dx * dx + dy * dy + dz * dz, r0s2)
                    end
                    j += Int32(1)
                end
                stsc[i] = v
            else
                v = snsc[i]
                q2 = 1
                while q2 <= Int(nm)
                    b = smoved[q2]
                    if abs(i - b) >= mins
                        dx = scbt[3i-2] - sx[3b-2]; dy = scbt[3i-1] - sx[3b-1]; dz = scbt[3i] - sx[3b]
                        ox = scbt[3i-2] - sxold[3q2-2]; oy = scbt[3i-1] - sxold[3q2-1]; oz = scbt[3i] - sxold[3q2]
                        v += _switch2(dx * dx + dy * dy + dz * dz, r0s2) -
                             _switch2(ox * ox + oy * oy + oz * oz, r0s2)
                    end
                    q2 += 1
                end
                stsc[i] = v
            end
            i += Int32(nt)
        end
        sync_threads()
        # per-bead energy differences
        de = zero(T)
        i = Int32(tid)
        while i <= nb
            ab = tf(Af, L.oAbb, i); nb0 = tf(Af, L.on0bb, i); pb = tf(Af, L.opbb, i)
            de += cbb[cbase+i] *
                  (_access(stbb[i], ab, nb0, pb) - _access(snbb[i], ab, nb0, pb))
            if ti(Ai, L.oisgly, i) == Int32(0)
                as = tf(Af, L.oAsc, i); ns0 = tf(Af, L.on0sc, i); ps = tf(Af, L.opsc, i)
                de += csc[cbase+i] *
                      (_access(stsc[i], as, ns0, ps) - _access(snsc[i], as, ns0, ps))
            end
            i += Int32(nt)
        end
        return _breduce(sred, de, tid, nt)
    end
end

# ------------------------------------------------------------------ shared memory
# One formula, used by the host to size the dynamic shared memory and by the
# kernel to slice it. Keep the two in step.
shmem_floats(nb, maxm, nt) = 13 * nb + 3 * maxm + nt + 12
shmem_bytes(::Type{T}, nb, maxm, nt) where {T} =
    sizeof(T) * shmem_floats(nb, maxm, nt) + sizeof(Int32) * (maxm + 4) + 2 * nb
# The same for the resync kernel, which always runs in Float64
resync_shmem_floats(nb, nt) = 8 * nb + nt
resync_shmem_bytes(nb, nt) = sizeof(Float64) * resync_shmem_floats(nb, nt)

# ------------------------------------------------------------------ MC kernel
#
# `nsweeps` sweeps of every replica, one block each. A sweep is `nb` attempted
# moves, as on the CPU.
#
function _kernel_mc!(X, CB, NBB, NSC, RNG, ENE, BETA, DISP, ROT, NACC, NATT, COND,
                     cbb, csc, Ai, Af, mask, L::SBMLayout, P::SBMPhys{T},
                     nsweeps::Int32, maxm::Int32) where {T}
    r = blockIdx().x
    tid = Int(threadIdx().x)
    nt = Int(blockDim().x)
    nb = L.nb

    nfl = shmem_floats(Int(nb), Int(maxm), nt)
    sh = CuDynamicSharedArray(T, nfl)
    o = 0
    sx = view(sh, o+1:o+3*Int(nb)); o += 3 * Int(nb)
    sxold = view(sh, o+1:o+3*Int(maxm)); o += 3 * Int(maxm)
    scb = view(sh, o+1:o+3*Int(nb)); o += 3 * Int(nb)
    scbt = view(sh, o+1:o+3*Int(nb)); o += 3 * Int(nb)
    snbb = view(sh, o+1:o+Int(nb)); o += Int(nb)
    snsc = view(sh, o+1:o+Int(nb)); o += Int(nb)
    stbb = view(sh, o+1:o+Int(nb)); o += Int(nb)
    stsc = view(sh, o+1:o+Int(nb)); o += Int(nb)
    sred = view(sh, o+1:o+nt); o += nt
    spar = view(sh, o+1:o+12)
    si = CuDynamicSharedArray(Int32, Int(maxm) + 4, sizeof(T) * nfl)
    smoved = view(si, 1:Int(maxm))
    sctl = view(si, Int(maxm)+1:Int(maxm)+4)
    sb = CuDynamicSharedArray(Bool, 2 * Int(nb),
        sizeof(T) * nfl + sizeof(Int32) * (Int(maxm) + 4))
    sin = view(sb, 1:Int(nb))
    saff = view(sb, Int(nb)+1:2*Int(nb))

    base = (r - Int32(1)) * nb
    cbase = (COND[r] - Int32(1)) * nb
    @inbounds begin
        i = Int32(tid)
        while i <= nb
            sx[3i-2] = X[3*(base+i)-2]; sx[3i-1] = X[3*(base+i)-1]; sx[3i] = X[3*(base+i)]
            scb[3i-2] = CB[3*(base+i)-2]; scb[3i-1] = CB[3*(base+i)-1]; scb[3i] = CB[3*(base+i)]
            snbb[i] = NBB[base+i]; snsc[i] = NSC[base+i]
            sin[i] = false; saff[i] = false
            i += Int32(nt)
        end
        s0 = RNG[4r-3]; s1 = RNG[4r-2]; s2 = RNG[4r-1]; s3 = RNG[4r]
        beta = BETA[r]
        etot = ENE[r]
        disp = DISP[r]
        rot = ROT[r]
        na1 = Int32(0); na2 = Int32(0); na3 = Int32(0)
        nt1 = Int32(0); nt2 = Int32(0); nt3 = Int32(0)
    end
    sync_threads()

    for _sw in Int32(1):nsweeps, _mv in Int32(1):nb
        # ---------------- thread 1 draws the move ----------------
        if tid == 1
            @inbounds begin
                s0, s1, s2, s3, w = _xo(s0, s1, s2, s3)
                u = _u01(w, T)
                if u < P.p1
                    # displacement of a single bead
                    s0, s1, s2, s3, w = _xo(s0, s1, s2, s3)
                    smoved[1] = Int32(w % UInt64(nb)) + Int32(1)
                    sctl[1] = Int32(1)
                    s0, s1, s2, s3, w = _xo(s0, s1, s2, s3); a = _u01(w, T)
                    s0, s1, s2, s3, w = _xo(s0, s1, s2, s3); b = _u01(w, T)
                    s0, s1, s2, s3, w = _xo(s0, s1, s2, s3); c = _u01(w, T)
                    spar[1] = disp * (2a - 1); spar[2] = disp * (2b - 1); spar[3] = disp * (2c - 1)
                    spar[9] = T(1)
                elseif u < P.p2
                    # crankshaft: rotate the beads between two fixed pivots
                    lim = min(P.maxcs, max(Int32(1), nb - Int32(2)))
                    s0, s1, s2, s3, w = _xo(s0, s1, s2, s3)
                    nseg = Int32(w % UInt64(lim)) + Int32(1)
                    s0, s1, s2, s3, w = _xo(s0, s1, s2, s3)
                    ii = Int32(w % UInt64(nb - nseg - Int32(1))) + Int32(1)
                    jj = ii + nseg + Int32(1)
                    sctl[1] = nseg
                    q = Int32(1)
                    while q <= nseg
                        smoved[q] = ii + q
                        q += Int32(1)
                    end
                    ax = sx[3jj-2] - sx[3ii-2]; ay = sx[3jj-1] - sx[3ii-1]; az = sx[3jj] - sx[3ii]
                    n2 = ax * ax + ay * ay + az * az
                    if n2 < T(1e-12)
                        spar[8] = zero(T)          # degenerate axis: the move does nothing
                    else
                        nn = sqrt(n2)
                        spar[1] = ax / nn; spar[2] = ay / nn; spar[3] = az / nn
                        spar[8] = one(T)
                    end
                    spar[4] = sx[3ii-2]; spar[5] = sx[3ii-1]; spar[6] = sx[3ii]
                    s0, s1, s2, s3, w = _xo(s0, s1, s2, s3); a = _u01(w, T)
                    spar[7] = rot * (2a - 1)
                    spar[9] = T(2)
                else
                    # pivot: rotate the shorter tail about a random axis
                    s0, s1, s2, s3, w = _xo(s0, s1, s2, s3)
                    ii = Int32(w % UInt64(nb - Int32(2))) + Int32(2)
                    if ii <= nb ÷ Int32(2)
                        nmv = ii - Int32(1)
                        q = Int32(1)
                        while q <= nmv
                            smoved[q] = q
                            q += Int32(1)
                        end
                    else
                        nmv = nb - ii
                        q = Int32(1)
                        while q <= nmv
                            smoved[q] = ii + q
                            q += Int32(1)
                        end
                    end
                    sctl[1] = nmv
                    # random unit vector, by rejection, as on the CPU
                    ax = zero(T); ay = zero(T); az = zero(T)
                    while true
                        s0, s1, s2, s3, w = _xo(s0, s1, s2, s3); a = _u01(w, T)
                        s0, s1, s2, s3, w = _xo(s0, s1, s2, s3); b = _u01(w, T)
                        s0, s1, s2, s3, w = _xo(s0, s1, s2, s3); c = _u01(w, T)
                        ax = 2a - 1; ay = 2b - 1; az = 2c - 1
                        n2 = ax * ax + ay * ay + az * az
                        if T(1e-6) < n2 <= one(T)
                            nn = sqrt(n2); ax /= nn; ay /= nn; az /= nn
                            break
                        end
                    end
                    spar[1] = ax; spar[2] = ay; spar[3] = az
                    spar[4] = sx[3ii-2]; spar[5] = sx[3ii-1]; spar[6] = sx[3ii]
                    spar[8] = one(T)
                    s0, s1, s2, s3, w = _xo(s0, s1, s2, s3); a = _u01(w, T)
                    spar[7] = rot * (2a - 1)
                    spar[9] = T(3)
                end
            end
        end
        sync_threads()
        nm = @inbounds sctl[1]
        mt = @inbounds Int32(spar[9])

        # mark the moved set and save the old positions
        @inbounds begin
            q = tid
            while q <= Int(nm)
                b = smoved[q]
                sin[b] = true
                sxold[3q-2] = sx[3b-2]; sxold[3q-1] = sx[3b-1]; sxold[3q] = sx[3b]
                q += nt
            end
        end
        sync_threads()

        eb = _boundary(sx, sin, smoved, nm, Ai, Af, mask, L, P, sred, tid, nt)

        # ---------------- apply the trial move ----------------
        @inbounds begin
            if mt == Int32(1)
                if tid == 1
                    b = smoved[1]
                    sx[3b-2] += spar[1]; sx[3b-1] += spar[2]; sx[3b] += spar[3]
                end
            elseif spar[8] != zero(T)
                ux = spar[1]; uy = spar[2]; uz = spar[3]
                ox = spar[4]; oy = spar[5]; oz = spar[6]
                sn, cs = sincos(spar[7])
                q = tid
                while q <= Int(nm)
                    b = smoved[q]
                    vx = sx[3b-2] - ox; vy = sx[3b-1] - oy; vz = sx[3b] - oz
                    cx = uy * vz - uz * vy; cy = uz * vx - ux * vz; cz = ux * vy - uy * vx
                    dt = ux * vx + uy * vy + uz * vz
                    sx[3b-2] = ox + vx * cs + cx * sn + ux * dt * (1 - cs)
                    sx[3b-1] = oy + vy * cs + cy * sn + uy * dt * (1 - cs)
                    sx[3b] = oz + vz * cs + cz * sn + uz * dt * (1 - cs)
                    q += nt
                end
            end
        end
        sync_threads()

        ea = _boundary(sx, sin, smoved, nm, Ai, Af, mask, L, P, sred, tid, nt)

        dcos = if P.hascos
            _burial_delta(sx, sxold, scb, scbt, snbb, snsc, stbb, stsc, sin, saff,
                          smoved, nm, Ai, Af, cbb, csc, cbase, L, P, sred, tid, nt)
        else
            zero(T)
        end

        # ---------------- Metropolis ----------------
        if tid == 1
            @inbounds begin
                d = (ea - eb) + dcos
                acc = false
                if d <= zero(T)
                    acc = true
                else
                    s0, s1, s2, s3, w = _xo(s0, s1, s2, s3)
                    acc = _u01(w, T) < exp(-beta * d)
                end
                sctl[2] = acc ? Int32(1) : Int32(0)
                if acc
                    etot += d
                end
            end
        end
        sync_threads()
        acc = @inbounds sctl[2] == Int32(1)

        @inbounds begin
            if acc
                if P.hascos
                    i = Int32(tid)
                    while i <= nb
                        snbb[i] = stbb[i]; snsc[i] = stsc[i]
                        scb[3i-2] = scbt[3i-2]; scb[3i-1] = scbt[3i-1]; scb[3i] = scbt[3i]
                        i += Int32(nt)
                    end
                end
            else
                q = tid
                while q <= Int(nm)
                    b = smoved[q]
                    sx[3b-2] = sxold[3q-2]; sx[3b-1] = sxold[3q-1]; sx[3b] = sxold[3q]
                    q += nt
                end
            end
            # clear the marks for the next move
            q = tid
            while q <= Int(nm)
                b = smoved[q]
                sin[b] = false
                saff[b] = false
                if b > Int32(1); saff[b-Int32(1)] = false; end
                if b < nb; saff[b+Int32(1)] = false; end
                q += nt
            end
        end
        if tid == 1
            if mt == Int32(1)
                nt1 += Int32(1); acc && (na1 += Int32(1))
            elseif mt == Int32(2)
                nt2 += Int32(1); acc && (na2 += Int32(1))
            else
                nt3 += Int32(1); acc && (na3 += Int32(1))
            end
        end
        sync_threads()
    end

    # ---- write the replica state back
    @inbounds begin
        i = Int32(tid)
        while i <= nb
            X[3*(base+i)-2] = sx[3i-2]; X[3*(base+i)-1] = sx[3i-1]; X[3*(base+i)] = sx[3i]
            CB[3*(base+i)-2] = scb[3i-2]; CB[3*(base+i)-1] = scb[3i-1]; CB[3*(base+i)] = scb[3i]
            NBB[base+i] = snbb[i]; NSC[base+i] = snsc[i]
            i += Int32(nt)
        end
        if tid == 1
            RNG[4r-3] = s0; RNG[4r-2] = s1; RNG[4r-1] = s2; RNG[4r] = s3
            ENE[r] = etot
            NACC[3r-2] += na1; NACC[3r-1] += na2; NACC[3r] += na3
            NATT[3r-2] += nt1; NATT[3r-1] += nt2; NATT[3r] += nt3
        end
    end
    return nothing
end

# ------------------------------------------------------------------ resync
#
# Recompute, from the coordinates alone, everything the Monte-Carlo loop carries
# incrementally: the virtual Cβ positions, the two burial coordinates and the
# total energy. Instantiated in Float64 and called before every exchange, this
# is what bounds the error of a single-precision inner loop -- no derived
# quantity is ever carried for more than `nexchange` sweeps, and the exchange
# criterion itself is always evaluated on an exact energy.
#
# Mirrors `energy_components` + `burial!` + `_cosolvent_energy`.
#
function _kernel_resync!(X, CB, NBB, NSC, ENE, ETOT, COND, cbb, csc,
                         Ai, Af, mask, L::SBMLayout, P::SBMPhys{D},
                         ::Type{T}) where {D,T}
    r = blockIdx().x
    tid = Int(threadIdx().x)
    nt = Int(blockDim().x)
    nb = L.nb
    sh = CuDynamicSharedArray(D, resync_shmem_floats(Int(nb), nt))
    o = 0
    sx = view(sh, o+1:o+3*Int(nb)); o += 3 * Int(nb)
    scb = view(sh, o+1:o+3*Int(nb)); o += 3 * Int(nb)
    snbb = view(sh, o+1:o+Int(nb)); o += Int(nb)
    snsc = view(sh, o+1:o+Int(nb)); o += Int(nb)
    sred = view(sh, o+1:o+nt)

    base = (r - Int32(1)) * nb
    cbase = (COND[r] - Int32(1)) * nb
    @inbounds begin
        i = Int32(tid)
        while i <= nb
            sx[3i-2] = D(X[3*(base+i)-2]); sx[3i-1] = D(X[3*(base+i)-1]); sx[3i] = D(X[3*(base+i)])
            i += Int32(nt)
        end
    end
    sync_threads()
    @inbounds begin
        i = Int32(tid)
        while i <= nb
            cx, cy, cz = _vcb(sx, i, nb, tf(Af, L.ocbL, i), tf(Af, L.ocbwd, i), tf(Af, L.ocbwa, i))
            scb[3i-2] = cx; scb[3i-1] = cy; scb[3i] = cz
            i += Int32(nt)
        end
    end
    sync_threads()
    # burial coordinates
    @inbounds begin
        i = Int32(tid)
        while i <= nb
            vb = zero(D); vs = zero(D)
            r0s2 = tf(Af, L.or0sc2, i)
            j = Int32(1)
            while j <= nb
                dij = abs(i - j)
                if dij >= P.mins
                    ex = scb[3i-2] - sx[3j-2]; ey = scb[3i-1] - sx[3j-1]; ez = scb[3i] - sx[3j]
                    vs += _switch2(ex * ex + ey * ey + ez * ez, r0s2)
                end
                if dij >= P.mind
                    dx = sx[3i-2] - sx[3j-2]; dy = sx[3i-1] - sx[3j-1]; dz = sx[3i] - sx[3j]
                    vb += _switch2(dx * dx + dy * dy + dz * dz, P.r0bb2)
                end
                j += Int32(1)
            end
            snbb[i] = vb; snsc[i] = vs
            i += Int32(nt)
        end
    end
    sync_threads()
    # total energy
    e = zero(D)
    @inbounds begin
        t = tid
        while t <= Int(L.nbonds)
            bi = ti(Ai, L.obi, Int32(t)); bj = ti(Ai, L.obj, Int32(t))
            dx = sx[3bj-2] - sx[3bi-2]; dy = sx[3bj-1] - sx[3bi-1]; dz = sx[3bj] - sx[3bi]
            e += _bond_e(tf(Af, L.obk, Int32(t)), tf(Af, L.obr0, Int32(t)), sqrt(dx * dx + dy * dy + dz * dz))
            t += nt
        end
        t = tid
        while t <= Int(L.nangles)
            p1 = ti(Ai, L.oai, Int32(t)); p2 = ti(Ai, L.oaj, Int32(t)); p3 = ti(Ai, L.oak, Int32(t))
            th = _angle3(sx[3p1-2], sx[3p1-1], sx[3p1], sx[3p2-2], sx[3p2-1], sx[3p2],
                         sx[3p3-2], sx[3p3-1], sx[3p3], D)
            e += _angle_e(tf(Af, L.oakk, Int32(t)), tf(Af, L.oat0, Int32(t)), th)
            t += nt
        end
        t = tid
        while t <= Int(L.ndih)
            p1 = ti(Ai, L.odi, Int32(t)); p2 = ti(Ai, L.odj, Int32(t))
            p3 = ti(Ai, L.odk, Int32(t)); p4 = ti(Ai, L.odl, Int32(t))
            ph = _dihedral4(sx[3p1-2], sx[3p1-1], sx[3p1], sx[3p2-2], sx[3p2-1], sx[3p2],
                            sx[3p3-2], sx[3p3-1], sx[3p3], sx[3p4-2], sx[3p4-1], sx[3p4], D)
            e += _dih_e(tf(Af, L.odkk, Int32(t)), tf(Af, L.odphi, Int32(t)),
                        D(ti(Ai, L.odn, Int32(t))), ph)
            t += nt
        end
        t = tid
        while t <= Int(L.ncont)
            p1 = ti(Ai, L.oci, Int32(t)); p2 = ti(Ai, L.ocj, Int32(t))
            dx = sx[3p2-2] - sx[3p1-2]; dy = sx[3p2-1] - sx[3p1-1]; dz = sx[3p2] - sx[3p1]
            e += _contact_e(tf(Af, L.oceps, Int32(t)), tf(Af, L.ocsig2, Int32(t)),
                            dx * dx + dy * dy + dz * dz, P.cm, P.ca, P.cb)
            t += nt
        end
        # non-native repulsion, each non-excluded pair once
        tot = Int(nb) * Int(nb)
        t = tid
        while t <= tot
            i = Int32((t - 1) ÷ Int(nb) + 1)
            j = Int32(t - (Int(i) - 1) * Int(nb))
            if j > i && !is_excluded(mask, L.nw, i, j)
                dx = sx[3i-2] - sx[3j-2]; dy = sx[3i-1] - sx[3j-1]; dz = sx[3i] - sx[3j]
                d2 = dx * dx + dy * dy + dz * dz
                if d2 <= P.cutoff2
                    e += _rep_e(P.epsnc, P.signc2, d2)
                end
            end
            t += nt
        end
        # cosolvent
        if P.hascos
            i = Int32(tid)
            while i <= nb
                e += D(cbb[cbase+i]) *
                     _access(snbb[i], tf(Af, L.oAbb, i), tf(Af, L.on0bb, i), tf(Af, L.opbb, i))
                if ti(Ai, L.oisgly, i) == Int32(0)
                    e += D(csc[cbase+i]) *
                         _access(snsc[i], tf(Af, L.oAsc, i), tf(Af, L.on0sc, i), tf(Af, L.opsc, i))
                end
                i += Int32(nt)
            end
        end
    end
    etot = _breduce(sred, e, tid, nt)
    @inbounds begin
        i = Int32(tid)
        while i <= nb
            CB[3*(base+i)-2] = T(scb[3i-2]); CB[3*(base+i)-1] = T(scb[3i-1]); CB[3*(base+i)] = T(scb[3i])
            NBB[base+i] = T(snbb[i]); NSC[base+i] = T(snsc[i])
            i += Int32(nt)
        end
        if tid == 1
            ETOT[r] = Float64(etot)
            ENE[r] = Float64(etot)
        end
    end
    return nothing
end

# ------------------------------------------------------------------ exchange
#
# Replica exchange, in the same convention as `attempt_exchanges!`:
# Δ = (βᵢ - βⱼ)(Eᵢ - Eⱼ), accepted with probability min(1, exp(Δ)), and what is
# swapped is the *configuration*, so each replica index keeps its temperature
# and its trajectory stays the trajectory of one temperature.
#
# Split in two: one thread per ladder decides and records the accepted pairs,
# then a block per accepted pair moves the state. Pairs of one parity are
# disjoint, so the second kernel needs no coordination.
#
function _kernel_exchange_decide!(BETA, ETOT, RNG2, FLAG, XNATT, XNACC, WALK,
                                 nrepl::Int32, parity::Int32)
    lad = blockIdx().x
    @inbounds begin
        s0 = RNG2[4lad-3]; s1 = RNG2[4lad-2]; s2 = RNG2[4lad-1]; s3 = RNG2[4lad]
        off = (lad - Int32(1)) * nrepl
        k = Int32(2) - parity   # pairs (1,2), (3,4)... if odd, (2,3), (4,5)... if even
        while k + Int32(1) <= nrepl
            a = off + k
            b = a + Int32(1)
            d = (Float64(BETA[a]) - Float64(BETA[b])) * (ETOT[a] - ETOT[b])
            XNATT[a] += Int32(1)
            take = false
            if d >= 0
                take = true
            else
                s0, s1, s2, s3, w = _xo(s0, s1, s2, s3)
                take = _u01(w, Float64) < exp(d)
            end
            if take
                XNACC[a] += Int32(1)
                FLAG[a] = Int32(1)
                # the configurations swap, so the walkers at those rungs do too;
                # one thread owns the ladder and the pairs of one parity are
                # disjoint, so this needs no coordination
                WALK[a], WALK[b] = WALK[b], WALK[a]
            end
            k += Int32(2)
        end
        RNG2[4lad-3] = s0; RNG2[4lad-2] = s1; RNG2[4lad-1] = s2; RNG2[4lad] = s3
    end
    return nothing
end

function _kernel_exchange_apply!(X, CB, NBB, NSC, ENE, ETOT, FLAG, nb::Int32)
    a = blockIdx().x
    tid = Int(threadIdx().x)
    nt = Int(blockDim().x)
    @inbounds begin
        if FLAG[a] == Int32(1)
            b = a + Int32(1)
            ba = (a - Int32(1)) * nb
            bb = (b - Int32(1)) * nb
            i = Int32(tid)
            while i <= nb
                for c in Int32(0):Int32(2)
                    ia = 3 * (ba + i) - c
                    ib = 3 * (bb + i) - c
                    X[ia], X[ib] = X[ib], X[ia]
                    CB[ia], CB[ib] = CB[ib], CB[ia]
                end
                NBB[ba+i], NBB[bb+i] = NBB[bb+i], NBB[ba+i]
                NSC[ba+i], NSC[bb+i] = NSC[bb+i], NSC[ba+i]
                i += Int32(nt)
            end
            if tid == 1
                ENE[a], ENE[b] = ENE[b], ENE[a]
                ETOT[a], ETOT[b] = ETOT[b], ETOT[a]
                FLAG[a] = Int32(0)
            end
        end
    end
    return nothing
end
