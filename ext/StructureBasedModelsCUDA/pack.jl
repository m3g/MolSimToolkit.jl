#
# Packing of an StructureBasedModel, an SBMAccessibility and the per-replica state into
# flat device arrays.
#
# Everything the kernels read about the model lives in exactly two arrays -- one
# of Int32 and one of the working float type -- addressed through `SBMLayout`, a
# plain isbits struct of offsets. The alternative, a struct holding one device
# array per quantity, would need Adapt.jl, which is not reachable from a package
# extension of MolSimToolkit; two arrays and an offset table are also kinder to
# the cache, since a block touches them all on every move.
#
# Offsets are 0-based: element `k` of a block at offset `o` is `arr[o + k]`.
#

struct SBMLayout
    nb::Int32
    nbonds::Int32
    nangles::Int32
    ndih::Int32
    ncont::Int32
    # longest per-bead term list, i.e. the row stride of the padded lists
    maxb::Int32
    maxa::Int32
    maxd::Int32
    maxc::Int32
    nw::Int32            # UInt32 words per row of the exclusion bitmask
    # offsets into the Int32 array
    obi::Int32; obj::Int32
    oai::Int32; oaj::Int32; oak::Int32
    odi::Int32; odj::Int32; odk::Int32; odl::Int32; odn::Int32
    oci::Int32; ocj::Int32
    oblist::Int32; oalist::Int32; odlist::Int32; oclist::Int32
    oisgly::Int32
    # offsets into the float array
    obr0::Int32; obk::Int32
    oat0::Int32; oakk::Int32
    odphi::Int32; odkk::Int32
    ocsig2::Int32; oceps::Int32
    obbref::Int32; oscref::Int32
    oAbb::Int32; on0bb::Int32; opbb::Int32
    oAsc::Int32; on0sc::Int32; opsc::Int32
    ocbL::Int32; ocbwd::Int32; ocbwa::Int32; or0sc2::Int32
end

#
# Scalar physics. Carried by value into every kernel, so it must stay isbits.
# `ca`/`cb` are the prefactors of the generalised n-m contact form, precomputed
# on the host: E = ε(ca*(σ/r)^12 - cb*(σ/r)^m).
#
struct SBMPhys{T}
    epsnc::T
    signc2::T
    cutoff2::T           # Inf when there is no cutoff
    cm::Int32
    ca::T
    cb::T
    # accessibility / burial. A, n0 and p are not here: they are per-bead, in
    # the float block (L.oAbb and the rest), because they vary by residue type
    r0bb2::T
    r0sc2::T
    cboff::T
    cbbis::T
    cbnor::T
    mind::Int32        # backbone: its reference already holds the i+-1 backbones
    mins::Int32        # side chain: its reference is an isolated residue
    # Monte-Carlo move mix: cumulative probabilities of displacement and
    # crankshaft, so a single uniform deviate selects the move
    p1::T
    p2::T
    maxcs::Int32
    hascos::Bool
end

function SBMPhys{T}(top::SBM.StructureBasedModel, cutoff::Real, p::NTuple{3}, maxcs::Integer,
                    acc::Union{Nothing,SBM.SBMAccessibility}, hascos::Bool) where {T}
    m = top.contact_exponent
    pa = acc === nothing ? SBM.SBMAccessibilityParameters() : acc.params
    return SBMPhys{T}(
        T(top.εnc), T(top.σnc^2), isinf(cutoff) ? T(Inf) : T(cutoff^2),
        Int32(m), T(m / (12 - m)), T(12 / (12 - m)),
        T(pa.r0_bb^2), T(pa.r0_sc^2),
        T(pa.cb_offset), T(pa.cb_bisector), T(pa.cb_normal),
        Int32(pa.min_sequence_distance), Int32(pa.min_sequence_distance_sc),
        T(p[1]), T(p[1] + p[2]), Int32(maxcs), hascos,
    )
end

#
# Build the two flat host arrays and the layout. `acc` may be `nothing`, in
# which case the accessibility blocks are filled with zeros but still present,
# so that the kernels need no separate code path for a run without cosolvent.
#
function pack_topology(::Type{T}, top::SBM.StructureBasedModel, index::SBM.SBMIndex,
                       acc::Union{Nothing,SBM.SBMAccessibility}) where {T}
    nb = SBM.natoms(top)
    nbonds = length(top.bonds); nangles = length(top.angles)
    ndih = length(top.dihedrals); ncont = length(top.contacts)
    maxb = maximum(length, index.bonds; init=0)
    maxa = maximum(length, index.angles; init=0)
    maxd = maximum(length, index.dihedrals; init=0)
    maxc = maximum(length, index.contacts; init=0)
    nw = cld(nb, 32)

    I = Int32[]; F = T[]
    push_block!(A, v) = (o = Int32(length(A)); append!(A, v); o)
    # padded per-bead list: row stride `stride`, empty slots are 0
    function push_lists!(A, lists, stride)
        o = Int32(length(A))
        buf = zeros(Int32, stride * nb)
        for i in 1:nb, (s, t) in enumerate(lists[i])
            buf[(i-1)*stride+s] = t
        end
        append!(A, buf)
        return o
    end

    obi = push_block!(I, Int32[b.i for b in top.bonds])
    obj = push_block!(I, Int32[b.j for b in top.bonds])
    oai = push_block!(I, Int32[a.i for a in top.angles])
    oaj = push_block!(I, Int32[a.j for a in top.angles])
    oak = push_block!(I, Int32[a.k for a in top.angles])
    odi = push_block!(I, Int32[d.i for d in top.dihedrals])
    odj = push_block!(I, Int32[d.j for d in top.dihedrals])
    odk = push_block!(I, Int32[d.k for d in top.dihedrals])
    odl = push_block!(I, Int32[d.l for d in top.dihedrals])
    odn = push_block!(I, Int32[d.n for d in top.dihedrals])
    oci = push_block!(I, Int32[c.i for c in top.contacts])
    ocj = push_block!(I, Int32[c.j for c in top.contacts])
    oblist = push_lists!(I, index.bonds, max(maxb, 1))
    oalist = push_lists!(I, index.angles, max(maxa, 1))
    odlist = push_lists!(I, index.dihedrals, max(maxd, 1))
    oclist = push_lists!(I, index.contacts, max(maxc, 1))
    oisgly = push_block!(I, Int32[acc === nothing ? 0 : (acc.isgly[i] ? 1 : 0) for i in 1:nb])

    obr0 = push_block!(F, T[b.r0 for b in top.bonds])
    obk = push_block!(F, T[b.k for b in top.bonds])
    oat0 = push_block!(F, T[a.θ0 for a in top.angles])
    oakk = push_block!(F, T[a.kθ for a in top.angles])
    odphi = push_block!(F, T[d.ϕ0 for d in top.dihedrals])
    odkk = push_block!(F, T[d.kϕ for d in top.dihedrals])
    ocsig2 = push_block!(F, T[c.σ^2 for c in top.contacts])
    oceps = push_block!(F, T[c.ε for c in top.contacts])
    obbref = push_block!(F, T[acc === nothing ? 0 : acc.bbref[i] for i in 1:nb])
    oscref = push_block!(F, T[acc === nothing ? 0 : acc.scref[i] for i in 1:nb])
    # per-bead accessibility parameters: the residue-type-resolved model is
    # carried as data, so the kernels have one code path for both models
    oAbb = push_block!(F, T[acc === nothing ? 1 : acc.Abb[i] for i in 1:nb])
    on0bb = push_block!(F, T[acc === nothing ? 1 : acc.n0bb[i] for i in 1:nb])
    opbb = push_block!(F, T[acc === nothing ? 1 : acc.pbb[i] for i in 1:nb])
    oAsc = push_block!(F, T[acc === nothing ? 1 : acc.Asc[i] for i in 1:nb])
    on0sc = push_block!(F, T[acc === nothing ? 1 : acc.n0sc[i] for i in 1:nb])
    opsc = push_block!(F, T[acc === nothing ? 1 : acc.psc[i] for i in 1:nb])
    # measured side-chain geometry of each bead
    ocbL = push_block!(F, T[acc === nothing ? 0 : acc.cbL[i] for i in 1:nb])
    ocbwd = push_block!(F, T[acc === nothing ? 1 : acc.cbwd[i] for i in 1:nb])
    ocbwa = push_block!(F, T[acc === nothing ? 0 : acc.cbwa[i] for i in 1:nb])
    or0sc2 = push_block!(F, T[acc === nothing ? 1 : acc.r0sc[i]^2 for i in 1:nb])

    # exclusion bitmask, one row of `nw` words per bead
    mask = zeros(UInt32, nw * nb)
    for i in 1:nb, j in index.excluded[i]
        mask[(i-1)*nw+((j-1)>>5)+1] |= UInt32(1) << ((j - 1) & 31)
    end

    layout = SBMLayout(
        Int32(nb), Int32(nbonds), Int32(nangles), Int32(ndih), Int32(ncont),
        Int32(max(maxb, 1)), Int32(max(maxa, 1)), Int32(max(maxd, 1)), Int32(max(maxc, 1)),
        Int32(nw),
        obi, obj, oai, oaj, oak, odi, odj, odk, odl, odn, oci, ocj,
        oblist, oalist, odlist, oclist, oisgly,
        obr0, obk, oat0, oakk, odphi, odkk, ocsig2, oceps, obbref, oscref,
        oAbb, on0bb, opbb, oAsc, on0sc, opsc,
        ocbL, ocbwd, ocbwa, or0sc2,
    )
    return layout, I, F, mask
end

# ------------------------------------------------------------------ accessors
# Index helpers, so the kernels read like the CPU code rather than like offsets.
@inline ti(A, o, k) = @inbounds A[o+k]
@inline tf(A, o, k) = @inbounds A[o+k]
@inline list_at(A, o, stride, i, s) = @inbounds A[o+(i-Int32(1))*stride+s]
@inline function is_excluded(mask, nw, i, j)
    w = @inbounds mask[(i-Int32(1))*nw+((j-Int32(1))>>5)+Int32(1)]
    return (w >> ((j - Int32(1)) & Int32(31))) & UInt32(1) == UInt32(1)
end
