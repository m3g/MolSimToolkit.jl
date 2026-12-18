#
# Host side: build the device state from a set of `SBMReplicaExchange` objects,
# drive the kernels, and write the result back into those same objects so that
# checkpointing and every analysis function keep working on a GPU run.
#

mutable struct SBMCUDABatch{T,R}
    const remds::Vector{R}
    const top::SBM.StructureBasedModel
    const nb::Int
    const nlad::Int
    const nrepl::Int
    const nrep::Int
    const nexchange::Int
    const nthreads::Int
    const maxm::Int
    const shmem::Int
    const shmem64::Int
    const layout::SBMLayout
    const phys::SBMPhys{T}
    const phys64::SBMPhys{Float64}
    const Ai::CUDA.CuVector{Int32}
    const Af::CUDA.CuVector{T}
    const Af64::CUDA.CuVector{Float64}
    const mask::CUDA.CuVector{UInt32}
    const cbb::CUDA.CuVector{T}
    const csc::CUDA.CuVector{T}
    const X::CUDA.CuVector{T}
    const CB::CUDA.CuVector{T}
    const NBB::CUDA.CuVector{T}
    const NSC::CUDA.CuVector{T}
    # The running energy is kept in double precision even when the sampler runs
    # in Float32. It is one scalar per replica, so it costs nothing, and it is
    # accumulated over every accepted move: at a total energy of ~10^3 kJ/mol a
    # Float32 accumulator rounds each addition to ~10^-4 kJ/mol, which random
    # walks to a noticeable fraction of kT over an exchange interval. The heavy
    # per-move arithmetic stays in T.
    const ENE::CUDA.CuVector{Float64}
    const ETOT::CUDA.CuVector{Float64}
    const BETA::CUDA.CuVector{T}
    const DISP::CUDA.CuVector{T}
    const ROT::CUDA.CuVector{T}
    const RNG::CUDA.CuVector{UInt64}
    const RNG2::CUDA.CuVector{UInt64}
    const NACC::CUDA.CuVector{Int32}
    const NATT::CUDA.CuVector{Int32}
    const COND::CUDA.CuVector{Int32}
    const FLAG::CUDA.CuVector{Int32}
    const XNATT::CUDA.CuVector{Int32}
    const XNACC::CUDA.CuVector{Int32}
    # which walker sits at each rung, laid out ladder-major like the replicas
    const WALK::CUDA.CuVector{Int32}
    parity::Int
end


function Base.show(io::IO, ::MIME"text/plain", b::SBMCUDABatch{T}) where {T}
    print(io, chomp("""
    SBMCUDABatch{$T}
        $(b.nlad) ladders of $(b.nrepl) replicas = $(b.nrep) blocks of $(b.nthreads) threads
        $(b.nb) beads, exchange every $(b.nexchange) sweeps
        shared memory: $(b.shmem) B per block (Monte Carlo), $(b.shmem64) B (resync)
    """))
end

function SBM.sbm_gpu_batch(
    remds::AbstractVector{<:SBM.SBMReplicaExchange};
    precision::Type{T}=Float32,
    threads_per_block::Integer=32,
) where {T<:Union{Float32,Float64}}
    CUDA.functional() || throw(ArgumentError("""\n
        No functional CUDA device: `CUDA.functional()` returned false.

    """))
    isempty(remds) && throw(ArgumentError("Got an empty vector of replica-exchange objects."))
    all(r -> r.replicas[1] isa SBM.SBMSimulation, remds) || throw(ArgumentError("""\n
        The GPU batch runs Monte Carlo only: every replica must be an SBMSimulation.
        Langevin dynamics on the GPU is not implemented.

    """))
    top = remds[1].replicas[1].top
    all(r -> all(s -> s.top === top, r.replicas), remds) || throw(ArgumentError("""\n
        All the replicas of a GPU batch must share one StructureBasedModel object.

    """))
    nrepl = length(remds[1].replicas)
    all(r -> length(r.replicas) == nrepl, remds) || throw(ArgumentError("""\n
        All the ladders of a GPU batch must have the same number of replicas,
        got $(unique(length(r.replicas) for r in remds)).

    """))
    nexchange = remds[1].nexchange
    all(r -> r.nexchange == nexchange, remds) || throw(ArgumentError("""\n
        All the ladders of a GPU batch must share one `nexchange`,
        got $(unique(r.nexchange for r in remds)).

    """))
    nb = SBM.natoms(top)
    nb >= 4 || throw(ArgumentError("The GPU batch needs at least 4 beads, got $nb."))
    nlad = length(remds)
    nrep = nlad * nrepl

    s1 = remds[1].replicas[1]
    # the move mix, the crankshaft limit and the cutoff are properties of the
    # model, not of the replica: a single kernel cannot honour several
    all(r -> all(s -> s.move_probabilities == s1.move_probabilities &&
                      s.max_crankshaft == s1.max_crankshaft &&
                      s.cutoff == s1.cutoff, r.replicas), remds) ||
        throw(ArgumentError("""\n
            All the replicas of a GPU batch must share `move_probabilities`,
            `max_crankshaft` and `cutoff`.

        """))

    # accessibility: taken from the first ladder that has a cosolvent; all of
    # them must agree, since bbref/scref/isgly and the burial parameters are
    # baked into the topology arrays
    acc = nothing
    for r in remds, s in r.replicas
        if s.cosolvent !== nothing
            if acc === nothing
                acc = s.cosolvent.acc
            else
                s.cosolvent.acc.params == acc.params || throw(ArgumentError("""\n
                    All the cosolvent conditions of a GPU batch must share one
                    set of SBMAccessibilityParameters.

                """))
            end
        end
    end
    hascos = acc !== nothing

    index = SBM.SBMIndex(top)
    layout, Ih, Fh, maskh = pack_topology(T, top, index, acc)
    _, _, Fh64, _ = pack_topology(Float64, top, index, acc)
    phys = SBMPhys{T}(top, s1.cutoff, s1.move_probabilities, s1.max_crankshaft, acc, hascos)
    phys64 = SBMPhys{Float64}(top, s1.cutoff, s1.move_probabilities, s1.max_crankshaft, acc, hascos)

    # per-condition cosolvent coefficients; a ladder without a cosolvent gets
    # zeros, which makes its burial term vanish without a separate kernel
    cbbh = zeros(T, nb * nlad)
    csch = zeros(T, nb * nlad)
    for (l, r) in enumerate(remds)
        c = r.replicas[1].cosolvent
        c === nothing && continue
        for i in 1:nb
            cbbh[(l-1)*nb+i] = T(c.cbb[i])
            csch[(l-1)*nb+i] = T(c.csc[i])
        end
    end

    # per-replica state
    Xh = zeros(T, 3 * nb * nrep)
    BETAh = zeros(T, nrep)
    DISPh = zeros(T, nrep)
    ROTh = zeros(T, nrep)
    CONDh = zeros(Int32, nrep)
    for (l, r) in enumerate(remds), (k, s) in enumerate(r.replicas)
        rr = (l - 1) * nrepl + k
        for i in 1:nb
            Xh[3*((rr-1)*nb+i)-2] = T(s.x[i][1])
            Xh[3*((rr-1)*nb+i)-1] = T(s.x[i][2])
            Xh[3*((rr-1)*nb+i)] = T(s.x[i][3])
        end
        BETAh[rr] = T(s.β)
        DISPh[rr] = T(s.displacement)
        ROTh[rr] = T(s.rotation)
        CONDh[rr] = Int32(l)
    end

    # one independent xoshiro256++ stream per replica and per ladder, seeded
    # from the RNG of the corresponding CPU object so that a batch built from
    # seeded replicas is reproducible
    seedrng = Random.Xoshiro(hash((nrep, nb, nlad)))
    RNGh = rand(seedrng, UInt64, 4 * nrep)
    RNG2h = rand(seedrng, UInt64, 4 * nlad)
    # a zero state would make xoshiro degenerate
    for i in eachindex(RNGh); RNGh[i] == 0 && (RNGh[i] = 0x9e3779b97f4a7c15); end
    for i in eachindex(RNG2h); RNG2h[i] == 0 && (RNG2h[i] = 0x9e3779b97f4a7c15); end

    maxm = max(Int(s1.max_crankshaft), cld(nb, 2))
    nt = Int(threads_per_block)
    (nt in (32, 64, 128, 256, 512, 1024)) || throw(ArgumentError("""\n
        `threads_per_block` must be a power of two between 32 and 1024, got $nt.

    """))
    shmem = shmem_bytes(T, nb, maxm, nt)
    shmem64 = sizeof(Float64) * (8 * nb + nt)
    limit = CUDA.attribute(CUDA.device(),
        CUDA.DEVICE_ATTRIBUTE_MAX_SHARED_MEMORY_PER_BLOCK)
    max(shmem, shmem64) <= limit || throw(ArgumentError("""\n
        A model of $nb beads needs $(max(shmem, shmem64)) B of shared memory per
        block, over this device's limit of $limit B. The batched sampler keeps
        one replica entirely in shared memory, so it is meant for the small
        models that make batching worthwhile; use the CPU sampler instead.

    """))

    batch = SBMCUDABatch{T,eltype(remds)}(
        collect(remds), top, nb, nlad, nrepl, nrep, nexchange, nt, maxm, shmem, shmem64,
        layout, phys, phys64,
        CUDA.CuArray(Ih), CUDA.CuArray(Fh), CUDA.CuArray(Fh64), CUDA.CuArray(maskh),
        CUDA.CuArray(cbbh), CUDA.CuArray(csch),
        CUDA.CuArray(Xh), CUDA.zeros(T, 3 * nb * nrep),
        CUDA.zeros(T, nb * nrep), CUDA.zeros(T, nb * nrep),
        CUDA.zeros(Float64, nrep), CUDA.zeros(Float64, nrep),
        CUDA.CuArray(BETAh), CUDA.CuArray(DISPh), CUDA.CuArray(ROTh),
        CUDA.CuArray(RNGh), CUDA.CuArray(RNG2h),
        CUDA.zeros(Int32, 3 * nrep), CUDA.zeros(Int32, 3 * nrep),
        CUDA.CuArray(CONDh), CUDA.zeros(Int32, nrep),
        CUDA.zeros(Int32, nrep), CUDA.zeros(Int32, nrep),
        # every ladder starts with walker k at rung k
        CUDA.CuArray(repeat(Int32.(1:nrepl), nlad)),
        0,
    )
    SBM.resync!(batch)
    return batch
end

# ------------------------------------------------------------------ driving
function SBM.resync!(b::SBMCUDABatch{T}) where {T}
    CUDA.@cuda threads = b.nthreads blocks = b.nrep shmem = b.shmem64 _kernel_resync!(
        b.X, b.CB, b.NBB, b.NSC, b.ENE, b.ETOT, b.COND, b.cbb, b.csc,
        b.Ai, b.Af64, b.mask, b.layout, b.phys64, T,
    )
    return b
end

function _sweeps!(b::SBMCUDABatch{T}, n::Integer) where {T}
    CUDA.@cuda threads = b.nthreads blocks = b.nrep shmem = b.shmem _kernel_mc!(
        b.X, b.CB, b.NBB, b.NSC, b.RNG, b.ENE, b.BETA, b.DISP, b.ROT,
        b.NACC, b.NATT, b.COND, b.cbb, b.csc,
        b.Ai, b.Af, b.mask, b.layout, b.phys, Int32(n), Int32(b.maxm),
    )
    return b
end

function _exchange!(b::SBMCUDABatch)
    CUDA.@cuda threads = 1 blocks = b.nlad _kernel_exchange_decide!(
        b.BETA, b.ETOT, b.RNG2, b.FLAG, b.XNATT, b.XNACC, b.WALK,
        Int32(b.nrepl), Int32(b.parity % 2),
    )
    CUDA.@cuda threads = b.nthreads blocks = b.nrep _kernel_exchange_apply!(
        b.X, b.CB, b.NBB, b.NSC, b.ENE, b.ETOT, b.FLAG, Int32(b.nb),
    )
    b.parity += 1
    return b
end

# Mirror of `_adapt_moves!`, done on the host from the downloaded counters
function _adapt!(b::SBMCUDABatch{T}, target::Real) where {T}
    acc = Array(b.NACC); att = Array(b.NATT)
    disp = Array(b.DISP); rot = Array(b.ROT)
    for r in 1:b.nrep
        a1 = att[3r-2] == 0 ? NaN : acc[3r-2] / att[3r-2]
        a2 = att[3r-1] == 0 ? NaN : acc[3r-1] / att[3r-1]
        a3 = att[3r] == 0 ? NaN : acc[3r] / att[3r]
        if !isnan(a1)
            disp[r] = T(clamp(disp[r] * clamp(a1 / target, 0.8, 1.25), 1e-3, 5.0))
        end
        rr = isnan(a2) ? a3 : a2
        if !isnan(rr)
            rot[r] = T(clamp(rot[r] * clamp(rr / target, 0.8, 1.25), 1e-4, pi))
        end
    end
    copyto!(b.DISP, disp); copyto!(b.ROT, rot)
    fill!(b.NACC, 0); fill!(b.NATT, 0)
    return b
end

# Download the coordinates of every replica as vectors of SVector, for sampling
function _positions(b::SBMCUDABatch{T}) where {T}
    Xh = Array(b.X)
    out = Vector{Vector{SVector{3,Float64}}}(undef, b.nrep)
    for r in 1:b.nrep
        v = Vector{SVector{3,Float64}}(undef, b.nb)
        for i in 1:b.nb
            k = 3 * ((r - 1) * b.nb + i)
            v[i] = SVector{3,Float64}(Xh[k-2], Xh[k-1], Xh[k])
        end
        out[r] = v
    end
    return out
end
