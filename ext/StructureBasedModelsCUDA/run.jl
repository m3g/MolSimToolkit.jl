#
# `simulate!` for a GPU batch, and the write-back into the CPU objects.
#
# The loop mirrors `simulate!(::SBMReplicaExchange)` sweep for sweep: blocks of
# `nexchange` sweeps, an exchange attempt after each block with alternating
# parity, adaptation of the move sizes over the first fifth of the
# equilibration, and a sample at every multiple of `save_positions`. The one addition
# is `resync!` before each exchange, which recomputes the running energy and the
# burial coordinates exactly from the coordinates.
#

function SBM.simulate!(
    b::SBMCUDABatch{T};
    nsweeps::Integer=10^4,
    nequil::Integer=0,
    save_positions::Integer=10,
    trajectory_file::Union{Nothing,AbstractString}=nothing,
    trajectory_files=nothing,
    adapt::Bool=nequil > 0,
    target_acceptance::Real=0.4,
    show_progress::Bool=false,
    resync_every::Integer=1,
) where {T}
    nex = max(1, b.nexchange)
    SBM._check_sampling(nsweeps, save_positions)
    save_positions % nex == 0 || throw(ArgumentError("""\n
        On the GPU a sample can only be taken at an exchange boundary, so
        `save_positions` ($save_positions) must be a multiple of `nexchange` ($nex).

    """))
    resync_every >= 1 || throw(ArgumentError("`resync_every` must be at least 1, got $resync_every."))
    samples = [[SBM.SBMSamples() for _ in r.replicas] for r in b.remds]
    # one stem per ladder: either given by the campaign entry point, which has
    # already tagged them with the titles, or derived here from a single name
    stems = if !isnothing(trajectory_files)
        collect(trajectory_files)
    elseif !isnothing(trajectory_file)
        [SBM._tagged_file(trajectory_file, SBM._ladder_tag(r, i)) for (i, r) in enumerate(b.remds)]
    else
        fill(nothing, length(b.remds))
    end
    files = [SBM._rung_files(stem, length(r.replicas)) for (stem, r) in zip(stems, b.remds)]
    # one topology for the whole batch, which is what makes a batch a batch
    writers = [[SBM._open_writer(f, b.top) for f in lad] for lad in files]
    progress = SBM.Progress(nequil + nsweeps;
        enabled=show_progress, desc="Running SBM REMD on the GPU: ")
    nadapt = max(1, nequil ÷ 20)
    iblock = 0

    # ---------------- equilibration ----------------
    iequil = 0
    while iequil < nequil
        n = min(nex, nequil - iequil)
        _sweeps!(b, n)
        iequil += n
        iblock += 1
        _before_exchange!(b, iblock, resync_every)
        _exchange!(b)
        if adapt && iequil % nadapt < n
            _adapt!(b, target_acceptance)
        end
        SBM.next!(progress, step=n)
    end
    if nequil > 0
        fill!(b.NACC, 0); fill!(b.NATT, 0)
        fill!(b.XNATT, 0); fill!(b.XNACC, 0)
    end

    # ---------------- production ----------------
    isweep = 0
    while isweep < nsweeps
        n = min(nex, nsweeps - isweep)
        _sweeps!(b, n)
        before = isweep
        isweep += n
        iblock += 1
        _before_exchange!(b, iblock, resync_every)
        _exchange!(b)
        if any(s -> s % save_positions == 0, (before+1):isweep)
            s = last(filter(s -> s % save_positions == 0, (before+1):isweep))
            _sample_all!(b, samples, writers, s)
        end
        SBM.next!(progress, step=n)
    end
    writeback!(b)
    foreach(w -> foreach(SBM._close_writer, w), writers)
    simulations = [
        [
            MolSimToolkit.Simulation{SBM.SBMReplicaExchangeType}(SBM.SBMTrajectory(r, s))
            for (r, s) in zip(remd.replicas, lad)
        ]
        for (remd, lad) in zip(b.remds, samples)
    ]
    for (lad, lad_files) in zip(simulations, files), (simulation, file) in zip(lad, lad_files)
        isnothing(file) || MolSimToolkit._save_trajectory_metadata(simulation, file)
    end
    return simulations
end

#
# What the exchange criterion is evaluated on. With `resync_every == 1` (the
# default) every exchange sees an energy recomputed exactly from the
# coordinates. With a larger value the intervening exchanges use the energy the
# kernel has been accumulating, which drifts, but only by about 1e-4 kJ/mol over
# an exchange interval in Float32 -- four orders of magnitude below kT.
#
function _before_exchange!(b::SBMCUDABatch, iblock::Integer, resync_every::Integer)
    if iblock % resync_every == 0
        SBM.resync!(b)
    else
        b.ETOT .= Float64.(b.ENE)
    end
    return b
end

# One sample of every replica: the coordinates come down from the device, which
# is all a sample is. The observables are recomputed from them on the CPU, by
# the same functions a run made on the CPU is read with, so there is only one
# implementation of the energy, of Q and of Rg to trust.
function _sample_all!(b::SBMCUDABatch, samples, writers, isweep::Integer)
    xs = _positions(b)
    for l in 1:b.nlad, k in 1:b.nrepl
        r = (l - 1) * b.nrepl + k
        SBM._sample!(samples[l][k], isweep, xs[r])
        SBM._write_sample!(writers[l][k], xs[r])
    end
    return samples
end

"""
    writeback!(batch)

Copies the state of every replica of a GPU `batch` back into the
`SBMSimulation` objects it was built from: coordinates, adapted move sizes,
acceptance statistics and exchange statistics. The cosolvent state and the
running energy are recomputed on the CPU from the coordinates, so the objects
are left exactly as a CPU run of the same length would have left them, and
[`write_checkpoint`](@ref) can be called on them.

[`simulate!`](@ref) calls this on return.

"""
function writeback!(b::SBMCUDABatch{T}) where {T}
    xs = _positions(b)
    acc = Array(b.NACC); att = Array(b.NATT)
    disp = Array(b.DISP); rot = Array(b.ROT)
    xnatt = Array(b.XNATT); xnacc = Array(b.XNACC); walk = Array(b.WALK)
    for (l, remd) in enumerate(b.remds)
        for (k, s) in enumerate(remd.replicas)
            r = (l - 1) * b.nrepl + k
            copyto!(s.x, xs[r])
            s.displacement = Float64(disp[r])
            s.rotation = Float64(rot[r])
            for t in 1:3
                s.naccepted[t] = Int(acc[3*(r-1)+t])
                s.nattempts[t] = Int(att[3*(r-1)+t])
            end
            if s.cosolvent !== nothing
                c = s.cosolvent
                SBM.burial!(c.nbb, c.nsc, c.cb, s.x, c.acc)
                c.energy = SBM._cosolvent_energy(c)
            end
            s.energy = SBM.total_energy(s)
        end
        # which walker sits at each rung, so that `replica_path` and
        # `occupancy` work for a batched run too. The history gains one row per
        # write-back, not one per exchange attempt as on the CPU: the walkers
        # live on the device between write-backs, and copying them back at
        # every attempt would cost a transfer per attempt.
        for i in 1:b.nrepl
            remd.walker[i] = Int(walk[(l-1)*b.nrepl+i])
        end
        push!(remd.exchange_history, copy(remd.walker))
        # exchange statistics are stored at the index of the lower replica of
        # each pair, which is how `SBMReplicaExchange` keeps them too
        for i in 1:(b.nrepl-1)
            r = (l - 1) * b.nrepl + i
            remd.nattempts[i] = Int(xnatt[r])
            remd.naccepted[i] = Int(xnacc[r])
        end
    end
    return b
end

"""
    upload!(batch)

The inverse of [`writeback!`](@ref): re-reads the coordinates and the move sizes
of the CPU `SBMSimulation` objects into the device arrays, and resyncs. Use it
after restoring a checkpoint, or after changing the state on the host.

"""
function upload!(b::SBMCUDABatch{T}) where {T}
    Xh = Array(b.X)
    disp = Array(b.DISP); rot = Array(b.ROT)
    for (l, remd) in enumerate(b.remds), (k, s) in enumerate(remd.replicas)
        r = (l - 1) * b.nrepl + k
        for i in 1:b.nb
            kk = 3 * ((r - 1) * b.nb + i)
            Xh[kk-2] = T(s.x[i][1]); Xh[kk-1] = T(s.x[i][2]); Xh[kk] = T(s.x[i][3])
        end
        disp[r] = T(s.displacement)
        rot[r] = T(s.rotation)
    end
    copyto!(b.X, Xh); copyto!(b.DISP, disp); copyto!(b.ROT, rot)
    SBM.resync!(b)
    return b
end

"""
    total_energies(batch)

The exact total energy, in kJ/mol and in `Float64`, of every replica of a GPU
`batch`, in the order `(ladder, replica)`. Recomputed from the coordinates by
[`resync!`](@ref), not accumulated, so it is the right thing to compare against
the CPU.

"""
function total_energies(b::SBMCUDABatch)
    SBM.resync!(b)
    e = Array(b.ETOT)
    return [e[(l-1)*b.nrepl+k] for l in 1:b.nlad, k in 1:b.nrepl]
end

"""
    acceptance_ratios(batch)

Fraction of accepted moves of each replica of a GPU `batch`, per move type, as a
vector of named tuples in the order `(ladder, replica)`.

"""
function acceptance_ratios(b::SBMCUDABatch)
    acc = Array(b.NACC); att = Array(b.NATT)
    f(a, n) = n == 0 ? NaN : a / n
    return [(
        displacement=f(acc[3*(r-1)+1], att[3*(r-1)+1]),
        crankshaft=f(acc[3*(r-1)+2], att[3*(r-1)+2]),
        pivot=f(acc[3*(r-1)+3], att[3*(r-1)+3]),
    ) for r in 1:b.nrep]
end

"""
    running_energies(batch)

The total energy of every replica as the Monte-Carlo kernel has been
*accumulating* it, by adding the energy change of each accepted move, without
recomputing anything. Compared against [`total_energies`](@ref), which
recomputes from the coordinates, this is the sharpest available check of the
incremental machinery: a single wrong `ΔE` in any move shows up as a mismatch
that never heals.

Note that [`resync!`](@ref) overwrites it with the exact value, so read it
before resyncing.

"""
running_energies(b::SBMCUDABatch) = Float64.(Array(b.ENE))

"""
    sweeps!(batch, n)

Advances every replica of a GPU `batch` by `n` Monte-Carlo sweeps, with no
exchange attempt, no resync and no sampling. Exposed for testing and for
callers that drive the schedule themselves; ordinary runs should use
[`simulate!`](@ref).

"""
sweeps!(b::SBMCUDABatch, n::Integer) = _sweeps!(b, n)

"""
    exchange_decide!(batch, parity)

Runs only the decision half of the exchange step: fills the batch's swap flags
from the current `BETA` and `ETOT`, and returns them as a host vector, without
moving any configuration. A flag set at index `i` means the pair `(i, i+1)` was
accepted.

Exposed for testing: with the energies and temperatures set by hand, the
empirical acceptance of this kernel can be compared against `min(1, exp(Δ))`
directly, independently of whether a simulation has converged.

"""
function exchange_decide!(b::SBMCUDABatch, parity::Integer)
    fill!(b.FLAG, Int32(0))
    CUDA.@cuda threads = 1 blocks = b.nlad _kernel_exchange_decide!(
        b.BETA, b.ETOT, b.RNG2, b.FLAG, b.XNATT, b.XNACC, b.WALK,
        Int32(b.nrepl), Int32(parity % 2),
    )
    return Array(b.FLAG)
end

"""
    set_energies!(batch, e)

Overwrites the exact energies of every replica of a GPU `batch` with `e`, in the
order `(ladder, replica)`. For testing the exchange step only: the next
[`resync!`](@ref) recomputes them from the coordinates.

"""
function set_energies!(b::SBMCUDABatch, e::AbstractVector)
    length(e) == b.nrep || throw(ArgumentError("expected $(b.nrep) energies, got $(length(e))"))
    copyto!(b.ETOT, Float64.(e))
    return b
end
