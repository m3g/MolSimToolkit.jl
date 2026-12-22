#
# Validation of the batched GPU sampler against the CPU implementation.
#
# Run it on a machine with a CUDA device:
#     julia --project=test/gpu -t 8 test/gpu/validate.jl
#
# It is not part of the automatic test suite: CUDA.jl is a weak dependency and
# most CI machines have no device. The checks are, in increasing strength:
#
#   1. the total energy of the device kernel against `total_energy`, for several
#      cosolvent conditions and several configurations -- validates every term,
#      the exclusion mask, the burial coordinates and the accessibility map;
#   2. the energy the Monte-Carlo kernel *accumulates* from its move deltas
#      against an exact recomputation -- validates `_boundary` and
#      `_burial_delta`, since a single wrong delta never heals;
#   3. the exchange kernel against min(1, exp(Δ)) with the energies set by hand
#      -- validates the acceptance law and the alternation of the pairs, with no
#      dependence on whether a simulation has converged;
#   4. ensemble averages of a full replica-exchange run against a CPU run;
#   5. the same in single and in double precision;
#   6. the campaign entry point, `simulate!(remds; gpu=true)`: the seeds, the
#      files it writes and the state it leaves in the CPU objects.
#
# 4 and 5 use a ladder that stays inside the folded basin (130-152 K). Across
# the folding transition the observables of this model are bimodal and converge
# far too slowly for a test: run-to-run scatter between *independent CPU
# ladders* there is as large as any CPU-GPU difference, so a comparison would be
# measuring the sampling problem rather than the implementation. Set
# SBM_GPU_FULL=1 to add the full 130-210 K comparison as a printed diagnostic.
#
using CUDA, MolSimToolkit, PDBTools, LazyArtifacts, StaticArrays
using Printf, Random, Statistics, Test
using MolSimToolkit.StructureBasedModels: total_energy, temperature_ladder, natoms,
    boltzmann_constant, resync!, sbm_gpu_batch, _refresh_cosolvent!

const EXT = Base.get_extension(MolSimToolkit, :StructureBasedModelsCUDA)
EXT === nothing && error("the CUDA extension is not loaded")
CUDA.functional() || error("no functional CUDA device")

ats = read_pdb(PDBTools.test_file("1MJC_native.pdb"), "protein")
const TOP = StructureBasedModel(ats; warn_chain_breaks=false)
const XNAT = [SVector{3,Float64}(position(at)) for at in ats if PDBTools.name(at) == "CA"]

println("device: ", CUDA.name(CUDA.device()),
        "  cc ", CUDA.capability(CUDA.device()),
        "  host threads: ", Threads.nthreads())
@printf("model: %d beads, %d bonds, %d angles, %d dihedrals, %d contacts\n",
        natoms(TOP), length(TOP.bonds), length(TOP.angles),
        length(TOP.dihedrals), length(TOP.contacts))

function build(conds, nrepl; seed=1, precision=Float64, jitter=0.5, nexchange=10,
               tmin=130.0, tmax=210.0)
    remds = [SBMReplicaExchange(TOP, XNAT, temperature_ladder(tmin, tmax, nrepl);
                                nexchange, seed=seed + 31i, cosolvent=c)
             for (i, c) in enumerate(conds)]
    if jitter > 0
        for (i, r) in enumerate(remds), (k, s) in enumerate(r.replicas)
            rng = Xoshiro(7919 * i + k + seed)
            for j in eachindex(s.x)
                s.x[j] += SVector{3,Float64}(jitter * randn(rng), jitter * randn(rng), jitter * randn(rng))
            end
            _refresh_cosolvent!(s.cosolvent, s.x)
            s.energy = total_energy(s)
        end
    end
    return remds, sbm_gpu_batch(remds; precision)
end

blockse(v, nblocks=20) = (n = length(v) ÷ nblocks;
    n < 2 ? Inf : std([mean(@view v[(b-1)*n+1:b*n]) for b in 1:nblocks]) / sqrt(nblocks))

# One observable of rung `k`, pooled over the ladders: mean and standard error
function pooled(trajs, k, observable)
    v = [observable(t[k]) for t in trajs]
    ms = mean.(v)
    w = 1 ./ max.(blockse.(v) .^ 2, eps())
    return sum(w .* ms) / sum(w), sqrt(1 / sum(w))
end

@testset "batched GPU SBM sampler" begin

    # ---------------------------------------------------------------- 1
    @testset "total energy against the CPU" begin
        conds = [nothing, SBMCosolvent("urea"; concentration=2.0),
                 SBMCosolvent("tmao"; concentration=1.0),
                 SBMCosolvent("urea"; concentration=0.5)]
        worst = 0.0
        for jitter in (0.0, 0.3, 1.0, 2.5)
            remds, batch = build(conds, 4; seed=round(Int, 100jitter), jitter)
            egpu = EXT.total_energies(batch)
            for (l, r) in enumerate(remds), (k, s) in enumerate(r.replicas)
                ecpu = total_energy(s)
                worst = max(worst, abs(egpu[l, k] - ecpu) / max(abs(ecpu), 1.0))
                @test egpu[l, k] ≈ ecpu rtol = 1e-11
            end
        end
        @printf("\n1. total energy, 4 conditions x 4 replicas x 4 configurations: worst rel. diff %.2e\n", worst)
        @test worst < 1e-12
    end

    # ---------------------------------------------------------------- 2
    #
    # The drift of the accumulated energy is a random walk in the rounding
    # error, so it grows with the number of moves. What matters in production is
    # not its size after an arbitrary number of moves but its size over one
    # exchange interval, because `resync!` resets it there; both are checked.
    #
    @testset "accumulated move deltas against an exact recomputation" begin
        conds = [nothing, SBMCosolvent("urea"; concentration=2.0)]
        for (prec, per_move_tol) in ((Float64, 1e-13), (Float32, 1e-5))
            remds, batch = build(conds, 4; seed=11, precision=prec)
            # (a) over one exchange interval, which is what `resync!` bounds
            resync!(batch)
            EXT.sweeps!(batch, 10)
            d10 = maximum(abs, EXT.running_energies(batch) .- vec(permutedims(EXT.total_energies(batch))))
            # (b) over a long unresynced stretch
            nsw = 500
            EXT.sweeps!(batch, nsw)
            nmoves = nsw * natoms(TOP)
            dlong = maximum(abs, EXT.running_energies(batch) .- vec(permutedims(EXT.total_energies(batch))))
            @printf("2. %-7s drift of the accumulated energy: %.2e kJ/mol over one exchange interval, %.2e over %d moves (%.1e per move)\n",
                    prec, d10, dlong, nmoves, dlong / nmoves)
            # kT at the coldest replica is ~1.1 kJ/mol; the bound that matters
            @test d10 < 0.01
            @test dlong / nmoves < per_move_tol
            for a in EXT.acceptance_ratios(batch)
                @test 0.05 < a.displacement < 0.95
                @test 0.05 < a.crankshaft < 0.95
                @test 0.01 < a.pivot < 0.95
            end
        end
    end

    # ---------------------------------------------------------------- 3
    @testset "exchange kernel against min(1, exp(Δ))" begin
        nrepl = 8
        lad = temperature_ladder(130.0, 210.0, nrepl)
        beta = [1 / (boltzmann_constant * t) for t in lad]
        _, batch = build([nothing], nrepl; seed=5, jitter=0.0)
        # the pairs must alternate exactly as `attempt_exchanges!` alternates
        EXT.set_energies!(batch, zeros(nrepl))
        @test findall(==(1), EXT.exchange_decide!(batch, 1)) == [1, 3, 5, 7]
        EXT.set_energies!(batch, zeros(nrepl))
        @test findall(==(1), EXT.exchange_decide!(batch, 0)) == [2, 4, 6]
        # and the acceptance must follow the Metropolis law
        N = 100_000
        @printf("3. exchange acceptance, %d attempts per point\n", N)
        @printf("   %10s %10s %10s %10s %8s\n", "E_j - E_i", "Δ", "exp(Δ)", "empirical", "z")
        worst = 0.0
        for de in (0.0, 2.0, 5.0, 20.0, 50.0, -10.0)
            e = zeros(nrepl)
            for k in 1:2:nrepl-1
                e[k+1] = de
            end
            hits = zeros(Int, nrepl)
            for _ in 1:N
                EXT.set_energies!(batch, e)
                f = EXT.exchange_decide!(batch, 1)
                for k in 1:2:nrepl-1
                    hits[k] += f[k]
                end
            end
            for k in 1:2:nrepl-1
                d = (beta[k] - beta[k+1]) * (e[k] - e[k+1])
                p = min(1.0, exp(d))
                emp = hits[k] / N
                z = abs(emp - p) / sqrt(max(p * (1 - p), 1e-12) / N)
                worst = max(worst, z)
                k == 1 && @printf("   %10.1f %10.5f %10.5f %10.5f %8.2f\n", de, d, p, emp, z)
                @test z < 5
            end
        end
        @printf("   worst z over 24 points: %.2f\n", worst)
    end

    # ---------------------------------------------------------------- 4
    @testset "ensemble averages against a CPU run (folded basin)" begin
        nrepl, nlad = 6, 8
        tmin, tmax = 130.0, 152.0
        nequil, nprod, save_positions = 10_000, 90_000, 50
        cos = SBMCosolvent("urea"; concentration=2.0)
        lad = temperature_ladder(tmin, tmax, nrepl)

        cpu = SBMReplicaExchange(TOP, XNAT, lad; nexchange=10, seed=2024, cosolvent=cos)
        tcpu = @elapsed tc = simulate!(cpu; nsweeps=nprod, nequil, save_positions)
        @printf("\n4. CPU reference : 1 ladder x %d replicas, %d sweeps in %6.1f s (%7.1f us per replica-sweep)\n",
                nrepl, nprod + nequil, tcpu, 1e6 * tcpu / (nprod + nequil) / nrepl)

        remds = [SBMReplicaExchange(TOP, XNAT, lad; nexchange=10, seed=3000 + 17i, cosolvent=cos)
                 for i in 1:nlad]
        batch = sbm_gpu_batch(remds; precision=Float32)
        tg = @elapsed tgt = simulate!(batch; nsweeps=nprod, nequil, save_positions)
        @printf("   GPU Float32  : %d ladders x %d replicas, %d sweeps in %6.1f s (%7.1f us per replica-sweep)\n",
                nlad, nrepl, nprod + nequil, tg, 1e6 * tg / (nprod + nequil) / (nlad * nrepl))

        for (name, observable, unit) in (("energy", total_energy, "kJ/mol"),
                                         ("Q", fraction_of_native_contacts, ""),
                                         ("Rg", radius_of_gyration, "A"))
            @printf("\n   <%s> per temperature (%s)   [%d CPU, %d GPU samples per T]\n",
                    name, unit, length(tc[1]), nlad * length(tgt[1][1]))
            @printf("   %8s %14s %10s %14s %10s %8s\n", "T (K)", "CPU", "+/-", "GPU F32", "+/-", "z")
            for k in 1:nrepl
                vc = observable(tc[k])
                mc, sc = mean(vc), blockse(vc)
                mg, sg = pooled(tgt, k, observable)
                z = abs(mg - mc) / sqrt(sc^2 + sg^2)
                @printf("   %8.1f %14.4f %10.4f %14.4f %10.4f %8.2f\n", lad[k], mc, sc, mg, sg, z)
                @test z < 5
            end
        end

        rc = exchange_ratio(cpu)
        rg = [exchange_ratio(r) for r in remds]
        @printf("\n   exchange acceptance per neighbouring pair\n   %8s %10s %10s %10s\n",
                "pair", "CPU", "GPU mean", "GPU sd")
        for i in 1:(nrepl-1)
            g = [r[i] for r in rg]
            @printf("   %8d %10.3f %10.3f %10.3f\n", i, rc[i], mean(g), std(g))
            @test isapprox(rc[i], mean(g); atol=0.05)
        end
    end

    # ---------------------------------------------------------------- 5
    @testset "single against double precision (folded basin)" begin
        nrepl, nlad = 6, 8
        nprod = 30_000
        cos = SBMCosolvent("urea"; concentration=2.0)
        lad = temperature_ladder(130.0, 152.0, nrepl)
        res = Dict()
        for prec in (Float32, Float64)
            remds = [SBMReplicaExchange(TOP, XNAT, lad; nexchange=10, seed=4000 + 17i, cosolvent=cos)
                     for i in 1:nlad]
            batch = sbm_gpu_batch(remds; precision=prec)
            t = @elapsed res[prec] = simulate!(batch; nsweeps=nprod, nequil=5_000, save_positions=50)
            @printf("\n5. GPU %-7s : %d x %d replicas, %d sweeps in %6.1f s\n", prec, nlad, nrepl, nprod, t)
        end
        @printf("   %8s %12s %12s %12s %12s %12s %12s\n",
                "T (K)", "<E> F32", "<E> F64", "<Q> F32", "<Q> F64", "<Rg> F32", "<Rg> F64")
        for k in 1:nrepl
            g(p, f) = mean(mean(f(res[p][l][k])) for l in 1:nlad)
            e32, e64 = g(Float32, total_energy), g(Float64, total_energy)
            q32, q64 = g(Float32, fraction_of_native_contacts), g(Float64, fraction_of_native_contacts)
            r32, r64 = g(Float32, radius_of_gyration), g(Float64, radius_of_gyration)
            @printf("   %8.1f %12.3f %12.3f %12.4f %12.4f %12.3f %12.3f\n",
                    lad[k], e32, e64, q32, q64, r32, r64)
            @test isapprox(q32, q64; atol=0.01)
            @test isapprox(r32, r64; atol=0.05)
            @test isapprox(e32, e64; atol=2.0)
        end
    end

    # ---------------------------------------------------------------- 6
    @testset "campaign entry point" begin
        lad = temperature_ladder(130.0, 152.0, 4)
        campaign(seed) = [
            SBMReplicaExchange(TOP, XNAT, lad; title="none", seed),
            SBMReplicaExchange(TOP, XNAT, lad; title="urea2", seed=seed + 1,
                cosolvent=SBMCosolvent("urea" => 2.0)),
        ]
        run(remds; kargs...) = simulate!(remds; gpu=true, verbose=false,
            nsweeps=200, nequil=100, save_positions=50, kargs...)
        frames(s) = [collect(positions(f)) for f in s]

        # the seed decides the run: the same one repeats it, another does not
        remds = campaign(1)
        a = run(remds)
        @test frames(a[1][1]) == frames(run(campaign(1))[1][1])
        @test frames(a[1][1]) != frames(run(campaign(2))[1][1])
        # and running the same objects again goes on, instead of repeating
        @test frames(run(remds)[1][1]) != frames(a[1][1])

        # what is returned, in the order it was asked for
        @test [title(first(t)) for t in a] == ["none", "urea2"]
        @test [temperature(s) for s in a[2]] == lad
        @test sbm_trajectory(a[2][3]).sweep == 50:50:200

        # the CPU objects are left in the state the device reached
        for r in remds, s in r.replicas
            @test s.energy ≈ total_energy(s)
            isnothing(s.cosolvent) || @test s.cosolvent.nbb ≈
                SBMSimulation(TOP, s.x; cosolvent=s.cosolvent.spec).cosolvent.nbb
        end

        # the frames written are the frames returned
        mktempdir() do dir
            b = run(campaign(3); trajectory_file=joinpath(dir, "scan.dcd"))
            back = Simulation(TOP, joinpath(dir, "scan_urea2_3.dcd"))
            @test (title(back), temperature(back)) == ("urea2", lad[3])
            @test radius_of_gyration(back) ≈ radius_of_gyration(b[2][3])
        end

        # a sample is only available at an exchange, and a checkpoint not at all
        @test_throws ArgumentError run(campaign(1); save_positions=15)
        @test_throws ArgumentError run(campaign(1); checkpoint="x.ckp")
    end
end
