using CUDA, MolSimToolkit, PDBTools, LazyArtifacts, StaticArrays, Printf
using MolSimToolkit.StructureBasedModels: temperature_ladder, natoms
const EXT = Base.get_extension(MolSimToolkit, :StructureBasedModelsCUDA)
ats = read_pdb(PDBTools.test_file("1MJC_native.pdb"), "protein")
top = sbm_topology(ats; warn_chain_breaks=false)
xnat = [SVector{3,Float64}(position(at)) for at in ats if PDBTools.name(at) == "CA"]
cos = SBMCosolvent("urea"; concentration=2.0)

function bench(prec, nlad, nrepl; nthreads=32, nsw=20, reps=5)
    remds = [SBMReplicaExchange(top, xnat, temperature_ladder(130.0, 210.0, nrepl);
                                nexchange=10, seed=i, cosolvent=cos) for i in 1:nlad]
    b = sbm_gpu_batch(remds; precision=prec, threads_per_block=nthreads)
    EXT.sweeps!(b, 1); CUDA.synchronize()           # warm-up / compile
    t0 = time(); for _ in 1:reps; EXT.sweeps!(b, nsw); end; CUDA.synchronize()
    tsw = (time() - t0) / reps / nsw
    MolSimToolkit.StructureBasedModels.resync!(b); CUDA.synchronize()
    t0 = time(); for _ in 1:20; MolSimToolkit.StructureBasedModels.resync!(b); end; CUDA.synchronize()
    tre = (time() - t0) / 20
    nrep = nlad * nrepl
    @printf("%-8s %4d lad x %2d = %5d blk, %3d thr : %9.1f us/sweep(all) %8.3f us/replica-sweep  resync %7.1f us\n",
            prec, nlad, nrepl, nrep, nthreads, 1e6*tsw, 1e6*tsw/nrep, 1e6*tre)
    return tsw, tre, nrep
end

println("=== extension kernel throughput, 69 beads, urea 2 M ===")
for nt in (32, 64, 128); bench(Float32, 30, 16; nthreads=nt); end
println()
for (nl, nr) in ((1,8),(8,8),(30,16),(60,16),(120,16)); bench(Float32, nl, nr); end
println()
for (nl, nr) in ((1,8),(8,8),(30,16)); bench(Float64, nl, nr; nsw=5, reps=3); end
