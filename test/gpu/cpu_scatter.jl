# One independent CPU ladder, same length as the GPU comparison. Run several of
# these with different seeds to measure the run-to-run scatter of the quantities
# that the CPU-vs-GPU comparison flagged.
using MolSimToolkit, PDBTools, LazyArtifacts, StaticArrays, Printf, Statistics
using MolSimToolkit.StructureBasedModels: temperature_ladder, exchange_ratio
seed = parse(Int, ARGS[1])
ats = read_pdb(PDBTools.test_file("1MJC_native.pdb"), "protein")
top = sbm_topology(ats; warn_chain_breaks=false)
xnat = [SVector{3,Float64}(position(at)) for at in ats if PDBTools.name(at) == "CA"]
lad = temperature_ladder(130.0, 210.0, 8)
remd = SBMReplicaExchange(top, xnat, lad; nexchange=10, seed=seed,
                          cosolvent=SBMCosolvent("urea"; concentration=2.0), parallel=false)
tr = simulate!(remd; nsweeps=132_000, nequil=12_000, nsample=50)
r = exchange_ratio(remd)
print("SEED $seed EXCH")
for i in 1:7; @printf(" %.4f", r[i]); end
print(" | Q")
for k in 1:8; @printf(" %.4f", mean(tr[k].contacts)); end
print(" | RG")
for k in 1:8; @printf(" %.4f", mean(tr[k].gyration)); end
print(" | E")
for k in 1:8; @printf(" %.3f", mean(tr[k].energy)); end
println()
