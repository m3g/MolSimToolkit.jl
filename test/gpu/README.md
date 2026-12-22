# GPU validation

`validate.jl` checks the batched GPU sampler (`ext/StructureBasedModelsCUDA/`)
against the CPU implementation. It is **not** part of `Pkg.test()`: CUDA.jl is a
weak dependency and most CI machines have no device.

```
julia --project=test/gpu -e 'using Pkg; Pkg.develop(path="."); Pkg.instantiate()'
julia --project=test/gpu -t 8 test/gpu/validate.jl
```

Six checks, in increasing strength:

1. **total energy** against `total_energy`, for four cosolvent conditions and
   four configurations. Validates every bonded term, the 12-10 contacts, the
   non-native repulsion and its exclusion mask, the virtual Cβ, both burial
   coordinates, the accessibility map and the glycine special case.
2. **accumulated move deltas** against an exact recomputation. A single wrong
   `ΔE` in `_boundary` or `_burial_delta` never heals, so this pins the
   incremental machinery down hard.
3. **the exchange kernel** against `min(1, exp(Δ))`, with the energies set by
   hand. Independent of whether any simulation has converged.
4. **ensemble averages** of a full replica-exchange run against a CPU run.
5. **single against double precision.**
6. **the campaign entry point**, `simulate!(remds; gpu=true)`: the seeds, the
   files written and the state left in the CPU objects.

Last run on an RTX 4060 Ti / i9-14900KF: **206 passed, 0 failed**, 15m52s.

| check | result |
|---|---|
| total energy vs CPU | worst relative difference **1.7e-15** |
| accumulated vs exact, Float64 | 1.3e-11 kJ/mol per exchange interval (1.4e-15 per move) |
| accumulated vs exact, Float32 | 3.9e-03 kJ/mol per exchange interval (7.1e-07 per move) |
| exchange law, 24 points | worst **z = 2.05** |
| ensemble vs CPU (E, Q, Rg x 6 T) | all **z < 2.5** |
| Float32 vs Float64 | ΔQ < 0.005, ΔRg < 0.012 Å, ΔE < 1.5 kJ/mol |

## Why checks 4 and 5 use a 130-152 K ladder

Across the folding transition this model's observables are bimodal and converge
far too slowly to test an implementation against. `cpu_scatter.jl` measures
this directly: eight **independent CPU ladders**, 132,000 sweeps each, over
130-210 K.

| T (K) | ⟨Q⟩ CPU min | CPU max | CPU sd | ⟨Rg⟩ CPU sd (Å) | exchange acc. sd |
|------:|------:|------:|------:|------:|------:|
| 130.0 | 0.9253 | 0.9281 | 0.0009 | 0.003 | 0.006 |
| 149.1 | 0.8598 | 0.8649 | 0.0020 | 0.006 | 0.135 |
| **159.7** | **0.1809** | **0.8078** | **0.2046** | **2.99** | **0.169** |
| **171.0** | 0.1011 | 0.2541 | 0.0496 | 0.879 | 0.050 |
| 210.0 | 0.0656 | 0.0679 | 0.0007 | 0.088 | - |

At 159.7 K, ⟨Q⟩ ranges from 0.18 to 0.81 and ⟨Rg⟩ over 9 Å *between runs of the
same CPU code*. Every GPU value -- all 23 quantities, both precisions -- falls
inside the range spanned by those eight CPU ladders. A CPU-GPU comparison there
measures the sampling problem, not the implementation, so the asserted
comparison uses a ladder inside the folded basin, where the CPU reproduces
itself to ~0.001 in Q.

(This is independent confirmation of the convergence diagnosis recorded in
`sbm_osmolytes/RECOVERY.md`: the 130-210 K ladder has an acceptance collapse at
the transition that no amount of sampling at this ladder spacing will fix.)

## Other scripts

- `bench.jl` -- throughput: block size, replica count and precision scans.
- `cpu_scatter.jl` -- one independent CPU ladder; run several seeds in parallel
  to reproduce the table above.
