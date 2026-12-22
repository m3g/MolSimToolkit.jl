```@meta
CollapsedDocStrings = true
```

# [Structure-based models](@id structure_based_models)

!!! warning
    This is an experimental feature. Breaking changes may occur without
    a breaking package release.

Structure-based (Gō-like) models encode the native structure of a protein in the
minima of its potential energy, and are the standard tool to study the
thermodynamics of folding at a coarse-grained resolution. This module builds
such a model from a native structure, samples it by Monte Carlo (optionally with
replica exchange), and adds the effect of osmolytes through a coarse-grained
approximation to the Tanford transfer model.

The functional form is the one of
[SMOG](https://smog-server.org) for a Cα model, so that topologies can be read
from, and written to, SMOG/GROMACS files:

| term | energy |
|:--|:--|
| bonds | ``\frac{k_b}{2}(r-r_0)^2`` |
| angles | ``\frac{k_\theta}{2}(\theta-\theta_0)^2`` |
| dihedrals | ``k_\phi\left[1-\cos(n(\phi-\phi_0))\right]``, with ``n=1`` and ``n=3`` |
| native contacts | ``\epsilon\left[5\left(\frac{\sigma}{r}\right)^{12}-6\left(\frac{\sigma}{r}\right)^{10}\right]`` |
| non-native repulsion | ``\epsilon_{nc}\left(\frac{\sigma_{nc}}{r}\right)^{12}`` |

!!! note "Units"
    Lengths are in Å, energies in kJ/mol and angles in radians (the GROMACS
    files, which use nm and degrees, are converted on reading and writing). The
    SMOG convention of ``\epsilon = 1`` kJ/mol for the native contacts is kept,
    so the reduced temperatures of the structure-based model literature are
    recovered with the Boltzmann constant in kJ/mol/K.

```@docs
MolSimToolkit.StructureBasedModels
```

## Building a model

```@docs
StructureBasedModel
native_contacts
```

The topology is built from a native structure, with the native contacts
determined by default with the shadow map, as SMOG 2 does:

```@example sbm
using MolSimToolkit, PDBTools, LazyArtifacts
atoms = read_pdb(PDBTools.test_file("1MJC_native.pdb"), "protein")
top = StructureBasedModel(atoms)
```

In the native structure every bonded term sits at its minimum and every contact
at the bottom of its well, so the energy is minus the number of contacts, except
for the small non-native repulsion:

```@example sbm
using MolSimToolkit.StructureBasedModels: energy_components
x = [ position(at) for at in atoms if name(at) == "CA" ]
energy_components(top, x)
```

```@docs
fraction_of_native_contacts(::StructureBasedModel, ::AbstractVector)
radius_of_gyration(::AbstractVector)
```

The energy of a configuration, and its decomposition into the bonded, contact
and repulsive terms, are computed internally during a simulation; they are
reachable for a one-off calculation, and are documented in
[Internals](@ref sbm_internals).

## Monte-Carlo simulation

Sampling is done by Metropolis Monte Carlo, with three moves: the displacement
of a single bead, the crankshaft rotation of a short internal segment, and the
pivot rotation of a terminal segment. The crankshaft rotation preserves every
bond length exactly, and is the efficient move of a model with stiff bonds; the
single-bead displacements are the only moves that change the bond lengths, and
are needed for ergodicity.

!!! note "What a step is"
    The length of every run is given in steps (`nsteps`), and so are `nequil`,
    `save_positions`, `nexchange` and `checkpoint_every`. What one step is depends
    on the sampler:

    | sampler | one step |
    |:--|:--|
    | [`SBMSimulation`](@ref) (Monte Carlo) | ``N`` attempted moves, for a model of ``N`` beads |
    | [`SBMDynamics`](@ref) (Langevin) | one time step `dt` |
    | [`SBMReplicaExchange`](@ref) | one step, as above, of *every* replica |

    A Monte-Carlo step is therefore not a single move: `nsteps=1000` for a protein
    of 69 beads attempts 69000 moves, so that each bead is given one attempt per
    step on average, whatever the size of the protein. This is what the
    Monte-Carlo literature calls a *sweep*. Nor is a step an exchange: with
    `nsteps=1000` and `nexchange=10`, a ladder makes 100 rounds of exchange
    attempts.

The energy difference of a move is computed only from the terms that cross the
boundary of the moved set, at a cost of ``O(N)`` instead of ``O(N^2)`` per move,
so that a step of displacement and crankshaft moves costs ``O(N^2)``. A pivot
move rotates half of the chain and therefore costs ``O(N^2)`` by itself: for
models of more than a few hundred beads, lower its probability (see
[`SBMSimulation`](@ref)).

The non-native repulsion is evaluated over all pairs by default (`cutoff=Inf`).
Nothing picks a method by system size: a finite `cutoff` is what switches the
evaluation to [CellListMap](https://m3g.github.io/CellListMap.jl), and it has to
be asked for. Measured on one core, for a full energy evaluation at a 10 Å
cutoff — already far outside a repulsion worth 2·10⁻⁴ kJ/mol at 8 Å:

| system | beads | all pairs | cell lists |
|:--|--:|--:|--:|
| 1MJC | 69 | 24 μs | 50 μs |
| 2BU4 | 104 | 47 μs | 58 μs |
| 2SNS | 141 | 86 μs | 71 μs |
| 1OT8 | 204 | 172 μs | 101 μs |
| lattice | 500 | 993 μs | 190 μs |
| lattice | 2000 | 15.0 ms | 578 μs |
| lattice | 10000 | 375 ms | 2.91 ms |

The first four are folded proteins; the rest are compact chains on a cubic
lattice at the density of a folded Cα trace. The crossover is near 120 beads,
and it barely moves with the cutoff — between 8 and 12 Å it stays between 113
and 141 beads. All-pairs is therefore the right default only for small models:
from a couple of hundred beads up, a cutoff is worth setting.

On a GPU the choice does not exist. The CUDA kernels always enumerate every
pair, and a `cutoff` there spares the energy evaluation but not the
enumeration — see [Running on a GPU](@ref).

```@docs
SBMSimulation
simulate!(::SBMSimulation)
acceptance_ratio
```

`simulate!` returns a [`Simulation`](@ref): the same object the rest of the
package reads a trajectory from, with the sampled configurations as its frames.
What was computed from them is not stored -- see
[Reading a run](@ref sbm_reading) below.

```@example sbm
sim = SBMSimulation(top, x; temperature=150.0, seed=1)
trajectory = simulate!(sim; nsteps=2000, nequil=500)
```

## Replica exchange

The folding transition of a structure-based model is sharp, and a single
temperature samples either the folded or the unfolded state but rarely both.
Replica exchange runs one simulation at each temperature of a ladder and
periodically exchanges their configurations.

```@docs
SBMReplicaExchange
simulate!(::SBMReplicaExchange)
simulate!(::AbstractVector{<:SBMReplicaExchange})
```

```@example sbm
remd = SBMReplicaExchange(top, x, 150, 230, 6; seed=1)
trajectories = simulate!(remd; nsteps=2000, nequil=500)
[ (temperature(t), mean(fraction_of_native_contacts(t))) for t in trajectories ]
```

The replicas run in parallel if Julia is started with several threads. Pass
`sampler=SBMDynamics` to run the ladder with Langevin dynamics instead of Monte
Carlo; the configurations are exchanged in either case, while each replica keeps
its own fixed temperature.

```@example sbm
remd = SBMReplicaExchange(top, x, 150, 230, 4;
    sampler=SBMDynamics, nexchange=200, seed=1)
trajectories = simulate!(remd; nsteps=20000, nequil=2000, save_positions=1000)
[ (temperature(t), mean(fraction_of_native_contacts(t))) for t in trajectories ]
```

### Did the ladder mix?

A replica-exchange run is only worth the temperatures it actually connects, and
the acceptance ratio alone does not say whether it connected them: a ladder can
accept half of its attempts between every neighbouring pair and still leave a
walker stuck at one end, if the exchanges that are accepted keep undoing each
other. Four functions answer the question from different sides.

```@docs
exchange_ratio
replica_path
occupancy_matrix
exchange_matrix
```

[`exchange_ratio`](@ref) is the first thing to look at and the weakest
evidence: one number per neighbouring pair, which should be roughly uniform and
neither near zero (rungs too far apart) nor near one (rungs so close that the
ladder wastes replicas). [`replica_path`](@ref) is the strong evidence — the
rung a given walker sat at after each attempt. A walker that travels the whole
ladder end to end several times has carried the folded state up and the
unfolded state down, which is the thing replica exchange is for.
[`occupancy_matrix`](@ref) summarises all walkers at once: it tends to
``1/N`` everywhere when the ladder mixes, and a row concentrated on a few rungs
is a trapped walker. [`exchange_matrix`](@ref) is the raw record the other two
are computed from, in the same convention as [`remd_data`](@ref
MolSimToolkit.remd_data) for Gromacs, so a ladder run here and a ladder run
there can be judged with the same code.

```@example sbm
remd = SBMReplicaExchange(top, x, 150, 230, 6; seed=1)
simulate!(remd; nsteps=4000, nequil=500)
round.(exchange_ratio(remd); digits=3)
```

```@example sbm
replica_path(remd, 1; stride=20)'   # the first walker's path up and down
```

```@example sbm
round.(occupancy_matrix(remd); digits=3)
```

This short run makes the point on itself. Most neighbouring pairs exchange
often, and yet the occupancy matrix is nowhere near the ``1/6 = 0.167`` of a mixed
ladder: some walkers are found almost only on the cold rungs and the others
almost only on the hot ones, because few have crossed the folding transition that
lies between them. A production run is converged when those rows have flattened,
not when most of the acceptance ratios look reasonable.

### Checkpoints and restarts

A production run can take a day or more, and a crash, a reboot or a queue limit
should not cost all of it. [`write_checkpoint`](@ref MolSimToolkit.StructureBasedModels.write_checkpoint) saves the complete mutable
state of a simulation — configurations, velocities, the state of every random
number generator, the adapted Monte-Carlo move sizes, the running energies and
the acceptance statistics — and [`read_checkpoint!`](@ref MolSimToolkit.StructureBasedModels.read_checkpoint!) restores it into a
simulation built in the same way. Continuing from a checkpoint reproduces the
uninterrupted trajectory exactly.

What is saved is the state, not the model: the topology, the temperature ladder
and the settings are not in the file, and must be rebuilt by the caller. Those
that can be checked are (the number of replicas and of beads, the sampler, the
ladder, the presence of a cosolvent) and a mismatch is an error; the contact map
and the identity and concentration of the cosolvent cannot be, so a checkpoint
read into a different Hamiltonian would silently continue under it.

The functions that write and read the file are internal: a run is
checkpointed through `simulate!`, which is where the frequency belongs. They
are documented in [Internals](@ref sbm_internals).

`simulate!` takes care of both ends for a replica exchange. Here a run is
checkpointed every 200 steps:

```@example sbm
ckp = joinpath(mktempdir(), "remd.ckp")
ladder() = SBMReplicaExchange(top, x, 150, 230, 4; seed=1)
simulate!(ladder(); nsteps=1000, nequil=200, checkpoint=ckp, checkpoint_every=200)
nothing # hide
```

and here it is continued, in what would be a new session after a crash, by a
fresh object that knows nothing of the first run. The equilibration is skipped,
because the state read back is already equilibrated:

```@example sbm
remd = ladder()
simulate!(remd; nsteps=2000, nequil=200, checkpoint=ckp, restart=true)
exchange_ratio(remd)
```

Since `restart=true` starts from the beginning when the file is not there yet,
one script serves both the first launch and every continuation of it. The frames
written with `trajectory_file` are kept apart: a restart adds `restart1`,
`restart2`... to the name instead of writing over the files of the run it
continues.

### Running on a GPU

A 69-bead model uses about 1.5% of a modern GPU, so running one replica per
kernel launch is pure launch latency. What pays is batching: every replica of
every condition becomes one CUDA thread block, and all of them advance their own
Markov chain inside a single kernel. The sequential dependency of a Metropolis
chain is *within* a chain, so independent chains batch without approximating
anything.

Load CUDA.jl and pass the vector of ladders you would otherwise have run one by
one, with `gpu=true`:

```julia
using MolSimToolkit, CUDA

remds = [SBMReplicaExchange(top, x0, ladder; title, cosolvent)
         for (title, cosolvent) in conditions]
trajs = simulate!(remds; gpu=true, nsteps=10^6, nequil=10^5, save_positions=200)
```

`trajs[i][k]` is the trajectory of replica `k` of condition `i`, an ordinary
[`Simulation`](@ref) of kind [`SBMReplicaExchangeType`](@ref), read exactly as
one produced on the CPU. On return the final state of every replica has been
written back into the `SBMSimulation` objects of `remds`, so
[`write_checkpoint`](@ref MolSimToolkit.StructureBasedModels.write_checkpoint) and every analysis function work unchanged.
The random numbers of the device are seeded from those same objects: the `seed`
of each ladder makes the run reproducible.

The walkers stay on the device during a run, so the record that
[`exchange_matrix`](@ref), [`replica_path`](@ref) and [`occupancy_matrix`](@ref)
read gains one row per call of `simulate!`, and not one per exchange attempt as
on the CPU. [`exchange_ratio`](@ref) is complete in both cases.

There are no cell lists on the device. Every replica holds its coordinates in
the thread block's shared memory, and the repulsion is a flat parallel loop over
the pairs — moved × all beads for a move, all pairs for a full energy — with the
`cutoff` applied as a distance test inside it. A cutoff therefore saves the
energy arithmetic but not the enumeration, so the cost is ``O(N^2)`` per step
whatever the cutoff. Nothing is lost by that at the sizes a batched campaign is
for: building and rebuilding a cell list per block would cost more than the
pairs it skips.

The ladders must share one topology, one `nexchange`, one move mix and one set
of accessibility parameters; they may differ in temperature, in cosolvent
identity and concentration, and in starting configuration. Put conditions
without a cosolvent in a batch of their own: mixing them with cosolvent
conditions is correct, but the burial term is then computed for them too and
simply multiplied by zero.

#### How the campaign is mapped onto the device

Two different limits decide how a campaign runs, and it is worth keeping them
apart, because only one of them is usually binding.

**Occupancy — how many replicas advance at once.** One replica is one thread
block, so a campaign is `nladders × nreplicas` blocks. The device keeps
`SMs × blocks per SM` of them resident at a time; that product is the *resident
capacity*, and a pass through it is a *wave*. How many blocks fit on an SM is
whichever of shared memory, threads per SM and the hardware block limit runs
out first — for a 69-bead model at 32 threads per block, the kernel needs
4672 B of shared memory, which allows 21 blocks per SM, so an RTX 4060 Ti with
34 SMs holds 714 blocks resident: 29.8 ladders of 24 replicas.

**Device memory — how many ladders are on the card at once.** Rarely binding:
a replica of that model is about 2.2 kB, so fifty ladders of twenty-four
replicas occupy 2.7 MiB of an 8 GiB card.

From those two, three cases:

*Fewer blocks than the capacity.* The remaining SMs sit idle, and the library
cannot fix it — there is no work to put there. The fix is to give the device
more conditions, and that is nearly free: the campaign below runs four ladders
in 13 % of one wave, so twenty-five more ladders would finish in the same wall
time. More cosolvents, more concentrations or more seeds all count.

*More blocks than the capacity.* Nothing needs to be done, and nothing is: the
blocks are independent Markov chains, so the scheduler starts the next as
earlier ones retire. The campaign costs `ceil(blocks / capacity)` waves. The
one thing to know is that every block runs the same number of steps, so a
partly empty last wave costs as much as a full one. That is the whole of the
sizing problem, and it is why forty ladders of twenty-four replicas measured
8.53 µs per replica-step against 7.28 µs for fifty on the same card: both take
two waves, but the second fills them better.

*More ladders than fit in device memory.* The campaign is split into batches
that run one after another, each packed, run and written back before the next
is built. The batches are made even rather than filled to the brim and left
with a remainder — ten ladders in two batches run as 5 and 5, not 6 and 4 —
because a trailing batch of one ladder would pay for a whole wave to run it.
The wave arithmetic in the report is then per batch, since the device only ever
has one batch in flight.

All of this is reported before anything is allocated. `verbose=true` is the
default when `gpu=true`:

```julia
julia> trajectories = simulate!(remds; gpu=true, nsteps=10^6, nequil=10^5);
GPU plan: 4 ladders x 24 replicas = 96 blocks of 32 threads
    device: NVIDIA GeForce RTX 4060 Ti, 34 SMs, 6182.4 MiB free of 7771.9 MiB
    shared memory: 4672 B per block, so 21 blocks fit per SM
    resident capacity: 714 blocks, so this runs in 1 wave, the last 13% full
    batches: 1 of 4 ladders, 0.3 MiB on the device
┌ Warning: The last of this campaign's 1 wave is only 13% full, and a
│ wave costs the same whether it is full or not: 29 ladders would run in the
│ same wall time as these 4, and 59 in one more wave. This device holds
│ 29.8 ladders of 24 replicas per wave.
```

The warning appears when the last wave is less than 80 % full, and it gives the
two campaign sizes that end on a wave boundary, below and above the present
one. Growing to `below` is free; stopping at it is what makes a campaign
efficient. A campaign that does not fit in memory at all fails here, with the
numbers, rather than inside a kernel launch — raise `memory_fraction` (the
fraction of free device memory the batch may use, 0.5 by default) or shrink the
campaign.

#### Precision

The default working precision is `Float32`, and that is the reason to use a GPU
at all: consumer cards run double precision at 1/64 of the single-precision
rate, and in `Float64` a batched kernel is *slower* than a many-core CPU on a
model this small.

Accuracy is not left to single precision, though. An internal `resync!` recomputes
the virtual Cβ positions, both burial coordinates and the total energy exactly,
in `Float64`, from the coordinates alone; [`simulate!`](@ref) calls it before
every exchange attempt. No derived quantity is therefore carried for more than
`nexchange` steps, and the exchange criterion is always evaluated on an exact
energy. The cosolvent energy change of a trial move is also accumulated as a sum
of per-bead differences rather than as the difference of two totals of order
10³ kJ/mol, which is what keeps the Metropolis test out of cancellation error.

Pass `precision=Float64` to check a result; expect it to run far slower -- on a
consumer card, about fifteen times.

The exact recomputation costs about 4% of the run time at `nexchange=10`. If you
need that back, `simulate!(remds; gpu=true, resync_every=n)` resyncs every `n`th exchange
interval instead and lets the intervening exchanges use the accumulated energy;
the measured drift of that energy is about 10⁻⁴ kJ/mol per exchange interval,
four orders of magnitude below kT, so modest values of `n` are safe.

The batch itself, the device query and the exact recomputation are internal;
see [Internals](@ref sbm_internals).

## [Osmolytes: the coarse-grained accessibility model](@id sbm_cosolvents)

The Tanford transfer model, as implemented in
[PDBTools](https://m3g.github.io/PDBTools.jl), writes the transfer free energy
of a protein to a 1 M cosolvent solution as a sum over residues of the
solvent-accessible surface areas of the backbone and of the side chain, each
multiplied by a coefficient of the cosolvent and of the residue type (see
[Protein transfer free energy calculator](@ref mvalues)):

```math
\Delta G_{tr} = \sum_i \left[ c_{bb} \, \mathrm{ASA}_{bb}(i) + c_{sc}(\mathrm{type}_i) \, \mathrm{ASA}_{sc}(i) \right]
```

A structure-based model has neither side chains nor the atomic detail needed to
compute those areas, and a simulation could not afford a surface-area
calculation at every step anyway. Here the two areas are estimated from a
*burial coordinate* of the Cα beads,

```math
S(r) = \frac{1}{1+(r/r_0)^6}, \qquad
n^{bb}_i = \sum_{|i-j| \geq 1} S(|\mathbf{r}_i - \mathbf{r}_j|), \qquad
n^{sc}_i = \sum_{|i-j| \geq 1} S(|\mathbf{c}_i - \mathbf{r}_j|)
```

where ``\mathbf{c}_i`` is the virtual Cβ site of bead ``i``. The coordinates are
mapped onto the areas by

```math
\mathrm{ASA}_{bb}(i) = A_{bb}(t) \, e^{-(n^{bb}_i/n^{bb}_0(t))^{p_{bb}(t)}},
\qquad t = \mathrm{type}_i
```

and likewise for the side chains. Three points make the split between the two
contributions possible at this resolution:

- The backbone is physically at the Cα bead, so ``n^{bb}`` is centered on the
  bead itself. The side chain is not, so ``n^{sc}`` is centered on a **virtual
  Cβ** site reconstructed from the beads ``i-1``, ``i`` and ``i+1``. Centering
  the side-chain coordinate on the bead instead degrades its correlation with
  the all-atom areas from −0.89 to −0.81.
- Each residue type carries its own amplitude ``A``, in Å²: the area the model
  gives that residue with no neighbours at all. It is fitted with ``n_0`` and
  ``p`` against all-atom areas, so the unfolded scale is part of the fit and no
  reference area is borrowed from anywhere else.
- **Both sums count every neighbour**, ``|i-j| \geq 1``. What these functions
  estimate is the accessible area of a structure, and an all-atom area — which
  is what they are fitted against — *is* occluded by the ``i \pm 1`` residues.
  That is geometry, and it does not depend on which reference state the
  transfer model normalises by.

  The transfer coefficients this feeds are per Å² of a bare backbone and of a
  detached side chain — quantities the estimator never needs. An accessible
  area is a property of the structure; the reference state belongs to the
  thermodynamics that is applied to the areas afterwards.

The parameters ``A``, ``n_0`` and ``p``, the Cβ offset and direction, and the
side-chain switching distance ``r_0^{sc}`` are all specific to the residue type:
the offset and direction are the mean geometry of that residue's side-chain
centroid measured over the CATH S20 set, and ``r_0^{sc}`` follows the spread of
that centroid. Pass `geometry=false` to [`SBMAccessibilityParameters`](@ref) to
place every virtual Cβ with one offset and direction instead.

Both coordinates are smooth functions of the bead positions, so the resulting
energy is differentiable, which is what the
[Langevin dynamics](@ref sbm_dynamics) needs; and both cost one ``O(N)`` neighbor
sum per bead, the same order as the non-native repulsion already in the
energy. During a Monte-Carlo simulation the coordinates are updated
incrementally, at a cost of ``O(N)`` per move.

```@docs
SBMAccessibility
SBMAccessibilityParameters
SBMCosolvent
MolSimToolkit.sasa_particles(::SBMAccessibility, ::AbstractVector)
```

```@example sbm
a = sasa_particles(top, x)
sum(a.backbone), sum(a.sidechain)   # total backbone and side-chain areas, Å²
```

The transfer free energy of a coarse-grained configuration can be compared
directly with the all-atom one, since both return the same object:

```@example sbm
transfer_free_energy(top, x, "urea")    # coarse-grained, from the Cα beads
```

```@example sbm
import PDBTools
transfer_free_energy(atoms, "urea"; model=PDBTools.Accessibility)   # all-atom
```

```@docs
transfer_free_energy(::StructureBasedModel, ::AbstractVector, ::AbstractString)
```

### Simulating in a cosolvent solution

Pass an [`SBMCosolvent`](@ref) to the simulation to add the transfer free energy
to the Hamiltonian:

```@example sbm
sim = SBMSimulation(top, x; temperature=170.0, cosolvent=SBMCosolvent("urea"; concentration=4.0), seed=1)
```

### Mixtures: counteracting and reinforcing cosolvents

Give `SBMCosolvent` any number of `name => molarity` pairs to simulate a
mixture, which is how counteraction is studied:

```@example sbm
counteracting = SBMCosolvent("urea" => 4.0, "tmao" => 2.0)
```

The transfer model is linear in each concentration and additive over
components,

```math
\Delta G_{tr} = \sum_k c_k \sum_i \left[ c_{bb}(k)\, ASA_{bb}(i) + c_{sc}(k, type_i)\, ASA_{sc}(i) \right]
```

so the sum over components is folded into a single effective coefficient per
bead when the state is built. A mixture therefore costs nothing at run time,
and works unchanged on the GPU. A checkpoint does not record which cosolvent a run
had: the one it is continued with must be the same.

!!! warning "Additivity is an assumption, not a result"
    These simulations cannot test whether real cosolvents add, because the
    transfer model is additive by construction. What they *can* show is the
    consequence of additive energetics for the conformational ensemble, which
    is not itself additive. In particular, a mixture whose net ``m``-value
    vanishes does **not** reproduce the cosolvent-free ensemble: urea and TMAO
    tilt the backbone and the side-chain channels in opposite directions with
    different per-residue weights, and only their sum cancels. The folding
    temperature can return to its cosolvent-free value while the denatured
    ensemble is reshaped.

### Accuracy of the approximation

The default parameters were fitted to the all-atom areas of 711 residues of six
structures. The deviations of the *per-residue* areas are large (10 Å² for the
backbone and 18 Å² for the side chains), but they partly cancel in the sums that
enter the transfer free energy. For 1MJC, comparing the coarse-grained estimate
with the all-atom one for the native and the extended structures:

| cosolvent | ``\Delta G_{tr}`` native (AA) | (CG) | ``m``-value (AA) | (CG) |
|:--|--:|--:|--:|--:|
| urea | −0.801 | −0.758 | −1.181 | −1.267 |
| TMAO | 1.326 | 1.137 | 2.071 | 2.404 |
| sarcosine | 0.951 | 0.874 | 1.542 | 1.700 |
| sorbitol | 0.422 | 0.361 | 1.107 | 1.256 |
| sucrose | 0.942 | 0.853 | 1.445 | 1.636 |
| trehalose | 1.009 | 0.922 | 2.088 | 2.314 |
| betaine | −0.045 | −0.273 | 0.583 | 0.973 |
| proline | 0.096 | −0.047 | 0.581 | 0.827 |
| glycerol | −0.019 | −0.136 | 0.321 | 0.493 |

(in kcal/mol at 1 M; the ``m``-value is the difference between the extended and
the native structure). The sign is always right: urea favors the unfolded state
and every osmolyte favors the folded one. The magnitudes of the ``m``-values are
reproduced to within 10-20% for the strong cosolvents, and are overestimated by
0.2-0.4 kcal/mol/M for the weak ones (betaine, proline, glycerol), whose small
values result from a cancellation between the backbone and side-chain terms.

### A campaign: find ``T_f``, then close in on it

A temperature ladder only says something if it brackets the transition, and the
transition moves: urea pushes ``T_f`` down, protecting osmolytes push it up, and
how far depends on the protein. Guessing one window for every condition wastes
most of the rungs on a plateau. Because the whole campaign is one kernel, the
cheap way round this is two stages — a wide scan to find each ``T_f``, then
narrow windows placed on the values it returns.

Stage one. One generous window, shared by every condition, short run, all of it
batched:

```julia
using MolSimToolkit, CUDA, PDBTools, StaticArrays, Statistics

atoms = read_pdb("native.pdb", "protein")
top   = StructureBasedModel(atoms; warn_chain_breaks=false)
x0    = [SVector{3,Float64}(position(at)) for at in atoms if PDBTools.name(at) == "CA"]
ramp  = range(90.0, 220.0, 24)

scan = [
    SBMReplicaExchange(top, x0, ramp; title="none"),
    SBMReplicaExchange(top, x0, ramp; title="urea2", cosolvent=SBMCosolvent("urea" => 2.0)),
    SBMReplicaExchange(top, x0, ramp; title="urea4", cosolvent=SBMCosolvent("urea" => 4.0)),
    SBMReplicaExchange(top, x0, ramp; title="tmao2", cosolvent=SBMCosolvent("tmao" => 2.0)),
    SBMReplicaExchange(top, x0, ramp; title="tmao4", cosolvent=SBMCosolvent("tmao" => 4.0)),
]
trajs = simulate!(scan; gpu=true, nsteps=200_000, nequil=20_000, save_positions=200)
```

Write the conditions out, one per line, rather than generating them from a list
of tuples. A campaign is a handful of lines either way, and spelled out like
this each line says what it runs, which is what a reader of the script -- or of
the directory it produced, six months later -- needs from it.

A first guess at the window costs nothing and is worth making: for a Cα model
with uniform contact strength, ``T_f`` tracks the number of native contacts per
residue closely enough to place a wide scan around it.

The window has to bracket the transition of *every* condition, not of the
average one, and it is the top end that is easy to get wrong: a protecting
osmolyte pushes ``T_f`` up, and 4 M does it twice as far as 2 M. For 1MJC a
90--180 K scan brackets four of the five conditions above and misses TMAO at
4 M, whose ladder is still 78 % folded at its hot end; 90--220 K brackets all
five. `folding_temperature` below says so rather than extrapolating, which is
what the check in it is for -- a stage-one scan that silently returns a
``T_f`` off the end of its own ladder would put every stage-two window in the
wrong place.

!!! note "Give every simulation a `title`"
    `title` is carried into every [`SBMTrajectory`](@ref) the run returns, and
    it is what names the files: with `trajectory_file="scan.dcd"` the campaign
    above writes `scan_urea2_01.dcd` and the rest. Without a title the results
    are told apart only by their position in `trajs`, which means a second
    array of labels kept in the same order by hand -- the thing that goes wrong
    first when a condition is added or dropped. With it, `trajs` is
    self-describing:

    ```julia-repl
    julia> trajs[2][1]
    Simulation{SBMReplicaExchangeType}
        Atom type: Atom{Nothing}
        PDB file: -
        Trajectory file: <in memory>
        Total number of frames: 1000
        ⋮
        SBM run "urea2" at T = 90.0, cosolvent: urea at 2.0 M

    julia> title(trajs[2][1])
    "urea2"
    ```

    It is a keyword of [`SBMSimulation`](@ref), [`SBMDynamics`](@ref) and
    [`SBMReplicaExchange`](@ref) alike; a ladder passes its own down to every
    replica, so the rungs are told apart by temperature and the ladders by
    title.

!!! note "`range` is a linear ladder"
    Passing a vector of temperatures sets the ladder exactly as given, so
    `range` spaces the rungs linearly. The `tmin, tmax, nreplicas` form spaces
    them geometrically instead, which is the usual choice because it makes the
    exchange acceptance roughly uniform along the ladder. Over a window as
    narrow as a transition the two barely differ; over a wide scan like this
    one the geometric ladder puts more rungs at the cold end, where the
    acceptance is worst.

Stage two. Read the midpoint of each condition from its own scan, then give each
condition a window centred on it. ``T_f`` is where ``\langle Q \rangle`` crosses
one half:

```julia
function folding_temperature(remd, trajs)
    T = remd.temperatures
    q = [mean(fraction_of_native_contacts(t)[(end ÷ 2):end]) for t in trajs]  # drop the first half
    k = findlast(>(0.5), q)
    (k === nothing || k == length(q)) && error("the transition is outside the window")
    T[k] + (q[k] - 0.5) / (q[k] - q[k+1]) * (T[k+1] - T[k])   # linear in Q
end

Tf = Dict(r.title => folding_temperature(r, t) for (r, t) in zip(scan, trajs))
window(name) = range(Tf[name] - 15, Tf[name] + 27, 24)

prod = [
    SBMReplicaExchange(top, x0, window("none");  title="none"),
    SBMReplicaExchange(top, x0, window("urea2"); title="urea2", cosolvent=SBMCosolvent("urea" => 2.0)),
    SBMReplicaExchange(top, x0, window("urea4"); title="urea4", cosolvent=SBMCosolvent("urea" => 4.0)),
    SBMReplicaExchange(top, x0, window("tmao2"); title="tmao2", cosolvent=SBMCosolvent("tmao" => 2.0)),
    SBMReplicaExchange(top, x0, window("tmao4"); title="tmao4", cosolvent=SBMCosolvent("tmao" => 4.0)),
]
trajs = simulate!(prod; gpu=true, nsteps=10^6, nequil=10^5, save_positions=200,
                  trajectory_file="production.dcd")
```

The production run is the one worth keeping, so it names a file: the frames go
to disk as they are sampled, one file per condition per rung, and a campaign
that is killed overnight leaves behind what it had reached (see the note on
`.dcd` files in [`simulate!`](@ref)). Reading any
of them back is `Simulation(top, "production_urea4_07.dcd")`.

Keying the folding temperatures by `title` rather than by position is the
reason to have set one: the second stage names the condition it wants a window
for, and adding or removing a condition cannot silently pair a window with the
wrong cosolvent.

The span above reaches the folded plateau at the cold end and the unfolded one
at the hot end while keeping under 2 K between neighbours, which is what the
exchange acceptance needs.

!!! warning "Rung ``k`` is not the same temperature in two conditions"
    Once each condition sits on its own ``T_f``, the ladders no longer share a
    temperature grid. Comparing ensembles rung by rung then compares different
    temperatures. Compare at a matched temperature, by interpolating within each
    ladder, or at a matched offset from each condition's own ``T_f`` — which of
    the two is right depends on whether the question is what the cosolvent does
    at fixed temperature, or whether it reshapes the ensemble beyond moving the
    equilibrium.

### Effect on the folding temperature

Running replica exchange for 1MJC at increasing cosolvent concentrations shifts
the temperature at which half of the native contacts are formed in the expected
direction, monotonically with the concentration (20000 steps per replica, ten
replicas between 150 and 215, all started from the native structure):

| | ``T_f`` | ``\Delta T_f`` |
|:--|--:|--:|
| no cosolvent | 168.1 | — |
| urea 1 M | 168.3 | +0.2 |
| urea 2 M | 167.9 | −0.2 |
| urea 3 M | 166.8 | −1.3 |
| urea 4 M | 154.5 | −13.6 |
| TMAO 1 M | 173.2 | +5.1 |
| TMAO 2 M | 180.0 | +11.9 |
| sucrose 1 M | 178.5 | +10.4 |

Urea destabilizes the native state and the osmolytes stabilize it, and the ratio
of the effects of TMAO and urea per mole (≈1.9) is the ratio of their
``m``-values (2.40 and 1.27 kcal/mol/M).

!!! warning "Convergence"
    These are *differential* measurements: every run used the same ladder, the
    same seed, the same number of steps and the same (native) starting
    structure, so the shifts are meaningful even though the absolute ``T_f`` is
    not converged. Repeating the run of the cosolvent-free model from an
    unfolded starting structure gives a different profile:

    | start | T=150 | 156 | 162 | 169 |
    |:--|--:|--:|--:|--:|
    | native | 0.873 | 0.847 | 0.813 | 0.144 |
    | unfolded | 0.671 | 0.329 | 0.162 | 0.132 |

    (⟨Q⟩ after 60000 steps per replica). The two directions bracket the
    transition rather than agreeing on it, so the true ``T_f`` of this model is
    somewhere between 153 and 166, and converged thermodynamics requires
    considerably longer runs than those used here. Always check the agreement of
    the two starting conditions before quoting an absolute temperature.

The parameters were fitted once, against all-atom areas of folded and unfolded
structures of several proteins. That fitting code is not part of this package:
it is development code, published as supporting information of the work the
parameters come from, and it uses the accessibility internals directly. The
constructor accepts any values, so a different coarse-graining can be used
here without it.

## [Molecular dynamics (Langevin)](@id sbm_dynamics)

!!! note "Replica-exchange Monte Carlo is the sampler to reach for"
    Monte Carlo with replica exchange is what the thermodynamics in this
    documentation is computed with, and it is the only sampler that runs on the
    GPU. Langevin dynamics is here because Monte Carlo has no time axis: a
    folding *rate*, a mean first-passage time or any other kinetic quantity
    needs a dynamics, and nothing in the Monte-Carlo path can supply one. If
    the question is thermodynamic -- a melting curve, an m-value, a free energy
    -- use replica exchange.

The same model can be propagated by Langevin dynamics, with analytic forces for
every term of the potential, including the osmolyte term. The integrator is the
BAOAB splitting, which among the Langevin splittings has the smallest
configurational bias at a given time step — the relevant criterion here, since
nothing in a structure-based model is meant to reproduce real dynamics, only
the correct Boltzmann distribution.

Lengths are in Å, energies in kJ/mol and masses in amu, so the time unit is
``\sqrt{\mathrm{amu}\,Å^2/(\mathrm{kJ/mol})} = 0.1`` ps: the default time step
of `0.005` is 0.5 fs and the default friction of `1.0` is 10 ps⁻¹. These are
nominal rather than physical times.

The forces are the analytic gradient of [`energy`](@ref MolSimToolkit.StructureBasedModels.energy) and are pinned to it by
a finite-difference test, term by term. The Monte-Carlo sampler does not need
them, so a model may be used without ever evaluating a force.

```@docs
SBMDynamics
simulate!(::SBMDynamics)
```

The integrator step, the forces and the instantaneous kinetic quantities are
internal; see [Internals](@ref sbm_internals).

```@example sbm
dyn = SBMDynamics(top, x; temperature=150.0, seed=1)
trajectory = simulate!(dyn; nsteps=20000, nequil=5000, save_positions=1000)
```

!!! note "Which sampler to use"
    The two samplers reproduce the same equilibrium averages, and at matched
    processor cost they cross the folding barrier at comparable rates. The
    Monte-Carlo sampler decorrelates the *global* dimensions of an unfolded
    chain much faster, because a pivot move changes the radius of gyration in
    one step whereas the dynamics has to diffuse there; prefer it when the
    observable of interest is the size or shape of the denatured state. Prefer
    the dynamics when a continuous trajectory is wanted, or to check that a
    result does not depend on the sampler.

## SMOG and GROMACS files

A topology generated by SMOG can be simulated here, and a topology generated
here can be simulated with GROMACS:

```@docs
MolSimToolkit.StructureBasedModels.GromacsInterface
MolSimToolkit.StructureBasedModels.GromacsInterface.read_smog_topology
MolSimToolkit.StructureBasedModels.GromacsInterface.write_smog_topology
MolSimToolkit.StructureBasedModels.GromacsInterface.read_gro
MolSimToolkit.StructureBasedModels.GromacsInterface.write_gro
```

## [Reading a run](@id sbm_reading)

[`simulate!`](@ref) returns a [`Simulation`](@ref): the frames it sampled, and
nothing else. The energy, the fraction of native contacts, the radius of
gyration and the accessible areas are not stored as the run goes -- they are
functions of a configuration, and are recomputed from the frames when they are
asked for:

```@example sbm
sim = SBMSimulation(top, x; title="none", temperature=150.0, seed=1)
s = simulate!(sim; nsteps=2000, nequil=500, save_positions=100)
(mean(total_energy(s)), mean(fraction_of_native_contacts(s)), mean(radius_of_gyration(s)))
```

That the trajectory is the frames and nothing else is what makes an analysis
added later see the same runs as one that existed when they were made, and what
lets a trajectory produced elsewhere -- by GROMACS, from a file, by a
reconstruction -- be read by the same functions. The cost is small next to the
cost of producing the frames: a step attempts one move per bead, while
reading one back is a single pass over the contacts.

```@docs
total_energy(::MolSimToolkit.Simulation{<:AbstractSBMSimulationType})
fraction_of_native_contacts(::MolSimToolkit.Simulation{<:AbstractSBMSimulationType})
radius_of_gyration(::MolSimToolkit.Simulation{<:AbstractSBMSimulationType})
MolSimToolkit.sasa_particles(::MolSimToolkit.Simulation{<:AbstractSBMSimulationType})
```

The areas come back as `nbeads × nframes` matrices, which is the shape both
questions want: sum over the beads for the area of each frame, over the frames
for the mean area of each residue.

```@example sbm
a = sasa_particles(s)
(size(a.total), mean(sum(a.total; dims=1)))
```

Because the result is an ordinary `Simulation`, everything else the package
does with a trajectory applies to it: [`rmsd`](@ref), [`align`](@ref), the
selection syntax of `PDBTools` through [`get_atoms`](@ref), a frame range, and
any analysis written for a trajectory read from disk.

### Keeping a run

The frames of a run are in memory, and go with the session. Two ways to keep
them, both writing an ordinary trajectory file in the format its extension
names, through the same library that reads one:

```julia
# as the run goes, so that the frames survive a crash
s = simulate!(sim; nsteps=10^6, save_positions=200, trajectory_file="urea4.dcd")

# or afterwards, from what is already in memory
save_trajectory(s, "urea4.dcd")
```

A ladder takes one name for all its rungs and adds the rung index to it
(`urea4_01.dcd` … `urea4_24.dcd`); a campaign adds the title of each ladder
first, so `trajectory_file="scan.dcd"` settles where everything goes:
`scan_urea4_01.dcd`. This is what `title` is for.

No trajectory format has anywhere to record which condition a run was of, so
that goes in a small companion file written beside the frames -- the title, the
temperature, the cosolvent, the cutoff and the step of each frame. It is what
lets the run be read back as a run and not merely as coordinates:

```julia
back = Simulation(top, "urea4.dcd")   # a Simulation{SBMSimulationType} again
mean(fraction_of_native_contacts(back))
```

The topology is the one thing that has to be supplied: it is not in the
trajectory file, and nothing that reads native contacts or an energy can do
without it. A trajectory of the same model produced elsewhere -- by GROMACS,
say -- is read the same way, with the metadata given as keyword arguments since
there is no companion file to read it from.

```@docs
MolSimToolkit.Simulation(::StructureBasedModel, ::AbstractString)
sbm_metadata_file
```

### What carries the run with it

The frames alone do not say which condition they are of. That is in the
[`SBMTrajectory`](@ref) they are read from, which the `Simulation` holds and
[`sbm_trajectory`](@ref) returns: the title, the temperature, the topology, the
cosolvent model and the step at which each frame was taken.

```@example sbm
t = sbm_trajectory(s)
(title(s), temperature(s), t.step[1:3])
```

Keeping the model with the frames is what lets the functions above be called on
the `Simulation` alone -- the fraction of native contacts needs the native
contacts, and the energy needs the whole Hamiltonian, cutoff and cosolvent
included.

```@docs
SBMTrajectory
sbm_trajectory
title
temperature
MolSimToolkit.Simulation(::SBMTrajectory)
```

### The kind of a run

The kind of the `Simulation` is its first type parameter, so an analysis can
say what it is written for. [`SBMSimulationType`](@ref) marks a
single-temperature run, whose frames are consecutive in time;
[`SBMReplicaExchangeType`](@ref) marks a rung of a ladder, whose configurations
are exchanged with its neighbours and are therefore *not* consecutive in time,
though they are still a correct sample of the canonical ensemble at the
temperature of the rung. An analysis that reads frames as a time series --
a correlation time, a first-passage time -- should accept the first and refuse
the second.

```@docs
AbstractSBMSimulationType
SBMSimulationType
SBMReplicaExchangeType
model_atoms
```

## [Internals](@id sbm_internals)

These are the implementation: the energy and force kernels, the move and step
primitives, the checkpoint reader and writer, the GPU batch and the
coarse-grained accessibility internals. They are not exported, and they are not
part of the interface this package keeps stable -- they are documented because
reading them explains what the exported functions do, and because development
scripts use them. Reach them as `MolSimToolkit.StructureBasedModels.name`.

### Energy and forces

```@docs
MolSimToolkit.StructureBasedModels.energy
MolSimToolkit.StructureBasedModels.energy_components
total_energy(::MolSimToolkit.StructureBasedModels.SBMSampler)
MolSimToolkit.StructureBasedModels.forces
MolSimToolkit.StructureBasedModels.forces!
```

### Sampling primitives

```@docs
MolSimToolkit.StructureBasedModels.SBMSampler
MolSimToolkit.StructureBasedModels.temperature!
MolSimToolkit.StructureBasedModels.step!
MolSimToolkit.StructureBasedModels.kinetic_energy
MolSimToolkit.StructureBasedModels.instantaneous_temperature
MolSimToolkit.StructureBasedModels.attempt_exchanges!
```

### Checkpoints

```@docs
MolSimToolkit.StructureBasedModels.write_checkpoint
MolSimToolkit.StructureBasedModels.read_checkpoint!
```
