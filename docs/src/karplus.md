```@meta
CollapsedDocStrings = true
```
# [J coupling constants](@id karplus)

!!! warning 
    This is an experimental feature. The interface and implementation details may change,
    without releasing a breaking version of the package.


The `j_couplings` function computes the ³J(HN,Hα) scalar coupling constants of the
residues of a protein or peptide, for every frame of a simulation, from the
backbone angle `φ` and a Karplus equation of the form

```math
J(\theta) = A\cos^2(\theta) + B\cos(\theta) + C, \qquad \theta = \varphi + \mathrm{phase}
```

The coefficients are given as a [`KarplusParameters`](@ref) object. Sets from the
literature are collected in [`KarplusHNHA`](@ref), and coefficients of your own can
be used by building a `KarplusParameters` object and passing it as the `parameters`
keyword argument.

## Basic use

```julia-repl
julia> using MolSimToolkit, PDBTools

julia> sim = Simulation("system.pdb", "trajectory.dcd");

julia> protein = select(get_atoms(sim), "protein");

julia> result = j_couplings(sim, protein)
-------------------------------------------------------------------
JCouplings: ³J(HN,Hα) coupling constants, in Hz
-------------------------------------------------------------------
Number of couplings: 24
Number of frames: 500
Karplus parameters: A = 6.51, B = -1.76, C = 1.6
reference: Vuister & Bax, J. Am. Chem. Soc. 115, 7772-7777 (1993); rmsd 0.73 Hz

⟨J⟩ ± std of each coupling:
  GLY2-HA1         phase = +60.0°  ⟨J⟩ =   5.84 ±  2.11
  GLY2-HA2         phase = -60.0°  ⟨J⟩ =   6.12 ±  1.98
  ⋮
-------------------------------------------------------------------

julia> mean(result) # ⟨J⟩ of each coupling, in Hz
```

The `J` field holds the per-frame values, with `result.J[iframe, icoupling]`, and
`result.labels` identifies each coupling. Because the per-frame values are
returned, the uncertainty of each `⟨J⟩` can be estimated with
[`block_average`](@ref):

```julia-repl
julia> b = block_average(result.J[:, 1]; lags=1:10:200)
```

## Glycine residues

Glycine has two Hα, and therefore two ³J(HN,Hα) couplings per residue. They are
reported separately, labelled by the names of the Hα atoms.

The two couplings follow the *same* Karplus curve, 120° apart: Vuister & Bax
(1993) included glycines in their fit, describing the coupling to the second Hα
with the backbone angle `φ` offset by 120°. There are therefore no glycine-specific
coefficients in that parametrization, and none are provided here. The
branch each Hα follows — `phase = -60°` or `phase = +60°` — is assigned from the
geometry of the first frame, by comparing the observed H-N-Cα-Hα torsion with the
ideal torsion of each branch. This amounts to a stereospecific assignment of the
geminal protons, and is reported in the `phases` field of the result.

The naming of the two protons as Hα2 and Hα3, and their correspondence to the
*Re* and *Si* hydrogens, follows Markley et al. (1998); the labels reported here are
the atom names found in the structure file, whatever they are, and the branch
assignment is made from the geometry and not from the names.

!!! note
    The experimental couplings of glycine are frequently *not* stereospecifically
    assigned, because assigning the pro-R and pro-S protons requires additional
    measurements. In that case only the pair of computed couplings, or their sum,
    can be compared with experiment, not each one individually.

    Smith et al. (2021) assign them for hen egg-white lysozyme by exactly this
    route — taking the assignment suggested by the couplings computed from
    unrestrained MD simulations — and report that for one glycine of the eleven the
    criterion was inconclusive. `j_couplings` warns when the two Hα of a residue
    fall on the same branch, which is the degenerate case of the same problem.

## Averaging over the trajectory

The coupling is computed in each frame and the per-frame values are returned,
because the quantity comparable to experiment is `⟨J(φ)⟩` and not `J(⟨φ⟩)`. The two
differ substantially for a flexible peptide: the Karplus equation is non-linear in
`φ`, and `φ` is a circular variable, for which a plain average is not meaningful
in the first place (angles of `-179°` and `+179°` average to `0°`). For a glycine
sampling a broad range of `φ`, the difference between the two can reach a few Hz,
which is of the order of the spread of the Karplus curve itself.

## Choice of coefficients, and their conventions

Nine sets of coefficients for ³J(HN,Hα) are available in `KarplusHNHA`, all of the
form `J(φ) = A cos²(φ + phase) + B cos(φ + phase) + C`:

| set | A | B | C | phase | rmsd | kind |
|:---|:---|:---|:---|:---|:---|:---|
| `pardi_1984` | 6.4 | -1.4 | 1.9 | -60 | 0.76 Hz | empirical |
| `ludvigsen_1991` | 6.7 | -1.3 | 1.5 | -60 | 0.82 Hz | empirical |
| `vuister_bax_1993` | 6.51 | -1.76 | 1.60 | -60 | 0.73 Hz | empirical (default) |
| `hu_bax_1997_xray` | 6.47 | -1.43 | 2.03 | -60 | 0.70 Hz | empirical |
| `hu_bax_1997` | 7.09 | -1.42 | 1.55 | -60 | 0.39 Hz | empirical |
| `schmidt_1999_flavodoxin` | 7.90 | -1.05 | 0.65 | -60 | | empirical |
| `bruschweiler_case_1994` | 9.5 | -1.4 | 0.3 | -60 | | static |
| `case_2000_dft1` | 9.44 | -1.53 | -0.07 | -60 | | static (DFT) |
| `case_2000_dft2` | 9.14 | -2.28 | -0.29 | -64.51 | | static (DFT) |

All of them reproduce the diagnostic values the couplings are used for — a small
coupling for an α-helix and a large one for a β-sheet:

| set | α-helix (φ = -57°) | antiparallel β-sheet (φ = -139°) |
|:---|:---|:---|
| `pardi_1984` | 3.85 | 8.95 |
| `vuister_bax_1993` | 3.74 | 9.08 |
| `hu_bax_1997` | 3.66 | 9.23 |
| `bruschweiler_case_1994` | 2.89 | 10.12 |
| `case_2000_dft1` | 2.57 | 9.82 |

### Empirical or static coefficients?

!!! warning
    This choice matters for a trajectory, and the default is not necessarily the
    right one for an ensemble average.

The empirical sets span `A` from 6.4 to 7.9 Hz, and the static ones cluster near
9.5 Hz. The difference is not noise. Brüschweiler & Case (1994) explained the
scatter among the empirical curves as *differential angular averaging*: a curve
fitted by matching couplings measured in solution to the `φ` angles of a single
static crystal structure absorbs the motional averaging of `φ` into its
coefficients, and so comes out flattened, by an amount that depends on how mobile
the molecule is. Case et al. (2000) found their DFT curves, computed on rigid
geometries, to closely match the zero-motion extrapolation of that analysis,
supporting the interpretation.

Since `j_couplings` averages the coupling over the frames explicitly:

- a **static** set (`bruschweiler_case_1994`, `case_2000_dft1`, `case_2000_dft2`)
  is the choice consistent with that averaging, because the motion is accounted
  for by the ensemble itself;
- an **empirical** set applies the motional narrowing a second time, on top of the
  averaging over frames, and so compresses the range of the computed `⟨J⟩`.

The effect grows with the flexibility of the molecule, so it is largest exactly
where the couplings are most informative, such as a short or disordered peptide.
On the other hand, most published comparisons of simulations against experimental
³J couplings use an empirical set, so an empirical set is what is comparable with
that literature. The default is `vuister_bax_1993` for that reason, and not because
it is the most appropriate for an ensemble average. Switching is one keyword:

```julia-repl
julia> result = j_couplings(sim, atoms; parameters=KarplusHNHA.bruschweiler_case_1994)
```

Independently of this choice, the Karplus relation itself carries an uncertainty of
about 1–2 Hz (Smith et al., 2021).

### Geometry convention

!!! warning
    The coefficients are only meaningful together with the convention under which
    they were fitted. All the sets above were fitted against `φ`, assuming ideal
    geometry at the Cα, which is the convention used by default. Setting
    `ideal_geometry=false` uses instead the H-N-Cα-Hα torsion as it is actually
    observed in each frame: geometrically exact, but no longer consistent with how
    the coefficients were parametrized, since the fit absorbed the error of the
    ideal-geometry assumption.

Use your own coefficients by building a `KarplusParameters` object:

```julia-repl
julia> p = KarplusParameters(9.5, -1.4, 0.3; phase=-60.0, reference="my fit")

julia> result = j_couplings(sim, atoms; parameters=p)
```

## Periodic boundary conditions

The coordinates are reconstructed in each frame with
[`reconstruct_structure!`](@ref), to undo the chain breaks caused by periodic
boundary conditions. This is a no-op for trajectories without a unit cell, and can
be disabled with `reconstruct_structure=false`. By default the atoms of all the
residues that contribute couplings are reconstructed; a different set can be given
with the `indices` keyword argument.

## References

- Pardi, Billeter & Wüthrich, *J. Mol. Biol.* **180**, 741-751 (1984).
- Vuister & Bax, *J. Am. Chem. Soc.* **115**, 7772-7777 (1993).
- Brüschweiler & Case, *J. Am. Chem. Soc.* **116**, 11199-11200 (1994).
- Hu & Bax, *J. Am. Chem. Soc.* **119**, 6360-6368 (1997).
- Markley et al., *J. Biomol. NMR* **12**, 1-23 (1998).
- Schmidt, Blümel, Löhr & Rüterjans, *J. Biomol. NMR* (1999).
- Case, Scheurer & Brüschweiler, *J. Am. Chem. Soc.* **122**, 10390-10397 (2000).
- Smith, van Gunsteren, Stankiewicz & Hansen, *J. Biomol. NMR* **75**, 39-70 (2021).

## Reference functions

```@docs
j_couplings
JCouplings
karplus
KarplusParameters
KarplusHNHA
```
