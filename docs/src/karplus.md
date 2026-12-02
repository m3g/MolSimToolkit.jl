```@meta
CollapsedDocStrings = true
```
# [J coupling constants](@id karplus)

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

julia> atoms = read_pdb("system.pdb", "protein");

julia> result = j_couplings(sim, atoms)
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

!!! note
    The experimental couplings of glycine are frequently *not* stereospecifically
    assigned, because assigning the pro-R and pro-S protons requires additional
    measurements. In that case only the pair of computed couplings, or their sum,
    can be compared with experiment, not each one individually.

## Averaging over the trajectory

The coupling is computed in each frame and the per-frame values are returned,
because the quantity comparable to experiment is `⟨J(φ)⟩` and not `J(⟨φ⟩)`. The two
differ substantially for a flexible peptide: the Karplus equation is non-linear in
`φ`, and `φ` is a circular variable, for which a plain average is not meaningful
in the first place (angles of `-179°` and `+179°` average to `0°`). For a glycine
sampling a broad range of `φ`, the difference between the two can reach a few Hz,
which is of the order of the spread of the Karplus curve itself.

## Choice of coefficients, and their conventions

Three sets of coefficients for ³J(HN,Hα), all of the form
`J(φ) = A cos²(φ - 60°) + B cos(φ - 60°) + C`, are available in `KarplusHNHA`.
Their rmsd against the same set of 86 residues of Staphylococcal nuclease,
including 5 glycines, as reported by Vuister & Bax (1993), is:

| set                | A    | B     | C    | rmsd    |
|:-------------------|:-----|:------|:-----|:--------|
| `vuister_bax_1993` | 6.51 | -1.76 | 1.60 | 0.73 Hz |
| `pardi_1984`       | 6.4  | -1.4  | 1.9  | 0.76 Hz |
| `ludvigsen_1991`   | 6.7  | -1.3  | 1.5  | 0.82 Hz |

The three sets give similar results: evaluated at the canonical backbone angles,
they predict 3.5–3.9 Hz for an α-helix (`φ = -57°`) and 8.7–9.1 Hz for an
antiparallel β-sheet (`φ = -139°`), reproducing the small and large couplings that
make these constants a useful diagnostic of secondary structure.

!!! warning
    The coefficients are only meaningful together with the convention under which
    they were fitted. These sets were fitted against `φ` taken from crystal
    structures, assuming ideal geometry at the Cα (`θ = φ - 60°`), which is the
    convention used by default. Setting `ideal_geometry=false` uses instead the
    H-N-Cα-Hα torsion as it is actually observed in each frame: geometrically
    exact, but no longer consistent with how the coefficients were parametrized,
    since the fit absorbed the error of the ideal-geometry assumption.

Use your own coefficients by building a `KarplusParameters` object:

```julia-repl
julia> p = KarplusParameters(7.09, -1.42, 1.55; phase=-60.0, reference="my fit")

julia> result = j_couplings(sim, atoms; parameters=p)
```

## Periodic boundary conditions

The coordinates are reconstructed in each frame with
[`reconstruct_structure!`](@ref), to undo the chain breaks caused by periodic
boundary conditions. This is a no-op for trajectories without a unit cell, and can
be disabled with `reconstruct_structure=false`. By default the atoms of all the
residues that contribute couplings are reconstructed; a different set can be given
with the `indices` keyword argument.

## Reference functions

```@docs
j_couplings
JCouplings
karplus
KarplusParameters
KarplusHNHA
```
