```@meta
CollapsedDocStrings = true
```

# Native contacts

`native_contacts` computes the residue-residue contact map of a protein structure,
given as a vector of atoms:

```@example native_contacts
using MolSimToolkit, PDBTools, LazyArtifacts

atoms = read_pdb(PDBTools.test_file("1MJC_native.pdb"), "protein")
contacts = native_contacts(atoms)
```

Each contact is a pair of residue indices, in the order in which the residues appear in
the structure. To obtain the residues themselves:

```@example native_contacts
residues = collect(eachresidue(atoms))
i, j = first(contacts)
residues[i], residues[j]
```

Two criteria are available. With `method=:cutoff`, two residues are in contact if any pair
of their heavy atoms is closer than `cutoff`. With `method=:shadow`, the default, a pair of
atoms is not counted if a third atom lies between them, so that only the direct contacts
remain. Here the two are compared, one on each side of the diagonal:

```@example native_contacts
using Plots

shadow = native_contacts(atoms)
cutoff = native_contacts(atoms; method=:cutoff)
limits = (0, length(residues) + 1)
plot(MolSimStyle;
    xlabel="residue", ylabel="residue", legend=:outertop,
    aspect_ratio=1, xlims=limits, ylims=limits, size=(450, 500),
)
scatter!(first.(shadow), last.(shadow); label="shadow ($(length(shadow)))", markersize=3)
scatter!(last.(cutoff), first.(cutoff); label="cutoff ($(length(cutoff)))", markersize=3)
```

These are the contacts that define a [structure-based model](@ref structure_based_models).

```@docs
native_contacts
```
