export KarplusParameters
export KarplusHNHA
export karplus
export JCouplings
export j_couplings

"""
    KarplusParameters(A, B, C; phase=-60.0, reference="")

Coefficients of a Karplus equation, of the form

```
J(θ) = A cos²(θ) + B cos(θ) + C,    with θ = angle + phase
```

where `angle` is the torsion the coupling is parametrized against (the backbone
angle `φ`, for the couplings of [`KarplusHNHA`](@ref)), and `phase` is the offset
between that torsion and the torsion of the coupled nuclei. Angles are in degrees.

Build your own set with, e.g., `KarplusParameters(6.51, -1.76, 1.60; phase=-60.0)`,
and pass it to [`karplus`](@ref) or [`j_couplings`](@ref). Sets from the literature
are collected in [`KarplusHNHA`](@ref).

!!! warning
    `A`, `B` and `C` are only meaningful together with the convention under which
    they were fitted. The sets of [`KarplusHNHA`](@ref) were fitted against `φ`
    taken from crystal structures, assuming ideal geometry at the `Cα`
    (`θ = φ - 60°`); this is the convention `j_couplings` uses by default.

# Example

```jldoctest
julia> using MolSimToolkit

julia> p = KarplusParameters(6.51, -1.76, 1.60; phase=-60.0)
KarplusParameters: J(θ) = A cos²(θ) + B cos(θ) + C, with θ = angle + phase
    A = 6.51; B = -1.76; C = 1.6
    phase = -60.0°
    reference: (user-defined)

julia> karplus(p, -57.0) # J for φ = -57° (α-helix), in Hz
3.7407822833296023
```

"""
struct KarplusParameters{T<:Real}
    A::T
    B::T
    C::T
    phase::T
    reference::String
end

function KarplusParameters(
    A::Real, B::Real, C::Real;
    phase::Real=-60.0,
    reference::AbstractString="",
)
    A, B, C, phase = promote(float(A), float(B), float(C), float(phase))
    return KarplusParameters(A, B, C, phase, String(reference))
end

function Base.show(io::IO, ::MIME"text/plain", p::KarplusParameters)
    print(io, chomp("""
    KarplusParameters: J(θ) = A cos²(θ) + B cos(θ) + C, with θ = angle + phase
        A = $(p.A); B = $(p.B); C = $(p.C)
        phase = $(p.phase)°
        reference: $(isempty(p.reference) ? "(user-defined)" : p.reference)
    """))
end

"""
    KarplusHNHA

Named tuple of `KarplusParameters` from the literature for the ³J(HN,Hα) coupling,
all of the form `J(φ) = A cos²(φ + phase) + B cos(φ + phase) + C`:

| set                       | A    | B     | C     | phase  | rmsd    |
|:--------------------------|:-----|:------|:------|:-------|:--------|
| `pardi_1984`              | 6.4  | -1.4  | 1.9   | -60    | 0.76 Hz |
| `ludvigsen_1991`          | 6.7  | -1.3  | 1.5   | -60    | 0.82 Hz |
| `vuister_bax_1993`        | 6.51 | -1.76 | 1.60  | -60    | 0.73 Hz |
| `hu_bax_1997_xray`        | 6.47 | -1.43 | 2.03  | -60    | 0.70 Hz |
| `hu_bax_1997`             | 7.09 | -1.42 | 1.55  | -60    | 0.39 Hz |
| `schmidt_1999_flavodoxin` | 7.90 | -1.05 | 0.65  | -60    |         |
| `bruschweiler_case_1994`  | 9.5  | -1.4  | 0.3   | -60    |         |
| `case_2000_dft1`          | 9.44 | -1.53 | -0.07 | -60    |         |
| `case_2000_dft2`          | 9.14 | -2.28 | -0.29 | -64.51 |         |

The default of [`j_couplings`](@ref) is `vuister_bax_1993`.

The first five sets are *empirical*: they were obtained by matching ³J couplings
measured in solution to the `φ` angles of a crystal structure (Staphylococcal
nuclease for `vuister_bax_1993`, `pardi_1984` and `ludvigsen_1991`, with the rmsd
of all three taken from Vuister & Bax (1993) for the same 86 residues; ubiquitin
for `hu_bax_1997_xray`). `hu_bax_1997` is instead fitted against `φ` angles derived
self-consistently from five other `φ`-related couplings of ubiquitin, and is the
set usually quoted from that work. `schmidt_1999_flavodoxin` is the empirical set
for flavodoxin, as tabulated by Case et al. (2000).

The last three sets are *static*, or "zero-motion", curves, and are discussed
below: `bruschweiler_case_1994` is the curve extrapolated to zero motion from the
scatter of the empirical sets, and `case_2000_dft1`/`case_2000_dft2` are the DFT
curves computed by Case et al. (2000) for the Ace-Ala-NMe and Ala-Ala-NH₂
dipeptides, which closely match that extrapolation.

# Empirical or static coefficients?

The empirical sets span `A` from 6.4 to 7.9 Hz, and the static ones cluster near
9.5 Hz. The difference is not noise. Brüschweiler & Case (1994) explained the
scatter among the empirical curves as *differential angular averaging*: a curve
fitted to couplings measured on a flexible molecule, against a single static
structure, absorbs the motional averaging of `φ` into its coefficients, and so
comes out flattened by an amount that depends on how mobile the molecule is. Case
et al. (2000) found their DFT curves, computed on rigid geometries, to closely
match the zero-motion extrapolation, which supports that interpretation.

This matters for a trajectory, because [`j_couplings`](@ref) averages the coupling
over the frames explicitly:

- a *static* set (`bruschweiler_case_1994`, `case_2000_dft1`, `case_2000_dft2`) is
  the choice consistent with that averaging, since the motion is accounted for by
  the ensemble itself;
- an *empirical* set applies the motional narrowing a second time, on top of the
  averaging over frames, and so compresses the range of the computed `⟨J⟩`.

The effect grows with the flexibility of the molecule, and is therefore largest
exactly where the couplings are most interesting, such as a short or disordered
peptide. Note, however, that most published comparisons of simulations with
experimental ³J couplings use an empirical set, so an empirical set is the choice
that is comparable with that literature; the default of `j_couplings` is
`vuister_bax_1993` for that reason, not because it is the most appropriate for an
ensemble average.

Independently of this choice, the Karplus relation itself carries an uncertainty of
about 1-2 Hz (Smith et al., 2021).

# Glycine

None of these sets is specific to glycine, and none of the works above reports
glycine-specific coefficients: Vuister & Bax *included* glycine residues in their
fit, describing the coupling to the second Hα with the same curve and `φ` offset by
120°. This is the convention [`j_couplings`](@ref) follows, which is why no
separate glycine coefficients are provided here. Pass your own
[`KarplusParameters`](@ref) to use a different parametrization.

# References

- Pardi, Billeter & Wüthrich, *J. Mol. Biol.* **180**, 741-751 (1984), and
  Ludvigsen et al., as quoted and tested by Vuister & Bax (1993).
- Vuister & Bax, *J. Am. Chem. Soc.* **115**, 7772-7777 (1993).
- Brüschweiler & Case, *J. Am. Chem. Soc.* **116**, 11199-11200 (1994).
- Hu & Bax, *J. Am. Chem. Soc.* **119**, 6360-6368 (1997), Table 2.
- Schmidt, Blümel, Löhr & Rüterjans, *J. Biomol. NMR* (1999), as tabulated by
  Case et al. (2000).
- Case, Scheurer & Brüschweiler, *J. Am. Chem. Soc.* **122**, 10390-10397 (2000),
  Table 1.
- Smith, van Gunsteren, Stankiewicz & Hansen, *J. Biomol. NMR* **75**, 39-70
  (2021).

# Example

```jldoctest
julia> using MolSimToolkit

julia> KarplusHNHA.vuister_bax_1993.A
6.51

julia> keys(KarplusHNHA)
(:pardi_1984, :ludvigsen_1991, :vuister_bax_1993, :hu_bax_1997_xray, :hu_bax_1997, :schmidt_1999_flavodoxin, :bruschweiler_case_1994, :case_2000_dft1, :case_2000_dft2)

julia> karplus(KarplusHNHA.vuister_bax_1993, -139.0) # empirical, β-sheet φ
9.084087696044678

julia> karplus(KarplusHNHA.bruschweiler_case_1994, -139.0) # static curve
10.116777085470973
```

"""
const KarplusHNHA = (
    pardi_1984=KarplusParameters(6.4, -1.4, 1.9; phase=-60.0,
        reference="Pardi et al. (1984), as quoted and tested by Vuister & Bax (1993); rmsd 0.76 Hz"),
    ludvigsen_1991=KarplusParameters(6.7, -1.3, 1.5; phase=-60.0,
        reference="Ludvigsen et al., as quoted and tested by Vuister & Bax (1993); rmsd 0.82 Hz"),
    vuister_bax_1993=KarplusParameters(6.51, -1.76, 1.60; phase=-60.0,
        reference="Vuister & Bax, J. Am. Chem. Soc. 115, 7772-7777 (1993); rmsd 0.73 Hz"),
    hu_bax_1997_xray=KarplusParameters(6.47, -1.43, 2.03; phase=-60.0,
        reference="Hu & Bax, J. Am. Chem. Soc. 119, 6360-6368 (1997), Table 2, ubiquitin X-ray φ; rmsd 0.70 Hz"),
    hu_bax_1997=KarplusParameters(7.09, -1.42, 1.55; phase=-60.0,
        reference="Hu & Bax, J. Am. Chem. Soc. 119, 6360-6368 (1997), Table 2, ubiquitin solution φ; rmsd 0.39 Hz"),
    schmidt_1999_flavodoxin=KarplusParameters(7.90, -1.05, 0.65; phase=-60.0,
        reference="Schmidt et al., J. Biomol. NMR (1999), flavodoxin, as tabulated by Case et al. (2000), Table 1"),
    bruschweiler_case_1994=KarplusParameters(9.5, -1.4, 0.3; phase=-60.0,
        reference="Brüschweiler & Case, J. Am. Chem. Soc. 116, 11199-11200 (1994); \"zero-motion\" curve, extrapolated"),
    case_2000_dft1=KarplusParameters(9.44, -1.53, -0.07; phase=-60.0,
        reference="Case et al., J. Am. Chem. Soc. 122, 10390-10397 (2000), Table 1, DFT 1 (Ace-Ala-NMe); static curve"),
    case_2000_dft2=KarplusParameters(9.14, -2.28, -0.29; phase=-64.51,
        reference="Case et al., J. Am. Chem. Soc. 122, 10390-10397 (2000), Table 1, DFT 2 (Ala-Ala-NH2); static curve"),
)

"""
    karplus(p::KarplusParameters, angle::Real; degrees=true)

Evaluates the Karplus equation defined by `p` at the torsion `angle`, returning the
coupling constant in Hz. The `phase` of `p` is added to `angle` before evaluating
the equation. Set `degrees=false` if `angle` is given in radians.

# Example

```jldoctest
julia> using MolSimToolkit

julia> karplus(KarplusHNHA.vuister_bax_1993, -57.0) # φ of an α-helix
3.7407822833296023

julia> karplus(KarplusHNHA.vuister_bax_1993, -139.0) # φ of an antiparallel β-sheet
9.084087696044678
```

"""
function karplus(p::KarplusParameters, angle::Real; degrees::Bool=true)
    θ = (degrees ? float(angle) : rad2deg(angle)) + p.phase
    return _karplus(p.A, p.B, p.C, θ)
end

# Karplus equation evaluated at the torsion `θ` (in degrees), with the phase of the
# parametrization already included in `θ`.
function _karplus(A::Real, B::Real, C::Real, θ::Real)
    c = cosd(θ)
    return A * c^2 + B * c + C
end

#
# Internal: the data needed to compute one coupling along the trajectory.
# `phi` holds the indices of the atoms of the φ torsion (C(i-1), N, CA, C) and
# `theta` those of the torsion of the coupled nuclei themselves (HN, N, CA, HA).
# `offset` is the offset, in degrees, of the branch of the Karplus curve this Hα
# follows, relative to the phase of the parameters: 0 or ±120 (`_assign_branches!`).
#
struct HNHACoupling
    label::String
    resnum::Int
    phi::NTuple{4,Int}
    theta::NTuple{4,Int}
    offset::Float64
end

_fetch(res, names) = findfirst(at -> PDBTools.name(at) in names, res)

# Circular distance between two angles, in degrees
_angle_distance(a, b) = abs(rem(a - b, 360, RoundNearest))

#
# Builds the list of couplings of a protein selection. Residues without a
# preceding residue in the same chain (no φ), or lacking HN, N, CA, C or any Hα,
# are skipped.
#
function _hn_ha_couplings(
    atoms::AbstractVector{<:PDBTools.Atom};
    hn_names=("HN", "H", "H1", "HN1"),
    ha_names=("HA", "HA1", "HA2", "HA3"),
)
    couplings = HNHACoupling[]
    residues = collect(PDBTools.eachresidue(atoms))
    for ires in firstindex(residues)+1:lastindex(residues)
        res = residues[ires]
        prev = residues[ires-1]
        PDBTools.isprotein(res) && PDBTools.isprotein(prev) || continue
        # require consecutive residues of the same chain, to have a well defined φ
        PDBTools.chain(res) == PDBTools.chain(prev) || continue
        PDBTools.resnum(res) == PDBTools.resnum(prev) + 1 || continue
        iCprev = _fetch(prev, ("C",))
        iHN = _fetch(res, hn_names)
        iN = _fetch(res, ("N",))
        iCA = _fetch(res, ("CA",))
        iC = _fetch(res, ("C",))
        any(isnothing, (iCprev, iHN, iN, iCA, iC)) && continue
        iHAs = findall(at -> PDBTools.name(at) in ha_names, res)
        isempty(iHAs) && continue
        phi = (
            PDBTools.index(prev[iCprev]), PDBTools.index(res[iN]),
            PDBTools.index(res[iCA]), PDBTools.index(res[iC]),
        )
        for iHA in iHAs
            theta = (
                PDBTools.index(res[iHN]), PDBTools.index(res[iN]),
                PDBTools.index(res[iCA]), PDBTools.index(res[iHA]),
            )
            label = "$(PDBTools.resname(res))$(PDBTools.resnum(res))-$(PDBTools.name(res[iHA]))"
            # the offset is assigned below, from the geometry of the first frame
            push!(couplings, HNHACoupling(label, PDBTools.resnum(res), phi, theta, 0.0))
        end
    end
    return couplings
end

#
# Assigns, to each Hα, the branch of the Karplus curve it follows, as an offset of
# 0 or ±120° from the `phase` of the parameters: the geminal Hα of a glycine are
# 120° apart on the same curve (Vuister & Bax, 1993, offset the backbone angle φ by
# 120° for the second Hα of their glycines).
#
# A residue with a single Hα takes offset 0, which is what the `phase` of a
# parametrization means: for an L-amino acid, the stereochemistry at the Cα fixes
# the Hα on one branch. A glycine has no stereocenter and both branches occur, so
# the assignment is made from the geometry: each Hα takes the offset whose ideal
# torsion, φ + phase + offset, is closest to the H-N-CA-HA torsion actually
# observed in the frame. This amounts to a stereospecific assignment of the geminal
# protons, and makes the result independent of which of the two branches the
# `phase` of the given parameters happens to refer to.
#
function _assign_branches!(
    couplings::Vector{HNHACoupling}, p::AbstractVector, phase::Real,
)
    nres = Dict{Int,Int}()
    for c in couplings
        nres[c.resnum] = get(nres, c.resnum, 0) + 1
    end
    for (i, c) in enumerate(couplings)
        nres[c.resnum] == 1 && continue # single Hα: the phase of the parametrization
        φ = dihedral(p[c.phi[1]], p[c.phi[2]], p[c.phi[3]], p[c.phi[4]])
        θ = dihedral(p[c.theta[1]], p[c.theta[2]], p[c.theta[3]], p[c.theta[4]])
        offset = argmin(δ -> _angle_distance(θ, φ + phase + δ), (0.0, 120.0, -120.0))
        couplings[i] = HNHACoupling(c.label, c.resnum, c.phi, c.theta, offset)
    end
    # Two geminal Hα assigned to the same branch means the geometry at the Cα is not
    # the expected one, and the couplings would be indistinguishable: warn, because
    # the stereospecific assignment is then not meaningful.
    assigned = Dict{Tuple{Int,Float64},Int}()
    for c in couplings
        nres[c.resnum] == 1 && continue
        key = (c.resnum, c.offset)
        assigned[key] = get(assigned, key, 0) + 1
        if assigned[key] > 1
            @warn """\n
                Two Hα of residue $(c.resnum) were assigned the same branch of the Karplus
                curve (offset $(c.offset)°). The geometry at the Cα of this residue is not
                the expected one, and the stereospecific assignment of its geminal protons
                is not meaningful. Check the structure of this residue.
            """ _file = nothing
        end
    end
    return couplings
end

"""
    JCouplings

Result of [`j_couplings`](@ref). Fields:

- `labels::Vector{String}`: identifier of each coupling, as `"GLY7-HA1"`.
- `phases::Vector{Float64}`: the phase, in degrees, of the Karplus curve assigned
  to each coupling (`-60.0` or, for the second Hα of a glycine, `+60.0`).
- `J::Matrix{T}`: the coupling constants, in Hz, with `J[iframe, icoupling]` the
  value in frame `iframe`. Averaging over the first dimension gives `⟨J⟩`.
- `parameters::KarplusParameters{T}`: the Karplus parameters used.

`mean(result)` returns the vector of `⟨J⟩` of each coupling. Index the `J` matrix
directly to feed the per-frame values to other analyses, such as `BlockAverages`.

"""
struct JCouplings{T<:Real}
    labels::Vector{String}
    phases::Vector{Float64}
    J::Matrix{T}
    parameters::KarplusParameters{T}
end

mean(jc::JCouplings) = [mean(@view jc.J[:, i]) for i in axes(jc.J, 2)]

Base.length(jc::JCouplings) = length(jc.labels)

function Base.show(io::IO, ::MIME"text/plain", jc::JCouplings)
    μ = [mean(@view jc.J[:, i]) for i in axes(jc.J, 2)]
    σ = length(axes(jc.J, 1)) > 1 ? [std(@view jc.J[:, i]) for i in axes(jc.J, 2)] :
        zeros(eltype(jc.J), length(μ))
    print(io, chomp(
        """
        -------------------------------------------------------------------
        JCouplings: ³J(HN,Hα) coupling constants, in Hz
        -------------------------------------------------------------------
        Number of couplings: $(length(jc.labels))
        Number of frames: $(size(jc.J, 1))
        Karplus parameters: A = $(jc.parameters.A), B = $(jc.parameters.B), C = $(jc.parameters.C)
        reference: $(isempty(jc.parameters.reference) ? "(user-defined)" : jc.parameters.reference)

        ⟨J⟩ ± std of each coupling:
        """
    ))
    nshow = min(length(jc.labels), 10)
    for i in 1:nshow
        @printf(io, "\n  %-16s phase = %+5.1f°  ⟨J⟩ = %6.2f ± %5.2f", 
            jc.labels[i], jc.phases[i], μ[i], σ[i])
    end
    if length(jc.labels) > nshow
        print(io, "\n  ⋮ ($(length(jc.labels) - nshow) more)")
    end
    print(io, "\n-------------------------------------------------------------------")
end

"""
    j_couplings(simulation::Simulation, atoms::AbstractVector{<:PDBTools.Atom};
        parameters=KarplusHNHA.vuister_bax_1993,
        ideal_geometry=true,
        reconstruct_structure=true,
        indices=nothing,
        hn_names=("HN", "H", "H1", "HN1"),
        ha_names=("HA", "HA1", "HA2", "HA3"),
        silent=false,
    )

Computes the ³J(HN,Hα) coupling constants, in Hz, of the protein residues of
`atoms`, for every frame of `simulation`, using the Karplus equation. Returns a
[`JCouplings`](@ref) object.

The coupling is computed *for each frame* and the per-frame values are returned,
because `⟨J(φ)⟩` and `J(⟨φ⟩)` differ substantially for a flexible peptide: the
Karplus equation is non-linear, and `φ` is a circular variable, for which a plain
average is not meaningful. Average the `J` field over its first dimension to obtain
`⟨J⟩`, which is the quantity comparable to experiment.

Glycine residues have two Hα, and therefore two couplings each. They are reported
separately, labelled by the atom names of the Hα, and each is assigned the phase of
the Karplus curve it follows (`-60°` or `+60°`) from the geometry of the first
frame, which amounts to a stereospecific assignment of the geminal protons. Note
that the experimental counterparts are frequently *not* stereospecifically
assigned, in which case only the pair, or its sum, can be compared.

# Keyword arguments

- `parameters`: the [`KarplusParameters`](@ref) to use. Defaults to the set of
  Vuister & Bax (1993); see [`KarplusHNHA`](@ref) for the other sets available, and
  build a `KarplusParameters` object to use coefficients of your own. The `phase` of
  the given parameters is used for the Hα following the first branch of the curve,
  and `phase + 120°` for the second Hα of a glycine.
- `ideal_geometry`: if `true` (the default), the coupling is obtained from the
  backbone angle `φ` and the `phase`, as the Karplus coefficients of the literature
  were fitted. If `false`, it is obtained from the H-N-Cα-Hα torsion as it is
  actually observed in each frame, which is geometrically exact but no longer
  consistent with how the coefficients were parametrized.
- `reconstruct_structure`: if `true` (the default), the coordinates are
  reconstructed with [`reconstruct_structure!`](@ref) in each frame, to undo the
  chain breaks caused by periodic boundary conditions. Has no effect if the
  trajectory has no unit cell.
- `indices`: the indices of the atoms to reconstruct. By default, all the atoms of
  the residues that contribute couplings.
- `hn_names`, `ha_names`: the atom names recognized as the amide and the alpha
  hydrogens, to support different force-field naming conventions.
- `silent`: set to `true` to suppress the progress bar.

# Example

```jldoctest; filter = r"([0-9]+\\.[0-9]{2})[0-9]+" => s"\\1***"
julia> using MolSimToolkit, MolSimToolkit.Testing, LazyArtifacts, PDBTools

julia> sim = Simulation(test_file("protein_tmao.pdb"), test_file("protein_tmao.dcd"));

julia> atoms = read_pdb(test_file("protein_tmao.pdb"), "protein and resnum <= 8");

julia> result = j_couplings(sim, atoms; silent=true);

julia> result.labels
8-element Vector{String}:
 "CYS2-HA"
 "ASP3-HA"
 "TYR4-HA"
 ⋮
 "GLY7-HA2"
 "SER8-HA"

julia> result.phases # GLY7 has one Hα on each branch of the curve
8-element Vector{Float64}:
 -60.0
 -60.0
 -60.0
   ⋮
 -60.0
 -60.0

julia> mean(result) # ⟨J⟩ of each coupling, in Hz
8-element Vector{Float64}:
 7.094991077547938
 5.179680223030724
 9.63534740903844
 ⋮
 5.999326820858597
 8.697797382431826
```

"""
function j_couplings(
    simulation::Simulation,
    atoms::AbstractVector{<:PDBTools.Atom};
    parameters::KarplusParameters=KarplusHNHA.vuister_bax_1993,
    ideal_geometry::Bool=true,
    reconstruct_structure::Bool=true,
    indices::Union{Nothing,AbstractVector{<:Integer}}=nothing,
    hn_names=("HN", "H", "H1", "HN1"),
    ha_names=("HA", "HA1", "HA2", "HA3"),
    silent::Bool=false,
)
    couplings = _hn_ha_couplings(atoms; hn_names, ha_names)
    if isempty(couplings)
        throw(ArgumentError("""\n
            Could not find any residue with a complete set of C(i-1), N, CA, C, HN and HA atoms.
            Check the selection, and the `hn_names` and `ha_names` keyword arguments: the
            amide and alpha hydrogens of the selection are named, respectively,
            $(unique(PDBTools.name.(filter(at -> startswith(PDBTools.name(at), "H"), atoms)))).
        """))
    end
    # Atoms to be reconstructed: all the atoms of the residues involved
    reconstruct_indices = if isnothing(indices)
        resnums = Set(c.resnum for c in couplings)
        for c in couplings
            push!(resnums, c.resnum - 1)
        end
        sort!(PDBTools.index.(filter(at -> PDBTools.resnum(at) in resnums, atoms)))
    else
        collect(indices)
    end
    aux_inds = similar(reconstruct_indices)

    first_frame!(simulation)
    p = positions(current_frame(simulation))
    if reconstruct_structure
        reconstruct_structure!(p, reconstruct_indices, unitcell(current_frame(simulation)); aux_inds)
    end
    _assign_branches!(couplings, p, parameters.phase)
    # phase of the curve actually used for each coupling
    phases = [parameters.phase + c.offset for c in couplings]

    T = eltype(eltype(p))
    J = zeros(T, length(simulation), length(couplings))
    silent || (prog = Progress(length(simulation)))
    first_frame!(simulation)
    for (iframe, frame) in enumerate(simulation)
        x = positions(frame)
        if reconstruct_structure
            reconstruct_structure!(x, reconstruct_indices, unitcell(frame); aux_inds)
        end
        for (i, c) in enumerate(couplings)
            θ = if ideal_geometry
                dihedral(x[c.phi[1]], x[c.phi[2]], x[c.phi[3]], x[c.phi[4]]) + phases[i]
            else
                # the observed torsion of the coupled nuclei: no phase to apply
                dihedral(x[c.theta[1]], x[c.theta[2]], x[c.theta[3]], x[c.theta[4]])
            end
            J[iframe, i] = _karplus(parameters.A, parameters.B, parameters.C, θ)
        end
        silent || next!(prog)
    end
    return JCouplings(
        [c.label for c in couplings],
        phases,
        J,
        KarplusParameters(T(parameters.A), T(parameters.B), T(parameters.C),
            T(parameters.phase), parameters.reference),
    )
end

@testitem "karplus / j_couplings" begin
    using MolSimToolkit
    using MolSimToolkit.Testing, LazyArtifacts
    using PDBTools
    using Statistics: mean, std

    # Extrema of J = A cos²θ + B cos θ + C over all θ: the vertex of the parabola in
    # cos θ, if it falls within [-1,1], and the values at cos θ = ±1 otherwise.
    function minimum_karplus(p)
        v = -p.B / (2 * p.A)
        return -1 <= v <= 1 ? p.C - p.B^2 / (4 * p.A) : min(p.A + p.B + p.C, p.A - p.B + p.C)
    end
    maximum_karplus(p) = max(p.A + p.B + p.C, p.A - p.B + p.C,
        -1 <= -p.B / (2 * p.A) <= 1 ? p.C - p.B^2 / (4 * p.A) : -Inf)

    # Karplus equation itself, against the parametrization of Vuister & Bax (1993):
    # J(φ) = A cos²(φ-60) + B cos(φ-60) + C
    p = KarplusHNHA.vuister_bax_1993
    @test (p.A, p.B, p.C, p.phase) == (6.51, -1.76, 1.60, -60.0)
    for φ in (-180.0, -139.0, -57.0, 0.0, 75.0, 180.0)
        @test karplus(p, φ) ≈ 6.51 * cosd(φ - 60)^2 - 1.76 * cosd(φ - 60) + 1.60
    end
    @test karplus(p, 60.0) ≈ p.A + p.B + p.C # θ = 0
    @test karplus(p, π / 3; degrees=false) ≈ karplus(p, 60.0)
    # user-defined parameters
    q = KarplusParameters(7.0, -1.0, 1.5; phase=0.0)
    @test karplus(q, 0.0) ≈ 7.5
    @test KarplusParameters(6, -2, 1).phase == -60.0 # integers are promoted
    @test KarplusParameters(6, -2, 1) isa KarplusParameters{Float64}

    sim = Simulation(test_file("protein_tmao.pdb"), test_file("protein_tmao.dcd"))
    atoms = read_pdb(test_file("protein_tmao.pdb"), "protein and resnum <= 8")
    r = j_couplings(sim, atoms; silent=true)

    @test length(r) == 8
    @test size(r.J) == (20, 8)
    @test r.labels == ["CYS2-HA", "ASP3-HA", "TYR4-HA", "THR5-HA", "CYS6-HA",
        "GLY7-HA1", "GLY7-HA2", "SER8-HA"]
    @test mean(r) ≈ [7.094991077547938, 5.179680223030724, 9.63534740903844,
        9.249965727778193, 9.547903029605422, 4.40018611598321,
        5.999326820858597, 8.697797382431826] atol = 1e-5

    # The glycine gets two couplings, one on each branch of the curve; every other
    # residue has a single Hα and stays on the first branch.
    @test count(==("GLY7"), first.(split.(r.labels, "-"))) == 2
    @test r.phases == [-60.0, -60.0, -60.0, -60.0, -60.0, 60.0, -60.0, -60.0]

    # The branch a glycine Hα sits on is fixed by the geometry, not by which of the
    # two branches the phase of the given parameters refers to. So declaring the
    # same curve with phase=+60 must leave both glycine couplings unchanged, while
    # the single-Hα residues follow the phase they were given.
    r60 = j_couplings(sim, atoms; silent=true,
        parameters=KarplusParameters(6.51, -1.76, 1.60; phase=60.0))
    igly = findall(l -> startswith(l, "GLY7"), r.labels)
    @test sort(r60.phases[igly]) == sort(r.phases[igly]) == [-60.0, 60.0]
    @test r60.J[:, igly] ≈ r.J[:, igly]
    inot = setdiff(eachindex(r.labels), igly)
    @test all(r60.phases[inot] .== 60.0)
    @test !(r60.J[:, inot] ≈ r.J[:, inot])

    # Every J must lie within the range of the Karplus curve, [C-B²/4A, A+B+C] for
    # these coefficients, which is the basic sanity check of the equation
    Jmin = minimum_karplus(p)
    Jmax = maximum_karplus(p)
    @test all(Jmin - 1e-8 .<= r.J .<= Jmax + 1e-8)

    # ⟨J(φ)⟩ is not J(⟨φ⟩): the point of returning per-frame values
    inds = [[c.phi...] for c in MolSimToolkit._hn_ha_couplings(atoms)]
    sim_d = Simulation(test_file("protein_tmao.pdb"), test_file("protein_tmao.dcd"))
    phi_mean = average_dihedrals(sim_d, inds)
    @test any(abs.(mean(r) .- karplus.(Ref(p), phi_mean)) .> 1.0)

    # Using the observed H-N-CA-HA torsion instead of the ideal φ + phase: same
    # order of magnitude, but not the same numbers
    r_obs = j_couplings(sim, atoms; silent=true, ideal_geometry=false)
    @test r_obs.labels == r.labels
    @test all(Jmin - 1e-8 .<= r_obs.J .<= Jmax + 1e-8)
    @test !(mean(r_obs) ≈ mean(r))
    @test maximum(abs, mean(r_obs) .- mean(r)) < 4.0

    # Reconstruction of the periodic images must not change a structure that is
    # already whole, and the trajectory has a unit cell
    r_noreconstruct = j_couplings(sim, atoms; silent=true, reconstruct_structure=false)
    @test r_noreconstruct.J ≈ r.J
    @test !isnothing(unitcell(first_frame!(sim)))

    # An explicit set of indices to reconstruct is accepted, and gives the same
    # result for a structure that is whole
    r_inds = j_couplings(sim, atoms; silent=true, indices=index.(atoms))
    @test r_inds.J ≈ r.J
    @test r_inds.labels == r.labels
    # a range, rather than a vector, is also accepted
    r_range = j_couplings(sim, atoms; silent=true,
        indices=minimum(index.(atoms)):maximum(index.(atoms)))
    @test r_range.J ≈ r.J

    # Two Hα assigned to the same branch: the geometry at the Cα is not the expected
    # one and the stereospecific assignment is not meaningful, so it warns. This is
    # what happens when `ha_names` picks up an atom that is not an alpha hydrogen.
    @test_logs (:warn,) (:warn,) match_mode = :any begin
        j_couplings(sim, read_pdb(test_file("protein_tmao.pdb"),
            "protein and resnum <= 3"); silent=true, ha_names=("HA", "HB1", "HB2"))
    end
    # ... and does not warn for the real glycine geometry
    r_nowarn = @test_nowarn j_couplings(sim, atoms; silent=true)
    @test r_nowarn.J ≈ r.J

    # show methods
    using ShowMethodTesting
    @test parse_show(KarplusHNHA.vuister_bax_1993) ≈ """
    KarplusParameters: J(θ) = A cos²(θ) + B cos(θ) + C, with θ = angle + phase
        A = 6.51; B = -1.76; C = 1.6
        phase = -60.0°
        reference: Vuister & Bax, J. Am. Chem. Soc. 115, 7772-7777 (1993); rmsd 0.73 Hz
    """
    @test parse_show(KarplusParameters(7.0, -1.0, 1.5)) ≈ """
    KarplusParameters: J(θ) = A cos²(θ) + B cos(θ) + C, with θ = angle + phase
        A = 7.0; B = -1.0; C = 1.5
        phase = -60.0°
        reference: (user-defined)
    """
    # more than 10 couplings: only the first 10 are listed
    r_many = j_couplings(sim, read_pdb(test_file("protein_tmao.pdb"), "protein and resnum <= 15"); silent=true)
    @test parse_show(r_many) ≈ """
    -------------------------------------------------------------------
    JCouplings: ³J(HN,Hα) coupling constants, in Hz
    -------------------------------------------------------------------
    Number of couplings: 15
    Number of frames: 20
    Karplus parameters: A = 6.51, B = -1.76, C = 1.6
    reference: Vuister & Bax, J. Am. Chem. Soc. 115, 7772-7777 (1993); rmsd 0.73 Hz

    ⟨J⟩ ± std of each coupling:
      CYS2-HA          phase = -60.0°  ⟨J⟩ =   7.09 ±  2.39
      ASP3-HA          phase = -60.0°  ⟨J⟩ =   5.18 ±  2.29
      TYR4-HA          phase = -60.0°  ⟨J⟩ =   9.64 ±  0.27
      THR5-HA          phase = -60.0°  ⟨J⟩ =   9.25 ±  0.83
      CYS6-HA          phase = -60.0°  ⟨J⟩ =   9.55 ±  0.41
      GLY7-HA1         phase = +60.0°  ⟨J⟩ =   4.40 ±  1.47
      GLY7-HA2         phase = -60.0°  ⟨J⟩ =   6.00 ±  1.07
      SER8-HA          phase = -60.0°  ⟨J⟩ =   8.70 ±  1.56
      ASN9-HA          phase = -60.0°  ⟨J⟩ =   9.02 ±  1.24
      CYS10-HA         phase = -60.0°  ⟨J⟩ =   9.24 ±  0.65
      ⋮ (5 more)
    -------------------------------------------------------------------
    """
    # a single frame, where the standard deviation is reported as zero, and user-defined parameters
    sim1 = Simulation(test_file("protein_tmao.pdb"), test_file("protein_tmao.dcd"); frames=[1])
    r1 = j_couplings(sim1, atoms; silent=true, parameters=KarplusParameters(6.51, -1.76, 1.60))
    @test parse_show(r1) ≈ """
    -------------------------------------------------------------------
    JCouplings: ³J(HN,Hα) coupling constants, in Hz
    -------------------------------------------------------------------
    Number of couplings: 8
    Number of frames: 1
    Karplus parameters: A = 6.51, B = -1.76, C = 1.6
    reference: (user-defined)

    ⟨J⟩ ± std of each coupling:
      CYS2-HA          phase = -60.0°  ⟨J⟩ =   5.95 ±  0.00
      ASP3-HA          phase = -60.0°  ⟨J⟩ =   9.87 ±  0.00
      TYR4-HA          phase = -60.0°  ⟨J⟩ =   9.77 ±  0.00
      THR5-HA          phase = -60.0°  ⟨J⟩ =   9.85 ±  0.00
      CYS6-HA          phase = -60.0°  ⟨J⟩ =   9.28 ±  0.00
      GLY7-HA1         phase = +60.0°  ⟨J⟩ =   8.94 ±  0.00
      GLY7-HA2         phase = -60.0°  ⟨J⟩ =   1.49 ±  0.00
      SER8-HA          phase = -60.0°  ⟨J⟩ =   3.87 ±  0.00
    -------------------------------------------------------------------
    """

    # Informative error when the hydrogens cannot be found
    @test_throws ArgumentError j_couplings(sim, atoms; silent=true, ha_names=("HX",))
    @test_throws ArgumentError j_couplings(sim, atoms; silent=true, hn_names=("HX",))

    # Residues without a preceding residue have no φ, and are skipped: residue 1
    # is absent from the labels above, and a single residue yields no coupling
    @test_throws ArgumentError j_couplings(sim,
        read_pdb(test_file("protein_tmao.pdb"), "protein and resnum = 7"); silent=true)

    # A glycine-only selection: both Hα of every glycine, consecutive glycines
    gly = read_pdb(test_file("protein_tmao.pdb"), "protein and resnum >= 70 and resnum <= 71")
    rg = j_couplings(sim, gly; silent=true)
    @test rg.labels == ["GLY71-HA1", "GLY71-HA2"] # 70 has no preceding residue here
    @test sort(rg.phases) == [-60.0, 60.0]
    # Canonical backbone conformations. The ³J(HN,Hα) of an α-helix (≈4 Hz) and of a
    # β-sheet (≈9 Hz) are the textbook diagnostic values, and reproducing them pins
    # down the phase convention: a sign error in the phase would place the helix on
    # the wrong side of the curve. Every set of KarplusHNHA must do so, the static
    # ("zero-motion") ones included.
    for key in keys(KarplusHNHA)
        set = KarplusHNHA[key]
        # ideal right-handed α-helix, φ = -57°: small coupling
        @test 2.0 < karplus(set, -57.0) < 4.5
        # antiparallel β-sheet, φ = -139°: large coupling
        @test 8.0 < karplus(set, -139.0) < 11.0
        # parallel β-sheet, φ = -119°, is near the maximum of the curve
        @test 9.0 < karplus(set, -119.0) <= maximum_karplus(set) + 1e-8
        # the sheet values must be well above the helical ones: this is the
        # diagnostic the couplings are used for
        @test karplus(set, -139.0) - karplus(set, -57.0) > 4.0
        # polyproline II, φ = -75°, is intermediate; the left-handed α-helix,
        # φ = +57°, sits near the local maximum of the curve, at θ ≈ 0, where
        # J ≈ A + B + C
        @test 4.0 < karplus(set, -75.0) < 7.5
        @test 4.0 < karplus(set, 57.0) < 8.5
        @test karplus(set, 57.0) ≈ set.A + set.B + set.C atol = 0.3
        # the curve is bounded
        @test minimum_karplus(set) <= karplus(set, 0.0) <= maximum_karplus(set)
        @test all(minimum_karplus(set) - 1e-8 <= karplus(set, φ) <= maximum_karplus(set) + 1e-8
                  for φ in -180:5.0:180)
    end

    # The five empirical sets must reproduce the textbook diagnostic values within
    # a tight range: ≈4 Hz for an α-helix and ≈9 Hz for an antiparallel β-sheet
    for key in (:pardi_1984, :ludvigsen_1991, :vuister_bax_1993, :hu_bax_1997_xray, :hu_bax_1997)
        set = KarplusHNHA[key]
        @test 3.4 < karplus(set, -57.0) < 4.1
        @test 8.5 < karplus(set, -139.0) < 9.5
    end

    # The static ("zero-motion") curves are not narrowed by motional averaging, so
    # they span a wider range than the empirical ones: this is the whole point of
    # the distinction, and the reason the choice of set matters for an ensemble
    # average. Compare the amplitudes A, and the spans of the curves.
    for key in (:bruschweiler_case_1994, :case_2000_dft1, :case_2000_dft2)
        static = KarplusHNHA[key]
        @test static.A > 9.0
        span(q) = maximum_karplus(q) - minimum_karplus(q)
        @test span(static) > span(KarplusHNHA.vuister_bax_1993)
        @test span(static) > span(KarplusHNHA.hu_bax_1997)
    end
    # the empirical amplitudes all fall below the static ones
    @test all(KarplusHNHA[k].A < 8.0 for k in
              (:pardi_1984, :ludvigsen_1991, :vuister_bax_1993, :hu_bax_1997_xray,
               :hu_bax_1997, :schmidt_1999_flavodoxin))

    # Sets with a phase other than -60° are handled: case_2000_dft2 has -64.51°, and
    # the glycine branch assignment must still resolve to two distinct branches
    r_dft2 = j_couplings(sim, atoms; silent=true, parameters=KarplusHNHA.case_2000_dft2)
    @test length(unique(r_dft2.phases[igly])) == 2
    @test only(diff(sort(r_dft2.phases[igly]))) ≈ 120.0

    # The two glycine branches are the same curve shifted by 120°, so a glycine
    # whose φ is helical puts one Hα near the helical value and the other elsewhere
    pvb = KarplusHNHA.vuister_bax_1993
    @test karplus(pvb, -57.0) ≈ karplus(KarplusParameters(pvb.A, pvb.B, pvb.C; phase=60.0), -177.0)

    # In a poly-glycine the two couplings of a residue are, for any φ, the values of
    # the same curve 120° apart; their difference vanishes only where the curve
    # happens to take the same value at both branches
    p2 = KarplusParameters(pvb.A, pvb.B, pvb.C; phase=60.0)
    @test all(minimum_karplus(pvb) - 1e-8 <= karplus(p2, φ) <= maximum_karplus(pvb) + 1e-8
              for φ in -180:5.0:180)

end
