#
# What a run of a structure-based model is read for. Nothing here is stored by
# the sampler: the energy, the fraction of native contacts, the radius of
# gyration and the accessible areas are functions of a configuration, so they
# are recomputed from the frames, from the model the trajectory carries.
#
# The cost of recomputing them is a small fraction of the cost of producing
# them -- a step attempts one move per bead -- and the gain is that the
# trajectory is the frames and nothing else, that an analysis added later sees
# the same runs as one that existed when they were made, and that a trajectory
# produced elsewhere, with no table of observables attached, is analysed by the
# same functions.
#
export total_energy

# Every configuration of a simulation, in a buffer that is refilled frame by
# frame: the analyses below differ only in what they do with it. The runs of this
# module have no unit cell, but a trajectory of the same model written by another
# program may, and the chain is then made whole.
function _foreach_configuration(f::F, simulation::SBMSimulationResult) where {F<:Function}
    t = sbm_trajectory(simulation)
    x = Vector{SVector{3,Float64}}(undef, natoms(t.sbm))
    for (iframe, frame) in enumerate(simulation)
        p = MolSimToolkit.positions(frame)
        length(p) == length(x) || throw(ArgumentError("""\n
            The frames hold $(length(p)) positions, but the model has $(length(x)) beads.

        """))
        for i in eachindex(x, p)
            x[i] = SVector{3,Float64}(p[i])
        end
        # the matrix is read directly because `unitcell` warns if there is none, which
        # is the usual case here
        if !all(==(0), frame.unitcell_matrix)
            reconstruct_structure!(x, eachindex(x), MolSimToolkit.unitcell(frame))
        end
        f(iframe, x)
    end
    return simulation
end

"""
    total_energy(simulation::Simulation)

Total energy, in kJ/mol, of each frame of a structure-based model simulation,
including the cosolvent contribution if the run had one. Returns one value per
frame of the current frame range.

It is recomputed from the coordinates with the model, the cutoff and the
cosolvent model that the run used, so it is the energy of the Hamiltonian that
was sampled, not a record kept during the run.

## Example

```julia-repl
julia> s = simulate!(SBMSimulation(sbm, x0; temperature=140.0); nsteps=10^5, save_positions=100);

julia> using Statistics: mean

julia> mean(total_energy(s))
-72.3
```

"""
function total_energy(simulation::SBMSimulationResult)
    t = sbm_trajectory(simulation)
    index = SBMIndex(t.sbm)
    # only the coefficients of the state are used here: the energy is a function
    # of each configuration, with nothing carried from one frame to the next
    state = isnothing(t.cosolvent) ? nothing : SBMCosolventState(t.cosolvent, t.sbm)
    e = Vector{Float64}(undef, length(simulation))
    _foreach_configuration(simulation) do iframe, x
        e[iframe] = energy(t.sbm, x; cutoff=t.cutoff, index) + _cosolvent_energy(state, x)
    end
    return e
end

"""
    fraction_of_native_contacts(simulation::Simulation; γ=1.2)

Fraction `Q` of the native contacts formed in each frame of a structure-based
model simulation. Returns one value per frame of the current frame range.

This is the order parameter a melting curve is built on: the mean of `Q` over
the frames of each rung of a replica-exchange ladder, against the temperature
of the rung.

## Example

```julia-repl
julia> ladder = simulate!(remd; nsteps=10^6, nequil=10^5, save_positions=200);

julia> using Statistics: mean

julia> Q = [mean(fraction_of_native_contacts(s)) for s in ladder];
```

"""
function fraction_of_native_contacts(simulation::SBMSimulationResult; γ::Real=1.2)
    t = sbm_trajectory(simulation)
    q = Vector{Float64}(undef, length(simulation))
    _foreach_configuration(simulation) do iframe, x
        q[iframe] = fraction_of_native_contacts(t.sbm, x; γ)
    end
    return q
end

"""
    radius_of_gyration(simulation::Simulation)

Radius of gyration, in Å, of each frame of a structure-based model simulation.
Returns one value per frame of the current frame range. The beads have equal weights.

"""
function radius_of_gyration(simulation::SBMSimulationResult)
    rg = Vector{Float64}(undef, length(simulation))
    _foreach_configuration(simulation) do iframe, x
        rg[iframe] = MolSimToolkit._radius_of_gyration(x)
    end
    return rg
end

"""
    PDBTools.sasa_particles(simulation::Simulation; params=...)

Solvent accessible surface areas, in Å², of every bead in every frame of a
structure-based model simulation, estimated from the burial of the Cα beads as
`sasa_particles` of a single configuration does.

Returns a `NamedTuple` of three `nbeads × nframes` matrices -- `backbone`,
`sidechain` and `total` -- so that `a.total[i, j]` is the area of bead `i` in
frame `j`. Sum over the first dimension for the molecular area of each frame,
and over the second for the mean area of each residue.

`params` defaults to the [`SBMAccessibilityParameters`](@ref) of the cosolvent
model of the run, if it had one, so that the areas are the ones the simulation
itself was driven by, and to the default parameters otherwise.

## Example

```julia-repl
julia> a = sasa_particles(s);

julia> molecular = vec(sum(a.total; dims=1));   # one area per frame

julia> per_residue = vec(sum(a.sidechain; dims=2)) ./ length(s);
```

"""
function PDBTools.sasa_particles(
    simulation::SBMSimulationResult;
    params::SBMAccessibilityParameters=_accessibility_parameters(sbm_trajectory(simulation)),
)
    t = sbm_trajectory(simulation)
    acc = SBMAccessibility(t.sbm; params)
    n = natoms(t.sbm)
    backbone = Matrix{Float64}(undef, n, length(simulation))
    sidechain = Matrix{Float64}(undef, n, length(simulation))
    _foreach_configuration(simulation) do iframe, x
        bb, sc = accessible_areas(acc, x)
        @views backbone[:, iframe] .= bb
        @views sidechain[:, iframe] .= sc
    end
    return (total=backbone .+ sidechain, backbone=backbone, sidechain=sidechain)
end

_accessibility_parameters(t::SBMTrajectory) = _accessibility_parameters(t.cosolvent)
_accessibility_parameters(::Nothing) = SBMAccessibilityParameters()
_accessibility_parameters(c::SBMCosolvent) = c.params

@testitem "SBM analysis from a Simulation" begin
    using MolSimToolkit
    using MolSimToolkit.StructureBasedModels: natoms, energy, total_energy,
        fraction_of_native_contacts
    using PDBTools
    using LazyArtifacts
    using StaticArrays: SVector
    using Statistics: mean

    ats = read_pdb(PDBTools.test_file("1MJC_native.pdb"), "protein")
    sbm = StructureBasedModel(ats)
    x0 = [SVector{3,Float64}(position(at)) for at in ats if name(at) == "CA"]

    sim = SBMSimulation(sbm, x0; temperature=140.0, seed=1)
    s = simulate!(sim; nsteps=400, save_positions=100)
    @test length(s) == 4
    frames = [[SVector{3,Float64}(p) for p in positions(f)] for f in s]

    # every observable is the one the single-configuration function gives
    @test total_energy(s) ≈ [energy(sbm, x) for x in frames]
    @test fraction_of_native_contacts(s) ≈ [fraction_of_native_contacts(sbm, x) for x in frames]
    @test radius_of_gyration(s) ≈ radius_of_gyration(PlainCoordinates(frames))

    # the areas, frame by frame and bead by bead
    a = sasa_particles(s)
    @test size(a.total) == (natoms(sbm), 4)
    @test a.total ≈ a.backbone .+ a.sidechain
    @test a.total[:, 2] ≈ sasa_particles(sbm, frames[2]).total
    @test vec(sum(a.total; dims=1))[3] ≈ sum(sasa_particles(sbm, frames[3]).total)

    # the frame range is respected
    half = Simulation(MolSimToolkit.StructureBasedModels.sbm_trajectory(s); step=2)
    @test length(radius_of_gyration(half)) == 2
    @test radius_of_gyration(half) ≈ radius_of_gyration(s)[[1, 3]]

    # a periodic trajectory of the same model gives the same results as a whole one
    box = 100.0
    wrapped = [[mod.(p, box) for p in x .+ Ref(SVector(95.0, 0.0, 0.0) - x[1])] for x in frames]
    @test any(x -> any(i -> abs(x[i+1][1] - x[i][1]) > 50, 1:natoms(sbm)-1), wrapped)
    t = sbm_trajectory(s)
    periodic = Simulation(SBMTrajectory(t.title, t.temperature, t.sbm, t.cosolvent, t.cutoff, t.step,
        PlainCoordinates(wrapped; unitcell=[box, box, box])))
    @test radius_of_gyration(periodic) ≈ radius_of_gyration(s)
    @test total_energy(periodic) ≈ total_energy(s)
    @test fraction_of_native_contacts(periodic) == fraction_of_native_contacts(s)

    # with a cosolvent, the energy includes the transfer term
    sc = SBMSimulation(sbm, x0; temperature=140.0, seed=1, cosolvent=SBMCosolvent("urea" => 4.0))
    sw = simulate!(sc; nsteps=400, save_positions=100)
    xc = [[SVector{3,Float64}(p) for p in positions(f)] for f in sw]
    @test total_energy(sw) ≉ [energy(sbm, x) for x in xc]
    @test total_energy(sw)[end] ≈ MolSimToolkit.StructureBasedModels.total_energy(sc) rtol = 1e-8
end
