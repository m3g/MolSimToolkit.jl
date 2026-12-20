#
# Langevin dynamics of a structure-based model, with the BAOAB splitting.
#
# Units: lengths in Å, energies in kJ/mol, masses in amu. The time unit that
# follows is sqrt(amu*Å²/(kJ/mol)) = 0.1 ps, so a time step of 0.005 is 0.5 fs
# and a friction of 1.0 is 10 ps⁻¹. Because the energy scale of a
# structure-based model is itself reduced, these are nominal rather than
# physical times.
#
# BAOAB is used rather than the plain velocity-Verlet plus a thermostat because
# it has the smallest configurational-sampling bias of the Langevin splittings
# at a given time step, which is what matters here: nothing in this model is
# meant to reproduce real dynamics, only the correct Boltzmann distribution.
#

"""
    SBMDynamics(top::StructureBasedModel, x0::AbstractVector; kargs...)

Langevin-dynamics sampler of the structure-based model `top`, starting from the
configuration `x0` (a vector of 3D positions, in Å).

## Keyword arguments

- `temperature`: in the reduced units of the model (default: `120.0`).
- `cosolvent`: an [`SBMCosolvent`](@ref), or `nothing` (the default).
- `dt`: time step (default: `0.005`, i.e. 0.5 fs).
- `γ`: friction coefficient (default: `1.0`).
- `cutoff`: cutoff of the non-native repulsion, in Å (default: `Inf`, all pairs).
- `masses`: per-bead masses, in amu (default: those of the topology).
- `seed`: seed of the random number generator.

The forces are the analytic gradients of [`energy`](@ref); see
[`forces!`](@ref). The sampler can be used in place of an [`SBMSimulation`](@ref)
in [`SBMReplicaExchange`](@ref).

## Example

```julia-repl
julia> dyn = SBMDynamics(top, x; temperature=165.0, seed=1);

julia> traj = simulate!(dyn; nsteps=10^6, nequil=10^5, nsample=1000);
```

"""
mutable struct SBMDynamics{C,R<:Random.AbstractRNG}
    const top::StructureBasedModel
    const index::SBMIndex
    const x::Vector{SVector{3,Float64}}
    const v::Vector{SVector{3,Float64}}
    const f::Vector{SVector{3,Float64}}
    const mass::Vector{Float64}
    energy::Float64
    temperature::Float64
    β::Float64
    const cutoff::Float64
    const cosolvent::C
    const dt::Float64
    const γ::Float64
    const rng::R
    nsteps::Int
end

function SBMDynamics(
    top::StructureBasedModel, x0::AbstractVector;
    temperature::Real=120.0,
    cosolvent=nothing,
    dt::Real=0.005,
    γ::Real=1.0,
    cutoff::Real=Inf,
    masses::AbstractVector=top.masses,
    seed=nothing,
    index::SBMIndex=SBMIndex(top),
)
    n = natoms(top)
    length(x0) == n || throw(ArgumentError("""\n
        Got $(length(x0)) initial positions for a topology with $n beads.

    """))
    temperature > 0 || throw(ArgumentError("The temperature must be positive, got $temperature"))
    dt > 0 || throw(ArgumentError("The time step must be positive, got $dt"))
    γ >= 0 || throw(ArgumentError("The friction cannot be negative, got $γ"))
    mass = collect(Float64, masses)
    all(>(0), mass) || throw(ArgumentError("All the masses must be positive."))
    length(mass) == n || throw(ArgumentError("Got $(length(mass)) masses for $n beads."))
    rng = isnothing(seed) ? Random.Xoshiro() : Random.Xoshiro(seed)
    x = [SVector{3,Float64}(xi) for xi in x0]
    v = [zero(SVector{3,Float64}) for _ in 1:n]
    f = [zero(SVector{3,Float64}) for _ in 1:n]
    state = isnothing(cosolvent) ? nothing : _init_cosolvent(cosolvent, top, x, cutoff)
    dyn = SBMDynamics(
        top, index, x, v, f, mass, 0.0, Float64(temperature),
        1 / (boltzmann_constant * temperature), Float64(cutoff), state,
        Float64(dt), Float64(γ), rng, 0,
    )
    _forces!(dyn)
    _maxwell!(dyn)
    return dyn
end

function Base.show(io::IO, ::MIME"text/plain", dyn::SBMDynamics)
    print(io, chomp("""
    SBMDynamics of $(natoms(dyn.top)) beads
        temperature: $(dyn.temperature)
        time step: $(dyn.dt), friction: $(dyn.γ)
        steps: $(dyn.nsteps)
        potential energy: $(round(dyn.energy; digits=3)) kJ/mol
        kinetic energy: $(round(kinetic_energy(dyn); digits=3)) kJ/mol
        $(isnothing(dyn.cosolvent) ? "no cosolvent" : "cosolvent: " * _cosolvent_label(dyn.cosolvent))
    """))
end

"""
    temperature!(dyn::SBMDynamics, temperature::Real)

Sets the temperature of the sampler.

"""
function temperature!(dyn::SBMDynamics, temperature::Real)
    temperature > 0 || throw(ArgumentError("The temperature must be positive, got $temperature"))
    dyn.temperature = Float64(temperature)
    dyn.β = 1 / (boltzmann_constant * temperature)
    return dyn
end

"""
    kinetic_energy(dyn::SBMDynamics)

Kinetic energy, in kJ/mol, of the current velocities.

"""
function kinetic_energy(dyn::SBMDynamics)
    k = 0.0
    for i in eachindex(dyn.v)
        k += dyn.mass[i] * dot(dyn.v[i], dyn.v[i])
    end
    return k / 2
end

"""
    instantaneous_temperature(dyn::SBMDynamics)

Temperature of the current velocities, from the equipartition of the `3N`
degrees of freedom.

"""
instantaneous_temperature(dyn::SBMDynamics) =
    2 * kinetic_energy(dyn) / (3 * length(dyn.v) * boltzmann_constant)

# Maxwell-Boltzmann velocities at the current temperature
function _maxwell!(dyn::SBMDynamics)
    kT = boltzmann_constant * dyn.temperature
    for i in eachindex(dyn.v)
        s = sqrt(kT / dyn.mass[i])
        dyn.v[i] = s * SVector(randn(dyn.rng), randn(dyn.rng), randn(dyn.rng))
    end
    return dyn
end

# Forces and potential energy of the current configuration
function _forces!(dyn::SBMDynamics)
    e = forces!(dyn.f, dyn.top, dyn.x; cutoff=dyn.cutoff, index=dyn.index)
    e += _cosolvent_forces!(dyn)
    dyn.energy = e
    return e
end

_cosolvent_forces!(::SBMDynamics{Nothing}) = 0.0
_cosolvent_forces!(dyn::SBMDynamics{SBMCosolventState}) =
    cosolvent_forces!(dyn.f, dyn.cosolvent, dyn.x)

"""
    step!(dyn::SBMDynamics, nsteps::Integer=1)

Advances the Langevin dynamics by `nsteps` steps of the BAOAB integrator.

"""
function step!(dyn::SBMDynamics, nsteps::Integer=1)
    dt = dyn.dt
    c1 = exp(-dyn.γ * dt)
    c2 = sqrt(1 - c1^2)
    kT = boltzmann_constant * dyn.temperature
    for _ in 1:nsteps
        # B: half kick with the forces of the current configuration
        for i in eachindex(dyn.v)
            dyn.v[i] += (dt / 2) * dyn.f[i] / dyn.mass[i]
        end
        # A: half drift
        for i in eachindex(dyn.x)
            dyn.x[i] += (dt / 2) * dyn.v[i]
        end
        # O: Ornstein-Uhlenbeck update of the velocities
        if dyn.γ > 0
            for i in eachindex(dyn.v)
                s = c2 * sqrt(kT / dyn.mass[i])
                dyn.v[i] = c1 * dyn.v[i] + s * SVector(randn(dyn.rng), randn(dyn.rng), randn(dyn.rng))
            end
        end
        # A: half drift
        for i in eachindex(dyn.x)
            dyn.x[i] += (dt / 2) * dyn.v[i]
        end
        # B: half kick with the forces of the new configuration
        _forces!(dyn)
        for i in eachindex(dyn.v)
            dyn.v[i] += (dt / 2) * dyn.f[i] / dyn.mass[i]
        end
        dyn.nsteps += 1
    end
    return dyn
end

# Propagation interface shared with the Monte-Carlo sampler, used by replica
# exchange: `n` is a number of sweeps for Monte Carlo and of steps here.
propagate!(dyn::SBMDynamics, n::Integer) = step!(dyn, n)
propagate!(sim::SBMSimulation, n::Integer) = sweep!(sim, n)

# The dynamics has no move sizes to adapt
_adapt_moves!(::SBMDynamics, _) = nothing
acceptance_ratio(::SBMDynamics) = 1.0

"""
    total_energy(dyn::SBMDynamics)

Potential energy of the current configuration, recomputed from scratch.

"""
total_energy(dyn::SBMDynamics) =
    energy(dyn.top, dyn.x; cutoff=dyn.cutoff, index=dyn.index) + _cosolvent_total(dyn)

_cosolvent_total(::SBMDynamics{Nothing}) = 0.0
function _cosolvent_total(dyn::SBMDynamics{SBMCosolventState})
    s = dyn.cosolvent
    burial!(s.nbb, s.nsc, s.cb, dyn.x, s.acc)
    return _cosolvent_energy(s)
end

"""
    simulate!(dyn::SBMDynamics; nsteps=10^6, nequil=0, nsample=1000,
              save_positions=false, show_progress=false)

Runs `nsteps` steps of Langevin dynamics, after `nequil` equilibration steps,
sampling the energy, the fraction of native contacts and the radius of gyration
every `nsample` steps. Returns an [`SBMTrajectory`](@ref).

"""
function simulate!(
    dyn::SBMDynamics;
    nsteps::Integer=10^6,
    nequil::Integer=0,
    nsample::Integer=1000,
    save_positions::Bool=false,
    show_progress::Bool=false,
)
    nsample >= 1 || throw(ArgumentError("nsample must be at least 1, got $nsample"))
    traj = SBMTrajectory(dyn.temperature)
    progress = Progress(nequil + nsteps; enabled=show_progress, desc="Running SBM MD: ")
    for _ in 1:nequil
        step!(dyn)
        next!(progress)
    end
    for istep in 1:nsteps
        step!(dyn)
        istep % nsample == 0 && _sample!(traj, dyn, istep, save_positions)
        next!(progress)
    end
    return traj
end

# Replica-exchange hooks: the configurations are swapped by `_exchange!`, which
# leaves the forces of a dynamics replica stale. The velocities are not
# swapped: each replica keeps its own, already thermalized at its own
# temperature.
_after_exchange!(dyn::SBMDynamics) = (_forces!(dyn); nothing)

_exchange_cosolvent!(::SBMDynamics{Nothing}, ::SBMDynamics{Nothing}) = nothing
_exchange_cosolvent!(a::SBMDynamics{SBMCosolventState}, b::SBMDynamics{SBMCosolventState}) =
    _exchange_cosolvent_states!(a.cosolvent, b.cosolvent)

# The dynamics keeps no acceptance statistics
_reset_statistics!(dyn::SBMDynamics) = dyn

@testitem "SBM dynamics" begin
    using MolSimToolkit.StructureBasedModels: energy, sweep!, temperature_ladder
    using MolSimToolkit
    using MolSimToolkit.StructureBasedModels: step!, kinetic_energy, total_energy,
        instantaneous_temperature, boltzmann_constant, temperature!, propagate!
    using PDBTools
    using LazyArtifacts
    using StaticArrays: SVector
    using Statistics: mean

    ats = read_pdb(PDBTools.test_file("1MJC_native.pdb"), "protein")
    top = StructureBasedModel(ats)
    x = [SVector{3,Float64}(position(at)) for at in ats if name(at) == "CA"]

    dyn = SBMDynamics(top, x; temperature=150.0, dt=0.005, seed=1)
    @test dyn.temperature == 150.0
    @test temperature!(dyn, 120.0).β ≈ 1 / (boltzmann_constant * 120.0)
    @test kinetic_energy(dyn) > 0
    @test_throws ArgumentError SBMDynamics(top, x; temperature=-1.0)
    @test_throws ArgumentError SBMDynamics(top, x; dt=0.0)
    @test_throws ArgumentError SBMDynamics(top, x[1:end-1])

    # the running energy is the energy of the current configuration
    d = SBMDynamics(top, x; temperature=150.0, dt=0.005, seed=2)
    step!(d, 2000)
    @test d.energy ≈ total_energy(d) rtol = 1e-10
    @test d.nsteps == 2000

    # without friction the total energy is conserved
    nve = SBMDynamics(top, x; temperature=120.0, γ=0.0, dt=0.002, seed=3)
    e0 = nve.energy + kinetic_energy(nve)
    step!(nve, 5000)
    e1 = nve.energy + kinetic_energy(nve)
    @test abs(e1 - e0) < 0.01 * abs(e0)

    # the thermostat samples the right kinetic temperature
    th = SBMDynamics(top, x; temperature=165.0, dt=0.005, γ=1.0, seed=4)
    step!(th, 10000)
    Ts = [(step!(th, 10); instantaneous_temperature(th)) for _ in 1:2000]
    @test mean(Ts) ≈ 165.0 rtol = 0.05

    # with a cosolvent the running energy stays consistent as well
    dc = SBMDynamics(top, x; temperature=160.0, dt=0.005, seed=5,
        cosolvent=SBMCosolvent("urea"; concentration=2.0))
    step!(dc, 2000)
    @test dc.energy ≈ total_energy(dc) rtol = 1e-10

    # deep in the folded basin the dynamics and the Monte-Carlo sampler agree
    md = SBMDynamics(top, x; temperature=130.0, dt=0.005, γ=1.0, seed=6)
    step!(md, 20000)
    Qmd = [(step!(md, 50); fraction_of_native_contacts(top, md.x)) for _ in 1:1000]
    mc = SBMSimulation(top, x; temperature=130.0, seed=6)
    simulate!(mc; nsweeps=200, nequil=2000, nsample=200)
    Qmc = [(sweep!(mc, 5); fraction_of_native_contacts(top, mc.x)) for _ in 1:1000]
    @test mean(Qmd) ≈ mean(Qmc) atol = 0.03

    # the dynamics can be used as the sampler of a replica exchange
    remd = SBMReplicaExchange(top, x, temperature_ladder(140.0, 170.0, 4);
        sampler=SBMDynamics, nexchange=200, parallel=false, seed=7, dt=0.005)
    trajs = simulate!(remd; nsweeps=20000, nequil=2000, nsample=1000)
    @test length(trajs) == 4
    @test all(t -> length(t) > 0, trajs)
    @test sum(remd.naccepted) > 0
    @test propagate!(remd.replicas[1], 10) === remd.replicas[1]

    # the driver: equilibration first, then one sample every `nsample` steps
    using MolSimToolkit.StructureBasedModels: acceptance_ratio
    sd = SBMDynamics(top, x; temperature=150.0, dt=0.005, seed=8)
    traj = simulate!(sd; nsteps=2000, nequil=500, nsample=100, save_positions=true)
    @test length(traj) == 20
    @test length(traj.positions) == 20
    @test traj.temperature == 150.0
    @test sd.nsteps == 2500
    @test all(isfinite, traj.energy)
    @test_throws ArgumentError simulate!(sd; nsteps=10, nsample=0)
    # the dynamics accepts every step, which is what replica exchange reads
    @test acceptance_ratio(sd) == 1.0
    @test occursin("SBMDynamics of $(length(x)) beads", sprint(show, MIME"text/plain"(), sd))
    @test occursin("no cosolvent", sprint(show, MIME"text/plain"(), sd))
    @test occursin("urea", sprint(show, MIME"text/plain"(), dc))
end
