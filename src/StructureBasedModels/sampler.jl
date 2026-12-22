#
# What the samplers of a structure-based model have in common: Monte Carlo
# (`SBMSimulation`) and Langevin dynamics (`SBMDynamics`). Both carry a model
# (`top`, `index`, `cutoff`, `cosolvent`), a configuration `x` with its running
# `energy`, a `title`, and a `temperature` with the corresponding `β`, and both
# advance through `propagate!(sampler, n)`. That is all replica exchange,
# checkpointing and the recording of a run need of them.
#

"""
    const boltzmann_constant = 0.0083144626

Boltzmann constant in kJ/mol/K, the units in which the energies of the
structure-based models are expressed here. With the SMOG convention of
ε = 1 kJ/mol for the native contacts, the reduced temperatures of the
structure-based model literature (T ≈ 100-130) are recovered.

"""
const boltzmann_constant = 0.0083144626

"""
    SBMSampler

Supertype of the samplers of a structure-based model: [`SBMSimulation`](@ref)
(Monte Carlo) and [`SBMDynamics`](@ref) (Langevin dynamics).

"""
abstract type SBMSampler end

# The checks and the copy of the initial configuration that every sampler does
function _initial_configuration(top::StructureBasedModel, x0::AbstractVector)
    length(x0) == natoms(top) || throw(ArgumentError("""\n
        Got $(length(x0)) initial positions for a topology with $(natoms(top)) beads.

    """))
    return [SVector{3,Float64}(xi) for xi in x0]
end

function _inverse_temperature(temperature::Real)
    temperature > 0 || throw(ArgumentError("The temperature must be positive, got $temperature"))
    return 1 / (boltzmann_constant * temperature)
end

"""
    temperature!(sampler::SBMSampler, temperature::Real)

Sets the temperature of a sampler (and the corresponding `β`).

"""
function temperature!(sampler::SBMSampler, temperature::Real)
    sampler.β = _inverse_temperature(temperature)
    sampler.temperature = temperature
    return sampler
end

"""
    total_energy(sampler::SBMSampler)

Recomputes the potential energy of the current configuration of an
[`SBMSimulation`](@ref) or an [`SBMDynamics`](@ref) from scratch, including the
cosolvent contribution, if any. The samplers keep a running energy
(`sampler.energy`); this function reads nothing but the configuration, and is
therefore what the running energy is checked against.

"""
total_energy(sampler::SBMSampler) =
    energy(sampler.top, sampler.x; cutoff=sampler.cutoff, index=sampler.index) +
    _cosolvent_energy(sampler.cosolvent, sampler.x)

# How a title is shown, wherever one is: quoted, or not at all
_title_label(title::AbstractString) = isempty(title) ? "" : " \"$title\""

#
# A run must take at least one sample: a `Simulation` is its frames, and there
# is no such thing as one with none. `done` is the number of steps that were
# already run, when a run is continued from a checkpoint.
#
function _check_sampling(nsteps::Integer, save_positions::Integer, done::Integer=0)
    save_positions >= 1 || throw(ArgumentError("save_positions must be at least 1, got $save_positions"))
    nsteps ÷ save_positions > done ÷ save_positions || throw(ArgumentError("""\n
        Sampling every $save_positions sweeps from sweep $done to $nsteps would take no sample
        at all, and a simulation of no frames is nothing to return. Lower `save_positions`
        or raise the length of the run.

    """))
    return nothing
end

# The production stage of a single-temperature run, whatever the sampler
function _produce!(
    sampler::SBMSampler, nsteps::Integer, save_positions::Integer,
    trajectory_file::Union{Nothing,AbstractString}, progress::Progress,
)
    samples = SBMSamples{SBMSimulationType}(sampler, trajectory_file)
    try
        for istep in 1:nsteps
            propagate!(sampler, 1)
            istep % save_positions == 0 && _sample!(samples, istep, sampler.x)
            next!(progress)
        end
    finally
        close(samples)
    end
    return MolSimToolkit.Simulation(samples)
end
