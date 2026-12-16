# SPDX-FileCopyrightText: © 2026 Michael Goerz <mail@michaelgoerz.net>
#
# SPDX-License-Identifier: MIT

module NoiseTAI

include("psd.jl")
export SpectralDensity, PSDData, psd_envelope

include("isolators.jl")
export Isolator, HystereticIsolator, ViscousIsolator, TransferFunction
export transmissibility, power_transfer

include("density.jl")
export ContinuedPSD, ModelDensity, deformation_share
export full_density, translation_density, deformation_density
export rms_acceleration, rms_displacement

include("sampling.jl")
export SamplingDensity, UniformSampling, LogUniformSampling
export DirectionRule, IndependentDirections, RandomCommonDirection, FixedDirection
export amplitude_dimension, Band, RandomSinusoids, draw_sinusoids, amplitude_weights
export frequencies, phases, directions, band_indices, restrict, select_bands

include("kernel.jl")

include("realization.jl")
export NoiseRealization, evaluate, evaluate!, amplitudes, mean_square

include("write_trace.jl")
export write_trace

include("spectral_estimate.jl")
export ensemble_psd, EnsemblePSD

end
