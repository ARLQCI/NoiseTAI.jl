```@meta
# SPDX-FileCopyrightText: © 2026 Michael Goerz <mail@michaelgoerz.net>
# SPDX-License-Identifier: MIT OR CC-BY-4.0

CurrentModule = NoiseTAI
```

# API

Functions shown with the prefix `NoiseTAI.` in their examples are not exported, so call them with that prefix.

## Index

```@index
Pages = ["api.md"]
```

## Measured spectra and densities

```@docs
SpectralDensity
PSDData
psd_envelope
ContinuedPSD
ModelDensity
deformation_density
translation_density
full_density
deformation_share
rms_acceleration
rms_displacement
low_continuation
upper_slope
breakpoints
```

## Isolators

```@docs
Isolator
HystereticIsolator
ViscousIsolator
TransferFunction
transmissibility
power_transfer
```

## Sampling plans

```@docs
Band
draw_sinusoids
RandomSinusoids
SamplingDensity
UniformSampling
LogUniformSampling
sampling_pdf
sample_frequency
DirectionRule
IndependentDirections
FixedDirection
RandomCommonDirection
amplitude_dimension
amplitude_weights
```

## Realizations

```@docs
NoiseRealization
evaluate
evaluate!
write_trace
restrict
select_bands
amplitudes
frequencies
phases
directions
band_indices
mean_square
```

## Spectral estimates

```@docs
ensemble_psd
EnsemblePSD
expected_periodogram
periodogram
cross_periodogram
hann_window
fourier_frequencies
log_bins
binned
binned_reference
```
