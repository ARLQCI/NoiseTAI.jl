```@meta
# SPDX-FileCopyrightText: © 2026 Michael Goerz <mail@michaelgoerz.net>
# SPDX-License-Identifier: MIT OR CC-BY-4.0
```

# Overview

The package represents acceleration noise as a sum of sinusoids with random frequencies, phases, and directions. The amplitudes of the sinusoids follow from a [power spectral density](https://en.wikipedia.org/wiki/Spectral_density) (PSD), which the package builds from measured vibration spectra. The [Tutorial](tutorial.md) goes through all steps for one platform, the DC-8 aircraft. The [How-to guides](howto.md) give the code for specific tasks.

This is a variant of the spectral representation method [ShinozukaCS1972, ShinozukaAMR1991](@cite), with frequencies that are random [ChenJAM2013](@cite) instead of evenly spaced.

One such sum is a *realization* of the noise. Its values on a time grid, the input of a simulation, are a *noise trace*. Many independent realizations form an *ensemble*, over which the results of the simulations are averaged.

## The noise model

A realization is a sum of ``M`` sinusoids with random frequencies ``f_k``, phases ``\varphi_k``, and directions ``\vec{n}_k``, which are unit vectors in the plane. It has the acceleration, velocity, and displacement

```math
\begin{aligned}
\vec{a}(t) &= \sum_{k=1}^{M} A_k \cos(\omega_k t + \varphi_k) \vec{n}_k, \\
\vec{u}(t) &= \sum_{k=1}^{M} \frac{A_k}{\omega_k} \sin(\omega_k t + \varphi_k) \vec{n}_k, \\
\vec{s}(t) &= -\sum_{k=1}^{M} \frac{A_k}{\omega_k^2} \cos(\omega_k t + \varphi_k) \vec{n}_k,
\end{aligned}
```

with ``\omega_k = 2\pi f_k``. The phases are uniform in ``[0, 2\pi)``. The frequencies are random numbers in a band ``[f_{\rm lo}, f_{\rm hi})`` with the probability density ``p(f)``, called the sampling density.

The PSD ``S(f)`` of the acceleration, in (m/s²)²/Hz, is one-sided: its integral over positive frequencies is the mean square of the acceleration. In this documentation, "density" without further qualification means a PSD. For background on PSDs and how to measure them, see [BendatPiersol2010](@cite). The sinusoids reproduce ``S(f)`` if their amplitudes are

```math
A_k = \sqrt{\frac{2 d S(f_k)}{M p(f_k)}},
```

where ``d`` is the number of axes over which the noise is distributed: 2 if each sinusoid has its own random direction, and 1 if all sinusoids of a realization have the same direction. There are three rules for the directions. The table gives the resulting spectral densities ``S_{ij}(f)`` of the ensemble, where ``S_{xx}`` and ``S_{yy}`` are the PSDs of the x and y components, and the [cross-spectral density](https://en.wikipedia.org/wiki/Spectral_density#Cross-spectral_density) ``S_{xy}`` measures the correlation between them at each frequency:

| Directions | ``d`` | ``S_{ij}(f)`` |
|:-----------|:------|:--------------|
| independent and uniform on the circle for each sinusoid ([`IndependentDirections`](@ref)) | 2 | ``\delta_{ij} S(f)`` |
| one axis ``\vec{n}``, the same in all realizations ([`FixedDirection`](@ref)) | 1 | ``n_i n_j S(f)`` |
| one axis, the same within a realization but drawn anew for each ([`RandomCommonDirection`](@ref)) | 1 | ``\delta_{ij} S(f)/2`` |

In the last case, the x and y components each have only half of the density along the random axis. To reproduce a spectrum ``S(f)`` measured along one axis of the laboratory, the noise must therefore have the density ``2 S(f)`` along its random axis.

These spectral densities hold for any ``M`` and any ``p(f)``, as averages over the ensemble (see [ChenJAM2013](@cite) for noise along a single axis). A single realization scatters around them, and its rms is not rescaled to a target value. The frequency range can also be divided into several bands, each with its own number of sinusoids ``M_b``, sampling density ``p_b(f)``, and rule for the directions. The bands add as independent noise ([stratified sampling](https://en.wikipedia.org/wiki/Stratified_sampling)).

## The density of a platform

The density that enters the amplitudes is

```math
S(f) = F(f) \alpha_{\rm el}^2(f) S_{\rm PSD}(f),
```

with the density ``S_{\rm PSD}(f)`` of the vibration of the platform, a factor ``F(f)`` for the vibration isolation between the platform and the sensor, and the share ``\alpha_{\rm el}(f)`` of the vibration amplitude that deforms the platform.

Within the measured range, ``S_{\rm PSD}(f)`` is the measured PSD, interpolated as a power law between its samples. Below that range, it is an estimate that is consistent with what is known independently about the rigid-body motion of the platform, the slow motion in which the platform moves as a whole, as a [rigid body](https://en.wikipedia.org/wiki/Rigid_body), without bending:

```math
S_{\rm PSD}(f) = \frac{2 S_{\rm rb} x^2}{1 + x^{2 + \xi}},
```

with ``x = f/f_{\rm rb}`` and ``S_{\rm rb} = \sigma_{\rm rb}^2/f_{\rm rb}``. You supply estimates of the frequency ``f_{\rm rb}`` of the rigid-body motion and of its rms acceleration ``\sigma_{\rm rb}`` near ``f_{\rm rb}``, which set the density at ``f_{\rm rb}``. The exponent ``\xi`` is solved so that the density meets the first measured sample. Between ``f_{\rm rb}`` and the measured range, the estimate can also include deformation of the platform. Above the measured range, ``S_{\rm PSD}(f)`` continues as a power law through the last sample, with the exponent fitted to the samples within an order of magnitude below the highest measured frequency, or as a constant if the measured density rises there.

An isolator multiplies the vibration amplitude at each frequency by its [transmissibility](https://en.wikipedia.org/wiki/Transmissibility_%28vibration%29) ``\mathcal{T}(f)``, down to a floor at which the isolation levels off. The PSD is proportional to the square of the amplitude, so the factor is ``F(f) = \mathcal{T}(f)^2 + \text{floor}^2``, the power transfer function of the isolator. The package has the transmissibilities of a mass on a rubber mount [Snowdon1979](@cite) and on a spring with a viscous damper [Gavin2026](@cite).

The deformation share ``\alpha_{\rm el}(f) = f^2/\sqrt{f^4 + f_{\rm el}^4}`` depends on the lowest [elastic mode](https://en.wikipedia.org/wiki/Normal_mode) ``f_{\rm el}`` of the platform, the lowest frequency at which its structure vibrates by bending or stretching. Vibration far below ``f_{\rm el}`` moves the platform as a rigid body (``\alpha_{\rm el} \to 0``), and vibration far above deforms it (``\alpha_{\rm el} \to 1``). It is the amplitude response of a second-order [Butterworth high-pass filter](https://en.wikipedia.org/wiki/Butterworth_filter). If you give ``f_{\rm el}``, the noise model keeps only the deformation; otherwise, ``\alpha_{\rm el} = 1``, and the noise is the full motion. The rest of the amplitude, ``1 - \alpha_{\rm el}(f)``, is the translation of the platform as a rigid body, with the density ``(1 - \alpha_{\rm el})^2 F S_{\rm PSD}``. Both parts of a sinusoid have the same phase, so their amplitudes add up to that of the full motion, with the density ``F S_{\rm PSD}``.

## How the parts fit together

A calculation has four stages. The density and the random sinusoids are separate objects until the third stage, so that the same sinusoids can be combined with different densities.

1. Build the power spectral density. A [`PSDData`](@ref) holds a measured spectrum, a [`ContinuedPSD`](@ref) continues it to all frequencies, and a [`ModelDensity`](@ref) adds an isolator and the deformation share. The result is a callable object: `S(f)` returns the density at the frequency `f`. Any other function of the frequency can take its place. The functions [`full_density`](@ref) and [`translation_density`](@ref) give the densities of the full motion and of the translation, and [`rms_acceleration`](@ref) and [`rms_displacement`](@ref) integrate a density over a band.
2. Draw the random sinusoids. A [`Band`](@ref) sets a frequency range, the number of sinusoids in it, their sampling density, and the rule for their directions. For one or more bands and an integer seed, [`draw_sinusoids`](@ref) draws the frequencies, phases, and directions. The same seed always gives the same sinusoids, so each member of an ensemble can be reproduced from its seed.
3. Combine the sinusoids with the density into a [`NoiseRealization`](@ref), which holds the amplitudes ``A_k``. It returns the acceleration, velocity, and displacement at any time, and [`evaluate`](@ref) returns them as arrays for a time grid, which gives the noise traces. To keep only part of the spectrum, use [`restrict`](@ref) or [`select_bands`](@ref).
4. Check the ensemble of realizations against the density. The function [`ensemble_psd`](@ref) estimates the spectral densities from the noise traces of an ensemble. Compare them with [`NoiseTAI.expected_periodogram`](@ref), which gives the expected result for traces of finite duration. For a single realization, [`mean_square`](@ref) gives the mean-square acceleration.

## Notation

| Symbol | Meaning | In the package |
|:-------|:--------|:---------------|
| ``S_{\rm PSD}(f)`` | density of the platform vibration, for all ``f > 0`` | [`ContinuedPSD`](@ref) of a [`PSDData`](@ref) |
| ``f_{\rm rb}``, ``\sigma_{\rm rb}`` | frequency and rms acceleration of the rigid-body motion | keywords `f_rb`, `σ_rb` of [`ContinuedPSD`](@ref) |
| ``F(f)`` | power transfer function of an isolator, the factor on the PSD | [`power_transfer`](@ref), [`HystereticIsolator`](@ref), [`ViscousIsolator`](@ref), [`TransferFunction`](@ref) |
| ``\alpha_{\rm el}(f)``, ``f_{\rm el}`` | share of the amplitude that deforms the platform, frequency of its lowest elastic mode | [`deformation_share`](@ref), keyword `f_el` of [`ModelDensity`](@ref) |
| ``S(f)`` | density that enters the amplitudes, for the deformation | [`ModelDensity`](@ref), [`deformation_density`](@ref) |
| ``F S_{\rm PSD}`` | density of the full motion | [`full_density`](@ref) |
| ``(1 - \alpha_{\rm el})^2 F S_{\rm PSD}`` | density of the translation of the platform as a rigid body | [`translation_density`](@ref) |
| ``M_b``, ``p_b(f)`` | number of sinusoids and sampling density of band ``b`` | [`Band`](@ref), [`UniformSampling`](@ref), [`LogUniformSampling`](@ref) |
| ``d`` | number of axes over which the noise is distributed | [`amplitude_dimension`](@ref) |
| ``A_k``, ``f_k``, ``\varphi_k``, ``\vec{n}_k`` | amplitude, frequency, phase, and direction of sinusoid ``k`` | [`amplitudes`](@ref), [`frequencies`](@ref), [`phases`](@ref), [`directions`](@ref) |
