```@meta
# SPDX-FileCopyrightText: © 2026 Michael Goerz <mail@michaelgoerz.net>
# SPDX-License-Identifier: MIT OR CC-BY-4.0
```

# How-to guides

The examples use measured vibration spectra from the `data/platforms` folder of the repository (`data/README.md` lists their sources). Run the first section before any other: it loads the package and defines `S`, the density of a van behind an elastomer mount. Each section names what it uses from the first one and defines everything else itself. The numbers of sinusoids, realizations, and time steps are small, so that the examples run quickly; see [Choose the band, the number of sinusoids, and the ensemble size](@ref) for realistic values.

## Build the density of a platform from measured spectra

Read a measured [power spectral density](https://en.wikipedia.org/wiki/Spectral_density) (PSD) of the acceleration with [`PSDData`](@ref), from a text file with two columns: the frequency in Hz and the one-sided PSD in (m/s²)²/Hz. For a file in g²/Hz, pass `acceleration_unit = 9.80665`. If there are several measurements of the same platform, [`psd_envelope`](@ref) combines them into the largest density at each frequency. Here, these are the spectra of a van along two horizontal axes, from three runs [BoroczAS2020](@cite):

```@example howto
using NoiseTAI

datadir = joinpath(pkgdir(NoiseTAI), "data", "platforms")
van_files = [
    joinpath(datadir, "van_ducato_borocz2020_$(axis)_run$(run).dat") for
    axis in ("lateral", "longitudinal") for run = 1:3
]
psd_van = psd_envelope(PSDData.(van_files)...)
```

A `PSDData` throws an error outside its measured range, here 1 to 195 Hz. To get a density for all ``f > 0``, wrap it in a [`ContinuedPSD`](@ref). Above the data, the density continues as a power law. Below the data, it is an estimate that is consistent with the slow motion of the platform as a whole, as a [rigid body](https://en.wikipedia.org/wiki/Rigid_body), from your estimates of the frequency `f_rb` (Hz) of this motion and of its rms acceleration `σ_rb` (m/s²) near that frequency:

```@example howto
S_PSD_van = ContinuedPSD(psd_van; f_rb = 0.2, σ_rb = 0.7)
```

A [`ModelDensity`](@ref) multiplies this platform density ``S_{\rm PSD}(f)`` by the power transfer function ``F(f)`` of an isolator and by the square of the deformation share ``\alpha_{\rm el}(f) = f^2/\sqrt{f^4 + f_{\rm el}^4}`` for the lowest [elastic mode](https://en.wikipedia.org/wiki/Normal_mode) ``f_{\rm el}`` = `f_el` (Hz), the lowest frequency at which the structure of the platform bends. Far below `f_el`, the platform moves as a rigid body (``\alpha_{\rm el} \to 0``); far above, the vibration deforms it (``\alpha_{\rm el} \to 1``). For an [elastomer](https://en.wikipedia.org/wiki/Elastomer) (rubber) mount with a resonance at 12 Hz:

```@example howto
elastomer = HystereticIsolator(; f₀ = 12.0, loss_factor = 0.5, floor = 1e-2)
S = ModelDensity(S_PSD_van; isolator = elastomer, f_el = 22.0)
S(25.0)  # (m/s²)²/Hz
```

The type [`HystereticIsolator`](@ref) describes a spring that is damped by its own material, as rubber is: each cycle turns a fixed part of the elastic energy into heat, which the `loss_factor` sets [Snowdon1979](@cite). The `floor` is the smallest share of the vibration amplitude that the mount lets through, here 1%.

The call `S(f)` returns ``F \alpha_{\rm el}^2 S_{\rm PSD}``, the density of the deformation alone. If your simulation should include the motion of the platform as a rigid body, leave out `f_el` or use [`full_density`](@ref)`(S)`. Without the keyword `isolator`, there is no isolator. The keyword also accepts a tuple of isolators in series, or any function ``F(f)`` by which the isolation multiplies the PSD.

The same steps apply to the other platforms in `data/platforms`, with these parameters. They are estimates for the examples, not part of the package. Citations mark the sources of the spectra and of the frequencies that are not our own estimates:

| Platform | Files | `f_rb` (Hz) | `σ_rb` (m/s²) | `f_el` (Hz) |
|:---------|:------|:------------|:--------------|:------------|
| Van [BoroczAS2020](@cite) | `van_ducato_borocz2020_*.dat` (6 spectra) | 0.2 | 0.7 | 22 [DeCarvalhoPinheiro2019](@cite) |
| DC-8 aircraft [DC8-Handbook](@cite) | `dc8_handbook_*.dat` (5 spectra) | 0.24 [Teper1969](@cite) | 0.05 | 2.5 |
| Frigate [AECTP-200](@cite) | `ship_aectp200_f70_frigate.dat` | 0.1 [AECTP-200](@cite) | 0.5 | 2 |
| International Space Station (ISS) [PIMS-ISS](@cite) | `iss_sams_lab1p4_baseline.dat` | 1.8e-4 [McPherson2016](@cite) | 1e-5 | 0.1 [McPherson2016](@cite) |

## Check the rms acceleration and displacement in a band

Compute the rms acceleration and displacement that a density contains between two frequencies with [`rms_acceleration`](@ref) and [`rms_displacement`](@ref), for example to compare isolators. The platform density `S_PSD_van` of a van and its `elastomer` mount are those of [Build the density of a platform from measured spectra](@ref). The third case is a very soft mount with a resonance at 0.5 Hz, with parameters for the commercial isolator Minus K BM-4 [MinusK-BM4](@cite), which cancels most of the stiffness of its springs by a mechanism with negative stiffness [PlatusSPIE1992](@cite):

```@example howto
minus_k = HystereticIsolator(; f₀ = 0.5, loss_factor = 0.25, floor = 1e-3)
for (name, isolator) in (("none", nothing), ("elastomer", elastomer), ("Minus K", minus_k))
    S_iso = ModelDensity(S_PSD_van; isolator, f_el = 22.0)
    a_rms = rms_acceleration(S_iso; f_min = 0.01, f_max = 1e4)
    s_rms = rms_displacement(S_iso; f_min = 0.01, f_max = 1e4)
    println(
        rpad(name, 10),
        "a_rms = $(round(a_rms; sigdigits = 3)) m/s², ",
        "s_rms = $(round(s_rms * 1e6; sigdigits = 3)) μm"
    )
end
```

The isolators reduce the acceleration but not the displacement. More than half of the mean-square displacement comes from frequencies below 0.7 Hz, where neither isolator attenuates the vibration.

Check how the displacement depends on the lower end `f_min` of the band. For the deformation, it converges as `f_min` goes to zero, since the density falls as ``f^6`` toward low frequencies. The translation of the platform as a rigid body, from [`translation_density`](@ref), has a density that falls only as ``f^2``, and its rms displacement grows without bound. With the density `S` of the van behind the elastomer mount, from the same section as above:

```@example howto
for f_min in (1e-2, 1e-3, 1e-4)
    s_el = rms_displacement(S; f_min, f_max = 1e4)
    s_tr = rms_displacement(translation_density(S); f_min, f_max = 1e4)
    println(
        "f_min = $f_min Hz: deformation $(round(s_el * 1e6; sigdigits = 3)) μm, ",
        "translation $(round(s_tr; sigdigits = 3)) m"
    )
end
```

Check the upper end `f_max` if the measured density rises toward its highest frequency, as for the ISS. The [`ContinuedPSD`](@ref) then continues it as a constant (the exponent `upper_slope` of the power law is 0), and the rms acceleration grows without bound with `f_max`. Choose `f_max` explicitly, for example at the end of the data:

```@example howto
datadir = joinpath(pkgdir(NoiseTAI), "data", "platforms")
psd_iss = PSDData(joinpath(datadir, "iss_sams_lab1p4_baseline.dat"))
S_PSD_iss = ContinuedPSD(psd_iss; f_rb = 1.8e-4, σ_rb = 1e-5)
S_iss = ModelDensity(S_PSD_iss; f_el = 0.1)
println("upper_slope = $(S_PSD_iss.upper_slope)")
for f_max in (psd_iss.f_max, 1e3, 1e4)
    a_rms = rms_acceleration(S_iss; f_min = 1e-3, f_max)
    println("f_max = $f_max Hz: a_rms = $(round(a_rms; sigdigits = 3)) m/s²")
end
```

## Draw an ensemble of realizations

Create a [`NoiseRealization`](@ref) for each integer `seed`. Each is one random sample of the noise, a sum of sinusoids with random frequencies, phases, and directions, whose amplitudes follow from a density. A [`Band`](@ref) sets the frequency range (Hz) and the number of sinusoids. With the density `S` of [Build the density of a platform from measured spectra](@ref):

```@example howto
band = Band(; f_lo = 0.01, f_hi = 1e4, M = 2_000)
realizations = [NoiseRealization(seed, S, band) for seed = 1:100]
realizations[1]
```

The same seed always gives the same realization, so you can regenerate any member of the ensemble on its own, in any process. The random numbers come from [StableRNGs.jl](https://github.com/JuliaRandom/StableRNGs.jl), whose output for a given seed does not change between Julia versions.

By default, a band puts the same number of sinusoids into each order of magnitude of frequency (`sampling = LogUniformSampling()`) and gives each sinusoid its own random direction in the plane (`directions = IndependentDirections()`). The x and y components of the acceleration then each have the PSD ``S(f)``.

The rms of a realization is not adjusted to that of the density. The mean squares of its x and y components, the diagonal of the matrix [`mean_square`](@ref), scatter between seeds around ``\int S(f) df``. Their average over x and y, relative to that integral, has this mean and standard deviation over the ensemble:

```@example howto
using Statistics: mean, std

a_rms = rms_acceleration(S; f_min = 0.01, f_max = 1e4)
ratios = [sum(mean_square(r)[i, i] for i = 1:2) / (2 * a_rms^2) for r in realizations]
(mean(ratios), std(ratios))
```

With more sinusoids, the scatter decreases, while the mean stays at 1.

## Use the same sinusoids for the deformation and the translation

Draw the random sinusoids once with [`draw_sinusoids`](@ref), and combine them with two densities, if the two realizations should describe parts of the same motion. With the density `S` of [Build the density of a platform from measured spectra](@ref), `NoiseRealization(sinusoids, S)` is the deformation of the platform. The [`translation_density`](@ref) gives its translation as a rigid body, and the [`full_density`](@ref) the sum of both:

```@example howto
sinusoids = draw_sinusoids(1, Band(; f_lo = 0.01, f_hi = 1e4, M = 2_000))  # seed 1
r_el = NoiseRealization(sinusoids, S)
r_tr = NoiseRealization(sinusoids, translation_density(S))
r_full = NoiseRealization(sinusoids, full_density(S))
amplitudes(r_el) .+ amplitudes(r_tr) ≈ amplitudes(r_full)
```

The accelerations add as well, here at the time 0.1 s:

```@example howto
r_el(0.1)[1] + r_tr(0.1)[1] ≈ r_full(0.1)[1]
```

Use the same sinusoids also to compare isolators or platforms. The results then differ only because of the densities, not because of different random numbers.

## Evaluate a realization on a time grid

A simulation of the dynamics, for example of an atom in a vibrating apparatus, needs the noise as a trace: the acceleration at each time step. A [`NoiseRealization`](@ref) `r` can be evaluated at any time. The call `r(t)` returns the acceleration (m/s²), velocity (m/s), and displacement (m) at the time `t` in s, each as a vector of its x and y components. With the density `S` of [Build the density of a platform from measured spectra](@ref):

```@example howto
r = NoiseRealization(1, S, Band(; f_lo = 0.01, f_hi = 1e4, M = 2_000))  # seed 1
(a, u, s) = r(0.1)
```

If you know the time steps in advance, evaluate the realization once for all of them with [`evaluate`](@ref), and pass the resulting arrays to the simulation. This is faster than calling `r(t)` in each step. Many solvers treat the acceleration as constant within a time step. For these, use the midpoints of the steps:

```@example howto
T = 0.2  # duration (s)
N = 2_000  # number of time steps
dt = T / N
t_mid = [(n - 0.5) * dt for n = 1:N]
(a, u, s) = evaluate(r, t_mid)
a[:, 1]  # x and y components in the first time step
```

The times do not have to be evenly spaced. Here, a simulation takes short time steps during two pulses of 150 μs and longer ones in the 0.2 s between them. Only the acceleration is needed here:

```@example howto
segments = [
    range(0.0, 150e-6; length = 151),
    range(150e-6, 0.20015; length = 2_001),
    range(0.20015, 0.2003; length = 151)
]
midpoints(t) = (t[1:(end-1)] .+ t[2:end]) ./ 2
t_all = reduce(vcat, midpoints.(segments))
a_all = evaluate(r, t_all).a
size(a_all)
```

In a loop over many realizations, [`evaluate!`](@ref) avoids new arrays for each of them. It writes into arrays that you allocate once, and computes only those that you pass, here the acceleration:

```@example howto
a = zeros(2, length(t_mid))
for seed = 1:3
    r_seed = NoiseRealization(seed, S, Band(; f_lo = 0.01, f_hi = 1e4, M = 2_000))
    evaluate!(r_seed, t_mid; a)
    println("seed $seed: a_x = $(round(a[1, 1]; digits = 3)) m/s² in the first time step")
end
```

The time for an evaluation is proportional to the number of sinusoids times the number of time steps: twice as many of either take twice as long. Drawing the sinusoids takes very little time in comparison. With several threads, the time decreases roughly in proportion to the number of CPU cores, as described in the next section.

## Use several threads or processes

By default, every function of the package runs only on the thread that calls it, also if Julia has more than one. You decide at which level to parallelize.

For a single long trace, pass `use_threads=true` to [`evaluate`](@ref), [`evaluate!`](@ref), [`ensemble_psd`](@ref), or [`write_trace`](@ref). This distributes the times over all threads of the Julia process. Start Julia with `--threads=auto`, or set `JULIA_NUM_THREADS`, to have more than one. The result is identical for any number of threads:

```@example howto
evaluate(r, t_mid; use_threads = true) == evaluate(r, t_mid)
```

For an ensemble, it is usually better to run whole realizations in parallel, including the simulation that uses the noise. Leave `use_threads` at `false` then, so that the evaluation does not compete with the other realizations for the same cores. Several threads can draw and evaluate realizations at the same time, as long as each writes to its own arrays:

```@example howto
band = Band(; f_lo = 0.01, f_hi = 1e4, M = 2_000)
seeds = 1:8
rms_x = zeros(length(seeds))  # stands for the result of a simulation
Threads.@sync for chunk in Iterators.partition(seeds, cld(length(seeds), Threads.nthreads()))
    Threads.@spawn begin
        a = zeros(2, length(t_mid))  # one array per task
        for seed in chunk
            evaluate!(NoiseRealization(seed, S, band), t_mid; a)
            rms_x[seed] = sqrt(sum(abs2, a[1, :]) / length(t_mid))
        end
    end
end
nothing  # hide
```

On a cluster, separate processes can each take a range of seeds, since a seed gives the same realization in any process.

## Write a noise trace to a file

For a simulation outside of Julia, write the trace to a text file with [`write_trace`](@ref). It evaluates the realization `r` at the given times:

```@example howto
file = joinpath(mktempdir(), "trace.dat")
write_trace(file, r, t_mid)
foreach(println, first(eachline(file), 8))
```

The lines that start with `#` describe the columns: the time, and the x and y components of the acceleration, velocity, and displacement, in SI units.

## Restrict the noise to a frequency band

To find out which frequencies of the noise affect a simulation, repeat it with only part of the sinusoids of a realization. The function [`restrict`](@ref) keeps those with frequencies from a lower limit up to, but not including, an upper limit (Hz), and does not change them otherwise. Without one of the limits, that side is open. If several restrictions together cover the whole band without overlap, they add up to the full realization. With the density `S` of [Build the density of a platform from measured spectra](@ref):

```@example howto
r = NoiseRealization(1, S, Band(; f_lo = 0.01, f_hi = 1e4, M = 2_000))  # seed 1
r_low = restrict(r; f_hi = 12.0)
r_high = restrict(r; f_lo = 12.0)
r_low(0.1)[1] + r_high(0.1)[1] ≈ r(0.1)[1]  # accelerations at 0.1 s
```

## Put more sinusoids into part of the spectrum

If the simulated system responds mainly to a narrow range of frequencies, give this range a [`Band`](@ref) of its own with many sinusoids, and cover the rest of the spectrum with fewer. The bands must not overlap. Their noise is independent and adds up to noise with the same density `S`, here that of [Build the density of a platform from measured spectra](@ref). This is known as [stratified sampling](https://en.wikipedia.org/wiki/Stratified_sampling). For a system that responds near 25 Hz:

```@example howto
bands = (
    Band(; f_lo = 0.01, f_hi = 20.0, M = 1_000),
    Band(; f_lo = 20.0, f_hi = 30.0, M = 1_000, sampling = UniformSampling()),
    Band(; f_lo = 30.0, f_hi = 1e4, M = 1_000)
)
r_split = NoiseRealization(1, S, bands...)  # seed 1
```

The function [`select_bands`](@ref) keeps the sinusoids of one or more bands, given by their positions in the list. This is the same as restricting the realization to the edges of the band:

```@example howto
r_mid = select_bands(r_split, 2)
frequencies(r_mid) == frequencies(restrict(r_split; f_lo = 20.0, f_hi = 30.0))
```

To model a vibration with a single sharp frequency, such as that of a motor, use a band with one sinusoid, narrower than ``1/T`` for a simulation of duration ``T``.

## Model a spectrum measured along a single axis

A spectrum ``S(f)`` measured along one axis does not say how strong the vibration is in other directions, or whether its direction changes. Choose the `directions` of the [`Band`](@ref), and the density, by what you assume:

| Assumption | `directions` | Density | PSD along x |
|:-----------|:-------------|:--------|:------------|
| equally strong in all directions at all times | [`IndependentDirections`](@ref)`()` | ``S(f)`` | ``S(f)`` |
| always along the same axis ``(n_x, n_y)`` | [`FixedDirection`](@ref)`(n_x, n_y)` | ``S(f)`` | ``n_x^2 S(f)`` |
| along one axis at a time, which differs randomly between realizations (for example, between the runs of an experiment) | [`RandomCommonDirection`](@ref)`()` | ``2 S(f)`` | ``S(f)`` |

The random axis needs the density ``2 S(f)`` because only the part ``n_x^2`` of the PSD along the axis appears along x, and ``n_x^2`` averages to 1/2. The density can be any function of the frequency. With `S` from [Build the density of a platform from measured spectra](@ref):

```@example howto
band_axis = Band(; f_lo = 0.01, f_hi = 1e4, M = 2_000, directions = RandomCommonDirection())
r_axis = NoiseRealization(1, f -> 2 * S(f), band_axis)  # seed 1
directions(r_axis)[1][1:3]  # n_x, the same for all sinusoids
```

The random axis and independent directions give the same PSD along x, but not the same distribution of the acceleration. To see this, take the x component of the acceleration at a fixed time for many seeds. Compare its rms with the value ``\sigma`` from the density, and count how often it exceeds ``3\sigma``:

```@example howto
using Statistics: mean

band = Band(; f_lo = 0.01, f_hi = 1e4, M = 2_000)  # independent directions
a_x(r) = r(0.1)[1][1]  # x component of the acceleration at 0.1 s
samples = (
    "independent directions" => [a_x(NoiseRealization(seed, S, band)) for seed = 1:5_000],
    "random common axis" =>
        [a_x(NoiseRealization(seed, f -> 2 * S(f), band_axis)) for seed = 1:5_000]
)
σ = rms_acceleration(S; f_min = 0.01, f_max = 1e4)
kurtosis(x) = mean(x .^ 4) / mean(x .^ 2)^2
for (name, x) in samples
    println(
        rpad(name, 24),
        "rms/σ = $(round(sqrt(mean(x .^ 2)) / σ; digits = 2)), ",
        "beyond 3σ: $(round(100 * mean(abs.(x) .> 3σ); digits = 2))%, ",
        "kurtosis = $(round(kurtosis(x); digits = 1))"
    )
end
```

The rms is the same, but values beyond ``3\sigma`` are about four times as frequent with the random axis (1.0% instead of 0.27%, for many sinusoids and seeds): the acceleration along x is stronger than average whenever the axis lies close to x, and nearly vanishes when it lies close to y. The [kurtosis](https://en.wikipedia.org/wiki/Kurtosis) ``\langle a_x^4 \rangle / \langle a_x^2 \rangle^2`` measures how frequent such large values are. It is 3 for a [Gaussian distribution](https://en.wikipedia.org/wiki/Normal_distribution) and 4.5 for the random axis. For a simulation, this means that rare realizations contribute more to an ensemble average, so you need more realizations for the same accuracy.

If several bands use `RandomCommonDirection()`, they share one axis in each realization. With `RandomCommonDirection(; shared = false)`, each band draws its own.

## Check an ensemble against the density

Estimate the PSD of an ensemble with [`ensemble_psd`](@ref), and compare it with the average that the density predicts, from [`NoiseTAI.expected_periodogram`](@ref). The estimate evaluates each realization on a uniform time grid, computes the [periodogram](https://en.wikipedia.org/wiki/Periodogram) of each component (the squared modulus of the Fourier transform, scaled to a PSD [Solomon1991](@cite)), and averages it over the realizations and over logarithmic frequency bins. The scatter between realizations gives the [standard error](https://en.wikipedia.org/wiki/Standard_error). With the density `S` of [Build the density of a platform from measured spectra](@ref):

```@example howto
band = Band(; f_lo = 0.01, f_hi = 1e4, M = 2_000)
realizations = [NoiseRealization(seed, S, band) for seed = 1:50]
N = 1024  # number of times
dt = 1 / 2048  # time step (s)
tlist = range(0.0; step = dt, length = N)
estimate = ensemble_psd(realizations, tlist; f_min = 2.0, f_max = 1000.0, n_bins = 20)
expected = NoiseTAI.binned(  # average over the same frequency bins
    NoiseTAI.expected_periodogram(S, N, dt; f_min = band.f_lo, f_max = band.f_hi),
    estimate.bins
)
z = (estimate.S_xx .- expected) ./ estimate.standard_error_xx
round.([estimate.f (estimate.S_xx ./ expected) z]; sigdigits = 3)
```

The columns are the centers of the bins (Hz), the ratio of the estimated to the expected PSD along x, and their difference in units of the standard error. If the ensemble reproduces the density, the last column scatters around zero with a spread of about one.

Do not compare the estimate with the density itself, because a trace with a finite duration and time step distorts the PSD. Here is the ratio of the density, averaged over each bin with [`NoiseTAI.binned_reference`](@ref), to the expected periodogram:

```@example howto
reference = NoiseTAI.binned_reference(S, estimate.bins)
round.([estimate.f (reference ./ expected)]; sigdigits = 3)
```

The two agree within 4% between 38 and 337 Hz. Two effects separate them elsewhere. A trace of the duration `N * dt` = 0.5 s cannot separate frequencies closer than about `1 / (N * dt)` = 2 Hz. Where the density changes steeply on this scale, each bin also picks up power from neighboring frequencies: in the lowest bin, the density is 44% below the expected periodogram, since it rises by a factor of 90 between 2 and 6 Hz. The time step also limits the trace to frequencies below `1 / (2 * dt)` = 1024 Hz, the [Nyquist frequency](https://en.wikipedia.org/wiki/Nyquist_frequency). Vibration above this limit looks like vibration below it ([aliasing](https://en.wikipedia.org/wiki/Aliasing)), so that the density is 38% below the expected periodogram in the highest bin. Choose a longer trace for a finer resolution, and a shorter time step to reduce the aliasing.

The [cross-spectral density](https://en.wikipedia.org/wiki/Spectral_density#Cross-spectral_density) `estimate.S_xy` measures the correlation between the x and y components, and so tests the directions of the sinusoids. It averages to zero for [`IndependentDirections`](@ref) and [`RandomCommonDirection`](@ref), and to ``n_x n_y S(f)`` for [`FixedDirection`](@ref)`(n_x, n_y)`. To analyze traces from other sources in the same way, use [`NoiseTAI.periodogram`](@ref) and [`NoiseTAI.log_bins`](@ref).

## Choose the band, the number of sinusoids, and the ensemble size

For a production run, choose a [`Band`](@ref) wide enough that its edges do not affect the result, enough sinusoids ``M`` that each realization behaves like [Gaussian noise](https://en.wikipedia.org/wiki/Gaussian_noise), and enough realizations ``n`` that the statistical error is below the accuracy you need. As a starting point, take ``M = 20{,}000`` to ``50{,}000`` sinusoids between 0.01 Hz and 10 kHz. For a statistical error of 3% on a variance, or 1.6% on an rms, take ``n = 2{,}000`` realizations.

Put the lower edge of the band at least an order of magnitude below the lowest frequency to which the simulated system responds, which is about ``1/T`` for a simulation of duration ``T``, and the upper edge above the highest. Then move each edge by another order of magnitude and check that the result does not change. It can keep changing in two cases, where you have to decide on the edge: at the upper edge, if the density continues as a constant above the data, and at the lower edge, if the result depends on the displacement in the rigid-body translation of the platform (see [Check the rms acceleration and displacement in a band](@ref)).

The number of sinusoids does not affect the PSD of the ensemble, which is correct for any ``M``. It matters because a sum of few sinusoids is not Gaussian. For ``N`` equally strong sinusoids with random phases, the value of the sum at a given time has the [kurtosis](https://en.wikipedia.org/wiki/Kurtosis) ``3 - 3/(2N)`` [ChenJAM2013](@cite) (the mean fourth power divided by the squared mean square), compared with 3 for a Gaussian. If the sinusoids have different amplitudes ``c_k``, they count as ``N_{\rm eff} = (\sum_k c_k^2)^2/\sum_k c_k^4`` equally strong ones. With ``N_{\rm eff} \ge 100``, the kurtosis is within 0.5% of 3. For the x component of the acceleration, the amplitudes are ``c_k = A_k n_{x,k}``. With ``M = 2{,}000`` and the density `S` of [Build the density of a platform from measured spectra](@ref):

```@example howto
r = NoiseRealization(1, S, Band(; f_lo = 0.01, f_hi = 1e4, M = 2_000))  # seed 1
c = amplitudes(r) .* directions(r)[1]
N_eff = sum(c .^ 2)^2 / sum(c .^ 4)
```

Only about 60 of the 2,000 sinusoids count here, because most of them lie at frequencies where the density is low. This number grows in proportion to ``M``, to about 600 for ``M = 20{,}000``.

A system that responds only near a frequency ``f`` depends on fewer sinusoids. About ``M/(f T \ln(f_{\rm hi}/f_{\rm lo}))`` of them lie in an interval of width ``1/T`` around ``f``, for a band from ``f_{\rm lo}`` to ``f_{\rm hi}`` with the default [`LogUniformSampling`](@ref). For ``M = 20{,}000`` between 0.01 Hz and 10 kHz, ``T`` = 0.2 s, and ``f`` = 25 Hz, these are 290 sinusoids. If there are too few, see [Put more sinusoids into part of the spectrum](@ref). To confirm the choice, repeat the calculation with ``2M``.

The statistical error of an ensemble average decreases as ``1/\sqrt{n}``. The variance of a Gaussian quantity, estimated from ``n`` realizations, has the relative standard error ``\sqrt{2/n}``: 10% for ``n = 200`` and 3% for ``n = 2{,}000``. In general, it is [approximately](https://en.wikipedia.org/wiki/Variance#Distribution_of_the_sample_variance) ``\sqrt{(\kappa - 1)/n}`` with the kurtosis ``\kappa`` of the quantity. For the acceleration along x with a random axis in each realization ([`RandomCommonDirection`](@ref)), ``\kappa = 4.5``, and the same error takes 1.75 times as many realizations.

The noise does not limit the time grid, since a realization is exact at any time. For the computing time, see [Evaluate a realization on a time grid](@ref).
