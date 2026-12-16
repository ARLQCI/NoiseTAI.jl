```@meta
# SPDX-FileCopyrightText: © 2026 Michael Goerz <mail@michaelgoerz.net>
# SPDX-License-Identifier: MIT OR CC-BY-4.0
```

# Tutorial: Noise Traces for the DC-8

To simulate an instrument aboard the DC-8, the airborne laboratory of NASA, we need traces of random acceleration with the vibration spectrum of that aircraft. The starting point is the [power spectral density](https://en.wikipedia.org/wiki/Spectral_density) (PSD) of the measured acceleration. A measured PSD is not yet the input of a noise model, for two reasons. It covers only a limited range of frequencies, and it can mix two kinds of motion: the motion of the aircraft as a whole, and the vibration of its structure.

We first address these two points, one after the other. Then, we draw an ensemble of noise traces from the resulting density and check that the ensemble reproduces it. The steps follow the four stages of [How the parts fit together](@ref).

```@example tutorial
using NoiseTAI
```

## Read the measured spectra

The experimenter handbook of the DC-8 [DC8-Handbook](@cite) shows vibration spectra at five locations in the cabin and the cargo hold. They are in the `data/platforms` folder of the repository. We read them with [`PSDData`](@ref) and take the largest of the five densities at each frequency with [`psd_envelope`](@ref), so that the noise is at least as strong as at any of the locations:

```@example tutorial
datadir = joinpath(pkgdir(NoiseTAI), "data", "platforms")
locations = ("cabin_fwd", "cabin_overwing", "cabin_aft", "cargo_fwd", "cargo_aft")
files = [joinpath(datadir, "dc8_handbook_$loc.dat") for loc in locations]
psd = psd_envelope(PSDData.(files)...)
```

The result covers the range from 5.2 Hz to 1.75 kHz. The square root of its integral over this range, the root-mean-square (rms) acceleration, is 8.1 m/s².

## Continue the spectrum to all frequencies

A simulation may need the density at every frequency, not just the range of frequencies measured as part of a certification. Outside that range, we have to estimate it from what else we know about the aircraft.

Below the measured range, we can use what is known about the rigid-body motion of the aircraft. In this motion, the aircraft moves as a whole, as a [rigid body](https://en.wikipedia.org/wiki/Rigid_body), without bending. It is slow, and it is known independently of the vibration measurement, from the flight dynamics of the aircraft. For the DC-8, one such motion is the [Dutch roll](https://en.wikipedia.org/wiki/Dutch_roll), a coupled yaw and roll with a frequency ``f_{\rm rb}`` of about 0.24 Hz [Teper1969](@cite), with an rms acceleration of about 0.05 m/s². Above the measured range, we know only the trend of the data.

A [`ContinuedPSD`](@ref) continues the measured spectrum in a way that is consistent with these facts. Toward low frequencies, it connects the first measured sample, at 5.2 Hz, to the density of the rigid-body motion at 0.24 Hz, and then falls to zero. Toward high frequencies, it follows a power law fitted to the upper end of the data:

```@example tutorial
S_PSD = ContinuedPSD(psd; f_rb = 0.24, σ_rb = 0.05)
```

The result is an estimate of the total acceleration at each frequency. The rigid-body motion fixes its value at 0.24 Hz, but between 0.24 Hz and 5.2 Hz, the structure of the aircraft can also vibrate, and the continued spectrum includes that vibration.

## Separating rigid-body and elastic motion

The force that "noise" imparts on an instrument includes both the rigid-body acceleration and the force due to internal deformations of the vessel. The former can often be measured independently, and only the latter is a true "vibration". However, both may be part of a measured PSD and of its continuation.

At which frequencies rigid-body motion crosses into "vibration" depends on the lowest [elastic mode](https://en.wikipedia.org/wiki/Normal_mode) of the aircraft, the slowest vibration in which the wings and the fuselage bend. For the DC-8, its frequency ``f_{\rm el}`` is about 2.5 Hz.

We can separate out the elastic motions as the amplitude response of a second-order [Butterworth high-pass filter](https://en.wikipedia.org/wiki/Butterworth_filter),

```math
\alpha_{\rm el}(f) = \frac{f^2}{\sqrt{f^4 + f_{\rm el}^4}}.
```

A PSD is proportional to the square of the amplitude, so a [`ModelDensity`](@ref) multiplies the spectrum by ``\alpha_{\rm el}^2(f)``. This takes out the rigid-body motion and leaves only the deformation as the input of the noise model:

```@example tutorial
S = ModelDensity(S_PSD; f_el = 2.5)
```

Let's plot it against the continued spectrum:

```@raw html
<details class="plotting-code"><summary>Code for the figure</summary>
```

```@example tutorial
using CairoMakie: Figure, Axis, LineElement, MarkerElement, rich, subscript
using CairoMakie: lines!, scatter!, barplot!, rangebars!, vspan!, vlines!, text!
using CairoMakie: axislegend, xlims!, ylims!, linkxaxes!, rowsize!, rowgap!, Relative
import CairoMakie
CairoMakie.activate!(type = "svg", pt_per_unit = 1)  # hide
blue, orange = CairoMakie.Makie.wong_colors()[[1, 2]]
lw = (curve = 1.5, noisy = 0.8, thin = 0.5)  # line widths: smooth, noisy, ticks
f = exp10.(range(-2, 4; length = 2000))
fig = Figure(size = (800, 340))
ax = Axis(
    fig[1, 1];
    xscale = log10,
    yscale = log10,
    xlabel = "frequency (Hz)",
    ylabel = "PSD ((m/s²)²/Hz)"
)
vspan!(ax, psd.f_min, psd.f_max; color = (:black, 0.07))
vlines!(ax, [S_PSD.f_rb, S.f_el]; color = :gray, linestyle = :dot, linewidth = lw.curve)
f_rb_label = rich(" ", rich("f"; font = :italic), subscript("rb"))
f_el_label = rich(" ", rich("f"; font = :italic), subscript("el"))
text!(ax, S_PSD.f_rb, 5.0; text = f_rb_label, align = (:left, :top))
text!(ax, S.f_el, 5.0; text = f_el_label, align = (:left, :top))
lines!(ax, f, S_PSD.(f); color = :gray, linewidth = lw.curve, label = "continued spectrum")
lines!(ax, f, S.(f); color = :black, linewidth = lw.curve, label = "deformation density")
xlims!(ax, 1e-2, 1e4)
ylims!(ax, 1e-8, 10)
axislegend(ax; position = :rb, framevisible = false)
nothing  # hide
```

```@raw html
</details>
```

```@example tutorial
fig  # hide
```

The gray band is the measured range, and the dotted lines mark the frequencies ``f_{\rm rb}`` of the Dutch roll and ``f_{\rm el}`` of the lowest elastic mode. Well above ``f_{\rm el}``, the deformation density follows the spectrum. Below, it falls steeply, and the gap to the spectrum is the rigid-body motion we took out.

The continuation below the measured range contains both kinds of motion: mostly rigid-body motion below ``f_{\rm el}``, and mostly deformation between ``f_{\rm el}`` and the first measured sample. Taking out the rigid-body motion therefore does not undo the continuation. The deformation that remains there is part of the noise, although it was never measured.

Within the measured range, the two curves are nearly the same: the separation lowers the density by 5% at 5.2 Hz, and by less than 1% above 10 Hz. The measured spectrum of the DC-8 contains almost no rigid-body motion, because the measurement starts above ``f_{\rm el}``. This is not so for every platform. The spectrum of the van in the [How-to guides](howto.md) starts at 1 Hz, far below its lowest elastic mode at about 22 Hz. There, the separation lowers the rms acceleration within the measured range from 0.64 m/s² to 0.42 m/s².

To see what the separation does to the noise as a whole, we compare the rms acceleration and displacement of the two densities with [`rms_acceleration`](@ref) and [`rms_displacement`](@ref):

```@example tutorial
for (name, D) in (("spectrum", S_PSD), ("deformation", S))
    a_rms = rms_acceleration(D; f_min = 0.01, f_max = 1e4)
    s_rms = rms_displacement(D; f_min = 0.01, f_max = 1e4)
    println(
        rpad(name, 12),
        "a_rms = $(round(a_rms; sigdigits = 2)) m/s², ",
        "s_rms = $(round(s_rms; sigdigits = 2)) m"
    )
end
```

Taking out the rigid-body motion leaves the acceleration nearly unchanged, but it reduces the displacement from 15 cm to about half a millimeter. Slow motion needs little acceleration to cover a large distance, so the displacement depends mostly on the low frequencies. Even the remaining half millimeter comes almost entirely from the continuation below the measured range.

## Draw the noise realizations

A noise trace is a sum of sinusoids with random frequencies, phases, and directions. A [`Band`](@ref) sets the frequency range and the number ``M`` of sinusoids. We use 5,000 sinusoids between 0.01 Hz and 10 kHz, spread evenly over the logarithm of the frequency (the default). A [`NoiseRealization`](@ref) draws the sinusoids for a seed and sets their amplitudes from the deformation density `S`. We draw an ensemble of 100 realizations, with the seeds 1 to 100:

```@example tutorial
band = Band(; f_lo = 0.01, f_hi = 1e4, M = 5_000)
realizations = [NoiseRealization(seed, S, band) for seed = 1:100]
realizations[1]
```

The same seed always gives the same realization, so we can reproduce each member of the ensemble on its own.

## Evaluate a noise trace

A realization gives the acceleration, velocity, and displacement at any time. Let's say a single measurement of the instrument lasts ``T`` = 0.2 s, and we simulate this window. We evaluate the first realization on a grid of 2048 times with [`evaluate`](@ref), and keep only the acceleration:

```@example tutorial
T = 0.2
N = 2048
dt = T / N
tlist = range(0.0; step = dt, length = N)
a = evaluate(realizations[1], tlist).a
a[:, 1]
```

Each column of `a` holds the ``x`` and ``y`` components of the acceleration (m/s²) at one time. Let's look at the ``x`` component:

```@raw html
<details class="plotting-code"><summary>Code for the figure</summary>
```

```@example tutorial
fig = Figure(size = (800, 260))
ax = Axis(fig[1, 1]; xlabel = "time (ms)", ylabel = "acceleration (m/s²)")
lines!(ax, tlist .* 1e3, a[1, :]; color = blue, linewidth = lw.noisy)
nothing  # hide
```

```@raw html
</details>
```

```@example tutorial
fig  # hide
```

The trace is a fast vibration of several m/s². About two thirds of its mean square comes from the peak of the density between 200 and 400 Hz.

## Check the ensemble against the density

A single trace is random; the density describes the ensemble. We measure the density of the ensemble the way a vibration spectrum is measured, with [periodograms](https://en.wikipedia.org/wiki/Periodogram). The periodogram of a trace is the squared modulus of its Fourier transform, scaled so that its integral over frequency gives the mean square of the trace. The function [`ensemble_psd`](@ref) takes the periodogram of each trace and averages it over the realizations and over frequency bins of equal width on a logarithmic axis. Before the Fourier transform, it multiplies each trace by a [Hann window](https://en.wikipedia.org/wiki/Hann_function), which tapers its ends smoothly to zero, so that the power of strong peaks does not spread over the whole spectrum. A trace of 0.2 s resolves frequencies only down to ``1/T`` = 5 Hz, so we start the bins there:

```@example tutorial
estimate = ensemble_psd(realizations, tlist; f_min = 5.0, f_max = 5000.0, n_bins = 40)
```

The finite duration also smears the density over about ``1/T`` in frequency. The function [`NoiseTAI.expected_periodogram`](@ref) gives the exact average of the periodogram over infinitely many traces of the same duration and time step, which we average over the same bins with [`NoiseTAI.binned`](@ref):

```@example tutorial
expected = NoiseTAI.binned(
    NoiseTAI.expected_periodogram(S, N, dt; f_min = band.f_lo, f_max = band.f_hi),
    estimate.bins
)
z = (estimate.S_xx .- expected) ./ estimate.standard_error_xx
println(round.(z; digits = 1))
```

The values of `z` are the deviations of the ensemble average from this expectation, in units of the [standard error](https://en.wikipedia.org/wiki/Standard_error), which `ensemble_psd` takes from the scatter between the realizations. They scatter around zero with a spread of about one: the ensemble reproduces the density within its statistical error.

## Show a single trace against the ensemble

The periodogram of a single trace scatters wildly around the density. To see this, we compute it for the first realization with [`NoiseTAI.periodogram`](@ref). It has one value for each frequency of the discrete Fourier transform, from [`NoiseTAI.fourier_frequencies`](@ref):

```@example tutorial
P_1 = NoiseTAI.periodogram(a[1, :]; dt)
f_grid = NoiseTAI.fourier_frequencies(N, dt)
nothing  # hide
```

The bins of `estimate` have equal widths in ``\log f``, while the Fourier frequencies of the trace are spaced evenly, by ``1/T`` = 5 Hz. At high frequencies, a bin therefore averages over many Fourier frequencies. At low frequencies, it contains at most one, and bins without any are dropped. The field `n_grid` holds the number of Fourier frequencies in each remaining bin:

```@example tutorial
println(estimate.n_grid)
```

Here, 35 of the 40 bins remain. Below about 40 Hz, each holds a single Fourier frequency, so the binning adds nothing to the average over the realizations there. Near 1 kHz, a bin holds 34.

The last figure compares the single trace, the ensemble average, and the density. The top panel gives the number of Fourier frequencies in each bin, and the ticks along the top edge of the lower panel mark the Fourier frequencies themselves:

```@raw html
<details class="plotting-code"><summary>Code for the figure</summary>
```

```@example tutorial
fig = Figure(size = (800, 500))
ax_n = Axis(
    fig[1, 1];
    xscale = log10,
    yscale = log10,
    ylabel = "per bin",
    yticks = [1, 10, 100],
    xticklabelsvisible = false
)
ax = Axis(
    fig[2, 1];
    xscale = log10,
    yscale = log10,
    xlabel = "frequency (Hz)",
    ylabel = "PSD ((m/s²)²/Hz)"
)
linkxaxes!(ax_n, ax)
barplot!(
    ax_n,
    (estimate.lo .+ estimate.hi) ./ 2,
    estimate.n_grid;
    width = estimate.hi .- estimate.lo,
    gap = 0,
    fillto = 0.5,
    color = (:gray, 0.5)
)
ylims!(ax_n, 0.5, 300)
for axis in (ax_n, ax)
    vspan!(axis, 1.0, 1 / T; color = (:black, 0.07))
end
text!(ax, 1.1, 2e-7; text = "unresolved", align = (:left, :bottom))
vlines!(ax, f_grid[2:end]; ymin = 0.97, ymax = 1.0, color = :black, linewidth = lw.thin)
vlines!(ax, [S.f_el]; color = :gray, linestyle = :dot, linewidth = lw.curve)
text!(ax, S.f_el, 1.0; text = f_el_label, align = (:left, :top))
lines!(ax, f_grid[2:end], P_1[2:end]; color = (orange, 0.4), linewidth = lw.noisy)
lines!(ax, f_grid[2:end], estimate.P_xx[2:end]; color = (blue, 0.6), linewidth = lw.noisy)
lines!(ax, f, S.(f); color = :black, linewidth = lw.curve)
expected_marker = (; color = :transparent, strokecolor = :black, strokewidth = 1)
scatter!(ax, estimate.f, expected; markersize = 10, expected_marker...)
scatter!(
    ax,
    estimate.f,
    NoiseTAI.binned(P_1, estimate.bins);
    color = orange,
    marker = :xcross,
    markersize = 9
)
rangebars!(
    ax,
    estimate.S_xx,
    estimate.lo,
    estimate.hi;
    direction = :x,
    color = (blue, 0.5),
    linewidth = lw.curve
)
scatter!(ax, estimate.f, estimate.S_xx; color = blue, markersize = 6)
xlims!(ax, 1.0, 1e4)
ylims!(ax, 1e-7, 10)
axislegend(
    ax,
    [
        LineElement(; color = :black, linewidth = lw.curve),
        MarkerElement(; marker = :circle, markersize = 10, expected_marker...),
        LineElement(; color = orange, linewidth = lw.noisy),
        MarkerElement(; marker = :xcross, color = orange, markersize = 9),
        LineElement(; color = blue, linewidth = lw.noisy),
        MarkerElement(; marker = :circle, color = blue, markersize = 6)
    ],
    [
        "density S(f)",
        "expectation, binned",
        "first trace",
        "first trace, binned",
        "ensemble average",
        "ensemble average, binned"
    ];
    position = :lb,
    margin = (100, 6, 6, 6),
    framevisible = false,
    rowgap = 0
)
rowsize!(fig.layout, 1, Relative(0.2))
rowgap!(fig.layout, 1, 6)
nothing  # hide
```

```@raw html
</details>
```

```@example tutorial
fig  # hide
```

The orange line is the periodogram of the first trace. It scatters over orders of magnitude around the density, and binning it (crosses) helps only at high frequencies, where a bin averages many Fourier frequencies. The faint blue line is the average of the periodograms over the 100 realizations, and the blue markers are that average over the bins, with a horizontal bar spanning each bin. They sit within the open circles, the expectation for the same records. The gray band marks the frequencies below the resolution ``1/T`` of the trace.

The open circles are the expectation for a finite trace, averaged over each bin. For most bins, they agree within 10% with the density averaged over the same bin. They lie 16% below it in the lowest bin, at 5 Hz, 60% above it in the next one, at 10 Hz, about 30% above it around the narrow dip near 30 Hz, and up to 70% above it in the highest bins. In the two lowest bins and around the dip, the density changes steeply on the scale of the resolution of 5 Hz, and the finite trace mixes in power from the neighboring frequencies. In the highest bins, vibration above the [Nyquist frequency](https://en.wikipedia.org/wiki/Nyquist_frequency) ``1/(2\Delta t)`` = 5.12 kHz, the highest frequency that the time step ``\Delta t`` = `dt` can represent, looks like vibration below it and adds to the estimate ([aliasing](https://en.wikipedia.org/wiki/Aliasing)).

The expectation does not depend on the number of sinusoids, which sets only how a single trace looks. With 5,000 sinusoids, an interval of 5 Hz near 1 kHz contains only about two, so the periodogram of a single trace breaks up into separate lines there. For the number of sinusoids and realizations in a real application, see [Choose the band, the number of sinusoids, and the ensemble size](@ref).
