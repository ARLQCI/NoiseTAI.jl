<!--
SPDX-FileCopyrightText: © 2026 Michael Goerz <mail@michaelgoerz.net>

SPDX-License-Identifier: MIT OR CC-BY-4.0
-->

# Relation to the Fortran program `noise_TAI.f`

This package started as a Julia port of the Fortran program `noise_TAI.f`. On the current branch the port is gone, and the package implements only a new noise model. Both generate acceleration noise as a sum of sinusoids with random frequencies and phases whose amplitudes follow a tabulated power spectral density (PSD). They differ in the density, the frequency draws, the normalization of the amplitudes, and how the result is delivered.

## What `noise_TAI.f` does

1. It reads from standard input the exponent m of the number of samples $N = 2^m$ (the arrays hold $2^{20}$ points; larger m is not checked), the time step $\Delta t$, the name of the PSD file, the unit $c$ of its acceleration in m/s², the band $[f_{\rm lo}, f_{\rm hi}]$, the number of oscillators $M$ (a value above $10^6$ prints a message ending in "STOP" but does not stop), a negative seed for Ran2, the target rms $a_{\rm target}$ in m/s², and two output file names.
2. It reads up to 100000 rows $(f_i, S_i)$ of the PSD, sorted by frequency, and reports $c \sqrt{\sum_i S_i (f_{i+1} - f_{i-1})/2}$ (the trapezoid rule over the whole table) as the sample rms.
3. It draws a frequency as $u f_{\rm hi}$ with $u$ from Ran2 and keeps it if $f_{\rm lo} \le f \le f_{\rm hi}$, otherwise it draws again. For each kept frequency, one more variate gives the phase $\varphi_k = 2\pi u$. This takes on average $M f_{\rm hi}/(f_{\rm hi} - f_{\rm lo})$ frequency draws. The band is not checked against the table or against the Nyquist frequency $1/(2\Delta t)$.
4. The amplitude is $A_k = \sqrt{S(f_k)}$, with $S$ interpolated linearly in $f$ and $S$ between table rows. Below the first row, $S$ is held at $S_1$; above the last row, the last segment is extrapolated linearly. (The branch meant for frequencies above the table compares the frequency with a density value and is never reached.)
5. As each oscillator is drawn, it is added at all $N$ grid points,
   $$a_n = c \sum_{k=1}^{M} A_k \cos\big(2\pi f_k (t_n - \Delta t) + \varphi_k\big), \qquad x_n = -c \sum_{k=1}^{M} \frac{A_k}{(2\pi f_k)^2} \cos\big(2\pi f_k (t_n - \Delta t) + \varphi_k\big),$$
   with $t_n = n \Delta t$ for $n = 1, \dots, N$. The displacement is the termwise double integral. There is no velocity.
6. Because $A_k = \sqrt{S(f_k)}$ carries no factor for the number of oscillators or the bandwidth, the level of $a_n$ is arbitrary at this point. The program fixes it by multiplying $a_n$, $x_n$, and the stored amplitudes by $\eta = a_{\rm target}/\sqrt{N^{-1}\sum_n a_n^2}$, the ratio of the target to the rms of the record.
7. It takes the FFT of $a_n$, checks Parseval's theorem, scales the transform by $1/(N\sqrt{\delta f})$ with $\delta f = 1/(N\Delta t)$ so that $\sum_j |F_j|^2 \delta f = a_{\rm target}^2$, and reorders it to $j = -N/2, \dots, N/2$.
8. It writes the trace file (columns $t_n$, $a_n$, $x_n$) and the spectrum file (columns $f_j$, ${\rm Re}\,F_j$, ${\rm Im}\,F_j$, $|F_j|^2$). It then offers, repeatedly, to evaluate the stored oscillators on a second uniform grid from 0 to a given end time and to write a third trace file, with the same offset $t - \Delta t$ in the argument.

## What the package does now

The density that enters the amplitudes is $S(f) = F(f)\, \alpha_{\rm el}^2(f)\, S_{\rm PSD}(f)$ (`ModelDensity`). The measured part `PSDData` interpolates the table as a power law between samples (linear in $\log f$ and $\log S$) and throws an error outside the table. The wrapper `ContinuedPSD` defines $S_{\rm PSD}$ for all $f > 0$: below the table it is the rigid-body motion $2 S_{\rm rb} x^2/(1 + x^{2+\xi})$ with $x = f/f_{\rm rb}$ and $S_{\rm rb} = \sigma_{\rm rb}^2/f_{\rm rb}$, where $\xi$ is solved so that the continuation meets the first sample; above the table it is the power law $S_{\max} (f/f_{\max})^b$ with $b \le 0$ fitted to the upper decade. An isolator multiplies the density by its power transfer function $F = \mathcal{T}^2 + {\rm floor}^2$ (hysteretic, viscous, or user-supplied, several in series). The deformation share $\alpha_{\rm el} = f^2/\sqrt{f^4 + f_{\rm el}^4}$ of the amplitude keeps the part of the motion that deforms the platform (`translation_density` gives the rest).

The random draws are separate from the density. A sampling plan is a list of disjoint `Band`s, each with its own edges $[f_{\rm lo}, f_{\rm hi})$, number of sinusoids $M_b$, sampling density ($p(f)$ uniform or log-uniform), and direction rule. The function `draw_sinusoids(seed, bands...)` takes its variates from a `StableRNG`, seeded with a scrambled form of `seed`, and returns frequencies by inversion of $p$, phases, unit vectors $\vec n_k$ in the plane, and weights. A realization `NoiseRealization(sinusoids, S)` has the amplitudes

$$A_k = \sqrt{\frac{2 d\, S(f_k)}{M_b\, p_b(f_k)}},$$

where $d = 2$ for `IndependentDirections` (isotropic in the plane) and $d = 1$ for `FixedDirection` (one axis for all realizations) and `RandomCommonDirection` (one axis per realization). Its acceleration is $\vec a(t) = \sum_k A_k \cos(\omega_k t + \varphi_k)\, \vec n_k$, with the velocity and displacement as exact termwise integrals. It is evaluated in process at any time, `r(t)`, or on any time grid, `evaluate!(a, u, s, r, tlist)`; nothing is written to files. There is no rescaling: `mean_square(r)` returns $\sum_k (A_k^2/2)\, \vec n_k \vec n_k^{\rm T}$, whose expectation is $\int S\, df$ times the cross-spectral factor of the direction rule. The model is checked as an ensemble: `ensemble_psd` averages Hann-windowed periodograms over realizations and logarithmic bins, with standard errors, for comparison with `NoiseTAI.expected_periodogram`, which includes window leakage, finite resolution, and aliasing.

## Differences

| Aspect | `noise_TAI.f` | Current package | Reason for the change |
|:-------|:--------------|:----------------|:----------------------|
| Random generator | Ran2 with a negative 32-bit seed | A `StableRNG` seeded with the scrambled integer `seed`, or any `AbstractRNG` | The stream of `StableRNG` does not change between Julia versions, so the integer seed j identifies ensemble member j. |
| Frequency sampling | Uniform on $[0, f_{\rm hi}]$, rejecting $f < f_{\rm lo}$ | Inversion on each band, uniform or log-uniform, several stratified bands | Direct draws waste no variates (commit 732b62e). Log-uniform sampling gives each decade the same number of sinusoids, whereas uniform sampling on 0.01 Hz to 10 kHz puts 90% of them in the top decade. |
| PSD interpolation | Linear in $f$ and $S$; whole-table rms by the trapezoid rule | Log-log (power law between samples); integrals exact for the interpolant | Measured spectra are tabulated on logarithmic grids over decades. For the same table (`acc_plane.dat`), the whole-table rms is 2.01956 m/s² by the trapezoid rule and 2.01891 m/s² for the log-log interpolant. |
| Outside the table | $S_1$ held below, last segment extrapolated above | Error for `PSDData`; rigid-body continuation below and power law above for `ContinuedPSD` | The displacement density $S/(2\pi f)^4$ is dominated by low frequencies, so the density below the table needs a physical form. |
| Density | The table only | $F\, \alpha_{\rm el}^2\, S_{\rm PSD}$ with isolator and deformation share | The model describes the sensor mount behind an isolator on a deforming platform. |
| Amplitude | $\sqrt{S(f_k)}$, level set by rescaling | $\sqrt{2 d S(f_k)/(M_b p_b(f_k))}$ | The expected mean square is $d \int S\, df$ for any $M$ and any sampling density, with no reference to a record. |
| Directions | Scalar | Planar, three direction rules, $d \in \{1, 2\}$ | The rule sets the cross-spectral densities $S_{ij}$ of the planar noise. |
| Rescaling | Every record to $a_{\rm target}$ by its own rms | None; `mean_square(r)` for inspection | Dividing each realization by its own record rms removes the scatter of the power between realizations, and the record rms depends on how many cycles of the slowest sinusoids the record holds. A target equal to the whole-table rms with a narrower band also raises the density in the band. |
| Velocity, displacement | Displacement only | Velocity and displacement, termwise and exact | Both come from the same `sincos` per term. |
| Time grid, output | $2^m \le 2^{20}$ points written to files, plus optional uniform resampling | Any times, in process, as 2 × N arrays (views into larger arrays allowed) | The noise is consumed at the time steps of a simulation, e.g., concatenated propagation segments. |
| Spectrum, verification | Unwindowed DFT of one record; Parseval check | Ensemble of Hann-windowed periodograms against the expected periodogram, with standard errors | A single record cannot test the density of a random process. The expected periodogram differs from the binned density by up to 10% below 200 Hz for the van spectrum at 2 Hz resolution. |
| Cost model | One `cos` per oscillator and grid point, serial, oscillator loop outside | One sine and cosine and six multiply-adds per sinusoid and time point (x and y of $a$, $u$, $s$), vectorized over blocks of 64 times, serial, or threaded over times with `use_threads=true` | Evaluation at arbitrary times needs all sinusoids for each time; the times are independent. |

## Approximating the Fortran setup

One band with uniform sampling and a fixed direction along x reproduces the structure of the Fortran program. The sample PSD of the Fortran program is in the history as `test/acc_plane.dat` (`git show 64905eb:test/acc_plane.dat > acc_plane.dat`). With the parameters $m = 16$, $\Delta t = 10^{-4}$ s, the band 20 to 1025 Hz, and $M = 50000$:

```julia
using NoiseTAI
using Statistics: mean

psd = PSDData("acc_plane.dat"; acceleration_unit = 1.0)  # (m/s²)²/Hz

m, dt = 16, 1e-4                # 2^m samples with step dt (s)
N = 2^m
f_lo, f_hi = 20.0, 1025.0       # band (Hz), inside [psd.f_min, psd.f_max]
M = 50_000                      # number of sinusoids
seed = 76989321

band = Band(f_lo, f_hi, M; sampling = UniformSampling(), directions = FixedDirection(1, 0))
r = NoiseRealization(seed, psd, band)

tlist = (0:(N-1)) .* dt         # the Fortran column n*dt holds the sum at (n-1)*dt
a = zeros(2, N)
s = zeros(2, N)
evaluate!(r, tlist; a, s)
acc = a[1, :]                   # m/s²
disp = s[1, :]                  # m

# Optional, by hand: rescale to a target rms as the Fortran program does
a_rms_target = 2.01956265143991
η = a_rms_target / sqrt(mean(abs2, acc))    # record rms, as in the Fortran program
# η = a_rms_target / sqrt(mean_square(r)[1, 1])  # or the grid-independent mean square
acc .*= η
disp .*= η
```

Without the last block, the mean square of `acc` scatters around $\int_{20}^{1025} S\, df = 1.626$ (m/s²)²; for this seed, `mean_square(r)[1, 1]` is 1.640 and the record gives 1.649. Rescaling to the whole-table rms multiplies the power in the band by about 2.5.

Several differences remain. The random numbers are not those of Ran2, so no realization matches a Fortran run sample by sample; only the statistics agree. Between table rows the density is a power law rather than a straight line. Both band edges must lie inside the table, since `PSDData` does not hold or extrapolate the density; a Fortran band that starts slightly below the first row has to be clipped to `psd.f_min` or use a `ContinuedPSD`. Frequencies lie in the half-open interval $[f_{\rm lo}, f_{\rm hi})$. The spectrum file has no counterpart; apply an FFT to `acc` or use `ensemble_psd` for many seeds.

## The original program in this repository's history

Commit 64905eb (the head of `master`) holds the Julia port: the interactive `main()`, which asks the same questions as `noise_TAI.f` and writes trace and spectrum files of the same layout (with `#` header lines), `Ran2State` (Ran2 in 32-bit integer arithmetic), `AccelerationTrace`, `AccelerationSpectrum`, `resample_acceleration_trace`, and the file writers. Check it out with `git switch --detach 64905eb`. That port interpolates the PSD linearly by default, takes the amplitudes as $\sqrt{2 S(f_k) (f_{\rm hi} - f_{\rm lo})/M}$ (a constant factor on the Fortran amplitudes, which cancels in the rescaling), makes the target rms optional, and adds a velocity column (commit 2876f68). Since commit 732b62e it draws the frequencies directly on the band, so it consumes the Ran2 stream differently from `noise_TAI.f` and gives other frequencies for the same seed. The commits before it (a1d92a7 to 912dcc4) use the rejection draw of the Fortran program, with a frequency variate for every candidate and a phase variate for every accepted one, in the same order.
