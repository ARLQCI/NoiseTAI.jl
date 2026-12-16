# SPDX-FileCopyrightText: © 2026 Michael Goerz <mail@michaelgoerz.net>
#
# SPDX-License-Identifier: MIT

using FFTW: FFTW, fft, ifft, rfft, rfftfreq
using Statistics: mean, std


@doc raw"""
Hann window of length ``N``, a smooth taper for the ends of a trace.

```julia
w = NoiseTAI.hann_window(N)
```
returns a vector with the ``N`` values

```math
w_n = \frac{1 - \cos(2\pi n/N)}{2}, \qquad n = 0, \dots, N - 1.
```

Multiplying a trace by the window before a Fourier transform keeps the power of
a strong peak from spreading over all frequencies ([leakage](https://en.wikipedia.org/wiki/Spectral_leakage)).
This is Eq. (27b) of [HarrisPIEEE1978](@cite).

# References

* [HarrisPIEEE1978](@cite) Harris, Proc. IEEE 66, 51 (1978)
"""
hann_window(N::Integer) = [0.5 * (1 - cos(2π * n / N)) for n = 0:(N-1)]


@doc raw"""
Frequencies of the discrete Fourier transform of a trace, without the negative ones.

```julia
f_grid = NoiseTAI.fourier_frequencies(N, dt)
```
returns a vector of the ``\lfloor N/2 \rfloor + 1`` frequencies
``0, 1/(N \Delta t), 2/(N \Delta t), \dots`` in Hz for a trace of ``N`` = `N`
samples with the time step ``\Delta t`` = `dt` (s). The spacing
``1/(N \Delta t)`` is the frequency resolution of the trace. The frequencies
belong to the values returned by [`NoiseTAI.periodogram`](@ref).
"""
fourier_frequencies(N::Integer, dt::Real) = collect(rfftfreq(N, 1 / dt))


# Factor that makes a periodogram one-sided: 2, except 1 at zero frequency
# and at the Nyquist frequency (for even N)
function _one_sided!(P, N)
    last_doubled = iseven(N) ? length(P) - 1 : length(P)
    P[2:last_doubled] .*= 2
    return P
end


@doc raw"""
Estimate of the one-sided PSD of a trace from its Fourier transform.

```julia
P = NoiseTAI.periodogram(x; dt)
```
takes the vector `x` of ``N`` real samples with the uniform time step
``\Delta t`` = `dt` (s), multiplies it by the
[`Hann window`](@ref NoiseTAI.hann_window) ``w_n``, and returns the [periodogram](https://en.wikipedia.org/wiki/Periodogram)

```math
P = \frac{2 |X|^2}{\sum_n w_n^2 / \Delta t},
```

where ``X`` is the discrete Fourier transform of the product. The result is a
vector on the frequencies [`NoiseTAI.fourier_frequencies`](@ref)`(N, dt)`, in the
square of the unit of `x` per Hz. At zero frequency and at the highest frequency
``1/(2\Delta t)`` (if ``N`` is even), there is no factor 2. This is the modified
periodogram of Welch's method (Sec. 3 of [Solomon1991](@cite)), here as a one-sided
PSD per Hz.

The integral of ``P`` over the frequency approximates the mean square of `x`. The
periodogram of a single trace scatters strongly around the PSD; average it over
many realizations, as [`ensemble_psd`](@ref) does.

# References

* [Solomon1991](@cite) Solomon, *PSD Computations Using Welch's Method*, Sandia
  Report SAND91-1533 (1991)
"""
function periodogram(x::AbstractVector{<:Real}; dt::Real)
    N = length(x)
    w = hann_window(N)
    P = abs2.(rfft(x .* w)) ./ ((1 / dt) * sum(abs2, w))
    return _one_sided!(P, N)
end


@doc raw"""
Estimate of the one-sided cross-spectral density of two traces.

```julia
P_xy = NoiseTAI.cross_periodogram(x, y; dt)
```
takes two vectors `x` and `y` of ``N`` real samples each, with the uniform time
step ``\Delta t`` = `dt` (s), and returns

```math
P_{xy} = \frac{2 X^* Y}{\sum_n w_n^2 / \Delta t},
```

where ``X`` and ``Y`` are the discrete Fourier transforms of `x` and `y`
multiplied by the [`Hann window`](@ref NoiseTAI.hann_window) ``w_n``. The result
is a complex vector on the same frequencies as for
[`NoiseTAI.periodogram`](@ref), which it equals for `y = x`.

Averaged over many realizations, ``P_{xy}`` measures how far the two signals are
correlated at each frequency. It averages to zero for independent signals.
"""
function cross_periodogram(x::AbstractVector{<:Real}, y::AbstractVector{<:Real}; dt::Real)
    N = length(x)
    length(y) == N || throw(DimensionMismatch("Records must have the same length"))
    w = hann_window(N)
    X = rfft(x .* w)
    Y = rfft(y .* w)
    P = conj.(X) .* Y ./ ((1 / dt) * sum(abs2, w))
    return _one_sided!(P, N)
end


"""
Frequency bins of equal width on a logarithmic axis.

```julia
bins = NoiseTAI.log_bins(f_grid; f_min, f_max, n_bins=50)
```
divides the range from `f_min` to `f_max` (Hz) into `n_bins` intervals of equal
logarithmic width and keeps those that contain at least one frequency of the
vector `f_grid`, typically from [`NoiseTAI.fourier_frequencies`](@ref). The result
can therefore have fewer than `n_bins` bins. A bin includes its lower edge, but
not its upper edge.

Returns a named tuple of vectors with one entry per bin: `lo` and `hi`, the
edges (Hz); `f`, the geometric mean of the edges (Hz); and `idx`, the vector of
the indices into `f_grid` that fall into the bin.
"""
function log_bins(
    f_grid::AbstractVector{<:Real};
    f_min::Real,
    f_max::Real,
    n_bins::Integer = 50
)
    0 < f_min < f_max || throw(ArgumentError("Need 0 < f_min < f_max"))
    edges = exp10.(range(log10(f_min), log10(f_max); length = n_bins + 1))
    # Without rounding errors, so that a frequency equal to `f_min` is included
    edges[1], edges[end] = f_min, f_max
    lo, hi, idx = Float64[], Float64[], Vector{Int}[]
    for i = 1:n_bins
        sel = findall(f -> edges[i] <= f < edges[i+1], f_grid)
        isempty(sel) && continue
        push!(lo, edges[i])
        push!(hi, edges[i+1])
        push!(idx, sel)
    end
    return (; lo, hi, idx, f = sqrt.(lo .* hi))
end


"""
Average a periodogram over frequency bins.

```julia
P̄ = NoiseTAI.binned(P, bins)
```
takes a vector `P` with one value for each Fourier frequency, e.g., from
[`NoiseTAI.expected_periodogram`](@ref), and the `bins` for the same Fourier
frequencies, from [`NoiseTAI.log_bins`](@ref) or the field `bins` of an
[`EnsemblePSD`](@ref). Returns a vector with the mean of `P` in each bin.
"""
binned(P::AbstractVector, bins) = [mean(@view P[sel]) for sel in bins.idx]


"""
Average a density over frequency bins.

```julia
S̄ = NoiseTAI.binned_reference(S, bins; sub=200)
```
returns a vector with the mean of the density `S`, a callable `S(f)`, in each of
the `bins` from [`NoiseTAI.log_bins`](@ref), computed from `sub` evenly spaced
frequencies across the bin.

The result does not account for the finite duration and time step of a trace. To
check an estimate from [`ensemble_psd`](@ref), use
[`NoiseTAI.expected_periodogram`](@ref) instead.
"""
binned_reference(S, bins; sub::Integer = 200) =
    [mean(S.(range(bins.lo[i], bins.hi[i]; length = sub))) for i in eachindex(bins.lo)]


@doc raw"""
Exact average of the periodogram over an infinite ensemble of traces.

```julia
P = NoiseTAI.expected_periodogram(S, N, dt; f_lo, f_hi, oversampling=32)
```
returns the expectation value of [`NoiseTAI.periodogram`](@ref) for traces of `N`
samples with the time step `dt` (s). The traces are noise with the one-sided
density `S`, a callable `S(f)`, between the frequencies `f_lo` and `f_hi` (Hz),
and no noise outside. The result is a vector on the frequencies
[`NoiseTAI.fourier_frequencies`](@ref)`(N, dt)`.

Set `f_lo` and `f_hi` to the range in which the noise of the traces exists. This
is not the range of the frequency bins in [`ensemble_psd`](@ref), because noise
outside the bins also contributes to the periodogram inside them.

* For realizations drawn from a single [`Band`](@ref), use its limits,
  `f_lo = band.f_lo` and `f_hi = band.f_hi`.
* For realizations drawn from several bands, call the function for each band,
  multiply each result by the factor for the directions of that band (see below),
  and add them up. For adjacent bands with the same directions, a single call
  from the lowest `f_lo` to the highest `f_hi` is enough.
* For realizations cut with [`restrict`](@ref), use the limits of the
  restriction, or those of the band where they are narrower.

Compare the result of [`ensemble_psd`](@ref) with this expectation rather than
with the density itself, because the periodogram of a finite trace differs from
the density in three ways:

* A trace of the duration ``N \Delta t`` cannot resolve frequencies closer than
  about ``1/(N \Delta t)``, which smooths the density over that width.
* A small part of the power at a strong peak appears at distant frequencies
  ([leakage](https://en.wikipedia.org/wiki/Spectral_leakage)).
* A vibration above ``1/(2\Delta t)``, the [Nyquist frequency](https://en.wikipedia.org/wiki/Nyquist_frequency), looks the same on
  the time grid as one below, and its power appears there ([aliasing](https://en.wikipedia.org/wiki/Aliasing)).

The difference is large where the density is steep on the scale of
``1/(N \Delta t)`` and near the Nyquist frequency. For example, take the
deformation density of the van in `data/platforms` (``f_{\rm el}`` = 22 Hz) behind
an elastomer mount (``f_0`` = 12 Hz, ``\zeta = 0.5``) from 0.01 to ``10^4`` Hz,
with ``N = 1024`` and ``\Delta t`` = 1/2048 s, a resolution of 2 Hz. Averaged over
30 logarithmic bins from 2 to 1000 Hz, the expected periodogram is up to 2.4 times
the density below 10 Hz and 1.7 times the density near 900 Hz, and the two agree
within about 7% between 20 and 400 Hz.

The expectation holds for the x and y components of [`NoiseRealization`](@ref)s
with [`IndependentDirections`](@ref) on the band from `f_lo` to `f_hi`, for any
number of sinusoids and any sampling density. For the other directions, multiply
it by the factors given for [`ensemble_psd`](@ref).

The result is the convolution of the density with the squared Fourier transform
of the window, evaluated on a frequency grid with the spacing
``1/(L N \Delta t)``, where ``L`` = `oversampling`. The relative error between
`f_lo` and `f_hi` is of the order of ``1/L^2`` near steep features and the
edges of the band, and far smaller elsewhere (at most ``2 \times 10^{-4}`` and
typically ``5 \times 10^{-9}`` for the example above). Values below about
``10^{-14}`` of the maximum are lost in rounding errors.
"""
function expected_periodogram(
    S,
    N::Integer,
    dt::Real;
    f_lo::Real,
    f_hi::Real,
    oversampling::Integer = 32
)
    0 < f_lo < f_hi < Inf || throw(ArgumentError("Need 0 < f_lo < f_hi < ∞"))
    L = oversampling
    NL = N * L
    T = N * dt
    δ = 1 / (L * T)  # spacing of the fine grid
    # Mass of the two-sided density S(|f|)/2 in each cell [jδ − δ/2, jδ + δ/2],
    # folded onto one period of the fine grid
    C = zeros(NL)
    j_lo = floor(Int, f_lo / δ + 0.5)
    j_hi = ceil(Int, f_hi / δ - 0.5)
    for j = j_lo:j_hi
        a = max((j - 0.5) * δ, f_lo)
        b = min((j + 0.5) * δ, f_hi)
        b > a || continue
        mass = _gauss_legendre_4(S, a, b) / 2
        mass > 0 || continue
        # Split the mass between the two nearest grid points so that its
        # first moment is kept (cloud-in-cell); this keeps the error second
        # order in δ also for cells clipped at the band edges
        center = _gauss_legendre_4(f -> f * S(f), a, b) / (2 * mass)
        i₀ = floor(Int, center / δ)
        λ = center / δ - i₀
        for (i, m) in ((i₀, (1 - λ) * mass), (i₀ + 1, λ * mass))
            C[mod(i, NL)+1] += m
            C[mod(-i, NL)+1] += m
        end
    end
    # |H(ν)|² of the Hann window on the fine grid, ν = iδ, periodic in 1/dt,
    # from the transform of the zero-padded window (accurate also in the far
    # sidelobes, where closed forms lose digits to cancellation)
    w = hann_window(N)
    K = abs2.(fft([w; zeros(NL - N)]))
    # E|Xₘ|² = Σⱼ Cⱼ K(j − mL), a circular cross-correlation
    E = real.(ifft(fft(C) .* conj.(fft(K))))
    P = [E[m*L+1] for m = 0:(N÷2)] ./ ((1 / dt) * sum(abs2, w))
    return _one_sided!(P, N)
end


# ∫ g over [a, b] by four-point Gauss–Legendre quadrature
function _gauss_legendre_4(g, a, b)
    x₁, x₂ = 0.3399810435848563, 0.8611363115940526
    w₁, w₂ = 0.6521451548625461, 0.3478548451374538
    c, h = (a + b) / 2, (b - a) / 2
    return h * (w₁ * (g(c - h * x₁) + g(c + h * x₁)) + w₂ * (g(c - h * x₂) + g(c + h * x₂)))
end


@doc raw"""
Estimate of the PSD of an ensemble of realizations, with error bars.

```julia
estimate = ensemble_psd(realizations, tlist; f_min, f_max, n_bins=50, use_threads=false)
```
takes a vector of [`NoiseRealization`](@ref)s and evaluates the acceleration of
each on the uniform time grid `tlist` (s). It computes the
[`NoiseTAI.periodogram`](@ref) of the x and y components and their
[`NoiseTAI.cross_periodogram`](@ref), and averages them over the realizations and
over the `n_bins` frequency bins of [`NoiseTAI.log_bins`](@ref) from `f_min` to
`f_max` (Hz), without the bins that contain no Fourier frequency.

Returns an [`EnsemblePSD`](@ref) with the averages and their [standard errors](https://en.wikipedia.org/wiki/Standard_error),
which follow from the scatter between the realizations.

To check the ensemble, compare the averages with
[`NoiseTAI.expected_periodogram`](@ref) for the density `S`, averaged over the
same bins with [`NoiseTAI.binned`](@ref). The expectation depends on the limits
`f_lo` and `f_hi` of the [`Band`](@ref) of the realizations, not on `f_min` and
`f_max`, which only select the part of the spectrum to look at. The PSDs
``S_{xx}`` and ``S_{yy}`` of the two components and their [cross-spectral density](https://en.wikipedia.org/wiki/Spectral_density#Cross-spectral_density) ``S_{xy}`` depend on the
directions of the sinusoids: ``S_{ij} = \delta_{ij} S`` for
[`IndependentDirections`](@ref), ``n_i n_j S`` for the [`FixedDirection`](@ref)
``\vec{n}``, and ``\delta_{ij} S/2`` for [`RandomCommonDirection`](@ref).

With `use_threads=true`, [`evaluate!`](@ref) distributes the times of each
realization over all threads of the Julia process. The result is identical.
"""
function ensemble_psd(
    realizations::AbstractVector{NoiseRealization},
    tlist::AbstractVector{<:Real};
    f_min::Real,
    f_max::Real,
    n_bins::Integer = 50,
    use_threads::Bool = false
)
    n_r = length(realizations)
    n_r > 0 || throw(ArgumentError("ensemble_psd needs at least one realization"))
    N = length(tlist)
    N > 1 || throw(ArgumentError("ensemble_psd needs at least two times"))
    dt = (tlist[end] - tlist[1]) / (N - 1)
    # The second term allows for the rounding of the times themselves, which
    # exceeds 1e-9 dt on a fine grid far from t = 0
    tol = 1e-9 * dt + 4 * eps(Float64(maximum(abs, tlist)))
    if !(dt > 0 && all(abs(tlist[i] - tlist[i-1] - dt) <= tol for i = 2:N))
        throw(ArgumentError("ensemble_psd requires a uniform, increasing time grid"))
    end
    f_grid = fourier_frequencies(N, dt)
    bins = log_bins(f_grid; f_min, f_max, n_bins)
    if isempty(bins.idx)
        msg = "No Fourier frequency of the time grid, 0 to $(f_grid[end]) Hz in steps of $(f_grid[2]) Hz, lies between f_min = $f_min Hz and f_max = $f_max Hz"
        throw(ArgumentError(msg))
    end
    n_b = length(bins.idx)
    B_xx = zeros(n_b, n_r)
    B_yy = zeros(n_b, n_r)
    B_xy = zeros(ComplexF64, n_b, n_r)
    P_xx = zeros(length(f_grid))
    P_yy = zeros(length(f_grid))
    P_xy = zeros(ComplexF64, length(f_grid))
    a = zeros(2, N)
    for (j, r) in enumerate(realizations)
        evaluate!(a, nothing, nothing, r, tlist; use_threads)
        x = a[1, :]
        y = a[2, :]
        p_xx = periodogram(x; dt)
        p_yy = periodogram(y; dt)
        p_xy = cross_periodogram(x, y; dt)
        B_xx[:, j] = binned(p_xx, bins)
        B_yy[:, j] = binned(p_yy, bins)
        B_xy[:, j] = binned(p_xy, bins)
        P_xx .+= p_xx ./ n_r
        P_yy .+= p_yy ./ n_r
        P_xy .+= p_xy ./ n_r
    end
    return EnsemblePSD(
        bins.f,
        bins.lo,
        bins.hi,
        length.(bins.idx),
        vec(mean(B_xx; dims = 2)),
        vec(mean(B_yy; dims = 2)),
        vec(mean(B_xy; dims = 2)),
        _standard_error(B_xx),
        _standard_error(B_yy),
        _standard_error(real.(B_xy)),
        _standard_error(imag.(B_xy)),
        n_r,
        N,
        dt,
        f_grid,
        P_xx,
        P_yy,
        P_xy,
        bins
    )
end


# Standard error of the mean over the realizations (columns of `B`), for each
# frequency bin (row of `B`)
function _standard_error(B)
    n_r = size(B, 2)
    if n_r > 1
        return vec(std(B; dims = 2)) ./ sqrt(n_r)
    else
        return fill(NaN, size(B, 1))
    end
end


"""
Estimate of the PSD of an ensemble, with error bars.

The function [`ensemble_psd`](@ref) returns an object of this type, with the
averages over the ensemble for the x and y components of the acceleration.

# Fields
- `f`, `lo`, `hi`: centers (geometric means of the edges) and edges of the
  frequency bins (Hz)
- `n_grid`: number of Fourier frequencies in each bin
- `S_xx`, `S_yy`, `S_xy`: PSDs of the two components and their (complex)
  cross-spectral density, averaged over the realizations and over each bin
  ((m/s²)²/Hz)
- `standard_error_xx`, `standard_error_yy`, `standard_error_xy_re`,
  `standard_error_xy_im`: standard errors of `S_xx`, of `S_yy`, and of the real and
  imaginary parts of `S_xy` (`NaN` for a single realization)
- `n_realizations`: number of realizations
- `N`, `dt`: number of times and time step (s) of each trace
- `f_grid`: Fourier frequencies (Hz)
- `P_xx`, `P_yy`, `P_xy`: averages over the realizations at each Fourier
  frequency, without bins
- `bins`: the bins, as returned by [`NoiseTAI.log_bins`](@ref)
"""
struct EnsemblePSD{B}
    f::Vector{Float64}
    lo::Vector{Float64}
    hi::Vector{Float64}
    n_grid::Vector{Int}
    S_xx::Vector{Float64}
    S_yy::Vector{Float64}
    S_xy::Vector{ComplexF64}
    standard_error_xx::Vector{Float64}
    standard_error_yy::Vector{Float64}
    standard_error_xy_re::Vector{Float64}
    standard_error_xy_im::Vector{Float64}
    n_realizations::Int
    N::Int
    dt::Float64
    f_grid::Vector{Float64}
    P_xx::Vector{Float64}
    P_yy::Vector{Float64}
    P_xy::Vector{ComplexF64}
    bins::B
end


function Base.show(io::IO, estimate::EnsemblePSD)
    print(
        io,
        "EnsemblePSD(",
        length(estimate.f),
        " bins, ",
        estimate.n_realizations,
        " realizations, N=",
        estimate.N,
        ", dt=",
        estimate.dt,
        ")"
    )
end
