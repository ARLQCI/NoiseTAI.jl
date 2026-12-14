using FFTW: FFTW, fft, ifft, rfft, rfftfreq
using Statistics: mean, std


@doc raw"""
Hann window of length ``N``.

```julia
w = NoiseTAI.hann_window(N)
```
returns the ``N`` values

```math
w_n = \frac{1 - \cos(2\pi n/N)}{2}, \qquad n = 0, \dots, N - 1.
```

"""
hann_window(N::Integer) = [0.5 * (1 - cos(2π * n / N)) for n = 0:(N-1)]


@doc raw"""
One-sided frequencies of the discrete Fourier transform of a record.

```julia
f_grid = NoiseTAI.fourier_frequencies(N, dt)
```
returns the ``\lfloor N/2 \rfloor + 1`` non-negative frequencies
``k/(N \Delta t)`` in Hz of a record of ``N`` = `N` samples with spacing
``\Delta t`` = `dt` (s), the axis of [`NoiseTAI.periodogram`](@ref).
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
One-sided Hann-windowed periodogram of a record.

```julia
P = NoiseTAI.periodogram(x; dt)
```
multiplies the samples `x`, taken on a uniform time grid with spacing
``\Delta t`` = `dt` (s), by the [`Hann window`](@ref NoiseTAI.hann_window)
``w_n``, takes the discrete Fourier transform ``X`` of the windowed record, and
returns the one-sided density

```math
P = \frac{2 |X|^2}{\sum_n w_n^2 / \Delta t}
```

on the frequencies [`NoiseTAI.fourier_frequencies`](@ref), in units²/Hz
(without the factor 2 at zero frequency and at the Nyquist frequency). The
periodogram estimates the one-sided PSD of the process of which `x` is one
realization; ``\int P df`` approximates the mean square of `x`.
"""
function periodogram(x::AbstractVector{<:Real}; dt::Real)
    N = length(x)
    w = hann_window(N)
    P = abs2.(rfft(x .* w)) ./ ((1 / dt) * sum(abs2, w))
    return _one_sided!(P, N)
end


@doc raw"""
One-sided Hann-windowed cross-periodogram of two records.

```julia
P_xy = NoiseTAI.cross_periodogram(x, y; dt)
```
returns

```math
P_{xy} = \frac{2 X^* Y}{\sum_n w_n^2 / \Delta t}
```

on the frequencies [`NoiseTAI.fourier_frequencies`](@ref), with ``X`` and ``Y``
the transforms of the Hann-windowed records `x` and `y`. This is the estimate
of the one-sided cross-spectral density
``S_{xy}(f) = (2/T) \langle X^*(f) Y(f) \rangle`` (complex, units²/Hz). For
`y = x`, it equals [`NoiseTAI.periodogram`](@ref).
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
Logarithmic frequency bins that contain at least one Fourier frequency.

```julia
bins = NoiseTAI.log_bins(f_grid; f_min, f_max, n_bins=50)
```
divides the range from `f_min` to `f_max` into `n_bins` intervals of equal
logarithmic width and keeps those that contain at least one frequency of
`f_grid` (lower edge included, upper edge excluded). Returns a named tuple with
the fields `lo` and `hi` (edges, Hz), `f` (geometric midpoints, Hz), and `idx`
(for each bin, the indices into `f_grid` that fall into it).
"""
function log_bins(
    f_grid::AbstractVector{<:Real};
    f_min::Real,
    f_max::Real,
    n_bins::Integer = 50
)
    0 < f_min < f_max || throw(ArgumentError("Need 0 < f_min < f_max"))
    edges = exp10.(range(log10(f_min), log10(f_max); length = n_bins + 1))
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
returns, for each bin of [`NoiseTAI.log_bins`](@ref), the mean of the values of
`P` (one per Fourier frequency) that fall into it.
"""
binned(P::AbstractVector, bins) = [mean(@view P[sel]) for sel in bins.idx]


"""
Average a density over the same bins as a periodogram.

```julia
S̄ = NoiseTAI.binned_reference(S, bins; sub=200)
```
samples the density `S(f)` at `sub` evenly spaced points across each bin of
[`NoiseTAI.log_bins`](@ref) and returns their means, the counterpart of
[`NoiseTAI.binned`](@ref) for a density known at all frequencies. It ignores the
finite resolution of the record; see [`NoiseTAI.expected_periodogram`](@ref)
for the exact expectation.
"""
binned_reference(S, bins; sub::Integer = 200) =
    [mean(S.(range(bins.lo[i], bins.hi[i]; length = sub))) for i in eachindex(bins.lo)]


@doc raw"""
Expected Hann-windowed periodogram of a record with a given density.

```julia
P = NoiseTAI.expected_periodogram(S, N, dt; f_min, f_max, oversampling=32)
```
returns the expectation of [`NoiseTAI.periodogram`](@ref) for records of `N`
samples with spacing `dt` (s) of a stationary process with the one-sided density
``S(f)`` from `f_min` to `f_max` and zero outside, on the frequencies
[`NoiseTAI.fourier_frequencies`](@ref). This is the density convolved with the
squared transform of the window, including the leakage from steep parts of the
density, the finite resolution ``1/(N \Delta t)``, and aliasing from above the
Nyquist frequency. It is the reference to compare an ensemble estimate against.
Because of these three effects, it can differ strongly from the density averaged
over the same bins ([`NoiseTAI.binned_reference`](@ref)) where the density
changes by orders of magnitude within a few resolution widths or extends past
the Nyquist frequency. For the deformation density of the van spectrum in
`data/platforms` (``f_{\rm el}`` = 22 Hz) behind an elastomer mount (``f_0`` =
12 Hz, ``\zeta = 0.5``), on 0.01 to ``10^4`` Hz, with ``N = 1024`` and
``\Delta t`` = 1/2048 s (a resolution of 2 Hz), the two differ by a factor of up
to 2.4 below 10 Hz and by 73% near 900 Hz, and agree within 7% between 20 and
400 Hz. The expectation holds for the ensemble of [`NoiseRealization`](@ref)s on
the band from `f_min` to `f_max` for any number of sinusoids and any sampling
density.

The convolution is evaluated on a frequency grid `oversampling` times finer
than the Fourier grid. The density is integrated over each cell by four-point
Gauss–Legendre quadrature, and the mass of each cell is split between its two
nearest grid points so that its first moment is kept. Within the band, the
relative error is of the order of ``1/L^2`` near steep features and band
edges, with ``L`` = `oversampling`, and far smaller elsewhere
(``2 \times 10^{-4}`` at most and ``5 \times 10^{-9}`` typically for the van
density with the default). Values below about ``10^{-14}`` of the maximum
are at the round-off floor of the convolution.
"""
function expected_periodogram(
    S,
    N::Integer,
    dt::Real;
    f_min::Real,
    f_max::Real,
    oversampling::Integer = 32
)
    0 < f_min < f_max < Inf || throw(ArgumentError("Need 0 < f_min < f_max < ∞"))
    L = oversampling
    NL = N * L
    T = N * dt
    δ = 1 / (L * T)  # spacing of the fine grid
    # Mass of the two-sided density S(|f|)/2 in each cell [jδ − δ/2, jδ + δ/2],
    # folded onto one period of the fine grid
    C = zeros(NL)
    j_lo = floor(Int, f_min / δ + 0.5)
    j_hi = ceil(Int, f_max / δ - 0.5)
    for j = j_lo:j_hi
        a = max((j - 0.5) * δ, f_min)
        b = min((j + 0.5) * δ, f_max)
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
Spectral densities of an ensemble of realizations, averaged over log bins.

```julia
estimate = ensemble_psd(realizations, tlist; f_min, f_max, n_bins=50)
```
evaluates each [`NoiseRealization`](@ref) on the uniform time grid `tlist`
(s), takes the Hann-windowed (cross-)periodograms of its acceleration
components, see [`NoiseTAI.periodogram`](@ref), and averages them over the
realizations and over the logarithmic bins of [`NoiseTAI.log_bins`](@ref) from
`f_min` to `f_max`. This is the measurement of a spectral density applied to the
model, with the duration of `tlist` as the segment. The error bars are the
standard errors of the bin means over the realizations, valid for any sampling
density. Compare with [`NoiseTAI.expected_periodogram`](@ref) (binned with
[`NoiseTAI.binned`](@ref)) or with [`NoiseTAI.binned_reference`](@ref), times
the cross-spectral factors of the direction rule: ``S_{ij} = \delta_{ij} S``
for [`IndependentDirections`](@ref), ``n_i n_j S`` for
[`FixedDirection`](@ref), and ``\delta_{ij} S/2`` for
[`RandomCommonDirection`](@ref).

# Returns

An [`EnsemblePSD`](@ref).
"""
function ensemble_psd(
    realizations::AbstractVector{NoiseRealization},
    tlist::AbstractVector{<:Real};
    f_min::Real,
    f_max::Real,
    n_bins::Integer = 50
)
    N = length(tlist)
    dt = (tlist[end] - tlist[1]) / (N - 1)
    if !all(abs(tlist[i] - tlist[i-1] - dt) <= 1e-9 * dt for i = 2:N)
        throw(ArgumentError("ensemble_psd requires a uniform time grid"))
    end
    f_grid = fourier_frequencies(N, dt)
    bins = log_bins(f_grid; f_min, f_max, n_bins)
    n_r = length(realizations)
    n_b = length(bins.idx)
    B_xx = zeros(n_b, n_r)
    B_yy = zeros(n_b, n_r)
    B_xy = zeros(ComplexF64, n_b, n_r)
    P_xx = zeros(length(f_grid))
    P_yy = zeros(length(f_grid))
    P_xy = zeros(ComplexF64, length(f_grid))
    a = zeros(2, N)
    for (j, r) in enumerate(realizations)
        evaluate!(a, nothing, nothing, r, tlist)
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
    se(B) = n_r > 1 ? vec(std(B; dims = 2)) ./ sqrt(n_r) : fill(NaN, size(B, 1))
    return EnsemblePSD(
        bins.f,
        bins.lo,
        bins.hi,
        length.(bins.idx),
        vec(mean(B_xx; dims = 2)),
        vec(mean(B_yy; dims = 2)),
        vec(mean(B_xy; dims = 2)),
        se(B_xx),
        se(B_yy),
        se(real.(B_xy)),
        se(imag.(B_xy)),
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


"""
Binned ensemble estimate of the spectral densities, returned by `ensemble_psd`.

```julia
estimate = ensemble_psd(realizations, tlist; f_min, f_max)
```

# Fields
- `f`, `lo`, `hi`: geometric midpoints and edges of the bins (Hz)
- `n_grid`: number of Fourier frequencies in each bin
- `S_xx`, `S_yy`: binned ensemble means of the periodograms of ``a_x`` and ``a_y``
  ((m/s²)²/Hz)
- `S_xy`: binned ensemble mean of the cross-periodogram (complex)
- `σ_xx`, `σ_yy`, `σ_xy_re`, `σ_xy_im`: standard errors of these means over the
  realizations (of the real and imaginary parts for `S_xy`)
- `n_realizations`, `N`, `dt`: size of the ensemble and of the records
- `f_grid`, `P_xx`, `P_yy`, `P_xy`: the Fourier frequencies and the unbinned
  ensemble means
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
    σ_xx::Vector{Float64}
    σ_yy::Vector{Float64}
    σ_xy_re::Vector{Float64}
    σ_xy_im::Vector{Float64}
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
