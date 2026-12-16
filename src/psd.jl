# SPDX-FileCopyrightText: © 2026 Michael Goerz <mail@michaelgoerz.net>
#
# SPDX-License-Identifier: MIT

using RecipesBase: RecipesBase, @recipe


"""
Abstract supertype of the acceleration power spectral densities ``S(f)``.

Every concrete `SpectralDensity` is callable: `S(f)` returns the one-sided
acceleration PSD in (m/s²)²/Hz at the frequency `f` in Hz. One-sided means that
the integral of ``S(f)`` over the positive frequencies alone is the mean square
of the acceleration. The functions that integrate a density or draw noise from
it, such as [`rms_acceleration`](@ref) and [`NoiseRealization`](@ref), also
accept any other callable with that meaning, e.g., `f -> 1e-4 / f`.
"""
abstract type SpectralDensity end


# Log-log interpolant of tabulated density: a power law between samples
struct LogLogInterpolation
    f::Vector{Float64}
    S::Vector{Float64}
end


# Same expression as `interp_loglog` in test/reference_platforms.jl, so that
# densities reproduce the reference to rounding
function (itp::LogLogInterpolation)(x::Real)
    f, S = itp.f, itp.S
    j = clamp(searchsortedlast(f, x), 1, length(f) - 1)
    t = log(x / f[j]) / log(f[j+1] / f[j])
    return exp((1 - t) * log(S[j]) + t * log(S[j+1]))
end


# ∫ S₁ (f/f₁)ᵇ fᵐ df over [x₁, x₂] within one segment of a power law through
# (f₁, S₁), for the mean square (m = 0) and the displacement (m = -4).  For
# m = 0 and [x₁, x₂] = [f₁, f₂] this is the expression of `rms_loglog` in
# test/reference_platforms.jl.
function _powerlaw_integral(f₁, S₁, b, x₁, x₂, m)
    c = S₁ * f₁^m
    e = b + m + 1
    if abs(e) < 1e-12
        return c * f₁ * log(x₂ / x₁)
    else
        return c * f₁ / e * ((x₂ / f₁)^e - (x₁ / f₁)^e)
    end
end


# ∫ S(f) fᵐ df over [a, b] ⊆ [f[1], f[end]] for the log-log interpolant
function _loglog_integral(f, S, a, b, m)
    total = 0.0
    for i = 1:(length(f)-1)
        x₁ = max(a, f[i])
        x₂ = min(b, f[i+1])
        x₂ <= x₁ && continue
        slope = log(S[i+1] / S[i]) / log(f[i+1] / f[i])
        if x₁ == f[i] && x₂ == f[i+1] && m == 0
            # bitwise the expression of `rms_loglog`
            f₁, f₂, S₁ = f[i], f[i+1], S[i]
            total += if abs(slope + 1) < 1e-12
                S₁ * f₁ * log(f₂ / f₁)
            else
                S₁ * f₁ / (slope + 1) * ((f₂ / f₁)^(slope + 1) - 1)
            end
        else
            total += _powerlaw_integral(f[i], S[i], slope, x₁, x₂, m)
        end
    end
    return total
end


@doc raw"""
Measured one-sided acceleration PSD ``S(f)``, tabulated in a file or in arrays.

```julia
psd = PSDData(file; acceleration_unit=1.0)
```
reads the [power spectral density](https://en.wikipedia.org/wiki/Spectral_density) (PSD) from the text file with the path `file`
(a string). The `file` must contain two whitespace-separated columns; lines
starting with `#` are ignored as comments:

* Column 1: frequency (Hz), positive and in strictly ascending order
* Column 2: one-sided acceleration PSD in a²/Hz, positive

The `acceleration_unit` is the conversion factor from the file's acceleration
unit ``a`` to m/s²: `acceleration_unit=9.80665` if the PSD is in g²/Hz, `1.0` if
it is already in (m/s²)²/Hz.

```julia
psd = PSDData(f, S)
```
takes a vector of frequencies `f` (Hz, strictly ascending, positive) and a
vector `S` of the densities at these frequencies in (m/s²)²/Hz (positive).

The resulting `psd` is a [`SpectralDensity`](@ref): the call `psd(f)` returns
``S(f)`` in (m/s²)²/Hz within the tabulated range, from `psd.f_min` to
`psd.f_max`. Between two samples, it interpolates with a power law, a straight
line in a plot of ``\log S`` against ``\log f``. It throws an error outside the
tabulated range; use [`ContinuedPSD`](@ref) for a density defined at all
``f > 0``.

A `PSDData` object can be plotted directly with any `Plots`-compatible backend,
showing ``S(f)`` in (m/s²)²/Hz vs frequency in Hz.

# Fields
- `f_min`: lowest tabulated frequency (Hz)
- `f_max`: highest tabulated frequency (Hz)
- `n_samples`: number of tabulated points
- `rms`: rms acceleration ``\sqrt{\int S(f) df}`` from `f_min` to `f_max` in
  m/s², integrated exactly for the power laws between the samples
- `f`: tabulated frequencies (Hz)
- `S`: tabulated density ((m/s²)²/Hz)
"""
struct PSDData <: SpectralDensity
    f_min::Float64
    f_max::Float64
    n_samples::Int
    rms::Float64
    f::Vector{Float64}
    S::Vector{Float64}
end


function PSDData(f::AbstractVector{<:Real}, S::AbstractVector{<:Real})
    freqs = collect(Float64, f)
    values = collect(Float64, S)
    if length(freqs) != length(values)
        throw(ArgumentError("f and S must have the same length"))
    end
    if length(freqs) < 2
        throw(ArgumentError("A PSD needs at least two samples"))
    end
    if !all(diff(freqs) .> 0)
        throw(ArgumentError("Frequencies must be strictly ascending"))
    end
    if !(freqs[1] > 0 && all(values .> 0))
        throw(ArgumentError("A PSD needs positive frequencies and densities"))
    end
    rms = sqrt(_loglog_integral(freqs, values, freqs[1], freqs[end], 0))
    return PSDData(freqs[1], freqs[end], length(freqs), rms, freqs, values)
end


function PSDData(file::AbstractString; acceleration_unit::Real = 1.0)
    freqs = Float64[]
    values = Float64[]
    for line in eachline(file)
        s = strip(line)
        (isempty(s) || startswith(s, '#')) && continue
        cols = split(s)
        length(cols) < 2 && continue
        push!(freqs, parse(Float64, replace(cols[1], "d" => "e")))
        push!(values, parse(Float64, replace(cols[2], "d" => "e")))
    end
    values .*= acceleration_unit^2  # convert to (m/s²)²/Hz
    return PSDData(freqs, values)
end


function (psd::PSDData)(f::Real)
    if f < psd.f_min || f > psd.f_max
        error("Frequency $f Hz is outside PSD data range [$(psd.f_min), $(psd.f_max)] Hz")
    end
    return LogLogInterpolation(psd.f, psd.S)(f)
end


function Base.show(io::IO, psd::PSDData)
    print(io, "PSDData(f_min=", psd.f_min, ", f_max=", psd.f_max, ", rms=", psd.rms, ")")
end


function Base.show(io::IO, ::MIME"text/plain", psd::PSDData)
    println(io, "PSDData S(f) with ", psd.n_samples, " samples")
    println(io, "   f_min: ", psd.f_min, " Hz")
    println(io, "   f_max: ", psd.f_max, " Hz")
    print(io, "   rms:  ", psd.rms, " m/s²")
end


@recipe function f(psd::PSDData)
    xguide --> "Frequency (Hz)"
    yguide --> "S(f) ((m/s²)²/Hz)"
    psd.f, psd.S
end


"""
Pointwise maximum of several measured spectra.

```julia
envelope = psd_envelope(psds...)
```
takes one or more [`PSDData`](@ref) objects `psds`, e.g., the spectra of
several runs or several locations on one platform, and returns a new `PSDData`
with the largest of their densities at each frequency.

The envelope covers the range that all `psds` have in common (an
`ArgumentError` if there is none), and its samples are at the sample
frequencies of all `psds` within that range. Between its samples, it
interpolates with a power law, like any `PSDData`, so it can fall slightly below
the larger of two spectra that cross there.
"""
function psd_envelope(psds::PSDData...)
    isempty(psds) && throw(ArgumentError("psd_envelope needs at least one PSD"))
    f_min = maximum(psd.f_min for psd in psds)
    f_max = minimum(psd.f_max for psd in psds)
    if f_max <= f_min
        throw(ArgumentError("The PSDs have no common frequency range"))
    end
    f = sort(
        unique(filter(x -> f_min <= x <= f_max, reduce(vcat, [psd.f for psd in psds])))
    )
    S = zeros(length(f))
    for psd in psds
        itp = LogLogInterpolation(psd.f, psd.S)
        for (k, x) in enumerate(f)
            S[k] = max(S[k], itp(x))
        end
    end
    return PSDData(f, S)
end
