# SPDX-FileCopyrightText: © 2026 Michael Goerz <mail@michaelgoerz.net>
#
# SPDX-License-Identifier: MIT

using QuadGK: quadgk


@doc raw"""
Estimated density below the measured range, from the slow motion of the platform.

```julia
S = NoiseTAI.low_continuation(f, f_e, S_e, f_rb, σ_rb)
```
returns the density ``S(f) = 2 S_{\rm rb} x^2/(1 + x^{2 + \xi})`` in (m/s²)²/Hz at
the frequency `f` (Hz), with ``x = f/f_{\rm rb}`` and
``S_{\rm rb} = \sigma_{\rm rb}^2/f_{\rm rb}``. The frequency ``f_{\rm rb}`` =
`f_rb` (Hz) of the rigid-body motion and its rms acceleration ``\sigma_{\rm rb}``
= `σ_rb` (m/s²) near ``f_{\rm rb}`` set the density ``S(f_{\rm rb}) = S_{\rm rb}``.
The exponent ``\xi`` is solved so that ``S(f_e) = S_e`` at the lower edge
``f_e`` = `f_e` (Hz) of the measured range, where the measured density is
``S_e`` = `S_e` ((m/s²)²/Hz). Above ``f_{\rm rb}``, the density falls as
``f^{-\xi}``, and below, as ``f^2``, so that the density ``S(f)/(2\pi f)^2`` of the
velocity stays finite toward ``f = 0``. This is a simple form with these limits, not
the result of a mechanical model.

Throws an `ArgumentError` if no such ``\xi`` exists, i.e., if
``2 S_{\rm rb} x_e^2 / S_e \le 1`` with ``x_e = f_e/f_{\rm rb}``, or if
``f_{\rm rb} \ge f_e``.

The mean square acceleration between 0 and ``2 f_{\rm rb}`` is close to
``\sigma_{\rm rb}^2`` (between ``0.8 \sigma_{\rm rb}^2`` and
``1.6 \sigma_{\rm rb}^2`` for ``0.6 \le \xi \le 6``). Up to ``f_e``, it can be
much larger if the density falls slowly above ``f_{\rm rb}``: for the DC-8
spectrum in `data/platforms`, with ``\sigma_{\rm rb}`` = 0.05 m/s² and
``\xi \approx 0.6``, the rms acceleration up to ``f_e`` = 5.2 Hz is 0.17 m/s².
"""
function low_continuation(f, f_e, S_e, f_rb, σ_rb)
    S_rb, ξ = _low_continuation_parameters(f_e, S_e, f_rb, σ_rb)
    x = f / f_rb
    return 2 * S_rb * x^2 / (1 + x^(2 + ξ))
end


# S_rb and ξ of `low_continuation`, with the same expressions as
# `low_continuation` in test/reference_platforms.jl
function _low_continuation_parameters(f_e, S_e, f_rb, σ_rb)
    if !(0 < f_rb < f_e)
        throw(
            ArgumentError(
                "The rigid-body frequency f_rb = $f_rb Hz must lie between 0 and " *
                "the lower edge f_e = $f_e Hz of the measured density"
            )
        )
    end
    S_rb = σ_rb^2 / f_rb
    x_e = f_e / f_rb
    arg = 2 * S_rb * x_e^2 / S_e
    if !(arg > 1)
        throw(
            ArgumentError(
                "No continuation from the rigid-body motion (f_rb = $f_rb Hz, " *
                "sigma_rb = $σ_rb m/s²) meets the measured density S_e = $S_e " *
                "(m/s²)²/Hz at f_e = $f_e Hz: it requires " *
                "2 S_rb x_e² / S_e > 1 with S_rb = sigma_rb²/f_rb and x_e = f_e/f_rb, " *
                "but 2 S_rb x_e² / S_e = $arg. Increase sigma_rb or lower f_rb."
            )
        )
    end
    ξ = log(2 * S_rb * x_e^2 / S_e - 1) / log(x_e) - 2
    return S_rb, ξ
end


@doc raw"""
Exponent of the power law that continues a measured density above its range.

```julia
b = NoiseTAI.upper_slope(f, S)
```
takes the vectors of the sample frequencies `f` (Hz, ascending) and of the
densities `S` ((m/s²)²/Hz) and fits a power law ``S \propto f^b`` to the samples
with ``f \ge f_{\max}/10``, where ``f_{\max}`` = `f[end]` (a
least-squares fit of ``\log S`` against ``\log f``). It returns ``b``, or 0 if
the fitted exponent is positive: a density that rises toward its upper edge is
continued as a constant.

All samples have the same weight in the fit, so the result for a
[`psd_envelope`](@ref) also depends on how many spectra it combines.
"""
function upper_slope(f, S)
    sel = f .>= last(f) / 10
    lf, lS = log.(f[sel]), log.(S[sel])
    lf0, lS0 = sum(lf) / length(lf), sum(lS) / length(lS)
    b = sum((lf .- lf0) .* (lS .- lS0)) / sum((lf .- lf0) .^ 2)
    return min(b, 0.0)
end


@doc raw"""
Measured density continued below and above its range, defined for all ``f > 0``.

```julia
S_PSD = ContinuedPSD(psd; f_rb, sigma_rb)
```
wraps the measured [`PSDData`](@ref) `psd`. The mandatory keyword `sigma_rb` can
also be given as its unicode alias `σ_rb`. The call `S_PSD(f)` returns the density
in (m/s²)²/Hz at any frequency `f` > 0 in Hz:

* Within the measured range, from `psd.f_min` to `psd.f_max`, it is `psd(f)`.
* Below `psd.f_min`, it is an estimate that is consistent with what is known
  independently about the rigid-body motion of the platform, the slow motion in
  which the platform moves as a whole, as a [rigid body](https://en.wikipedia.org/wiki/Rigid_body), without bending. From
  the frequency ``f_{\rm rb}`` = `f_rb` (Hz) of this motion and its rms
  acceleration ``\sigma_{\rm rb}`` = `sigma_rb` (m/s²) near that frequency, the
  density is

  ```math
  S(f) = \frac{2 S_{\rm rb} x^2}{1 + x^{2 + \xi}},
  \qquad
  x = \frac{f}{f_{\rm rb}},
  \qquad
  S_{\rm rb} = \frac{\sigma_{\rm rb}^2}{f_{\rm rb}},
  ```

  with ``S(f_{\rm rb}) = S_{\rm rb}`` and the exponent ``\xi`` solved so that the
  density meets the first sample (see
  [`NoiseTAI.low_continuation`](@ref low_continuation)).
* Above `psd.f_max`, it is the power law

  ```math
  S(f) = S_{\max} \left(\frac{f}{f_{\max}}\right)^b
  ```

  through the last sample ``(f_{\max}, S_{\max})``, with the exponent ``b`` from
  a fit to the samples above ``f_{\max}/10``, or the constant ``S_{\max}``
  (``b = 0``) if the measured density rises there (see
  [`NoiseTAI.upper_slope`](@ref upper_slope)).

The result is the density of the total motion at each frequency. The rigid-body
motion determines it near ``f_{\rm rb}``, but between ``f_{\rm rb}`` and
`psd.f_min`, it can also include deformation of the platform. Likewise, the
measured density can include rigid-body motion. To separate the two, use a
[`ModelDensity`](@ref) with the keyword `f_el`.

For ``b \ge -1``, the mean square ``\int S(f) df`` grows without bound with the
upper end of the frequency band. Choose that end explicitly in this case, e.g.,
for the ISS spectrum in `data/platforms`, which continues as a constant.

# Fields
- `psd`: the measured density, a [`PSDData`](@ref)
- `f_rb`, `sigma_rb`: frequency (Hz) and rms acceleration near `f_rb` (m/s²) of the
  rigid-body motion
- `S_rb`: density ``S_{\rm rb}`` of the rigid-body motion at `f_rb`
  ((m/s²)²/Hz)
- `xi`: exponent ``\xi`` of the density below the measured range
- `upper_slope`: exponent ``b`` of the power law above `psd.f_max`
"""
struct ContinuedPSD{P<:PSDData} <: SpectralDensity
    psd::P
    f_rb::Float64
    sigma_rb::Float64
    S_rb::Float64
    xi::Float64
    upper_slope::Float64
end


function ContinuedPSD(
    psd::PSDData;
    f_rb::Real,
    sigma_rb::Union{Real,Nothing} = nothing,
    σ_rb::Real = _mandatory(:sigma_rb, sigma_rb)
)
    S_rb, ξ = _low_continuation_parameters(psd.f_min, psd.S[1], f_rb, σ_rb)
    b = upper_slope(psd.f, psd.S)
    return ContinuedPSD(psd, Float64(f_rb), Float64(σ_rb), S_rb, ξ, b)
end


function (S::ContinuedPSD)(f::Real)
    psd = S.psd
    if f < psd.f_min
        x = f / S.f_rb
        ξ = S.xi
        return 2 * S.S_rb * x^2 / (1 + x^(2 + ξ))
    elseif f > psd.f_max
        return psd.S[end] * (f / psd.f_max)^S.upper_slope
    else
        return LogLogInterpolation(psd.f, psd.S)(f)
    end
end


function Base.show(io::IO, S::ContinuedPSD)
    print(io, "ContinuedPSD(", S.psd, "; f_rb=", S.f_rb, ", sigma_rb=", S.sigma_rb, ")")
end


function Base.show(io::IO, ::MIME"text/plain", S::ContinuedPSD)
    println(io, "ContinuedPSD S_PSD(f) for f > 0")
    println(io, "   measured range: ", S.psd.f_min, " – ", S.psd.f_max, " Hz")
    println(io, "   f_rb: ", S.f_rb, " Hz, sigma_rb: ", S.sigma_rb, " m/s², xi: ", S.xi)
    print(io, "   upper slope: ", S.upper_slope)
end


@doc raw"""
Share ``\alpha_{\rm el}(f)`` of the vibration amplitude that deforms the platform.

```julia
α_el = deformation_share(f, f_el)
```
returns

```math
\alpha_{\rm el}(f) = \frac{f^2}{\sqrt{f^4 + f_{\rm el}^4}}
```

for the frequency `f` (Hz) and the lowest [elastic mode](https://en.wikipedia.org/wiki/Normal_mode) ``f_{\rm el}`` = `f_el`
(Hz) of the platform, the lowest frequency at which its structure vibrates by
bending or stretching. Vibration far below ``f_{\rm el}`` moves the platform as a
rigid body (``\alpha_{\rm el} \to 0``), and vibration far above deforms it
(``\alpha_{\rm el} \to 1``). With `f_el = 0`, the function returns 1.

A sinusoid of amplitude ``A`` splits into a deformation ``\alpha_{\rm el} A`` and
a translation of the whole platform ``(1 - \alpha_{\rm el}) A`` with the same
phase. A density is proportional to the square of the amplitude, so the density
of the deformation is ``\alpha_{\rm el}^2`` times the full density, and that of
the translation ``(1 - \alpha_{\rm el})^2`` times the full density. These two do
not add up to the full density, since the amplitudes add, not their squares.
"""
function deformation_share(f::Real, f_el::Real)
    f_el == 0 && return one(float(f))
    f_sq = float(f)^2
    return f_sq / hypot(f_sq, float(f_el)^2)
end


# Translation share 1 - α_el(f) of the amplitude, without the cancellation of
# `1 - deformation_share(f, f_el)` for f ≫ f_el: with h = √(f⁴ + f_el⁴),
# 1 - f²/h = f_el⁴ / (h (h + f²)).
function _translation_share(f::Real, f_el::Real)
    f_el == 0 && return zero(float(f))
    f_sq = float(f)^2
    f_el_sq = float(f_el)^2
    h = hypot(f_sq, f_el_sq)
    return (f_el_sq / h) * (f_el_sq / (h + f_sq))
end


@doc raw"""
Input density of the noise model, ``S(f) = F(f) \alpha_{\rm el}^2(f) S_{\rm PSD}(f)``.

```julia
S = ModelDensity(S_PSD; isolator=nothing, f_el=nothing)
```
multiplies the density ``S_{\rm PSD}`` = `S_PSD` of the platform by two factors.
The platform density can be any callable that returns a PSD in (m/s²)²/Hz at the
frequency in Hz, typically a [`ContinuedPSD`](@ref), which is defined for all
``f > 0``.

The power transfer function ``F(f)`` describes the vibration isolation between
the platform and the sensor. The `isolator` is an [`Isolator`](@ref), a tuple of
`Isolator`s in series, whose factors multiply, or a function ``F(f)`` (see
[`TransferFunction`](@ref)). With `isolator=nothing`, ``F = 1``.

The deformation share

```math
\alpha_{\rm el}(f) = \frac{f^2}{\sqrt{f^4 + f_{\rm el}^4}},
```

as implemented by [`deformation_share`](@ref), is the share of the amplitude
that deforms the platform. The lowest [elastic mode](https://en.wikipedia.org/wiki/Normal_mode) ``f_{\rm el}`` = `f_el` (Hz)
is the lowest frequency at which its structure bends; slower vibration moves it
as a rigid body. With `f_el=nothing`, ``\alpha_{\rm el} = 1``, and `S` is the
density of the full motion.

The call `S(f)` returns the density of the deformation in (m/s²)²/Hz at the
frequency `f` in Hz. Three functions return a `ModelDensity` for each part of
the same motion:

* [`deformation_density`](@ref)`(S)`: ``\alpha_{\rm el}^2 F S_{\rm PSD}``, the
  deformation, as `S` itself
* [`translation_density`](@ref)`(S)`: ``(1 - \alpha_{\rm el})^2 F S_{\rm PSD}``,
  the translation of the platform as a rigid body
* [`full_density`](@ref)`(S)`: ``F S_{\rm PSD}``, the sum of both motions

For a [`ContinuedPSD`](@ref), the density of the deformation falls as ``f^6``
toward ``f = 0``, and its rms displacement is finite. The density of the
translation falls only as ``f^2``, and its rms displacement grows without bound
as the lower end of the frequency band goes to zero.

# Fields
- `S_PSD`: the platform density
- `isolators`: tuple of isolators (empty for none)
- `f_el`: frequency of the lowest elastic mode (Hz); 0 if not given
- `share`: the part of the motion, `:deformation`, `:full`, or `:translation`
"""
struct ModelDensity{D,I<:Tuple} <: SpectralDensity
    S_PSD::D
    isolators::I
    f_el::Float64
    share::Symbol
    function ModelDensity(S_PSD::D, isolators::I, f_el::Real, share::Symbol) where {D,I}
        if share ∉ (:deformation, :full, :translation)
            throw(ArgumentError("Unknown share: $share"))
        end
        f_el >= 0 || throw(ArgumentError("f_el must not be negative"))
        return new{D,I}(S_PSD, isolators, f_el, share)
    end
end


function ModelDensity(S_PSD; isolator = nothing, f_el::Union{Real,Nothing} = nothing)
    isolators = _isolator_tuple(isolator)
    return ModelDensity(S_PSD, isolators, isnothing(f_el) ? 0.0 : f_el, :deformation)
end

_isolator_tuple(::Nothing) = ()
_isolator_tuple(iso::Isolator) = (iso,)
_isolator_tuple(isolators::Tuple) = isolators
_isolator_tuple(F) = (TransferFunction(F),)


# Product of the power transfer functions of `isolators` at `f`
_power_transfer(::Tuple{}, f) = 1.0
_power_transfer(isolators::Tuple, f) =
    power_transfer(first(isolators), f) * _power_transfer(Base.tail(isolators), f)
_power_transfer(isolators::Tuple{Any}, f) = power_transfer(first(isolators), f)


function (S::ModelDensity)(f::Real)
    F = _power_transfer(S.isolators, f)
    if S.share == :deformation
        # same order of factors as `model_density` in
        # test/reference_platforms.jl
        return F * deformation_share(f, S.f_el)^2 * S.S_PSD(f)
    elseif S.share == :full
        return F * S.S_PSD(f)
    else
        return F * _translation_share(f, S.f_el)^2 * S.S_PSD(f)
    end
end


@doc raw"""
Density ``F(f) S_{\rm PSD}(f)`` of the full motion, the deformation plus the translation.

```julia
S_full = full_density(S)
```
returns the [`ModelDensity`](@ref) `S` without the square of the
[`deformation_share`](@ref) ``\alpha_{\rm el}(f)``.
"""
full_density(S::ModelDensity) = ModelDensity(S.S_PSD, S.isolators, S.f_el, :full)


@doc raw"""
Density ``(1 - \alpha_{\rm el}(f))^2 F(f) S_{\rm PSD}(f)`` of the translation of a platform.

```julia
S_tr = translation_density(S)
```
returns, for the [`ModelDensity`](@ref) `S` of the deformation, the density of
the remaining motion, in which the platform moves as a rigid body. Here,
``\alpha_{\rm el}(f) = f^2/\sqrt{f^4 + f_{\rm el}^4}`` is the
[`deformation_share`](@ref). The rms displacement of the translation grows
without bound as the lower end of the frequency band goes to zero. If `S` has no
`f_el`, the translation density is zero.
"""
translation_density(S::ModelDensity) =
    ModelDensity(S.S_PSD, S.isolators, S.f_el, :translation)


@doc raw"""
Density ``\alpha_{\rm el}^2(f) F(f) S_{\rm PSD}(f)`` of the deformation of a platform.

```julia
S_el = deformation_density(S)
```
undoes [`full_density`](@ref) and [`translation_density`](@ref). A newly
constructed [`ModelDensity`](@ref) already is the density of the deformation.
"""
deformation_density(S::ModelDensity) =
    ModelDensity(S.S_PSD, S.isolators, S.f_el, :deformation)


function Base.show(io::IO, S::ModelDensity)
    print(io, "ModelDensity(", S.S_PSD, "; isolator=")
    if isempty(S.isolators)
        print(io, "nothing")
    elseif length(S.isolators) == 1
        print(io, S.isolators[1])
    else
        print(io, S.isolators)
    end
    print(io, ", f_el=", S.f_el, ", share=:", S.share, ")")
end


"""
Frequencies at which a density has kinks or corners, for numerical integration.

```julia
f_break = NoiseTAI.breakpoints(S)
```
returns a vector of the frequencies (Hz) where the density `S` is not smooth or
changes its behavior: the sample frequencies of a [`PSDData`](@ref), in addition
the frequency `f_rb` of a [`ContinuedPSD`](@ref), and in addition the resonance
frequencies of the isolators and the frequency `f_el` of a
[`ModelDensity`](@ref). For any other callable, the vector is empty. It may be
unsorted and contain duplicates.

An adaptive quadrature such as `quadgk` from QuadGK.jl converges slowly across
a kink. To integrate ``S(f)`` times a weight of your own, sort the breakpoints
within the integration range, integrate from each to the next, and add the
results, as [`rms_acceleration`](@ref) does.
"""
breakpoints(S) = Float64[]
breakpoints(psd::PSDData) = psd.f
breakpoints(S::ContinuedPSD) = [S.f_rb; S.psd.f]
breakpoints(S::ModelDensity) = vcat(
    breakpoints(S.S_PSD),
    (breakpoints(iso) for iso in S.isolators)...,
    S.f_el > 0 ? [S.f_el] : Float64[]
)


# ∫ S(f) fᵐ df over [f_min, f_max], adaptively in log f
function _band_integral(S, f_min, f_max, m; rtol = 1e-10)
    if !(0 < f_min <= f_max < Inf)
        throw(ArgumentError("Need 0 < f_min ≤ f_max < ∞, got [$f_min, $f_max]"))
    end
    f_min == f_max && return 0.0
    points = filter(x -> f_min < x < f_max, breakpoints(S))
    u = log.(vcat(f_min, sort(unique(points)), f_max))
    integrand(v) = (f = exp(v); S(f) * f^(m + 1))
    # One quadrature per segment between breakpoints (splatting thousands of
    # breakpoints into a single `quadgk` call compiles a method per count).
    # The integrand is positive, so the relative tolerance carries over to the
    # sum.
    value = 0.0
    for i = 1:(length(u)-1)
        value += first(quadgk(integrand, u[i], u[i+1]; rtol))
    end
    return value
end


@doc raw"""
RMS acceleration of a density over a frequency band.

```julia
a_rms = rms_acceleration(S; f_min, f_max)
```
returns

```math
a_{\rm rms} = \sqrt{\int_{f_{\min}}^{f_{\max}} S(f) df}
```

in m/s², between the frequencies `f_min` and `f_max` (Hz), for a density `S` in
(m/s²)²/Hz, which can be any [`SpectralDensity`](@ref) or other callable. The
integral is evaluated numerically, in pieces between the
[`NoiseTAI.breakpoints`](@ref) of the density.

For a [`PSDData`](@ref), the band is clipped to the tabulated range, and
`f_min` and `f_max` default to that range. The integral is then exact for the
power laws between the samples. See also [`rms_displacement`](@ref).
"""
function rms_acceleration(S; f_min::Real, f_max::Real)
    return sqrt(_band_integral(S, f_min, f_max, 0))
end

function rms_acceleration(psd::PSDData; f_min::Real = 0.0, f_max::Real = Inf)
    a = max(f_min, psd.f_min)
    b = min(f_max, psd.f_max)
    b <= a && return 0.0
    return sqrt(_loglog_integral(psd.f, psd.S, a, b, 0))
end


@doc raw"""
RMS displacement of an acceleration density over a frequency band.

```julia
s_rms = rms_displacement(S; f_min, f_max)
```
returns

```math
s_{\rm rms} = \sqrt{\int_{f_{\min}}^{f_{\max}} \frac{S(f)}{(2\pi f)^4} df}
```

in m, for a density `S` of the acceleration in (m/s²)²/Hz and the frequencies
`f_min` and `f_max` in Hz. A sinusoidal acceleration with the amplitude ``A``
has the displacement amplitude ``A/(2\pi f)^2``, so low frequencies have the most
weight; check how the result depends on `f_min`. The arguments and the
integration are the same as for [`rms_acceleration`](@ref).
"""
function rms_displacement(S; f_min::Real, f_max::Real)
    return sqrt(_band_integral(S, f_min, f_max, -4) / (2π)^4)
end


function rms_displacement(psd::PSDData; f_min::Real = 0.0, f_max::Real = Inf)
    a = max(f_min, psd.f_min)
    b = min(f_max, psd.f_max)
    b <= a && return 0.0
    return sqrt(_loglog_integral(psd.f, psd.S, a, b, -4) / (2π)^4)
end
