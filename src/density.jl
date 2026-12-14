using QuadGK: quadgk


@doc raw"""
Estimated density below the measured range: the rigid-body motion of a platform.

```julia
S = low_continuation(f, f_e, S_e, f_rb, σ_rb)
```
evaluates the continuation of a measured density, with the value ``S_e`` =
`S_e` at its lower edge ``f_e`` = `f_e`, toward ``f = 0``,

```math
S(f) = \frac{2 S_{\rm rb} x^2}{1 + x^{2 + \xi}},
\qquad
x = \frac{f}{f_{\rm rb}},
\qquad
S_{\rm rb} = \frac{\sigma_{\rm rb}^2}{f_{\rm rb}}.
```

The frequency ``f_{\rm rb}`` = `f_rb` (Hz) and the rms acceleration
``\sigma_{\rm rb}`` = `σ_rb` (m/s²) of the rigid-body motion near
``f_{\rm rb}`` set the density ``S(f_{\rm rb}) = S_{\rm rb}`` there. Below
``f_{\rm rb}``, the density falls as ``f^2`` (a bounded velocity), and above it
as ``f^{-\xi}``, with the exponent ``\xi`` solved so that ``S(f_e) = S_e``.
Throws an `ArgumentError` if no such ``\xi`` exists, i.e., if
``2 S_{\rm rb} x_e^2 / S_e \le 1`` with ``x_e = f_e/f_{\rm rb}``, or if
``f_{\rm rb} \ge f_e``.

The continuation from 0 to ``2 f_{\rm rb}`` holds roughly ``\sigma_{\rm rb}^2``
(between ``0.8 \sigma_{\rm rb}^2`` and ``1.6 \sigma_{\rm rb}^2`` for
``0.6 \le \xi \le 6``). The continuation as a whole, up to ``f_e``, can hold
more when it falls slowly above ``f_{\rm rb}``: for the DC-8, with
``\sigma_{\rm rb}`` = 0.05 m/s² and ``\xi \approx 0.6`` up to ``f_e`` = 5.2 Hz,
it holds 0.17 m/s² rms.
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
                "σ_rb = $σ_rb m/s²) meets the measured density S_e = $S_e " *
                "(m/s²)²/Hz at f_e = $f_e Hz: it requires " *
                "2 S_rb x_e² / S_e > 1 with S_rb = σ_rb²/f_rb and x_e = f_e/f_rb, " *
                "but 2 S_rb x_e² / S_e = $arg. Increase σ_rb or lower f_rb."
            )
        )
    end
    ξ = log(2 * S_rb * x_e^2 / S_e - 1) / log(x_e) - 2
    return S_rb, ξ
end


@doc raw"""
Exponent of the power law fitted to the upper decade of a tabulated density.

```julia
b = upper_slope(f, S)
```
returns the least-squares slope of ``\log S`` against ``\log f`` over the
samples with ``f \ge f_{\max}/10``, where ``f_{\max}`` = `f[end]`, clamped to
``b \le 0``: a density that rises toward its upper edge is continued flat. The
result depends on the samples within the decade, e.g., on how many densities
entered a [`psd_envelope`](@ref).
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
S_PSD = ContinuedPSD(psd; f_rb, σ_rb)
```
wraps the tabulated [`PSDData`](@ref) `psd`. Within the tabulated range, from
`psd.f_min` to `psd.f_max`, `S_PSD(f)` is `psd(f)`. Below `psd.f_min`, it is the
[`low_continuation`](@ref) of the rigid-body motion with the frequency `f_rb`
(Hz) and the rms acceleration `σ_rb` (m/s²) near `f_rb`, which meets the first
sample. Above `psd.f_max`, it is the power law

```math
S(f) = S_{\max} \left(\frac{f}{f_{\max}}\right)^b
```

through the last sample ``(f_{\max}, S_{\max})``, with the slope ``b`` =
[`upper_slope`](@ref)`(psd.f, psd.S)` from a least-squares fit to the samples in
the upper decade (``b = 0``, flat, where the fitted slope is positive).

For ``b \ge -1`` (in particular ``b = 0``, the flat continuation of a density
that rises toward its upper edge, as for the ISS), the mean square
``\int S(f) df`` grows without bound with the upper end of the band, which must
then be chosen explicitly.

# Fields
- `psd`: the measured density
- `f_rb`, `σ_rb`: frequency (Hz) and rms acceleration near `f_rb` (m/s²) of the
  rigid-body motion
- `S_rb`: density ``S_{\rm rb} = \sigma_{\rm rb}^2/f_{\rm rb}`` of the
  rigid-body motion at `f_rb` ((m/s²)²/Hz)
- `ξ`: exponent ``\xi`` of the low continuation above `f_rb`
- `upper_slope`: exponent ``b`` of the continuation above `psd.f_max`
"""
struct ContinuedPSD{P<:PSDData} <: SpectralDensity
    psd::P
    f_rb::Float64
    σ_rb::Float64
    S_rb::Float64
    ξ::Float64
    upper_slope::Float64
end


function ContinuedPSD(psd::PSDData; f_rb::Real, σ_rb::Real)
    S_rb, ξ = _low_continuation_parameters(psd.f_min, psd.S[1], f_rb, σ_rb)
    b = upper_slope(psd.f, psd.S)
    return ContinuedPSD(psd, Float64(f_rb), Float64(σ_rb), S_rb, ξ, b)
end


function (S::ContinuedPSD)(f::Real)
    psd = S.psd
    if f < psd.f_min
        x = f / S.f_rb
        return 2 * S.S_rb * x^2 / (1 + x^(2 + S.ξ))
    elseif f > psd.f_max
        return psd.S[end] * (f / psd.f_max)^S.upper_slope
    else
        return LogLogInterpolation(psd.f, psd.S)(f)
    end
end


function Base.show(io::IO, S::ContinuedPSD)
    print(io, "ContinuedPSD(", S.psd, "; f_rb=", S.f_rb, ", σ_rb=", S.σ_rb, ")")
end


function Base.show(io::IO, ::MIME"text/plain", S::ContinuedPSD)
    println(io, "ContinuedPSD S_PSD(f) for f > 0")
    println(io, "   measured range: ", S.psd.f_min, " – ", S.psd.f_max, " Hz")
    println(io, "   f_rb: ", S.f_rb, " Hz, σ_rb: ", S.σ_rb, " m/s², ξ: ", S.ξ)
    print(io, "   upper slope: ", S.upper_slope)
end


@doc raw"""
Deformation share ``\alpha_{\rm el}(f)`` of the amplitude.

```julia
α_el = deformation_share(f, f_el)
```
returns the share

```math
\alpha_{\rm el}(f) = \frac{f^2}{\sqrt{f^4 + f_{\rm el}^4}}
```

of the amplitude of a sinusoid at the frequency `f` that deforms the platform,
for the lowest elastic mode ``f_{\rm el}`` = `f_el` (Hz). A sinusoid of
amplitude ``A`` splits into a deformation ``\alpha_{\rm el} A`` and a
translation ``(1 - \alpha_{\rm el}) A`` with the same phase. The deformation
density is ``\alpha_{\rm el}^2`` times the full density, a second-order
high-pass without a resonance, and the translation density is
``(1 - \alpha_{\rm el})^2`` times the full density. The two densities do not add
to the full one: ``\alpha_{\rm el}^2 + (1 - \alpha_{\rm el})^2 < 1`` between the
limits, the difference being the correlation of the two parts. With
`f_el = 0`, returns 1.
"""
function deformation_share(f::Real, f_el::Real)
    f_el == 0 && return one(float(f))
    f_sq = float(f)^2
    return f_sq / hypot(f_sq, float(f_el)^2)
end


@doc raw"""
Input density of the noise model, ``S(f) = F(f) \alpha_{\rm el}^2(f) S_{\rm PSD}(f)``.

```julia
S = ModelDensity(S_PSD; isolator=nothing, f_el=nothing)
```
composes the platform density ``S_{\rm PSD}`` = `S_PSD` (any density defined
for ``f > 0``, typically a [`ContinuedPSD`](@ref)) with the power transfer
function ``F(f)`` of an [`Isolator`](@ref) (or a tuple of isolators in series,
whose transfer functions multiply) and the square of the
[`deformation_share`](@ref) ``\alpha_{\rm el}(f)`` for the lowest elastic mode
``f_{\rm el}`` = `f_el` (Hz). With `isolator=nothing`, ``F = 1``; with
`f_el=nothing`, ``\alpha_{\rm el} = 1``.

The object keeps its parts accessible:

* `S(f)`: the deformation density ``F \alpha_{\rm el}^2 S_{\rm PSD}``, the input
  of the model
* [`full_density`](@ref)`(S)`: the full density ``F S_{\rm PSD}`` that the
  sensor feels
* [`translation_density`](@ref)`(S)`: ``(1 - \alpha_{\rm el})^2 F S_{\rm PSD}``,
  the translation of the platform
* [`deformation_density`](@ref)`(S)`: ``F \alpha_{\rm el}^2 S_{\rm PSD}``, as
  `S` itself

Realizations of the three densities from one [`SinusoidDraw`](@ref) have
amplitudes that add, deformation plus translation equals full, to rounding.

Toward ``f = 0``, the deformation density of a [`ContinuedPSD`](@ref) falls as
``f^6``, so its displacement density rises as ``f^2`` and the mean-square
displacement converges. The translation density falls only as ``f^2``, so its
displacement diverges as the lower end of the band goes to zero.

# Fields
- `S_PSD`: the platform density
- `isolators`: tuple of isolators (empty for none)
- `f_el`: frequency of the lowest elastic mode (Hz); 0 for no split
- `share`: `:deformation`, `:full`, or `:translation`, the density that the
  object evaluates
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
        return F * (1 - deformation_share(f, S.f_el))^2 * S.S_PSD(f)
    end
end


@doc raw"""
Full density ``F(f) S_{\rm PSD}(f)`` of a `ModelDensity`, without the deformation share.

```julia
S_full = full_density(S)
```
"""
full_density(S::ModelDensity) = ModelDensity(S.S_PSD, S.isolators, S.f_el, :full)


@doc raw"""
Translation density ``(1 - \alpha_{\rm el}(f))^2 F(f) S_{\rm PSD}(f)`` of a `ModelDensity`.

```julia
S_tr = translation_density(S)
```
returns the density of the rigid-body translation of the platform that
complements the deformation density `S` (see [`deformation_share`](@ref)).
Its displacement diverges as the lower end of the band goes to zero.
"""
translation_density(S::ModelDensity) =
    ModelDensity(S.S_PSD, S.isolators, S.f_el, :translation)


@doc raw"""
Deformation density ``F(f) \alpha_{\rm el}^2(f) S_{\rm PSD}(f)`` of a `ModelDensity`.

```julia
S_el = deformation_density(S)
```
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
Frequencies at which a density has kinks or corners.

```julia
f_break = NoiseTAI.breakpoints(S)
```
returns the frequencies (Hz) where the density `S` is not smooth or changes
its behavior: the sample frequencies of a [`PSDData`](@ref), the rigid-body
frequency `f_rb` of a [`ContinuedPSD`](@ref), and the resonance frequencies of
the isolators and the elastic-mode frequency `f_el` of a
[`ModelDensity`](@ref); an empty vector for other callables. To integrate ``S(f)``
times a weight of your own, split the quadrature at these frequencies, as
[`rms_acceleration`](@ref) does. The result may be unsorted and contain
duplicates.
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
RMS acceleration of a density over a band.

```julia
a_rms = rms_acceleration(S; f_min, f_max)
```
returns

```math
a_{\rm rms} = \sqrt{\int_{f_{\min}}^{f_{\max}} S(f) df}
```

in m/s² for a density `S` in (m/s²)²/Hz (any [`SpectralDensity`](@ref) or
callable). The integral is evaluated adaptively in ``\log f``, with the sample
frequencies of an underlying [`PSDData`](@ref) and the corner frequencies of
isolators and of the deformation share as breakpoints. For a `PSDData` itself,
the band is clipped to the tabulated range and the integral is exact for the
interpolant, and `f_min`, `f_max` default to the full range. See also
[`rms_displacement`](@ref).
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
RMS displacement of an acceleration density over a band.

```julia
s_rms = rms_displacement(S; f_min, f_max)
```
returns

```math
s_{\rm rms} = \sqrt{\int_{f_{\min}}^{f_{\max}} \frac{S(f)}{(2\pi f)^4} df}
```

in m, for a density `S` in (m/s²)²/Hz, the rms of the stationary displacement
trace. For a
[`PSDData`](@ref), the band is clipped to the tabulated range and the integral
is exact for the interpolant; otherwise it is evaluated numerically as in
[`rms_acceleration`](@ref).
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
