using Random: Random, AbstractRNG
using StableRNGs: StableRNG


@doc raw"""
Abstract supertype of the sampling densities ``p(f)`` of the sinusoid frequencies.

A sampling density is normalized on the band ``[f_{\rm lo}, f_{\rm hi})`` of a
[`Band`](@ref).
It drops out of the expected spectral densities of the noise, and so is free
to set how the sinusoids are spread within a single realization. See
[`UniformSampling`](@ref) and [`LogUniformSampling`](@ref).

A concrete subtype `P` implements `NoiseTAI.sample_frequency(p::P, f_lo, f_hi, u)`,
the frequency for a uniform variate ``u \in [0, 1)`` by inversion of the
cumulative distribution, and `NoiseTAI.sampling_pdf(p::P, f_lo, f_hi, f)`, the
normalized density ``p(f)`` in 1/Hz.
"""
abstract type SamplingDensity end


@doc raw"""
Uniform sampling density ``p(f) = 1/(f_{\rm hi} - f_{\rm lo})`` on a band.

```julia
sampling = UniformSampling()
```
"""
struct UniformSampling <: SamplingDensity end


@doc raw"""
Log-uniform sampling density ``p(f) = 1/(f \ln(f_{\rm hi}/f_{\rm lo}))`` on a band.

```julia
sampling = LogUniformSampling()
```
allots the same number of sinusoids to each decade.
"""
struct LogUniformSampling <: SamplingDensity end


@doc raw"""
Frequency for a uniform variate by inversion of a sampling density.

```julia
f = NoiseTAI.sample_frequency(sampling, f_lo, f_hi, u)
```
returns the frequency ``f \in [f_{\rm lo}, f_{\rm hi})`` with
``P(f' < f) = u`` under the [`SamplingDensity`](@ref) `sampling` on the band
from `f_lo` to `f_hi`.
"""
sample_frequency(::UniformSampling, f_lo, f_hi, u) = f_lo + u * (f_hi - f_lo)
sample_frequency(::LogUniformSampling, f_lo, f_hi, u) = f_lo * (f_hi / f_lo)^u


"""
Normalized sampling density ``p(f)`` in 1/Hz on a band.

```julia
p = NoiseTAI.sampling_pdf(sampling, f_lo, f_hi, f)
```
"""
sampling_pdf(::UniformSampling, f_lo, f_hi, f) = 1 / (f_hi - f_lo)
sampling_pdf(::LogUniformSampling, f_lo, f_hi, f) = 1 / (f * log(f_hi / f_lo))


# 1/p(f), computed directly for the uniform and log-uniform densities, so that
# a uniform band has the weight 2dΔf/M without rounding in 1/(1/Δf)
_inverse_pdf(::UniformSampling, f_lo, f_hi, f) = f_hi - f_lo
_inverse_pdf(::LogUniformSampling, f_lo, f_hi, f) = f * log(f_hi / f_lo)
_inverse_pdf(p::SamplingDensity, f_lo, f_hi, f) = 1 / sampling_pdf(p, f_lo, f_hi, f)


@doc raw"""
Abstract supertype of the rules for the directions ``\vec{n}_k`` of the sinusoids.

The noise is planar: each sinusoid ``k`` has a unit vector
``\vec{n}_k = (n_x, n_y)`` in the plane. See [`IndependentDirections`](@ref),
[`RandomCommonDirection`](@ref), and [`FixedDirection`](@ref). The rule fixes
the dimension ``d`` in the amplitudes

```math
A_k = \sqrt{\frac{2 d S(f_k)}{M p(f_k)}},
```

see [`amplitude_dimension`](@ref).
"""
abstract type DirectionRule end


@doc raw"""
Directions drawn independently and uniformly on the circle for each sinusoid.

```julia
directions = IndependentDirections()
```
gives isotropic planar noise, with the cross-spectral densities
``S_{ij}(f) = \delta_{ij} S(f)`` in the ensemble: each of the two axes carries
the full density ``S`` (``d = 2``). The noise is isotropic also within each
realization, up to an anisotropy of ``O(1/\sqrt{M})``. Compare
[`FixedDirection`](@ref) (one axis for all realizations) and
[`RandomCommonDirection`](@ref) (one axis per realization). A band with a single
sinusoid (a line) puts the mean square ``2 \int S(f) df`` of the band on one
random axis per realization.
"""
struct IndependentDirections <: DirectionRule end


@doc raw"""
One direction for all sinusoids of a band, drawn uniformly on the circle.

```julia
directions = RandomCommonDirection(; shared=true)
```
puts the noise of the band along a single axis ``\vec{n}``, fixed within a
realization but drawn anew for each, with the full density ``S`` along that
axis (``d = 1``). The ensemble has the cross-spectral densities
``S_{ij}(f) = \langle n_i n_j \rangle S(f) = \delta_{ij} S(f)/2``: isotropic
over the realizations, but along one axis within each.
This differs from [`FixedDirection`](@ref), whose axis is the same in all
realizations, and from [`IndependentDirections`](@ref), which is isotropic
also within each realization.

To reproduce a spectrum ``S(f)`` measured along a single fixed axis, the
redrawn axis must carry ``2 S(f)``, so that each axis holds ``S(f)`` over the
ensemble. A
quantity linear in the trace then has the same variance over the realizations
as for independent directions with ``S``, but its distribution has heavier tails.
Since a realization accepts any callable density, this is

```julia
band = Band(0.01, 1e4, 20_000; directions = RandomCommonDirection())
r = NoiseRealization(draw_sinusoids(seed, band), f -> 2 * S(f))
```
for a [`ModelDensity`](@ref) `S`. The closure has no
[`NoiseTAI.breakpoints`](@ref), so band diagnostics are best taken of `S`
itself, e.g., ``\sqrt{2}`` times [`rms_acceleration`](@ref)`(S; f_min, f_max)`.

With `shared=true` (the default), all bands of a draw that use a shared
`RandomCommonDirection` have the same axis, drawn once per realization; this
models noise along an axis that is drawn anew for each measurement cycle. With
`shared=false`, each band draws its own axis, so that the bands stay
independent realizations. For a plan with a single band, both give the same
realization from the same seed.
"""
struct RandomCommonDirection <: DirectionRule
    shared::Bool
end

RandomCommonDirection(; shared::Bool = true) = RandomCommonDirection(shared)


@doc raw"""
One given direction for all sinusoids of a band, the same in every realization.

```julia
directions = FixedDirection(n_x, n_y)
```
puts the noise of the band along the axis ``\vec{n} = (n_x, n_y)``, normalized
on construction and the same in every realization, with the full density ``S``
along it (``d = 1``), so that ``S_{ij}(f) = n_i n_j S(f)``: the full density
along ``\vec{n}`` and none across it, an anisotropic ensemble.
`FixedDirection(1, 0)` gives scalar noise along x. For an axis drawn anew for
each realization, see [`RandomCommonDirection`](@ref).
"""
struct FixedDirection <: DirectionRule
    n_x::Float64
    n_y::Float64
    function FixedDirection(n_x::Real, n_y::Real)
        norm = hypot(n_x, n_y)
        norm > 0 || throw(ArgumentError("FixedDirection needs a nonzero vector"))
        return new(n_x / norm, n_y / norm)
    end
end


@doc raw"""
Dimension ``d`` of a direction rule in the amplitudes of the sinusoids.

```julia
d = amplitude_dimension(rule)
```
returns the factor ``d`` in the amplitudes

```math
A_k = \sqrt{\frac{2 d S(f_k)}{M p(f_k)}},
```

2 for [`IndependentDirections`](@ref) and 1 for
[`RandomCommonDirection`](@ref) and [`FixedDirection`](@ref). This is the only
place the factor is defined. Its meaning: the density along each axis that the
noise fills is ``S(f)``. With independent directions, the noise fills both axes
of the plane, each with the density ``S``; with a common direction, it fills
one axis, along which it has the density ``S``, so that a direction drawn for
each realization gives the ensemble density ``S/2`` per axis.
"""
amplitude_dimension(::IndependentDirections) = 2
amplitude_dimension(::RandomCommonDirection) = 1
amplitude_dimension(::FixedDirection) = 1


@doc raw"""
A frequency band of a sampling plan: edges, sinusoids, and their distribution.

```julia
band = Band(f_lo, f_hi, M; sampling=LogUniformSampling(), directions=IndependentDirections())
```
describes `M` sinusoids with frequencies drawn from the
[`SamplingDensity`](@ref) `sampling` on the half-open interval
``[f_{\rm lo}, f_{\rm hi})`` (Hz, ``0 < f_{\rm lo} < f_{\rm hi}``), so that
[`restrict`](@ref) to the edges of a band keeps all of its sinusoids, and
directions following the [`DirectionRule`](@ref) `directions`. Several disjoint
bands (stratified sampling) are independent realizations of the noise on their
bands, which add, except that bands with a shared
[`RandomCommonDirection`](@ref) have the same axis. A band narrower than ``1/T``
with `M = 1` is a line of the record of duration ``T``.
"""
struct Band{P<:SamplingDensity,D<:DirectionRule}
    f_lo::Float64
    f_hi::Float64
    n_sinusoids::Int
    sampling::P
    directions::D
    function Band(
        f_lo::Real,
        f_hi::Real,
        M::Integer,
        sampling::P,
        directions::D
    ) where {P<:SamplingDensity,D<:DirectionRule}
        if !(0 < f_lo < f_hi < Inf)
            throw(ArgumentError("A band needs 0 < f_lo < f_hi < ∞, got [$f_lo, $f_hi]"))
        end
        M ≥ 1 || throw(ArgumentError("A band needs at least one sinusoid, got M = $M"))
        return new{P,D}(f_lo, f_hi, M, sampling, directions)
    end
end

Band(
    f_lo::Real,
    f_hi::Real,
    M::Integer;
    sampling::SamplingDensity = LogUniformSampling(),
    directions::DirectionRule = IndependentDirections()
) = Band(f_lo, f_hi, M, sampling, directions)


function Base.show(io::IO, band::Band)
    print(
        io,
        "Band(",
        band.f_lo,
        ", ",
        band.f_hi,
        ", ",
        band.n_sinusoids,
        "; sampling=",
        band.sampling,
        ", directions=",
        band.directions,
        ")"
    )
end


@doc raw"""
The random draws of one realization, independent of any density.

```julia
draw = draw_sinusoids(seed, bands...)
draw = draw_sinusoids(rng, bands...)
```
draws the frequencies ``f_k``, phases ``\varphi_k``, and directions
``\vec{n}_k`` of the sinusoids of all [`Band`](@ref)s, and computes the weights

```math
w_k = \frac{2 d}{M_b p_b(f_k)}
```

of the band ``b`` of sinusoid ``k``, so that the amplitudes for a density ``S``
are ``A_k = \sqrt{w_k S(f_k)}``, see [`NoiseRealization`](@ref). The same draw
with another density (another platform, isolator, or `f_el`, or a translation
density) gives a realization with the same frequencies, phases, and directions.

With an integer `seed`, the random numbers come from `StableRNG(seed)`
(StableRNGs.jl), whose stream does not change between Julia versions, so the
ensemble member `seed` is reproducible; any `AbstractRNG` is also accepted. The
draws consume uniform variates `rand(rng, Float64)` in this order:

1. for each band in order, for each of its sinusoids: ``u_f``, then
   ``u_\varphi``, with ``f_k`` from ``u_f`` by inversion of the sampling
   density and ``\varphi_k = 2\pi u_\varphi``;
2. for each band in order: for [`IndependentDirections`](@ref), one
   ``u_\vartheta`` per sinusoid; for `RandomCommonDirection(; shared=false)`,
   one ``u_\vartheta`` for the band; for `RandomCommonDirection(; shared=true)`
   and [`FixedDirection`](@ref), none;
3. one ``u_\vartheta`` for the axis shared by all bands with
   `RandomCommonDirection(; shared=true)`, if there are any;

with ``\vec{n}_k = (\cos 2\pi u_\vartheta, \sin 2\pi u_\vartheta)``.

Frequencies and phases thus depend only on the seed and on the edges, numbers
of sinusoids, and sampling densities of the bands, not on the direction rules.
The bands must be disjoint (shared edges are allowed).

The fields `f`, `φ`, `n_x`, `n_y`, `weight`, and `band` (the index of the band
of each sinusoid) are plain vectors; `bands` holds the bands.
"""
struct SinusoidDraw
    f::Vector{Float64}
    φ::Vector{Float64}
    n_x::Vector{Float64}
    n_y::Vector{Float64}
    weight::Vector{Float64}
    band::Vector{Int}
    bands::Vector{Band}
end


"""
Draw the sinusoids of one realization for a list of bands.

```julia
draw = draw_sinusoids(seed, bands...)
```
returns the [`SinusoidDraw`](@ref) of the [`Band`](@ref)s `bands`, from the
stream of `StableRNG(seed)` for an integer `seed`, or from any `AbstractRNG`
in place of `seed`. Members of an ensemble are identified by their integer
seed: member j is `draw_sinusoids(j, bands...)`, reproducible across Julia
versions. See [`SinusoidDraw`](@ref) for the order in which the random numbers
are consumed.
"""
draw_sinusoids(seed::Integer, bands::Band...) = draw_sinusoids(StableRNG(seed), bands...)


function draw_sinusoids(rng::AbstractRNG, bands::Band...)
    isempty(bands) && throw(ArgumentError("draw_sinusoids needs at least one band"))
    _check_disjoint(bands)
    M = sum(band.n_sinusoids for band in bands)
    f = Vector{Float64}(undef, M)
    φ = Vector{Float64}(undef, M)
    n_x = Vector{Float64}(undef, M)
    n_y = Vector{Float64}(undef, M)
    weight = Vector{Float64}(undef, M)
    band_index = Vector{Int}(undef, M)
    k = 0
    for (b, band) in enumerate(bands)
        d = amplitude_dimension(band.directions)
        M_b = band.n_sinusoids
        for _ = 1:M_b
            k += 1
            u_f = rand(rng, Float64)
            u_φ = rand(rng, Float64)
            # u_f < 1, but rounding could still land on f_hi
            f[k] = min(
                sample_frequency(band.sampling, band.f_lo, band.f_hi, u_f),
                prevfloat(band.f_hi)
            )
            φ[k] = 2π * u_φ
            weight[k] =
                2 * d * _inverse_pdf(band.sampling, band.f_lo, band.f_hi, f[k]) / M_b
            band_index[k] = b
        end
    end
    k = 0
    shared_ranges = UnitRange{Int}[]
    for band in bands
        M_b = band.n_sinusoids
        if band.directions isa RandomCommonDirection && band.directions.shared
            push!(shared_ranges, (k+1):(k+M_b))
            k += M_b
        else
            k = _draw_directions!(n_x, n_y, k, M_b, band.directions, rng)
        end
    end
    if !isempty(shared_ranges)
        s, c = sincos(2π * rand(rng, Float64))
        for range in shared_ranges
            n_x[range] .= c
            n_y[range] .= s
        end
    end
    return SinusoidDraw(f, φ, n_x, n_y, weight, band_index, collect(Band, bands))
end


function _draw_directions!(n_x, n_y, k, M_b, ::IndependentDirections, rng)
    for i = (k+1):(k+M_b)
        n_y[i], n_x[i] = sincos(2π * rand(rng, Float64))
    end
    return k + M_b
end


function _draw_directions!(n_x, n_y, k, M_b, ::RandomCommonDirection, rng)
    s, c = sincos(2π * rand(rng, Float64))
    n_x[(k+1):(k+M_b)] .= c
    n_y[(k+1):(k+M_b)] .= s
    return k + M_b
end


function _draw_directions!(n_x, n_y, k, M_b, rule::FixedDirection, rng)
    n_x[(k+1):(k+M_b)] .= rule.n_x
    n_y[(k+1):(k+M_b)] .= rule.n_y
    return k + M_b
end


function _check_disjoint(bands)
    sorted = sort(collect(bands); by = band -> band.f_lo)
    for i = 1:(length(sorted)-1)
        if sorted[i].f_hi > sorted[i+1].f_lo
            throw(ArgumentError("Bands overlap: $(sorted[i]) and $(sorted[i+1])"))
        end
    end
end


function Base.show(io::IO, draw::SinusoidDraw)
    print(
        io,
        "SinusoidDraw(",
        length(draw.f),
        " sinusoids in ",
        length(draw.bands),
        " bands)"
    )
end


@doc raw"""
Keep the sinusoids of a draw or realization within a frequency interval.

```julia
draw_band = restrict(draw, f_lo, f_hi)
r_band = restrict(r, f_lo, f_hi)
```
keeps the sinusoids with ``f_{\rm lo} \le f_k < f_{\rm hi}``, with their draws
(and amplitudes) unchanged. Restrictions to the intervals of a partition sum to
the full realization, each sinusoid counted once. Since the frequencies of a
[`Band`](@ref) are drawn in the same half-open interval
``[f_{\rm lo}, f_{\rm hi})``, the restriction to the edges of a band keeps all
of its sinusoids; see also [`select_bands`](@ref).
"""
function restrict(draw::SinusoidDraw, f_lo::Real, f_hi::Real)
    return _select(draw, findall(f -> f_lo <= f < f_hi, draw.f))
end


"""
Keep the sinusoids of a draw or realization that belong to the given bands.

```julia
draw_sel = select_bands(draw, b...)
r_sel = select_bands(r, b...)
```
keeps the sinusoids drawn in the bands with the indices `b` (positions in the
list of bands given to [`draw_sinusoids`](@ref)). The list of bands is kept,
so that band indices are unchanged.
"""
function select_bands(draw::SinusoidDraw, b::Integer...)
    return _select(draw, findall(in(b), draw.band))
end


function _select(draw::SinusoidDraw, idx)
    return SinusoidDraw(
        draw.f[idx],
        draw.φ[idx],
        draw.n_x[idx],
        draw.n_y[idx],
        draw.weight[idx],
        draw.band[idx],
        draw.bands
    )
end


"""
Frequencies ``f_k`` (Hz) of the sinusoids of a draw or realization.

```julia
f = frequencies(r)
```
returns the stored vector (do not mutate).
"""
frequencies(draw::SinusoidDraw) = draw.f


@doc raw"""
Phases ``\varphi_k`` (rad) of the sinusoids of a draw or realization.

```julia
φ = phases(r)
```
returns the stored vector (do not mutate).
"""
phases(draw::SinusoidDraw) = draw.φ


@doc raw"""
Direction components of the sinusoids of a draw or realization.

```julia
(n_x, n_y) = directions(r)
```
returns the stored vectors of the components of the unit vectors ``\vec{n}_k``
(do not mutate).
"""
directions(draw::SinusoidDraw) = (draw.n_x, draw.n_y)


"""
Band index of each sinusoid of a draw or realization.

```julia
b = band_indices(r)
```
returns the stored vector (do not mutate); `b[k]` is the position of the band
of sinusoid ``k`` in the list of bands given to [`draw_sinusoids`](@ref).
"""
band_indices(draw::SinusoidDraw) = draw.band


@doc raw"""
Weights ``w_k = 2 d/(M_b p_b(f_k))`` of the sinusoids of a draw, in Hz.

```julia
w = amplitude_weights(draw)
```
The amplitude of sinusoid ``k`` for a density ``S`` is
``A_k = \sqrt{w_k S(f_k)}``.
"""
amplitude_weights(draw::SinusoidDraw) = draw.weight
