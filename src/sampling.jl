# SPDX-FileCopyrightText: © 2026 Michael Goerz <mail@michaelgoerz.net>
#
# SPDX-License-Identifier: MIT

using Random: Random, AbstractRNG
using StableRNGs: StableRNG


@doc raw"""
Abstract supertype of the probability densities ``p(f)`` of the sinusoid frequencies.

The frequencies of the sinusoids in a [`Band`](@ref) are random numbers between
its edges, and the sampling density ``p(f)``, in 1/Hz and with the integral 1
over the band, is their probability density: [`UniformSampling`](@ref) or
[`LogUniformSampling`](@ref). The choice does not change the PSD of the noise,
since the amplitudes compensate for it. It sets where in the band a realization
has many weak sinusoids and where it has few strong ones.

For a sampling density of your own, define a subtype `P` and two methods:
`NoiseTAI.sampling_pdf(p::P, f_lo, f_hi, f)`, which returns ``p(f)``, and
`NoiseTAI.sample_frequency(p::P, f_lo, f_hi, u)`, which turns a uniform random
number ``u \in [0, 1)`` into a frequency with that probability density.
"""
abstract type SamplingDensity end


@doc raw"""
Uniform sampling density ``p(f) = 1/(f_{\rm hi} - f_{\rm lo})`` on a band.

```julia
sampling = UniformSampling()
```
puts, on average, the same number of sinusoids into each interval of 1 Hz. Use
it for a narrow [`Band`](@ref): over several orders of magnitude in frequency,
about 90% of the sinusoids would lie in the highest one.
"""
struct UniformSampling <: SamplingDensity end


@doc raw"""
Log-uniform sampling density ``p(f) = 1/(f \ln(f_{\rm hi}/f_{\rm lo}))`` on a band.

```julia
sampling = LogUniformSampling()
```
puts, on average, the same number of sinusoids into each order of magnitude of
frequency. This is the default for a [`Band`](@ref).
"""
struct LogUniformSampling <: SamplingDensity end


@doc raw"""
Turn a uniform random number into a frequency with a given sampling density.

```julia
f = NoiseTAI.sample_frequency(sampling, f_lo, f_hi, u)
```
returns, for a number ``u \in [0, 1)``, the frequency ``f`` in Hz below which the
[`SamplingDensity`](@ref) `sampling` puts the share ``u`` of the sinusoids on the
band from `f_lo` to `f_hi` (Hz), that is,
``\int_{f_{\rm lo}}^{f} p(f') df' = u``. If ``u`` is uniformly distributed, ``f``
has the probability density ``p(f)``.
"""
sample_frequency(::UniformSampling, f_lo, f_hi, u) = f_lo + u * (f_hi - f_lo)
sample_frequency(::LogUniformSampling, f_lo, f_hi, u) = f_lo * (f_hi / f_lo)^u


"""
Probability density ``p(f)`` of the sinusoid frequencies on a band, in 1/Hz.

```julia
p = NoiseTAI.sampling_pdf(sampling, f_lo, f_hi, f)
```
evaluates the [`SamplingDensity`](@ref) `sampling`, normalized on the band from
`f_lo` to `f_hi` (Hz), at the frequency `f` (Hz) within that band.
"""
sampling_pdf(::UniformSampling, f_lo, f_hi, f) = 1 / (f_hi - f_lo)
sampling_pdf(::LogUniformSampling, f_lo, f_hi, f) = 1 / (f * log(f_hi / f_lo))


# 1/p(f), computed directly for the uniform and log-uniform densities, so that
# a uniform band has the weight 2dΔf/M without rounding in 1/(1/Δf)
_inverse_pdf(::UniformSampling, f_lo, f_hi, f) = f_hi - f_lo
_inverse_pdf(::LogUniformSampling, f_lo, f_hi, f) = f * log(f_hi / f_lo)
_inverse_pdf(p::SamplingDensity, f_lo, f_hi, f) = 1 / sampling_pdf(p, f_lo, f_hi, f)


@doc raw"""
Abstract supertype of the rules that set the directions of the sinusoids.

The acceleration of each sinusoid ``k`` oscillates along a unit vector
``\vec{n}_k`` in the plane. Choose the rule for a [`Band`](@ref) by what is known
about the direction of the vibration:

* [`IndependentDirections`](@ref): a random direction for each sinusoid, for
  vibration that is equally strong in all directions
* [`FixedDirection`](@ref): one given direction, the same in every realization
* [`RandomCommonDirection`](@ref): one direction for all sinusoids, drawn anew
  for each realization
"""
abstract type DirectionRule end


@doc raw"""
Directions drawn independently and uniformly on the circle for each sinusoid.

```julia
directions = IndependentDirections()
```
gives noise that is equally strong in all directions of the plane, the default
for a [`Band`](@ref). Averaged over the ensemble, the x and y components of the
acceleration each have the full PSD ``S(f)`` and are uncorrelated, so that the
[cross-spectral densities](https://en.wikipedia.org/wiki/Spectral_density#Cross-spectral_density) are ``S_{ij}(f) = \delta_{ij} S(f)``. A single
realization of ``M`` sinusoids is isotropic up to random deviations of the order
of ``1/\sqrt{M}``. With ``M = 1``, it oscillates along one random axis, with the
mean square ``2 \int S(f) df`` on average.
"""
struct IndependentDirections <: DirectionRule end


@doc raw"""
One random direction for all sinusoids, drawn anew for each realization.

```julia
directions = RandomCommonDirection(; shared=true)
```
puts the noise of each realization along a single axis ``\vec{n}``, which is
drawn uniformly on the circle, for example for vibration whose direction changes
from one run of an experiment to the next. Along its axis, the noise has the
full PSD ``S(f)``. Averaged over the ensemble, the x and y components each have
the PSD ``S(f)/2`` and are uncorrelated, since ``n_x^2`` and ``n_y^2`` average to
1/2 and ``n_x n_y`` to 0. The cross-spectral densities are thus
``S_{ij}(f) = \delta_{ij} S(f)/2``.

To reproduce a spectrum ``S(f)`` measured along one axis of the laboratory, the
noise must therefore have the PSD ``2 S(f)`` along its random axis. Any callable
can be the density of a realization:

```julia
band = Band(; f_lo=0.01, f_hi=1e4, M=20_000, directions=RandomCommonDirection())
r = NoiseRealization(seed, f -> 2 * S(f), band)
```

The x and y components then have the same PSD as with
[`IndependentDirections`](@ref) and the density `S`, but large values are more
frequent, from the realizations whose axis lies close to x or y.

The rms acceleration along the random axis is ``\sqrt{2}`` times
[`rms_acceleration`](@ref)`(S; f_min, f_max)`, which is faster to evaluate than
the integral of `f -> 2 * S(f)`.

The keyword `shared` matters only if several bands use this rule. With
`shared=true` (the default), all bands with a shared `RandomCommonDirection` in
one realization have the same axis. With `shared=false`, each band draws its
own.
"""
struct RandomCommonDirection <: DirectionRule
    shared::Bool
end

RandomCommonDirection(; shared::Bool = true) = RandomCommonDirection(shared)


@doc raw"""
One given direction for all sinusoids, the same in every realization.

```julia
directions = FixedDirection(n_x, n_y)
```
puts the noise along the axis ``\vec{n} = (n_x, n_y)``, given by two real numbers
that the constructor normalizes to a unit vector. The noise has the full PSD
``S(f)`` along ``\vec{n}`` and vanishes perpendicular to it. `FixedDirection(1, 0)`
gives noise along x only. The cross-spectral densities are
``S_{ij}(f) = n_i n_j S(f)``, so that the x component, for example, has the PSD
``n_x^2 S(f)``.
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
Number ``d`` of axes over which a direction rule distributes the noise.

```julia
d = amplitude_dimension(rule)
```
returns 2 if the [`DirectionRule`](@ref) `rule` is
[`IndependentDirections`](@ref), and 1 for [`RandomCommonDirection`](@ref) and
[`FixedDirection`](@ref). This number enters the amplitude of the sinusoid ``k``,

```math
A_k = \sqrt{\frac{2 d S(f_k)}{M p(f_k)}},
```

for ``M`` sinusoids with the sampling density ``p(f)``, so that the noise has the
density ``S(f)`` along both x and y for independent directions, and along the
common axis for the other two rules.
"""
amplitude_dimension(::IndependentDirections) = 2
amplitude_dimension(::RandomCommonDirection) = 1
amplitude_dimension(::FixedDirection) = 1


@doc raw"""
Frequency band of the noise, with the number and distribution of its sinusoids.

```julia
band = Band(;
    f_lo, f_hi, M, sampling=LogUniformSampling(), directions=IndependentDirections()
)
band = Band(f_lo, f_hi, M; sampling=LogUniformSampling(), directions=IndependentDirections())
```
describes `M` sinusoids (an integer) with random frequencies between `f_lo` and
`f_hi` (Hz, ``0 < f_{\rm lo} < f_{\rm hi}``). The [`SamplingDensity`](@ref)
`sampling` sets how the frequencies are distributed over the band, and the
[`DirectionRule`](@ref) `directions` sets the directions in the plane.

A [`NoiseRealization`](@ref) can combine several bands that do not overlap, for
example to put more sinusoids into the range of frequencies to which a simulated
system responds ([stratified sampling](https://en.wikipedia.org/wiki/Stratified_sampling)). The noise of the bands is independent and
adds, except that bands with a shared [`RandomCommonDirection`](@ref) have the
same axis.

The frequencies lie in the half-open interval ``[f_{\rm lo}, f_{\rm hi})``, so
that [`restrict`](@ref) to the edges of a band keeps all of its sinusoids. To
model a single spectral line, such as the vibration of a motor, use a band with
`M = 1` that is narrower than ``1/T`` for a simulation of duration ``T``.

The fields are `f_lo`, `f_hi`, `n_sinusoids` (= `M`), `sampling`, and
`directions`.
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

Band(;
    f_lo::Real,
    f_hi::Real,
    M::Integer,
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
Random sinusoids of one realization: frequencies, phases, and directions.

```julia
sinusoids = draw_sinusoids(seed, bands...)
sinusoids = draw_sinusoids(rng, bands...)
```
draws the frequencies ``f_k``, phases ``\varphi_k``, and directions
``\vec{n}_k`` of the sinusoids of all [`Band`](@ref)s `bands`, which must not
overlap but may share edges. The sinusoids do not have amplitudes yet. To get
noise, combine them with a density ``S(f)`` in a [`NoiseRealization`](@ref), which
gives each sinusoid the amplitude ``A_k = \sqrt{w_k S(f_k)}`` with the weight

```math
w_k = \frac{2 d}{M_b p_b(f_k)}
```

that is stored in the field `weight`. Here, ``M_b`` is the number of sinusoids and
``p_b(f)`` the [`SamplingDensity`](@ref) of the band ``b`` to which the sinusoid
belongs, and ``d`` is the number of axes from [`amplitude_dimension`](@ref). The
same random sinusoids can be combined with several densities, e.g., for two
isolators.

For an integer `seed`, the random numbers come from a `StableRNG` of the package
StableRNGs.jl, whose output does not change between Julia versions. Its own seed
is a scrambled form of `seed`, so that consecutive integers give independent
realizations. The `seed` must not be negative. Any `AbstractRNG` `rng` can take
its place. The uniform random numbers `rand(rng, Float64)` are drawn in this
order:

1. for each band in order, for each of its sinusoids: ``u_f``, then
   ``u_\varphi``, which give ``f_k`` (see [`NoiseTAI.sample_frequency`](@ref))
   and ``\varphi_k = 2\pi u_\varphi``;
2. for each band in order: for [`IndependentDirections`](@ref), one
   ``u_\vartheta`` per sinusoid; for `RandomCommonDirection(; shared=false)`,
   one ``u_\vartheta`` for the band; for `RandomCommonDirection(; shared=true)`
   and [`FixedDirection`](@ref), none;
3. one ``u_\vartheta`` for the axis shared by all bands with
   `RandomCommonDirection(; shared=true)`, if there are any;

with ``\vec{n}_k = (\cos 2\pi u_\vartheta, \sin 2\pi u_\vartheta)``. The
frequencies and phases therefore do not depend on the direction rules.

# Fields
- `f`, `phi`, `n_x`, `n_y`, `weight`: vectors of the frequencies (Hz), phases
  (rad), direction components, and weights (Hz)
- `band`: vector with the index in `bands` for each sinusoid
- `bands`: vector of the bands
"""
struct RandomSinusoids
    f::Vector{Float64}
    phi::Vector{Float64}
    n_x::Vector{Float64}
    n_y::Vector{Float64}
    weight::Vector{Float64}
    band::Vector{Int}
    bands::Vector{Band}
end


"""
Draw the random frequencies, phases, and directions of one realization.

```julia
sinusoids = draw_sinusoids(seed, bands...)
```
returns the [`RandomSinusoids`](@ref) for one or more [`Band`](@ref)s `bands`.
Combine them with a density in a [`NoiseRealization`](@ref) to get the noise. The
same integer `seed` always gives the same sinusoids, in any version of Julia, so
use a different seed for each member of an ensemble. An `AbstractRNG` can take the
place of `seed`.
"""
draw_sinusoids(seed::Integer, bands::Band...) = draw_sinusoids(_seeded_rng(seed), bands...)


# Random number generator for an integer seed
#
# `StableRNG(seed)` uses the seed directly as the state of a linear generator, so
# each of its random numbers changes by the same amount (modulo 1) from one seed
# to the next, and the members of an ensemble with the seeds 1, 2, 3, … would be
# correlated. The output function of SplitMix64 scrambles the seed first. It maps
# different seeds to different states.
function _seeded_rng(seed::Integer)
    if !(0 <= seed <= typemax(UInt64))
        throw(ArgumentError("The seed must be between 0 and $(typemax(UInt64)), got $seed"))
    end
    z = UInt64(seed) + 0x9e3779b97f4a7c15
    z = (z ⊻ (z >> 30)) * 0xbf58476d1ce4e5b9
    z = (z ⊻ (z >> 27)) * 0x94d049bb133111eb
    return StableRNG(z ⊻ (z >> 31))
end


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
    return RandomSinusoids(f, φ, n_x, n_y, weight, band_index, collect(Band, bands))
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


function Base.show(io::IO, sinusoids::RandomSinusoids)
    print(
        io,
        "RandomSinusoids(",
        length(sinusoids.f),
        " sinusoids in ",
        length(sinusoids.bands),
        length(sinusoids.bands) == 1 ? " band)" : " bands)"
    )
end


@doc raw"""
Keep the sinusoids of a realization within a frequency interval.

```julia
r_part = restrict(r; f_lo=0.0, f_hi=Inf)
r_part = restrict(r, f_lo, f_hi)
sinusoids_part = restrict(sinusoids; f_lo=0.0, f_hi=Inf)
sinusoids_part = restrict(sinusoids, f_lo, f_hi)
```
returns the [`NoiseRealization`](@ref) `r` or the [`RandomSinusoids`](@ref)
`sinusoids` with only the sinusoids at frequencies
``f_{\rm lo} \le f_k < f_{\rm hi}`` (Hz). With keywords, give only one of the two
limits to leave the other side open. Their frequencies, phases, directions, and
amplitudes do not change. The restrictions of a realization to adjacent
intervals, such as ``[f_1, f_2)`` and ``[f_2, f_3)``, add up to its restriction to
``[f_1, f_3)``.

The restriction to the edges of a [`Band`](@ref) keeps all of its sinusoids. To
select sinusoids by their band, see [`select_bands`](@ref).
"""
function restrict(sinusoids::RandomSinusoids, f_lo::Real, f_hi::Real)
    return _select(sinusoids, findall(f -> f_lo <= f < f_hi, sinusoids.f))
end

restrict(sinusoids::RandomSinusoids; f_lo::Real = 0.0, f_hi::Real = Inf) =
    restrict(sinusoids, f_lo, f_hi)


"""
Keep the sinusoids of a realization that belong to the given bands.

```julia
r_part = select_bands(r, b...)
sinusoids_part = select_bands(sinusoids, b...)
```
returns the [`NoiseRealization`](@ref) `r` or the [`RandomSinusoids`](@ref)
`sinusoids` with only the sinusoids from the bands with the indices `b`, one or
more integers that give the positions in the original list of bands. An index
without a band is an error. The result still lists all of these bands, so that
the band indices do not change.
"""
function select_bands(sinusoids::RandomSinusoids, b::Integer...)
    return _select(sinusoids, _band_members(sinusoids, b))
end

# Indices of the sinusoids from the bands `b`
function _band_members(sinusoids::RandomSinusoids, b)
    n_bands = length(sinusoids.bands)
    for i in b
        if !(i in 1:n_bands)
            throw(ArgumentError("No band $i: the sinusoids are from $n_bands band(s)"))
        end
    end
    return findall(in(b), sinusoids.band)
end


function _select(sinusoids::RandomSinusoids, idx)
    return RandomSinusoids(
        sinusoids.f[idx],
        sinusoids.phi[idx],
        sinusoids.n_x[idx],
        sinusoids.n_y[idx],
        sinusoids.weight[idx],
        sinusoids.band[idx],
        sinusoids.bands
    )
end


"""
Frequencies ``f_k`` (Hz) of the sinusoids of a realization.

```julia
f = frequencies(r)
```
returns the vector stored in the realization or [`RandomSinusoids`](@ref) `r`;
do not modify it.
"""
frequencies(sinusoids::RandomSinusoids) = sinusoids.f


@doc raw"""
Phases ``\varphi_k`` (rad) of the sinusoids of a realization.

```julia
φ = phases(r)
```
returns the vector stored in the realization or [`RandomSinusoids`](@ref) `r`;
do not modify it.
"""
phases(sinusoids::RandomSinusoids) = sinusoids.phi


@doc raw"""
Directions ``\vec{n}_k`` of the sinusoids of a realization.

```julia
(n_x, n_y) = directions(r)
```
returns two vectors, the x and the y components of the unit vectors
``\vec{n}_k``, as stored in the realization or [`RandomSinusoids`](@ref) `r`; do
not modify them.
"""
directions(sinusoids::RandomSinusoids) = (sinusoids.n_x, sinusoids.n_y)


"""
Band to which each sinusoid of a realization belongs.

```julia
b = band_indices(r)
```
returns a vector of integers: `b[k]` is the position of the band of sinusoid
``k`` in the list of bands from which the realization or
[`RandomSinusoids`](@ref) `r` was drawn. Do not modify the vector.
"""
band_indices(sinusoids::RandomSinusoids) = sinusoids.band


@doc raw"""
Weights ``w_k``, in Hz, that turn a density into the amplitudes of the sinusoids.

```julia
w = amplitude_weights(sinusoids)
```
returns the vector of the weights stored in the [`RandomSinusoids`](@ref)
`sinusoids`, whose documentation gives their formula; do not modify it. For a
density ``S(f)``, the sinusoid ``k`` has the amplitude ``A_k = \sqrt{w_k S(f_k)}``.
"""
amplitude_weights(sinusoids::RandomSinusoids) = sinusoids.weight
