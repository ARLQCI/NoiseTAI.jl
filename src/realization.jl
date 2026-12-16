# SPDX-FileCopyrightText: © 2026 Michael Goerz <mail@michaelgoerz.net>
#
# SPDX-License-Identifier: MIT

using StaticArrays: SMatrix


@doc raw"""
One random sample of planar acceleration noise, a sum of sinusoids.

```julia
r = NoiseRealization(seed, S, bands...)
r = NoiseRealization(rng, S, bands...)
```
draws the random frequencies, phases, and directions of the sinusoids of one or
more [`Band`](@ref)s `bands` and sets their amplitudes from the density `S`. The
same integer `seed` always gives the same realization; a random number generator
`rng` (an `AbstractRNG`) can take its place. The density can be any callable
that returns the one-sided acceleration PSD in (m/s²)²/Hz at the frequency in
Hz, typically a [`ModelDensity`](@ref). It must be finite and non-negative at
each ``f_k``, or the constructor throws a `DomainError`.

```julia
r = NoiseRealization(sinusoids, S)
```
takes the frequencies ``f_k``, phases ``\varphi_k``, and directions ``\vec{n}_k``
from the [`RandomSinusoids`](@ref) `sinusoids`, the result of
[`draw_sinusoids`](@ref). Use this form to combine the same random sinusoids with
several densities. The first form is short for
`NoiseRealization(draw_sinusoids(seed, bands...), S)`.

# Acceleration, velocity, and displacement

The realization `r` describes the acceleration (m/s²), velocity (m/s), and
displacement (m)

```math
\begin{aligned}
\vec{a}(t) &= \sum_k A_k \cos(\omega_k t + \varphi_k) \vec{n}_k, \\
\vec{u}(t) &= \sum_k \frac{A_k}{\omega_k} \sin(\omega_k t + \varphi_k) \vec{n}_k, \\
\vec{s}(t) &= -\sum_k \frac{A_k}{\omega_k^2} \cos(\omega_k t + \varphi_k) \vec{n}_k,
\end{aligned}
```

with ``\omega_k = 2\pi f_k``. The velocity and displacement are the integrals of
each term, without integration constants. The amplitudes are

```math
A_k = \sqrt{\frac{2 d S(f_k)}{M_b p_b(f_k)}},
```

with the number ``M_b`` of sinusoids and the [`SamplingDensity`](@ref)
``p_b(f)`` of the band ``b`` to which the sinusoid belongs. The number ``d`` of
axes over which the noise is distributed is 2 for
[`IndependentDirections`](@ref) and 1 otherwise. With these amplitudes, the PSD of
the ensemble is exact for any number of sinusoids [ChenJAM2013](@cite).

A realization is not rescaled to a target rms. Its mean square, from
[`mean_square`](@ref), scatters between seeds around the value given by the
density.

For a [`ModelDensity`](@ref) `S`, the realization describes the deformation of
the platform. With the same `sinusoids`, [`translation_density`](@ref)`(S)` gives
its motion as a rigid body, and [`full_density`](@ref)`(S)` the sum of both.

# Evaluation

```julia
(a, u, s) = r(t)
```
returns ``\vec{a}(t)``, ``\vec{u}(t)``, and ``\vec{s}(t)`` at the time `t` in
s, each as an `SVector{2,Float64}` of its x and y components. The call does not
allocate memory, and several threads can evaluate the same realization at once.
For many times, use [`evaluate`](@ref), which is faster.

# Fields

- `sinusoids`: the [`RandomSinusoids`](@ref) with the frequencies, phases,
  directions, weights, and band indices
- `A`: the amplitudes ``A_k`` in m/s²
- `terms`: the constants of each sinusoid for the evaluation (internal)

To read the vectors, use [`amplitudes`](@ref), [`frequencies`](@ref),
[`phases`](@ref), [`directions`](@ref), and [`band_indices`](@ref). To keep only
some of the sinusoids, use [`restrict`](@ref) or [`select_bands`](@ref).

# References

* [ChenJAM2013](@cite) Chen et al., J. Appl. Mech. 80, 011001 (2013)
"""
struct NoiseRealization
    sinusoids::RandomSinusoids
    A::Vector{Float64}
    terms::Vector{SinusoidTerm}
    t_max::Float64  # limit of the time for the evaluation in s, see `_max_time`

    function NoiseRealization(
        sinusoids::RandomSinusoids,
        A::Vector{Float64},
        terms::Vector{SinusoidTerm}
    )
        return new(sinusoids, A, terms, _max_time(terms))
    end
end


function NoiseRealization(sinusoids::RandomSinusoids, S)
    A = similar(sinusoids.f)
    for k in eachindex(sinusoids.f)
        f_k = sinusoids.f[k]
        S_k = S(f_k)
        if !(S_k >= 0 && isfinite(S_k))
            throw(DomainError(S_k, "Density at f = $f_k Hz must be finite and ≥ 0"))
        end
        A[k] = sqrt(sinusoids.weight[k] * S_k)
    end
    return NoiseRealization(sinusoids, A)
end


# Realization with the amplitudes given directly
#
# ```julia
# r = NoiseRealization(sinusoids, A)
# ```
#
# takes the amplitudes `A` (m/s²), one for each of the `sinusoids`, and
# precomputes the per-sinusoid constants of the evaluation. Internal: it is the
# second step of `NoiseRealization(sinusoids, S)`, and the length of `A` is not
# checked.
function NoiseRealization(sinusoids::RandomSinusoids, A::Vector{Float64})
    terms = map(
        sinusoids.f,
        sinusoids.phi,
        A,
        sinusoids.n_x,
        sinusoids.n_y
    ) do f, φ, A_k, n_x, n_y
        SinusoidTerm(; f, phi = φ, A = A_k, n_x, n_y)
    end
    return NoiseRealization(sinusoids, A, terms)
end


NoiseRealization(seed_or_rng::Union{Integer,AbstractRNG}, S, bands::Band...) =
    NoiseRealization(draw_sinusoids(seed_or_rng, bands...), S)


# (a, u, s) at the time t; documented with the type
function (r::NoiseRealization)(t::Real)
    _check_time(r, t)
    return _kinematics(r.terms, Float64(t))
end


# Throw a `DomainError` for a time that is not finite, or beyond the validity of
# `_sincos`. No simulation gets there, but the results would be wrong without notice.
@inline function _check_time(r::NoiseRealization, t::Real)
    if !(abs(t) < r.t_max)  # also for NaN
        throw(DomainError(t, "The time must be finite and below $(r.t_max) s"))
    end
end


"""
Evaluate a realization at a list of times.

```julia
(a, u, s) = evaluate(r, tlist; use_threads=false)
a = evaluate(r, tlist).a
```
returns the noise trace of the [`NoiseRealization`](@ref) `r` at the times `tlist`
as a named tuple of three matrices: `a` (acceleration, m/s²), `u` (velocity,
m/s), and `s` (displacement, m). Each matrix has the size 2 × `length(tlist)`:
the column `i` holds the x and y components at the time `tlist[i]`. The `tlist` is
any vector of times in s, evenly spaced or not, such as the time steps of a
simulation.

By default, the evaluation runs only on the thread that calls the function, also
if Julia has more than one. With `use_threads=true`, it distributes the times over
all threads of the Julia process (start Julia with `--threads=auto` to have more
than one). The result is identical in both cases. Leave `use_threads` at `false`
if the program already runs several realizations in parallel, in threads or in
separate processes.

To write into existing arrays instead, e.g., to use the same memory for all
members of a large ensemble, see [`evaluate!`](@ref).
"""
function evaluate(
    r::NoiseRealization,
    tlist::AbstractVector{<:Real};
    use_threads::Bool = false
)
    N = length(tlist)
    a = Matrix{Float64}(undef, 2, N)
    u = Matrix{Float64}(undef, 2, N)
    s = Matrix{Float64}(undef, 2, N)
    evaluate!(a, u, s, r, tlist; use_threads)
    return (; a, u, s)
end


"""
Evaluate a realization at a list of times, in place.

```julia
evaluate!(r, tlist; a=nothing, u=nothing, s=nothing, use_threads=false)
evaluate!(a, u, s, r, tlist; use_threads=false)
```
writes the noise trace of the [`NoiseRealization`](@ref) `r` at the times `tlist`
into the matrices `a` (acceleration, m/s²), `u` (velocity, m/s), and `s`
(displacement, m). Each matrix has the size 2 × `length(tlist)`: the column `i`
holds the x and y components at the time `tlist[i]`. The `tlist` is any vector of
times in s, evenly spaced or not, such as the time steps of a simulation. Leave
out the keywords for the matrices that are not needed, e.g.,
`evaluate!(r, tlist; a)` for the acceleration only, or pass `nothing` in their
place in the second form. Returns `nothing`. To get new arrays instead, use
[`evaluate`](@ref).

The matrices can be views into larger arrays, e.g., one view for each part of a
simulation with different time steps. Each column is identical to the result of
`r(tlist[i])`. One call with many times is much faster than many calls with one.

By default, the evaluation runs only on the thread that calls the function, also
if Julia has more than one. With `use_threads=true`, it distributes the times over
all threads of the Julia process (start Julia with `--threads=auto` to have more
than one). The result is identical in both cases. See [`evaluate`](@ref) for when
to use this option.
"""
function evaluate!(
    a,
    u,
    s,
    r::NoiseRealization,
    tlist::AbstractVector{<:Real};
    use_threads::Bool = false
)
    if isnothing(a) && isnothing(u) && isnothing(s)
        throw(ArgumentError("evaluate! needs at least one of the arrays a, u, and s"))
    end
    N = length(tlist)
    Base.require_one_based_indexing(tlist)
    for X in (a, u, s)
        isnothing(X) && continue
        Base.require_one_based_indexing(X)
        if size(X) != (2, N)
            throw(DimensionMismatch("Output arrays must have size (2, $N)"))
        end
    end
    foreach(t -> _check_time(r, t), tlist)
    n_blocks = cld(N, BLOCK)
    if use_threads
        # More chunks than threads, so that a slower core gets fewer of them
        n_chunks = min(n_blocks, 8 * Threads.nthreads())
        Threads.@threads for j = 1:n_chunks
            blocks = ((j-1)*n_blocks÷n_chunks+1):(j*n_blocks÷n_chunks)
            _evaluate_blocks!(a, u, s, r.terms, tlist, blocks)
        end
    else
        _evaluate_blocks!(a, u, s, r.terms, tlist, 1:n_blocks)
    end
    return nothing
end

function evaluate!(
    r::NoiseRealization,
    tlist::AbstractVector{<:Real};
    a = nothing,
    u = nothing,
    s = nothing,
    use_threads::Bool = false
)
    return evaluate!(a, u, s, r, tlist; use_threads)
end

"""
Amplitudes ``A_k`` (m/s²) of the sinusoids of a realization.

```julia
A = amplitudes(r)
```
returns the vector stored in the [`NoiseRealization`](@ref) `r`; do not modify it.
"""
amplitudes(r::NoiseRealization) = r.A

frequencies(r::NoiseRealization) = frequencies(r.sinusoids)
phases(r::NoiseRealization) = phases(r.sinusoids)
directions(r::NoiseRealization) = directions(r.sinusoids)
band_indices(r::NoiseRealization) = band_indices(r.sinusoids)


function restrict(r::NoiseRealization, f_lo::Real, f_hi::Real)
    return _select(r, findall(f -> f_lo <= f < f_hi, r.sinusoids.f))
end

restrict(r::NoiseRealization; f_lo::Real = 0.0, f_hi::Real = Inf) = restrict(r, f_lo, f_hi)


function select_bands(r::NoiseRealization, b::Integer...)
    return _select(r, _band_members(r.sinusoids, b))
end


_select(r::NoiseRealization, idx) =
    NoiseRealization(_select(r.sinusoids, idx), r.A[idx], r.terms[idx])


@doc raw"""
Mean square acceleration of a realization, as a 2 × 2 matrix.

```julia
C = mean_square(r)
```
returns, for the [`NoiseRealization`](@ref) `r`,

```math
C = \sum_k \frac{A_k^2}{2} \vec{n}_k \vec{n}_k^{\rm T}
```

in (m/s²)², the average over an infinitely long time: `C[1, 1]` and `C[2, 2]` are
the mean squares of the x and y components, and `C[1, 2]` is the mean of their
product. The mean square of a trace with a finite duration differs from it.

Averaged over the ensemble, ``C`` is ``\int S(f) df``, over the band of the
realization, times a matrix that depends on the directions: the identity for
[`IndependentDirections`](@ref), half the identity for
[`RandomCommonDirection`](@ref), and ``\vec{n} \vec{n}^{\rm T}`` for the
[`FixedDirection`](@ref) ``\vec{n}``. A single realization scatters around this
average. Only if all sinusoids of a band have the same amplitude, for a constant
density with [`UniformSampling`](@ref) or ``S(f) \propto 1/f`` with
[`LogUniformSampling`](@ref), is ``C_{xx} + C_{yy}`` the same for every seed.
"""
function mean_square(r::NoiseRealization)
    C_xx = C_xy = C_yy = 0.0
    for k in eachindex(r.A)
        w = r.A[k]^2 / 2
        n_x, n_y = r.sinusoids.n_x[k], r.sinusoids.n_y[k]
        C_xx += w * n_x^2
        C_xy += w * n_x * n_y
        C_yy += w * n_y^2
    end
    return SMatrix{2,2}(C_xx, C_xy, C_xy, C_yy)
end


function Base.show(io::IO, r::NoiseRealization)
    print(
        io,
        "NoiseRealization(",
        length(r.A),
        " sinusoids in ",
        length(r.sinusoids.bands),
        length(r.sinusoids.bands) == 1 ? " band)" : " bands)"
    )
end
