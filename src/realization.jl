using StaticArrays: SMatrix, SVector


# Per-sinusoid constants of the inner loop, 64 bytes: the angular frequency,
# the phase, and the components of the acceleration, velocity, and displacement
# amplitudes
struct SinusoidTerm
    ω::Float64
    φ::Float64
    a_x::Float64  # Aₖ n_x
    a_y::Float64  # Aₖ n_y
    u_x::Float64  # Aₖ n_x / ωₖ
    u_y::Float64  # Aₖ n_y / ωₖ
    s_x::Float64  # -Aₖ n_x / ωₖ²
    s_y::Float64  # -Aₖ n_y / ωₖ²
end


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
r = NoiseRealization(draw, S)
```
takes the frequencies ``f_k``, phases ``\varphi_k``, and directions ``\vec{n}_k``
from the [`SinusoidDraw`](@ref) `draw`, the result of [`draw_sinusoids`](@ref).
Use this form to combine the same random sinusoids with several densities. The
first form is short for `NoiseRealization(draw_sinusoids(seed, bands...), S)`.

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
the platform. With the same `draw`, [`translation_density`](@ref)`(S)` gives its
motion as a rigid body, and [`full_density`](@ref)`(S)` the sum of both.

# Evaluation

```julia
(a, u, s) = r(t)
```
returns ``\vec{a}(t)``, ``\vec{u}(t)``, and ``\vec{s}(t)`` at the time `t` in
s, each as an `SVector{2,Float64}` of its x and y components. The call does not
allocate memory, and several threads can evaluate the same realization at once.
For many times, use [`evaluate`](@ref).

# Fields

- `draw`: the [`SinusoidDraw`](@ref) with the frequencies, phases, directions,
  weights, and band indices of the sinusoids
- `A`: the amplitudes ``A_k`` in m/s²
- `terms`: the constants of each sinusoid for the evaluation (internal)

To read the vectors, use [`amplitudes`](@ref), [`frequencies`](@ref),
[`phases`](@ref), [`directions`](@ref), and [`band_indices`](@ref). To keep only
some of the sinusoids, use [`restrict`](@ref) or [`select_bands`](@ref).

# References

* [ChenJAM2013](@cite) Chen et al., J. Appl. Mech. 80, 011001 (2013)
"""
struct NoiseRealization
    draw::SinusoidDraw
    A::Vector{Float64}
    terms::Vector{SinusoidTerm}
end


function NoiseRealization(draw::SinusoidDraw, S)
    A = similar(draw.f)
    for k in eachindex(draw.f)
        S_k = S(draw.f[k])
        if !(S_k >= 0 && isfinite(S_k))
            throw(DomainError(S_k, "Density at f = $(draw.f[k]) Hz must be finite and ≥ 0"))
        end
        A[k] = sqrt(draw.weight[k] * S_k)
    end
    return NoiseRealization(draw, A)
end


# Realization with the amplitudes given directly
#
# ```julia
# r = NoiseRealization(draw, A)
# ```
#
# takes the amplitudes `A` (m/s²), one for each sinusoid of `draw`, and
# precomputes the per-sinusoid constants of the evaluation. Internal: it is the
# second step of `NoiseRealization(draw, S)`, and the length of `A` is not
# checked.
function NoiseRealization(draw::SinusoidDraw, A::Vector{Float64})
    terms = Vector{SinusoidTerm}(undef, length(A))
    for k in eachindex(A)
        ω = 2π * draw.f[k]
        a_x = A[k] * draw.n_x[k]
        a_y = A[k] * draw.n_y[k]
        terms[k] =
            SinusoidTerm(ω, draw.φ[k], a_x, a_y, a_x / ω, a_y / ω, -a_x / ω^2, -a_y / ω^2)
    end
    return NoiseRealization(draw, A, terms)
end


NoiseRealization(seed_or_rng::Union{Integer,AbstractRNG}, S, bands::Band...) =
    NoiseRealization(draw_sinusoids(seed_or_rng, bands...), S)


# (a, u, s) at the time t; documented with the type
function (r::NoiseRealization)(t::Real)
    return _kinematics(r.terms, Float64(t))
end


@inline function _kinematics(terms::Vector{SinusoidTerm}, t::Float64)
    a_x = a_y = u_x = u_y = s_x = s_y = 0.0
    @inbounds for term in terms
        s, c = sincos(muladd(term.ω, t, term.φ))
        a_x = muladd(c, term.a_x, a_x)
        a_y = muladd(c, term.a_y, a_y)
        u_x = muladd(s, term.u_x, u_x)
        u_y = muladd(s, term.u_y, u_y)
        s_x = muladd(c, term.s_x, s_x)
        s_y = muladd(c, term.s_y, s_y)
    end
    return (SVector(a_x, a_y), SVector(u_x, u_y), SVector(s_x, s_y))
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
`r(tlist[i])`.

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
    terms = r.terms
    if use_threads
        Threads.@threads for i = 1:N
            _evaluate_column!(a, u, s, terms, tlist, i)
        end
    else
        for i = 1:N
            _evaluate_column!(a, u, s, terms, tlist, i)
        end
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

@inline function _evaluate_column!(a, u, s, terms, tlist, i)
    aᵢ, uᵢ, sᵢ = _kinematics(terms, Float64(tlist[i]))
    _store!(a, aᵢ, i)
    _store!(u, uᵢ, i)
    _store!(s, sᵢ, i)
    return nothing
end

@inline _store!(::Nothing, v, i) = nothing
@inline _store!(X, v, i) = (@inbounds X[1, i] = v[1]; @inbounds X[2, i] = v[2]; nothing)


"""
Amplitudes ``A_k`` (m/s²) of the sinusoids of a realization.

```julia
A = amplitudes(r)
```
returns the vector stored in the [`NoiseRealization`](@ref) `r`; do not modify it.
"""
amplitudes(r::NoiseRealization) = r.A

frequencies(r::NoiseRealization) = frequencies(r.draw)
phases(r::NoiseRealization) = phases(r.draw)
directions(r::NoiseRealization) = directions(r.draw)
band_indices(r::NoiseRealization) = band_indices(r.draw)


function restrict(r::NoiseRealization, f_lo::Real, f_hi::Real)
    return _select(r, findall(f -> f_lo <= f < f_hi, r.draw.f))
end

restrict(r::NoiseRealization; f_lo::Real = 0.0, f_hi::Real = Inf) = restrict(r, f_lo, f_hi)


function select_bands(r::NoiseRealization, b::Integer...)
    return _select(r, _band_members(r.draw, b))
end


_select(r::NoiseRealization, idx) =
    NoiseRealization(_select(r.draw, idx), r.A[idx], r.terms[idx])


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
        n_x, n_y = r.draw.n_x[k], r.draw.n_y[k]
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
        length(r.draw.bands),
        length(r.draw.bands) == 1 ? " band)" : " bands)"
    )
end
