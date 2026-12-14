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
One realization of planar acceleration noise, a superposition of sinusoids.

```julia
r = NoiseRealization(draw, S)
```
combines the frequencies ``f_k``, phases ``\varphi_k``, and directions
``\vec{n}_k`` of the [`SinusoidDraw`](@ref) `draw` with the density `S`. The
density may be any callable `S(f)` that returns the one-sided acceleration PSD
in (m/s²)²/Hz at the frequency `f` in Hz, typically a [`ModelDensity`](@ref). It
must be finite and non-negative at each ``f_k``, or the constructor throws a
`DomainError`. The amplitudes are

```math
A_k = \sqrt{w_k S(f_k)} = \sqrt{\frac{2 d S(f_k)}{M_b p_b(f_k)}},
```

with the weights ``w_k`` of the draw ([`amplitude_weights`](@ref)). Here
``M_b`` is the number of sinusoids and ``p_b(f)`` the sampling density of the
band ``b`` of sinusoid ``k``, and ``d`` is 2 for [`IndependentDirections`](@ref)
and 1 for [`FixedDirection`](@ref) and [`RandomCommonDirection`](@ref)
([`amplitude_dimension`](@ref)).

```julia
r = NoiseRealization(seed, S, bands...)
r = NoiseRealization(rng, S, bands...)
```
is short for `NoiseRealization(draw_sinusoids(seed, bands...), S)`. It draws the
sinusoids of the [`Band`](@ref)s `bands` from `StableRNG(seed)` for an integer
`seed`, or from the `AbstractRNG` `rng`.

# Kinematics

The realization `r` describes the acceleration (m/s²), velocity (m/s), and
displacement (m)

```math
\begin{aligned}
\vec{a}(t) &= \sum_k A_k \cos(\omega_k t + \varphi_k) \vec{n}_k, \\
\vec{u}(t) &= \sum_k \frac{A_k}{\omega_k} \sin(\omega_k t + \varphi_k) \vec{n}_k, \\
\vec{s}(t) &= -\sum_k \frac{A_k}{\omega_k^2} \cos(\omega_k t + \varphi_k) \vec{n}_k,
\end{aligned}
```

with ``\omega_k = 2\pi f_k``. The velocity and displacement are the termwise
integrals, without integration constants. There is no rescaling to a target
rms; the expected mean square follows from the density, see
[`mean_square`](@ref).

A [`ModelDensity`](@ref) `S` evaluates its deformation density, so
`NoiseRealization(draw, S)` is the deformation of the platform. With the same
`draw`, [`translation_density`](@ref)`(S)` and [`full_density`](@ref)`(S)` give
the translation and the full motion from the same sinusoids. The amplitudes of
the deformation and the translation add to those of the full motion.

# Evaluation

```julia
(a, u, s) = r(t)
```
returns ``\vec{a}(t)``, ``\vec{u}(t)``, and ``\vec{s}(t)`` at the time `t` in
s, each as an `SVector{2,Float64}` of its x and y components. The call makes
one pass over the sinusoids, shares the `sincos` of each among the three
quantities, and does not allocate. [`evaluate!`](@ref) fills arrays on a grid
of times, in place and threaded. A realization is immutable, so several threads
can evaluate it at once.

# Fields

- `draw`: the [`SinusoidDraw`](@ref) with the frequencies, phases, directions,
  weights, and band indices of the sinusoids
- `A`: the amplitudes ``A_k`` in m/s²
- `terms`: the constants of each sinusoid for the evaluation (internal)

The functions [`amplitudes`](@ref), [`frequencies`](@ref), [`phases`](@ref),
[`directions`](@ref), and [`band_indices`](@ref) return the stored vectors,
which must not be mutated. [`restrict`](@ref) and [`select_bands`](@ref) return
a realization with a subset of the sinusoids, and [`mean_square`](@ref) gives
the mean square of a realization as a 2 × 2 matrix.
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
Evaluate a realization on a grid of times, in place and threaded.

```julia
evaluate!(a, u, s, r, tlist)
```
fills the columns of the 2 × `length(tlist)` matrices `a` (m/s²), `u` (m/s),
and `s` (m) with the x and y components of the acceleration, velocity, and
displacement of the [`NoiseRealization`](@ref) `r` at the times `tlist` (s).
The outputs may be views into larger matrices (e.g., the concatenated time
grids of several propagation segments). Any of `a`, `u`, `s` may be `nothing`
to skip storing it. The times are
distributed over the threads; each column equals the scalar call `r(t)`
bitwise, independent of the number of threads. Returns `nothing`.
"""
function evaluate!(a, u, s, r::NoiseRealization, tlist::AbstractVector{<:Real})
    N = length(tlist)
    for X in (a, u, s)
        if !isnothing(X) && size(X) != (2, N)
            throw(DimensionMismatch("Output arrays must have size (2, $N)"))
        end
    end
    terms = r.terms
    Threads.@threads for i = 1:N
        aᵢ, uᵢ, sᵢ = _kinematics(terms, Float64(tlist[i]))
        _store!(a, aᵢ, i)
        _store!(u, uᵢ, i)
        _store!(s, sᵢ, i)
    end
    return nothing
end

@inline _store!(::Nothing, v, i) = nothing
@inline _store!(X, v, i) = (@inbounds X[1, i] = v[1]; @inbounds X[2, i] = v[2]; nothing)


"""
Amplitudes ``A_k`` (m/s²) of the sinusoids of a realization.

```julia
A = amplitudes(r)
```
returns the stored vector (do not mutate).
"""
amplitudes(r::NoiseRealization) = r.A

frequencies(r::NoiseRealization) = frequencies(r.draw)
phases(r::NoiseRealization) = phases(r.draw)
directions(r::NoiseRealization) = directions(r.draw)
band_indices(r::NoiseRealization) = band_indices(r.draw)


function restrict(r::NoiseRealization, f_lo::Real, f_hi::Real)
    return _select(r, findall(f -> f_lo <= f < f_hi, r.draw.f))
end


function select_bands(r::NoiseRealization, b::Integer...)
    return _select(r, findall(in(b), r.draw.band))
end


_select(r::NoiseRealization, idx) =
    NoiseRealization(_select(r.draw, idx), r.A[idx], r.terms[idx])


@doc raw"""
Mean square of a realization's sinusoids, as a 2 × 2 matrix.

```julia
C = mean_square(r)
```
returns

```math
C = \sum_k \frac{A_k^2}{2} \vec{n}_k \vec{n}_k^{\rm T}
```

in (m/s²)², the time average of ``\vec{a}(t) \vec{a}(t)^{\rm T}`` over times
long compared with every period. It is the window-independent measure of the
content of a realization: it depends only on the draws and the density, not on
a time grid, whereas the mean square of a sampled record also depends on how
many cycles of the slowest sinusoids the record holds. Its expectation over the
draws of a band is ``\int S(f) df`` times the identity for
[`IndependentDirections`](@ref), times ``\vec{n} \vec{n}^{\rm T}`` for a
[`FixedDirection`](@ref) ``\vec{n}``, and times half the identity for a
[`RandomCommonDirection`](@ref). For these rules and with uniform sampling of
``S = \text{const}`` (or log-uniform sampling of ``S \propto 1/f``), the trace
of ``C`` equals ``d \int S(f) df`` exactly for every draw.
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
        " bands)"
    )
end
