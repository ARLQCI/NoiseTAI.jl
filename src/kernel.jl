# SPDX-FileCopyrightText: © 2026 Michael Goerz <mail@michaelgoerz.net>
#
# SPDX-License-Identifier: MIT

# Sum of sinusoids at many times
#
# The evaluation of a realization adds up M sinusoids at each of N times, so
# nearly all of its run time goes into M N sines and cosines. The functions in
# this file compute them for several times at once, with the SIMD instructions of
# the CPU. A call to `sincos` inside the loop would prevent that, since it handles
# one number at a time and has branches.
#
# There are two loops over the sinusoids: `_kinematics` for a single time, and
# `_evaluate_block!` for `BLOCK` times at once. For each time, both do the same
# operations in the same order, so that their results are identical. Any change
# must be made in both.

using StaticArrays: SVector


# Per-sinusoid constants of the inner loop, 64 bytes
struct SinusoidTerm
    nu::Float64     # 4 fₖ, the angular frequency in quarter turns per second
    theta::Float64  # φₖ / (π/2), the phase in quarter turns, between -2 and 2
    a_x::Float64    # Aₖ n_x
    a_y::Float64    # Aₖ n_y
    u_x::Float64    # Aₖ n_x / ωₖ
    u_y::Float64    # Aₖ n_y / ωₖ
    s_x::Float64    # -Aₖ n_x / ωₖ²
    s_y::Float64    # -Aₖ n_y / ωₖ²
end


function SinusoidTerm(; f, phi, A, n_x, n_y)
    ω = 2π * f
    θ = rem(phi / (π / 2), 4, RoundNearest)
    a_x, a_y = A * n_x, A * n_y
    return SinusoidTerm(4f, θ, a_x, a_y, a_x / ω, a_y / ω, -a_x / ω^2, -a_y / ω^2)
end


# x y + z with a single rounding (fused multiply-add) on any CPU with an
# instruction for it. Without one, as on x86 CPUs from before 2013, `fma` gives the
# same result from a very slow emulation, so use two roundings instead.
@inline function _fma(x::Float64, y::Float64, z::Float64)
    return Core.Intrinsics.have_fma(Float64) ? fma(x, y, z) : x * y + z
end


# Rounding error e of the product p = x * y, such that x y = p + e exactly
@inline function _product_error(x::Float64, y::Float64, p::Float64)
    return Core.Intrinsics.have_fma(Float64) ? fma(x, y, -p) : _dekker_error(x, y, p)
end

# The same without `fma`: split x and y into halves with at most 26 bits, whose
# products have no rounding error (Dekker's algorithm)
@inline function _dekker_error(x::Float64, y::Float64, p::Float64)
    split = 134217729.0  # 2²⁷ + 1
    c = split * x
    x_hi = c - (c - x)
    x_lo = x - x_hi
    c = split * y
    y_hi = c - (c - y)
    y_lo = y - y_hi
    return ((x_hi * y_hi - p) + x_hi * y_lo + x_lo * y_hi) + x_lo * y_lo
end


# Coefficients of sin(x π/2)/x and cos(x π/2) as polynomials in x², for
# |x| ≤ 1/2, starting with the constant term. They are the minimax polynomials for
# sin(πx) and cos(πx) from Julia's `Base.Math` (`sinpi_kernel`, `cospi_kernel`),
# with the argument scaled by 1/2. The scaling is by powers of 2 and thus exact.
#
# SPDX-SnippetBegin
# SPDX-SnippetCopyrightText: © 2009-2025 Jeff Bezanson, Stefan Karpinski, Viral B. Shah, and other contributors: https://github.com/JuliaLang/julia/contributors
# SPDX-License-Identifier: MIT
const SIN_COEFFICIENTS =
    (
        3.141592653589793,
        -5.16771278004997,
        2.5501640398773415,
        -0.5992645293202981,
        0.08214588658006512,
        -7.370429884921779e-3,
        4.662827319453555e-4,
        -2.1717412523382308e-5
    ) .* ntuple(i -> 2.0^(1 - 2i), 8)
const COS_COEFFICIENTS =
    (
        1.0,
        -4.934802200544679,
        4.058712126416765,
        -1.3352627688537357,
        0.23533063027900392,
        -0.025806887811869204,
        1.9294917136379183e-3,
        -1.0368935675474665e-4
    ) .* ntuple(i -> 2.0^(2 - 2i), 8)
# SPDX-SnippetEnd


# c[1] + c[2] y + … + c[8] y⁷ by Horner's method. The explicit `_fma`, unlike
# `evalpoly`, gives the same bits on every CPU with the instruction for it.
@inline function _polynomial(y, c::NTuple{8,Float64})
    p = c[8]
    p = _fma(y, p, c[7])
    p = _fma(y, p, c[6])
    p = _fma(y, p, c[5])
    p = _fma(y, p, c[4])
    p = _fma(y, p, c[3])
    p = _fma(y, p, c[2])
    return _fma(y, p, c[1])
end


# 1.5 · 2⁵². The spacing of floating-point numbers of this size is 1, so adding it
# to a number rounds that number to the nearest integer, which is then in the
# lowest bits of the sum.
const ROUND_TO_INTEGER = 6755399441055744.0


# Sine and cosine of 2π f t + φ, for ν = 4f and θ = φ/(π/2)
#
# The argument is y = ν t + θ in quarter turns, split into the nearest integer m
# and the rest x, |x| ≤ 1/2. Polynomials give the sine and cosine of x. Each of the
# m quarter turns then maps (sin, cos) to (cos, -sin).
#
# There are no branches, so that the compiler can vectorize a loop over this
# function. It uses only operations whose results the IEEE standard defines to the
# last bit, so that the result is the same on every CPU with `fma` instructions.
# Valid for |ν t| < 2⁵¹, see `_max_time`.
@inline function _sincos(ν::Float64, t::Float64, θ::Float64)
    # ν t = p + e without rounding error, however many turns that is
    p = ν * t
    e = _product_error(ν, t, p)
    shifted = (p + θ) + ROUND_TO_INTEGER
    m = shifted - ROUND_TO_INTEGER
    x = ((p - m) + θ) + e
    x² = x * x
    sin_x = x * _polynomial(x², SIN_COEFFICIENTS)
    cos_x = _polynomial(x², COS_COEFFICIENTS)
    # Only m mod 4 matters, the last two bits: an odd m swaps sine and cosine. The
    # sine is negative for m = 2, 3, and the cosine for m = 1, 2. To change the
    # sign, flip the highest bit of the number.
    quadrant = reinterpret(Int64, shifted)
    is_odd = (quadrant & 1) != 0
    s = ifelse(is_odd, cos_x, sin_x)
    c = ifelse(is_odd, sin_x, cos_x)
    s = reinterpret(Float64, reinterpret(Int64, s) ⊻ ((quadrant & 2) << 62))
    c = reinterpret(Float64, reinterpret(Int64, c) ⊻ (((quadrant + 1) & 2) << 62))
    return (s, c)
end


# Limit of the times for which `_sincos` is valid for all sinusoids: |ν t| < 2⁵¹
# with ν = 4f means |t| < 2⁴⁹/f for the highest frequency f. Beyond that, adding
# `ROUND_TO_INTEGER` no longer rounds to the nearest integer. The limit has no
# practical relevance (1,700 years at 10 kHz), so that only `_check_time` uses it,
# and the documentation does not mention it.
_max_time(terms::Vector{SinusoidTerm}) =
    2.0^51 / maximum(term -> term.nu, terms; init = 0.0)


# Acceleration, velocity, and displacement at a single time
@inline function _kinematics(terms::Vector{SinusoidTerm}, t::Float64)
    a_x = a_y = u_x = u_y = s_x = s_y = 0.0
    @inbounds for term in terms
        s, c = _sincos(term.nu, t, term.theta)
        a_x = _fma(c, term.a_x, a_x)
        a_y = _fma(c, term.a_y, a_y)
        u_x = _fma(s, term.u_x, u_x)
        u_y = _fma(s, term.u_y, u_y)
        s_x = _fma(c, term.s_x, s_x)
        s_y = _fma(c, term.s_y, s_y)
    end
    return (SVector(a_x, a_y), SVector(u_x, u_y), SVector(s_x, s_y))
end


# Numbers of times that `_evaluate_block!` handles together. The sums for a block
# have to fit into the fastest cache of the CPU. The times left over after the last
# full block go into small blocks, so that a short list of times does not cost as
# much as a full block.
const BLOCK = 64
const SMALL_BLOCK = 8


# Sums over the sinusoids for the first `n` of the times `t`
#
# The columns 2 to 7 of `sums` are a_x, a_y, u_x, u_y, s_x, and s_y, one row for
# each time. The flags `with_a`, `with_u`, and `with_s` select which of them to
# compute. They and `n` are `Val`s, so that Julia compiles a separate loop of fixed
# length, without branches, for each combination.
function _evaluate_block!(
    sums::Matrix{Float64},
    t::Vector{Float64},
    terms::Vector{SinusoidTerm},
    ::Val{n},
    ::Val{with_a},
    ::Val{with_u},
    ::Val{with_s}
) where {n,with_a,with_u,with_s}
    fill!(sums, 0.0)
    @inbounds for term in terms
        # `ivdep`: the arrays do not overlap, so the rows are independent
        @simd ivdep for i = 1:n
            s, c = _sincos(term.nu, t[i], term.theta)
            if with_a
                sums[i, 2] = _fma(c, term.a_x, sums[i, 2])
                sums[i, 3] = _fma(c, term.a_y, sums[i, 3])
            end
            if with_u
                sums[i, 4] = _fma(s, term.u_x, sums[i, 4])
                sums[i, 5] = _fma(s, term.u_y, sums[i, 5])
            end
            if with_s
                sums[i, 6] = _fma(c, term.s_x, sums[i, 6])
                sums[i, 7] = _fma(c, term.s_y, sums[i, 7])
            end
        end
    end
    return nothing
end


# Evaluate the blocks of `BLOCK` times with the numbers `blocks`, on one thread
function _evaluate_blocks!(a, u, s, terms, tlist, blocks)
    t = zeros(BLOCK)
    # The columns 1 and 8 are not used. They keep the sums of different threads
    # apart in memory. Otherwise, the threads would slow each other down by writing
    # to the same cache line (false sharing).
    sums = zeros(BLOCK, 8)
    with_a, with_u, with_s = Val(!isnothing(a)), Val(!isnothing(u)), Val(!isnothing(s))
    n = (first(blocks) - 1) * BLOCK  # number of times before the current block
    n_end = min(last(blocks) * BLOCK, length(tlist))
    while n < n_end
        is_full = n_end - n >= BLOCK
        # In the last small block, the rows after the last time are not used
        times = (n+1):min(n+(is_full ? BLOCK : SMALL_BLOCK), n_end)
        for (i, j) in enumerate(times)
            t[i] = tlist[j]
        end
        if is_full
            _evaluate_block!(sums, t, terms, Val(BLOCK), with_a, with_u, with_s)
        else
            _evaluate_block!(sums, t, terms, Val(SMALL_BLOCK), with_a, with_u, with_s)
        end
        _store!(a, sums, 2, times)
        _store!(u, sums, 4, times)
        _store!(s, sums, 6, times)
        n = last(times)
    end
    return nothing
end


# Copy the columns `j` and `j + 1` of `sums` to the columns `times` of `X`
_store!(::Nothing, sums, j, times) = nothing

function _store!(X, sums, j, times)
    for (i, n) in enumerate(times)
        @inbounds X[1, n] = sums[i, j]
        @inbounds X[2, n] = sums[i, j+1]
    end
    return nothing
end
