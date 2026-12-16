# Prototype kernels for the direct sum, no dependencies beyond Base.
#
# All of them use `sincos2pi`, a branch-free sincos(2π(f t + φ')) with the argument
# reduced in units of cycles, where the reduction is exact (fma). Only +, *, fma and bit
# operations are used, all correctly rounded by IEEE 754, so that the result has the same
# bits on every CPU, for any SIMD width.
module Kernels

using StaticArrays: SVector

const MAGIC = 6755399441055744.0  # 1.5 * 2^52: adding it rounds to the nearest integer

# (sin, cos)(2π(f t + φc)) for |f t| < 2^50 and φc (cycles) in [-1/2, 1/2)
@inline function sincos2pi(f::Float64, t::Float64, φc::Float64)
    f4 = 4f                         # exact: unit is the quarter turn
    p = f4 * t
    e = fma(f4, t, -p)              # f4 * t == p + e exactly
    m = fma(4.0, φc, p) + MAGIC
    j = reinterpret(Int64, m)       # low bits: the quadrant
    n = m - MAGIC
    x = 0.5 * (((p - n) + 4φc) + e) # units of half a turn, |x| <= 1/4 (p - n is exact)
    x² = x * x
    # minimax polynomials from Base.Math (sinpi_kernel, cospi_kernel)
    x⁴ = x² * x²
    r = fma(x², fma(x², fma(x², fma(x², fma(x², -2.1717412523382308e-5, 4.662827319453555e-4),
        -7.370429884921779e-3), 0.08214588658006512), -0.5992645293202981), 2.5501640398773415)
    s₀ = fma(3.141592653589793, x, x * fma(-5.16771278004997, x², fma(x⁴, r, 1.2245907532225998e-16)))
    q = x² * fma(x², fma(x², fma(x², fma(x², fma(x², -1.0368935675474665e-4, 1.9294917136379183e-3),
        -0.025806887811869204), 0.23533063027900392), -1.3352627688537357), 4.058712126416765)
    a = 4.934802200544679 * x²
    alo = fma(3.109686485461973e-16, x², fma(4.934802200544679, x², -a))
    w = 1.0 - a
    c₀ = w + fma(x², q, ((1.0 - w) - a) - alo)
    swap = (j & 1) != 0
    s = ifelse(swap, c₀, s₀)
    c = ifelse(swap, s₀, c₀)
    s = reinterpret(Float64, reinterpret(Int64, s) ⊻ ((j & 2) << 62))
    c = reinterpret(Float64, reinterpret(Int64, c) ⊻ (((j + 1) & 2) << 62))
    return s, c
end

# As SinusoidTerm, but with the frequency in Hz and the phase in cycles
struct Term
    f::Float64; phi_c::Float64
    a_x::Float64; a_y::Float64; u_x::Float64; u_y::Float64; s_x::Float64; s_y::Float64
end

function make_terms(f, φ, A, n_x, n_y)
    map(f, φ, A, n_x, n_y) do f, φ, A, nx, ny
        ω = 2π * f; ax = A * nx; ay = A * ny
        φc = φ / 2π; φc = φc >= 0.5 ? φc - 1 : φc
        Term(f, φc, ax, ay, ax / ω, ay / ω, -ax / ω^2, -ay / ω^2)
    end
end

# ---------------------------------------------------------------- A: SIMD over times
# r(t): plain sequential sum. evaluate!: the same additions in the same order, for a block
# of times at once. No reduction, hence nothing to reassociate: bitwise equal to r(t) for
# any SIMD width, block size, or number of threads.

@inline function kinematics(terms::Vector{Term}, t::Float64)
    a_x = a_y = u_x = u_y = s_x = s_y = 0.0
    @inbounds for k in eachindex(terms)
        T = terms[k]
        s, c = sincos2pi(T.f, t, T.phi_c)
        a_x = fma(c, T.a_x, a_x); a_y = fma(c, T.a_y, a_y)
        u_x = fma(s, T.u_x, u_x); u_y = fma(s, T.u_y, u_y)
        s_x = fma(c, T.s_x, s_x); s_y = fma(c, T.s_y, s_y)
    end
    return (SVector(a_x, a_y), SVector(u_x, u_y), SVector(s_x, s_y))
end

const B = 64  # times per block

struct Buffers
    t::Vector{Float64}
    x::Matrix{Float64}   # B × 6 accumulators
end
Buffers() = Buffers(zeros(B), zeros(B, 6))

@inline add!(x, j, i, v, w) = (@inbounds x[i, j] = fma(v, w, x[i, j]); nothing)

# WA, WU, WS: whether acceleration, velocity, displacement are wanted.
# The block always has full length B (the last one is padded by the caller).
function block!(x::Matrix{Float64}, tb::Vector{Float64}, terms::Vector{Term},
                ::Val{WA}, ::Val{WU}, ::Val{WS}) where {WA,WU,WS}
    @assert size(x) == (B, 6) && length(tb) == B
    fill!(x, 0.0)
    @inbounds for k in eachindex(terms)
        T = terms[k]
        @simd ivdep for i = 1:B
            s, c = sincos2pi(T.f, tb[i], T.phi_c)
            if WA; add!(x, 1, i, c, T.a_x); add!(x, 2, i, c, T.a_y); end
            if WU; add!(x, 3, i, s, T.u_x); add!(x, 4, i, s, T.u_y); end
            if WS; add!(x, 5, i, c, T.s_x); add!(x, 6, i, c, T.s_y); end
        end
    end
    return x
end

@inline store!(::Nothing, x, j, i0, n) = nothing
@inline function store!(X, x, j, i0, n)
    @inbounds for i = 1:n
        X[1, i0+i] = x[i, j]; X[2, i0+i] = x[i, j+1]
    end
end

function do_block!(a, u, s, terms, tlist, b, buf)
    N = length(tlist)
    i0 = (b - 1) * B
    n = min(B, N - i0)
    @inbounds for i = 1:B
        buf.t[i] = i <= n ? Float64(tlist[i0+i]) : 0.0
    end
    block!(buf.x, buf.t, terms, Val(!isnothing(a)), Val(!isnothing(u)), Val(!isnothing(s)))
    store!(a, buf.x, 1, i0, n); store!(u, buf.x, 3, i0, n); store!(s, buf.x, 5, i0, n)
    return nothing
end

function evaluate_times!(a, u, s, terms::Vector{Term}, tlist; threaded::Bool = false)
    n_blocks = cld(length(tlist), B)
    if threaded && n_blocks > 1 && Threads.nthreads() > 1
        Threads.@threads for b = 1:n_blocks
            do_block!(a, u, s, terms, tlist, b, Buffers())
        end
    else
        buf = Buffers()
        for b = 1:n_blocks
            do_block!(a, u, s, terms, tlist, b, buf)
        end
    end
    return nothing
end

# ---------------------------------------------------------------- B: 8 fixed lanes over sinusoids
# The sum is defined as 8 partial sums (k mod 8), combined in a fixed order. This also
# makes r(t) fast. Results do not depend on the SIMD width, but the definition has
# the number of lanes built in. Structure of arrays, padded with zero amplitudes.

const L = 8
struct Lanes
    M::Int                 # padded to a multiple of L
    p::Matrix{Float64}     # M × 8: f, phi_c, a_x, a_y, u_x, u_y, s_x, s_y
end
function Lanes(terms::Vector{Term})
    M = L * cld(length(terms), L)
    p = zeros(M, 8)
    for (k, T) in enumerate(terms), j = 1:8
        p[k, j] = getfield(T, j)
    end
    return Lanes(M, p)
end

const V8 = NTuple{L,Float64}
end # module
