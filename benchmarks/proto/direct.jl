# Recommended direct-sum kernel: no dependencies, SIMD over a block of times,
# bitwise equal to r(t). (The tuned version of kernels.jl.)
module Direct
using StaticArrays: SVector

const MAGIC = 6755399441055744.0  # 1.5 * 2^52: adding it rounds to the nearest integer

# minimax coefficients of sinpi_kernel and cospi_kernel in Base.Math, scaled by powers
# of two from units of half a turn to units of a quarter turn
const SIN_COEFS = ntuple(i -> ldexp((3.141592653589793, -5.16771278004997, 2.5501640398773415,
    -0.5992645293202981, 0.08214588658006512, -7.370429884921779e-3, 4.662827319453555e-4,
    -2.1717412523382308e-5)[i], 1 - 2i), 8)
const COS_COEFS = ntuple(i -> ldexp((1.0, -4.934802200544679, 4.058712126416765,
    -1.3352627688537357, 0.23533063027900392, -0.025806887811869204, 1.9294917136379183e-3,
    -1.0368935675474665e-4)[i], 2 - 2i), 8)

@inline _horner(y, c::NTuple{8,Float64}) = fma(y, fma(y, fma(y, fma(y, fma(y, fma(y,
    fma(y, c[8], c[7]), c[6]), c[5]), c[4]), c[3]), c[2]), c[1])

# (sin, cos) of 2π(f t) + φ, for ν = 4f and θ = φ/(π/2) in [-2, 2), |4 f t| < 2^51.
# Branch-free, and only correctly rounded operations (+, *, fma, bit operations), so that
# the result has the same bits for any SIMD width on any CPU.
@inline function sincos_quarter(ν::Float64, t::Float64, θ::Float64)
    p = ν * t
    e = fma(ν, t, -p)               # ν t = p + e exactly
    m = (p + θ) + MAGIC
    x = ((p - (m - MAGIC)) + θ) + e # in quarter turns, |x| ≤ 1/2; the first difference is exact
    j = reinterpret(Int64, m)       # the last two bits are the quadrant
    y = x * x
    s₀ = x * _horner(y, SIN_COEFS)
    c₀ = _horner(y, COS_COEFS)
    swap = (j & 1) != 0
    s = ifelse(swap, c₀, s₀)
    c = ifelse(swap, s₀, c₀)
    s = reinterpret(Float64, reinterpret(Int64, s) ⊻ ((j & 2) << 62))
    c = reinterpret(Float64, reinterpret(Int64, c) ⊻ (((j + 1) & 2) << 62))
    return s, c
end

struct SinusoidTerm
    nu::Float64     # 4f, angular frequency in quarter turns per second
    theta::Float64  # phase in quarter turns, in [-2, 2)
    a_x::Float64; a_y::Float64; u_x::Float64; u_y::Float64; s_x::Float64; s_y::Float64
end

function make_terms(f, φ, A, n_x, n_y)
    return map(f, φ, A, n_x, n_y) do f, φ, A, nx, ny
        ω = 2π * f; ax = A * nx; ay = A * ny
        θ = φ / (π / 2)
        SinusoidTerm(4f, θ >= 2 ? θ - 4 : θ, ax, ay, ax / ω, ay / ω, -ax / ω^2, -ay / ω^2)
    end
end
make_terms(r) = make_terms(r.sinusoids.f, r.sinusoids.phi, r.A, r.sinusoids.n_x, r.sinusoids.n_y)

@inline function _kinematics(terms::Vector{SinusoidTerm}, t::Float64)
    a_x = a_y = u_x = u_y = s_x = s_y = 0.0
    @inbounds for T in terms
        s, c = sincos_quarter(T.nu, t, T.theta)
        a_x = fma(c, T.a_x, a_x); a_y = fma(c, T.a_y, a_y)
        u_x = fma(s, T.u_x, u_x); u_y = fma(s, T.u_y, u_y)
        s_x = fma(c, T.s_x, s_x); s_y = fma(c, T.s_y, s_y)
    end
    return (SVector(a_x, a_y), SVector(u_x, u_y), SVector(s_x, s_y))
end

const BLOCK = 64  # times per block

@inline _add!(x, i, j, c, v_x, v_y) =
    (@inbounds x[i, j] = fma(c, v_x, x[i, j]); @inbounds x[i, j+1] = fma(c, v_y, x[i, j+1]); nothing)

# Same additions in the same order as `_kinematics`, for BLOCK times at once
function _block!(x::Matrix{Float64}, t::Vector{Float64}, terms, ::Val{A}, ::Val{U}, ::Val{S}) where {A,U,S}
    fill!(x, 0.0)
    @inbounds for T in terms
        @simd ivdep for i = 1:BLOCK
            s, c = sincos_quarter(T.nu, t[i], T.theta)
            A && _add!(x, i, 2, c, T.a_x, T.a_y)
            U && _add!(x, i, 4, s, T.u_x, T.u_y)
            S && _add!(x, i, 6, c, T.s_x, T.s_y)
        end
    end
end

_store!(::Nothing, x, j, i₀, n) = nothing
_store!(X, x, j, i₀, n) =
    @inbounds for i = 1:n; X[1, i₀+i] = x[i, j]; X[2, i₀+i] = x[i, j+1]; end

# blocks b of the time list, with one pair of buffers
function _evaluate_blocks!(a, u, s, terms, tlist, blocks)
    # The unused first and last columns keep the accumulators of different threads on
    # separate cache lines (false sharing costs up to 40% of the speed otherwise)
    x = zeros(BLOCK, 8); t = zeros(BLOCK)
    N = length(tlist)
    for b in blocks
        i₀ = (b - 1) * BLOCK; n = min(BLOCK, N - i₀)
        for i = 1:n; t[i] = tlist[i₀+i]; end
        _block!(x, t, terms, Val(!isnothing(a)), Val(!isnothing(u)), Val(!isnothing(s)))
        _store!(a, x, 2, i₀, n); _store!(u, x, 4, i₀, n); _store!(s, x, 6, i₀, n)
    end
end

function evaluate!(a, u, s, terms::Vector{SinusoidTerm}, tlist; use_threads::Bool = false)
    n_blocks = cld(length(tlist), BLOCK)
    if use_threads
        # more chunks than threads, for load balance on unequal or busy cores
        n_chunks = min(n_blocks, 8 * Threads.nthreads())
        Threads.@threads for j = 1:n_chunks
            blocks = (div((j - 1) * n_blocks, n_chunks)+1):div(j * n_blocks, n_chunks)
            _evaluate_blocks!(a, u, s, terms, tlist, blocks)
        end
    else
        _evaluate_blocks!(a, u, s, terms, tlist, 1:n_blocks)
    end
    return nothing
end
end # module
