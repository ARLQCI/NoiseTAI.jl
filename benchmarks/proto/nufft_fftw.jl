# Type-1 NUFFT for uniform time grids using only FFTW.jl (already a dependency).
# g_c(n) = Re Σ_k C[c,k] exp(2πi ν_k n),  n = -(N÷2) ... N-1-(N÷2), real outputs through a
# complex-to-real FFT on a 2x oversampled grid ("exponential of semicircle" kernel).
module NufftFFTW
using FFTW
using ..Direct: Direct, SinusoidTerm, sincos_quarter

# Gauss-Legendre nodes and weights on [-1, 1] (Newton iteration)
function gauss_legendre(n)
    x = zeros(n); w = zeros(n)
    for i = 1:n
        z = cos(π * (i - 0.25) / (n + 0.5)); dp = 0.0
        for _ = 1:100
            p0, p1 = 1.0, z
            for k = 2:n; p0, p1 = p1, ((2k - 1) * z * p1 - (k - 1) * p0) / k; end
            dp = n * (z * p1 - p0) / (z^2 - 1); dz = p1 / dp; z -= dz
            abs(dz) < 1e-15 && break
        end
        x[i] = z; w[i] = 2 / ((1 - z^2) * dp^2)
    end
    return x, w
end

struct Plan{P}
    N::Int; nf::Int; W::Int; beta::Float64
    decon::Vector{Float64}           # 1/φ̂(n), n = -(N÷2):N-1-(N÷2)
    H::Vector{ComplexF64}; g::Vector{Float64}; fft::P
end

function Plan(N; tol = 1e-12)
    W = clamp(ceil(Int, log10(1 / tol)) + 2, 4, 16); β = 2.30 * W
    nf = nextprod((2, 3, 5), max(2N, 2W + 2)); isodd(nf) && (nf = nextprod((2, 3, 5), nf + 1)); isodd(nf) && (nf *= 2)
    # 1/φ̂(n) with φ̂(n) = (W/2) ∫ φ(z) cos(2π n z W/(2 nf)) dz; integrand and φ̂ are even
    z, w = gauss_legendre(4W + 20)
    half = zeros(N ÷ 2 + 1)                  # φ̂(0:N÷2)
    for i in eachindex(z)
        z[i] > 0 || continue
        c = W * w[i] * exp(β * (sqrt(1 - z[i]^2) - 1)); ν = 2W * z[i] / nf  # quarter turns
        @inbounds @simd ivdep for n in eachindex(half)
            half[n] += c * last(sincos_quarter(ν, Float64(n - 1), 0.0))
        end
    end
    decon = [1 / half[abs(n)+1] for n = -(N ÷ 2):(N-1-N÷2)]
    H = zeros(ComplexF64, nf ÷ 2 + 1); g = zeros(nf)
    return Plan(N, nf, W, β, decon, H, g, plan_brfft(H, nf; num_threads = 1))   # FFTW.ESTIMATE, 1 thread
end

# spread c e^{iθ} at frequency ν (cycles per sample, in [-1/2, 1/2]) onto the Hermitian half grid
function spread!(H, ν, cr, ci, nf, ::Val{W}, β) where W
    x = (ν < 0 ? ν + 1 : ν) * nf            # in [0, nf]
    l0 = ceil(Int, x - W / 2); h = nf ÷ 2
    ker = ntuple(q -> (z = (l0 + q - 1 - x) * (2 / W); exp(β * (sqrt(max(0.0, 1 - z * z)) - 1))), Val(W))
    @inbounds for q = 1:W
        l = l0 + q - 1
        l = l < 0 ? l + nf : l >= nf ? l - nf : l
        v = 0.5 * ker[q]
        # H_l = (b_l + conj b_{-l})/2 for l = 0..nf/2
        l <= h && (H[l+1] += complex(v * cr, v * ci))
        m = l == 0 ? 0 : nf - l
        m <= h && (H[m+1] += complex(v * cr, -v * ci))
    end
end

# output j (1: a, 3: u, 5: s; components j, j+1)
function transform!(p::Plan, out, terms::Vector{SinusoidTerm}, j, t_c, dt)
    for comp = 0:1
        fill!(p.H, 0.0)
        spread_all!(p.H, terms, Val(j + comp), t_c, dt, p.nf, Val(p.W), p.beta)
        FFTW.mul!(p.g, p.fft, p.H)
        n0 = p.N ÷ 2
        @inbounds for i = 1:p.N
            n = i - 1 - n0
            out[comp+1, i] = p.g[(n < 0 ? n + p.nf : n)+1] * p.decon[i]
        end
    end
end
function spread_all!(H, terms, ::Val{J}, t_c, dt, nf, vW, β) where J
    @inbounds for T in terms
        A = J == 1 ? T.a_x : J == 2 ? T.a_y : J == 3 ? T.u_x : J == 4 ? T.u_y : J == 5 ? T.s_x : T.s_y
        s, c = sincos_quarter(T.nu, t_c, T.theta)
        # cycles per sample, reduced exactly: f dt = ν dt / 4
        q = 0.25 * T.nu; pr = q * dt; e = fma(q, dt, -pr); x = (pr - round(pr)) + e
        # Re(A e^{iθ}) = A cos θ;  A sin θ = Re(-i A e^{iθ})
        J in (3, 4) ? spread!(H, x, A * s, -A * c, nf, vW, β) : spread!(H, x, A * c, A * s, nf, vW, β)
    end
end

function evaluate!(a, u, s, terms::Vector{SinusoidTerm}, t::AbstractRange; tol = 1e-12, plan = Plan(length(t); tol))
    t_c = Float64(t[length(t)÷2+1]); dt = Float64(step(t))
    isnothing(a) || transform!(plan, a, terms, 1, t_c, dt)
    isnothing(u) || transform!(plan, u, terms, 3, t_c, dt)
    isnothing(s) || transform!(plan, s, terms, 5, t_c, dt)
    return nothing
end
end # module
