# Uniform grids, cost still O(M N): phasor recursion with periodic reset, and the
# equivalent matrix product (angle addition, no error growth) through BLAS.
module Recursion
using SIMD, LinearAlgebra
using ..Direct: SinusoidTerm, sincos_quarter

const L = 8
# One exact phasor per lane every R steps (R a multiple of 8); in between z <- z e^{iω 8 dt}
function evaluate!(a, u, s, terms::Vector{SinusoidTerm}, tl::AbstractRange, ::Val{R}) where R
    N = length(tl); dt = Float64(step(tl))
    six(::Nothing) = false; six(_) = true
    _rec!(a, u, s, terms, tl, N, dt, Val(R), Val(!isnothing(u) || !isnothing(s)))
end
function _rec!(a, u, s, terms, tl, N, dt, ::Val{R}, ::Val{SIX}) where {R,SIX}
    x = zeros(R, 6); V = Vec{L,Float64}; tb = zeros(L); zc = zeros(L); zs = zeros(L)
    rot = [sincos_quarter(T.nu, L * dt, 0.0) for T in terms]
    for i0 = 0:R:N-1
        fill!(x, 0.0)
        for l = 1:L; tb[l] = tl[1] + (i0 + l - 1) * dt; end
        @inbounds for (k, T) in enumerate(terms)
            @simd ivdep for l = 1:L; zs[l], zc[l] = sincos_quarter(T.nu, tb[l], T.theta); end
            C = vload(V, zc, 1); S = vload(V, zs, 1); (rs, rc) = rot[k]
            for i = 1:L:R
                add(j, v, w) = vstore(fma(v, V(w), vload(V, pointer(x, i + (j - 1) * R))), pointer(x, i + (j - 1) * R))
                add(1, C, T.a_x); add(2, C, T.a_y)
                if SIX; add(3, S, T.u_x); add(4, S, T.u_y); add(5, C, T.s_x); add(6, C, T.s_y); end
                C, S = fma(C, V(rc), -(S * rs)), fma(S, V(rc), C * rs)
            end
        end
        n = min(R, N - i0)
        for i = 1:n
            a[1, i0+i] = x[i, 1]; a[2, i0+i] = x[i, 2]
            if SIX; u[1, i0+i] = x[i, 3]; u[2, i0+i] = x[i, 4]; s[1, i0+i] = x[i, 5]; s[2, i0+i] = x[i, 6]; end
        end
    end
end

# t = T_j + τ_l: Σ_k [A_k e^{iω_k T_j}] e^{iω_k τ_l} is a product of a (6J × 2M) and a (2M × Q) matrix
function evaluate_gemm!(a, u, s, terms::Vector{SinusoidTerm}, tl::AbstractRange; Q = 64, chunk = 1024)
    N = length(tl); dt = Float64(step(tl)); J = cld(N, Q); six = !isnothing(u)
    nc = six ? 6 : 2
    Y = zeros(nc * J, Q); P = zeros(nc * J, 2chunk); E = zeros(2chunk, Q); M = length(terms)
    for k0 = 0:chunk:M-1
        m = min(chunk, M - k0)
        for q = 1:Q
            τ = (q - 1) * dt
            @inbounds @simd ivdep for k = 1:m
                sn, cs = sincos_quarter(terms[k0+k].nu, τ, 0.0); E[k, q] = cs; E[chunk+k, q] = sn
            end
        end
        for k = 1:m
            T = terms[k0+k]
            @inbounds @simd ivdep for j = 1:J
                sn, cs = sincos_quarter(T.nu, (j - 1) * Q * dt + tl[1], T.theta); b = nc * (j - 1)
                P[b+1, k] = cs * T.a_x; P[b+1, chunk+k] = -sn * T.a_x
                P[b+2, k] = cs * T.a_y; P[b+2, chunk+k] = -sn * T.a_y
                if six
                    P[b+3, k] = sn * T.u_x; P[b+3, chunk+k] = cs * T.u_x
                    P[b+4, k] = sn * T.u_y; P[b+4, chunk+k] = cs * T.u_y
                    P[b+5, k] = cs * T.s_x; P[b+5, chunk+k] = -sn * T.s_x
                    P[b+6, k] = cs * T.s_y; P[b+6, chunk+k] = -sn * T.s_y
                end
            end
        end
        for k = m+1:chunk; P[:, k] .= 0; P[:, chunk+k] .= 0; end
        mul!(Y, P, E, 1.0, 1.0)
    end
    for i = 1:N
        j, q = fldmd1(i, Q); b = nc * (j - 1)
        a[1, i] = Y[b+1, q]; a[2, i] = Y[b+2, q]
        if six; u[1, i] = Y[b+3, q]; u[2, i] = Y[b+4, q]; s[1, i] = Y[b+5, q]; s[2, i] = Y[b+6, q]; end
    end
end
fldmd1(i, Q) = (div(i - 1, Q) + 1, mod(i - 1, Q) + 1)
end
