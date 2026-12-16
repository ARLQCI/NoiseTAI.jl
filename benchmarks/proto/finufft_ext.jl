# FINUFFT: type 1 (uniform grid) and type 3 (any times), all requested outputs in one batch
module Fin
using FINUFFT
using ..Direct: SinusoidTerm, sincos_quarter

function coefs(terms, t_c, want)   # M × n_out: Re Σ_k C_k e^{iω_k (t - t_c)}
    C = Matrix{ComplexF64}(undef, length(terms), 2 * count(want)); o = 0
    for (q, (w, jx, jy)) in enumerate(zip(want, (3, 5, 7), (4, 6, 8)))
        w || continue
        @inbounds for (k, T) in enumerate(terms)
            s, c = sincos_quarter(T.nu, t_c, T.theta); z = q == 2 ? complex(s, -c) : complex(c, s)
            C[k, o+1] = z * getfield(T, jx); C[k, o+2] = z * getfield(T, jy)
        end
        o += 2
    end
    return C
end
function scatter!(outs, F)
    o = 0
    for X in outs
        isnothing(X) && continue
        @inbounds for i in axes(X, 2); X[1, i] = real(F[i, o+1]); X[2, i] = real(F[i, o+2]); end
        o += 2
    end
end
function evaluate!(a, u, s, terms, t::AbstractRange; tol = 1e-12, nthreads = 1, kw...)
    N = length(t); dt = Float64(step(t)); t_c = Float64(t[N÷2+1])
    C = coefs(terms, t_c, .!isnothing.((a, u, s)))
    x = map(terms) do T   # 2π frac(f dt), reduced exactly
        q = 0.25 * T.nu; p = q * dt; e = fma(q, dt, -p); 2π * ((p - round(p)) + e)
    end
    F = nufft1d1(x, C, 1, tol, N; nthreads, kw...)
    scatter!((a, u, s), reshape(F, N, :))
end
function evaluate_any!(a, u, s, terms, t::AbstractVector; tol = 1e-12, nthreads = 1, kw...)
    t_c = (Float64(first(t)) + Float64(last(t))) / 2
    C = coefs(terms, t_c, .!isnothing.((a, u, s)))
    x = [(π / 2) * T.nu for T in terms]
    F = nufft1d3(x, C, 1, tol, Float64.(t) .- t_c; nthreads, kw...)
    scatter!((a, u, s), reshape(F, length(t), :))
end
end
