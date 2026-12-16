# Error of the current kernel, the proposed kernel, and libm/Fortran formula against BigFloat
include("common.jl"); include("../proto/direct.jl")
using Random
setprecision(BigFloat, 320)
function exact(r, t)
    T = big(t); tp = 2 * big(π); x = zeros(BigFloat, 6)
    for k in eachindex(r.A)
        w = tp * big(r.sinusoids.f[k]); s, c = sincos(w * T + big(phases(r)[k]))
        for (j, n) in ((1, r.sinusoids.n_x[k]), (2, r.sinusoids.n_y[k]))
            A = big(r.A[k]) * n
            x[j] += A * c; x[2+j] += A / w * s; x[4+j] -= A / w^2 * c
        end
    end
    return x
end
flat(v) = [v[1]...; v[2]...; v[3]...]
function main()
    # the elementary function alone
    rng = Xoshiro(1); ms = mc = 0.0
    for _ = 1:200_000
        ν = 4 * exp10(6rand(rng) - 2); t = exp10(8rand(rng) - 4); θ = 4rand(rng) - 2
        s, c = Direct.sincos_quarter(ν, t, θ)
        S, C = setprecision(() -> sincos(big(π) / 2 * (big(ν) * t + θ)), BigFloat, 160)
        ms = max(ms, abs(Float64(s - S))); mc = max(mc, abs(Float64(c - C)))
    end
    @printf("sincos_quarter, 2e5 random arguments, f in 1e-2..1e4 Hz, t in 1e-4..1e4 s: max abs error sin %.2e, cos %.2e\n", ms, mc)
    for (name, mk) in (("fortran-like", fortran_like), ("typical", typical))
        r = mk(2000); T = Direct.make_terms(r)
        nrm = [sqrt(sum(abs2, r.A) / 2); sqrt(sum(abs2, r.A ./ (2π .* r.sinusoids.f)) / 2); sqrt(sum(abs2, r.A ./ (2π .* r.sinusoids.f) .^ 2) / 2)]
        for t0 in (0.1, 1.0, 10.0, 100.0, 1e4)
            e1 = zeros(3); e2 = zeros(3)
            for i = 1:12
                t = t0 * (1 + 0.01 * rand(rng)); X = exact(r, t)
                d1 = abs.(Float64.(flat(r(t)) .- X)); d2 = abs.(Float64.(flat(Direct._kinematics(T, t)) .- X))
                for j = 1:3
                    e1[j] = max(e1[j], maximum(d1[2j-1:2j]) / nrm[j]); e2[j] = max(e2[j], maximum(d2[2j-1:2j]) / nrm[j])
                end
            end
            @printf("%-13s t≈%-7g max error/rms  a,u,s   current: %.1e %.1e %.1e   proposed: %.1e %.1e %.1e\n", name, t0, e1..., e2...)
        end
    end
    # cost of the current kernel at large ω t (Payne-Hanek branch of Base.sincos)
    r = typical(2000); T = Direct.make_terms(r)
    for t0 in (0.5, 10.0, 100.0, 1000.0)
        tl = collect(range(t0, 1.01t0; length = 500)); a = zeros(2, 500)
        t1 = tmin(() -> evaluate!(a, nothing, nothing, r, tl)); t2 = tmin(() -> Direct.evaluate!(a, nothing, nothing, T, tl))
        @printf("typical band, t≈%-6g s: a only: current %.2f ns, proposed %.2f ns\n", t0, 1e9t1/1e6, 1e9t2/1e6)
    end
end
main()
