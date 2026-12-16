# Candidates for uniform grids, one thread. Errors relative to the rms of each output, against
# the Direct kernel (itself within 1e-14 of BigFloat, see accuracy_direct.jl)
include("common.jl"); include("../proto/direct.jl"); include("../proto/nufft_fftw.jl"); include("../proto/recursion.jl"); include("../proto/finufft_ext.jl")
using LinearAlgebra, FFTW, Random; BLAS.set_num_threads(1)
function err(o, o0)
    map(o, o0) do X, Y; isnothing(X) ? NaN : maximum(abs, X .- Y) / sqrt(sum(abs2, Y) / size(Y, 2)); end
end
function case(name, r, t)
    M = length(r.A); N = length(t); T = Direct.make_terms(r)
    Z() = zeros(2, N); o0 = (Z(), Z(), Z()); o = (Z(), Z(), Z())
    td = tmin(() -> Direct.evaluate!(o0..., T, t); reps = 2, total = 0.2)
    ta = tmin(() -> Direct.evaluate!(o0[1], nothing, nothing, T, t); reps = 2, total = 0.2)
    @printf("\n%s: M=%d N=%d dt=%g t0=%g\n  %-34s six %10.3f ms (%6.3f ns)  a only %10.3f ms\n", name, M, N, step(t), t[1], "Direct (reference)", 1e3td, 1e9td/M/N, 1e3ta)
    run(nm, f!) = try
        t6 = tmin(() -> f!(o...); reps = 3, total = 0.3); e = err(o, o0)
        t2 = tmin(() -> f!(o[1], nothing, nothing); reps = 3, total = 0.3)
        @printf("  %-34s six %10.3f ms (%6.3f ns)  a only %10.3f ms   err a,u,s %.0e %.0e %.0e\n", nm, 1e3t6, 1e9t6/M/N, 1e3t2, e...)
    catch ex
        println("  ", rpad(nm, 34), " FAILED: ", first(sprint(showerror, ex), 120))
    end
    if M * N <= 5e8
        run("recursion, reset every 64", (a,u,s) -> Recursion.evaluate!(a,u,s,T,t,Val(64)))
        run("recursion, reset every 512", (a,u,s) -> Recursion.evaluate!(a,u,s,T,t,Val(512)))
        run("recursion, reset every 8192", (a,u,s) -> Recursion.evaluate!(a,u,s,T,t,Val(8192)))
        run("BLAS gemm, 64 offsets", (a,u,s) -> Recursion.evaluate_gemm!(a,u,s,T,t))
    end
    for tol in (1e-6, 1e-9, 1e-12)
        run("FINUFFT type 1, tol=$tol", (a,u,s) -> Fin.evaluate!(a,u,s,T,t; tol))
    end
    for tol in (1e-9, 1e-12, 1e-14)
        p = NufftFFTW.Plan(N; tol)
        run("own NUFFT (FFTW), tol=$tol", (a,u,s) -> NufftFFTW.evaluate!(a,u,s,T,t; plan = p))
    end
    tp = tmin(() -> NufftFFTW.Plan(N); reps = 3, total = 0.1); @printf("  own NUFFT plan: %.3f ms\n", 1e3tp)
    tv = collect(t)
    run("FINUFFT type 3 (any times), 1e-12", (a,u,s) -> Fin.evaluate_any!(a,u,s,T,tv; tol = 1e-12))
end
case("warmup", fortran_like(100), (0:999) .* 1e-4)
case("fortran-like", fortran_like(5000), (0:23999) .* 1e-4)
case("fortran-like", fortran_like(50), (0:2^20-1) .* 1e-4)
case("typical, f_Nyq=20 kHz", typical(5000), (0:23999) .* 2.5e-5)
case("typical, aliased f_Nyq=2 kHz, t0=100 s", typical(5000), 100 .+ (0:23999) .* 2.5e-4)
case("typical", typical(20000), (0:23999) .* 2.5e-5)
