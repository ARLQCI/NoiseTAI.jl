include("common.jl"); include("../proto/kernels.jl")
using .Kernels
mkterms(r) = Kernels.make_terms(r.sinusoids.f, phases(r), r.A, r.sinusoids.n_x, r.sinusoids.n_y)
function main()
    println("cpu ", Sys.CPU_NAME, " B=", Kernels.B)
    for (name, mk) in (("fortran-like", fortran_like), ("typical", typical)),
        (M, N) in ((2000, 2^15), (50, 2^20), (5000, 24_000), (20_000, 24_000), (50_000, 2_000))
        r = mk(M); T = mkterms(r); dt = name == "typical" ? 0.6 / N : 1e-4
        t = (0:N-1) .* dt
        a = zeros(2, N); u = zeros(2, N); s = zeros(2, N)
        kw = (; reps = 3, total = 0.5)
        t1 = tmin(() -> Kernels.evaluate_times!(a, u, s, T, t); kw...)
        t2 = tmin(() -> Kernels.evaluate_times!(a, nothing, nothing, T, t); kw...)
        ts = tmin(() -> sum(Kernels.kinematics(T, t[i])[1][1] for i = 1:200); kw...)
        tb = tmin(() -> sum(r(t[i])[1][1] for i = 1:200); kw...)
        ok = all(Kernels.kinematics(T, t[i]) == (a[:, i], u[:, i], s[:, i]) for i = 1:37:N)
        @printf("%-13s M=%-6d N=%-8d a,u,s: %6.3f ns  a only: %6.3f ns | scalar r(t): new %6.3f ns, current %6.3f ns | bitwise r(t): %s\n",
            name, M, N, 1e9t1/M/N, 1e9t2/M/N, 1e9ts/M/200, 1e9tb/M/200, ok)
    end
end
main()
