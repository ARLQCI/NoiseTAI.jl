include("common.jl")
println("Julia ", VERSION, ", threads = ", Threads.nthreads(), ", cpu = ", Sys.CPU_NAME)
function main()
    for (name, mk) in (("fortran-like", fortran_like), ("typical", typical)),
        (M, N) in ((2000, 2^15), (50, 2^20), (500, 24_000), (5000, 24_000), (20_000, 24_000), (50_000, 2_000))

        r = mk(M); dt = name == "typical" ? 0.6 / N : 1e-4
        t = (0:N-1) .* dt; tv = collect(t)
        a = zeros(2, N); u = zeros(2, N); s = zeros(2, N)
        big = M * N > 2e8
        kw = big ? (; reps = 2, total = 0.0) : (; reps = 5, total = 1.0)
        t1 = tmin(() -> evaluate!(a, u, s, r, t); kw...)
        t2 = big ? NaN : tmin(() -> evaluate!(a, nothing, nothing, r, t); kw...)
        t3 = big ? NaN : tmin(() -> evaluate!(a, u, s, r, tv); kw...)
        @printf("%-13s M=%-6d N=%-8d a,u,s: %7.3f ns   a only: %7.3f ns   a,u,s Vector tlist: %7.3f ns  (total %.3f s)\n",
            name, M, N, 1e9t1 / (M * N), 1e9t2 / (M * N), 1e9t3 / (M * N), t1)
    end
end
main()
