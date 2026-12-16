# Thread scaling of one trace (over times) and of an ensemble (over realizations).
# Start with -t <max>; the number of tasks is limited with @spawn, so that one process covers all counts.
# Usage: julia -t<max> scaling.jl 1,2,4,...
include("common.jl"); include("../proto/direct.jl"); include("../proto/nufft_fftw.jl")
using Base.Threads
counts = parse.(Int, split(ARGS[1], ','))
"run f(i) for i in 1:n on p tasks, dynamic"
function pfor(f, n, p)
    p == 1 && return foreach(f, 1:n)
    c = Atomic{Int}(1)
    @sync for _ = 1:p
        @spawn while true
            i = atomic_add!(c, 1); i > n && break; f(i)
        end
    end
end
cur!(a, u, s, r, tl, p) = (N = length(tl); ch = 8p; pfor(ch, p) do j     # current kernel, p tasks
    for i = (div((j-1)*N, ch)+1):div(j*N, ch)
        x, y, z = _kinematics(r.terms, Float64(tl[i]))
        @inbounds (a[1,i] = x[1]; a[2,i] = x[2]; u[1,i] = y[1]; u[2,i] = y[2]; s[1,i] = z[1]; s[2,i] = z[2])
    end
end)
new!(a, u, s, T, tl, p) = (nb = cld(length(tl), Direct.BLOCK); ch = min(nb, 8p); pfor(ch, p) do j
    Direct._evaluate_blocks!(a, u, s, T, tl, (div((j-1)*nb, ch)+1):div(j*nb, ch))
end)
mats(N) = (zeros(2, N), zeros(2, N), zeros(2, N))
function table(title, f; reps = 5)
    t1 = 0.0; println(title)
    for p in counts
        t = tmin(() -> f(p); reps, total = 0.3); p == counts[1] && (t1 = t)
        @printf("   p=%-3d %10.3f ms   speedup %6.2f   efficiency %.2f\n", p, 1e3t, t1 / t, t1 / t / p * counts[1])
    end
end
println("cpu ", Sys.CPU_NAME, ", Julia ", VERSION, ", -t ", nthreads())
let M = 2000, N = 24000, r = typical(M), tl = (0:N-1) .* 2.5e-5, o = mats(N)
    table("one trace, current kernel, M=$M N=$N", p -> cur!(o..., r, tl, p); reps = 3)
end
for (M, N) in ((20_000, 24_000), (2000, 1024), (1_000_000, 1024))
    local r = typical(M); local T = Direct.make_terms(r); local tl = (0:N-1) .* 2.5e-5; local o = mats(N)
    table("one trace, proposed direct kernel, M=$M N=$N", p -> new!(o..., T, tl, p); reps = 3)
end
let M = 5000, N = 2048, nr = 64, tl = (0:N-1) .* 2.5e-5, Ts = [Direct.make_terms(typical(M; seed = j)) for j = 1:nr]
    table("ensemble of $nr, direct kernel, M=$M N=$N, over realizations", p -> pfor(j -> Direct.evaluate!(mats(N)..., Ts[j], tl), nr, p); reps = 3)
    table("same ensemble, over times inside each realization", p -> (for j = 1:nr; new!(mats(N)..., Ts[j], tl, p); end); reps = 3)
end
let M = 20000, N = 24000, nr = 64, tl = (0:N-1) .* 2.5e-5, Ts = [Direct.make_terms(typical(M; seed = j)) for j = 1:nr]
    plans = [NufftFFTW.Plan(N; tol = 1e-14) for _ = 1:nr]
    table("ensemble of $nr, own NUFFT, M=$M N=$N, over realizations (arrays allocated inside)", p -> pfor(j -> NufftFFTW.evaluate!(mats(N)..., Ts[j], tl; plan = plans[j]), nr, p); reps = 3)
    outs = [mats(N) for _ = 1:nr]
    table("same, arrays preallocated", p -> pfor(j -> NufftFFTW.evaluate!(outs[j]..., Ts[j], tl; plan = plans[j]), nr, p); reps = 3)
end
println("small traces: serial vs use_threads=true (", nthreads(), " threads), proposed direct kernel")
for M in (10, 100, 1000, 10000), N in (64, 256, 1024, 4096)
    local T = Direct.make_terms(typical(M)); local tl = (0:N-1) .* 2.5e-5; local o = mats(N)
    t1 = tmin(() -> Direct.evaluate!(o..., T, tl); total = 0.05); t2 = tmin(() -> Direct.evaluate!(o..., T, tl; use_threads = true); total = 0.05)
    @printf("   M=%-6d N=%-5d serial %9.1f µs   threaded %9.1f µs\n", M, N, 1e6t1, 1e6t2)
end
