# ensemble_psd and nesting, for the package in the active environment (env_base: current, env_prop: proposed)
using NoiseTAI, Printf
include("tmin.jl")
function tforeach(f, v)
    Threads.@threads for x in v
        f(x)
    end
end
const new = isdefined(NoiseTAI, :NufftPlan)
M, N, nr = parse.(Int, ARGS[1:3]); tl = (0:N-1) .* 2.5e-5
rs = [NoiseRealization(j, f -> 1.0, Band(0.01, 1e4, M)) for j = 1:nr]
run(nm, f) = (GC.gc(); t = tmin(f; reps = 2, total = 0.0); al = @allocated f(); @printf("%-9s -t%-3d %-46s %10.2f ms  %8.1f MB\n", new ? "proposed" : "current", Threads.nthreads(), nm, 1e3t, al / 2^20))
kw = (; f_min = 50, f_max = 1e4)
if new
    for m in (:direct, :nufft), th in (false, true)
        run("ensemble_psd $m use_threads=$th", () -> ensemble_psd(rs, tl; kw..., method = m, use_threads = th))
    end
    e1 = ensemble_psd(rs, tl; kw...); e2 = ensemble_psd(rs, tl; kw..., use_threads = true); e3 = ensemble_psd(rs, tl; kw..., method = :nufft)
    println("threads bitwise equal: ", e1.S_xx == e2.S_xx && e1.P_xy == e2.P_xy, ";  nufft vs direct S_xx: ", maximum(abs.(e3.S_xx ./ e1.S_xx .- 1)))
    for (o, i) in ((false, false), (true, false), (false, true), (true, true))
        work(r) = (evaluate(r, tl; use_threads = i); nothing)
        run("user loop over realizations: outer=$o inner=$i", () -> o ? tforeach(work, rs) : foreach(work, rs))
    end
else
    run("ensemble_psd", () -> ensemble_psd(rs, tl; kw...))
    for o in (false, true)
        run("user loop over realizations: outer=$o inner=always", () -> o ? tforeach(r -> evaluate(r, tl), rs) : foreach(r -> evaluate(r, tl), rs))
    end
end
