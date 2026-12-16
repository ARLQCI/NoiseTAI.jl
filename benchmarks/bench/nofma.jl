using NoiseTAI, Printf
include("tmin.jl")
r = NoiseRealization(1, f -> 1.0, Band(0.01, 1e4, 1000)); tl = (0:1023) .* 2.5e-5
t = tmin(() -> evaluate(r, tl); reps = 2, total = 0.2)
@printf("%-10s -C %-8s JULIA_CPU_TARGET=%-30s evaluate: %7.2f ns/(M N)\n", isdefined(NoiseTAI, :NufftPlan) ? "proposed" : "current", unsafe_string(Base.JLOptions().cpu_target), get(ENV, "JULIA_CPU_TARGET", "unset"), 1e9t/1000/1024)
