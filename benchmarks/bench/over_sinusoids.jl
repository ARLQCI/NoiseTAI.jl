# SIMD over the sinusoids (time outside), in three ways. Usage: julia --project=env_X over_sinusoids.jl X
include("common.jl")
which = ARGS[1]
M = 8192; N = 400
r = fortran_like(M); rt = typical(M); dt = 1e-4
w2(x) = 2π * x
# angular frequency, phase, and the six amplitudes of each sinusoid
soa(r) = [ [w2.(r.sinusoids.f), phases(r)]; [ [getfield(T, j) for T in r.terms] for j = 3:8 ] ]
P = soa(r)
a = zeros(6, N)
report(nm, t, a) = (ref = r(0.0123); @printf("%-46s %.3f ns   dev from r(t): %.1e\n", nm, 1e9t/M/N, maximum(abs, a[1:2, 124] .- ref[1]) / maximum(abs, ref[1])))

include("oversin_$which.jl")
