# Fingerprint of traces, to compare machines bit by bit
using NoiseTAI, SHA
fp(x) = bytes2hex(sha256(reinterpret(UInt8, vec(x))))[1:16]
new = isdefined(NoiseTAI, :NufftPlan)
r = NoiseRealization(1, f -> f^2 / (1 + (f / 10)^4), Band(0.01, 1e4, 2000)); tl = (0:4095) .* 2.5e-4
println(Sys.ARCH, " ", Sys.CPU_NAME, " target=", unsafe_string(Base.JLOptions().cpu_target), new ? " proposed" : " current")
println("  draw f ", fp(r.sinusoids.f), "  φ ", fp(phases(r)), "  n ", fp(r.sinusoids.n_x), "  A ", fp(r.A))
println("  evaluate        ", map(fp, values(evaluate(r, tl))))
# inputs that need no transcendental functions
d = NoiseTAI.RandomSinusoids([0.01 + 5k for k = 1:2000], [mod(0.37k, 6.0) for k = 1:2000], fill(0.6, 2000), fill(0.8, 2000), ones(2000), ones(Int, 2000), [Band(0.01, 1e4, 2000)])
q = NoiseRealization(d, f -> 1.0)
println("  evaluate, exact inputs ", map(fp, values(evaluate(q, tl))))
new && println("  nufft, exact inputs    ", map(fp, values(evaluate(q, tl; method = :nufft))))
