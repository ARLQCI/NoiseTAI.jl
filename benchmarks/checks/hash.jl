using NoiseTAI
r = NoiseRealization(1, f->1e-2/(1+(f/300)^2), Band(0.01,1e4,2000)); x = evaluate(r, range(0.0; step=1e-5, length=5000))
println("have_fma ", Core.Intrinsics.have_fma(Float64), "  draw ", string(hash((r.sinusoids.f, phases(r), r.sinusoids.n_x)), base=16), "  trace ", string(hash((x.a,x.u,x.s)), base=16))
