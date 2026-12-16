import Pkg; Pkg.activate(ARGS[1]; io=devnull); using NoiseTAI
setprecision(BigFloat, 256)
S = f -> 1e-2/(1+(f/300)^2)
r = NoiseRealization(1, S, Band(0.01,1e4,3000)); d = r.sinusoids
function exact(t)
    w = 2big(π).*big.(d.f); y = w.*big(t) .+ big.(phases(d)); A=big.(r.A)
    (sum(A.*cos.(y).*d.n_x), sum(A./w.*sin.(y).*d.n_x), -sum(A./w.^2 .*cos.(y).*d.n_x))
end
w = 2π.*d.f; rms = (sqrt(sum(abs2, r.A.*d.n_x)/2), sqrt(sum(abs2, r.A.*d.n_x./w)/2), sqrt(sum(abs2, r.A.*d.n_x./w.^2)/2))
for t0 in (0.0, 1.0, 100.0, 1e4, -1e4, 1e8)
    e = maximum(abs.(Float64.([exact(t)...] .- [v[1] for v in r(t)]))./rms for t in (t0 .+ [0.0,0.1237,0.311,0.4999]))
    println("t≈", t0, "  max error/rms: a ", maximum(e))
end
