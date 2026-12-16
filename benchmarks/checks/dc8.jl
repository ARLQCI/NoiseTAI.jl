import Pkg; Pkg.activate(ARGS[1]; io=devnull); using NoiseTAI
dir = joinpath(@__DIR__, "../../data/platforms")
psd = psd_envelope([PSDData(joinpath(dir, f)) for f in readdir(dir) if startswith(f, "dc8")]...)
if length(ARGS) > 1; open(ARGS[2], "w") do io; for (f, S) in zip(psd.f, psd.S); println(io, f, " ", S); end; end; println("rows ", length(psd.f), " rms ", rms_acceleration(psd)); exit(); end
S = ModelDensity(ContinuedPSD(psd; f_rb=0.24, σ_rb=0.05); f_el=2.5)
new = hasmethod(evaluate, Tuple{NoiseRealization,Vector{Float64}}, (:use_threads,))
best(f, n) = (f(); minimum(@elapsed(f()) for _ in 1:n))
for (N, M) in ((2048, 5000), (2048, 50_000), (32_768, 50_000))
    band = Band(; f_lo=0.01, f_hi=1e4, M); tl = range(0.0; step=0.2/N, length=N); n = N > 5000 ? 3 : 8
    full = best(() -> evaluate(NoiseRealization(1, S, band), tl), n)
    r = NoiseRealization(1, S, band); a = zeros(2,N); s = zeros(2,N)
    as = best(() -> evaluate!(r, tl; a, s), n); ao = best(() -> evaluate!(r, tl; a), n)
    th = new ? best(() -> evaluate(r, tl; use_threads=true), n) : full
    println("N=$N M=$M  draw + a,u,s: $(round(full,sigdigits=3)) s   a,s: $(round(as,sigdigits=3))   a: $(round(ao,sigdigits=3))", Threads.nthreads()>1 ? "   $(Threads.nthreads()) threads a,u,s: $(round(th,sigdigits=3))" : "")
end
