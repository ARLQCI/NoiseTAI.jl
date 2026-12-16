# One of several simultaneous processes, each generating `nr` realizations. ARGS: start time, use_threads, nr
using NoiseTAI
th = parse(Bool, ARGS[2]); nr = parse(Int, ARGS[3]); M, N = 2000, 4096
tl = (0:N-1) .* 2.5e-5; rs = [NoiseRealization(j, f -> 1.0, Band(0.01, 1e4, M)) for j = 1:nr]
evaluate(rs[1], tl; use_threads = th)
while time() < parse(Float64, ARGS[1]); sleep(0.001); end
lat = Float64[]
t0 = time(); for r in rs; push!(lat, @elapsed evaluate(r, tl; use_threads = th)); end
println(time() - parse(Float64, ARGS[1]), " ", maximum(lat))
