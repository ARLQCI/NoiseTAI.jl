# Robustness of the own NUFFT: odd/small N, frequencies at 0, at and above Nyquist
include("common.jl"); include("../proto/direct.jl"); include("../proto/nufft_fftw.jl")
w = 0.0; wr = 0.0
for N in (2, 3, 5, 16, 63, 64, 101, 1000, 1001), dt in (1e-4, 0.37, 1 / 1024), t0 in (0.0, -3.0, 12.5)
    f = [1 / (2dt), 1 / dt, 1.5 / dt, 1e-3 / dt, 1e-9 / dt, 0.25 / dt, 3.7 / dt, 0.4999999 / dt]; n = length(f)
    T = Direct.make_terms(f, collect(range(0, 6; length = n)), ones(n), fill(0.6, n), fill(0.8, n)); t = range(t0; step = dt, length = N)
    a, b = zeros(2, N), zeros(2, N); Direct.evaluate!(a, nothing, nothing, T, t); NufftFFTW.evaluate!(b, nothing, nothing, T, t; tol = 1e-14)
    e = maximum(abs, a .- b) / sqrt(n / 2); lim = 2π * maximum(f) * eps(maximum(abs, t)) / 2  # phase error from rounding t_n
    global w = max(w, e); global wr = max(wr, e / (lim + 1e-13))
end
println("own NUFFT, worst error over edge cases: ", w)
println("in units of (phase error from the rounding of the grid times + 1e-13): ", wr)
