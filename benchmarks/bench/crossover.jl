# When is the NUFFT (plan included) faster than the proposed direct kernel? Six outputs, one thread
include("common.jl"); include("../proto/direct.jl"); include("../proto/nufft_fftw.jl")
for M in (1, 10, 100, 1000, 10000), N in (64, 256, 1024, 4096, 16384)
    M * N > 2e7 && continue
    T = Direct.make_terms(typical(M)); t = (0:N-1) .* 2.5e-5; o = ntuple(_ -> zeros(2, N), 3)
    a = tmin(() -> Direct.evaluate!(o..., T, t); reps = 3, total = 0.1); b = tmin(() -> NufftFFTW.evaluate!(o..., T, t; tol = 1e-14); reps = 3, total = 0.1)
    @printf("M=%-6d N=%-6d direct %9.1f µs   NUFFT incl. plan %9.1f µs   %s\n", M, N, 1e6a, 1e6b, b < a ? "NUFFT" : "direct")
end
