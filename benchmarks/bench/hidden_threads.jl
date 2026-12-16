# CPU time / wall time of suspected multi-threaded dependencies (process-wide CPU time from getrusage)
using FFTW, FINUFFT, LinearAlgebra, NoiseTAI, Printf
cputime() = (b = zeros(Int64, 18); ccall(:getrusage, Cint, (Cint, Ptr{Int64}), 0, b);
    (b[1] + b[3]) + 1e-6 * ((b[2] & 0xffffffff) + (b[4] & 0xffffffff)))
function ratio(nm, f; total = 1.0)
    f(); c0 = cputime(); t0 = time(); n = 0
    while time() - t0 < total; f(); n += 1; end
    @printf("  %-52s CPU/wall = %5.2f   (%.3f ms per call)\n", nm, (cputime() - c0) / (time() - t0), 1e3 * (time() - t0) / n)
end
@printf("julia threads %d, FFTW.get_num_threads() = %d, BLAS.get_num_threads() = %d, OMP_NUM_THREADS=%s\n",
    Threads.nthreads(), FFTW.get_num_threads(), BLAS.get_num_threads(), get(ENV, "OMP_NUM_THREADS", "unset"))
x = randn(2^21); ratio("rfft, N = 2^21", () -> rfft(x))
y = randn(24000); ratio("rfft, N = 24000", () -> rfft(y))
A = randn(1500, 1500); ratio("matrix product 1500 x 1500", () -> A * A)
M = 200_000; xj = 2π .* rand(M) .- π; c = randn(ComplexF64, M)
ratio("FINUFFT nufft1d1, defaults", () -> nufft1d1(xj, c, 1, 1e-9, 2^18))
ratio("FINUFFT nufft1d1, nthreads=1", () -> nufft1d1(xj, c, 1, 1e-9, 2^18; nthreads = 1))
rs = [NoiseRealization(j, f -> 1.0, Band(20.0, 1025.0, 2000)) for j = 1:2]; tl = (0:4095) .* 1e-4
ratio("ensemble_psd (2 realizations, M=2000, N=4096)", () -> ensemble_psd(rs, tl; f_min = 20, f_max = 1000))
r = rs[1]; a = zeros(2, 4096); ratio("evaluate!", () -> evaluate!(r, tl; a))
F1 = nufft1d1(xj, c, 1, 1e-9, 2^12; nthreads = 1)
for n in (1, 2, 4, 8); F = nufft1d1(xj, c, 1, 1e-9, 2^12; nthreads = n); println("  FINUFFT nthreads=$n bitwise equal to nthreads=1: ", F == F1, ", rerun equal: ", F == nufft1d1(xj, c, 1, 1e-9, 2^12; nthreads = n)); end
