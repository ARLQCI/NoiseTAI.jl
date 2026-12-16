# Shared helpers for the benchmark scripts
using NoiseTAI
using NoiseTAI: _kinematics, SinusoidTerm
using StaticArrays, Printf

const ROOT = normpath(joinpath(@__DIR__, ".."))

"Minimum wall time in s over repetitions (at least `reps`, at least `tmin` seconds in total)"
function tmin(f; reps = 5, total = 1.0)
    f()
    best = Inf; n = 0; t0 = time_ns()
    while n < reps || (time_ns() - t0) * 1e-9 < total
        t = time_ns(); f(); dt = (time_ns() - t) * 1e-9
        best = min(best, dt); n += 1
        n > 200 && break
    end
    return best
end

"As noise_TAI.f: uniform sampling on 20..1025 Hz, scalar noise along x"
fortran_like(M; seed = 1) = NoiseRealization(seed, f -> 1.0,
    Band(20.0, 1025.0, M; sampling = UniformSampling(), directions = FixedDirection(1, 0)))

"Typical for the package: log-uniform 0.01 Hz..10 kHz, planar, steep density"
typical(M; seed = 1) = NoiseRealization(seed, f -> f^2 / (1 + (f / 10)^4), Band(0.01, 1e4, M))
