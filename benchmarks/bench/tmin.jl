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
