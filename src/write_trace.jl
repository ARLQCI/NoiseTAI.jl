# SPDX-FileCopyrightText: © 2026 Michael Goerz <mail@michaelgoerz.net>
#
# SPDX-License-Identifier: MIT

using Printf: @printf


"""
Write the noise trace of a realization to a text file.

```julia
write_trace(file, r, tlist; use_threads=false)
```
evaluates the [`NoiseRealization`](@ref) `r` at the times `tlist`, a vector of
times in s, as [`evaluate`](@ref) does, and writes the result to `file`, the path
of a file or an open `IO` stream. An existing file is replaced. Returns `nothing`.
The keyword argument `use_threads` is passed to `evaluate`.

The file starts with comment lines that begin with `#` and name the columns. Then,
there is one line for each time, with seven columns separated by spaces: the time
(s), the x and y components of the acceleration (m/s²), those of the velocity
(m/s), and those of the displacement (m). The time has 17 significant digits,
which give its exact value when read back, and the other columns have 9.
"""
function write_trace(
    file::AbstractString,
    r::NoiseRealization,
    tlist::AbstractVector{<:Real};
    use_threads::Bool = false
)
    trace = evaluate(r, tlist; use_threads)  # before an existing file is emptied
    open(io -> _write_trace(io, tlist, trace), file, "w")
    return nothing
end

function write_trace(
    io::IO,
    r::NoiseRealization,
    tlist::AbstractVector{<:Real};
    use_threads::Bool = false
)
    return _write_trace(io, tlist, evaluate(r, tlist; use_threads))
end


function _write_trace(io::IO, tlist, (; a, u, s))
    println(io, "# Acceleration noise")
    println(io, "# Column 1: time (s)")
    println(io, "# Columns 2, 3: acceleration, x and y components (m/s^2)")
    println(io, "# Columns 4, 5: velocity, x and y components (m/s)")
    println(io, "# Columns 6, 7: displacement, x and y components (m)")
    for (i, t) in enumerate(tlist)
        @printf(io, "%23.16E", t)
        for X in (a, u, s), j = 1:2
            @printf(io, " %15.8E", X[j, i])
        end
        println(io)
    end
    return nothing
end
