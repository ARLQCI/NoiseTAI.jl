# SPDX-FileCopyrightText: © 2026 Michael Goerz <mail@michaelgoerz.net>
#
# SPDX-License-Identifier: MIT

using Test
using OffsetArrays: OffsetArray

using NoiseTAI: Band, NoiseRealization, evaluate, write_trace


@testset "write_trace" begin

    r = NoiseRealization(1, f -> 1 / f, Band(1.0, 100.0, 20))
    # times that differ only in the 10th significant digit, and one exactly zero
    tlist = [0.0, 1 / 3, 100.0, 100.0 + 1e-7]
    (a, u, s) = evaluate(r, tlist)

    function check(lines)
        header = filter(startswith("#"), lines)
        @test lines[1:length(header)] == header
        @test length(lines) == length(header) + length(tlist)
        rows = [parse.(Float64, split(line)) for line in lines[(length(header)+1):end]]
        @test all(length.(rows) .== 7)
        data = reduce(hcat, rows)
        @test data[1, :] == tlist
        @test isapprox(data[2:3, :], a; rtol = 1e-8)
        @test isapprox(data[4:5, :], u; rtol = 1e-8)
        @test isapprox(data[6:7, :], s; rtol = 1e-8)
    end

    mktempdir() do dir
        file = joinpath(dir, "trace.dat")
        @test isnothing(write_trace(file, r, tlist))
        check(readlines(file))
        # an existing file is replaced, but kept if the evaluation fails
        write_trace(file, r, tlist)
        check(readlines(file))
        @test_throws ArgumentError write_trace(file, r, OffsetArray(tlist, 1))
        check(readlines(file))
    end

    io = IOBuffer()
    @test isnothing(write_trace(io, r, tlist))
    check(readlines(seekstart(io)))
    io_threads = IOBuffer()
    write_trace(io_threads, r, tlist; use_threads = true)
    @test take!(io_threads) == take!(io)

end
