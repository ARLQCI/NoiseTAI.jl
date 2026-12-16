# SPDX-FileCopyrightText: © 2026 Michael Goerz <mail@michaelgoerz.net>
#
# SPDX-License-Identifier: MIT

using Test
using Random: Xoshiro

using NoiseTAI: NoiseTAI, Band, NoiseRealization, evaluate, evaluate!, restrict


@testset "kernel" begin

    S(f) = 1 / (1 + (f / 100)^2)
    r = NoiseRealization(1, S, Band(0.01, 1e4, 200))

    @testset "sine and cosine" begin
        rng = Xoshiro(1)
        θ_special = -2:0.25:2  # with the ends of the polynomials, odd multiples of 1/2
        args = [
            (4e4 * rand(rng), 1e4 * (2 * rand(rng) - 1), 4 * rand(rng) - 2) for _ = 1:10_000
        ]
        append!(
            args,
            [
                (ν, t, θ) for ν in (0.04, 1.0, 4e4) for t in (0.0, 0.125, 3.0) for
                θ in θ_special
            ]
        )
        error = maximum(args) do (ν, t, θ)
            s, c = NoiseTAI._sincos(ν, t, θ)
            y = (big(ν) * big(t) + big(θ)) / 2
            max(abs(s - sinpi(y)), abs(c - cospi(y)))
        end
        @test error < 4e-16
    end

    @testset "product error without fma" begin
        rng = Xoshiro(2)
        for _ = 1:10_000
            x, y = 4e4 * rand(rng), 1e4 * (2 * rand(rng) - 1)
            @test NoiseTAI._dekker_error(x, y, x * y) == fma(x, y, -(x * y))
        end
    end

    @testset "accuracy at large times" begin
        t_max = r.t_max  # about 1,700 years
        for t in (0.1, 100.0, 1e4, -1e4, 1e8, 0.999 * t_max, -0.999 * t_max)
            ω = 2 * big(π) .* big.(r.sinusoids.f)
            y = ω .* big(t) .+ big.(r.sinusoids.phi)
            a, u, s = r(t)
            for (x, A, g) in (
                (a[1], r.A .* r.sinusoids.n_x, cos),
                (a[2], r.A .* r.sinusoids.n_y, cos),
                (u[1], r.A ./ ω .* r.sinusoids.n_x, sin),
                (s[2], -r.A ./ ω .^ 2 .* r.sinusoids.n_y, cos)
            )
                @test abs(x - sum(A .* g.(y))) < 1e-13 * sqrt(sum(abs2, A) / 2)
            end
        end
    end

    @testset "blocks of times" begin
        rng = Xoshiro(3)
        t = 20 .* rand(rng, 200) .- 10  # unsorted, negative and positive
        for N in (0, 1, 7, 8, 9, 63, 64, 65, 72, 129, 200), use_threads in (false, true)
            tlist = t[1:N]
            ref = [r(t) for t in tlist]
            column(j) = reduce(hcat, (Vector(x[j]) for x in ref); init = zeros(2, 0))
            for with_a in (false, true), with_u in (false, true), with_s in (false, true)
                with_a || with_u || with_s || continue
                # views whose surroundings must not change
                big = fill(NaN, 2, N + 2, 3)
                X = [view(big, :, 2:(N+1), j) for j = 1:3]
                a, u, s = ifelse.((with_a, with_u, with_s), X, nothing)
                evaluate!(r, tlist; a, u, s, use_threads)
                for (j, is_set) in enumerate((with_a, with_u, with_s))
                    @test is_set ? X[j] == column(j) : all(isnan, X[j])
                end
                @test all(isnan, big[:, [1, N + 2], :])
            end
        end
        # parts of a list of times, with a cut inside of a block
        whole, part_1, part_2 = evaluate.(Ref(r), (t, t[1:101], t[102:end]))
        @test whole.a == hcat(part_1.a, part_2.a)
        @test whole.s == hcat(part_1.s, part_2.s)
        for tlist in ([0, 1, 2], Float32[0.1, 0.2], [1 // 3, -1 // 7])
            @test evaluate(r, tlist).u == reduce(hcat, (r(t)[2] for t in tlist))
        end
        @test all(iszero, evaluate(restrict(r, 1e5, 1e6), t).a)
    end

    @testset "invalid times" begin
        # The sine and cosine are valid for |t| < 2⁴⁹/f at the highest frequency f
        t_max = 2.0^49 / maximum(r.sinusoids.f)
        @test r.t_max ≈ t_max
        for t in (Inf, -Inf, NaN, 1.001 * t_max, -1.001 * t_max)
            @test_throws DomainError r(t)
            @test_throws DomainError evaluate(r, [0.0, t])
            @test_throws DomainError evaluate(r, [0.0, t]; use_threads = true)
        end
    end

end
