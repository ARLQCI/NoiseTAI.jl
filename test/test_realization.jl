# SPDX-FileCopyrightText: © 2026 Michael Goerz <mail@michaelgoerz.net>
#
# SPDX-License-Identifier: MIT

using Test
using OffsetArrays: OffsetArray
using Random: Xoshiro
using StableRNGs: StableRNG
using Statistics: mean, std

using NoiseTAI:
    NoiseTAI,
    Band,
    ContinuedPSD,
    FixedDirection,
    IndependentDirections,
    LogUniformSampling,
    ModelDensity,
    NoiseRealization,
    PSDData,
    RandomCommonDirection,
    UniformSampling,
    amplitude_dimension,
    amplitude_weights,
    amplitudes,
    band_indices,
    directions,
    draw_sinusoids,
    ensemble_psd,
    evaluate,
    evaluate!,
    frequencies,
    full_density,
    mean_square,
    phases,
    psd_envelope,
    restrict,
    select_bands,
    translation_density

isdefined(@__MODULE__, :PLATFORMS) || include("platforms.jl")


@testset "sampling plan" begin

    @testset "amplitude dimension" begin
        @test amplitude_dimension(IndependentDirections()) == 2
        @test amplitude_dimension(RandomCommonDirection()) == 1
        @test amplitude_dimension(FixedDirection(0.0, 3.0)) == 1
        n = FixedDirection(3, 4)
        @test (n.n_x, n.n_y) == (0.6, 0.8)
    end

    @testset "band validation" begin
        @test_throws ArgumentError Band(0.0, 1.0, 10)
        @test_throws ArgumentError Band(2.0, 1.0, 10)
        @test_throws ArgumentError Band(1.0, 2.0, 0)
        @test_throws ArgumentError FixedDirection(0, 0)
        @test_throws ArgumentError draw_sinusoids(1, Band(1.0, 3.0, 5), Band(2.0, 4.0, 5))
        @test draw_sinusoids(1, Band(1.0, 2.0, 5), Band(2.0, 4.0, 5)) isa Any  # shared edge
    end

    @testset "band from keywords" begin
        band = Band(; f_lo = 0.01, f_hi = 1e4, M = 50)
        @test band == Band(0.01, 1e4, 50)
        sampling, directions = UniformSampling(), FixedDirection(1, 0)
        @test Band(; f_lo = 1, f_hi = 2, M = 5, sampling, directions) ==
              Band(1, 2, 5; sampling, directions)
        @test_throws UndefKeywordError(:M) Band(; f_lo = 0.01, f_hi = 1e4)
        @test_throws ArgumentError Band(; f_lo = 2.0, f_hi = 1.0, M = 10)
    end

    @testset "order of random draws" begin
        # Five bands with directions that consume M, 1, or no variates. The
        # draws must follow the documented order: (u_f, u_φ) for all sinusoids
        # of all bands, then the directions band by band, then the shared axis.
        bands = (
            Band(
                1.0,
                10.0,
                3;
                sampling = UniformSampling(),
                directions = RandomCommonDirection()
            ),
            Band(
                10.0,
                1e3,
                4;
                sampling = LogUniformSampling(),
                directions = IndependentDirections()
            ),
            Band(
                1e3,
                2e3,
                2;
                sampling = UniformSampling(),
                directions = FixedDirection(0, 1)
            ),
            Band(
                2e3,
                3e3,
                2;
                sampling = UniformSampling(),
                directions = RandomCommonDirection(; shared = false)
            ),
            Band(
                3e3,
                4e3,
                2;
                sampling = UniformSampling(),
                directions = RandomCommonDirection()
            ),
        )
        sinusoids = draw_sinusoids(7, bands...)
        rng = NoiseTAI._seeded_rng(7)
        u = [rand(rng, Float64) for _ = 1:(2*13+4+1+1)]
        u_f = u[1:2:26]
        u_φ = u[2:2:26]
        @test frequencies(sinusoids)[1:3] == 1.0 .+ u_f[1:3] .* 9.0
        @test frequencies(sinusoids)[4:7] == 10.0 .* 100.0 .^ u_f[4:7]
        @test frequencies(sinusoids)[8:9] == 1e3 .+ u_f[8:9] .* 1e3
        @test frequencies(sinusoids)[10:11] == 2e3 .+ u_f[10:11] .* 1e3
        @test phases(sinusoids) == 2π .* u_φ
        n_x, n_y = directions(sinusoids)
        @test n_x[4:7] == cos.(2π .* u[27:30])
        @test n_y[4:7] == sin.(2π .* u[27:30])
        @test n_x[8:9] == [0.0, 0.0]
        @test n_y[8:9] == [1.0, 1.0]
        @test n_x[10:11] == fill(cos(2π * u[31]), 2)
        @test n_y[10:11] == fill(sin(2π * u[31]), 2)
        for k in (1, 2, 3, 12, 13)  # the shared axis, drawn last
            @test (n_x[k], n_y[k]) == (cos(2π * u[32]), sin(2π * u[32]))
        end
        @test band_indices(sinusoids) == [1, 1, 1, 2, 2, 2, 2, 3, 3, 4, 4, 5, 5]
        # weights wₖ = 2d/(M_b p_b(fₖ))
        w = amplitude_weights(sinusoids)
        @test w[1:3] ≈ fill(2 * 1 * 9.0 / 3, 3) rtol = 1e-15
        @test w[4:7] ≈ 2 * 2 .* frequencies(sinusoids)[4:7] .* log(100.0) ./ 4 rtol = 1e-15
        # Frequencies and phases do not depend on the direction rules
        bands_fixed = (
            Band(
                1.0,
                10.0,
                3;
                sampling = UniformSampling(),
                directions = FixedDirection(1, 0)
            ),
            Band(
                10.0,
                1e3,
                4;
                sampling = LogUniformSampling(),
                directions = FixedDirection(1, 0)
            ),
            Band(
                1e3,
                2e3,
                2;
                sampling = UniformSampling(),
                directions = IndependentDirections()
            ),
            Band(
                2e3,
                3e3,
                2;
                sampling = UniformSampling(),
                directions = RandomCommonDirection()
            ),
            Band(
                3e3,
                4e3,
                2;
                sampling = UniformSampling(),
                directions = IndependentDirections()
            ),
        )
        sinusoids_fixed = draw_sinusoids(7, bands_fixed...)
        @test frequencies(sinusoids_fixed) == frequencies(sinusoids)
        @test phases(sinusoids_fixed) == phases(sinusoids)
        # The stream of StableRNG is pinned: a change here changes every
        # ensemble member identified by its seed
        @test frequencies(
            draw_sinusoids(1, Band(1.0, 2.0, 1; sampling = UniformSampling()))
        )[1] == 1.0 + rand(NoiseTAI._seeded_rng(1), Float64)
        @test rand(StableRNG(1), Float64) == 0.5851946422124186
        @test rand(NoiseTAI._seeded_rng(1), Float64) == 0.873123519274366
        @test_throws ArgumentError draw_sinusoids(-1, Band(1.0, 2.0, 1))
    end

    @testset "consecutive seeds are independent" begin
        # The average of C_xy over the ensemble is zero for a random common
        # direction. With correlated seeds, the axis turns by a nearly constant
        # angle from one seed to the next, which depends on the number M of
        # sinusoids, and the deviation reaches 19 standard errors for some M.
        z = map(50:5:1000) do M
            band = Band(1.0, 100.0, M; directions = RandomCommonDirection())
            C_xy =
                [mean_square(NoiseRealization(j, f -> 1 / f, band))[1, 2] for j = 1:50]
            mean(C_xy) / (std(C_xy) / sqrt(50))
        end
        @test maximum(abs, z) < 4.5
        @test sqrt(mean(abs2, z)) < 1.3
    end

    @testset "shared and unshared common directions" begin
        # One band: both settings consume the same variate at the same place
        band(shared) = Band(1.0, 50.0, 20; directions = RandomCommonDirection(; shared))
        @test directions(draw_sinusoids(3, band(true))) ==
              directions(draw_sinusoids(3, band(false)))
        two(shared) = (
            Band(1.0, 10.0, 5; directions = RandomCommonDirection(; shared)),
            Band(10.0, 100.0, 5; directions = RandomCommonDirection(; shared)),
        )
        n_x, n_y = directions(draw_sinusoids(3, two(true)...))
        @test all(n_x .== n_x[1]) && all(n_y .== n_y[1])
        n_x, n_y = directions(draw_sinusoids(3, two(false)...))
        @test all(n_x[1:5] .== n_x[1]) && all(n_x[6:10] .== n_x[6])
        @test n_x[1] != n_x[6]
        @test amplitude_dimension(RandomCommonDirection(; shared = false)) == 1
        @test RandomCommonDirection().shared
    end

    @testset "any AbstractRNG" begin
        band = Band(1.0, 2.0, 5)
        @test frequencies(draw_sinusoids(Xoshiro(3), band)) ==
              frequencies(draw_sinusoids(Xoshiro(3), band))
        @test frequencies(draw_sinusoids(Xoshiro(3), band)) !=
              frequencies(draw_sinusoids(Xoshiro(4), band))
        @test all(1.0 .<= frequencies(draw_sinusoids(Xoshiro(3), band)) .< 2.0)
    end

end


# List of times that records the tasks that read it
struct TaskRecorder <: AbstractVector{Float64}
    t::Vector{Float64}
    tasks::Vector{Task}
    lock::ReentrantLock
end
TaskRecorder(t) = TaskRecorder(t, Task[], ReentrantLock())
Base.size(x::TaskRecorder) = size(x.t)
function Base.getindex(x::TaskRecorder, i::Int)
    @lock x.lock push!(x.tasks, current_task())
    return x.t[i]
end


@testset "realization" begin

    bands = (
        Band(0.01, 20.0, 300),
        Band(
            20.0,
            30.0,
            1;
            sampling = UniformSampling(),
            directions = RandomCommonDirection()
        ),
        Band(30.0, 1e4, 700; directions = FixedDirection(1, 1)),
    )
    sinusoids = draw_sinusoids(42, bands...)
    S = VAN_DENSITY
    r = NoiseRealization(sinusoids, S)

    @testset "amplitudes" begin
        @test amplitudes(r) ==
              sqrt.(amplitude_weights(sinusoids) .* S.(frequencies(sinusoids)))
        @test NoiseRealization(42, S, bands...).A == r.A
        @test_throws DomainError NoiseRealization(sinusoids, f -> -1.0)
    end

    @testset "scalar evaluation: allocation-free and type-stable" begin
        # In a function: Julia 1.10 allocates the result of a call at top level
        allocated(r, t) = @allocated r(t)
        allocated(r, 0.1)
        @test allocated(r, 0.1) == 0
        @test (@inferred r(0.1)) isa NTuple{3,typeof(r(0.0)[1])}
        a, u, s = r(0.123)
        ω = 2π .* sinusoids.f
        φ = sinusoids.phi
        @test a[1] ≈ sum(r.A .* cos.(ω .* 0.123 .+ φ) .* sinusoids.n_x) rtol = 1e-12
        @test u[2] ≈ sum(r.A ./ ω .* sin.(ω .* 0.123 .+ φ) .* sinusoids.n_y) rtol = 1e-12
    end

    @testset "evaluate! equals the scalar call bitwise" begin
        tlist = collect(range(0.0, 0.3; length = 1001))
        a = zeros(2, length(tlist))
        u = zeros(2, length(tlist))
        s = zeros(2, length(tlist))
        evaluate!(a, u, s, r, tlist)
        @test all(r(tlist[i]) == (a[:, i], u[:, i], s[:, i]) for i in eachindex(tlist))
        a2 = zeros(2, length(tlist))
        evaluate!(a2, nothing, nothing, r, tlist)
        @test a2 == a
        # allocating version
        @test (@inferred evaluate(r, tlist)) == (; a, u, s)
        # arrays as keywords
        a3, u3, s3 = zero(a), zero(u), zero(s)
        @test isnothing(evaluate!(r, tlist; a = a3, u = u3, s = s3))
        @test (a3, u3, s3) == (a, u, s)
        s4 = zero(s)
        evaluate!(r, tlist; s = s4)
        @test s4 == s
        @test_throws ArgumentError evaluate!(r, tlist)
        # views into larger matrices, e.g., concatenated grids of segments
        big = fill(NaN, 3, 2 * length(tlist))
        evaluate!(view(big, 2:3, 2:2:size(big, 2)), nothing, nothing, r, tlist)
        @test big[2:3, 2:2:end] == a
        @test all(isnan, big[1, :]) && all(isnan, big[2:3, 1:2:end])
        @test_throws DimensionMismatch evaluate!(zeros(2, 3), nothing, nothing, r, tlist)
        # An array with other axes would be written outside its bounds
        big = zeros(2, 3 * length(tlist))
        shifted = OffsetArray(view(big, :, axes(tlist, 1)), 0, 1)
        @test_throws ArgumentError evaluate!(shifted, nothing, nothing, r, tlist)
        @test_throws ArgumentError evaluate(r, OffsetArray(collect(tlist), 1))
        @test all(iszero, big)
    end

    @testset "threads only on request" begin
        tlist = TaskRecorder(collect(range(0.0, 0.3; length = 101)))
        tasks() = (t = unique(tlist.tasks); empty!(tlist.tasks); t)
        ref = evaluate(r, tlist)
        @test tasks() == [current_task()]
        out = (; a = zeros(2, 101), u = zeros(2, 101), s = zeros(2, 101))
        evaluate!(r, tlist; out...)
        evaluate!(out.a, out.u, out.s, r, tlist)
        ensemble_psd([r], tlist; f_min = 5.0, f_max = 100.0)
        @test tasks() == [current_task()]
        for f in (
            () -> evaluate(r, tlist; use_threads = true),
            () -> (evaluate!(r, tlist; out..., use_threads = true); out),
            () -> (evaluate!(out..., r, tlist; use_threads = true); out)
        )
            foreach(x -> fill!(x, NaN), out)
            @test f() == ref
            # the calling task also reads the times, to check that they are finite
            @test any(!=(current_task()), tasks())
        end
        estimate(; kw...) = ensemble_psd([r], tlist; f_min = 5.0, f_max = 100.0, kw...)
        @test estimate(; use_threads = true).S_xx == estimate().S_xx
        @test_throws ArgumentError evaluate!(nothing, nothing, nothing, r, tlist)
    end

    @testset "u̇ = a and ṡ = u" begin
        h = 2.5e-6
        for t in (0.0, 0.0371, 0.5, 3.2)
            # fourth-order central differences, whose relative error (ωh)⁴/30 at
            # the highest frequency, 10 kHz, is 2e-5
            D(g) = (-g(t + 2h) + 8g(t + h) - 8g(t - h) + g(t - 2h)) / (12h)
            a, u, _ = r(t)
            @test D(τ -> r(τ)[2]) ≈ a rtol = 1e-6
            @test D(τ -> r(τ)[3]) ≈ u rtol = 1e-6
        end
    end

    @testset "restriction" begin
        edges = [0.0, 0.5, 20.0, 25.0, 30.0, 1e3, Inf]
        parts = [restrict(r, edges[i], edges[i+1]) for i = 1:(length(edges)-1)]
        @test sum(length(amplitudes(p)) for p in parts) == length(amplitudes(r))
        for t in (0.0, 0.07, 1.3)
            total = r(t)
            summed = reduce((x, y) -> x .+ y, (p(t) for p in parts))
            for j = 1:3
                @test summed[j] ≈ total[j] rtol = 1e-10 atol =
                    1e-12 * maximum(abs, total[j])
            end
        end
        r_line = restrict(r, 20.0, 30.0)
        @test length(amplitudes(r_line)) == 1
        @test band_indices(r_line) == [2]
        @test select_bands(r, 2).A == r_line.A
        @test band_indices(select_bands(r, 1, 3)) == vcat(fill(1, 300), fill(3, 700))
        @test_throws ArgumentError select_bands(r, 4)
        @test_throws ArgumentError select_bands(r, 0, 1)
        @test_throws ArgumentError select_bands(sinusoids, 4)
        @test restrict(sinusoids, 20.0, 30.0).f == frequencies(r_line)
        # limits as keywords, with open sides by default
        @test restrict(r; f_lo = 20.0, f_hi = 30.0).A == r_line.A
        @test restrict(sinusoids; f_lo = 20.0, f_hi = 30.0).f == frequencies(r_line)
        @test restrict(r; f_hi = 20.0).A == restrict(r, 0.0, 20.0).A
        @test restrict(r; f_lo = 30.0).A == restrict(r, 30.0, Inf).A
        # restriction keeps sinusoids and amplitudes
        @test frequencies(r_line) == frequencies(r)[301:301]
        @test amplitudes(r_line) == amplitudes(r)[301:301]
    end

    @testset "same sinusoids, other densities" begin
        r_tr = NoiseRealization(sinusoids, translation_density(S))
        r_full = NoiseRealization(sinusoids, full_density(S))
        @test frequencies(r_tr) == frequencies(r_full) == frequencies(r)
        @test phases(r_tr) == phases(r)
        @test directions(r_tr) == directions(r)
        for t in (0.0, 0.25, 2.0)
            for j = 1:3
                @test r(t)[j] .+ r_tr(t)[j] ≈ r_full(t)[j] rtol = 1e-10
            end
        end
        @test amplitudes(r) .+ amplitudes(r_tr) ≈ amplitudes(r_full) rtol = 1e-14
    end

    @testset "mean square" begin
        C = mean_square(r)
        @test C[1, 2] == C[2, 1]
        @test C[1, 1] + C[2, 2] ≈ sum(abs2, r.A) / 2
        r_x =
            NoiseRealization(1, S, Band(1.0, 100.0, 50; directions = FixedDirection(1, 0)))
        @test mean_square(r_x)[2, 2] == 0.0
    end

end
