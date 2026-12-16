# SPDX-FileCopyrightText: © 2026 Michael Goerz <mail@michaelgoerz.net>
#
# SPDX-License-Identifier: MIT

using Test
using Statistics: mean, std

using NoiseTAI:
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
    amplitude_weights,
    draw_sinusoids,
    ensemble_psd,
    evaluate!,
    frequencies,
    mean_square,
    psd_envelope,
    rms_acceleration,
    translation_density
import NoiseTAI

isdefined(@__MODULE__, :PLATFORMS) || include("platforms.jl")
const VAN = VAN_DENSITY


# z-scores of estimates `x` with standard errors `σ` against references `ref`
zscores(x, σ, ref) = (x .- ref) ./ σ


@testset "normalization is exact" begin

    # For S = c (uniform sampling) and S = c/f (log-uniform sampling), every
    # term wₖ S(fₖ) equals 2d c Δf/M or 2d c ln(f_hi/f_lo)/M for any seed, so
    # the mean square Σₖ Aₖ²/2 of one realization equals d ∫S df to rounding.
    c = 0.3
    for (sampling, S, integral) in (
        (UniformSampling(), f -> c, c * (50.0 - 2.0)),
        (LogUniformSampling(), f -> c / f, c * log(50.0 / 2.0)),
    )
        for directions in
            (IndependentDirections(), RandomCommonDirection(), FixedDirection(1, 2))
            d = NoiseTAI.amplitude_dimension(directions)
            band = Band(2.0, 50.0, 137; sampling, directions)
            r = NoiseRealization(11, S, band)
            C = mean_square(r)
            @test C[1, 1] + C[2, 2] ≈ d * integral rtol = 1e-13
        end
    end
    # Stratified: the bands add
    bands = (
        Band(2.0, 10.0, 7; sampling = UniformSampling(), directions = FixedDirection(1, 0)),
        Band(
            10.0,
            50.0,
            90;
            sampling = UniformSampling(),
            directions = IndependentDirections()
        ),
    )
    C = mean_square(NoiseRealization(3, f -> c, bands...))
    @test C[1, 1] + C[2, 2] ≈ c * 8.0 + 2 * c * 40.0 rtol = 1e-13
    # A line: one sinusoid carries 2d∫S over its band, independent of p
    r_line = NoiseRealization(
        5,
        f -> c,
        Band(
            20.0,
            20.5,
            1;
            sampling = UniformSampling(),
            directions = FixedDirection(0, 1)
        )
    )
    @test mean_square(r_line)[2, 2] ≈ c * 0.5 rtol = 1e-13

end


@testset "ensemble mean square matches ∫S" begin

    # Monte Carlo over the seeds, for the van density: the expectation of
    # Σₖ (Aₖ²/2) nₖnₖᵀ is ∫S df times I (independent), n nᵀ (fixed), and
    # I/2 (random common direction).
    f_lo, f_hi = 0.5, 2000.0
    ∫S = rms_acceleration(VAN; f_min = f_lo, f_max = f_hi)^2
    n_seeds = 400
    for (directions, expected) in (
        (IndependentDirections(), [1.0 0.0; 0.0 1.0]),
        (RandomCommonDirection(), [0.5 0.0; 0.0 0.5]),
        (FixedDirection(0.6, 0.8), [0.36 0.48; 0.48 0.64]),
    )
        for sampling in (UniformSampling(), LogUniformSampling())
            band = Band(f_lo, f_hi, 300; sampling, directions)
            Cs = [mean_square(NoiseRealization(seed, VAN, band)) for seed = 1:n_seeds]
            for i = 1:2, j = 1:2
                x = [C[i, j] for C in Cs]
                σ = std(x) / sqrt(n_seeds)
                if σ > 0
                    @test abs(mean(x) - expected[i, j] * ∫S) < 4σ
                else
                    @test mean(x) ≈ expected[i, j] * ∫S rtol = 1e-12
                end
            end
        end
    end

    @testset "redrawn axis with the doubled density" begin
        # A single-axis spectrum S reproduced by an axis drawn anew for each
        # realization: with the density 2S, each axis holds ∫S df.
        band = Band(f_lo, f_hi, 300; directions = RandomCommonDirection())
        Cs = [
            mean_square(NoiseRealization(draw_sinusoids(seed, band), f -> 2 * VAN(f)))
            for seed = 1:n_seeds
        ]
        for (i, j, expected) in ((1, 1, ∫S), (2, 2, ∫S), (1, 2, 0.0))
            x = [C[i, j] for C in Cs]
            @test abs(mean(x) - expected) < 4 * std(x) / sqrt(n_seeds)
        end
    end

end


@testset "expected periodogram" begin

    N, dt = 1024, 1 / 2048
    Δf = 1 / (N * dt)
    @testset "white noise" begin
        P = NoiseTAI.expected_periodogram(f -> 2.0, N, dt; f_min = 1e-9, f_max = 1024.0)
        @test all(abs.(P[2:(end-1)] .- 2.0) .< 1e-4)
        # aliasing: the band up to twice the Nyquist frequency folds onto it
        P = NoiseTAI.expected_periodogram(f -> 2.0, N, dt; f_min = 1e-9, f_max = 2048.0)
        @test all(abs.(P[2:(end-1)] .- 4.0) .< 1e-4)
    end
    @testset "Parseval" begin
        P = NoiseTAI.expected_periodogram(VAN, N, dt; f_min = 1.0, f_max = 1000.0)
        # exact for the cell masses, which four-point Gauss–Legendre quadrature
        # gives to ~1e-6 across the kinks of the tabulated density
        @test sum(P) * Δf ≈ rms_acceleration(VAN; f_min = 1.0, f_max = 1000.0)^2 rtol = 1e-5
    end
    @testset "consistent with the binned density where it is smooth" begin
        # Away from the steep low-frequency part of the van density and from
        # the Nyquist frequency, leakage is small and the two agree closely
        P = NoiseTAI.expected_periodogram(VAN, N, dt; f_min = 1.0, f_max = 1000.0)
        bins = NoiseTAI.log_bins(
            NoiseTAI.fourier_frequencies(N, dt);
            f_min = 300.0,
            f_max = 900.0
        )
        ratio = NoiseTAI.binned(P, bins) ./ NoiseTAI.binned_reference(VAN, bins)
        @test all(abs.(ratio .- 1) .< 0.01)
    end

end


@testset "ensemble periodogram recovers the cross-spectral densities" begin

    N, dt = 1024, 1 / 2048
    tlist = range(0.0; step = dt, length = N)
    n_seeds = 200
    f_lo, f_hi = 1.0, 1000.0
    E_full = NoiseTAI.expected_periodogram(VAN, N, dt; f_min = f_lo, f_max = f_hi)

    function check(estimate, E_xx, E_yy, E_xy)
        bins = estimate.bins
        z = vcat(
            zscores(estimate.S_xx, estimate.standard_error_xx, NoiseTAI.binned(E_xx, bins)),
            zscores(estimate.S_yy, estimate.standard_error_yy, NoiseTAI.binned(E_yy, bins)),
            zscores(
                real.(estimate.S_xy),
                estimate.standard_error_xy_re,
                NoiseTAI.binned(E_xy, bins)
            ),
            zscores(
                imag.(estimate.S_xy),
                estimate.standard_error_xy_im,
                zeros(length(bins.f))
            ),
        )
        # Below about 1e-14 of the maximum, as for the translation density at
        # high frequencies, the expectation and the estimate are rounding errors
        E = NoiseTAI.binned(E_xx, bins)
        is_resolved = repeat(E .> 1e-13 * maximum(E), 4)
        z = filter(isfinite, z[is_resolved])
        # A wrong normalization shows as |z| ≫ 1 in many bins. The mean of z²
        # is only loosely near one: the per-realization bin values are
        # heavy-tailed (most for a random common direction, through cos²ϑ),
        # which inflates the standard errors estimated from the scatter.
        @test maximum(abs, z) < 4.5
        @test 0.3 < mean(abs2, z) < 2.0
    end

    @testset "independent directions: S_ij = δ_ij S" begin
        band = Band(f_lo, f_hi, 300)
        rs = [NoiseRealization(seed, VAN, band) for seed = 1:n_seeds]
        estimate = ensemble_psd(rs, tlist; f_min = 2.0, f_max = 1000.0, n_bins = 30)
        check(estimate, E_full, E_full, zero(E_full))
    end

    @testset "fixed direction: S_ij = n_i n_j S" begin
        band = Band(f_lo, f_hi, 300; directions = FixedDirection(0.6, 0.8))
        rs = [NoiseRealization(seed, VAN, band) for seed = 1:n_seeds]
        estimate = ensemble_psd(rs, tlist; f_min = 2.0, f_max = 1000.0, n_bins = 30)
        check(estimate, 0.36 .* E_full, 0.64 .* E_full, 0.48 .* E_full)
    end

    @testset "random common direction: S_ij = δ_ij S/2" begin
        band = Band(f_lo, f_hi, 300; directions = RandomCommonDirection())
        rs = [NoiseRealization(seed, VAN, band) for seed = 1:n_seeds]
        estimate = ensemble_psd(rs, tlist; f_min = 2.0, f_max = 1000.0, n_bins = 30)
        check(estimate, 0.5 .* E_full, 0.5 .* E_full, zero(E_full))
    end

    @testset "stratified bands and the translation density" begin
        bands = (
            Band(
                f_lo,
                20.0,
                60;
                sampling = UniformSampling(),
                directions = RandomCommonDirection()
            ),
            Band(20.0, f_hi, 240; directions = IndependentDirections()),
        )
        samples = [draw_sinusoids(seed, bands...) for seed = 1:n_seeds]
        E₁ = NoiseTAI.expected_periodogram(VAN, N, dt; f_min = f_lo, f_max = 20.0)
        E₂ = NoiseTAI.expected_periodogram(VAN, N, dt; f_min = 20.0, f_max = f_hi)
        estimate = ensemble_psd(
            [NoiseRealization(sinusoids, VAN) for sinusoids in samples],
            tlist;
            f_min = 2.0,
            f_max = 1000.0,
            n_bins = 30
        )
        check(estimate, E₁ ./ 2 .+ E₂, E₁ ./ 2 .+ E₂, zero(E₁))
        S_tr = translation_density(VAN)
        E₁ = NoiseTAI.expected_periodogram(S_tr, N, dt; f_min = f_lo, f_max = 20.0)
        E₂ = NoiseTAI.expected_periodogram(S_tr, N, dt; f_min = 20.0, f_max = f_hi)
        estimate = ensemble_psd(
            [NoiseRealization(sinusoids, S_tr) for sinusoids in samples],
            tlist;
            f_min = 2.0,
            f_max = 1000.0,
            n_bins = 30
        )
        check(estimate, E₁ ./ 2 .+ E₂, E₁ ./ 2 .+ E₂, zero(E₁))
    end

end


@testset "periodogram helpers" begin

    N, dt = 64, 1 / 64
    x = sin.(2π * 5 .* (0:(N-1)) .* dt) .+ 0.3
    y = cos.(2π * 5 .* (0:(N-1)) .* dt)
    @test NoiseTAI.cross_periodogram(x, x; dt) ≈ NoiseTAI.periodogram(x; dt)
    @test length(NoiseTAI.periodogram(x; dt)) == N ÷ 2 + 1
    @test length(NoiseTAI.periodogram(x[1:63]; dt)) == 32
    f_grid = NoiseTAI.fourier_frequencies(N, dt)
    @test f_grid[2] ≈ 1 / (N * dt)
    bins = NoiseTAI.log_bins(f_grid; f_min = 1.0, f_max = 50.0, n_bins = 10)
    @test all(length.(bins.idx) .≥ 1)
    @test bins.f ≈ sqrt.(bins.lo .* bins.hi)
    # `f_min` on a Fourier frequency: exp10(log10(5.0)) > 5.0
    bins = NoiseTAI.log_bins(f_grid; f_min = 5.0, f_max = 20.0, n_bins = 4)
    @test (bins.lo[1], bins.hi[end]) == (5.0, 20.0)
    @test f_grid[bins.idx[1][1]] == 5.0
    @test f_grid[bins.idx[end][end]] == 19.0  # the upper edge is excluded
    # a common sinusoid in quadrature: the cross-periodogram is imaginary at 5 Hz
    i = findfirst(≈(5.0), f_grid)
    P_xy = NoiseTAI.cross_periodogram(x, y; dt)
    @test abs(real(P_xy[i])) < 1e-10 * abs(P_xy[i])
    @test_throws ArgumentError ensemble_psd(
        [NoiseRealization(1, f -> 1.0, Band(1.0, 2.0, 2))],
        [0.0, 0.1, 0.3];
        f_min = 1.0,
        f_max = 2.0
    )

end


@testset "ensemble_psd input" begin

    rs = [NoiseRealization(1, f -> 1 / f, Band(1.0, 100.0, 10))]
    # Uniform grids whose times are rounded by more than 1e-9 dt
    for (t₀, dt) in ((10.0, 1e-6), (100.0, 1e-5), (-100.0, 1e-5))
        for tlist in (range(t₀; step = dt, length = 2000), [t₀ + n * dt for n = 0:1999])
            estimate = ensemble_psd(rs, tlist; f_min = 1e-2 / dt, f_max = 0.4 / dt)
            @test estimate.dt ≈ dt rtol = 1e-9
        end
    end
    tlist = range(0.0; step = 1e-3, length = 1000)
    psd(rs, tlist; f_min = 5.0, f_max = 100.0) = ensemble_psd(rs, tlist; f_min, f_max)
    t_jitter = collect(tlist)
    t_jitter[500] += 1e-9  # 1e-6 dt
    @test_throws ArgumentError psd(rs, t_jitter)
    @test_throws ArgumentError psd(rs, reverse(tlist))
    @test_throws ArgumentError psd(rs, [0.0])
    @test_throws ArgumentError psd(rs, Float64[])
    @test_throws ArgumentError psd(NoiseRealization[], tlist)
    # above the Nyquist frequency of 500 Hz
    @test_throws ArgumentError psd(rs, tlist; f_min = 600.0, f_max = 1000.0)

end
