# SPDX-FileCopyrightText: © 2026 Michael Goerz <mail@michaelgoerz.net>
#
# SPDX-License-Identifier: MIT

using Test

using NoiseTAI:
    ContinuedPSD,
    HystereticIsolator,
    ModelDensity,
    PSDData,
    TransferFunction,
    ViscousIsolator,
    deformation_density,
    deformation_share,
    full_density,
    power_transfer,
    psd_envelope,
    rms_acceleration,
    rms_displacement,
    translation_density,
    transmissibility
import NoiseTAI

include("reference_platforms.jl")
import .ReferencePlatforms as Ref_

isdefined(@__MODULE__, :PLATFORMS) || include("platforms.jl")


const REF_PLATFORMS = Dict(
    name => p for
    (name, p) in zip(("van", "dc8", "frigate", "iss"), Ref_.platforms(PLATFORM_DATA))
)
const ISOLATORS =
    Dict("none" => nothing, "elastomer" => ELASTOMER_MOUNT, "minus_k" => MINUS_K_BM4)


model_density(name, iso; share = identity) = share(
    ModelDensity(
        ContinuedPSD(
            PLATFORMS[name].psd;
            f_rb = PLATFORMS[name].f_rb,
            σ_rb = PLATFORMS[name].sigma_rb
        );
        isolator = ISOLATORS[iso],
        f_el = PLATFORMS[name].f_el
    )
)


@testset "model density against the reference" begin
    # Every platform and isolator on a log grid over 10⁻² to 10⁵ Hz, at every
    # fourth sample frequency, and one ulp on either side of the edges of the
    # measured range: the package must reproduce the reference to rounding.
    ref_isolators =
        Dict("none" => nothing, "elastomer" => Ref_.ELASTOMER, "minus_k" => Ref_.MINUS_K)
    max_rel = 0.0
    n = 0
    for name in keys(PLATFORMS), iso in keys(ISOLATORS)
        S = model_density(name, iso)
        ref = REF_PLATFORMS[name]
        f_e, f_max = first(ref.f), last(ref.f)
        f = [
            exp10.(range(-2, 5; length = 701))
            ref.f[1:4:end]
            prevfloat(f_e)
            nextfloat(f_e)
            prevfloat(f_max)
            nextfloat(f_max)
        ]
        for x in f
            S_ref = Ref_.model_density(ref, ref_isolators[iso], x)
            max_rel = max(max_rel, abs(S(x) - S_ref) / S_ref)
            n += 1
        end
    end
    @test n > 10_000
    @test max_rel ≤ 1e-12  # bitwise without --check-bounds=yes
end


@testset "PSDData against the reference" begin

    for (name, p) in PLATFORMS
        ref = REF_PLATFORMS[name]
        @testset "$name: nodes and envelope" begin
            @test p.psd.f == ref.f
            @test p.psd.S == ref.S
        end
        @testset "$name: log-log interpolation" begin
            f = ref.f
            x = sort(
                vcat(f, sqrt.(f[1:(end-1)] .* f[2:end]), f[1:(end-1)] .+ 1e-3 .* diff(f))
            )
            @test all(p.psd(xi) == Ref_.interp_loglog(f, ref.S, xi) for xi in x)
        end
        @testset "$name: rms" begin
            @test p.psd.rms == Ref_.rms_loglog(ref.f, ref.S)
        end
        @testset "$name: upper slope" begin
            @test NoiseTAI.upper_slope(p.psd.f, p.psd.S) == Ref_.upper_slope(ref.f, ref.S)
        end
    end

    @testset "out of range" begin
        psd = PLATFORMS["van"].psd
        @test_throws ErrorException psd(psd.f_min / 2)
        @test_throws ErrorException psd(2 * psd.f_max)
    end

    @testset "partial-band rms is additive" begin
        psd = PLATFORMS["dc8"].psd
        f_split = 123.456  # between nodes
        lo = rms_acceleration(psd; f_min = 0.0, f_max = f_split)
        hi = rms_acceleration(psd; f_min = f_split, f_max = Inf)
        @test lo^2 + hi^2 ≈ psd.rms^2 rtol = 1e-13
        # a single segment, against direct quadrature of the power law
        i = 100
        a = psd.f[i] + 0.25 * (psd.f[i+1] - psd.f[i])
        b = psd.f[i] + 0.75 * (psd.f[i+1] - psd.f[i])
        quad =
            sum(psd(x) for x in range(a, b; length = 200_001)[1:(end-1)]) * (b - a) /
            200_000
        @test rms_acceleration(psd; f_min = a, f_max = b)^2 ≈ quad rtol = 1e-4
    end

    @testset "array constructor validates input" begin
        @test_throws ArgumentError PSDData([1.0, 2.0], [1.0])
        @test_throws ArgumentError PSDData([2.0, 1.0], [1.0, 1.0])
        @test_throws ArgumentError PSDData([1.0, 2.0], [1.0, 0.0])
        @test_throws ArgumentError PSDData([0.0, 2.0], [1.0, 1.0])
        @test_throws ArgumentError PSDData([1.0], [1.0])
    end

    @testset "reading a file" begin
        file = tempname()
        write(file, "# comment\n\n1.0 2.0\n10.0 0.2d0\n100.0 2.0e-2\n")
        psd = PSDData(file; acceleration_unit = 9.80665)
        rm(file)
        @test psd.f == [1.0, 10.0, 100.0]
        @test psd.S ≈ [2.0, 0.2, 0.02] .* 9.80665^2 rtol = 1e-15
        @test psd.n_samples == 3
        @test (psd.f_min, psd.f_max) == (1.0, 100.0)
    end

    @testset "range and band rms" begin
        psd = PSDData([1.0, 10.0, 100.0], [1.0, 1.0, 0.01])
        @test_throws ErrorException psd(0.5)
        @test_throws ErrorException psd(101.0)
        @test psd(1.0) == 1.0
        @test rms_acceleration(psd) == psd.rms
        @test rms_acceleration(psd; f_min = 0.1, f_max = 1e3) ≈ psd.rms rtol = 1e-14
        @test rms_acceleration(psd; f_min = 1.0, f_max = 10.0) ≈ 3.0 rtol = 1e-14
        @test rms_acceleration(psd; f_min = 200.0, f_max = 300.0) == 0.0
    end

    @testset "power-law segment with slope -1" begin
        psd = PSDData([1.0, 10.0], [1.0, 0.1])
        @test psd.rms^2 ≈ log(10.0) rtol = 1e-12
        @test rms_displacement(psd)^2 ≈ (1 - 1e-4) / 4 / (2π)^4 rtol = 1e-12
    end

end


@testset "continuations" begin

    for (name, p) in PLATFORMS
        ref = REF_PLATFORMS[name]
        S_PSD = ContinuedPSD(p.psd; f_rb = p.f_rb, σ_rb = p.sigma_rb)
        f_e = p.psd.f_min
        f_max = p.psd.f_max
        @testset "$name: low continuation" begin
            for f in exp10.(range(log10(f_e) - 6, log10(f_e); length = 50))[1:(end-1)]
                @test S_PSD(f) ==
                      Ref_.low_continuation(f, f_e, p.psd.S[1], p.f_rb, p.sigma_rb)
                @test S_PSD(f) ==
                      NoiseTAI.low_continuation(f, f_e, p.psd.S[1], p.f_rb, p.sigma_rb)
            end
            # meets the first sample, falls as f² toward zero
            @test S_PSD(prevfloat(f_e)) ≈ p.psd.S[1] rtol = 1e-12
            f₁ = 1e-6 * p.f_rb
            @test S_PSD(f₁ / 2) / S_PSD(f₁) ≈ 1 / 4 rtol = 1e-5
            # level S_rb = σ_rb²/f_rb at f_rb
            @test S_PSD(p.f_rb) ≈ p.sigma_rb^2 / p.f_rb rtol = 1e-12
        end
        @testset "$name: upper continuation" begin
            b = S_PSD.upper_slope
            @test S_PSD(nextfloat(f_max)) ≈ p.psd.S[end] rtol = 1e-12
            @test S_PSD(100 * f_max) ≈ p.psd.S[end] * 100.0^b rtol = 1e-12
        end
    end

    @testset "slopes and exponents" begin
        @test ContinuedPSD(PLATFORMS["iss"].psd; f_rb = 1.8e-4, σ_rb = 1e-5).upper_slope ==
              0.0
        S_dc8 = ContinuedPSD(PLATFORMS["dc8"].psd; f_rb = 0.24, σ_rb = 0.05)
        @test S_dc8.xi ≈ 0.605 atol = 1e-3
        # σ_rb is a level parameter: the continuation of the DC-8 carries 3.4 σ_rb
        cont_rms = rms_acceleration(S_dc8; f_min = 1e-8, f_max = S_dc8.psd.f_min)
        @test cont_rms / 0.05 ≈ 3.44 atol = 0.01
    end

    @testset "ASCII keyword sigma_rb" begin
        psd = PLATFORMS["van"].psd
        S_ascii = ContinuedPSD(psd; f_rb = 0.2, sigma_rb = 0.7)
        S_unicode = ContinuedPSD(psd; f_rb = 0.2, σ_rb = 0.7)
        @test S_ascii.sigma_rb == S_unicode.sigma_rb == 0.7
        @test S_ascii(0.5) == S_unicode(0.5)
        @test_throws UndefKeywordError(:sigma_rb) ContinuedPSD(psd; f_rb = 0.2)
    end

    @testset "no continuation exists" begin
        psd = PLATFORMS["van"].psd
        err = try
            ContinuedPSD(psd; f_rb = 0.2, σ_rb = 1e-4)
        catch exc
            exc
        end
        @test err isa ArgumentError
        @test occursin("2 S_rb x_e² / S_e", err.msg)
        @test_throws ArgumentError ContinuedPSD(psd; f_rb = 2.0, σ_rb = 0.7)
        @test_throws ArgumentError NoiseTAI.low_continuation(0.1, 1.0, 1.0, 0.2, 1e-6)
    end

end


@testset "isolators" begin

    f = exp10.(range(-3, 5; length = 801))
    @testset "hysteretic" begin
        for (iso, ref) in ((ELASTOMER_MOUNT, Ref_.ELASTOMER), (MINUS_K_BM4, Ref_.MINUS_K))
            @test all(transmissibility(iso, x) == ref.transmissibility(x) for x in f)
            @test all(power_transfer(iso, x) == Ref_.power_transfer(ref, x) for x in f)
            @test all(iso(x) == power_transfer(iso, x) for x in f)
        end
        @test power_transfer(ELASTOMER_MOUNT, 0.0) == 1 + 1e-4
    end
    @testset "viscous" begin
        iso = ViscousIsolator(; f₀ = 1.0, Q = 3.0, floor = 8e-3)
        ref(x) = Ref_.transmissibility_viscous(x, 1.0, 3.0)
        @test all(transmissibility(iso, x) == ref(x) for x in f)
        @test all(power_transfer(iso, x) == ref(x)^2 + 8e-3^2 for x in f)
        # peak near f₀ of height ≈ Q
        @test transmissibility(iso, 1.0) ≈ sqrt(1 + 9) rtol = 1e-12
    end
    @testset "user transfer function" begin
        iso = TransferFunction(x -> 1 / (1 + x^2))
        @test power_transfer(iso, 2.0) == 0.2
        @test transmissibility(iso, 2.0) == sqrt(0.2)
    end
    @testset "keyword is loss_factor" begin
        iso = HystereticIsolator(; f₀ = 12.0, loss_factor = 0.5, floor = 1e-2)
        @test iso == ELASTOMER_MOUNT
    end
    @testset "ASCII keyword f_0" begin
        @test HystereticIsolator(; f_0 = 12.0, loss_factor = 0.5) ==
              HystereticIsolator(; f₀ = 12.0, loss_factor = 0.5)
        @test ViscousIsolator(; f_0 = 1.0, Q = 3.0) == ViscousIsolator(; f₀ = 1.0, Q = 3.0)
        @test HystereticIsolator(; f₀ = 12.0, loss_factor = 0.5).f_0 == 12.0
        @test ViscousIsolator(; f₀ = 1.0, Q = 3.0).f_0 == 1.0
        @test_throws UndefKeywordError(:f_0) HystereticIsolator(; loss_factor = 0.5)
        @test_throws UndefKeywordError(:f_0) ViscousIsolator(; Q = 3.0)
    end
    @testset "invalid parameters" begin
        for f₀ in (0.0, -12.0, Inf, NaN)
            @test_throws ArgumentError HystereticIsolator(; f₀, loss_factor = 0.5)
            @test_throws ArgumentError ViscousIsolator(; f₀, Q = 3.0)
        end
        for loss_factor in (-0.5, Inf, NaN)
            @test_throws ArgumentError HystereticIsolator(; f₀ = 12.0, loss_factor)
        end
        for Q in (0.0, -3.0, NaN)
            @test_throws ArgumentError ViscousIsolator(; f₀ = 1.0, Q)
        end
        for floor in (-1e-2, Inf, NaN)
            @test_throws ArgumentError HystereticIsolator(;
                f₀ = 1.0,
                loss_factor = 0.5,
                floor
            )
            @test_throws ArgumentError ViscousIsolator(; f₀ = 1.0, Q = 3.0, floor)
        end
        # without damping
        @test transmissibility(HystereticIsolator(; f₀ = 1, loss_factor = 0), 2) ≈ 1 / 3
        @test transmissibility(ViscousIsolator(; f₀ = 1, Q = Inf), 2) ≈ 1 / 3
    end

end


@testset "model density parts" begin

    S = model_density("van", "elastomer")
    S_full = full_density(S)
    S_tr = translation_density(S)
    @test deformation_density(S_tr) == S
    f = exp10.(range(-2, 5; length = 701))

    @testset "deformation + translation amplitudes = full" begin
        @test all(sqrt(S(x)) + sqrt(S_tr(x)) ≈ sqrt(S_full(x)) for x in f)
    end
    @testset "shares" begin
        f_el = 22.0
        @test all(S(x) ≈ deformation_share(x, f_el)^2 * S_full(x) for x in f)
        # `1 - deformation_share` cancels for f ≫ f_el; compare in BigFloat
        @test all(
            S_tr(x) ≈ Float64((1 - deformation_share(big(x), f_el))^2) * S_full(x) for
            x in f
        )
        @test deformation_share(f_el, f_el) ≈ 1 / √2
        @test deformation_share(3.0, 0.0) == 1.0
        @test deformation_share(1e100, 1.0) == 1.0  # no overflow
        @test deformation_share(0.0, 1.0) == 0.0
    end
    @testset "translation density far above f_el" begin
        # (1 - α_el)² ≈ f_el⁸ / (4 f⁸), far below the rounding of 1 - α_el
        f_el = 22.0
        for x in (1e3, 1e4)
            @test S_tr(x) / S_full(x) ≈ f_el^8 / (4 * x^8) rtol = 1e-6
        end
        S_dc8 = model_density("dc8", "none")
        @test rms_acceleration(translation_density(S_dc8); f_min = 0.01, f_max = 1e4) ≈
              rms_acceleration(translation_density(S_dc8); f_min = 0.01, f_max = 100.0) rtol =
            1e-6
    end
    @testset "no split, no isolator" begin
        S_PSD = ContinuedPSD(PLATFORMS["van"].psd; f_rb = 0.2, σ_rb = 0.7)
        S_plain = ModelDensity(S_PSD)
        @test all(S_plain(x) == S_PSD(x) for x in f)
        @test all(translation_density(S_plain)(x) == 0.0 for x in f)
    end
    @testset "isolators in series and callables" begin
        S_PSD = ContinuedPSD(PLATFORMS["van"].psd; f_rb = 0.2, σ_rb = 0.7)
        S_two = ModelDensity(S_PSD; isolator = (ELASTOMER_MOUNT, MINUS_K_BM4))
        S_one = ModelDensity(S_PSD; isolator = ELASTOMER_MOUNT)
        S_fn = ModelDensity(S_PSD; isolator = x -> power_transfer(MINUS_K_BM4, x))
        @test all(S_two(x) ≈ S_one(x) * MINUS_K_BM4(x) for x in f)
        @test all(S_fn(x) ≈ S_PSD(x) * MINUS_K_BM4(x) for x in f)
    end
    @testset "asymptotics toward f = 0" begin
        f₁ = 1e-6
        @test S(f₁ / 2) / S(f₁) ≈ 2.0^-6 rtol = 1e-4
        @test S_tr(f₁ / 2) / S_tr(f₁) ≈ 2.0^-2 rtol = 1e-4
    end

end


@testset "breakpoints" begin

    p = PLATFORMS["van"]
    S_PSD = ContinuedPSD(p.psd; f_rb = p.f_rb, σ_rb = p.sigma_rb)
    S = ModelDensity(S_PSD; isolator = ELASTOMER_MOUNT, f_el = 22.0)
    @test NoiseTAI.breakpoints(p.psd) == p.psd.f
    @test sort(unique(NoiseTAI.breakpoints(S))) == sort(unique([p.psd.f; 0.2; 12.0; 22.0]))
    @test NoiseTAI.breakpoints(ModelDensity(S_PSD)) == NoiseTAI.breakpoints(S_PSD)
    @test isempty(NoiseTAI.breakpoints(f -> 1.0))

end


@testset "band diagnostics" begin

    @testset "numerical integration matches exact log-log integral" begin
        for (name, p) in PLATFORMS
            S = ModelDensity(ContinuedPSD(p.psd; f_rb = p.f_rb, σ_rb = p.sigma_rb))
            a, b = p.psd.f_min, p.psd.f_max
            @test rms_acceleration(S; f_min = a, f_max = b) ≈ p.psd.rms rtol = 1e-9
            @test rms_displacement(S; f_min = a, f_max = b) ≈ rms_displacement(p.psd) rtol =
                1e-9
            c = sqrt(a * b)
            @test rms_acceleration(S; f_min = c, f_max = b) ≈
                  rms_acceleration(p.psd; f_min = c, f_max = b) rtol = 1e-9
        end
    end

    @testset "closed forms" begin
        # S = f⁻² on [1, 10]: ∫S = 0.9, ∫S/(2πf)⁴ = (1 - 10⁻⁵)/5/(2π)⁴
        S(f) = f^-2
        @test rms_acceleration(S; f_min = 1.0, f_max = 10.0)^2 ≈ 0.9 rtol = 1e-10
        @test rms_displacement(S; f_min = 1.0, f_max = 10.0)^2 ≈ (1 - 1e-5) / 5 / (2π)^4 rtol =
            1e-10
        @test rms_acceleration(S; f_min = 2.0, f_max = 2.0) == 0.0
        @test_throws ArgumentError rms_acceleration(S; f_min = 0.0, f_max = 1.0)
    end

    @testset "flat upper continuation grows without bound" begin
        p = PLATFORMS["iss"]
        S = ModelDensity(ContinuedPSD(p.psd; f_rb = p.f_rb, σ_rb = p.sigma_rb))
        ms(f_max) = rms_acceleration(S; f_min = p.psd.f_max, f_max = f_max)^2
        @test ms(1e5) / ms(1e4) ≈ (1e5 - p.psd.f_max) / (1e4 - p.psd.f_max) rtol = 1e-8
    end

end
