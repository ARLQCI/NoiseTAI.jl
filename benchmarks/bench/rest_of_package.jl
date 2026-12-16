# Cost of everything in an ensemble run except the trace kernel
include("common.jl"); include("../proto/direct.jl"); include("../proto/nufft_fftw.jl"); using Statistics
psd = psd_envelope([PSDData(f; acceleration_unit = 1.0) for f in filter(contains("van_ducato"), readdir(joinpath(ROOT, "NoiseTAI/data/platforms"); join = true))]...)
S = ModelDensity(ContinuedPSD(psd; f_rb = 0.5, sigma_rb = 1.0); f_el = 22.0)
for (M, N) in ((20_000, 24_000), (50_000, 24_000))
    band = Band(0.01, 1e4, M); tl = (0:N-1) .* 2.5e-5; dt = 2.5e-5
    sinusoids = draw_sinusoids(1, band); r = NoiseRealization(sinusoids, S); x = randn(N); A = r.A
    row(nm, f) = @printf("   %-44s %9.3f ms   %9.1f KB\n", nm, 1e3tmin(f; total = 0.3), (f(); (@allocated f()) / 1024))
    println("M=$M N=$N, density with $(length(psd.f)) samples")
    row("draw_sinusoids", () -> draw_sinusoids(1, band))
    row("amplitudes: S(f_k) with ModelDensity", () -> NoiseRealization(sinusoids, S))
    row("amplitudes: S(f_k) with f -> 1.0", () -> NoiseRealization(sinusoids, f -> 1.0))
    row("hann_window", () -> NoiseTAI.hann_window(N))
    row("periodogram", () -> NoiseTAI.periodogram(x; dt))
    row("cross_periodogram", () -> NoiseTAI.cross_periodogram(x, x; dt))
    bins = NoiseTAI.log_bins(NoiseTAI.fourier_frequencies(N, dt); f_min = 50, f_max = 1e4); P = randn(N ÷ 2 + 1)
    row("log_bins (once)", () -> NoiseTAI.log_bins(NoiseTAI.fourier_frequencies(N, dt); f_min = 50, f_max = 1e4))
    row("binned", () -> NoiseTAI.binned(P, bins))
    row("uniform-grid check of ensemble_psd (once)", () -> all(abs(tl[i] - tl[i-1] - dt) <= 1e-9dt for i = 2:N))
    a = zeros(2, N); T = Direct.make_terms(r); p = NufftFFTW.Plan(N; tol = 1e-14)
    row("kernel a only: own NUFFT", () -> NufftFFTW.evaluate!(a, nothing, nothing, T, tl; plan = p))
    row("NUFFT plan (once)", () -> NufftFFTW.Plan(N; tol = 1e-14))
    @printf("   %-44s %9.3f ms\n", "kernel a only: proposed direct", 1e3tmin(() -> Direct.evaluate!(a, nothing, nothing, T, tl); reps = 1, total = 0))
    @printf("   %-44s %9.3f ms\n", "kernel a only: current", 1e3tmin(() -> evaluate!(a, nothing, nothing, r, tl); reps = 1, total = 0))
end
