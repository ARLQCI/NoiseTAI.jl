# SPDX-FileCopyrightText: © 2026 Michael Goerz <mail@michaelgoerz.net>
#
# SPDX-License-Identifier: MIT

# A minimal implementation of the model density in plain Julia, without the
# package, as the reference for test_density.jl: the package must reproduce
# these values to rounding. It also holds the parameters of the four test
# platforms, whose measured spectra are in data/platforms/.
#! format: off
module ReferencePlatforms

# Amplitude transmissibility of a viscously damped mass-spring isolator
function transmissibility_viscous(f, f₀, Q)
    r = f / f₀
    return sqrt((1 + (r / Q)^2) / ((1 - r^2)^2 + (r / Q)^2))
end

# Amplitude transmissibility of a hysteretically damped isolator
function transmissibility_hysteretic(f, f₀, ζ)
    r = f / f₀
    return sqrt((1 + ζ^2) / ((1 - r^2)^2 + ζ^2))
end

# An elastomer mount and a negative-stiffness platform (Minus K BM-4)
const ELASTOMER =
    (transmissibility = f -> transmissibility_hysteretic(f, 12.0, 0.5), floor = 1e-2)
const MINUS_K =
    (transmissibility = f -> transmissibility_hysteretic(f, 0.5, 0.25), floor = 1e-3)

power_transfer(iso, f) = iso.transmissibility(f)^2 + iso.floor^2


# Frequencies (Hz) and one-sided PSD ((m/s²)²/Hz) from a data file, skipping
# comment lines
function read_psd(path)
    rows = [parse.(Float64, split(l)) for l in eachline(path)
            if !startswith(l, "#") && !isempty(strip(l))]
    return first.(rows), last.(rows)
end

# Density at the frequency x, interpolated as a power law between the samples,
# or NaN outside the range of f
function interp_loglog(f, S, x)
    (x < first(f) || x > last(f)) && return NaN
    j = clamp(searchsortedlast(f, x), 1, length(f) - 1)
    t = log(x / f[j]) / log(f[j+1] / f[j])
    return exp((1 - t) * log(S[j]) + t * log(S[j+1]))
end

# rms of a PSD, integrated as a power law between its samples
function rms_loglog(f, S)
    total = 0.0
    for i = 1:(length(f)-1)
        f1, f2, S1, S2 = f[i], f[i+1], S[i], S[i+1]
        b = log(S2 / S1) / log(f2 / f1)
        total += abs(b + 1) < 1e-12 ? S1 * f1 * log(f2 / f1) :
                 S1 * f1 / (b + 1) * ((f2 / f1)^(b + 1) - 1)
    end
    return sqrt(total)
end

# Pointwise maximum of several PSDs on the union of their sample frequencies,
# over the range that all of them cover
function psd_envelope(paths)
    data = [read_psd(path) for path in paths]
    f_min = maximum(first(f) for (f, _) in data)
    f_max = minimum(last(f) for (f, _) in data)
    f = sort(unique(filter(x -> f_min <= x <= f_max, reduce(vcat, first.(data)))))
    S = zeros(length(f))
    for (fi, Si) in data
        for (k, x) in enumerate(f)
            S[k] = max(S[k], interp_loglog(fi, Si, x))
        end
    end
    return f, S
end

# Square of the deformation share α_el(f) = f² / √(f⁴ + f_el⁴) of the amplitude
deformation_power_share(f, f_el) = f^4 / (f^4 + f_el^4)

# Estimated density below the lower edge f_e of the measured density S_e: the
# rigid-body motion of the vehicle, with the level S_rb = σ_rb² / f_rb at the
# frequency f_rb, falling as f² below f_rb (a velocity with a flat density at
# the lowest frequencies) and as the power of f above it that meets the
# measured density at f_e:
#
#   S(f) = 2 S_rb x² / (1 + x^(2+ξ)),   x = f / f_rb.
function low_continuation(f, f_e, S_e, f_rb, σ_rb)
    S_rb = σ_rb^2 / f_rb
    x_e = f_e / f_rb
    ξ = log(2 * S_rb * x_e^2 / S_e - 1) / log(x_e) - 2
    x = f / f_rb
    return 2 * S_rb * x^2 / (1 + x^(2 + ξ))
end

# Exponent of the power law fitted to the upper decade of the density, or zero
# where the density rises toward its upper edge
function upper_slope(f, S)
    sel = f .>= last(f) / 10
    lf, lS = log.(f[sel]), log.(S[sel])
    lf0, lS0 = sum(lf) / length(lf), sum(lS) / length(lS)
    b = sum((lf .- lf0) .* (lS .- lS0)) / sum((lf .- lf0) .^ 2)
    return min(b, 0.0)
end

# The four test platforms: for the van, the envelope of the lateral and
# longitudinal floor spectra of the three runs of Böröcz and Molnár (2020), and
# for the DC-8, the envelope of the five locations of the experimenter
# handbook. The rigid-body motion below the lower edge has the frequency `f_rb`
# (Hz) and the rms acceleration `sigma_rb` (m/s²) near f_rb, and `f_el` (Hz) is the
# frequency of the lowest elastic mode.
function platforms(datadir)
    path(name) = joinpath(datadir, name * ".dat")
    f_van, S_van = psd_envelope(
        [path("van_ducato_borocz2020_$(axis)_run$run")
         for axis in ("lateral", "longitudinal") for run = 1:3])
    f_dc8, S_dc8 = psd_envelope(
        [path("dc8_handbook_$loc") for loc in
         ("cabin_fwd", "cabin_overwing", "cabin_aft", "cargo_fwd", "cargo_aft")])
    f_ship, S_ship = read_psd(path("ship_aectp200_f70_frigate"))
    f_iss, S_iss = read_psd(path("iss_sams_lab1p4_baseline"))
    return [
        (label = "Ducato van", f = f_van, S = S_van,
         f_rb = 0.2, sigma_rb = 0.7, f_el = 22.0),
        (label = "DC-8 aircraft", f = f_dc8, S = S_dc8,
         f_rb = 0.24, sigma_rb = 0.05, f_el = 2.5),
        (label = "F70 frigate", f = f_ship, S = S_ship,
         f_rb = 0.1, sigma_rb = 0.5, f_el = 2.0),
        (label = "ISS", f = f_iss, S = S_iss,
         f_rb = 1.8e-4, sigma_rb = 1e-5, f_el = 0.1),
    ]
end


# Input S(f) = F(f) α_el(f)² S_PSD(f) of the noise model for the platform `p`
# behind the isolator `iso` (or `nothing`): the measured density, continued
# below and above its range, times the power transfer function of the isolator
# and the square of the deformation share
function model_density(p, iso, f)
    S = if f < first(p.f)
        low_continuation(f, first(p.f), first(p.S), p.f_rb, p.sigma_rb)
    elseif f > last(p.f)
        last(p.S) * (f / last(p.f))^upper_slope(p.f, p.S)
    else
        interp_loglog(p.f, p.S, f)
    end
    F = iso === nothing ? 1.0 : power_transfer(iso, f)
    return F * deformation_power_share(f, p.f_el) * S
end

end  # module ReferencePlatforms
