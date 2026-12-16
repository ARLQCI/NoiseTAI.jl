# SPDX-FileCopyrightText: © 2026 Michael Goerz <mail@michaelgoerz.net>
#
# SPDX-License-Identifier: MIT

# Isolators and platform densities shared by the tests, built with the package
# from the measured spectra in data/platforms/. The platform parameters are
# those of ReferencePlatforms.

using NoiseTAI: ContinuedPSD, HystereticIsolator, ModelDensity, PSDData, psd_envelope

const PLATFORM_DATA = joinpath(@__DIR__, "..", "data", "platforms")

# An elastomer mount and a negative-stiffness platform (Minus K BM-4)
const ELASTOMER_MOUNT = HystereticIsolator(; f₀ = 12.0, loss_factor = 0.5, floor = 1e-2)
const MINUS_K_BM4 = HystereticIsolator(; f₀ = 0.5, loss_factor = 0.25, floor = 1e-3)


function platform_densities()
    path(name) = joinpath(PLATFORM_DATA, name * ".dat")
    van = psd_envelope(
        (
            PSDData(path("van_ducato_borocz2020_$(axis)_run$run")) for
            axis in ("lateral", "longitudinal") for run = 1:3
        )...
    )
    dc8 = psd_envelope(
        (
            PSDData(path("dc8_handbook_$loc")) for loc in
            ("cabin_fwd", "cabin_overwing", "cabin_aft", "cargo_fwd", "cargo_aft")
        )...
    )
    frigate = PSDData(path("ship_aectp200_f70_frigate"))
    iss = PSDData(path("iss_sams_lab1p4_baseline"))
    return Dict(
        "van" => (psd = van, f_rb = 0.2, sigma_rb = 0.7, f_el = 22.0),
        "dc8" => (psd = dc8, f_rb = 0.24, sigma_rb = 0.05, f_el = 2.5),
        "frigate" => (psd = frigate, f_rb = 0.1, sigma_rb = 0.5, f_el = 2.0),
        "iss" => (psd = iss, f_rb = 1.8e-4, sigma_rb = 1e-5, f_el = 0.1),
    )
end


const PLATFORMS = platform_densities()

# The deformation density of the van behind the elastomer mount
const VAN_DENSITY = ModelDensity(
    ContinuedPSD(PLATFORMS["van"].psd; f_rb = 0.2, σ_rb = 0.7);
    isolator = ELASTOMER_MOUNT,
    f_el = 22.0
)
