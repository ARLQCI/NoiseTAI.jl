<!--
SPDX-FileCopyrightText: © 2026 Michael Goerz <mail@michaelgoerz.net>

SPDX-License-Identifier: MIT OR CC-BY-4.0
-->

# NoiseTAI.jl

[![Stable](https://img.shields.io/badge/docs-stable-blue.svg)](https://ARLQCI.github.io/NoiseTAI.jl/stable/)
[![Dev](https://img.shields.io/badge/docs-dev-blue.svg)](https://ARLQCI.github.io/NoiseTAI.jl/dev/)
[![CI](https://github.com/ARLQCI/NoiseTAI.jl/actions/workflows/CI.yml/badge.svg)](https://github.com/ARLQCI/NoiseTAI.jl/actions/workflows/CI.yml)
[![REUSE](https://github.com/ARLQCI/NoiseTAI.jl/actions/workflows/REUSE.yml/badge.svg)](https://github.com/ARLQCI/NoiseTAI.jl/actions/workflows/REUSE.yml)
[![Coverage](https://codecov.io/github/ARLQCI/NoiseTAI.jl/branch/master/graph/badge.svg)](https://app.codecov.io/github/ARLQCI/NoiseTAI.jl)

Generate planar acceleration noise with a prescribed [power spectral density (PSD)](https://en.wikipedia.org/wiki/Spectral_density) for simulations of atom interferometers aboard moving platforms. The package builds the density from measured vibration spectra, an isolator, and the share of the motion that deforms the platform. It draws realizations of the noise as sums of random sinusoids, which a simulation can evaluate at any time, and checks an ensemble of realizations against the density. All quantities are in SI units.

## Installation

```julia
using Pkg
Pkg.add(url="https://github.com/ARLQCI/NoiseTAI.jl")
```

## Usage

Build the acceleration density of a van behind an elastomer mount from the example spectra in `data/platforms`, draw realizations, and evaluate them:

```julia
using NoiseTAI

datadir = joinpath(pkgdir(NoiseTAI), "data", "platforms")
files = [
    joinpath(datadir, "van_ducato_borocz2020_$(axis)_run$(run).dat") for
    axis in ("lateral", "longitudinal") for run = 1:3
]
psd = psd_envelope(PSDData.(files)...)
S_PSD = ContinuedPSD(psd; f_rb = 0.2, σ_rb = 0.7)  # rigid-body motion below the data
isolator = HystereticIsolator(; f₀ = 12.0, loss_factor = 0.5, floor = 1e-2)
S = ModelDensity(S_PSD; isolator, f_el = 22.0)
rms_acceleration(S; f_min = 0.01, f_max = 1e4)  # 0.259 m/s²

band = Band(; f_lo = 0.01, f_hi = 1e4, M = 20_000)
realizations = [NoiseRealization(seed, S, band) for seed = 1:100]

r = realizations[1]
(a, u, s) = r(0.1234)  # acceleration, velocity, displacement (2-vectors)

tlist = range(0.0, 0.5; length = 24_000)
(a, u, s) = evaluate(r, tlist)  # use_threads=true for all threads
```

Ensemble member `j` is the realization with the integer seed `j`, from a [StableRNGs.jl](https://github.com/JuliaRandom/StableRNGs.jl) stream that does not change between Julia versions.

See the [documentation](https://ARLQCI.github.io/NoiseTAI.jl/dev/) for the noise model, how-to guides, and the API reference.

## License

The source code of this project is licensed under the [MIT License](LICENSE). The documentation is licensed under either the MIT License or [Creative Commons (`CC-BY-4.0`)](https://creativecommons.org/licenses/by/4.0/deed.en), at your choice. The example spectra in `data/platforms` come from external sources and have their own terms, see [`data/README.md`](data/README.md#licenses). License information for all files is [automatically tracked](https://github.com/ARLQCI/NoiseTAI.jl/actions/workflows/REUSE.yml) according to [REUSE](https://reuse.software) and can be verified using the [`reuse` tool](https://github.com/fsfe/reuse-tool?tab=readme-ov-file#reuse), e.g., by running `reuse spdx`.
