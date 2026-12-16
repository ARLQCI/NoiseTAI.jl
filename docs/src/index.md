```@meta
# SPDX-FileCopyrightText: © 2026 Michael Goerz <mail@michaelgoerz.net>
# SPDX-License-Identifier: MIT OR CC-BY-4.0
```

# NoiseTAI


```@eval
using Markdown
using Pkg

VERSION = Pkg.dependencies()[Base.UUID("803bf123-8e03-4514-aad8-54507f43f3b1")].version

github_badge = "[![Github](https://img.shields.io/badge/ARLQCI-NoiseTAI.jl-blue.svg?logo=github)](https://github.com/ARLQCI/NoiseTAI.jl)"

version_badge = "![v$VERSION](https://img.shields.io/badge/version-v$(replace("$VERSION", "-" => "--"))-green.svg)"

Markdown.parse("$github_badge $version_badge")
```

The NoiseTAI package generates random acceleration noise for simulations of [atom interferometers](https://en.wikipedia.org/wiki/Atom_interferometer) and other sensors aboard moving platforms, such as a van, a ship, an aircraft, or a space station. The noise has an x and a y component in a plane, and it follows a given [power spectral density](https://en.wikipedia.org/wiki/Spectral_density) (PSD), the distribution of the mean-square acceleration over frequency. The package builds this density from measured vibration spectra. From the density, it draws random samples of the noise as sums of sinusoids. Each sample, called a realization, gives the acceleration, velocity, and displacement at any time, so that a simulation of the dynamics can evaluate the noise at its own time steps. The package can also check that an ensemble of realizations reproduces the density.

The name refers to the tractor atom interferometer (TAI). The package only generates the noise; it does not simulate an interferometer.

The [Overview](overview.md) gives the formulas of the noise model and explains how the parts of the package fit together. The [Tutorial](tutorial.md) applies them step by step to the vibration of the DC-8 aircraft, from the measured spectra to an ensemble of noise traces. The [How-to guides](howto.md) show the code for common tasks, with the example spectra in the `data/platforms` folder of the repository, and the [API](api.md) page documents every function.

## Installation

```julia
using Pkg
Pkg.add(url="https://github.com/ARLQCI/NoiseTAI.jl")
```

## Units

All quantities are in SI units, as input and as output: frequencies in Hz, spectral densities in (m/s²)²/Hz, times in s, accelerations in m/s², velocities in m/s, and displacements in m. To read a measured spectrum in other units, such as g²/Hz, pass the keyword `acceleration_unit` to [`PSDData`](@ref).
