<!--
SPDX-FileCopyrightText: © 2026 Michael Goerz <mail@michaelgoerz.net>

SPDX-License-Identifier: MIT OR CC-BY-4.0
-->

# Example data

Measured acceleration spectra of four platforms, used by the tests and by the examples in the documentation. They are not part of the package API.

Each file in `platforms/` has two whitespace-separated columns, the frequency in Hz and the one-sided acceleration power spectral density in (m/s²)²/Hz, after a header of `#` comment lines that names the source, how the values were extracted from it, and any unit conversion.

| Files | Platform | Source |
|:------|:---------|:-------|
| `van_ducato_borocz2020_{lateral,longitudinal}_run{1,2,3}.dat` | Fiat Ducato van, cargo floor, three runs | P. Böröcz and B. Molnár, Appl. Sci. 10, 7821 (2020), Fig. 6 |
| `dc8_handbook_{cabin,cargo}_*.dat` | NASA DC-8 aircraft, five locations | NASA DC-8 Airborne Science Experimenter Handbook (2011), Fig. 5-1 |
| `ship_aectp200_f70_frigate.dat` | F70 frigate | NATO AECTP 200, Ed. 3 (2006), Leaflet 248/1, Fig. 2b |
| `iss_sams_lab1p4_baseline.dat` | International Space Station, US Lab | NASA GRC PIMS, SAMS TSH-ES S/N 20 one-third-octave analysis (2022) |

## Licenses

The header of each file has its license as an [SPDX](https://spdx.dev) identifier. The full texts are in the [`LICENSES`](../LICENSES) folder.

- The van spectra (`van_ducato_borocz2020_*.dat`) are adapted from a figure of an article published under [`CC-BY-4.0`](https://creativecommons.org/licenses/by/4.0/deed.en), and have the same license. To reuse them, credit P. Böröcz and B. Molnár. The headers describe the digitization and the conversion of units.
- The DC-8 and space station spectra (`dc8_handbook_*.dat`, `iss_sams_lab1p4_baseline.dat`) are read from figures in publications of NASA. The extraction of the data is dedicated to the public domain under [`CC0-1.0`](https://creativecommons.org/publicdomain/zero/1.0/deed.en). This does not cover any rights in the sources.
- The frigate spectrum (`ship_aectp200_f70_frigate.dat`) is read from a figure in a NATO publication that does not state a license. Only the extraction of the data is dedicated to the public domain, see [`LicenseRef-NATO-AECTP-200`](../LICENSES/LicenseRef-NATO-AECTP-200.txt).
