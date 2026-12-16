# Performance of the evaluation

A noise trace is a sum of $M$ sinusoids at $N$ times, so its cost is proportional to $MN$. This note compares the package with the Fortran program `noise_TAI.f` and records the alternatives that were measured. All times are for one thread, in ns per sinusoid and time, unless stated otherwise. They are the minimum of several runs. The scripts and raw results are in the folders next to this one, see `../README.md`.

The machines are a laptop with an Apple M4 Max (ARM, gfortran 16.2) and a workstation with an Intel i9-9900 (x86 with AVX2, ifort 2021.6, gfortran 14.2), both with Julia 1.13.0.

## Where the time goes

Everything that is done once per sinusoid does not matter. For $M = 20{,}000$ and $N = 24{,}000$, the package takes 0.4 ms to draw the sinusoids and 0.7 ms for their amplitudes, and 570 ms to evaluate only the acceleration.

The same holds for `noise_TAI.f`. It draws a frequency between 0 and the upper limit of the band, and repeats this if the result is below the lower limit. For a band from 20 to 1025 Hz, this takes 1.02 draws per sinusoid on average. The linear search in the table of the spectrum also runs only once per sinusoid. The direct draw within the band in the package is thus not a reason for a difference in speed.

Fewer sinusoids are the simplest way to a faster evaluation. With logarithmic sampling, or with several bands, a wide spectrum needs fewer of them for the same accuracy at low frequencies, where uniform sampling places almost none. The functions `restrict` and `select_bands` leave out the sinusoids that do not matter for a given quantity.

## Comparison with the Fortran program

Only the loop that generates the trace counts for `noise_TAI.f`, not the Fourier transform or the output files. It computes one component of the acceleration and of the displacement. The package computes the x and y components.

| Program | Quantities | M4 Max | i9-9900 |
|:--------|:-----------|-------:|--------:|
| `noise_TAI.f`, gfortran without options | $a$, $s$ | 10.4 | 26.3 |
| `noise_TAI.f`, gfortran `-O2` | $a$, $s$ | 3.0 | 9.9 |
| `noise_TAI.f`, gfortran `-O3 -ffast-math` for the native CPU | $a$, $s$ | 2.7 | 1.7 |
| `noise_TAI.f`, ifort without options | $a$, $s$ | | 2.9 |
| `noise_TAI.f`, ifort `-O3 -xHost` | $a$, $s$ | | 1.4 |
| Package with the `sincos` of Julia (before) | $\vec a$, $\vec u$, $\vec s$ | 6 to 12 | 14 |
| Package | $\vec a$, $\vec u$, $\vec s$ | 1.6 | 2.1 |
| Package | $\vec a$, $\vec s$ | 1.3 | 1.5 |
| Package | $\vec a$ | 1.2 | 1.3 |

The speed of the Fortran program depends on whether the compiler replaces the cosine in the loop by one that handles several numbers at once. Both ifort builds do, and gfortran only with `-ffast-math` on Linux. The package has such a function of its own, see the comments in `src/kernel.jl`.

The Fortran program adds one sinusoid after the other to the whole trace, which does not fit into the fastest caches of the CPU if it is long. This costs little: a trace with $2^{20}$ times took at most 6% longer per sinusoid and time than one with $2^{14}$.

A trace of 200 ms for the spectrum of the DC-8, on the M4 Max, in seconds (the package for $\vec a$, $\vec u$, and $\vec s$, including the random draws):

| $N$ | $M$ | Fortran, no options | Fortran, `-O2` | Package before | Package | Package, 12 threads |
|----:|----:|--------------------:|---------------:|---------------:|--------:|--------------------:|
| 2,048 | 5,000 | 0.107 | 0.031 | 0.115 | 0.017 | 0.0017 |
| 2,048 | 50,000 | 1.06 | 0.31 | 1.29 | 0.17 | 0.016 |
| 32,768 | 50,000 | 16.4 | 4.7 | 19.5 | 2.6 | 0.25 |

## Accuracy and reproducibility

The error of the acceleration, relative to its rms, is below $10^{-14}$ for times up to $10^8$ s. With the `sincos` of Julia, it grew with the time, from $2 \times 10^{-13}$ near zero to $6 \times 10^{-9}$ at $10^4$ s, from the rounding of the argument $\omega t$.

The results have the same bits on both machines. On a CPU without instructions for a fused multiply-add (x86 CPUs from before 2013, or Julia started with `-C x86-64`), they differ in the last digits, and the evaluation takes 5 to 7 ns.

## Threads

With `use_threads=true`, a trace with $M = 20{,}000$ and $N = 24{,}000$ was 3.8 times faster with 4 threads and 6.8 times with 8, on the 8 cores of the i9-9900. The memory bandwidth is not a limit, even for $M = 10^6$. For an ensemble, running whole realizations in parallel was as fast or faster. On these 8 cores, eight processes with `use_threads=true` and eight threads each took 17 to 23% longer for the same work than eight processes with `use_threads=false`.

## Non-uniform FFT

On a uniform time grid $t_n = t_0 + n \Delta t$ with $n = 0, \dots, N-1$, each sinusoid is the real or imaginary part of

$$c_k e^{i \omega_k t_n} = c_k e^{i \omega_k t_0} e^{i x_k n}, \qquad x_k = \omega_k \Delta t \bmod 2\pi,$$

where $c_k$ contains the amplitude, the direction, and the phase $\varphi_k$. The sum over $k$ is a non-uniform fast Fourier transform (NUFFT) of type 1, with a cost of $O(M + N \log N)$. The noise model does not change: the frequencies are not moved to a grid, and those above the Nyquist frequency are also exact, since $x_k$ is only needed modulo $2\pi$. The x and y components of $\vec a$, $\vec u$, and $\vec s$ are six transforms that share one plan. If the times consist of several uniform segments, each segment is a separate transform. Arbitrary times need a transform of type 3.

A prototype of 90 lines based on FFTW.jl took 3 ms for the acceleration with $M = 20{,}000$ and $N = 24{,}000$, plus 1 ms for the plan, instead of 0.57 s. It is faster than the direct sum from about $N = 4096$ for $M = 100$, $N = 1024$ for $M = 1000$, and $N = 256$ for $M = 10{,}000$. FINUFFT.jl was about as fast, and its type 3 transform took 2.3 ms for arbitrary times, with an error of $2 \times 10^{-11}$. By default, it uses several threads (`nthreads=1` prevents this).

The package does not use the NUFFT, because the result would differ from `r(t)` in the last digits and would depend on how the times are split into segments. It would pay off for large ensembles if the simulation that uses a trace takes much less than a second.

## Other methods for uniform grids

On a uniform grid, the factor $e^{i \omega_k t_n}$ follows from the one at the previous time by a multiplication with $e^{i \omega_k \Delta t}$, without a sine or cosine. The rounding errors add up, so the factor has to be computed directly again after some number of steps. With 512 steps, this takes 0.47 ns for $\vec a$, $\vec u$, and $\vec s$ on the M4 Max, 3.4 times faster than the direct sum. Writing the sum as a matrix product for BLAS takes 0.54 ns. The cost of both is still proportional to $MN$, so for long traces they are much slower than the NUFFT.
