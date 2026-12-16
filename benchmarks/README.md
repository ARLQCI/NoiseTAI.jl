# Benchmarks and prototypes

This folder records how the evaluation of noise traces was optimized, and how its speed compares with the Fortran program `noise_TAI.f`. The results are summarized in [`notes/performance.md`](notes/performance.md). The folder exists only on the branch `performance-prototypes`, which is not meant to be merged into `master`.

The scripts are kept for reference and are not tested. They were written for temporary folders, so paths need adjusting before a rerun.

- `notes`: the comparison with the Fortran program, and the alternatives that were measured, such as a non-uniform FFT.
- `proto`: prototypes of the evaluation. `direct.jl` became `src/kernel.jl`, `nufft_fftw.jl` is the non-uniform FFT based on FFTW.jl, `finufft_ext.jl` uses FINUFFT.jl, and `recursion.jl` has the recursion for the phase factors.
- `bench`: scripts for the comparison of the prototypes, the thread scaling, and several processes on one machine. They need one of the environments `env_*`. The file `i9_env.sh`, which some of them load, is not included. It only set the paths for Julia on that machine.
- `checks`: scripts that compare two versions of the package, with an environment as the argument. `dc8.jl` times a trace of 200 ms for the spectrum of the DC-8.
- `fortran`: `make_timed.py` adds timers to `noise_TAI.f`, which is not included here, and `run.sh` runs the result.
- `results`: raw output. The files that begin with `i9` are from an Intel i9-9900 under Linux, the others from an Apple M4 Max.
