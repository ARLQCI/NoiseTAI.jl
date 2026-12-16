#!/bin/bash -l
module load intel-oneapi/full >/dev/null 2>&1
cd "$(dirname "$0")"; uptime
for b in t_gf_def t_gf_O2 t_gf_fast t_ifort_def t_ifort_O0 t_ifort_O2 t_ifort_O3x t_ifx_O2mkl t_ifx_O3x; do for c in "15 2000" "20 50" "14 20000"; do REPS=3 taskset -c 2 ./run.sh $b $c; done; done
echo "== like-for-like kernels"
ifort -O2 like_x86.f90 -o l_ifort_O2; ifort -O3 -xHost like_x86.f90 -o l_ifort_O3x; gfortran -O2 like_x86.f90 -o l_gf_O2; gfortran -O3 -march=native -ffast-math like_x86.f90 -o l_gf_fast
for b in l_gf_O2 l_gf_fast l_ifort_O2 l_ifort_O3x; do echo "-- $b"; for c in "2000 24000" "50 1048576" "20000 2400"; do taskset -c 2 ./$b $c; done; done
uptime
