#!/bin/bash -l
module load intel-oneapi/full >/dev/null 2>&1
cd "$(dirname "$0")"
I="-132 -i4"
ifort $I noise_timed.f -o t_ifort_def
ifort $I -O0 noise_timed.f -o t_ifort_O0
ifort $I -O2 -qopt-report=5 -qopt-report-phase=vec -qopt-report-file=rep_O2.txt noise_timed.f -o t_ifort_O2
ifort $I -O3 -xHost -qopt-report=5 -qopt-report-phase=vec -qopt-report-file=rep_O3.txt noise_timed.f -o t_ifort_O3x
ifx $I -O2 noise_timed.f -o t_ifx_O2mkl -i4 -qmkl=sequential 2>&1 | tail -2
ifx $I -O3 -xHost noise_timed.f -o t_ifx_O3x
gfortran -std=legacy noise_timed.f -o t_gf_def
gfortran -std=legacy -O2 noise_timed.f -o t_gf_O2
gfortran -std=legacy -O3 -march=native -ffast-math noise_timed.f -o t_gf_fast
for b in t_*; do echo "$b: $(objdump -d $b | grep -oE 'call.*<(__svml_[a-z0-9_]+|_ZGV[a-zA-Z0-9_]+|cos|__libm_[a-z_0-9]+|pow)(@plt)?>' | sed 's/.*</</' | sort | uniq -c | tr '\n' ' ')"; done
ldd t_ifort_O3x | head; ldd t_gf_fast | grep mvec
L=$(grep -n 'DO nt=1,ntmax' noise_timed.f | sed -n 2p | cut -d: -f1); echo "trace loop line $L"
for f in rep_O2.txt rep_O3.txt; do echo == $f; grep -A22 "LOOP BEGIN at noise_timed.f($L," $f | head -60; done
