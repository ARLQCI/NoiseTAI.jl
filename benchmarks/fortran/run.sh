#!/bin/bash
# usage: run.sh binary m M [fpmin fpmax dt]  -> prints minimum over REPS of trace-loop ns per (sinusoid, time)
cd "$(dirname "$0")"
b=$1; m=$2; M=$3; lo=${4:-20}; hi=${5:-1025}; dt=${6:-1d-4}
for i in $(seq ${REPS:-5}); do
printf "$m\n$dt\nacc_plane.dat\n1\n$lo $hi\n$M\n-76989321\n2.01956265143991\nx1.dat\nx2.dat\n" | ./$b | grep TIMING
done | sort -k4 -n | head -1 | awk -v b=$b -v m=$m -v M=$M '{printf "%-12s N=2^%-3d M=%-6d loop=%8.4fs  %7.3f ns/(M N)  sum(a^2)=%s\n",b,m,M,$2,$4,$5}'
