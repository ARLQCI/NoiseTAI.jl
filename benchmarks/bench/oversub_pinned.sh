# As oversub.sh, but each of the 8 processes may only use one core (as under a batch system), or all share 8 cores
source $(dirname $0)/../i9_env.sh
for mode in own shared; do for cfg in "1 false" "8 false" "8 true"; do set -- $cfg
  T0=$(python3 -c "import time;print(time.time()+14)")
  for i in 0 1 2 3 4 5 6 7; do [ $mode = own ] && c=$i || c=0-7; taskset -c $c julia --startup-file=no -t$1 --project=env_prop bench/oversub_worker.jl $T0 $2 100 & done |
  awk -v c="$cfg" -v m0=$mode '{if($1>m)m=$1; if($2>l)l=$2} END{printf "8 processes, cores: %s, (-t, use_threads)=(%s): %.2f s for 800 realizations, slowest single trace %.1f ms\n",m0,c,m,1e3*l}'
done; done
