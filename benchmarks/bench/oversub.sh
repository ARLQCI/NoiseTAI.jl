# total wall time for P processes x 100 realizations, each process with T Julia threads
P=$1; cd $(dirname $0)/..
for cfg in "1 false" "8 false" "8 true"; do set -- $cfg
  T0=$(python3 -c "import time;print(time.time()+12)")
  for i in $(seq $P); do julia --startup-file=no -t$1 --project=env_prop bench/oversub_worker.jl $T0 $2 100 & done |
  awk -v c="$cfg" -v P=$P '{if($1>m)m=$1; if($2>l)l=$2} END{printf "%d processes, (-t, use_threads)=(%s): %.2f s for %d realizations, slowest single trace %.1f ms\n",P,c,m,P*100,1e3*l}'
done
