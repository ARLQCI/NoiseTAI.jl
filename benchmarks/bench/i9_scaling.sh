source $(dirname $0)/../i9_env.sh
uptime; lscpu -e=CPU,CORE,SOCKET,NODE | head -20
taskset -c 2 julia --startup-file=no -t1 --project=env_finufft bench/uniform.jl 2>&1 | grep -v check_sigma
taskset -c 2 julia --startup-file=no -t1 --project=env_base bench/rest_of_package.jl
julia --startup-file=no -t8 --project=env_finufft bench/hidden_threads.jl 2>&1 | grep -v "^FINUFFT_PLAN"
uptime
taskset -c 0-7 julia --startup-file=no -t8 --project=env_base bench/scaling.jl 1,2,4,6,8
echo "=== with hyperthreads"
julia --startup-file=no -t16 --project=env_base bench/scaling.jl 1,8,16 | head -24
for t in 1 8; do for e in base prop; do taskset -c 0-7 julia --startup-file=no -t$t --project=env_$e bench/ensemble.jl 2000 8192 32; done; done
bash bench/oversub.sh 8
uptime
