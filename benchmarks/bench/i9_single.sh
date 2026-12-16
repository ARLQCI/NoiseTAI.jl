source $(dirname $0)/../i9_env.sh
J="taskset -c 2 julia --startup-file=no -t1"
uptime
$J --project=env_base bench/kernelA.jl
$J --project=env_base bench/tune2.jl
for e in simd sleef lv; do $J --project=env_$e bench/over_sinusoids.jl $e 2>&1 | grep -E "ns |ERROR"; done
$J --project=env_base bench/accuracy_direct.jl
$J --project=env_base bench/check_direct.jl
for e in base prop; do $J --project=env_$e bench/hash.jl; done
uptime
