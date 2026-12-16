source $(dirname $0)/../i9_env.sh
for e in base prop; do
  julia --startup-file=no --project=env_$e bench/nofma.jl 2>/dev/null
  julia --startup-file=no -C x86-64 --project=env_$e bench/nofma.jl 2>/dev/null
  for T in "generic" "generic;haswell,clone_all"; do JULIA_CPU_TARGET="$T" julia --startup-file=no --project=env_$e bench/nofma.jl 2>/dev/null; done
done
