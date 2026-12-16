import Pkg; Pkg.activate(ARGS[1]; io=devnull); using NoiseTAI
r = NoiseRealization(1, f->1/f, Band(0.01,1e4,5000))
for N in (1,2,4,8,16,65,150); tl=collect(range(0,0.1;length=max(N,2)))[1:N]; a=zeros(2,N);u=zeros(2,N);s=zeros(2,N)
 evaluate!(a,u,s,r,tl); println("N=",N," ",round(minimum(@elapsed(evaluate!(a,u,s,r,tl)) for _ in 1:200)*1e9/(5000N),digits=2)," ns"); end
println("r(t) allocs ", (f(r)=(@allocated r(0.1)); f(r); f(r)))
try NoiseRealization(1, f->1/f, [Band(1.0,2.0,3)]) catch e; println(first(sprint(showerror,e),150)) end
