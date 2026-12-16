# One worker of a multi-process test: ns per (M N) for the proposed kernel and the current one, repeated for ~3 s each
include("common.jl"); include("../proto/direct.jl")
r = typical(2000); T = Direct.make_terms(r); tl = (0:2047) .* 2.5e-5; a = zeros(2,2048); u = zeros(2,2048); s = zeros(2,2048)
serial_current!(a,u,s,r,tl) = for i in eachindex(tl); x,y,z = r(tl[i]); a[1,i]=x[1]; a[2,i]=x[2]; u[1,i]=y[1]; u[2,i]=y[2]; s[1,i]=z[1]; s[2,i]=z[2]; end
med(f, tot) = (f(); v = Float64[]; t0 = time(); while time() - t0 < tot; push!(v, @elapsed f()); end; sort!(v); v[end÷2+1])
while time() < parse(Float64, ARGS[1]); sleep(0.001); end   # common start
t1 = med(() -> Direct.evaluate!(a,u,s,T,tl), 3.0); while time() < parse(Float64, ARGS[1]) + 4; sleep(0.001); end
t2 = med(() -> serial_current!(a,u,s,r,tl), 3.0)
@printf("%.3f %.3f\n", 1e9t1/2000/2048, 1e9t2/2000/2048)
