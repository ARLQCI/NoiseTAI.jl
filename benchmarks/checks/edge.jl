import Pkg; Pkg.activate(ARGS[1]; io=devnull); using NoiseTAI, Random
S = f -> 1/f; r = NoiseRealization(1, S, Band(1.0, 1e4, 500))
T(f, n) = println(rpad(n, 30), try repr(f()) catch e; first(sprint(showerror,e),110) end)
same(tl) = (x = evaluate(r, tl); all(r(tl[i]) == (x.a[:,i], x.u[:,i], x.s[:,i]) for i in eachindex(tl)))
T(()->size(evaluate(r, Float64[]).a), "empty tlist"); T(()->size(evaluate(r, Float64[]; use_threads=true).a), "empty, threads")
for N in (1, 63, 64, 65, 129) T(()->same(range(0, 1; length=max(N,2))[1:N]), "N=$N") end
T(()->same(shuffle(collect(-3:0.01:3))), "unsorted, negative"); T(()->same([0.1f0, 0.2f0]), "Float32"); T(()->same([0,1,2]), "Int"); T(()->same([1//3, 1//7]), "Rational")
T(()->evaluate(restrict(r, 1e5, 1e6), [0.0, 1.0]).a, "no sinusoids")
T(()->r(NaN)[1], "r(NaN)"); T(()->r(Inf)[1], "r(Inf)"); T(()->evaluate(r, [0.0, Inf]).a[1,:], "Inf in tlist")
T(()->r(1e12)[1], "r(1e12)"); T(()->r(1e20)[1], "r(1e20)")
T(()->(a=zeros(2,100); evaluate!(view(a,:,1:50), nothing, nothing, r, range(0,1;length=50)); evaluate!(view(a,:,51:100), nothing, nothing, r, range(1,2;length=50)); a == evaluate(r, vcat(range(0,1;length=50), range(1,2;length=50))).a), "segments = whole")
T(()->(tl=range(0,1;length=1000); (evaluate(r,tl;use_threads=true)==evaluate(r,tl), evaluate(r,tl).s == (s=zeros(2,1000); evaluate!(r,tl;s); s))), "threads, subset"); println("threads ", Threads.nthreads())
