import Pkg; Pkg.activate(ARGS[1]; io=devnull); using NoiseTAI
best(f, n=5) = minimum(@elapsed(f()) for _ in 1:n)
S = f -> 1e-2/(1+(f/300)^2)
for (lab, b, N, dt, M) in (("20-1025 Hz", M->Band(20.0,1025.0,M; sampling=UniformSampling(), directions=FixedDirection(1,0)), 2^15, 1e-4, 2000),
                  ("0.01-1e4 Hz", M->Band(0.01,1e4,M), 24_000, 0.5/24_000, 4000), ("short, N=150", M->Band(0.01,1e4,M), 150, 1e-6, 20_000))
    r = NoiseRealization(1, S, b(M)); tl = range(0.0; step=dt, length=N); a=zeros(2,N);u=zeros(2,N);s=zeros(2,N)
    evaluate!(r,tl;a); evaluate!(a,u,s,r,tl)
    n = 1e9/(M*N)
    println(rpad(lab,14), " a,u,s: ", round(n*best(()->evaluate!(a,u,s,r,tl)),digits=2), " ns   a,s: ", round(n*best(()->evaluate!(a,nothing,s,r,tl)),digits=2), "   a: ", round(n*best(()->evaluate!(r,tl;a)),digits=2),
      "   r(t) loop: ", round(n*best(()->(x=0.0; for t in tl; x+=r(t)[1][1]; end; x)),digits=2))
end
