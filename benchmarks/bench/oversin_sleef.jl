using SLEEFPirates
const VB = SLEEFPirates.VectorizationBase
@inline rd(p, k, ::Val{W}) where W = VB.Vec(ntuple(l -> (@inbounds p[k+l]), Val(W))...)
function sl!(a, P::Vector{Vector{Float64}}, N, dt, f::F, ::Val{W}) where {F,W}
    ω, φ, ax, ay, ux, uy, sx, sy = P
    z = VB.Vec(ntuple(_ -> 0.0, Val(W))...); vW = Val(W)
    for i = 1:N
        t = (i-1)*dt; x1=x2=x3=x4=x5=x6=z
        for k = 0:W:length(ω)-W
            s, c = f(muladd(rd(ω,k,vW), t, rd(φ,k,vW)))
            x1 = muladd(c, rd(ax,k,vW), x1); x2 = muladd(c, rd(ay,k,vW), x2); x3 = muladd(s, rd(ux,k,vW), x3)
            x4 = muladd(s, rd(uy,k,vW), x4); x5 = muladd(c, rd(sx,k,vW), x5); x6 = muladd(c, rd(sy,k,vW), x6)
        end
        a[1,i]=VB.vsum(x1); a[2,i]=VB.vsum(x2); a[3,i]=VB.vsum(x3); a[4,i]=VB.vsum(x4); a[5,i]=VB.vsum(x5); a[6,i]=VB.vsum(x6)
    end
end
const W = Int(VB.pick_vector_width(Float64))
report("SLEEFPirates sincos (1 ulp), W=$W", tmin(() -> sl!(a, P, N, dt, SLEEFPirates.sincos, Val(W)); reps=5, total=1.0), a)
report("SLEEFPirates sincos_fast (3 ulp), W=$W", tmin(() -> sl!(a, P, N, dt, SLEEFPirates.sincos_fast, Val(W)); reps=5, total=1.0), a)
