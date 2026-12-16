include("tune2_kernels.jl")
using SIMD
const V{W} = Vec{W,Float64}
@inline function quadv(s₀::Vec{W}, c₀, j::Vec{W,Int64}) where W
    swap = (j & 1) != 0
    s = vifelse(swap, c₀, s₀); c = vifelse(swap, s₀, c₀)
    s = reinterpret(Vec{W,Float64}, reinterpret(Vec{W,Int64}, s) ⊻ ((j & 2) << 62))
    c = reinterpret(Vec{W,Float64}, reinterpret(Vec{W,Int64}, c) ⊻ (((j + 1) & 2) << 62))
    return s, c
end
@inline function scv(f4::Vec{W,Float64}, t, φ4) where W
    p = f4 * t; e = fma(f4, t, -p); m = (p + φ4) + MAGIC
    x = ((p - (m - MAGIC)) + φ4) + e; y = x * x
    return quadv(x * horner(y, S4), horner(y, C4), reinterpret(Vec{W,Int64}, m))
end
Q = copy(P); Q[1] = 4 .* r.sinusoids.f; Q[2] = [ (c = φ/2π; 4*(c >= 0.5 ? c - 1 : c)) for φ in phases(r) ]
R = reduce(hcat, Q)   # M × 8
function lanes!(a, R::Matrix{Float64}, times, ::Val{W}) where W
    M = size(R, 1)
    @inbounds for (i, t0) in enumerate(times)
        t = Vec{W,Float64}(t0); x1=x2=x3=x4=x5=x6=zero(Vec{W,Float64})
        for k = 1:W:M
            ld(j) = (@inbounds vload(Vec{W,Float64}, pointer(R, k + (j-1)*M)))
            s, c = scv(ld(1), t, ld(2))
            x1 = fma(c, ld(3), x1); x2 = fma(c, ld(4), x2); x3 = fma(s, ld(5), x3)
            x4 = fma(s, ld(6), x4); x5 = fma(c, ld(7), x5); x6 = fma(c, ld(8), x6)
        end
        a[1,i]=sum(x1); a[2,i]=sum(x2); a[3,i]=sum(x3); a[4,i]=sum(x4); a[5,i]=sum(x5); a[6,i]=sum(x6)
    end
end
for W in (4, 8, 16)
    report("SIMD.jl, own polynomial, $W fixed lanes", tmin(() -> lanes!(a, R, (0:N-1).*dt, Val(W)); reps=5, total=1.0), a)
end
# plain Julia, @simd with reassociation, array of structs (current memory layout)
struct T8; f4::Float64; phi4::Float64; ax::Float64; ay::Float64; ux::Float64; uy::Float64; sx::Float64; sy::Float64; end
ts = [T8(R[k,:]...) for k = 1:M]
function aos!(a, ts, times)
    @inbounds for (i, t) in enumerate(times)
        x1=x2=x3=x4=x5=x6=0.0
        @simd for k in eachindex(ts)
            T = ts[k]; s, c = sc_quarter(T.f4, t, T.phi4)
            x1 += c*T.ax; x2 += c*T.ay; x3 += s*T.ux; x4 += s*T.uy; x5 += c*T.sx; x6 += c*T.sy
        end
        a[1,i]=x1; a[2,i]=x2; a[3,i]=x3; a[4,i]=x4; a[5,i]=x5; a[6,i]=x6
    end
end
report("no dep., @simd reduction, AoS", tmin(() -> aos!(a, ts, (0:N-1).*dt); reps=5, total=1.0), a)
function soa!(a, R, times)
    @inbounds for (i, t) in enumerate(times)
        x1=x2=x3=x4=x5=x6=0.0
        @simd for k in axes(R, 1)
            s, c = sc_quarter(R[k,1], t, R[k,2])
            x1 += c*R[k,3]; x2 += c*R[k,4]; x3 += s*R[k,5]; x4 += s*R[k,6]; x5 += c*R[k,7]; x6 += c*R[k,8]
        end
        a[1,i]=x1; a[2,i]=x2; a[3,i]=x3; a[4,i]=x4; a[5,i]=x5; a[6,i]=x6
    end
end
report("no dep., @simd reduction, SoA", tmin(() -> soa!(a, R, (0:N-1).*dt); reps=5, total=1.0), a)
