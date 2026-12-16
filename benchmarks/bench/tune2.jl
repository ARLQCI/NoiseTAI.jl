# Tuning of the SIMD-over-times kernel: polynomial form, unrolling over sinusoids, block size
include("common.jl"); include("../proto/kernels.jl")
using .Kernels: Term, MAGIC
@inline function reduce_arg(f, t, φc)
    f4 = 4f; p = f4 * t; e = fma(f4, t, -p)
    m = fma(4.0, φc, p) + MAGIC
    return 0.5 * (((p - (m - MAGIC)) + 4φc) + e), reinterpret(Int64, m)
end
@inline function reduce_arg4(f4, t, φ4)   # constants premultiplied
    p = f4 * t; e = fma(f4, t, -p)
    m = (p + φ4) + MAGIC
    return ((p - (m - MAGIC)) + φ4) + e, reinterpret(Int64, m)
end
@inline function quad(s₀, c₀, j)
    swap = (j & 1) != 0
    s = ifelse(swap, c₀, s₀); c = ifelse(swap, s₀, c₀)
    s = reinterpret(Float64, reinterpret(Int64, s) ⊻ ((j & 2) << 62))
    c = reinterpret(Float64, reinterpret(Int64, c) ⊻ (((j + 1) & 2) << 62))
    return s, c
end
@inline function sc_simple(f, t, φc)
    x, j = reduce_arg(f, t, φc)
    y = x * x
    s = x * fma(y, fma(y, fma(y, fma(y, fma(y, fma(y, fma(y, -2.1717412523382308e-5, 4.662827319453555e-4), -7.370429884921779e-3), 0.08214588658006512), -0.5992645293202981), 2.5501640398773415), -5.16771278004997), 3.141592653589793)
    c = fma(y, fma(y, fma(y, fma(y, fma(y, fma(y, fma(y, -1.0368935675474665e-4, 1.9294917136379183e-3), -0.025806887811869204), 0.23533063027900392), -1.3352627688537357), 4.058712126416765), -4.934802200544679), 1.0)
    return quad(s, c, j)
end
function blk!(x, tb, terms, ::Val{B}, ::Val{U}, ::Val{W}, sc::F) where {B,U,W,F}
    fill!(x, 0.0); M = length(terms)
    k = 1
    @inbounds while k + U - 1 <= M
        Ts = let k = k; ntuple(q -> (@inbounds terms[k+q-1]), Val(U)); end
        @simd ivdep for i = 1:B
            x1 = x[i,1]; x2 = x[i,2]; x3 = x[i,3]; x4 = x[i,4]; x5 = x[i,5]; x6 = x[i,6]
            Base.Cartesian.@nexprs 4 q -> if q <= U
                T = Ts[q]; s, c = sc(T.f, tb[i], T.phi_c)
                x1 = fma(c, T.a_x, x1); x2 = fma(c, T.a_y, x2)
                if W
                x3 = fma(s, T.u_x, x3); x4 = fma(s, T.u_y, x4); x5 = fma(c, T.s_x, x5); x6 = fma(c, T.s_y, x6)
                end
            end
            x[i,1] = x1; x[i,2] = x2
            if W; x[i,3] = x3; x[i,4] = x4; x[i,5] = x5; x[i,6] = x6; end
        end
        k += U
    end
    return x
end
# quarter-turn units throughout: f4 = 4f, φ4 = 4φc stored in the term; coefficients scaled by powers of two
const S4 = Tuple(Float64(big(c) / big(2)^(2i-1)) for (i, c) in enumerate((3.141592653589793, -5.16771278004997, 2.5501640398773415, -0.5992645293202981, 0.08214588658006512, -7.370429884921779e-3, 4.662827319453555e-4, -2.1717412523382308e-5)))
const C4 = Tuple(Float64(big(c) / big(2)^(2i-2)) for (i, c) in enumerate((1.0, -4.934802200544679, 4.058712126416765, -1.3352627688537357, 0.23533063027900392, -0.025806887811869204, 1.9294917136379183e-3, -1.0368935675474665e-4)))
@inline horner(y, c::NTuple{8}) = fma(y, fma(y, fma(y, fma(y, fma(y, fma(y, fma(y, c[8], c[7]), c[6]), c[5]), c[4]), c[3]), c[2]), c[1])
@inline function sc_quarter(f4, t, φ4)
    x, j = reduce_arg4(f4, t, φ4)
    y = x * x
    return quad(x * horner(y, S4), horner(y, C4), j)
end
function main()
    M = 4000; r = fortran_like(M); T = Kernels.make_terms(r.sinusoids.f, phases(r), r.A, r.sinusoids.n_x, r.sinusoids.n_y)
    for (nm, sc) in (("simple-poly", sc_simple), ("quarter", sc_quarter)), B in (64,128), U in (1, 4)
        x = zeros(B, 6); tb = collect(1:B) .* 1e-4; n = 4096 ÷ B
        vB = Val(B); vU = Val(U)
        g(W) = (for _ = 1:n; blk!(x, tb, T, vB, vU, W, sc); end)
        t6 = tmin(() -> g(Val(true)); reps = 5, total = 0.3)
        t2 = tmin(() -> g(Val(false)); reps = 5, total = 0.3)
        @printf("%-12s B=%-4d U=%d   six: %.3f ns   a only: %.3f ns\n", nm, B, U, 1e9t6/M/4096, 1e9t2/M/4096)
    end
end
main()
if !isempty(ARGS)
 using InteractiveUtils
 code_native(stdout, blk!, Tuple{Matrix{Float64},Vector{Float64},Vector{Term},Val{64},Val{1},Val{true},typeof(sc_quarter)}; debuginfo=:none, syntax=:intel)
end
