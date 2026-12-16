include("common.jl"); include("../proto/direct.jl")
using Base.Threads
function blocks_pad!(a, u, s, T, tl, blocks, pad)
    raw = zeros(Direct.BLOCK * 6 + 2pad); x = unsafe_wrap(Matrix{Float64}, pointer(raw, pad + 1), (Direct.BLOCK, 6)); t = zeros(Direct.BLOCK)
    GC.@preserve raw for b in blocks
        i0 = (b-1)*Direct.BLOCK
        for i = 1:Direct.BLOCK; t[i] = tl[i0+i]; end
        Direct._block!(x, t, T, Val(true), Val(true), Val(true))
        Direct._store!(a, x, 1, i0, 64); Direct._store!(u, x, 3, i0, 64); Direct._store!(s, x, 5, i0, 64)
    end
    return UInt(pointer(x))
end
function par!(ptr, o, T, tl, p, pad)
    c = Atomic{Int}(1)
    @sync for _ = 1:p
        @spawn while true
            j = atomic_add!(c, 1); j > 8p && break
            ptr[j] = blocks_pad!(o..., T, tl, (div((j-1)*256, 8p)+1):div(j*256, 8p), pad)
        end
    end
end
M, N = 2000, 64*256; T = Direct.make_terms(typical(M)); tl = (0:N-1) .* 2.5e-5; o = ntuple(_ -> zeros(2, N), 3)
for pad in (0, 16, 64), p in (1, 2, 4, 8)
    ptr = zeros(UInt, 8p)
    t = tmin(() -> par!(ptr, o, T, tl, p, pad); reps = 5, total = 0.5)
    q = sort(unique(ptr)); @printf("pad %3d Float64  p=%d  %.3f ns/(M N) x p   min distance of buffers %d B\n", pad, p, 1e9t/M/N*p, length(q) > 1 ? minimum(diff(q)) : 0)
end
