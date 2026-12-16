include("common.jl"); include("tune2_kernels.jl")
include_string(Main, let s = read(joinpath(@__DIR__, "tune2.jl"), String); s[findfirst("function blk!", s)[1]:prevind(s, findfirst("\n# quarter-turn", s)[1])]; end)
r = typical(1000); T = Kernels.make_terms(r.sinusoids.f, phases(r), r.A, r.sinusoids.n_x, r.sinusoids.n_y); tb = collect(1:64) .* 1e-3
x1 = blk!(zeros(64, 6), tb, T, Val(64), Val(1), Val(true), sc_quarter); x4 = blk!(zeros(64, 6), tb, T, Val(64), Val(4), Val(true), sc_quarter)
println("unrolled by 4 sinusoids bitwise equal to not unrolled: ", x1 == x4)
