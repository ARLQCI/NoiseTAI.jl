include("common.jl"); include("../proto/direct.jl")
for M in (1, 7, 1000), N in (1, 63, 64, 65, 1001), th in (false, true)
    r = typical(M); T = Direct.make_terms(r); tl = sort(rand(N)); o = ntuple(_ -> zeros(2, N), 3)
    Direct.evaluate!(o..., T, tl; use_threads = th)
    @assert all(Direct._kinematics(T, tl[i]) == (o[1][:, i], o[2][:, i], o[3][:, i]) for i = 1:N)
    a = zeros(2, N); Direct.evaluate!(a, nothing, nothing, T, tl; use_threads = th); @assert a == o[1]
    s = zeros(2, N); Direct.evaluate!(nothing, nothing, s, T, tl; use_threads = th); @assert s == o[3]
end
println("bitwise r(t), threaded = serial, subsets of outputs, with check-bounds=", Base.JLOptions().check_bounds, ": OK")
