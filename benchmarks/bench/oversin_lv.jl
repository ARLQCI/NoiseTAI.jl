using LoopVectorization
function lv!(a, P, N, dt)
    ω, φ, ax, ay, ux, uy, sx, sy = P
    for i = 1:N
        t = (i-1)*dt; x1=x2=x3=x4=x5=x6=0.0
        @turbo for k in eachindex(ω)
            s, c = sincos(ω[k]*t + φ[k])
            x1 += c*ax[k]; x2 += c*ay[k]; x3 += s*ux[k]; x4 += s*uy[k]; x5 += c*sx[k]; x6 += c*sy[k]
        end
        a[1,i]=x1; a[2,i]=x2; a[3,i]=x3; a[4,i]=x4; a[5,i]=x5; a[6,i]=x6
    end
end
report("LoopVectorization @turbo sincos", tmin(() -> lv!(a, P, N, dt); reps=5, total=1.0), a)
