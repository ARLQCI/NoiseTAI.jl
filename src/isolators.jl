@doc raw"""
Abstract supertype of vibration isolators, acting on a density as ``F(f)``.

An isolator between the platform and the sensor is a linear, time-invariant
filter. It multiplies the acceleration PSD by its power transfer function

```math
F(f) = \mathcal{T}(f)^2 + \text{floor}^2,
```

where ``\mathcal{T}(f)`` is the amplitude transmissibility and the floor stands
for the internal resonances and acoustic paths that limit the isolation at high
frequency. Every `Isolator` is callable, `iso(f)` → ``F(f)``.

See [`HystereticIsolator`](@ref), [`ViscousIsolator`](@ref), and
[`TransferFunction`](@ref).
"""
abstract type Isolator end

(iso::Isolator)(f::Real) = power_transfer(iso, f)


@doc raw"""
Isolator with hysteretic (structural) damping, such as an elastomer mount.

```julia
iso = HystereticIsolator(; f₀, loss_factor, floor=0.0)
```
has the amplitude transmissibility

```math
\mathcal{T}(f) = \sqrt{\frac{1 + \zeta^2}{(1 - r^2)^2 + \zeta^2}},
\qquad
r = \frac{f}{f_0},
```

with the resonance frequency ``f_0`` = `f₀` (Hz) and the loss factor
``\zeta`` = `loss_factor`. It falls as ``(f_0/f)^2`` above the resonance. The
power transfer function is ``F(f) = \mathcal{T}(f)^2 + \text{floor}^2``, where
`floor` is the amplitude transmissibility at which the isolation levels off.
Note that ``F(0) = 1 + \text{floor}^2``.
"""
struct HystereticIsolator <: Isolator
    f₀::Float64
    loss_factor::Float64
    floor::Float64
end

HystereticIsolator(; f₀::Real, loss_factor::Real, floor::Real = 0.0) =
    HystereticIsolator(f₀, loss_factor, floor)


@doc raw"""
Isolator with viscous damping, such as a pneumatic table leg.

```julia
iso = ViscousIsolator(; f₀, Q, floor=0.0)
```
has the amplitude transmissibility of a viscously damped mass-spring system,

```math
\mathcal{T}(f) = \sqrt{\frac{1 + (r/Q)^2}{(1 - r^2)^2 + (r/Q)^2}},
\qquad
r = \frac{f}{f_0},
```

with the resonance frequency ``f_0`` = `f₀` (Hz) and the quality factor ``Q`` =
`Q`. It falls as ``f_0/(Q f)`` far above the resonance. The power transfer
function is ``F(f) = \mathcal{T}(f)^2 + \text{floor}^2``.
"""
struct ViscousIsolator <: Isolator
    f₀::Float64
    Q::Float64
    floor::Float64
end

ViscousIsolator(; f₀::Real, Q::Real, floor::Real = 0.0) = ViscousIsolator(f₀, Q, floor)


"""
Isolator given by a user-supplied power transfer function.

```julia
iso = TransferFunction(F)
```
wraps a callable `F(f)` → power transfer function ``F(f)`` (dimensionless, the
factor on the PSD) at the frequency `f` in Hz.
"""
struct TransferFunction{T} <: Isolator
    F::T
end


@doc raw"""
Amplitude transmissibility ``\mathcal{T}(f)`` of an isolator, without its floor.

```julia
𝒯 = transmissibility(iso, f)
```

For a [`TransferFunction`](@ref), returns ``\sqrt{F(f)}``.
"""
function transmissibility(iso::HystereticIsolator, f::Real)
    ζ = iso.loss_factor
    r = f / iso.f₀
    return sqrt((1 + ζ^2) / ((1 - r^2)^2 + ζ^2))
end

function transmissibility(iso::ViscousIsolator, f::Real)
    Q = iso.Q
    r = f / iso.f₀
    return sqrt((1 + (r / Q)^2) / ((1 - r^2)^2 + (r / Q)^2))
end

transmissibility(iso::TransferFunction, f::Real) = sqrt(iso.F(f))


@doc raw"""
Power transfer function ``F(f)`` of an isolator, the factor it applies to a PSD.

```julia
F = power_transfer(iso, f)
```
returns ``\mathcal{T}(f)^2 + \text{floor}^2`` for
[`HystereticIsolator`](@ref) and [`ViscousIsolator`](@ref), and ``F(f)`` for a
[`TransferFunction`](@ref).
"""
power_transfer(iso::Union{HystereticIsolator,ViscousIsolator}, f::Real) =
    transmissibility(iso, f)^2 + iso.floor^2

power_transfer(iso::TransferFunction, f::Real) = iso.F(f)


function Base.show(io::IO, iso::HystereticIsolator)
    print(
        io,
        "HystereticIsolator(f₀=",
        iso.f₀,
        ", loss_factor=",
        iso.loss_factor,
        ", floor=",
        iso.floor,
        ")"
    )
end


function Base.show(io::IO, iso::ViscousIsolator)
    print(io, "ViscousIsolator(f₀=", iso.f₀, ", Q=", iso.Q, ", floor=", iso.floor, ")")
end


# Resonance frequencies of an isolator, see `breakpoints`
breakpoints(iso::Union{HystereticIsolator,ViscousIsolator}) = [iso.f₀]
breakpoints(::TransferFunction) = Float64[]
