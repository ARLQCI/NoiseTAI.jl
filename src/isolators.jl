# SPDX-FileCopyrightText: © 2026 Michael Goerz <mail@michaelgoerz.net>
#
# SPDX-License-Identifier: MIT

@doc raw"""
Abstract supertype of the vibration isolators between a platform and a sensor.

An isolator changes the amplitude of the vibration at each frequency by a
factor, its [transmissibility](https://en.wikipedia.org/wiki/Transmissibility_%28vibration%29) ``\mathcal{T}(f)``, and so multiplies the
acceleration PSD by the square of that factor. At high frequency, the isolation
levels off, since some vibration still passes through internal resonances of the
isolator and through the air. A constant `floor` describes this remainder.
Together, they give the power transfer function

```math
F(f) = \mathcal{T}(f)^2 + \text{floor}^2
```

of a [`HystereticIsolator`](@ref) (rubber mounts) and a
[`ViscousIsolator`](@ref) (springs with a damper). A
[`TransferFunction`](@ref) takes ``F(f)`` as a function that you supply.

Every `Isolator` is callable: `iso(f)` returns ``F(f)`` at the frequency `f` in
Hz. Pass an isolator to [`ModelDensity`](@ref) to apply it to a density.
"""
abstract type Isolator end

(iso::Isolator)(f::Real) = power_transfer(iso, f)


# Value of a mandatory keyword argument that has an ASCII and a Unicode
# spelling, for a signature `f(; f_0 = nothing, f₀ = _mandatory(:f_0, f_0))`. The
# default is evaluated only if the Unicode keyword is not given.
_mandatory(name::Symbol, value) = value
_mandatory(name::Symbol, ::Nothing) = throw(UndefKeywordError(name))


@doc raw"""
Isolator with hysteretic (structural) damping, such as an elastomer mount.

```julia
iso = HystereticIsolator(; f_0, loss_factor, floor=0.0)
```
describes a mass on a spring that is damped by its own material, such as rubber
or another elastomer. The force in such a material depends on whether it is
being stretched or released ([hysteresis](https://en.wikipedia.org/wiki/Hysteresis#Elastic_hysteresis)), so that each cycle of the vibration
turns part of the elastic energy into heat. That part is nearly the same at all
frequencies, whereas the loss in the damper of a [`ViscousIsolator`](@ref) grows
with the frequency.

The ratio of the vibration amplitudes behind and in front of the isolator is

```math
\mathcal{T}(f) = \sqrt{\frac{1 + \zeta^2}{(1 - r^2)^2 + \zeta^2}},
\qquad
r = \frac{f}{f_0},
```

with the resonance frequency ``f_0`` = `f_0` (Hz) and the loss factor ``\zeta`` =
`loss_factor` (dimensionless), the energy lost per cycle divided by ``2\pi`` times
the largest elastic energy in the cycle. The mandatory keyword `f_0` can also be
given as its unicode alias `f₀`.
The isolator amplifies the vibration by ``\sqrt{1 + 1/\zeta^2}`` at the resonance
and attenuates it as ``(f_0/f)^2`` far above. This is Eq. (15) of
[Snowdon1979](@cite) for a rubber mount whose stiffness and loss factor do not
depend on the frequency.

The factor on the PSD is ``F(f) = \mathcal{T}(f)^2 + \text{floor}^2``, where
`floor` is the amplitude ratio at which the isolation levels off: with
`floor=1e-2`, at least 1% of the amplitude passes at any frequency. Note that
``F(0) = 1 + \text{floor}^2``.

# References

* [Snowdon1979](@cite) Snowdon, *Vibration Isolation: Use and Characterization*,
  NBS Handbook 128 (1979)
* [PlatusSPIE1992](@cite) Platus, Proc. SPIE 1619, 44 (1992). Figure 6 compares
  hysteretic with viscous damping.
"""
struct HystereticIsolator <: Isolator
    f_0::Float64
    loss_factor::Float64
    floor::Float64

    function HystereticIsolator(f₀::Real, loss_factor::Real, floor::Real)
        0 < f₀ < Inf || throw(ArgumentError("f_0 must be positive and finite, got $f₀"))
        if !(0 <= loss_factor < Inf)
            throw(ArgumentError("loss_factor must be ≥ 0 and finite, got $loss_factor"))
        end
        0 <= floor < Inf || throw(ArgumentError("floor must be ≥ 0 and finite, got $floor"))
        return new(f₀, loss_factor, floor)
    end
end

HystereticIsolator(;
    f_0::Union{Real,Nothing} = nothing,
    f₀::Real = _mandatory(:f_0, f_0),
    loss_factor::Real,
    floor::Real = 0.0
) = HystereticIsolator(f₀, loss_factor, floor)


@doc raw"""
Isolator with viscous damping, such as the air springs of an optical table.

```julia
iso = ViscousIsolator(; f_0, Q, floor=0.0)
```
describes a mass on a spring with a [damper](https://en.wikipedia.org/wiki/Damping) whose friction force is proportional
to the velocity. The ratio of the vibration amplitudes behind and in front of
the isolator is

```math
\mathcal{T}(f) = \sqrt{\frac{1 + (r/Q)^2}{(1 - r^2)^2 + (r/Q)^2}},
\qquad
r = \frac{f}{f_0},
```

with the resonance frequency ``f_0`` = `f_0` (Hz) and the
[quality factor](https://en.wikipedia.org/wiki/Q_factor) ``Q`` = `Q`
(dimensionless; the weaker the damping, the larger). The mandatory keyword `f_0`
can also be given as its unicode alias `f₀`. The isolator amplifies
the vibration by ``\sqrt{1 + Q^2}`` at the resonance. Far above, the vibration
passes mostly through the damper, and ``\mathcal{T}`` falls only as
``f_0/(Q f)``, more slowly than for a [`HystereticIsolator`](@ref). This is
Eq. (97) of [Gavin2026](@cite) with the damping ratio ``1/(2Q)``.

The factor on the PSD is ``F(f) = \mathcal{T}(f)^2 + \text{floor}^2``, where
`floor` is the amplitude ratio at which the isolation levels off.

# References

* [Gavin2026](@cite) Gavin, *Dynamics of Simple Oscillators*, lecture notes, Duke
  University (2026)
"""
struct ViscousIsolator <: Isolator
    f_0::Float64
    Q::Float64
    floor::Float64

    function ViscousIsolator(f₀::Real, Q::Real, floor::Real)
        0 < f₀ < Inf || throw(ArgumentError("f_0 must be positive and finite, got $f₀"))
        Q > 0 || throw(ArgumentError("Q must be positive, got $Q"))
        0 <= floor < Inf || throw(ArgumentError("floor must be ≥ 0 and finite, got $floor"))
        return new(f₀, Q, floor)
    end
end

ViscousIsolator(;
    f_0::Union{Real,Nothing} = nothing,
    f₀::Real = _mandatory(:f_0, f_0),
    Q::Real,
    floor::Real = 0.0
) = ViscousIsolator(f₀, Q, floor)


"""
Isolator given by a power transfer function that you supply.

```julia
iso = TransferFunction(F)
```
wraps a callable `F`, e.g., a fit to a measured transfer function. The call
`F(f)` must return the factor by which the isolator multiplies the PSD at the
frequency `f` in Hz (dimensionless), that is, the square of the amplitude ratio.
"""
struct TransferFunction{T} <: Isolator
    F::T
end


@doc raw"""
Ratio ``\mathcal{T}(f)`` of the vibration amplitudes behind and in front of an isolator.

```julia
𝒯 = transmissibility(iso, f)
```
returns the amplitude transmissibility of the [`Isolator`](@ref) `iso` at the
frequency `f` in Hz (dimensionless), without the floor of the isolator. For a
[`TransferFunction`](@ref), which has no separate floor, it returns
``\sqrt{F(f)}``.
"""
function transmissibility(iso::HystereticIsolator, f::Real)
    ζ = iso.loss_factor
    r = f / iso.f_0
    return sqrt((1 + ζ^2) / ((1 - r^2)^2 + ζ^2))
end

function transmissibility(iso::ViscousIsolator, f::Real)
    Q = iso.Q
    r = f / iso.f_0
    return sqrt((1 + (r / Q)^2) / ((1 - r^2)^2 + (r / Q)^2))
end

transmissibility(iso::TransferFunction, f::Real) = sqrt(iso.F(f))


@doc raw"""
Factor ``F(f)`` by which an isolator multiplies a PSD, its power transfer function.

```julia
F = power_transfer(iso, f)
```
returns, at the frequency `f` in Hz, ``\mathcal{T}(f)^2 + \text{floor}^2`` for a
[`HystereticIsolator`](@ref) or a [`ViscousIsolator`](@ref) `iso`, with the
amplitude ratio ``\mathcal{T}(f)`` from [`transmissibility`](@ref), and the
supplied ``F(f)`` for a [`TransferFunction`](@ref).
"""
power_transfer(iso::Union{HystereticIsolator,ViscousIsolator}, f::Real) =
    transmissibility(iso, f)^2 + iso.floor^2

power_transfer(iso::TransferFunction, f::Real) = iso.F(f)


function Base.show(io::IO, iso::HystereticIsolator)
    print(
        io,
        "HystereticIsolator(f_0=",
        iso.f_0,
        ", loss_factor=",
        iso.loss_factor,
        ", floor=",
        iso.floor,
        ")"
    )
end


function Base.show(io::IO, iso::ViscousIsolator)
    print(io, "ViscousIsolator(f_0=", iso.f_0, ", Q=", iso.Q, ", floor=", iso.floor, ")")
end


# Resonance frequencies of an isolator, see `breakpoints`
breakpoints(iso::Union{HystereticIsolator,ViscousIsolator}) = [iso.f_0]
breakpoints(::TransferFunction) = Float64[]
