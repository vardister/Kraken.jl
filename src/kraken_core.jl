### Load packages
using LinearAlgebra
using Statistics
using Roots
using LinearSolve
using UnPack
using DataInterpolations
import NaNMath as nm
# `ignore_derivatives` marks the mesh-refinement loop's convergence test as the discrete decision it
# is. The rules themselves live in `kraken_ad.jl`; this is the one place the seam needs the package.
using ChainRulesCore: ignore_derivatives

### Docs
using DocStringExtensions

# Exports
export SampledSSP, SampledDensity, SampledAttenuation
export soundspeed, maxsoundspeed, density, attenuation
export SSP_INTERPOLATION_CHARS, DEFAULT_SSP_INTERPOLATION
export attenuation_nepers_per_m, ATTENUATION_UNIT_CHARS, DEFAULT_ATTENUATION_UNITS, is_lossy
export BoundaryCondition, PressureRelease, RigidBoundary, AcousticHalfspace
export UnderwaterEnv, AcousticProblemProperties, UnderwaterEnvFORTRAN
export AcousticProblemCache, bisection, solve_for_kr, inverse_iteration, det_sturm, kraken_jl, find_kr, get_g
export finite_difference_coefficients, mode_eigenvector, normalize_mode
export modal_attenuation, complex_soundspeed, add_attenuation

### The differentiable seam
#
# Reverse-mode AD (Milestone 4) does not trace the solver. Rules are attached at `solve_for_kr` and
# `inverse_iteration`, which makes everything they call *opaque* to the tape. That splits this file
# in two, and the split has to be maintained deliberately — moving a computation across it silently
# either breaks reverse mode or makes it needlessly slow.
#
# ON THE SEAM — traced by the AD backend, so these must stay allocating and free of any mutation of
# arrays that outlive the expression that made them:
#   * `soundspeed`, `density`, `get_thickness`             — parameters entering from the environment
#   * `a_element`, `e_element`                             — elementwise coefficient formulas
#   * `finite_difference_coefficients`                     — the whole assembly `(env, props) -> (a, e, λ)`
#   * `AcousticProblemCache(env, props)`                   — a thin wrapper over the above
#   * `get_g`                                              — bottom half-space term, also used inside the rules
#   * the boundary helpers (`mesh_top`, `close_medium`, `bottom_energy`, …) — dispatch on types only
#   * `get_Nz_vec`, `get_z_vec`, `AcousticProblemProperties` — the mesh; see the caveat below
#   * `richard_extrap`, `h_extrap_matrix`, and the mesh-refinement loop in `kraken_jl` — which is
#     why that loop grows `h_list`/`krs_all` with `vcat` instead of `push!`ing into them, and why
#     its convergence test sits under `ignore_derivatives`
#   * `normalize_mode`, `integral_trapz`                   — the mode's energy normalization
#   * `find_kr`, `inverse_iteration`                       — the loops over the two rule-bearing
#                                                            functions below; both had to stop
#                                                            filling preallocated arrays
#
# BEHIND THE SEAM — never traced; free to mutate the cache, branch on values, and iterate:
#   * `det_sturm`, `scale_const`                           — differentiated analytically by the rule
#   * `bisection`                                          — integer mode counting, `@non_differentiable`
#   * `solve_for_kr`                                       — rrule: implicit function theorem on `det_sturm`
#   * `create_finite_diff_matrix!`, `return_finite_diff_matrix!` — in-place cache updates
#   * `mode_eigenvector`                                   — rrule: eigenvector adjoint
#
# The mesh is only *half* discrete, and getting that wrong loses a gradient silently. `Nz_vec` is an
# integer point count and is piecewise constant in the parameters. But `Δz_vec = h ./ Nz_vec`
# is linear in the layer thickness, and `zn_vec` is built from it — so both carry real derivative
# information with respect to layer depths, and the discretization-error part of `∂kr/∂depth` flows
# through them. `AcousticProblemProperties` is therefore *on* the seam and its construction must stay
# non-mutating; only `Nz_vec` is treated as a constant.

### Main Types
### Sound Speed Profile
abstract type SoundSpeedProfile end
abstract type SampledSSP <: SoundSpeedProfile end

### SSP interpolation
#
# KRAKEN's first top-option character selects how the tabulated sound speeds are interpolated between
# their sample depths, and the choice is not cosmetic: `C` and `N` give genuinely different
# eigenvalues for the same table. The three supported here are transcribed from `sspMod.f90`:
#
#   * `:c_linear` (`C`) — `c` linear in `z`. The default, and what this package has always done.
#   * `:n2_linear` (`N`) — `1/c²` linear in `z`, i.e. `c = 1/√((1-R)·n²ₖ + R·n²ₖ₊₁)` across a segment,
#     which is `n2Linear` in `sspMod.f90` exactly.
#   * `:cubic_spline` (`S`) — the not-a-knot cubic spline `cCubic` builds with `CSPLINE`; see
#     [`NotAKnotSpline`](@ref).
#
# Density and attenuation stay linear under every option. That matches `cLinear`/`n2Linear`, which
# interpolate `rho` linearly whatever the sound speed does, but *not* `cCubic`, which splines density
# too — a deviation that only shows up for a spline profile whose density varies within a medium.

"""
    SSP_INTERPOLATION_CHARS::Dict{Char,Symbol}

The KRAKEN top-option character for each SSP interpolation, as read from a `.env` file's first
option character. See [`SampledSSP`](@ref) for what each one means.

# Example
```jldoctest
julia> SSP_INTERPOLATION_CHARS['N']
:n2_linear

julia> env = UnderwaterEnv(munk_env()...; ssp_interp=SSP_INTERPOLATION_CHARS['N']);

julia> env.c.mode
:n2_linear
```
"""
const SSP_INTERPOLATION_CHARS = Dict('C' => :c_linear, 'N' => :n2_linear, 'S' => :cubic_spline)

"""
    DEFAULT_SSP_INTERPOLATION::Symbol

The SSP interpolation used when an environment does not name one: `:c_linear`. Every result this
package computed before the option existed used it.

# Example
```jldoctest
julia> UnderwaterEnv(pekeris_env()...).c.mode === DEFAULT_SSP_INTERPOLATION === :c_linear
true
```
"""
const DEFAULT_SSP_INTERPOLATION = :c_linear

# What gets interpolated, and how the interpolated quantity becomes a sound speed again. For
# `:n2_linear` the interpolant carries `n² = 1/c²`; the other two carry `c` itself.
ssp_interp_values(mode::Symbol, c) = mode === :n2_linear ? 1 ./ c .^ 2 : c
ssp_from_interp(mode::Symbol, v) = mode === :n2_linear ? _c_from_n2(v) : v
_c_from_n2(v::Number) = 1 / sqrt(v)
_c_from_n2(v) = 1 ./ sqrt.(v)

function ssp_interp_ctor(mode::Symbol)
    return mode === :cubic_spline ? NotAKnotSpline : DataInterpolations.LinearInterpolation
end

"""
    NotAKnotSpline(u, t; extrapolation=ExtrapolationType.Constant)

The cubic spline through `(t[i], u[i])` with de Boor's *not-a-knot* end condition: the third derivative
is continuous across `t[2]` and `t[n-1]`, so the first two and the last two polynomial pieces coincide.
Two points give the line through them and three the parabola. Outside `[t[1], t[n]]` it returns the end
value, like the linear interpolants it stands beside.

This is the spline `cCubic` in `sspMod.f90` tabulates, and it is here rather than
`DataInterpolations.CubicSpline` because that one is a *natural* spline (zero curvature at both ends).
The two differ near the ends of a coarsely sampled profile by enough to move `kᵣ` by 3e-4 (task 6.5).
The coefficients are `CSPLINE` in `misc/splinec.f90` with `IBCBEG = IBCEND = 0`, transcribed line for
line, and are generic in the element type so that ForwardDiff goes through both the values and the knots.
"""
struct NotAKnotSpline{Tt,T}
    t::Vector{Tt}
    c1::Vector{T}   # on [t[i], t[i+1]], with h = z - t[i]:
    c2::Vector{T}   #     c1[i] + h * (c2[i] + h * (c3[i] / 2 + h * c4[i] / 6))
    c3::Vector{T}
    c4::Vector{T}
end

function NotAKnotSpline(u::AbstractVector, t::AbstractVector; extrapolation=ExtrapolationType.Constant)
    extrapolation == ExtrapolationType.Constant ||
        throw(ArgumentError("NotAKnotSpline only extrapolates as a constant, not $extrapolation"))
    n = length(t)
    n == length(u) || throw(DimensionMismatch("$(length(u)) values for $n knots"))
    n >= 2 || throw(ArgumentError("A spline needs at least two points, got $n"))
    T = typeof(one(eltype(u)) / one(eltype(t)))
    c1 = collect(T, u)
    c2, c3, c4 = zeros(T, n), zeros(T, n), zeros(T, n)
    L = n - 1

    for m in 2:n
        c3[m] = t[m] - t[m - 1]
        c4[m] = (c1[m] - c1[m - 1]) / c3[m]
    end

    # Beginning boundary condition, IBCBEG = 0 (not-a-knot).
    if n > 2
        c4[1] = c3[3]
        c3[1] = c3[2] + c3[3]
        c2[1] = ((c3[2] + 2 * c3[1]) * c4[2] * c3[3] + c3[2]^2 * c4[3]) / c3[1]
    else
        c4[1] = 1
        c3[1] = 1
        c2[1] = 2 * c4[2]
    end

    # Forward elimination through the interior knots.
    for m in 2:L
        g = -c3[m + 1] / c4[m - 1]
        c2[m] = g * c2[m - 1] + 3 * (c3[m] * c4[m + 1] + c3[m + 1] * c4[m])
        c4[m] = g * c3[m - 1] + 2 * (c3[m] + c3[m + 1])
    end

    # Ending boundary condition, IBCEND = 0 (not-a-knot).
    if n == 2
        c2[n] = c4[n]
    else
        if n == 3
            c2[n] = 2 * c4[n]
            c4[n] = 1
            g = -1 / c4[n - 1]
        else
            g = c3[n - 1] + c3[n]
            c2[n] = ((c3[n] + 2 * g) * c4[n] * c3[n - 1] + c3[n]^2 * (c1[n - 1] - c1[n - 2]) / c3[n - 1]) / g
            g = -g / c4[n - 1]
            c4[n] = c3[n - 1]
        end
        c4[n] = g * c3[n - 1] + c4[n]
        c2[n] = (g * c2[n - 1] + c2[n]) / c4[n]
    end

    # Back substitution: c2 is now the slope at every knot.
    for j in L:-1:1
        c2[j] = (c2[j] - c3[j] * c2[j + 1]) / c4[j]
    end

    # Curvature and its rate of change on each interval.
    for i in 2:n
        dtau = c3[i]
        divdf1 = (c1[i] - c1[i - 1]) / dtau
        divdf3 = c2[i - 1] + c2[i] - 2 * divdf1
        c3[i - 1] = 2 * (divdf1 - c2[i - 1] - divdf3) / dtau
        c4[i - 1] = (divdf3 / dtau) * (6 / dtau)
    end

    return NotAKnotSpline(collect(t), c1, c2, c3, c4)
end

function (s::NotAKnotSpline)(z::Number)
    t = s.t
    z <= t[1] && return s.c1[1]
    z >= t[end] && return s.c1[end]
    # The interval `cCubic` picks: the first knot at or beyond `z` closes it, so a query on a knot
    # evaluates the piece to its left.
    i = searchsortedfirst(t, z) - 1
    h = z - t[i]
    return s.c1[i] + h * (s.c2[i] + h * (s.c3[i] / 2 + h * s.c4[i] / 6))
end
(s::NotAKnotSpline)(z::AbstractVector) = map(s, z)

Base.show(io::IO, s::NotAKnotSpline) = print(io, "NotAKnotSpline(", length(s.t), " knots)")

"""
    separate_interfaces(depth)

`depth` with the second of every pair of equal consecutive samples moved down by `eps`, so that a layer
interface written as two rows at the same depth reads the same as one written `z0`, `z0 + eps(z0)`.

The two spellings are not interchangeable without this. `DataInterpolations` looks a query up with
`searchsortedlast`, which puts a query *on* a repeated knot in the interval that starts at the second
copy, i.e. in the medium below. Every medium's mesh ends exactly on its lower interface, so the water
column's last mesh point took the sediment's sound speed and density: on a 74 m shelf that put `kᵣ`
4–8% away from `kraken.exe`. With the second copy `eps` deeper, the query lands in the interval ending
at the first copy, which is the medium above, as [`soundspeed`](@ref) documents.

The offset is `eps` of the depth itself, which ForwardDiff and Zygote both differentiate as 1, so a
layer depth that is a parameter keeps its derivative.
"""
function separate_interfaces(depth)
    repeated(i) = i > firstindex(depth) && depth[i] == depth[i - 1]
    return [repeated(i) ? depth[i] + eps(depth[i]) : depth[i] for i in eachindex(depth)]
end

"""
Sound speed profile based on measurements at discrete depths `z` in meters and sound speed `c` in m/s.

`mode` is the interpolation between samples; see [`SampledSSP`](@ref). `f` interpolates whatever that
mode interpolates, which for `:n2_linear` is `1/c²` rather than `c`; [`soundspeed`](@ref) is the only
thing that should read it.
"""
struct SampledSSP1D{T1,T2,T3} <: SampledSSP
    z::Vector{T1}
    c::Vector{T2}
    f::T3
    mode::Symbol
    function SampledSSP1D(depth, c, f, mode::Symbol)
        depth = separate_interfaces(depth)
        interp = f(ssp_interp_values(mode, c), depth; extrapolation=ExtrapolationType.Constant)
        return new{eltype(depth),eltype(c),typeof(interp)}(-depth, c, interp, mode)
    end
end

SampledSSP1D(depth, c, f) = SampledSSP1D(depth, c, f, DEFAULT_SSP_INTERPOLATION)

"""
    SampledSSP(depth, c)
    SampledSSP(depth, c, mode::Symbol)

Create a sound speed profile from measurements at discrete depths `depth` in meters (positive
downwards, from the surface) and sound speeds `c` in m/s. Query it with [`soundspeed`](@ref).

`mode` is one of `:c_linear` (the default, `c` linear in depth), `:n2_linear` (`1/c²` linear in
depth) or `:cubic_spline`. All three agree at the sample depths and differ between them.

`:cubic_spline` requires strictly increasing depths, so it is limited to a single medium: this package
spells a layer interface as two samples at (numerically) the same depth, and one spline through the
whole column would have a near-infinite slope there and oscillate on both sides. KRAKEN splines each medium
separately; doing the same here needs a per-medium profile this type does not have yet.

# Example
```jldoctest
julia> ssp = SampledSSP([0.0, 100.0], [1500.0, 1520.0]);

julia> soundspeed(ssp, 50.0)
1510.0

julia> round(soundspeed(SampledSSP([0.0, 100.0], [1500.0, 1520.0], :n2_linear), 50.0); digits=4)
1509.9007
```
"""
SampledSSP(depth, c) = SampledSSP1D(depth, c, DataInterpolations.LinearInterpolation)
function SampledSSP(depth, c, mode::Symbol)
    haskey(SSP_INTERPOLATION_VALUES, mode) || throw(
        ArgumentError(
            "Unknown SSP interpolation $(repr(mode)); expected one of $(sort(collect(keys(SSP_INTERPOLATION_VALUES))))",
        ),
    )
    if mode === :cubic_spline
        tol = 100 * eps(float(maximum(abs, depth)))
        k = findfirst(i -> depth[i + 1] <= depth[i] + tol, eachindex(depth)[1:(end - 1)])
        k === nothing || throw(
            ArgumentError(
                "Cubic-spline interpolation needs strictly increasing depths, but this profile repeats " *
                "$(depth[k]) m, the layer interface between media. KRAKEN splines each medium separately; " *
                "Kraken.jl builds one interpolant for the whole column, so :cubic_spline is limited to " *
                "single-medium profiles.",
            ),
        )
    end
    return SampledSSP1D(depth, c, ssp_interp_ctor(mode), mode)
end

# The set of valid modes, as a lookup so the error above and the `.env` reader in `lib/AcousticsToolboxIO/` cannot
# drift from what `ssp_interp_values`/`ssp_interp_ctor` actually implement.
const SSP_INTERPOLATION_VALUES = Dict(v => k for (k, v) in SSP_INTERPOLATION_CHARS)

function Base.show(io::IO, ssp::SampledSSP1D{T1,T2,T3}) where {T1,T2,T3}
    return print(io, "SampledSSP1D{", T1, ",", T2, ",", ssp.f, "}(", length(ssp.z), " points, ", ssp.mode, ")")
end

### Density Profile
abstract type DensityProfile end
abstract type SampledDensity <: DensityProfile end

"""
$(TYPEDEF)
Density profile based on measurements at discrete depths `z` in meters and density `ρ` in kg/m³.
"""
struct SampledDensity1D{T1,T2,T3} <: SampledDensity
    z::Vector{T1}
    ρ::Vector{T2}
    f::T3
    # Constructor for Type inputs
    function SampledDensity1D(depth, ρ, f)
        depth = separate_interfaces(depth)
        interp = f(ρ, depth; extrapolation=ExtrapolationType.Constant)
        return new{eltype(depth),eltype(ρ),typeof(interp)}(-depth, ρ, interp)
    end
end

"""
    SampledDensity(depth, ρ)

Create a density profile from measurements at discrete depths `depth` in meters (positive downwards)
and densities `ρ` in kg/m³. Interpolation between samples is linear. Query it with
[`density`](@ref).

# Example
```jldoctest
julia> ρ = SampledDensity([0.0, 100.0], [1000.0, 1100.0]);

julia> density(ρ, 25.0)
1025.0
```
"""
SampledDensity(depth, ρ) = SampledDensity1D(depth, ρ, DataInterpolations.LinearInterpolation)

function Base.show(io::IO, ρint::SampledDensity1D{T1,T2,T3}) where {T1,T2,T3}
    # Mirrors the SampledSSP1D method above: the third slot is the interpolant, `f`. There is no
    # `.type` field on this struct — printing one threw on every `show` of a density profile.
    return print(io, "SampledDensity1D{", T1, ",", T2, ",", ρint.f, "}(", length(ρint.z), " points)")
end

### Attenuation Profile
abstract type AttenuationProfile end
abstract type SampledAttenuation <: AttenuationProfile end

"""
$(TYPEDEF)
Attenuation profile based on measurements at discrete depths `z` in meters and attenuation `α`.

`α` is stored in **whatever units the environment declared**. The sixth column of a KRAKEN `.env`
SSP record means six different things depending on the third character of the top-option string, and
four of the six conversions need the frequency, which an environment does not know. The conversion
happens at solve time; see [`attenuation_nepers_per_m`](@ref) and `UnderwaterEnv`'s `atten_units`.
"""
struct SampledAttenuation1D{T1,T2,T3} <: SampledAttenuation
    z::Vector{T1}
    α::Vector{T2}
    f::T3
    function SampledAttenuation1D(depth, α, f)
        depth = separate_interfaces(depth)
        interp = f(α, depth; extrapolation=ExtrapolationType.Constant)
        return new{eltype(depth),eltype(α),typeof(interp)}(-depth, α, interp)
    end
end

"""
    SampledAttenuation(depth, α)

Create an attenuation profile from values `α` sampled at discrete depths `depth` in meters (positive
downwards). `α` is in whatever units the enclosing [`UnderwaterEnv`](@ref) declares as `atten_units`.
Interpolation is linear, to match [`SampledSSP`](@ref) and [`SampledDensity`](@ref): the three
profiles are evaluated on the same mesh and a different interpolator here would put the attenuation
somewhere the sound speed is not. Query it with [`attenuation`](@ref).

# Example
```jldoctest
julia> α = SampledAttenuation([0.0, 100.0], [0.0, 0.2]);

julia> attenuation(α, 50.0)
0.1
```
"""
SampledAttenuation(depth, α) = SampledAttenuation1D(depth, α, DataInterpolations.LinearInterpolation)

function Base.show(io::IO, αint::SampledAttenuation1D{T1,T2,T3}) where {T1,T2,T3}
    return print(io, "SampledAttenuation1D{", T1, ",", T2, ",", αint.f, "}(", length(αint.z), " points)")
end

"""
    attenuation(α::AttenuationProfile, z)

Get the attenuation at depth `z` (m, positive downwards), in the profile's own declared units. `z`
may be a number or a vector of depths. The depth convention is the same as [`soundspeed`](@ref)'s,
and so is the warning there about negative depths.

# Example
```jldoctest
julia> env = UnderwaterEnv(one_layer_env(; α1=0.4)...);

julia> attenuation(env.α, [50.0, 110.0])
2-element Vector{Float64}:
 0.0
 0.4
```
"""
function attenuation end

attenuation(α::SampledAttenuation1D, z) = α.f(z)

### Attenuation units
#
# KRAKEN puts the attenuation *units* in the third character of the top-option string, and the sixth
# column of every SSP record is then read in those units. The conversions below are transcribed from
# `CRCI` in the Acoustics Toolbox's `misc/AttenMod.f90`, which is the definition — not a formula
# re-derived from the physics that happens to agree.
#
# Two of them are worth flagging, because guessing gets them wrong:
#
#   * `'M'` is dB per **metre**, not dB/km (`alphaT = alpha / 8.6858896`). The plan's deliverable
#     table said dB/km; the Fortran says otherwise and the Fortran is what `kraken.exe` runs.
#   * `'F'` is dB/(m·kHz) (`alphaT = alpha * freq / 8685.8896`, freq in Hz), which is the *same*
#     quantity as dB/(km·Hz) — the OALIB case that uses it is titled ".001dB/kmHz". The symbol name
#     here keeps the plan's `:dB_per_kmHz`.
#
# `'m'` (dB/m with a frequency power law) is a seventh option in the modern toolbox. It needs two
# extra parameters per medium that are read from records this package does not model, so it is
# deliberately absent from the table below and the `.env` reader names it as unsupported rather than
# silently reading it as `'M'`.

"""
Nepers per decibel: `1 / 8.6858896`. `8.6858896 = 20 / log(10)` is the constant KRAKEN's `CRCI`
spells out, and it is used here to the same digits so the two agree exactly rather than nearly.
"""
const DB_PER_NEPER = 8.6858896

"""
`1000 * DB_PER_NEPER`, spelled out as its own literal rather than computed.

`CRCI` writes `8685.8896` for the dB/(m·kHz) case and `8.6858896` for the dB/m one, and
`1000 * 8.6858896` is not bit-identical to `8685.8896` in floating point. Transcribing both literals
makes the Julia conversion agree with the Fortran to the last bit instead of to fifteen digits.
"""
const DB_PER_NEPER_KHZ = 8685.8896

"""
    ATTENUATION_UNIT_CHARS::Dict{Char,Symbol}

Map from the attenuation-unit character in a KRAKEN top-option string (`TopOpt(3:3)`) to the symbol
[`attenuation_nepers_per_m`](@ref) accepts. Two are easy to misread: `'M'` is dB per *metre*, not
dB/km, and `'F'` is dB/(m·kHz), the same quantity as dB/(km·Hz).

# Example
```jldoctest
julia> ATTENUATION_UNIT_CHARS['M']
:dB_per_m

julia> env = UnderwaterEnv(pekeris_env(; αb=0.1)...; atten_units=ATTENUATION_UNIT_CHARS['M']);

julia> env.atten_units
:dB_per_m
```
"""
const ATTENUATION_UNIT_CHARS = Dict(
    'N' => :nepers_per_m,
    'M' => :dB_per_m,
    'F' => :dB_per_kmHz,
    'W' => :dB_per_wavelength,
    'Q' => :Q,
    'L' => :loss_parameter,
)

"""
    DEFAULT_ATTENUATION_UNITS::Symbol

The default attenuation units: `:dB_per_wavelength`, KRAKEN's `'W'`.

This is KRAKEN's most common choice and the one the test-only `.env` writer (`DEFAULT_TOPOPT`)
already emitted while every `αp` was zero, so it is the value that keeps existing environments
reading exactly as they did.

# Example
```jldoctest
julia> UnderwaterEnv(pekeris_env(; αb=0.5)...).atten_units === DEFAULT_ATTENUATION_UNITS
true
```
"""
const DEFAULT_ATTENUATION_UNITS = :dB_per_wavelength

"""
    attenuation_nepers_per_m(α, c, freq, units::Symbol)

Convert an attenuation `α` given in `units` into nepers per metre, at sound speed `c` (m/s) and
frequency `freq` (Hz).

`units` is one of `:nepers_per_m`, `:dB_per_m`, `:dB_per_kmHz`, `:dB_per_wavelength`, `:Q`,
`:loss_parameter`, the six conventions `CRCI` implements, keyed off `TopOpt(3:3)` (see
[`ATTENUATION_UNIT_CHARS`](@ref)).

| symbol | char | meaning | conversion |
|---|---|---|---|
| `:nepers_per_m` | `N` | nepers/m | `α` |
| `:dB_per_m` | `M` | dB/m | `α / 8.6858896` |
| `:dB_per_kmHz` | `F` | dB/(m·kHz), i.e. dB/(km·Hz) | `α · freq / 8685.8896` |
| `:dB_per_wavelength` | `W` | dB/wavelength | `α · freq / (8.6858896 · c)` |
| `:Q` | `Q` | quality factor | `ω / (2 c α)` |
| `:loss_parameter` | `L` | loss parameter | `α · ω / c` |

Four of the six depend on frequency, which is why an environment stores the raw values and this
conversion happens inside the solve. The degenerate guards (`c == 0`, `c·α == 0`) are KRAKEN's own
and return zero rather than a division by zero. `Q = 0` in particular is how a lossless medium is
spelled under that convention, so it has to mean "no loss" and not `Inf`.

# Example
```jldoctest
julia> attenuation_nepers_per_m(8.6858896, 1500.0, 100.0, :dB_per_m)   # 8.686 dB = 1 neper
1.0

julia> attenuation_nepers_per_m(0.0, 1500.0, 100.0, :Q)                # Q = 0 means lossless
0.0
```
"""
function attenuation_nepers_per_m(α, c, freq, units::Symbol)
    T = float(promote_type(typeof(α), typeof(c), typeof(freq)))
    ω = 2pi * freq
    if units === :nepers_per_m
        return convert(T, α)
    elseif units === :dB_per_m
        return convert(T, α / DB_PER_NEPER)
    elseif units === :dB_per_kmHz
        return convert(T, α * freq / DB_PER_NEPER_KHZ)
    elseif units === :dB_per_wavelength
        return iszero(c) ? zero(T) : convert(T, α * freq / (DB_PER_NEPER * c))
    elseif units === :Q
        return iszero(c * α) ? zero(T) : convert(T, ω / (2 * c * α))
    elseif units === :loss_parameter
        return iszero(c) ? zero(T) : convert(T, α * ω / c)
    end
    return throw(
        ArgumentError(
            "Unknown attenuation units $(repr(units)); expected one of $(sort(collect(values(ATTENUATION_UNIT_CHARS))))"
        ),
    )
end

### Boundary conditions

"""
    BoundaryCondition

Supertype of the conditions that close the depth-separated problem at the top of the water column
and at the bottom of the last medium. They correspond to KRAKEN's boundary-option characters:
[`PressureRelease`](@ref) is `V`, [`RigidBoundary`](@ref) is `R`, [`AcousticHalfspace`](@ref) is `A`.

The types are tags and carry no data. A half-space's properties stay on the environment (`cb`, `ρb`,
`αb` for the bottom), which is where the reverse-mode rules and the Mooncake bridge read them. Pass
them to [`UnderwaterEnv`](@ref) as its `top_bc` and `bottom_bc` keywords.

# Example
```jldoctest
julia> all(bc -> bc isa BoundaryCondition, (PressureRelease(), RigidBoundary(), AcousticHalfspace()))
true
```
"""
abstract type BoundaryCondition end

"""
    PressureRelease()

A vacuum beyond the boundary, so the pressure vanishes on it: KRAKEN's `V` option. This is the
default top boundary of an [`UnderwaterEnv`](@ref), the free sea surface. It may also close the
bottom, in which case the half-space row of `sspHS` is ignored.

# Example
```jldoctest
julia> env = UnderwaterEnv(pekeris_env()...; bottom_bc=PressureRelease());

julia> env.top_bc, env.bottom_bc
(PressureRelease(), PressureRelease())
```
"""
struct PressureRelease <: BoundaryCondition end

"""
    RigidBoundary()

A perfectly rigid boundary, so the normal particle velocity (and with it `∂ψ/∂z`) vanishes on it:
KRAKEN's `R` option. Allowed at the top or the bottom.

# Example
```jldoctest
julia> env = UnderwaterEnv(pekeris_env()...; bottom_bc=RigidBoundary());

julia> sol = kraken_jl(env, 50.0);

julia> length(sol.kr)
7
```
"""
struct RigidBoundary <: BoundaryCondition end

"""
    AcousticHalfspace()

A homogeneous fluid half-space beyond the boundary: KRAKEN's `A` option. This is the default bottom
boundary of an [`UnderwaterEnv`](@ref), whose half-space sound speed, density and attenuation are its
`cb`, `ρb` and `αb`.

Supported at the bottom only. Above the surface it describes no modal problem; see
[`assert_supported_boundaries`](@ref).

# Example
```jldoctest
julia> UnderwaterEnv(pekeris_env()...).bottom_bc
AcousticHalfspace()
```
"""
struct AcousticHalfspace <: BoundaryCondition end

# Print as the exported constructor call. The default `show` qualifies the name with `Kraken.` in any
# module that has not imported it, so an environment's `show` and the unsupported-boundary error would
# otherwise read differently depending on where they are printed.
Base.show(io::IO, bc::BoundaryCondition) = print(io, nameof(typeof(bc)), "()")

### Underwater Environment

"""
    UnderwaterEnvFORTRAN{T}

The three KRAKEN `.env`-style matrices of an environment, `ssp`, `layers` and `sspHS`, stored as they
are rather than interpreted. [`UnderwaterEnv`](@ref) has a constructor that takes one.
"""
struct UnderwaterEnvFORTRAN{T<:Real}
    ssp::Matrix{T}
    layers::Matrix{T}
    sspHS::Matrix{T}
end

"""
    UnderwaterEnvFORTRAN(ssp, layers, sspHS)

Bundle the three KRAKEN-layout matrices, promoted to a common element type.

# Arguments
- `ssp`: the sound-speed table, one row per sample, columns `[z, cp, cs, ρ, αp, αs]`.
- `layers`: one row per medium; column 3 is the depth of the medium's lower interface.
- `sspHS`: two rows, the top and bottom half-spaces, in the same column layout as `ssp`.

The layout and units are the ones [`UnderwaterEnv`](@ref) documents.

# Example
```jldoctest
julia> fenv = UnderwaterEnvFORTRAN(pekeris_env()...)
UnderwaterEnvFORTRAN{Float64}

julia> UnderwaterEnv(fenv).depth
100.0
```
"""
function UnderwaterEnvFORTRAN(ssp, layers, sspHS)
    ssp, layers, sspHS = promote(ssp, layers, sspHS)
    return UnderwaterEnvFORTRAN{eltype(ssp)}(ssp, layers, sspHS)
end

function Base.show(io::IO, ::UnderwaterEnvFORTRAN{T}) where {T}
    return print(io, "UnderwaterEnvFORTRAN{$T}")
end

"""
    UnderwaterEnv{T1,T2,T3,T4,TB,BB}

A range-independent underwater environment: the sound speed, density and attenuation profiles of the
water column and sediment layers, the bottom half-space, the layer interfaces, and the two boundary
conditions. Build one with `UnderwaterEnv(ssp, layers, sspHS; ...)`; the fields below are what the
solver reads.

# Fields
- `c`, `ρ`, `α`: the [`SampledSSP`](@ref), [`SampledDensity`](@ref) and
  [`SampledAttenuation`](@ref) profiles of the whole column.
- `cb`, `ρb`, `αb`: sound speed (m/s), density (kg/m³) and attenuation of the bottom half-space.
- `h_vec`, `layer_depth`: each medium's thickness and the depth of its lower interface (m).
- `depth`: the depth of the last interface, where the bottom boundary sits.
- `atten_units`: the units of `α` and `αb`, one of the values of [`ATTENUATION_UNIT_CHARS`](@ref).
- `top_bc`, `bottom_bc`: the [`BoundaryCondition`](@ref)s.

`α` and `αb` are the water-column and half-space attenuations in the units named by `atten_units`;
nothing converts them until a frequency is known. An environment whose attenuations are all zero is
lossless and [`kraken_jl`](@ref) then returns real `Float64` wavenumbers; see [`is_lossy`](@ref).

`top_bc` and `bottom_bc` are the [`BoundaryCondition`](@ref)s closing the problem above the water
column and below the last medium.
"""
struct UnderwaterEnv{
    T1<:SoundSpeedProfile,T2<:DensityProfile,T3<:Real,T4<:AttenuationProfile,TB<:BoundaryCondition,BB<:BoundaryCondition
}
    c::T1
    ρ::T2
    cb::T3
    ρb::T3
    h_vec::Vector{T3}
    layer_depth::Vector{T3}
    depth::T3
    α::T4
    αb::T3
    atten_units::Symbol
    top_bc::TB
    bottom_bc::BB
end

"""
    UnderwaterEnv(ssp, layers, sspHS; atten_units=:dB_per_wavelength, ssp_interp=:c_linear,
                  top_bc=PressureRelease(), bottom_bc=AcousticHalfspace())

Build an environment from the three matrices of a KRAKEN `.env` file. Every
[standard environment](@ref pekeris_env) returns this triple, so `UnderwaterEnv(pekeris_env()...)`
is the usual way in.

# Arguments
- `ssp`: the sound-speed table, one row per sample, columns `[z, cp, cs, ρ, αp, αs]`: depth (m,
  positive downwards), compressional and shear speed (m/s; shear is unused), density (**kg/m³**, not
  the g/cm³ of a `.env` file), compressional and shear attenuation. A layer interface is written as
  two rows at the same depth (or `z` and `z + eps(z)`), one for each side.
- `layers`: one row per medium; column 3 is the depth of the medium's lower interface. The other
  columns are unused.
- `sspHS`: two rows in the `ssp` layout, the top and bottom half-spaces. Only the bottom row is read,
  and only when `bottom_bc` is an [`AcousticHalfspace`](@ref).

# Keyword arguments
- `atten_units`: the units of the `αp` column and the half-space's; see
  [`attenuation_nepers_per_m`](@ref).
- `ssp_interp`: `:c_linear`, `:n2_linear` or `:cubic_spline`; see [`SampledSSP`](@ref).
- `top_bc`, `bottom_bc`: the [`BoundaryCondition`](@ref)s.

`depth`, the interface with the bottom half-space, is taken from `layers[end, 3]` in both this
constructor and the `UnderwaterEnvFORTRAN` one. `layers` is what defines the media boundaries (it is
already the sole input to `get_thickness`, which sizes the finite-difference mesh); the `ssp` table
is only samples *within* those media. They coincide in every well-formed environment, but when they
disagree it is `ssp` that is short or long, not `layers` that is wrong.

`top_bc` and `bottom_bc` default to a pressure-release surface over an acoustic half-space, which is
what KRAKEN's `V` top option and `A` bottom option describe. The top may also be a
[`RigidBoundary`](@ref), and the bottom a [`RigidBoundary`](@ref) or [`PressureRelease`](@ref), in
which case `sspHS`'s bottom row is not used. A top [`AcousticHalfspace`](@ref) constructs, but
[`AcousticProblemProperties`](@ref) refuses to solve it.

# Example
```jldoctest
julia> ssp = [0.0 1500.0 0.0 1000.0 0.0 0.0
              100.0 1500.0 0.0 1000.0 0.0 0.0];

julia> layers = [0.0 0.0 100.0];

julia> sspHS = [0.0 343.0 0.0 1.21 0.0 0.0
                100.0 1600.0 0.0 1500.0 0.0 0.0];

julia> env = UnderwaterEnv(ssp, layers, sspHS);

julia> env.depth, env.cb, env.ρb
(100.0, 1600.0, 1500.0)
```
"""
function UnderwaterEnv(
    ssp,
    layers,
    sspHS;
    atten_units::Symbol=DEFAULT_ATTENUATION_UNITS,
    ssp_interp::Symbol=DEFAULT_SSP_INTERPOLATION,
    top_bc::BoundaryCondition=PressureRelease(),
    bottom_bc::BoundaryCondition=AcousticHalfspace(),
)
    c = SampledSSP(ssp[:, 1], ssp[:, 2], ssp_interp)
    ρ = SampledDensity(ssp[:, 1], ssp[:, 4])
    α = SampledAttenuation(ssp[:, 1], ssp[:, 5])
    ρb = sspHS[2, 4]
    cb = sspHS[2, 2]
    αb = sspHS[2, 5]
    layer_thickness = get_thickness(layers)
    layer_depth = layers[:, 3]
    depth = layers[end, 3]
    return UnderwaterEnv{typeof(c),typeof(ρ),typeof(cb),typeof(α),typeof(top_bc),typeof(bottom_bc)}(
        c, ρ, cb, ρb, layer_thickness, layer_depth, depth, α, αb, atten_units, top_bc, bottom_bc
    )
end

"""
    UnderwaterEnv(krak_ssp::UnderwaterEnvFORTRAN; atten_units, ssp_interp, top_bc, bottom_bc)

Build an environment from the matrices bundled in an [`UnderwaterEnvFORTRAN`](@ref). Identical to
`UnderwaterEnv(krak_ssp.ssp, krak_ssp.layers, krak_ssp.sspHS; ...)`, keywords and defaults included.

# Example
```jldoctest
julia> UnderwaterEnv(UnderwaterEnvFORTRAN(one_layer_env()...)).layer_depth
2-element Vector{Float64}:
 100.0
 120.0
```
"""
function UnderwaterEnv(
    krak_ssp::UnderwaterEnvFORTRAN{T};
    atten_units::Symbol=DEFAULT_ATTENUATION_UNITS,
    ssp_interp::Symbol=DEFAULT_SSP_INTERPOLATION,
    top_bc::BoundaryCondition=PressureRelease(),
    bottom_bc::BoundaryCondition=AcousticHalfspace(),
) where {T}
    c = SampledSSP(krak_ssp.ssp[:, 1], krak_ssp.ssp[:, 2], ssp_interp)
    ρ = SampledDensity(krak_ssp.ssp[:, 1], krak_ssp.ssp[:, 4])
    α = SampledAttenuation(krak_ssp.ssp[:, 1], krak_ssp.ssp[:, 5])
    ρb = krak_ssp.sspHS[2, 4]
    cb = krak_ssp.sspHS[2, 2]
    αb = krak_ssp.sspHS[2, 5]
    layer_thickness = get_thickness(krak_ssp.layers)
    layer_depth = krak_ssp.layers[:, 3]
    depth = krak_ssp.layers[end, 3]  # see the note on the (ssp, layers, sspHS) constructor
    return UnderwaterEnv{typeof(c),typeof(ρ),T,typeof(α),typeof(top_bc),typeof(bottom_bc)}(
        c, ρ, cb, ρb, layer_thickness, layer_depth, depth, α, αb, atten_units, top_bc, bottom_bc
    )
end

function Base.show(io::IO, env::UnderwaterEnv{T1,T2,T3}) where {T1,T2,T3}
    print(io, "UnderwaterEnv{$T1, $T2, $T3}", is_lossy(env) ? " (lossy, $(env.atten_units))" : "")
    return print(io, " [top: ", env.top_bc, ", bottom: ", env.bottom_bc, "]")
end

"""
    is_lossy(env::UnderwaterEnv) -> Bool

Whether `env` declares any attenuation at all, in the water column or in the bottom half-space.

This is the switch that decides whether [`kraken_jl`](@ref) returns complex wavenumbers or real ones.
It tests the *stored* values rather than the converted ones, on purpose: `Q = 0` converts
to zero nepers/m and `α = 0` does too, so both spellings of "lossless" take the same branch.

Under AD this is a discrete decision on a parameter value, in the same family as the mesh-schedule
choice in `kraken_jl`, and `α = 0` is a kink: `imag(kr)` is identically zero below it and
linear above. The two AD modes therefore take **opposite sides** there and neither warns.
ForwardDiff's `iszero` on a `Dual` sees the seed and takes the lossy branch (right-hand derivative),
while Zygote evaluates this on the primal and takes the lossless one (zero). Differentiate at a
nonzero attenuation. See the note at the end of `src/kraken_ad.jl`.

# Example
```jldoctest
julia> is_lossy(UnderwaterEnv(pekeris_env()...)), is_lossy(UnderwaterEnv(pekeris_env(; αb=0.5)...))
(false, true)
```
"""
is_lossy(env::UnderwaterEnv) = any(!iszero, env.α.α) || !iszero(env.αb)

"""
    assert_supported_boundaries(env::UnderwaterEnv)

Throw an `ArgumentError` unless the finite-difference scheme implements `env`'s pair of boundary
conditions. Every pair is supported except an [`AcousticHalfspace`](@ref) *top*, which is out of
scope: every KRAKEN test case that uses one is a transparent surface with no trapped modes, an air
half-space behaves as [`PressureRelease`](@ref) in practice, and ice is elastic.

It dispatches on the boundary *types* and never on a value, so it has nothing to differentiate and
nothing that could send the AD modes down different branches.
"""
assert_supported_boundaries(env::UnderwaterEnv) = _assert_supported_boundaries(env.top_bc, env.bottom_bc)

_assert_supported_boundaries(::Union{PressureRelease,RigidBoundary}, ::BoundaryCondition) = nothing
function _assert_supported_boundaries(top::AcousticHalfspace, bottom::BoundaryCondition)
    return throw(
        ArgumentError(
            "Kraken.jl does not solve with an $top top boundary: it describes a transparent surface with " *
            "no trapped modes (and an air half-space behaves as PressureRelease()). Use PressureRelease() " *
            "or RigidBoundary() for the top.",
        ),
    )
end

### How each boundary closes the finite-difference system
#
# The mesh samples the mode wherever its value is unknown, and the boundary conditions decide where
# that is. They follow `BCImpedance` in `Kraken/kraken.f90`, which writes every condition as
# `f ψ + g ψ'/ρ = 0`:
#
#   * `PressureRelease` (`f = 1, g = 0`) — `ψ = 0` is known, so the boundary is *not* a mesh point.
#     At the surface that is what the mesh has always done; at the bottom the last layer stops one
#     step short of `D`. Fortran keeps the point and decouples its row, which is the same system.
#   * `RigidBoundary` (`f = 0, g = 1`) — `ψ' = 0` constrains the derivative, so the boundary is a mesh
#     point, and eliminating the ghost point beyond it halves that row: the diagonal and the `kr²`
#     weight both carry a factor ½, the off-diagonal does not.
#   * `AcousticHalfspace` — the same halved row, less the half-space admittance `g = γ/ρb` of
#     [`get_g`](@ref) (Fortran's `f/g`). Bottom only.
#
# The half-space methods are the expressions this file used before boundary conditions existed,
# spelled identically, which is what keeps every existing result bit-identical.

# Mesh points a boundary adds to (or removes from) its end layer, relative to one per interval.
top_extra_points(::PressureRelease) = 0
top_extra_points(::RigidBoundary) = 1
bottom_extra_points(::PressureRelease) = -1
bottom_extra_points(::BoundaryCondition) = 0

# First depth of the top layer's mesh, and last depth of the bottom layer's.
mesh_top(::PressureRelease, z_top, Δz) = z_top + Δz
mesh_top(::RigidBoundary, z_top, Δz) = z_top
mesh_bottom(::PressureRelease, z_bot, Δz) = z_bot - Δz
mesh_bottom(::BoundaryCondition, z_bot, Δz) = z_bot

# The sound speed that sets the target mesh spacing. With a half-space it is the half-space's, and
# the solver requires it to be the fastest medium; a perfect bottom has no speed of its own.
function mesh_soundspeed(::AcousticHalfspace, env)
    @assert maxsoundspeed(env.c) < env.cb
    return env.cb
end
mesh_soundspeed(::BoundaryCondition, env) = maxsoundspeed(env.c)

# The lowest wavenumber `bisection` searches. Above a half-space's cutoff, modes are trapped; between
# perfect boundaries every mode with `kr² > 0` is.
function kr_search_min(::AcousticHalfspace, ω, env)
    # Lossless: 0.9999 keeps clear of the cutoff, where `γ → 0` and the mode's energy integral
    # diverges. A lossy half-space has `Re(γ̃) > 0` at the cutoff, and `kraken.exe` searches up to a
    # phase speed of `cb` exactly, so the same modes are found only by going all the way. The test
    # is on the plain value: a ForwardDiff solve at `αb = 0` must stay on the lossless bound, because
    # at the cutoff itself `γ̃² = 0 + εi` has a square root with no derivative.
    return iszero(primal_value(env.αb)) ? ω / (0.9999 * env.cb) : ω / env.cb
end
kr_search_min(::BoundaryCondition, ω, env) = zero(ω)

# The highest wavenumber `bisection` searches, given `max(ω/c)`. Between two rigid boundaries an
# isovelocity column's first mode is the plane wave ψ = const, whose kr is `ω/c` *exactly* — on the
# bound itself, where `det_sturm` returns roundoff and no bracket can enclose the root. Widening by a
# hair lets it; no mode can lie above `max(ω/c)`, so nothing spurious gets in.
kr_search_max(::BoundaryCondition, ::BoundaryCondition, kr_max) = kr_max
kr_search_max(::RigidBoundary, ::RigidBoundary, kr_max) = kr_max * (1 + 1e-8)

# Inverse iteration's starting vector, `N` entries of type `T`. A constant vector is the default, but
# between two rigid boundaries it *is* the plane-wave eigenvector of a homogeneous column, exactly
# orthogonal to every other mode — so iterating toward another mode can satisfy the stopping test while
# still sitting on the plane wave (measured: mode 2 of an isovelocity rigid/rigid column came back as
# mode 1). A decaying exponential overlaps every cosine mode, since its cosine transform never vanishes.
initial_mode_guess(::BoundaryCondition, ::BoundaryCondition, T, N) = normalize(ones(T, N))
initial_mode_guess(::RigidBoundary, ::RigidBoundary, T, N) = normalize(T.(exp.(-(0:(N - 1)) ./ N)))

# The factor on the last row's diagonal and `kr²` weight: ½ where the bottom is a mesh point.
bottom_row_factor(::PressureRelease) = 1.0
bottom_row_factor(::BoundaryCondition) = 0.5

# Halve the first row for a rigid surface. The bottom row's factor is applied where it always was.
close_top_row(::PressureRelease, a_vec, λ_scaling) = (a_vec, λ_scaling)
function close_top_row(::RigidBoundary, a_vec, λ_scaling)
    return vcat(a_vec[1] / 2, a_vec[2:end]), vcat(λ_scaling[1] / 2, λ_scaling[2:end])
end

# Put a boundary's value back onto an end layer's samples for integration, unless it is a mesh point.
close_top(::PressureRelease, head, x) = vcat(head, x)
close_top(::RigidBoundary, head, x) = x
close_bottom(::PressureRelease, tail, x) = vcat(x, tail)
close_bottom(::BoundaryCondition, tail, x) = x

"""
    close_medium(i, n, env, head, tail, x)

Medium `i` of `n`'s samples `x`, extended up to the medium's top interface with `head` and, for the
last medium, down to the bottom with `tail`. At an end where the boundary is itself a mesh point,
`x` already reaches it and is not extended.
"""
function close_medium(i, n, env, head, tail, x)
    x = i == 1 ? close_top(env.top_bc, head, x) : vcat(head, x)
    return i == n ? close_bottom(env.bottom_bc, tail, x) : x
end

# The bottom half-space's share of a mode's energy, `ψ(D)² ∂g/∂(kr²)` with `g` the admittance of
# `bottom_admittance`. For a lossless half-space that is `ψ(D)² / (2 ρb γ)`; for a lossy one it is
# `ψ(D)² Re(1/(2γ̃)) / ρb`, which is what `kraken.exe` gets by differencing its admittance in
# `Normalize`. Zero without a half-space.
function bottom_energy(::AcousticHalfspace, v, kr, env, props)
    x = halfspace_gamma2(kr, env, props)
    dγ = iszero(imag(x)) ? 1 / (2 * sqrt(real(x))) : real(1 / (2 * sqrt(x)))
    return v[end]^2 * dγ / env.ρb
end
bottom_energy(::BoundaryCondition, v, kr, env, props) = zero(eltype(v))

### Sound Speed and Density Functions to extract values from profiles at a give depth from profiles
"""
    soundspeed(ssp::SampledSSP, z)

Get the sound speed (m/s) at depth `z` (m), interpolated as the profile's `mode` says. `z` may be a
number or a vector of depths.

Depths are **positive downwards** from the surface, the same convention as the `ssp` table an
[`UnderwaterEnv`](@ref) is built from. A negative depth is not an error: it lies above the first
sample, and the profile extrapolates as a constant, so it silently returns the surface value.

# Example
```jldoctest
julia> env = UnderwaterEnv(munk_env()...);

julia> soundspeed(env.c, 1300.0)   # the sound-channel axis
1500.0

julia> soundspeed(env.c, -1300.0) == soundspeed(env.c, 0.0)
true
```
"""
function soundspeed end

soundspeed(ssp::SampledSSP1D, z) = ssp_from_interp(ssp.mode, ssp.f(z))

"""
    maxsoundspeed(ssp::SampledSSP)

The largest tabulated sound speed (m/s) in `ssp`. Over an [`AcousticHalfspace`](@ref) the solver
requires it to be below the half-space speed `cb`.

# Example
```jldoctest
julia> maxsoundspeed(UnderwaterEnv(one_layer_env()...).c)
1550.0
```
"""
function maxsoundspeed end

maxsoundspeed(ssp::SampledSSP) = maximum(ssp.c)

"""
    density(ρ::SampledDensity, z)

Get the density (kg/m³) at depth `z` (m, positive downwards). `z` may be a number or a vector. The
depth convention, and the constant extrapolation outside the table, are as for
[`soundspeed`](@ref).

At a layer interface the value is the one from the medium above.

# Example
```jldoctest
julia> env = UnderwaterEnv(one_layer_env()...);

julia> density(env.ρ, [50.0, 100.0, 110.0])
3-element Vector{Float64}:
 1000.0
 1000.0
 1500.0
```
"""
function density end

density(ρ::SampledDensity1D, z) = ρ.f(z)

### Finite Difference Scheme
### Functions that convert SSP information (similar to KRAKEN) to environment and problem structs
function get_thickness(layers::Matrix{<:Real})
    # `vcat(0.0, col)` rather than `vcat(0.0, col...)`: splatting the column routes the whole thing
    # through `Core._apply_iterate`, whose reverse-mode adjoint cannot be composed with the
    # `getindex` pullback feeding it. Same result, and layer thicknesses stay differentiable — which
    # they must be, since every depth derivative enters the mesh through them.
    a = vcat(0.0, layers[:, 3])
    return a[2:end] - a[1:(end - 1)]
end

"""
    get_Nz_vec(env::UnderwaterEnv, freq; n_per_wavelength=20, factor=1)

Get the number of mesh points and the mesh spacing for each layer of the `env` for building the finite-difference scheme.
This process is dependent on the frequency `f`.

# Arguments
- `env::UnderwaterEnv`: Underwater environment struct.
- `f::Real`: Frequency of the acoustic problem.
- `n_per_wavelength::Int=20`: Number of mesh points per wavelength.
- `factor::Int=1`: factor of the mesh spacing.
"""
function get_Nz_vec(env::UnderwaterEnv, freq; n_per_wavelength=20, factor=1)
    ω = 2π * freq
    @assert ω >= 0 "Frequency must be non-negative"
    kr_max = ω / mesh_soundspeed(env.bottom_bc, env)  # the bottom half-space speed, when there is one
    Lmin = 2π / kr_max   # The lowest wavelength available in the problem
    # 20 points per wavelength. `factor` is for Richardson extrapolation.
    Δz = Lmin / n_per_wavelength

    # The interval count is an integer and so is piecewise constant in the parameters, but `Δz_vec` is
    # `h / n` — *linear* in the layer thickness, hence differentiable. Written as comprehensions
    # rather than a fill-in loop so reverse-mode AD can trace it; see the seam note at the top.
    n_intervals = [n_mesh_points(h, Δz, factor) for h in env.h_vec]
    Δz_vec = env.h_vec ./ n_intervals
    # `Nz_vec` counts mesh *points*: one per interval, plus one for a rigid surface (a mesh point) and
    # less one for a vacuum bottom (not one). See the boundary notes above `top_extra_points`.
    last_layer = length(n_intervals)
    Nz_vec = [
        n + (i == 1 ? top_extra_points(env.top_bc) : 0) + (i == last_layer ? bottom_extra_points(env.bottom_bc) : 0) for
        (i, n) in enumerate(n_intervals)
    ]
    return Nz_vec, Δz_vec
end

"""
    n_mesh_points(h, Δz, factor)

Number of mesh points for a layer of thickness `h` at target spacing `Δz`, never fewer than 10.

Split out as its own function only so the AD rules can mark it non-differentiable in one place:
`ceil` has no derivative and reverse mode refuses to trace it, even though the result is an `Int` and
is piecewise constant in the parameters.
"""
n_mesh_points(h, Δz, factor) = max(10, ceil(Int, h / Δz) * factor)

"""
    get_z_vec(env::UnderwaterEnv, Nz_vec, Δz_vec)

Get the depth vector for each layer of the underwater environment according to the number of mesh points `Nz_vec`
 and mesh spacing `Δz_vec`.
"""
function get_z_vec(env::UnderwaterEnv, Nz_vec, Δz_vec)
    # Layer `i` runs from the previous layer's bottom to its own, and its mesh starts one step in and
    # ends on its bottom interface — except at the two ends, where the boundary conditions decide (a
    # rigid surface is sampled at `z = 0`, a vacuum bottom is not sampled at `D`). With the default
    # pressure-release surface there is no `z = 0` sample; see the Architecture Decisions.
    # Non-mutating so reverse-mode AD can trace the layer-depth dependence.
    z_starts = vcat(zero(eltype(env.layer_depth)), env.layer_depth[1:(end - 1)])
    last_layer = length(Nz_vec)
    return [
        layer_mesh(
            i == 1 ? mesh_top(env.top_bc, z_starts[i], Δz_vec[i]) : z_starts[i] + Δz_vec[i],
            i == last_layer ? mesh_bottom(env.bottom_bc, env.layer_depth[i], Δz_vec[i]) : env.layer_depth[i],
            Nz_vec[i],
        ) for i in eachindex(Nz_vec)
    ]
end

"""
    layer_mesh(z_top, z_bot, Nz)

`Nz` equally spaced depths from `z_top` to `z_bot` inclusive: `collect(range(z_top, z_bot, Nz))` and
nothing else.

It exists as a named function so `src/kraken_ad.jl` can hang an `rrule` on it. `range` builds a
`StepRangeLen` whose fields are `Base.TwicePrecision`, which reverse-mode AD cannot construct.
Open-coding the interpolation as a broadcast, the obvious workaround, is **not** acceptable here: it
moves interior mesh points by up to ~13 ulp, and that is enough to push `two_layer_slope` past the
1e-4 wavenumber tolerance it is cross-validated against. `range` stays, and the rule supplies the
derivative, which is exact linear interpolation.
"""
layer_mesh(z_top, z_bot, Nz) = collect(range(z_top, z_bot, Nz))

"""
    AcousticProblemProperties{T,T2}

The finite-difference mesh for one environment at one frequency: step 2 of the solve, between the
environment and the [`AcousticProblemCache`](@ref). [`kraken_jl`](@ref) builds these itself; you need
one only to drive the lower-level functions ([`bisection`](@ref), [`find_kr`](@ref),
[`inverse_iteration`](@ref), …) by hand.

# Fields
- `freq`: frequency (Hz).
- `Nz_vec`: mesh points in each medium.
- `Δz_vec`: mesh spacing in each medium (m).
- `zn_vec`: each medium's mesh depths (m, positive downwards).
"""
struct AcousticProblemProperties{T<:Real,T2<:Real}
    freq::T
    Nz_vec::Vector{Int}
    Δz_vec::Vector{T2}
    zn_vec::Vector{Vector{T2}}
end

"""
    AcousticProblemProperties(env::UnderwaterEnv, freq; factor::Int=1, n_per_wavelength=20)

Choose the mesh for `env` at frequency `freq` (Hz).

The target spacing is `n_per_wavelength` points per wavelength at the fastest speed that bounds the
problem (the half-space's `cb`, or the column's own maximum over a rigid or vacuum bottom), and every
medium gets at least 10 intervals. `factor` multiplies the interval count; [`kraken_jl`](@ref) passes
`1, 2, 4, …` to build the successively finer meshes it Richardson-extrapolates across.

Throws an `ArgumentError` for an [`AcousticHalfspace`](@ref) top boundary, which the solver does not
support.

# Example
```jldoctest
julia> env = UnderwaterEnv(pekeris_env()...);

julia> props = AcousticProblemProperties(env, 100.0)
AcousticProblemProperties{Float64,Float64}(1 layers)

julia> props.Nz_vec, props.Δz_vec
([125], [0.8])
```
"""
function AcousticProblemProperties(env::UnderwaterEnv, freq; factor::Int=1, n_per_wavelength=20)
    if freq isa Int
        freq = float(freq)
    end
    assert_supported_boundaries(env)
    Nz_vec, Δz_vec = get_Nz_vec(env, freq; factor=factor, n_per_wavelength=n_per_wavelength)
    zn_vec = get_z_vec(env, Nz_vec, Δz_vec)

    return AcousticProblemProperties{eltype(freq),eltype(Δz_vec)}(freq, Nz_vec, Δz_vec, zn_vec)
end

function Base.show(io::IO, props::AcousticProblemProperties{T,T2}) where {T,T2}
    return print(io, "AcousticProblemProperties{", T, ",", T2, "}(", length(props.Nz_vec), " layers)")
end

### Prepare vectors for the finite difference scheme
a_element(c, ρ, f, h) = @. (-2 + h^2 * (2pi * f / c)^2) / (h * ρ)
e_element(ρ, h) = @. 1 / (h * ρ)

"""
    get_g(kr, env::UnderwaterEnv, props::AcousticProblemProperties)

Get the value of `g` for the bottom half-space finite-difference element: `√(kr² - (ω/cb)²) / ρb`,
or zero when the bottom is a [`RigidBoundary`](@ref) or [`PressureRelease`](@ref) and there is no
half-space.

When the half-space attenuates (`env.αb != 0`), `g = Re(√(kr² - ω²/c̃b²)) / ρb` with the complex
sound speed `c̃b`, as in `kraken.exe`; see [`halfspace_gamma2`](@ref). That form is defined for
every `kr`.

With a lossless half-space, only defined for `kr >= 2π * freq / cb`, i.e. for modes that are evanescent in the
bottom half-space. Below that cutoff the vertical wavenumber in the bottom is real (a radiating,
leaky mode) and this real-valued formulation has no solution. `bisection` therefore only ever
searches `kr ∈ [ω/cb, max(ω/c)]`; calling `get_g` (or `det_sturm`) below the cutoff throws a
`DomainError` from `sqrt`.

# Arguments
- `kr`: trial horizontal wavenumber (1/m).
- `env`: the environment; `cb`, `ρb`, `αb`, `atten_units` and `bottom_bc` are read.
- `props`: the problem properties, for the frequency.

# Example
```jldoctest
julia> env = UnderwaterEnv(pekeris_env()...);

julia> props = AcousticProblemProperties(env, 100.0);

julia> kr = 2π * 100 / 1550;   # between ω/cb and ω/c

julia> round(get_g(kr, env, props); sigdigits=4)
6.703e-5
```
"""
get_g(kr, env::UnderwaterEnv, props::AcousticProblemProperties) = bottom_admittance(env.bottom_bc, kr, env, props)

function bottom_admittance(::AcousticHalfspace, kr, env, props)
    x = halfspace_gamma2(kr, env, props)
    # The lossless branch keeps the `DomainError` below the cutoff that callers rely on.
    γ = iszero(imag(x)) ? sqrt(real(x)) : real(sqrt(x))
    return γ / env.ρb
end

"""
    halfspace_loss_tangent(αb, cb, freq, units)

The ratio `δ = Im(c̃b) / cb` of the bottom half-space's complex sound speed
`c̃b = cb (1 + iδ)`, and its partial derivatives, as `(; δ, dαb, dcb, dfreq)`.

`δ` is `a cb / ω` with `a` from [`attenuation_nepers_per_m`](@ref). The derivatives are stated per
unit here because the reverse-mode rules need them and the unit conversion is a branch on a symbol.
"""
function halfspace_loss_tangent(αb, cb, freq, units::Symbol)
    ω = 2pi * freq
    δ = attenuation_nepers_per_m(αb, cb, freq, units) * cb / ω
    z = zero(δ)
    if iszero(αb)
        # δ = 0, and only its slope in αb survives. `:Q` has δ = 1/(2αb) and treats αb = 0 as lossless.
        dαb = if units === :nepers_per_m
            cb / ω
        elseif units === :dB_per_m
            cb / (DB_PER_NEPER * ω)
        elseif units === :dB_per_kmHz
            cb / (DB_PER_NEPER_KHZ * 2pi)
        elseif units === :dB_per_wavelength
            1 / (DB_PER_NEPER * 2pi)
        elseif units === :loss_parameter
            one(δ)
        else
            z
        end
        return (; δ, dαb=dαb + z, dcb=z, dfreq=z)
    end
    # δ = K αb^p cb^m freq^n, so each derivative is an exponent times δ over the variable.
    p, m, n = if units === :nepers_per_m || units === :dB_per_m
        (1, 1, -1)
    elseif units === :dB_per_kmHz
        (1, 1, 0)
    elseif units === :Q
        (-1, 0, 0)
    else   # :dB_per_wavelength and :loss_parameter
        (1, 0, 0)
    end
    return (; δ, dαb=p * δ / αb, dcb=m * δ / cb, dfreq=n * δ / freq)
end

"""
    halfspace_gamma2(kr, env, props)

`γ̃² = kr² - ω²/c̃b²` for the bottom half-space, complex, with `c̃b` the complex sound speed that
[`complex_soundspeed`](@ref) builds from `env.cb` and `env.αb`.

`kraken.exe` closes the bottom with `Re(γ̃)/ρb` (`BCImpedanceMod.f90`: `gammaP = SQRT( x - omega2 /
HS%cP ** 2 )`, then `f = DBLE( f )`), and so does [`get_g`](@ref). Near the cutoff `Im(ω²/c̃b²)` is
not small against `kr² - (ω/cb)²`, so `Re(γ̃)` and the lossless `γ` differ at first order there. The
imaginary part of `γ̃` is the half-space term of [`modal_attenuation`](@ref).
"""
function halfspace_gamma2(kr, env, props)
    q2 = (2pi * props.freq / env.cb)^2
    δ = halfspace_loss_tangent(env.αb, env.cb, props.freq, env.atten_units).δ
    return kr^2 - q2 / complex(one(δ), δ)^2
end
bottom_admittance(::BoundaryCondition, kr, env, props) = zero(kr)

"""
    AcousticProblemCache{T}

The assembled finite-difference system for one mesh: step 3 of the solve. Root finding and inverse
iteration evaluate the system at many trial wavenumbers, and the cache is what they reuse and mutate
in place, restoring it before they return.

# Fields
- `a_vec`: main diagonal, which `A` shares rather than copies.
- `e_vec`: off-diagonals.
- `λ_scaling`: the factor multiplying `kr²` on each row.
- `A`: the `Tridiagonal` matrix over `a_vec` and `e_vec`.

See [`finite_difference_coefficients`](@ref) for what each vector holds.
"""
mutable struct AcousticProblemCache{T}
    a_vec::T
    e_vec::T
    λ_scaling::T
    A::Tridiagonal
end

"""
    finite_difference_coefficients(env::UnderwaterEnv, props::AcousticProblemProperties)

Assemble the finite-difference coefficients for `env` on the mesh described by `props`. Returns
`(a_vec, e_vec, λ_scaling)`, the three vectors [`AcousticProblemCache`](@ref) stores.

This is the whole dependence of the discretized problem on the environment parameters, isolated as a
pure function: it allocates its results and mutates nothing, neither its arguments, nor a cache,
nor a locally allocated buffer. That is what puts it *on the differentiable seam* (see the note at
the top of this file). Reverse-mode AD traces this function, so keep it free of `setindex!`,
`push!`, and in-place broadcasts; the mutating hot path lives behind the rules in
`create_finite_diff_matrix!` and never needs to be traced.

- `a_vec`: main diagonal, from `a_element`; at each interface between two media the value
  is the average of the coefficients on either side.
- `e_vec`: off-diagonals, from `e_element`.
- `λ_scaling`: the factor multiplying `kr²` in the Sturm sequence: a two-point moving average of
  `e_vec * Δz²`, with the final entry halved when the bottom is a mesh point (a half-space or rigid
  bottom) and the first entry halved, along with `a_vec[1]`, for a rigid surface.

The mesh (`Nz_vec`, `Δz_vec`, `zn_vec`) is piecewise constant in the parameters and is treated as a
constant here; only `env` carries derivative information.

# Example
```jldoctest
julia> env = UnderwaterEnv(one_layer_env()...);

julia> props = AcousticProblemProperties(env, 100.0);

julia> a, e, λ = finite_difference_coefficients(env, props);

julia> length(a) == length(e) == length(λ) == sum(props.Nz_vec)
true
```
"""
function finite_difference_coefficients(env::UnderwaterEnv, props::AcousticProblemProperties)
    #TODO: create vector that generalizes well to different types
    T = promote_type(eltype(env.c.c), eltype(env.ρ.ρ), typeof(env.cb), typeof(props.freq))

    # Flatten the per-layer mesh once, so the coefficients are a single broadcast over the whole
    # column rather than a loop that fills slices of a preallocated array.
    zn = reduce(vcat, props.zn_vec)
    Δzn = reduce(vcat, [fill(props.Δz_vec[i], props.Nz_vec[i]) for i in eachindex(props.Nz_vec)])
    cn = soundspeed(env.c, zn)
    ρn = density(env.ρ, zn)

    a_raw = T.(a_element(cn, ρn, props.freq, Δzn))
    e_vec = T.(e_element(ρn, Δzn))

    # Interface conditions between layers: the last point of each layer but the last carries the
    # average of the two media's coefficients. `interfaces` are the cumulative mesh counts.
    interfaces = cumsum(props.Nz_vec)[1:(end - 1)]
    a_vec = if isempty(interfaces)
        a_raw
    else
        map(k -> k in interfaces ? (a_raw[k] + a_raw[k + 1]) / 2 : a_raw[k], eachindex(a_raw))
    end

    # λ_scaling: pairwise mean of e * Δz² over the column, with the bottom entry scaled by the bottom
    # row's factor — ½ where the bottom is a mesh point. (`* 0.5` and the `/ 2` it replaced are the
    # same IEEE operation, so the half-space result did not move.)
    s = e_vec .* Δzn .^ 2
    λ_scaling = vcat(
        (s[1:(end - 1)] .+ s[2:end]) ./ 2, e_vec[end] * props.Δz_vec[end]^2 * bottom_row_factor(env.bottom_bc)
    )
    a_vec, λ_scaling = close_top_row(env.top_bc, a_vec, λ_scaling)

    return a_vec, e_vec, λ_scaling
end

"""
    AcousticProblemCache(env::UnderwaterEnv, props::AcousticProblemProperties)

Assemble the finite-difference system for `env` on the mesh `props`.

The coefficients themselves come from [`finite_difference_coefficients`](@ref); this constructor
only wraps them and builds the `Tridiagonal` view over `a_vec`/`e_vec` that root-finding and inverse
iteration mutate in place.

# Example
```jldoctest
julia> env = UnderwaterEnv(pekeris_env()...);

julia> props = AcousticProblemProperties(env, 100.0);

julia> cache = AcousticProblemCache(env, props)
AcousticProblemCache{Vector{Float64}}

julia> size(cache.A)
(125, 125)
```
"""
function AcousticProblemCache(env::UnderwaterEnv, props::AcousticProblemProperties)
    a_vec, e_vec, λ_scaling = finite_difference_coefficients(env, props)
    # `a_vec` is shared with the matrix, not copied into it — that is what lets
    # `create_finite_diff_matrix!` update `A` by writing to `cache.a_vec`.
    A = Tridiagonal(e_vec[2:end], a_vec, e_vec[2:end])
    return AcousticProblemCache(a_vec, e_vec, λ_scaling, A)
end

function Base.show(io::IO, ::AcousticProblemCache{T}) where {T}
    return print(io, "AcousticProblemCache{$T}")
end

### Bisection and Sturm's Sequence

# Function to scale the Sturm sequence
function scale_const(p1, p2, Φ=1e20, Γ=1e-20)
    w = max(abs(p1), abs(p2))
    if w > Φ
        return Γ
    elseif 0 < w < Γ
        return Φ
    else
        return 1.0
    end
end

"""
    det_sturm(kr, env::UnderwaterEnv, props::AcousticProblemProperties, cache::AcousticProblemCache; scale=true)

Evaluate the Sturm sequence of the finite-difference system at trial wavenumber `kr`.

Returns `(det, mode_num)`: the determinant of the tridiagonal system, and the number of modes with
wavenumber above `kr` (the count decreases as `kr` sweeps up through the trapped band). `scale=true`
rescales the sequence whenever it would overflow or underflow; the factor is piecewise constant in
both `kr` and the environment parameters, so it cancels in any derivative of the root and does not
affect the mode count.

With a half-space bottom, only defined for `kr >= 2π * freq / cb`; see [`get_g`](@ref).

# Arguments
- `kr`: trial horizontal wavenumber (1/m).
- `env`, `props`, `cache`: the environment, its mesh, and the system assembled on it.

# Example
The Pekeris waveguide at 100 Hz has 5 modes, and 2 of them lie above `kr = 0.41`:
```jldoctest
julia> env = UnderwaterEnv(pekeris_env()...);

julia> props = AcousticProblemProperties(env, 100.0);

julia> cache = AcousticProblemCache(env, props);

julia> det_sturm(0.41, env, props, cache).mode_num
2
```
"""
function det_sturm(kr, env::UnderwaterEnv, props::AcousticProblemProperties, cache::AcousticProblemCache; scale=true)
    mode_count = 0
    g = get_g(kr, env, props)
    ζ = bottom_row_factor(env.bottom_bc)
    a_vec, e_vec, λ_scaling = cache.a_vec, cache.e_vec, cache.λ_scaling
    N = sum(props.Nz_vec)
    kr2 = kr^2

    # The Sturm sequence over the flattened mesh. Every interior row has the same form, so the loop
    # runs over them without a per-row test, and the bottom row, which carries the boundary
    # condition, is done once afterwards. Each step's arithmetic is exactly what `sturm_sensitivities`
    # in `src/kraken_ad.jl` repeats, so the two return bit-identical determinants.
    #
    # The rescaling multiplies only when `s != 1`. Multiplying by 1.0 is exact, so this changes no
    # value, but it takes a multiply off the step-to-step dependency chain: each step waits on the
    # previous `p1`, and this one change took a 6250-point call from 41 to 18.7 µs. Fortran's
    # `AcousticLayers` rescales the same way, only when `|p2|` passes its threshold.
    p0 = 0.0
    p1 = 1.0
    @inbounds for k in 1:(N - 1)
        p2 = (kr2 * λ_scaling[k] - a_vec[k]) * p1 - e_vec[k]^2 * p0
        if scale
            s = scale_const(p1, p2)
            if s != 1
                p1 *= s
                p2 *= s
            end
        end
        if p1 * p2 < 0
            mode_count += 1
        end
        p0 = p1
        p1 = p2
    end
    p2 = @inbounds (kr2 * λ_scaling[N] - (ζ * a_vec[N] - g)) * p1 - e_vec[N]^2 * p0
    if scale
        s = scale_const(p1, p2)
        if s != 1
            p1 *= s
            p2 *= s
        end
    end
    if p1 * p2 < 0
        mode_count += 1
    end
    return (det=p2, mode_num=mode_count)
end

"""
    bisection(env::UnderwaterEnv, props::AcousticProblemProperties, cache::AcousticProblemCache)

Bisection method to find the intervals where the roots (wavenumbers) lie.

Searches `kr ∈ [ω/(0.9999 cb), max(ω/c)]`, the band in which modes are trapped, or down to `kr = 0`
when the bottom is rigid or vacuum and nothing can leak out of the column. Returns an
`n_modes × 2` matrix of `[left right]` brackets, or `nothing` when the environment supports no
trapped modes at this frequency (e.g. water too shallow relative to the wavelength).

Each bracket holds exactly one root of [`det_sturm`](@ref), which is what [`solve_for_kr`](@ref)
needs. Mode counting is by the Sturm sequence, so no root is missed however closely two modes are
spaced.

# Arguments
- `env`, `props`, `cache`: the environment, its mesh, and the system assembled on it.

# Example
```jldoctest
julia> env = UnderwaterEnv(pekeris_env()...);

julia> props = AcousticProblemProperties(env, 100.0);

julia> size(bisection(env, props, AcousticProblemCache(env, props)))
(5, 2)

julia> props5 = AcousticProblemProperties(env, 5.0);   # below the first mode's cutoff

julia> bisection(env, props5, AcousticProblemCache(env, props5)) === nothing
true
```
"""
function bisection(env::UnderwaterEnv, props::AcousticProblemProperties, cache::AcousticProblemCache)
    ω = 2pi * props.freq
    kr_max = kr_search_max(env.top_bc, env.bottom_bc, maximum(ω ./ env.c.c))
    kr_min = kr_search_min(env.bottom_bc, ω, env)  # just above the half-space cutoff, or zero
    kr_min, kr_max = promote(kr_min, kr_max)
    n_max = last(det_sturm(kr_min, env, props, cache))
    if n_max == 0
        return nothing
    end
    n_min = last(det_sturm(kr_max, env, props, cache))

    # Initialize arrays
    kLeft = fill(kr_min, n_max + 1)
    kRight = fill(kr_max, n_max + 1)

    # Main loop
    k1 = kr_min
    k2 = kr_max
    if n_max > 1
        for mm in 1:(n_max - 1)
            # ii = 0
            if kLeft[mm] == kr_min
                k2 = kRight[mm]
                k1 = max(maximum(kLeft[(mm + 1):end]), kr_min)

                for _ in 1:50
                    # ii += 1
                    kmid = sqrt(mean([k1^2, k2^2]))
                    nmid = last(det_sturm(kmid, env, props, cache))
                    Δn = nmid - n_min

                    if Δn < mm
                        k2 = kmid
                        kRight[mm] = kmid
                    else
                        # Reaching here means Δn >= mm >= 1, so `kLeft[Δn]` is in bounds, and
                        # Δn <= n_max - n_min <= n_max, so `kRight[Δn + 1]` is too (both vectors
                        # have n_max + 1 entries). Keep that invariant in mind before changing the
                        # branch condition — indexing here is not otherwise guarded.
                        k1 = kmid
                        if kRight[Δn + 1] >= kmid
                            kRight[Δn + 1] = kmid
                        end
                        if kLeft[Δn] <= kmid
                            kLeft[Δn] = kmid
                        end
                    end

                    if kLeft[mm] != kr_min # if the the min wavenumber changed, we're done
                        # verbose && println("Mode $mm: Took $ii iterations")
                        break
                    end
                end
            end
        end
    end
    intervals = [kLeft[1:(end - 1)] kRight[1:(end - 1)]]
    if !isempty(intervals)
        # intervals[end, 1] += eps(kr_min) # to avoid solvers to get complex roots
        # intervals[1, 2] -= eps(kr_min) # to avoid solvers to get complex roots
    else
        println("Wavenumber intervals are empty!")
    end
    return intervals
end

"""
    find_kr(env::UnderwaterEnv, props::AcousticProblemProperties, cache::AcousticProblemCache; method=SafeguardedNewton(), kwargs...)

Find every trapped-mode wavenumber of the finite-difference system on one mesh, in descending order:
[`bisection`](@ref) brackets them and [`solve_for_kr`](@ref) refines each bracket. Returns an empty
vector when there are no trapped modes.

These are single-mesh wavenumbers, carrying the mesh's discretization error. [`kraken_jl`](@ref)
calls this on several meshes and extrapolates.

# Arguments
- `env`, `props`, `cache`: the environment, its mesh, and the system assembled on it.
- `method`: [`SafeguardedNewton`](@ref) (the default), or any bracketing solver from
  NonlinearSolve.jl accepted by `IntervalNonlinearProblem`. On the second Munk mesh at 50 Hz, with
  no starting guesses, `SafeguardedNewton()` takes 7.4 determinant evaluations per mode, `Brent()`
  12.1, `ITP()` 28.5 and plain bisection 31.2. The determinant is a high-degree polynomial across
  these brackets, and ITP's interpolation steps rarely beat its bisection steps.
- `guesses`: optional starting points, one per mode in the same descending order as the result,
  passed to [`solve_for_kr`](@ref) as `guess`. [`kraken_jl`](@ref) passes each mesh's wavenumbers to
  the next, finer mesh. A mode with no entry is bracketed and solved as usual.
- `kwargs...`: passed to `solve`, e.g. `abstol` and `reltol`.

For the closed-form Pekeris model, see `find_kr(::PekerisUnderwaterEnv, freq)`.

# Example
```jldoctest
julia> env = UnderwaterEnv(pekeris_env()...);

julia> props = AcousticProblemProperties(env, 100.0);

julia> round.(find_kr(env, props, AcousticProblemCache(env, props)); digits=4)
5-element Vector{Float64}:
 0.4179
 0.415
 0.41
 0.4029
 0.3938
```
"""
function find_kr(
    env::UnderwaterEnv,
    props::AcousticProblemProperties,
    cache::AcousticProblemCache;
    method=SafeguardedNewton(),
    guesses=nothing,
    kwargs...,
)
    kr_spans = bisection(env, props, cache)
    if isnothing(kr_spans)
        return Vector{eltype(props.freq)}()
    end
    guess_for(i) = (guesses === nothing || i > length(guesses)) ? nothing : guesses[i]
    # `map` rather than filling a preallocated vector: this function is on the seam, and the
    # `setindex!` the loop used to do is exactly what reverse mode cannot follow. `bisection` is
    # `@non_differentiable`, so indexing its result carries no derivative either way.
    return map(
        i -> solve_for_kr(kr_spans[i, :], env, props, cache; method=method, guess=guess_for(i), kwargs...),
        axes(kr_spans, 1),
    )
end

"""
    solve_for_kr(span, env, props, cache; method=SafeguardedNewton(), kwargs...)

Refine one mode's wavenumber: the root of [`det_sturm`](@ref) inside the bracket `span`.

# Arguments
- `span`: a two-element `[left, right]` bracket containing exactly one root, i.e. one row of
  [`bisection`](@ref)'s result.
- `env`, `props`, `cache`: the environment, its mesh, and the system assembled on it.
- `method`: [`SafeguardedNewton`](@ref) (the default), or a bracketing solver accepted by
  `IntervalNonlinearProblem`, whose result then gets one Newton step ([`newton_polish`](@ref)).
- `guess`: an optional starting point near the root, used by `SafeguardedNewton()` and ignored by
  other methods. On Munk's second mesh at 50 Hz, started from the first mesh's roots, it takes 3.9
  steps a mode (at most 5), against 12.1 `det_sturm` calls for `Brent()`; the roots agree to 5.3e-15.
- `kwargs...`: passed to `solve` when `method` is a NonlinearSolve solver.

This is one of the two functions carrying a reverse-mode rule: its derivative comes from the implicit
function theorem applied to `det_sturm`, not from differentiating the solver's iterations. The root
does not depend on `guess`, so neither does the derivative.

# Example
```jldoctest
julia> env = UnderwaterEnv(pekeris_env()...);

julia> props = AcousticProblemProperties(env, 100.0);

julia> cache = AcousticProblemCache(env, props);

julia> spans = bisection(env, props, cache);

julia> round(solve_for_kr(spans[1, :], env, props, cache); digits=4)
0.4179
```
"""
function solve_for_kr(span, env, props, cache; method=SafeguardedNewton(), guess=nothing, kwargs...)
    if method isa SafeguardedNewton
        return implicit_root(bracketed_newton(span, env, props, cache; guess=guess), env, props, cache)
    end
    function f(u, p)
        return first(det_sturm(u, env, props, cache))
    end
    prob = IntervalNonlinearProblem{false}(f, span)
    sol = solve(prob, method; kwargs...)
    return implicit_root(newton_polish(sol.u, span, env, props, cache), env, props, cache)
end

"""
    newton_polish(kr, span, env, props, cache)

One Newton step on a bracketed root of [`det_sturm`](@ref), kept only if it lands inside `span`.

The implicit-function derivative of `kr` is exact at the root and carries an error the size of the
root error anywhere else. `Brent()` stops close to the tolerance it is given: at `1e-10` it left
Pekeris mode 1 at 250 Hz 2.5e-11 from the root, and `∂kr/∂ρ0` moved by 2.4e-4 relative. One step
from there reaches machine precision, so the gradient no longer depends on the tolerance. The step
costs one pass of `sturm_and_slope`, about twice a `det_sturm` call.
"""
function newton_polish(kr, span, env, props, cache)
    D, dD = sturm_and_slope(kr, env, props, cache)
    kr_new = kr - D / dD
    lo, hi = minmax(span[1], span[2])
    pv = primal_value
    return isfinite(pv(kr_new)) && pv(lo) <= pv(kr_new) <= pv(hi) ? kr_new : kr
end

"""
    SafeguardedNewton()

The default root solver for [`solve_for_kr`](@ref), [`find_kr`](@ref) and [`kraken_jl`](@ref):
Newton's method on [`det_sturm`](@ref) inside the bracket, bisecting whenever a Newton step would
leave it. It starts from the bracket's midpoint, or from `guess` when one is given, and stops once a
step moves the root by less than 16 ulps, so `abstol` and `reltol` do not apply to it.

`sturm_and_slope` gives the determinant and its `kr`-derivative in one pass that costs the same as
a `det_sturm` call (10 µs on Munk's 3125-point mesh at 50 Hz), so a Newton step costs what one
`Brent()` evaluation does. On that mesh this takes 7.6 evaluations a mode against `Brent()`'s 10.4
(9.4 to reach `1e-10`, then a Newton step), and from the first mesh's roots it takes 3.9 on the
second mesh. The bracket holds exactly one root, so the iteration cannot converge to another mode,
and bisection guarantees it converges.
"""
struct SafeguardedNewton end

"""
    primal_value(x)

The plain number inside `x`: `x` itself here, the innermost value of a ForwardDiff `Dual` in
`ext/KrakenForwardDiffExt.jl`. The solver's branches compare these, never `Dual`s, because
ForwardDiff's `<` breaks a tie between equal values by comparing the partials. On Pekeris at 184 Hz
a Newton iterate landed exactly on the bracket end; the plain solve saw it outside the bracket and
bisected, the `Dual` solve saw it inside and stopped, and mode 9 came out 3e-15 apart, breaking
the guarantee that a `Dual` solve carries exactly the plain solve's wavenumbers.
"""
primal_value(x) = x

function bracketed_newton(span, env, props, cache; guess=nothing, maxiter=200)
    pv = primal_value
    lo, hi = pv(span[1]) <= pv(span[2]) ? (span[1], span[2]) : (span[2], span[1])
    kr = guess === nothing ? (lo + hi) / 2 : (
        if pv(guess) < pv(lo)
            lo
        elseif pv(guess) > pv(hi)
            hi
        else
            guess
        end
    )
    # Whether the determinant is negative at `lo`, which says which end each iterate replaces. It
    # costs a `det_sturm` call, 18.8 µs a mode on Munk's second mesh at 50 Hz, so it is only looked
    # up once a Newton step leaves the bracket. Started from the first mesh's roots, none did there;
    # from the midpoint on the first mesh, 37 of 102 modes needed it.
    # The rescaling in `det_sturm` multiplies by positive factors only, so the sign is the true one.
    lo_negative = nothing
    previous_step = Inf
    for _ in 1:maxiter
        D, dD = sturm_and_slope(kr, env, props, cache)
        iszero(pv(D)) && return kr
        lo_negative === nothing || ((pv(D) < 0) == lo_negative ? (lo = kr) : (hi = kr))
        kr_next = kr - D / dD
        newton = isfinite(pv(kr_next)) && pv(lo) < pv(kr_next) < pv(hi)
        if !newton
            if lo_negative === nothing
                lo_negative = pv(first(det_sturm(lo, env, props, cache))) < 0
                (pv(D) < 0) == lo_negative ? (lo = kr) : (hi = kr)
            end
            kr_next = (lo + hi) / 2
        end
        step = abs(pv(kr_next) - pv(kr)) / abs(pv(kr))
        step <= 16 * eps(Float64) && return kr_next
        # Also stop once Newton has stalled at the determinant's own rounding noise: the step is
        # tiny and no longer shrinking quadratically. On SWellEx-96's 32032-point mesh at 500 Hz the
        # steps went 1.3e-9, 6.3e-15, then bounced between 3.8e-15 and 6.8e-15 (28 to 50 ulps) for
        # good. A 16-ulp test alone never fired there, and every mode ran to `maxiter`.
        newton && step <= 1e-10 && step > previous_step / 4 && return kr_next
        previous_step = newton ? step : Inf
        kr = kr_next
    end
    return kr
end

### Inverse Iteration

"""
    integral_trapz(y, x)

Trapezoidal integral of samples `y` taken at (not necessarily uniform) abscissae `x`.

Written out rather than delegated to `Integrals.SampledIntegralProblem` because it sits *on the
differentiable seam*: [`normalize_mode`](@ref) calls it, and reverse mode has to trace through it
to reach the density profile and the mesh coordinates. The formula is the same one the package's
`TrapezoidalRule` applies, and the two agree to the last bit on the mode normalizations here.
"""
function integral_trapz(y, x)
    return sum((x[2:end] .- x[1:(end - 1)]) .* (y[1:(end - 1)] .+ y[2:end]) ./ 2)
end

### Integrating medium by medium
#
# Every depth integral over a mode — the energy normalization and the attenuation perturbation — has
# a **discontinuous** integrand: `ρ` jumps at every interface, and so does `α` whenever the loss is
# confined to a layer. A single trapezoid over the flattened mesh straddles those jumps, and one
# straddled interval per interface is enough to drop the whole quadrature from second order to first.
# Measured: `one_layer_env(; α1=0.4)` was 8% away from `kraken.exe` on `Im(kᵣ)` for its best-trapped
# mode, halving with every mesh doubling.
#
# `kraken.f90`'s `Normalize` integrates medium by medium instead, with half-weights at each interface,
# which is exact for a piecewise-continuous integrand. The three helpers below do the same. They also
# recover the `[0, Δz]` sliver at the surface that the flat integral silently dropped — worth nothing
# numerically, since `ψ(0) = 0` makes that integrand zero, but it means the mesh no longer has a hole
# in it.
#
# All three are **on the differentiable seam**: `normalize_mode` is traced, so they must stay
# allocating and free of mutation. Hence `vcat`/`map` rather than filling buffers.

"""
    layer_ranges(props::AcousticProblemProperties)

Index ranges of each medium's slice within the flattened depth mesh, so `x[layer_ranges(props)[i]]`
is medium `i`'s portion of a quantity sampled on `reduce(vcat, props.zn_vec)`.
"""
function layer_ranges(props::AcousticProblemProperties)
    stops = cumsum(props.Nz_vec)
    starts = vcat(1, stops[1:(end - 1)] .+ 1)
    return [starts[i]:stops[i] for i in eachindex(props.Nz_vec)]
end

"""
    medium_mesh(env::UnderwaterEnv, props::AcousticProblemProperties)

Each medium's depth mesh, extended *upwards* to its own top interface.

[`get_z_vec`](@ref) starts every layer one step below its top boundary, so the raw meshes leave a
`Δz`-wide hole at each interface. Prepending the interface depth closes it and gives each medium a
mesh spanning its full thickness, so a per-medium trapezoid covers the whole integral rather than
most of it. The boundaries follow [`close_medium`](@ref): a rigid surface is already
sampled at `z = 0`, and a vacuum bottom's mesh is extended *down* to `D`.
"""
function medium_mesh(env::UnderwaterEnv, props::AcousticProblemProperties)
    z_tops = vcat(zero(eltype(env.layer_depth)), env.layer_depth[1:(end - 1)])
    n = length(props.zn_vec)
    return [close_medium(i, n, env, z_tops[i], env.layer_depth[end], props.zn_vec[i]) for i in eachindex(props.zn_vec)]
end

"""
    medium_mode(ψ, env::UnderwaterEnv, props::AcousticProblemProperties)

Each medium's slice of the mode shape, extended to its top interface.

The mode function is *continuous* across an interface, so a medium's value there is the last sample
of the medium above. At a pressure-release surface or bottom it is zero, which is why the mesh leaves
those points out. This is the one quantity that needs no special treatment at an
interface; the profiles are the ones that jump.
"""
function medium_mode(ψ, env::UnderwaterEnv, props::AcousticProblemProperties)
    ranges = layer_ranges(props)
    n = length(ranges)
    return [
        close_medium(i, n, env, i == 1 ? zero(eltype(ψ)) : ψ[first(ranges[i]) - 1], zero(eltype(ψ)), ψ[ranges[i]]) for
        i in eachindex(ranges)
    ]
end

"""
    medium_property(sample, profile, env::UnderwaterEnv, props::AcousticProblemProperties)

Each medium's samples of `profile` (via `sample`, one of [`soundspeed`](@ref), [`density`](@ref) or
[`attenuation`](@ref)), extended to its top interface **from inside that medium**.

This is the part a flat integral gets wrong. The value of `ρ` or `α` *at* an interface depends on
which side you approach from, and the interpolant cannot be asked: querying exactly on the knot
returns the medium above (see `linear_interp_partials` in `src/kraken_ad.jl`, which explains why that
convention was chosen). So the top value is obtained by linear
extrapolation from the medium's own first two samples, `2p₁ - p₂`.

That is **exact**, not an approximation: the profiles are piecewise linear, the augmented mesh is
uniform (a layer's first sample sits exactly `Δz` below its top, and its interior spacing is also
`Δz`), and both samples lie strictly inside the medium. It is also traceable. `nextfloat`, the
obvious alternative, is not: it has no method for a `Dual`.

A vacuum bottom's value at `D` is extrapolated the same way, `2pₙ - pₙ₋₁`, from the last two samples
of the bottom medium; a rigid surface needs no extrapolation, being sampled at `z = 0` already.
"""
function medium_property(sample, profile, env::UnderwaterEnv, props::AcousticProblemProperties)
    n = length(props.zn_vec)
    return map(eachindex(props.zn_vec)) do i
        p = sample(profile, props.zn_vec[i])
        return close_medium(i, n, env, 2 * p[1] - p[2], 2 * p[end] - p[end - 1], p)
    end
end

"""
    mode_energy(ψ, env::UnderwaterEnv, props::AcousticProblemProperties)

`∫ ψ(z)² / ρ(z) dz` over the water column and every sediment layer, integrated medium by medium so
the density discontinuities at the interfaces are resolved exactly rather than averaged across.
"""
mode_energy(ψ, env::UnderwaterEnv, props::AcousticProblemProperties) = mode_energy(ψ, mode_energy_weights(env, props))
"""
    mode_energy(ψ, w::AbstractVector)

`sum(w .* abs2.(ψ))`, as a loop that allocates nothing. It runs once per mode, and the temporary
array the broadcast built was 24 KiB a mode on Munk at 50 Hz. Zygote gets the derivative from the
rule in `src/kraken_ad.jl`; ForwardDiff and Mooncake differentiate the loop.
"""
function mode_energy(ψ, w::AbstractVector)
    acc = zero(promote_type(eltype(w), real(eltype(ψ))))
    @inbounds for i in eachindex(ψ, w)
        acc += w[i] * abs2(ψ[i])
    end
    return acc
end

"""
    mode_energy_weights(env::UnderwaterEnv, props::AcousticProblemProperties)

The vector `w` with `mode_energy(ψ, env, props) == sum(w .* abs2.(ψ))`, one entry per mesh point.

[`mode_energy`](@ref) is a trapezoid rule over each medium's closed mesh ([`medium_mesh`](@ref)) of
`ψ²/ρ`, and every sample of the closed mode ([`medium_mode`](@ref)) is either a sample of `ψ` or a
boundary zero. So the integral is a fixed weighted sum of the `ψ_k²`: node `j` of medium `i` carries
its trapezoid weight over `ρ` there, and a medium's top-interface node, which repeats the last sample
of the medium above, adds its weight to that sample. The weights depend on the mesh and the density
and not on the mode, so [`inverse_iteration`](@ref) computes them once per mesh rather than once per
mode. On Munk at 50 Hz that took normalization from 107 to 9.6 µs a mode, and its allocation from
36.4 to 5.9 MiB per solve. The two forms agree to rounding (2.5e-16 relative, measured on seven
boundary and layer combinations); they sum in a different order.
"""
function mode_energy_weights(env::UnderwaterEnv, props::AcousticProblemProperties)
    zz = medium_mesh(env, props)
    ρρ = medium_property(density, env.ρ, env, props)
    ranges = layer_ranges(props)
    n = length(ranges)
    q = [trapezoid_weights(zz[i]) ./ ρρ[i] for i in 1:n]
    # Where a medium's own samples start in its closed mesh: after the top-interface node, if any.
    # That node exists below every interface and at a pressure-release surface, as in `close_medium`.
    head(i) = (i > 1 || has_top_node(env.top_bc)) ? 1 : 0
    medium_weights(i) = begin
        inner = q[i][(head(i) + 1):(head(i) + length(ranges[i]))]
        i < n ? vcat(inner[1:(end - 1)], inner[end] + q[i + 1][1]) : inner
    end
    return reduce(vcat, map(medium_weights, 1:n))
end

# Whether `close_top` prepends a node to the first medium's mesh.
has_top_node(::PressureRelease) = true
has_top_node(::RigidBoundary) = false

# Weights of the trapezoid rule on the nodes `x`: `integral_trapz(y, x) == sum(weights .* y)`.
function trapezoid_weights(x)
    Δ = x[2:end] .- x[1:(end - 1)]
    return vcat(Δ[1], Δ[1:(end - 1)] .+ Δ[2:end], Δ[end]) ./ 2
end

function create_finite_diff_matrix!(kr, env, props, cache)
    g = get_g(kr, env, props)
    ζ = bottom_row_factor(env.bottom_bc)

    # Update the diagonal elements.
    # Spelled `.= x .- y` rather than `.-=`: `@views` on an updating broadcast is a syntax error on
    # Julia 1.10 ("invalid let syntax"), which is the lower bound declared in Project.toml. Same
    # allocation behaviour — @views makes both sides views either way.
    cache.a_vec[end] = ζ * cache.a_vec[end] - kr^2 .* cache.λ_scaling[end] - g
    @views cache.a_vec[1:(end - 1)] .= cache.a_vec[1:(end - 1)] .- kr^2 .* cache.λ_scaling[1:(end - 1)]

    # The Tridiagonal matrix will automatically reflect these changes
    # since it's using views of the vectors
    return nothing
end

function return_finite_diff_matrix!(kr, env, props, cache)
    g = get_g(kr, env, props)
    # `/ ζ` with ζ = 0.5 is the same IEEE operation as the `2 * (...)` it replaced.
    cache.a_vec[end] = (cache.a_vec[end] + kr^2 .* cache.λ_scaling[end] + g) / bottom_row_factor(env.bottom_bc)
    @views cache.a_vec[1:(end - 1)] .= cache.a_vec[1:(end - 1)] .+ kr^2 .* cache.λ_scaling[1:(end - 1)]  # see above
    # The Tridiagonal matrix will automatically reflect these changes
    # since it's using views of the vectors
    return nothing
end

"""
    mode_eigenvector(kr, env::UnderwaterEnv, props::AcousticProblemProperties, cache::AcousticProblemCache; reltol=0.01)

Inverse-iterate the finite-difference system at wavenumber `kr` for the mode shape it supports.

Returns `(kr_new, v)`: the refined wavenumber estimate produced by the iteration, and the
eigenvector, scaled to `‖v‖₂ = 1` and sign-fixed so that `v[1] ≥ 0`. Physical normalization is
[`normalize_mode`](@ref)'s job.

This is the second of the two functions *behind the differentiable seam* (see the note at the top of
this file): it mutates the cache, branches on `argmax`, and iterates, and reverse mode never traces
any of it; `src/kraken_ad.jl` states the eigenvector adjoint directly instead. The cache is left
exactly as it was found.

# Arguments
- `kr`: a converged wavenumber, e.g. from [`find_kr`](@ref). The iteration shifts slightly below it.
- `env`, `props`, `cache`: the environment, its mesh, and the system assembled on it.
- `reltol`: stop once successive unit-norm iterates differ by less than this in the 2-norm, up to
  sign (1%).

# Example
```jldoctest
julia> env = UnderwaterEnv(pekeris_env()...);

julia> props = AcousticProblemProperties(env, 100.0);

julia> cache = AcousticProblemCache(env, props);

julia> kr = first(find_kr(env, props, cache));

julia> kr_new, v = mode_eigenvector(kr, env, props, cache);

julia> length(v) == sum(props.Nz_vec), v[1] >= 0
(true, true)
```
"""
function mode_eigenvector(
    kr, env::UnderwaterEnv, props::AcousticProblemProperties, cache::AcousticProblemCache; reltol=0.01
)
    N = sum(props.Nz_vec)
    kr_new, w0 = try
        iterate_eigenvector(kr - 1e3 * eps(kr), env, props, cache, N, reltol)
    catch err
        err isa SingularException || rethrow()
        # The shift above is sized to `kr`, not to the matrix. `kr²` reaches the diagonal scaled by
        # `λ_scaling` (~Δz²), so for a small `kr` — a mode near cutoff over a perfect bottom — the
        # shift lands below the diagonal's roundoff, and at an unlucky `kr` the last pivot comes out
        # exactly zero (measured: rigid-bottom Pekeris at 183.5 Hz, kr = 0.057). Retry with a shift
        # that moves the diagonal by 1e3·eps of its own size. Only this path changes: every mode that
        # factorized before still takes the branch above and is bit-identical.
        δ = 1e3 * eps(Float64) * maximum(abs, cache.a_vec) / minimum(cache.λ_scaling)
        iterate_eigenvector(sqrt(kr^2 > δ ? kr^2 - δ : kr^2 + δ), env, props, cache, N, reltol)
    end
    primal_value(w0[1]) < 0 && (w0 .*= -1) # Ensure the first element is positive for consistency between modes
    return kr_new, w0
end

# Inverse iteration at shift `kr_try`. Leaves the cache as it found it, including when the solve throws.
# Returns a freshly allocated eigenvector; everything else lives in the task's `eigen_workspace`.
function iterate_eigenvector(kr_try, env, props, cache, N, reltol)
    local kr_new
    ws = eigen_workspace(promote_type(typeof(kr_try), eltype(cache.a_vec)), N)
    w0, w1 = ws.w0, ws.w1
    initial_mode_guess!(w0, env.top_bc, env.bottom_bc)
    create_finite_diff_matrix!(kr_try, env, props, cache) # Generate the tridigonal finite-diff matrix with the new kr
    try
        # Factor once: the shift is fixed, so every iteration solves against the same matrix. The
        # factorization copies `cache.A` into the workspace, leaving it for `return_finite_diff_matrix!`
        # to restore. A singular matrix throws `SingularException` here, for `mode_eigenvector` to catch.
        F = shifted_lu!(ws, cache.A)
        for ii in 1:50 # We typically don't need more than 50 iterations
            shifted_ldiv!(copyto!(w1, w0), F)
            # One sweep for both `‖w1‖` and `w0 ⋅ w1`. Both iterates then have unit norm, so their
            # distance up to sign is `√(2 - 2|cosθ|)` and needs no sweep of its own.
            ν, c = norm_and_dot(w1, w0)
            w1 ./= ν
            # Converged when the direction stops changing, up to sign. A root converged to only 1e-6
            # can put the shift on the far side of the eigenvalue, and then every solve flips the
            # sign of an already-converged vector. The componentwise test this replaces read exactly
            # 2 on every pass and ran all 50 iterations for 33 of Munk's 102 modes at 50 Hz.
            converged = sqrt(max(2 - 2 * abs(primal_value(c) / primal_value(ν)), 0.0)) < reltol # Default is 1%, 2-norm of unit vectors
            if converged || ii == 50
                # The iteration's own eigenvalue estimate, from the largest component, on the last
                # pass only: it is the one returned. `ν * w1` is the solve's unnormalized output.
                m = argmax_abs(w1)
                kr_new = w0[m] / (ν * w1[m]) + kr_try
            end
            w0, w1 = w1, w0 # the new iterate becomes `w0`; the old buffer is overwritten next pass
            converged && break
        end
    finally
        return_finite_diff_matrix!(kr_try, env, props, cache) # Reset the cache
    end
    return kr_new, copy(w0)
end

"""
    eigen_workspace(T, N)

Scratch vectors of element type `T` for [`iterate_eigenvector`](@ref), sized for an `N`-point mesh.

One set per element type is kept in `task_local_storage()` and resized as the mesh changes, so
consecutive modes and solves reuse it. Before this, each mode allocated 253 KiB here (Munk at
50 Hz: 25 MiB of a solve's 68 MiB), and repeated solves spent about half their time in the garbage
collector. Task-local storage keeps concurrent tasks from sharing buffers. Automatic
differentiation never sees them: `mode_eigenvector` carries its own rule for every backend, and a
ForwardDiff `Dual` is a different `T`, so it gets its own set.
"""
function eigen_workspace(::Type{T}, N) where {T}
    ws = get!(() -> EigenWorkspace{T}(), task_local_storage(), (:kraken_eigen_workspace, T))::EigenWorkspace{T}
    resize!(ws.dl, max(N - 1, 0))
    resize!(ws.du, max(N - 1, 0))
    resize!(ws.du2, max(N - 2, 0))
    resize!(ws.swap, max(N - 1, 0))
    foreach(v -> resize!(v, N), (ws.d, ws.dinv, ws.w0, ws.w1))
    return ws
end

# `shifted_lu!`'s factors (`dl`, `d`, `du`, `du2`, `dinv`, `swap`) and the two iterates `w0`, `w1`.
struct EigenWorkspace{T}
    dl::Vector{T}
    d::Vector{T}
    du::Vector{T}
    du2::Vector{T}
    dinv::Vector{T}
    swap::Vector{Bool}
    w0::Vector{T}
    w1::Vector{T}
end
EigenWorkspace{T}() where {T} = EigenWorkspace{T}(T[], T[], T[], T[], T[], Bool[], T[], T[])

# The starting vector for inverse iteration, written into `w`: uniform, or, between two rigid
# boundaries, a decaying profile that is not orthogonal to the plane-wave mode.
initial_mode_guess!(w, ::BoundaryCondition, ::BoundaryCondition) = fill!(w, inv(sqrt(eltype(w)(length(w)))))
function initial_mode_guess!(w, ::RigidBoundary, ::RigidBoundary)
    N = length(w)
    w .= exp.(-(0:(N - 1)) ./ N)
    return normalize!(w)
end

# The index of `w`'s largest-magnitude entry. `findmax(abs, w)` gives the same index but took a third
# of `mode_eigenvector`'s time (Munk, 3125 points), through its generic NaN-aware comparisons.
function argmax_abs(w)
    m = firstindex(w)
    best = abs(primal_value(w[m]))
    @inbounds for i in eachindex(w)
        a = abs(primal_value(w[i]))
        if a > best
            best = a
            m = i
        end
    end
    return m
end

# `(‖x‖₂, y ⋅ x)` in one sweep.
function norm_and_dot(x, y)
    n2 = zero(real(eltype(x)))
    d = zero(promote_type(eltype(x), eltype(y)))
    @inbounds for i in eachindex(x, y)
        n2 += abs2(x[i])
        d += y[i] * x[i]
    end
    return sqrt(n2), d
end

"""
    shifted_lu!(ws::EigenWorkspace, A::Tridiagonal)

LU factorization of the shifted finite-difference matrix, with partial pivoting, into the workspace
`ws`, for [`iterate_eigenvector`](@ref)'s repeated solves. Returns the factors for
[`shifted_ldiv!`](@ref). `A` is not modified.

This is LAPACK's `gttrf`, the algorithm `LinearAlgebra.lu(::Tridiagonal)` also runs, with two
differences: it stores reciprocal pivots, so the back substitution multiplies where it would divide,
and it writes into preallocated storage. On Munk's 3125-point matrix at 50 Hz a solve takes 23.8 µs
against 31.8 µs for `ldiv!` on `lu`'s result, and the solution differs by 2.2e-13 relative.

Pivoting is kept. The shift sits within roundoff of an eigenvalue, and an unpivoted `LDLᵀ`
(`ldlt(::SymTridiagonal)`, 12.8 µs per solve) loses accuracy without warning when a pivot
partway down comes out small. Fortran KRAKEN's `InverseIteration` and LAPACK's `dstein` pivot for
the same reason. An exactly zero pivot throws `SingularException`, as `lu` does.
"""
function shifted_lu!(ws::EigenWorkspace, A::Tridiagonal)
    dl, d, du, du2, dinv, swap = ws.dl, ws.d, ws.du, ws.du2, ws.dinv, ws.swap
    copyto!(dl, A.dl)
    copyto!(d, A.d)
    copyto!(du, A.du)
    fill!(du2, zero(eltype(du2)))
    fill!(swap, false)
    N = length(d)
    @inbounds for i in 1:(N - 1)
        if abs(d[i]) >= abs(dl[i])
            iszero(d[i]) && throw(SingularException(i))
            fact = dl[i] / d[i]
            dl[i] = fact
            d[i + 1] -= fact * du[i]
        else
            fact = d[i] / dl[i]
            d[i] = dl[i]
            dl[i] = fact
            tmp = du[i]
            du[i] = d[i + 1]
            d[i + 1] = tmp - fact * d[i + 1]
            if i < N - 1
                du2[i] = du[i + 1]
                du[i + 1] = -fact * du[i + 1]
            end
            swap[i] = true
        end
    end
    iszero(d[N]) && throw(SingularException(N))
    dinv .= inv.(d)
    return (dl=dl, dinv=dinv, du=du, du2=du2, swap=swap)
end

"""
    shifted_ldiv!(b, F)

Overwrite `b` with the solution of `A x = b`, for `F = shifted_lu(A)`: LAPACK's `gttrs`.
"""
function shifted_ldiv!(b, F)
    (; dl, dinv, du, du2, swap) = F
    N = length(dinv)
    @inbounds for i in 1:(N - 1)
        if swap[i]
            tmp = b[i]
            b[i] = b[i + 1]
            b[i + 1] = tmp - dl[i] * b[i + 1]
        else
            b[i + 1] -= dl[i] * b[i]
        end
    end
    @inbounds b[N] *= dinv[N]
    @inbounds N > 1 && (b[N - 1] = (b[N - 1] - du[N - 1] * b[N]) * dinv[N - 1])
    @inbounds for i in (N - 2):-1:1
        b[i] = (b[i] - du[i] * b[i + 1] - du2[i] * b[i + 2]) * dinv[i]
    end
    return b
end

"""
    normalize_mode(v, kr, env::UnderwaterEnv, props::AcousticProblemProperties)

Scale a mode shape so that its total energy, water column plus bottom half-space, is one:

    ∫ v(z)² / ρ(z) dz  +  v(D)² / (2 ρb √(kr² - (ω/cb)²))  =  1

`v` is [`mode_eigenvector`](@ref)'s unit-2-norm eigenvector; the scaling is what turns it into the
mode function the field sum expects. With a rigid or vacuum bottom there is no half-space and the
second term is zero.

Kept *on the differentiable seam* on purpose. The normalization is the only part of a mode shape
that depends on the density profile and the mesh coordinates other than through the finite-difference
coefficients, and leaving it traced means the backend reaches `env.ρ` through the same
[`density`](@ref) call it already differentiates in [`finite_difference_coefficients`](@ref), rather
than the eigenvector rule having to carry an interpolant adjoint of its own.

# Arguments
- `v`: the eigenvector, sampled on the flattened mesh `reduce(vcat, props.zn_vec)`.
- `kr`: its wavenumber, which sets the half-space decay rate.
- `env`, `props`: the environment and its mesh.

# Example
```jldoctest
julia> env = UnderwaterEnv(pekeris_env()...);

julia> props = AcousticProblemProperties(env, 100.0);

julia> cache = AcousticProblemCache(env, props);

julia> kr0 = first(find_kr(env, props, cache));

julia> kr, v = mode_eigenvector(kr0, env, props, cache);

julia> ψ = normalize_mode(v, kr, env, props);   # exactly what inverse_iteration returns

julia> ψ == last(inverse_iteration(kr0, env, props, cache))
true
```
"""
function normalize_mode(v, kr, env::UnderwaterEnv, props::AcousticProblemProperties)
    return normalize_mode(v, kr, env, props, mode_energy_weights(env, props))
end

# `w` from `mode_energy_weights(env, props)`, so a caller normalizing many modes on one mesh builds it once.
function normalize_mode(v, kr, env::UnderwaterEnv, props::AcousticProblemProperties, w::AbstractVector)
    amp1 = mode_energy(v, w) # Amplitude of the waveguide, integrated medium by medium
    amp2 = bottom_energy(env.bottom_bc, v, kr, env, props) # Same for the bottom half-space, if any
    return v ./ sqrt(amp1 + amp2)
end

### Modal attenuation by perturbation
#
# `kraken.exe` does not solve a complex eigenproblem. It solves the real one, then adds the loss as a
# first-order perturbation of the eigenvalue — and `krakenc.exe` is the separate program that does
# the full complex solve. This follows `kraken.exe`, for the reasons in the milestone's key
# decisions: it is a much smaller change than a complex root find, and it leaves every Milestone 4
# rule real-valued.
#
# The derivation, so the code below is checkable rather than incantation. The depth equation is
#
#     ρ (ψ'/ρ)' + (ω²/c² - kᵣ²) ψ = 0,        ∫ ψ²/ρ dz = 1
#
# and attenuation enters by making `c` complex. KRAKEN's `CRCI` builds `c̃ = c + i a c²/ω` from an
# attenuation `a` in nepers/m, which to first order gives
#
#     ω²/c̃² ≈ ω²/c² - 2i ω a / c
#
# Standard first-order eigenvalue perturbation of a self-adjoint operator: the change in the
# eigenvalue is the perturbation of the potential, averaged against the normalized eigenfunction. The
# eigenvalue here is kᵣ², so
#
#     δ(kᵣ²) = ∫ δ(ω²/c²) ψ²/ρ dz = -2iω ∫ a ψ² / (c ρ) dz
#
# over the water column, plus the bottom half-space, where the mode decays as ψ(D) e^{-γ(z-D)} with
# γ = √(kᵣ² - (ω/c_b)²). That integral is elementary:
#
#     ∫_D^∞ (-2iω a_b/c_b) ψ(D)² e^{-2γ(z-D)} / ρ_b dz = -i ω a_b ψ(D)² / (γ c_b ρ_b)
#
# and finally kᵣ = √(kᵣ² + δ(kᵣ²)). Every step of that is what `Normalize` in `Kraken/kraken.f90`
# does: it accumulates `h · i · B1C · Φ²/ρ` with `B1C = AIMAG(ω²/c̃²)`, adds the half-space term as
# `-i·AIMAG(√(x - ω²/c̃_b²))·Φ(D)²/ρ_b`, and `Solve` closes with `k = SQRT(Extrap + k)`.
#
# Two things are deliberately *not* simplified to the linearized forms above:
#
#   * `B1C` is computed as `imag(ω²/c̃²)` from the complex sound speed, not as `-2ωa/c`. That is what
#     the Fortran evaluates, and the difference — O((ac/ω)²), around 1e-8 relative — costs nothing.
#   * kᵣ is recovered with `sqrt(kᵣ² + δ)`, not as `kᵣ + δ/(2kᵣ)`. Same reason.
#
# The mode shapes come from the *coarsest* mesh while the wavenumbers are Richardson-extrapolated, so
# the perturbation is evaluated on the coarse mesh and added to the extrapolated kᵣ². That is not an
# oversight: `kraken.f90` calls `Vector` only when `iSet == 1` and combines the two exactly this way.

"""
    complex_soundspeed(c, α_nepers, ω)

KRAKEN's complex sound speed: `c + i α c² / ω`, for an attenuation `α` already in nepers per metre.

This is the last line of `CRCI` (`alphaT = alphaT * c * c / omega; CRCI = CMPLX( c, alphaT )`). The
imaginary part is arranged so that `ω / c̃ ≈ ω/c - iα`, i.e. so a plane wave in a homogeneous medium
loses `α` nepers per metre, as its units say.

# Arguments
- `c`: the real sound speed (m/s).
- `α_nepers`: attenuation in nepers/m; convert with [`attenuation_nepers_per_m`](@ref) first.
- `ω`: angular frequency (rad/s).

# Example
```jldoctest
julia> ω = 2π * 100;

julia> c̃ = complex_soundspeed(1500.0, 1e-3, ω);

julia> round(imag(ω / c̃); sigdigits=3)   # ≈ -α, to first order in α c / ω
-0.001
```
"""
complex_soundspeed(c, α_nepers, ω) = complex(c, α_nepers * c^2 / ω)

"""
    modal_attenuation(ψ, kr, env::UnderwaterEnv, props::AcousticProblemProperties)

First-order perturbation `δ(kᵣ²)` of a mode's squared wavenumber due to material absorption.

`ψ` is a mode shape already normalized by [`normalize_mode`](@ref). The perturbation formula assumes
`∫ψ²/ρ + ψ(D)²/(2ρ_b γ) = 1`, so passing an unnormalized eigenvector gives an answer wrong by that
factor. `kr` is the real wavenumber the lossless solve converged to.

The result is purely imaginary and negative, so `√(kᵣ² + δ)` has a negative imaginary part and the
mode decays with range. See the derivation in the comment block above; the units of `env.α`/`env.αb`
are `env.atten_units` and are converted here, where the frequency is finally known.

# Accuracy

Two independent limits, measured against `kraken.exe` and recorded in `test/README.md`. They hit
opposite ends of the mode spectrum, so the affected modes tell you which one you are looking at.

  * **The half-space term is first order in `2ω a_b/(c_b γ²)`, not in `a_b`.** Since `γ → 0` at the
    bottom cutoff, a strongly attenuating half-space degrades the *least*-trapped mode first. The
    real part of that mode's wavenumber follows `kraken.exe`, because [`get_g`](@ref) closes the
    bottom with `Re(γ̃)` as it does. What is left against a full complex solve (`krakenc.exe`) is
    the error of perturbation theory itself.
  * **Everything else is ordinary discretization, at second order.** The volume integral is taken
    medium by medium (see [`mode_energy`](@ref) and the note above it), so a jump in `ρ` or `α` at a
    layer interface is resolved exactly rather than averaged across by a straddling trapezoid. That
    is worth 27x on `one_layer_env(; α1=0.4)` (8.1e-2 against `kraken.exe` with one flat trapezoid,
    2.9e-3 medium by medium), and it is what keeps a lossy sediment layer usable at the default mesh.
    Observed convergence order on that case: 2.00.

Calibrating against Fortran below about 1e-3 on a layered case measures `kraken.exe`'s mesh rather
than this one: its automatic mesh carries ~1.6e-3 of discretization error on `one_layer_env`.

# Arguments
- `ψ`: the normalized mode shape, on the flattened mesh.
- `kr`: the mode's real wavenumber.
- `env`, `props`: the environment and its mesh.

# Example
```jldoctest
julia> env = UnderwaterEnv(pekeris_env(; αb=0.5)...);

julia> props = AcousticProblemProperties(env, 100.0);

julia> cache = AcousticProblemCache(env, props);

julia> kr, ψ = inverse_iteration(first(find_kr(env, props, cache)), env, props, cache);

julia> δ = modal_attenuation(ψ, kr, env, props);

julia> real(δ) == 0 && imag(δ) < 0
true
```
"""
function modal_attenuation(ψ, kr, env::UnderwaterEnv, props::AcousticProblemProperties)
    ω = 2pi * props.freq
    zz = medium_mesh(env, props)
    vv = medium_mode(ψ, env, props)
    ρρ = medium_property(density, env.ρ, env, props)
    cc = medium_property(soundspeed, env.c, env, props)
    αα = medium_property(attenuation, env.α, env, props)

    # Water column: ∫ i·Im(ω²/c̃²)·ψ²/ρ dz, medium by medium and with the same quadrature
    # `normalize_mode` uses — the two have to be weighted alike or their ratio is not the average the
    # perturbation formula asks for. That is why both moved to `mode_energy`/`medium_*` together.
    volume = sum(eachindex(zz)) do i
        a_np = attenuation_nepers_per_m.(αα[i], cc[i], props.freq, env.atten_units)
        b1c = imag.(ω^2 ./ complex_soundspeed.(cc[i], a_np, ω) .^ 2)
        return integral_trapz(b1c .* abs2.(vv[i]) ./ ρρ[i], zz[i])
    end

    halfspace = bottom_attenuation(env.bottom_bc, ψ, kr, env, props)

    return im * (volume + halfspace)
end

# Bottom half-space: the mode leaks into it as ψ(D)e^{-γ(z-D)}, and the integral is closed form. A rigid
# or vacuum bottom has no half-space, so nothing below `D` to attenuate.
function bottom_attenuation(::AcousticHalfspace, ψ, kr, env, props)
    γ_complex = sqrt(halfspace_gamma2(kr, env, props))
    return -imag(γ_complex) * ψ[end]^2 / env.ρb
end
bottom_attenuation(::BoundaryCondition, ψ, kr, env, props) = zero(real(eltype(ψ)))

"""
    inverse_iteration(kr, env::UnderwaterEnv, props::AcousticProblemProperties, cache::AcousticProblemCache; reltol=0.01)
    inverse_iteration(kr_vec::Vector, env, props, cache; reltol=0.01)

Recover the normalized mode shape ψₘ belonging to the wavenumber `kr`: step 5 of the solve.

Returns `(kr_new, ψ)`, the iteration's refined wavenumber and the mode sampled on the flattened mesh
`reduce(vcat, props.zn_vec)`, normalized so that its energy is one. Given a vector of wavenumbers it
returns a vector and a matrix with one mode per column.

Composed of [`mode_eigenvector`](@ref), which is opaque to reverse-mode AD and carries its own rule,
and [`normalize_mode`](@ref), which is traced.

# Arguments
- `kr` / `kr_vec`: converged wavenumbers, e.g. from [`find_kr`](@ref).
- `env`, `props`, `cache`: the environment, its mesh, and the system assembled on it.
- `reltol`: passed to [`mode_eigenvector`](@ref).

# Example
```jldoctest
julia> env = UnderwaterEnv(pekeris_env()...);

julia> props = AcousticProblemProperties(env, 100.0);

julia> cache = AcousticProblemCache(env, props);

julia> krs, modes = inverse_iteration(find_kr(env, props, cache), env, props, cache);

julia> size(modes)
(125, 5)
```
"""
function inverse_iteration(
    kr, env::UnderwaterEnv, props::AcousticProblemProperties, cache::AcousticProblemCache; reltol=0.01
)
    return normalized_eigenpair(kr, env, props, cache, mode_energy_weights(env, props); reltol=reltol)
end

function inverse_iteration(
    kr_vec::Vector, env::UnderwaterEnv, props::AcousticProblemProperties, cache::AcousticProblemCache; kws...
)
    if isempty(kr_vec)
        return kr_vec, Matrix{eltype(kr_vec)}(undef, length(cache.a_vec), 0)
    end
    # `map` plus `reduce(hcat, ...)` rather than filling a preallocated matrix: this method is on the
    # seam, and writing columns into a buffer is exactly the mutation reverse mode cannot follow. The
    # energy weights are the same for every mode on this mesh, so they are built once, outside it.
    w = mode_energy_weights(env, props)
    solved = map(kr -> normalized_eigenpair(kr, env, props, cache, w; kws...), kr_vec)
    return first.(solved), reduce(hcat, last.(solved))
end

function normalized_eigenpair(kr, env, props, cache, w; reltol=0.01)
    kr_new, v = mode_eigenvector(kr, env, props, cache; reltol=reltol)
    return kr_new, normalize_mode(v, kr_new, env, props, w)
end

### Full KRAKEN solve with Richardson's Extrapolation
"""
    h_extrap_matrix(hs)

The Vandermonde matrix of the Richardson extrapolation: row `i` is `[1, h_i², h_i⁴, …]` for the mesh
spacings `hs`, square by construction (one column per level, one row per level).

Built by broadcasting rather than assembled row by row, because `kraken_jl` is on the differentiable
seam and writing rows into a preallocated matrix is exactly the mutation reverse mode cannot follow.
"""
h_extrap_matrix(hs) = hs .^ permutedims(0:2:(2 * length(hs) - 2))

function richard_extrap(h_meshes, krs_meshes)
    return sqrt(richard_extrap_squared(h_meshes, krs_meshes))
end

# The extrapolated `kr²` itself, before the square root — which a mode at cutoff can take below zero.
function richard_extrap_squared(h_meshes, krs_meshes)
    # Mesh spacings and wavenumbers do not have to carry the same parameters — differentiating with
    # respect to `cb` alone makes `h_meshes` a plain `Float64` matrix and `krs_meshes` a `Dual`
    # vector — so promote explicitly rather than handing a mixed-precision system to `LinearSolve`.
    T = promote_type(eltype(h_meshes), eltype(krs_meshes))
    sol = solve(LinearProblem(T.(h_meshes), T.(krs_meshes))).u
    return sol[1]
end

"""
    propagating_count(kr2, env, freq) -> Int

How many of the extrapolated `kr²` (in the solver's descending order) belong to propagating modes.

Over a vacuum or rigid bottom the search runs down to `kr = 0`, and at a mode's cutoff frequency that
mode's `kr` shrinks with the mesh spacing, converging on zero. Its extrapolated `kr²` is then roundoff
(measured ±2e-14 on a 100 m Pekeris column at 75 Hz), and `sqrt` throws when the sign comes out
negative. KRAKEN keeps only `kr² > ω²/cHigh²` (`kraken.f90`). This keeps `kr²` above a floor of
`√eps · max(ω/c)²`, which is roundoff for a trapped mode and far below any half-space cutoff, so a
half-space solve never reaches it. A mode below the floor has no horizontal propagation to speak of,
and every mode after it has a smaller `kr`, so the count stops at the first one.
"""
function propagating_count(kr2, env, freq)
    floor_kr2 = sqrt(eps(Float64)) * maximum(2π * freq ./ env.c.c)^2
    first_evanescent = findfirst(x -> !(x > floor_kr2), kr2)
    return first_evanescent === nothing ? length(kr2) : first_evanescent - 1
end

"""
    kraken_jl(env, freq; n_meshes=5, rmax=10_000, method=SafeguardedNewton(), dont_break=false, abstol=1e-10, reltol=1e-10)

Solve the normal-mode problem for environment `env` at frequency `freq` (Hz). Top-level entry point.

Discretizes the depth-separated wave equation on a sequence of successively finer meshes, brackets
each mode with [`bisection`](@ref), refines it with [`solve_for_kr`](@ref), recovers the mode shapes
with [`inverse_iteration`](@ref), and Richardson-extrapolates the squared wavenumbers across mesh
levels until they converge.

Returns a `NormalModeSolution` with fields `kr` (horizontal wavenumbers, descending), `modes` (one
column per mode, sampled on the first and coarsest mesh, which is `props`), `env`, and `props`.
Returns an empty solution when the environment supports no trapped modes at this frequency.

# Keyword arguments
- `n_meshes`: maximum number of mesh refinement levels to extrapolate across.
- `rmax`: maximum range of interest (m). Sets the convergence criterion: refinement stops once the
  wavenumber change would shift phase by less than one radian over `rmax`.
- `method`: the root solver, [`SafeguardedNewton`](@ref) by default, or any bracketing solver
  accepted by `IntervalNonlinearProblem`. Each finer mesh starts from the previous mesh's roots.
- `dont_break`: run all `n_meshes` levels even after convergence. Useful for studying mesh error.
- `abstol`, `reltol`: first-mesh tolerances for a NonlinearSolve `method`; the finer meshes use that
  solver's own defaults, and `SafeguardedNewton()` converges to 16 ulps and ignores both. The
  first-mesh roots set the mode shapes and the base of the extrapolation, so their error carries
  into both: with `Brent()` at 1e-6, Munk's wavenumbers at 50 Hz were 1.3e-6 from `kraken.exe` and
  the analytic rigid-bottom mode shapes were off by 1.2e-6; at 1e-10 those were 3.7e-8 and 6.5e-11.

# Differentiability

`kraken_jl` is differentiable end to end in both directions: forward mode straight through, reverse
mode via the rules in `kraken_ad.jl`. Two properties of the returned gradient are structural, and no
tolerance setting changes them:

  * **It is conditional on the mesh schedule this call selected.** The number of refinement levels is
    chosen by the convergence test above, which is an integer decision in the parameters; it is
    wrapped in `ignore_derivatives` so the gradient is taken at *fixed* schedule. That is the standard
    treatment, but it makes the gradient discontinuous at parameter values where the level count
    changes. Approach such a point from either side and the two one-sided gradients differ by the
    extrapolation's own error term. Pass `dont_break=true` for a schedule that is fixed by
    construction if a smooth objective matters more than the cost.
  * **The mode shapes come from the coarsest mesh**, as they do in the primal; only the wavenumbers
    are extrapolated. So `∂modes/∂θ` is the derivative of the level-1 solve.

# Arguments
- `env`: the [`UnderwaterEnv`](@ref) to solve.
- `freq`: frequency (Hz).

# Example
```jldoctest
julia> env = UnderwaterEnv(pekeris_env()...);

julia> sol = kraken_jl(env, 100.0)
NormalModeSolution{Float64}(5 modes)

julia> round.(sol.kr; digits=4)
5-element Vector{Float64}:
 0.4179
 0.415
 0.41
 0.4029
 0.3938

julia> kraken_jl(UnderwaterEnv(pekeris_env(; αb=0.5)...), 100.0)   # lossy: complex kᵣ
NormalModeSolution{ComplexF64}(5 modes)
```
"""
function kraken_jl(
    env, freq; n_meshes=5, rmax=10_000, method=SafeguardedNewton(), dont_break=false, abstol=1e-10, reltol=1e-10
)
    # convert frequency to float if needed
    if freq isa Int
        freq = float(freq)
    end
    # generate all problem properties for every mesh
    props = AcousticProblemProperties(env, freq)
    # The mesh spacings, one per refinement level, grown by `vcat` as the loop below adds levels.
    # This used to be an `n_meshes × n_meshes` matrix filled a row at a time; the rows are now
    # broadcast into shape by `h_extrap_matrix` only when the extrapolation needs them, because
    # `setindex!` on a matrix that outlives the expression is not traceable in reverse mode.
    h_list = [props.Δz_vec[1]]

    # First Mesh (i_power = 1)
    cache = AcousticProblemCache(env, props)
    krs = find_kr(env, props, cache; method=method, abstol=abstol, reltol=reltol)
    if isempty(krs)
        return NormalModeSolution(krs, Matrix{eltype(krs)}(undef, 0, 0), env, props)
    end

    # Inverse Iteration
    krs_coarse, modes = inverse_iteration(krs, env, props, cache)
    # If we want only one mesh calculation (n_meshes = 1), return the result
    if n_meshes == 1
        return NormalModeSolution(add_attenuation(krs_coarse, modes, env, props), modes, env, props)
    end

    # Richardson Extrapolation from here on out if n_mesh > 1
    # Initialize
    #TODO: reuse kr_coarse for initial value for root finding for higher meshes
    M = length(krs_coarse)
    # `vcat` rather than `push!`, for the same reason `h_list` above is not a preallocated matrix.
    # `n_meshes` is 5 by default, so rebuilding these two vectors per level is free.
    krs_all = [krs_coarse .^ 2]

    # Richardson's extrapolation
    krs_old = krs_coarse
    rich_krs = krs_coarse
    for i_power in 2:n_meshes
        factor = 2^(i_power - 1)
        props_new = AcousticProblemProperties(env, freq; factor=factor)
        cache = AcousticProblemCache(env, props_new)
        # The previous level's roots start Newton on this one; see `solve_for_kr`'s `guess`.
        krs_new = find_kr(env, props_new, cache; method=method, guesses=krs_old)
        if length(krs_new) < M
            M = length(krs_new)
        end
        h_list = vcat(h_list, [props_new.Δz_vec[1]])
        krs_all = vcat(krs_all, [krs_new .^ 2])
        h_meshes = h_extrap_matrix(h_list)
        rich_kr2 = map(mm -> richard_extrap_squared(h_meshes, map(ii -> krs_all[ii][mm], 1:i_power)), 1:M)
        # A mode converging on `kr = 0` is not a mode (see `propagating_count`). Which modes exist is a
        # discrete choice, like the mesh schedule below, so it builds no tape.
        M = ignore_derivatives(() -> propagating_count(rich_kr2, env, freq))
        rich_krs = sqrt.(rich_kr2[1:M])
        # Whether to refine again is a *discrete* decision — it selects a mesh schedule, it is not a
        # quantity anything downstream depends on smoothly. Under `ignore_derivatives` it builds no
        # tape, so the gradient is the one conditional on the schedule this run selected. See the
        # note in the docstring.
        stop = ignore_derivatives() do
            # Nothing left to converge: every mode was at cutoff.
            M == 0 && return true
            # Check if the difference is less than the tolerance
            errs = abs.(rich_krs[1:M] - krs_old[1:M])
            err = errs[round(Int, 2 * M / 3)] # apparently this is used in KRAKEN to check for convergence
            # If the difference is less than the tolerance, or we've reached the maximum number of
            # meshes, interpolate krs_meshes with h_meshes and return the result
            return !dont_break && err * rmax < 1
        end
        stop && break
        krs_old = krs_new
    end

    # Slice the modes only when some were dropped: each `modes[:, 1:M]` copies the whole matrix
    # (2.4 MiB for Munk at 50 Hz), and this line used to make two such copies on every call.
    kept_modes = M == size(modes, 2) ? modes : modes[:, 1:M]
    return NormalModeSolution(add_attenuation(rich_krs[1:M], kept_modes, env, props), kept_modes, env, props)
end

"""
    add_attenuation(krs, modes, env, props)

Turn converged real wavenumbers into complex ones by adding the first-order attenuation perturbation
of [`modal_attenuation`](@ref) to each `kᵣ²`.

**Returns `krs` unchanged, and still real, when `env` declares no attenuation.** The `is_lossy` guard
exists for this, instead of adding a zero: a lossless environment goes through the same
arithmetic it always did and every existing result stays bit-identical, instead of acquiring a
`0.0im` that changes the element type of `NormalModeSolution.kr` and of everything downstream of it.

# Arguments
- `krs`: the converged real wavenumbers.
- `modes`: their normalized mode shapes, one per column.
- `env`, `props`: the environment and the mesh the modes are sampled on.

# Example
```jldoctest
julia> env = UnderwaterEnv(pekeris_env(; αb=0.5)...);

julia> props = AcousticProblemProperties(env, 100.0);

julia> cache = AcousticProblemCache(env, props);

julia> krs, modes = inverse_iteration(find_kr(env, props, cache), env, props, cache);

julia> eltype(krs), eltype(add_attenuation(krs, modes, env, props))
(Float64, ComplexF64)
```
"""
function add_attenuation(krs, modes, env::UnderwaterEnv, props::AcousticProblemProperties)
    is_lossy(env) || return krs
    isempty(krs) && return krs
    return map(m -> sqrt(complex(krs[m]^2) + modal_attenuation(view(modes, :, m), krs[m], env, props)), eachindex(krs))
end

struct NormalModeSolution{T1,T2}
    kr::T1
    modes::T2
    env::UnderwaterEnv
    props::AcousticProblemProperties
    function NormalModeSolution(kr, modes, env, props)
        return new{typeof(kr),typeof(modes)}(kr, modes, env, props)
    end
end

function Base.show(io::IO, ρint::NormalModeSolution{T1,T2}) where {T1,T2}
    return print(io, "NormalModeSolution{", eltype(T1), "}(", length(ρint.kr), " modes)")
end

### Helper functions
function relative_error(v1, v2)
    return mean(abs.((v1 .- v2) ./ v1))
end
