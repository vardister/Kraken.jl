### Reverse-mode automatic differentiation
#
# Forward mode (ForwardDiff) works straight through the solver and needs nothing from this file.
# Reverse mode does: the solver mutates its cache in place, brackets roots by integer mode counting,
# and refines them with an iterative solver — none of which a tape can or should follow.
#
# Instead of making the solver traceable, this file attaches `ChainRulesCore` rules at the two seams
# identified at the top of `kraken_core.jl`, which makes everything behind them opaque:
#
#   * `solve_for_kr`      — implicit function theorem on the Sturm determinant
#   * `mode_eigenvector`  — eigenvector adjoint via a bordered tridiagonal solve
#
# One set of rules serves Zygote, Mooncake, and Enzyme-via-ChainRules at once.
#
# A third group of rules is here for a different reason: `soundspeed` and `density` *are* traceable,
# but what `DataInterpolations` supplies for them is silently incomplete — its ChainRules rule holds
# an interpolant's knot vector fixed, so every derivative with respect to a layer thickness comes back
# missing a term. That is a wrong number rather than an error, so the rules below replace it outright.

using ChainRulesCore

# `bisection` returns wavenumber brackets derived from integer mode counts. The counts are piecewise
# constant in the parameters, so the brackets are too — and the root that `solve_for_kr` converges to
# does not depend on where the bracket's endpoints sit anyway, only on which root they enclose.
@non_differentiable bisection(::Any, ::Any, ::Any)

# The mesh point count is an integer and piecewise constant in the parameters. It has to be declared:
# the `ceil` inside it is an LLVM intrinsic with no derivative, so reverse mode errors out on it
# rather than noticing that an `Int` cannot carry one. `Δz_vec = h ./ Nz_vec` around it *is*
# differentiable and stays traced — see the seam note in `kraken_core.jl`.
@non_differentiable n_mesh_points(::Any, ::Any, ::Any)

# `maxsoundspeed` feeds the `maxsoundspeed(env.c) < env.cb` assertion in `mesh_soundspeed`, and for a
# rigid or vacuum bottom the target mesh spacing — which reaches the solve only through the integer
# count `n_mesh_points` returns, so nothing on the seam consumes its value. Left traced, its `maximum`
# pullback reaches the assertion's `Bool` and reverse mode fails trying to accumulate one into a thunk.
@non_differentiable maxsoundspeed(::Any)

"""
    rrule(::typeof(layer_mesh), z_top, z_bot, Nz)

Reverse-mode rule for one layer's mesh.

[`layer_mesh`](@ref) is `collect(range(z_top, z_bot, Nz))`, and `range` is the one thing on the seam
that cannot be rewritten: its `StepRangeLen` carries `Base.TwicePrecision` fields that reverse mode
has no adjoint for, while any hand-rolled replacement shifts interior points by a few ulp, which was
measured to break the cross-validation tolerances the solver is held to. So the
primal keeps `range` and the derivative is stated here, where it is exact anyway: the mesh is a
linear interpolation between its endpoints, `z_j = (1 - t_j) z_top + t_j z_bot` with
`t_j = (j - 1) / (Nz - 1)`.
"""
function ChainRulesCore.rrule(::typeof(layer_mesh), z_top, z_bot, Nz)
    t = range(0.0, 1.0, Nz)
    function layer_mesh_pullback(Δz)
        Δ = unthunk(Δz)
        return (NoTangent(), sum((1 .- t) .* Δ), sum(t .* Δ), NoTangent())
    end
    return layer_mesh(z_top, z_bot, Nz), layer_mesh_pullback
end

### The sampled-profile interpolants -------------------------------------------------------------
#
# `soundspeed(ssp, z)` and `density(ρ, z)` are `ssp.f(z)`, a `DataInterpolations.LinearInterpolation`
# with `ExtrapolationType.Constant`. `DataInterpolations` ships a ChainRules rule for that call, but
# it differentiates only with respect to the *values* and the query point — an interpolant's knots
# are treated as constants. Here the knots are layer boundaries, and layer boundaries are parameters,
# so the missing term is not small: on `two_layer_slope_env` it made `∂kr₁/∂h0` 15% wrong and flipped
# the sign of `∂kr₁/∂h1` and `∂kr₁/∂h2`, with nothing raised. Unmodified `kraken.exe`, finite-
# differenced across perturbed `.env` files, was the arbiter; the table is in the plan.
#
# The three rules below close that. Linear interpolation is local — one query touches exactly two
# knots — so the whole adjoint is a scatter into two slots per query, O(N) for N queries, and the
# constructor rule reduces to storing its arguments. That last one is also where the milestone's
# performance went: tracing the two `DataInterpolations` constructors inside `UnderwaterEnv` was 93%
# of a reverse gradient's cost, and a rule that never enters them removes it.

"""
    linear_interp_partials(A, z)

The value of the linear interpolant `A` at `z`, together with the partial derivatives of that value
with respect to the two knots it lands between and their two values.

Returns `(val, idx, du1, du2, dt1, dt2, dz)`, where `idx`/`idx+1` index `A.t` and `A.u`, so a pullback
scatters `du1`/`dt1` into slot `idx` and `du2`/`dt2` into slot `idx + 1`.

# Matching the primal rather than re-deriving it

`val` is recomputed here rather than taken from `A(z)` so that the two can be compared: the rule is a
derivative of the primal only if it selected the same interval. With duplicated knots (this package
places `z0` and `z0 + eps(z0)` to represent a discontinuity) the intervals on either side of a
boundary carry different slopes. `test/reverse_ad_tests.jl` asserts `val == A(z)` bit for bit across
every standard environment for that reason.

Three cases, all inherited from `DataInterpolations` instead of chosen:

  * **Constant extrapolation** outside `[t₁, t_N]`: the value is the nearer endpoint's, so it carries
    the whole cotangent and the knots and the query point carry none. The comparisons are strict
    (`z < t₁`, `z > t_N`), so *at* the last knot the interior branch runs and `∂val/∂z` is the last
    interval's slope, not zero.
  * **Coincident knots** (`t_{i+1} == t_i`): `linear_interpolation_parameters` forces the slope to
    zero rather than dividing, making `val = u_i` a constant. Every partial but `∂val/∂u_i` is zero.
  * **Interior**, with `w = (z - t_i)/Δt` and `slope = Δu/Δt`:
    `∂val/∂u_i = 1 - w`, `∂val/∂u_{i+1} = w`, `∂val/∂t_i = -slope(1 - w)`,
    `∂val/∂t_{i+1} = -slope·w`, `∂val/∂z = slope`.

# A query exactly on a knot takes the interval *ending* there

Which of the two adjoining intervals a knot-coincident query belongs to changes no value (both
branches evaluate to the shared knot's own `u`, bit for bit on every mesh point of every standard
environment), but it changes the derivative, and here that matters: `get_z_vec`
ends each layer's mesh exactly on that layer's lower boundary, so *every* interface knot is queried
exactly. Taking the interval that *starts* at the knot means taking the `eps(z0)`-wide seam this
package uses to spell a discontinuity, whose slope is ~1e15 and whose two huge partials then have to
cancel through unrelated paths in reverse mode; on `two_layer_slope_env` that left `∂kr₁/∂h0` 8.6%
wrong. Taking the interval that ends there gives the water column's own slope, which is the answer
the physics wants and the one ForwardDiff already produced.

ForwardDiff gets that answer through an undocumented detail. `searchsortedlast` puts a tie in the
right-hand interval, and ForwardDiff only lands in the left-hand one because its `isless` on `Dual`
breaks value ties on the partials, so a `Float64` query compares below an equal-valued `Dual` knot.
Rather than rely on that comparison, the rule selects the side explicitly:
`side = :first, idx_shift = -1`, which is `searchsortedfirst - 1`
and identical to `searchsortedlast` at every query that is *not* exactly on a knot.
"""
function linear_interp_partials(A, z)
    t, u = A.t, A.u
    N = length(t)
    T = promote_type(eltype(t), eltype(u), typeof(z))
    if z < first(t)
        # Slots 1 and 2, with all the weight on the first — `u[1]` is the extrapolated value.
        return (first(u) + zero(T), 1, one(T), zero(T), zero(T), zero(T), zero(T))
    elseif z > last(t)
        return (last(u) + zero(T), N - 1, zero(T), one(T), zero(T), zero(T), zero(T))
    end
    idx = DataInterpolations.get_idx(A, z, A.iguesser; side=:first, idx_shift=-1)
    t1, t2 = t[idx], t[idx + 1]
    u1, u2 = u[idx], u[idx + 1]
    Δt = t2 - t1
    if iszero(Δt)
        return (u1 + zero(T), idx, one(T), zero(T), zero(T), zero(T), zero(T))
    end
    slope = (u2 - u1) / Δt
    w = (z - t1) / Δt
    return (u1 + slope * (z - t1), idx, 1 - w, w, -slope * (1 - w), -slope * w, slope)
end

"""
    profile_pullback(A, zs, parts, Δ)

Scatter a cotangent `Δ` on interpolated values back onto `(A.u, A.t, zs)`, given the per-query
partials `parts` that [`linear_interp_partials`](@ref) produced on the forward pass.

Returns `(Δu, Δt, Δz)`, all three the shape of what they are a cotangent for. `Δz` follows `zs`: a
scalar query gets a scalar back, a vector query a vector.
"""
function profile_pullback(A, zs, parts, Δ)
    N = length(A.t)
    T = promote_type(eltype(A.t), eltype(A.u), eltype(zs), eltype(Δ))
    Δu = zeros(T, N)
    Δt = zeros(T, N)
    Δz = zeros(T, length(parts))
    # A pullback's own arithmetic is never re-differentiated, so accumulating in place is free here —
    # the no-mutation discipline is about the *primal*, which is what the tape follows.
    for (k, p) in enumerate(parts)
        d = Δ isa Number ? Δ : Δ[k]
        _, idx, du1, du2, dt1, dt2, dz = p
        Δu[idx] += d * du1
        Δu[idx + 1] += d * du2
        Δt[idx] += d * dt1
        Δt[idx + 1] += d * dt2
        Δz[k] = d * dz
    end
    return Δu, Δt, zs isa Number ? Δz[1] : Δz
end

"""
    profile_partials(prof, z)

The forward half shared by the [`soundspeed`](@ref) and [`density`](@ref) rules: the interpolated
value at `z`, plus the per-query partials the pullback scatters. `z` may be a number or a vector; the
value returned follows it, as the primal's does.
"""
function profile_partials(prof, z::Number)
    p = linear_interp_partials(prof.f, z)
    return first(p), (p,)
end

function profile_partials(prof, z::AbstractVector)
    parts = map(zk -> linear_interp_partials(prof.f, zk), z)
    return map(first, parts), parts
end

# The cotangent goes onto the *struct's* fields — `z` and `c`/`ρ` — and never onto `f`, the
# interpolant: `f` is fully determined by the other two, and routing through it is precisely what
# would hand the derivative back to `DataInterpolations` and lose the knot term again.
#
# Note the sign. The struct stores `z = -depth` while the interpolant it built is keyed on `depth`,
# so a cotangent on a knot enters the struct negated. `test/reverse_ad_tests.jl` pins this against
# ForwardDiff, because getting it backwards is invisible in any environment whose profile is constant
# within each layer — which is most of them, and is why the gap survived 4.2 and 4.3.

# The SSP interpolation mode (task 6.3) sits on both sides of the linear interpolant, and the rule has
# to chain through both: for `:n2_linear` the interpolant carries `n² = 1/c²`, so a cotangent passes
# through `c = v^(-1/2)` on the way in (`dc/dv = -½ v^(-3/2)`) and through `n²ᵢ = 1/cᵢ²` on the way out
# to the stored sound speeds (`dn²ᵢ/dcᵢ = -2/cᵢ³`). Getting either one wrong is a silently wrong
# gradient, not an error — the trap this file's knot-term note is already about.
ssp_interp_cotangent(mode::Symbol, raw, Δ) = mode === :n2_linear ? Δ .* (-0.5 .* raw .^ (-3 / 2)) : Δ
ssp_value_cotangent(mode::Symbol, c, Δu) = mode === :n2_linear ? Δu .* (-2 ./ c .^ 3) : Δu

# A cubic spline's coefficients solve a tridiagonal system over *all* the knots, so its derivative
# w.r.t. a value or a knot depth is not the local expression `linear_interp_partials` returns, and
# there is no rule for it here. Reverse mode refuses rather than returning the linear interpolant's
# derivative for a spline's value. Forward mode goes straight through `NotAKnotSpline`, which is
# generic in its element type.
function assert_reverse_mode_interp(mode::Symbol)
    mode === :cubic_spline && throw(
        ArgumentError(
            "Reverse-mode AD is not supported for :cubic_spline sound-speed profiles: the spline's " *
            "coefficients solve a system over every knot and no rrule states that derivative. Use " *
            ":c_linear or :n2_linear, or differentiate a spline profile with ForwardDiff.",
        ),
    )
    return nothing
end

function ChainRulesCore.rrule(::typeof(soundspeed), ssp::SampledSSP1D, z)
    assert_reverse_mode_interp(ssp.mode)
    raw, parts = profile_partials(ssp, z)
    val = ssp_from_interp(ssp.mode, raw)
    function soundspeed_pullback(Δ)
        Δ = unthunk(Δ)
        # A structural zero short-circuits: `profile_pullback` would otherwise widen its accumulators
        # to `Any` trying to promote against it, and scatter zeros for no reason.
        Δ isa AbstractZero && return (NoTangent(), ZeroTangent(), ZeroTangent())
        Δu, Δt, Δz = profile_pullback(ssp.f, z, parts, ssp_interp_cotangent(ssp.mode, raw, Δ))
        Δc = ssp_value_cotangent(ssp.mode, ssp.c, Δu)
        return (NoTangent(), Tangent{typeof(ssp)}(; z=(-Δt), c=Δc, f=NoTangent(), mode=NoTangent()), Δz)
    end
    return val, soundspeed_pullback
end

function ChainRulesCore.rrule(::typeof(density), prof::SampledDensity1D, z)
    val, parts = profile_partials(prof, z)
    function density_pullback(Δ)
        Δ = unthunk(Δ)
        Δ isa AbstractZero && return (NoTangent(), ZeroTangent(), ZeroTangent())
        Δu, Δt, Δz = profile_pullback(prof.f, z, parts, Δ)
        return (NoTangent(), Tangent{typeof(prof)}(; z=(-Δt), ρ=Δu, f=NoTangent()), Δz)
    end
    return val, density_pullback
end

# Building a profile is one `LinearInterpolation` call plus a negation, and reverse mode has no
# business inside the first of those — the rules above already state every derivative the interpolant
# has. Without these two rules the answers are still right (the tangent on `f` is `NoTangent`, so the
# interpolant is never differentiated), but Zygote still *traces* the constructor to build a pullback
# it will not use, and that tracing was 93% of a reverse gradient's cost.
#
# `f` here is the interpolation constructor, not an interpolant — `SampledSSP(depth, c)` passes
# `DataInterpolations.LinearInterpolation` itself — so it is a `NoTangent` on both sides.

"""
    profile_ctor_pullback(Δ, values_field)

Shared pullback body for the two profile constructors: map a tangent on the built struct back onto
`(depth, values)`. `z = -depth` is the only field that is not stored verbatim.
"""
function profile_ctor_pullback(Δ, values_field::Symbol)
    Δ = unthunk(Δ)
    Δ isa AbstractZero && return (NoTangent(), ZeroTangent(), ZeroTangent(), NoTangent())
    Δz = getproperty(Δ, :z)
    Δdepth = Δz isa AbstractZero ? ZeroTangent() : -Δz
    return (NoTangent(), Δdepth, getproperty(Δ, values_field), NoTangent())
end

function ChainRulesCore.rrule(::Type{SampledSSP1D}, depth, c, f)
    SampledSSP1D_pullback(Δ) = profile_ctor_pullback(Δ, :c)
    return SampledSSP1D(depth, c, f), SampledSSP1D_pullback
end

# The four-argument form names the interpolation mode (6.3). It needs its own rule for the same reason
# the three-argument one does — otherwise Zygote traces the constructor, including the `1 ./ c .^ 2`
# that `:n2_linear` applies, and builds a pullback nothing uses. The struct's `c` field holds the sound
# speeds whatever the mode, so the cotangent mapping is unchanged; `mode` is a `Symbol` and carries none.
function ChainRulesCore.rrule(::Type{SampledSSP1D}, depth, c, f, mode::Symbol)
    function SampledSSP1D_mode_pullback(Δ)
        dself, ddepth, dc, df = profile_ctor_pullback(Δ, :c)
        return (dself, ddepth, dc, df, NoTangent())
    end
    return SampledSSP1D(depth, c, f, mode), SampledSSP1D_mode_pullback
end

function ChainRulesCore.rrule(::Type{SampledDensity1D}, depth, ρ, f)
    SampledDensity1D_pullback(Δ) = profile_ctor_pullback(Δ, :ρ)
    return SampledDensity1D(depth, ρ, f), SampledDensity1D_pullback
end

# The attenuation profile (Milestone 5) is the third instance of exactly the same interpolant, and it
# needs the same two rules for the same reason: `DataInterpolations`' own rule holds the knots fixed,
# which is a *wrong number* rather than an error wherever a layer boundary is a parameter.
#
# These are here rather than in task 5.4 deliberately. 5.2 made `imag(kr)` depend on `env.α`, so
# without them the very first gradient anyone takes with respect to an attenuation is silently
# missing its knot term — the same trap documented at the top of this section, which survived two
# whole tasks of Milestone 4 before `kraken.exe` caught it. Adding the rule when the dependency is
# created costs ten lines and removes the trap.

function ChainRulesCore.rrule(::typeof(attenuation), prof::SampledAttenuation1D, z)
    val, parts = profile_partials(prof, z)
    function attenuation_pullback(Δ)
        Δ = unthunk(Δ)
        Δ isa AbstractZero && return (NoTangent(), ZeroTangent(), ZeroTangent())
        Δu, Δt, Δz = profile_pullback(prof.f, z, parts, Δ)
        return (NoTangent(), Tangent{typeof(prof)}(; z=(-Δt), α=Δu, f=NoTangent()), Δz)
    end
    return val, attenuation_pullback
end

function ChainRulesCore.rrule(::Type{SampledAttenuation1D}, depth, α, f)
    SampledAttenuation1D_pullback(Δ) = profile_ctor_pullback(Δ, :α)
    return SampledAttenuation1D(depth, α, f), SampledAttenuation1D_pullback
end

### Differentiating a lossy solve ------------------------------------------------------------------
#
# Milestone 5 made `kraken_jl` return **complex** wavenumbers whenever the environment declares any
# attenuation. That needed no new rule, and it is worth being precise about why, because "it just
# worked" is not a property anyone can rely on later.
#
# `modal_attenuation` is ordinary traced arithmetic: an interpolant lookup per profile, a trapezoidal
# integral, a square root. Everything opaque to the tape is *upstream* of it — the wavenumbers come
# from `solve_for_kr` and the mode shapes from `mode_eigenvector`, both of which already carry rules.
# So the new path from `env.α`/`env.αb` to `imag(kr)` is traced end to end and reverse mode follows it
# by construction. Measured on a lossy Pekeris waveguide, Zygote and ForwardDiff agree to ~1e-10 on
# the full parameter gradient, `∂/∂α` included.
#
# WHAT A GRADIENT MEANS ONCE `kr` IS COMPLEX
#
# The rule is simple and it is the standard one: **real parameters in, real loss out, complex only in
# between.** Under that restriction the gradient is unambiguous, every backend computes the same
# thing, and no conjugation convention has to be chosen or documented. All of these are fine:
#
#     sum(imag, sol.kr)          # modal attenuation — the quantity Milestone 5 added
#     sum(real, sol.kr)          # phase — unchanged from the lossless solve to second order
#     sum(abs2, sol.kr)
#
# A *complex-valued* loss is not fine, and fails loudly rather than silently: Zygote raises
# `"Output is complex, so the gradient is not defined."` on `θ -> sol.kr[1]`. That is correct — there
# is no single real gradient of a complex output — and it is left as it is rather than papered over
# with a convention, because any choice here (Wirtinger, conjugate cotangent, "the real part") would
# be a choice the caller should be making. Take `real`, `imag` or `abs2` first. ForwardDiff will
# happily return a `Complex` derivative for the same function, so the two backends *disagree about
# whether the question is well posed*; that asymmetry is the reason to state the convention rather
# than let each caller discover it.
#
# THE ZERO-ATTENUATION DISCONTINUITY, WHERE THE TWO MODES DISAGREE
#
# `is_lossy` branches on the stored attenuation values, so it is a discrete decision in the
# parameters — the same family as the mesh-schedule choice in `kraken_jl`. `imag(kr)` is identically
# zero for α ≤ 0 and linear in α above it, so α = 0 is a genuine kink and the derivative there is
# one-sided. What is worth knowing is that **the two AD modes pick opposite sides**, and neither
# raises anything (measured on a lossy Pekeris waveguide at 100 Hz):
#
#     ∂ sum(imag, kr) / ∂α  at  α = 0     ForwardDiff  -0.0372      Zygote  0.0
#     ...and at α = 1e-6                  ForwardDiff  -0.0372      Zygote -0.0372   (agree to 1e-15)
#
# The mechanism is not subtle once seen. ForwardDiff's `iszero` on a `Dual` sees the *perturbation*,
# not just the value, so a seeded zero attenuation reports as nonzero, `is_lossy` returns `true`, and
# the whole attenuation path is evaluated — giving the correct right-hand derivative. Zygote calls
# `is_lossy` on the primal `Float64`s during the forward pass, gets `false`, and the attenuation path
# never makes it onto the tape at all — giving the left-hand derivative, which is zero.
#
# Both answers are defensible one-sided derivatives of a function that has no two-sided one there, so
# there is nothing to fix in either backend. It is documented rather than papered over because a
# silent disagreement between two backends is exactly the kind of thing that gets mistaken for a bug
# in the rules. Dropping the branch is not the answer either: giving every lossless solve a
# structural `0.0im` would change the element type of `NormalModeSolution.kr` for every existing
# user, to buy a derivative at one measure-zero point. **Differentiate at a nonzero attenuation** —
# which is the only place the derivative is physically interesting anyway.
#
# MOONCAKE CANNOT TRACE THE COMPLEX PATH
#
# Zygote handles the lossy solve; Mooncake does not, and fails loudly rather than quietly:
#
#     ArgumentError: It is not permissible to bitcast to a differentiable type during AD ...
#
# It comes from the complex arithmetic `add_attenuation` introduces (`sqrt` of a `Complex`), not from
# anything in this file, and there is no rule here that would fix it — the offending call is inside
# Mooncake's own handling of `Complex`. So reverse mode over a *lossy* environment means Zygote
# today. The lossless path is unaffected and both backends still cover it; `test/reverse_ad_tests.jl`
# pins the limitation so that its lifting is noticed.

"""
    sturm_sensitivities(kr, env, props, cache)

Partial derivatives of the (rescaled) Sturm determinant `D` with respect to everything it depends on,
computed at `kr` in one O(N) forward sweep plus one O(N) reverse sweep.

Returns a `NamedTuple`:

| Field | Meaning |
|---|---|
| `D` | the determinant itself, identical to `first(det_sturm(kr, env, props, cache))` |
| `dkr` | `∂D/∂kr`, including the path through [`get_g`](@ref) |
| `da`, `de`, `dλ` | `∂D/∂cache.a_vec`, `.e_vec`, `.λ_scaling`, one entry per mesh point |
| `dcb`, `dρb`, `dfreq`, `dαb` | `∂D/∂` the half-space parameters, via `g` only |

# Why this is written out rather than obtained by nesting AD

The rule below needs `∂D/∂θ` for *every* entry of the three cache vectors, because that is how the
environment's influence reaches the determinant. Forward-mode over `det_sturm` would cost one sweep
per entry, O(N²) for an O(N) problem, which would defeat the point of reverse mode. The
Sturm recurrence is a product of 2×2 transfer matrices, so its adjoint is a backward sweep of the
same length as the forward one, and that is what this does.

# Why the rescaling is harmless

`det_sturm` multiplies the sequence by `scale_const`'s factor `s` whenever it would overflow or
underflow. `s` is piecewise constant in both `kr` and the parameters, so it contributes no derivative
and cancels exactly in the implicit-function ratio: `-(∂(S·D)/∂θ)/(∂(S·D)/∂kr) = -D_θ/D_kr`. The
forward sweep here records each `s` and the reverse sweep treats it as the constant it is. The
resulting `D` is the *rescaled* determinant, matching `det_sturm` bit for bit, and every derivative
carries the same `S` factor so the ratio is unaffected.
"""
function sturm_sensitivities(kr, env, props, cache)
    a = cache.a_vec
    e = cache.e_vec
    L = cache.λ_scaling
    N = sum(props.Nz_vec)

    g = get_g(kr, env, props)             # zero unless the bottom is an acoustic half-space
    ζ = bottom_row_factor(env.bottom_bc)  # ½ where the bottom is a mesh point, 1 for a vacuum bottom
    # `g` belongs in the promotion: a parameter that reaches `D` only through the half-space (`ρb`, say)
    # makes `g` a `Dual` while the cache stays `Float64`.
    T = promote_type(typeof(kr), eltype(a), eltype(e), eltype(L), typeof(g))

    # --- Forward sweep -------------------------------------------------------------------------
    # State at the start of step k is `v_k = (p0, p1)`; the step is `v_{k+1} = s_k * M_k * v_k` with
    # `M_k = [0 1; -e_k^2  (λ_k - α_k)]`. Record `v_k` and `s_k` for the reverse sweep.
    P0 = Vector{T}(undef, N)
    P1 = Vector{T}(undef, N)
    S = Vector{T}(undef, N)
    p0 = zero(T)
    p1 = one(T)
    D = zero(T)
    for k in 1:N
        P0[k] = p0
        P1[k] = p1
        # The last mesh point carries the bottom boundary condition, exactly as in `det_sturm`:
        # `α = ζ * a[N] - g` instead of `α = a[k]`.
        α = k == N ? ζ * a[k] - g : a[k]
        p2 = (kr^2 * L[k] - α) * p1 - e[k]^2 * p0
        s = scale_const(p1, p2)
        S[k] = s
        p1 *= s
        p2 *= s
        p0 = p1
        p1 = p2
        D = p2
    end

    # --- Reverse sweep -------------------------------------------------------------------------
    # `(w0, w1) = ∂D/∂v_k`. `D` is the second component of `v_{N+1}`, so the sweep starts at (0, 1).
    da = zeros(T, N)
    de = zeros(T, N)
    dλ = zeros(T, N)
    dg = zero(T)
    dkr = zero(T)
    w0 = zero(T)
    w1 = one(T)
    for k in N:-1:1
        b = w1 * S[k]  # multiplier on everything inside the `p2` expression at step k
        α = k == N ? ζ * a[k] - g : a[k]
        dα = k == N ? T(ζ) : one(T)  # ∂α/∂a[k]

        da[k] = -b * dα * P1[k]
        k == N && (dg += b * P1[k])   # α = 0.5a - g, so ∂/∂g flips sign relative to ∂/∂a
        dλ[k] = b * kr^2 * P1[k]
        de[k] = -2 * b * e[k] * P0[k]
        dkr += 2 * b * kr * L[k] * P1[k]

        w0, w1 = -b * e[k]^2, w0 * S[k] + b * (kr^2 * L[k] - α)
    end

    # --- The `g` path --------------------------------------------------------------------------
    h = half_space_sensitivities(dg, kr, env, props)

    return (D=D, dkr=dkr + h.dkr, da=da, de=de, dλ=dλ, dcb=h.dcb, dρb=h.dρb, dfreq=h.dfreq, dαb=h.dαb)
end

"""
    half_space_sensitivities(dg, kr, env, props)

Chain a cotangent `dg` on the bottom half-space term [`get_g`](@ref) back onto the four parameters it
is built from, returning a `NamedTuple` `(dkr, dcb, dρb, dfreq, dαb)`.

`g = Re(γ̃)/ρb` with `γ̃² = kr² - (2π·freq/cb)²/(1 + iδ)²` (see [`halfspace_gamma2`](@ref)) is a few
scalar expressions, so both rules in this file state its derivatives rather than differentiating it; `test/reverse_ad_tests.jl` checks them against
ForwardDiff. A rigid or vacuum bottom has no half-space and `g ≡ 0`, so every sensitivity is zero.
"""
half_space_sensitivities(dg, kr, env, props) = half_space_sensitivities(env.bottom_bc, dg, kr, env, props)

function half_space_sensitivities(::BoundaryCondition, dg, kr, env, props)
    return (dkr=zero(dg), dcb=zero(dg), dρb=zero(dg), dfreq=zero(dg), dαb=zero(dg))
end

function half_space_sensitivities(::AcousticHalfspace, dg, kr, env, props)
    # g = Re(γ̃)/ρb with γ̃² = kr² - s̃ and s̃ = q²/(1 + iδ)², q = ω/cb. So ∂γ̃/∂θ = -(∂s̃/∂θ)/(2γ̃),
    # and s̃ depends on `cb` and `freq` through both q and δ, on `αb` through δ alone.
    lt = halfspace_loss_tangent(env.αb, env.cb, props.freq, env.atten_units)
    w = complex(one(lt.δ), lt.δ)
    s = (2pi * props.freq / env.cb)^2 / w^2
    γ = sqrt(complex(kr^2) - s)
    ds_dδ = -2im * s / w
    dγ(ds) = real(-ds / (2γ)) / env.ρb
    return (
        dkr=dg * real(kr / γ) / env.ρb,
        dcb=dg * dγ(-2s / env.cb + ds_dδ * lt.dcb),
        dρb=(-dg * real(γ) / env.ρb^2),
        dfreq=dg * dγ(2s / props.freq + ds_dδ * lt.dfreq),
        dαb=dg * dγ(ds_dδ * lt.dαb),
    )
end

"""
    sturm_and_slope(kr, env, props, cache) -> (D, dD_dkr)

The rescaled Sturm determinant `D` at `kr`, as [`det_sturm`](@ref) computes it, together with its
derivative with respect to `kr`, both in whatever arithmetic the arguments carry.

The derivative rides along the three-term recurrence as a second sequence, so this is one pass with
no allocation. That is what the ForwardDiff rule in `ext/KrakenForwardDiffExt.jl` needs: it takes a
Newton step in `Dual` arithmetic per call. [`sturm_sensitivities`](@ref) gives the same `∂D/∂kr` but
also every other partial, from a reverse sweep over stored intermediates. The rescaling factors are
piecewise constant (see `scale_const`), so both sequences are scaled by the same factor and the
ratio `D / dD_dkr` is unaffected.
"""
# One step's rescaling for `sturm_and_slope`: the new `(p0, p1, d0, d1)` from `(p1, p2, d1, d2)`.
# It multiplies only when `scale_const` asks for a factor other than 1, which is exact either way.
@inline function rescaled_step(p1, p2, d1, d2)
    s = scale_const(p1, p2)
    s != 1 && return (p1 * s, p2 * s, d1 * s, d2 * s)
    return (p1, p2, d1, d2)
end

function sturm_and_slope(kr, env, props, cache)
    a = cache.a_vec
    e = cache.e_vec
    L = cache.λ_scaling
    N = sum(props.Nz_vec)
    g = get_g(kr, env, props)
    dg = half_space_sensitivities(one(kr), kr, env, props).dkr   # ∂g/∂kr, zero without a half-space
    ζ = bottom_row_factor(env.bottom_bc)
    T = promote_type(typeof(kr), eltype(a), eltype(e), eltype(L), typeof(g))

    kr2 = kr^2
    two_kr = 2 * kr
    p0, p1 = zero(T), one(T)
    d0, d1 = zero(T), zero(T)
    # Interior rows in one loop and the bottom row, which carries the boundary condition, after it,
    # as in `det_sturm`. The arithmetic of every step is unchanged, so the result is bit for bit the
    # same; on Munk's 6250-point mesh this took a call from 38.3 to 21.9 µs.
    @inbounds for k in 1:(N - 1)
        c = kr2 * L[k] - a[k]
        p2 = c * p1 - e[k]^2 * p0
        d2 = (two_kr * L[k]) * p1 + c * d1 - e[k]^2 * d0
        p0, p1, d0, d1 = rescaled_step(p1, p2, d1, d2)
    end
    @inbounds begin
        c = kr2 * L[N] - (ζ * a[N] - g)
        p2 = c * p1 - e[N]^2 * p0
        d2 = (two_kr * L[N] - (-dg)) * p1 + c * d1 - e[N]^2 * d0
    end
    _, p1, _, d1 = rescaled_step(p1, p2, d1, d2)
    return p1, d1
end

"""
    implicit_root(kr, env, props, cache)

The converged wavenumber `kr` from [`solve_for_kr`](@ref), with its derivatives taken from the implicit
function theorem rather than from the bracketing solver's iterations.

For plain numbers this returns `kr` unchanged. The method that does the work is in
`ext/KrakenForwardDiffExt.jl`, for problems that carry ForwardDiff `Dual`s anywhere `det_sturm` reads
them: the cache, `cb`, `ρb` or `freq`. Without it, a `Dual` wavenumber's partials are whatever the
bracketing solver's last step left there. With `ITP()`, the default before 0.5, that step was a
secant across a bracket a few ulps wide, and it was up to 1.6% off in group speed (plan task 6.11).
"""
implicit_root(kr, env, props, cache) = implicit_root(root_numtype(kr, env, props, cache), kr, env, props, cache)
implicit_root(::Type, kr, env, props, cache) = kr

# Every number `det_sturm` reads, so an extension can dispatch on whether any of them is a `Dual`.
function root_numtype(kr, env, props, cache)
    return promote_type(
        typeof(kr),
        eltype(cache.a_vec),
        eltype(cache.e_vec),
        eltype(cache.λ_scaling),
        typeof(env.cb),
        typeof(env.ρb),
        typeof(props.freq),
    )
end

"""
    rrule(::typeof(solve_for_kr), span, env, props, cache; method, kwargs...)

Reverse-mode rule for a single converged wavenumber, by the implicit function theorem.

The root `kr*` satisfies `D(kr*, θ) = 0`, where `D` is the Sturm determinant and `θ` is everything
the discretized problem depends on. Differentiating that identity gives

    ∂kr*/∂θ = -D_θ / D_kr

with both partials evaluated at the converged root, so the rule never looks inside the bracketing
solver, and its cost is one extra pass over the mesh rather than a tape of the iteration.

`θ` reaches `D` by two routes and the rule emits a cotangent for each:

  * through `cache.a_vec`, `.e_vec`, `.λ_scaling`, which is where the sound-speed profile, the
    density profile, and the mesh spacing enter. The AD backend carries these on through
    [`finite_difference_coefficients`](@ref), which is on the differentiable seam so that this
    hand-off works.
  * through `env.cb`, `env.ρb`, `env.αb`, and `props.freq`, which enter directly via [`get_g`](@ref)'s
    half-space term and never pass through the cache.

`span` gets a `ZeroTangent`: it selects *which* root is found, not where that root sits.
"""
# `mode_energy(ψ, w) = Σ wᵢ ψᵢ²` is a loop, so Zygote, which would trace it element by element, gets
# its derivative here: ∂/∂ψ = 2 w .* ψ and ∂/∂w = ψ.^2. ForwardDiff and Mooncake differentiate the loop.
function ChainRulesCore.rrule(::typeof(mode_energy), ψ::AbstractVector{<:Real}, w::AbstractVector{<:Real})
    E = mode_energy(ψ, w)
    function mode_energy_pullback(ΔE)
        Δ = unthunk(ΔE)
        return (NoTangent(), @thunk(2 .* Δ .* w .* ψ), @thunk(Δ .* abs2.(ψ)))
    end
    return E, mode_energy_pullback
end

function ChainRulesCore.rrule(::typeof(solve_for_kr), span, env, props, cache; method=SafeguardedNewton(), kwargs...)
    kr = solve_for_kr(span, env, props, cache; method=method, kwargs...)
    s = sturm_sensitivities(kr, env, props, cache)

    function solve_for_kr_pullback(Δkr)
        # ∂kr/∂θ = -D_θ / D_kr, scaled by the incoming cotangent.
        f = -unthunk(Δkr) / s.dkr
        env_tangent = Tangent{typeof(env)}(; cb=f * s.dcb, ρb=f * s.dρb, αb=f * s.dαb)
        props_tangent = Tangent{typeof(props)}(; freq=f * s.dfreq)
        cache_tangent = Tangent{typeof(cache)}(; a_vec=f .* s.da, e_vec=f .* s.de, λ_scaling=f .* s.dλ)
        return (NoTangent(), ZeroTangent(), env_tangent, props_tangent, cache_tangent)
    end

    return kr, solve_for_kr_pullback
end

"""
    shifted_matrix(kr, env, props, cache)

The finite-difference matrix at wavenumber `kr`: the same `M(kr, θ)` that
`create_finite_diff_matrix!` writes into `cache.A`, assembled here into fresh storage.

The rule below needs this matrix *after* the primal has run, and the primal restores the cache to its
unshifted state on the way out. Rebuilding costs one O(N) allocation and keeps the pullback from
mutating state it shares with the rest of the solve. A pullback runs long after the forward pass,
with no guarantee about what has touched the cache in between.
"""
function shifted_matrix(kr, env, props, cache)
    a, e, λ = cache.a_vec, cache.e_vec, cache.λ_scaling
    N = length(a)
    g = get_g(kr, env, props)
    ζ = bottom_row_factor(env.bottom_bc)
    # The last row carries the bottom boundary condition, exactly as in the primal.
    d = [k == N ? ζ * a[N] - kr^2 * λ[N] - g : a[k] - kr^2 * λ[k] for k in 1:N]
    return Tridiagonal(e[2:N], d, e[2:N])
end

"""
    rrule(::typeof(mode_eigenvector), kr, env, props, cache; reltol)

Reverse-mode rule for a mode shape, by eigenvector perturbation theory.

The primal returns the unit-2-norm eigenvector `v` of the finite-difference matrix `M(kr, θ)`
belonging to its smallest-magnitude eigenvalue `μ`, which is zero to machine precision when `kr` is
a converged wavenumber, but is treated as an ordinary simple eigenvalue here, because `kr` and `θ`
are independent arguments and nothing constrains `M` to stay singular when they are perturbed
separately. Differentiating `M v = μ v` together with `vᵀv = 1` gives

    dv = -M⁺ (I - v vᵀ) dM v

with `M⁺` the pseudo-inverse on the complement of `v`, so the pullback of a cotangent `Δv` is a
single solve against that same complement,

    ⟨Δv, dv⟩ = -⟨y, dM v⟩,    y = M⁺ (I - v vᵀ) Δv,

i.e. a cotangent `ΔM = -y vᵀ`, read off on `M`'s tridiagonal sparsity pattern and chained back onto
`cache.a_vec`, `.e_vec`, `.λ_scaling`, `kr`, and, through [`get_g`](@ref), `env.cb`, `env.ρb` and
`props.freq`. Cost is two tridiagonal solves, O(N), against the iteration's own dozens.

# The bordered solve, and why it is spelled as a projection

`y` is defined by the bordered system

    [ M   v ] [ y ]   [ Δv ]
    [ vᵀ  0 ] [ γ ] = [ 0  ]

whose matrix is nonsingular precisely because `v` spans `M`'s null space. Solving it as written would
give up the tridiagonal structure, so it is solved instead as *project, solve, project*: remove the
`v` component from the right-hand side, solve the (numerically nonsingular, since `μ ≈ 1e-13‖M‖`,
but ill-conditioned in that one direction) tridiagonal system, and remove the `v` component the
solve's roundoff amplified back into the answer. One step of iterative refinement, again inside the
complement, cleans up what the amplification costs in the remaining directions.

# What the normalization is not

`v` here is normalized in the 2-norm only. The physical energy normalization lives in
[`normalize_mode`](@ref), which is on the differentiable seam and traced by the backend; it depends on
the density profile and the mesh coordinates, and pulling it inside this rule would mean carrying an
adjoint for the density interpolant that the backend already has. The sign fix (`v[1] ≥ 0`) is
piecewise constant in the parameters and contributes nothing: the relations above hold for `-v` just
as they do for `v`.
"""
function ChainRulesCore.rrule(::typeof(mode_eigenvector), kr, env, props, cache; reltol=0.01)
    kr_new, v = mode_eigenvector(kr, env, props, cache; reltol=reltol)

    function mode_eigenvector_pullback(Δ)
        # The primal returns a 2-tuple; either component can come back as a structural zero.
        Δkr_new = unthunk(Δ[1])
        Δv = unthunk(Δ[2])
        # `kr_new` is the iteration's own refinement of `kr` — it differs from it by the shift and by
        # the residual eigenvalue estimate, both at the level of roundoff, so it carries `kr`'s
        # derivative unchanged.
        dkr = Δkr_new isa AbstractZero ? zero(kr) : Δkr_new

        if Δv isa AbstractZero
            return (NoTangent(), dkr, ZeroTangent(), ZeroTangent(), ZeroTangent())
        end

        N = length(v)
        M = shifted_matrix(kr, env, props, cache)
        F = lu(M; check=false)
        # A converged root can make `M`'s last pivot exactly zero, as 6.7 found for the primal's own
        # shift: on a rigid-over-rigid guide at a 1e-10 root tolerance, measured, the lowest mode's
        # pivot is 0.0 where its neighbours' are ~1e-18, and the solve below returns NaN. Factor
        # instead with the diagonal moved by 1e3·eps of its own size. Both solves are projected onto
        # the complement of `v`, the only direction that shift changes materially, so the cotangent
        # moves by roundoff. Every factorization that succeeded before is untouched.
        if !issuccess(F)
            δ = 1e3 * eps(real(eltype(M))) * maximum(abs, M.d)
            F = lu(Tridiagonal(M.dl, M.d .- δ, M.du))
        end
        P(u) = u .- dot(v, u) .* v          # projection onto the complement of `v`
        y = P(F \ P(Δv))
        y = P(y .+ (F \ P(Δv .- M * y)))    # one step of iterative refinement, in the complement

        # ΔM = -y vᵀ, restricted to the tridiagonal pattern. `e_vec[k+1]` sits at both (k, k+1) and
        # (k+1, k), so it collects both; `e_vec[1]` appears in the matrix nowhere.
        Δd = -y .* v
        ζ = bottom_row_factor(env.bottom_bc)
        Δa = [k == N ? ζ * Δd[N] : Δd[k] for k in 1:N]
        Δλ = (-kr^2) .* Δd
        Δe = vcat(zero(eltype(Δd)), -(y[2:N] .* v[1:(N - 1)] .+ y[1:(N - 1)] .* v[2:N]))

        # `d[N] = ζ a[N] - kr² λ[N] - g`, so `g` picks up the diagonal's cotangent with a sign flip.
        h = half_space_sensitivities(-Δd[N], kr, env, props)
        dkr += h.dkr - 2 * kr * dot(Δd, cache.λ_scaling)

        env_tangent = Tangent{typeof(env)}(; cb=h.dcb, ρb=h.dρb, αb=h.dαb)
        props_tangent = Tangent{typeof(props)}(; freq=h.dfreq)
        cache_tangent = Tangent{typeof(cache)}(; a_vec=Δa, e_vec=Δe, λ_scaling=Δλ)
        return (NoTangent(), dkr, env_tangent, props_tangent, cache_tangent)
    end

    return (kr_new, v), mode_eigenvector_pullback
end
