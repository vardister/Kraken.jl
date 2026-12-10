# Reverse-mode automatic differentiation in Kraken.jl
# =====================================================
#
# WHAT THIS SHOWS
#   How to get the gradient of a horizontal wavenumber with respect to many environment parameters
#   at once, using Zygote (reverse mode), and how to convince yourself the answer is right.
#
# HOW TO RUN IT
#   From the repository root, once per clone:
#
#       julia --project=examples -e 'using Pkg; Pkg.instantiate()'
#
#   and then:
#
#       julia --project=examples examples/reverse_ad.jl
#
#   The `examples` environment brings Zygote and ForwardDiff, which are not dependencies of the
#   package. Kraken.jl itself carries its reverse-mode rules through ChainRulesCore alone. In your
#   own project you would just `Pkg.add("Zygote")` alongside Kraken.
#
#   The file is written in `#%%` cells, so it also runs block by block in VS Code or as a notebook.
#
# WHAT WORKS TODAY
#   Reverse mode goes all the way through `kraken_jl`, the top-level entry point. The examples below
#   mostly use the lower-level path instead, because it is the one where each piece can be pointed at
#   individually — five lines, and every one of them is differentiable:
#
#       props = AcousticProblemProperties(env, freq)   # pick the depth mesh
#       cache = AcousticProblemCache(env, props)       # build the finite-difference coefficients
#       spans = bisection(env, props, cache)           # bracket each mode
#       kr    = solve_for_kr(spans[m, :], env, props, cache)   # converge mode m
#       _, ψ  = inverse_iteration(kr, env, props, cache)       # its mode shape
#
#   Section 9 uses `kraken_jl` itself. The one thing to know about the top-level gradient is that it
#   is conditional on the mesh schedule the call selected — the number of refinement levels is an
#   integer decision, so it is held fixed and the gradient is discontinuous where it changes. That is
#   the standard treatment, and `kraken_jl`'s docstring spells it out.
#
#   Forward mode (ForwardDiff) is unaffected by all of this and works everywhere too.

using Kraken
using Zygote        # reverse mode: gradient w.r.t. all inputs in one pass
using ForwardDiff   # forward mode: one pass per input — used here as a cross-check
using Printf

# Compare two gradients componentwise. The floor keeps a near-zero entry from being judged against
# its own rounding error: in these environments ∂kr/∂c0 is ~1e-4 while ∂kr/∂ρb is ~1e-7.
relerr(a, b) = maximum(abs.(a .- b) ./ max.(abs.(b), 1e-12))

# Central finite differences: nudge each input up and down and measure the change. Slow and only
# ~7 digits accurate, but it relies on no clever reasoning at all, so it is the honest referee when
# the two AD modes disagree.
function fd_gradient(f, θ; rel=1e-6)
    return map(eachindex(θ)) do i
        h = rel * max(abs(θ[i]), 1.0)
        step = [j == i ? h : zero(eltype(θ)) for j in eachindex(θ)]
        return (f(θ .+ step) - f(θ .- step)) / (2h)
    end
end

#%% ---------------------------------------------------------------------------------------------
# 1. Pekeris waveguide: one wavenumber, five parameters
# -----------------------------------------------------------------------------------------------
# The canonical two-medium case — isovelocity water over a fluid half-space.

"""Mode `mode` at `freq` Hz for a Pekeris waveguide described by `θ = [c0, cb, ρ0, ρb, depth]`."""
function pekeris_kr(θ; freq=100.0, mode=1)
    env = UnderwaterEnv(pekeris_env(; c0=θ[1], cb=θ[2], ρ0=θ[3], ρb=θ[4], depth=θ[5])...)
    props = AcousticProblemProperties(env, freq)
    cache = AcousticProblemCache(env, props)
    spans = bisection(env, props, cache)
    return solve_for_kr(spans[mode, :], env, props, cache)
end

θ_pek = [1500.0, 1600.0, 1000.0, 1500.0, 100.0]
names_pek = ["c0 (water speed)", "cb (bottom speed)", "ρ0 (water density)", "ρb (bottom density)", "depth"]

println("\n1. PEKERIS WAVEGUIDE — ∂kr₁/∂θ at 100 Hz")
println("   kr₁ = ", pekeris_kr(θ_pek))

g_rev = Zygote.gradient(pekeris_kr, θ_pek)[1]        # <- the new functionality
g_fwd = ForwardDiff.gradient(pekeris_kr, θ_pek)
g_fd = fd_gradient(pekeris_kr, θ_pek)

# How many points the depth mesh has for a given θ. Printed alongside the finite differences because
# it explains two of the rows — see the note below the table.
function mesh_points(θ; freq=100.0)
    env = UnderwaterEnv(pekeris_env(; c0=θ[1], cb=θ[2], ρ0=θ[3], ρb=θ[4], depth=θ[5])...)
    return AcousticProblemProperties(env, freq).Nz_vec[1]
end

@printf("\n   %-22s %14s %14s %14s %10s\n", "parameter", "reverse", "forward", "finite diff", "mesh ±h")
for i in eachindex(θ_pek)
    h = 1e-6 * max(abs(θ_pek[i]), 1.0)
    step = [j == i ? h : 0.0 for j in eachindex(θ_pek)]
    n_lo, n_hi = mesh_points(θ_pek .- step), mesh_points(θ_pek .+ step)
    @printf("   %-22s %14.6e %14.6e %14.6e %5d,%-4d\n", names_pek[i], g_rev[i], g_fwd[i], g_fd[i], n_lo, n_hi)
end
@printf("\n   reverse vs forward: %.2e relative\n", relerr(g_rev, g_fwd))

# Read the signs physically: a faster water column lowers kr, deeper water raises it, and the
# sensitivity to the bottom is small because mode 1 barely penetrates it.
#
# WHY THE FINITE-DIFFERENCE COLUMN IS OFF FOR `cb` AND `depth`, AND WHY THAT IS NOT A BUG
#   Look at the last column. For those two parameters the mesh gains a point (125 -> 126) somewhere
#   inside the finite-difference step, because the number of mesh points is `ceil(...)` of a
#   quantity that depends on both. The discretized wavenumber therefore has a small *jump* there,
#   and a difference quotient taken across the jump measures the jump rather than the slope.
#
#   Both AD modes report the derivative at a FIXED mesh, which is the meaningful quantity and the
#   standard treatment — but it does mean the gradient is discontinuous at the parameter values
#   where the mesh count changes. For `c0`, `ρ0` and `ρb` the mesh does not move and all three
#   columns agree to six digits.

#%% ---------------------------------------------------------------------------------------------
# 2. One sediment layer: three media, eight parameters
# -----------------------------------------------------------------------------------------------
# Water over an isovelocity sediment layer over a fluid half-space. This is the case that exercises
# the interface conditions — the finite-difference coefficients get averaged across the boundary —
# so it is the one worth checking beyond the Pekeris case.

function one_layer_kr(θ; freq=100.0, mode=1)
    c0, c1, cb, ρ0, ρ1, ρb, h0, h1 = θ
    env = UnderwaterEnv(one_layer_env(; c0=c0, c1=c1, cb=cb, ρ0=ρ0, ρ1=ρ1, ρb=ρb, h0=h0, h1=h1)...)
    props = AcousticProblemProperties(env, freq)
    cache = AcousticProblemCache(env, props)
    spans = bisection(env, props, cache)
    return solve_for_kr(spans[mode, :], env, props, cache)
end

θ_1L = [1500.0, 1550.0, 1600.0, 1000.0, 1500.0, 2000.0, 100.0, 20.0]
names_1L = [
    "c0 water",
    "c1 sediment",
    "cb half-space",
    "ρ0 water",
    "ρ1 sediment",
    "ρb half-space",
    "h0 water thickness",
    "h1 sediment thickness",
]

println("\n2. ONE SEDIMENT LAYER — ∂kr₁/∂θ at 100 Hz")
println("   kr₁ = ", one_layer_kr(θ_1L))

g_rev_1L = Zygote.gradient(one_layer_kr, θ_1L)[1]
g_fwd_1L = ForwardDiff.gradient(one_layer_kr, θ_1L)

@printf("\n   %-24s %14s %14s\n", "parameter", "reverse", "forward")
for i in eachindex(θ_1L)
    @printf("   %-24s %14.6e %14.6e\n", names_1L[i], g_rev_1L[i], g_fwd_1L[i])
end
@printf("\n   reverse vs forward: %.2e relative\n", relerr(g_rev_1L, g_fwd_1L))

#%% ---------------------------------------------------------------------------------------------
# 3. A scalar loss over every mode
# -----------------------------------------------------------------------------------------------
# Reverse mode wants a single number out. Any summary of the whole mode set works — this is the
# shape a real misfit function takes.

function modal_sum(θ; freq=100.0)
    env = UnderwaterEnv(pekeris_env(; c0=θ[1], cb=θ[2], ρ0=θ[3], ρb=θ[4], depth=θ[5])...)
    props = AcousticProblemProperties(env, freq)
    cache = AcousticProblemCache(env, props)
    spans = bisection(env, props, cache)
    return sum(solve_for_kr(spans[m, :], env, props, cache) for m in axes(spans, 1))
end

println("\n3. SUM OF ALL FIVE WAVENUMBERS — one gradient, all parameters")
g_sum = Zygote.gradient(modal_sum, θ_pek)[1]
@printf("   Σkr = %.10f\n", modal_sum(θ_pek))
@printf("   agreement with forward mode: %.2e relative\n", relerr(g_sum, ForwardDiff.gradient(modal_sum, θ_pek)))

#%% ---------------------------------------------------------------------------------------------
# 4. A whole sound-speed profile as the unknown
# -----------------------------------------------------------------------------------------------
# This is the case reverse mode exists for: the parameter is not a handful of scalars but an
# `N`-point profile, and you want the sensitivity of the wavenumbers to every point of it.
#
# Note the depth grid `z` is built OUTSIDE the differentiated function. It does not depend on the
# unknowns, and `range` is one of the few things reverse mode cannot trace (it stores its endpoints
# in an extended-precision form that has no derivative rule).

function env_from_profile(cvec, z; cb=1600.0, ρ0=1000.0, ρb=1500.0)
    N = length(cvec)
    depth = z[end]
    # Columns are [z, cp, cs, ρ, αp, αs] — the KRAKEN .env SSP record layout.
    ssp = hcat(z, cvec, zero(cvec), fill(ρ0, N), zero(cvec), zero(cvec))
    layers = [0.0 0.0 depth]
    sspHS = [
        0.0 343.0 0.0 0.00121 0.0 0.0
        depth cb 0.0 ρb 0.0 0.0
    ]
    return UnderwaterEnv(ssp, layers, sspHS)
end

function profile_sum(cvec, z; freq=100.0)
    env = env_from_profile(cvec, z)
    props = AcousticProblemProperties(env, freq)
    cache = AcousticProblemCache(env, props)
    spans = bisection(env, props, cache)
    return sum(solve_for_kr(spans[m, :], env, props, cache) for m in axes(spans, 1))
end

z_prof = collect(range(0.0, 100.0, 25))
c_prof = 1500.0 .+ 5 .* sin.(range(0, 3, 25))

println("\n4. 25-POINT SOUND-SPEED PROFILE — sensitivity of Σkr to every point")
g_prof = Zygote.gradient(c -> profile_sum(c, z_prof), c_prof)[1]
@printf(
    "   agreement with forward mode: %.2e relative\n",
    relerr(g_prof, ForwardDiff.gradient(c -> profile_sum(c, z_prof), c_prof))
)
println("   first five entries: ", round.(g_prof[1:5]; sigdigits=4))
println("   (largest near the surface, where the modes have most of their energy)")

#%% ---------------------------------------------------------------------------------------------
# 5. Cost against parameter count — the honest picture
# -----------------------------------------------------------------------------------------------
# The theory: forward mode costs one solve per parameter, so it grows linearly; reverse mode costs
# roughly one solve regardless. That is the whole reason for this milestone, and it is what the table
# below shows — forward mode's multiple of the primal climbs with N while reverse mode's sits flat at
# about 6×, so the two cross somewhere near a dozen parameters and the gap only widens after that.
#
# Getting there took one fix rather than a rewrite. Reverse mode used to be flat-ish but *high* — 7.5
# ms at N = 50 against forward mode's 1.7 — and 93% of that was Zygote tracing the two
# `DataInterpolations` constructors inside `UnderwaterEnv`, not the solver and not the rules. The
# interpolants now carry their own rules (`src/kraken_ad.jl`), so the constructors are never entered.

bench(f, n=5) = (f(); minimum(@elapsed(f()) for _ in 1:n))

println("\n5. COST vs NUMBER OF PARAMETERS (milliseconds)")
@printf("\n   %5s %10s %10s %10s %10s %10s\n", "N", "primal", "forward", "reverse", "fwd/prim", "rev/prim")
for N in (5, 10, 25, 50)
    local zN = collect(range(0.0, 100.0, N))
    local cN = 1500.0 .+ 5 .* sin.(range(0, 3, N))
    f = cc -> profile_sum(cc, zN)
    t0 = bench(() -> f(cN))
    tf = bench(() -> ForwardDiff.gradient(f, cN))
    tz = bench(() -> Zygote.gradient(f, cN))
    @printf("   %5d %10.3f %10.2f %10.2f %10.1f %10.1f\n", N, t0 * 1e3, tf * 1e3, tz * 1e3, tf / t0, tz / t0)
end
println("""
   Forward mode's column grows linearly with N, exactly as predicted; reverse mode's stays flat.""")

#%% ---------------------------------------------------------------------------------------------
# 6. Where the reverse-mode time actually goes
# -----------------------------------------------------------------------------------------------
# Worth running once so the number above is not mysterious. This breakdown is how the interpolant
# rules got written: it used to read 7.0 of 7.5 ms against "just building UnderwaterEnv", which
# pointed at the two `DataInterpolations` constructors rather than at the solver or the rules.

let
    N = 50
    z50 = collect(range(0.0, 100.0, N))
    c50 = 1500.0 .+ 5 .* sin.(range(0, 3, N))

    full = bench(() -> Zygote.gradient(cc -> profile_sum(cc, z50), c50))
    envonly = bench(() -> Zygote.gradient(cc -> sum(env_from_profile(cc, z50).c.c), c50))
    interp = bench(() -> Zygote.gradient(cc -> sum(SampledSSP(z50, cc).c), c50))

    println("\n6. WHERE THE TIME GOES (N = 50)")
    @printf("   whole gradient                       %8.3f ms\n", full * 1e3)
    @printf("   ... just building UnderwaterEnv      %8.3f ms\n", envonly * 1e3)
    @printf("   ... just one SampledSSP interpolant  %8.3f ms\n", interp * 1e3)
    @printf("   ... everything else (solve + rules)  %8.3f ms\n", (full - envonly) * 1e3)
end

#%% ---------------------------------------------------------------------------------------------
# 7. The root solver's tolerance does not move the gradient
# -----------------------------------------------------------------------------------------------
# The rule uses the implicit function theorem: it differentiates the *equation* the wavenumber
# satisfies, evaluated at the converged root, instead of differentiating the arithmetic of the root
# search. So its answer does not depend on how hard the solver worked.
#
# ForwardDiff used to differentiate the search itself and inherit its truncation error: at 250 Hz,
# mode 1, it was over 1% off, and it fell apart at the tightest tolerance. Since plan task 6.11,
# Kraken's ForwardDiff extension applies the same implicit-function derivative, so both columns
# below are constant and equal.

function kr_with_tol(θ; freq=250.0, mode=1, tol=nothing)
    env = UnderwaterEnv(pekeris_env(; c0=θ[1], cb=θ[2], ρ0=θ[3], ρb=θ[4], depth=θ[5])...)
    props = AcousticProblemProperties(env, freq)
    cache = AcousticProblemCache(env, props)
    spans = bisection(env, props, cache)
    isnothing(tol) && return solve_for_kr(spans[mode, :], env, props, cache)
    return solve_for_kr(spans[mode, :], env, props, cache; abstol=tol, reltol=tol)
end

println("\n7. TOLERANCE INDEPENDENCE (250 Hz, mode 1, ∂kr/∂cb)")
@printf("   %-12s %18s %18s\n", "solver tol", "reverse", "forward")
for tol in (nothing, 1e-10, 1e-14)
    f = θ -> kr_with_tol(θ; tol=tol)
    @printf("   %-12s %18.10e %18.10e\n", repr(tol), Zygote.gradient(f, θ_pek)[1][2], ForwardDiff.gradient(f, θ_pek)[2])
end
let f = θ -> kr_with_tol(θ)
    @printf("   %-12s %18.10e\n", "finite diff", fd_gradient(f, θ_pek)[2])
end
println("""
   Both columns are constant to ~13 digits and agree with each other, and finite differences
   agree with both.""")

#%% ---------------------------------------------------------------------------------------------
# 8. MODE SHAPES: the gradient of a functional of ψ, not just of a wavenumber
# -----------------------------------------------------------------------------------------------
# Wavenumbers are one number per mode; a mode shape is a whole depth profile, and it is what the
# pressure field is actually built from. `inverse_iteration` recovers it, and reverse mode goes
# through it via an eigenvector adjoint — a single tridiagonal solve rather than a tape of the
# iteration, so a mode-shape gradient costs about the same as a wavenumber one.
#
# The functional here is ∫ψ dz over the water column and sediment. Any scalar summary of ψ works:
# its value at a receiver depth, its energy over a depth window, a misfit against measured data.

function mode_shape_integral(θ; freq=100.0, mode=1)
    env = UnderwaterEnv(one_layer_env(; c0=θ[1], c1=θ[2], cb=θ[3], ρ0=θ[4], ρ1=θ[5], ρb=θ[6], h0=θ[7], h1=θ[8])...)
    props = AcousticProblemProperties(env, freq)
    cache = AcousticProblemCache(env, props)
    kr = solve_for_kr(bisection(env, props, cache)[mode, :], env, props, cache)
    _, ψ = inverse_iteration(kr, env, props, cache)
    return Kraken.integral_trapz(ψ, reduce(vcat, props.zn_vec))
end

println("\n8. MODE SHAPE FUNCTIONAL — ∂(∫ψ₁ dz)/∂θ, one sediment layer at 100 Hz")
let g_rev_ψ = Zygote.gradient(mode_shape_integral, θ_1L)[1], g_fwd_ψ = ForwardDiff.gradient(mode_shape_integral, θ_1L)
    @printf("   ∫ψ₁ dz = %.10f\n", mode_shape_integral(θ_1L))
    @printf("\n   %-24s %14s %14s\n", "parameter", "reverse", "forward")
    for i in eachindex(θ_1L)
        @printf("   %-24s %14.6e %14.6e\n", names_1L[i], g_rev_ψ[i], g_fwd_ψ[i])
    end
    @printf("\n   reverse vs forward: %.2e relative\n", relerr(g_rev_ψ, g_fwd_ψ))
end

#%% ---------------------------------------------------------------------------------------------
# 9. THE TOP-LEVEL SOLVE: `kraken_jl` itself
# -----------------------------------------------------------------------------------------------
# Everything above uses the five-line path so the pieces can be pointed at individually. In practice
# you call `kraken_jl`, which adds the mesh-refinement loop and the Richardson extrapolation on top,
# and reverse mode goes through that too.
#
# TWO THINGS TO KNOW ABOUT THE TOP-LEVEL GRADIENT
#   * It is conditional on the mesh schedule this call selected. How many refinement levels to run is
#     an integer decision in the parameters, so it is held fixed — which is the correct and standard
#     treatment, but it makes the gradient discontinuous at parameter values where the level count
#     changes. `dont_break=true` fixes the schedule by construction if that matters.
#   * Only the wavenumbers are extrapolated; the mode shapes come from the coarsest mesh. So a
#     mode-shape gradient here is the level-1 solve's.
#
# Note the tolerance, spelled out although it equals `kraken_jl`'s default of 1e-10. A looser one
# leaves truncation in the level-1 roots, and both AD modes then differentiate a slightly wrong root.
# This is one place where the implicit-function rule's tolerance independence does NOT save you,
# because the root it is evaluated at is itself a solver output. At 1e-6 the gradients moved by a few
# 1e-6; at 1e-10 the two modes agree to 1e-10.

function kraken_jl_sum(θ; freq=100.0)
    env = UnderwaterEnv(pekeris_env(; c0=θ[1], cb=θ[2], ρ0=θ[3], ρb=θ[4], depth=θ[5])...)
    return sum(kraken_jl(env, freq; abstol=1e-10, reltol=1e-10).kr)
end

println("\n9. TOP-LEVEL SOLVE — ∂(Σkr)/∂θ through `kraken_jl` at 100 Hz")
let g_rev = Zygote.gradient(kraken_jl_sum, θ_pek)[1], g_fwd = ForwardDiff.gradient(kraken_jl_sum, θ_pek)
    @printf("   Σkr = %.10f\n", kraken_jl_sum(θ_pek))
    @printf("\n   %-22s %14s %14s\n", "parameter", "reverse", "forward")
    for i in eachindex(θ_pek)
        @printf("   %-22s %14.6e %14.6e\n", names_pek[i], g_rev[i], g_fwd[i])
    end
    @printf("\n   reverse vs forward: %.2e relative\n", relerr(g_rev, g_fwd))
end

#%% ---------------------------------------------------------------------------------------------
# 10. A PROFILE THAT VARIES INSIDE A LAYER WHOSE THICKNESS IS A PARAMETER
# -----------------------------------------------------------------------------------------------
# Worth its own section because it was, for a while, the one thing reverse mode got *wrong* here, and
# wrong quietly. When the sound speed varies within a layer, moving that layer's boundary moves the
# interpolant's knots as well as the mesh — and `DataInterpolations`' own ChainRules rule treats an
# interpolant's knots as constants, so the term was dropped with no error raised. On this environment
# that made ∂kr₁/∂h₀ 15% low and flipped the sign of the other two thicknesses.
#
# It was caught by finite-differencing unmodified Fortran `kraken.exe` across perturbed `.env` files
# — a gradient oracle that shares no code with any of this — and it is fixed by the interpolant rules
# in `src/kraken_ad.jl`. The environments in the earlier sections never showed it, because their
# profiles are constant within each layer, which makes the missing term identically zero.

function slope_kr(θ; freq=100.0, mode=1)
    env = UnderwaterEnv(
        two_layer_slope_env(;
            c0=θ[1],
            c1_1=θ[2],
            c1_2=θ[3],
            c2_1=θ[4],
            c2_2=θ[5],
            cb=θ[6],
            ρ0=θ[7],
            ρ1=θ[8],
            ρ2=θ[9],
            ρb=θ[10],
            h0=θ[11],
            h1=θ[12],
            h2=θ[13],
        )...,
    )
    # `kraken_jl`, not the five-line path, so the Fortran column below is comparable: `kraken.exe`
    # reports the Richardson-extrapolated wavenumber, and against the single-mesh one these three
    # derivatives sit 5% and 15% away for a reason that has nothing to do with the interpolants.
    return kraken_jl(env, freq; abstol=1e-10, reltol=1e-10).kr[mode]
end

θ_slope = [1500.0, 1550.0, 1580.0, 1600.0, 1650.0, 1800.0, 1000.0, 1500.0, 1600.0, 2000.0, 100.0, 20.0, 20.0]

println("\n10. TWO SLOPED SEDIMENT LAYERS — the three layer-thickness derivatives")
let g_rev = Zygote.gradient(slope_kr, θ_slope)[1], g_fwd = ForwardDiff.gradient(slope_kr, θ_slope)
    @printf("\n   %-10s %14s %14s %14s %10s\n", "parameter", "reverse", "forward", "Fortran FD", "rev/FD-1")
    # The Fortran column is central differences of `kraken.exe`'s own Re(kᵣ), read from the `.prt`'s
    # ten printed digits — the `.mod` is single precision and cannot resolve h1/h2 at all. Steps are
    # per-parameter because the three derivatives span four orders of magnitude. Reproducing this
    # needs `AcousticsToolboxIO` from `lib/AcousticsToolboxIO/`; the numbers are quoted from a run of it, and
    # turning that into a standing test is plan task 4.7.
    for (i, name, fortran) in
        ((11, "h0", 1.6335e-5), (12, "h1", 5.3950e-7), (13, "h2", 3.1500e-9), (1, "c0 (ctrl)", -2.780073e-4))
        @printf(
            "   %-10s %14.6e %14.6e %14.6e %10.1e\n", name, g_rev[i], g_fwd[i], fortran, abs(g_rev[i] / fortran - 1)
        )
    end
    @printf("\n   reverse vs forward, all 13 parameters: %.2e relative\n", relerr(g_rev, g_fwd))
    println("""
   Before the interpolant rules, the reverse column read 1.3836e-05, -1.72e-08 and -4.80e-10 for the
   three thicknesses — 15% low and then sign-flipped — while the control row was already right. That
   is what a silently dropped term looks like: not an error, and not wrong everywhere.""")
end

println("\nDone.")
