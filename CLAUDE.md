# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## What this is

Kraken.jl is a pure-Julia reimplementation of Michael Porter's KRAKEN normal-mode model for underwater
acoustic propagation (from the Acoustics Toolbox), plus ideas from UnderwaterAcoustics.jl. It computes
horizontal wavenumbers and mode shapes for a range-independent underwater environment via a
finite-difference discretization of the depth-separated wave equation, then uses those modes to
synthesize the acoustic pressure field. It is cross-validated against unmodified Fortran KRAKEN
through `AcousticsToolboxIO`, a separate package in `lib/AcousticsToolboxIO/` (see below). There is no Fortran source, shared library, or
`Makefile` in this repo, and nothing here links against Fortran code.

## Commands

> **Never run Julia through Bash. Use the `kaimon` MCP.** This is not a preference about speed — the
> user watches the shared REPL, and a `julia -e ...` subprocess is invisible to them. It applies to
> *every* Julia invocation, with no exceptions, including the full test suite:
>
> | Instead of | Use |
> |---|---|
> | `julia --project=. -e 'using Pkg; Pkg.test()'` | `run_tests(project_path="<repo root or worktree>")` |
> | `julia -e '...'`, `julia --project=... -e '...'` | `ex(e="...", ses="<8-char key>")` |
> | `julia -e 'using JuliaFormatter; format(...)'` | `format_code(path="...")` |
> | `julia --project=... -e 'Pkg.add(...)'` | `pkg_add(packages=[...])` |
>
> No session connected for this checkout? Start one — `start_session(project_path="…")` — rather than
> falling back to Bash. In a git worktree, point it at the *worktree* path, or Revise reloads the
> wrong copy of `src/`. Env-var-prefixed runs (`KRAKEN_RUN_PERFORMANCE_TESTS=true …`) go through the
> MCP too: set them with `ex(e="ENV[\"KRAKEN_RUN_PERFORMANCE_TESTS\"] = \"true\"")` in the session
> that will run the suite. Bash stays for git, file moves, and non-Julia tooling only.
>
> The `julia ...` command lines below are the *documented invocations* — what CI runs and what a
> human types in a terminal. They are the reference for which project flag is correct; they are not
> an instruction to shell out.

Run all commands from the repo root. The package env is `Project.toml` at the root; the test env is
`test/Project.toml`, which Pkg picks up **automatically** when `Pkg.test()` is run from the *root*
environment. `test/Project.toml` deliberately has no `name`/`uuid` (that is correct for a test
environment) and the root `Project.toml` has no `[extras]`/`[targets]` — the two mechanisms are
mutually exclusive and `test/Project.toml` wins. Do **not** run `Pkg.test()` with `--project=test`:
Pkg then treats the test env as the package under test and errors with
`The Project.toml of the package being tested must have a name and a UUID entry`.

```bash
# Instantiate + run the full test suite  (note: --project=. , not --project=test)
julia --project=. -e 'using Pkg; Pkg.instantiate(); Pkg.test()'

# Include performance benchmarks (skipped by default, can be slow)
KRAKEN_RUN_PERFORMANCE_TESTS=true julia --project=. -e 'using Pkg; Pkg.test()'

# Skip named suites while iterating. The full suite is ~17 min and `reverse_ad_tests.jl` is ~700 s
# of that (68%) — Mooncake and Zygote compiling rules, not Kraken computing anything. The Fortran
# cross-validation, the obvious suspect, is only 178 s. Skipping the AD file gets you to ~5.5 min;
# skipping both gets you to ~2.5 min. Every skip prints a warning, the default is to skip nothing,
# and CI never sets it. Run it unset before pushing.
KRAKEN_SKIP_TESTS=reverse_ad_tests.jl julia --project=. -e 'using Pkg; Pkg.test()'

# Cross-validate against a local Acoustics Toolbox build instead of the AcousticsToolbox_jll
# binaries, and enable the test cases built from the toolbox's own .env files. Both optional —
# without them the suite uses the jll and skips the toolbox cases (which is the CI path).
KRAKEN_FORTRAN_BIN=~/programs/AcousticsToolboxOALIB/bin \
KRAKEN_OALIB_TESTS=~/programs/AcousticsToolboxOALIB/tests \
  julia --project=. -e 'using Pkg; Pkg.test()'

# ONE-TIME setup, REQUIRED on Julia 1.10 before the single-file invocations below. On 1.11+ the
# `[sources] Kraken = {path = ".."}` in test/Project.toml does the dev-link for you. Pkg 1.11+ also
# writes that line back whenever the test env is dev-linked, so it is committed on purpose.
# On 1.10, run it once per clone AND once per git worktree — `.gitignore`'s bare `Manifest.toml` pattern
# matches at every depth, so test/Manifest.toml is never carried into a new worktree either.
# `Kraken` is registered in General, so without this dev-link `--project=test` silently resolves
# Kraken to the RELEASED version from the registry instead of your working tree, and you test code
# you did not write. (`Pkg.test()` from the root env is immune — it always uses the local package,
# which is why the two run modes can disagree.) `test/runtests.jl` now checks this on startup and
# fails with the fix command rather than letting the suite run against the wrong package.
julia --project=test -e 'using Pkg; Pkg.develop(path="."); Pkg.instantiate()'

# Verify the link points at the working tree, not ~/.julia/packages/Kraken/...
julia --project=test -e 'using Kraken; println(pathof(Kraken))'

# Run a single TestItems-based file (environment_tests.jl, integration_tests.jl).
# `t.filename` is an ABSOLUTE path — match with `endswith`, not `==`, or the filter selects
# zero test items and reports a green "Package | 0 total". The `startswith` keeps it to this
# checkout: the walk also finds every worktree's copy under .claude/worktrees/.
julia --project=test -e 'using TestItemRunner; @run_package_tests filter=t->startswith(t.filename, joinpath(pwd(), "test", "")) && endswith(t.filename, "environment_tests.jl")'

# Run a single @testset-based file (numerical_methods_tests.jl, automatic_differentiation_tests.jl)
julia --project=test -e 'using Kraken; include("test/numerical_methods_tests.jl")'

# Format (JuliaFormatter, config in .JuliaFormatter.toml: indent=4, style=blue, margin=120).
# Formats in place AND reports — this is both the fix command and exactly what CI runs, so run it
# before pushing. Do NOT use `format(".")`: JuliaFormatter ignores .gitignore and descends into
# .git/, where this repo has branch refs whose names end in `.jl`.
julia .github/format_check.jl

# Build the docs. CI builds them too, so this must stay green.
julia --project=docs -e 'using Pkg; Pkg.develop([PackageSpec(path="."), PackageSpec(path="lib/AcousticsToolboxIO")]); Pkg.instantiate()'   # one-time
julia --project=docs docs/make.jl
```

**Julia 1.10 is the declared lower bound and it is real** — CI runs the suite on it. Two things bite:
`@views x[1:(end-1)] .-= y` (an updating broadcast under `@views`) is a *syntax error* on 1.10, so
write `@views x[1:(end-1)] .= x[1:(end-1)] .- y` instead. Verify locally with
`juliaup add 1.10 && julia +1.10 --startup-file=no --project=. -e 'using Pkg; Pkg.test()'` — note
`--startup-file=no`, or the user's `startup.jl` fails on a missing Revise in that depot.

Test files fall into three categories (see `test/README.md` for the up-to-date table):
- **TestItems** files (`environment_tests.jl`, `integration_tests.jl`) — use `@testitem`, run via `@run_package_tests` in `runtests.jl`.
- **Test** files (`numerical_methods_tests.jl`, `automatic_differentiation_tests.jl`, `fortran_reference_tests.jl`, `readme_tests.jl`, `performance_tests.jl`) — plain `@testset`, `include`d from `runtests.jl`. `readme_tests.jl` runs every ```` ```julia ```` block of `README.md`, so a README example that needs a package the test env lacks (Makie) belongs in prose.
- **Manual scripts** (`timings_vs_fortran.jl` needs DrWatson) — not wired into `runtests.jl`, run by hand.

`examples/` has its own environment (`examples/Project.toml`, Kraken via `[sources]`, so Julia 1.11+)
and a CI job that runs every script in it; the scripts assert their own results.

**Anything added to `test/` must be declared in `test/Project.toml`, stdlibs included.**
`--project=test` resolves against a manifest that already contains every stdlib indirectly, so
`using LinearAlgebra` succeeds there even when it was never declared; `Pkg.test()` builds from the
declared dependencies only and fails. A green single-file run proves less than it looks like it does
— run the full `Pkg.test()` before pushing.

### Fortran cross-validation (`lib/AcousticsToolboxIO/`)

`AcousticsToolboxIO` is its own package (`lib/AcousticsToolboxIO/Project.toml`, unregistered). It
depends on Kraken; Kraken does not depend on it, so it is not in `src/` and nothing in the package
loads it. It was `test/reference/KrakenReference.jl` until 2026-11; the function names did not
change.

How it gets loaded, and why the two paths differ:

- **Tests**: `test/fortran_reference_tests.jl` pushes `lib/AcousticsToolboxIO` onto `LOAD_PATH` and
  calls `using AcousticsToolboxIO`. It is *not* in `test/Project.toml`: that would need
  `[sources]`, which Julia 1.10 ignores, and 1.10 then fails to resolve an unregistered package. On
  `LOAD_PATH` its dependencies resolve from the test environment, so **a dependency added to
  `lib/AcousticsToolboxIO/Project.toml` must also be added to `test/Project.toml`**, or `Pkg.test()`
  fails to load it.
- **Docs**: `docs/Project.toml` declares it with `[sources]`, which is fine because the docs build
  runs on Julia 1.11+.
- **On its own**: `julia --project=lib/AcousticsToolboxIO`; its `[sources]` points `Kraken` at this
  checkout (1.11+).

`src/AcousticsToolboxIO.jl` holds binary resolution and `include`s, in order:

| File | Provides |
|---|---|
| `env_writer.jl` | `write_env_file` / `env_file_string` — an `UnderwaterEnv` → KRAKEN `.env` |
| `mod_reader.jl` | `read_mod_file` (binary `.mod`), `read_grp` (the `.prt` Group Speed table), `has_group_speeds` |
| `env_reader.jl` | `read_env_file` — `.env` → `UnderwaterEnv`; `categorize_env_tree` for bulk feature triage |
| `flp_writer.jl` | `write_flp_file` / `flp_file_string`, the `field.exe` input |
| `shd_reader.jl` | `read_shd_file`, the `field.exe` output |
| `runner.jl` | `run_fortran_kraken`, `run_fortran_field`: write, invoke, read back; raises `FortranKrakenError` |
| `compare.jl` | `compare_with_fortran`, `compare_field_with_fortran`: run both solvers and report the differences |

Binaries come from `AcousticsToolbox_jll` (no Fortran toolchain needed, including in CI). Two env
vars: `KRAKEN_FORTRAN_BIN` points at a directory containing `kraken.exe` to use a local Acoustics
Toolbox build instead; `KRAKEN_OALIB_TESTS` points at a toolbox `tests/` tree to enable the cases
built from its `.env` files (those files are GPL-3 and this package is MIT, so they are read in place,
never vendored). Both are optional — everything is gated on `AcousticsToolboxIO.fortran_available()` and
skips with a message rather than erroring.

Things that will bite you here, all established by running the code and recorded in
`test/README.md` and the plan's Architecture Decisions:

- **`kraken.exe` exits 0 even on a fatal error.** Scan the generated `.prt` for `ERROR`; never trust
  the exit code.
- **`AcousticsToolbox_jll` v2025.9's `kraken.exe` does not compute group speeds.** Its wavenumbers and
  mode shapes are correct; only `VG` is lost, and `krakenc.exe` is unaffected. macOS prints `0.00000`;
  Linux prints uninitialised memory, which can look plausible (Munk mode 199: 1500.15 m/s against a
  true 1452.6) and passes `has_group_speeds`. Take group speeds from `complex=true`, always, never
  from a `kraken.exe` column that merely looks filled in. This kept Linux CI red from 2026-08-09 to
  2026-10-13 while macOS passed.
- **Neither output file dominates on precision.** The `.mod` is single precision throughout; the
  `.prt` prints `Re(kᵣ)` with 10 digits but `alpha` with 2. Wavenumber comparisons want the `.prt`,
  attenuation work wants the `.mod`.
- **The `.prt` group-speed table is subsampled** (`DO mode = 1, M, MAX(1, M/30)`), so `read_grp`
  returns mode indices, not just values.
- **Generated `.env` option letters follow the environment, not a fixed string.** The writer fills
  `TopOpt(1:3)` from `env.c.mode`, `env.top_bc` and `env.atten_units`, and `BotOpt` from
  `env.bottom_bc`; a `V`/`R` bottom gets `CHIGH = 1e7`. The reader reads a declared `'S'` over
  two-point or isovelocity media as `:c_linear`, because Kraken.jl's spline is whole-column and KRAKEN's
  is per medium — so `Pekeris_AV.env` writes back as `'C'` and still solves the same problem.
- **`.env` densities are g/cm³; Kraken.jl's are kg/m³.** The writer and reader convert.

The old `fortran_interface_tests.jl` and its `KRAKEN_RUN_FORTRAN_TESTS` switch were deleted in plan
task 1.4 (they called an `EnvKRAKEN` API that exists nowhere) and are fully replaced by the above.

**KrakenFortran.jl is a separate, optional package and Kraken.jl does not depend on it.** It offers
an *in-process* `ccall` path to Fortran KRAKEN, which is genuinely faster for broadband sweeps. It is
deliberately not the correctness oracle: its sources are a MEX-adapted fork of an older KRAKEN, so
validating against it would prove nothing about agreement with upstream. Do not add it as a
dependency or reference it from the test harness.

## Architecture

`src/Kraken.jl` is the module entry point and `include`s six files, in dependency order:

```julia
include("kraken_core.jl")                  # main FD solver — most work happens here
include("kraken_ad.jl")                    # reverse-mode rules for the differentiable seam
include("kraken_pekeris.jl")               # closed-form Pekeris (2-layer) analytic model
include("kraken_field.jl")                 # pressure field and transmission loss from the modes
include("kraken_standard_environments.jl") # canned test environments (pekeris_env, one_layer_env, munk_env, ...)
include("kraken_plotting.jl")              # plotting stubs + their docstrings; bodies in ext/KrakenMakieExt.jl
```

`src/` contains exactly the files `Kraken.jl` includes, and nothing else. The `dev/` directory is
gone: plan task 7.1 promoted `dev/kraken_broadband.jl` into `src/kraken_field.jl` with a real API
(`acoustic_field`, `transmission_loss`, `mode_amplitudes`), so there is no longer a staged script to
`include(...)` by hand. It needed no new dependencies — the interpolation is a dozen lines of linear
weights rather than a `DataInterpolations` object, which is both what Fortran `field.exe` does and
one less thing for Milestone 7's reverse-mode work to trip over.

Plotting lives in **`ext/KrakenMakieExt.jl`**, a package extension triggered by `Makie` (a
`[weakdeps]` entry, so it costs nothing unless you ask for it). `using CairoMakie` or `using GLMakie`
both pull in Makie and activate it. The exported names (`plot_modes`, `plot_ssp`/`plot_ssp!`,
`plot_tl`/`plot_tl!`, `plot_tl_range`/`plot_tl_range!`, `plot_dispersion`, `plot_arrivals`) are stubs
in `src/kraken_plotting.jl`, and **the docstrings live there, not on the extension's methods** — a
docstring in the extension attaches to the same binding and gets listed twice once a backend loads.
Without a backend the stubs raise an actionable error; with one loaded but no matching method they
raise a plain `MethodError`. The `!` variants draw into an existing axis from plain arrays, which is
how the docs draw `field.exe` output with the same styling. **Revise does not track the extension** —
restart the session after editing it. The test suite does not load Makie; the docs build (which
depends on CairoMakie and draws every figure through these functions) is what exercises them. The old
`src/kraken_plots.jl` is gone — it took the `Dict` returned by the removed Fortran `kraken` function,
not a `NormalModeSolution`, so it could not have run against the current API.

### Solve pipeline (`kraken_core.jl`)

1. **Environment**: `UnderwaterEnv` wraps a `SampledSSP` (sound-speed profile) and `SampledDensity`
   profile plus bottom half-space properties (`cb`, `ρb`) and layer depths. Built from KRAKEN-file-style
   `ssp`/`layers`/`sspHS` matrices (see `kraken_standard_environments.jl` for the matrix layout) via
   `UnderwaterEnv(ssp, layers, sspHS)`.
2. **Discretization**: `AcousticProblemProperties(env, freq)` picks a per-layer mesh (`Nz_vec`, `Δz_vec`,
   `zn_vec`) sized to ~20 points per wavelength at the fastest bottom sound speed.
3. **Cache**: `AcousticProblemCache(env, props)` builds the finite-difference tridiagonal system
   (`a_vec`/`e_vec`/`A::Tridiagonal`) that root-finding and inverse iteration reuse and mutate in place.
4. **Root finding**: `det_sturm` evaluates the Sturm sequence (mode-counting determinant) for a trial
   wavenumber `kr`. `bisection` uses Sturm sequence mode counts to bracket each mode's wavenumber, then
   `find_kr`/`solve_for_kr` refine each bracket via NonlinearSolve.jl's `ITP()` (bracketing solver on
   `IntervalNonlinearProblem`).
5. **Mode shapes**: `inverse_iteration` recovers the eigenvector (mode shape) for each converged `kr`
   by inverse-iterating the cached tridiagonal system, then normalizes it against the water column +
   bottom half-space energy.
6. **Convergence**: `kraken_jl(env, freq)` is the top-level entry point — it repeats steps 2-5 across
   successively finer meshes and Richardson-extrapolates (`richard_extrap`) the wavenumbers-squared
   across mesh levels until convergence (or `n_meshes` is exhausted), returning a `NormalModeSolution`
   (`kr`, `modes`, `env`, `props`).

`kraken_pekeris.jl` is a separate, independent solve path: for the 2-layer Pekeris waveguide it solves
the transcendental dispersion relation directly (`find_kr(::PekerisUnderwaterEnv, freq)` via bracketing
+ `Roots.jl`) rather than going through the finite-difference/Sturm-sequence machinery — useful as a
ground truth / cross-check for the general FD solver.

### Automatic differentiation

The solver is written to support `ForwardDiff.jl` differentiation straight through (`find_kr` →
`kraken_jl`), e.g. to get group speeds as `dω/dkr` (see README "Calculating group speeds"). Keep new
numerical code AD-friendly (avoid non-differentiable branching on Dual numbers, prefer `NaNMath`-style
functions already used in `kraken_core.jl`/`kraken_pekeris.jl` for `sqrt`/`tan` etc. to avoid
domain errors under AD perturbation).

### Environment construction

`kraken_standard_environments.jl` mirrors the Acoustics-Toolbox `.env`-file structure: `ssp` is an
`[depth, cp, cs, ρ, αp, αs]` matrix, `layers` marks per-layer depth boundaries, and `sspHS` gives the
surface/bottom half-space properties — this is the shape `UnderwaterEnv`/`UnderwaterEnvFORTRAN`
constructors expect. New standard-environment helpers should follow the same matrix shape so they work
with both the Julia and Fortran-interface code paths.
