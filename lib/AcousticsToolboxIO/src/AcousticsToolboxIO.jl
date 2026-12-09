"""
    AcousticsToolboxIO

Reads and writes Acoustics Toolbox files for Kraken.jl environments, and runs **unmodified**
Fortran KRAKEN and `field.exe` on them so Kraken.jl's results can be checked against the originals.

| File | Direction |
|---|---|
| `.env` | [`write_env_file`](@ref) and [`read_env_file`](@ref), to and from an `UnderwaterEnv` |
| `.flp` | [`write_flp_file`](@ref) |
| `.mod` | [`read_mod_file`](@ref) |
| `.prt` | [`read_grp`](@ref), the group-speed table |
| `.shd` | [`read_shd_file`](@ref) |

[`run_fortran_kraken`](@ref) and [`run_fortran_field`](@ref) write the inputs, run the binary and
read the outputs back. [`compare_with_fortran`](@ref) and [`compare_field_with_fortran`](@ref) also
solve the same case with Kraken.jl and report the differences.

The package lives in `lib/AcousticsToolboxIO/` of the Kraken.jl repository and is not registered.
Kraken.jl's test suite and docs build load it from there. It is not a dependency of `Kraken` itself.

Binaries come from [`AcousticsToolbox_jll`](https://github.com/JuliaBinaryWrappers/AcousticsToolbox_jll.jl),
which ships prebuilt `kraken.exe`, `krakenc.exe` and `field.exe` for macOS, Linux and Windows, so
CI needs no Fortran toolchain. Set `KRAKEN_FORTRAN_BIN` to a directory containing `kraken.exe` to
use a local Acoustics Toolbox build instead.

```julia
using Kraken, AcousticsToolboxIO
AcousticsToolboxIO.fortran_available()   # true if a binary resolved; false means callers skip
AcousticsToolboxIO.describe()            # which binary resolved, and from where
dir = mktempdir()
write_env_file(joinpath(dir, "case"), UnderwaterEnv(pekeris_env()...), 100.0)   # writes case.env
```
"""
module AcousticsToolboxIO

using AcousticsToolbox_jll

export fortran_available,
    write_env_file,
    read_env_file,
    read_mod_file,
    read_grp,
    run_fortran_kraken,
    compare_with_fortran,
    write_flp_file,
    read_shd_file,
    run_fortran_field,
    compare_field_with_fortran

"""
Name of the environment variable that overrides the jll binaries with a local Acoustics Toolbox
build. Should point at a *directory* containing `kraken.exe`, e.g.
`/Users/you/programs/AcousticsToolboxOALIB/bin`.
"""
const BIN_ENV_VAR = "KRAKEN_FORTRAN_BIN"

# Both binaries are named `.exe` on every platform — that is the Acoustics Toolbox convention, not a
# Windows-ism, and the jll artifact follows it on macOS and Linux too.
_exe_name(complex::Bool) = complex ? "krakenc.exe" : "kraken.exe"

"""
    override_dir() -> Union{String,Nothing}

Directory named by `KRAKEN_FORTRAN_BIN`, or `nothing` when the variable is unset or empty.
Does not check that the directory exists — [`binary_source`](@ref) does that.
"""
function override_dir()
    dir = get(ENV, BIN_ENV_VAR, "")
    return isempty(dir) ? nothing : dir
end

"""
    jll_path(; complex=false) -> Union{String,Nothing}

Path to the jll's `kraken.exe` (or `krakenc.exe`), or `nothing` if the jll did not build for this
platform. Wrapped in a `try` because a jll that failed to build still loads — it just has no
products, and touching them throws.
"""
function jll_path(; complex::Bool=false)
    try
        AcousticsToolbox_jll.is_available() || return nothing
        path = complex ? AcousticsToolbox_jll.krakenc_path : AcousticsToolbox_jll.kraken_path
        return isfile(path) ? path : nothing
    catch
        return nothing
    end
end

"""
    binary_source(; complex=false) -> Symbol

Where the reference binary would come from: `:override` (`KRAKEN_FORTRAN_BIN`), `:jll`, or `:none`.

The override wins when it resolves, so pointing `KRAKEN_FORTRAN_BIN` at a local build is enough to
switch the whole suite over. A set-but-unusable override falls back to the jll rather than failing:
the point of the variable is to *prefer* a local build, not to make the suite fragile.
"""
function binary_source(; complex::Bool=false)
    dir = override_dir()
    if dir !== nothing && isfile(joinpath(dir, _exe_name(complex)))
        return :override
    end
    return jll_path(; complex=complex) === nothing ? :none : :jll
end

"""
    binary_path(; complex=false) -> String

Absolute path to the resolved `kraken.exe`/`krakenc.exe`. Throws if neither source resolves — call
[`fortran_available`](@ref) first if you want to skip instead.
"""
function binary_path(; complex::Bool=false)
    source = binary_source(; complex=complex)
    if source === :override
        return abspath(joinpath(override_dir()::String, _exe_name(complex)))
    elseif source === :jll
        return jll_path(; complex=complex)::String
    end
    dir = override_dir()
    hint = if dir === nothing
        "AcousticsToolbox_jll has no binaries for this platform, and $BIN_ENV_VAR is not set."
    else
        "$BIN_ENV_VAR is set to $(repr(dir)), which contains no $(_exe_name(complex)), and " *
        "AcousticsToolbox_jll has no binaries for this platform."
    end
    return error("No Fortran $(_exe_name(complex)) available. " * hint)
end

"""
    kraken_cmd(; complex=false) -> Cmd

A runnable command for the reference binary, taking the `.env` file root as its single argument.

For the jll this is the generated wrapper rather than a bare path, so the environment the binary
needs (library search paths, `PATH`) is set up for it.
"""
function kraken_cmd(; complex::Bool=false)
    source = binary_source(; complex=complex)
    if source === :override
        return Cmd([binary_path(; complex=complex)])
    elseif source === :jll
        return complex ? AcousticsToolbox_jll.krakenc() : AcousticsToolbox_jll.kraken()
    end
    return binary_path(; complex=complex)  # throws with the descriptive message
end

"""
    fortran_available(; complex=false) -> Bool

Whether a reference binary can be resolved. The cross-validation tests gate on this so a platform
without binaries skips with a message instead of erroring.
"""
fortran_available(; complex::Bool=false) = binary_source(; complex=complex) !== :none

# `field.exe` is a separate program from `kraken.exe`, shipped by the same jll and overridable by
# the same environment variable. It resolves independently because a local toolbox build could
# plausibly have one and not the other.
_field_exe_name() = "field.exe"

function field_jll_path()
    try
        AcousticsToolbox_jll.is_available() || return nothing
        path = AcousticsToolbox_jll.field_path
        return isfile(path) ? path : nothing
    catch
        return nothing
    end
end

function field_source()
    dir = override_dir()
    if dir !== nothing && isfile(joinpath(dir, _field_exe_name()))
        return :override
    end
    return field_jll_path() === nothing ? :none : :jll
end

"""
    field_cmd() -> Cmd

A runnable command for `field.exe`, taking the file root as its single argument.
"""
function field_cmd()
    source = field_source()
    if source === :override
        return Cmd([abspath(joinpath(override_dir()::String, _field_exe_name()))])
    elseif source === :jll
        return AcousticsToolbox_jll.field()
    end
    return error(
        "No Fortran field.exe available. AcousticsToolbox_jll has no binaries for this platform, " *
        "and $BIN_ENV_VAR " *
        (override_dir() === nothing ? "is not set." : "names no field.exe."),
    )
end

"""
    field_available() -> Bool

Whether `field.exe` can be resolved. The field cross-validation tests gate on this *and* on
[`fortran_available`](@ref), since they need both binaries.
"""
field_available() = field_source() !== :none

_resolve_field_cmd(bindir) = bindir === nothing ? field_cmd() : _local_field_cmd(bindir)

function _local_field_cmd(bindir)
    exe = joinpath(String(bindir), _field_exe_name())
    isfile(exe) || error("No $(_field_exe_name()) in $bindir")
    return Cmd([abspath(exe)])
end

"""
    describe() -> String

One-line summary of which binaries resolved, for test output and for debugging a machine where
the wrong binary is being picked up.
"""
function describe()
    parts = String[]
    for (label, complex) in (("kraken", false), ("krakenc", true))
        source = binary_source(; complex=complex)
        if source === :none
            push!(parts, "$label: unavailable")
        else
            push!(parts, "$label: $(binary_path(; complex=complex)) [$source]")
        end
    end
    return join(parts, ", ")
end

include("env_writer.jl")
include("mod_reader.jl")
include("env_reader.jl")
# The field harness (plan task 7.4). `flp_writer.jl` reuses `_write_vector` from `env_writer.jl`,
# so it has to come after it; `runner.jl` uses both it and the `.shd` reader.
include("flp_writer.jl")
include("shd_reader.jl")
include("runner.jl")
include("compare.jl")

end # module
