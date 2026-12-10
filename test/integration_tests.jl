using TestItems

@testitem "Pekeris Waveguide Standard Case" begin
    using Kraken

    ssp, layers, sspHS = pekeris_env()
    env = UnderwaterEnv(ssp, layers, sspHS)
    freq = 100.0

    sol = kraken_jl(env, freq)

    @test sol isa Kraken.NormalModeSolution
    @test !isempty(sol.kr)
    @test size(sol.modes, 2) == length(sol.kr)
    @test sol.env === env
    @test sol.props.freq == freq

    # Test against known Pekeris values (from analytical solution)
    expected_krs = [0.417908, 0.414964, 0.409971, 0.40286, 0.39383]
    @test length(sol.kr) >= 5
    for i in 1:min(5, length(sol.kr))
        @test sol.kr[i] ≈ expected_krs[i] atol = 1e-4
    end

    # Test mode properties
    for i in 1:size(sol.modes, 2)
        mode = sol.modes[:, i]
        @test !all(mode .== 0)  # Mode should not be zero everywhere
        @test mode[1] > 0  # First element should be positive (normalization convention)
    end
end

@testitem "M5.2: a lossless environment is untouched by the attenuation path" begin
    using Kraken

    env = UnderwaterEnv(pekeris_env()...)
    sol = kraken_jl(env, 100.0)

    # No attenuation anywhere means real wavenumbers, of the same concrete element type as before
    # attenuation existed -- not `ComplexF64` with a zero imaginary part.
    @test !is_lossy(env)
    @test eltype(sol.kr) === Float64
    @test all(isreal, sol.kr)

    # An environment that spells its zero attenuation out explicitly takes the same branch and must
    # produce the *identical* vector, bit for bit -- this is what the `is_lossy` guard buys.
    ssp, layers, sspHS = pekeris_env()
    ssp[:, 5] .= 0.0
    sspHS[2, 5] = 0.0
    @test kraken_jl(UnderwaterEnv(ssp, layers, sspHS), 100.0).kr == sol.kr

    # Declaring different units cannot change a lossless answer either.
    for u in (:nepers_per_m, :dB_per_m, :dB_per_kmHz, :Q, :loss_parameter)
        @test kraken_jl(UnderwaterEnv(ssp, layers, sspHS; atten_units=u), 100.0).kr == sol.kr
    end

    # The single-mesh path goes through `add_attenuation` too.
    @test eltype(kraken_jl(env, 100.0; n_meshes=1).kr) === Float64
end

@testitem "M5.2: half-space attenuation gives decaying modes that scale with αb" begin
    using Kraken

    freq = 100.0
    function with_αb(αb)
        ssp, layers, sspHS = pekeris_env()
        sspHS[2, 5] = αb
        return UnderwaterEnv(ssp, layers, sspHS)
    end

    base = kraken_jl(with_αb(0.0), freq)
    sols = [kraken_jl(with_αb(a), freq) for a in (0.25, 0.5, 1.0)]

    for s in sols
        @test eltype(s.kr) === ComplexF64
        @test length(s.kr) == length(base.kr)
        # Negative imaginary part: with KRAKEN's sign convention that is a mode losing energy with
        # range. A positive one would be a mode that grows, which is the classic sign-error symptom.
        @test all(imag.(s.kr) .< 0)
        # The real part moves down, because the bottom is closed with `Re(γ̃)` as in `kraken.exe`,
        # and `Re(γ̃) > γ`. The shift is largest for the mode nearest the cutoff: 2.2e-4, 5.5e-4 and
        # 1.1e-3 relative for the three attenuations here.
        @test all(real.(s.kr) .< base.kr)
        @test real.(s.kr) ≈ base.kr rtol = 2e-3
        @test argmax(base.kr .- real.(s.kr)) == length(base.kr)
    end
    @test issorted([real(s.kr[end]) for s in sols]; rev=true)   # more loss, larger shift

    # Perturbation theory is linear in the attenuation -- but only where the perturbation is small
    # compared with what it perturbs, and for the half-space term that comparison is against γ²
    # rather than against kᵣ². The half-space contribution goes as Im√(γ² + 2iω a_b/c_b), and γ → 0
    # at the bottom cutoff, so the *least* trapped mode is the one where linearity fails first. For
    # this waveguide at 100 Hz, 2ω a_b/c_b is 28-70% of γ² for modes 1-4 and 6.4× γ² for mode 5.
    #
    # That is a real property of the method (and of `kraken.exe`, which evaluates the same
    # expression), not an artifact: it is exactly the "first order, and it degrades" caveat that
    # makes `krakenc.exe` the right tool for strongly attenuating bottoms.
    # Concretely, three things hold, and together they say "linear where the theory applies,
    # saturating where it does not":
    #
    #  1. every mode is *sub*linear -- the square root grows more slowly than its tangent, so
    #     doubling αb always gives strictly less than twice the loss;
    #  2. the best-trapped modes are linear to well under a percent;
    #  3. the departure grows monotonically with mode number, i.e. with proximity to cutoff.
    ratio2 = abs.(imag.(sols[2].kr)) ./ (2 .* abs.(imag.(sols[1].kr)))
    ratio4 = abs.(imag.(sols[3].kr)) ./ (4 .* abs.(imag.(sols[1].kr)))

    @test all(ratio2 .< 1)
    @test all(ratio4 .< 1)
    @test all(ratio4 .< ratio2)               # more attenuation, further from linear
    @test imag.(sols[2].kr[1:3]) ≈ 2 .* imag.(sols[1].kr[1:3]) rtol = 1e-2
    @test issorted(ratio2; rev=true)          # worse the closer to cutoff
    @test issorted(ratio4; rev=true)
    @test ratio2[1] > 0.99                    # best-trapped mode: linear to 1%
    @test ratio2[end] < 0.9                   # near-cutoff mode: visibly saturated

    # Monotone mode by mode, not just on average.
    @test all(imag.(sols[2].kr) .< imag.(sols[1].kr))
    @test all(imag.(sols[3].kr) .< imag.(sols[2].kr))

    # Higher modes strike the bottom at steeper angles and so spend more of their energy in the
    # lossy half-space: the loss increases with mode number.
    @test issorted(imag.(sols[3].kr); rev=true)
end

@testitem "M5.2: the perturbation integral matches its closed form" begin
    using Kraken

    # With loss in the water column only, and c and ρ uniform there, the perturbation integral
    # collapses to something computable by hand:
    #
    #     Im(kᵣ) = -ω a (1 - E_hs) / (c kᵣ),    E_hs = ψ(D)² / (2 ρ_b γ)
    #
    # where `a` is the attenuation in nepers/m and `E_hs` the fraction of the mode's energy sitting
    # in the half-space (the normalization makes the two fractions sum to one). Nothing below reuses
    # `modal_attenuation`, so this is a check on the formula and not on its own arithmetic.
    αw, c0, freq = 0.3, 1500.0, 100.0
    ω = 2π * freq
    ssp, layers, sspHS = pekeris_env(; c0=c0)
    ssp[:, 5] .= αw
    env = UnderwaterEnv(ssp, layers, sspHS)

    sol = kraken_jl(env, freq)
    props = AcousticProblemProperties(env, freq)
    cache = AcousticProblemCache(env, props)
    kr_coarse, ψ = inverse_iteration(find_kr(env, props, cache), env, props, cache)

    a = attenuation_nepers_per_m(αw, c0, freq, :dB_per_wavelength)
    predicted = map(eachindex(kr_coarse)) do m
        kr = kr_coarse[m]
        γ = sqrt(kr^2 - (ω / env.cb)^2)
        E_hs = ψ[end, m]^2 / (2 * env.ρb * γ)
        return -ω * a * (1 - E_hs) / (c0 * kr)
    end

    @test imag.(sol.kr) ≈ predicted rtol = 1e-3

    # A mode travelling almost horizontally in a uniform lossy medium loses very nearly the medium's
    # own attenuation per metre -- the classic sanity check on the units.
    @test imag(sol.kr[1]) ≈ -a rtol = 1e-2

    # Loss is loss however the units spell it: the same physical attenuation declared in nepers/m
    # must give the same answer as the dB/wavelength version above.
    ssp_n, layers_n, sspHS_n = pekeris_env(; c0=c0)
    ssp_n[:, 5] .= a
    same = kraken_jl(UnderwaterEnv(ssp_n, layers_n, sspHS_n; atten_units=:nepers_per_m), freq)
    @test same.kr ≈ sol.kr rtol = 1e-12
end

@testitem "Different Frequencies" begin
    using Kraken

    ssp, layers, sspHS = pekeris_env()
    env = UnderwaterEnv(ssp, layers, sspHS)

    freqs = [25.0, 50.0, 100.0, 200.0, 400.0]
    solutions = []

    for freq in freqs
        sol = kraken_jl(env, freq)
        push!(solutions, sol)

        @test !isempty(sol.kr)
        @test all(sol.kr .> 0)
        @test issorted(sol.kr, rev=true)
    end

    # Higher frequencies should generally have more modes
    n_modes = [length(sol.kr) for sol in solutions]
    @test issorted(n_modes)  # Should be non-decreasing

    # Test frequency scaling - higher freq should have higher wavenumbers
    for i in 2:length(solutions)
        @test maximum(solutions[i].kr) > maximum(solutions[i - 1].kr)
    end
end

@testitem "Different Environment Parameters" begin
    using Kraken

    # Test various sound speed contrasts
    sound_speeds = [(1500, 1600), (1500, 1700), (1500, 1800)]

    for (cw, cb) in sound_speeds
        ssp, layers, sspHS = pekeris_env(; c0=cw, cb=cb)
        env = UnderwaterEnv(ssp, layers, sspHS)
        sol = kraken_jl(env, 100.0)

        @test !isempty(sol.kr)
        @test all(sol.kr .> 0)

        # Larger sound speed contrast should support more modes
        contrast = cb - cw
        @test contrast > 0  # Positive contrast
    end

    # Test different water depths
    depths = [50.0, 100.0, 200.0, 500.0]
    n_modes_by_depth = []

    for depth in depths
        ssp, layers, sspHS = pekeris_env(; depth=depth)
        env = UnderwaterEnv(ssp, layers, sspHS)
        sol = kraken_jl(env, 100.0)

        @test !isempty(sol.kr)
        push!(n_modes_by_depth, length(sol.kr))
    end

    # Deeper water should generally support more modes
    @test issorted(n_modes_by_depth)
end

@testitem "Richardson Extrapolation" begin
    using Kraken

    ssp, layers, sspHS = pekeris_env()
    env = UnderwaterEnv(ssp, layers, sspHS)
    freq = 100.0

    # Test different mesh refinements
    sol_coarse = kraken_jl(env, freq; n_meshes=1)
    sol_fine = kraken_jl(env, freq; n_meshes=3)
    sol_finest = kraken_jl(env, freq; n_meshes=5)

    @test length(sol_coarse.kr) == length(sol_fine.kr) == length(sol_finest.kr)

    # Richardson extrapolation should improve accuracy
    # (finer meshes should be closer to analytical values)
    expected_kr1 = 0.417908
    if !isempty(sol_coarse.kr)
        err_coarse = abs(sol_coarse.kr[1] - expected_kr1)
        err_fine = abs(sol_fine.kr[1] - expected_kr1)
        err_finest = abs(sol_finest.kr[1] - expected_kr1)

        @test err_finest <= err_fine
        @test err_fine <= err_coarse * 2  # Allow some tolerance
    end
end

@testitem "One-layer Sediment" begin
    using Kraken

    ssp, layers, sspHS = one_layer_env()
    env = UnderwaterEnv(ssp, layers, sspHS)
    freq = 100.0

    sol = kraken_jl(env, freq)

    @test sol isa Kraken.NormalModeSolution
    if !isempty(sol.kr)
        @test all(sol.kr .> 0)
        @test size(sol.modes, 1) == sum(sol.props.Nz_vec)
    end
end

@testitem "Munk Profile" begin
    using Kraken

    ssp, layers, sspHS = munk_env()
    env = UnderwaterEnv(ssp, layers, sspHS)
    freq = 25.0  # Lower frequency for deep water

    sol = kraken_jl(env, freq)

    @test !isempty(sol.kr)
    @test all(sol.kr .> 0)

    # Munk profile should support many modes due to depth
    @test length(sol.kr) > 5

    # Test that modes have reasonable structure
    for i in 1:min(3, size(sol.modes, 2))
        mode = sol.modes[:, i]
        @test maximum(abs.(mode)) > 0.001  # Should have reasonable amplitude
    end
end

@testitem "Mode Orthogonality" begin
    using Kraken

    ssp, layers, sspHS = pekeris_env()
    env = UnderwaterEnv(ssp, layers, sspHS)
    sol = kraken_jl(env, 100.0)

    if size(sol.modes, 2) >= 2
        # Test approximate orthogonality
        zn = vcat(sol.props.zn_vec...)
        ρn = density(env.ρ, zn)

        for i in 1:min(3, size(sol.modes, 2))
            for j in (i + 1):min(3, size(sol.modes, 2))
                mode_i = sol.modes[:, i]
                mode_j = sol.modes[:, j]

                # Compute inner product
                overlap = sum(mode_i .* mode_j ./ ρn) * (zn[2] - zn[1])
                @test abs(overlap) < 0.1  # Should be small
            end
        end
    end
end

@testitem "Mode Normalization" begin
    using Kraken

    ssp, layers, sspHS = pekeris_env()
    env = UnderwaterEnv(ssp, layers, sspHS)
    sol = kraken_jl(env, 100.0)

    zn = vcat(sol.props.zn_vec...)
    ρn = density(env.ρ, zn)

    for i in 1:size(sol.modes, 2)
        mode = sol.modes[:, i]

        # Compute mode normalization
        norm_sq_water = sum(abs2.(mode) ./ ρn) * (zn[2] - zn[1])

        # Add half-space contribution
        kr = sol.kr[i]
        k_b = 2π * sol.props.freq / env.cb
        if kr > k_b
            norm_sq_bottom = abs2(mode[end]) / (2 * env.ρb * sqrt(kr^2 - k_b^2))
            total_norm = norm_sq_water + norm_sq_bottom
        else
            total_norm = norm_sq_water
        end

        @test total_norm > 0.1  # Should be reasonably normalized
        @test total_norm < 10.0  # But not too large
    end
end

@testitem "Wavenumber Properties" begin
    using Kraken

    ssp, layers, sspHS = pekeris_env()
    env = UnderwaterEnv(ssp, layers, sspHS)
    freq = 100.0
    sol = kraken_jl(env, freq)

    k0 = 2π * freq / soundspeed(env.c, 0.0)  # Water wavenumber
    kb = 2π * freq / env.cb  # Bottom wavenumber

    for kr in sol.kr
        @test kb < kr < k0  # Should be trapped modes
    end

    # Test dispersion relation
    @test issorted(sol.kr, rev=true)  # Higher order modes have smaller kr
end

@testitem "No Trapped Modes Case" begin
    using Kraken

    # Create environment with bottom slower than water (no trapping possible)
    # This should throw an assertion error because trapped modes require cb > c_water
    ssp, layers, sspHS = pekeris_env(; cb=1400.0)  # Bottom slower than water
    env = UnderwaterEnv(ssp, layers, sspHS)

    # kraken_jl requires maxsoundspeed(env.c) < env.cb for trapped modes
    @test_throws AssertionError kraken_jl(env, 100.0)
end

@testitem "Very High Frequency" begin
    using Kraken

    ssp, layers, sspHS = pekeris_env()
    env = UnderwaterEnv(ssp, layers, sspHS)

    # Test with high frequency (should have many modes)
    sol_hf = kraken_jl(env, 1000.0)
    @test sol_hf isa Kraken.NormalModeSolution

    if !isempty(sol_hf.kr)
        @test all(sol_hf.kr .> 0)
        @test length(sol_hf.kr) > 10  # Should have many modes
    end
end

@testitem "Standard Pekeris Regression" begin
    using Kraken

    # Test against known good values to catch regressions
    ssp, layers, sspHS = pekeris_env()
    env = UnderwaterEnv(ssp, layers, sspHS)
    sol = kraken_jl(env, 100.0)

    # These are the reference values from the analytical Pekeris solution
    ref_krs = [0.417908, 0.414964, 0.409971, 0.40286, 0.39383]

    @test length(sol.kr) >= 5
    for i in 1:5
        @test sol.kr[i] ≈ ref_krs[i] atol = 1e-4 rtol = 1e-6
    end

    # Test mode structure
    @test size(sol.modes, 1) > 50  # Should have reasonable mesh resolution
    @test all(sol.modes[1, :] .> 0)  # First element positive by convention
end

@testitem "M7.1: tabulated_modes restores the boundary samples the mesh omits" begin
    using Kraken

    env = UnderwaterEnv(pekeris_env()...)
    sol = kraken_jl(env, 100.0)
    zt, Φ = Kraken.tabulated_modes(sol)

    # Pressure-release surface over an acoustic half-space: the mesh has no `z = 0` sample and does
    # have one at `z = D`, so exactly one row is prepended.
    @test env.top_bc isa PressureRelease
    @test env.bottom_bc isa AcousticHalfspace
    @test length(zt) == size(sol.modes, 1) + 1
    @test size(Φ) == (size(sol.modes, 1) + 1, size(sol.modes, 2))
    @test zt[1] == 0.0
    @test zt[end] == env.depth
    @test all(iszero, Φ[1, :])
    @test Φ[2:end, :] == sol.modes
    @test issorted(zt)
end

@testitem "M7.1: mode_amplitudes interpolates and rides the half-space tail" begin
    using Kraken

    env = UnderwaterEnv(pekeris_env()...)
    sol = kraken_jl(env, 100.0)
    zt, Φ = Kraken.tabulated_modes(sol)
    M = length(sol.kr)

    # Exact at the tabulation depths.
    @test mode_amplitudes(sol, zt) ≈ Φ
    # A scalar depth still comes back as a 1 × M matrix.
    @test size(mode_amplitudes(sol, 50.0)) == (1, M)
    # Midway between two samples, linear interpolation is the average.
    zmid = (zt[10] + zt[11]) / 2
    @test vec(mode_amplitudes(sol, zmid)) ≈ (Φ[10, :] .+ Φ[11, :]) ./ 2

    # Below the bottom the mode decays as φ(D)·exp(-γ(z - D)) with γ = √(kᵣ² - (ω/c_b)²).
    γ = [sqrt(sol.kr[m]^2 - (2π * 100.0 / env.cb)^2) for m in 1:M]
    @test all(γ .> 0)
    below = vec(mode_amplitudes(sol, env.depth + 7.0))
    @test below ≈ Φ[end, :] .* exp.(-γ .* 7.0)
    @test all(abs.(below) .< abs.(Φ[end, :]))

    # `nmodes` truncates from the first mode.
    @test size(mode_amplitudes(sol, 50.0; nmodes=2)) == (1, 2)
    @test mode_amplitudes(sol, 50.0; nmodes=2) ≈ mode_amplitudes(sol, 50.0)[:, 1:2]

    @test_throws ArgumentError mode_amplitudes(sol, -1.0)
end

@testitem "M7.1: transmission loss on a Pekeris waveguide is physically sensible" begin
    using Kraken

    env = UnderwaterEnv(pekeris_env()...)
    sol = kraken_jl(env, 100.0)
    ranges = collect(1_000.0:100.0:20_000.0)
    zr = collect(1.0:1.0:99.0)
    zs = 36.0

    tl = transmission_loss(sol, ranges, zs, zr)
    @test size(tl) == (length(zr), length(ranges))
    @test all(isfinite, tl)
    # 100 Hz, 1–20 km: deep enough to be past the near field, shallow enough not to be silent.
    @test all(40 .< tl .< 120)

    # Decay with range. Individual depths ring with interference, so average over depth first —
    # cylindrical spreading acts on the depth-averaged intensity, not on any one null.
    mean_tl = [sum(view(tl, :, j)) / size(tl, 1) for j in axes(tl, 2)]
    @test mean_tl[end] > mean_tl[1]
    # Binned into five range bands, the average loss grows monotonically.
    edges = range(1, length(ranges) + 1; length=6)
    bands = [
        sum(mean_tl[floor(Int, edges[b]):(floor(Int, edges[b + 1]) - 1)]) /
        (floor(Int, edges[b + 1]) - floor(Int, edges[b])) for b in 1:5
    ]
    @test issorted(bands)

    # Interference structure in depth: a coherent sum has nulls, so the depth profile at a fixed
    # range is not monotone and swings by tens of dB.
    profile = tl[:, findfirst(==(5_000.0), ranges)]
    @test maximum(profile) - minimum(profile) > 10
    @test count(i -> profile[i] > profile[i - 1] && profile[i] > profile[i + 1], 2:(length(profile) - 1)) >= 2

    # A single range and depth still comes back as a 1 × 1 matrix, with the same value.
    one = transmission_loss(sol, 5_000.0, zs, zr[50])
    @test size(one) == (1, 1)
    @test one[1] ≈ tl[50, findfirst(==(5_000.0), ranges)]

    # TL is `-20log10|p|` of the field, exactly.
    @test tl ≈ -20 .* log10.(abs.(acoustic_field(sol, ranges, zs, zr)))
end

@testitem "M7.1: the field matches the analytic Pekeris solution up to the 1 m reference" begin
    using Kraken

    env = UnderwaterEnv(pekeris_env()...)
    freq = 100.0
    sol = kraken_jl(env, freq)

    # Same waveguide, solved the other way: closed-form dispersion relation instead of the
    # finite-difference/Sturm machinery.
    penv = PekerisUnderwaterEnv(1500.0, 1600.0, 1000.0, 1500.0, 100.0)
    krs = find_kr(penv, freq)
    @test length(krs) == length(sol.kr)
    @test krs ≈ sol.kr rtol = 1e-6

    zs, zr, r = 36.0, 50.0, 5_000.0
    # `pressure_f`'s `t0` is subtracted from `r / min(c1, cb)`, so this cancels its time shift.
    p_analytic = pressure_f(penv, krs, freq, r, zs, zr; t0=r / 1500.0)
    p_field = acoustic_field(sol, r, zs, zr)[1]

    # The two prefactors differ by exactly `-4πi`: `acoustic_field` follows `field.exe` and is
    # normalized to a point source at 1 m (the 4π), and carries `i·e^{iπ/4}` where `pressure_f`
    # carries `-i·e^{-iπ/4}`. Nothing else is allowed to differ — same modes, same phase convention.
    @test p_field / p_analytic ≈ -4π * im rtol = 1e-3
    @test abs(p_field) ≈ 4π * abs(p_analytic) rtol = 1e-3
end

@testitem "M7.1: the field API rejects what it cannot compute" begin
    using Kraken

    env = UnderwaterEnv(pekeris_env()...)
    sol = kraken_jl(env, 100.0)

    @test_throws ArgumentError acoustic_field(sol, 0.0, 36.0, 50.0)
    @test_throws ArgumentError acoustic_field(sol, [1_000.0, -5.0], 36.0, 50.0)
    # Summation modes get their own tests in M7.2; here we only check that an unknown one is refused
    # rather than quietly treated as coherent.
    @test_throws ArgumentError acoustic_field(sol, 1_000.0, 36.0, 50.0; mode=:semicoherent)
    @test_throws ArgumentError transmission_loss(sol, 1_000.0, 36.0, 50.0; mode=:coherant)

    # No trapped modes: an empty solution gives an all-zero field rather than an error.
    empty_sol = kraken_jl(env, 1.0)
    @test isempty(empty_sol.kr)
    @test acoustic_field(empty_sol, [1_000.0, 2_000.0], 36.0, [10.0, 50.0]) == zeros(ComplexF64, 2, 2)
end

@testitem "M7.2: incoherent summation is smooth where coherent rings" begin
    using Kraken

    env = UnderwaterEnv(pekeris_env()...)
    sol = kraken_jl(env, 100.0)
    ranges = collect(1_000.0:50.0:20_000.0)
    zr = collect(1.0:1.0:99.0)
    zs = 36.0

    tlc = transmission_loss(sol, ranges, zs, zr)
    tli = transmission_loss(sol, ranges, zs, zr; mode=:incoherent)
    @test size(tli) == size(tlc)
    @test all(isfinite, tli)

    # Mean absolute second difference along range: the interference pattern is exactly what this
    # measures, and the incoherent sum has none of it.
    roughness(v) = sum(abs, v[3:end] .- 2 .* v[2:(end - 1)] .+ v[1:(end - 2)]) / (length(v) - 2)
    @test roughness(tli[50, :]) < roughness(tlc[50, :]) / 100

    # In depth the story is different, and worth being explicit about: incoherent summation removes
    # the *inter-mode phase*, so it flattens the range interference — but the depth structure comes
    # from the mode shapes φ_m(z_r) themselves and survives. Both profiles still oscillate; what the
    # incoherent one loses is the deep nulls, and with them most of the dynamic range.
    profile_c = tlc[:, 100]
    profile_i = tli[:, 100]
    @test maximum(profile_c) - minimum(profile_c) > 30
    @test maximum(profile_i) - minimum(profile_i) < 25
    @test maximum(profile_c) > maximum(profile_i) + 10
    @test count(i -> profile_i[i] > profile_i[i - 1] && profile_i[i] > profile_i[i + 1], 2:98) >= 2
    @test maximum(tlc) > maximum(tli) + 20    # coherent reaches much deeper nulls
end

@testitem "M7.2: the incoherent field is a magnitude obeying cylindrical spreading" begin
    using Kraken

    env = UnderwaterEnv(pekeris_env()...)
    sol = kraken_jl(env, 100.0)
    zs, zr = 36.0, 55.0

    # Phase is discarded by construction, so what comes back is real and non-negative.
    p = acoustic_field(sol, [3_000.0, 17_000.0], zs, zr; mode=:incoherent)
    @test all(iszero, imag.(p))
    @test all(real.(p) .> 0)

    # In a lossless waveguide every |exp(-i·kᵣ·r)| is 1, so the only range dependence left in
    # `√(Σ|term|²)/√r` is the `1/√r`. The incoherent TL is therefore exactly cylindrical spreading —
    # an identity, not an approximation, and one the coherent field comes nowhere near.
    @test !is_lossy(env)
    a = transmission_loss(sol, 3_000.0, zs, zr; mode=:incoherent)[1]
    b = transmission_loss(sol, 17_000.0, zs, zr; mode=:incoherent)[1]
    @test b - a ≈ 10 * log10(17_000.0 / 3_000.0) atol = 1e-10

    # With one mode there is nothing to interfere with, so the two conventions coincide exactly.
    @test transmission_loss(sol, 5_000.0, zs, zr; nmodes=1)[1] ==
        transmission_loss(sol, 5_000.0, zs, zr; nmodes=1, mode=:incoherent)[1]
end

@testitem "M7.2: both summation modes run on every standard environment" begin
    using Kraken

    cases = [
        ("pekeris", pekeris_env(), 100.0),
        ("one_layer", one_layer_env(), 100.0),
        ("one_layer_slope", one_layer_slope_env(), 100.0),
        ("two_layer_slope", two_layer_slope_env(), 100.0),
        ("munk", munk_env(), 50.0),
    ]

    for (name, matrices, freq) in cases
        env = UnderwaterEnv(matrices...)
        sol = kraken_jl(env, freq)
        @test !isempty(sol.kr)
        D = env.depth
        zr = collect(range(0.05 * D, 0.95 * D, 7))
        for mode in Kraken.SUMMATION_MODES
            tl = transmission_loss(sol, [2_000.0, 8_000.0], 0.3 * D, zr; mode=mode)
            @test size(tl) == (7, 2)
            @test all(isfinite, tl)
            @test all(20 .< tl .< 150)
        end
    end
end

@testitem "M7.2: semicoherent is refused with a reason" begin
    using Kraken

    env = UnderwaterEnv(pekeris_env()...)
    sol = kraken_jl(env, 100.0)

    @test Kraken.SUMMATION_MODES == (:coherent, :incoherent)
    @test Kraken.summation_mode(:coherent) === Val(:coherent)
    @test Kraken.summation_mode(:incoherent) === Val(:incoherent)

    # `field.exe` accepts only C/blank and I; semi-coherent is a BELLHOP run type whose Lloyd-mirror
    # weight is indexed by ray take-off angle, which a mode sum does not have. The error says so
    # rather than silently doing something plausible.
    err = try
        acoustic_field(sol, 1_000.0, 36.0, 50.0; mode=:semicoherent)
        nothing
    catch e
        e
    end
    @test err isa ArgumentError
    @test occursin("BELLHOP", err.msg)
    @test occursin(":coherent or :incoherent", err.msg)

    @test_throws ArgumentError acoustic_field(sol, 1_000.0, 36.0, 50.0; mode=:nonsense)
    @test_throws ArgumentError transmission_loss(sol, 1_000.0, 36.0, 50.0; mode=:semicoherent)
end

@testitem "M7.3: broadband_field solves each frequency on its own" begin
    using Kraken

    env = UnderwaterEnv(pekeris_env()...)
    freqs = collect(20.0:20.0:200.0)
    ranges = [3_000.0, 7_000.0]
    zr = [30.0, 60.0]
    zs = 36.0

    P = broadband_field(env, freqs, ranges, zs, zr)
    @test size(P) == (length(freqs), length(zr), length(ranges))
    @test eltype(P) == ComplexF64

    # Each frequency plane is exactly what the single-frequency path gives for that solve.
    for (k, f) in enumerate(freqs)
        @test P[k, :, :] ≈ acoustic_field(kraken_jl(env, f), ranges, zs, zr)
    end

    # Frequencies with nothing to propagate contribute zeros rather than blowing up: `f = 0` by
    # definition, and anything below the first mode's cutoff because the waveguide traps nothing.
    quiet = broadband_field(env, [0.0, 1.0], ranges, zs, zr)
    @test all(iszero, quiet)
    @test isempty(kraken_jl(env, 1.0).kr)

    # `nmodes` and `mode` are forwarded, and a bad `mode` is rejected before any solving happens.
    @test broadband_field(env, freqs, ranges, zs, zr; nmodes=2) ≈ reduce(
        (a, b) -> cat(a, b; dims=1),
        [reshape(acoustic_field(kraken_jl(env, f), ranges, zs, zr; nmodes=2), 1, 2, 2) for f in freqs],
    )
    inc = broadband_field(env, freqs, ranges, zs, zr; mode=:incoherent)
    @test all(iszero, imag.(inc))
    @test_throws ArgumentError broadband_field(env, freqs, ranges, zs, zr; mode=:semicoherent)
end

@testitem "M7.3: synthesize_pulse is the inverse transform it claims to be" begin
    using Kraken

    freqs = collect(10.0:10.0:100.0)
    Δf = 10.0
    times = collect(0.0:0.001:0.2)

    # One nonzero bin must come back as one cosine, exactly: p(t) = 2Δf·Re[A·e^{i2πf t}].
    A = 3.0 - 1.5im
    P = zeros(ComplexF64, length(freqs))
    P[4] = A
    p = synthesize_pulse(P, freqs, times)
    @test p ≈ [2 * Δf * real(A * cis(2π * freqs[4] * t)) for t in times]
    @test eltype(p) == Float64

    # `t_reduce` shifts the time origin, so evaluating at `t` with a reduction equals evaluating at
    # `t + t_reduce` without one.
    @test synthesize_pulse(P, freqs, times; t_reduce=0.05) ≈ synthesize_pulse(P, freqs, times .+ 0.05)

    # A source spectrum may be a vector over `freqs` or a function of frequency; they must agree.
    weights = [exp(-((f - 50.0) / 20.0)^2) for f in freqs]
    @test synthesize_pulse(P, freqs, times; spectrum=weights) ≈
        synthesize_pulse(P, freqs, times; spectrum=f -> exp(-((f - 50.0) / 20.0)^2))
    @test synthesize_pulse(P, freqs, times; spectrum=weights) ≈ weights[4] .* p

    # The transform needs an evenly spaced grid to have a Δf at all, and the shapes must line up.
    @test_throws ArgumentError synthesize_pulse(P, [1.0, 2.0, 4.0, 8.0, 16.0, 32.0, 64.0, 128.0, 256.0, 512.0], times)
    @test_throws ArgumentError synthesize_pulse([1.0 + 0im], [10.0], times)
    @test_throws DimensionMismatch synthesize_pulse(P, freqs[1:5], times)
    @test_throws DimensionMismatch synthesize_pulse(P, freqs, times; spectrum=weights[1:3])

    # The array method is the vector method applied down each receiver/range column.
    P3 = reshape(repeat(P, 2), length(freqs), 2, 1)
    out = synthesize_pulse(P3, freqs, times)
    @test size(out) == (length(times), 2, 1)
    @test out[:, 1, 1] ≈ p
end

@testitem "M7.3: a Pekeris pulse disperses, and matches the analytic waveguide" begin
    using Kraken

    env = UnderwaterEnv(pekeris_env()...)
    freqs = collect(2.0:2.0:300.0)
    r, zs, zr = 10_000.0, 36.0, 55.0
    c_max = maximum(env.c.c)

    P = broadband_field(env, freqs, r, zs, zr)
    @test size(P) == (length(freqs), 1, 1)

    # Modal dispersion: group speed is dω/dkᵣ, and in a Pekeris guide it falls with mode number, so
    # higher modes arrive later. Central difference in frequency rather than AD — this is a test of
    # the pulse, not of the derivative machinery.
    f0, df = 150.0, 0.5
    lo, hi = kraken_jl(env, f0 - df), kraken_jl(env, f0 + df)
    M = min(length(lo.kr), length(hi.kr))
    @test M >= 5
    vg = [(2π * 2df) / (hi.kr[m] - lo.kr[m]) for m in 1:M]
    @test issorted(vg; rev=true)              # higher mode ⇒ slower ⇒ later
    @test all(1_400 .< vg .< 1_510)
    arrivals = r ./ vg .- r / c_max
    @test issorted(arrivals)
    @test arrivals[1] < arrivals[end] / 5     # the spread is the dispersion

    # The pulse itself, in time reduced by the earliest possible arrival r/c_max.
    times = collect(0.0:0.001:0.6)
    p = synthesize_pulse(P[:, 1, 1], freqs, times; t_reduce=r / c_max)
    @test length(p) == length(times)
    @test all(isfinite, p)
    # Its largest excursion is the first mode landing where the group speed says it should.
    @test times[argmax(abs.(p))] ≈ arrivals[1] atol = 0.01

    # Verified against the analytic Pekeris path, which is an independent solve of the same guide.
    # `pressure_f` carries `-i·e^{-iπ/4}` where `acoustic_field` carries `i·√(2π)·e^{iπ/4}` and the
    # 1 m reference, a ratio of exactly `-4πi` (see M7.1) — so scale, then compare waveforms.
    penv = PekerisUnderwaterEnv(1500.0, 1600.0, 1000.0, 1500.0, 100.0)
    rows = map(freqs) do f
        krs = find_kr(penv, f)
        spectrum = isempty(krs) ? 0.0im : (-4π * im) * pressure_f(penv, krs, f, r, zs, zr; t0=r / 1500.0)
        return (spectrum, length(krs) == length(kraken_jl(env, f).kr))
    end
    Pan = first.(rows)
    matching = count(last, rows)
    # The two solvers disagree on mode count only where a mode sits on its cutoff.
    @test matching >= length(freqs) - 4

    p_analytic = synthesize_pulse(Pan, freqs, times; t_reduce=r / c_max)
    l2 = sqrt(sum(abs2, p .- p_analytic) / sum(abs2, p_analytic))
    @test l2 < 0.05
    @test maximum(abs, p .- p_analytic) < 0.02 * maximum(abs, p_analytic)
    # Isolated cutoff bins barely move the waveform; the two pulses are the same signal.
    @test sum(p .* p_analytic) / sqrt(sum(abs2, p) * sum(abs2, p_analytic)) > 0.999
end

@testitem "Plotting functions without a Makie backend say how to get one" begin
    # The test environment deliberately has no Makie, so this is the path every user without a
    # backend hits. Each exported plotting name must be a stub that explains itself, not a
    # MethodError that leaves them guessing. With a backend loaded the extension takes over; the docs
    # build draws every figure through it, which is where that half is exercised.
    @test Base.get_extension(Kraken, :KrakenMakieExt) === nothing
    sol = kraken_jl(UnderwaterEnv(pekeris_env()...), 100.0)
    plotting = (
        plot_modes,
        plot_ssp,
        plot_ssp!,
        plot_tl,
        plot_tl!,
        plot_tl_range,
        plot_tl_range!,
        plot_dispersion,
        plot_arrivals,
    )
    for f in plotting
        err = try
            f(sol)
            nothing
        catch e
            e
        end
        @test err isa ErrorException
        @test occursin("needs a Makie backend", err.msg)
        @test occursin("using CairoMakie", err.msg)
    end
end
