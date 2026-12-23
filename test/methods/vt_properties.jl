@testset "Single-phase VT property batch" begin
    for (model, V, T, z) in (
        (BasicIdeal(), 0.055, 330.0, [2.5]),
        (PR("methane"), 0.023, 360.0, [1.0]),
        (PR(["methane", "ethane"]), 0.042, 330.0, [0.3, 1.2]),
    )
        props = Clapeyron.VT0.properties(model, V, T, z)
        @test props.volume === V
        @test props.temperature === T
        for f in (:pressure, :helmholtz_energy, :entropy, :internal_energy,
                  :enthalpy, :gibbs_energy, :isochoric_heat_capacity,
                  :isobaric_heat_capacity, :isothermal_compressibility,
                  :isobaric_expansivity)
            @test getproperty(props, f) ≈ getproperty(Clapeyron.VT0, f)(model, V, T, z)
        end
    end

    # Exact extensive ideal-gas values at a nonunit amount.
    model = BasicIdeal()
    T, V, n = 350.0, 0.031, 2.5
    props = Clapeyron.VT0.properties(model, V, T, [n])
    nr = n * Clapeyron.Rgas(model)
    @test props.pressure ≈ nr * T / V
    @test props.isochoric_heat_capacity ≈ (3 / 2) * nr
    @test props.isobaric_heat_capacity ≈ (5 / 2) * nr
    @test props.isothermal_compressibility ≈ V / (nr * T)
    @test props.isobaric_expansivity ≈ 1 / T
    @test_throws ArgumentError Clapeyron.VT0.properties(model, Inf, T)
    @test_throws ArgumentError Clapeyron.VT0.properties(model, V, 0.0)
end

@testset "VT property batch from a flash" begin
    model = PR("methane")
    p, T, n = 1e5, 350.0, 2.5
    z = [n]
    h = enthalpy(model, p, T, z; phase = :v)
    state = Clapeyron.PH.flash(model, p, h, z)
    @test Clapeyron.numphases(state, true) == 1
    props = Clapeyron.VT0.properties(model, state)
    @test props.pressure ≈ p
    @test props.temperature ≈ T
    @test props.enthalpy ≈ h
    @test props.volume ≈ volume(model, p, T, z; phase = :v)
    @test props.entropy ≈ entropy(model, p, T, z; phase = :v)
    @test props.isobaric_heat_capacity ≈ isobaric_heat_capacity(model, p, T, z; phase = :v)

    v = props.volume / n
    comps = [[1.0], [1.0]]
    inactive = Clapeyron.FlashResult(p, T, comps, [0.0, n], [v / 2, v])
    inactive_props = Clapeyron.VT0.properties(model, inactive)
    for name in keys(props)
        @test getproperty(inactive_props, name) ≈ getproperty(props, name)
    end

    two = Clapeyron.FlashResult(p, T, comps, [n / 2, n / 2], [v / 2, v])
    none = Clapeyron.FlashResult(p, T, comps, [0.0, 0.0], [v / 2, v])
    solid = Clapeyron.FlashResult(p, T, [[1.0]], [n], [v]; solid_phase_index = 1)
    @test_throws ArgumentError Clapeyron.VT0.properties(model, two)
    @test_throws ArgumentError Clapeyron.VT0.properties(model, none)
    @test_throws ArgumentError Clapeyron.VT0.properties(model, solid)
end

@testset "VT fugacity coefficient without a pressure input" begin
    V, T = 1e-3, 350.0
    for (model, z) in (
        (PR("methane"), [1.0]),
        (PR(["methane", "butane"]), [0.5, 0.5]),
        (SRK(["methane", "butane"]), [0.6, 1.4]),
    )
        p = pressure(model, V, T, z)
        RT = Clapeyron.Rgas(model) * T
        φ = exp.(Clapeyron.VT_chemical_potential_res(model, V, T, z) ./ RT) ./ (p * V / (sum(z) * RT))
        cache = Clapeyron.∂lnϕ_cache(model, p, T, z, Val{false}())
        @test Clapeyron.VT_fugacity_coefficient(model, V, T, z) ≈ φ
        @test Clapeyron.VT_fugacity_coefficient!(cache, model, V, T, z) ≈ φ
    end
end
