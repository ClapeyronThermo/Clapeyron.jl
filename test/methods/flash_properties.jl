@testset "Bulk properties of an existing flash" begin
    model = PR("methane")
    p, T, n = 1e5, 350.0, 2.5
    z = [n]
    h = enthalpy(model, p, T, z; phase = :v)
    single = Clapeyron.PH.flash(model, p, h, z)
    q = Clapeyron.properties(model, single)
    i = first(Clapeyron.each_active_phase_index(single))
    @test q == Clapeyron.properties(model, single, i)
    @test q.phases == 1
    @test q.pressure == pressure(model, single)
    @test q.temperature == Clapeyron.temperature(model, single)
    @test q.enthalpy ≈ h
    for f in (:volume, :helmholtz_energy, :entropy, :internal_energy, :enthalpy,
        :gibbs_energy, :isochoric_heat_capacity, :isobaric_heat_capacity)
        scalar = getproperty(Clapeyron, f)
        @test getproperty(q, f) ≈ scalar(model, single)
    end
    # Check the grouped, scalar FlashResult and homogeneous responses agree.
    for f in (:isothermal_compressibility, :isobaric_expansivity)
        scalar = getproperty(Clapeyron.VT0, f)
        @test getproperty(q, f) ≈ scalar(model, q.volume, q.temperature, z)
        @test getproperty(q, f) ≈ scalar(model, q.volume/n, q.temperature, [1.0])
        @test getproperty(q, f) ≈ getproperty(Clapeyron, f)(model, single)
        @test getproperty(q, f) ≈ getproperty(Clapeyron, f)(model, single, i)
    end

    ideal = BasicIdeal()
    v0 = Clapeyron.Rgas(ideal)*T/p
    ideal_flash = Clapeyron.FlashResult(p, T, [[1.0]], [n], [v0]; sort = false)
    qi = Clapeyron.properties(ideal, ideal_flash)
    @test qi.isothermal_compressibility ≈ 1/p
    @test qi.isobaric_expansivity ≈ 1/T

    T = 160.0
    p, vl, vv = saturation_pressure(model, T)
    native = Clapeyron.QP.flash(model, 0.4, p, z)
    np = Clapeyron.properties(model, native)
    @test np.phases == 2
    @test np.enthalpy ≈ enthalpy(model, native)
    @test np.volume ≈ volume(model, native)
    # The first slot is intentionally unevaluable and must never be visited.
    result = Clapeyron.FlashResult(p, T, [[NaN], [1.0], [1.0]], [0.0, 0.7, 1.8],
        [NaN, vl, vv]; sort = false, vapour_phase_index = 3)
    q = Clapeyron.properties(model, result)
    liq = Clapeyron.properties(model, result, 2)
    vap = Clapeyron.properties(model, result, 3)
    @test q.phases == 2
    @test q.pressure == p
    @test q.temperature == T
    @test liq.phases == vap.phases == 1
    @test liq.volume ≈ 0.7vl
    @test vap.volume ≈ 1.8vv
    for f in (:volume, :helmholtz_energy, :entropy, :internal_energy, :enthalpy, :gibbs_energy)
        @test getproperty(q, f) ≈ getproperty(liq, f)+getproperty(vap, f)
        scalar = getproperty(Clapeyron, f)
        @test getproperty(liq, f) ≈ scalar(model, result, 2)
        @test getproperty(vap, f) ≈ scalar(model, result, 3)
    end
    for f in (:isochoric_heat_capacity, :isobaric_heat_capacity,
        :isothermal_compressibility, :isobaric_expansivity)
        @test isnan(getproperty(q, f))
        @test isfinite(getproperty(liq, f))
        @test isfinite(getproperty(vap, f))
    end
    @test_throws ArgumentError Clapeyron.properties(model, result, 1)
    @test_throws BoundsError Clapeyron.properties(model, result, 4)
    empty = Clapeyron.FlashResult(p, T, [[1.0]], [0.0], [vl]; sort = false)
    solid = Clapeyron.FlashResult(p, T, [[1.0], [1.0]], [0.7, 1.8], [vl, vv];
        sort = false, solid_phase_index = 2)
    @test_throws ArgumentError Clapeyron.properties(model, empty)
    @test_throws ArgumentError Clapeyron.properties(model, solid, 2)
    @test_throws ArgumentError Clapeyron.properties(model, solid)
    @test Clapeyron.properties(model, solid, 1).phases == 1
end

@testset "Gibbs-based property batch" begin
    model = Clapeyron.HoltenWater()
    p, T, n = 1e7, 280.0, 2.5
    z = [n]
    v = volume(model, p, T, [1.0])
    result = Clapeyron.FlashResult(p, T, [[1.0]], [n], [v]; sort = false)
    q = Clapeyron.properties(model, result)
    @test q.phases == 1
    for f in (:volume, :helmholtz_energy, :entropy, :internal_energy, :enthalpy,
        :gibbs_energy, :isobaric_heat_capacity, :isothermal_compressibility,
        :isobaric_expansivity)
        @test getproperty(q, f) ≈ getproperty(Clapeyron, f)(model, p, T, z)
    end
    # Independent thermodynamic identity in p,T coordinates:
    # Cp - Cv = T * V * αp^2 / κT.
    @test q.isochoric_heat_capacity ≈
          q.isobaric_heat_capacity - T*q.volume*q.isobaric_expansivity^2/q.isothermal_compressibility
end
