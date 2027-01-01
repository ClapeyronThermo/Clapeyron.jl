@testset "FlashResult intensive response amounts" begin
    model = PR("methane")
    p, T = 1e5, 350.0
    v = volume(model, p, T, [1.0]; phase = :v)
    f1 = Clapeyron.FlashResult(p, T, [[1.0]], [1.0], [v]; sort = false)
    f2 = Clapeyron.FlashResult(p, T, [[1.0]], [2.5], [v]; sort = false)
    for fname in (:isothermal_compressibility, :isobaric_expansivity)
        response = getproperty(Clapeyron, fname)
        vt_response = getproperty(Clapeyron.VT0, fname)
        y = vt_response(model, v, T, [1.0])
        @test vt_response(model, 2.5v, T, [2.5]) ≈ y
        @test response(model, f1) ≈ y
        @test response(model, f1, 1) ≈ y
        @test response(model, f2) ≈ y
        @test response(model, f2, 1) ≈ y
    end
    # The heat capacities are extensive, and their mass-specific variants are not.
    for f in (isochoric_heat_capacity, isobaric_heat_capacity)
        @test f(model, f2) ≈ 2.5 * f(model, f1)
        @test f(model, f2, 1) ≈ 2.5 * f(model, f1, 1)
    end
    for fname in (:mass_isochoric_heat_capacity, :mass_isobaric_heat_capacity)
        f = getproperty(Clapeyron, fname)
        @test f(model, f2) ≈ f(model, f1)
        @test f(model, f2, 1) ≈ f(model, f1, 1)
    end

    sat_T = 160.0
    sat_p, vl, vv = saturation_pressure(model, sat_T)
    mixed = Clapeyron.FlashResult(sat_p, sat_T, [[1.0], [1.0]], [0.7, 1.8], [vl, vv];
        sort = false, vapour_phase_index = 2)
    for fname in (:isothermal_compressibility, :isobaric_expansivity)
        response = getproperty(Clapeyron, fname)
        vt_response = getproperty(Clapeyron.VT0, fname)
        @test_throws ArgumentError response(model, mixed)
        @test response(model, mixed, 1) ≈ vt_response(model, vl, sat_T, [1.0])
        @test response(model, mixed, 2) ≈ vt_response(model, vv, sat_T, [1.0])
    end
    @test_throws ArgumentError isobaric_heat_capacity(model, mixed)
    @test enthalpy(model, mixed) ≈ enthalpy(model, mixed, 1) + enthalpy(model, mixed, 2)
end
