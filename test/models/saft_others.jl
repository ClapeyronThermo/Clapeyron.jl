@testset verbose = true "SAFT models - misc" begin
    @printline
    let T = 298.15, V = 1e-4, z = [0.5, 0.5], z1 = Clapeyron.SA[1.0], z2 = [0.5, 0.5], z3 = [0.333, 0.333, 0.333]
        @testset "ogSAFT" begin
            system = ogSAFT(["water", "ethylene glycol"])
            @test Clapeyron.a_seg(system, V, T, z) ≈ -2.0332062924093366 rtol = 1e-6
            @test Clapeyron.a_chain(system, V, T, z) ≈ -0.006317441684202759 rtol = 1e-6
            @test Clapeyron.a_assoc(system, V, T, z) ≈ -4.034042081699316 rtol = 1e-6
            test_gibbs_duhem(system, V, T, z)
            GC.gc()
        end

        @testset "CKSAFT" begin
            system = CKSAFT(["carbon dioxide", "2-propanol"])
            @test Clapeyron.a_seg(system, V, T, z) ≈ -1.24586302917188 rtol = 1e-6
            @test Clapeyron.a_chain(system, V, T, z) ≈ -0.774758615408493 rtol = 1e-6
            @test Clapeyron.a_assoc(system, V, T, z) ≈ -1.2937079004096872 rtol = 1e-6
            test_gibbs_duhem(system, V, T, z)
            GC.gc()
        end

        @testset "sCKSAFT" begin
            system = sCKSAFT(["benzene", "acetic acid"])
            @test Clapeyron.a_seg(system, V, T, z) ≈ -3.1809330810925256 rtol = 1e-6
            @test Clapeyron.a_assoc(system, V, T, z) ≈ -3.3017434376105514 rtol = 1e-6
            test_gibbs_duhem(system, V, T, z)
            GC.gc()
        end

        @testset "BACKSAFT" begin
            system = BACKSAFT(["carbon dioxide"])
            @test Clapeyron.a_hcb(system, V, T, z1) ≈ 1.0118842111801198 rtol = 1e-6
            @test Clapeyron.a_chain(system, V, T, z1) ≈ -0.14177009317268635 rtol = 1e-6
            @test Clapeyron.a_disp(system, V, T, z1) ≈ -2.4492518566426296 rtol = 1e-6
            test_gibbs_duhem(system, V, T, z1)
            GC.gc()
        end

        @testset "LJSAFT" begin
            system = LJSAFT(["ethane", "1-propanol"])
            @test Clapeyron.a_seg(system, V, T, z) ≈ -2.207632433058473 rtol = 1e-6
            @test Clapeyron.a_chain(system, V, T, z) ≈ -0.04577483379871112 rtol = 1e-6
            @test Clapeyron.a_assoc(system, V, T, z) ≈ -1.3009761155167205 rtol = 1e-6
            test_gibbs_duhem(system, V, T, z)
            GC.gc()
        end
        @testset "SAFTVRSW" begin
            system = SAFTVRSW(["water", "ethane"])
            @test Clapeyron.a_mono(system, V, T, z) ≈ -1.4367205951569462 rtol = 1e-6
            @test Clapeyron.a_chain(system, V, T, z) ≈ 0.022703335564111336 rtol = 1e-6
            @test Clapeyron.a_assoc(system, V, T, z) ≈ -0.5091186813915323 rtol = 1e-6
            test_gibbs_duhem(system, V, T, z)
            GC.gc()
        end

        @testset "softSAFT" begin
            system = softSAFT(["hexane", "1-propanol"])
            @test Clapeyron.a_LJ(system, V, T, z) ≈ -3.960728242264164 rtol = 1e-6
            @test Clapeyron.a_chain(system, V, T, z) ≈ 0.3736728407455211 rtol = 1e-6
            @test Clapeyron.a_assoc(system, V, T, z) ≈ -2.0461376618069034 rtol = 1e-6
            test_recombine(system)
            #TODO: check here why the error is so big
            #we disable this test for now, it takes too much time
            #test_gibbs_duhem(system,V,T,z,rtol = 1e-12)
            GC.gc()
        end

        @testset "softSAFT2016" begin
            system = softSAFT2016(["hexane", "1-propanol"])
            @test Clapeyron.a_LJ(system, V, T, z) ≈ -3.986690073534575 rtol = 1e-6
            test_gibbs_duhem(system, V, T, z)
            GC.gc()
        end

        @testset "solidsoftSAFT" begin
            system = solidsoftSAFT(["octane"])
            V_sol = 1e-4
            @test Clapeyron.a_LJ(system, V_sol, T, z1) ≈ 7.830498923903852 rtol = 1e-6
            @test Clapeyron.a_chain(system, V_sol, T, z1) ≈ -2.3460460361188207 rtol = 1e-6
            test_gibbs_duhem(system, V_sol, T, z1, rtol = 1e-12)
            GC.gc()
        end
    end
end

@testset verbose = true "CPA" begin
    @printline
    let T = 298.15, V = 1e-4, z1 = Clapeyron.SA[1.0], z = [0.5, 0.5], z3 = [0.333, 0.333, 0.333]
        @testset "CPA" begin
            system = CPA(["ethanol", "benzene"])
            @test Clapeyron.a_assoc(system, V, T, z) ≈ -1.1575210505284332 rtol = 1e-6
            test_gibbs_duhem(system, V, T, z)
            test_scales(system)
            test_repr(system, str = ["RDF: Carnahan-Starling (original CPA)"])

            model1 = CPA(["C3", "C4"]; userlocations = (;
                Mw = [44.097, 58.124],
                Tc = [369.83, 425.18],
                a = [9.11875, 13.14274],
                b = [0.057834, 0.072081],
                c1 = [0.6307, 0.70771],
                epsilon_assoc = nothing,
                bondvol = nothing))
            @test model1 isa CPA
            GC.gc()

            #597
            T597 = 351.03014827873614
            y597 = [1.0, 1.0674702898962479e-31, 3.5750339860758175e-31, 5.826495944830307e-32]
            V597 = 1e-3
            model597_all = CPA(["water", "methanol", "ethanol", "benzene"])
            model597_1 = CPA("water")
            eos(model597_1, V597, T597) ≈ eos(model597_all, V597, T597, y597)
        end

        @testset "sCPA" begin
            system = sCPA(["water", "carbon dioxide"])
            test_repr(system, str = ["RDF: Kontogeorgis (s-CPA)"])
            @test Clapeyron.a_assoc(system, V, T, z) ≈ -1.957518287413705 rtol = 1e-6
            GC.gc()
        end
    end
end

@testset "COFFEE radial dipole integral" begin
    # Independent reference: integrate the translated Cartesian dipole
    # potential directly, without the antiderivative.
    function radial_reference(d, ξ1, ξ2, γ)
        u1 = (sqrt(1-ξ1^2), zero(ξ1), ξ1)
        u2 = (sqrt(1-ξ2^2)*cos(γ), sqrt(1-ξ2^2)*sin(γ), ξ2)
        dot3(u, v) = sum(u .* v)
        return Clapeyron.Solvers.integral21(1.0, 1.5) do r
            w = (d*(u1[1]-u2[1]), d*(u1[2]-u2[2]), r+d*(u1[3]-u2[3]))
            w2 = dot3(w, w)
            (dot3(u1, u2)-3*dot3(u1, w)*dot3(u2, w)/w2)/(w2*sqrt(w2))
        end
    end
    for args in ((0.0, 0.2, -0.6, 0.73), (1e-12, 0.2, -0.6, 0.73),
        (1e-8, 0.2, -0.6, 0.73), (0.15, 0.2, 0.2, 0.0),
        (0.15, 0.2, 0.2+1e-9, 1e-8), (0.15, 1.0, -1.0, 1.1),
        (0.15, -1.0, 1.0, 1.1), (0.15, -0.94, 0.97, 2.1),
        (0.25, 0.2, -0.6, 0.73), (0.8, -0.9, 0.9, π/2),
        (0.95, -0.9, 0.9, π/2))
        @test Clapeyron.∫odr(args...) ≈ radial_reference(args...) rtol=1e-12 atol=1e-14
    end
end

@testset "COFFEE" begin
    @printline
    let T = 298.15, V = 1e-4, z = Clapeyron.SA[1.0]
        @testset "COFFEE" begin
            system = COFFEE(["a1"]; userlocations = (;
                Mw = [1.0],
                segment = [1.0],
                sigma = [3.0;;],
                epsilon = [300.0;;],
                lambda_r = [12;;],
                lambda_a = [6;;],
                shift = [3*0.15],
                dipole = [2.0*1.0575091914494172]))
            @test Clapeyron.a_ff(system, V, T, z) ≈ -2.3889723633885107 rtol = 1e-6
            @test Clapeyron.a_nf(system, V, T, z) ≈ -0.7418363729609996 rtol = 1e-6

            # The full near-field Helmholtz term approaches the unshifted
            # fluid as the displacement goes to zero.
            original_shift = system.params.shift.values[1]
            system.params.shift.values[1] = 0.0
            near_field = Clapeyron.a_nf(system, V, T, z)
            system.params.shift.values[1] = 3e-22
            @test Clapeyron.a_nf(system, V, T, z) ≈ near_field rtol=1e-10
            system.params.shift.values[1] = original_shift
            test_gibbs_duhem(system, V, T, z)
        end
    end
end
GC.gc()
@printline
