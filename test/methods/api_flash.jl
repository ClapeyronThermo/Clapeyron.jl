@testset "pure saturation type stability" begin
    model_r = PCSAFT("methanol")
    method = Clapeyron.ChemPotVSaturation()
    T = 313.15
    z = Clapeyron.SA[1.0]
    B = Clapeyron.second_virial_coefficient(model_r, T, z)

    @test @inferred(Clapeyron.second_virial_coefficient(model_r, T)) isa Float64
    @test @inferred(Clapeyron.liquid_pressure_from_virial(model_r, T, z, B)) isa Float64
    @test @inferred(Clapeyron.x0_sat_pure_near0(model_r, T, z, B = B)) isa NTuple{3, Float64}
    @test @inferred(Clapeyron.coexistence_volumes_bracketed(model_r, T, z, 1.01*Clapeyron.lb_volume(model_r, T, z), -2B, nothing))[1].v isa Float64
    @test @inferred(Clapeyron.x0_sat_pure_virial(model_r, T)) isa NTuple{3, Float64}
    @test @inferred(saturation_pressure(model_r, T, method)) isa NTuple{3, Float64}
end

@testset verbose = true "Tp flash algorithms" begin
    #this is a VLLE equilibria
    system = PCSAFT(["water", "cyclohexane", "propane"])
    T = 298.15
    p = 1e5
    z = [0.333, 0.333, 0.334]

    @testset "RR Algorithm" begin
        method = RRTPFlash()
        @test Clapeyron.tp_flash(system, p, T, z, method)[3] ≈ -6.539976318817461 rtol = 1e-6

        #=
        Test deprecated
        The PR tests in MichelsenTPFlash (#454) already test this
        #test for initialization when K suggests single phase but it could be solved supposing bubble or dew conditions.
        substances = ["water", "methanol", "propyleneglycol","methyloxirane"]
        pcp_system = PCPSAFT(substances)
        res = Clapeyron.tp_flash2(pcp_system, 25_000.0, 300.15, [1.0, 1.0, 1.0, 1.0], RRTPFlash())
        @test res.data.g ≈ -8.900576759774916 rtol = 1e-6

        =#
        #https://julialang.zulipchat.com/#narrow/channel/265161-Clapeyron.2Ejl/topic/The.20meaning.20of.20subcooled.20liquid.20flash.20results
        z_zulip1 = [0.25, 0.25, 0.25, 0.25]
        p_zulip1 = 1e5
        model_zulip1 = PR(["IsoButane", "n-Butane", "n-Pentane", "n-Hexane"])
        #bubble_temperature(model, p, z) # 282.2827723244425 K
        res1 = Clapeyron.tp_flash2(model_zulip1, p_zulip1, 282.2, z_zulip1, RRTPFlash(equilibrium = :vle))
        res2 = Clapeyron.tp_flash2(model_zulip1, p_zulip1, 282.3, z_zulip1, RRTPFlash(equilibrium = :vle))

        if Clapeyron.numphases(res1) == 2
            @test !is_active_phase(res1, 2)
            @test Clapeyron.numphases(res1, true) == 1
            @test res1.volumes[1] ≈ 0.00010665596678830227 rtol = 1e-6
        else
            @test res1.volumes[1] ≈ 0.00010665596678830227 rtol = 1e-6
        end
        @test collect(each_active_phase_index(res1)) == [1]
        @test collect(each_active_phase_index(res2)) == [1, 2]
        @test Clapeyron.numphases(res2) == 2
        @test res2.fractions[1] ≈ 0.9991083897702745 rtol = 1e-6

        #test that index reduction returns a model with the correct number of components
        respure = Clapeyron.tp_flash2(model_zulip1, p_zulip1, 282.3, [1.0, 0.0, 0.0, 0.0], RRTPFlash(equilibrium = :vle))
        @test collect(each_active_phase_index(respure)) == [2]
        @test respure.compositions[1] ≈ [1.0, 0.0, 0.0, 0.0]

        #https://julialang.zulipchat.com/#narrow/channel/265161-Clapeyron.2Ejl/topic/The.20meaning.20of.20subcooled.20liquid.20flash.20results/near/534216551
        model_zulip2 = PR(["n-butane", "n-pentane", "n-hexane", "n-heptane"])
        res3 = Clapeyron.tp_flash2(model_zulip2, 1e5, 450, z_zulip1, RRTPFlash(equilibrium = :vle))
        res3_pt = Clapeyron.PT.flash(model_zulip2, 1e5, 450, z_zulip1, RRTPFlash(equilibrium = :vle))
        if Clapeyron.numphases(res3) == 2
            @test !is_active_phase(res3, 1)
            @test res3.volumes[2] ≈ 0.03683358805181434 rtol = 1e-6
            @test res3.volumes[2] ≈ res3_pt.volumes[2]
        else
            @test res3.volumes[2] ≈ 0.03683358805181434 rtol = 1e-6
        end
    end

    GC.gc()

    @testset "DE Algorithm" begin
        #VLLE eq
        @test Clapeyron.tp_flash(system, p, T, z, DETPFlash(numphases = 3))[3] ≈ -6.759674475174073 rtol = 1e-12
        #LLE eq with activities
        act_system = UNIFAC(["water", "cyclohexane", "propane"])
        flash0 = Clapeyron.tp_flash(act_system, p, T, [0.5, 0.5, 0.0], DETPFlash(equilibrium = :lle))
        act_x0 = activity_coefficient(act_system, p, T, flash0[1][1, :]) .* flash0[1][1, :]
        act_y0 = activity_coefficient(act_system, p, T, flash0[1][2, :]) .* flash0[1][2, :]
        @test Clapeyron.dnorm(act_x0, act_y0) < 1e-5
        flash_RR = Clapeyron.tp_flash(act_system, p, T, [0.5, 0.5, 0.0], RRTPFlash(equilibrium = :lle))
        @test flash0[3] ≈ flash_RR[3] rtol = 1e-11
    end

    @testset "Multiphase duplicate removal: phase count" begin
        # The two-phase PR state used below, with its liquid phase duplicated.
        # Test removal directly: no optimizer search or external fixture file.
        model_dup = PR(["IsoButane", "n-Butane", "n-Pentane", "n-Hexane"])
        p_dup, T_dup = 1e5, 284.4
        x_dup = [0.22207665084342074, 0.2374113008465883,
            0.2658557804182571, 0.27465626789173386]
        y_dup = [0.4973665831146864, 0.36152041533328994,
            0.10953725669913524, 0.03157574485288829]
        beta_dup = [0.8985674887337903, 0.10143251126620967]
        vl_dup = volume(model_dup, p_dup, T_dup, x_dup; phase = :liquid)
        vv_dup = volume(model_dup, p_dup, T_dup, y_dup; phase = :vapour)
        result_dup = Clapeyron.FlashResult(p_dup, T_dup,
            [copy(x_dup), copy(x_dup), copy(y_dup)],
            [beta_dup[1]/2, beta_dup[1]/2, beta_dup[2]],
            [vl_dup, vl_dup, vv_dup]; sort = false)
        z_dup = sum(result_dup.fractions .* result_dup.compositions)
        @test Clapeyron.findfirst_duplicate_phases(result_dup, false) == (1, 2)
        # After the duplicate is merged, strategy B must use the new count.
        # With the stale count this call throws BoundsError at phase index 3.
        Clapeyron._remove_phases!(model_dup, p_dup, T_dup, z_dup,
            (result_dup, Ref(0)), nothing, nothing)
        @test Clapeyron.numphases(result_dup) == 2
        @test result_dup.fractions ≈ beta_dup
        @test all(isapprox.(result_dup.compositions, [x_dup, y_dup]))
        @test result_dup.volumes ≈ [vl_dup, vv_dup]
        @test maximum(abs.(sum(result_dup.fractions .* result_dup.compositions) .- z_dup)) < 1e-12
    end

    @testset "MultiPhaseTPFlash: initial phases capped at the number of components" begin
        m_cap = SRK(["methane", "hydrogen sulfide"])
        Clapeyron.set_k!(m_cap, [0 0.08; 0.08 0])
        p_cap, T_cap, z_cap = 4052000.0, 190.0, [0.5, 0.5]
        r_cap = Clapeyron.tp_flash2(m_cap, p_cap, T_cap, z_cap, MultiPhaseTPFlash(full_tpd = true))
        @test Clapeyron.numphases(r_cap) <= 2 && all(isfinite, r_cap.fractions)
        @test maximum(abs.(sum(r_cap.fractions .* r_cap.compositions) .- z_cap)) < 1e-10
        # the stable split (Michelsen & Mollerup 2007, p. 294)
        @test r_cap.fractions ≈ [0.51771985, 0.48228015] atol = 1e-6
        r3_cap = Clapeyron.tp_flash2(m_cap, p_cap, T_cap, z_cap, MultiPhaseTPFlash(n0 = [[0.9, 0.1], [0.5, 0.5], [0.1, 0.9]]))
        @test Clapeyron.numphases(r3_cap) <= 2 && all(isfinite, r3_cap.fractions)
    end

    @testset "Multiphase algorithm" begin
        #standard 3-phase system
        res1 = Clapeyron.tp_flash2(system, p, T, z, MultiPhaseTPFlash())
        @test Clapeyron.numphases(res1) == 3
        @test res1.data.g ≈ -6.759674475175065 rtol = 1e-6

        #hard system, 2 phases
        system2 = PR(["IsoButane", "n-Butane", "n-Pentane", "n-Hexane"])
        res2 = Clapeyron.tp_flash2(system2, 1e5, 284.4, [1, 1, 1, 1]*0.25, MultiPhaseTPFlash())
        @test Clapeyron.numphases(res2) == 2

        @test res2.data.g ≈ -6.618441125949686 rtol = 1e-6

        #same standard 3-phase system, but with activities
        system3 = UNIFAC(["water", "cyclohexane", "propane"], puremodel = DIPPR101Sat)
        res3 = Clapeyron.tp_flash2(system3, p, T, z, MultiPhaseTPFlash())
        @test Clapeyron.numphases(res3) == 3
        @test minimum(res3.fractions) ≈ 0.3126977407489071 rtol = 1e-6
        @test maximum(res3.fractions) ≈ 0.3651942931943334 rtol = 1e-6
        #@test res3.fractions ≈ [0.3126977407489071, 0.3221079660567595, 0.3651942931943334] rtol = 1e-6

        #issue #546
        system4 = EOS_CG(["carbon dioxide", "water"])
        res4 = Clapeyron.tp_flash2(system4, 1e6, 293.15, [0.5, 0.5], MultiPhaseTPFlash())
        @test res4.fractions ≈ [0.5025679516689612, 0.4974320483310388] rtol = 1e-6

        system5 = PR(["carbon dioxide", "methane", "n-hexadecane", "water"];
            userlocations = (; Tc = [304.21, 190.56, 717.00, 647.14], Pc = [7.383e6, 4.599e6, 1.419e6, 22.064e6],
                acentricfactor = [0.224, 0.011, 0.742, 0.344], Mw = [44.01, 16.04, 226.44, 18.02],
                k = [0.0 0.105 0.15 0.19; 0.105 0.0 0.05 0.50; 0.15 0.05 0.0 0.50; 0.19 0.50 0.50 0.0]),
            verbose = false)

        #issue #664
        res5 = Clapeyron.tp_flash2(system5, 5.0e6, 255.0, [0.45, 0.20, 0.20, 0.15], MultiPhaseTPFlash(full_tpd = true))
        @test Clapeyron.numphases(res5) == 4
        @test sort(res5.fractions) ≈ [0.14990685987798616, 0.17376650632566737, 0.21974739915846742, 0.4565792346378791] rtol = 1e-6
    end

    @testset "MultiPhaseTPFlash: results do not depend on scratch buffers, repeated calls identical" begin
        pr4_dem = PR(["methane", "carbon dioxide", "butane", "water"])
        Clapeyron.set_k!(pr4_dem, [0 0.10 0.022 0.50; 0.10 0 0.12 0.19; 0.022 0.12 0 0.48; 0.50 0.19 0.48 0])
        p_dem, T_dem, z_dem = 200e5, 445.0, [0.30, 0.10, 0.20, 0.40]
        function ss_with_fill(v)
            cache = Clapeyron.tp_flash_multi_cache(pr4_dem, p_dem, T_dem, z_dem)
            r0 = Clapeyron.pt_flash_x0(pr4_dem, p_dem, T_dem, z_dem, MultiPhaseTPFlash())
            res = Clapeyron.FlashResult([copy(r0.compositions[1]), copy(r0.compositions[2])], collect(r0.fractions), collect(r0.volumes), Clapeyron.FlashData(p_dem, T_dem))
            idx = Ref(0)
            Clapeyron.set_idx_vapour!(idx, pr4_dem, r0)
            Clapeyron.resize_cache!(cache, 2)
            foreach(b -> fill!(b, v), cache[2][8])               # the DEM buffers
            ok = Clapeyron.tp_flash_multi_ss!(pr4_dem, p_dem, T_dem, z_dem, (res, idx), cache[2], MultiPhaseTPFlash())
            return ok, res
        end
        (oka, a), (okb, b) = ss_with_fill(NaN), ss_with_fill(0.0)
        @test oka == okb
        @test a.fractions == b.fractions && a.compositions == b.compositions && a.volumes == b.volumes
        # PR N2/C1/C2/nC4/nC5 near-dew gas (CoolProp test suite constants, kij = 0): repeated calls bit-identical
        cp5 = PR(["nitrogen", "methane", "ethane", "butane", "pentane"]; userlocations = (; Tc = [126.192, 190.564, 305.322, 425.125, 469.7000000000001],
            Pc = [3395800.0, 4599200.0, 4872200.0, 3796000.0, 3370000.0], acentricfactor = [0.0372, 0.01142, 0.099, 0.200810094644, 0.251],
            Mw = [28.01348, 16.0428, 30.06904, 58.1222, 72.14878], k = zeros(5, 5)), alpha_userlocations = (; acentricfactor = [0.0372, 0.01142, 0.099, 0.200810094644, 0.251]))
        rs = [Clapeyron.tp_flash2(cp5, 3e5, 220.0, [0.3797, 0.3225, 0.278, 0.0014, 0.0184], MultiPhaseTPFlash()) for _ in 1:6]
        @test all(r -> r.fractions == rs[1].fractions && r.compositions == rs[1].compositions && r.volumes == rs[1].volumes, rs)
        @test rs[1].fractions ≈ [0.019211306, 0.98078869] atol = 1e-8
    end

    @testset "Issue 664: pressure-consistent multiphase acceptance" begin
        # Public reproducer: https://github.com/ClapeyronThermo/Clapeyron.jl/issues/664
        model664 = PR(["carbon dioxide", "methane", "n-hexadecane", "water"];
            userlocations = (; Tc = [304.21, 190.56, 717.00, 647.14],
                Pc = [7.383e6, 4.599e6, 1.419e6, 22.064e6],
                acentricfactor = [0.224, 0.011, 0.742, 0.344],
                Mw = [44.01, 16.04, 226.44, 18.02],
                k = [0.0 0.105 0.15 0.19; 0.105 0.0 0.05 0.50;
                    0.15 0.05 0.0 0.50; 0.19 0.50 0.50 0.0]))
        p664, T664, z664 = 5.0e6, 255.0, [0.45, 0.20, 0.20, 0.15]
        g664(x) = gibbs_free_energy(model664, p664, T664, x) / sum(x)
        lnf664(x) = log.(x .* fugacity_coefficient(model664, p664, T664, x))
        # This known negative-TPD trial is used only to test the split helper and
        # validate the final answer, never to initialize the multiphase flash.
        trial664 = [0.869873335328373, 0.12921778683587917,
            0.000504592825716525, 0.00040428501003120877]
        oil664 = [0.4843100904810624, 0.13604393773657125,
            0.3796045140389636, 4.14577434027901e-5]
        split664 = Clapeyron.split_phase_tpd(model664, p664, T664,
            oil664, trial664, :liquid, :liquid)
        expected_delta664 = (sum(split664.fractions .* g664.(split664.compositions)) - g664(oil664)) /
                            (Clapeyron.Rgas(model664)*T664)
        @test split664.data.g < -1e-6
        @test split664.data.g ≈ expected_delta664 atol = 1e-10
        @test maximum(abs.(sum(split664.fractions .* split664.compositions) .- oil664)) < 1e-12
        result664 = Clapeyron.tp_flash2(model664, p664, T664, z664,
            MultiPhaseTPFlash(full_tpd = true))
        @test length(result664.fractions) == 4
        @test minimum(result664.fractions) > 0
        @test maximum(abs.(sum(result664.fractions .* result664.compositions) .- z664)) < 1e-7
        ref664 = lnf664(result664.compositions[1])
        @test maximum(maximum(abs.(lnf664(x) .- ref664)) for x in result664.compositions) < 1e-6
        @test sum(trial664 .* (lnf664(trial664) .- ref664)) > -1e-6
    end

    @testset "MultiPhaseTPFlash: a lone remaining phase is the feed" begin
        m_lone = PR(["methane", "nonane", "water"])
        p_lone, T_lone, z_lone = 240e5, 310.0, [0.4, 0.2, 0.4]
        r_lone = Clapeyron.tp_flash2(m_lone, p_lone, T_lone, z_lone, MultiPhaseTPFlash())  # liquid-liquid
        @test Clapeyron.numphases(r_lone) == 2
        @test r_lone.fractions ≈ [0.39154956, 0.60845044] atol = 1e-6
        @test maximum(abs.(sum(r_lone.fractions .* r_lone.compositions) .- z_lone)) < 1e-10
        x1_lone, x2_lone = [0.0001714116, 7.094633e-18, 0.9998286], [0.6572974, 0.3287038, 0.01399876]
        res_lone = Clapeyron.FlashResult(p_lone, T_lone, [copy(x1_lone), copy(x2_lone)], [1.0, 0.0], [2.149555e-5, 9.646284e-5]; sort = false)
        Clapeyron._remove_phases!(m_lone, p_lone, T_lone, z_lone, (res_lone, Ref(0)), nothing, MultiPhaseTPFlash())
        @test Clapeyron.numphases(res_lone) == 1
        @test res_lone.compositions[1] ≈ z_lone
        @test res_lone.fractions == [1.0]
        #a vapour trial split from the lone feed phase must carry the vapour label into the two-phase iteration (full_tpd start)
        m_lvl = SRK(["methane", "propane"])
        p_lvl, T_lvl, z_lvl = 1e5, 150.0, [0.7, 0.3]
        r_lvl = Clapeyron.tp_flash2(m_lvl, p_lvl, T_lvl, z_lvl, MultiPhaseTPFlash(full_tpd = true))
        @test Clapeyron.numphases(r_lvl) == 2
        if Clapeyron.numphases(r_lvl) == 2
            phase_lvl(v) = v == maximum(r_lvl.volumes) ? :vapour : :liquid
            lnf_lvl = [log.(r_lvl.compositions[k] .* fugacity_coefficient(m_lvl, p_lvl, T_lvl, r_lvl.compositions[k], phase = phase_lvl(r_lvl.volumes[k]))) for k in 1:2]
            @test maximum(abs.(lnf_lvl[1] .- lnf_lvl[2])) < 1e-8
            @test maximum(abs.(sum(r_lvl.fractions .* r_lvl.compositions) .- z_lvl)) < 1e-8
            @test maximum(abs.(r_lvl.compositions[1] .- r_lvl.compositions[2])) > 0.1
        end
    end

    GC.gc()

    @testset "Michelsen Algorithm" begin
        x0 = [0.9997755902156433, 0.0002244097843566859, 0.0]
        y0 = [6.425238373915699e-6, 0.9999935747616262, 0.0]
        method = MichelsenTPFlash(x0 = x0, y0 = y0, equilibrium = :lle)
        res0 = Clapeyron.tp_flash2(system, p, T, [0.5, 0.5, 0.0], method)
        @test Clapeyron.tp_flash(system, p, T, [0.5, 0.5, 0.0], method)[3] ≈ -7.577270350886795 rtol = 1e-6
        @test Clapeyron.tp_flash(system, p, T, [0.5, 0.5, 0.0], MichelsenTPFlash(flash_result = res0, equilibrium = :lle))[3] ≈ -7.577270350886795 rtol = 1e-6
        method2 = MichelsenTPFlash(x0 = x0, y0 = y0, equilibrium = :lle, ss_iters = 4, second_order = false)
        @test Clapeyron.tp_flash(system, p, T, [0.5, 0.5, 0.0], method2)[3] ≈ -7.577270350886795 rtol = 1e-6

        method3 = MichelsenTPFlash(x0 = x0, y0 = y0, equilibrium = :lle, ss_iters = 4, second_order = true)
        @test Clapeyron.tp_flash(system, p, T, [0.5, 0.5, 0.0], method3)[3] ≈ -7.577270350886795 rtol = 1e-6

        @testset "#454" begin
            mix = PR(["n-butane", "n-pentane", "n-hexane", "n-heptane"];
                #idealmodel=AlyLeeIdeal,
                userlocations = (;
                    Tc             = [425.12, 469.7, 507.6, 540.2],
                    Pc             = [37.96e5, 33.7e5, 30.25e5, 27.4e5],
                    Mw             = [58.1234, 72.15028, 86.17716, 100.20404],
                    acentricfactor = [0.200164, 0.251506, 0.301261, 0.349469],
                    k              = [
                    0.0 0.0174 -0.0056 0.0033
                    0.0174 0.0 -0.00071726 0.0074
                    -0.0056 -0.00071726 0.0 -0.0078
                    0.0033 0.0074 -0.0078 0.0],
                    l              = zeros(4, 4),
                ),
            )

            res1 = Clapeyron.tp_flash2(mix, 153_823.0, 321.9670623578307, [0.007682, 0.9923, 1.517e-17, 1.918e-31], RRTPFlash(equilibrium = :vle))
            @test res1.compositions[1] ≈ [0.0023666624484214222, 0.9976333375515787, 0.0, 0.0] rtol = 1e-6

            res2 = Clapeyron.tp_flash2(mix, 701739.83, 430.74, [2.984e-14, 0.0615, 3.48, 2.059], RRTPFlash(equilibrium = :vle))
            @test res2.compositions[1] ≈ [5.306960867808201e-15, 0.010962897986743346, 0.6212133688148559, 0.3678237331983954] rtol = 1e-6

            res3 = Clapeyron.tp_flash2(mix, 1.985550610608908e6, 416.6628781711617, [55.461373286206445, 0.09264900343401582, 7.265116936961075e-9, 8.855321114218425e-14], RRTPFlash(equilibrium = :vle))
            @test iszero(res3.fractions[1])
            @test res3.fractions[2] ≈ 55.554022296905664

            res4 = Clapeyron.tp_flash2(mix, 5.35202e5, 393.265, [36.495044786426966, 0.005798955283355085, 1.9416516061189107e-10, 2.0015179988524742e-15], RRTPFlash(equilibrium = :vle))
            @test iszero(res4.fractions[1])
            @test res4.fractions[2] ≈ 36.50084374190448

            res5 = Clapeyron.tp_flash2(mix, 442595.31887270656, 318.91991913774194, [18.697907101753938, 9.208988950434023e-8, 2.317361697667793e-22, 1.9317538045050555e-32], RRTPFlash(equilibrium = :vle))
            @test res5.fractions[1] ≈ 18.69790719384074 rtol = 1e-4

            res6 = Clapeyron.tp_flash2(mix, 2.2099578494144413e6, 464.63699168781847, [2.7561794126981888e-6, 55.964211412167195, 12.860133735598001, 1.0819681996211576], MichelsenTPFlash(equilibrium = :vle))
            @test res6.fractions[2] ≈ 69.90631610356577

            res7 = Clapeyron.tp_flash2(mix, 505777.32016068726, 323.9598978773458, [75.83064821431964, 6.148759359393775e-10, 0, 0], MichelsenTPFlash(equilibrium = :vle))
            @test res7.fractions[1] ≈ 75.83064821493451

            #test that we don't use LLE,even if equilibrium is unknown, when VLE initial point suggests vapour phase
            mix8 = cPR(["ethane", "propane"])
            res8 = Clapeyron.tp_flash2(mix8, 1e5, 300.0, [0.5, 0.5], MichelsenTPFlash())
            @test iszero(res8.fractions[1])
        end
    end
    GC.gc()

    @testset "Michelsen Algorithm, nonvolatiles/noncondensables support" begin
        system = PCSAFT(["hexane", "ethanol", "methane", "decane"])
        T = 320.0  # K
        p = 1e5  # Pa
        z = [0.25, 0.25, 0.25, 0.25]
        x0 = [0.3, 0.3, 0.0, 0.4]
        y0 = [0.2, 0.2, 0.6, 0.0]

        method_normal = MichelsenTPFlash(x0 = x0, y0 = y0, second_order = true)
        @test Clapeyron.tp_flash(system, p, T, z, method_normal)[1] ≈
              [0.291924 0.306002 0.00222251 0.399851
            0.181195 0.158091 0.656644 0.00406898] rtol = 1e-6
        GC.gc()

        method_nonvolatiles = MichelsenTPFlash(x0 = x0, y0 = y0, ss_iters = 1, second_order = true, nonvolatiles = ["decane"])
        @test Clapeyron.tp_flash(system, p, T, z, method_nonvolatiles)[1] ≈
              [0.291667 0.305432 0.00223826 0.400663
            0.180861 0.15802 0.661119 0.0] rtol = 2e-6
        GC.gc()

        method_noncondensables = MichelsenTPFlash(x0 = x0, y0 = y0, ss_iters = 1, second_order = false, noncondensables = ["methane"])
        @test Clapeyron.tp_flash(system, p, T, z, method_noncondensables)[1] ≈
              [0.292185 0.306475 0.0 0.40134
            0.181452 0.158233 0.65623 0.00408481] rtol = 1e-6
        GC.gc()

        method_both = MichelsenTPFlash(x0 = x0, y0 = y0, ss_iters = 1, second_order = false, noncondensables = ["methane"], nonvolatiles = ["decane"])
        @test Clapeyron.tp_flash(system, p, T, z, method_both)[1] ≈
              [0.291928 0.3059 0.0 0.402171
            0.181116 0.158162 0.660722 0.0] rtol = 1e-6
        GC.gc()

        #water-oxygen system, non-condensables
        model_a_ideal = CompositeModel(["water", "oxygen"], liquid = RackettLiquid, gas = BasicIdeal, saturation = DIPPR101Sat)
        @test Clapeyron.tp_flash(model_a_ideal, 134094.74892634258, 70 + 273.15, [18500.0, 24.08], noncondensables = ["oxygen"])[1] ≈
              [1.0 0.0;
            0.23252954843762222 0.7674704515623778] rtol = 1e-6

        #403
        model403 = PCSAFT(["water", "carbon dioxide"])
        res = Clapeyron.tp_flash2(model403, 1e5, 323.15, [0.5, 0.5], MichelsenTPFlash(nonvolatiles = ["water"]))
        @test res.compositions[2] ≈ [0.0, 1.0]
        @test res.compositions[1] ≈ [0.999642, 0.000358065] rtol = 1e-6
    end

    @testset "Michelsen Algorithm, activities" begin
        #example from https://github.com/ClapeyronThermo/Clapeyron.jl/issues/144
        system = UNIFAC(["water", "hexane"])
        alg1 = MichelsenTPFlash(
            equilibrium = :lle,
            K0 = [0.00001/0.99999, 0.99999/0.00001],
        )

        flash1 = tp_flash(system, 101325, 303.15, [0.5, 0.5], alg1)
        act_x1 = activity_coefficient(system, 101325, 303.15, flash1[1][1, :]) .* flash1[1][1, :]
        act_y1 = activity_coefficient(system, 101325, 303.15, flash1[1][2, :]) .* flash1[1][2, :]
        @test Clapeyron.dnorm(act_x1, act_y1) < 1e-8

        alg2 = RRTPFlash(
            equilibrium = :lle,
            x0 = [0.99999, 0.00001],
            y0 = [0.00001, 0.00009],
        )
        flash2 = tp_flash(system, 101325, 303.15, [0.5, 0.5], alg2)
        act_x2 = activity_coefficient(system, 101325, 303.15, flash2[1][1, :]) .* flash2[1][1, :]
        act_y2 = activity_coefficient(system, 101325, 303.15, flash2[1][2, :]) .* flash2[1][2, :]
        @test Clapeyron.dnorm(act_x2, act_y2) < 1e-8

        #test K0_lle_init initialization
        alg3 = RRTPFlash(
            equilibrium = :lle,
        )
        flash3 = tp_flash(system, 101325, 303.15, [0.5, 0.5], alg3)
        act_x3 = activity_coefficient(system, 101325, 303.15, flash3[1][1, :]) .* flash3[1][1, :]
        act_y3 = activity_coefficient(system, 101325, 303.15, flash3[1][2, :]) .* flash3[1][2, :]
        @test Clapeyron.dnorm(act_x3, act_y3) < 1e-8

        #test combinations of Activity + CompositeModel
        system_fluid = CompositeModel(["water", "hexane"], gas = BasicIdeal, liquid = RackettLiquid, saturation = LeeKeslerSat)
        system_cc = CompositeModel(["water", "hexane"], liquid = UNIFAC, fluid = system_fluid)
        flash3 = tp_flash(system_cc, 101325, 303.15, [0.5, 0.5], alg2)
        act_x3 = activity_coefficient(system_cc, 101325, 303.15, flash3[1][1, :]) .* flash3[1][1, :]
        act_y3 = activity_coefficient(system_cc, 101325, 303.15, flash3[1][2, :]) .* flash3[1][2, :]
        @test Clapeyron.dnorm(act_x3, act_y3) < 1e-8

        #running the vle part
        if hasfield(UNIFAC, :puremodel)
            model_vle = UNIFAC(["octane", "heptane"], puremodel = cPR)
        else
            model_vle = CompositeModel(["octane", "heptane"], liquid = UNIFAC, fluid = cPR)
        end
        flash4 = tp_flash(model_vle, 2500.0, 300.15, [0.9, 0.1], MichelsenTPFlash())

        @test flash4[1] ≈
              [0.9239684120579815 0.07603158794201849;
            0.793479931206839 0.20652006879316098] rtol = 1e-6
        #test equality of activities does not make sense in VLE

        #https://github.com/ClapeyronThermo/Clapeyron.jl/issues/599#issuecomment-4828372077
        m = UNIFAC(["water", "methanol", "ethanol", "benzene"]; puremodel = PR)
        K = zeros(4)
        wrapp = Clapeyron.__tpflash_cache_model(m, p, 300.0, fill(0.25, 4), :vle)
        Clapeyron.suggest_K!(K, wrapp, 1e5, 300.0, fill(0.25, 4))
        @test maximum(K) < 1
    end

    @testset "Michelsen Algorithm, CompositeModel" begin
        p, T, z = 101325.0, 85+273.0, [0.2, 0.8]
        system = CompositeModel(["water", "ethanol"], gas = BasicIdeal, liquid = RackettLiquid, saturation = LeeKeslerSat) #ideal gas + rackett + lee kesler saturation correlation
        @test Clapeyron.tp_flash(system, p, T, z, MichelsenTPFlash())[1] ≈
              [0.3618699659002134 0.6381300340997866
            0.17888243361092543 0.8211175663890746] rtol = 1e-6

        #it works, somehow, with less precision
        @test Clapeyron.tp_flash(system, p, T, z, MichelsenTPFlash(ss_iters = 0))[1] ≈
              [0.3618699698927814 0.6381300301072186;
            0.17888243310648602 0.821117566893514] rtol = 1e-6
    end

    @testset "Michelsen Algorithm in Implicit AD" begin
        admodel = cPR(["ethane", "propane"])
        function dflash(t)
            T = 200*t
            res = Clapeyron.tp_flash2(admodel, 1e5, T, [0.5, 0.5])
            return res.volumes[2]
        end
        #=

        julia> Clapeyron.tp_flash2(admodel,1e5,200.0,[0.5,0.5])
        Flash result at T = 200.0, p = 100000.0 with 2 phases:
        (x = [0.407352, 0.592648], β = 0.799439, v = 6.10901e-5)
        (x = [0.869296, 0.130704], β = 0.200561, v = 0.0161798)

        julia> Clapeyron.tp_flash2(admodel,1e5,300.0,[0.5,0.5])
        Flash result at T = 300.0, p = 100000.0 with 2 phases:
        (x = [0.5, 0.5], β = 0.0, v = 0.0246478)
        (x = [0.5, 0.5], β = 1.0, v = 0.0246478)
        =#

        @test Clapeyron.Solvers.derivative(dflash, 1.0) ≈ testutils_fd_derivative(dflash, 1.0) rtol = 1e-5
        @test Clapeyron.Solvers.derivative(dflash, 1.5) ≈ testutils_fd_derivative(dflash, 1.5) rtol = 1e-5

        #pressure as the dual variable with a Float64 temperature (and the reverse), two phases at 200 K, 1 bar.
        #Central differences with a relative step of 1e-4: their truncation error, estimated from the difference to the
        #central difference at twice the step, is at most 1.4e-6 relative (vapour fraction in T).
        flash_p(s) = Clapeyron.tp_flash2(admodel, 1e5*s, 200.0, [0.5, 0.5], MichelsenTPFlash())
        flash_T(s) = Clapeyron.tp_flash2(admodel, 1e5, 200.0*s, [0.5, 0.5], MichelsenTPFlash())
        for f in (flash_p, flash_T), g in (r -> r.fractions[2], r -> r.compositions[1][1], r -> r.volumes[2])
            fs(s) = g(f(s))
            @test Clapeyron.Solvers.derivative(fs, 1.0) ≈ testutils_fd_derivative(fs, 1.0) rtol = 1e-5
        end
    end

    @testset "Implicit AD keeps the vapour index of the result" begin
        FD = Clapeyron.ForwardDiff
        #PR methane/CO2/butane/water. Two phases: ethane/propane at 200 K, 1 bar, and this mixture at 20 bar, 300 K;
        #three phases: this mixture at 10 bar, 300 K, which MultiPhaseTPFlash gives (the other methods give two). The
        #vapour phase of the primal result of MultiPhaseTPFlash at 200 K, 1 bar is the first one: the phases of the
        #result under ForwardDiff are in order of volume, and the vapour index follows
        symk(n, pairs) = (k = zeros(n, n); for ((i, j), v) in pairs
            k[i, j] = v
            k[j, i] = v
        end; k)
        m4 = PR(["methane", "carbon dioxide", "butane", "water"])
        Clapeyron.set_k!(m4, symk(4, [(1, 2)=>0.10, (1, 3)=>0.022, (1, 4)=>0.50, (2, 3)=>0.12, (2, 4)=>0.19, (3, 4)=>0.48]))
        z4 = [0.3, 0.1, 0.2, 0.4]
        m2 = PR(["ethane", "propane"])
        states = ((m2, 1e5, 200.0, [0.5, 0.5]), (m4, 20e5, 300.0, z4), (m4, 10e5, 300.0, z4))
        nphases = Int[]
        for method in (MichelsenTPFlash(), MultiPhaseTPFlash(), RRTPFlash()), (model, p, T, z) in states
            r = Clapeyron.tp_flash2(model, p, T, z, method)
            push!(nphases, length(r.fractions))
            fT(T) = Clapeyron.tp_flash2(model, p, T, z, method)
            fp(p) = Clapeyron.tp_flash2(model, p, T, z, method)
            @test r.data.vapour_idx > 0
            @test fT(FD.Dual{typeof(FD.Tag(fT, Float64))}(T, 1.0)).data.vapour_idx == r.data.vapour_idx
            @test fp(FD.Dual{typeof(FD.Tag(fp, Float64))}(p, 1.0)).data.vapour_idx == r.data.vapour_idx
        end
        @test 2 in nphases && 3 in nphases
    end

    @testset "Implicit AD of a failed flash: NaN derivatives" begin
        FD = Clapeyron.ForwardDiff
        m2 = PR(["ethane", "propane"])
        z2 = [0.5, 0.5]
        #a NaN temperature or pressure gives a NaN result, and NaN derivatives (not 0)
        for method in (MichelsenTPFlash(), MultiPhaseTPFlash(), RRTPFlash())
            @test all(isnan, Clapeyron.tp_flash2(m2, 1e5, NaN, z2, method).fractions)
            @test isnan(Clapeyron.Solvers.derivative(T -> Clapeyron.tp_flash2(m2, 1e5, T, z2, method).fractions[1], NaN))
            @test isnan(Clapeyron.Solvers.derivative(p -> Clapeyron.tp_flash2(m2, p, 200.0, z2, method).fractions[1], NaN))
        end
    end

    @testset "Implicit AD of a single-phase result: zero-fraction phases" begin
        #PR methane/propane at 300 K, 10 bar is one vapour. With a dual pressure or temperature, the zero-fraction phase
        #keeps the composition and volume of the Float64 result (before: the feed and the volume of the active phase),
        #with zero partials; the derivatives of the active phase agree with central differences. A result with one
        #phase only (MultiPhaseTPFlash) is unchanged.
        FD = Clapeyron.ForwardDiff
        model = PR(["methane", "propane"])
        p, T, z = 10e5, 300.0, [0.5, 0.5]
        for method in (MichelsenTPFlash(), RRTPFlash(), MultiPhaseTPFlash())
            r = Clapeyron.tp_flash2(model, p, T, z, method)
            i = findfirst(!iszero, r.fractions)
            for f in (s -> Clapeyron.tp_flash2(model, p*s, T, z, method), s -> Clapeyron.tp_flash2(model, p, T*s, z, method))
                rd = f(FD.Dual{typeof(FD.Tag(f, Float64))}(1.0, 1.0))
                for k in eachindex(r.fractions)
                    k == i && continue
                    @test FD.value.(rd.compositions[k]) == r.compositions[k] && FD.value(rd.volumes[k]) == r.volumes[k]
                    @test all(iszero, FD.partials.(rd.compositions[k])) && iszero(FD.partials(rd.volumes[k]))
                end
                @test FD.value(rd.volumes[i]) ≈ r.volumes[i] rtol = 1e-12
                vs(s) = f(s).volumes[i]
                @test Clapeyron.Solvers.derivative(vs, 1.0) ≈ testutils_fd_derivative(vs, 1.0) rtol = 1e-5
            end
        end
    end

    @testset "Implicit AD with respect to the feed composition" begin
        #PR methane/propane with z = [s, 1 - s] (Σz = 1): two phases at 250 K, 50 bar and one vapour at 300 K, 10 bar.
        #In the binary two-phase state the phase compositions and volumes do not depend on z (phase rule) and the phase
        #fractions follow the lever rule, βₖ = (s - xⱼ₁)/(xₖ₁ - xⱼ₁): d/ds of each active phase's fraction, composition and
        #volume is checked against these exact values, because a finite difference of two converged flashes resolves
        #only their convergence noise. In the vapour state (no convergence noise) d/ds is checked against central
        #differences (step 1e-4), and dx₁/ds = 1. Before, a dual feed composition threw a TypeError in the primal flash,
        #where the primal feed is indexed with a Bool mask.
        model = PR(["methane", "propane"])
        for method in (MichelsenTPFlash(), RRTPFlash(), MultiPhaseTPFlash())
            f(s) = Clapeyron.tp_flash2(model, 50e5, 250.0, [s, 1 - s], method)
            r = f(0.5)
            ks = findall(!iszero, r.fractions)
            for k in ks
                j = ks[ks .!= k][1]
                Δx = r.compositions[k][1] - r.compositions[j][1]
                for (g, dg) in ((r -> r.fractions[k]/sum(r.fractions), 1/Δx), (r -> r.compositions[k][1], 0.0), (r -> r.volumes[k], 0.0))
                    @test Clapeyron.Solvers.derivative(s -> g(f(s)), 0.5) ≈ dg rtol = 1e-5 atol = 1e-6*abs(g(r))
                end
            end
            fv(s) = Clapeyron.tp_flash2(model, 10e5, 300.0, [s, 1 - s], method)
            rv = fv(0.5)
            for k in findall(!iszero, rv.fractions)
                for g in (r -> r.fractions[k]/sum(r.fractions), r -> r.compositions[k][1], r -> r.volumes[k])
                    fs(s) = g(fv(s))
                    @test Clapeyron.Solvers.derivative(fs, 0.5) ≈ testutils_fd_derivative(fs, 0.5) rtol = 1e-5 atol = 1e-6*abs(g(rv))
                end
                @test Clapeyron.Solvers.derivative(s -> fv(s).compositions[k][1], 0.5) ≈ 1 rtol = 1e-5 atol = 1e-6*abs(rv.compositions[k][1])
            end
        end
        #the primal values of a dual vector, indexed with a Bool mask
        @test Clapeyron.Solvers.primalval([Clapeyron.ForwardDiff.Dual(1.0, 2.0), Clapeyron.ForwardDiff.Dual(3.0, 4.0)])[[false, true]] == [3.0]
    end

    @testset "Convex envelope method" begin
        #no liquid root (v = Inf): the point must not enter the envelope with a meaningless g
        gl, vl, gv, vv = Clapeyron.cem_eval_point(PCSAFT(["methane", "ethane", "propane", "n-butane"]), 30e5, 250.0, [37, 21, 6, 0]/64, false)
        @test isnan(gl) && isfinite(gv)
        #VLE, cubic: CEM within the grid resolution, polished = Michelsen
        model = PR(["methane", "propane"])
        p, T, z = 30e5, 250.0, [0.5, 0.5]
        res_m = Clapeyron.tp_flash2(model, p, T, z, MichelsenTPFlash())
        @test Clapeyron.tp_flash2(model, p, T, z, CEMFlash(δ = 64, polish = nothing)).compositions[1][1] ≈ res_m.compositions[1][1] atol = 1/64
        @test Clapeyron.tp_flash2(model, p, T, z, CEMFlash(δ = 64)).compositions ≈ res_m.compositions rtol = 1e-6

        #LLE, activity model: phase diagram + lookup
        model = UNIFAC(["water", "hexane"])
        p, T = 1e5, 298.15
        diagram = phase_diagram(model, p, T, CEMPhaseDiagram(equilibrium = :lle))
        @test length(diagram.facets) == 1
        res_m = Clapeyron.tp_flash2(model, p, T, [0.5, 0.5], MichelsenTPFlash(equilibrium = :lle))
        @test Clapeyron.tp_flash2(model, p, T, [0.5, 0.5], CEMFlash(diagram = diagram)).compositions ≈ res_m.compositions rtol = 1e-6
        @test numphases(Clapeyron.tp_flash2(model, p, T, [0.001, 0.999], CEMFlash(diagram = diagram))) == 1
        @test Clapeyron.tp_flash2(model, p, T, [0.5, 0.5], CEMFlash(diagram = diagram)).data.solid_idx == -1
        @test res_m.data.solid_idx == 0
        @test_throws ArgumentError Clapeyron.tp_flash2(model, 2p, T, [0.5, 0.5], CEMFlash(diagram = diagram))

        #VLLE, activity model: three phase region, not found by MichelsenTPFlash
        model = UNIFAC(["water", "hexane", "ethanol"])
        p, T = 101325.0, 333.0
        diagram = phase_diagram(model, p, T, CEMPhaseDiagram(δ = 64))
        f3 = filter(f -> length(f.compositions) == 3, diagram.facets)
        @test length(f3) == 1 && sort(f3[1].states) == [:liquid, :liquid, :vapour]
        @test count(c -> length(c) == 3, Clapeyron.conodes(diagram)) == 1
        z = sum(f3[1].compositions)/3
        @test Clapeyron.tp_flash2(model, p, T, z, CEMFlash(diagram = diagram)).data.g < Clapeyron.tp_flash2(model, p, T, z, MichelsenTPFlash()).data.g
        @test numphases(Clapeyron.tp_flash2(model, p, T, z, CEMFlash(δ = 64))) == 3

        #SLE: pure solids
        model = CompositeModel([("1-decanol", ["CH3"=>1, "CH2"=>9, "OH (P)"=>1]), ("thymol", ["ACCH3"=>1, "ACH"=>3, "ACOH"=>1, "ACCH"=>1, "CH3"=>2])]; liquid = UNIFAC, solid = SolidHfus)
        p, T = 1e5, 275.0
        diagram = phase_diagram(model, p, T)
        @test all(f -> f.states == [:liquid, :solid], diagram.facets)
        @test getindex.(first.(getfield.(diagram.facets, :compositions)), 2) ≈ [sle_solubility(model, p, T, [1.0, 1.0]; solute = [s])[2] for s in ("1-decanol", "thymol")] atol = 1/256
        res = Clapeyron.tp_flash2(model, p, T, [0.5, 0.5], CEMFlash())
        @test res.data.solid_idx == 2 && Clapeyron.is_solid(res, 2) && !Clapeyron.is_solid(res, 1)
        @test res.compositions[2] ≈ [0.0, 1.0]
        @test_throws ArgumentError enthalpy(model, res)

        #SLE: stoichiometric solid between lattice points
        solid = SolidHfus(["1-decanol", "thymol", "cocrystal"]; userlocations = (Tm = [280.0, 324.2, 300.0], Hfus = [33670.0, 22010.0, 90000.0]))
        mapping = [(("1-decanol", 1),) => ("1-decanol", 1), (("thymol", 1),) => ("thymol", 1), (("1-decanol", 1), ("thymol", 2)) => ("cocrystal", 1)]
        model = CompositeModel([("1-decanol", ["CH3"=>1, "CH2"=>9, "OH (P)"=>1]), ("thymol", ["ACCH3"=>1, "ACH"=>3, "ACOH"=>1, "ACCH"=>1, "CH3"=>2])]; liquid = UNIFAC, solid = solid, mapping = mapping)
        T = 290.0
        facets = phase_diagram(model, p, T).facets
        @test sort([f.states for f in facets]) == [[:liquid, :solid], [:solid, :solid]]
        facet = only(filter(f -> :liquid in f.states, facets))
        @test facet.compositions[2] ≈ [1/3, 2/3]
        @test facet.compositions[1] ≈ sle_solubility(model, p, T, [1.0, 0.0]; solute = ["cocrystal"]) atol = 1/256
        @test numphases(Clapeyron.tp_flash2(model, p, T, [1/3, 2/3], CEMFlash())) == 1

        #SLE: Gibbs-based solid models
        model = CompositeModel(["water", "ethanol"]; liquid = UNIFAC, fluid = PR, solid = IAPWS06(), mapping = [(("water", 1),) => ("water", 1)])
        facet = only(phase_diagram(model, 1e5, 263.15).facets)
        @test facet.states == [:liquid, :solid]
        @test facet.volumes[2] ≈ volume(IAPWS06(), 1e5, 263.15)
        @test facet.compositions[1][1] ≈ sle_solubility(model, 1e5, 263.15, [0.0, 1.0]; solute = ["water"])[1] atol = 1/256
        model = CompositeModel(["carbon dioxide", "methane"]; fluid = PR, solid = JagerSpanSolidCO2(), mapping = [(("carbon dioxide", 1),) => ("carbon dioxide", 1)])
        @test only(phase_diagram(model, 5e5, 180.0).facets).states == [:vapour, :solid]
        @test_throws ArgumentError phase_diagram(SAFTVREMie(["water"], ["sodium", "chloride"]), 1e5, 298.15)
    end

    @testset "Multiphase algorithm, solids" begin
        model = CompositeModel([("1-decanol", ["CH3"=>1, "CH2"=>9, "OH (P)"=>1]), ("thymol", ["ACCH3"=>1, "ACH"=>3, "ACOH"=>1, "ACCH"=>1, "CH3"=>2])]; liquid = UNIFAC, solid = SolidHfus)
        p, T = 1e5, 275.0
        x_sle = sle_solubility(model, p, T, [1.0, 1.0]; solute = ["thymol"])
        res = Clapeyron.tp_flash2(model, p, T, [0.5, 0.5], MultiPhaseTPFlash())
        @test res.data.solid_idx == 2 && res.compositions[2] == [0.0, 1.0]
        @test res.compositions[1] ≈ x_sle rtol = 1e-6
        @test Clapeyron.tp_flash2(model, p, T, [0.5, 0.5], CEMFlash()).compositions[1] ≈ x_sle rtol = 1e-6
        @test Clapeyron.tp_flash2(model, p, 330.0, [0.5, 0.5], MultiPhaseTPFlash()).data.solid_idx == -1

        model = CompositeModel(["water", "ethanol"]; liquid = UNIFAC, fluid = PR, solid = IAPWS06(), mapping = [(("water", 1),) => ("water", 1)])
        res = Clapeyron.tp_flash2(model, p, 263.15, [0.95, 0.05], MultiPhaseTPFlash())
        @test res.compositions[1] ≈ sle_solubility(model, p, 263.15, [0.0, 1.0]; solute = ["water"]) rtol = 1e-6
        @test res.volumes[2] ≈ volume(IAPWS06(), p, 263.15)

        model = CompositeModel(["carbon dioxide", "methane"]; fluid = PR, solid = JagerSpanSolidCO2(), mapping = [(("carbon dioxide", 1),) => ("carbon dioxide", 1)])
        res = Clapeyron.tp_flash2(model, 5e5, 180.0, [0.5, 0.5], MultiPhaseTPFlash())
        @test res.data.vapour_idx == 1 && res.data.solid_idx == 2
        @test res.data.g < Clapeyron.tp_flash2(model, 5e5, 180.0, [0.5, 0.5], CEMFlash(polish = nothing)).data.g
    end

    @testset "MultiPhaseTPFlash: methane/nonane/water three-phase point at 450 K, 2.6 MPa" begin
        m_vll = PR(["methane", "nonane", "water"])
        p_vll, T_vll, z_vll = 2.6e6, 450.0, [0.4, 0.2, 0.4]
        r_vll = Clapeyron.tp_flash2(m_vll, p_vll, T_vll, z_vll, MultiPhaseTPFlash())
        @test Clapeyron.numphases(r_vll) == 3
        @test maximum(abs.(sum(r_vll.fractions .* r_vll.compositions) .- z_vll)) < 1e-10
        lnf_vll = [log.(x) .+ log.(Clapeyron.VT_fugacity_coefficient(m_vll, v, T_vll, x, p_vll)) for (x, v) in zip(r_vll.compositions, r_vll.volumes)]
        @test maximum(maximum(abs.(lnf_vll[k] .- lnf_vll[1])[(r_vll.compositions[1] .> 0) .& (r_vll.compositions[k] .> 0)]) for k in 2:3) < 1e-6
    end
end

@testset verbose = true "XY flash" begin
    #1 phase (#320)
    model = cPR(["ethane", "methane"], idealmodel = ReidIdeal)
    p = 101325.0
    z = [1.2, 1.2]
    T = 350.0

    #discovered while looking at https://github.com/se-schmitt/MLThermoProperties.jl/issues/26
    @test sum(z .* Clapeyron.lnϕ(model, p, T, z)[1]) ≈ Clapeyron.∑zlogϕ(model, p, T, z)[1]

    h = enthalpy(model, p, T, z)
    res0 = ph_flash(model, p, h, z)
    @test Clapeyron.temperature(res0) ≈ T rtol = 1e-6
    @test PH.temperature(model, p, h, z) ≈ T rtol = 1e-6
    @test Clapeyron.temperature(PH.flash(model, p, h, z)) ≈ T rtol = 1e-6
    @test enthalpy(model, res0) ≈ h rtol = 1e-6

    #2 phases
    h = -13831.0
    res1 = ph_flash(model, p, h, z)
    @test enthalpy(model, res1) ≈ h rtol = 1e-6

    #test for ps_flash:
    model = cPR(["ethane"], idealmodel = ReidIdeal)
    s = 100
    p=101325
    z = [1.0]
    h = Clapeyron.PS.enthalpy(model, p, s, z)
    s2 = Clapeyron.PH.entropy(model, p, h, z)
    @test s ≈ s2 rtol = 1e-6
    #examples for qt, qp flash (#314)
    model = cPR(["ethane", "propane"], idealmodel = ReidIdeal)
    res2 = qt_flash(model, 0.5, 208.0, [0.5, 0.5])
    res2a = qt_flash(model, 0.5, 208.0, [0.5, 0.5], RRQXFlash())
    @test Clapeyron.pressure(res2) ≈ 101634.82435966855 rtol = 1e-6
    @test Clapeyron.pressure(res2a) ≈ 101634.82435966855 rtol = 1e-6
    @test QT.pressure(model, 0.5, 208.0, [0.5, 0.5]) ≈ 101634.82435966855 rtol = 1e-6
    res3 = qp_flash(model, 0.5, 120000.0, [0.5, 0.5])
    @test Clapeyron.temperature(res3) ≈ 211.4972567716822 rtol = 1e-6
    @test QP.temperature(model, 0.5, 120000.0, [0.5, 0.5]) ≈ 211.4972567716822 rtol = 1e-6
    #1 phase input should error
    model = PR(["IsoButane", "n-Butane", "n-Pentane", "n-Hexane"])
    z = [0.25, 0.25, 0.25, 0.25]
    p = 1e5
    h = 6300.0
    r = Clapeyron.ph_flash(model, p, h, z)
    @test_throws ArgumentError qt_flash(model, 0.5, 308, z, flash_result = r)
    res4 = qp_flash(model, 0.7, 60000.0, z)
    T4 = Clapeyron.temperature(res4)
    @test pressure(model, res4.volumes[1], T4, res4.compositions[1]) ≈ 60000.0 rtol = 1e-6
    @test pressure(model, res4.volumes[2], T4, res4.compositions[2]) ≈ 60000.0 rtol = 1e-6

    #example in documentation for xy_flash
    spec = FlashSpecifications(p = 101325.0, T = 200.15) #p-T flash
    model = cPR(["ethane", "propane"], idealmodel = ReidIdeal)
    z = [0.5, 0.5] #bulk composition
    x1 = [0.25, 0.75] #liquid composition
    x2 = [0.75, 0.25] #gas composition
    compositions = [x1, x2]
    volumes = [6.44e-5, 0.016]
    fractions = [0.5, 0.5]
    p0, T0 = NaN, NaN #in p-T flash, pressure and temperature are already specifications
    data = FlashData(p0, T0)
    result0 = FlashResult(compositions, fractions, volumes, data) #a FlashResult containing all necessary information
    result = xy_flash(model, spec, z, result0) #perform the flash
    @test Clapeyron.temperature(result) == 200.15
    @test pressure(result) == 101325.0

    #sorting by volume keeps the vapour phase
    res_sorted = FlashResult(1e5, 300.0, [[1.0, 0.0], [0.0, 1.0], [0.5, 0.5]], [0.2, 0.3, 0.5], [1e-2, 1e-5, 2e-5]; vapour_phase_index = 1)
    @test res_sorted.data.vapour_idx == 3 && res_sorted.volumes[3] == 1e-2
    res_sorted = FlashResult(1e5, 300.0, [[1.0, 0.0], [0.0, 1.0], [0.5, 0.5]], [0.2, 0.3, 0.5], [1e-2, 1e-5, 0.0]; vapour_phase_index = 1, solid_phase_index = 3)
    @test res_sorted.data.vapour_idx == 2 && res_sorted.data.solid_idx == 3 && res_sorted.volumes == [1e-5, 1e-2, 0.0]

    #px_flash_pure/tx_flash_pure, 1 phase (#320)
    model = cPR(["ethane"], idealmodel = ReidIdeal)
    p = 101325
    h = 100
    z = Clapeyron.SA[1]
    T = Clapeyron.PH.temperature(model, p, h, z)
    @test enthalpy(model, p, T, z) ≈ h rtol = 1e-6
    res5 = Clapeyron.tx_flash_pure(model, T, h, z, enthalpy)
    @test pressure(res5) ≈ p rtol = 1e-6

    #px_flash_pure: two phase (#320)
    model = cPR(["ethane"], idealmodel = ReidIdeal)
    p = 101325
    z = [5.0]
    T = saturation_temperature(model, p)[1]
    h_liq = enthalpy(model, p, T-0.1, z)
    h_gas = enthalpy(model, p, T+0.1, z)
    h = (h_liq + h_gas)/2
    T2 = Clapeyron.PH.temperature(model, p, h, z)
    @test T2 ≈ T rtol = 1e-6

    #QP flash pure (#325)
    model = cPR(["methane"], idealmodel = ReidIdeal)
    p = 101325.0
    q = 1.0
    z = [5.0]
    res_qp1 = qp_flash(model, q, p, z)
    @test Clapeyron.temperature(res_qp1) == saturation_temperature(model, p)[1]
    res_qt1 = qt_flash(model, 0.99, 160.0, z)
    @test pressure(res_qt1) == saturation_pressure(model, 160.0)[1]

    #QP: test a range of vapour fractions
    q = range(0.001, 0.999, 100)
    fluids = ["isobutane", "pentane"]
    model = cPR(fluids, idealmodel = ReidIdeal)
    p = 101325.0
    z = [5.0, 5.0]
    qp_flashes = qp_flash.(model, q, p, Ref(z))
    T = Clapeyron.temperature.(qp_flashes)
    @test maximum(diff(T)) < 0.25

    #bubble/dew temperatures via qp_flash
    Tbubble0 = bubble_temperature(model, p, z)[1]
    Tbubble1 = Clapeyron.temperature(qp_flash(model, 0, p, z))
    @test Tbubble0 ≈ Tbubble1 rtol = 1e-6

    Tdew0 = dew_temperature(model, p, z)[1]
    Tdew1 = Clapeyron.temperature(qp_flash(model, 1, p, z))
    #somehow, this test only fails in ubuntu-latest 1.11.3
    #@test Tdew0 ≈ Tdew1 rtol = 1e-6

    #qp_flash unmasked an error in the calculation of the initial K-values (#325)
    fluids = ["isobutane", "toluene"]
    model = cPR(fluids, idealmodel = ReidIdeal)
    p = 8*101325.0
    z = [5.0, 5.0]
    res_qp2 = qp_flash(model, 0.4, p, z)
    @test res_qp2.fractions ≈ [6.0, 4.0]

    #qp_flash scaling error (#325)
    fluids = ["isopentane", "isobutane"]
    model = cPR(fluids, idealmodel = ReidIdeal)

    p = 2*101325.0
    z = [2.0, 5.0]
    q = 0.062744140625
    res_qp3 = qp_flash(model, q, p, z)
    res_qp4 = qp_flash(model, q, p, z ./ 10)
    @test Clapeyron.temperature(res_qp3) ≈ Clapeyron.temperature(res_qp4)

    #VT flash (#331)
    model_a_pr = PR(["water", "oxygen"])
    V_a = 1 # m3
    T = 273.15 + 60 # K
    p_a = 1.2e5 # Pa, 1.2 bar
    n_H2O_a = 1.85e4 # mol H2O
    n_O2_a = 24.08 # mol O2
    sol_fl = vt_flash(model_a_pr, V_a, T, [n_H2O_a, n_O2_a])
    @test V_a ≈ volume(sol_fl)
    water_cpr = cPR(["water"], idealmodel = ReidIdeal)
    @test_throws ArgumentError Clapeyron.VT.speed_of_sound(water_cpr, 1e-4, 373.15)
    water_cpr_flash = Clapeyron.VT.flash(water_cpr, 1e-4, 373.15)
    @test_throws ArgumentError speed_of_sound(water_cpr, water_cpr_flash)

    #PH flash with supercritical pure components (#361)
    fluid_model = SingleFluid("Hydrogen")
    T_in = 70               # K
    p_in = 350e5           # Pa
    h_in = enthalpy(fluid_model, p_in, T_in)
    sol_sc = ph_flash(fluid_model, p_in, h_in)
    @test Clapeyron.temperature(sol_sc) ≈ T_in

    #PH Flash where T is in the edge (#373)
    model = cPR(["butane", "isopentane"], idealmodel = ReidIdeal)
    p = 101325
    z = [1.0, 1.0]
    T = 286.43023797357927 #(0.5*bubble_temperature(model,p,z)[1] + 0.5*dew_temperature(model,p,z)[1])
    h = -50380.604181769755 #Clapeyron.enthalpy(model,p,T,z)
    flash_res_ph = ph_flash(model, p, h, z)
    @test Clapeyron.numphases(flash_res_ph) == 2

    #Inconsistency in flash computations near bubble and dew points (#353)
    fluids = ["isopentane", "toluene"]
    model = cPR(fluids, idealmodel = ReidIdeal)
    p = 101325
    z = [1.5, 1.5]
    T1, T2 = 380, 307.72162335900924 #T1 = 380; T2 = bubble_temperature(model,p,z)[1] - 10
    h1, h2 = 30118.26278687942, -89833.18975112544 #h1 = enthalpy(model,p,T1,z); h2 = enthalpy(model,p,T2,z)
    hrange = range(h1, h2, length = 100)
    Trange = similar(hrange)
    for i in eachindex(hrange)
        Ti = Clapeyron.PH.temperature(model, p, hrange[i], z)
        Trange[i] = Ti
        if i > 1
            @test Trange[i] < Trange[i - 1] #check that temperature is increasing
            @test isfinite(Ti) #test that there are no NaNs
        end
    end

    #VT flash: water + a tiny amount of hydrogen (#377)
    # content of a cathode separation tank
    n_H2O_c = 0.648e4
    V_c = 0.35
    n_H2_c = 251
    mod_pr = cPR(["water", "hydrogen"], idealmodel = ReidIdeal)
    mult_H2 = reverse(0:0.1:5)
    p_tank = similar(mult_H2)
    T_tank = 70 + 273.15
    for (i, mH2) in pairs(mult_H2)
        res_i = vt_flash(mod_pr, V_c, T_tank, [n_H2O_c, exp10(-mH2)*n_H2_c])
        #@test Clapeyron.numphases(res_i) == 2
        #@test pressure(res_i) > 0
        p_tank[i] = pressure(res_i)
    end
    @test count(isnan, p_tank) == 0
    @test issorted(p_tank)

    #394
    fluid394 = cPR(["R134a"], idealmodel = ReidIdeal)
    f394(x) = Clapeyron.PH.temperature(fluid394, 101325, x, [1.0])
    h394 = collect(range(-26617.0, -4282.0, 100))
    h394 = -25000.0
    @test iszero(Clapeyron.ForwardDiff.derivative(f394, h394))

    #https://github.com/CoolProp/CoolProp/issues/2622
    model = SingleFluid("R123")
    Mw5 = Clapeyron.molecular_weight(model)
    h5 = 233250.0
    s5 = 1.1049e3
    sm5 = s5*Mw5
    hm5 = h5*Mw5
    p5 = 5e6
    T51 = CoolProp.PropsSI("T", "Hmolar", hm5, "P", p5, model)
    T52 = CoolProp.PropsSI("T", "H", h5, "P", p5, model)
    T53 = CoolProp.PropsSI("T", "Smolar", sm5, "P", p5, model)
    T54 = CoolProp.PropsSI("T", "S", s5, "P", p5, model)
    @test T51 == T52
    @test T53 == T54
    @test T53 ≈ 304.88 rtol = 5e-5
    @test T51 ≈ 304.53 rtol = 5e-5

    TUV1 = CoolProp.PropsSI("T", "U", 29550.0, "D", 1000, "water")
    TUV2 = CoolProp.PropsSI("T", "U", 29550.0, "D", 1000, IAPWS95())
    @test TUV1 ≈ TUV2 rtol = 1e-6

    #issue #475
    fluid475 = cPR(["pentane", "butane"], idealmodel = ReidIdeal)
    h475 = Clapeyron.PS.enthalpy(fluid475, 1.742722525216547e6, -89.04935789018991, [1.0, 1.0])
    res475 = Clapeyron.PS.flash(fluid475, 1.742722525216547e6, -89.04935789018991, [1.0, 1.0])
    @test enthalpy(fluid475, res475) ≈ h475 rtol = 1e-6

    #issue 492
    fluid492 = GERG2008(["propane", "butane"])
    p492 = 1.5e6
    z492 = [0.5, 0.5]
    h492 = -13168.282596816884
    res492 = Clapeyron.ph_flash(fluid492, p492, h492, z492)
    @test enthalpy(fluid492, res492) ≈ h492 rtol = 1e-6

    #issue 506
    phase506 = :vapour
    fluid506 = cPR(["di methylether", "di ethylether"], idealmodel = ReidIdeal)
    p_in_506 = 101325.0
    z_506 = [1.0, 1.0]
    T_in_506 = dew_temperature(fluid506, p_in_506, z_506)[1] + 10  # we are now pure vapour
    p_out_506 = 3.0*p_in_506
    h_in_506 = enthalpy(fluid506, p_in_506, T_in_506, z)
    s_in_506 = Clapeyron.PH.entropy(fluid506, p_in_506, h_in_506, z_506, phase = phase506)
    h_out_506 = Clapeyron.PS.enthalpy(fluid506, p_out_506, s_in_506, z_506, phase = phase506)
    s_out_506 = Clapeyron.PH.entropy(fluid506, p_out_506, h_out_506, z_506, phase = phase506)
    @test s_in_506 ≈ s_out_506 rtol = 1e-6

    #issue #554
    model554 = cPR(["propane", "butane"], idealmodel = ReidIdeal)
    f554(x) = Clapeyron.PH.entropy(model554, x[1]*101325, 500.0, [1.0, 1.0])
    dsdp_ad = Clapeyron.Solvers.derivative(f554, 1.5)
    dsdp_finite = testutils_fd_derivative(f554, 1.5)
    @test dsdp_ad ≈ dsdp_finite rtol = 1e-6

    #issue 563
    model563 = cPR(["hexane", "r134a"], idealmodel = ReidIdeal)
    @test Clapeyron.PH.temperature(model563, 3286.398709834417, -28656.72135729674, [1.0, 1.0]) ≈ 245.5036274429181 rtol = 1e-6
    @test Clapeyron.PH.temperature(model563, 4518.7856211604485, -16905.103773893403, [1.0, 1.0]) ≈ 254.2216177261915 rtol = 1e-6
    #issue #390
    #=
    model = cPR(["isopentane","toluene"],idealmodel=ReidIdeal)
    z = [0.5,0.5]
    p_crit= 4.1778440598996202e6
    p = collect(range(101325,0.7p_crit,100))
    T_bubble = similar(p)
    T_dew = similar(p)
    s_bubble = similar(p)
    s_dew = similar(p)
    q0 = 0.0
    q1 = 1.0

    for i in eachindex(p)
        res_dew = qp_flash(model,q1,p[i],z)
        T_dew[i] = Clapeyron.temperature(res_dew)
        s_dew[i] = Clapeyron.entropy(model,res_dew)
    end =#

    fluidc1 = cPR(["propane", "butane"], idealmodel = ReidIdeal)
    pc1 = 101325.0
    Tc1 = 267.2612227235462
    hc1 = -255212.2038296668
    g(x) = Clapeyron.PH.entropy(fluid, x, h1, z, phase = :liquid)
end

@testset verbose = true "XY flash (activity models)" begin
    @testset "XY flash with activities - VLE" begin
        model = UNIFAC(["ethanol", "water"], puremodel = PR)
        x = [0.1, 0.9]
        T_bub = 360.0
        p, = bubble_pressure(model, T_bub, x)
        h_liq = enthalpy(model, p, T_bub, x; phase = :liquid)
        h_gas = enthalpy(model, p, T_bub, x; phase = :gas)

        # two-phase: enthalpy between bubble and dew enthalpies
        hmix = (h_liq + h_gas) / 2
        res_2ph = ph_flash(model, p, hmix, x)
        @test Clapeyron.numphases(res_2ph) == 2
        @test enthalpy(model, res_2ph) ≈ hmix rtol = 1e-6

        # single-phase liquid
        h_sub = enthalpy(model, p, 350.0, x; phase = :liquid)
        res_liq = ph_flash(model, p, h_sub, x)
        @test Clapeyron.numphases(res_liq) == 1
        @test Clapeyron.temperature(res_liq) ≈ 350.0 rtol = 1e-6

        # single-phase gas
        h_sup = enthalpy(model, p, 380.0, x; phase = :gas)
        res_gas = ph_flash(model, p, h_sup, x)
        @test Clapeyron.numphases(res_gas) == 1
        @test Clapeyron.temperature(res_gas) ≈ 380.0 rtol = 1e-6

        # ps_flash: same T as ph_flash when using consistent s specification
        s_2ph = entropy(model, res_2ph)
        res_ps = ps_flash(model, p, s_2ph, x)
        @test Clapeyron.numphases(res_ps) == 2
        @test Clapeyron.temperature(res_ps) ≈ Clapeyron.temperature(res_2ph) rtol = 1e-6
    end

    @testset "XY flash with activities - LLE" begin
        model = UNIFAC(["water", "hexane"])
        x = [0.5, 0.5]
        p = 101325.0
        T_lle = 303.15

        # build a consistent two-phase target from the existing PT LLE flash path
        flash_lle = Clapeyron.tp_flash2(model, p, T_lle, x, MichelsenTPFlash(equilibrium = :lle))
        h_2ph = enthalpy(model, flash_lle)

        res_2ph = ph_flash(model, p, h_2ph, x; equilibrium = :lle)
        @test res_2ph.data.vapour_idx == -1
        @test Clapeyron.numphases(res_2ph) == 2
        @test Clapeyron.temperature(res_2ph) ≈ T_lle rtol = 1e-6
        @test enthalpy(model, res_2ph) ≈ h_2ph rtol = 1e-6

        # ps_flash with :lle should recover the same T as the two-phase ph_flash
        s_2ph = entropy(model, res_2ph)
        res_ps = ps_flash(model, p, s_2ph, x, equilibrium = :lle)
        @test Clapeyron.numphases(res_ps) == 2
        @test Clapeyron.temperature(res_ps) ≈ Clapeyron.temperature(res_2ph) rtol = 1e-6
    end
end

@testset "General XY flash: vapor fraction in either specification position" begin
    C = Clapeyron
    k = zeros(2, 2)
    model = PR(["propane", "butane"]; userlocations = (;
        Tc = [369.83, 425.12], Pc = [4.21e6, 3.77e6], k, l = zeros(2, 2)),
        alpha_userlocations = (; acentricfactor = [0.149, 0.197]))
    # Independent conventional PR solution at fixed p,T; z follows the lever rule for q.
    p, T, q = 390000.0, 295.0, 0.68
    x = [0.28026964226016826, 0.7197303577398317]
    y = [0.5700366903136014, 0.4299633096863986]
    vl, vv = 9.308963233134065e-5, 0.005726036059627201
    z = (1 - q) .* x .+ q .* y

    @testset "Both residual slots are written" begin
        # Leave nonzero, unequal specification residuals with every other row at equilibrium.
        p_spec, q_spec = 0.93p, 0.59
        Δp = (p - p_spec) / Clapeyron.p_scale(model, z)
        Δq = q - q_spec
        input = vcat(x, y, [vl, vv], [1 - q, q], [T])
        for (spec, expected) in (
            (FlashSpecifications(p = p_spec, q = q_spec), [Δp, Δq]),
            (FlashSpecifications(Clapeyron.Vfrac(2), q_spec, pressure, p_spec), [Δq, Δp]),
        )
            output = fill(123.0, length(input))
            Clapeyron.xy_flash_neq(output, model, z, 2, input, spec, nothing)
            @info "Vapor-fraction residual slots" spec actual=output[(end - 1):end] expected
            @test maximum(abs, output[1:(end - 2)]) < 2e-12
            @test output[end - 1] ≈ expected[1] atol = 2e-12
            @test output[end] ≈ expected[2] atol = 2e-12
        end
    end

    @testset "Second-slot quality follows phase permutation" begin
        s = FlashSpecifications(p = p, q = 0.25)
        @test Clapeyron.set_vfrac(s, [1, 2]).spec2.k == 2
        @test Clapeyron.set_vfrac(s, [2, 1]).spec2.k == 1
        # The second-slot mapping is old index → new index, including
        # non-involutive permutations. This does not test a multiphase flash.
        @test Clapeyron.set_vfrac(s, [2, 3, 1]).spec2.k == 1
    end

    @testset "Public seeded interior quality with pressure or temperature" begin
        δ = [0.005, -0.005]
        for q in (0.25, 0.75)
            z = (1 - q) .* x .+ q .* y
            # Always liquid first in the public seed. βv=.29 triggers an
            # internal swap; βv=.71 leaves the order unchanged.
            q0 = q < 0.5 ? 0.29 : 0.71
            seed = Clapeyron.FlashResult([x .+ δ, y .- δ], [1 - q0, q0],
                [1.008vl, 0.993vv], Clapeyron.FlashData(0.98p, T + 1.75))
            specs = (("p then q", FlashSpecifications(p = p, q = q)),
                ("q then p", FlashSpecifications(Clapeyron.Vfrac(2), q, pressure, p)),
                ("T then q", FlashSpecifications(T = T, q = q)),
                ("q then T", FlashSpecifications(Clapeyron.Vfrac(2), q, Clapeyron.temperature, T)))
            for (label, spec) in specs
                @testset "q=$q, $label" begin
                    result = Clapeyron.xy_flash(model, spec, z, deepcopy(seed))
                    temperature = Clapeyron.temperature(result)
                    # Baseline should fail this test without a derivative/phase access on NaNs.
                    finite_result = isfinite(temperature) && all(isfinite, result.volumes) &&
                                    all(isfinite, result.fractions) && all(w -> all(isfinite, w), result.compositions)
                    @info("Seeded interior quality flash", q, specification = label, finite_result,
                        temperature, pressure = Clapeyron.pressure(result), fractions = result.fractions,
                        volumes = result.volumes)
                    @test finite_result
                    if finite_result
                        xl, yv = result.compositions
                        vlr, vvr = result.volumes
                        βl, βv = result.fractions
                        @test 0 < vlr < vvr
                        @test 0 < βl < 1 && 0 < βv < 1
                        @test βv ≈ q atol = 1e-8
                        @test βl + βv ≈ 1 atol = 1e-8
                        @test βl .* xl .+ βv .* yv ≈ z atol = 1e-8
                        @test temperature ≈ T rtol = 1e-8
                        @test pressure(model, vlr, temperature, xl) ≈ p rtol = 2e-8
                        @test pressure(model, vvr, temperature, yv) ≈ p rtol = 2e-8
                        μl = Clapeyron.VT_chemical_potential(model, vlr, temperature, xl)
                        μv = Clapeyron.VT_chemical_potential(model, vvr, temperature, yv)
                        @test maximum(abs, μl .- μv) / (Clapeyron.Rgas(model) * temperature) < 2e-8
                        @test xl ≈ x atol = 2e-8
                        @test yv ≈ y atol = 2e-8
                        @test vlr ≈ vl rtol = 2e-8
                        @test vvr ≈ vv rtol = 2e-8
                    end
                end
            end
        end
    end
end

@testset verbose = true "Saturation methods" begin
    model = PR(["water"])
    vdw = vdW(["water"])
    p0 = 1e5
    T = 373.15
    p, vl, vv = Clapeyron.saturation_pressure(model, T) #default
    px, vlx, vvx = Clapeyron.saturation_pressure(vdw, T) #vdw

    @testset "saturation pressure" begin
        #legacy api,
        @test Clapeyron.saturation_pressure(model, T, Clapeyron.ChemPotVSaturation((vl, vv)))[1] ==
              Clapeyron.saturation_pressure(model, T, Clapeyron.ChemPotVSaturation([vl, vv]))[1] ==
              Clapeyron.saturation_pressure(model, T, [vl, vv])[1] ==
              Clapeyron.saturation_pressure(model, T, (vl, vv))[1]

        p1, vl1, vv1 = Clapeyron.saturation_pressure_impl(model, T, IsoFugacitySaturation())
        @test p1 ≈ p rtol = 1e-6
        p2, vl2, vv2 = Clapeyron.saturation_pressure_impl(model, T, IsoFugacitySaturation(p0 = 1e5))
        @test p1 ≈ p rtol = 1e-6
        p3, vl3, vv3 = Clapeyron.saturation_pressure_impl(model, T, ChemPotDensitySaturation())
        @test p3 ≈ p rtol = 1e-6
        p4, vl4, vv4 = Clapeyron.saturation_pressure_impl(model, T, ChemPotDensitySaturation(; vl, vv))
        p4b, vl4b, vv4b = Clapeyron.psat_chempot(model, T, vl, vv)
        @test p4 ≈ p rtol = 1e-6
        @test (p4 == p4b) && (vl4 == vl4b) && (vv4 == vv4b)

        #457
        @test dew_pressure(vdw, T, 1)[1] ≈ px rtol = 1e-6
        @test bubble_pressure(vdw, T, 1)[1] ≈ px rtol = 1e-6

        #test IsoFugacity, near criticality
        Tc_near = 0.95*647.096
        psat_Tcnear = 1.496059652088857e7 #default solver result
        if Base.VERSION < v"1.11" && Sys.islinux()
            @test first(Clapeyron.saturation_pressure(model, Tc_near, IsoFugacitySaturation(p0 = 1.49e7))) ≈ psat_Tcnear rtol = 1e-6
        else
            @test first(Clapeyron.saturation_pressure(model, Tc_near, IsoFugacitySaturation())) ≈ psat_Tcnear rtol = 1e-6
        end
        #Test that IsoFugacity fails over critical point
        @test isnan(first(Clapeyron.saturation_pressure(model, 1.1*647.096, IsoFugacitySaturation())))

        #SuperAncSaturation
        p5, vl5, vv5 = Clapeyron.saturation_pressure_impl(model, T, SuperAncSaturation())
        @test p5 ≈ p rtol = 1e-6
        @test Clapeyron.saturation_temperature_impl(model, p5, SuperAncSaturation())[1] ≈ T rtol = 1e-6
        @test @inferred Clapeyron.saturation_pressure_impl(vdw, T, SuperAncSaturation())[1] ≈ px
    end
    GC.gc()

    @testset "saturation temperature" begin
        p5, vl5, vv5 = Clapeyron.saturation_pressure_impl(model, T, SuperAncSaturation())
        #AntoineSat
        @test Clapeyron.saturation_temperature(model, p0, AntoineSaturation(T0 = 400.0))[1] ≈ 374.2401401001685 rtol = 1e-6
        @test Clapeyron.saturation_temperature(model, p0, AntoineSaturation(vl = vl5, vv = vv5))[1] ≈ 374.2401401001685 rtol = 1e-6
        @test_throws Any Clapeyron.saturation_temperature(model, p0, AntoineSaturation(vl = vl5, T0 = 400))
        GC.gc()

        #ClapeyronSat
        @test Clapeyron.saturation_temperature(model, p0, ClapeyronSaturation())[1] ≈ 374.2401401001685 rtol = 1e-6

        #Issue #290
        @test Clapeyron.saturation_temperature(cPR("R1233zde"), 101325*20, crit_retry = false)[1] ≈ 405.98925205830335 rtol = 1e-6
        @test Clapeyron.saturation_temperature(cPR("isobutane"), 1.7855513185537157e6, crit_retry = false)[1] ≈ 366.52386488214876 rtol = 1e-6
        @test Clapeyron.saturation_temperature(cPR("propane"), 2.1298218093361156e6, crit_retry = false)[1] ≈ 332.6046103831853 rtol = 1e-6
        @test Clapeyron.saturation_temperature(cPR("r134a"), 2.201981727901889e6, crit_retry = false)[1] ≈ 344.6869001549851 rtol = 1e-6

        #Issue 328
        @test saturation_pressure(cPR("butane"), 406.5487245045052)[1] ≈ 2.815259927796967e6 rtol = 1e-6

        #Issue 387
        cpr = cPR("Propane", idealmodel = ReidIdeal)
        crit_cpr = crit_pure(cpr)
        @test saturation_temperature(cpr, crit_cpr[2] - 1e3)[1] ≈ 369.88681908031606 rtol = 1e-6

        #Issue 457
        @test dew_temperature(vdw, px, 1)[1] ≈ T rtol = 1e-6
        @test bubble_temperature(vdw, px, 1)[1] ≈ T rtol = 1e-6
    end
    GC.gc()

    @testset "saturation - implicit AD" begin
        #implicit AD
        cpr = cPR("Propane", idealmodel = ReidIdeal)
        dsatp(T) = first(saturation_pressure(cpr, 250.0*T))
        dsatt(p) = first(saturation_temperature(cpr, 1e5*p))
        @test Clapeyron.Solvers.derivative(dsatp, 1.0) ≈ testutils_fd_derivative(dsatp, 1.0) rtol = 1e-6
        @test Clapeyron.Solvers.derivative(dsatt, 1.0) ≈ testutils_fd_derivative(dsatt, 1.0) rtol = 1e-6

        #edge temperature, #596
        fluid596 = cPR(["r1233zde", "r134a"])
        (p596, z596) = (3.889866513485533e6, [0.7, 0.3])
        @test Clapeyron._edge_temperature(fluid596, p596, z596)[3] == :supercritical
    end
end

@testset verbose = true "Tproperty/Property" begin
    #=
    obsolete test, Tproperty/Pproperty is now considered as an initial point to the flashes
    model1 = cPR(["propane","dodecane"])
    p = 101325.0; T = 300.0;z = [0.5,0.5]
    flash1 = Clapeyron.tp_flash2(model,p,T,z)
    h_ = enthalpy(model1,flash1)
    s_ = entropy(model1,flash1)

    @test Tproperty(model1,p,h_,z,enthalpy) ≈ T
    @test Tproperty(model1,p,s_,z,entropy) ≈ T
    =#
    model1 = cPR(["propane", "dodecane"])
    p = 101325.0
    T = 300.0
    z = [0.5, 0.5]

    model2 = cPR(["propane"])
    z2 = [1.0]
    h2_ = enthalpy(model2, p, T, z2)
    s2_ = entropy(model2, p, T, z2)
    @test Tproperty(model2, p, h2_, z2, enthalpy) ≈ T
    @test Tproperty(model2, p, s2_, z2, entropy) ≈ T

    #issue 309
    model3 = cPR(["ethane"], idealmodel = ReidIdeal)
    T3 = 300
    z3 = [5]
    s30 = entropy(model3, p, T3, z3)
    p3 = 2*p
    T3_calc = Tproperty(model3, p3, s30, z3, entropy)
    s3 = entropy(model3, p3, T3_calc, z3)
    @test s3 ≈ s30

    #issue 309 (https://github.com/ClapeyronThermo/Clapeyron.jl/issues/309#issuecomment-2508038968)
    model4 = cPR("R134A", idealmodel = ReidIdeal)
    T_crit, p_crit, _ = crit_pure(model4)
    T1 = 300.0
    p1 = saturation_pressure(model4, T1)[1] + 101325
    s1 = entropy(model4, p1, T1)
    h1 = enthalpy(model4, p1, T1)
    p2 = p_crit + 2*101325
    T2 = Tproperty(model4, p2, s1, Clapeyron.SA[1.0], entropy, verbose = true)
    s2 = entropy(model4, p2, T2)
    h2 = enthalpy(model4, p2, T2)
    @test s2 ≈ s1

    #issue 409
    fluid409 = cPR(["Propane", "R134a"], idealmodel = ReidIdeal)
    z409 = [1.0, 1.0]
    s409 = -104.95768957075641
    p409 = 5.910442025416817e6
    @test Tproperty(fluid409, p409, s409, z409, entropy, verbose = true) ≈ 406.0506318701147 rtol = 1e-6

    @test Tproperty(fluid409, 4.2e6, -145.0, z409, entropy, verbose = true) > 369.0 #rtol = 1e-6

    model5 = cPR(["R134a", "propane"], idealmodel = ReidIdeal)
    @test Clapeyron._Pproperty(model5, 450.0, 0.03, [0.5, 0.5], volume, verbose = true)[2] == :vapour
    @test Clapeyron._Pproperty(model5, 450.0, 0.03, [0.5, 0.5], volume, verbose = true)[2] == :vapour
    #@test Clapeyron._Pproperty(model5,450.0,0.00023,[0.5,0.5],volume)[2]  == :eq
    #@test Clapeyron._Pproperty(model5,450.0,0.000222,[0.5,0.5],volume)[2]  == :eq
    #@test Clapeyron._Pproperty(model5,450.0,0.000222,[0.5,0.5],volume)[2]  == :eq

    #https://github.com/ClapeyronThermo/Clapeyron.jl/issues/563#issuecomment-4205986772
    Tb, Td = 310.8990985869675, 317.9907901983071
    hmid = -24856.311180151133
    fluid = cPR(["acetone", "isopentane"], idealmodel = ReidIdeal)
    z = [1.1, 0.9]
    T0 = Clapeyron.Tproperty(fluid, 101225.0, hmid, z, enthalpy)
    @test Tb < T0 < Td

    #idealmodel
    model0 = ReidIdeal(["ethane", "propane"])
    T0 = Clapeyron.Tproperty(model0, 1e5, 120.0, [0.3, 0.7], entropy)
    @test entropy(model0, 1e5, T0, [0.3, 0.7]) ≈ 120.0 rtol = 1e-6

    P0 = Clapeyron.Pproperty(model0, 300.0, 120.0, [0.3, 0.7], entropy)
    @test entropy(model0, P0, 300.0, [0.3, 0.7]) ≈ 120.0 rtol = 1e-6
end

@testset verbose = true "PT_property implicit AD (activity models)" begin
    fluid = NRTL(["butan-1-ol", "propan-2-ol", "water"]; puremodel = PR)
    fh_p(p) = enthalpy(fluid, p, 300.0, [1.0, 1.0, 1.0])
    fh_T(T) = enthalpy(fluid, 1e5, T, [1.0, 1.0, 1.0])
    fh_x(x) = enthalpy(fluid, 1e5, 300.0, [x, 1.0, 1.0])
    @test Clapeyron.Solvers.derivative(fh_p, 1e5) ≈ 0.00014228987244983664 rtol = 1e-6
    @test Clapeyron.Solvers.derivative(fh_T, 300.0) ≈ isobaric_heat_capacity(fluid, 1e5, 300.0, [1.0, 1.0, 1.0]) rtol = 1e-10
    @test Clapeyron.Solvers.derivative(fh_x, 1.0) ≈ -41038.85252193186 rtol = 1e-6
end

@testset verbose = true "bubble/dew point algorithms" begin
    system1 = PCSAFT(["methanol", "cyclohexane"])
    p = 1e5
    T = 313.15
    z = [0.5, 0.5]
    p2 = 2e6
    T2 = 443.15
    z2 = [0.27, 0.73]

    pres1 = 54532.249600937736
    Tres1 = 435.80890506865
    pres2 = 1.6555486543884084e6
    Tres2 = 453.0056727580934
    @testset "bubble pressure" begin
        @test Clapeyron.bubble_pressure(system1, T, z, Clapeyron.ChemPotBubblePressure())[1] ≈ pres1 rtol = 1E-6
        @test Clapeyron.bubble_pressure(system1, T, z, Clapeyron.ChemPotBubblePressure(y0 = [0.6, 0.4]))[1] ≈ pres1 rtol = 1E-6
        @test Clapeyron.bubble_pressure(system1, T, z, Clapeyron.ChemPotBubblePressure(p0 = 5e4))[1] ≈ pres1 rtol = 1E-6
        @test Clapeyron.bubble_pressure(system1, T, z, Clapeyron.ChemPotBubblePressure(p0 = 5e4, y0 = [0.6, 0.4]))[1] ≈ pres1 rtol = 1E-6

        #140
        model140 = PCSAFT(["water", "carbon dioxide"])
        res140 = bubble_pressure(model140, 280, Clapeyron.FractionVector(0.01), ChemPotBubblePressure(nonvolatiles = ["water"]))
        @test res140[1] ≈ 4.0772545187410433e6 rtol = 1e-6
        GC.gc()

        @test Clapeyron.bubble_pressure(system1, T, z, Clapeyron.FugBubblePressure())[1] ≈ pres1 rtol = 1E-6
        @test Clapeyron.bubble_pressure(system1, T, z, Clapeyron.FugBubblePressure(y0 = [0.6, 0.4]))[1] ≈ pres1 rtol = 1E-6
        @test Clapeyron.bubble_pressure(system1, T, z, Clapeyron.FugBubblePressure(p0 = 5e4))[1] ≈ pres1 rtol = 1E-6
        @test Clapeyron.bubble_pressure(system1, T, z, Clapeyron.FugBubblePressure(p0 = 5e4, y0 = [0.6, 0.4]))[1] ≈ pres1 rtol = 1E-6
        #test multidimensional fugacity solver
        @test Clapeyron.bubble_pressure(system1, T, z, Clapeyron.FugBubblePressure(itmax_newton = 1))[1] ≈ pres1 rtol = 1E-6
        GC.gc()

        @test Clapeyron.bubble_pressure(system1, T, z, Clapeyron.ActivityBubblePressure())[1] ≈ pres1 rtol = 1E-6
        @test Clapeyron.bubble_pressure(system1, T, z, Clapeyron.ActivityBubblePressure(y0 = [0.6, 0.4]))[1] ≈ pres1 rtol = 1E-6
        @test Clapeyron.bubble_pressure(system1, T, z, Clapeyron.ActivityBubblePressure(p0 = 5e4))[1] ≈ pres1 rtol = 1E-6
        @test Clapeyron.bubble_pressure(system1, T, z, Clapeyron.ActivityBubblePressure(p0 = 5e4, y0 = [0.6, 0.4]))[1] ≈ pres1 rtol = 1E-6
        GC.gc()

        #602
        @test Clapeyron.bubble_pressure(system1, T, [1.0, 0.0])[4] == [1.0, 0.0]
    end

    @testset "bubble temperature" begin
        @test Clapeyron.bubble_temperature(system1, p2, z, Clapeyron.ChemPotBubbleTemperature())[1] ≈ Tres1 rtol = 1E-6
        @test Clapeyron.bubble_temperature(system1, p2, z, Clapeyron.ChemPotBubbleTemperature(y0 = [0.7, 0.3]))[1] ≈ Tres1 rtol = 1E-6
        @test Clapeyron.bubble_temperature(system1, p2, z, Clapeyron.ChemPotBubbleTemperature(T0 = 450))[1] ≈ Tres1 rtol = 1E-6
        @test Clapeyron.bubble_temperature(system1, p2, z, Clapeyron.ChemPotBubbleTemperature(T0 = 450, y0 = [0.75, 0.25]))[1] ≈ Tres1 rtol = 1E-6
        GC.gc()

        @test Clapeyron.bubble_temperature(system1, p2, z, Clapeyron.FugBubbleTemperature())[1] ≈ Tres1 rtol = 1E-6
        @test Clapeyron.bubble_temperature(system1, p2, z, Clapeyron.FugBubbleTemperature(y0 = [0.75, 0.25]))[1] ≈ Tres1 rtol = 1E-6
        @test Clapeyron.bubble_temperature(system1, p2, z, Clapeyron.FugBubbleTemperature(T0 = 450))[1] ≈ Tres1 rtol = 1E-6
        @test Clapeyron.bubble_temperature(system1, p2, z, Clapeyron.FugBubbleTemperature(T0 = 450, y0 = [0.75, 0.25]))[1] ≈ Tres1 rtol = 1E-6
        @test Clapeyron.bubble_temperature(system1, p2, z, Clapeyron.FugBubbleTemperature(itmax_newton = 1))[1] ≈ Tres1 rtol = 1E-6
        GC.gc()

        #602
        @test Clapeyron.bubble_temperature(system1, p2, [1.0, 0.0])[4] == [1.0, 0.0]
    end

    @testset "dew pressure" begin
        @test Clapeyron.dew_pressure(system1, T2, z, Clapeyron.ChemPotDewPressure())[1] ≈ pres2 rtol = 1E-6
        @test Clapeyron.dew_pressure(system1, T2, z, Clapeyron.ChemPotDewPressure(x0 = [0.1, 0.9]))[1] ≈ pres2 rtol = 1E-6
        @test Clapeyron.dew_pressure(system1, T2, z, Clapeyron.ChemPotDewPressure(p0 = 1.5e6))[1] ≈ pres2 rtol = 1E-6
        @test Clapeyron.dew_pressure(system1, T2, z, Clapeyron.ChemPotDewPressure(p0 = 1.5e6, x0 = [0.1, 0.9]))[1] ≈ pres2 rtol = 1E-6
        GC.gc()

        @test Clapeyron.dew_pressure(system1, T2, z, Clapeyron.FugDewPressure())[1] ≈ pres2 rtol = 1E-6
        @test Clapeyron.dew_pressure(system1, T2, z, Clapeyron.FugDewPressure(x0 = [0.1, 0.9]))[1] ≈ pres2 rtol = 1E-6
        @test Clapeyron.dew_pressure(system1, T2, z, Clapeyron.FugDewPressure(p0 = 1.5e6))[1] ≈ pres2 rtol = 1E-6
        @test Clapeyron.dew_pressure(system1, T2, z, Clapeyron.FugDewPressure(p0 = 1.5e6, x0 = [0.1, 0.9]))[1] ≈ pres2 rtol = 1E-6
        #for some reason, it requires 2 newton iterations.
        @test Clapeyron.dew_pressure(system1, T2, z, Clapeyron.FugDewPressure(itmax_newton = 2))[1] ≈ pres2 rtol = 1E-6
        GC.gc()
        #not exactly the same results, as activity coefficients are ultimately an approximation of the real helmholtz function.
        @test Clapeyron.dew_pressure(system1, T2, z, Clapeyron.ActivityDewPressure())[1] ≈ pres2 rtol = 1E-3
        @test Clapeyron.dew_pressure(system1, T2, z, Clapeyron.ActivityDewPressure(x0 = [0.1, 0.9]))[1] ≈ pres2 rtol = 1E-3
        @test Clapeyron.dew_pressure(system1, T2, z, Clapeyron.ActivityDewPressure(p0 = 1.5e6))[1] ≈ pres2 rtol = 1E-3
        @test Clapeyron.dew_pressure(system1, T2, z, Clapeyron.ActivityDewPressure(p0 = 1.5e6, x0 = [0.1, 0.9]))[1] ≈ pres2 rtol = 1E-3
        GC.gc()

        #602
        @test Clapeyron.dew_pressure(system1, T2, [1.0, 0.0])[4] == [1.0, 0.0]
    end

    @testset "dew temperature" begin
        @test Clapeyron.dew_temperature(system1, p2, z, Clapeyron.ChemPotDewTemperature())[1] ≈ Tres2 rtol = 1E-6
        @test Clapeyron.dew_temperature(system1, p2, z, Clapeyron.ChemPotDewTemperature(x0 = [0.1, 0.9]))[1] ≈ Tres2 rtol = 1E-6
        @test Clapeyron.dew_temperature(system1, p2, z, Clapeyron.ChemPotDewTemperature(T0 = 450))[1] ≈ Tres2 rtol = 1E-6
        @test Clapeyron.dew_temperature(system1, p2, z, Clapeyron.ChemPotDewTemperature(T0 = 450, x0 = [0.1, 0.9]))[1] ≈ Tres2 rtol = 1E-6
        GC.gc()

        @test Clapeyron.dew_temperature(system1, p2, z, Clapeyron.FugDewTemperature())[1] ≈ Tres2 rtol = 1E-6
        @test Clapeyron.dew_temperature(system1, p2, z, Clapeyron.FugDewTemperature(x0 = [0.1, 0.9]))[1] ≈ Tres2 rtol = 1E-6
        @test Clapeyron.dew_temperature(system1, p2, z, Clapeyron.FugDewTemperature(T0 = 450))[1] ≈ Tres2 rtol = 1E-6
        @test Clapeyron.dew_temperature(system1, p2, z, Clapeyron.FugDewTemperature(T0 = 450, x0 = [0.1, 0.9]))[1] ≈ Tres2 rtol = 1E-6
        @test Clapeyron.dew_temperature(system1, p2, z, Clapeyron.FugDewTemperature(itmax_newton = 2))[1] ≈ Tres2 rtol = 1E-6
        GC.gc()

        #602
        @test Clapeyron.dew_temperature(system1, p2, [1.0, 0.0])[4] == [1.0, 0.0]

        #413
        fluid413 = cPR(["Propane", "Isopentane"], idealmodel = ReidIdeal)
        (p413, y413, method413) = (502277.914581377, [0.9261006181335611, 0.07389938186643885], ChemPotDewTemperature(vol0 = nothing, T0 = nothing, x0 = nothing, noncondensables = nothing, f_limit = 0.0, atol = 1.0e-8, rtol = 1.0e-12, max_iters = 1000))
        T413, _, _, _ = Clapeyron.dew_temperature_impl(fluid413, p413, y413, method413)
        @test T413 ≈ 292.1479303719277 rtol = 1e-6
    end

    #nonvolatiles/noncondensables testing. it also test model splitting
    system2 = PCSAFT(["hexane", "ethanol", "methane", "decane"])
    T = 320.0  # K
    p = 1e5  # Pa
    z = [0.25, 0.25, 0.25, 0.25]
    x0 = [0.3, 0.3, 0.0, 0.4]
    y0 = [0.2, 0.2, 0.6, 0.0]
    pres1 = 33653.25605767739
    Tres1 = 349.3673410368543
    pres2 = 112209.1535730352
    Tres2 = 317.58287413031866

    @testset "bubble pressure - nonvolatiles" begin
        (pa, vla, vva, ya) = bubble_pressure(system2, T, x0, FugBubblePressure(y0 = y0, p0 = 1e5, nonvolatiles = ["decane"]))
        @test pa ≈ pres1 rtol = 1E-6
        @test ya[4] == 0.0
        (pb, vlb, vvb, yb) = bubble_pressure(system2, T, x0, ChemPotBubblePressure(y0 = y0, p0 = 1e5, nonvolatiles = ["decane"]))
        @test pa ≈ pres1 rtol = 1E-6
        @test ya[4] == 0.0
    end
    GC.gc()

    @testset "bubble temperature - nonvolatiles" begin
        (Ta, vla, vva, ya) = bubble_temperature(system2, p, x0, FugBubbleTemperature(y0 = y0, T0 = T, nonvolatiles = ["decane"]))
        @test Ta ≈ Tres1 rtol = 1E-6
        @test ya[4] == 0.0
        (Tb, vlb, vvb, yb) = bubble_temperature(system2, p, x0, ChemPotBubbleTemperature(y0 = y0, T0 = T, nonvolatiles = ["decane"]))
        @test Tb ≈ Tres1 rtol = 1E-6
        @test yb[4] == 0.0
        #test if the nonvolatile neq system is being built
        (Tc, vlc, vvc, yc) = bubble_temperature(system2, p, x0, FugBubbleTemperature(itmax_newton = 1, y0 = y0, T0 = T, nonvolatiles = ["decane"]))
        @test Tc isa Number
    end
    GC.gc()

    @testset "dew pressure - noncondensables" begin
        (pa, vla, vva, xa) = dew_pressure(system2, T, y0, FugDewPressure(noncondensables = ["methane"], p0 = p, x0 = x0))
        @test pa ≈ pres2 rtol = 1E-6
        @test xa[3] == 0.0
        (pb, vlb, vvb, xb) = dew_pressure(system2, T, y0, ChemPotDewPressure(noncondensables = ["methane"], p0 = p, x0 = x0))
        @test pb ≈ pres2 rtol = 1E-6
        @test xa[3] == 0.0
    end
    GC.gc()

    @testset "dew temperature - noncondensables" begin
        (Ta, vla, vva, xa) = dew_temperature(system2, p, y0, FugDewTemperature(noncondensables = ["methane"], T0 = T, x0 = x0))
        @test Ta ≈ Tres2 rtol = 1E-6
        @test xa[3] == 0.0
        (Tb, vlb, vvb, xb) = dew_temperature(system2, p, y0, ChemPotDewTemperature(noncondensables = ["methane"], T0 = T, x0 = x0))
        @test Tb ≈ Tres2 rtol = 1E-6
        @test xa[3] == 0.0
    end
    GC.gc()

    @testset "bubble/dew implicit AD" begin
        admodel = cPR(["R134a", "propane"])
        bp(T) = first(bubble_pressure(admodel, 300.0*T, [0.5, 0.5]))
        bt(p) = first(bubble_temperature(admodel, 1e5*p, [0.5, 0.5]))
        dp(T) = first(dew_pressure(admodel, 300.0*T, [0.5, 0.5]))
        dt(p) = first(dew_temperature(admodel, 1e5*p, [0.5, 0.5]))
        @test Clapeyron.Solvers.derivative(bp, 1.0) ≈ testutils_fd_derivative(bp, 1.0) rtol = 1e-5
        @test Clapeyron.Solvers.derivative(dp, 1.0) ≈ testutils_fd_derivative(dp, 1.0) rtol = 1e-5
        @test Clapeyron.Solvers.derivative(bt, 1.0) ≈ testutils_fd_derivative(bt, 1.0) rtol = 1e-5
        @test Clapeyron.Solvers.derivative(dt, 1.0) ≈ testutils_fd_derivative(dt, 1.0) rtol = 1e-5

        adgemodel = NRTL(["ethanol", "hexane"]; puremodel = AntoineEqSat)
        bpge(T) = first(bubble_pressure(adgemodel, 320.0*T, [0.5, 0.5]))
        btge(p) = first(bubble_temperature(adgemodel, 1e5*p, [0.5, 0.5]))
        dpge(T) = first(dew_pressure(adgemodel, 320.0*T, [0.5, 0.5]))
        dtge(p) = first(dew_temperature(adgemodel, 1e5*p, [0.5, 0.5]))
        @test Clapeyron.Solvers.derivative(bpge, 1.0) ≈ testutils_fd_derivative(bpge, 1.0) rtol = 1e-5
        @test Clapeyron.Solvers.derivative(dpge, 1.0) ≈ testutils_fd_derivative(dpge, 1.0) rtol = 1e-5
        @test Clapeyron.Solvers.derivative(btge, 1.0) ≈ testutils_fd_derivative(btge, 1.0) rtol = 1e-5
        @test Clapeyron.Solvers.derivative(dtge, 1.0) ≈ testutils_fd_derivative(dtge, 1.0) rtol = 1e-5
    end

    @testset "bubble/dew type stability" begin
        saturation_temperature(cPR("isobutane"), 1.7855513185537157e6; crit_retry = false)

        admodel = cPR(["R134a", "propane"])
        @test @inferred(bubble_pressure(admodel, 300.0, [0.5, 0.5])) isa Tuple{Float64, Float64, Float64, Vector{Float64}}
        @test @inferred(bubble_temperature(admodel, 300.0, [1.0, 0.0])) isa Tuple{Float64, Float64, Float64, Vector{Float64}}
        @test @inferred(dew_pressure(admodel, 300.0, [0.0, 1.0])) isa Tuple{Float64, Float64, Float64, Vector{Float64}}
        @test @inferred(dew_temperature(admodel, 300.0, [0.5, 0.5])) isa Tuple{Float64, Float64, Float64, Vector{Float64}}
        T = 313.15
        @test @inferred(bubble_pressure(system1, T, [1.0, 0.0])) isa Tuple{Float64, Float64, Float64, Vector{Float64}}
    end

    @testset "bubble pressure issue (#661)" begin
        m1 = EOS_CG(["carbon dioxide", "carbon monoxide"])
        m2 = EOS_CG(["carbon dioxide", "oxygen"])
        m3 = EOS_CG(["carbon dioxide", "methane"])
        m4 = EOS_CG(["carbon dioxide", "hydrogen sulfide"])
        z = [0.95, 0.05]
        T = [270.0, 290.0, 290.0, 290.0]
        res1 = bubble_pressure(m1, T[1], z)
        res2 = bubble_pressure(m2, T[2], z)
        res3 = bubble_pressure(m3, T[3], z)
        res4 = bubble_pressure(m4, T[4], z)
        @test res1[1] ≈ 5316474.095
        @test res2[1] ≈ 7193854.424
        @test res3[1] ≈ 6565338.077
        @test res4[1] ≈ 5223389.721
    end
end

@testset "Two-phase PS entropy specification" begin
    model = cPR(["ethane", "methane"], idealmodel = ReidIdeal)
    p = 101325.0
    for scale in (1.0, 2.0)
        z = scale .* [1.2, 1.2]
        h = scale * -13831.0
        reference = ph_flash(model, p, h, z)
        s = entropy(model, reference)
        @test length(reference.fractions) == 2
        @test enthalpy(model, reference) ≈ h rtol = 1e-6
        for seeded in (false, true)
            result = seeded ? ps_flash(model, p, s, z; flash_result = deepcopy(reference)) : ps_flash(model, p, s, z)
            @test length(result.fractions) == 2
            @test result.data.T ≈ reference.data.T rtol = 1e-6
            @test entropy(model, result) ≈ s rtol = 1e-6 atol = 1e-7
            @test sum(result.fractions) ≈ sum(z) rtol = 1e-8
        end
        # Cover the entropy residual in either specification position.
        n = sum(z)
        input = vcat(reduce(vcat, reference.compositions), reference.volumes,
            reference.fractions ./ n, reference.data.T)
        output = similar(input)
        for specs in (Clapeyron.FlashSpecifications(pressure, p, entropy, s/n),
            Clapeyron.FlashSpecifications(entropy, s/n, pressure, p))
            Clapeyron.xy_flash_neq(output, model, z/n, 2, input, specs, nothing)
            @test abs(output[end - 1]) < 1e-6
            @test abs(output[end]) < 1e-6
        end
    end
end

@testset "γ-ϕ flashes" begin
    ew = CompositeModel(["ethanol", "water"]; liquid = NRTL, fluid = PR(["ethanol", "water"]; idealmodel = ReidIdeal))
    mw = CompositeModel(["methanol", "water"]; liquid = NRTL,
        fluid = CompositeModel(["methanol", "water"]; gas = ReidIdeal, saturation = DIPPR101Sat, liquid = RackettLiquid))
    wh = CompositeModel(["water", "hexane"]; liquid = UNIFAC,
        fluid = CompositeModel(["water", "hexane"]; gas = ReidIdeal, saturation = DIPPR101Sat, liquid = RackettLiquid))

    res_rr = Clapeyron.tp_flash2(ew, 1e5, 356.0, [0.4, 0.6], RRTPFlash())
    @test Clapeyron.tp_flash2(ew, 1e5, 356.0, [0.4, 0.6], DETPFlash()).volumes ≈ res_rr.volumes rtol = 1e-4

    @test Clapeyron.numphases(Clapeyron.tp_flash2(mw, 5e4, 354.78, [0.05, 0.95], MultiPhaseTPFlash())) == 1
    res = Clapeyron.tp_flash2(ew, 1e5, 340.0, [0.4, 0.6], MultiPhaseTPFlash())
    @test Clapeyron.numphases(res) == 1
    @test res.volumes[1] > 0
    @test Clapeyron.numphases(Clapeyron.tp_flash2(wh, 1e5, 345.0, [0.35, 0.65], MultiPhaseTPFlash())) == 2
    @test Clapeyron.tp_flash2(wh, 1e5, 340.0, [0.5, 0.5], MultiPhaseTPFlash()).data.g ≈ Clapeyron.tp_flash2(wh, 1e5, 340.0, [0.5, 0.5], RRTPFlash()).data.g rtol = 1e-8

    @test Clapeyron.tp_flash2(wh, 1e5, 340.0, [0.05, 0.95], RRTPFlash()).data.vapour_idx == 2
    @test Clapeyron.tp_flash2(wh, 5e4, 314.0, [0.38, 0.62], RRTPFlash()).data.g ≈ Clapeyron.tp_flash2(wh, 5e4, 314.0, [0.38, 0.62], MultiPhaseTPFlash()).data.g rtol = 1e-8

    @test isnan(Clapeyron.temperature(ph_flash(ew, 5e4, -37234.523988, [0.05, 0.95], RRXYFlash(max_iters = 3))))
    @test_throws ArgumentError ph_flash(ew, 1e5, -31468.27, [0.4, 0.6], GeneralizedXYFlash())

    p, _, _, x = dew_pressure(ew, 343.626, [0.25, 0.75])
    @test bubble_pressure(ew, 343.626, x)[1] ≈ p rtol = 1e-8
    T, _, _, x = dew_temperature(ew, 1e5, [0.58, 0.42])
    @test bubble_temperature(ew, 1e5, x)[1] ≈ T rtol = 1e-8

    @test Clapeyron.RachfordRice.rachfordrice([1.0303712111738883, 0.4229469876961221], [0.95, 0.05]; K_tol = sqrt(eps())).V ≈ 0.0 atol = 1e-12
end
