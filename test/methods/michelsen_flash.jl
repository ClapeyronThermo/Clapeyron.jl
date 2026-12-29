@testset verbose = true "MichelsenTPFlash: stability-based flash" begin
    symk(n, pairs) = (k = zeros(n, n); for ((i, j), v) in pairs; k[i, j] = v; k[j, i] = v; end; k)
    #database constants, with the given kᵢⱼ (zero otherwise)
    db(M, comps, kij = []) = (m = M(comps); Clapeyron.set_k!(m, symk(length(comps), kij)); m)
    #constants as given in the source of the state, kᵢⱼ = 0
    given(M, comps, Tc, Pc, ω, Mw) = M(comps; userlocations = (; Tc, Pc, Mw, acentricfactor = ω, k = zeros(length(comps), length(comps))),
                                       alpha_userlocations = (; acentricfactor = ω))
    #largest difference of ln fᵢ between the phases of a two-phase result, at its volumes
    function lnf_spread(model, p, T, r)
        lnf = [log.(x) .+ log.(Clapeyron.VT_fugacity_coefficient(model, v, T, x, p)) for (x, v) in zip(r.compositions, r.volumes)]
        both = (r.compositions[1] .> 0) .& (r.compositions[2] .> 0)
        return maximum(abs.(lnf[1] .- lnf[2])[both])
    end
    nphases(r) = Clapeyron.numphases(r, true)
    #bound on the fugacity spread of a two-phase result, from the default K_tol
    LNF_TOL = 100 * sqrt(eps(Float64))

    @testset "states that the Wilson K-value start gets wrong" begin
        #(model, p, T, z, number of phases, vapour index, Gibbs energy). Before, the flash returned one
        #phase, an unstable vapour-liquid split, or NaN.
        heavy = given(PR, ["water", "C2-C11", "C12-C16", "C17-C21", "C22-C27", "C28-C35", "C36-C49", "C50+"],
                      [647.37, 635.64, 701.24, 772.05, 826.3, 879.55, 936.97, 1260.0], [22.12e6, 2.411e6, 1.925e6, 1.51e6, 1.229e6, 0.994e6, 0.779e6, 0.6e6],
                      [0.344, 0.4645, 0.6087, 0.788, 0.9467, 1.1042, 1.273, 1.65], [18.02, 143.66, 193.82, 263.4, 336.29, 430.48, 573.05, 1033.96])
        states = [
            #liquid-liquid splits of hydrocarbon/water mixtures (Lapène et al., 2010)
            (db(PR, ["methane", "nonane", "water"]), 240e5, 310.0, [0.4, 0.2, 0.4], 2, -1, -4.70909874887),
            (db(PR, ["ethane", "water"]), 3412200.0, 288.33, [0.5, 0.5], 2, -1, -5.2900880283),
            (db(PR, ["hexane", "water"]), 502800.0, 353.15, [0.5, 0.5], 2, -1, -5.56153523777),
            (given(PR, ["nitrogen", "C10", "C20", "water"], [126.2, 622.0, 782.0, 647.0], [3.4e6, 2.53e6, 1.46e6, 22.05e6],
                   [0.04, 0.443, 0.816, 0.344], [28.0, 134.0, 275.0, 18.0]), 200e5, 450.0, [0.1, 0.1, 0.25, 0.55], 2, -1, -5.07246050423),
            #a vapour-liquid split of a heavy oil with steam (Lapène et al., 2010)
            (heavy, 7e5, 438.45, [0.983415, 0.000325, 0.003012, 0.00257, 0.002252, 0.001912, 0.001676, 0.004838], 2, 2, -4.20149809589),
            #Michelsen (1982b), table 1, point I: a natural gas close to its critical point
            (db(SRK, ["methane", "ethane", "propane", "butane", "pentane", "hexane", "nitrogen"]), 7092750.0, 213.0,
             [0.943, 0.027, 0.0074, 0.0049, 0.0027, 0.001, 0.014], 2, -1, -0.549463576074),
            #Michelsen & Mollerup (2007): methane/H₂S and methane/CO₂/H₂S, two liquids; a single gas
            (db(SRK, ["methane", "hydrogen sulfide"], [(1, 2) => 0.08]), 4052000.0, 190.0, [0.5, 0.5], 2, -1, -2.71243718614),
            (db(SRK, ["methane", "carbon dioxide", "hydrogen sulfide"], [(1, 2) => 0.12, (2, 3) => 0.12, (1, 3) => 0.08]), 1950000.0, 170.0,
             [0.03, 0.5, 0.47], 2, -1, -5.3551832361),
            (db(SRK, ["nitrogen", "methane", "ethane", "propane", "butane", "pentane"]), 60e5, 330.0, [0.304, 0.5479, 0.0708, 0.0367, 0.0208, 0.0198], 1, 2, -2.24647936327),
            #a single liquid near the critical point of ethane/heptane
            (given(PR, ["ethane", "heptane"], [305.4, 540.3], [4.82e6, 2.74e6], [0.098, 0.305], [30.07, 100.2]), 60e5, 480.0, [0.2654, 0.7346], 1, 2, -3.55720938418),
            #methane/CO₂/water, two liquids (Hammer, 2025)
            (db(SRK, ["methane", "carbon dioxide", "water"]), 5e6, 240.0, [0.05, 0.9, 0.05], 2, -1, -2.42580859009),
        ]
        for (model, p, T, z, np, vapour_idx, g) in states
            for r in (method === nothing ? Clapeyron.tp_flash2(model, p, T, z) : Clapeyron.tp_flash2(model, p, T, z, method) for method in (nothing, MichelsenTPFlash()))
                @test nphases(r) == np
                @test r.data.g ≈ g rtol = 1e-8
                np == 2 && @test r.data.vapour_idx == vapour_idx
                np == 2 && @test lnf_spread(model, p, T, r) < LNF_TOL
            end
        end
    end

    @testset "default: one split, no verification" begin
        #one stability test and one split: no worse than the flash before the stability test (Gibbs energies of tp_flash2
        #with its defaults on master)
        ω = [0.262, 0.212, 0.344]
        wbt = given(PR, ["toluene", "benzene", "water"], [593.0, 562.0, 647.0], [4.10e6, 4.89e6, 22.05e6], ω, [92.13, 78.11, 18.02])
        wc6 = db(PR, ["water", "hexane"], [(1, 2) => 0.48])
        pr4 = db(PR, ["methane", "carbon dioxide", "butane", "water"], [(1, 2) => 0.10, (1, 3) => 0.022, (1, 4) => 0.50, (2, 3) => 0.12, (2, 4) => 0.19, (3, 4) => 0.48])
        mh = UNIFAC(["methanol", "hexane"])
        cases = [(wbt, 101325.0, 343.0, [0.01, 0.70, 0.29], -5.9399544602530305),
                 (wc6, 1e5, 300.0, [0.5, 0.5], -7.381931824865933),
                 (pr4, 20e5, 300.0, [0.30, 0.10, 0.20, 0.40], -5.167808132852674),
                 (mh, 1e5, 290.0, [0.5, 0.5], -0.04524186270571544)]
        for (model, p, T, z, g_master) in cases
            r = Clapeyron.tp_flash2(model, p, T, z)
            #(the activities of the two liquids of mh: testset "activity models")
            nphases(r) == 2 && !(model isa Clapeyron.ActivityModel) && @test lnf_spread(model, p, T, r) < LNF_TOL
            @test r.data.g <= g_master + 1e-9 * (1 + abs(g_master))
        end
        #with equilibrium = :vle the liquid-liquid split of toluene/benzene/water is excluded: a vapour-liquid split, with a
        #vapour-like phase 2
        rv = Clapeyron.tp_flash2(wbt, 101325.0, 343.0, [0.01, 0.70, 0.29], MichelsenTPFlash(equilibrium = :vle))
        @test nphases(rv) == 2 && rv.data.vapour_idx == 2
        @test 101325.0 * rv.volumes[2] / (Clapeyron.R̄ * 343.0) > 0.5
        #methane/CO₂/H₂S at 170 K, 19.5 bar is unstable only to a second liquid: with equilibrium = :vle the result is one
        #liquid, without an error by default
        srk_ll = db(SRK, ["methane", "carbon dioxide", "hydrogen sulfide"], [(1, 2) => 0.12, (2, 3) => 0.12, (1, 3) => 0.08])
        @test nphases(Clapeyron.tp_flash2(srk_ll, 1950000.0, 170.0, [0.03, 0.5, 0.47], MichelsenTPFlash(equilibrium = :vle, strict = true))) == 1
    end

    @testset "the remainder of a split start on its stable root" begin
        #butane/water with kᵢⱼ = 2.0 at 1 bar, 300 K: the stability test labels the feed a liquid and finds a liquid trial
        #phase rich in water; the remainder, almost pure butane, is a vapour on its stable root (as HELDTPFlash finds).
        #Before, it stayed on its liquid root: two liquids, with a vapour trial phase at tm ≈ -0.9 against them
        bw2 = db(PR, ["butane", "water"], [(1, 2) => 2.0])
        p, T, z = 1e5, 300.0, [0.5, 0.5]
        for method in (nothing, MichelsenTPFlash(), MichelsenTPFlash(full_tpd = true, strict = true))
            r = method === nothing ? Clapeyron.tp_flash2(bw2, p, T, z) : Clapeyron.tp_flash2(bw2, p, T, z, method)
            @test nphases(r) == 2 && r.data.vapour_idx == 2
            #each phase on its stable volume root
            @test all(k -> isapprox(r.volumes[k], volume(bw2, p, T, r.compositions[k]), rtol = 1e-6), 1:2)
            @test lnf_spread(bw2, p, T, r) < LNF_TOL
        end
        #ethane/water at 46.1 bar, 303.3 K (Aksenov et al., 2025), near the three-phase line: the remainder of the feed and
        #the water-rich trial phase is pure ethane with a single volume root. It stays a liquid, and the split ends at the
        #stable two liquids; as a vapour, it ends at a vapour-liquid split that is not stable
        c2w = db(PR, ["ethane", "water"])
        r = Clapeyron.tp_flash2(c2w, 4.6146e6, 303.30, [0.5, 0.5])
        @test nphases(r) == 2 && r.data.vapour_idx == -1
        @test lnf_spread(c2w, 4.6146e6, 303.30, r) < LNF_TOL
    end

    @testset "the start of a split is the minimum along the trial phase" begin
        #SRK methane/hydrogen sulfide, 190 K, 40.52 bar, z = [0.5, 0.5]: two liquids (Michelsen & Mollerup, 2007, p. 294);
        #a vapour-liquid split, 2.4e-3 RT higher, also satisfies equal fugacities
        c1s = db(SRK, ["methane", "hydrogen sulfide"], [(1, 2) => 0.08])
        p, T = 40.52e5, 190.0
        gred(r) = sum(r.fractions[k] * sum(r.compositions[k] .* (log.(r.compositions[k]) .+
                      log.(Clapeyron.VT_fugacity_coefficient(c1s, r.volumes[k], T, r.compositions[k])))) for k in 1:2)
        gref = gred(Clapeyron.tp_flash2(c1s, p, T, [0.5, 0.5], HELDTPFlash()))
        #feeds that differ by rounding: the upper bound of the split's fraction is hit exactly, or missed by one ulp
        for i in -10:10
            z = [0.5 + i * 1e-13, 0.5 - i * 1e-13]
            test = Clapeyron.tpd2(c1s, p, T, z)
            w, phase_w = test.compositions[1], test.phases[1]
            vz, vw = volume(c1s, p, T, z, phase = test.data.phase), volume(c1s, p, T, w, phase = phase_w)
            _, _, dg = Clapeyron.michelsen_split_line(c1s, p, T, z, w, test.data.phase, phase_w, vz, vw, :unknown)
            line(β) = (x = (z .- β .* w) ./ (1 - β); β * Clapeyron.modified_gibbs(c1s, p, T, w, phase_w)[1] +
                       (1 - β) * Clapeyron.modified_gibbs(c1s, p, T, x, :liquid)[1] - Clapeyron.modified_gibbs(c1s, p, T, z, test.data.phase)[1])
            @test dg <= minimum(line, range(0, 0.999 * minimum(z ./ w), length = 50)) + 1e-10
            r = Clapeyron.tp_flash2(c1s, p, T, z)
            @test lnf_spread(c1s, p, T, r) < LNF_TOL
            @test gred(r) ≈ gref atol = 1e-8
        end
    end

    @testset "full_tpd: more starts and verification" begin
        #toluene/benzene/water (Lapène et al., 2010), 343 K, 1 atm: two liquids, stable
        ω = [0.262, 0.212, 0.344]
        wbt = given(PR, ["toluene", "benzene", "water"], [593.0, 562.0, 647.0], [4.10e6, 4.89e6, 22.05e6], ω, [92.13, 78.11, 18.02])
        p, T, z = 101325.0, 343.0, [0.01, 0.70, 0.29]
        r = Clapeyron.tp_flash2(wbt, p, T, z, MichelsenTPFlash(full_tpd = true, strict = true))
        @test nphases(r) == 2 && r.data.vapour_idx == -1
        @test r.data.g ≈ -5.93995446025 rtol = 1e-8
        #with equilibrium = :vle the liquid-liquid split is excluded: the vapour-liquid split is not stable
        @test_throws ErrorException Clapeyron.tp_flash2(wbt, p, T, z, MichelsenTPFlash(equilibrium = :vle, full_tpd = true, strict = true))
        #water/hexane at 1 bar: two liquids
        wc6 = db(PR, ["water", "hexane"], [(1, 2) => 0.48])
        r = Clapeyron.tp_flash2(wc6, 1e5, 300.0, [0.5, 0.5], MichelsenTPFlash(full_tpd = true))
        @test nphases(r) == 2 && r.data.vapour_idx == -1
        @test r.data.g ≈ -7.38193182487 rtol = 1e-8
        #the same liquid feed near its bubble point, with K_tol = 1e-3: the vapour stationary point (tm -4.7e-4) is within
        #K_tol of the tangent plane, the liquid ones (tm -4.94 and -0.27) are excluded by :vle. One liquid is returned;
        #full_tpd reports the excluded split
        m_vle = MichelsenTPFlash(equilibrium = :vle, strict = true, K_tol = 1e-3)
        @test nphases(Clapeyron.tp_flash2(wc6, 485250.0, 300.0, [0.5, 0.5], m_vle)) == 1
        @test_throws ErrorException Clapeyron.tp_flash2(wc6, 485250.0, 300.0, [0.5, 0.5], MichelsenTPFlash(equilibrium = :vle, full_tpd = true, strict = true, K_tol = 1e-3))
        #methane/CO₂/H₂S at 170 K, 19.5 bar is unstable only to a second liquid: full_tpd reports the excluded split
        srk_ll = db(SRK, ["methane", "carbon dioxide", "hydrogen sulfide"], [(1, 2) => 0.12, (2, 3) => 0.12, (1, 3) => 0.08])
        @test_throws ErrorException Clapeyron.tp_flash2(srk_ll, 1950000.0, 170.0, [0.03, 0.5, 0.47], MichelsenTPFlash(equilibrium = :vle, full_tpd = true, strict = true))
        #a three-phase state: the two-phase result is not stable, which full_tpd reports
        pr4 = db(PR, ["methane", "carbon dioxide", "butane", "water"], [(1, 2) => 0.10, (1, 3) => 0.022, (1, 4) => 0.50, (2, 3) => 0.12, (2, 4) => 0.19, (3, 4) => 0.48])
        z4 = [0.30, 0.10, 0.20, 0.40]
        @test nphases(Clapeyron.tp_flash2(pr4, 20e5, 300.0, z4, MichelsenTPFlash(full_tpd = true))) == 2
        @test_throws ErrorException Clapeyron.tp_flash2(pr4, 20e5, 300.0, z4, MichelsenTPFlash(full_tpd = true, strict = true))
        #methanol/hexane (UNIFAC): two liquids
        mh = UNIFAC(["methanol", "hexane"])
        r = Clapeyron.tp_flash2(mh, 1e5, 290.0, [0.5, 0.5], MichelsenTPFlash(full_tpd = true))
        @test nphases(r) == 2 && abs(r.compositions[1][1] - r.compositions[2][1]) > 0.5
    end

    @testset "single phase: the incipient phase" begin
        #a vapour 1-2 K above its dew point (Stateva & Tsvetkov, 1994): the incipient phase is the liquid nearest to
        #forming, a stationary point of the stability test (ln xᵢ + ln φᵢ(x) - dᵢ is the same for every component)
        srk3 = db(SRK, ["methane", "carbon dioxide", "hydrogen sulfide"], [(1, 2) => 0.0933, (1, 3) => 0.0823, (2, 3) => 0.0989])
        p, T, z = 5877e3, 294.0, [0.5, 0.1, 0.4]
        r = Clapeyron.tp_flash2(srk3, p, T, z)
        x, y = r.compositions
        @test r.fractions ≈ [0.0, 1.0] && y ≈ z
        d = log.(z) .+ log.(Clapeyron.VT_fugacity_coefficient(srk3, r.volumes[2], T, z, p))
        t = log.(x) .+ log.(Clapeyron.VT_fugacity_coefficient(srk3, r.volumes[1], T, x, p)) .- d
        @test maximum(t) - minimum(t) < 1e-6 && minimum(t) > 0
        @test x[3] > 0.8
        #every trial phase ends at the feed: the incipient phase is the feed, all K-values are 1
        r = Clapeyron.tp_flash2(PR(["methane", "ethane", "propane"]), 100e5, 700.0, [0.3, 0.4, 0.3])
        @test nphases(r) == 1 && all(isone, r.compositions[2] ./ r.compositions[1])
    end

    @testset "failed split and strict" begin
        #with ss_iters = 1 and K_tol = 1e-14 the split fails the convergence check: it is returned as computed, or an
        #error is thrown with strict = true
        wc6 = db(PR, ["water", "hexane"], [(1, 2) => 0.48])
        method = MichelsenTPFlash(ss_iters = 1, K_tol = 1e-14)
        r = Clapeyron.tp_flash2(wc6, 1e5, 300.0, [0.5, 0.5], method)
        @test all(isfinite, r.fractions) && all(x -> all(isfinite, x), r.compositions) && nphases(r) == 2
        @test r.compositions[1] != r.compositions[2]
        @test_throws ErrorException Clapeyron.tp_flash2(wc6, 1e5, 300.0, [0.5, 0.5], MichelsenTPFlash(ss_iters = 1, K_tol = 1e-14, strict = true))
    end

    @testset "activity models" begin
        #the same procedure: the activities of the two liquids are equal
        model = UNIFAC(["water", "hexane"])
        p, T, z = 1e5, 300.0, [0.5, 0.5]
        r = Clapeyron.tp_flash2(model, p, T, z)
        x, y = r.compositions
        @test nphases(r) == 2 && r.data.vapour_idx == -1
        @test Clapeyron.dnorm(activity_coefficient(model, p, T, x) .* x, activity_coefficient(model, p, T, y) .* y) < 1e-7
        #liquid-liquid only, without initial values: the stability test with liquid trial phases decides
        rl = Clapeyron.tp_flash2(model, p, T, z, MichelsenTPFlash(equilibrium = :lle))
        @test nphases(rl) == 2 && rl.data.vapour_idx == -1
        @test rl.data.g ≈ r.data.g rtol = 1e-8
        #a single liquid: its incipient phase is the vapour stationary point, the vapour of stability = false
        bt = UNIFAC(["benzene", "toluene"])
        r1, r0 = Clapeyron.tp_flash2(bt, 101325.0, 300.0, [0.5, 0.5]), Clapeyron.tp_flash2(bt, 101325.0, 300.0, [0.5, 0.5], MichelsenTPFlash(stability = false))
        @test r1.fractions == [1.0, 0.0] && r1.data.vapour_idx == 2
        @test r1.compositions[2] ≈ r0.compositions[2] rtol = 1e-8
        #methanol/hexane: the splits from the stationary points end at the trivial solution (both phases the feed); the
        #split from the initial values of stability = false gives the two liquids
        model = UNIFAC(["methanol", "hexane"])
        r = Clapeyron.tp_flash2(model, 1e5, 290.0, [0.5, 0.5])
        @test nphases(r) == 2 && abs(r.compositions[1][1] - r.compositions[2][1]) > 0.5
        @test r.data.g ≈ Clapeyron.tp_flash2(model, 1e5, 290.0, [0.5, 0.5], MichelsenTPFlash(stability = false)).data.g rtol = 1e-8
    end

    @testset "defaults" begin
        #tp_flash uses ss_iters = 15 and Newton's method for cubics, the defaults of MichelsenTPFlash otherwise
        cubic = PR(["methane", "propane"])
        r = Clapeyron.tp_flash2(cubic, 50e5, 250.0, [0.5, 0.5])
        @test r.compositions == Clapeyron.tp_flash2(cubic, 50e5, 250.0, [0.5, 0.5], MichelsenTPFlash(ss_iters = 15, second_order = true)).compositions
        #not with noncondensables or nonvolatiles
        mc = Clapeyron.init_preferred_method(tp_flash, cubic, (nonvolatiles = ["propane"],))
        @test mc isa MichelsenTPFlash && mc.ss_iters == 21 && !mc.second_order
        saft = PCSAFT(["methane", "propane"])
        r = Clapeyron.tp_flash2(saft, 50e5, 250.0, [0.5, 0.5])
        @test r.compositions == Clapeyron.tp_flash2(saft, 50e5, 250.0, [0.5, 0.5], MichelsenTPFlash()).compositions
        m = MichelsenTPFlash()
        @test m.stability && !m.full_tpd && !m.strict
        @inferred Clapeyron.tp_flash_impl(cubic, 50e5, 250.0, [0.5, 0.5], MichelsenTPFlash())
        r = Clapeyron.tp_flash2(cubic, 50e5, 250.0, [0.5, 0.5], MichelsenTPFlash())
        x, y = r.compositions
        out = Clapeyron.update_K!(similar(x), cubic, 50e5, 250.0, x, y, [0.5, 0.5], r.fractions[2], (r.volumes[1], r.volumes[2]),
                                  (:liquid, :vapour), (falses(2), falses(2)))
        @test length(out) == 5
        @test out[5] ≈ lnf_spread(cubic, 50e5, 250.0, r) atol = 1e-12
        @test Clapeyron.typed_flash_result(BigFloat, r).fractions isa Vector{BigFloat}
    end

    @testset "the incipient phase's volume matches its composition (#722)" begin
        model = PR(["n-Propane", "n-Butane", "n-Pentane"])
        z = [0.5387358764517459, 0.41587305276545855, 0.04539107078279546]
        T = 329.8433241022147
        #a liquid feed with an incipient vapour (index 2), and a vapour feed with an incipient liquid (index 1)
        for (p, inc) in ((1.6005646620614817e6, 2), (850000.0, 1))
            for method in (MichelsenTPFlash(), MichelsenTPFlash(stability = false), RRTPFlash())
                r = Clapeyron.tp_flash2(model, p, T, z, method)
                w, v = r.compositions[inc], r.volumes[inc]
                @test nphases(r) == 1 && iszero(r.fractions[inc])
                @test sum(w) ≈ 1 atol = 1e-12
                @test Clapeyron.pressure(model, v, T, w) ≈ p rtol = 1e-7
            end
        end
    end

    @testset "review focus" begin
        wc6 = db(PR, ["water", "hexane"], [(1, 2) => 0.48])
        r = Clapeyron.tp_flash2(wc6, 1e5, 300.0, [0.5, 0.5])
        #initial values (the polishing step of CEMFlash): the split from them, without the quick test and the stability test
        @test Clapeyron.tp_flash2(wc6, 1e5, 300.0, [0.5, 0.5], Clapeyron.cem_polish_method(MichelsenTPFlash(), r)).data.g ≈ r.data.g rtol = 1e-10
        #constraints (through the quick test here; through the stability test of the feed below): water stays out of the
        #vapour
        bw = db(PR, ["butane", "water"], [(1, 2) => 0.48])
        rn = Clapeyron.tp_flash2(bw, 1e5, 300.0, [0.5, 0.5], MichelsenTPFlash(nonvolatiles = ["water"]))
        r0 = Clapeyron.tp_flash2(bw, 1e5, 300.0, [0.5, 0.5], MichelsenTPFlash(nonvolatiles = ["water"], stability = false))
        @test nphases(rn) == 2 && iszero(rn.compositions[2][2])
        @test lnf_spread(bw, 1e5, 300.0, rn) < LNF_TOL
        @test rn.data.g <= r0.data.g + 1e-9
        #a stable liquid with nonvolatiles (the stability test of the feed decides): the incipient vapour has none of them
        rs = Clapeyron.tp_flash2(PR(["pentane", "hexane"]), 1e5, 300.0, [0.5, 0.5], MichelsenTPFlash(nonvolatiles = ["hexane"]))
        @test nphases(rs) == 1 && iszero(rs.compositions[2][2]) && rs.compositions[2][1] ≈ 1
        #BigFloat pressure and temperature, through the stability test of the feed and split_phase_tpd
        rb = Clapeyron.tp_flash2(wc6, big(1e5), big(300.0), [0.5, 0.5], MichelsenTPFlash())
        @test rb.fractions isa Vector{BigFloat} && nphases(rb) == 2 && rb.data.vapour_idx == -1
        @test Float64(rb.data.g) ≈ r.data.g rtol = 1e-8
        #a trace component that the feed cannot hold: hexane at 1e-10 in water (solubility ~1e-22 with this kᵢⱼ), split
        #with a phase fraction bounded by 1e-10
        rt = Clapeyron.tp_flash2(wc6, 1e5, 300.0, [1 - 1e-10, 1e-10])
        @test all(isfinite, rt.fractions) && all(x -> all(isfinite, x), rt.compositions) && all(isfinite, rt.volumes)
        @test rt.data.g <= Clapeyron.tp_flash2(wc6, 1e5, 300.0, [1 - 1e-10, 1e-10], MichelsenTPFlash(stability = false)).data.g + 1e-12
        #equilibrium = :lle with an equation of state: no quick test, liquid trial phases
        rl = Clapeyron.tp_flash2(wc6, 1e5, 300.0, [0.5, 0.5], MichelsenTPFlash(equilibrium = :lle))
        @test nphases(rl) == 2 && rl.data.vapour_idx == -1
        @test rl.data.g ≈ r.data.g rtol = 1e-8
    end
end
