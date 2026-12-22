@testset verbose = true "Stability: tpd, isstable, chemical_stability" begin
    symk(n, pairs) = (k = zeros(n, n); for ((i, j), v) in pairs; k[i, j] = v; k[j, i] = v; end; k)
    #reduced tangent plane distance at w, with ln φ at the root of the given phases
    function tpd_at(model, p, T, z, phase_z, w, phase_w)
        d = log.(z) .+ log.(fugacity_coefficient(model, p, T, z; phase = phase_z))
        return sum(w .* (log.(w) .+ log.(fugacity_coefficient(model, p, T, w; phase = phase_w)) .- d))
    end
    lnratio2(w, x) = sum(abs2, log.(w ./ x))

    pr4 = PR(["methane", "carbon dioxide", "butane", "water"])
    Clapeyron.set_k!(pr4, symk(4, [(1,2)=>0.10, (1,3)=>0.022, (1,4)=>0.50, (2,3)=>0.12, (2,4)=>0.19, (3,4)=>0.48]))
    pr3 = PR(["carbon dioxide", "water", "methane"])
    Clapeyron.set_k!(pr3, symk(3, [(1,2)=>0.19, (1,3)=>0.10, (2,3)=>0.50]))
    #Stateva & Tsvetkov (1994)
    srk3 = SRK(["methane", "carbon dioxide", "hydrogen sulfide"])
    Clapeyron.set_k!(srk3, symk(3, [(1,2)=>0.0933, (1,3)=>0.0823, (2,3)=>0.0989]))
    #Michelsen (1982b), nitrogen-rich natural gas
    srk6 = SRK(["methane", "ethane", "propane", "butane", "pentane", "nitrogen"])
    Clapeyron.set_k!(srk6, symk(6, [(1,6)=>0.0278, (2,6)=>0.0407, (3,6)=>0.0763, (4,6)=>0.08, (5,6)=>0.0878]))
    z4 = [0.30, 0.10, 0.20, 0.40]
    z6 = [0.5479, 0.0708, 0.0367, 0.0208, 0.0198, 0.3040]

    @testset "tpd: every minimum, with its tangent plane distance" begin
        p, T = 20e5, 300.0
        w, t, phase_z, phase_w = tpd(pr4, p, T, z4)
        #a water-rich and a butane-rich liquid: minima of the tangent plane distance, not the saddle at -0.2309
        @test t ≈ [-5.3237, -0.2355] atol = 5e-4
        @test w[2][3] ≈ 0.798 atol = 5e-3
        @test lnratio2(w[1], w[2]) > 1e-5
        for k in eachindex(t)
            @test t[k] ≈ tpd_at(pr4, p, T, z4, phase_z[k], w[k], phase_w[k]) atol = 1e-8
        end
        w1, t1, phase_z1, phase_w1 = tpd(pr4, p, T, z4; break_first = true)
        @test length(t1) == 1 && t1[1] < 0
        @test t1[1] ≈ tpd_at(pr4, p, T, z4, phase_z1[1], w1[1], phase_w1[1]) atol = 1e-8
        #a trial that stops short of its minimum (tm ≈ -7e-6) would call this feed stable
        _, t6, _, _ = tpd(srk6, 4053e3, 150.37, z6)
        @test minimum(t6) < -2e-4
    end

    @testset "tpd: TPDOptions and TPDCache" begin
        p, T = 20e5, 300.0
        @test tpd(pr4, p, T, z4; break_first = true, strategy = :pure) == tpd(pr4, p, T, z4, TPDOptions(break_first = true, strategy = :pure))
        @test tpd(pr4, p, T, z4; lle = true) == tpd(pr4, p, T, z4, TPDOptions(lle = true))
        cache = Clapeyron.TPDCache(pr4, p, T, z4)
        x = [0.1, 0.1, 0.1, 0.7]
        r1 = tpd(pr4, p, T, z4, TPDOptions(), cache)
        r2 = tpd(pr4, p, T, x, TPDOptions(), cache)
        @test r1 == tpd(pr4, p, T, z4)
        @test r2 == tpd(pr4, p, T, x)
        @test tpd(pr4, p, T, z4, TPDOptions(), cache) == r1
        @test_throws ArgumentError TPDOptions(strategy = :wrong)
        @test TPDOptions(tol_equil = 1e-20).tol_step == 1e-20
    end

    @testset "tpd: liquid trial without a liquid root at p (Stateva & Tsvetkov, 1994)" begin
        y = [0.893315, 0.0518732, 0.0548115] #vapour of the vapour-liquid split at 5877 kPa, 211.4 K
        w, t, _, phase_w = tpd(srk3, 5877e3, 211.4, y)
        @test minimum(t) < -5e-4
        @test w[argmin(t)][1] ≈ 0.7745 atol = 5e-3
        @test phase_w[argmin(t)] == :liquid
    end

    @testset "tpd: di, trivial, lle" begin
        #a stable vapour; a tangent plane shifted up by 100 lies above the Gibbs energy surface
        @test isempty(tpd(pr4, 2e5, 460.0, z4)[2])
        @test !isempty(tpd(pr4, 2e5, 460.0, z4; di = fill(100.0, 4))[2])
        #di and trivial follow the removal of a component absent from the feed
        @test !isempty(tpd(pr4, 2e5, 460.0, [0.3, 0.0, 0.3, 0.4]; di = fill(100.0, 4), trivial = [[0.3, 0.0, 0.3, 0.4]])[2])
        p, T = 20e5, 300.0
        w, _, _, _ = tpd(pr4, p, T, z4)
        w2, _, _, _ = tpd(pr4, p, T, z4; trivial = [w[1]])
        @test length(w2) == length(w) - 1
        @test all(wi -> lnratio2(wi, w[1]) > 1e-5, w2)
        wl, tl, _, phase_wl = tpd(pr4, p, T, z4; lle = true)
        @test !isempty(tl)
        @test all(==(:liquid), phase_wl)
        @test all(wi -> identify_phase(pr4, p, T, wi; phase = :liquid) == :liquid, wl)
    end

    @testset "tpd: small negative tangent plane distance near the feed" begin
        #the liquid trial ends on a vapour-like root next to the feed: the instability is real (tm ≈ -4.6e-7)
        w, t, _, _ = tpd(pr3, 10e6, 370.0, [0.3, 0.4, 0.3])
        @test any(ti -> -1e-6 < ti < -1e-7, t)
        @test minimum(t) ≈ -2.8675 atol = 1e-3
        @test isempty(tpd(pr3, 100e5, 700.0, [0.3, 0.4, 0.3])[2])
    end

    @testset "isstable and chemical_stability" begin
        @test !isstable(pr4, 20e5, 300.0, z4)
        @test !chemical_stability(pr4, 20e5, 300.0, z4)
        @test isstable(pr4, 2e5, 460.0, z4)
        @test chemical_stability(pr4, 2e5, 460.0, z4)
        @test !chemical_stability(srk3, 5877e3, 211.4, [0.893315, 0.0518732, 0.0548115])
        @test chemical_stability(pr3, 100e5, 700.0, [0.3, 0.4, 0.3])
    end

    @testset "tpd: activity model" begin
        model = UNIFAC(["water", "hexane"])
        w, t, _, phase_w = tpd(model, 1e5, 300.0, [0.5, 0.5]; lle = true)
        @test !isempty(t) && all(<(0), t)
        @test all(==(:liquid), phase_w)
        @test tpd(model, 1e5, 300.0, [0.5, 0.5]; lle = true) == tpd(model, 1e5, 300.0, [0.5, 0.5], TPDOptions(lle = true))
        @test !chemical_stability(model, 1e5, 300.0, [0.5, 0.5])
        @test chemical_stability(UNIFAC(["water", "ethanol"]), 1e5, 300.0, [0.5, 0.5])
    end

    @testset "tpd: explicit-solvent electrolyte" begin
        model = SAFTVREMie(["water", "ethanol"], ["sodium", "chloride"]; assoc_options = AssocOptions(combining = :elliott))
        z = molality_to_composition(model, [("sodium chloride", ["sodium" => 1, "chloride" => 1])], [6.0], [0.5, 0.5])
        r = tpd(model, 1e5, 298.15, z)
        @test !isempty(r[2])
        @test all(w -> abs(sum(w .* Clapeyron.component_charges(model))) < 1e-12, r[1])
        #the second-order stage is skipped for these models in the method form too
        @test tpd(model, 1e5, 298.15, z, TPDOptions()) == r
        #the mean ionic approach of the same model (salt basis) has no composition derivatives of ln φ: no second-order
        #stage either
        @test tpd(MeanIonicApproach(model), 1e5, 298.15, z[1:3]) isa Tuple
    end

    @testset "tpd: BigFloat" begin
        model = PR(["methane", "propane"])
        p, T, z = 50e5, 250.0, [0.5, 0.5]
        w, t, phase_z, phase_w = tpd(model, p, T, z)
        pb, Tb, zb = big(p), big(T), big.(z)
        wb, tb, _, _ = tpd(model, pb, Tb, zb)
        @test !isempty(tb)
        @test eltype(tb) == BigFloat
        @test length(tb) == length(t)
        @test Float64.(tb) ≈ t rtol = 1e-12
        @test Float64.(wb[1]) ≈ w[1] atol = 1e-12
        #a tighter tolerance converges the trial beyond Float64: at the minimum, ln wᵢ + ln φᵢ(w) - dᵢ equals tpd
        wt, tt, _, _ = tpd(model, pb, Tb, zb; tol_equil = 1e-25)
        d = log.(zb) .+ log.(fugacity_coefficient(model, pb, Tb, zb; phase = phase_z[1]))
        lnφ = log.(fugacity_coefficient(model, pb, Tb, wt[1]; phase = phase_w[1]))
        @test maximum(abs.(log.(wt[1]) .+ lnφ .- d .- tt[1])) < 1e-20
    end
end
