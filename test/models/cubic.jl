@testset verbose = true "Cubic models" begin
    @printline
    let T = 333.15, V = 1e-3, p = 1e5, z = [0.5, 0.5], z1 = Clapeyron.SA[1.0], z2 = [0.5, 0.5], z3 = [0.333, 0.333, 0.333]
        @testset verbose = true "vdW Models" begin
            @testset "Default vdW" begin
                system = vdW(["ethane", "undecane"])
                @test Clapeyron.a_res(system, V, T, z) ≈ -0.7088380780265725 rtol = 1e-6
                #@test Clapeyron.cubic_poly(system, p, T, z)[1][1] ≈ -0.0002475728429728521 rtol = 1e-6
                @test Clapeyron.cubic_p(system, V, T, z) ≈ Clapeyron.pressure(system, V, T, z) rtol = 1e-6
            end

            @testset "Clausius" begin
                system = Clausius(["ethane", "undecane"])
                @test Clapeyron.a_res(system, V, T, z) ≈ -1.2945136000972637 rtol = 1e-6
            end

            @testset "Berthelot" begin
                system = Berthelot(["ethane", "undecane"])
                @test Clapeyron.a_res(system, V, T, z) ≈ -0.5282310106210891 rtol = 1e-6
            end
        end

        @testset verbose = true "RK Models" begin
            @testset "Default RK" begin
                system = RK(["ethane", "undecane"])
                @test Clapeyron.a_res(system, V, T, z) ≈ -0.9825375012134132 rtol = 1e-6
                #@test Clapeyron.cubic_poly(system, p, T, z)[1][1] ≈ -0.00022230043592123767 rtol = 1e-6
                @test Clapeyron.cubic_p(system, V, T, z) ≈ Clapeyron.pressure(system, V, T, z) rtol = 1e-6
                test_recombine(system)
                test_scales(system)
                test_kl(system)
            end

            @testset "SRK" begin
                system = SRK(["ethane", "undecane"])
                @test Clapeyron.a_res(system, V, T, z) ≈ -1.2640228781328529 rtol = 1e-6
            end

            @testset "SRK w/ MathiasCopemanAlpha" begin
                alpha = MathiasCopemanAlpha("perfluorohexane", userlocations = (; c1 = [1.108], c2 = [-0.408], c3 = [1.258]))
                system = SRK("perfluorohexane"; alpha)
                @test pressure(system, 0.000228, 300.0) ≈ 579083.0 rtol = 1e-4
            end

            @testset "PSRK" begin
                system = PSRK(["ethane", "undecane"])
                @test Clapeyron.a_res(system, V, T, z) ≈ -1.2301592550760436 rtol = 1e-6
                system_big = Clapeyron.promote_model(BigFloat, system)
                test_gibbs_duhem(system, V, T, z)
                #issue 576
                @test eltype(system_big) == BigFloat
            end

            @testset "tcRK" begin
                system = tcRK(["ethane", "undecane"])
                @test Clapeyron.a_res(system, V, T, z) ≈ -1.2519495469149748 rtol = 1e-6
            end

            @testset "RK w/ BMAlpha" begin
                system = RK(["ethane", "undecane"]; alpha = BMAlpha)
                @test Clapeyron.a_res(system, V, T, z) ≈ -1.2637036330429092 rtol = 1e-6

                #below Tc, this is the Soave (1972) alpha: m = 0.480 + 1.574ω - 0.176ω^2
                crit = (; Tc = [500.0], Pc = [3.0e6], Mw = [100.0], acentricfactor = [0.5])
                pure = RK(["a"]; alpha = BMAlpha, userlocations = crit, alpha_userlocations = crit)
                m = 0.480 + 1.574*0.5 - 0.176*0.5^2
                @test Clapeyron.α_function(pure, V, 350.0, z1)[1] ≈ (1 + m*(1 - sqrt(0.7)))^2 rtol = 1e-12
            end

            @testset "RK w/ PenelouxTranslation" begin
                system = RK(["ethane", "undecane"]; translation = PenelouxTranslation)
                @test Clapeyron.a_res(system, V, T, z) ≈ -0.9819562816377636 rtol = 1e-6
            end

            @testset "RK w/ BaledTranslation" begin
                system = RK(["ethane", "undecane"]; translation = BaledTranslation)
                @test Clapeyron.a_res(system, V, T, z) ≈ -0.9851760769061726 rtol = 1e-6
            end

            @testset "RK w/ KayRule" begin
                system = RK(["ethane", "undecane"]; mixing = KayRule)
                @test Clapeyron.a_res(system, V, T, z) ≈ -0.8176850121211936 rtol = 1e-6
                test_gibbs_duhem(system, V, T, z)
            end

            @testset "RK w/ HVRule" begin
                system = RK(["methanol", "benzene"]; mixing = HVRule, activity = Wilson)
                @test Clapeyron.a_res(system, V, T, z) ≈ -0.5209112693371991 rtol = 1e-6
                test_gibbs_duhem(system, V, T, z)
            end

            @testset "RK w/ MHV1Rule" begin
                system = RK(["methanol", "benzene"]; mixing = MHV1Rule, activity = Wilson)
                @test Clapeyron.a_res(system, V, T, z) ≈ -0.5091065987876959 rtol = 1e-6
                test_gibbs_duhem(system, V, T, z)
            end

            @testset "RK w/ MHV2Rule" begin
                system = RK(["methanol", "benzene"]; mixing = MHV2Rule, activity = Wilson)
                @test Clapeyron.a_res(system, V, T, z) ≈ -0.5071048453490448 rtol = 1e-6
                test_gibbs_duhem(system, V, T, z)
            end

            @testset "RK w/ WSRule" begin
                system = RK(["methanol", "benzene"]; mixing = WSRule, activity = Wilson)
                @test Clapeyron.a_res(system, V, T, z) ≈ -0.5729126903890258 rtol = 1e-6
                test_gibbs_duhem(system, V, T, z)
            end

            @testset "RK w/ modWSRule" begin
                system = RK(["methanol", "benzene"]; mixing = modWSRule, activity = Wilson)
                @test Clapeyron.a_res(system, V, T, z) ≈ -0.5531088611093051 rtol = 1e-6
                test_gibbs_duhem(system, V, T, z)
            end

            @testset "RK w/ gErRule" begin
                system = RK(["methanol", "benzene"], mixing = gErRule, activity = NRTL)
                @test Clapeyron.a_res(system, V, T, z) ≈ -0.515824384186747 rtol = 1e-6
            end
        end

        @testset verbose = true "PR Models" begin
            @testset "Default PR" begin
                system = PR(["ethane", "undecane"])
                @test Clapeyron.a_res(system, V, T, z) ≈ -1.244774062489359 rtol = 1e-6
                #@test Clapeyron.cubic_poly(system, p, T, z)[1][1] ≈ -0.0002328543992909459 rtol = 1e-6
                @test Clapeyron.cubic_p(system, V, T, z) ≈ Clapeyron.pressure(system, V, T, z) rtol = 1e-6
            end

            @testset "PR78" begin
                system = PR78(["ethane", "undecane"])
                @test Clapeyron.a_res(system, V, T, z) ≈ -1.2480164309343982 rtol = 1e-6

                #Robinson and Peng (1978), ω > 0.491: m = 0.379642 + 1.48503ω - 0.164423ω^2 + 0.016666ω^3
                crit = (; Tc = [700.0], Pc = [1.5e6], Mw = [300.0], acentricfactor = [1.0])
                heavy = PR78(["heavy"]; userlocations = crit)
                m = 0.379642 + 1.48503 - 0.164423 + 0.016666
                @test Clapeyron.α_function(heavy, V, 490.0, z1)[1] ≈ (1 + m*(1 - sqrt(0.7)))^2 rtol = 1e-12
                #definition of the acentric factor: psat/pc = 10^(-1 - ω) at Tr = 0.7
                @test saturation_pressure(heavy, 490.0)[1]/1.5e6 ≈ 0.01 rtol = 1e-3
            end

            @testset "VTPR" begin
                system = VTPR(["ethane", "undecane"])
                @test Clapeyron.a_res(system, V, T, z) ≈ -1.2363824487050494 rtol = 1e-6
                test_gibbs_duhem(system, V, T, z)
            end

            @testset "TVTPR" begin
                system = TVTPR(["ethane", "undecane"])
                @test Clapeyron.a_res(system, V, T, z) ≈ -1.2332185093557617 rtol = 1e-6
            end

            @testset "UMRPR" begin
                system = UMRPR(["ethane", "undecane"])
                @test Clapeyron.a_res(system, V, T, z) ≈ -1.1447330557895619 rtol = 1e-6
                test_gibbs_duhem(system, V, T, z)
                test_l(system)
            end

            @testset "QCPR" begin
                system = QCPR(["neon", "helium"])
                @test Clapeyron.a_res(system, V, 25, z) ≈ -0.04727884027682022 rtol = 1e-6
                @test Clapeyron.lb_volume(system, 25, z) ≈ 1.3601716423130568e-5 rtol = 1e-6
                test_scales(system)
                test_kl(system)
                test_gibbs_duhem(system, V, T, z)
                _a, _b, _c = Clapeyron.cubic_ab(system, V, 25, z)
                @test _a ≈ 0.012772722389495079 rtol = 1e-6
                @test _b ≈ 1.0728356231510917e-5 rtol = 1e-6
                @test _c ≈ -2.87335e-6 rtol = 1e-6
                #test for the single component branch
                system1 = QCPR(["helium"])
                a1 = Clapeyron.a_res(system, V, 25, [0.0, 1.0])
                @test Clapeyron.a_res(system1, V, 25, [1.0]) ≈ a1
            end

            @testset "cPR" begin
                system = cPR(["ethane", "undecane"])
                @test Clapeyron.a_res(system, V, T, z) ≈ -1.2438144556398565 rtol = 1e-6
            end

            @testset "tcPR" begin
                system = tcPR(["ethane", "undecane"])
                @test Clapeyron.a_res(system, V, T, z) ≈ -1.254190142912733 rtol = 1e-6
            end

            @testset "tcPR + Wilson (Res)" begin
                system = tcPRW(["ethane", "undecane"])
                @test Clapeyron.a_res(system, V, T, z) ≈ -1.2106271631685899 rtol = 1e-6
                test_gibbs_duhem(system, V, T, z)
            end

            @testset "EPPR78" begin
                system = EPPR78(["benzene", "isooctane"])
                @test Clapeyron.a_res(system, V, T, z) ≈ -1.1415931771485368 rtol = 1e-6
                test_gibbs_duhem(system, V, T, z)
            end

            @testset "PR w/ BMAlpha" begin
                system = PR(["ethane", "undecane"]; alpha = BMAlpha)
                @test Clapeyron.a_res(system, V, T, z) ≈ -1.2445088818575114 rtol = 1e-6
            end

            @testset "PR w/ TwuAlpha" begin
                system = PR(["ethane", "undecane"]; alpha = TwuAlpha)
                @test Clapeyron.a_res(system, V, T, z) ≈ -1.2650756692036234 rtol = 1e-6
            end

            @testset "PR w/ MTAlpha" begin
                system = PR(["ethane", "undecane"]; alpha = MTAlpha)
                @test Clapeyron.a_res(system, V, T, z) ≈ -1.2542346631395425 rtol = 1e-6
            end

            @testset "PR w/ LeiboviciAlpha" begin
                system = PR(["ethane", "undecane"]; alpha = LeiboviciAlpha)
                @test Clapeyron.a_res(system, V, T, z) ≈ -1.2480909069722526 rtol = 1e-6
            end

            @testset "PR w/ MC3PRAlpha" begin
                system = PR(["ethane", "undecane"]; alpha = MC3PRAlpha)
                @test Clapeyron.a_res(system, V, T, z) ≈ -1.2557866200818528 rtol = 1e-6
            end

            @testset "PR w/ MTTranslation" begin
                system = PR(["ethane", "undecane"]; translation = MTTranslation)
                @test Clapeyron.a_res(system, V, T, z) ≈ -1.243918482158021 rtol = 1e-6
            end

            @testset "PR w/ BaledTranslation" begin
                system = PR(["ethane", "undecane"]; translation = BaledTranslation)
                @test Clapeyron.a_res(system, V, T, z) ≈ -1.2438244560921463 rtol = 1e-6
            end

            @testset "PR w/ HVRule" begin
                system = PR(["methanol", "benzene"]; mixing = HVRule, activity = Wilson)
                @test Clapeyron.a_res(system, V, T, z) ≈ -0.6329827794751909 rtol = 1e-6
            end

            @testset "PR w/ MHV1Rule" begin
                system = PR(["methanol", "benzene"]; mixing = MHV1Rule, activity = Wilson)
                @test Clapeyron.a_res(system, V, T, z) ≈ -0.6211441939544694 rtol = 1e-6
            end

            @testset "PR w/ MHV2Rule" begin
                system = PR(["methanol", "benzene"]; mixing = MHV2Rule, activity = Wilson)
                @test Clapeyron.a_res(system, V, T, z) ≈ -0.6210843663212396 rtol = 1e-6
            end

            @testset "PR w/ LCVMRule" begin
                system = PR(["methanol", "benzene"]; mixing = LCVMRule, activity = Wilson)
                @test Clapeyron.a_res(system, V, T, z) ≈ -0.6286241404575419 rtol = 1e-6
                test_gibbs_duhem(system, V, T, z)
            end

            @testset "PR w/ WSRule" begin
                system = PR(["methanol", "benzene"]; mixing = WSRule, activity = Wilson)
                @test Clapeyron.a_res(system, V, T, z) ≈ -0.6690864227574802 rtol = 1e-6
            end

            @testset "PR w/ gErRule" begin
                system = PR(["methanol", "benzene"], mixing = gErRule, activity = NRTL)
                @test Clapeyron.a_res(system, V, T, z) ≈ -0.6272326589210412 rtol = 1e-6
            end
        end

        @testset "KU Models" begin
            system = KU(["ethane", "undecane"])
            @test Clapeyron.a_res(system, V, T, z) ≈ -1.2261554720898895 rtol = 1e-6
            @test Clapeyron.cubic_p(system, V, T, z) ≈ Clapeyron.pressure(system, V, T, z) rtol = 1e-6

            #issue #657: Zc was out of range because the database had 1/rhoc in m³/kg as Vc
            @test KU("r1233zde").params.Vc[1] ≈ 0.0002717
            @test_throws DomainError KU(["r1233zde"]; userlocations = (; Tc = [439.6], Pc = [3.623638e6], Vc = [0.0021], Mw = [130.5]))
        end

        @testset "RKPR Models" begin
            system = RKPR(["ethane", "undecane"])
            @test Clapeyron.a_res(system, V, T, z) ≈ -1.2651155195427202 rtol = 1e-6
            d1, d2 = Clapeyron.cubic_Δ(system, [0.0, 1.0])
            d10, d20 = Clapeyron.cubic_Δ(PR)
            @test d1 ≈ d10
            @test d2 ≈ d20
        end

        @testset verbose = true "Patel Teja Models" begin
            @testset "Patel Teja" begin
                system = PatelTeja(["ethane", "undecane"])
                @test Clapeyron.a_res(system, V, T, z) ≈ -1.2326465478280517 rtol = 1e-6
                @test Clapeyron.cubic_p(system, V, T, z) ≈ Clapeyron.pressure(system, V, T, z) rtol = 1e-6
            end

            @testset "PTV" begin
                system = PTV(["ethane", "undecane"])
                @test Clapeyron.a_res(system, V, T, z) ≈ -1.2696422558756286 rtol = 1e-6
                @test Clapeyron.cubic_p(system, V, T, z) ≈ Clapeyron.pressure(system, V, T, z) rtol = 1e-6
            end

            @testset "YFR" begin
                zz = [0.95, 0.05]
                system = YFR(["ethane", "undecane"])
                @test Clapeyron.a_res(system, V, T, zz) ≈ 0.17277878581138775 rtol = 1e-6
                @test Clapeyron.cubic_p(system, V, T, zz) ≈ Clapeyron.pressure(system, V, T, zz) rtol = 1e-6
                @test Clapeyron.crit_pure(YFR("water"))[3] ≈ 6.50936094952025e-5 rtol = 1e-6
            end

            @testset "PTH" begin
                system = PatelTejaHeyen(["ethane", "undecane"])
                @test Clapeyron.a_res(system, V, T, z) ≈ -1.236896672484923 rtol = 1e-6
                @test Clapeyron.cubic_p(system, V, T, z) ≈ Clapeyron.pressure(system, V, T, z) rtol = 1e-6
            end
        end
    end
    @printline

    @testset "Small Soave mixtures use the same cubic mixing parameters" begin
        fluids = ["methane", "ethane", "propane", "n-butane", "n-pentane"]
        V, T = 1e-3, 310.0
        for constructor in (PR, SRK), n in 2:5
            model = constructor(fluids[1:n])
            z = collect(1.0:n)
            function generic_mix(t, composition)
                α = Clapeyron.α_function(model, V, t, composition)
                return Clapeyron.mixing_rule(model, V, t, composition, model.mixing,
                    α, model.params.a.values, model.params.b.values)
            end
            mixed(t, composition) = Clapeyron.cubic_ab(model, V, t, composition)
            @test all(isapprox.(mixed(T, z), generic_mix(T, z); rtol = 2e-14))
            @test all(isapprox.(mixed(T, Clapeyron.SVector{n}(z)), generic_mix(T, z);
                rtol = 2e-14))
            @test Clapeyron.ForwardDiff.derivative(t -> first(mixed(t, z)), T) ≈
                  Clapeyron.ForwardDiff.derivative(t -> first(generic_mix(t, z)), T) rtol = 2e-14
            @test Clapeyron.ForwardDiff.gradient(x -> first(mixed(T, x)), z) ≈
                  Clapeyron.ForwardDiff.gradient(x -> first(generic_mix(T, x)), z) rtol = 2e-14
            @test Clapeyron.α_function(model, V, T, z) isa Vector{Float64}
        end
    end
end
