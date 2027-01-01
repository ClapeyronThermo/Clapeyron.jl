@testset verbose = true "HELD flash" begin
    #mole balance, equal ln f̂ᵢ in all the phases (of the electroneutral combinations with ions), and the input unchanged
    function held_check(model, p, T, z, np; method = HELDTPFlash())
        z0 = copy(z)
        res = Clapeyron.tp_flash2(model, p, T, z, method)
        @test z == z0
        @test numphases(res) == np
        @test all(>(0), res.fractions)
        @test sum(res.fractions) ≈ sum(z)
        @test sum(res.fractions .* res.compositions) ≈ z rtol = 1e-8
        for k in 1:np
            @test pressure(model, res.volumes[k], T, res.compositions[k]) ≈ p rtol = 1e-5
        end
        return res
    end

    function held_lnf_diff(model, T, res, idx)
        μ = [Clapeyron.VT_chemical_potential(model, res.volumes[k], T, res.compositions[k]) ./ (Rgas(model)*T) for k in 1:numphases(res)]
        return maximum(abs(μ[k][i] - μ[1][i]) for k in eachindex(μ) for i in idx)
    end

    pr = PR(["methane", "butane"])

    @testset "derivatives of the objectives" begin
        #the search can cross zero in the amount variables αᵢ = 2√Wᵢ
        function check_derivatives(fgh!, u)
            n, h = length(u), 1e-5
            e(i) = h .* (1:n .== i)
            grad(v) = (g = zeros(n); fgh!(g, zeros(n, n), v); g)
            g, H = zeros(n), zeros(n, n)
            @test fgh!(g, H, u) ≈ fgh!(nothing, nothing, u)
            @test g ≈ [(fgh!(nothing, nothing, u + e(i)) - fgh!(nothing, nothing, u - e(i)))/2h for i in 1:n] rtol = 1e-6
            @test H ≈ reduce(hcat, [(grad(u + e(i)) - grad(u - e(i))) ./ 2h for i in 1:n]) rtol = 1e-6
        end
        prob = Clapeyron.HELDProblem(pr, 20e5, 300.0, [0.5, 0.5], HELDTPFlash())
        inner! = Clapeyron.held_inner(prob, [-1.0, -2.0])
        total!, _, vars = Clapeyron.held_total(prob, [0.05 0.45; 0.4 0.1], [2, 1])
        @test vars == [(1, 1), (2, 2)]
        for s1 in (-1, 1), s2 in (-1, 1)
            check_derivatives(inner!, [1.1*s1, 0.9*s2, log(2e-3)])
            check_derivatives(total!, [0.45*s1, 0.63*s2, log(6e-5), log(6e-4)])
        end
    end

    @testset "type stability" begin
        method = HELDTPFlash()
        prob = Clapeyron.HELDProblem(pr, 20e5, 300.0, [0.5, 0.5], method)
        x = @inferred Clapeyron.held_point(prob, [0.1, 0.9], :liquid)
        y = @inferred Clapeyron.held_point(prob, [0.85, 0.15], :vapour)
        phases, β = [x, y], [0.47, 0.53]
        @inferred Clapeyron.held_minimize(prob, Clapeyron.held_lnf(prob, x), y)
        @inferred Clapeyron.held_minimize_total(prob, phases, β)
        @inferred Clapeyron.held_reduce(prob, phases, β)
        @test last(@inferred Clapeyron.held_refine(prob, phases, β, method))
        @test last(@inferred Clapeyron.held_solve(prob, method))
        #there is no point with a negative amount
        @test !Clapeyron.held_isvalid(Clapeyron.held_point(prob, [-0.1, 1.1]))
    end

    @testset "binary VLE, single phases" begin
        res = held_check(pr, 20e5, 300.0, [0.5, 0.5], 2)
        @test res.compositions[1] ≈ [0.09523568475308579, 0.9047643152469143] rtol = 1e-6
        @test res.data.g ≈ -3.0524383372 rtol = 1e-8
        @test held_lnf_diff(pr, 300.0, res, 1:2) < 1e-6
        #amounts that are not normalised, and the matrix interface
        @test held_check(pr, 20e5, 300.0, [5.0, 5.0], 2).fractions ≈ 10 .* res.fractions
        x, n, g = tp_flash(pr, 20e5, 300.0, [0.5, 0.5], HELDTPFlash())
        @test x[1, :] ≈ res.compositions[1]
        @test g ≈ res.data.g
        held_check(pr, 1e5, 300.0, [0.5, 0.5], 1)
        held_check(pr, 2000e5, 300.0, [0.5, 0.5], 1)
        #a component that is not present
        pr3 = PR(["methane", "ethane", "butane"])
        res3 = Clapeyron.tp_flash2(pr3, 20e5, 300.0, [0.5, 0.0, 0.5], HELDTPFlash())
        @test numphases(res3) == 2
        @test res3.compositions[1][2] == 0
    end

    @testset "VLE and LLE at the same conditions" begin
        #system I of Pereira et al. (2012)
        srk = SRK(["hydrogen sulfide", "methane"])
        Clapeyron.set_k!(srk, [0.0 0.08; 0.08 0.0])
        vle = held_check(srk, 40*101325.0, 190.0, [0.05, 0.95], 2)
        @test vle.compositions[1][1] ≈ 0.06618 atol = 5e-3
        @test vle.compositions[2][1] ≈ 0.01731 atol = 5e-3
        lle = held_check(srk, 40*101325.0, 190.0, [0.5, 0.5], 2)
        @test lle.compositions[1][1] ≈ 0.88861 atol = 5e-3
        @test lle.compositions[2][1] ≈ 0.07969 atol = 5e-3
    end

    @testset "three and four phases" begin
        srk = SRK(["hexane", "aniline", "1,1,2-trichloroethane", "water", "nitrogen"], mixing = MHV2Rule, activity = UNIFAC)
        res = held_check(srk, 1e5, 278.15, fill(0.2, 5), 4)
        ref = Clapeyron.tp_flash2(srk, 1e5, 278.15, fill(0.2, 5), MultiPhaseTPFlash())
        @test res.data.g ≈ ref.data.g rtol = 1e-8
        @test held_lnf_diff(srk, 278.15, res, 1:5) < 1e-6

        #vapour-liquid-liquid, close to the critical point of the hydrocarbons
        saft = PCSAFT(["methane", "ethane", "propane", "butane", "water"], assoc_options = AssocOptions(combining = :elliott))
        z = [0.64, 0.06, 0.28, 0.005, 0.015]
        res = held_check(saft, 90e5, 293.15, z, 3)
        @test res.fractions ≈ [0.01418916, 0.1610013, 0.8248095] rtol = 1e-4
        @test held_lnf_diff(saft, 293.15, res, 1:5) < 1e-6
    end

    @testset "traces" begin
        #the mole fraction of the second component in the first liquid is about 1e-47
        model = PR(["water", "perfluorooctane"]; alpha = NoAlpha,
            userlocations = (Tc = [1422.7985793602832, 1321.6071276636258], Pc = [5.513226164158237e7, 3.665160291771335e6],
                Mw = [18.015, 438.06], k = zeros(2, 2), l = zeros(2, 2)))
        res = held_check(model, 101325.0, 318.15, [0.5, 0.5], 2)
        @test minimum(x -> x[2], res.compositions) < 1e-40
        @test held_lnf_diff(model, 318.15, res, 1:2) < 1e-6

        #a phase with a fraction of about 1e-5
        model = PR(["carbon dioxide", "decane", "water", "hydrogen sulfide"])
        z = [0.31772351013135197, 0.0032646632863418453, 0.051579060131173166, 0.6274327664511331]
        res = held_check(model, 457186.6069321738, 218.18615244881238, z, 3)
        @test minimum(res.fractions) < 1e-4
        @test held_lnf_diff(model, 218.18615244881238, res, [1, 3, 4]) < 1e-6
    end

    @testset "failure, invalid models, derivatives" begin
        res = @test_logs (:warn,) Clapeyron.tp_flash2(pr, 20e5, 300.0, [0.5, 0.5], HELDTPFlash(max_HELD_iters = 0))
        @test all(isnan, res.fractions)
        @test_throws ArgumentError Clapeyron.tp_flash2(NRTL(["water", "ethanol"]), 1e5, 300.0, [0.5, 0.5], HELDTPFlash())
        β(p) = Clapeyron.tp_flash2(pr, p, 300.0, [0.5, 0.5], HELDTPFlash()).fractions[1]
        @test Clapeyron.Solvers.derivative(β, 20e5) ≈ (β(20e5 + 10) - β(20e5 - 10))/20 rtol = 1e-5
    end

    @testset "electrolytes" begin
        Z(model) = Clapeyron.component_charges(model)
        model = SAFTVREMie(["water", "ethanol"], ["sodium", "chloride"]; assoc_options = AssocOptions(combining = :elliott))
        salts = [("sodium chloride", ["sodium"=>1, "chloride"=>1])]
        z = molality_to_composition(model, salts, [6.0], [0.5, 0.5])
        #same split as in electrolytes.jl, without initial K-values
        res = held_check(model, 1e5, 298.15, z, 2)
        @test res.compositions[1] ≈ [0.5522792450346276, 0.012878645399699698, 0.2174210525290201, 0.2174210570366527] rtol = 1e-6
        @test all(x -> abs(dot(x, Z(model))) < 1e-10, res.compositions)
        @test held_lnf_diff(model, 298.15, res, 1:2) < 1e-6
        @test_throws ArgumentError Clapeyron.tp_flash2(model, 1e5, 298.15, [0.5, 0.3, 0.15, 0.05], HELDTPFlash())

        #the vapour in equilibrium with a brine has no salt
        res = held_check(model, 1e5, 370.0, [0.8, 0.1, 0.05, 0.05], 2)
        @test res.compositions[2][3] < 1e-20

        #two anions with the same charge: 1 - zᵢ/z_E = 0 for one of them
        model = SAFTVREMie(["water", "ethanol"], ["sodium", "chloride", "bromide"]; assoc_options = AssocOptions(combining = :elliott))
        res = held_check(model, 1e5, 298.15, [0.41, 0.41, 0.09, 0.06, 0.03], 2)
        @test all(x -> abs(dot(x, Z(model))) < 1e-10, res.compositions)
        #the pairs with sodium have the same potential in both phases
        μ = [Clapeyron.VT_chemical_potential(model, res.volumes[k], 298.15, res.compositions[k]) ./ (Rgas(model)*298.15) for k in 1:2]
        for i in 4:5
            @test μ[1][3] + μ[1][i] ≈ μ[2][3] + μ[2][i] atol = 1e-5
        end
    end
end
