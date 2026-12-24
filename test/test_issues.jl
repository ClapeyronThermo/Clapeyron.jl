#test structs for #154
abstract type PCSAFTModel_test <: SAFTModel end

# Defining the parameters used by the model
struct PCSAFTParam_test <: EoSParam
    Mw::SingleParam{Float64}
    segment::SingleParam{Float64}
    sigma::PairParam{Float64}
    epsilon::PairParam{Float64}
    epsilon_assoc::AssocParam{Float64}
    bondvol::AssocParam{Float64}
end

@testset "Reported errors" begin
    #https://github.com/ClapeyronThermo/Clapeyron.jl/issues/104
    @testset "#104" begin
        model = VTPR(["carbon dioxide"])
        p = 1e5
        T = 273.15
        @test fugacity_coefficient(model, p, T)[1] ≈ 0.9930275329424039 rtol = 1E-6
        @test activity_coefficient(model, p, T)[1] ≈ 1.0
    end

    @testset "#154" begin
        #there was a problem when using the @newmodel macros outside the Clapeyron module. this should suffice as a test.
        # Creating a model struct called PCSAFT, which is a sub-type of PCSAFTModel, and uses parameters defined in PCSAFTParam
        @newmodel PCSAFT_test PCSAFTModel_test PCSAFTParam_test
        @newmodelsimple PCSAFT_testsimple PCSAFTModel_test PCSAFTParam_test
        @newmodelgc PCSAFT_testgc PCSAFTModel_test PCSAFTParam_test

        #test if the macros actually generate something
        @test PCSAFT_test <: EoSModel #@newmodel
        @test PCSAFT_testsimple <: EoSModel #@newmodelsimple
        @test PCSAFT_testgc <: EoSModel #@newmodelgc
    end

    @testset "#162" begin
        #a longstanding problem, init_model didn't worked with functions.
        #a long time ago, SRK was a model, but now it is just a function that returns an RK model.
        model1 = Wilson(["water", "ethanol"]; puremodel = SRK)
        @test model1 isa Clapeyron.EoSModel

        #this case is just for compatibility with the notebooks that were originally released.
        model2 = VTPR(["carbon monoxide", "carbon dioxide"]; alpha = BMAlpha)
        @test model2 isa Clapeyron.EoSModel
    end

    @testset "#188" begin
        #=
        in cubics, we do a separation between the alpha model and the main model. while this allows for unprecedented
        flexibility, this also complicates the case of the default model. there is also an unrelated error, about needing to pass Vc,
        because our database has all the critical parameters in one file
        =#
        data = (
            species = ["A", "B"],
            Tc = [18.0, 3.5],
            Pc = [2.3, 0.1],
            Mw = [1.0, 1.0],
            acentricfactor = [0.1, 0.3],
        )

        file = ParamTable(
            :single,
            data,
            name = "db1",
        )

        system = PR(["A", "B"], userlocations = [file])
        @test system.params.Tc[2] == 3.5
    end

    @testset "#212" begin
        #=
        Polar PCSAFT
        it uses `a` and `b` as site names
        =#
        model = PCPSAFT("water")
        @test model isa EoSModel
        @test "a" in model.sites.flattenedsites
        @test "b" in model.sites.flattenedsites
    end

    @testset "#75 - regression" begin
        #=
        pharmaPCSAFT, incorrect mixing rules
        =#

        userlocations = (Mw = [352.77, 18.01],
            segment = [14.174, 1.2046817736],
            sigma = [3.372, 2.7927],
            epsilon = [221.261, 353.9449],
            n_H = [2, 1],
            n_e = [2, 1],
            k = [0 -0.155; -0.155 0],
            kT = [0 2.641e-4; 2.641e-4 0],
            epsilon_assoc = Dict(
                (("griseofulvin", "e"), ("griseofulvin", "H")) => 1985.49,
                (("water08", "e"), ("water08", "H")) => 2425.6714),
            bondvol = Dict(
                (("griseofulvin", "e"), ("griseofulvin", "H")) => 0.02,
                (("water08", "e"), ("water08", "H")) => 0.04509),
        )
        model = pharmaPCSAFT(["griseofulvin", "water08"]; userlocations = userlocations)
        #found while testing, test that we don't mutate the input
        @test userlocations.sigma == [3.372, 2.7927]
        T = 310.15
        p = 1.01325e5
        z=[7.54e-7, 1-7.54e-7]

        γ1 = activity_coefficient(model, p, T, z)

        #this was an error too. check commit that added this
        #@test γ1[1] ≈ 55334.605821130834 rtol = 1e-4

        @test γ1[1] ≈ 51930.06908022231 rtol = 1e-4
    end

    @testset "SorptionModels.jl - init kij with user" begin
        #=
        on SL, passing k in userlocations did not work.
        =#

        v★(P★, T★) = 8.31446261815324 * T★ / P★ / 1000000 # J / (mol*K) * K / mpa -> pa * m3 / (mol * mpa) ->  need to divide by 1000000 to get m3/mol
        ϵ★(T★) = 8.31446261815324 * T★ # J / (mol * K) * K -> J/mol
        r(P★, T★, ρ★, mw) = mw * (P★ * 1000000) / (8.31446261815324 * T★ * (ρ★ / 1e-6)) # g/mol * mpa * 1000000 pa/mpa / ((j/mol*K) * K * g/(cm3 / 1e-6 m3/cm3)) -> unitless

        P★ = [534.0, 630.0]
        T★ = [755.0, 300.0]
        ρ★ = [1.275, 1.515]
        mw = [100000, 44.01]
        kij = [0 -0.0005; -0.0005 0]
        model1 = Clapeyron.SL(
            ["PC", "CO2"],
            userlocations = Dict(
                :vol => v★.(P★, T★),
                :segment => r.(P★, T★, ρ★, mw),
                :epsilon => ϵ★.(T★),
                :Mw => mw,
            ),
            mixing_userlocations = (; k0 = kij, k1 = [0 0; 0 0], l = [0 0; 0 0]),
        )

        model2 = Clapeyron.SL(
            ["PC", "CO2"],
            userlocations = Dict(
                :vol => v★.(P★, T★),
                :segment => r.(P★, T★, ρ★, mw),
                :epsilon => ϵ★.(T★),
                :Mw => mw,
                :k => kij,
            ),
        )
        @test Clapeyron.get_k(model1)[1] ≈ Clapeyron.get_k(model2)[1]
    end

    @testset "https://github.com/ClapeyronThermo/Clapeyron.jl/discussions/239" begin
        #test for easier initialization of CPA/SAFT without association
        m3 = PCSAFT("water", userlocations = (segment = 1, Mw = 1, epsilon = 1, sigma = 1.0))
        @test length(m3.params.bondvol.values.values) == 0
    end

    @testset "infinite dilution derivatives - association" begin
        #reported by viviviena in slack
        #cp_params = (a = [36.54206320678348, 39.19437678197436, 25.7415, 34.91747774761048], b = [-0.03480434051958945, -0.05808483585041852, 0.2355, -0.014935581577635826], c = [0.000116818199785053, 0.0003501220208504329, 0.0001578, 0.000756101594841365], d = [-1.3003819534791665e-7, -3.6941157412454843e-7, -4.0939e-7, -1.0894144551347726e-6], e = [5.2547403746728466e-11, 1.276270011886522e-10, 2.1166e-10, 4.896983427747592e-10])
        #idealmodel = ReidIdeal(["water", "methanol", "propyleneglycol","methyloxirane"]; userlocations = cp_params)
        pcpsaft = PCPSAFT(["water", "methanol", "propyleneglycol", "methyloxirane"])
        water = split_model(pcpsaft)[1]
        z = [1.0, 0.0, 0.0, 0.0]
        v = volume(pcpsaft, 101325.0, 298.15, z, phase = :liquid)
        cp_pure = Clapeyron.VT_isobaric_heat_capacity(water, v, 298.15, 1.0)
        cp_mix = Clapeyron.VT_isobaric_heat_capacity(pcpsaft, v, 298.15, z)
        @test cp_mix ≈ cp_pure
        #@test cp_mix ≈ 69.21259493306137
    end

    @testset "#357 - electrolyte equilibria" begin
        model1 = ePCSAFT(["water"], ["calcium", "chloride"])
        salts1 = [("calcium chloride", ("calcium" => 1, "chloride" => 2))]
        x1 = molality_to_composition(model1, salts1, 1.0)
        bub_test = 374.7581484748338
        bubP1_test = 2971.744917038001

        bubT1 = bubble_temperature(model1, 101325, x1, FugBubbleTemperature(nonvolatiles = ["calcium", "chloride"]))[1]
        @test bubT1 ≈ bub_test rtol = 1e-6

        bubT1_chempot = bubble_temperature(model1, 101325, x1, ChemPotBubbleTemperature(T0 = 373.0, nonvolatiles = ["calcium", "chloride"]))[1]
        @test bubT1_chempot ≈ bub_test rtol = 1e-6

        bubT1_chempot2 = bubble_temperature(model1, 101325, x1, ChemPotBubbleTemperature(nonvolatiles = ["calcium", "chloride"]))[1]
        @test bubT1_chempot2 ≈ bub_test rtol = 1e-6

        bubT1_2 = bubble_temperature(model1, 101325, x1, FugBubbleTemperature(nonvolatiles = ["calcium", "chloride"], y0 = [1.0, 0.0, 0.0], vol0 = (1.8e-5, 1.0), T0 = 373.15))[1]
        @test bubT1_2 ≈ bub_test rtol = 1e-6

        bubP1 = bubble_pressure(model1, 298.15, x1, FugBubblePressure(nonvolatiles = ["calcium", "chloride"], y0 = [1.0, 0.0, 0.0], vol0 = (1e-5, 1.0)))[1]
        @test bubP1 ≈ bubP1_test rtol = 1e-6

        bubP1_2 = bubble_pressure(model1, 298.15, x1, FugBubblePressure(nonvolatiles = ["calcium", "chloride"]))[1]
        @test bubP1 ≈ bubP1_test rtol = 1e-6
    end

    @testset "#416" begin
        #if we build a cubic and only provide critical parameters (without acentric factor), read the database
        #to build the alpha model
        model = PR(["nitrogen"]; userlocations = (;
            Tc = [0.3],
            Pc = [1.0],
            Mw = [1.0]))
        @test !model.alpha.params.acentricfactor.ismissingvalues[1]
    end

    @testset "#513" begin
        #=
        error in x0_sat_pure_spinodal
        incorrect bounds, causing failure in convergence.
        =#
        model = tcRK("R1243zf")
        Tr = range(0.2, 1.0, 500)
        Tc = first(crit_pure(model))
        psat = first.(saturation_pressure.(model, Tr .* Tc))
        @test count(isnan, psat[100:end]) == 0
    end

    @testset "#528" begin
        #=
        Cubics: error in not considering if a and b are non-missing before building it 
        =#
        model = PR(["MethylLinoleate"]; userlocations = (; a = [14.253080968127202], b = [0.0003800760318341279], Tc = [799.0001945392406], Pc = [1.3408208824579124e6], Mw = [294.472], Vc = [0.0012370135229711869]))
        @test model.params.a.values[1, 1] == 14.253080968127202
        @test model.params.b.values[1, 1] == 0.0003800760318341279
    end

    @testset "#557" begin
        #=
        PCPSAFT: on the specific oxirane case, there were some points where the volume gets stuck between 2 iterations.
        solved via bracketing scheme in the volume solver.
        =#
        model = PCPSAFT(["water", "oxirane", "ethylene glycol"])
        TT = (85:0.1:100) .+ 273.15
        p = 17.5*101325
        v1 = volume.(model, p, TT, Ref([1.0, 0.0, 0.0]), phase = :l)
        v2 = volume.(model, p, TT, Ref([0.0, 1.0, 0.0]), phase = :l)
        v3 = volume.(model, p, TT, Ref([0.0, 0.0, 1.0]), phase = :l)
        @test 0 == count(isnan, v1)
        @test 0 == count(isnan, v2)
        @test 0 == count(isnan, v3)
    end

    @testset "#663" begin
        #=
        the summary of the issue describes the problem:

        ....The wrong B comes from the association site fractions at the very large volume that second_virial_coefficient_impl uses, V = sqrt(1/eps()) = 6.71e7 m³/mol:

        On 0.6.29, Clapeyron.X returns 0.99918 there.
        The fixed point of X = 1/(1 + K X), and 0.6.21, give 1 - 2e-11.

        Multiplied by 1/eps, that error becomes the O(10²) to O(10³) m³/mol B.

        From reading the source, 0.6.29 compresses this 4×4 site matrix to 2×2 and solves it in closed form with X_exact2!. 
        That path is new since 0.6.21. Calling X_exact2! on the compressed matrix directly gives the same inaccurate values. 
        Here the cross-association strength is the geometric mean of the two self-association strengths, so the compressed 2×2 matrix is rank one. 
        That degenerate case may be the one where the closed-form solution loses precision as K → 0.
    
        Problem was fixed by doing sucessive substitution in that case until convergence.
        =#

        methanol(βx) = scpa_663("methanol", 32.04, 512.64, 0.40531, 3.0978e-5, 0.43102, 1, -0.153, 2957.6174829101865, 0.0161, 2480.376778091854, βx)
        glycol(βx) = scpa_663("ethylene glycol", 62.06784, 720.0, 1.0819, 5.14e-5, 0.6744, 2, -0.115, 2375.6195568477087, 0.0141, 2189.377815060615, βx)
        CASES = [   # (label, model, T, z, 0.6.21's bubble_pressure p and y, used as a seed below)
            ("water + methanol", methanol(0.03109832311438212), 320.0, [0.5, 0.5], 31557.62939, [0.178265, 0.821735]),
            ("water + methanol", methanol(0.031087972174187902), 350.0, [0.5, 0.5], 108843.8408, [0.20907, 0.79093]),
            ("water + ethylene glycol", glycol(0.02588076152943427), 350.0, [0.3, 0.7], 12524.28153, [0.967909, 0.0320907]),
            ("water + ethylene glycol", glycol(0.025875900491253986), 400.0, [0.3, 0.7], 77420.64527, [0.926309, 0.0736912]),
        ]

        for CASE in CASES
            let (_, model, T, z, _, _) = CASE, V = sqrt(1 / eps())
                test_assoc_matrix(model, V, T, z, 1e-10)
            end
        end
    end
end

@testset "#454 critical mixture with trace components" begin
    model = PR(["n-butane", "n-pentane", "n-hexane", "n-heptane"];
        idealmodel = AlyLeeIdeal,
        userlocations = (;
            Tc = [425.12, 469.7, 507.6, 540.2],
            Pc = [37.96e5, 33.7e5, 30.25e5, 27.4e5],
            Mw = [58.1234, 72.15028, 86.17716, 100.20404],
            acentricfactor = [0.200164, 0.251506, 0.301261, 0.349469],
            k = [0.0 0.0174 -0.0056 0.0033;
                0.0174 0.0 -0.00071726 0.0074;
                -0.0056 -0.00071726 0.0 -0.0078;
                0.0033 0.0074 -0.0078 0.0],
            l = zeros(4, 4)))
    n = [5.45, 1.42, 0.00165, 1.33e-7]
    # Independent, fixed-composition mixture-criticality reference (teqp 0.23.2).
    # These are not mechanical critical properties. The reference volume is molar.
    reference = (434.4622038426355, 3756580.6862418335, 0.0002989264174590926)
    result = crit_mix(model, n)
    @test all(isfinite, result)
    @test result[1] ≈ reference[1] rtol=1e-8
    @test result[2] ≈ reference[2] rtol=1e-8
    @test result[3] / sum(n) ≈ reference[3] rtol=1e-8
    scaled = crit_mix(model, 10n)
    @test scaled[1] ≈ result[1] rtol=1e-10
    @test scaled[2] ≈ result[2] rtol=1e-10
    @test scaled[3] ≈ 10result[3] rtol=1e-10
    # Move the dominant component to each of the other cofactor coordinates.
    for perm in ([4, 2, 3, 1], [2, 1, 4, 3], [3, 4, 1, 2])
        reordered = only(Clapeyron.split_model(model, [perm]))
        permuted = crit_mix(reordered, n[perm])
        @test all(isfinite, permuted)
        @test all(isapprox.(permuted, result; rtol = 1e-8))
    end
    nzero = [5.45, 1.42, 0.00165, 0.0]
    reduced = crit_mix(model, nzero)
    @test all(isfinite, reduced)
    @test reduced[1] ≈ 434.4622001668149 rtol=1e-8
    @test reduced[2] ≈ 3756580.640010519 rtol=1e-8
    @test reduced[3] / sum(nzero) ≈ 0.00029892641615206694 rtol=1e-8
end

@testset "Critical-mixture QR pivot" begin
    pivot = Clapeyron.critical_mixture_pivot
    LA = Clapeyron.LinearAlgebra
    # Column pivoting is necessary when an early column is the null direction.
    @test pivot(LA.diagm([0.0, 1.0, 2.0])) == 1
    @test pivot(LA.diagm([-3.0, 0.0, 2.0])) == 2
    @test pivot([0.5 -0.5 0.0; -0.5 0.5 0.0; 0.0 0.0 2.0]) in (1, 2)
    for n in (2, 3, 4, 8, 16)
        q = LA.normalize(collect(1.0:n))
        B = Matrix{Float64}(LA.I, n, n) - q * transpose(q)
        @test pivot(B) == n
        @test pivot(B[end:-1:1, end:-1:1]) == 1
    end
    # Wrapped symmetric inputs must also use a freely mutable QR workspace.
    # Keep the original Hessian intact for the AD-valued residual below.
    for T in (Float32, Float64, BigFloat)
        q = LA.normalize(collect(T, 1:4))
        B = Matrix{T}(LA.I, 4, 4) - q * transpose(q)
        before = copy(B)
        @test pivot(LA.Symmetric(B)) == 4
        @test B == before
    end
    Bbig = Matrix{BigFloat}(LA.I, 4, 4)
    Bbig[3, 3] = 0
    @test pivot(Bbig) == 3
    for T in (Float32, Float64), p in (1, 2, 3)
        B = Matrix{T}(LA.I, 3, 3)
        B[p, p] = 0
        @test pivot(B) == p
    end
    # Global scaling can underflow every explicit ternary cofactor even
    # when an unscaled cofactor is one. These must take the QR fallback.
    for permutation in ([1, 2, 3], [2, 3, 1], [3, 1, 2])
        values = [1e-200, 0.0, 1e200][permutation]
        @test pivot(LA.diagm(values)) == findfirst(iszero, values)
    end
    # The pivot must discard nested Dual partials without changing the
    # derivatives of the residual on a chart where its index stays fixed.
    function pivot_residual(t, choose)
        H = [2.0 + t[1] 0.2 0.1; 0.2 1.0 + t[2] 0.1; 0.1 0.1 0.02 + 0.3t[1]]
        H[choose(H), :] .= [0.3, 0.7, -0.2]
        return LA.det(H)
    end
    t = [0.01, 0.03]
    reference_pivot(H) = 3
    fd = Clapeyron.ForwardDiff
    @test fd.gradient(t -> pivot_residual(t, pivot), t) ≈ fd.gradient(t -> pivot_residual(t, reference_pivot), t)
    @test fd.hessian(t -> pivot_residual(t, pivot), t) ≈ fd.hessian(t -> pivot_residual(t, reference_pivot), t)
    # The four-component case also exercises nested Dual stripping in QR,
    # rather than only the explicit ternary branch.
    function qr_pivot_residual(t, choose)
        H = [2.0 + t[1] 0.2 0.1 0.0; 0.2 1.0 + t[2] 0.1 0.0;
            0.1 0.1 0.02 + 0.3t[1] 0.0; 0.0 0.0 0.0 3.0]
        H[choose(H), :] .= [0.3, 0.7, -0.2, 0.4]
        return LA.det(H)
    end
    @test fd.gradient(t -> qr_pivot_residual(t, pivot), t) ≈ fd.gradient(t -> qr_pivot_residual(t, reference_pivot), t)
    @test fd.hessian(t -> qr_pivot_residual(t, pivot), t) ≈ fd.hessian(t -> qr_pivot_residual(t, reference_pivot), t)
end
