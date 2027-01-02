@testset verbose = true "Reactive systems" begin
    @printline
    p,T = 1e5,298.15
    #ln(a) - ln(K), evaluated independently of the solver
    function reaction_error(model,p,T,n;phase = :unknown)
        lnϕ,_ = Clapeyron.lnϕ(model.eosmodel,p,T,n;phase)
        r = Clapeyron.reactive_reference(model,model.eosmodel,p,T)
        ν = Clapeyron.stoichiometric_coefficient(model)
        return maximum(abs,ν'*(lnϕ .+ log.(n ./ sum(n)) .- r) .- log.(Clapeyron.ideal_Keq(model,T)))
    end

    species = ["ethanol","acetic acid","ethyl acetate","water"]
    esterification = [("ethanol"=>-1,"acetic acid"=>-1,"ethyl acetate"=>1,"water"=>1)]
    autoionization = ("water"=>-2,"hydronium"=>1,"hydroxide"=>1)
    water = ["water","hydronium","hydroxide"]
    reactants,products = [0.5,0.5,0.0,0.0],[0.0,0.0,0.5,0.5]
    pcsaft = ReactiveModel(species,esterification;model = PCSAFT(species))
    aqueous = ReactiveAqModel(water,[autoionization];model = SAFTVREMie(["water"],["hydronium","hydroxide"]))

    @testset "input checks" begin
        @test_throws ArgumentError ReactiveModel(species,esterification;model = PCSAFT(reverse(species)))
        @test_throws ArgumentError ReactiveModel(species,[("propanol"=>-1,"water"=>1)];model = pcsaft.eosmodel)
        @test_throws ArgumentError ReactiveAqModel(water,[("water"=>-1,"hydronium"=>1)];model = aqueous.eosmodel)
        @test_throws ArgumentError ReactiveAqModel(water,[autoionization,autoionization];model = aqueous.eosmodel)
        @test_throws ArgumentError equilibrate(pcsaft,p,T,[-1.0,1.0,1.0,1.0])
        @test occursin("2 water <=> 1 hydronium + 1 hydroxide",sprint(show,MIME"text/plain"(),aqueous))
    end

    @testset "equilibrium constants" begin
        #experimental values of Kw at 0 and 60 °C: 1.14e-15 and 9.6e-14
        @test Clapeyron.ideal_Keq(aqueous,298.15)[1] ≈ 1.011e-14 rtol = 1e-3
        @test 1.0e-15 < Clapeyron.ideal_Keq(aqueous,273.15)[1] < 1.4e-15
        @test 0.9e-13 < Clapeyron.ideal_Keq(aqueous,333.15)[1] < 1.2e-13
        #Ka2 of sulfuric acid: 0.0102
        sulfate = ["water","hydronium","sulfate","bisulfate"]
        reaction = [("bisulfate"=>-1,"water"=>-1,"sulfate"=>1,"hydronium"=>1)]
        eosmodel = SAFTVREMie(["water"],["hydronium","sulfate","bisulfate"])
        @test Clapeyron.ideal_Keq(ReactiveAqModel(sulfate,reaction;model = eosmodel),298.15)[1] ≈ 0.0102 rtol = 0.05
    end

    @testset "neutral, single phase" begin
        n = equilibrate(pcsaft,p,T,reactants)
        @test reaction_error(pcsaft,p,T,n) < 1e-6
        @test equilibrate(pcsaft,p,T,products) ≈ n rtol = 1e-6
        @test equilibrate(pcsaft,p,T,reactants;z0 = [0.01]) ≈ n rtol = 1e-6
        @test n[1] + n[3] ≈ 0.5
        #nothing can react
        @test equilibrate(pcsaft,p,T,[1.0,0.0,0.0,0.0]) ≈ [1.0,0.0,0.0,0.0]
        nrtl = ReactiveModel(species,esterification;model = CompositeModel(species,liquid = NRTL,fluid = PR))
        @test equilibrate(nrtl,p,T,reactants) ≈ equilibrate(nrtl,p,T,products) rtol = 1e-6
    end

    @testset "aqueous" begin
        @test Clapeyron.pH(aqueous,p,T,[1.0,0.0,0.0]) ≈ 6.998 atol = 0.01
        for (ion,pH) in (("chloride",3.015),("sodium",10.98))
            m = ReactiveAqModel([water;ion],[autoionization];model = SAFTVREMie(["water"],["hydronium","hydroxide",ion]))
            z = ion == "chloride" ? [55.508,1e-3,0.0,1e-3] : [55.508,0.0,1e-3,1e-3]
            @test Clapeyron.pH(m,p,T,z) ≈ pH atol = 0.01
        end
    end

    @testset "multiple reactions" begin
        comps = ["water","carbon dioxide","hydronium","hydroxide","bicarbonate"]
        reactions = [autoionization,("water"=>-2,"carbon dioxide"=>-1,"bicarbonate"=>1,"hydronium"=>1)]
        carbonated = ReactiveAqModel(comps,reactions;model = SAFTVREMie(["water","carbon dioxide"],["hydronium","hydroxide","bicarbonate"]))
        n = equilibrate(carbonated,p,T,[0.9995,0.0005,0.0,0.0,0.0])
        @test reaction_error(carbonated,p,T,n;phase = :liquid) < 1e-5
        @test n[3] ≈ n[4] + n[5]
        #without CO2, bicarbonate cannot be formed
        n = equilibrate(carbonated,p,T,[1.0,0.0,0.0,0.0,0.0])
        @test n[2] == n[5] == 0
        @test n[3] ≈ n[4]

        for p in (1e5,1e6)
            result = Clapeyron.tp_flash2(carbonated,p,T,[0.9,0.1,0.0,0.0,0.0])
            @test Clapeyron.numphases(result,true) == 2
            x,y = result.compositions
            @test reaction_error(carbonated,p,T,x;phase = :liquid) < 1e-5
            n = sum(result.compositions .* result.fractions)
            @test n[2] + n[5] ≈ 0.1
            @test n[3] ≈ n[4] + n[5]
            @test sum(y[3:5]) < 1e-15
        end
        @test Clapeyron.numphases(Clapeyron.tp_flash2(carbonated,1e6,T,[0.9999,0.0001,0.0,0.0,0.0]),true) == 1
        @test_throws ArgumentError Clapeyron.tp_flash2(carbonated,p,T,[0.9,0.1,0.01,0.0,0.0])
    end

    @testset "carbonates" begin
        comps = ["water","carbon dioxide","hydronium","hydroxide","bicarbonate","carbonate","sodium"]
        reactions = [autoionization,
                    ("carbon dioxide"=>-1,"water"=>-2,"bicarbonate"=>1,"hydronium"=>1),
                    ("bicarbonate"=>-1,"water"=>-1,"carbonate"=>1,"hydronium"=>1)]
        carbonates = ReactiveAqModel(comps,reactions;model = SAFTVREMie(comps[1:2],comps[3:end]))
        #pKa of carbonic acid: 6.35, 10.33
        @test -log10.(Clapeyron.ideal_Keq(carbonates,T)) ≈ [13.995,6.366,10.329] atol = 0.01
        #2 NaOH per CO2: carbonate is the main species
        n = equilibrate(carbonates,p,T,[55.508,0.01,0.0,0.02,0.0,0.0,0.02];phase = :liquid)
        @test reaction_error(carbonates,p,T,n;phase = :liquid) < 1e-6
        @test n[2] + n[5] + n[6] ≈ 0.01
        @test n[6] > 0.8*0.01
        #flash with dilute and concentrated electrolytes
        for (p,NaOH) in ((1e5,1.0),(2e6,0.01),(4e6,0.01),(6e6,1.0))
            result = Clapeyron.tp_flash2(carbonates,p,T,[55.508,5.0,0.0,NaOH,0.0,0.0,NaOH])
            @test Clapeyron.numphases(result,true) == 2
            @test reaction_error(carbonates,p,T,result.compositions[1];phase = :liquid) < 1e-6
            n = sum(result.compositions .* result.fractions)
            @test n[2] + n[5] + n[6] ≈ 5.0
            @test n[3] + n[7] ≈ n[4] + n[5] + 2*n[6]
        end
    end

    @testset "multiphase electrolytes" begin
        solvents,ions = ["water","hexane","carbon dioxide"],["hydronium","hydroxide","bicarbonate","carbonate"]
        reactions = [autoionization,
                    ("carbon dioxide"=>-1,"water"=>-2,"bicarbonate"=>1,"hydronium"=>1),
                    ("bicarbonate"=>-1,"water"=>-1,"carbonate"=>1,"hydronium"=>1)]
        eosmodel = SAFTVREMie(solvents,ions;RSPmodel = ConstRSP)
        #hexane does not react, so its formation properties are not needed
        oil = ReactiveAqModel([solvents;ions],reactions;model = eosmodel)
        #but they are needed for the species that react
        @test_throws ArgumentError ReactiveAqModel([solvents;ions],[("hexane"=>-1,"carbon dioxide"=>1)];model = eosmodel)

        Z = Clapeyron.component_charges(eosmodel)
        #number of phases found without initial guesses: VLLE, LLE
        for (p,CO2,np) in ((1e6,0.3,3),(3e6,0.3,3),(5e6,0.3,2),(1e6,0.01,2))
            n0 = [0.8,0.2,CO2,0.0,0.0,0.0,0.0]
            result = Clapeyron.tp_flash2(oil,p,T,n0)
            @test Clapeyron.numphases(result,true) == np
            @test issorted(result.volumes)
            @test (result.data.vapour_idx > 0) == (np == 3)
            lnf = map(result.compositions,result.volumes) do x,v
                first(Clapeyron.lnϕ(eosmodel,p,T,x;vol = v)) .+ log.(x)
            end
            for (x,lnfx) in zip(result.compositions,lnf)
                @test abs(dot(Z,x)) < 1e-12
                #equal electrochemical potentials
                Δ = lnfx .- lnf[1]
                ψ = dot(Z,Δ)/dot(Z,Z)
                @test maximum(abs,Δ .- ψ .* Z) < 1e-6
            end
            @test reaction_error(oil,p,T,result.compositions[1];phase = :liquid) < 1e-6
            n = sum(result.compositions .* result.fractions)
            @test n[3] + n[6] + n[7] ≈ CO2
            @test n[2] ≈ 0.2
        end

        #the two phase methods can still be used, and only consider the phases requested.
        result = Clapeyron.tp_flash2(oil,1e6,T,[0.8,0.2,0.01,0.0,0.0,0.0,0.0],MichelsenTPFlash(equilibrium = :lle))
        @test Clapeyron.numphases(result,true) == 2
        carbonated = ReactiveAqModel([solvents[[1,3]];ions],reactions;model = SAFTVREMie(solvents[[1,3]],ions))
        n0 = [0.9,0.1,0.0,0.0,0.0,0.0]
        result = Clapeyron.tp_flash2(carbonated,1e6,T,n0)
        result2 = Clapeyron.tp_flash2(carbonated,1e6,T,n0,MichelsenTPFlash(equilibrium = :vle))
        @test result.compositions[1] ≈ result2.compositions[1] rtol = 1e-6
        @test result.fractions ≈ result2.fractions rtol = 1e-6
        #only vapour
        result = Clapeyron.tp_flash2(carbonated,p,420.0,n0)
        @test Clapeyron.numphases(result,true) == 1
        @test result.data.vapour_idx == 1
    end

    @testset "reactive flash" begin
        for T in (298.15,346.0) #LLE, VLE
            result = Clapeyron.tp_flash2(pcsaft,p,T,reactants)
            @test Clapeyron.numphases(result,true) == 2
            x,y = result.compositions
            @test reaction_error(pcsaft,p,T,x) < 1e-6
            @test reaction_error(pcsaft,p,T,y) < 1e-6
            lnϕx,_ = Clapeyron.lnϕ(pcsaft.eosmodel,p,T,x)
            lnϕy,_ = Clapeyron.lnϕ(pcsaft.eosmodel,p,T,y)
            @test lnϕx .+ log.(x) ≈ lnϕy .+ log.(y) rtol = 1e-6
            n = sum(result.compositions .* result.fractions)
            @test n[1] + n[3] ≈ 0.5
            result2 = Clapeyron.tp_flash2(pcsaft,p,T,products)
            @test sum(result2.compositions .* result2.fractions) ≈ n rtol = 1e-6
        end
        #one stable phase
        result = Clapeyron.tp_flash2(pcsaft,p,400.0,reactants)
        @test Clapeyron.numphases(result,true) == 1
        @test only(result.compositions) ≈ equilibrate(pcsaft,p,400.0,reactants;phase = :vapour) rtol = 1e-6
        #activity model
        unifac = ReactiveModel(species,esterification;model = UNIFAC(species))
        result = Clapeyron.tp_flash2(unifac,p,352.0,reactants)
        @test Clapeyron.numphases(result,true) == 2
        x,n,g = tp_flash(pcsaft,p,346.0,reactants)
        @test size(x) == (2,4)
    end
end
