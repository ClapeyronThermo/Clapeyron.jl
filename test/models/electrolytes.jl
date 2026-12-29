@testset verbose = true "Electrolyte models" begin
    @printline

    let T = 298.15, V = 1e-3, m = 1, w = [0.99,0.005,0.005],Z = [0,1,-1];

    @testset "ConstRSP" begin
        system = ConstRSP()
        @test Clapeyron.dielectric_constant(system, V, T, w, Z) ≈ 78.38484961 rtol = 1e-6
    end

    @testset "ZuoFurst" begin
        system = ZuoFurst()
        @test Clapeyron.dielectric_constant(system, V, T, w, Z) ≈ 78.30270731614397 rtol = 1e-6
    end

    @testset "LinMixRSP" begin
        system = LinMixRSP(["water"],["sodium","chloride"])
        @test Clapeyron.dielectric_constant(system, V, T, w, Z) ≈ 77.68100111390001 rtol = 1e-6
    end

    @testset "Schreckenberg" begin
        system = Schreckenberg(["water"],["sodium","chloride"])
        @test Clapeyron.dielectric_constant(system, 1.8e-5 , T, w, Z) ≈ 77.9800485493879 rtol = 1e-6
    end

    @testset "TPolyRSP" begin
        system = TPolyRSP(["water","methanol"],["sodium","chloride"])
        @test Clapeyron.dielectric_constant(system, V, T, [0.5,0.4,0.05,0.05], [0,0,1,-1]) ≈ 57.93779889532148 rtol = 1e-6
        vol = """
        Clapeyron Database File,,
        TPolyRSP Like Parameters,,
        species,vol
        water,1.0
        methanol,2.0
        """
        system = TPolyRSP(["water","methanol"],["sodium","chloride"]; userlocations = [vol])
        @test Clapeyron.dielectric_constant(system, V, T, [0.5,0.4,0.05,0.05], [0,0,1,-1]) ≈ 50.12615599709853 rtol = 1e-6
        @test_throws ArgumentError TPolyRSP(["water","methanol"],["sodium","chloride"]; userlocations = [replace(vol, "methanol,2.0\n" => "")])
        @test_throws ArgumentError TPolyRSP(["water","hexane"],["sodium","chloride"])
    end

    @testset "ePCSAFT" begin
        system = ePCSAFT(["water"],["sodium","chloride"])
        test_repr(system,str = ["Neutral Model:","Ion Model:","RSP Model"])
        salts = [("sodium chloride",["sodium"=>1,"chloride"=>1])]
        z = molality_to_composition(system,salts,m)
        #this result is using normal water parameters. From Clapeyron 0.6.9 onwards, "water" will use T-dependend sigma on pharmaPCSAFT.
        #@test Clapeyron.a_res(system, V, T, z) ≈ -1.1094732499161208 rtol = 1e-6
        @test Clapeyron.a_res(system, V, T, z) ≈ -1.0037641675166717 rtol = 1e-6
    end

    @testset "eSAFTVRMie" begin
        system = eSAFTVRMie(["water"],["sodium","chloride"])
        salts = [("sodium chloride",["sodium"=>1,"chloride"=>1])]
        z = molality_to_composition(system,salts,m)
        @test Clapeyron.a_res(system, V, T, z) ≈ -6.8066182496746634 rtol = 1e-6
    end

    @testset "SAFTVREMie" begin
        system = SAFTVREMie(["water"],["sodium","chloride"])
        salts = [("sodium chloride",["sodium"=>1,"chloride"=>1])]
        z = molality_to_composition(system,salts,m)
        @test Clapeyron.a_res(system, V, T, z) ≈ -5.37837866742139 rtol = 1e-6
    end

    @testset "SAFTVREMie + MSA" begin
        system = SAFTVREMie(["water"],["sodium","chloride"], ionmodel = MSA)
        salts = [("sodium chloride",["sodium"=>1,"chloride"=>1])]
        z = molality_to_composition(system,salts,m)
        @test Clapeyron.a_res(system, V, T, z) ≈ -2.266066359288185 rtol = 1e-6
    end

    @testset "SAFTVREMie + Born" begin
        system = SAFTVREMie(["water"],["sodium","chloride"], ionmodel = Born)
        #salts = [("sodium chloride",["sodium"=>1,"chloride"=>1])]
        #z = molality_to_composition(system,salts,m)
        z = molality_to_composition(system,m)
        @test Clapeyron.a_res(system, V, T, z) ≈ -4.907123437550198 rtol = 1e-6
    end

    @testset "SAFTVREMie + MSAID" begin
        ionmodel = MSAID(["water"],["sodium","chloride"];
                    userlocations = (;
                    charge = [0,1,-1],
                    sigma  = [4.,4.,4.],
                    dipole = [2.2203,0.,0.]))

        system = SAFTVREMie(["water"],["sodium","chloride"], ionmodel = ionmodel)
        iondata = Clapeyron.iondata(system,1.8e-5,298.15, [0.9,0.05,0.05])
        @test Clapeyron.a_res(ionmodel, 1.8e-5,298.15, [0.9,0.05,0.05],iondata) ≈ -224.26174931795842 rtol = 1e-6
    end

    @testset "SAFTgammaEMie" begin
        system = SAFTgammaEMie(["water"],["sodium","acetate"])
        test_scales(system)
        test_recombine(system)
        #salts = [("sodium acetate",["sodium"=>1,"acetate"=>1])]
        #z = molality_to_composition(system,salts,m)
        z = molality_to_composition(system,m)
        #@test Clapeyron.a_res(system, V, T, z) ≈ -5.090195753415607 rtol = 1e-6
        @test Clapeyron.a_res(system, V, T, z) ≈ -5.401187603151029 rtol = 1e-6
        
        model = SAFTgammaEMie(["water"],["calcium","chloride"]) #issue 349
        @test model isa EoSModel

        #each charged group counts: one ion with two charged groups is equivalent to two ions with one
        ion1 = GCMSABorn([("water",["H2O"=>1])],[("ion1",["CH2"=>1,"COO-"=>1]),("sodium",["Na+"=>1])])
        ion2 = GCMSABorn([("water",["H2O"=>1])],[("ion2",["CH2"=>2,"COO-"=>2]),("sodium",["Na+"=>1])])
        z1,z2 = [0.9,0.02,0.02],[0.9,0.01,0.02]
        iondata = (nothing,nothing,78.0)
        for f in (Clapeyron.a_msa,Clapeyron.a_born)
            @test f(ion2,1.8e-5,T,z2,iondata)*sum(z2) ≈ f(ion1,1.8e-5,T,z1,iondata)*sum(z1) rtol = 1e-10
        end
        @test Clapeyron.debye_length(ion2,1.8e-5,T,z2,78.0) ≈ Clapeyron.debye_length(1.8e-5,T,z1,78.0,[0,-1,1]) rtol = 1e-10
    end

    @testset "Liquid State Theory" begin
        model = LS([("polymer", ["+"=>10, "-"=>10], [("+","-")=>1, ("+","+")=>4, ("-","-")=>4]),
                   ("counterion", ["-"=>1], [])])
        @test Clapeyron.a_res(model,0.03,300.0,[0.5,0.5]) ≈ -8.153928607875386 rtol = 1e-6

        #the order of the components does not matter
        chain,cation,anion = ("chain",["-"=>10],[("-","-")=>9]),("cation",["+"=>1],[]),("anion",["-"=>1],[])
        @test Clapeyron.a_res(LS([chain,cation,anion]),1e-3,T,[0.01,0.15,0.05]) ≈ Clapeyron.a_res(LS([anion,cation,chain]),1e-3,T,[0.05,0.15,0.01]) rtol = 1e-10

        #without bonds between charged beads, the bonds do not contribute to the ion term
        alternating = LSIon([("chain",["-"=>5,"0"=>5],[("-","0")=>9]),cation])
        blocky = LSIon([("chain",["-"=>5,"0"=>5],[("-","-")=>4,("0","0")=>4,("-","0")=>1]),cation])
        a_alternating = Clapeyron.a_res(alternating,1e-3,T,[0.01,0.05])*0.06
        a_free = Clapeyron.a_res(LSIon([anion,cation]),1e-3,T,[0.05,0.05])*0.1
        @test a_alternating ≈ a_free rtol = 1e-10
        @test Clapeyron.a_res(blocky,1e-3,T,[0.01,0.05])*0.06 < a_alternating
    end

    @printline
end
end
