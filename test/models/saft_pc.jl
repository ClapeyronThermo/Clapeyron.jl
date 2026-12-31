@testset verbose = true "PCSAFT Models" begin
    @printline
    let T = 298.15, V = 1e-4,z1 = Clapeyron.SA[1.0],z = [0.5,0.5],z3 = [0.333, 0.333,0.333];
    @testset "PCSAFT" begin
        system = PCSAFT(["butane", "ethanol"])
        @test Clapeyron.a_hc(system, V, T, z) ≈ 3.1148229872928654 rtol = 1e-6
        @test Clapeyron.a_disp(system, V, T, z) ≈ -6.090736508783152 rtol = 1e-6
        @test Clapeyron.a_assoc(system, V, T, z) ≈ -1.6216064387201956 rtol = 1e-6
        test_gibbs_duhem(system, V, T, z)
        GC.gc()
    end
    @printline
    @testset "PCPSAFT" begin
        system = PCPSAFT(["acetone", "butane", "DMSO"])
        test_recombine(system)
        test_gibbs_duhem(system,V,T,z3)
        set_k!(system,zeros(3,3))
        set_l!(system,zeros(3,3))
        
        @test Clapeyron.a_polar(system, V, T, z3) ≈ -0.6541688650413224 rtol = 1e-6
        
        system2 = PCPSAFT(["acetone", "water", "DMSO"])
        @test Clapeyron.a_polar(system2, V, T, z3) ≈ -0.6318599798899884 rtol = 1e-6
        GC.gc()
    end
    @printline
    @testset "QPCPSAFT" begin
        system1 = QPCPSAFT(["carbon dioxide", "acetone", "hydrogen sulfide"])
        system2 = QPCPSAFT(["carbon dioxide", "chlorine", "carbon disulfide"])
        @test Clapeyron.a_mp(system1, V, T, z3) ≈ -0.37364363283985724 rtol = 1e-6
        @test Clapeyron.a_mp(system2, V, T, z3) ≈ -0.1392358363758833 rtol = 1e-6
        test_gibbs_duhem(system1,V,T,z3)
        test_gibbs_duhem(system2,V,T,z3)
        GC.gc()
    end
    @printline
    @testset "gcPCPSAFT" begin
        system = gcPCPSAFT(["acetone", "ethane","ethanol"], mixing = :homo)
        test_gibbs_duhem(system,V,T,z3)
        test_recombine(system)
        test_scales(system)
        test_repr(system,str = ["\"acetone\": \"CH3\" => 2, \">C=O\" => 1","Group Type: gcPCPSAFT"])
        system2 = gcPCPSAFT(["acetone", "ethane", "ethanol"],mixing = :hetero)
        test_scales(system2)
        @test_throws ArgumentError gcPCPSAFT(["acetone", "ethane", "ethanol"],mixing = :none_of_the_above)
        
        #https://github.com/ClapeyronThermo/Clapeyron.jl/issues/534#issuecomment-3799847630
        system3 = HomogcPCPSAFT(["acetone"])
        @test Clapeyron.a_res(system3,1e-4,298.15,Clapeyron.SA[1.0]) ≈ -5.1148700128668105 rtol = 1e-6

        # Single-group water chain and polar-group normalization (issue #727).
        water_hetero = HeterogcPCPSAFT("water")
        water_pcp = PCPSAFT("water")
        @test Clapeyron.a_hc(water_hetero, 1e-4, 373.124, z1) ≈ Clapeyron.a_hc(water_pcp, 1e-4, 373.124, z1) rtol = 1e-6
        @test saturation_pressure(water_hetero, 373.124)[1] ≈ saturation_pressure(water_pcp, 373.124)[1] rtol = 1e-3
        acetone_hetero = HeterogcPCPSAFT("acetone")
        @test saturation_pressure(acetone_hetero, 329.22)[1] ≈ 122422 rtol = 1e-3

        # The chain term of single-group molecules must not depend on the group or on the other components:
        # it has to match explicitly setting m - 1 bonds.
        ethanol_gc = ("ethanol",["CH3"=>1,"CH2"=>1,"OH"=>1],[("CH3","CH2")=>1,("OH","CH2")=>1])
        for group in ("H2O","NH2")
            single_group = (group,[group=>1],[(group,group)=>0])
            mix = HeterogcPCPSAFT([single_group,ethanol_gc])
            mix_bonds = Clapeyron.promote_model(Float64,mix)
            k = findfirst(==(group),mix_bonds.groups.flattenedgroups)
            mix_bonds.groups.n_intergroups[1][k,k] = mix_bonds.params.segment.values[k] - 1
            @test Clapeyron.a_hc(mix, V, T, z) ≈ Clapeyron.a_hc(mix_bonds, V, T, z) rtol = 1e-10
        end

        # recombine! without changes must not modify the parameters (issue #727).
        test_recombine(HomogcPCPSAFT(["acetone", "ethane"]),[:pcpmodel])
        test_recombine(system2)
        test_recombine(acetone_hetero)

        # recombine! after changing the group segments: the dipole moment of the molecule is constant.
        for (acetone,inner_params,segment_name) in ((HomogcPCPSAFT(["acetone"]),m -> m.pcpmodel.params,:segment),
                                                    (HeterogcPCPSAFT(["acetone"]),m -> m.params,:comp_segment))
            p = inner_params(acetone)
            m_old,dipole2_old = getfield(p,segment_name)[1],p.dipole2[1]
            acetone.params.segment.values .*= 1.1
            Clapeyron.recombine!(acetone)
            @test getfield(p,segment_name)[1] ≈ 1.1*m_old
            @test p.dipole2[1] ≈ dipole2_old/1.1
        end
        GC.gc()
    end
    @printline
    @testset "sPCSAFT" begin
        system = sPCSAFT(["propane", "methanol"])
        @test Clapeyron.a_hc(system, V, T, z) ≈ 2.024250583187793 rtol = 1e-6
        @test Clapeyron.a_disp(system, V, T, z) ≈ -4.138653131750594 rtol = 1e-6
        @test Clapeyron.a_assoc(system, V, T, z) ≈ -1.1459701721909195 rtol = 1e-6
        test_gibbs_duhem(system,V,T,z)
        system2 = sPCSAFT(["water","ethanol"])
        @test Clapeyron.a_assoc(system2, V, T, z) ≈ -3.2282881877257728 rtol = 1e-6
        GC.gc()
    end
    @printline
    @testset "gcsPCSAFT" begin
        system = gcsPCSAFT(["acetone", "ethane"])
        test_gibbs_duhem(system,V,T,z)
        test_scales(system)
        test_recombine(system,[:pcsaftmodel])
        GC.gc()
    end
    @printline
    @testset "gcPCSAFT" begin
        species = [("ethanol",["CH3"=>1,"CH2"=>1,"OH"=>1],[("CH3","CH2")=>1,("OH","CH2")=>1]),
                   ("hexane",["CH3"=>2,"CH2"=>4],[("CH3","CH2")=>2,("CH2","CH2")=>3])]

        system = gcPCSAFT(species)
        @test Clapeyron.a_hc(system, V, T, z) ≈ 5.485662509904188 rtol = 1e-6
        @test Clapeyron.a_disp(system, V, T, z) ≈ -10.594659479487497 rtol = 1e-6
        @test Clapeyron.a_assoc(system, V, T, z) ≈ -0.9528180944200482 rtol = 1e-6
        test_gibbs_duhem(system,V,T,z)

        system2 = gcPCPSAFT(["acetone", "ethane","ethanol"],mixing = :hetero)
        @test Clapeyron.a_assoc(system2, V, T, z3) ≈ -0.46072184884780865 rtol = 1e-6

        GC.gc()
    end
    @printline
    end
end

@testset verbose = true "PCSAFT Models - variants" begin
    @printline
    let T = 298.15, V = 1e-4,z1 = Clapeyron.SA[1.0],z = [0.5,0.5],z3 = [0.333, 0.333,0.333];
    @printline
    @testset "CP-PCSAFT" begin
        system = CPPCSAFT(["butane", "ethanol"])
        @test Clapeyron.a_hc(system, V, T, z) ≈ 3.5147121772115604 rtol = 1e-6
        @test Clapeyron.a_disp(system, V, T, z) ≈ -6.096718490450866 rtol = 1e-6
        @test Clapeyron.a_assoc(system, V, T, z) ≈ -1.86685186469097 rtol = 1e-6
        test_gibbs_duhem(system,V,T,z)
        test_recombine(system)

        system2 = CPPCSAFT("water")
        @test Clapeyron.a_assoc(system2,V,T,Clapeyron.SA[1.0]) ≈ -5.928187577713146 rtol = 1e-6  

        system3 = CPPCSAFT(["butane", "propane"])
        @test Clapeyron.a_hc(system3, V, T, z) ≈ 3.856483933013827 rtol = 1e-6
        @test Clapeyron.a_disp(system3, V, T, z) ≈ -6.613302753897683 rtol = 1e-6

        system4 = CPPCSAFT(["water", "ethanol"])
        @test Clapeyron.a_assoc(system4,V,T,z) ≈ -4.228106574319739 rtol = 1e-6  
        GC.gc() 
    end
    @printline
    @testset "GEPCSAFT" begin
        system = GEPCSAFT(["propane", "methanol"])
        @test Clapeyron.a_hc(system, V, T, z) ≈ 1.6473483928460233 rtol = 1e-6
        @test Clapeyron.a_disp(system, V, T, z) ≈ -3.271039575934372 rtol = 1e-6
        @test Clapeyron.a_assoc(system, V, T, z) ≈ -1.9511233680313027 rtol = 1e-6
        test_gibbs_duhem(system,V,T,z)
        GC.gc()
    end
    @printline
    @testset "ADPCSAFT" begin
        system = ADPCSAFT(["water"])
        @test Clapeyron.a_hs(system, V, T, z1) ≈ 0.3130578789492178 rtol = 1e-6
        @test Clapeyron.a_disp(system, V, T, z1) ≈ -1.2530666693292463 rtol = 1e-6
        @test Clapeyron.a_assoc(system, V, T, z1) ≈ -3.805796041192079 rtol = 1e-6
        test_gibbs_duhem(system,V,T,z1)
        GC.gc()
    end
    GC.gc()
    @testset "DAPT" begin
        system = DAPT(["water"])
        @test Clapeyron.a_hs(system, V, T, z1) ≈ 0.35240995905438116 rtol = 1e-6
        @test Clapeyron.a_disp(system, V, T, z1) ≈ -1.7007754776344663 rtol = 1e-6
        @test Clapeyron.a_assoc(system, V, T, z1) ≈ -1.815041612389342 rtol = 1e-6
        test_gibbs_duhem(system,V,T,z1)
        GC.gc()   
    end
    @printline
    end
end
@printline
