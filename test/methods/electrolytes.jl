#issue #649
eps_r_649(z) = (78.4 * z[1] + 8.0 * (z[2] + z[3])) / sum(z) # any composition-dependent permittivity
kappa_649(z) = Clapeyron.debye_length(1.8e-5, 298.15, z, eps_r_649(z), [0.0, 1.0, -1.0])

@testset verbose = true "Electrolyte methods" begin

    @testset "debye length" begin
        #issue #649
        z_649 = [0.9, 0.05, 0.05]
        h = 1e-6
        dk_ad = Clapeyron.ForwardDiff.gradient(kappa_649,z_649)
        dk_fd = testutils_fd_gradient(kappa_649,z_649)
        @test dk_ad ≈ dk_fd rtol = 1e-6
    end

    @printline
    system = SAFTVREMie(["water"],["sodium","chloride"])
    salts = [("sodium chloride",["sodium"=>1,"chloride"=>1])]
    p = 1e5
    T = 298.15
    m = 1.
    z = molality_to_composition(system,salts,m)

    @testset "Bulk properties" begin
        @test mean_ionic_activity_coefficient(system,salts,p,T,m)[1] ≈ 0.6321355339999393 rtol = 1e-6
        @test osmotic_coefficient(system,salts,p,T,m)[1] ≈ 0.9301038212951828 rtol = 1e-6
        
        @test mean_ionic_activity_coefficient_sat(system,salts,T,m)[1] ≈ 0.632123986095978 rtol = 1e-6
        @test osmotic_coefficient_sat(system,salts,T,m)[1] ≈ 0.9300995995153606 rtol = 1e-5
    end

    @testset "Pitzer electrolyte methods" begin
        pitzer_mix = Pitzer(["water"], ["sodium", "potassium", "chloride"]; require_mixing = true)
        salts_mix = [("NaCl", ["sodium" => 1, "chloride" => 1]),
                     ("KCl",  ["potassium" => 1, "chloride" => 1])]
        γpm = mean_ionic_activity_coefficient(pitzer_mix, salts_mix, p, T, [1.0, 1.0])
        ϕ_mix = osmotic_coefficient(pitzer_mix, salts_mix, p, T, [1.0, 1.0])[1]
        aw_mix = water_activity(pitzer_mix, salts_mix, p, T, [1.0, 1.0])
        @test length(γpm) == 2
        @test 0.5 < γpm[1] < 0.8
        @test 0.5 < γpm[2] < 0.8
        @test 0.85 < ϕ_mix < 1.05
        @test aw_mix ≈ exp(-0.01801528 * ϕ_mix * 4.0) rtol = 1e-12

        # Exact Gibbs-Duhem / Euler consistency via ForwardDiff
        z_mix = molality_to_composition(pitzer_mix, salts_mix, [1.0, 1.0])
        @test activity(pitzer_mix, p, T, z_mix)[1] ≈ aw_mix rtol = 1e-12
        lnγ_direct = log.(activity_coefficient(pitzer_mix, p, T, z_mix))
        lnγ_ad = Clapeyron.ForwardDiff.gradient(
            zz -> Clapeyron.excess_gibbs_free_energy(pitzer_mix, p, T, zz) / (Clapeyron.Rgas(pitzer_mix) * T),
            z_mix
        )
        @test lnγ_ad ≈ lnγ_direct rtol = 1e-11

        # Unsymmetrical 1:1 + 1:3 mixture with E_theta(I) + temperature-dependent HCl
        pitzer_unsym = Pitzer(["water"], ["H+", "Fe3+", "Cl-"])
        salts_unsym = [("HCl", ["H+" => 1, "Cl-" => 1]), ("FeCl3", ["Fe3+" => 1, "Cl-" => 3])]
        z_unsym = molality_to_composition(pitzer_unsym, salts_unsym, [0.5, 0.2])
        lnγ_u_dir = log.(activity_coefficient(pitzer_unsym, p, T, z_unsym))
        lnγ_u_ad = Clapeyron.ForwardDiff.gradient(
            zz -> Clapeyron.excess_gibbs_free_energy(pitzer_unsym, p, T, zz) / (Clapeyron.Rgas(pitzer_unsym) * T),
            z_unsym
        )
        @test lnγ_u_ad ≈ lnγ_u_dir rtol = 1e-10

        pitzer_hcl_T = Pitzer(["water"], ["H+", "Cl-"]; temperature_model = :christov_moller)
        @test mean_ionic_activity_coefficient(pitzer_hcl_T, p, 298.15, [1.0])[1] ≈ 0.809 atol = 0.005
        @test mean_ionic_activity_coefficient(pitzer_hcl_T, p, 498.15, [1.0])[1] ≈ 0.421 atol = 0.005
    end

    @testset "critical points" begin
        model = LS([("polymer", ["+"=>10, "-"=>10], [("+","-")=>1, ("+","+")=>4, ("-","-")=>4]),
                   ("counterion", ["-"=>1], [])])
        @test Clapeyron.mechanical_critical_point(model,[0.11,0.89])[1] ≈ 200.5532703978757 rtol = 1e-6
        
    end

    fluid = SAFTVREMie(["water"],["sodium","chloride"])
    solid = SolidKs(["water","sodium.chloride","sodium.chloride.2water"])
    mapping = [(("water",1),)=>(("water",1)),
            (("sodium",1),("chloride",1))=>(("sodium.chloride",1)),
            (("sodium",1),("chloride",1),("water",2))=>(("sodium.chloride.2water",1))]

    system = CompositeModel(["water","sodium","chloride"];mapping=mapping,fluid=fluid,solid=solid)
    
    @testset "Solid solubility" begin
        @test sle_solubility(system,p,270.,[1,1,1];solute=["water"])[1] ≈ 0.9683019351679348 rtol = 1e-6

        #@test sle_solubility(system,p,300.,[1,1,1];solute=["sodium.chloride"],x0=[-1.2])[1] ≈ 0.7570514389791191 rtol = 1e-6
        #=
        old MSA implementation had a bug (extra 1, it has an error of around 1e-6)
        =#
        @test sle_solubility(system,p,300.,[1,1,1];solute=["sodium.chloride"],x0=[-1.2])[1] ≈ 0.7570503839928237 rtol = 1e-6
    end
    
    @testset "mean ionic approach" begin
        ionmodel = SAFTVREMie(["water","ethanol"],["sodium","chloride"]; assoc_options=AssocOptions(combining=:elliott))
        model = MeanIonicApproach(ionmodel)
        p = 1e5
        T = 298.15
        m = [6.]
        zsolv = [0.5,0.5]
        z = molality_to_composition(ionmodel, salts, m, zsolv)
        w = Clapeyron.salt_compositions(model,z)
        z2 = Clapeyron.ion_compositions(model,w)
        @test z ≈ z2

        #mixed salt test
        ion_comps = ["water","1-but","K+","Cl-","Na+","SO4-2"]
        tsalts = ["KCl" => ["K+" => 1,"Cl-" => 1],"Na2SO4" => ["Na+" => 2, "SO4-2"=>1],"NaCl" => ["Na+" => 1,"Cl-" => 1]]
        tcharges = [0,0,1,-1,1,-2]
        salt_test = Clapeyron.explicit_salt_param(ion_comps,tsalts,tcharges)
        wsalt = [0.4,0.4,0.11,0.09,0.0]
        wion = [0.4,0.4,0.11,0.11,0.18,0.09]
        @test Clapeyron.ion_compositions(salt_test,wsalt) ≈ wion
        @test Clapeyron.salt_compositions(salt_test,wion) ≈ wsalt
        
        #rows are salts, cols are ions
        salt_mat = [1 0 0 0 0; 
                    0 1 0 0 0; 
                    0 0 1 0 0;
                    0 0 1 0 1; 
                    0 0 0 2 1; 
                    0 0 0 1 0]
        @test salt_test.salt_mat ≈ hcat(salt_mat,tcharges)
    end

    @testset "electrolyte Tp flash" begin
        model = SAFTVREMie(["water","ethanol"],["sodium","chloride"]; assoc_options=AssocOptions(combining=:elliott))
        K0 = [1e3,1e-2,1000.,10.]
        
        method_1st_order = MichelsenTPFlash(equilibrium=:lle,K0=K0, nacc=0,ss_iters = 10)
        method_2nd_order = MichelsenTPFlash(equilibrium=:lle,K0=K0, nacc=0,ss_iters = 10,second_order = true)
        method_0th_order = RRTPFlash(equilibrium=:lle,K0=K0)
        
        method_1st_order_mia = MichelsenTPFlash(equilibrium=:lle,K0=K0[1:3], nacc=0,ss_iters = 10)
        method_2nd_order_mia = MichelsenTPFlash(equilibrium=:lle,K0=K0[1:3], nacc=0,ss_iters = 10,second_order = true)
        method_0th_order_mia = RRTPFlash(equilibrium=:lle,K0=K0[1:3])

        p = 1e5
        T = 298.15
        m = [6.]
        zsolv = [0.5,0.5]
        z = molality_to_composition(model, salts, m, zsolv)

        res0 = Clapeyron.tp_flash2(model,p,T,z,method_0th_order)
        res1 = Clapeyron.tp_flash2(model,p,T,z,method_1st_order)
        res2 = Clapeyron.tp_flash2(model,p,T,z,method_2nd_order)
        
        salt_model = MeanIonicApproach(model)

        res0_mia = Clapeyron.tp_flash2(salt_model,p,T,z[1:3],method_0th_order_mia)
        res1_mia = Clapeyron.tp_flash2(salt_model,p,T,z[1:3],method_1st_order_mia)
        res1_mia = Clapeyron.tp_flash2(salt_model,p,T,z[1:3],method_1st_order_mia)
        
        #conversion between salt and ion base
        res0_salt = Clapeyron.salt_compositions(salt_model,res0)
        res0_ion = Clapeyron.ion_compositions(salt_model,res0_salt)
        @test res0_ion.volumes ≈ res0.volumes
        @test res0_ion.fractions ≈ res0.fractions
        @test res0_ion.compositions[1] ≈ res0.compositions[1]
        @test res0_ion.compositions[2] ≈ res0.compositions[2]

        x_test =  [0.5522792450346276, 0.012878645399699698, 0.2174210525290201, 0.2174210570366527]
        x_test_salt = [0.7057169738720372, 0.016456672490883215, 0.2778263536370795]
        @test x_test ≈ res0.compositions[1] rtol = 1e-6
        @test_broken x_test ≈ res1.compositions[1] rtol = 1e-6 #BFGS does not work with saddle points, like the electroneutrality condition.
        @test x_test ≈ res2.compositions[1] rtol = 1e-6

        @test x_test_salt ≈ res0_mia.compositions[1] rtol = 1e-6
        @test x_test_salt ≈ res1_mia.compositions[1] rtol = 1e-6
        #@test x_test ≈ res2_mia.compositions[1] rtol = 1e-6
    end

    @testset "stability test (tpd)" begin
        model = SAFTVREMie(["water","ethanol"],["sodium","chloride"]; assoc_options=AssocOptions(combining=:elliott))
        z = molality_to_composition(model, salts, [6.], [0.5,0.5])
        r = tpd(model, 1e5, 298.15, z)
        @test !isempty(r[2])
        @test all(w -> abs(sum(w .* Clapeyron.component_charges(model))) < 1e-12, r[1])
        #the second-order stage is skipped for these models in the method form too
        @test tpd(model, 1e5, 298.15, z, TPDOptions()) == r
        #the mean ionic approach of the same model (salt basis) has no composition derivatives of ln φ: no second-order
        #stage either
        @test tpd(MeanIonicApproach(model), 1e5, 298.15, z[1:3]) isa Tuple
    end

    @printline
end
