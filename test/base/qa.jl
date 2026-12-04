#File to add any quality assurance tests.

@printline

@testset verbose = true "QA" begin
    Aqua.test_ambiguities(Clapeyron)
    Aqua.test_unbound_args(Clapeyron, broken = true)
    Aqua.test_undefined_exports(Clapeyron)
    Aqua.test_project_extras(Clapeyron)
    #test_stale_deps(Clapeyron)
    #test_deps_compat(Clapeyron)
    Aqua.test_piracies(Clapeyron)
    Aqua.test_persistent_tasks(Clapeyron)
    Aqua.test_undocumented_names(Clapeyron, broken = true)

    if VERSION >= v"1.11"
        @testset "documented names are public" begin
            documented_names = [
                Symbol("@nan"), Symbol("@registermodel"),
                :BubblePointMethod, :Compressed4DMatrix, :CorrespondingStatesModel,
                :DewPointMethod, :SaturationCorrelation, :SaturationMethod,
                :SaturationModel, :TPFlashMethod, :PTHAlpha,
                :ab_premixing, :assoc_fractions, :auto_binary_salts, :bmcs_hs,
                :cite, :cleartemp!, :doi, :doi2bib, :f_hess, :group_matrix,
                :idealmodel, :is_splittable, :mirror_pair, :mirror_pair!,
                :mix_vε, :mixing_rule, :p∂p∂2p, :p∂p∂V, :reference_model,
                :scaling_model, :supports_reduction, :translation, :volume_virial,
                :x0_crit_pure, :x0_psat, :x0_saturation_temperature,
                :x0_volume_solid, :xlogx, :∂2f, :∂2p, :∂f, :∂f∂T, :∂f∂V,
                :ClapeyronParam, :init_model, :each_split_model, :cubic_ab,
                :assoc_mix, :excess_gibbs_free_energy, :lnγ_impl!, :volume_impl,
                :saturation_pressure_impl, :saturation_temperature_impl,
                :tp_flash_impl, :second_virial_coefficient_impl,
                :SecondVirialModel, :LiquidVolumeModel,
                :VT_enthalpy, :VT_isobaric_heat_capacity,
            ]
            for name in documented_names
                @test Base.ispublic(Clapeyron, name)
                @test !Base.isexported(Clapeyron, name)
            end
            @test Base.ispublic(Clapeyron.EstimationUtils, :parameter_length)
            @test !Base.isexported(Clapeyron.EstimationUtils, :parameter_length)
        end
    end
end
