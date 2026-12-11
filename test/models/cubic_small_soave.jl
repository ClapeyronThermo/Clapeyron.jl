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
