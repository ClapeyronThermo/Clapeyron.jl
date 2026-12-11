abstract type NoTranslationModel <: TranslationModel end
@newmodelsingleton NoTranslation NoTranslationModel
export NoTranslation

"""
    NoTranslation(args...) <: TranslationModel

## Input Parameters

None

## Description

Default volume translation model for cubic models. It performs no translation:

```
V = V₀ + mixing_rule(cᵢ)
cᵢ = 0 ∀ i
```

## Model Construction Examples
```
# Because this model does not have parameters, all those constructors are equivalent:
translation = NoTranslation()
translation = NoTranslation("water")
translation = NoTranslation(["water","carbon dioxide"])
```
"""
NoTranslation

function translation(model::CubicModel,V,T,z,translation_model::NoTranslation)
    return FillArrays.Zeros{Float64}(length(z))
end

function translation2(model::CubicModel,V,T,z,translation_model::NoTranslation,a,b,α)
    return 0.0
end
# In the unshifted one-fluid rule, the built-in Soave alpha functions can
# use a small fixed-size tuple instead of allocating a Vector at each call.
# The generic mixing method and public alpha-vector interface are unchanged.
function cubic_mixing_ab(model::Union{PR,RK}, V, T, z,
                         alpha_model::Union{SoaveAlpha,PRAlpha}, mixing_model::vdW1fRule,
                         translation_model::NoTranslation, a, b)
    n = length(z)
    if n == length(model) == 2
        return cubic_mixing_ab_small(model, V, T, z, alpha_model, mixing_model, a, b, Val(2))
    elseif n == length(model) == 3
        return cubic_mixing_ab_small(model, V, T, z, alpha_model, mixing_model, a, b, Val(3))
    elseif n == length(model) == 4
        return cubic_mixing_ab_small(model, V, T, z, alpha_model, mixing_model, a, b, Val(4))
    end
    α = @f(α_function, alpha_model)
    return cubic_mix_alpha(model, V, T, z, mixing_model, α, a, b)
end

@inline function cubic_mixing_ab_small(model, V, T, z, alpha_model, mixing_model, a, b,
                                       ::Val{N}) where N
    Tc = model.params.Tc.values
    ω = alpha_model.params.acentricfactor.values
    coeff = α_m(model, alpha_model)
    α = SVector{N}(ntuple(i -> soave_alpha(T, Tc[i], ω[i], coeff), Val(N)))
    return cubic_mix_alpha(model, V, T, z, mixing_model, α, a, b)
end
