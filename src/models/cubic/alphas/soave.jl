abstract type GeneralizedSuaveAlphaModel <: AlphaModel end

abstract type SoaveAlphaModel <: GeneralizedSuaveAlphaModel end

const SoaveAlphaParam = SimpleAlphaParam

@newmodelsimple SoaveAlpha SoaveAlphaModel SoaveAlphaParam
export SoaveAlpha

"""
    SoaveAlpha <: SoaveAlphaModel

    SoaveAlpha(components;
    userlocations = String[],
    verbose::Bool=false)

## Input Parameters

  - `acentricfactor`: Single Parameter (`Float64`)

## Description

Cubic alpha `(α(T))` model. Default for [`SRK`](@ref) EoS.

```
αᵢ = (1+mᵢ(1-√(Trᵢ)))^2
Trᵢ = T/Tcᵢ
mᵢ = 0.480 + 1.547ωᵢ - 0.176ωᵢ^2
```

To use different polynomial coefficients for `mᵢ`, overload `Clapeyron.α_m(::CubicModel,::SoaveAlphaModel) = (c₁,c₂,...cₙ)`

## Model Construction Examples

```
# Using the default database
alpha = SoaveAlpha("water") #single input
alpha = SoaveAlpha(["water","ethanol"]) #multiple components

# Using user-provided parameters

# Passing files or folders
alpha = SoaveAlpha(["neon","hydrogen"]; userlocations = ["path/to/my/db","critical/acentric.csv"])

# Passing parameters directly
alpha = SoaveAlpha(["neon","hydrogen"];userlocations = (;acentricfactor = [-0.03,-0.21]))
```
"""
SoaveAlpha
default_locations(::Type{SoaveAlpha}) = critical_data()
function default_ignore_missing_singleparams(::Type{T}) where T <: GeneralizedSuaveAlphaModel
    if hasfield(T, :params)
        P = fieldtype(T, :params)
        if hasfield(P, :Vc)
            return String[]
        else
            return ["Vc"]
        end
    end
    return String[]
end
@inline α_m(model::RKModel, ::SoaveAlpha) = (0.480, 1.574, -0.176)
@inline α_m(model::PRModel, ::SoaveAlpha) = (0.37464, 1.54226, -0.26992) #equal to PRAlpha
@inline α_m(model::vdWModel, ::SoaveAlpha) = (0.4998, 1.5928, 0.19563, 0.025)

@inline function alpha_function_i(model::CubicModel, V, T, z, alpha_model::SoaveAlphaModel, i)
    Tc = model.params.Tc.values[i]
    ω = alpha_model.params.acentricfactor.values[i]
    coeff = α_m(model, alpha_model)
    m = evalpoly(ω, coeff)
    Tr = T/Tc
    return (1+m*(1-sqrt(Tr)))^2
end

@inline function alpha_function_i(model::CubicModel, V, T, z, alpha_model::GeneralizedSuaveAlphaModel, i)
    Tc = model.params.Tc.values[i]
    m  = α_m(model, alpha_model, i)
    Tr = T/Tc
    α  = (1+m*(1-sqrt(Tr)))^2
    return α
end

@inline function α_m(model::DeltaCubicModel, alpha_model::SoaveAlphaModel, i)
    coeff = α_m(model, alpha_model)
    ω = alpha_model.params.acentricfactor.values[i]
    evalpoly(ω, coeff)
end

const SRKModel = RK{I, SoaveAlpha, M, T} where {I, M, T}
