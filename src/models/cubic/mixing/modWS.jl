abstract type modWSRuleModel <: WSRuleModel end

struct modWSRule{γ} <: modWSRuleModel
    components::Array{String, 1}
    activity::γ
    references::Array{String, 1}
end

"""
    modWSRule{γ} <: WSRuleModel

    modWSRule(components;
    activity = Wilson,
    userlocations = String[],
    activity_userlocations = String[],
    verbose::Bool=false)

## Input Parameters

None

## Input models

  - `activity`: Activity Model

## Description

Modified Wong-Sandler Mixing Rule.

```
aᵢⱼ = √(aᵢaⱼ)(1 - kᵢⱼ)
bᵢⱼ = (bᵢ + bⱼ)/2
c̄ = ∑cᵢxᵢ
B̄ = Σxᵢxⱼ(bᵢⱼ - aᵢⱼ√(αᵢαⱼ)/RT)
b̄  = B̄/(1 - gᴱ/λRT - Σxᵢaᵢαᵢ/bᵢRT)
ā = RT(b̄ - B̄)
for Redlich-Kwong:
    λ = log(2) (0.6931471805599453)
for Peng-Robinson:
    λ = 1/(2√(2))log((2+√(2))/(2-√(2))) (0.6232252401402305)
```

`λ` is a coefficient indicating the relation between `gᴱ` and `gᴱ(cubic)` at infinite pressure. See [1] for more information. It can be customized by defining `WS_λ(::WSRuleModel,::CubicModel,z)`

## Model Construction Examples

```
# Using the default database
mixing = modWSRule(["water","carbon dioxide"]) #default: Wilson Activity Coefficient.
mixing = modWSRule(["water","carbon dioxide"],activity = NRTL) #passing another Activity Coefficient Model.
mixing = modWSRule([("ethane",["CH3" => 2]),("butane",["CH2" => 2,"CH3" => 2])],activity = UNIFAC) #passing a GC Activity Coefficient Model.

# Passing a prebuilt model

act_model = NRTL(["water","ethanol"],userlocations = (a = [0.0 3.458; -0.801 0.0],b = [0.0 -586.1; 246.2 0.0], c = [0.0 0.3; 0.3 0.0]))
mixing = modWSRule(["water","ethanol"],activity = act_model)

# Using user-provided parameters

# Passing files or folders
mixing = modWSRule(["water","ethanol"]; activity = NRTL, activity_userlocations = ["path/to/my/db","nrtl_ge.csv"])

# Passing parameters directly
mixing = modWSRule(["water","ethanol"];
                activity = NRTL,
                userlocations = (a = [0.0 3.458; -0.801 0.0],
                    b = [0.0 -586.1; 246.2 0.0],
                    c = [0.0 0.3; 0.3 0.0])
                )
```

## References

 1. Wong, D. S. H., & Sandler, S. I. (1992). A theoretically correct mixing rule for cubic equations of state. AIChE journal. American Institute of Chemical Engineers, 38(5), 671–680. [doi:10.1002/aic.690380505](https://doi.org/10.1002/aic.690380505)
 2. Orbey, H., & Sandler, S. I. (1995). Reformulation of Wong-Sandler mixing rule for cubic equations of state. AIChE journal. American Institute of Chemical Engineers, 41(3), 683–690. [doi:10.1002/aic.690410325](https://doi.org/10.1002/aic.690410325)
"""
modWSRule

export modWSRule
function modWSRule(components; activity = Wilson, userlocations = String[], activity_userlocations = String[], verbose::Bool = false)
    _activity = init_mixing_act(activity, components, activity_userlocations, verbose)
    references = ["10.1002/aic.690380505", "10.1002/aic.690410325"]
    model = modWSRule(format_components(components), _activity, references)
    return model
end

function mixing_rule(model::DeltaCubicModel, V, T, z, mixing_model::modWSRuleModel, α, a, b)
    λ = WS_λ(mixing_model, model, T, z)
    n = sum(z)
    invn = (one(n)/n)
    RT⁻¹ = 1/(Rgas(model)*T)
    B̄ = zero(T+V+first(z))
    Σλab = B̄
    nc = length(model)
    for i in 1:nc
        zi = z[i]
        αi = α[i]
        ai = a[i, i]*αi
        bi = b[i, i]
        B̄ += zi*zi*(bi-ai*RT⁻¹)
        λi = WS_λ(mixing_model, model, T, FillArrays.OneElement(i, nc))
        Σλab += λi*zi*ai/bi
        for j in 1:(i - 1)
            αj = α[j]
            bij = b[i, j]
            aij = a[i, j]*sqrt(αi*αj)
            B̄ += 2*zi*z[j]*(bij-aij*RT⁻¹)
        end
    end
    Σλab = Σλab*invn
    B̄ = B̄*invn*invn
    Aᴱ = excess_gibbs_free_energy(mixing_model.activity, 1e5, T, z)*invn
    b̄ = B̄/(1 + (Aᴱ - Σλab)/λ * RT⁻¹)
    ā = b̄*(Σλab - Aᴱ)/λ
    c̄ = translation2(model, V, T, z, model.translation, a, b, α)*invn
    return ā, b̄, c̄
end
