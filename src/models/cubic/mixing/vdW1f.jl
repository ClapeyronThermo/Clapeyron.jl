abstract type vdW1fRuleModel <: MixingRule end

#we don't use newmodelsingleton here, the default constructor requires passing activity as a param.
struct vdW1fRule <: vdW1fRuleModel end

export vdW1fRule

"""
    vdW1fRule <: vdW1fRuleModel

    vdW1fRule(components;
    userlocations = String[],
    verbose::Bool=false)

## Input Parameters

None

## Description

Van der Waals One-Fluid mixing rule for cubic parameters:

```
aᵢⱼ = √(aᵢaⱼ)(1 - kᵢⱼ)
bᵢⱼ = (1 - lᵢⱼ)(bᵢ + bⱼ)/2
ā = ∑aᵢⱼxᵢxⱼ√(αᵢ(T)αⱼ(T))
b̄ = ∑bᵢⱼxᵢxⱼ
c̄ = ∑cᵢxᵢ
```

## Model Construction Examples

```
# Because this model does not have parameters, all those constructors are equivalent:
mixing = vdW1fRule()
mixing = vdW1fRule("water")
mixing = vdW1fRule(["water","carbon dioxide"])
```
"""
vdW1fRule

function vdW1fRule(components; activity = nothing, userlocations = String[], activity_userlocations = String[], verbose::Bool = false)
    vdW1fRule()
end

function mixing_rule(model::CubicModel, V, T, z, mixing_model::vdW1fRuleModel, α, a, b)
    n = sum(z)
    invn = (one(n)/n)
    invn2 = invn^2
    #b̄ = dot(z,Symmetric(b),z) * invn2
    ā = zero(Base.promote_eltype(a, z, α))
    b̄ = zero(Base.promote_eltype(b, z))
    for i in 1:length(model)
        zi = z[i]
        αi = α[i]
        zi2 = zi^2
        b̄ += b[i, i]*zi2
        ā += a[i, i]*αi*zi^2
        for j in 1:(i - 1)
            zij = zi*z[j]
            ā += 2*a[i, j]*sqrt(αi*α[j])*zij
            b̄ += 2*b[i, j]*zij
        end
    end
    ā *= invn2
    b̄ *= invn2
    c̄ = translation2(model, V, T, z, model.translation, a, b, α)*invn
    #dot(z,Symmetric(a .* sqrt.(α*α')),z) * invn2
    return ā, b̄, c̄
end

is_splittable(::vdW1fRule) = false
