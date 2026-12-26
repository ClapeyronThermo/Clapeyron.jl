"""
    α_function(model::CubicModel,V,T,z,αmodel::AlphaModel)

Interface function used in cubic models. It should return a vector of αᵢ(T).

## Example:

```julia
function α_function(model::CubicModel,V,T,z,alpha_model::RKAlphaModel)
    return 1 ./ sqrt.(T ./ Tc)
end
```

!!! note

    Starting from Clapeyron.jl 0.6.31, `α_function` is defined in terms of [`alpha_function_i`](@ref)
"""
function α_function end
const alpha_function = α_function
"""
    alpha_function_i(model::CubicModel, αmodel::AlphaModel, T, i)

Interface function used in cubic models. It should return the value of α(T) for component `i`.

## Example:

```julia
function alpha_function_i(model::CubicModel,alpha_model::RKAlphaModel,T,i)
    return 1 / sqrt(T / Tc[i])
end
```
"""
function alpha_function_i end
const α_function_i = alpha_function_i

alpha_function_i(model,T,i) = alpha_function_i(model,model.alpha,T,i)
α_function(model,V,T,z) = α_function(model,V,T,z,model.alpha)

function α_function(model,V,T,z,alpha)
    if z isa SingleComp || z isa Number
        return alpha_function_i(model,alpha,T,1)
    end

    TT = Base.promote_eltype(model,alpha,T)
    nc = length(model)
    α = similar(z,TT)

    for i in 1:nc
        α[i] = alpha_function_i(model,alpha,T,i)
    end
    return α
end

function α_function_static(val::Val{N},model,alpha,T) where N
    α = ntuple(i -> alpha_function_i(model,alpha,val,i),val)
    return SVector(α)
end

struct ∂α end

function __α∂α∂T(T,data)
    model,i = data
    return alpha_function_i(model,T,i)
end

function α∂α∂T(model,T,i)
    _f = Base.Fix2(__α∂α∂T,(model,i))
    f = WithContext(_f,∂Tag{∂α}())
    return Solvers.f∂f(f,T)
end


#all alphas at the moment don't have any need for recombine!
recombine_impl!(model::AlphaModel) = model
recombine_alpha!(model::CubicModel,alpha::AlphaModel) = recombine!(alpha)

struct CPAAlphaParam <: EoSParam
    c1::SingleParam{Float64}
end

function fast_build_alpha(T,params)
    if hasfield(T,:params)
        P = fieldtype(T,:params)
        if P == SimpleAlphaParam
            haskey(params,"acentricfactor") || return false
            w = params["acentricfactor"]
            return !any(w.ismissingvalues)
        elseif P == CPAAlphaParam
            haskey(params,"c1") || return false
            c1 = params["c1"]
            return !any(c1.ismissingvalues)
        end
    end
    return false
end

function init_alphamodel(alpha,components,params,userlocations = String[],verbose = [])
    #Base.Callable = Union{Type,Function}
    if alpha isa Base.Callable && alpha <: AlphaModel
        _comps = format_components(components)
        if fast_build_alpha(alpha,params) && isempty(userlocations)
            PARAM = fieldtype(alpha,:params)
            out_params = transform_params(PARAM,params,_comps)
            param = build_eosparam(PARAM,out_params)
            return alpha(_comps,param,default_references(typeof(alpha)))
        end
    end
    return init_model(alpha,components,userlocations,verbose)
end 

include("NoAlpha.jl")
include("ClausiusAlpha.jl")
include("RKAlpha.jl")
include("soave.jl")
include("soave2019.jl")
include("PRAlpha.jl")
include("Leibovici.jl")
include("CPAAlpha.jl")
include("PR78Alpha.jl")
include("BM.jl")
include("Twu.jl")
include("tcTwu.jl")
include("MT.jl")
include("RKPRAlpha.jl")
include("MathiasCopemanAlpha.jl")
include("MC3PRAlpha.jl")

@public α_function
@public alpha_function_i