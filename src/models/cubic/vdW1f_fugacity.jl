#=
PR and RK models (also SRK, PR78 and cPR with their default mixing and translation) with the vdW one-fluid mixing rule
and no volume translation: ā = Σᵢⱼ xᵢxⱼ aᵢⱼ√(αᵢαⱼ), b̄ = Σᵢⱼ xᵢxⱼ bᵢⱼ, c̄ = 0, where αᵢ depends on T only
(`α_function`). A flash or a stability test evaluates many compositions at one temperature, so the `∂lnϕCache` of these
models keeps aᵢⱼ√(αᵢαⱼ) for the last T (`CubicTData`, field `tdata`), and the volume solves of the fugacity functions
that take the cache (`volume_with_cache`) use it instead of recomputing α(T) and the products at every call.
=#
const vdW1fCubicModel = Union{PR{<:Any,<:Any,NoTranslation,vdW1fRule},RK{<:Any,<:Any,NoTranslation,vdW1fRule}}

"""
    CubicTData

T-dependent data of a PR or RK model with the vdW one-fluid mixing rule and no volume translation, kept in the `tdata`
field of its `∂lnϕCache`: `A[i,j] = aᵢⱼ√(αᵢαⱼ)` (symmetric, from the lower triangle of `a`, as the mixing rule) at the
temperature `T`, for the model whose `a` matrix is `a`. `cubic_tdata!` recomputes it when T or the model changes. One
per cache, no global state.
"""
mutable struct CubicTData
    T::Float64
    valid::Bool
    a::Matrix{Float64}
    A::Matrix{Float64}
end

function lnϕ_tdata(model::vdW1fCubicModel,TT)
    eltype(model) === Float64 || return nothing #model parameters with other number types: no T-data
    nc = length(model)
    return CubicTData(NaN,false,model.params.a.values,zeros(nc,nc))
end

#the T-data of `model` at T (recomputed if T or the model changed), or `nothing` if the cache was built for another
#number of components. `α_function` gets V and z because its interface takes them; its αᵢ depend on T only.
function cubic_tdata!(td::CubicTData,model,V,T::Float64,z)
    a = model.params.a.values
    nc = length(model)
    size(td.A,1) == nc || return nothing
    td.valid && td.T === T && td.a === a && return td
    α = α_function(model,V,T,z,model.alpha)
    A = td.A
    for i in 1:nc
        αi = α[i]
        A[i,i] = a[i,i]*αi
        for j in 1:(i-1)
            Aij = a[i,j]*sqrt(αi*α[j])
            A[i,j] = Aij
            A[j,i] = Aij
        end
    end
    td.T,td.a,td.valid = T,a,true
    return td
end

#(n, ā, b̄, c̄) as `data(model,V,T,z)` with aᵢⱼ√(αᵢαⱼ) from the T-data: the operations of the vdW1f `mixing_rule`, in the
#same order. 2*Aᵢⱼ*zᵢzⱼ equals 2*aᵢⱼ*√(αᵢαⱼ)*zᵢzⱼ exactly (the factor 2 is exact), so the result is bit-identical.
function cubic_tdata_data(model::vdW1fCubicModel,V,T,z,td::CubicTData)
    a = model.params.a.values
    b = model.params.b.values
    A = td.A
    n = sum(z)
    invn = (one(n)/n)
    invn2 = invn^2
    ā = zero(Base.promote_eltype(a,z,A))
    b̄ = zero(Base.promote_eltype(b,z))
    for i in 1:length(model)
        zi = z[i]
        zi2 = zi^2
        b̄ += b[i,i]*zi2
        ā += A[i,i]*zi^2
        for j in 1:(i-1)
            zij = zi*z[j]
            ā += 2*A[i,j]*zij
            b̄ += 2*b[i,j]*zij
        end
    end
    ā *= invn2
    b̄ *= invn2
    c̄ = translation2(model,V,T,z,model.translation,a,b,nothing)*invn
    return Base.promote(n,ā,b̄,c̄)
end

#the root of `volume(model,p,T,z;phase)` from the cached T-data, for Float64 inputs; `volume` otherwise (dual numbers
#go through its implicit differentiation).
function volume_with_cache(model::vdW1fCubicModel,p,T,z,cache::∂lnϕCache{<:Any,<:Any,<:Any,CubicTData};phase = :unknown,vol0 = nothing,threaded = true)
    nc = length(model)
    if p isa Float64 && T isa Float64 && z isa AbstractVector{Float64} && length(z) == nc && nc > 1
        td = cubic_tdata!(cache.tdata,model,p,T,z)
        td !== nothing && return cubic_volume_impl(model,p,T,z,phase,cubic_tdata_data(model,p,T,z,td))
    end
    return volume(model,p,T,z;phase,vol0,threaded)
end
