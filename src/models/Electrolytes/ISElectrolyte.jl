"""
    MeanIonicApproach(model::ESElectrolyteModel;salts = nothing)


Given an explicit solvent model, returns an implicit solvent model, where the charged components are paired to form binary salts.
If no `salts` argument is specified, the salt pairings will be created via [`Clapeyron.auto_binary_salts`](@ref).
## Example

´´´julia-repl
julia> system = ePCSAFT(["water","acetonitrile"],["sodium","chloride"])
Explicit Electrolyte Model with 4 components:
 "water"
 "acetonitrile"
 "sodium" (+1)
 "chloride" (-1)
Neutral Model: pharmaPCSAFT{BasicIdeal, Float64}
Ion Model: hsdDH{ConstRSP}
RSP Model: ConstRSP

julia> salt_system = MeanIonicApproach(system)
MeanIonicApproach{ePCSAFT{BasicIdeal, pharmaPCSAFT{BasicIdeal, Float64}, hsdDH{ConstRSP}}} with 3 components:
 "water"
 "acetonitrile"
 "sodium.chloride"
´´´

"""
struct MeanIonicApproach{M} <: ISElectrolyteModel
    components::Vector{String}
    model::M
    salt::SaltParam
end

struct ISElectrolyteIdealWrapper{M} <: IdealModel
    components::Vector{String}
    model::M
    salt::SaltParam
end

salt_compositions(m::Union{ISElectrolyteIdealWrapper,MeanIonicApproach},z) = salt_compositions(m.salt,z) 
ion_compositions(m::Union{ISElectrolyteIdealWrapper,MeanIonicApproach},z) = ion_compositions(m.salt,z) 

function MeanIonicApproach(model::ISElectrolyteModel;salts = nothing)
    salt = SaltParam(model,salts)
    components = salt.implicit_components
    return MeanIonicApproach(components,model,salt)
end

function PT_property(model::ISElectrolyteModel,p,T,z,phase,threaded,vol0,f::F,vol::V) where {F,V}
    w = ion_compositions(model,z)
    PT_property(model.model,p,T,w,phase,threaded,vol0,f,vol)
end

function VT_pressure(model::ISElectrolyteModel,V,T,z)
    w = ion_compositions(model,z)
    return VT_pressure(model.model,V,T,w)
end

function identify_phase(model::ISElectrolyteModel, p::Number, T, z=SA[1.]; vol0=nothing, vol = nothing)
    w = ion_compositions(model,z)
    es_model = model.model
    _vol = vol === nothing || isnan(vol) ? volume(es_model,p,T,w;vol0) : vol
    return identify_phase(es_model,p,T,w;vol = _vol)
end

#=
function a_res(model::MeanIonicApproach, V, T, z)
    w = ion_compositions(model,z)
    return a_res(model.model,V,T,w)
end
=#

Rgas(model::MeanIonicApproach) = Rgas(model.model)
Rgas(model::ISElectrolyteIdealWrapper) = Rgas(model.model)

reference_state(model::MeanIonicApproach) = reference_state(model.model)

function tp_flash_K0!(K,model::ISElectrolyteModel,p,T,z,cache)
    neutral = ones(Bool,length(model))
    isalts = model.salt.isalts
    neutral[isalts] .= false
    pures = split_model(model,neutral)
    psat = first.(extended_saturation_pressure.(pures,T))
    K .= 0
    Kview = @view K[neutral]
    Kview .= psat ./ p
    return K
end

function each_split_model(model::MeanIonicApproach,I_salt)
    salt_i,I_ion = IS_each_split_model(model.salt,I_salt)
    return MeanIonicApproach(model.components[I_salt],each_split_model(model.model,I_ion),salt_i)
end

function volume_impl(model::MeanIonicApproach, p, T, z, phase, threaded, vol0)
    w = ion_compositions(model,z)
    return volume(model.model, p, T, w, phase=phase, threaded=threaded, vol0=vol0)
end

salt_mat(model::MeanIonicApproach) = salt_mat(model.salt)

mw(model::MeanIonicApproach) = transpose(salt_mat(model))*mw(model.model)

#=
function a_res(model::MeanIonicApproach,V,T,w)
    x = ion_compositions(model,w)
    Δmix = (sum(xlogx,x) - sum(xlogx,w))/sum(w)
    return a_res(model.model,V,T,x) + Δmix
end

lb_volume(model::MeanIonicApproach,T,z) = lb_volume(model.model,T,ion_compositions(model,z))

T_scale(model::MeanIonicApproach,z) = T_scale(model.model,ion_compositions(model,z))
=#
#=
lnϕ interface of MeanIonicApproach. With x = S*y (columns of S add to one):
 
    lnϕ_y     = Sᵀ(lnϕ_x + log.(x)) - log.(y)
    ∂lnϕ_y/∂P = Sᵀ ∂lnϕ_x/∂P
    ∂lnϕ_y/∂T = Sᵀ ∂lnϕ_x/∂T
    ∂lnϕ_y/∂n = Sᵀ (∂lnϕ_x/∂n) S + Sᵀ diag(1/x) S - diag(1/y)
=#

function ∂lnϕ_cache(model::MeanIonicApproach, p, T, z, BB::Val{B}) where B
    w = ion_compositions(model,z)
    return ∂lnϕ_cache(model.model, p, T, w, BB)
end

function salt_lnϕ!(out,S,lnϕx,x,y)
    for k in eachindex(out)
        lnϕk = -log(y[k])
        for i in eachindex(x)
            iszero(S[i,k]) || (lnϕk += S[i,k]*(lnϕx[i] + log(x[i])))
        end
        out[k] = lnϕk
    end
    return out
end
 
#v <- Sᵀv, stored in the first size(S,2) entries of v
function salt_contract!(v,S,tmp)
    ns = size(S,2)
    mul!(tmp,transpose(S),v)
    v[1:ns] .= tmp
    return @view v[1:ns]
end
 
#N <- salt-basis composition derivatives, stored in the top left block of N
function salt_∂lnϕ∂n!(N,S,x,y,tmp)
    ni,ns = size(S)
    for i in 1:ni
        salt_contract!(@view(N[i,:]),S,tmp)
    end
    for j in 1:ns
        salt_contract!(@view(N[:,j]),S,tmp)
    end
    Ny = @view N[1:ns,1:ns]
    for j in 1:ns, k in 1:ns
        s = zero(eltype(Ny))
        for i in 1:ni
            iszero(S[i,k]) && continue
            if j == k
                #S[i,k]/x[i] - 1/y[k], written to avoid cancellation at small y[k]
                r = zero(s)
                for l in 1:ns
                    l == k || (r += S[i,l]*y[l])
                end
                s -= S[i,k]*r/(x[i]*y[k])
            else
                s += S[i,k]*S[i,j]/x[i]
            end
        end
        Ny[k,j] += s
    end
    return Ny
end
 
function lnϕ(model::MeanIonicApproach, p, T, z=SA[1.], cache = nothing;
            phase=:unknown,
            vol0=nothing,
            threaded = true,
            vol = volume(model,p,T,z;phase,vol0,threaded))

    ns = length(z)
    if cache isa ∂lnϕCache
        x = @view cache.∂lnϕ∂P[1:length(model.model)]
        to_ion!(x,model.salt,z)
        ion_cache = cache
        out = @view cache.scratch[1:ns]
    else
        x = to_ion(model.salt,z)
        ion_cache = nothing
        out = cache isa AbstractVector ? cache : zeros(Base.promote_eltype(model.model,p,T,z,vol),ns)
    end

    lnϕx,_ = lnϕ(model.model,p,T,x,ion_cache;vol)
    salt_lnϕ!(out,salt_mat(model),lnϕx,x,z)
    cache isa ∂lnϕCache || return out,vol
    lnϕz = @view lnϕx[1:ns]
    lnϕz .= out
    return lnϕz,vol
end

function ∂lnϕ∂n∂P(model::MeanIonicApproach, p, T, z=SA[1.], cache = ∂lnϕ_cache(model,p,T,z,Val{false}());
            phase=:unknown,
            vol0=nothing,
            threaded = true,
            vol = volume(model,p,T,z;phase,vol0,threaded))
    
    x = ion_compositions(model,z)
    lnϕx,∂n,∂P,_ = ∂lnϕ∂n∂P(model.model,p,T,x,cache;vol)
    S = salt_mat(model)
    ns = length(z)
    
    if cache === nothing
        tmp = similar(lnϕx,ns)
    else
        tmp0 = vec(cache.result.derivs[2])
        tmp = @view tmp0[1:ns]
    end
    salt_lnϕ!(tmp,S,lnϕx,x,z)
    lnϕz = @view lnϕx[1:ns]
    lnϕz .= tmp
    ∂Pz = salt_contract!(∂P,S,tmp)
    ∂nz = salt_∂lnϕ∂n!(∂n,S,x,z,tmp)
    return lnϕz, ∂nz, ∂Pz, vol
end
 
function ∂lnϕ∂n∂P∂T(model::MeanIonicApproach, p, T, z=SA[1.], cache = ∂lnϕ_cache(model,p,T,z,Val{true}());
            phase=:unknown,
            vol0=nothing,
            threaded = true,
            vol = volume(model,p,T,z;phase,vol0,threaded))
 
    x = ion_compositions(model,z)
    lnϕx,∂n,∂P,∂T,_ = ∂lnϕ∂n∂P∂T(model.model,p,T,x,cache;vol)
    S = salt_mat(model)
    ns = length(z)
    if cache === nothing
        tmp = similar(lnϕx,ns)
    else
        tmp0 = vec(cache.result.derivs[2])
        tmp = @view tmp0[1:ns]
    end
    salt_lnϕ!(tmp,S,lnϕx,x,z)
    lnϕz = @view lnϕx[1:ns]
    lnϕz .= tmp
    ∂Pz = salt_contract!(∂P,S,tmp)
    ∂Tz = salt_contract!(∂T,S,tmp)
    ∂nz = salt_∂lnϕ∂n!(∂n,S,x,z,tmp)
    return lnϕz, ∂nz, ∂Pz, ∂Tz, vol
end
 
function modified_∂lnϕ∂n(model::MeanIonicApproach, p, T, z, cache; phase = :unknown, vol0 = nothing)
    x = ion_compositions(model,z)
    lnϕx,∂n,vol = modified_∂lnϕ∂n(model.model,p,T,x,cache;phase,vol0)
    S = salt_mat(model)
    ns = length(z)
    if cache === nothing
        tmp = similar(lnϕx,ns)
    else
        tmp0 = vec(cache.result.derivs[2])
        tmp = @view tmp0[1:ns]
    end
 
    salt_lnϕ!(tmp,S,lnϕx,x,z)
    lnϕz = @view lnϕx[1:ns]
    lnϕz .= tmp
    ∂nz = salt_∂lnϕ∂n!(∂n,S,x,z,tmp)
    return lnϕz, ∂nz, vol
end

function tpd_lnϕ_and_v!(cache,wrapper::MeanIonicApproach,p,T,w,vol0,first_iter = false,phase = :liquid,_vol = nothing)
    if cache isa ∂lnϕCache
        x = @view cache.∂lnϕ∂P[1:length(wrapper.model)]
        to_ion!(x,wrapper.salt,w)
    else
        x = to_ion(wrapper.salt,w)
    end
    lnϕx,v,first_iter = tpd_lnϕ_and_v!(cache,wrapper.model,p,T,x,vol0,first_iter,phase,_vol)

    ns = length(w)
    if cache isa ∂lnϕCache
        out = @view cache.scratch[1:ns]
        salt_lnϕ!(out,salt_mat(wrapper),lnϕx,x,w)
        lnϕw = @view lnϕx[1:ns]
        lnϕw .= out
    else
        lnϕw = similar(lnϕx,ns)
        salt_lnϕ!(lnϕw,salt_mat(wrapper),lnϕx,x,w)
    end
    return lnϕw,v,first_iter
end

function modified_lnϕ(wrapper::MeanIonicApproach, p, T, z, cache; phase = :unknown, vol0 = nothing)
    lnϕz,v,_ = tpd_lnϕ_and_v!(cache,wrapper,p,T,z,vol0,false,phase,nothing)
    return lnϕz,v
end

function tpd_input_composition(wrapper::MeanIonicApproach,p,T,z,lle,cache = TPDCache(wrapper,p,T,z))
    d_l,d_v,Hϕ = cache.scratch[1],cache.scratch[2],cache.phi_cache
    logsumz = log(sum(z))
    d,vl = tpd_lnϕ_and_v!(Hϕ,wrapper,p,T,z,nothing,false,:liquid)
    d_l .= d
    d_l .+= log.(z) .- logsumz
    
    lle && return copy(d_l),:liquid,vl
    d,vv = tpd_lnϕ_and_v!(Hϕ,wrapper,p,T,z,nothing,false,:vapour)
    d_v .= d
    d_v .+= log.(z) .- logsumz
    gr_l = dot(z,d_l)
    gr_v = dot(z,d_v)
    isnan(gr_v) && (gr_v = Inf*one(gr_v))
    if gr_l < gr_v
        return copy(d_l),:liquid,vl
    else
        return copy(d_v),:vapour,vv
    end
end

function ∂lnϕ∂P(wrapper::MeanIonicApproach, p, T, z=SA[1.], cache = ∂lnϕ_cache(wrapper,p,T,z,Val{false}());
            phase=:unknown,
            vol0=nothing,
            threaded = true,
            vol = volume(wrapper,p,T,z;phase,vol0,threaded))

    w = ion_compositions(wrapper,z)
    ∂lnϕi,_ = ∂lnϕ∂P(wrapper.model,p,T,w,cache;vol)
    S = salt_mat(wrapper)
    return transpose(S)*∂lnϕi, vol
end

function ∂lnϕ∂T(wrapper::MeanIonicApproach, p, T, z=SA[1.], cache = ∂lnϕ_cache(wrapper,p,T,z,Val{true}());
            phase=:unknown,
            vol0=nothing,
            threaded = true,
            vol = volume(wrapper,p,T,z;phase,vol0,threaded))

    w = ion_compositions(wrapper,z)
    ∂lnϕi,_ = ∂lnϕ∂T(wrapper.model,p,T,w,cache;phase,vol0,threaded,vol)
    S = salt_mat(wrapper)
    return transpose(S)*∂lnϕi, vol
end

function modified_gibbs(model::MeanIonicApproach,p,T,w,phase,vol)
    x = ion_compositions(model,w)
    return modified_gibbs(model.model,p,T,x,phase,vol)
end

#=
Salt basis versions of the isochoric derivatives, with ρx = S*ρy:

    μ_y = Sᵀ(μ_x + log.(ρx)) - log.(ρy)
    H_y = Sᵀ H_x S + Sᵀ diag(1/ρx) S - diag(1/ρy)

p_res and ∂p_res/∂T are those of the ion model.
=#

#ρ can be a view of cache.aux, which the ion model overwrites: ρy is a copy of it
function salt_densities(model::MeanIonicApproach,T,ρ,cache)
    ns = length(ρ)
    if cache isa ∂lnϕCache
        ρy = @view cache.scratch[1:ns]
        ρy .= ρ
        ρx = @view cache.∂lnϕ∂P[1:length(model.model)]
        to_ion!(ρx,model.salt,ρy)
        tmp = @view vec(cache.∂lnϕ∂n)[1:ns]
    else
        ρy = collect(ρ)
        ρx = to_ion(model.salt,ρy)
        tmp = similar(ρx,Base.promote_eltype(model.model,T,ρx),ns)
    end
    return ρy,ρx,tmp
end

restore_aux!(cache::∂lnϕCache,ρy) = (cache.aux[1:length(ρy)] .= ρy)
restore_aux!(cache,ρy) = nothing

#μ <- salt-basis chemical potential, stored in the first entries of μ
function salt_μ!(μx,S,ρx,ρy,tmp)
    salt_lnϕ!(tmp,S,μx,ρx,ρy)
    μy = @view μx[1:length(ρy)]
    μy .= tmp
    return μy
end

function rhovec_gradient(model::MeanIonicApproach, T, ρ, cache)
    ρy,ρx,tmp = salt_densities(model,T,ρ,cache)
    ion_cache = cache isa ∂lnϕCache ? cache : nothing
    μx,p_res = rhovec_gradient(model.model,T,ρx,ion_cache)
    μy = salt_μ!(μx,salt_mat(model),ρx,ρy,tmp)
    restore_aux!(cache,ρy)
    if cache isa AbstractVector
        cache .= μy
        return cache,p_res
    end
    return μy,p_res
end

function rhovec_hessian(model::MeanIonicApproach, T, ρ, cache)
    ρy,ρx,tmp = salt_densities(model,T,ρ,cache)
    μx,p_res,Hx,dpdT = rhovec_hessian(model.model,T,ρx,cache)
    S = salt_mat(model)
    ni = length(ρx)
    μy = salt_μ!(μx,S,ρx,ρy,tmp)
    Hy = salt_∂lnϕ∂n!(@view(Hx[1:ni,1:ni]),S,ρx,ρy,tmp)
    restore_aux!(cache,ρy)
    return μy,p_res,Hy,dpdT
end

function rhovec_T_hessian(model::MeanIonicApproach, T, ρ, cache)
    ρy,ρx,tmp = salt_densities(model,T,ρ,cache)
    μx,p_res,Hx,dpdT = rhovec_T_hessian(model.model,T,ρx,cache)
    S = salt_mat(model)
    ni,ns = length(ρx),length(ρy)
    μy = salt_μ!(μx,S,ρx,ρy,tmp)
    salt_∂lnϕ∂n!(@view(Hx[1:ni,1:ni]),S,ρx,ρy,tmp)
    #move the temperature row and column next to the salt block
    mul!(tmp,transpose(S),@view(Hx[1:ni,ni+1]))
    HTT = Hx[ni+1,ni+1]
    Hx[1:ns,ns+1] .= tmp
    Hx[ns+1,1:ns] .= tmp
    Hx[ns+1,ns+1] = HTT
    restore_aux!(cache,ρy)
    return μy,p_res,@view(Hx[1:ns+1,1:ns+1]),dpdT
end

export MeanIonicApproach