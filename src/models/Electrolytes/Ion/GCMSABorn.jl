abstract type GCMSABornModel <: IonModel end

struct GCMSABornParam{T} <: ParametricEoSParam{T}
    shapefactor::SingleParam{T}
    segment::SingleParam{T}
    sigma::SingleParam{T}
    gc_sigma::SingleParam{T}
    sigma_born::SingleParam{T}
    gc_sigma_born::SingleParam{T}
    charge::SingleParam{T}
end

GCMSABornParam(s,m,sigma,gc_sigma,sigma_born,gc_sigma_born,Z) = build_parametric_param(GCMSABornParam,s,m,sigma,gc_sigma,sigma_born,gc_sigma_born,Z)

struct GCMSABorn{ϵ,T} <: GCMSABornModel
    components::Array{String,1}
    groups::GroupParam{T}
    params::GCMSABornParam{T}
    RSPmodel::ϵ
    references::Array{String,1}
end

export GCMSABorn

"""
    GCMSABorn(solvents::Array{String,1},
         ions::Array{String,1};
         charge = nothing,
         RSPmodel=ConstRSP,
         SAFTlocations=String[],
         userlocations=String[],
         verbose=false)

## Input parameters
- `sigma`: Single Parameter (`Float64`) - Hard-sphere diameter `[m]`
- `sigma_born`: Single Parameter (`Float64`) - Born Diameter `[m]`
- `charge`: Single Parameter (`Float64`) - Charge `[-]`

## Input models
- `RSPmodel`: Relative Static Permittivity Model

## Description
This function is used to create a group-contribution Mean Spherical Approximation-Born model used in SAFT-gamma E Mie
"""
function GCMSABorn(solvents,ions; charge = nothing, RSPmodel=ConstRSP, userlocations=String[],RSPmodel_userlocations = String[], verbose=false)
    _solvents = format_gccomponents(solvents)
    _ions = format_gccomponents(ions)

    userlocations = normalize_userlocations(userlocations)
    RSPmodel_userlocations = normalize_userlocations(RSPmodel_userlocations)

    groups = GroupParam(vcat(_solvents,_ions), ["SAFT/SAFTgammaMie/SAFTgammaMie_groups.csv"]; verbose=verbose)
    params = getparams(groups, ["SAFT/SAFTgammaMie/SAFTgammaMie_like.csv","SAFT/SAFTgammaMie/SAFTgammaMieE/"]; userlocations=userlocations,return_sites=false,ignore_missing_singleparams=["sigma_born","charge"], verbose=verbose)
    components = groups.components

    segment = params["vst"]
    shapefactor = params["S"]

    #mix_segment!(groups,shapefactor.values,segment.values)

    sigma = params["sigma"]

    if typeof(sigma) <: PairParam
        sigma = SingleParam("sigma",components,diagvalues(sigma.values)[:])
    end

    sigma.values .*= 1E-10
    gc_sigma = deepcopy(sigma)
    gc_sigma.values .^= 3
    gc_sigma.values .*= shapefactor.values .* segment.values
    gc_sigma.values .= cbrt.(gc_sigma.values)

    sigma_born = params["sigma_born"]
    sigma_born.values .*= 1E-10
    sigma_born.values[sigma_born.ismissingvalues] .= 1.07.*sigma.values[sigma_born.ismissingvalues]
    gc_sigma_born = deepcopy(sigma_born)
    gc_sigma_born.values .^= 3
    gc_sigma_born.values .*= shapefactor.values .* segment.values
    gc_sigma_born.values .= cbrt.(gc_sigma_born.values)

    charge = params["charge"]

    packagedparams = GCMSABornParam(shapefactor,segment,sigma,gc_sigma,sigma_born,gc_sigma_born,charge)

    references = String[]
    init_RSPmodel = @initmodel RSPmodel(solvents,ions,userlocations = RSPmodel_userlocations, verbose = verbose)

    model = GCMSABorn(components, groups, packagedparams, init_RSPmodel, references)
    return model
end

function GCMSABorn(components, groups, packagedparams, init_RSPmodel, references)
    ϵ = typeof(init_RSPmodel)
    T = eltype(packagedparams)
    GCMSABorn{ϵ,T}(components, groups, packagedparams, init_RSPmodel, references)
end

function recombine_impl!(model::GCMSABornModel)
    groups = model.groups
    components = model.components

    sigma = deepcopy(model.params.sigma)
    segment = model.params.segment
    shapefactor = model.params.shapefactor

    sigma.values .^= 3
    sigma.values .*= shapefactor.values .* segment.values
    sigma.values .= cbrt.(sigma.values)

    model.params.gc_sigma.values .= sigma.values

    model.params.sigma_born.values[model.params.sigma_born.ismissingvalues] .= 1.07.*model.params.sigma.values[model.params.sigma_born.ismissingvalues]

    sigma_born = deepcopy(model.params.sigma_born)
    segment = model.params.segment
    shapefactor = model.params.shapefactor

    sigma_born.values .^= 3
    sigma_born.values .*= shapefactor.values .* segment.values
    sigma_born.values .= cbrt.(sigma_born.values)

    model.params.gc_sigma_born.values .= sigma_born.values
    return model
end

function a_res(model::GCMSABornModel, V, T, z, iondata)
    return a_msa(model,V,T,z,iondata) + a_born(model,V,T,z,iondata)
end

function a_msa(model::GCMSABornModel, V, T, z, iondata)
    ng = model.groups.n_flattenedgroups #number of groups of each type in each component
    _,_, ϵ_r = iondata
    σ = model.params.gc_sigma.values
    Z = model.params.charge.values
    ∑z = sum(z)
    #iions = igroups[Z.!=0]
    if all(iszero,[sum(model.groups.n_flattenedgroups[i].* model.params.charge.values)*z[i] for i in 1:length(model)])
        return zero(Base.promote_eltype(model,V,T,z))
    end
    ρ = N_A*∑z/V
    Γ = @f(screening_length, iondata)
    ∑1,∑2,∑3,∑4 = zero(Γ),zero(Γ),zero(Γ),zero(Γ) 
    for i ∈ @comps
        for k ∈ @groups(i)
            Zk = Z[k]
            if !iszero(Zk)
                σk,zi = σ[k],z[i]*ng[i][k]
                Γσp1 = Γ*σk+1
                σk3 = σk*σk*σk
                ∑1 += zi*σk3 #sum(zg[i]*σ[i]^3 for i ∈ iions)
                ∑2 += zi*σk3/Γσp1 #sum(zg[i]*σ[i]^3/(1+Γ*σ[i]) for i ∈ iions)
                ∑3 += zi*σk*Zk/Γσp1 #sum(zg[i]*σ[i]*Z[i]/(1+Γ*σ[i]) for i ∈ iions)
                ∑4 += zi*Zk*Zk/Γσp1 #sum(zg[i]*Z[i]^2/(1+Γ*σ[i]) for i ∈ iions)
            end
        end
    end
    Δ = 1-π*ρ/6*∑1/∑z
    Ω = 1+π*ρ/(2*Δ)*∑2/∑z
    Pn = ρ/Ω*∑3/∑z

    U_GCMSA = -e_c^2*V/(4π*ϵ_0*ϵ_r)*(Γ*ρ*∑4/∑z + π/(2Δ)*Ω*Pn^2)
    return (U_GCMSA+Γ^3*k_B*T*V/(3π))/(N_A*k_B*T*sum(z))
end

function screening_length(model::GCMSABornModel, V, T, z, iondata)
    ng = model.groups.n_flattenedgroups #number of groups of each type in each component
    _, _, ϵ_r = iondata
    ∑z = sum(z)
    Z = model.params.charge.values
    σ = model.params.gc_sigma.values
    ρ = N_A*∑z/V
    _0 = zero(Base.promote_eltype(model,V,T,z))
    ∑1,∑2 = zero(_0),zero(_0)
    for i ∈ @comps
        for k ∈ @groups(i)
            Zk = Z[k]
            if !iszero(Zk)
                σk,zi = σ[k],z[i]*ng[i][k]
                σk3 = σk*σk*σk
                ∑1 += zi*σk3 #sum(zg[i]*σ[i]^3 for i ∈ iions)
                ∑2 += zi*Zk*Zk #sum(zg[i]*Z[i]^2 for i ∈ iions)
            end
        end
    end
    Δ = 1-π*ρ/6*∑1/∑z
    Γold = sqrt(4π*e_c*e_c/(4π*ϵ_0*ϵ_r*k_B*T)*ρ*∑2/∑z)
    Γnew = _0
    tol  = one(_0)
    iter = 1
    while tol > 1e-12 && iter < 100
        ∑3,∑4 = zero(_0),zero(_0)
        for i ∈ @comps
            for k ∈ @groups(i)
                Zk = Z[k]
                if !iszero(Zk)
                    σk,zi = σ[k],z[i]*ng[i][k]
                    σΓold_p1 = σk*Γold+1
                    σk3 = σk*σk*σk
                    ∑3 += zi*σk3/σΓold_p1 #sum(zg[i]*σ[i]^3/(1+Γold*σ[i]) for i ∈ iions)
                    ∑4 += zi*σk*Zk/σΓold_p1 #sum(zg[i]*σ[i]*Z[i]/(1+Γold*σ[i]) for i ∈ iions)
                end
            end
        end


        Ω = 1+π*ρ/(2*Δ)*∑3/∑z
        Pn = ρ/Ω*∑4/∑z
        #Q = @. (Z-σ^2*Pn*(π/(2Δ)))./(1+Γold*σ)
        ∑Q2x = _0
        for i ∈ @comps
            for k ∈ @groups(i)
                Zk = Z[k]
                if Zk != 0
                    σk = σ[k]
                    Qk = (Zk-σk*σk*Pn*(π/(2Δ)))/(1+Γold*σk)
                    ∑Q2x += z[i]*ng[i][k]*Qk*Qk
                end
            end
        end
        Γnew = sqrt(π*e_c*e_c*ρ/(4π*ϵ_0*ϵ_r*k_B*T)*∑Q2x/∑z)
        tol = abs(1-Γnew/Γold)
        Γold = Γnew
        iter += 1
    end
    return Γnew
end

function a_born(model::GCMSABornModel, V, T, z, iondata) 
    ng = model.groups.n_flattenedgroups #number of groups of each type in each component
    ∑z = sum(z)
    _, σ, ϵ_r = iondata
    σ_born = model.params.gc_sigma_born.values
    Z = model.params.charge.values
    igroups = 1:length(model.groups.flattenedgroups)
    #iions = igroups[Z.!=0]
    _∑1 = zero(Base.promote_eltype(model,V,T,z))
    for i ∈ @comps
        for k ∈ @groups(i)
        Zk = Z[k]
            if !iszero(Zk)
                σk,zi = σ_born[k],z[i]*ng[i][k]
                _∑1 += zi*Zk^2/σk
            end
        end
    end
    if all(iszero,[sum(model.groups.n_flattenedgroups[i].* model.params.charge.values)*z[i] for i in 1:length(model)])
        return zero(T+∑z)
    end
    return -e_c^2/(4π*ϵ_0*k_B*T*∑z)*(1-1/ϵ_r)*_∑1
end

function debye_length(model::GCMSABornModel, V, T, z, ϵ_r = dielectric_constant(model,V,T,z))
    ng = model.groups.n_flattenedgroups #number of groups of each type in each component
    Z = model.params.charge.values
    ∑z = sum(z)
    ρ = N_A*∑z/V
    ∑1 = zero(Base.promote_eltype(model,V,T,z))
    for i ∈ @comps
        for k ∈ @groups(i)
            Zk = Z[k]
            if !iszero(Zk)
                zi = z[i]*ng[i][k]
                ∑1 += zi*Zk*Zk #sum(zg[i]*Z[i]^2 for i ∈ iions)
            end
        end
    end
    return sqrt(4π*e_c*e_c/(4π*ϵ_0*ϵ_r*k_B*T)*ρ*∑1/∑z)
end