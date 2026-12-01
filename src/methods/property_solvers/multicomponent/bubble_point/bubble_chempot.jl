## Bubble pressure solver
"""
    ChemPotBubblePressure(kwargs...)

Function to compute [`bubble_pressure`](@ref) via chemical potentials.
It directly solves the equality of chemical potentials system of equations.

Inputs:
- `y0 = nothing`: optional, initial guess for the vapor phase composition
- `p0 = nothing`: optional, initial guess for the bubble pressure `[Pa]`
- `vol0 = nothing`: optional, initial guesses for the liquid and vapor phase volumes `[m³]`
- `atol = 1e-8`: optional, absolute tolerance of the non linear system of equations
- `rtol = 1e-12`: optional, relative tolerance of the non linear system of equations
- `max_iters = 1000`: optional, maximum number of iterations
- `nonvolatiles = nothing`: optional, Vector of strings containing non volatile compounds. Those will be set to zero on the vapour phase.
- `verbose = false`: optional, if set to `true`, the method will display additional information in the REPL.
"""
struct ChemPotBubblePressure{T} <: BubblePointMethod
    vol0::Union{Nothing,Tuple{T,T}}
    p0::Union{Nothing,T}
    y0::Union{Nothing,Vector{T}}
    nonvolatiles::Union{Nothing,Vector{String}}
    f_limit::Float64
    atol::Float64
    rtol::Float64
    max_iters::Int
    verbose::Bool
end

function Solvers.primalval(method::ChemPotBubblePressure{T}) where T
    if T === nothing
        return Solvers.primalval_struct(method,T)
    else
        return Solvers.primalval_struct(method,Solvers.primal_eltype(T))
    end
end

function ChemPotBubblePressure(;vol0 = nothing,
                                p0 = nothing,
                                y0 = nothing,
                                nonvolatiles = nothing,
                                f_limit = 0.0,
                                atol = 1e-8,
                                rtol = 1e-12,
                                max_iters = 10^3,
                                ss = false,
                                verbose = false)

    if p0 == y0 == vol0 === nothing
        return ChemPotBubblePressure{Float64}(vol0,p0,y0,nonvolatiles,f_limit,atol,rtol,max_iters,verbose)
    elseif (p0 == y0 === nothing) && !isnothing(vol0)
        vl,vv = promote(vol0[1],vol0[2])
        return ChemPotBubblePressure{typeof(vl)}((vl,vv),p0,y0,nonvolatiles,f_limit,atol,rtol,max_iters,verbose)
    elseif (vol0 == y0 === nothing) && !isnothing(p0)
        p0 = float(p0)
        return ChemPotBubblePressure{typeof(p0)}(vol0,p0,y0,nonvolatiles,f_limit,atol,rtol,max_iters,verbose)
    elseif (p0 == vol0 === nothing) && !isnothing(y0)
        T = eltype(y0)
        return ChemPotBubblePressure{T}(vol0,p0,y0,nonvolatiles,f_limit,atol,rtol,max_iters,verbose)
    elseif !isnothing(vol0) && !isnothing(p0) && !isnothing(y0)
        vl,vv,p0,_ = promote(vol0[1],vol0[2],p0,first(y0))
        T = eltype(vl)
        y0 = convert(Vector{T},y0)
        return ChemPotBubblePressure{T}((vl,vv),p0,y0,nonvolatiles,f_limit,atol,rtol,max_iters,verbose)
    elseif !isnothing(vol0) && !isnothing(y0)
        vl,vv,_ = promote(vol0[1],vol0[2],first(y0))
        T = eltype(vl)
        y0 = convert(Vector{T},y0)
        return ChemPotBubblePressure{T}((vl,vv),p0,y0,nonvolatiles,f_limit,atol,rtol,max_iters,verbose)
    elseif  !isnothing(p0) && !isnothing(y0)
        p0,_ = promote(p0,first(y0))
        T = eltype(p0)
        y0 = convert(Vector{T},y0)
        return ChemPotBubblePressure{T}(vol0,p0,y0,nonvolatiles,f_limit,atol,rtol,max_iters,verbose)
    else
        throw(error("invalid specification for bubble pressure"))
    end
end

function _bubbledew_chempot_solve(f!, v0::Vector{T}, lb::Vector{T}, ub::Vector{T}, method, ::Val{N}) where {T,N}
    # Function barrier to specialize Chunk{N}, keeping Solvers.nlsolve type-stable and preventing the N-dependent result r from escaping into bubble_pressure_impl.
    r = Solvers.nlsolve(f!, v0,
        LineSearch(Newton2(v0), BoundedLineSearch(lb, ub)),
        NLSolvers.NEqOptions(method),
        ForwardDiff.Chunk{N}()
    )
    sol = Solvers.x_sol(r)::Vector{T}
    converged = __check_convergence(r)::Bool

    if method.verbose
        r_str = repr("text/plain",r)
        @info "$r_str"
    end

    return sol, converged
end
#=
function bubble_pressure_impl(model::EoSModel, T, x,method::ChemPotBubblePressure)
    volatiles = comps_in_equilibria(component_list(model),method.nonvolatiles)
    _,vl,vv,y0 = bubble_pressure_init(model,T,x,method.vol0,method.p0,method.y0,volatiles,method.verbose)
    is_non_volatile = !isnothing(method.nonvolatiles)
    model_y,_ = index_reduction(model,volatiles)
    y0 = y0[volatiles]

    ηl = η_from_v(model, vl, T, x)
    if is_non_volatile
        ηv = η_from_v(model_y, vv, T, y0)
    else
        ηv = η_from_v(model, vv, T, y0)
    end

    # select component with highest fraction as pivot
    idx_max = argmax(y0)
    v0 = Vector{eltype(y0)}(undef, 2 + length(y0) - 1)
    v0[1],v0[2] = ηl,ηv

    lb = similar(v0)
    ub = similar(v0)
    lb .= -Inf
    ub .= Inf
    ub[3:end] .= 1.0
    lb[3:end] .= 0.0

    copy_without_pivot!(view(v0, 3:lastindex(v0)), y0, idx_max)
    f! = let model = model, model_y = model_y, T=T, x=x, volatiles=volatiles, idx_max=idx_max
        (F,z) -> Obj_bubble_pressure(model, model_y, F, T, z[1], z[2], x, @view(z[3:end]), volatiles, idx_max)
    end
    sol, converged = _bubbledew_chempot_solve(f!, v0, lb, ub, method, Val(min(length(v0), 8)))

    !converged && (sol .= NaN)
    v_l = v_from_η(model,sol[1],T,x)
    y_r = FractionVector(@view(sol[3:end]),idx_max)
    v_v = v_from_η(model,model_y,sol[2],T,y_r)
    y_sol = index_expansion(y_r,volatiles)
    P_sat = pressure(model,v_l,T,x)
    return (P_sat, v_l, v_v, y_sol)
end =#

function bubble_pressure_impl(model::EoSModel, T, x, method::ChemPotBubblePressure)
    in_equilibria = comps_in_equilibria(component_list(model),method.nonvolatiles)
    verbose = get_verbosity(method)
    p0,vz0,vw0,w0 = bubble_pressure_init(model,T,x,method.vol0,method.p0,method.y0,in_equilibria,verbose)
    w0 .= w0 ./ vw0
    is_temp = Val{false}()
    cache = ∂lnϕ_cache(model,p0,T,x,is_temp)
    p,_,vz_res,vw_res,w = bubbledew_rhovec(model,T,x,1/vz0,w0,p0,cache,in_equilibria,method,is_temp)
    return p,vz_res,vw_res,w
end

function Obj_bubble_pressure(model::EoSModel, model_y, F, T, ηl, ηv, x, y, _view,yy_i)
    v_l = v_from_η(model,ηl,T,x)
    yy = FractionVector(y,yy_i)
    v_v = v_from_η(model_y,ηv,T,yy)
    v = (v_l,v_v)
    w = (x,yy)
    if isnothing(_view) || all(_view)
        return μp_equality2(model, nothing, F, Tspec(T), v, w, _view)
    else
        return μp_equality2(model, model_y, F, Tspec(T), v, w, _view)
    end
end

#used by LLE_pressure
function Obj_bubble_pressure(model::EoSModel, F, T, ηl, ηv, x, y)
    return Obj_bubble_pressure(model, model, F, T, ηl, ηv, x, y, nothing, length(model))
end

"""
    ChemPotBubbleTemperature(kwargs...)

Function to compute [`bubble_temperature`](@ref) via chemical potentials.
It directly solves the equality of chemical potentials system of equations.

Inputs:
- `y0 = nothing`: optional, initial guess for the vapor phase composition.
- `T0 = nothing`: optional, initial guess for the bubble temperature `[K]`.
- `vol0 = nothing`: optional, initial guesses for the liquid and vapor phase volumes `[m³]`
- `atol = 1e-8`: optional, absolute tolerance of the non linear system of equations
- `rtol = 1e-12`: optional, relative tolerance of the non linear system of equations
- `max_iters = 1000`: optional, maximum number of iterations
- `nonvolatiles = nothing`: optional, Vector of strings containing non volatile compounds. Those will be set to zero on the vapour phase.
- `verbose = false`: optional, if set to `true`, the method will display additional information in the REPL.
"""
struct ChemPotBubbleTemperature{T} <: BubblePointMethod
    vol0::Union{Nothing,Tuple{T,T}}
    T0::Union{Nothing,T}
    y0::Union{Nothing,Vector{T}}
    nonvolatiles::Union{Nothing,Vector{String}}
    f_limit::Float64
    atol::Float64
    rtol::Float64
    max_iters::Int
    verbose::Bool
end

function Solvers.primalval(method::ChemPotBubbleTemperature{T}) where T
    if T === nothing
        return Solvers.primalval_struct(method,T)
    else
        return Solvers.primalval_struct(method,Solvers.primal_eltype(T))
    end
end

function ChemPotBubbleTemperature(;vol0 = nothing,
    T0 = nothing,
    y0 = nothing,
    nonvolatiles = nothing,
    f_limit = 0.0,
    atol = 1e-8,
    rtol = 1e-12,
    max_iters = 10^3,
    verbose = false)

    if T0 == y0 == vol0 === nothing
        return ChemPotBubbleTemperature{Float64}(vol0,T0,y0,nonvolatiles,f_limit,atol,rtol,max_iters,verbose)
    elseif (T0 == y0 === nothing) && !isnothing(vol0)
        vl,vv = promote(vol0[1],vol0[2])
        return ChemPotBubbleTemperature{typeof(vl)}((vl,vv),T0,y0,nonvolatiles,f_limit,atol,rtol,max_iters,verbose)
    elseif (vol0 == y0 === nothing) && !isnothing(T0)
        T0 = float(T0)
        return ChemPotBubbleTemperature{typeof(T0)}(vol0,T0,y0,nonvolatiles,f_limit,atol,rtol,max_iters,verbose)
    elseif (T0 == vol0 === nothing) && !isnothing(y0)
        T = eltype(y0)
        return ChemPotBubbleTemperature{T}(vol0,T0,y0,nonvolatiles,f_limit,atol,rtol,max_iters,verbose)
    elseif !isnothing(vol0) && !isnothing(T0) && !isnothing(y0)
        vl,vv,T0,_ = promote(vol0[1],vol0[2],T0,first(y0))
        T = eltype(vl)
        y0 = convert(Vector{T},y0)
        return ChemPotBubbleTemperature{T}((vl,vv),T0,y0,nonvolatiles,f_limit,atol,rtol,max_iters,verbose)
    elseif !isnothing(vol0) && !isnothing(y0)
        vl,vv,_ = promote(vol0[1],vol0[2],first(y0))
        T = eltype(vl)
        y0 = convert(Vector{T},y0)
        return ChemPotBubbleTemperature{T}((vl,vv),T0,y0,nonvolatiles,f_limit,atol,rtol,max_iters,verbose)
    elseif  !isnothing(T0) && !isnothing(y0)
        T0,_ = promote(T0,first(y0))
        T = eltype(T0)
        y0 = convert(Vector{T},y0)
        return ChemPotBubbleTemperature{T}(vol0,T0,y0,nonvolatiles,f_limit,atol,rtol,max_iters,verbose)
    else
        throw(error("invalid specification for bubble temperature"))
    end
end

function bubble_temperature_impl(model::EoSModel, p, x, method::ChemPotBubbleTemperature)
    in_equilibria = comps_in_equilibria(component_list(model),method.nonvolatiles)
    verbose = get_verbosity(method)
    T0,vz0,vw0,w0 = bubble_temperature_init(model,p,x,method.vol0,method.T0,method.y0,in_equilibria,verbose)
    w0 .= w0 ./ vw0
    is_temp = Val{true}()
    cache = ∂lnϕ_cache(model,p,T0,x,is_temp)
    _,T,vz_res,vw_res,w = bubbledew_rhovec(model,p,x,1/vz0,w0,T0,cache,in_equilibria,method,is_temp)
    return T,vz_res,vw_res,w
end
#=
function bubble_temperature_impl(model::EoSModel,p,x,method::ChemPotBubbleTemperature)
    is_non_volatile = !isnothing(method.nonvolatiles)
    volatiles = comps_in_equilibria(component_list(model),method.nonvolatiles)
    model_y,_ = index_reduction(model,volatiles)
    T0,vl,vv,y0 = bubble_temperature_init(model,p,x,method.vol0,method.T0,method.y0,volatiles,method.verbose)
    y0 = y0[volatiles]

    ηl = η_from_v(model, vl, T0, x)
    if is_non_volatile
        ηv = η_from_v(model_y, vv, T0, y0)
    else
        ηv = η_from_v(model, vv, T0, y0)
    end

    # select component with highest fraction as pivot
    idx_max = argmax(y0)
    v0 = Vector{eltype(y0)}(undef, 3 + length(y0) - 1)
    v0[1],v0[2],v0[3] = T0,ηl,ηv
    copy_without_pivot!(view(v0, 4:lastindex(v0)), y0, idx_max)

    lb = similar(v0)
    ub = similar(v0)
    lb .= -Inf
    ub .= Inf
    ub[4:end] .= 1.0
    lb[4:end] .= 0.0
    lb[1] = 0.0
    η_ub = log(Rgas(model)*10*T0/p)
    ub[2:3] .= η_ub
    ub[1] = 100*T0

    f! = let model = model, model_y = model_y, p=p, x=x, volatiles=volatiles, idx_max=idx_max
        (F,z) -> Obj_bubble_temperature(model, model_y, F, p, z[1], z[2], z[3], x, @view(z[4:end]), volatiles, idx_max)
    end
    sol, converged = _bubbledew_chempot_solve(f!, v0, lb, ub, method, Val(min(length(v0), 8)))

    !converged && (sol .= NaN)
    T = sol[1]
    y_r = FractionVector(@view(sol[4:end]), idx_max)
    v_l = v_from_η(model, sol[2], T, x)
    v_v = v_from_η(model, model_y, sol[3], T, y_r)
    y = index_expansion(y_r,volatiles)
    return T, v_l, v_v, y
end =#

function Obj_bubble_temperature(model::EoSModel, model_y, F, p, T, ηl, ηv, x, y, _view, yy_i)
    yy = FractionVector(y,yy_i)
    vl = v_from_η(model, ηl, T, x)
    vv = v_from_η(model_y, ηv, T, yy)
    v = (vl,vv)
    w = (x,yy)
    if isnothing(_view) || all(_view)
        return μp_equality2(model, nothing, F, Pspec(p,T), v, w, _view)
    else
        return μp_equality2(model, model_y, F, Pspec(p,T), v, w, _view)
    end
end

#used by LLE_temperature
function Obj_bubble_temperature(model::EoSModel, F, p, T, ηl, ηv, x, y)
    return Obj_bubble_temperature(model,model, F, p, T, ηl, ηv, x, y,nothing,length(model))
end

export ChemPotBubblePressure, ChemPotBubbleTemperature
