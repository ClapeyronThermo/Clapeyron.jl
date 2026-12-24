"""
    ThermodynamicMethod

Abstract type for all thermodynamic methods.

Normally, a thermodynamic method has the form: `property(model,state..,method::ThermodynamicMethod)`.
All methods used in this way subtype `ThermodynamicMethod`.

## Examples

Saturation pressure:

```julia-repl
model = PR([\"water\"])
Tsat = 373.15
saturation_pressure(model, Tsat) #using default method (chemical potential with volume base)
saturation_pressure(model, Tsat, SuperAncSaturation()) #solve using cubic superancillary
```

Bubble point pressure

```julia-repl
model = PCSAFT(["methanol","cyclohexane"])
T = 313.15
z = [0.5,0.5]
bubble_pressure(model,T,z) #using default method (chemical potential equality)
bubble_pressure(model,T,z,FugBubblePressure(y0 = = [0.6,0.4], p0 = 5e4)) #using isofugacity criteria with starting points
```
"""
abstract type ThermodynamicMethod end
Base.show(io::IO, ::MIME"text/plain", x::ThermodynamicMethod) = show_as_namedtuple(io, x)
Base.show(io::IO, x::ThermodynamicMethod) = show_as_namedtuple(io, x)

function NLSolvers.NEqOptions(method::ThermodynamicMethod)
    return NEqOptions(f_limit = method.f_limit,
        f_abstol = method.atol,
        f_reltol = method.rtol,
        maxiter = method.max_iters)
end

function mw(model::EoSModel)
    if has_groups(model)
        return group_Mw(model)
    else
        return model.params.Mw.values
    end
end

function get_verbosity(method::T) where T
    if hasfield(T, :verbose)
        return method.verbose
    else
        return false
    end
end

group_Mw(model::EoSModel) = group_Mw(model.params.Mw, model.groups)
function group_Mw(Mw_gc::SingleParam, groups::GroupParam)
    n = length(groups.components)
    mw_comp = zeros(Base.promote_eltype(Mw_gc, groups), n)
    v = groups.n_flattenedgroups
    mw_gc = Mw_gc.values
    for i in 1:n
        mw_comp[i] = dot(mw_gc, v[i])
    end
    return mw_comp
end

function __check_convergence(solver_result)
    f_abstol = solver_result.options.f_abstol
    best_residual = solver_result.info.best_residual
    all(x -> abs(x) < f_abstol, best_residual)
end

function group_molecular_weight(groups::GroupParameter, mw, z = @SVector [1.0])
    res = zero(first(z))
    for i in 1:length(groups.n_flattenedgroups)
        ni = groups.n_flattenedgroups[i]
        mwi = dot(ni, mw)
        res += z[i]*mwi
    end
    return 0.001*res/sum(z)
end

comp_molecular_weight(mw, z = SA[1.0]) = 0.001*dot(mw, z)
molecular_weight(model) = molecular_weight(model, SA[1.0])
molecular_weight(model::EoSModel, z) = __molecular_weight(model, z)
molecular_weight(mw::AbstractVector, z) = comp_molecular_weight(mw, z)
molecular_weight(mw::SingleParam, z) = comp_molecular_weight(mw.values, z)

function __molecular_weight(model, z)
    if has_groups(model)
        return group_molecular_weight(model, z)
    else
        return comp_molecular_weight(mw(model), z)
    end
end

group_molecular_weight(model, z) = group_molecular_weight(model.groups, model.params.Mw.values, z)

const LIQUID_STR = (:liquid, :LIQUID, :L, :l)

"""
    is_liquid(x::Union{Symbol,String})

Returns `true` if the symbol is in `(:liquid,:LIQUID,:L,:l)`.

If a string is passed, it is converted to symbol.
"""
is_liquid(sym::Symbol) = sym in LIQUID_STR
is_liquid(str::String) = is_liquid(Symbol(str))
is_liquid(v::Val{T}) where T = is_liquid_gen(v)

@generated function is_liquid_gen(v::Val{T}) where T
    val = is_liquid(T)
    return :($val)
end

const VAPOUR_STR = (:vapor, :VAPOR, :VAPOUR, :vapour, :g, :G, :v, :V, :gas, :GAS)

"""
    is_vapour(x::Union{Symbol,String})

Returns `true` if the symbol is in `(:vapor,:VAPOR,:VAPOUR,:vapour,:g,:G,:v,:V,:gas,:GAS)`.

If a string is passed, it is converted to symbol.
"""
is_vapour(sym::Symbol) = sym in VAPOUR_STR
is_vapour(str::String) = is_vapour(Symbol(str))
is_vapour(v::Val{T}) where T = is_vapour_gen(v)

@generated function is_vapour_gen(v::Val{T}) where T
    val = is_vapour(T)
    return :($val)
end

const SUPERCRITICAL_STR = (:sc, :SC, :supercritical, :SUPERCRITICAL)

"""
    is_supercritical(x::Union{Symbol,String})

Returns `true` if the symbol is in `(:sc,:SC,:supercritical,:SUPERCRITICAL)`.

If a string is passed, it is converted to symbol.
"""
is_supercritical(sym::Symbol) = sym in SUPERCRITICAL_STR
is_supercritical(str::String) = is_supercritical(Symbol(str))
is_supercritical(v::Val{T}) where T = is_supercritical_gen(v)

@generated function is_supercritical_gen(v::Val{T}) where T
    val = is_supercritical(T)
    return :($val)
end

const UNKOWN_STR = (:unknown, :UNKNOWN)

"""
    is_unknown(x::Union{Symbol,String})

Returns `true` if the symbol is in `(:unknown,:UNKNOWN)`.

If a string is passed, it is converted to symbol.
"""
is_unknown(sym::Symbol) = sym in UNKOWN_STR
is_unknown(str::String) = is_unknown(Symbol(str))
is_unknown(v::Val{T}) where T = is_unknown_gen(v)

@generated function is_unknown_gen(v::Val{T}) where T
    val = is_unknown(T)
    return :($val)
end

const SOLID_STR = (:solid, :SOLID, :s)
"""
    is_solid(x::Union{Symbol,String})
    is_solid(x::EoSModel)
    is_solid(result::FlashResult,i)

Returns `true` if the symbol is in `(:solid,:SOLID,:s)`.
If `x` is an `EoSModel`, it will return `true` if the model is able to contain a solid phase. In this case, defaults to `false`.
If a string is passed, it is converted to symbol.
If a `FlashResult` is passed, it will return `true` if the phase `i` is a solid phase.
"""
is_solid(sym::Symbol) = sym in SOLID_STR
is_solid(str::String) = is_solid(Symbol(str))
is_solid(model::EoSModel) = false
is_solid(v::Val{T}) where T = is_solid_gen(v)

@generated function is_solid_gen(v::Val{T}) where T
    val = is_solid(T)
    return :($val)
end

const VLE_STR = (:vle, :lve, :vl, :lv)
"""
    is_vle(x::Union{Symbol,String})

Returns `true` if the symbol is in `(:vle,:lve,:vl,:lv)`.

If a string is passed, it is converted to symbol.
"""
is_vle(sym::Symbol) = sym in VLE_STR
is_vle(str::String) = is_vle(Symbol(str))
is_vle(v::Val{T}) where T = is_vle_gen(v)

@generated function is_vle_gen(v::Val{T}) where T
    val = is_vle(T)
    return :($val)
end

const LLE_STR = (:lle, :ll)
"""
    is_lle(x::Union{Symbol,String})

Returns `true` if the symbol is in `(:lle,:ll)`.

If a string is passed, it is converted to symbol.
"""
is_lle(sym::Symbol) = sym in LLE_STR
is_lle(str::String) = is_lle(Symbol(str))
is_lle(v::Val{T}) where T = is_lle_gen(v)

@generated function is_lle_gen(v::Val{T}) where T
    val = is_lle(T)
    return :($val)
end

function canonical_phase(phase::Symbol)
    if is_liquid(phase)
        return :liquid
    elseif is_vapour(phase)
        return :vapour
    else
        return phase
    end
end

"""
    ∑(iterator)

Equivalent to `sum(iterator,init=0.0)`.
"""
∑(x) = sum(x, init = 0.0)
∑(f, x) = sum(f, x, init = 0.0)

function is_ad_input(model, V, T, z)
    #model_primal = Solvers.primal_eltype(model)
    #TODO: do something if the model parameters themselves use ForwardDiff
    V_primal, T_primal, z_primal = Solvers.primalval(V), Solvers.primalval(T), Solvers.primalval(z)
    type = Base.promote_eltype(V, T, z)
    primal_type = Base.promote_eltype(V_primal, T_primal, z_primal)
    return primal_type != type
end

@inline function nan_num(V, T, z)
    _0 = zero(V+T+first(z))
    _0/_0
end

@inline function negative_vt(V, T)::Bool
    _0 = zero(V+T)
    (T <= _0) | (V <= _0)
end

#the only macro needed in methods
"""
    @nan(function_call,default=NaN)

Wraps the function in a `try-catch` block, and if a `DomainError` or `DivideError` is raised, then returns `default`.
For better results, its best to generate the default result beforehand.
"""
macro nan(Base.@nospecialize(fcall), default = nothing)
    quote
        try
            $fcall
        catch err
            if err isa Union{DomainError, DivideError}
                $default
            else
                rethrow(err)
            end
        end
    end |> esc
end

function gradient_type(V, T, z::StaticArray)
    μ = Base.promote_eltype(V, T, z)
    return StaticArrays.similar_type(z, μ)
end

function gradient_type(V, T, z::AbstractVector)
    μ = Base.promote_eltype(V, T, z)
    return Vector{μ}
end

function gradient_type(V, T, z::FractionVector{TT, UU}) where {TT, UU <: AbstractVector}
    μ = Base.promote_eltype(V, T, z)
    return Vector{μ}
end

#= todo: fix this
function gradient_type(V,T,z::FractionVector{TT,TT}) where {TT}
    μ = Base.promote_eltype(V,T,z)
    return SVector{2, μ}
end =#

"""
    init_preferred_method(method,model,kwargs)

Returns the preferred method for a combination of model and function, with the specified kwargs.
"""
function init_preferred_method end

init_preferred_method(method, model) = init_preferred_method(method, model, (;))
"""
    get_k(model)::VarArg{Matrix}

Returns a matrix of "k-values" binary interaction parameters used by the input `model`. Returns `nothing` if the model cannot return the k-values matrix.
In the case of multiple k-values (as is the case in T-dependent values, i.e: k(T) = k1 + k2*T), it will return a tuple of matrices corresponding to each term in the k-value expression.
Note that some models do not store the k-value matrix directly, but they contain the value in an indirect manner. For example, cubic EoS store `a[i,j] = f(a[i],a[j],k[i,j])`, where `f` depends on the mixing rule.
"""
get_k(model::EoSModel) = nothing

"""
    get_l(model)::VarArg{Matrix}

Returns a matrix of "l-values" binary interaction parameters used by the input `model`. Returns `nothing` if the model cannot return the l-values matrix.
In the case of multiple l-values (as is the case in T-dependent values, i.e: l(T) = l1 + l2*T), it will return a tuple of matrices corresponding to each term in the l-value expression.
Note that some models do not store the l-value matrix directly, but they contain the value in an indirect manner. For example, cubic EoS store `b[i,j] = f(b[i],b[j],l[i,j])`, where `f` depends on the mixing rule.
"""
get_l(model::EoSModel) = nothing

"""
    set_k!(model,k)
    set_k!(model,ki...)

Sets the model "k-values" binary interaction parameter to the input matrix `k`. If the input model requires multiple k-matrices (as is the case for T-dependent values, i.e: k(T) = k1 + k2*T), then you must call `set_k!` with all the matrices as input (`set_k!(model,k1,k2)`).
"""
set_k!(model::EoSModel, k) = throw(ArgumentError("$(typeof(model)) does not have support for setting k-values"))

"""
    set_l!(model,l)
    set_l!(model,li...)

Sets the model "l-values" binary interaction parameter to the input matrix `l`. If the input model requires multiple l-matrices (as is the case for T-dependent values, i.e: l(T) = l1 + l2*T), then you must call `set_l!` with all the matrices as input (`set_l!(model,l1,l2)`).
"""
set_l!(model::EoSModel, k) = throw(ArgumentError("$(typeof(model)) does not have support for setting l-values"))

"""
    IGFormReferenceState(components;H0 = nothing, S0 = nothing, userlocations = nothing, verbose = false,)

Returns a [`ReferenceState`](@ref) storing the ideal gas formation entropies and enthalpies, at 1 bar and 298.15 K
"""
function IGFormReferenceState(_components; userlocations = String[], H0 = nothing, S0 = nothing, verbose = false)
    components = format_components(_components)
    if H0 !== nothing && S0 !== nothing
        _H0 = convert(Vector{Float64}, H0)
        _S0 = convert(Vector{Float64}, S0)
    else
        params = getparams(components, ["properties/formation_ig.csv"]; userlocations = userlocations, verbose = verbose)
        _H0 = convert(Vector{Float64}, params["H0"].values)
        _S0 = convert(Vector{Float64}, params["S0"].values)
    end
    ref = ReferenceState(:ideal_gas, T0 = 298.15, P0 = 1e5, S0 = _S0, H0 = _H0, phase = :vapour)
    #initialize_reference_state!(components,ref)
    return ref
end

"""
    FixedEoSEval{X::Symbol}(f,data)

a closure-like object specialized for EoSModels. The `X` parameter is a symbol representing which are the variables:

## Examples

```
V = 0.04
T = 300.0
z = [0.2,0.8]
model = BasicIdeal()
p1 = FixedEoSEval{:V}(pressure,(model,T,z))
p1(V) #pressure depending only on volume

p2 = FixedEoSEval{:T}(pressure,(model,V,z))
p(T) #pressure depending only on temperature

p3 = FixedEoSEval{:VT}(pressure,(model,z))
p3(V,T) #2-variable dependence
p3((V,T)) #also a tuple or vector can be used

p4 = FixedEoSEval{:Z}(pressure,(model,V,T))
p4(z) #pressure depending only on composition
```
"""
struct FixedEoSEval{X, F, D}
    f::F
    data::D
end

StaticForwardDiffTags.deferred_valtype(f::FixedEoSEval{X, F, D}) where {X, F, D} = Base.promote_eltype(f.data...)
StaticForwardDiffTags.inner_function(f::FixedEoSEval{X, F, D}) where {X, F, D} = f.f

FixedEoSEval{X}(f::F, data::T) where {X, F, T} = FixedEoSEval{X, F, T}(f, data)

function (obj::FixedEoSEval{:V, F, D})(V) where {F, D}
    model, T, z = obj.data
    return obj.f(model, V, T, z)
end

function (obj::FixedEoSEval{:p, F, D})(p) where {F, D}
    model, T, z = obj.data
    return obj.f(model, p, T, z)
end

function (obj::FixedEoSEval{:rho, F, D})(rho) where {F, D}
    model, T, z = obj.data
    return obj.f(model, rho, T, z)
end

function (obj::FixedEoSEval{:T, F, D})(T) where {F, D}
    model, V, z = obj.data
    return obj.f(model, V, T, z)
end

function (obj::FixedEoSEval{:VT, F, D})(VT) where {F, D}
    V, T = VT
    model, z = obj.data
    return obj.f(model, V, T, z)
end

function (obj::FixedEoSEval{:rhoT, F, D})(VT) where {F, D}
    rho, T = VT
    model, z = obj.data
    return obj.f(model, rho, T, z)
end

(obj::FixedEoSEval{:VT, F, D})(V, T) where {F, D} = obj((V, T))
(obj::FixedEoSEval{:rhoT, F, D})(rho, T) where {F, D} = obj((rho, T))

function (obj::FixedEoSEval{:z, F, D})(z) where {F, D}
    model, V, T = obj.data
    return obj.f(model, V, T, z)
end

macro deferred_V(f, tag)
    quote
        WithContext(FixedEoSEval{:V}($f, (model, T, z)), ∂Tag{$tag}())
    end |> esc
end

macro deferred_T(f, tag)
    quote
        WithContext(FixedEoSEval{:T}($f, (model, V, z)), ∂Tag{$tag}())
    end |> esc
end

macro deferred_VT(f, tag)
    quote
        WithContext(FixedEoSEval{:VT}($f, (model, z)), ∂Tag{$tag}())
    end |> esc
end

macro deferred_Z(f, tag)
    quote
        WithContext(FixedEoSEval{:z}($f, (model, V, T)), ∂Tag{$tag}())
    end |> esc
end

#=1 variable support for Roots.jl=#

function roots_solve_ad(prob::Roots.ZeroProblem{F, X}, method, p::P; kwargs...) where {F, X, P}
    any(has_dual, p) && return Roots.solve(prob, method, p; kwargs...)
    λprob = Roots.ZeroProblem(prob.F, primalval(prob.x₀))
    λp = primalval(p)
    λx = Roots.solve(λprob, method, λp; kwargs...)
    f(_x, _p) = first(prob.F(_x, _p))
    if isnan(λx) # guard against NaN in input, do not need Dual types here?
        fx = f(λx, p)
        return λx*one(fx)
    end
    return ift(λx, f, p, λp)
end

function eigmin_residual(Z, H)
    n = size(H, 1)
    T = promote_type(eltype(Z), eltype(H))
    r = Vector{T}(undef, n+1)
    v = view(Z, 1:n)
    λ = Z[n + 1]
    rv = view(r, 1:n)
    rv .= v
    mul!(rv, H, v, one(T), -λ)        # rv = H*v - λ*v
    r[n + 1] = dot(v, v) - one(T)    # normalization
    return r
end

function eigmin_ad(H::HH) where HH
    n = size(H, 1)
    n == 1 && return H[1, 1]
    if !has_dual(H)
        return eigmin(Hermitian(H))
    end
    Hp = Solvers.primalval.(H)
    F  = eigen(Hermitian(Hp), 1:1)
    Zp = vcat(F.vectors[:, 1], F.values[1])
    Z  = ift(Zp, eigmin_residual, H, Hp)
    return Z[end]
end

struct ∂lnϕTag end
"""
    ∂lnϕCache{TAG,T,N}

Internal preallocated workspace for the functions that evaluate `lnϕ`/`lnγ` and their derivatives with ForwardDiff:
`lnϕ`, `lnf`, `∂lnϕ∂P`, `∂lnϕ∂T`, `∂lnϕ∂n∂P`, `∂lnϕ∂n∂P∂T`, and, for activity models, `lnγ`, `∂lnγ∂n`, `∂lnγ∂T`, `∂lnγ∂n∂T`.

Built with `∂lnϕ_cache(model, p, T, z, Val(B))`, with `nc = length(model)`:

  - `Val(false)`: `aux` has length `nc`. Enough for everything except the one-pass `T` derivatives.
  - `Val(true)`: `aux` has length `nc + 1`, the last entry being `T`. Allows one-pass Hessians over `(ρ, T)` / `(n, T)`.

`T` is `promote_eltype(model, p, T, z)`, and `TAG`/`N` are the ForwardDiff tag and chunk size of `hconfig`.

## Contract

Everything that a function returns when given a cache is a field of the cache (or a view of one), never a fresh allocation. Therefore:

 1. **Results are only valid until the next call that receives the same cache.** Any function taking the cache may overwrite any field, including fields it does not return (`aux`, `result`, `scratch`). Copy results you need to keep.
 2. **Never use the same result as an input of the next call that shares the cache.**
 3. **Fields can alias** (see below). Do not use `∂lnϕ∂T` as the output buffer when `lnϕ` must survive a `Val(false)` cache.
 4. `aux[nc+1]` (the `T` slot) is only meaningful if the function currently running has written it.

The cache is internal and these rules are not enforced.

## Fields

| field          | size        | role                                                                                                                                  |
|:-------------- |:----------- |:------------------------------------------------------------------------------------------------------------------------------------- |
| `result`       | `nc+B`      | `DiffResults` Hessian result for `aux`. Used for `gradient!`, `hessian!`, and (through a `MutableDiffResult` wrapper) `jacobian!`     |
| `aux`          | `nc+B`      | AD input. `aux[1:nc]` = densities `ρ` (EoS) or mole numbers `z` (activity), `aux[nc+1]` = `T` if `B`                                  |
| `lnϕ`          | `nc`        | `lnϕ`, `lnf` or `lnγ`                                                                                                                 |
| `∂lnϕ∂n`       | `nc×nc`     | `∂lnϕᵢ/∂nⱼ` (or `∂lnγᵢ/∂nⱼ`)                                                                                                          |
| `∂lnϕ∂P`       | `nc`        | `∂lnϕᵢ/∂P`                                                                                                                            |
| `scratch`      | `nc`        | scratch space. It is never returned except in cases where aliasing clashes may occur (see the Aliasing section)                       |
| `∂lnϕ∂T`       | `nc`        | `∂lnϕᵢ/∂T`. **Aliases `lnϕ` when `B == false`**                                                                                       |
| `hconfig`      |             | `ForwardDiff.HessianConfig`. Gradient and Jacobian configs are derived from it (`Solvers._GradientConfig`, `Solvers._JacobianConfig`) |
| `jcache`       | `nc+B`      | `y` buffer for the Jacobian of `lnγ_impl!`. A distinct vector if `has_lnγ_impl(model)`, otherwise **aliases `aux`**                   |
| `dlnγdT_cache` | `nc` or `0` | Dual buffer for `derivative!` of `lnγ_impl!` w.r.t. `T`. Empty if the model has no `lnγ_impl!`                                        |

## Aliasing

  - `∂lnϕ∂T === lnϕ` if `B == false`. Computing `∂lnϕ∂T` overwrites `lnϕ`, and this is why `∂lnϕ∂n∂P∂T` saves `lnϕ` in `scratch` when it takes the two-pass path.
  - `jcache === aux` if `!has_lnγ_impl(model)`. Used to detect a cache built for a different model (`∂lnγ∂T_mismatch_error`).
  - Functions that write a derivative into the cache and also need `lnγ` or `lnϕ` afterwards must use `scratch`, which never aliases anything.

In general, if you are using temperature derivatives, try to always allocate the extra space to avoid aliasing problems.

## Iteration and indexing

The struct can be destructured (`result, aux, lnϕ, ... = cache`) and indexed with integers in field order (`cache[3] === cache.lnϕ`). Prefer field access in new code, and use destructuring only to keep legacy code working.
The field order is part of the interface.
"""
struct ∂lnϕCache{TAG, T, N}
    result::DiffResults.MutableDiffResult{2, T, Tuple{Vector{T}, Matrix{T}}}
    aux::Vector{T}
    lnϕ::Vector{T}
    ∂lnϕ∂n::Matrix{T}
    ∂lnϕ∂P::Vector{T}
    scratch::Vector{T}
    ∂lnϕ∂T::Vector{T}
    hconfig::ForwardDiff.HessianConfig{TAG, T, N, Vector{ForwardDiff.Dual{TAG, ForwardDiff.Dual{TAG, T, N}, N}}, NTuple{2, Vector{ForwardDiff.Dual{TAG, T, N}}}}
    jcache::Vector{T}
    dlnγdT_cache::Vector{ForwardDiff.Dual{TAG, T, 1}}
end

function Base.show(io::IO, cache::∂lnϕCache)
    nc = length(cache.lnϕ)
    na = length(cache.aux)
    ∂T = na - nc == 1
    ∂γ∂T = !iszero(length(cache.dlnγdT_cache))
    print(io, typeof(cache))
    print(io, "(nc = ", nc)
    ∂T && print(io, ", ∂T = ", ∂T)
    ∂γ∂T && print(io, ", ∂γ∂T = ", ∂γ∂T)
    print(io, ")")
end

@inline _cache_tuple(c::∂lnϕCache) = (c.result, c.aux, c.lnϕ, c.∂lnϕ∂n, c.∂lnϕ∂P, c.scratch,
    c.∂lnϕ∂T, c.hconfig, c.jcache, c.dlnγdT_cache)
Base.length(::∂lnϕCache) = 10
Base.iterate(c::∂lnϕCache) = iterate(_cache_tuple(c))
Base.iterate(c::∂lnϕCache, state) = iterate(_cache_tuple(c), state)
Base.indexed_iterate(c::∂lnϕCache, i::Int, state = 1) = Base.indexed_iterate(_cache_tuple(c), i, state)
Base.getindex(c::∂lnϕCache, i::Int) = getfield(c, i)

#the tag of a HessianConfig, read from its type: a function barrier, since the config is not inferred
hessian_config_tag(::ForwardDiff.HessianConfig{TAG}) where TAG = TAG

function ∂lnϕ_cache(model::EoSModel, p, T, z, ::Val{B}) where B
    TT = Base.promote_eltype(model, p, T, z)
    nc = length(model)
    lnϕ = zeros(TT, nc)
    aux = zeros(TT, nc + B)
    ∂lnϕ∂n = lnϕ * transpose(lnϕ)
    result = DiffResults.HessianResult(aux)
    ∂lnϕ∂P = similar(lnϕ)
    scratch = similar(lnϕ)
    hconfig = ForwardDiff.HessianConfig(∂lnϕTag(), result, aux)
    ∂tag = hessian_config_tag(hconfig)
    if has_lnγ_impl(__γ_unwrap(model))
        jcache = similar(aux)
        dlnγdT_cache = Vector{ForwardDiff.Dual{∂tag, TT, 1}}(undef, nc)
    else
        jcache = aux
        dlnγdT_cache = Vector{ForwardDiff.Dual{∂tag, TT, 1}}(undef, 0)
    end
    if B
        ∂lnϕ∂T = similar(lnϕ)
    else
        ∂lnϕ∂T = lnϕ
    end
    return ∂lnϕCache(result, aux, lnϕ, ∂lnϕ∂n, ∂lnϕ∂P, scratch, ∂lnϕ∂T, hconfig, jcache, dlnγdT_cache)
end

"""
    PT_cache_model(model,pressure_cached::Val{P},temperature_cached::Val{T},p,T,z,equilibrium::Symbol) where {ConstantP,ConstantT}

given a model, determines if an adequate caching model is available.
a caching model holds the model plus any precalculated properties at a specified pressure and/or temperature.
Some models (like activity models), are cached into intermediate structures irrespective if a temperature or pressure is hold constant.
"""
function PT_cache_model(model, ::Val{ConstantP}, ::Val{ConstantT}, p, T, z, equilibrium::Symbol) where {ConstantP, ConstantT}
    return model
end

function __tpflash_cache_model(model, p, T, z, equilibrium)
    PT_cache_model(model, Val(true), Val(true), p, T, z, equilibrium)
end

#unit handling
include("XY_methods/units.jl")

#initial guesses for most methods
include("initial_guess.jl")

#differentials and properties in V-T base
include("differentials.jl")
include("VT.jl")

#base functions for isochoric base
include("isochoric.jl")

#properties in p-T base
include("pT.jl")

#property solvers
include("property_solvers/property_solvers.jl")

#gibbs models in p-T base
include("gibbs.jl")

#properties in other bases
include("XY_methods/VT.jl")
include("XY_methods/PS.jl")
include("XY_methods/TS.jl")
include("XY_methods/PH.jl")
include("XY_methods/QX.jl")

export get_k, set_k!
export get_l, set_l!

@public ThermodynamicMethod, properties
@public init_preferred_method
@public is_vapour, is_liquid, is_solid, is_unknown
@public is_lle, is_vle
@public VT0, PT0, PT, VT, PS, PH, VT, TS, QT, QP
@public @nan
