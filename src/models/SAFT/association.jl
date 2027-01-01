getsites(model::AssociationModel) = model.sites

function a_assoc(model::EoSModel, V, T, z, data = nothing)
    _0 = zero(V+T+first(z))
    nn = assoc_pair_length(model)
    iszero(nn) && return _0
    isone(nn) && return a_assoc_exact_1(model, V, T, z, data)
    #_X,_Δ = @f(X_and_Δ,data)
    #return @f(a_assoc_impl,_X,_Δ)
    _X = @f(X, data)
    return @f(a_assoc_impl, _X)
end

"""
    assoc_shape(model::EoSModel)::Compressed4DMatrix{Int64,UnitRange{Int64}}

Returns a `Clapeyron.Compressed4DMatrix` that has the same shape as the association sites used by the model.
By default, it has the same shape as `model.params.bondvol`.

## Example:

```julia-repl
julia> model = PCSAFT([\"water\"])
PCSAFT{BasicIdeal} with 1 component:
 "water"
Contains parameters: Mw, segment, sigma, epsilon, epsilon_assoc, bondvol

julia> Clapeyron.assoc_shape(model)
Clapeyron.Compressed4DMatrix{Int64, UnitRange{Int64}} with 1 entry:
 (1, 1) >=< (1, 2): 1 #component 1 at site 1 has association interaction with component 1 at site 2.
```
"""
assoc_shape(model::EoSModel) = assoc_shape(model.params.bondvol)
assoc_shape(param::AssocParam) = assoc_shape(param.values)
@inline function assoc_shape(mat::Compressed4DMatrix)
    l = length(mat.values)
    Compressed4DMatrix{Int64, UnitRange{Int64}}(1:l, mat.indices, mat.site_offsets)
end

@inline function assoc_similar(model::EoSModel, ::Type{𝕋}) where 𝕋
    assoc_similar(assoc_shape(model), 𝕋)
end

assoc_similar(model::EoSModel) = assoc_similar(model, eltype(model))

"""
    assoc_pair_length(model::EoSModel)

Indicates the number of pair combinations between the different sites in an association model.
By default uses `length(assoc_shape(model).values)`.

## Example:

```julia-repl
julia> model = PCSAFT([\"water\"])
PCSAFT{BasicIdeal} with 1 component:
 "water"
Contains parameters: Mw, segment, sigma, epsilon, epsilon_assoc, bondvol

julia> model.params.bondvol
AssocParam{Float64}["water"]) with 1 value:
("water", "e") >=< ("water", "H"): 0.034868

julia> Clapeyron.assoc_pair_length(model)
1
```
"""
@inline function assoc_pair_length(model::EoSModel)
    val = assoc_shape(model)
    return length(val.values)
end

"""
    assoc_options(model::EoSModel)

Returns association options used in the association solver.
"""
@inline function assoc_options(model::EoSModel)
    return model.assoc_options
end

"""
    assoc_strength(model::EoSModel,V,T,z,i,j,a,b,data = Clapeyron.data(Model,V,T,z))
    Δ(model::EoSModel,V,T,z,i,j,a,b,data = Clapeyron.data(Model,V,T,z))

Calculates the association strength between component `i` at site `a` and component `j` at site `b`.

Any precomputed values can be passed along by calling `Clapeyron.data`.

## Example

```julia-repl
julia> model = PCSAFT([\"water\"])
PCSAFT{BasicIdeal} with 1 component:
 "water"
Contains parameters: Mw, segment, sigma, epsilon, epsilon_assoc, bondvol

julia> model.params.bondvol.values
Clapeyron.Compressed4DMatrix{Float64, Vector{Float64}} with 1 entry:
 (1, 1) >=< (1, 2): 0.034868

julia> Clapeyron.assoc_strength(model, 2.5e-5, 298.15, [1.0], 1, 1, 1, 2) #you can also use Clapeyron.Δ
1.293144062056963e-26

#PCSAFT precomputed data: (d,ζ₀,ζ₁,ζ₂,ζ₃,m̄)

julia> _data = Clapeyron.data(model, 2.5e-5, 298.15, [1.0])
([2.991688553098391e-10], 1.3440137996322956e28, 4.020870699566213e18, 1.2029192845380957e9, 0.3598759853853927, 1.0656)

julia> Clapeyron.Δ(model, 2.5e-5, 298.15, [1.0], 1, 1, 1, 2, _data)
1.293144062056963e-26
```
"""
function Δ end
const assoc_strength = Δ

"""
    Δ(model::EoSModel, V, T, z)
    Δ(model::EoSModel, V, T, z,data)
    assoc_strength(model::EoSModel, V, T, z)
    assoc_strength(model::EoSModel, V, T, z,data)

Returns a list of all combinations of non-zero association strength, calculated at V,T,z conditions. Returns a `Clapeyron.Compressed4DMatrix`.
By default, it calls `assoc_similar(model,𝕋)` (where 𝕋 is the promoted type of all the arguments) and fills the list using `Δ(model,V,T,z,i,j,a,b,data)`.

## Example

```julia-repl
julia> model = PCSAFT([\"water\"])
PCSAFT{BasicIdeal} with 1 component:
 "water"
Contains parameters: Mw, segment, sigma, epsilon, epsilon_assoc, bondvol

julia> model.params.bondvol
AssocParam{Float64}["water"]) with 1 value:
("water", "e") >=< ("water", "H"): 0.034868

julia> Clapeyron.assoc_strength(model, 2.5e-5, 298.15, [1.0], 1, 1, 1, 2) #you can also use Clapeyron.Δ
1.293144062056963e-26

#PCSAFT precomputed data: (d,ζ₀,ζ₁,ζ₂,ζ₃,m̄)

julia> _data = Clapeyron.data(model, 2.5e-5, 298.15, [1.0])
([2.991688553098391e-10], 1.3440137996322956e28, 4.020870699566213e18, 1.2029192845380957e9, 0.3598759853853927, 1.0656)

julia> Clapeyron.Δ(model, 2.5e-5, 298.15, [1.0], 1, 1, 1, 2, _data)
1.293144062056963e-26
```
"""
function Δ(model::EoSModel, V, T, z)
    Δout = assoc_similar(model, typeof(V+T+first(z)))
    for (idx, (i, j), (a, b)) in indices(Δout)
        Δout[idx] = @f(Δ, i, j, a, b)
    end
    return Δout
end

function Δ(model::EoSModel, V, T, z, data)
    Δout = assoc_similar(model, @f(Base.promote_eltype))
    Δout.values .= false
    for (idx, (i, j), (a, b)) in indices(Δout)
        Δout[idx] = @f(Δ, i, j, a, b, data)
    end
    return Δout
end

#=
################################
Association Matrix construction
################################
=#

"""
    delta_assoc(model,V,T,z,data)

Equivalent to `Δ(model,V,T,z)`, but additionally, performs runtime mixing of `Δ[i,j][a,b]` values if specified via `assoc_options`.
"""
function delta_assoc(model, V, T, z, data::M) where M
    if data === nothing
        delta = Δ(model, V, T, z)
    else
        delta = Δ(model, V, T, z, data)
    end
    options = assoc_options(model)
    combining = options.combining
    if combining in (:elliott_runtime, :esd_runtime)
        elliott_runtime_mix!(delta)
    end
    return delta
end

function assoc_site_matrix(model, V, T, z, data = nothing, delta = @f(delta_assoc, data))
    options = assoc_options(model)
    return dense_assoc_site_matrix(model, V, T, z, data, delta)
end

#this fills the zeros of the Δ vector with the corresponding mixing values
function elliott_runtime_mix!(Δ)
    _Δ = Δ.values
    for (idx, (i, j), (a, b)) in indices(Δ)
        i == j && continue
        @inbounds begin
            Δijab = Δ[idx]
            !iszero(primalval(Δijab)) && continue
            i1 = validindex(Δ, (i, i, a, b))
            iszero(i1) && continue
            i2 = validindex(Δ, (j, j, a, b))
            iszero(i2) && continue
            Δia = Δ[i1]
            iszero(primalval(Δia)) && continue
            Δjb = Δ[i2]
            iszero(primalval(Δjb)) && continue
            Δ[idx] = sqrt(Δia*Δjb)
        end
    end
    return Δ
end

function dense_assoc_site_matrix(model, V, T, z, data = nothing, delta = @f(delta_assoc, data))
    sitesparam = getsites(model)
    p = sitesparam.n_sites.p          # start index of each component's sites
    n = sitesparam.n_sites.v          # flattened site multiplicities
    ρ = N_A / V
    TT = eltype(delta.values)
    total_sites = length(n)
    K = zeros(TT, total_sites, total_sites)
    # Loop over each stored Δ entry (i, j, a, b).
    # By construction, the stored orientation has i <= j (and for i==j, a <= b).
    for (idx, (i, j), (a, b)) in indices(delta)
        #sitesᵢ = 1:(p[i+1] - p[i])
        #sitesⱼ = 1:(p[j+1] - p[j])
        ia = p[i] + a - 1   # global index for site (i, a)
        jb = p[j] + b - 1   # global index for site (j, b)
        val = delta.values[idx]
        iszero(val) && continue

        if ia == jb
            # Self‑association: only one entry in K (the diagonal)
            K[ia, ia] = ρ * n[ia] * z[i] * val
        else
            # Two off‑diagonal entries, one for each direction.
            # Note: when i == j but a != b, both assignments use the same z but different site multiplicities.
            K[ia, jb] = ρ * n[jb] * z[j] * val
            K[jb, ia] = ρ * n[ia] * z[i] * val
        end
    end
    return K::Matrix{TT}
end

function X end
const assoc_fractions = X

"""
    assoc_fractions(model::EoSModel, V, T, z,data = nothing)

Returns the solution for the association site fractions. Used internally by all models that require association.
The result is of type `PackedVectorsOfVectors.PackedVectorOfVectors`, with `length = length(model)`, and `x[i][a]` representing the empty fraction of the site `a` at component `i`.

## Example:

```
julia> model = PCSAFT(["water","methanol","ethane"],assoc_options = AssocOptions(combining = :esd))
PCSAFT{BasicIdeal} with 3 components:
 "water"
 "methanol"
 "ethane"
Contains parameters: Mw, segment, sigma, epsilon, epsilon_assoc, bondvol

julia> x = Clapeyron.assoc_fractions(model,2.6e-5,300.15,[0.3,0.3,0.4]) #you can also use `Clapeyron.X`
3-element pack(::Vector{Vector{Float64}}):
 [0.041396427041509046, 0.041396427041509046]
 [0.018874664357682362, 0.018874664357682362]
 0-element view(::Vector{Float64}, 5:4) with eltype Float64
```
"""
function X(model::EoSModel, V, T, z, data = nothing)
    #we return X with derivative information
    nn = assoc_pair_length(model)
    isone(nn) && return X_exact1(model, V, T, z, data)
    X, Δ = X_and_Δ(model, V, T, z, data)
    return X
    #for some reason, this fails on infinite dilution derivatives
    #=
    if eltype(X.v) === eltype(Δ.values)
        return X
    end
    X̄ = X.v
    #K matrix with derivative information
    K = assoc_site_matrix(model,V,T,z,data,Δ)
    X̃ = similar(K,length(X̄))

    #=
    strategy to obtain general derivatives of nonbonded fractions with automatic differenciation:

    using Implicit AD, we can update X with a "perfect newton upgrade", with the derivative information added in the last update.
    it is equivalent to the method of Tan (2004), in the sense that we still need to solve a linear system of equations containing X.
    but this only requires to solve one linear system, as the derivatives are carried by the number type, instead of separated.

    =#
    mul!(X̃,K,X̄)
    K .*= -1
    for k in 1:size(K,1)
        K[k,k] -= (1 + X̃[k])/X̄[k]
    end
    X̃ .+= -1 ./ X̄ .+ 1

    F = Solvers.unsafe_LU!(K)
    ldiv!(F,X̃)
    X̃ .+= X̄
    return PackedVofV(X.p,X̃) =#
end

function X_and_Δ(model::EoSModel, V, T, z, data = nothing)
    nn = assoc_pair_length(model)
    isone(nn) && return X_and_Δ_exact1(model, V, T, z, data)
    options = assoc_options(model)::AssocOptions
    _Δ = delta_assoc(model, V, T, z, data)
    #K = assoc_site_matrix(model,primalval(V),T,primalval(z),data,primalval(_Δ))
    K = assoc_site_matrix(model, V, T, z, data, _Δ)
    sitesparam = getsites(model)
    idxs = sitesparam.n_sites.p
    compress = __maybe_compress(K)
    if compress
        J, J_to_K = compress_assoc_matrix(K)
        Ysol = assoc_matrix_solve(J, options)
        Xsol = Ysol[J_to_K]
    else
        Xsol = assoc_matrix_solve(K, options)
    end
    return PackedVofV(idxs, Xsol), _Δ
end

#=
################################
Initial points for association
And reduced dimension solvers
################################
=#
function assoc_matrix_x0!(K, X)
    #(A*x .* x) + x - 1 = 0
    init1, success1 = X_maybe_exact_pseudodiag!(K, X)
    init1 && (return X, success1)

    if size(K) == (2, 2) #&& all(!iszero,K)
        init2, success2 = X_exact2!(K, X)
        init2 && (return X, success2)
    end
    # The initial guess uses K * ones, i.e. the row sums of K.
    sum!(X, K)
    f(kx) = 2 / (1 + sqrt(1 + 4*kx))
    X .= f.(X)
    return X, false
end

function X_maybe_exact_pseudodiag!(K, X)
    #=
    solver for association matrices that only have one entry per row
    we try to solve for diagonal elements (including zeros)
    then we solve for cross terms (twice)
    if there are values not found after that, fill with ones.
    =#
    Kr = eachrow(K)

    for Kri in Kr
        if count(!iszero, Kri) > 1
            return false, false
        end
    end

    #step 0: on the output vector, mark the index of the corresponding assoc value:
    #X[i] = j
    #Xi = 1/(1 + K[i,j]*Xj)
    #sign is to differentiate between index (negative) and solution (positive)
    n = LinearAlgebra.checksquare(K)
    X .= -Inf
    for i in 1:n
        for j in 1:n
            if !iszero(K[j, i])
                X[j] = -i
            end
        end
    end

    #step1: solve self-associated sites
    n_solved = X_maybe_exact_pseudodiag_01!(K, X)
    n_solved == n && return (true, true)
    #step 2: solve site-pairs
    n_solved += X_maybe_exact_pseudodiag_2!(K, X)
    n_solved == n && return (true, true)
    n_solved += X_maybe_exact_pseudodiag_2!(K, X) #just to check
    if n_solved == n
        return true, true
    elseif n_solved == 0
        return false, false
    end

    #step 4: fill any non-solved entries with ones
    for i in 1:n
        if X[i] < 0
            X[i] = 1.0
        end
    end
    return true, false
end

function X_maybe_exact_pseudodiag_01!(K, X)
    #step1: solve self-associated sites
    n_solved = 0
    n = length(X)
    for i in 1:n
        if X[i] == -Inf #means no non-zero values were found in that specific row. X(k = 0.0) = 1.0
            X[i] = 1.0
            n_solved += 1
        elseif X[i] == -i
            k = K[i, i]
            X[i] = _X_exact1(k, k)[1]
            n_solved += 1
        end
    end
    return n_solved
end

function X_maybe_exact_pseudodiag_2!(K, X)
    n_solved = 0
    n = length(X)
    for i in 1:n
        xi = primalval(X[i])
        xi > 0 && continue
        !isinteger(xi) && continue
        j1 = -Int(round(xi))
        xj = X[j1]
        kj1 = K[i, j1]
        if xj > 0
            X[i] = 1/(1 + xj*kj1)
            n_solved += 1
        else
            if isinteger(primalval(xj))
                j2 = -Int(round(xj))
                if j2 == i
                    kj2 = K[j1, i]
                    A3, A2 = kj1, kj2
                    x1, x2 = _X_exact1(A3, A2)
                    X[j1] = x1
                    X[i] = x2
                    n_solved += 2
                end
            end
        end
    end
    return n_solved
end

function X_exact2_123!(K, X)
    A1, A3, A2, A4 = K
    invert = iszero(A4)
    if invert
        A1, A4 = A4, A1
        A3, A2 = A2, A3
    end
    _1 = one(eltype(K))
    _0 = zero(eltype(K))
    poly = (-_1, _1 + A3 - A2, A2 + A4, A2*A4)
    dpoly = (_1 + A3 - A2, 2*(A2 + A4), 3*A2*A4)
    xa = _0
    xb = _1
    xc = 0.5*_1
    for i in 1:100
        xold = xc
        xnew = xc - evalpoly(xc, poly)/evalpoly(xc, dpoly)
        if xnew < _0
            xc = 0.5*(xc)
        elseif xnew > _1
            xc = 0.5*(_1 + xc)
        else
            xc = xnew
        end
        abs(xc - xold) < 1e-12 && break
    end
    x2 = xc
    x1 = 1/(1 + A2*x2)
    if invert
        x1, x2 = x2, x1
    end
    X[1] = x1
    X[2] = x2
end

function X_exact2!(K, X)
    #=
    strategy: reformulate association problem as an hyperbola
    ((x2 - t2)/b2)^2 - ((x1 - t1)/b1)^2 = 1
    x2 - t2 = t2 + b2*cosh(t)
    x1 - t1 = t1 + b1*sinh(t)

    Then we solve in exp(t) coordinates
    =#
    A1, A3, A2, A4 = K
    if iszero(A1) && iszero(A4)
        x1, x2 = _X_exact1(A3, A2)
        X[1] = x1
        X[2] = x2
        return true, true
    end

    if iszero(A1) || iszero(A4)
        X_exact2_123!(K, X)
        return true, true
    end

    # If K is tiny (V → ∞) the hyperbola method suffers catastrophic cancellation:
    # t1, b1, t2, b2 ~ 1/K, but their combination must be O(1). Instead, do a
    # couple of successive substitution steps from X = 1 (contraction factor ≈ K).

    ε = 1e-12*one(eltype(X))
    if max(abs(A1), abs(A2), abs(A3), abs(A4)) < 1e-5
        _1 = one(eltype(K))
        X[1] = _1 / (_1 + A1 + A2)
        X[2] = _1 / (_1 + A3 + A4)
        for _ in 1:100
            x1, x2 = X[1], X[2]
            x1n = _1 / (_1 + A1*x1 + A2*x2)
            x2n = _1 / (_1 + A3*x1 + A4*x2)

            X[1] = x1n
            X[2] = x2n
            if max(abs(x1 - x1n), abs(x2 - x2n)) < ε
                break
            end
        end
        return true, true
    end

    a = -A3/A2
    w = 1 + a + 1/(4A4) + a/(4A1)

    invert = w < 0

    if invert
        #if the sign of w is negative, than means that x2 has the negative sign in the hyperbola instead of x1
        A1, A4 = A4, A1
        A3, A2 = A2, A3
        a = -A3/A2
        w = 1 + a + 1/(4A4) + a/(4A1)
    end

    b1 = sqrt(-w/(a*A1))
    b2 = sqrt(w/A4)
    t1 = -0.5/A1
    t2 = -0.5/A4
    ymin = -t1/b1
    y1 = ymin
    et = ymin + sqrt(ymin*ymin + 1)

    for i in 1:100
        x1i = t1 + b1*(et*et - 1)/(2et)
        x2i = t2 + b2*(et*et + 1)/(2et)
        y1_new = (1/(A1*x1i + A2*x2i + 1) - t1)/b1
        if y1_new < ymin
            y1_new = 0.5*ymin + 0.5*y1
        end
        y1 = y1_new
        et0 = et
        et = 0.8*(y1 + sqrt(y1*y1 + 1)) + 0.2*et0
        abs(et - et0) < ε && break
        isnan(et) && break
        et < 0 && break
    end

    if isnan(et) || et < 0
        return false, false
    end
    #sinhtt = (et*et - 1)/(2et)
    #coshtt = (et*et + 1)/(2et)
    x1 = t1 + b1*(et*et - 1)/(2et)
    x2 = t2 + b2*(et*et + 1)/(2et)
    if invert
        x2, x1 = x1, x2
    end
    X[1] = x1
    X[2] = x2
    return true, true
end

#=
############################
General association solver
############################
=#

function assoc_matrix_solve(K::AbstractMatrix{T}, options::AssocOptions = AssocOptions()) where T
    atol = options.atol
    rtol = options.rtol
    max_iters = options.max_iters
    α = options.dampingfactor
    implicit_ad = options.implicit_ad
    return assoc_matrix_solve(K, α, atol, rtol, max_iters, implicit_ad)
end

function assoc_matrix_solve(K::AbstractMatrix{T}, α, atol, rtol, max_iters, implicit_ad) where T
    n = LinearAlgebra.checksquare(K) #size
    #initialization procedure:
    X0 = Vector{T}(undef, n)
    X0, success = assoc_matrix_x0!(K, X0)
    success && return X0
    #static versions to improve speed, but they cost too much compilation time
    #length(X0) == 3 && return __assoc_matrix_solve_static(Val{3}(), K, X0, α, atol ,rtol, max_iters)
    #length(X0) == 4 && return __assoc_matrix_solve_static(Val{4}(), K, X0, α, atol ,rtol, max_iters)
    #length(X0) == 5 && return __assoc_matrix_solve_static(Val{5}(), K, X0, α, atol ,rtol, max_iters)

    if implicit_ad && T <: ForwardDiff.Dual
        K_primal = nested_pvalue(K) # solve on primalval

        Xsol, (H, piv) = assoc_matrix_solve_general(K_primal, nested_pvalue(X0), n, α, atol, rtol, max_iters) # return jac as well
        X0 .= Xsol # X0 isa a Dual of appropriate type, while Xsol is the primal solution. 
        return assoc_matrix_solve_ad(X0, K, Xsol, K_primal, (H, piv)) # implicit AD
    else
        #Propagate AD through solver
        Xsol = assoc_matrix_solve_general(K, X0, n, α, atol, rtol, max_iters)[1]
        return Xsol
    end
end

#this is for playing around and check results, not for direct use
#in particular, this does not support implicit ad
function assoc_matrix_solve(K, X0)
    n = LinearAlgebra.checksquare(K)
    assoc_matrix_solve_general(K, X0, n, 0.5, 1e-12, 1e-12, 1000)
end

function assoc_matrix_solve_general(K::AbstractMatrix{T}, X0, n, α, atol, rtol, max_iters) where T
    Xsol = Vector{T}(undef, n)
    Xsol .= X0
    #=
    function to solve
    find vector x that satisfies:
    F(X) = (A*x .* x) + x - 1 = 0
    solved by reformulating in succesive substitution:
    x .= 1 ./ (1 .+ A*x)

    notes about SS:

    we can formulate SS in various ways, as a map M(X) = X.

    - M(X) = 1 / 1 + KX (original)
    - M(X) = 2*X / (X + sqrt(X*X + 4*KX*X)) (at the solution, KX = K̂ .* X, then we use the approximation K̂ ≈ KX ./ X and solve for that. really fast when problem is diagonally dominant.)
    - M(X) = X - F(X) ./ G(X), G(X) = 2 .* KX .+ 1 (elementwise newton update)

    The original formula has some interesting properties:
    if we do a undamped update and start from a value M(0) > Xsol, then M(1) < M(3) < M(5) <... < M(N) <... < M(4) .. M(2) < M(0). This is known as an antitone map.
    In practical terms, if you do have additional vectors on where to store data, two undamped iterations define lower and upper bounds.

    # Damping

    for antitone maps, damping helps, as we can land in an intermediate value that is exactly the solution
    the optimal damping for the original SS map is 2/(1 - lmin + lmax) where l is abs.(eigvals(Diagonal(Xsol .* Xsol)*K))
    sadly, for obvious reasons, we don't have this value for each iteration, but we can use approximations.

    We use the blending of two approximations to get a "good" alpha estimate.
    It slightly underestimates the real optimum alpha value, but already helps a lot.
    This is known as adaptative damping.
    Approximations for the second form are also available (i have those),
    but the advantage of the adaptative damping used by the first form is that it only uses information about the current iterates.

    # Gauss-seidel on SS

    We can apply an staggered update when calculating K*X, but results are mixed.
    Ideally, you need to separate contributions into groups (like acceptor-donor groups, or graph-coloring the matrix K)

    # K-matrix and graph theory.

    We can view K as a weighed graph, where the weighted edges are the association strength between two nodes (sites)
    As a graph, we can do graph operations. One interesting operation is graph coloring.
    Some association solvers use the acceptor - donor framework. were, instead of weighted edges, the nodes themselves have weight, and the value of the edge is a function of the value at the nodes.
    if we have one set of sites that only interact with other set of sites, that is known as a bipartite graph. A bipartite graph has two colors. in the A-D framework, the colors are named acceptor and donor.
    K can have an arbitrary number of colors, but normally, 1, 2 or 3 colors is the usual.
    For bipartite matrices and staggered updates, ideally you only do an staggered update from an index of one color to the index of other color.

    # DK Matrix

    The K matrix is equal to ρ*Δ * Diagonal([n[i,a]*z[i] for (i,a) in site_indices(Δ)]) = Δ₀ * D.
    Δ₀ is a symmetric matrix, D is a diagonal matrix.
    if we multiply by D again:
    D * Δ₀ * D = D*K, we have what i call the DK matrix. we can store D̂ = 1 ./ diag(D) and DK instead of K.
    Some properties:
    - K*X = DK*X .* D̂ (the KX multiplication requires n2 multiplications. doing it with DK instead uses n2/2 + n multiplications instead.

    # Newton updates

    After a number of ss iterations are done, we use newton minimization.
    But you can't beat Newton on iterations. You can beat it in time if the problem is not too complex, but results are mixed.
    the code for the newton optimization is based on sgtpy: https://github.com/gustavochm/sgtpy/blob/336cb2a7581b22492914233e29062f5a364b47da/sgtpy/vrmie_pure/association_aux.py#L33-L57
    TODO: implement newton-krylov, to avoid allocating another matrix.

    some notes:
    - you can in fact work with a symmetric matrix, if you
    - the linear system is solved via LU decomposition, for that, we need to allocate one (1) Matrix{T} and one (1) Vector{Int}.
    - julia 1.10 does not have a way to make LU non-allocating, but the code is simple, so it was added as the function unsafe_LU! in the Solvers module.
    =#
    αx = α
    function f_ss!(out, in)
        mul!(out, K, in) #out stores KX
        #=
        #adaptative damping
        k1 = zero(eltype(out))
        k2 = zero(eltype(out))
        @inbounds for i in 1:length(in)
            xi,kxi = in[i],out[i]
            k1 = max(k1,xi/(1 - xi))
            k2 += xi*kxi
        end
        αx = 1 / (2 + k1) + 1 / (2 + k2) 
        #update iterate
        =#
        @inbounds for i in 1:length(in)
            kx = out[i]
            x = in[i]
            out[i] = αx/(1 + kx) + (1 - αx)*x
        end
        return out
    end

    #successive substitution. 50 iters
    it_ss = (5*length(Xsol))
    converged = false
    for i in 1:it_ss
        f_ss!(Xsol, X0)
        converged, finite = Solvers.convergence(Xsol, X0, atol, rtol)
        if converged
            finite || (Xsol .= NaN)
            return Xsol, (nothing, nothing)
        end
        X0 .= Xsol
        # @show Xsol
    end
    if converged
        !finite && (Xsol .= NaN)
        return Xsol, (nothing, nothing)
    end
    H = Matrix{T}(undef, n, n)
    H .= 0
    piv = zeros(Int, n)
    dX = copy(Xsol)
    KX = copy(Xsol)
    for i in (it_ss + 1):max_iters
        #@show Xsol
        KX = mul!(KX, K, Xsol)
        H .= -K
        for k in 1:size(H, 1)
            H[k, k] -= (1 + KX[k])/Xsol[k]
        end
        #F already contains H and the pivots, because we refreshed H, we need to refresh
        #the factorization too.
        F = Solvers.unsafe_LU!(H, piv)
        dX .= 1 ./ Xsol .- 1 .- KX #gradient
        ldiv!(F, dX) #we solve H/g, overwriting g
        X0 .= Xsol
        for k in 1:length(dX)
            Xk = Xsol[k]
            X0k = X0[k]
            dXk = dX[k]
            X0[k] = Xk
            X_newton = Xk - dXk
            if !(0 <= X_newton <= 1)
                Xsol[k] = 0.5*(Xk + X0k) #successive substitution step
            else
                Xsol[k] = X_newton #newton step
            end
        end
        # Xsol .-= dX
        converged, finite = Solvers.convergence(Xsol, X0, atol, rtol, false, Inf)
        #@show converged,finite
        if converged
            finite || (Xsol .= NaN)
            return Xsol, (H, piv)
        end
    end

    converged || (Xsol .= NaN)
    return Xsol, (H, piv)
end

function assoc_matrix_solve_ad(Xsol::AbstractVector{V2}, K::AbstractMatrix{V2}, Xsol_primal::AbstractVector{V1}, K_primal::AbstractMatrix{V1}, Jbuff_and_piv::Union{Tuple{Matrix{V1}, Vector{LinearAlgebra.BlasInt}}, Tuple{Nothing, Nothing}}) where {V1 <: Number, V2 <: ForwardDiff.Dual}
    f!(F, X, K) = begin
        KX = mul!(F, K, X)
        @. F = X * KX + X - 1
        F
    end# (1 + ∑_{jb} K⁽ⁱᵃʲᵇ⁾X⁽ⁱᵃʲᵇ⁾ )⁻¹ = Xⁱᵃ for all iₐ, but rearranged.
    # f wrt X has polynomial form, which is easier (and more efficient) to differentiate compared to 1 ./ X
    negJ = _compute_negJ_X_and_factor(_get_Jbuff_and_piv(Jbuff_and_piv, K_primal)..., K_primal, Xsol_primal)
    IFTObj = IFTDuals.IFTObject(IFTDuals.check_if_mixed_tag(V2), IFTDuals.IFTStruct(Xsol, similar(Xsol)), f!, negJ, IFTDuals.construct_BK_buff(Val(false), V2, negJ), Val(false)) # construct the IFTObject manually since we have efficient way to compute the jacobian.
    return IFTDuals.ift(IFTObj, K; args_needs_promotion = false) # implicit AD
end

_get_Jbuff_and_piv(::Tuple{Nothing, Nothing}, K::AbstractMatrix{V}) where V <: Number = (similar(K), Vector{LinearAlgebra.BlasInt}(undef, size(K, 1)))
_get_Jbuff_and_piv(Jbuff_and_piv::Tuple{Matrix{V}, Vector{LinearAlgebra.BlasInt}}, ::AbstractMatrix{V}) where V <: Number = Jbuff_and_piv
function _compute_negJ_X_and_factor(J::Matrix{V}, piv::Vector{LinearAlgebra.BlasInt}, K::AbstractMatrix{V}, X::AbstractVector{V}) where V <: Number
    # jacobian of f! is Diagonal(X) * K + Diagonal(X*K) + I, computed below and negated
    # neg jacobian is Diagonal(-X) * K + Diagonal((-X)*K) - I, so we negate X first instead of negating afterwards. 
    @. X = -X # computes negative jacobian
    mul!(J, Diagonal(X), K)
    @inbounds for i in eachindex(X)
        J[i, i] += dot(view(K, i, :), X) - 1
    end
    negJ = Solvers.unsafe_LU!(J, piv)
    return negJ
end

#=
################################
Association Matrix Compression
################################
=#
"""
    J,idx = compress_assoc_matrix(K)

Given a matrix generated by `Clapeyron.dense_assoc_site_matrix`, `Clapeyron.compress_assoc_matrix` will check if there is an equivalent, smaller matrix J, that solves the same association system.
Returns the modified matrix and a set of indices such as `assoc_matrix_solve(K) == assoc_matrix_solve(J)[idx]`.

The compression strategy works mainly with association systems with donor-aceptor pairs containing the same amount of sites.

If compression fails, it returns unmodified indices and the original matrix.
"""
function compress_assoc_matrix(K)
    n = LinearAlgebra.checksquare(K)
    idx = zeros(Int, n)
    idx .= 1:n
    n_unique = n

    #step 1: check which rows are the same if we translate the row by one and pad with zeros.
    for i in 1:n
        !iszero(K[i, 1]) && continue
        abs(idx[i]) != i && continue #already compressed
        Ki = @view K[i, 2:end]
        for j in (i + 1):n
            !iszero(K[j, end]) && continue
            Kj = @view K[j, 1:(end - 1)]
            if Ki == Kj
                n_unique -= 1
                idx[j] = -i
                idx[i] = -i
            end
        end
    end
    #failed to compress
    if n_unique == n
        return K, idx
    end

    can_compress = true
    #step 2: check consistency, if we remove n rows, there it at least n-1 (translated) cols of pure zeros:
    for i in 1:n
        abs(idx[i]) != i && continue #already compressed
        for ii in 2:n
            Kiii = K[i, ii]
            if iszero(Kiii)
                for j in (i + 1):n
                    if abs(idx[j]) == i
                        can_compress = iszero(K[j, ii - 1])
                    end
                    if !can_compress
                        idx .= 1:n
                        return K, idx
                    end
                end
            end
        end
    end

    #step 3: perform compression
    J = similar(K, (n_unique, n_unique))
    J .= 0

    ii = 0
    for i in 1:n
        idx_i = idx[i]
        if abs(idx_i) == i
            ii += 1
            if idx_i > 0 #unmodified row, skip zeros
                Ki = @view K[i, 1:end]
                jj = 0
                for j in 1:n
                    if abs(idx[j]) == j
                        jj += 1
                        J[ii, jj] = Ki[j]
                    end
                end
            else #repeated,compressed row
                Ki = @view K[i, 2:end]
                jj = 0
                for j in 1:(n - 1)
                    if abs(idx[j]) == j
                        jj += 1
                        J[ii, jj] = Ki[j]
                    end
                end
            end
        end
    end

    #step 4: generate output indices
    idx .= abs.(idx)
    i_unique = 0
    idx .*= -1
    for i in 1:n
        ix = idx[i]
        if ix < 0
            i_unique += 1
            idx[i] = i_unique
            for j in (i + 1):n
                if idx[j] == ix
                    idx[j] = i_unique
                end
            end
        end
    end
    return J, idx
end

function __maybe_compress(K)
    n = LinearAlgebra.checksquare(K)
    #step 1: check which rows are the same if we translate the row by one and pad with zeros.
    for i in 1:n
        !iszero(K[i, 1]) && continue
        Ki = @view K[i, 2:end]
        for j in (i + 1):n
            !iszero(K[j, end]) && continue
            Kj = @view K[j, 1:(end - 1)]
            if Ki == Kj
                return true
            end
        end
    end
    return false
end

#=
####################################################
Association implementations, once X is calculated
####################################################
=#

#exact calculation of site non-bonded fraction when there is only one site
function X_exact1(model, V, T, z, data = nothing)
    xia, xjb, ijab, Δijab = _X_exact1(model, V, T, z, data)
    p = assoc_shape(model)
    pack_X_exact1(xia, xjb, ijab, p.site_offsets)
end

function X_and_Δ_exact1(model, V, T, z, data = nothing)
    xia, xjb, ijab, Δijab = _X_exact1(model, V, T, z, data)
    Δout = assoc_similar(model, @f(Base.promote_eltype))
    XX = pack_X_exact1(xia, xjb, ijab, Δout.site_offsets)
    Δout.values[1] = Δijab
    return XX, Δout
end

@inline function _X_exact1(kia, kjb)
    _1 = one(kia)
    if kia == kjb
        x = 2/(_1 + sqrt(_1 + 4*kia))
        return x, x
    end
    _1 = one(kia)
    a = kia
    b = _1 - kia + kjb
    c = -_1
    denom = b + sqrt(b*b - 4*a*c)
    xia = -2*c/denom
    xk_ia = kia*xia
    xjb = (1 - xk_ia)/(1 - xk_ia*xk_ia)
    return xia, xjb
end

function _X_exact1(model, V, T, z, data = nothing)
    κ = assoc_shape(model)
    i, j, a, b = idx_to_ijab(κ, 1)
    if data === nothing
        _Δ = @f(Δ, i, j, a, b)
    else
        _Δ = @f(Δ, i, j, a, b, data)
    end
    _1 = one(eltype(_Δ))

    sites = getsites(model)
    site_offsets = sites.n_sites.p
    n = sites.n_sites.v
    @inbounds begin
        ia = site_offsets[i] + a - 1   # global index for site (i, a)
        jb = site_offsets[j] + b - 1   # global index for site (j, b)
        nia, njb = n[ia], n[jb]
        zi, zj = z[i], z[j]
        ρΔ = _Δ*N_A/V
        kia = ρΔ*nia*zi
        kjb = ρΔ*njb*zj
    end
    xia, xjb = _X_exact1(kia, kjb)
    return xia, xjb, (i, j, a, b), _Δ
end

function pack_X_exact1(xia, xjb, ijab, site_offsets)
    i, j, a, b = ijab
    ia = site_offsets[i] + a - 1   # global index for site (i, a)
    jb = site_offsets[j] + b - 1   # global index for site (j, b)
    n = site_offsets[end] - 1
    Xsol = fill(one(xia), n)
    Xsol[jb] = xjb
    Xsol[ia] = xia
    return PackedVofV(site_offsets, Xsol)
end

function a_assoc_impl(model::EoSModel, V, T, z, X, Δ)
    #=
    todo: fix mixed derivatives at infinite dilution
    =#
    #=
    Implementation notes

    We solve X in primal space so X does not carry derivative information.
    to reobtain the derivatives, we evaluate michelsen's Q function instead.

    there are two parts of this function: Q1 (carries derivative information via Δ) and
    Q2 (only affects the primal value of a_assoc, not the derivatives)

    this is not necessary to do in the exact solver, as we calculate X via elementary operations that
    propagate the derivatives.
    =#
    sites = getsites(model)
    n = sites.n_sites

    Q2 = zero(first(X.v)) |> primalval
    for i ∈ @comps
        ni = n[i]
        zi = z[i]
        iszero(length(ni)) && continue
        iszero(zi) && continue
        Xᵢ = X[i]
        resᵢₐ = zero(Q2)
        for (a, nᵢₐ) ∈ pairs(ni)
            Xᵢₐ = primalval(Xᵢ[a])
            resᵢₐ += nᵢₐ * (log(Xᵢₐ) + 1 - Xᵢₐ)
        end

        Q2 += resᵢₐ*z[i]
    end
    Q1 = zero(eltype(Δ.values))
    Vinv = 1/V
    if !iszero(Vinv)
        for (idx, (i, j), (a, b)) in indices(Δ)
            Xia, nia = primalval(X[i][a]), n[i][a]
            Xjb, njb = primalval(X[j][b]), n[j][b]
            zi, zj = z[i], z[j]
            if !iszero(zi) && !iszero(zj)
                Q1 -= z[i]*z[j]*nia*njb*Xia*Xjb*(Δ.values[idx]*N_A)
            end
        end
        Q1 = Q1*Vinv
    end
    Q = Q1 + Q2
    return Q/sum(z)
end

#=
this method is used when X does propagate derivative information.

electrolyte EoS normally use this as:
_X = @f(X)
a_assoc = @f(a_assoc_impl,X)
#do something else with _X

this was the default before.
=#
function a_assoc_impl(model::EoSModel, V, T, z, X)
    _0 = zero(first(X.v))
    sites = getsites(model)
    n = sites.n_sites
    res = _0
    for i ∈ @comps
        ni = n[i]
        zi = z[i]
        iszero(zi) && continue
        iszero(length(ni)) && continue

        Xᵢ = X[i]
        resᵢₐ = _0
        for (a, nᵢₐ) ∈ pairs(ni)
            Xᵢₐ = Xᵢ[a]
            resᵢₐ += nᵢₐ * (log(Xᵢₐ) - Xᵢₐ*0.5 + 0.5)
        end
        res += resᵢₐ*zi
    end
    return res/sum(z)
end

#exact calculation of a_assoc when there is only one site pair
#in this case the fraction of non-bonded sites is simply xia and xjb
#so whe don't need to allocate the X vector
function a_assoc_exact_1(model::EoSModel, V, T, z, data = nothing)
    xia, xjb, ijab, Δijab = _X_exact1(model, V, T, z, data)
    i, j, a, b = ijab
    _0 = zero(xia)
    sites = getsites(model)
    nn = sites.n_sites
    res = _0
    resᵢₐ = _0
    nia = nn[i][a]
    njb = nn[j][b]
    res = z[i]*nia*(log(xia) - xia*0.5 + 0.5)
    if (i != j) | (a != b) #we check if we have 2 sites or just 1
        res += z[j]*njb*(log(xjb) - xjb*0.5 + 0.5)
    end
    return res/sum(z)
end

"""
    @assoc_loop(Xold,Xnew,expr)

Solves an association problem, given an expression for the calculation of the fraction of non-bonded sites `X`.
The macro takes care of creating the appropriate shaped vectors, and passing the appropriate iteration parameters from `AssocOptions`.
Expects the following variable names in scope:

  - `model` : EoS Model used.
  - `V`,`T`,`z` : Total volume, Temperature, mol amounts.
    `Xold` and `Xnew` are Vectors of Vectors, that can be indexed by component and site (`X[i][a]`).

## Example

```julia
function X(model::DAPTModel, V, T, z)
    _1 = one(V+T+first(z))
    σ = model.params.sigma.values[1][1]
    θ_c = model.params.theta_c.values[1, 1][2, 1]
    κ = (1 - cos(θ_c*π/180))^2/4
    ε_as = model.params.epsilon_assoc.values[1, 1][2, 1]
    f = exp(ε_as/(T))-1
    ρ = N_A*∑(z)/V
    Irc = @f(I)
    Xsol = @association_loop X_old X_new for i ∈ @comps, a ∈ @sites(i)
        X4 = (1-X_old[i][a])^4
        c_A = 8*π*κ*σ^3*f*(ρ*X_old[i][a]*(Irc*(1-X4) + X4/(π*ρ*σ^3)) + 2*ρ*(X_old[i][a]^2)*((1 - X_old[i][a])^3)*(Irc - 1/(π*ρ*σ^3)))
        X_new[i][a] = 1/(1+c_A)
    end
    return Xsol
end
```
"""
macro assoc_loop(Xold::Symbol, Xnew::Symbol, expr)
    return quote
        __sites = Clapeyron.getsites(model)
        idxs = __sites.n_sites.p
        X0 = fill(one(Base.promote_eltype(model, V, T, z)), length(__sites.n_sites.v))

        function x_assoc_iter!(__X_new_i, __X_old_i)
            $Xold = Clapeyron.PackedVofV(idxs, __X_old_i)
            $Xnew = Clapeyron.PackedVofV(idxs, __X_new_i)
            $expr
            return __X_new_i
        end

        options = model.assoc_options
        atol = options.atol
        rtol = options.rtol
        max_iters = options.max_iters
        α = options.dampingfactor

        Xsol = Clapeyron.Solvers.fixpoint(x_assoc_iter!, X0, Clapeyron.Solvers.SSFixPoint(α), atol = atol, rtol = rtol, max_iters = max_iters)
        Xsol
    end |> esc
end

recombine_assoc!(model) = recombine_assoc!(model, model.params.sigma)

function recombine_assoc!(model, σ)
    iszero(assoc_pair_length(model)) && return model
    ε = model.params.epsilon_assoc
    κ = model.params.bondvol
    assoc_mix!(κ, ε, σ, assoc_options(model))
    return model
end

function assoc_matrix_solve_pure(K::AbstractMatrix{T}, idx, options) where T
    n = LinearAlgebra.checksquare(K) #size
    #initialization procedure:
    j = length(idx) - 1
    X = Vector{T}(undef, n)
    for i in 1:j
        v = idx[i]:(idx[i + 1] - 1)
        Xi = @view X[v]
        Ki = @view K[v, v]
        _, success = assoc_matrix_x0!(Ki, Xi)
        if !success
            res = assoc_matrix_solve(copy(Ki), options)
            Xi .= res
        end
    end
    return X
end

@public @assoc_loop
@public getsites, assoc_matrix_solve, assoc_site_matrix, Δ, assoc_strength, X
@public assoc_shape, assoc_pair_length, assoc_similar, assoc_options
@public assoc_fractions
