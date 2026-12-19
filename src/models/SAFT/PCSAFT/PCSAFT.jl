struct PCSAFTParam{T} <: ParametricEoSParam{T}
    Mw::SingleParam{T}
    segment::SingleParam{T}
    sigma::PairParam{T}
    epsilon::PairParam{T}
    epsilon_assoc::AssocParam{T}
    bondvol::AssocParam{T}
end

function PCSAFTParam(Mw, segment, sigma, epsilon, epsilon_assoc, bondvol)
    return build_parametric_param(PCSAFTParam, Mw, segment, sigma, epsilon, epsilon_assoc, bondvol)
end

abstract type PCSAFTModel <: SAFTModel end
@newmodel PCSAFT PCSAFTModel PCSAFTParam{T}
default_references(::Type{PCSAFT}) = ["10.1021/ie0003887", "10.1021/ie010954d"]
default_locations(::Type{PCSAFT}) = ["SAFT/PCSAFT", "properties/molarmass.csv"]

function transform_params(::Type{PCSAFT}, params)
    sigma = params["sigma"]
    sigma.values .*= 1E-10
    return saft_lorentz_berthelot(params)
end

function x0_volume_liquid(model::PCSAFTModel, p, T, z)
    lb_v = lb_volume(model, T, z)
    Ts = T_scale(model, z)
    if T > 0.9Ts
        return 1.25*lb_v
    else
        return x0_volume_liquid_lowT(model, p, T, z)
    end
end

function get_k(model::PCSAFTModel)
    has_groups(model) && return nothing
    return get_k_geomean(model.params.epsilon)
end

function get_l(model::PCSAFTModel)
    has_groups(model) && return nothing
    return get_k_mean(model.params.sigma)
end

function set_k!(model::PCSAFTModel, k)
    has_groups(model) && return nothing
    return recombine_saft!(model, k, nothing)
end

function set_l!(model::PCSAFTModel, l)
    has_groups(model) && return nothing
    return recombine_saft!(model, nothing, l)
end

"""
    PCSAFTModel <: SAFTModel

    PCSAFT(components;
    idealmodel = BasicIdeal,
    userlocations = String[],
    ideal_userlocations = String[],
    reference_state = nothing,
    verbose = false,
    assoc_options = AssocOptions())

## Input parameters

  - `Mw`: Single Parameter (`Float64`) - Molecular Weight `[g·mol⁻¹]`
  - `segment`: Single Parameter (`Float64`) - Number of segments (no units)
  - `sigma`: Single Parameter (`Float64`) - Segment Diameter `[Å]`
  - `epsilon`: Single Parameter (`Float64`) - Reduced dispersion energy `[K]`
  - `k`: Pair Parameter (`Float64`) (optional) - Binary Interaction Parameter (no units)
  - `epsilon_assoc`: Association Parameter (`Float64`) - Reduced association energy `[K]`
  - `bondvol`: Association Parameter (`Float64`) - Association Volume `[m³]`

## Model Parameters

  - `Mw`: Single Parameter (`Float64`) - Molecular Weight `[g·mol⁻¹]`
  - `segment`: Single Parameter (`Float64`) - Number of segments (no units)
  - `sigma`: Pair Parameter (`Float64`) - Mixed segment Diameter `[m]`
  - `epsilon`: Pair Parameter (`Float64`) - Mixed reduced dispersion energy`[K]`
  - `epsilon_assoc`: Association Parameter (`Float64`) - Reduced association energy `[K]`
  - `bondvol`: Association Parameter (`Float64`) - Association Volume `[m³]`

## Input models

  - `idealmodel`: Ideal Model

## Description

Perturbed-Chain SAFT (PC-SAFT)

## References

 1. Gross, J., & Sadowski, G. (2001). Perturbed-chain SAFT: An equation of state based on a perturbation theory for chain molecules. Industrial & Engineering Chemistry Research, 40(4), 1244–1260. [doi:10.1021/ie0003887](https://doi.org/10.1021/ie0003887)
 2. Gross, J., & Sadowski, G. (2002). Application of the perturbed-chain SAFT equation of state to associating systems. Industrial & Engineering Chemistry Research, 41(22), 5510–5515. [doi:10.1021/ie010954d](https://doi.org/10.1021/ie010954d)
"""
PCSAFT

export PCSAFT

recombine_impl!(model::PCSAFTModel) = recombine_saft!(model)

function a_res(model::PCSAFTModel, V, T, z, _data = @f(data))
    return @f(a_hc, _data) + @f(a_disp, _data) + @f(a_assoc, _data)
end

function data(model::PCSAFTModel, V, T, z)
    _d = @f(d)
    ζ0, ζ1, ζ2, ζ3 = @f(ζ0123, _d)
    m = model.params.segment.values
    m̄ = dot(z, m)/sum(z)
    return (_d, ζ0, ζ1, ζ2, ζ3, m̄)
end

#unpacks packing_fraction from data
function packing_fraction(model::PCSAFTModel, _data)
    _, _, _, _, η, _ = _data
    return η
end

function a_hc(model::PCSAFTModel, V, T, z, _data = @f(data))
    dii, ζ0, ζ1, ζ2, ζ3, m̄ = _data
    m = model.params.segment.values
    Σz = sum(z)
    c1 = 1/(1-ζ3)
    c2 = 3ζ2/(1-ζ3)^2
    c3 = 2ζ2^2/(1-ζ3)^3
    if !iszero(ζ3)
        a_hs = bmcs_hs(ζ0, ζ1, ζ2, ζ3)
    else
        a_hs = @f(bmcs_hs_zero_v, dii)
    end
    res = zero(a_hs)
    for i ∈ @comps
        dᵢ = dii[i]
        di, dj = dᵢ, dᵢ
        g_hsᵢᵢ = c1 + di*dj/(di+dj)*c2 + (di*dj/(di+dj))^2*c3
        res += z[i]*(m[i]-1)*log(g_hsᵢᵢ)
    end
    #return  m̄*@f(a_hs) - ∑(z[i]*(m[i]-1)*log(@f(g_hs,i,i)) for i ∈ @comps)/Σz
    return m̄*a_hs - res/Σz
end

function a_disp(model::PCSAFTModel, V, T, z, _data = @f(data))
    di, ζ0, ζ1, ζ2, ζ3, m̄ = _data
    Σz = sum(z)
    m2ϵσ3₁, m2ϵσ3₂ = @f(m2ϵσ3)
    πNAρ = π*N_A*Σz/V
    return -2*πNAρ*@f(I, 1, _data)*m2ϵσ3₁ - m̄*πNAρ*@f(C1, _data)*@f(I, 2, _data)*m2ϵσ3₂
end

d(model::PCSAFTModel, V, T, z) = ck_diameter(model, T, z)

#defined in SAFT/equations.jl
#=
function ζ(model::PCSAFTModel, V, T, z, n, _d = @f(d))
    m = model.params.segment.values
    res = zero(V+T+first(z)+one(eltype(model)))
    for i ∈ @comps
        dᵢ = _d[i]
        res += z[i]*m[i]*dᵢ^n
    end
    res *= N_A*π/6/V
    return res
end =#

function g_hs(model::PCSAFTModel, V, T, z, i, j, _data = @f(data))
    _d, ζ0, ζ1, ζ2, ζ3, _ = _data
    return g_hs_ij(_d, ζ2, ζ3, i, j)
end

function a_hs(model::PCSAFTModel, V, T, z, _data = @f(data))
    _, ζ0, ζ1, ζ2, ζ3, _ = _data
    return bmcs_hs(ζ0, ζ1, ζ2, ζ3)
end

function C1(model::PCSAFTModel, V, T, z, _data = @f(data))
    _, _, _, _, η, m̄ = _data
    return C1(model, V, T, z, η, m̄)
end

function C1(model::PCSAFTModel, V, T, z, η, m̄)
    return (1 + m̄*(8η-2η^2)/(1-η)^4 + (1-m̄)*evalpoly(η, (0, 20, -27, 12, -2))/((1-η)*(2-η))^2)^-1
end

function m2ϵσ3(model::PCSAFTModel, V, T, z)
    m = model.params.segment.values
    σ = model.params.sigma.values
    ϵ = model.params.epsilon.values
    m2ϵσ3₂ = zero(T+first(z)+one(eltype(model)))
    m2ϵσ3₁ = m2ϵσ3₂
    @inbounds for i ∈ @comps
        for j ∈ @comps
            constant = z[i] * z[j] * m[i] * m[j] * σ[i, j]^3
            exp1 = (ϵ[i, j]/T)
            exp2 = exp1*exp1
            m2ϵσ3₁ += constant*exp1
            m2ϵσ3₂ += constant*exp2
        end
    end
    Σz = sum(z)
    k = (1/Σz)^2
    return k*m2ϵσ3₁, k*m2ϵσ3₂
    #return ∑(z[i]*z[j]*m[i]*m[j] * (ϵ[i,j]*(1)/T)^n * σ[i,j]^3 for i ∈ @comps, j ∈ @comps)/(sum(z)^2)
end

function I(model::PCSAFTModel, V, T, z, n, _data = @f(data))
    _, _, _, _, η, m̄ = _data
    if n == 1
        corr = PCSAFTconsts.corr1
    elseif n == 2
        corr = PCSAFTconsts.corr2
    end
    res = zero(η)
    m̄1 = (m̄-1)/m̄
    m̄2 = (m̄-1)/m̄*(m̄-2)/m̄
    ηi = one(η)
    @inbounds for i ∈ 1:length(corr)
        corr1, corr2, corr3 = corr[i]
        ki = corr1 + m̄1*corr2 + m̄2*corr3
        res += ki*ηi
        ηi *= η
    end
    return res
end

function Δ(model::PCSAFTModel, V, T, z, i, j, a, b, _data = @f(data))
    _0 = zero(V+T+first(z)+one(eltype(model)))
    ϵ_assoc = model.params.epsilon_assoc.values
    κ = model.params.bondvol.values
    κijab = κ[i, j][a, b]
    iszero(κijab) && return _0
    σ = model.params.sigma.values
    gij = @f(g_hs, i, j, _data)
    res = gij*σ[i, j]^3*(expm1(ϵ_assoc[i, j][a, b]/T))*κijab
    return res
end

const PCSAFTconsts = (
    corr1 =
    SA[(0.9105631445, -0.3084016918, -0.0906148351),
        (0.6361281449, 0.1860531159, 0.4527842806),
        (2.6861347891, -2.5030047259, 0.5962700728),
        (-26.547362491, 21.419793629, -1.7241829131),
        (97.759208784, -65.255885330, -4.1302112531),
        (-159.59154087, 83.318680481, 13.776631870),
        (91.297774084, -33.746922930, -8.6728470368)],
    corr2 =
    SA[(0.7240946941, -0.5755498075, 0.0976883116),
        (2.2382791861, 0.6995095521, -0.2557574982),
        (-4.0025849485, 3.8925673390, -9.1558561530),
        (-21.003576815, -17.215471648, 20.642075974),
        (26.855641363, 192.67226447, -38.804430052),
        (206.55133841, -161.82646165, 93.626774077),
        (-355.60235612, -165.20769346, -29.666905585)],
)

#=
Specific PCSAFT optimizations
This code is not generic, in the sense that is only used by PCSAFT and not any model <:PCSAFTModel
but, because it is one of the more commonly used EoS,
It can have some specific optimizations to make it faster.
=#

#Optimized Δ for PCSAFT

function Δ(model::PCSAFT, V, T, z, _data = @f(data))
    ϵ_assoc = model.params.epsilon_assoc.values
    κ = model.params.bondvol.values
    σ = model.params.sigma.values
    Δout = assoc_similar(κ, typeof(V+T+first(z)+one(eltype(model))))
    Δout.values .= false  #fill with zeros, maybe it is not necessary?
    for (idx, (i, j), (a, b)) in indices(Δout)
        κijab = κ[idx]
        if κijab != 0
            gij = @f(g_hs, i, j, _data)
            Δout[idx] = gij*σ[i, j]^3*(expm1(ϵ_assoc[i, j][a, b]/T))*κijab
        end
    end
    return Δout
end

const PCSAFT_superanc_Tc = Solvers.ChebyshevRange(
    (0.0011111111111111111, 0.0020865885416666667, 0.003062065972222222, 0.005013020833333333, 0.008914930555555554, 0.016718749999999998, 0.032326388888888884, 0.06354166666666666, 0.1259722222222222, 0.2508333333333333, 0.5005555555555555, 1.0),
    ([4.894943841893271, -0.061414118078088, 0.0029312099128608327, -0.00023157770493831276, 2.2656238341522972e-5, -2.4797317632052618e-6, 2.906772573196825e-7, -3.569071260756118e-8, 4.531361341708617e-9, -5.900425148475108e-10, 7.836731263921592e-11, -1.0579204179350654e-11, 1.4426237981979284e-12, -1.9700907571973403e-13, 3.269606807521086e-14, -4.551914400963142e-15, 1.2212453270876722e-15],
        [4.789570433451984, -0.04521597432691632, 0.0013911720291883145, -6.784920211722056e-5, 4.0685670529838625e-6, -2.727763512289094e-7, 1.9577330034881157e-8, -1.4714115481595513e-9, 1.1433476387878727e-10, -9.112099963459741e-12, 7.37854222165879e-13, -6.467049118441537e-14, 3.164135620181696e-15, 1.3877787807814457e-15, 2.6645352591003757e-15, 4.996003610813204e-16, 1.5543122344752192e-15],
        [4.675342719602455, -0.06734336657067244, 0.002802964762780913, -0.00017758272758910953, 1.3665960445941039e-5, -1.1763637421946527e-6, 1.0835718183832554e-7, -1.04491971186782e-8, 1.0416839058002836e-9, -1.0648898429721498e-10, 1.1099066110631384e-11, -1.1781686737322161e-12, 1.2601031329495527e-13, -1.354472090042691e-14, 6.439293542825908e-15, 6.106226635438361e-16, 3.3306690738754696e-16],
        [4.5134307579720385, -0.09201879136544208, 0.004785600077686469, -0.0003657293042620413, 3.275821966880477e-5, -3.2877167107092653e-6, 3.537998521374597e-7, -3.9805628071487575e-8, 4.627419503133723e-9, -5.516500034552507e-10, 6.706363242514612e-11, -8.2840956316943e-12, 1.0347833701018772e-12, -1.262323578998803e-13, 2.098321516541546e-14, -4.718447854656915e-15, 2.220446049250313e-16],
        [4.30144871937215, -0.11677540388236579, 0.00693205453303164, -0.0006345221971629234, 6.324157882336978e-5, -6.781459132132461e-6, 7.906231318521861e-7, -9.798029110275053e-8, 1.2512767488814802e-8, -1.625303114316523e-9, 2.1494422908219235e-10, -2.8968938359241747e-11, 3.960276551140396e-12, -5.466183061741958e-13, 8.137934770502397e-14, -1.0880185641326534e-14, 1.2212453270876722e-15],
        [4.037122135436984, -0.14458733691110665, 0.008330940314940583, -0.0008690263464276593, 0.00010409441576858525, -1.2719663078808452e-5, 1.544002894759977e-6, -1.875100913983907e-7, 2.3428759210464278e-8, -3.112453794695824e-9, 4.4434106394319883e-10, -6.651773576393794e-11, 1.0024148178189307e-11, -1.4719336860480325e-12, 2.1305179842556754e-13, -2.853273173286652e-14, 4.135580766728708e-15],
        [3.703632274585587, -0.18564312507222375, 0.009746440633078668, -0.0009333481775392893, 0.00011576353507292136, -1.5860832820513426e-5, 2.2664989821341575e-6, -3.2914384376359074e-7, 4.789286131567927e-8, -6.921863276998508e-9, 9.879744800045387e-10, -1.3875400828311513e-10, 1.9142049056952715e-11, -2.5945634529733752e-12, 3.5071945347908695e-13, -4.8155923693116165e-14, 7.244205235679146e-15],
        [3.2706320452165243, -0.2418145667254913, 0.013212269572068808, -0.00110319491881955, 0.00012344702006883423, -1.5978294960694583e-5, 2.235814352991028e-6, -3.2776334610296054e-7, 4.950028803518691e-8, -7.624680664619632e-9, 1.190097548287028e-9, -1.8739321205885062e-10, 2.966976664353638e-11, -4.711758760933549e-12, 7.516487432468466e-13, -1.224853551917704e-13, 1.8887669206435476e-14],
        [2.721515345853444, -0.29796797910411865, 0.019790742221880542, -0.001579356324087039, 0.0001604905860330963, -1.9142236738850515e-5, 2.508141750623416e-6, -3.4890780481466876e-7, 5.054914753443995e-8, -7.539067092832141e-9, 1.1489775242345956e-9, -1.7803578056252434e-10, 2.7946200908957053e-11, -4.4317882696987e-12, 7.126799150825036e-13, -1.1735057370287905e-13, 1.8721135752741702e-14],
        [2.0920737600367105, -0.3180117677870571, 0.028990605954665488, -0.0025462676578485444, 0.0002480629922415323, -2.782625141103945e-5, 3.4804497348051022e-6, -4.590467368170703e-7, 6.33703608476921e-8, -9.109523219086313e-9, 1.3419102218303891e-9, -2.0103863018761103e-10, 3.064642983829913e-11, -4.7391535140661745e-12, 7.42794714625461e-13, -1.1982081993267002e-13, 1.8707257964933888e-14],
        [1.5022737256028733, -0.25870403584433677, 0.03549629501275217, -0.0037381759400543363, 0.0004637685560937993, -4.7597500903981405e-5, 5.302347154026443e-6, -6.345214124264809e-7, 9.096752023873833e-8, -1.518824753465875e-8, 2.2944937061453174e-9, -3.050767832801782e-10, 3.281372396024551e-11, -3.810729509723387e-12, 7.69495578367696e-13, -2.01200167637694e-13, 4.011374565848769e-14]),
)

const PCSAFT_superanc_rhoc = Solvers.ChebyshevRange(
    (0.0011111111111111111, 0.0020865885416666667, 0.003062065972222222, 0.005013020833333333, 0.008914930555555554, 0.016718749999999998, 0.032326388888888884, 0.06354166666666666, 0.1259722222222222, 0.2508333333333333, 0.5005555555555555, 0.7502777777777778, 1.0),
    ([4.467837152487742e-5, 2.0617304305506926e-5, 8.957569408147874e-7, -1.6887911444425356e-8, 1.0378440380742656e-9, -8.210171202604276e-11, 7.477952154941802e-12, -7.511065686804957e-13, 8.066643416639616e-14, -9.099832500481138e-15, 1.0661360185117543e-15, -1.2913123160010215e-16, 1.461724757076746e-17, -2.355175109840582e-18, 5.675120746603812e-19, 1.545835128739098e-20, -6.151576779434356e-20],
        [9.258043520378571e-5, 2.717123530145007e-5, 7.582000988056816e-7, -7.795257626126123e-9, 2.9635623487856935e-10, -1.4903665735242083e-11, 8.281930701878478e-13, -5.0975532050133963e-14, 3.356041945810472e-15, -2.315127392094399e-16, 1.485526382894592e-17, -2.4487722505121823e-18, -1.5839516113655416e-19, -1.7381116077658243e-18, -3.1255515753683683e-19, 4.861969117239684e-19, 3.8878812278972386e-19],
        [0.00018898829919025857, 7.116378939450092e-5, 2.644966852085815e-6, -3.1400150189385706e-8, 1.3714465452932054e-9, -1.0157884305847113e-10, 7.145430545978115e-12, -5.585093798982912e-13, 4.735453057512582e-14, -4.197221048366298e-15, 3.860742292267211e-16, -3.631653761352813e-17, 1.559387655895167e-18, 6.818615225397118e-19, 1.7381116077658243e-18, -8.470329472543003e-22, -3.5575383784680614e-19],
        [0.00045384850546883326, 0.00020019877458112923, 8.968373091403915e-6, -1.4607247435707697e-7, 2.25055900263414e-9, -4.5383435115219106e-10, 4.6984131761237686e-11, -3.571798093431793e-12, 3.4014544314313853e-13, -3.738157312448316e-14, 4.017439999377467e-15, -4.350090166554965e-16, 4.99512269654806e-17, -4.706115054944893e-18, 2.7985968577282083e-18, -3.696451781817767e-18, 5.675120746603812e-19],
        [0.0012185463370082744, 0.0005824899384408092, 2.56875637019327e-5, -1.1204693460926469e-6, 9.825141378739697e-9, 2.906694097437948e-9, 1.9382342444625254e-11, -4.7108104790887905e-11, 4.531086572297834e-12, -3.604666614026933e-14, -1.3429524419600325e-14, -2.655333093161405e-15, 7.305354238207329e-16, -7.119142515082943e-17, 1.117405864017873e-17, 6.383240290508407e-18, 7.216720710606639e-19],
        [0.003350176030979578, 0.0015745125393164926, 4.577050340617135e-5, -3.785519938482668e-6, 3.6813670486398893e-7, -2.8549563936452658e-8, 3.560600740165837e-10, 3.895857830809495e-10, -8.156336448795522e-11, 8.21640364523802e-12, 1.4111963279796885e-13, -2.295600910967935e-13, 4.774379134230011e-14, -5.017809627007319e-15, -7.009367045118786e-17, 1.4409046872332354e-16, -2.051852611428817e-17],
        [0.008683373121207011, 0.0037910202840564303, 6.872408456465315e-5, -5.3168471817415354e-6, 5.381115701420824e-7, -7.009318226140412e-8, 1.0112784294539524e-8, -1.4854790063496305e-9, 2.1063069490607697e-10, -2.7430304121861537e-11, 3.012010508628843e-12, -2.0520949306143677e-13, -1.7878710664720465e-14, 1.129895873044906e-14, -3.0599980015144634e-15, 6.427692579580313e-16, -9.719872476332547e-17],
        [0.020976726560264444, 0.008547223763133893, 9.793542250812934e-5, -9.919024978551831e-6, 8.226277928354443e-7, -8.555898005336258e-8, 1.0399212868324008e-8, -1.4021856849450245e-9, 2.041876955060154e-10, -3.1383940910477415e-11, 5.001339294964657e-12, -8.150098434675512e-13, 1.3434652695876181e-13, -2.2212375168362275e-14, 3.693876801658114e-15, -5.972869768222644e-16, 1.0039712117215771e-16],
        [0.04763880294770753, 0.018084790925520056, 3.634278228606988e-5, -2.0328696032335296e-5, 1.8467354017880858e-6, -1.6111739018962422e-7, 1.8989985340733123e-8, -2.284147409192458e-9, 2.9074846458372605e-10, -3.926606088888729e-11, 5.494376004513968e-12, -7.942064974425511e-13, 1.1808956590364517e-13, -1.8004261276294287e-14, 2.8729189166520896e-15, -4.796510411075872e-16, 9.562663161322149e-17],
        [0.10087283383416214, 0.034770527774040036, -0.000361257003598626, 8.657761464562e-6, 8.475833073220626e-6, -4.383332599050896e-7, -1.0167943535754898e-9, -4.889951559124139e-9, 1.1338720093054255e-9, -6.480622809224013e-11, 4.156923069653651e-12, -1.9104032591976683e-12, 2.9519008765133137e-13, -2.1566949615081654e-14, 3.58567342484406e-15, -8.396061623727746e-16, 1.0234868508263162e-16],
        [0.16901693024827627, 0.033899156081532905, 0.0002527943758859723, 7.23577157506726e-5, 4.0524055505003487e-7, -1.454314581990357e-7, 3.2813926525640524e-8, -9.584278752583497e-10, -2.1408298224445677e-10, 2.7121053666756545e-11, 2.682541688781015e-13, -3.848015656116033e-13, 3.172462292866385e-14, 2.131975151975496e-15, -4.3194614551822497e-16, 1.214306433183765e-16, -8.673617379884035e-19],
        [0.2416521627682811, 0.03949247087569383, 0.001164215267356961, 8.422324036485782e-5, 2.0030723720584204e-6, 1.5348917802547601e-7, -4.622623299768702e-9, -1.0549805577741989e-9, -4.622816365817961e-11, -1.0399734892696522e-11, -3.118668517876344e-13, -7.639722188201858e-15, -1.7399276464047375e-15, 4.145989107584569e-16, 2.220446049250313e-16, -8.153200337090993e-17, -3.729655473350135e-17]),
)

#stub. the full version is defined in pharmaPCSAFT
Δsigma(model, T, i) = zero(Base.promote_eltype(model, T))

function SuperAncillaries.data(model::PCSAFT, ::typeof(crit_pure))
    superanc_data = PCSAFT_superanc_Tc, PCSAFT_superanc_rhoc
    m = model.params.segment.values[1]
    valid = isone(length(model)) && iszero(length(model.params.epsilon_assoc.values.values)) && 1.0 <= m <= 64.0
    return superanc_data, valid
end

SuperAncillaries.crit_pure(model::PCSAFT, data) = pcsaft_superanc_crit_pure(model, data)
SuperAncillaries.critical_density(model::PCSAFT, data) = pcsaft_superanc_critical_density(model, data)
SuperAncillaries.critical_temperature(model::PCSAFT, data) = pcsaft_superanc_critical_temperature(model, data)
SuperAncillaries.critical_pressure(model::PCSAFT, data) = pcsaft_superanc_critical_pressure(model, data)

function pcsaft_superanc_crit_pure(model, data)
    tc_anc, rhoc_anc = data
    m⁻¹ = 1/model.params.segment[1]
    ϵ = model.params.epsilon[1]
    ρ̃c = Solvers.cheb_eval(rhoc_anc, m⁻¹)
    T̃c = Solvers.cheb_eval(tc_anc, m⁻¹)
    Tc = T̃c*ϵ
    σ = model.params.sigma[1] + Δsigma(model, Tc, 1)
    Vc = (N_A*σ*σ*σ)/ρ̃c
    Pc = pressure(model, Vc, Tc)
    return Tc, Pc, Vc
end

function pcsaft_superanc_critical_density(model, data)
    _, rhoc_anc = data
    m⁻¹ = 1/model.params.segment[1]
    Tc = pcsaft_superanc_critical_temperature(model, data)
    σ = model.params.sigma[1] + Δsigma(model, Tc, 1)
    ρ̃c = Solvers.cheb_eval(rhoc_anc, m⁻¹)
    return ρ̃c/(N_A*σ*σ*σ)
end

function pcsaft_superanc_critical_temperature(model, data)
    tc_anc, _ = data
    m⁻¹ = 1/model.params.segment[1]
    ϵ = model.params.epsilon[1]
    T̃c = Solvers.cheb_eval(tc_anc, m⁻¹)
    Tc = T̃c*ϵ
    return Tc
end

function pcsaft_superanc_critical_pressure(model, data)
    _, Pc, _ = SuperAncillaries.crit_pure(model, data)
    return Pc
end
