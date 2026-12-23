export DoubleHestonParams, DoubleHestonCVCharFunc

struct DoubleHestonParams{T}
    heston1::HestonParams{T}
    heston2::HestonParams{T}
end

Base.length(DoubleHestonParams) = 10
Base.iterate(p::DoubleHestonParams, state=1) = 
if state <= 5
    return Base.iterate(p.heston1, state)
elseif state <= 10
    value, newState = Base.iterate(p.heston2, state-5)
    return (value, newState+5)
else 
    nothing
end


DefaultCharFunc(params::DoubleHestonParams{Float64}) =
    DefaultCharFunc{DoubleHestonParams{Float64},Complex{Float64}}(params)

DefaultCharFunc(params::DoubleHestonParams{T}) where {T} =
    DefaultCharFunc{DoubleHestonParams{T},Complex{T}}(params)

cinf(params::DoubleHestonParams{T}, τ::TT) where {T,TT} = cinf(params.heston1, τ) + cinf(params.heston2, τ)


@inline evaluateLogCharFunc(
    p::CharFunc{DoubleHestonParams{T},CR},
    z::CT,
    τ::TT,
) where {T,CR,CT,TT} = evaluateLogCharFuncAL(p, z, τ)


function evaluateLogCharFuncAL(
    cf::CharFunc{DoubleHestonParams{T},CR},
    z::CT,
    τ::TT,
) where {T,CR,CT,TT}
    p = model(cf)
    cf1 = DefaultCharFunc(p.heston1)
    cf2 = DefaultCharFunc(p.heston2)
    return evaluateLogCharFuncAL(cf1, z, τ) + evaluateLogCharFuncAL(cf2, z, τ)
end

function evaluateLogCharFuncAndDerivative(
    cf::CharFunc{DoubleHestonParams{T},CR},
    z::CT,
    τ::TT)::Tuple{CR,CR} where {T,CR,CT,TT} 
    p = model(cf)
    cf1 = DefaultCharFunc(p.heston1)
    cf2 = DefaultCharFunc(p.heston2)
    return evaluateLogCharFuncAndDerivative(cf1, z, τ) .+ evaluateLogCharFuncAndDerivative(cf2, z, τ)
end

#the two variances are independent: the cumulant generating functions add
computeCumulants(cf::CharFunc{DoubleHestonParams{T},CR}, τ::TT) where {T,CR,TT} = computeCumulants(model(cf), τ)
computeCumulants(p::DoubleHestonParams{T}, τ::TT) where {T,TT} = computeCumulants(p.heston1, τ) .+ computeCumulants(p.heston2, τ)

#cumulants of the Esscher tilted density, where those of the Heston components are available in closed form
function tiltedCumulants(p::DoubleHestonParams, α, τ)
    c1, c2 = tiltedCumulants(p.heston1, α, τ), tiltedCumulants(p.heston2, α, τ)
    return (c1 === nothing || c2 === nothing) ? nothing : c1 .+ c2
end


function DoubleHestonCVCharFunc(heston::CharFunc{DoubleHestonParams{T},CR}, τ, kind::CVKind=InitialControlVariance()) where {T,CR} 
    CVCharFunc{DoubleHestonParams{T},BlackParams{T},CR}(
        heston,
        DefaultCharFunc{BlackParams{T},CR}(
            BlackParams{T}(computeControlVariance(heston, τ, kind))
        )
    )
end

function makeCVCharFunc(heston::CharFunc{DoubleHestonParams{T},CR}, τ, kind::CVKind) where {T,CR}  
    DoubleHestonCVCharFunc(heston, τ, kind)
end


@inline function computeControlVariance(
    cf::CharFunc{DoubleHestonParams{TT}},
    τ::T, kind::Union{FullControlVariance,InitialControlVariance}
) where {T,TT}
    p = model(cf)
    cf1 = DefaultCharFunc(p.heston1)
    cf2 = DefaultCharFunc(p.heston2)
    return computeControlVariance(cf1, τ, kind ) + computeControlVariance(cf2, τ, kind ) 
end

#TODO 4th derivative