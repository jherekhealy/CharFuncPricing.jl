export CosGPCharFuncPricer, makeCosGPCharFuncPricer
#Cos pricing based on gil pelaez formula. A curiosity.
struct CosGPCharFuncPricer{T}
    τ::T
    a::T
    b::T
    phi::Array{T,1}
    phiF::Array{T,1}
    pi::T
end


#using cumulants rule
function makeCosGPCharFuncPricer(
    cf::CharFunc{MAINT,CR},
    τ::T,
    m::Int,
    l::Int
) where {T,CR,MAINT}
    a, b = cumulantRange(cf, τ, l)
    return makeCosGPCharFuncPricer(cf, τ, m, a, b)
end

#On interval [a,b]
function makeCosGPCharFuncPricer(
    cf::CharFunc{MAINT,CR},
    τ::T,
    m::Int,
    a::T,
    b::T
) where {T,CR,MAINT}
    piHigh = const_pi(cf)
    z = @. (1:m) * piHigh / (b - a)
    phiz = map(z -> evaluateCharFunc(cf, z, τ), z)
    phii = evaluateCharFunc(cf, zero(T)-1im, τ)
    phizF = map(z -> evaluateCharFunc(cf, z-1im, τ)/phii, z)
    phi = @. real(phiz) * cos(-z * a) - imag(phiz) * sin(-z * a)
    phiF = @. real(phizF) * cos(-z * a) - imag(phizF) * sin(-z * a)
    
    return CosGPCharFuncPricer(τ, a, b, phi, phiF, piHigh)
end



function priceEuropean(
    p::CosGPCharFuncPricer{T},
    isCall::Bool,
    strike::T,
    forward::T,
    τ::T,
    discountDf::T,
) where {T}
    checkMaturity(p, τ)
    local pricePut
    x = log(forward / strike)
    if x >= -p.a && x >= p.b
        pricePut = 0
    elseif x <= p.a || x <= -p.b
        pricePut = discountDf * (strike - forward)
    else
        a, b = p.a, p.b
        logStrike = log(strike / forward)
        sumPut = sumPutF = (logStrike - a) / (b - a)
        @inbounds for i = eachindex(p.phi)
            z = i * p.pi / (b - a)
            coeff = sin((logStrike - a) * z) / z * 2 / (b - a)
            sumPut += p.phi[i] * coeff
            sumPutF += p.phiF[i] * coeff
        end
        pricePut = discountDf * (strike*sumPut - forward*sumPutF)
    end
    if isCall
        return pricePut + discountDf * (forward - strike)
    end
    return pricePut
end
