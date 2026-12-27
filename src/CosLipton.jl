export CosLiptonCharFuncPricer, makeCosLiptonCharFuncPricer, priceEuropean

struct CosLiptonCharFuncPricer{T}
    τ::T
    a::T
    b::T
    phi::Vector{Complex{T}}
    pi::T
end


function makeCosLiptonCharFuncPricer(
    cf::CharFunc{MAINT,CR},
    τ::T,
    m::Int,
    l::Int,
) where {T,CR,MAINT}
    a, b = cumulantRange(cf, τ, l)
    piHigh = const_pi(cf)
    z = @. (0:m) * piHigh / (b - a)
    phiz = map(z -> evaluateCharFunc(cf, z-0.5im, τ), z)
    return CosLiptonCharFuncPricer{T}(τ, a, b, phiz, piHigh)
end


#we adopt here the alternative formula of LeFloch "More Robust Pricing of European Options Based on Fourier Cosine Series Expansions"
function priceEuropean(
    p::CosLiptonCharFuncPricer{T},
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
        a = p.a
        b = p.b
        cha = cosh(a/2)
        if isCall
            cha = cosh(b/2)
        end
        piHigh = p.pi        
        uk0 = (cha-1)*4
        sumPut = uk0/2*real(p.phi[1])*2 / (b - a)

        @inbounds for i = 1:length(p.phi)-1
            z = i * piHigh / (b - a)
            kPid = ( a) * z
            ck = cos(kPid)
            sign = 1
            if isCall && i % 2 == 1
                sign = -1
            end
            uk = (cha*sign - ck) / (0.25 + z^2)
            phi = real(p.phi[i+1]) * cos(-z * (a-x)) - imag(p.phi[i+1]) * sin(-z * (a-x))
            sumPut += phi * uk*2 / (b - a)
        end
        pricePut = discountDf  * sqrt(forward* strike) * sumPut
    end
    return pricePut
end
