export CosCharFuncPricer, makeCosCharFuncPricer, priceEuropean, priceDigital

struct CosCharFuncPricer{T,A,B,P,PI}
    τ::T
    a::A
    b::B
    phi::Array{P,1}
    pi::PI
end
#former constructor with a workspace, which is not needed anymore
@deprecate CosCharFuncPricer(τ, a, b, uk::AbstractVector, phi::AbstractVector, piHigh) CosCharFuncPricer(τ, a, b, phi, piHigh) false

#Truncation range and number of terms from the rules of Junike (2024)
function makeCosCharFuncPricer(
    cf::CharFunc{MAINT,CR},
    τ::T;
    s::Int=20, #number of derivatives to determine the number of terms
    relStrike=1.0,
    tol::T=1e-6,
    nPoints::Int=32,
    maxM::Int=64 * 1024
) where {T,CR,MAINT}
    l,mu = computeL(cf, τ; relStrike=relStrike, tol=tol)
    m = computeM(cf, τ, l, mu, s=s, relStrike=relStrike, tol=tol, nPoints=nPoints)

    return makeCosCharFuncPricer(cf, τ, min(maxM, m), -l, l)
end

function computeM(
    cf::CharFunc{MAINT,CR},
    τ::T,
    l,
    mu;
    s=20, #number of derivatives to determine the number of terms
    relStrike=1.0,
    tol::T=1e-6,
    nPoints=32
) where {T,CR,MAINT}
    integrand = function (u)
        1 / (2 * pi) * abs(u)^(s + 1) * abs(evaluateCharFunc(cf, u, τ) * exp(-1im * u * mu))
    end
    return if s <= 0
        c0 = cinf(model(cf), τ)
        lWinv = Float64(ForwardDiff.value(c0 / (tol^(3 / 2) * l)))
        lW = lambertW(lWinv)
        m = ceil(Int, lW / Float64(ForwardDiff.value(c0)) / Base.pi * Float64(ForwardDiff.value(2l)))
        max(64, m)
    else
        al = ALTransformation()
        integrandT = function (z)
            integrand(transform(al, z)) * transformDerivative(al, z)
        end
        x, w = gausslegendre(nPoints) #note: quadde on integrand does not work!
        boundDeriv = 2 * dot(w, integrandT.(x))
        # z = @. (1:1024) * pi / 2l #if we want to reuse phi of cos method, unclear what N should be (circular problem), here 1024 is not enough
        # phiz = map(z -> evaluateCharFunc(cf, z, τ), z)
        # boundDeriv = 2*(z[2]-z[1])*sum(@.(abs(phiz .* exp(-1im*mu*z))*abs(z)^(s + 1)))/(2*pi)
        tmp = 2^(s + 5 / 2) * boundDeriv * l^(s + 2) * 12 * relStrike
        ceil(Int, ForwardDiff.value((tmp / (s * pi^(s + 1) * tol))^(1 / s))) #Number of terms, Junike (2024, Sec. 6.1) 
    end
end

function computeL(
    cf::CharFunc{MAINT,CR},
    τ::T;
    relStrike=1.0,
    tol::T=1e-6
) where {T,CR,MAINT}
    t = Taylor1(Float64, 4)
    cft = evaluateCharFunc(cf, t, τ)
    phi0 = cft.coeffs[1]
    phi1 = cft.coeffs[2]
    mu = real(phi1 * -1im)
    phi2 = cft.coeffs[3] * 2
    phi3 = cft.coeffs[4] * 2 * 3
    phi4 = cft.coeffs[5] * 2 * 3 * 4
    phi4 = phi4 - 4im * mu * phi3 - 6 * mu^2 * phi2 + 4im * mu^3 * phi1 + mu^4 * phi0 #corresponds to (f(x)*exp(-i*x*mu))''''
    # phi4 = evaluateFourthDerivative(cf, τ, zero(T)); mu=0.0
    mu_n = abs(phi4) #4-th moment of log-returns. 
    l = (2 * relStrike * mu_n / tol)^(1 / 4) #Truncation range, Junike (2024, Eq. (3.10)).
    return (l,mu)
end


#constructors, same as makeCosCharFuncPricer
CosCharFuncPricer(cf::CharFunc, τ, m::Int, l::Int) = makeCosCharFuncPricer(cf, τ, m, l)
CosCharFuncPricer(cf::CharFunc, τ, m::Int, a, b) = makeCosCharFuncPricer(cf, τ, m, a, b)
CosCharFuncPricer(cf::CharFunc, τ; kwargs...) = makeCosCharFuncPricer(cf, τ; kwargs...)

#using cumulants rule
function makeCosCharFuncPricer(cf::CharFunc, τ, m::Int, l::Int)
    a, b = cumulantRange(cf, τ, l)
    return makeCosCharFuncPricer(cf, τ, m, a, b)
end

struct CosCVCharFuncPricer{COSPRICER,T}
    pricer::COSPRICER
    blackVariance::T
end

#using cumulants rule, on the difference with the Black characteristic function
function makeCosCVCharFuncPricer(cf::CharFunc, τ, m::Int, l::Int)
    blackVariance = abs(computeControlVariance(cf, τ, AttariControlVariance()))
    return CosCVCharFuncPricer(makeCosCharFuncPricer(makeCVCharFunc(cf, blackVariance), τ, m, l), blackVariance)
end

#On interval [a,b]
function makeCosCharFuncPricer(cf::CharFunc, τ, m::Int, a::TX, b::TX) where {TX}
    piHigh = const_pi(cf)
    z = @. (0:m) * piHigh / (b - a)
    phiz = map(z -> evaluateCharFunc(cf, z, τ), z)
    phi = @. real(phiz) * cos(-z * a) - imag(phiz) * sin(-z * a)
    return CosCharFuncPricer(τ, a, b, phi, piHigh)
end

#Range from the cumulants rule, and number of terms from the asymptotic decay of the characteristic function
function makeCosCharFuncPricer(cf::CharFunc, τ::T, l::Int; tol::T=1e-8) where {T}
    a, b = cumulantRange(cf, τ, l)
    c0 = cinf(model(cf), τ)
    lW = lambertW(Float64(ForwardDiff.value(2 * c0 / (tol * (b - a)))))
    m = ceil(Int, lW / Float64(ForwardDiff.value(c0)) / Base.pi * Float64(ForwardDiff.value(b - a)))
    return makeCosCharFuncPricer(cf, τ, max(32, m), a, b)
end

#Sum of the cosine series, given the payoff coefficients: coeff0 for the first term, and coefficient(z, sin((k-a)z), cos((k-a)z)) for the
#frequency z, where k is the logarithm of the strike.
@inline function cosSeries(coefficient, p::CosCharFuncPricer, logStrike, coeff0)
    a, b = p.a, p.b
    sum = coeff0 * 2 / (b - a) / 2 * p.phi[1]
    @inbounds for i = 1:length(p.phi)-1
        z = i * p.pi / (b - a)
        sk, ck = sincos((logStrike - a) * z)
        sum += p.phi[i+1] * (coefficient(z, sk, ck) * 2 / (b - a))
    end
    return sum
end

#we adopt here the alternative formula of LeFloch "More Robust Pricing of European Options Based on Fourier Cosine Series Expansions"
function priceEuropean(
    p::CosCharFuncPricer{T},
    isCall::Bool,
    strike::TX,
    forward::TX,
    τ::T,
    discountDf::TX,
) where {T,TX}
    checkMaturity(p, τ)
    local pricePut
    x = log(forward / strike)
    if x >= -p.a && x >= p.b
        pricePut = 0
    elseif x <= p.a || x <= -p.b
        pricePut = discountDf * (strike - forward)
    else
        a = p.a
        ea = exp(a)
        estrike = strike / forward
        logStrike = log(estrike)
        coeff0 = -(estrike - ea) + estrike * (logStrike - a)
        sumPut = cosSeries(p, logStrike, coeff0) do z, sk, ck
            chi = (ck * estrike - 1 * ea + z * (sk * estrike)) / (1 + z^2)
            psi = sk / z
            -chi + estrike * psi
        end
        pricePut = discountDf * forward * sumPut
    end
    if isCall
        return pricePut + discountDf * (forward - strike)
    end
    return pricePut
end

function priceEuropean(
    p::CosCVCharFuncPricer{COSPRICER,T},
    isCall::Bool,
    strike::TX,
    forward::TX,
    τ::TX,
    discountDf::TX,
) where {COSPRICER,T,TX}
    #the difference of the Heston and Black densities has zero mean: its call and put prices are equal, no parity term
    price = priceEuropean(p.pricer, false, strike, forward, τ, discountDf)
    blackPrice = blackScholes(isCall, strike, forward, p.blackVariance * τ, discountDf)
    return price + blackPrice
end

function priceDigital(
    p::CosCharFuncPricer{T},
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
        pricePut = discountDf
    else
        logStrike = log(strike / forward)
        pricePut = discountDf * cosSeries((z, sk, ck) -> sk / z, p, logStrike, logStrike - p.a)
    end
    if isCall
        return -pricePut + discountDf
    end
    return pricePut
end
