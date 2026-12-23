using FFTW, LinearAlgebra
export SwiftCharFuncPricer, makeSwiftCharFuncPricer, findSwiftScaling
export TiltedSwiftCharFuncPricer, makeTiltedSwiftCharFuncPricer
export DualSwiftCharFuncPricer, makeDualSwiftCharFuncPricer

struct SwiftCharFuncPricer{T}
    τ::T
    c::T
    m::Int
    j::Int
    barj::Int
    k1::Int
    k2::Int
    uk::Array{T,1}
    cl::Array{T,1}
end

"""Characteristic function under the Esscher tilt `alpha` of a base model."""
struct EsscherCharFunc{MT,CR,CF<:CharFunc{MT,CR},T} <: CharFunc{MT,CR}
    cf::CF
    alpha::T
    normalizer::CR
end

model(cf::EsscherCharFunc) = model(cf.cf)

function EsscherCharFunc(cf::CharFunc{MT,CR}, alpha::T, τ) where {MT,CR,T}
    normalizer = evaluateCharFunc(cf, -oneim(cf) * alpha, τ)
    return EsscherCharFunc{MT,CR,typeof(cf),T}(cf, alpha, normalizer)
end

@inline evaluateCharFunc(cf::EsscherCharFunc, z, τ) =
    evaluateCharFunc(cf.cf, z - oneim(cf) * cf.alpha, τ) / cf.normalizer
@inline evaluateLogCharFunc(cf::EsscherCharFunc, z, τ) =
    evaluateLogCharFunc(cf.cf, z - oneim(cf) * cf.alpha, τ) - log(cf.normalizer)

function computeCumulants(cf::EsscherCharFunc, τ::T; n=4, method=:auto) where {T}
    n in (2, 4) || throw(DomainError(n, "n must be 2 or 4"))
    method in (:auto, :closed, :ad, :fft) || throw(ArgumentError("cumulant method must be :auto, :closed, :ad, or :fft"))
    m = model(cf.cf)
    isHalfHeston = cf.alpha == T(0.5) && m isa HestonParams
    if method === :closed || method === :auto
        values = tiltedCumulants(m, cf.alpha, τ)
        if values !== nothing
            return n == 4 ? values : values[1:2]
        end
        method === :closed && throw(ArgumentError(string("no closed cumulant formula for ", nameof(typeof(m)), " at alpha=", cf.alpha)))
    end
    if method === :ad
        isHalfHeston || throw(ArgumentError("the :ad cumulant route is available for Heston at alpha=0.5"))
        values = hestonHalfTiltCumulants(m, τ)
        return n == 4 ? values : values[1:2]
    end
    if method === :fft || (method === :auto && zero(T) < cf.alpha < one(T))
        cf.alpha < one(T) || throw(ArgumentError("Cauchy/FFT cumulants require an interior Esscher tilt"))
        # Taylor propagation through some model-specific square-root branches can
        # select the wrong local branch. Extract the local log-CF coefficients on
        # a small Cauchy circle instead; alpha=1 retains the one-sided Taylor path.
        nfft = 16
        radius = min(T(0.1), T(0.2) * min(cf.alpha, one(T) - cf.alpha))
        samples = [log(evaluateCharFunc(cf, radius * cis(2 * T(pi) * j / nfft), τ)) for j in 0:nfft-1]
        if eltype(samples) <: Complex{<:Union{Float32,Float64}}
            fft!(samples)
            samples ./= nfft
            coeff = j -> samples[j + 1]
        else
            #other number types (e.g. dual numbers when differentiating with respect to the model parameters): direct sums
            coeff = j -> sum(samples[k + 1] * cis(-2 * T(pi) * j * k / nfft) for k in 0:nfft-1) / nfft
        end
        values = (imag(coeff(1)) / radius,
            -2 * real(coeff(2)) / radius^2,
            24 * real(coeff(4)) / radius^4)
        return n == 4 ? values : values[1:2]
    end
    t = Taylor1(T, n + 1)
    cft = evaluateLogCharFunc(cf, t, τ)
    (cft isa Taylor1 && length(cft.coeffs) >= n + 1) ||
        throw(ArgumentError("cumulants are unavailable for the Esscher tilted characteristic function"))
    if n == 4
        return (imag(cft.coeffs[2]), -real(cft.coeffs[3]) * 2,
            real(cft.coeffs[5]) * 24)
    elseif n == 2
        return (imag(cft.coeffs[2]), -real(cft.coeffs[3]) * 2)
    end
    throw(DomainError(n, "n must be 2 or 4"))
end

"""
    tiltedCumulants(model, α, τ)

Cumulants `(K'(α), K''(α), K''''(α))` of the Esscher tilted density in closed form, where `K(s) = log E[e^{sX_τ}]` is the
cumulant generating function of the log-forward, or `nothing` when the model has no such formula at `α`.
`α = 0` gives the cumulants of the density itself.
"""
tiltedCumulants(m, α, τ) = nothing
function tiltedCumulants(m::HestonParams, α, τ)
    iszero(α) && return computeCumulants(m, τ)
    α == one(α) / 2 || return nothing
    #dual numbers or other number types: nested derivatives of the explicit log-mgf
    return m isa HestonParams{Float64} && τ isa Float64 ? hestonHalfTiltCumulantsRobust(m, τ) : hestonHalfTiltCumulants(m, τ)
end
tiltedCumulants(m::HestonTSParams{Float64,Float64}, α, τ::Float64) = α == one(α) / 2 ? hestonHalfTiltCumulantsRobust(m, τ) : nothing
#SVCJ: its log characteristic function is an explicit formula without branch, regular on the real axis of the mgf
tiltedCumulants(m::SVCJParams, α, τ) = logMgfCumulants(s -> logMgfFromCharFunc(DefaultCharFunc(m), s, τ), α)

@inline swiftCumulants(cf::EsscherCharFunc, τ, method) = computeCumulants(cf, τ; method=method)
@inline swiftCumulants(cf::CharFunc, τ, method) = computeCumulants(cf, τ)

# Closed-form Heston log-mgf K(s) = log E[exp(s X_T)]. The half-tilt
# cumulants are K'(1/2), K''(1/2), and K''''(1/2), evaluated by nested dual
# numbers on this explicit affine formula (rather than differentiating through
# the characteristic-function square-root branch selector).
@inline function hestonLogMgf(p::HestonParams, s, τ)
    κ, θ, σ, ρ, v0 = p.κ, p.θ, p.σ, p.ρ, p.v0
    β = κ - ρ * σ * s
    d = sqrt(β^2 + σ^2 * s * (one(s) - s))
    αterm = -σ^2 * s * (one(s) - s)
    γ = ForwardDiff.value(real(β)) >= 0 ? αterm / (β + d) : β - d
    g = γ / (β + d)
    e = exp(-d * τ)
    logRatio = log1p(-g * e) - log1p(-g)
    A = κ * θ / σ^2 * (γ * τ - 2 * logRatio)
    B = γ / σ^2 * (one(e) - e) / (one(e) - g * e)
    return A + v0 * B
end

hestonHalfTiltCumulants(p::HestonParams, τ) = logMgfCumulants(s -> hestonLogMgf(p, s, τ), one(τ) / 2)

"""
    logMgfCumulants(K, s)

`(K'(s), K''(s), K''''(s))` of a cumulant generating function `K`, evaluated on the real axis, by nested dual numbers.
`K` must be an explicit formula, regular at `s`: no branch on the value of its argument, no removable singularity.
"""
function logMgfCumulants(K, s)
    K1(x) = derivative(K, x)
    K2(x) = derivative(K1, x)
    K3(x) = derivative(K2, x)
    K4(x) = derivative(K3, x)
    return (K1(s), K2(s), K4(s))
end

#log E[e^{sX}] = log φ(-is), real for real s in the strip of the moment generating function
logMgfFromCharFunc(cf::CharFunc, s, τ) = real(evaluateLogCharFunc(cf, -oneim(cf) * s, τ))

"""SWIFT representation priced with an Esscher tilted, covered-call payoff."""
struct TiltedSwiftCharFuncPricer{T,P,N,B}
    pricer::P
    alpha::T
    normalizer::N
    spectrum::B
end

function makeTiltedSwiftCharFuncPricer(cf::CharFunc, τ::T, m::Int, l::Number;
        alpha=0.5, tol=sqrt(eps(T)), densityCalculator=nothing,
        cumulantMethod=:auto) where {T}
    0 < alpha < 1 || throw(DomainError(alpha, "the Esscher tilt must lie strictly between 0 and 1"))
    tilted = EsscherCharFunc(cf, T(alpha), τ)
    densityCalculator === nothing && (densityCalculator = TrapezoidalDensityCalculator())
    p = makeSwiftCharFuncPricer(tilted, τ, m, l; tol=tol,
        densityCalculator=densityCalculator, cumulantMethod=cumulantMethod)
    return TiltedSwiftCharFuncPricer(p, T(alpha), tilted.normalizer,
        zeros(Complex{T}, 2p.j))
end

function calculateTiltedCoveredCall!(uk::Vector{T}, spectrum::Vector{Complex{T}},
        p::SwiftCharFuncPricer{T}, strike::T, forward::T, alpha::T, J::Int) where {T}
    m, κ, c = p.m, p.k1, p.c
    N = 2J
    x = log(forward / strike)
    logStrike = -x
    lo1, hi1 = -c, min(c, logStrike)
    lo2, hi2 = max(-c, logStrike), c
    length(spectrum) == N || throw(DimensionMismatch("payoff FFT buffer has the wrong length for J=$J"))
    fill!(spectrum, zero(Complex{T}))
    twom = 2^m
    @inbounds for j in 1:J
        w = (j - T(0.5)) * T(pi) / J
        q = zero(Complex{T})
        if hi1 > lo1
            z = (one(T) - alpha) + im * w * twom
            q += (exp(z * hi1) - exp(z * lo1)) / z
        end
        if hi2 > lo2
            z = -alpha + im * w * twom
            q += (strike / forward) * (exp(z * hi2) - exp(z * lo2)) / z
        end
        spectrum[j] = q
    end
    fft!(spectrum)
    @inbounds for k in 1:κ
        uk[k] = real(spectrum[k+1] * exp(-im * T(pi) * k / N)) / J
    end
    @inbounds for k in -κ+1:0
        uk[2κ+k] = real(spectrum[mod(k, N)+1] * exp(-im * T(pi) * k / N)) / J
    end
    return uk
end

function priceEuropean(p::TiltedSwiftCharFuncPricer{T}, isCall::Bool, strike::T,
        forward::T, τ::T, discountDf::T; J=p.pricer.j) where {T}
    τ == p.pricer.τ || throw(DomainError(τ, "maturity is different from pricer maturity $(p.pricer.τ)"))
    base = p.pricer
    calculateTiltedCoveredCall!(base.uk, p.spectrum, base, strike, forward, p.alpha, J)
    expectation = 2^(base.m / 2) * dot(base.cl, base.uk)
    capRatio = real(p.normalizer * expectation)
    call = discountDf * forward * (one(T) - capRatio)
    put = discountDf * (strike - forward * capRatio)
    return isCall ? call : put
end

function priceEuropean(p::TiltedSwiftCharFuncPricer{T}, isCalls::AbstractVector{Bool},
        strikes::AbstractVector, forward::T, τ::T, discountDf::T; J=p.pricer.j) where {T}
    axes(isCalls) == axes(strikes) || throw(DimensionMismatch("isCalls and strikes must have matching axes"))
    prices = similar(strikes, T)
    @inbounds for i in eachindex(isCalls, strikes, prices)
        prices[i] = priceEuropean(p, isCalls[i], T(strikes[i]), forward, τ, discountDf; J=J)
    end
    return prices
end

"""
SWIFT with the sums over the wavelets and over the frequencies swapped (Equation (32) of Ortiz-Gracia and Oosterlee,
2016): the transform of the projected density, `Ĉ_j = Σ_k c_{m,k} e^{-iω_j k}`, does not depend on the strike, and is
computed at the setup by one FFT of length 2J. Each strike then costs J complex multiplications on the mid-point
frequencies of the payoff coefficients (`blockTrigSum`), instead of an FFT of length 2J and J exponentials.
The prices are those of the base pricer, up to rounding. Strikes with |log(K/F)| ≥ c use the base pricer.
"""
struct DualSwiftCharFuncPricer{T,P}
    base::P
    h::T                      #u_j = (j - 1/2) h
    dc::Vector{Complex{T}}    #strike-dependent coefficients, times Ĉ_j
    sa::T                     #strike-independent part
    sb::T                     #part proportional to K/F
end

function swiftDensityTransform(p::SwiftCharFuncPricer{T}, J::Int) where {T}
    N = 2J
    κ = p.k1
    2κ <= N || throw(DomainError(κ, "more wavelets than frequencies"))
    a = zeros(Complex{T}, N)
    @inbounds for k in 1:κ
        a[k+1] = p.cl[k] * cis(-T(pi) * k / N)
    end
    @inbounds for k in -κ+1:-1
        a[N+k+1] = p.cl[2κ+k] * cis(-T(pi) * k / N)
    end
    a[1] = p.cl[2κ]
    fft!(a)
    return a[1:J] #Ĉ_j for ω_j = (j - 1/2)π/J
end

function makeDualSwiftCharFuncPricer(tp::TiltedSwiftCharFuncPricer{T}) where {T}
    p = tp.pricer
    J = p.j
    C = swiftDensityTransform(p, J)
    α, c = tp.alpha, p.c
    h = T(pi) * 2^p.m / J
    dc = similar(C)
    sa, sb = zero(T), zero(T)
    @inbounds for j in 1:J
        u = (j - T(0.5)) * h
        z1, z2 = (one(T) - α) + im * u, -α + im * u
        dc[j] = C[j] * (1 / z1 - 1 / z2)
        sa += real(C[j] * (-exp(-z1 * c) / z1))
        sb += real(C[j] * (exp(z2 * c) / z2))
    end
    return DualSwiftCharFuncPricer(tp, h, dc, sa, sb)
end

function makeDualSwiftCharFuncPricer(p::SwiftCharFuncPricer{T}) where {T}
    J = p.j
    C = swiftDensityTransform(p, J)
    a = -p.c
    h = T(pi) * 2^p.m / J
    dc = similar(C)
    sa, sb = zero(T), zero(T)
    @inbounds for j in 1:J
        u = (j - T(0.5)) * h
        #payoff transform of the put on [a, x] (VietaPayoffCalculator): -i[e^x e^{iux} D - e^x e^{iua}/u + e^a e^{iua}(u+i)/(u²+1)]
        dc[j] = C[j] * (-im) * (1 / u - (u + im) / (u^2 + one(T)))
        sb += real(C[j] * im * cis(u * a) / u)
        sa += real(C[j] * (-im) * exp(a) * cis(u * a) * (u + im) / (u^2 + one(T)))
    end
    return DualSwiftCharFuncPricer(p, h, dc, sa, sb)
end

#Re Σ_j e^{iu_j x} dc_j with u_j = (j - 1/2) h
dualSwiftSum(dc::AbstractVector, h, x) = blockTrigSum(dc, eachindex(dc), h * x / 2, h * x)

function priceEuropean(p::DualSwiftCharFuncPricer{T,<:TiltedSwiftCharFuncPricer}, isCall::Bool, strike::T,
        forward::T, τ::T, discountDf::T) where {T}
    tp = p.base
    base = tp.pricer
    τ == base.τ || throw(DomainError(τ, "maturity is different from pricer maturity $(base.τ)"))
    x = log(strike / forward)
    abs(x) >= base.c && return priceEuropean(tp, isCall, strike, forward, τ, discountDf)
    J = length(p.dc)
    sum = exp((one(T) - tp.alpha) * x) * dualSwiftSum(p.dc, p.h, x) + p.sa + (strike / forward) * p.sb
    expectation = 2^(base.m / 2) * sum / J
    capRatio = real(tp.normalizer * expectation)
    call = discountDf * forward * (one(T) - capRatio)
    put = discountDf * (strike - forward * capRatio)
    return isCall ? call : put
end

function priceEuropean(p::DualSwiftCharFuncPricer{T,<:SwiftCharFuncPricer}, isCall::Bool, strike::T,
        forward::T, τ::T, discountDf::T) where {T}
    base = p.base
    τ == base.τ || throw(DomainError(τ, "maturity is different from pricer maturity $(base.τ)"))
    x = log(strike / forward)
    abs(x) >= base.c && return priceEuropean(base, isCall, strike, forward, τ, discountDf)
    J = length(p.dc)
    ex = strike / forward
    sum = ex * dualSwiftSum(p.dc, p.h, x) + ex * p.sb + p.sa
    pricePut = discountDf * forward * sum / J * 2^(base.m / 2)
    return isCall ? pricePut + discountDf * (forward - strike) : pricePut
end

asymptoticLogOrder(model::Union{HestonParams{T},SchobelZhuParams{T},SVCJParams{T}}) where {T} = one(T)


function findSwiftScaling(cf::CharFunc{MAINT,CR}, τ::T; mGuess=2, tol=sqrt(eps(T)), isInverseTime=false, mMax=20) where {T,CR,MAINT}
    #find m, given nu, which is model dependent. Maree uses inverseTime factor, but Leitao, Ortiz Garcia 2018 does not 
    ν = asymptoticLogOrder(model(cf))
    epsilon = tol
    mGuess -= 1
    while epsilon >= tol && mGuess < mMax
        mGuess += 1
        c = 2^mGuess * pi
        epsilon = (c)^(1 - ν) / (2 * pi * ν) * (abs(evaluateCharFunc(cf, -c, τ)) + abs(evaluateCharFunc(cf, c, τ)))
        if isInverseTime
            epsilon /= τ
        end
        # println(mGuess, " ",epsilon)
    end
    #in theory this may depend on x = ln(S(T)/K)
    return mGuess, epsilon
end

#TODO constructor with m optimized from init guess. Useful for more challenging params. Also l gives a first rough guess of accuracy.
SwiftCharFuncPricer(cf::CharFunc{MAINT,CR}, τ::T, m::Int, l::Number; tol=sqrt(eps(T))) where {T,CR,MAINT} = makeSwiftCharFuncPricer(cf, τ,m,l, tol=tol)
    
function makeSwiftCharFuncPricerMaree(cf::CharFunc{MAINT,CR}, τ::T, m::Int, l::Number; tol=sqrt(eps(T)), densityCalculator=TrapezoidalDensityCalculator()) where {T,CR,MAINT}
    #keep c, m, increase kappa in line with Maree
    c1, c2, c4 = computeCumulants(cf, τ)
    c2 = abs(c2) + sqrt(abs(c4))
    c = abs(c1) + l * sqrt(abs(c2)) #should also be larger that log(strikemax/f)
    κ = ceil(Int, 2^m * c)
    tol1 = tol
    twom2 = 2^(m / 2)
    J = 0
    local cl
    local phiz = zeros(CR, 0)
    while tol1 >= tol && J < 2^16
        if J != 0
            κ = ceil(Int, κ * 2) #what if κ is too large? must start with smallish estimate; we may cap it from J=16 just in case
        end
        ln2J = ceil(Int, log2(pi * κ))
        J = 2^ln2J
        if length(phiz) == J + 1
            #do nothing, reuse phiz
        elseif length(phiz) > 0
            phiold = phiz
            phiz = zeros(CR, J + 1)
            phiz[1:2:end] .= phiold
        else
            phiz = zeros(CR, J + 1)
        end
        cl = calculate(densityCalculator, cf, τ, m, κ, J, phiz)
        tol1 = abs(1 - sum(cl) / twom2)
        @debug "Swift scaling" ln2J tol1 #in master thesis, m is incremented and kappa deduced from ceil. 
    end
    return SwiftCharFuncPricer(τ, c, m, J, J, κ, κ, zeros(T, length(cl)), cl)
end

function makeSwiftCharFuncPricer(cf::CharFunc{MAINT,CR}, τ::T, m::Int, l::Number; tol=sqrt(eps(T)), densityCalculator=TrapezoidalDensityCalculator(), Jfactor=1, cumulantMethod=:auto) where {T,CR,MAINT}
    #increase c, keep m constant, deduce j from c. More in line with Leitao ORtiz.
    c1, c2, c4 = swiftCumulants(cf, τ, cumulantMethod)
    c2 = abs(c2) + sqrt(abs(c4))
    c = abs(c1) + l * sqrt(abs(c2)) #should also be larger that log(strikemax/f)
    κ = ceil(Int, 2^m * c)
    twom2 = 2^(m / 2)
    tol1 = tol
    J = 0
    local cl
    local κ
    local phiz = zeros(CR, 0)
    while tol1 >= tol && J < 2^22
        if J != 0
            c *= sqrt(sqrt(2))
        end
        κ = ceil(Int, 2^m * c)
        ln2J = ceil(Int, log2(κ))    # the paper advise log2(pi*κ) because of particular series expansion. log2(κ) is sufficient for FFT.    
        J = 2^ln2J
        lenPhi = Jfactor * J + 1
        if length(phiz) == lenPhi
            #do nothing, reuse phiz
        elseif length(phiz) > 0
            phiold = phiz
            phiz = zeros(CR, lenPhi)
            phiz[1:2:end] .= phiold
        else
            phiz = zeros(CR, lenPhi)
        end
        cl = calculate(densityCalculator, cf, τ, m, κ, lenPhi - 1, phiz)
        tol1 = abs(1 - (sum(cl[1:end]) - cl[κ] / 2 - cl[κ+1] / 2) / twom2)
        # tol1 = abs(1 - (sum(cl[1:end])) / twom2)
        # println(m, " ", κ, " ", ln2J, " ", tol1)
    end    
    # c = (κ-1)/2^m #this is what Ortiz-Oosterlee would use for a put.
    return SwiftCharFuncPricer(τ, c, m, J, J, κ, κ, zeros(T, length(cl)), cl)
  
    #|y|=ln(S(T)/K) must be larger than c when interval is -c, c, 
  
end


function makeSwiftCharFuncPricerRomo(cf::CharFunc{MAINT,CR}, τ::T, m::Int, l::Number; tol=sqrt(eps(T)), densityCalculator=TrapezoidalDensityCalculator()) where {T,CR,MAINT}
    #increase c, keep m constant, deduce j from c. More in line with Leitao ORtiz.
    c1, c2, c4 = computeCumulants(cf, τ)
    c2 = abs(c2) + sqrt(abs(c4))
    c = abs(c1) + l * sqrt(abs(c2)) #should also be larger that log(strikemax/f)
    tol1 = tol
    J = 0
    local cl
    local κ
    local phiz = zeros(CR, 0)
    while tol1 >= tol && J < 2^20
        if J != 0
            m += 1
        end
        κ = ceil(Int, 2^m * c)
        twom2 = 2^(m / 2)
        ln2J = ceil(Int, log2(pi * κ))
        J = 2^ln2J

        phiz = zeros(CR, J + 1)
        cl = calculate(densityCalculator, cf, τ, m, κ, J, phiz)
        tol1 = abs(1 - (sum(cl[1:end]) - cl[κ] / 2 - cl[κ+1] / 2) / twom2)
        # tol1 = abs(1 - (sum(cl[1:end])) / twom2)
        @debug "Swift scaling" m κ ln2J tol1 #in master thesis, m is incremented and kappa deduced from ceil. 
    end
    return SwiftCharFuncPricer(τ, c, m, J, J, κ, κ, zeros(T, length(cl)), cl)
    #

    #|y|=ln(S(T)/K) must be larger than c when interval is -c, c, 
    #this means kappa > 2^m c and we also must have J >= pi*kappa    logJ = log(pi*kappa)
end
abstract type DensityCoeffCalculator end

struct VietaDensityCalculator <: DensityCoeffCalculator
end

function calculate(calc::VietaDensityCalculator, cf::CharFunc{MAINT,CR}, τ::T, m::Int, κ::Int, J::Int, phiz::AbstractArray{CR}) where {T,MAINT,CR}
    piHigh = const_pi(cf)
    ω = @. (((1:J) - 1 / 2) * piHigh / J)
    z = ω * 2^m
    N = 2J

    for (j, zj) = enumerate(z)
        phiz[j] = evaluateCharFunc(cf, -zj, τ)
    end
    clz = zeros(CR, N)
    clz[1:length(phiz)] .= phiz
    fft!(clz)
    factor = 2^(m / 2) / J
    cl = zeros(T, 2κ)
    for k = 1:κ
        cl[2κ-k+1] = real(clz[k] * exp(-1im * piHigh * (k - 1) / N)) * factor
    end
    for k = -κ+1:0
        cl[-k+1] = real(clz[N+k] * exp(-1im * piHigh * (k - 1) / N)) * factor
    end

    return cl
end

struct SimpsonDensityCalculator <: DensityCoeffCalculator
end

function calculate(calc::SimpsonDensityCalculator, cf::CharFunc{MAINT,CR}, τ::T, m::Int, κ::Int, Jd::Int, phiz::AbstractArray{CR}) where {T,MAINT,CR}
    # J = Jd >> 1 #if we halve, the error may be unexpectedly large.
    clT = calculate(TrapezoidalDensityCalculator(), cf, τ, m, κ, J, zeros(CR, J+ 1))
    clV = calculate(VietaDensityCalculator(), cf, τ, m, κ, J, zeros(CR, J))
    cl = zeros(T, 2κ)
    for k = 1:2κ
        cl[k] = (clT[k] + 2 * clV[k]) / 3
    end
    return cl
end

struct SimpsonSlowDensityCalculator <: DensityCoeffCalculator
end

function calculate(calc::SimpsonSlowDensityCalculator, cf::CharFunc{MAINT,CR}, τ::T, m::Int, κ::Int, J::Int, phiz::AbstractArray{CR}) where {T,MAINT,CR}
    piHigh = const_pi(cf)
    ω = @. (((1:J)) * piHigh / J)
    z = ω * 2^m
    phiz0 = real(exp(evaluateLogCharFunc(cf, zero(T), τ)))
    for (j, zj) = enumerate(z)
        phiz[j] = evaluateCharFunc(cf, -zj, τ) #equivalently w could evaluate at zj and multiply by exp(-ikw) instead of exp(ikw)
    end
    cl = zeros(T, 2 * κ)
    factor = 2^(m / 2) / 3J
    for k = 1:κ
        cl[k] = (phiz0 + real(phiz[J] *exp( 1im * k * piHigh)) + 4sum([real(phizj * exp( 1im * k * ωj)) for (phizj, ωj) = zip(phiz[1:2:J-1], ω[1:2:J-1])]) + 2sum([real(phizj*exp( 1im * k * ωj)) for (phizj, ωj) = zip(phiz[2:2:J-2], ω[2:2:J-2])])) * factor
    end
    for k = -κ+1:0
        cl[k+2κ] = (phiz0 + real(phiz[J]*exp( 1im * k * piHigh)) + 4sum([real(phizj * exp( 1im * k * ωj)) for (phizj, ωj) = zip(phiz[1:2:J-1], ω[1:2:J-1])]) + 2sum([real(phizj*exp( 1im * k * ωj)) for (phizj, ωj) = zip(phiz[2:2:J-2], ω[2:2:J-2])])) * factor
    end

    return cl
end
struct TrapezoidalDensityCalculator <: DensityCoeffCalculator
end

function calculate(calc::TrapezoidalDensityCalculator, cf::CharFunc{MAINT,CR}, τ::T, m::Int, κ::Int, J::Int, phiz::AbstractArray{CR}) where {T,MAINT,CR}
    piHigh = const_pi(cf)
    ω = @. (((0:J)) * piHigh / J)
    z = ω * 2^m
    N = 2J
    for (j, zj) = enumerate(z)
        if phiz[j] == zero(CR)
            phiz[j] = evaluateCharFunc(cf, -zj, τ)
        end
    end
    clz = zeros(CR, N)
    clz[1:length(phiz)] .= phiz
    clz[1] /= 2
    clz[J+1] /= 2 #necessary as trapezoidal is on parseval identity, not an expansion.
    clz = ifft!(clz)
    factor = 2^(m / 2) * 2 #ifft has /N factor and N/J = 2
    cl = zeros(T, 2κ)
    for k = 1:κ
        cl[k] = real(clz[k+1]) * factor
    end
    for k = -κ+1:-1
        cl[2κ+k] = real(clz[N+k+1]) * factor
    end
    cl[2κ] = real(clz[1]) * factor
    return cl
end
struct TrapezoidalSlowDensityCalculator <: DensityCoeffCalculator
end

function calculate(calc::TrapezoidalSlowDensityCalculator, cf::CharFunc{MAINT,CR}, τ::T, m::Int, κ::Int, J::Int, phiz::AbstractArray{CR}) where {T,MAINT,CR}
    piHigh = const_pi(cf)
    ω = @. (((1:J)) * piHigh / J)
    z = ω * 2^m
    N = 2J
    phiz0 = real(evaluateCharFunc(cf, zero(T), τ))
    for (j, zj) = enumerate(z)
        phiz[j] = evaluateCharFunc(cf, -zj, τ) #equivalently w could evaluate at zj and multiply by exp(-ikw) instead of exp(ikw)
    end
    cl = zeros(T, 2 * κ)
    factor = 2^(m / 2) / J
    for k = 1:κ
        cl[k] = (phiz0 / 2 - real(phiz[J]*exp( 1im * k * piHigh)) / 2 + sum([real(phizj *exp(1im * k * ωj)) for (phizj, ωj) = zip(phiz, ω)])) * factor
    end
    for k = -κ+1:0
        cl[k+2κ] = (phiz0 / 2 - real(phiz[J]*exp( 1im * k * piHigh)) / 2 + sum([real(phizj*exp( 1im * k * ωj)) for (phizj, ωj) = zip(phiz, ω)])) * factor
    end

    return cl
end

struct EulerMaclaurinDensityCalculator{Order} <: DensityCoeffCalculator
end

function calculate(calc::EulerMaclaurinDensityCalculator{Order}, cf::CharFunc{MAINT,CR}, τ::T, m::Int, κ::Int, J::Int, phiz::AbstractArray{CR}) where {T,MAINT,CR,Order}
    cl = calculate(TrapezoidalDensityCalculator(), cf, τ, m, κ, J, phiz)
    if Order == 1
        piHigh = const_pi(cf)
        ω = @. (((1:J)) * piHigh / J)
        z = ω * 2^m
        phizJ, phizdJ = evaluateLogCharFuncAndDerivative(cf, -z[end], τ)
        phiz0, phizd0 = evaluateLogCharFuncAndDerivative(cf, 0.0, τ)
        phizdJ = -phizdJ
        phizd0 = -phizd0
        factor = 2^(m / 2) / J
        for k = 1:κ
            cl[k] -= factor / (12 * J) * real((1im * piHigh * k + 2^m * piHigh * phizdJ) * exp(1im * piHigh * k + phizJ) - (2^m * piHigh * phizd0) * exp(phiz0))
        end
        for k = -κ+1:0
            cl[k+2κ] -= factor / (12 * J) * real((1im * piHigh * k + 2^m * piHigh * phizdJ) * exp(1im * piHigh * k + phizJ) - (2^m * piHigh * phizd0) * exp(phiz0))
        end
    end
    return cl
end

struct VietaSlowDensityCalculator <: DensityCoeffCalculator
end

function calculate(calc::VietaSlowDensityCalculator, cf::CharFunc{MAINT,CR}, τ::T, m::Int, κ::Int, J::Int) where {T,MAINT,CR}
    piHigh = const_pi(cf)
    ω = @. (((1:J) - 1 / 2) * piHigh / J)
    z = ω * 2^m
    N = 2J
    phiz = zeros(CR, J)
    for (j, zj) = enumerate(z)
        phiz[j] = evaluateCharFunc(cf, -zj, τ) #equivalently w could evaluate at zj and multiply by exp(-ikw) instead of exp(ikw)
    end
    cl = zeros(T, 2 * κ)
    factor = 2^(m / 2) / J
    for k = 1:κ
        cl[k] = sum([real(phizj *exp(complex(zero(T), k * ωj))) for (phizj, ωj) = zip(phiz, ω)]) * factor
    end
    for k = -κ+1:0
        cl[k+2κ] = sum([phizj *real(exp(complex(zero(T), k * ωj))) for (phizj, ωj) = zip(phiz, ω)]) * factor
    end

    return cl
end

abstract type PayoffCoeffCalculator end

struct VietaPayoffCalculator <: PayoffCoeffCalculator
end

function calculate(calculator::VietaPayoffCalculator, p::SwiftCharFuncPricer{T}, strike, f, J, useVaryingJ) where {T}
    uk = p.uk
    m = p.m
    a = -p.c
    κ = p.k1
    ea = exp(a)
    piHigh = pi #  piHigh = const_pi(cf)
    logStrike = log(strike / f)
    estrike = strike / f
    twom = 2^m
    N = 2J
    ω = @. (((1:J) - 1 / 2) * piHigh * twom / J)
    payoffT = zeros(Complex{T}, N)
    #Gm,k = sum -eiwk payoffT[j] and we have Gm,1-k = e-ipi(k-1)/N fft(sum(eiwk payoffT[j]))
    #Gm,1+k = eipi(k+1)/N fft(sum(-eiwk payoffT[j]))
    #Fm,k = Gm,-k.   Fm,1-k = e-ipi(k-1)/N fft(sum(eiwk payoffT[j])), Gm,k-1 = e-ipi(k-1)/N fft(sum(eiwk payoffT[j]))
    @inbounds for j = 1:J
        payoffT[j] = (exp(ω[j] * logStrike * 1im) * (estrike / ω[j] - estrike * (ω[j] + 1im) / ((ω[j])^2 + one(T))) - exp(ω[j] * a * 1im) * (estrike / ω[j] - ea * (ω[j] + 1im) / ((ω[j])^2 + one(T)))) * (-1im)
    end
    fft!(payoffT)
    ukz = payoffT
    for k = 1:κ
        # s, c = sincos(- piHigh * (k - 1) / N); uk[k-1] = (real(ukz[k])* c -imag(ukz[k])*s) / J
        uk[k] = real(ukz[k+1] * exp(-1im * piHigh * k / N)) / J
    end
    for k = -κ+2:0
        uk[2κ+k-1] = real(ukz[N+k] * exp(-1im * piHigh * (k - 1) / N)) / J
    end
    uk[2κ] = real(ukz[1]) / J
end


struct VietaInfPayoffCalculator <: PayoffCoeffCalculator
end

function calculate(calculator::VietaInfPayoffCalculator, p::SwiftCharFuncPricer{T}, strike, f, J, useVaryingJ) where {T}
    uk = p.uk
    m = p.m
    κ = p.k1
    piHigh = pi #  piHigh = const_pi(cf)
    logStrike = log(strike / f)
    estrike = strike / f
    twom = 2^m
    #  a = -2p.c
    a = (-p.k2+1)/twom
    ea = exp(a)
    twom2 = 2^(m/2)
    N = 2J
    ω = @. (((1:J) - 1 / 2) * piHigh * twom / J)
    payoffT = zeros(Complex{T}, N)
    @inbounds for j = 1:J
        payoffT[j] = one(T)/(ω[j]*(one(T)+1im*ω[j]))*(exp((one(T)+1im*ω[j])*logStrike) -exp((one(T)+1im*ω[j])*a))
    end
    fft!(payoffT)
    ukz = payoffT
    for k = 1:κ
        uk[k] = imag(ukz[k+1] * exp(-1im * piHigh * k / N)) / J  + (estrike-ea)/(2*twom)
    end
    for k = -κ+2:0
        uk[2κ+k-1] = imag(ukz[N+k] * exp(-1im * piHigh * (k - 1) / N)) / J + (estrike-ea)/(2*twom)
    end
    uk[2κ] = imag(ukz[1]) / J + (estrike-ea)/(2*twom)
end

struct VietaDigitalPayoffCalculator <: PayoffCoeffCalculator
end

function calculate(calculator::VietaDigitalPayoffCalculator, p::SwiftCharFuncPricer{T}, strike, f, J) where {T}
    uk = p.uk
    m = p.m
    a = -p.c
    κ = p.k1
    piHigh = pi #  piHigh = const_pi(cf)
    logStrike = log(strike / f)
    estrike = strike / f
    twom = 2^m
    twom2 = 2^(m/2)
    N = 2J
    ω = @. (((1:J) - 1 / 2) * piHigh * twom / J)
    payoffT = zeros(Complex{T}, N)
    #Gm,k = sum -eiwk payoffT[j] and we have Gm,1-k = e-ipi(k-1)/N fft(sum(eiwk payoffT[j]))
    #Gm,1+k = eipi(k+1)/N fft(sum(-eiwk payoffT[j]))
    #Fm,k = Gm,-k.   Fm,1-k = e-ipi(k-1)/N fft(sum(eiwk payoffT[j])), Gm,k-1 = e-ipi(k-1)/N fft(sum(eiwk payoffT[j]))
    @inbounds for j = 1:J
        payoffT[j] = 1/ω[j]*exp(1im*ω[j]*logStrike)
    end
    fft!(payoffT)
    ukz = payoffT
    for k = 1:κ
        # s, c = sincos(- piHigh * (k - 1) / N); uk[k-1] = (real(ukz[k])* c -imag(ukz[k])*s) / J
        uk[k] = imag(ukz[k+1] * exp(-1im * piHigh * k / N)) / J  + 1/(2*twom)
    end
    for k = -κ+2:0
        uk[2κ+k-1] = imag(ukz[N+k] * exp(-1im * piHigh * (k - 1) / N)) / J + 1/(2*twom)
    end
    uk[2κ] = imag(ukz[1]) / J + 1/(2*twom)
end


struct EulerMaclaurinSlowPayoffCalculator{Order} <: PayoffCoeffCalculator #first kind of Euler-Maclaurin with or without derivative correction
end
struct SimpsonEulerMaclaurinPayoffCalculator{Order} <: PayoffCoeffCalculator #first kind of Euler-Maclaurin with or without derivative correction
end
#TODO yet another possiblity is to integrate teh digital put payoff from 0 to K. to obtain the vanilla put.

struct EulerMaclaurinPayoffCalculator{Order} <: PayoffCoeffCalculator 
end


function calculate(calculator::EulerMaclaurinPayoffCalculator{Order}, p::SwiftCharFuncPricer{T}, strike, f, J, useVaryingJ) where {T,Order}
    uk = p.uk
    m = p.m
    a = -p.c
    κ = p.k1
    ea = exp(a)
    piHigh = pi #  piHigh = const_pi(cf)
    logStrike = log(strike / f)
    estrike = strike / f
    twom = 2^m
    N = 2J
    ω = @. (((1:J)) * piHigh * twom / J)
    payoffT = zeros(Complex{T}, N)
    @inbounds for j = 1:J
        #payoffT[j+1] = -1im * (estrike*exp(1im* ω[j] * logStrike) - estrike*exp(1im* ω[j] * a))/ω[j] - (one(T) - 1im*ω[j])*(estrike*exp(1im* ω[j] * logStrike)-ea*exp(1im* ω[j] * a))/(ω[j]^2+one(T))
        payoffT[j+1] = (exp(ω[j] * logStrike * 1im) * (estrike / ω[j] - estrike * (ω[j] + 1im) / ((ω[j])^2 + one(T))) - exp(ω[j] * a * 1im) * (estrike / ω[j] - ea * (ω[j] + 1im) / ((ω[j])^2 + one(T)))) * (-1im)
    end
    payoffJ = payoffT[J+1]
    payoffT[1] = (estrike*(logStrike-a)-(estrike-ea))/2
    payoffT[J+1] /= 2 #necessary as trapezoidal is on parseval identity, not an expansion.
    fft!(payoffT)
    ukz = payoffT
    for k = 1:κ
        uk[k] = real(ukz[k+1])/J
    end
    for k = -κ+2:0
        uk[2κ+k-1] = real(ukz[N+k]) / J
    end
    uk[2κ] = real(ukz[1]) / J
    if Order == 1
        factor = piHigh/(12*J^2)
        term = (-1im * (logStrike*estrike*exp(1im* ω[J] * logStrike) - a*estrike*exp(1im* ω[J] * a))/ω[J] - (one(T) - 1im*ω[J])*(logStrike*estrike*exp(1im* ω[J] * logStrike)-a*ea*exp(1im* ω[J] * a))/(ω[J]^2+one(T)))
        term -= -estrike*(exp(1im* ω[J] * logStrike)-exp(1im* ω[J] * a))/ω[J]^2 - (one(T) - 1im*ω[J])^2* (estrike*exp(1im* ω[J] * logStrike)-ea*exp(1im* ω[J] * a))/(ω[J]^2+one(T))^2 
        term *= twom  
        for k = 1:κ
            uk[k] += imag(-k*payoffJ + term)*factor * (-one(T))^k
        end
        for k = -κ+1:0
            uk[2κ+k]+= imag(-k*payoffJ + term)*factor * (-one(T))^k
        end    
    end
end
function calculate(calculator::EulerMaclaurinSlowPayoffCalculator{N}, p::SwiftCharFuncPricer{T}, strike, f, J, useVaryingJ) where {T,N}
    uk = p.uk
    m = p.m
    a = -p.c
    κ = p.k1
    ea = exp(a)
    piHigh = pi #  piHigh = const_pi(cf)
    logStrike = log(strike / f)
    estrike = strike / f
    twom = 2^m
    for k = -κ+1:κ
        ki = if k > 0
            k
        else
            2κ + k
        end
        if useVaryingJ
            ln2J = ceil(Int, log2(twom * p.c + abs(k)))    # the paper advise log2(pi*κ) because of particular series expansion. log2(κ) is sufficient for FFT.    
            J = 2^ln2J * 2
        end
        ω = @. (((1:J)) * piHigh / J)
        weights = ones(T, length(ω))
        weights[end] /= 2
        trap = ((estrike * (logStrike - a) - (estrike - ea)) / 2 + sum([wj * real(exp(-ωj * k * 1im) * ((exp(ωj * twom * logStrike * 1im) - exp(ωj * twom * a * 1im)) * estrike / (ωj * twom * 1im) - (exp(ωj * twom * logStrike * 1im + logStrike) - exp(ωj * twom * a * 1im + a)) / (ωj * twom * 1im + one(T)))) for (wj, ωj) = zip(weights, ω)])) / J
        if N == 1
            integrand = function (y)
                (twom * y - k) * (estrike - exp(y)) * sin(piHigh * (twom * y - k))
            end
            trap += piHigh / (12 * J^2) * integrateSimpsonGG(integrand, a, logStrike, 1e-15, maxRecursionDepth=22)

            #todo rederive explicit formula using integration by parts and formula for int estrike-ey sin.
            # cim = piHigh * twom
            # sina, cosa = sincos(cim * a)
            # sinb, cosb = sincos(cim * logStrike)
            # is = -estrike*(cosb+cim*sinb)/(cim*(1+cim*cim)) + estrike*cosa/cim + ea*(sina-cim*cosa)/(1+cim*cim)
            # cim2 = cim^2
            # cim3 = cim^3
            # cim4 = cim^4
            # d = -estrike*(((cim4+cim2)*logStrike-3*cim2-1)*sinb+((cim3+cim)*logStrike+2*cim3)*cosb+(cim4+2*cim2+1)*sina-a*cim*(cim4+2*cim2+1)*cosa) - ea*((-(1+a)*cim4+(1-a)*cim2)*sina+(a*cim4+(a-2)*cim2)*cim*cosa)
            # d /= -(cim * (cim4 + cim2*2 + 1))
            # denom = (12 * J^2)
            # ratios = piHigh / denom * is
            # ratiod = d / denom
            #         trap -= (-1)^k * ( k  * ratios + ratiod)

        end
        uk[ki] = trap
    end
    #seems much worse than midpoint on Jp.
end

function calculate(calculator::SimpsonEulerMaclaurinPayoffCalculator{0}, p::SwiftCharFuncPricer{T}, strike, f, Jp, useVaryingJ) where {T}
    uk = p.uk
    m = p.m
    a = -p.c
    κ = p.k1
    ea = exp(a)
    piHigh = pi #  piHigh = const_pi(cf)
    logStrike = log(strike / f)
    estrike = strike / f
    twom = 2^m
    J = Jp >> 1
    for k = -κ+1:κ
        ki = if k > 0
            k
        else
            2κ + k
        end
        if useVaryingJ
            ln2J = ceil(Int, log2(abs(k)))    # the paper advise log2(pi*κ) because of particular series expansion. log2(κ) is sufficient for FFT.    
            J = 2^ln2J
        end
        ω = @. (((1:J)) * piHigh / J)
        weights = ones(T, length(ω))
        weights[end] /= 2
        trap = ((estrike * (logStrike - a) - (estrike - ea)) / 2 + sum([wj * real(exp(-ωj * k * 1im) * ((exp(ωj * twom * logStrike * 1im) - exp(ωj * twom * a * 1im)) * estrike / (ωj * twom * 1im) - (exp(ωj * twom * logStrike * 1im + logStrike) - exp(ωj * twom * a * 1im + a)) / (ωj * twom * 1im + one(T)))) for (wj, ωj) = zip(weights, ω)])) / J
        ω = @. (((1:J) - 1 / 2) * piHigh / J)
        midp = (sum([real(exp(-ωj * k * 1im) * ((exp(ωj * twom * logStrike * 1im) - exp(ωj * twom * a * 1im)) * estrike / (ωj * twom * 1im) - (exp(ωj * twom * logStrike * 1im + logStrike) - exp(ωj * twom * a * 1im + a)) / (ωj * twom * 1im + one(T)))) for ωj = ω])) / J
        uk[ki] = (midp + 2 * midp) / 3
    end
    #seems much worse than midpoint on Jp.
end

@enum Rule begin
    MidPoint
    Trapezoidal
    Simpson
    Boole
end
struct IntegralPayoffCalculator <: PayoffCoeffCalculator
    rule::Rule
end

function calculate(calculator::IntegralPayoffCalculator, p::SwiftCharFuncPricer{T}, strike, f, J, useVaryingJ) where {T}
    uk = p.uk
    m = p.m
    a = -p.c
    κ = p.k1
    ea = exp(a)
    piHigh = pi #  piHigh = const_pi(cf)
    logStrike = log(strike / f)
    estrike = strike / f
    twom = 2^m
    for k = -κ+1:κ
        integrand = function (y)
            (estrike - exp(y)) * sinc((twom * y - k))
        end
        ki = if k > 0
            k
        else
            2κ + k
        end
        if useVaryingJ
            ln2J = ceil(Int, log2(abs(k)))    # the paper advise log2(pi*κ) because of particular series expansion. log2(κ) is sufficient for FFT.    
            J = 2^ln2J
        end
        uk[ki] = if calculator.rule == MidPoint
            mid(integrand, a, logStrike, J)
        elseif calculator.rule == Simpson
            simpson(integrand, a, logStrike, J)
        elseif calculator.rule == Boole
            boole(integrand, a, logStrike, J)
        elseif calculator.rule == Trapezoidal
            trap(integrand, a, logStrike, J)
        end
    end
end

function priceEuropean(
    p::SwiftCharFuncPricer{T},
    isCall::Bool,
    strike::T,
    forward::T,
    τ::T,
    discountDf::T; payoffCalculator=VietaPayoffCalculator(), J=p.j, useVaryingJ=false
) where {T}
    if τ != p.τ
        throw(DomainError(τ, string("maturity is different from pricer maturity ", p.τ)))
    end
    local pricePut
    x = log(forward / strike)
    if x >= p.c
        pricePut = 0
    elseif x <= -p.c
        pricePut = discountDf * (strike - forward)
    else
        uk = p.uk
        m = p.m
        f = forward

        twom2 = 2^(m / 2)
        calculate(payoffCalculator, p, strike, f, J, useVaryingJ)
        sumPut = dot(p.cl, uk)
        pricePut = discountDf * f * sumPut * twom2
    end
    if isCall
        return pricePut + discountDf * (forward - strike)
    end
    return pricePut
end

function priceDigital(
    p::SwiftCharFuncPricer{T},
    isCall::Bool,
    strike::T,
    forward::T,
    τ::T,
    discountDf::T;
    payoffCalculator=VietaDigitalPayoffCalculator(), J=p.j,
) where {T}
    if τ != p.τ
        throw(DomainError(τ, string("maturity is different from pricer maturity ", p.τ)))
    end
    local pricePut
    x = log(forward / strike)
    if x >= p.c
        pricePut = 0
    elseif x <= -p.c
        pricePut = discountDf
    else   
        uk = p.uk
        m = p.m
        f = forward

        twom2 = 2^(m / 2)
        calculate(payoffCalculator, p, strike, f, J)
        sumPut = dot(p.cl, uk)
        pricePut = discountDf * sumPut * twom2
    end
    if isCall
        return -pricePut + discountDf
    end
    return pricePut
end
