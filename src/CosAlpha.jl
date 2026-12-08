export CosAlphaCharFuncPricer, makeCosAlphaCharFuncPricer, makeAdaptiveCosAlphaCharFuncPricer, priceEuropean

"""COS pricer using a normalized Esscher tilted density and covered-call payoff."""
struct CosAlphaHalfTilt end
struct CosAlphaGeneralTilt end

struct CosAlphaCharFuncPricer{T,Q,K}
    τ::T
    a::T
    b::T
    α::T
    uk::Vector{T}
    phi::Vector{Complex{T}}
    normalizer::Complex{T}
    u::Vector{T}
    qdiff::Vector{Q}
    low1::Vector{Complex{T}}
    high1::Vector{Complex{T}}
    low2::Vector{Complex{T}}
    high2::Vector{Complex{T}}
    pi::T
end

@inline function cosAlphaMiddle(p::CosAlphaCharFuncPricer{T,Q,CosAlphaHalfTilt},
        k, phase, dampedRatio, ratio) where {T,Q}
    return dampedRatio * cos(phase) * p.qdiff[k] -
        real(p.low1[k]) + ratio * real(p.high2[k])
end

@inline function cosAlphaMiddle(p::CosAlphaCharFuncPricer{T,Q,CosAlphaGeneralTilt},
        k, phase, dampedRatio, ratio) where {T,Q}
    s, c = sincos(phase)
    return real(dampedRatio * complex(c, s) * p.qdiff[k] -
        p.low1[k] + ratio * p.high2[k])
end

function makeCosAlphaCharFuncPricer(cf::CharFunc{MAINT,CR}, τ::T, m::Int,
        l::Real, α::T; cumulantMethod=:auto) where {T,CR,MAINT}
    0 <= α <= 1 || throw(DomainError(α, "the Esscher tilt must lie in [0, 1]"))
    tilted = EsscherCharFunc(cf, α, τ)
    c1, c2, c4 = computeCumulants(tilted, τ; method=cumulantMethod)
    c2 = abs(c2) + sqrt(abs(c4))
    radius = T(l) * sqrt(c2)
    a = c1 - radius
    b = c1 + radius
    return makeCosAlphaCharFuncPricer(cf, τ, m, a, b, α)
end

"""Build tilted COS with explicitly selected log-return interval endpoints."""
function makeCosAlphaCharFuncPricer(cf::CharFunc{MAINT,CR}, τ::T, m::Int,
        a::Real, b::Real, α::T) where {T,CR,MAINT}
    0 <= α <= 1 || throw(DomainError(α, "the Esscher tilt must lie in [0, 1]"))
    a, b = T(a), T(b)
    a < b || throw(DomainError((a, b), "the COS interval must have positive width"))
    tilted = EsscherCharFunc(cf, α, τ)
    piHigh = const_pi(cf)
    u = (0:m) .* piHigh ./ (b - a)
    norm = tilted.normalizer
    phiz = map(w -> evaluateCharFunc(cf, w - im * α, τ) / norm, u)
    phi = @. phiz * exp(-im * u * a)
    low1 = similar(phi)
    high1 = similar(phi)
    low2 = similar(phi)
    high2 = similar(phi)
    if α == T(0.5)
        # At the half tilt, 1/q1 - 1/q2 = 1/(u^2 + 1/4), exactly real.
        qdiff = similar(u)
        @inbounds for k in eachindex(u)
            uk = u[k]
            q1 = complex(one(T) - α, uk)
            q2 = complex(-α, uk)
            qdiff[k] = inv(uk^2 + T(0.25))
            low1[k] = exp((one(T) - α) * a) / q1
            high1[k] = exp((one(T) - α) * b + im * uk * (b - a)) / q1
            low2[k] = exp(-α * a) / q2
            high2[k] = exp(-α * b + im * uk * (b - a)) / q2
        end
        kernel = CosAlphaHalfTilt()
    else
        qdiff = similar(phi)
        @inbounds for k in eachindex(u)
            uk = u[k]
            q1inv = inv(complex(one(T) - α, uk))
            q2inv = inv(complex(-α, uk))
            qdiff[k] = q1inv - q2inv
            low1[k] = exp((one(T) - α) * a) * q1inv
            high1[k] = exp((one(T) - α) * b + im * u[k] * (b - a)) * q1inv
            low2[k] = exp(-α * a) * q2inv
            high2[k] = exp(-α * b + im * u[k] * (b - a)) * q2inv
        end
        kernel = CosAlphaGeneralTilt()
    end
    return CosAlphaCharFuncPricer{T,eltype(qdiff),typeof(kernel)}(τ, a, b, α,
        zeros(T, m), phi, norm,
        u, qdiff, low1, high1, low2, high2, piHigh)
end

"""
    makeAdaptiveCosAlphaCharFuncPricer(cf, τ; α=0.5, tol=1e-8,
                                       relStrike=1.0, L=8,
                                       maxM=65536, strict=false)

Choose the COS interval from the cumulants of the Esscher-tilted characteristic
function and the term count from the simple asymptotic rule based on `cinf` and
Lambert-W. `relStrike` bounds the normalized damped payoff: for `r=K/F` the bound
is `r^(1-α)`. The adaptive tolerance is scaled by this bound. For one pricer
serving several strikes, pass the maximum bound over that strike set. This rule
requires the model to define `cinf(model(cf), τ)`. If the estimated term count
exceeds `maxM`, it is capped unless `strict=true`, which throws instead.
"""
function makeAdaptiveCosAlphaCharFuncPricer(cf::CharFunc{MAINT,CR}, τ::T;
        α::Real=0.5, tol::Real=1e-8, relStrike::Real=1.0, L::Real=8.0,
        maxM::Int=64*1024,
        cumulantMethod=:auto, strict::Bool=false) where {T,CR,MAINT}
    α, tol, relStrike = T(α), T(tol), T(relStrike)
    0 < α <= 1 || throw(DomainError(α, "the Esscher tilt must lie in (0, 1]"))
    tol > zero(T) || throw(DomainError(tol, "tol must be positive"))
    relStrike > zero(T) || throw(DomainError(relStrike, "relStrike must be positive"))
    L > 0 || throw(DomainError(L, "L must be positive"))
    maxM >= 32 || throw(DomainError(maxM, "maxM must be at least 32"))
    tilted = EsscherCharFunc(cf, α, τ)
    c1, c2, c4 = computeCumulants(tilted, τ; method=cumulantMethod)
    width = T(L) * sqrt(abs(c2) + sqrt(abs(c4)))
    width > zero(T) || throw(DomainError(width, "the adaptive COS interval has zero width"))
    c∞ = cinf(model(cf), τ)
    c∞value = ForwardDiff.value(c∞)
    c∞value > zero(c∞value) || throw(DomainError(c∞, "the simple adaptive term rule requires positive cinf"))
    effectiveTol = tol / relStrike
    widthValue = Float64(ForwardDiff.value(width))
    c∞value = Float64(c∞value)
    lambertArg = 2 * c∞value / (Float64(effectiveTol) * (2 * widthValue))
    mEstimate = ceil(Int, 2 * widthValue / (c∞value * pi) * lambertW(lambertArg))
    mEstimate = max(32, mEstimate)
    strict && mEstimate > maxM && throw(ArgumentError(
        "adaptive COS estimates $mEstimate terms, above maxM=$maxM; increase maxM or set strict=false"))
    m = min(maxM, max(32, mEstimate))
    return makeCosAlphaCharFuncPricer(cf, τ, m, c1-width, c1+width, α)
end

function priceEuropean(p::CosAlphaCharFuncPricer{T}, isCall::Bool, strike::T,
        forward::T, τ::T, discountDf::T) where {T}
    τ == p.τ || throw(DomainError(τ, "maturity is different from pricer maturity $(p.τ)"))
    a, b, α = p.a, p.b, p.α
    cut = log(strike / forward)
    lo1, hi1 = a, min(b, cut)
    lo2, hi2 = max(a, cut), b
    width = b - a
    ratio = strike / forward
    dampedRatio = exp((1 - α) * cut)
    expansion = zero(T)
    @inbounds for k in eachindex(p.uk)
        u = p.u[k]
        integ = if iszero(α) && iszero(u)
            if cut <= a
                ratio * (b - a)
            elseif cut >= b
                exp(b) - exp(a)
            else
                exp(cut) - exp(a) + ratio * (b - cut)
            end
        elseif α == one(T) && iszero(u)
            if cut <= a
                ratio * (exp(-a) - exp(-b))
            elseif cut >= b
                b - a
            else
                (cut - a) + ratio * (exp(-cut) - exp(-b))
            end
        elseif cut <= a
            ratio * real(p.high2[k] - p.low2[k])
        elseif cut >= b
            real(p.high1[k] - p.low1[k])
        else
            phase = u * (cut - a)
            cosAlphaMiddle(p, k, phase, dampedRatio, ratio)
        end
        weight = k == 1 ? one(T) / 2 : one(T)
        expansion += weight * real(p.phi[k]) * integ
    end
    expectation = 2 * expansion / width
    capRatio = real(p.normalizer) * expectation
    call = discountDf * forward * (1 - capRatio)
    put = discountDf * (strike - forward * capRatio)
    return isCall ? call : put
end
