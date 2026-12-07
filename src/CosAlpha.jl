export CosAlphaCharFuncPricer, makeCosAlphaCharFuncPricer, priceEuropean

"""COS pricer using a normalized Esscher tilted density and covered-call payoff."""
struct CosAlphaCharFuncPricer{T}
    τ::T
    a::T
    b::T
    α::T
    uk::Vector{T}
    phi::Vector{Complex{T}}
    normalizer::Complex{T}
    u::Vector{T}
    q1inv::Vector{Complex{T}}
    q2inv::Vector{Complex{T}}
    low1::Vector{Complex{T}}
    high1::Vector{Complex{T}}
    low2::Vector{Complex{T}}
    high2::Vector{Complex{T}}
    pi::T
end

function makeCosAlphaCharFuncPricer(cf::CharFunc{MAINT,CR}, τ::T, m::Int,
        l::Int, α::T) where {T,CR,MAINT}
    0 < α <= 1 || throw(DomainError(α, "the Esscher tilt must lie in (0, 1]"))
    tilted = EsscherCharFunc(cf, α, τ)
    c1, c2, c4 = computeCumulants(tilted, τ)
    c2 = abs(c2) + sqrt(abs(c4))
    a = c1 - l * sqrt(c2)
    b = c1 + l * sqrt(c2)
    piHigh = const_pi(cf)
    u = (0:m) .* piHigh ./ (b - a)
    norm = tilted.normalizer
    phiz = map(w -> evaluateCharFunc(cf, w - im * α, τ) / norm, u)
    phi = @. phiz * exp(-im * u * a)
    q1inv = @. inv(1 - α + im * u)
    q2inv = @. inv(-α + im * u)
    low1 = @. exp((1 - α) * a) * q1inv
    high1 = @. exp((1 - α) * b + im * u * (b - a)) * q1inv
    low2 = @. exp(-α * a) * q2inv
    high2 = @. exp(-α * b + im * u * (b - a)) * q2inv
    return CosAlphaCharFuncPricer{T}(τ, a, b, α, zeros(T, m), phi, norm,
        u, q1inv, q2inv, low1, high1, low2, high2, piHigh)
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
        integ = if α == one(T) && iszero(u)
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
            s, c = sincos(phase)
            osc = complex(c, s)
            real(dampedRatio * osc * (p.q1inv[k] - p.q2inv[k]) -
                p.low1[k] + ratio * p.high2[k])
        end
        weight = k == 1 ? one(T) / 2 : one(T)
        expansion += weight * real(p.phi[k]) * integ
    end
    expectation = 2 * expansion / width
    coveredCall = discountDf * forward * (1 - real(p.normalizer) * expectation)
    put = coveredCall + discountDf * (strike - forward)
    return isCall ? put + discountDf * (forward - strike) : put
end
