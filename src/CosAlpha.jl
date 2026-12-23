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
    tilted = EsscherCharFunc(cf, α, τ)
    #the pricer works in the promoted type of the interval and of the characteristic function (e.g. dual numbers for AD)
    S = promote_type(T, typeof(a), typeof(b), real(typeof(tilted.normalizer)))
    return makeCosAlphaCharFuncPricer(tilted, cf, S(τ), m, S(a), S(b), S(α))
end

function makeCosAlphaCharFuncPricer(tilted, cf::CharFunc, τ::T, m::Int,
        a::T, b::T, α::T) where {T}
    a < b || throw(DomainError((a, b), "the COS interval must have positive width"))
    piHigh = const_pi(cf)
    u = (0:m) .* piHigh ./ (b - a)
    norm = tilted.normalizer
    invNorm = inv(norm)
    phi = map(w -> evaluateCharFunc(cf, w - im * α, τ) * invNorm * cis(-w * a), u)
    low1 = similar(phi)
    high1 = similar(phi)
    low2 = similar(phi)
    high2 = similar(phi)
    # the exponentials of the bounds do not depend on the term; cis(u (b - a)) is shared by high1 and high2
    ea1, eb1 = exp((one(T) - α) * a), exp((one(T) - α) * b)
    ea2, eb2 = exp(-α * a), exp(-α * b)
    if α == T(0.5)
        # At the half tilt, 1/q1 - 1/q2 = 1/(u^2 + 1/4), exactly real, and 1/q1, 1/q2 share that denominator.
        qdiff = similar(u)
        @inbounds for k in eachindex(u)
            uk = u[k]
            d = inv(uk^2 + T(0.25))
            qdiff[k] = d
            q1inv = complex(one(T) - α, -uk) * d
            q2inv = complex(-α, -uk) * d
            c = cis(uk * (b - a))
            low1[k] = ea1 * q1inv
            high1[k] = eb1 * c * q1inv
            low2[k] = ea2 * q2inv
            high2[k] = eb2 * c * q2inv
        end
        kernel = CosAlphaHalfTilt()
    else
        qdiff = similar(phi)
        @inbounds for k in eachindex(u)
            uk = u[k]
            q1inv = inv(complex(one(T) - α, uk))
            q2inv = inv(complex(-α, uk))
            c = cis(uk * (b - a))
            qdiff[k] = q1inv - q2inv
            low1[k] = ea1 * q1inv
            high1[k] = eb1 * c * q1inv
            low2[k] = ea2 * q2inv
            high2[k] = eb2 * c * q2inv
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
                                       maxM=8192, strict=false, rule=:checked)

Choose the COS interval from the cumulants of the Esscher-tilted characteristic
function and the term count from the simple asymptotic rule based on `cinf` and
Lambert-W. `relStrike` bounds the normalized damped payoff: for `r=K/F` the bound
is `r^(1-α)`. The adaptive tolerance is scaled by this bound. For one pricer
serving several strikes, pass the maximum bound over that strike set. This rule
requires the model to define `cinf(model(cf), τ)`. If the estimated term count
exceeds `maxM`, it is capped unless `strict=true`, which throws instead.

`rule=:checked` (default) estimates the tail of the series with the
`1/u²` decay of the payoff coefficients, `(2/π) exp(-c∞ u)/(c∞ u²) = tol`, which does not depend on the interval width,
then increases the cut-off frequency `u` by 20% steps until the computed `|ψ(u)| ≤ (π/2) tol u`. The decay rate is
`adaptiveDecayRate(model, τ)`, the exact rate for piecewise-constant Heston. It is more accurate and cheaper than the
former rule, `rule=:simple`, which solves `2/(Nπ) exp(-c∞ Nπ/w) = tol` with `cinf` (its error depends on the interval width).
"""
function makeAdaptiveCosAlphaCharFuncPricer(cf::CharFunc{MAINT,CR}, τ::T;
        α::Real=0.5, tol::Real=1e-8, relStrike::Real=1.0, L::Real=8.0,
        maxM::Int=8192,
        cumulantMethod=:auto, strict::Bool=false, rule::Symbol=:checked) where {T,CR,MAINT}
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
    m = adaptiveCosTermCount(cf, tilted, τ, α, tol, relStrike, width, maxM, strict, rule)
    return makeCosAlphaCharFuncPricer(cf, τ, m, c1-width, c1+width, α)
end

"""Number of COS terms of the adaptive rule `rule` on an interval of half-width `width` (see `makeAdaptiveCosAlphaCharFuncPricer`)."""
function adaptiveCosTermCount(cf::CharFunc, tilted, τ::T, α::T, tol::T, relStrike::T, width, maxM::Int, strict::Bool, rule::Symbol) where {T}
    c∞ = rule == :simple ? cinf(model(cf), τ) : adaptiveDecayRate(model(cf), τ)
    c∞value = ForwardDiff.value(c∞)
    c∞value > zero(c∞value) || throw(DomainError(c∞, "the simple adaptive term rule requires positive cinf"))
    effectiveTol = tol / relStrike
    widthValue = Float64(ForwardDiff.value(width))
    c∞value = Float64(c∞value)
    mEstimate = if rule == :simple
        lambertArg = 2 * c∞value / (Float64(effectiveTol) * (2 * widthValue))
        ceil(Int, 2 * widthValue / (c∞value * pi) * lambertW(lambertArg))
    elseif rule == :checked
        ϵ = Float64(effectiveTol)
        u = 2 / c∞value * lambertW(sqrt(c∞value / (2pi * ϵ)))
        uMax = maxM * pi / (2 * widthValue)
        M = abs(ForwardDiff.value(tilted.normalizer))
        while u < uMax && abs(ForwardDiff.value(evaluateCharFunc(cf, u - im * ForwardDiff.value(α), τ))) / M > pi / 2 * ϵ * u
            u *= 1.2
        end
        ceil(Int, min(u, 4 * uMax) * 2 * widthValue / pi)
    else
        throw(ArgumentError("unknown adaptive rule $rule, expected :simple or :checked"))
    end
    mEstimate = max(32, mEstimate)
    strict && mEstimate > maxM && throw(ArgumentError(
        "adaptive COS estimates $mEstimate terms, above maxM=$maxM; increase maxM or set strict=false"))
    return min(maxM, max(32, mEstimate))
end

"""
    adaptiveDecayRate(model, τ)

Rate `c` of the asymptotic decay `|ϕ(u - iα)| ~ exp(-c u)` used by the adaptive COS rule: `cinf` by default.
"""
adaptiveDecayRate(params, τ) = cinf(params, τ)

function priceEuropean(p::CosAlphaCharFuncPricer{T}, isCall::Bool, strike::Real,
        forward::Real, τ::Real, discountDf::Real) where {T}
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
