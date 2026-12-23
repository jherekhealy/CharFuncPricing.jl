export NIGParams
#Normal inverse Gaussian process of Barndorff-Nielsen (1997), with the martingale drift: for X_τ = log(F_τ/F),
#log φ(u) = iuωτ + δτ(√(α² - β²) - √(α² - (β + iu)²)), ω such that φ(-i) = 1, requiring α > |β| and α > |β + 1|.
#Its large-time smile is exactly an SVI smile.
struct NIGParams{T}
    α::T
    β::T
    δ::T
    ω::T
    function NIGParams(α::T, β::T, δ::T) where {T}
        if !(α > abs(β) && α > abs(β + 1)) || !(δ > 0)
            throw(DomainError((α, β, δ), "NIG parameters must satisfy α > |β|, α > |β + 1| and δ > 0"))
        end
        return new{T}(α, β, δ, -δ * (sqrt(α^2 - β^2) - sqrt(α^2 - (β + 1)^2)))
    end
end
NIGParams(α, β, δ) = NIGParams(promote(α, β, δ)...)

DefaultCharFunc(params::NIGParams{T}) where {T} = DefaultCharFunc{NIGParams{T},Complex{T}}(params)

@inline function evaluateCharFunc(p::CharFunc{NIGParams{T},CR}, z::CT, τ::TT) where {T,CR,CT,TT}
    return exp(evaluateLogCharFunc(p, z, τ))
end

#the principal square root is the analytic continuation on the strip -α - β < Im z < α - β, which contains the Lewis contour
function evaluateLogCharFunc(cf::CharFunc{NIGParams{T},CR}, z::CT, τ::TT) where {T,CR,CT,TT}
    p = model(cf)
    iz = oneim(cf) * z
    return iz * p.ω * τ + p.δ * τ * (sqrt(p.α^2 - p.β^2) - sqrt(p.α^2 - (p.β + iz)^2))
end

computeCumulants(cf::CharFunc{NIGParams{T},CR}, τ::TT) where {T,CR,TT} = computeCumulants(model(cf), τ)

computeCumulants(p::NIGParams{T}, τ::TT) where {T,TT} = tiltedCumulants(p, zero(τ), τ)

#K(s) = ωτs + δτ(√(α² - β²) - √(α² - (β + s)²)) for |β + s| < α: a tilt by s shifts β to β + s in the derivatives.
#The cumulants of the density at s = 0, of the Esscher tilted density at s equal to the tilt.
function tiltedCumulants(p::NIGParams, s, τ)
    b = p.β + s
    γ = sqrt(p.α^2 - b^2)
    c1 = (p.ω + p.δ * b / γ) * τ
    c2 = p.δ * p.α^2 / γ^3 * τ
    c4 = 3 * p.δ * p.α^2 * (p.α^2 + 4 * b^2) / γ^7 * τ
    return c1, c2, c4
end

#|φ(u - i/2)| ~ exp(δτ(√(α² - β²) - u)) for large u: the integrand |φ(u - i/2)|/(u² + 1/4) is below tol at u solving
#δτ u + 2 log u = δτ √(α² - β²) - log tol, by the Lambert W function; at least 10, at most 1/√tol
function computeTruncation(cf::CharFunc{NIGParams{T1}}, τ::T, tol::T) where {T,T1}
    p = model(cf)
    a = ForwardDiff.value(p.δ * τ)
    c = ForwardDiff.value(p.δ * τ * sqrt(p.α^2 - p.β^2)) - log(tol)
    u = 2 / a * T(lambertW(Float64(a / 2 * exp(c / 2))))
    return clamp(u, T(10), 1 / sqrt(tol))
end

asymptoticLogOrder(model::NIGParams{T}) where {T} = one(T)
