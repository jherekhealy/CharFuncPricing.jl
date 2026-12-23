export CGMYParams, evaluateCharFunc, evaluateLogCharFunc, computeCumulants
import SpecialFunctions: gamma
struct CGMYParams{T}
    C::T
    G::T
    M::T
    Y::T
    σ::T
    ω::T
    CGMYParams(C::T, G::T, M::T, Y::T) where {T} = new{T}(C, G, M, Y, zero(T), driftCorrection(C, G, M, Y))
    CGMYParams(C::T, G::T, M::T, Y::T, σ::T) where {T} = new{T}(C, G, M, Y, σ, driftCorrection(C, G, M, Y) - σ^2 / 2) #martingale: φ(-i) = 1
end

asymptoticLogOrder(model::CGMYParams{T}) where {T} = model.Y

#truncation of the Fourier integral of Filon: log|φ(u)| ~ -σ²τu²/2 - c|u|^Y + d only for |u| well beyond G and M, with a
#constant d that may be large (and singular at Y = 1): the first u, growing geometrically from 10, where the integrand
#|φ(u - i/2)|/(u² + 1/4) is below tol (|φ| decreases in |u|), at most 1/√tol
function computeTruncation(cf::CharFunc{CGMYParams{T1}}, τ::T, tol::T) where {T,T1}
    u, umax = T(10), 1 / sqrt(tol)
    while u < umax && abs(evaluateCharFunc(cf, u - oneim(cf) / 2, τ)) / (u^2 + one(T) / 4) > tol
        u *= T(1.25)
    end
    return min(u, umax)
end

DefaultCharFunc(params::CGMYParams{Float64}) = DefaultCharFunc{CGMYParams{Float64},Complex{Float64}}(params)
DefaultCharFunc(params::CGMYParams{T}) where {T} = DefaultCharFunc{CGMYParams{T},Complex{T}}(params)

@inline function evaluateCharFunc(p::CharFunc{CGMYParams{T},CR}, z::CT, τ::TT) where {T,CR,CT,TT}
    return exp(evaluateLogCharFunc(p, z, τ))
end


function evaluateLogCharFunc(cf::CharFunc{CGMYParams{T},CR}, z::CT, τ::TT) where {T,CR,CT,TT}
    p = model(cf)
    σ = p.σ
    cc1 = oneim(cf)
    iz = cc1 * z
    q = p.ω
    return iz * q * τ - (z * σ)^2 * τ / 2 + p.C * τ * gammaBracket(p.Y, p.M - iz, p.M, p.G + iz, p.G)
end

function computeCumulants(cf::CharFunc{CGMYParams{T},CR}, τ::TT) where {T,CR,TT}
    return computeCumulants(model(cf), τ)
end

computeCumulants(p::CGMYParams{T}, τ::TT) where {T,TT} = tiltedCumulants(p, zero(τ), τ)

#K(s) = ωτs + σ²τs²/2 + CτΓ(-Y)((M-s)^Y - M^Y + (G+s)^Y - G^Y) for -G < s < M; its n-th derivative involves
#Y(Y-1)...(Y-n+1)Γ(-Y) = (-1)ⁿ Γ(n-Y): the cumulants of the density at s = 0, of the Esscher tilted density at s = α
function tiltedCumulants(p::CGMYParams, s, τ)
    m, g = p.M - s, p.G + s
    ε = p.Y - 1 #Γ(1-Y)(m^(Y-1) - g^(Y-1)) = -Γ(2-Y)(m^ε - g^ε)/ε, without the cancellation at Y = 1
    c1 = (p.ω + p.σ^2 * s) * τ - p.C * τ * gamma(2 - p.Y) * (expm1Ratio(ε, log(m)) - expm1Ratio(ε, log(g)))
    c2 = p.σ^2 * τ + p.C * τ * gamma(2 - p.Y) * (m^(p.Y - 2) + g^(p.Y - 2))
    c4 = p.C * τ * gamma(4 - p.Y) * (m^(p.Y - 4) + g^(p.Y - 4))
    return c1, c2, c4
end

driftCorrection(p::CGMYParams{T}) where {T} = driftCorrection(p.C, p.G, p.M, p.Y)
driftCorrection(C::T, G::T, M::T, Y::T) where {T} = -C * gammaBracket(Y, M - one(T), M, G + one(T), G)

#expm1(εL)/ε, by its series for small εL (exact at ε = 0, and with the derivatives towards ε, e.g. dual numbers)
@inline function expm1Ratio(ε, L)
    x = ε * L
    if abs(ForwardDiff.value(real(x))) + abs(ForwardDiff.value(imag(x))) < 1e-4
        return L * (1 + x / 2 * (1 + x / 3 * (1 + x / 4 * (1 + x / 5))))
    end
    return expm1(x) / ε
end
#Γ(-Y) (a^Y - b^Y + c^Y - d^Y) for a - b + c - d = 0. Γ(-Y) = Γ(2-Y)/(Y(Y-1)) has a pole at Y = 1 where the bracket vanishes:
#with ε = Y - 1, x^Y = x + x expm1(ε log x), the bracket is ε Σ ± x expm1(ε log x)/ε, evaluated without cancellation
#(the direct formula loses about 1e-8 in log φ at Y = 1 ± 1e-5 and fails at Y = 1).
@inline function gammaBracket(Y, a, b, c, d)
    ε = Y - 1
    s = a * expm1Ratio(ε, log(a)) - b * expm1Ratio(ε, log(b)) + c * expm1Ratio(ε, log(c)) - d * expm1Ratio(ε, log(d))
    return gamma(2 - Y) / Y * s
end