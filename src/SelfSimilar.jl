export SelfSimilarParams
#Self-similar additive process (Sato process) built from the law at unit time of a Lévy model (Carr, Geman, Madan and Yor 2007):
#X_τ has the law of τ^γ X_1, so that log φ_τ(z) = ℓ(τ^γ z) - iz ℓ(-iτ^γ), with ℓ the log characteristic function of the
#Lévy model at time 1. The second term is the martingale correction (the drift of the Lévy model cancels out).
#The skew decays as τ^(-γ) and the at-the-money variance as τ^(2γ - 1), instead of 1/√τ and flat for the Lévy process (γ = 1/2).
#The exponential moment E[exp(τ^γ X_1)] must be finite at every maturity, e.g. M > τ^γ for CGMY, α > β + τ^γ for NIG.
#The law at unit time must be self-decomposable for X to be an additive process (CGMY, NIG, VG are).
struct SelfSimilarParams{M,T}
    levy::M
    γ::T
end

DefaultCharFunc(params::SelfSimilarParams{M,T}) where {M,T} = DefaultCharFunc{SelfSimilarParams{M,T},Complex{T}}(params)

levyCharFunc(p::SelfSimilarParams{M,T}) where {M,T} = DefaultCharFunc(p.levy)
unitTime(p::SelfSimilarParams{M,T}) where {M,T} = one(T)

@inline function evaluateCharFunc(p::CharFunc{SelfSimilarParams{M,T},CR}, z::CT, τ::TT) where {M,T,CR,CT,TT}
    return exp(evaluateLogCharFunc(p, z, τ))
end

function evaluateLogCharFunc(cf::CharFunc{SelfSimilarParams{M,T},CR}, z::CT, τ::TT) where {M,T,CR,CT,TT}
    p = model(cf)
    base = levyCharFunc(p)
    s = τ^p.γ
    cc1 = oneim(cf)
    ℓs = real(evaluateLogCharFunc(base, -cc1 * s, unitTime(p))) #log E[exp(τ^γ X_1)]
    return evaluateLogCharFunc(base, s * z, unitTime(p)) - cc1 * z * ℓs
end

#κ_n(X_τ) = τ^(nγ) κ_n(X_1) for n >= 2, and the first cumulant from the martingale correction
function computeCumulants(cf::CharFunc{SelfSimilarParams{M,T},CR}, τ::TT) where {M,T,CR,TT}
    p = model(cf)
    base = levyCharFunc(p)
    s = τ^p.γ
    c1, c2, c4 = computeCumulants(base, unitTime(p))
    ℓs = real(evaluateLogCharFunc(base, -oneim(cf) * s, unitTime(p)))
    return s * c1 - ℓs, s^2 * c2, s^4 * c4
end

#the first u, growing geometrically from 10, where the integrand |φ(u - i/2)|/(u² + 1/4) is below tol, at most 1/√tol
#(|φ| decreases in |u| for the usual Lévy models)
function computeTruncation(cf::CharFunc{SelfSimilarParams{M,T1}}, τ::T, tol::T) where {M,T,T1}
    u, umax = T(10), 1 / sqrt(tol)
    while u < umax && ForwardDiff.value(abs(evaluateCharFunc(cf, u - oneim(cf) / 2, τ))) / (u^2 + one(T) / 4) > tol
        u *= T(1.25)
    end
    return min(u, umax)
end

asymptoticLogOrder(model::SelfSimilarParams) = asymptoticLogOrder(model.levy)
