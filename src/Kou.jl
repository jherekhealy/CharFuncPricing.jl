export KouParams, HestonKouParams
#Double exponential jump diffusion of Kou (2002): log-jumps J of density pUp η₁ exp(-η₁ x) for x > 0 and (1-pUp) η₂ exp(η₂ x)
#for x < 0, at the rate λ, compensated so that the forward is a martingale (η₁ > 1). KouParams adds a constant volatility σ,
#HestonKouParams the stochastic variance of Heston, independent of the jumps. The characteristic function and the cumulants
#are those of JumpDiffusion.jl, from the jump law below.
struct KouParams{T}
    σ::T
    λ::T
    pUp::T
    η1::T
    η2::T
    function KouParams(σ::T, λ::T, pUp::T, η1::T, η2::T) where {T}
        η1 > 1 || throw(DomainError(η1, "η1 must be larger than 1 for a finite forward"))
        new{T}(σ, λ, pUp, η1, η2)
    end
end

struct HestonKouParams{T}
    heston::HestonParams{T}
    λ::T
    pUp::T
    η1::T
    η2::T
    function HestonKouParams(heston::HestonParams{T}, λ::T, pUp::T, η1::T, η2::T) where {T}
        η1 > 1 || throw(DomainError(η1, "η1 must be larger than 1 for a finite forward"))
        new{T}(heston, λ, pUp, η1, η2)
    end
end

const KouJumps{T} = Union{KouParams{T},HestonKouParams{T}}

#E[exp(iz J)] and E[exp(J)] - 1
@inline jumpTransform(p::KouJumps, iz) = p.pUp * p.η1 / (p.η1 - iz) + (1 - p.pUp) * p.η2 / (p.η2 + iz)
@inline jumpCompensator(p::KouJumps) = p.pUp * p.η1 / (p.η1 - 1) + (1 - p.pUp) * p.η2 / (p.η2 + 1) - 1

#M', M'' and M'''' at -η₂ < s < η₁ of the jump mgf M(s) = pUp η₁/(η₁ - s) + (1-pUp) η₂/(η₂ + s):
#M⁽ⁿ⁾(s) = n! (pUp η₁/(η₁ - s)ⁿ⁺¹ + (-1)ⁿ (1-pUp) η₂/(η₂ + s)ⁿ⁺¹), the moments E[Jⁿ] at s = 0
function jumpMgfDerivatives(p::KouJumps, s)
    a, b = 1 / (p.η1 - s), 1 / (p.η2 + s)
    up, down = p.pUp * p.η1 * a, (1 - p.pUp) * p.η2 * b
    return up * a - down * b, 2 * (up * a^2 + down * b^2), 24 * (up * a^4 + down * b^4)
end
