export MertonParams, BatesParams
#Lognormal jumps of Merton (1976): log-jumps J ~ N(μJ, σJ²) at the rate λ, compensated so that the forward is a martingale.
#MertonParams adds a constant volatility σ, BatesParams the stochastic variance of Heston, independent of the jumps (Bates, 1996).
#The characteristic function and the cumulants are those of JumpDiffusion.jl, from the jump law below.
struct MertonParams{T}
    σ::T
    λ::T
    μJ::T
    σJ::T
    function MertonParams(σ::T, λ::T, μJ::T, σJ::T) where {T}
        λ >= 0 || throw(DomainError(λ, "the jump intensity must not be negative"))
        σJ >= 0 || throw(DomainError(σJ, "the volatility of the log-jumps must not be negative"))
        new{T}(σ, λ, μJ, σJ)
    end
end
MertonParams(σ, λ, μJ, σJ) = MertonParams(promote(σ, λ, μJ, σJ)...)

struct BatesParams{T}
    heston::HestonParams{T}
    λ::T
    μJ::T
    σJ::T
    function BatesParams(heston::HestonParams{T}, λ::T, μJ::T, σJ::T) where {T}
        λ >= 0 || throw(DomainError(λ, "the jump intensity must not be negative"))
        σJ >= 0 || throw(DomainError(σJ, "the volatility of the log-jumps must not be negative"))
        new{T}(heston, λ, μJ, σJ)
    end
end

const MertonJumps{T} = Union{MertonParams{T},BatesParams{T}}

#E[exp(iz J)] and E[exp(J)] - 1
@inline jumpTransform(p::MertonJumps, iz) = exp(iz * (p.μJ + iz * p.σJ^2 / 2))
@inline jumpCompensator(p::MertonJumps) = expm1(p.μJ + p.σJ^2 / 2)

#M', M'' and M'''' of the jump mgf M(s) = exp(μJ s + σJ² s²/2): M times the moments of N(μJ + σJ² s, σJ²), the law of the
#log-jump under the tilt; the moments E[Jⁿ] at s = 0
function jumpMgfDerivatives(p::MertonJumps, s)
    m, v = p.μJ + p.σJ^2 * s, p.σJ^2
    M = exp(s * (p.μJ + p.σJ^2 * s / 2))
    return M * m, M * (m^2 + v), M * (m^4 + 6m^2 * v + 3v^2)
end
