#Diffusions with independent jumps of finite activity at the rate λ, compensated so that the forward is a martingale:
#a constant volatility σ (KouParams, MertonParams) or the stochastic variance of Heston (HestonKouParams, BatesParams).
#A jump law provides jumpTransform(p, iz) = E[e^{izJ}], jumpCompensator(p) = E[e^J] - 1 and the derivatives M', M'', M'''' of
#its moment generating function M(s) = E[e^{sJ}], jumpMgfDerivatives(p, s).
const ConstantVolatilityJumpParams{T} = Union{KouParams{T},MertonParams{T}}
const HestonJumpParams{T} = Union{HestonKouParams{T},BatesParams{T}}
const JumpDiffusionParams{T} = Union{ConstantVolatilityJumpParams{T},HestonJumpParams{T}}

DefaultCharFunc(params::JumpDiffusionParams{T}) where {T} = DefaultCharFunc{typeof(params),Complex{T}}(params)

#E[e^{izJ}] - 1 - iz (E[e^J] - 1): the compensated jump exponent per unit of intensity
@inline jumpExponent(p::JumpDiffusionParams, iz) = jumpTransform(p, iz) - 1 - iz * jumpCompensator(p)

function evaluateLogCharFunc(cf::CharFunc{<:ConstantVolatilityJumpParams,CR}, z::CT, τ::TT) where {CR,CT,TT}
    p = model(cf)
    iz = oneim(cf) * z
    return τ * (p.σ^2 * iz * (iz - 1) / 2 + p.λ * jumpExponent(p, iz))
end

function evaluateLogCharFunc(cf::CharFunc{<:HestonJumpParams,CR}, z::CT, τ::TT) where {CR,CT,TT}
    p = model(cf)
    iz = oneim(cf) * z
    return evaluateLogCharFunc(DefaultCharFunc{typeof(p.heston),CR}(p.heston), z, τ) + τ * p.λ * jumpExponent(p, iz)
end

#The cumulant generating function K(s) = log E[e^{sX_τ}] is the one of the diffusion plus λτ (M(s) - 1 - s (E[e^J] - 1)).
#Its derivatives K'(α), K''(α), K''''(α) are the cumulants of the Esscher tilted density (tiltedCumulants of Swift.jl),
#the cumulants of the density for α = 0.
function jumpTiltedCumulants(p::JumpDiffusionParams, α, τ)
    m1, m2, m4 = jumpMgfDerivatives(p, α)
    return p.λ * τ * (m1 - jumpCompensator(p)), p.λ * τ * m2, p.λ * τ * m4
end

function tiltedCumulants(p::ConstantVolatilityJumpParams, α, τ)
    j1, j2, j4 = jumpTiltedCumulants(p, α, τ)
    v = p.σ^2 * τ #K(s) = v (s² - s)/2
    return j1 + v * (α - one(α) / 2), j2 + v, j4
end
function tiltedCumulants(p::HestonJumpParams, α, τ)
    h = tiltedCumulants(p.heston, α, τ)
    h === nothing && return nothing
    j1, j2, j4 = jumpTiltedCumulants(p, α, τ)
    return h[1] + j1, h[2] + j2, h[3] + j4
end

computeCumulants(cf::CharFunc{<:JumpDiffusionParams,CR}, τ::TT) where {CR,TT} = computeCumulants(model(cf), τ)
computeCumulants(p::JumpDiffusionParams, τ) = tiltedCumulants(p, zero(τ), τ)

#truncation of the Fourier integral of Filon: the jump part of |φ| stays bounded, the diffusion makes it decay as exp(-σ²τu²/2)
#(without diffusion, the integrand decays as 1/u²)
function computeTruncation(cf::CharFunc{<:ConstantVolatilityJumpParams}, τ::T, tol::T) where {T}
    p = model(cf)
    uJump = 1 / sqrt(tol)
    return p.σ > 0 ? min(max(sqrt(-2 * log(tol) / (p.σ^2 * τ)), T(10)), uJump) : uJump
end
computeTruncation(cf::CharFunc{<:HestonJumpParams}, τ::T, tol::T) where {T} = computeTruncation(model(cf).heston, τ, tol)

asymptoticLogOrder(model::ConstantVolatilityJumpParams{T}) where {T} = 2 * one(T) #the diffusion dominates: log|φ(u)| ~ -σ²u²τ/2
asymptoticLogOrder(model::HestonJumpParams{T}) where {T} = one(T)

#the jumps do not change the exponential decay of the Heston characteristic function
cinf(params::HestonJumpParams, τ) = cinf(params.heston, τ)
