export HestonParams, evaluateCharFunc, evaluateLogCharFunc, computeCumulants
export BlackParams, evaluateCharFuncAndDerivative
export HestonCVCharFunc, cinf
import Base.length, Base.iterate

struct HestonParams{T}
    v0::T
    κ::T
    θ::T
    ρ::T
    σ::T
end

Base.length(::HestonParams) = 5
Base.iterate(p::HestonParams, state=1) = if state == 1
    (p.v0,state+1)
elseif state == 2
    (p.κ,state+1)
elseif state == 3
    (p.θ,state+1)
elseif state == 4
    (p.ρ,state+1)
elseif state == 5
    (p.σ,state+1)
else
    nothing
end
 
DefaultCharFunc(params::HestonParams{Float64}) =
    DefaultCharFunc{HestonParams{Float64},Complex{Float64}}(params)

DefaultCharFunc(params::HestonParams{T}) where {T} =
    DefaultCharFunc{HestonParams{T},Complex{T}}(params)

function HestonCVCharFunc(heston::CharFunc{HestonParams{T},CR}, τ, kind::CVKind=InitialControlVariance()) where {T,CR} 
    CVCharFunc{HestonParams{T},BlackParams{T},CR}(
        heston,
        DefaultCharFunc{BlackParams{T},CR}(
            BlackParams{T}(computeControlVariance(heston, τ, kind))
        )
    )
end

function makeCVCharFunc(heston::CharFunc{HestonParams{T},CR}, τ, kind::CVKind) where {T,CR}  
    HestonCVCharFunc(heston, τ, kind)
end


@inline function computeControlVariance(
    cf::CharFunc{HestonParams{TT}},
    τ::T, kind::FullControlVariance
) where {T,TT}
    p = model(cf)
    ektm = 1 - exp(-p.κ * τ)
    return ektm * (p.v0 - p.θ) / (p.κ * τ) + p.θ
end

@inline function computeControlVariance(
    cf::CharFunc{HestonParams{TT}},
    τ::T, kind::InitialControlVariance) where {TT,T}
    p = model(cf)
    p.v0
end


function computeControlVariance(
	cf::DefaultCharFunc{HestonParams{TT}},
	τ::TTIME, ::JoshiYangControlVariance,
) where {TT, TTIME}
	a, b = evaluateCharFuncAndDerivative(cf, eps(TTIME) - 1im, τ)
	phid0 = imag(b)
	# println("phi'(-i)=", phid0)
	variance = 2phid0 / τ
	return variance #return min(variance, 10000*one(T))
end


#cinf(params::HestonCVParams{T}, τ::T) where {T} = cinf(params.heston, τ)

cinf(params::HestonParams{T}, τ::TT) where {T,TT} =
    (params.v0 + params.κ * params.θ * τ) / params.σ * sqrt(1 - params.ρ^2)

#CC the Nemo arbField or Complex type. z: Nemo complex number or Complex number.
@inline function evaluateCharFunc(
    p::CharFunc{MT,CR},
    z::CT,
    τ::T,
) where {T,CR,CT,MT}
    return exp(evaluateLogCharFunc(p, z, τ))
end

@inline evaluateLogCharFunc(
    p::CharFunc{HestonParams{MT},CR},
    z::CT,
    τ::T,
) where {T,CR,CT,MT} = evaluateLogCharFuncAL(p, z, τ)


@inline function evaluateLogCharFuncAL(
    cf::CharFunc{HestonParams{MT},CR},
    z::CT,
    τ::T,
) where {T,CR,CT,MT}
    #follows Andersen-Lake fast implementation
    p = model(cf)
    v0 = p.v0
    κ = p.κ
    θ = p.θ
    ρ = p.ρ
    σ = p.σ
    cc1 = oneim(cf)
    α = -(z * (z + cc1)) * σ^2
    β = κ - σ * ρ * z * cc1
    D = sqrt(β^2 - α)
    rr = (real(β) * real(D) + imag(β) * imag(D)) > 0 ? α / (β + D) : (β - D)
    y = D == 0 ? -τ / 2 : expm1(-D * τ) / (2 * D)
    l = log1p(-rr * y)
    A = (rr * τ - 2 * l) * (κ * θ / σ^2)
    B = z * (z + cc1) * y / (1 - rr * y)
    return A + B * v0
end

#Faster evaluation of the characteristic function phi(ix) where x is real. Useful for optimal alpha.
@inline function evaluateLogCharFuncAtImag(
    cf::CharFunc{HestonParams{T},CR},
    imz::T,
    τ::T,
)::T where {T,CR}
    #follows Andersen-Lake fast implementation
    p = model(cf)
    v0 = p.v0
    κ = p.κ
    θ = p.θ
    ρ = p.ρ
    σ = p.σ
    cc1 = oneim(cf)
    α = (imz * (imz + one(T))) * σ^2
    β = κ + σ * ρ * imz
    D2 = β^2 - α
    local ch, sh
    if D2 >= 0
        D = sqrt(D2)
        ch = cosh(D * τ / 2)
        sh = (D == 0) ? τ / 2 : sinh(D * τ / 2) / D
    else
        D = sqrt(-D2)
        sh, ch = sincos(D * τ / 2)
        sh /= D
    end
    A = κ * θ / σ^2 * (β * τ - log((ch + β * sh)^2))
    B = imz * (imz + 1) * sh / (ch + β * sh)
    return A + B * v0
end

@inline function evaluateCharFuncAndDerivative(
    p::CharFunc{MAINT,CR},
    z::CT,
    τ::T,
)::Tuple{CR,CR} where {T,CR,CT,MAINT}
    arg, arg_d = evaluateLogCharFuncAndDerivative(p, z, τ)
    phi = exp(arg)
    phi_d = arg_d * phi
    return phi, phi_d
end

@inline function evaluateLogCharFuncAndDerivative(
    cf::CharFunc{HestonParams{T},CR},
    z::CT,
    τ::TTIME,
)::Tuple{CR,CR} where {T,CR,CT,TTIME}
    #derivative towards real part of z
    p = model(cf)
    v0 = p.v0
    κ = p.κ
    θ = p.θ
    ρ = p.ρ
    σ = p.σ
    cc1 = oneim(cf)
    α = -(z * (z + cc1)) * σ^2
    α_d = -(2 * z + cc1) * σ^2
    β_d = -σ * ρ * cc1
    β = κ + β_d * z

    D = sqrt(β^2 - α)
    D_d = if D == zero(T)
        zero(T)
    else
        (2 * β * β_d - α_d) / (2 * D)
    end
    local rr
    local rr_d
    if (real(β) * real(D) + imag(β) * imag(D)) > 0  
        rr = α / (β + D)
        rr_d = α_d / (β + D) - rr * (β_d + D_d) / (β + D)
    else
        rr = (β - D)
        rr_d = β_d - D_d
    end
    local y
    local y_d
    if D != 0
        em = expm1(-D * τ)
        y = em / (2 * D)
        y_d = (y * (-2 * D_d * (D * τ + 1)) + (-D_d * τ)) / (2 * D) # ((em+1)*(-D_d * τ)*(2*D) - em*(2*D_d))/(2*D)^2
    else
        y = -τ / 2
        y_d = zero(T)
    end
    l = log1p(-rr * y)
    rry_d = (rr_d * y + rr * y_d)
    l_d = -rry_d / (1 - rr * y)
    Bnum = z * (z + cc1) * y
    Bdenom = (1 - rr * y)
    B = Bnum / Bdenom
    B_d = ((2 * z + cc1) * y + y_d * z * (z + cc1)) / Bdenom + rry_d * B / Bdenom
    #if rr*y == one(T)       
    #end
    A = (rr * τ - 2 * l) * (κ * θ / σ^2)
    A_d = (rr_d * τ - 2 * l_d) * (κ * θ / σ^2)
    return A + B * v0, A_d + B_d * v0
end

struct CuiCharFunc{MT,CR} <: CharFunc{MT,CR} #model type, return type (e.g. Complex or acb),
    model::MT
end

CuiCharFunc(params::HestonParams{T}) where {T} = CuiCharFunc{HestonParams{T},Complex{T}}(params)
@inline model(cf::CuiCharFunc) = cf.model
@inline evaluateLogCharFunc(
    p::CuiCharFunc{HestonParams{T},CR},
    z::CT,
    τ::T,
) where {T,CR,CT} = evaluateLogCharFuncAL(p, z, τ)


function evaluateLogCharFuncCui(
    cf::CharFunc{HestonParams{T},CR},
    z::CT,
    τ::T,
)::CR where {T,CR,CT}
    p = model(cf)

    v0 = p.v0
    κ = p.κ
    θ = p.θ
    ρ = p.ρ
    σ = p.σ
    cc1 = oneim(cf)
    iu = cc1 * z
    ξ = κ - σ * ρ * iu
    α = iu * (-iu + 1)
    d = sqrt(ξ^2 + σ^2 * α)
    dht = d * (τ / 2)
    sh1 = sinh(dht)
    ch1 = cosh(dht)
    A2v = (d * ch1 + ξ * sh1)
    A1 = α * sh1
    # edt = ch1 - sh1
    # logB = (κ * τ / 2 - dht) - log1p( (ξ - d) * sh1/ d * edt )

    edt = (ch1 + sh1)
    logB = (κ * τ / 2 - dht) - log(A2v / (d * edt))
    return -κ * θ * ρ * τ / σ * iu - A1 / A2v * v0 + 2 * κ * θ / σ^2 * logB
end

function computeCumulants(cf::CharFunc{HestonParams{T},CR}, τ::TT) where {T,CR,TT}
    return computeCumulants(model(cf), τ)
end

#Cumulants c1, c2, c4 of the log-forward by integrating the ODEs satisfied by the coefficients of the
#cumulant generating function K(s) = A(s,τ) + v0 B(s,τ) = Σ (a_n + v0 b_n) s^n, from the Heston Riccati equation
#B' = (s² - s)/2 + (ρσs - κ)B + σ²B²/2, A' = κθB. Accurate for any κ, including κ = 0.
#The solutions are entire in t: we use a Taylor series method of order N on n steps of length ~ maxStep/rate.
function computeCumulantsODE(p::HestonParams{T}, τ::TT; N::Int=30, maxStep=4) where {T,TT}
    κ, θ, σ, ρ, v0 = p.κ, p.θ, p.σ, p.ρ, p.v0
    ρσ = ρ * σ
    σ2 = σ^2
    rate = abs(κ) + abs(ρσ) + σ + 1
    n = max(1, ceil(Int, rate * abs(τ) / maxStep))
    h = τ / n
    z = zero(κ * h)
    b1, b2, b3, b4, a1, a2, a4 = z, z, z, z, z, z, z
    B1, B2, B3, B4 = fill(z, N + 1), fill(z, N + 1), fill(z, N + 1), fill(z, N + 1)
    for _ = 1:n
        #series in the local variable u = (t - t_i)/h, coefficients already scaled by h^k
        B1[1], B2[1], B3[1], B4[1] = b1, b2, b3, b4
        sa1, sa2, sa4 = a1, a2, a4
        for k = 0:N-1
            c11 = z; c12 = z; c13 = z; c22 = z
            @inbounds for j = 0:k
                c11 += B1[j+1] * B1[k-j+1]
                c12 += B1[j+1] * B2[k-j+1]
                c13 += B1[j+1] * B3[k-j+1]
                c22 += B2[j+1] * B2[k-j+1]
            end
            f = h / (k + 1)
            src = k == 0 ? one(z) / 2 : z
            @inbounds begin
                B1[k+2] = f * (-src - κ * B1[k+1])
                B2[k+2] = f * (src + ρσ * B1[k+1] - κ * B2[k+1] + σ2 * c11 / 2)
                B3[k+2] = f * (ρσ * B2[k+1] - κ * B3[k+1] + σ2 * c12)
                B4[k+2] = f * (ρσ * B3[k+1] - κ * B4[k+1] + σ2 * (c13 + c22 / 2))
                sa1 += f * κ * θ * B1[k+1]
                sa2 += f * κ * θ * B2[k+1]
                sa4 += f * κ * θ * B4[k+1]
            end
        end
        b1, b2, b3, b4 = sum(B1), sum(B2), sum(B3), sum(B4)
        a1, a2, a4 = sa1, sa2, sa4
    end
    return a1 + v0 * b1, 2 * (a2 + v0 * b2), 24 * (a4 + v0 * b4)
end

function computeCumulants(p::HestonParams{T}, τ::TT) where {T,TT}
    lambda = p.κ
    ubar = p.θ
    u0 = p.v0
    eta = p.σ
    rho = p.ρ
    term = τ
    if abs(lambda * term) < 0.5
        #the closed form below suffers from catastrophic cancellation (terms in 1/κ^7) for small κτ.
        return computeCumulantsODE(p, τ)
    end
    elt = exp(-lambda * term)
    c1 = (1 - elt) * (ubar - u0) / (2 * lambda) - ubar * term / 2
    lambda2 = lambda * lambda
    lambda3 = lambda * lambda2
    eta2 = eta * eta
    elt2 = elt * elt
    # correct c2
    c2 =
        1 / (8 * lambda3) * (
            2 *
            u0 *
            (
                lambda2 * 4 * (elt * term * rho * eta + 1 - elt) +
                lambda * (4 * eta * rho * (elt - 1) - 2 * elt * term * eta2) +
                eta2 * (1 - elt2)
            ) +
            ubar * (
                8 * lambda3 * term +
                lambda2 * 8 * (-eta * rho * term * (1 + elt) + elt - 1) +
                lambda * (2 * eta2 * term * (1 + 2 * elt) + eta * rho * 16 * (1 - elt)) +
                eta2 * (-5 + 4 * elt + elt2)
            )
        )
    # paper c2
    # c2 = 1 / (8 * lambda3) * (eta*term*lambda*elt*(u0-ubar)*(8*lambda*rho-4*eta) + lambda*rho*eta*(1-elt)*(16*ubar-8*u0) + 2*ubar*lambda*term*(-4*lambda*rho*eta+eta2+4*lambda2) + eta2*((ubar-2*u0)*elt2+ubar*(6*elt-7)+2*u0) + 8*lambda2*(u0-ubar)*(1-elt))

    lambda4 = lambda2 * lambda2
    lambda5 = lambda4 * lambda
    lambda6 = lambda4 * lambda2
    lambda7 = lambda3 * lambda4
    eta3 = eta * eta2
    term2 = term * term
    term3 = term2 * term
    rho2 = rho * rho
    eta4 = eta2 * eta2
    elt3 = elt2 * elt
    elt4 = elt2 * elt2
    rho3 = rho2 * rho
    c4 =
        -1 / lambda7 *
        2 *
        ubar *
        eta2 *
        (
            (
                (term3 * rho3 * eta - 3 * term2 * rho2) * lambda6 -
                3 *
                term *
                (term2 * rho2 * eta2 - 4 * term * rho * (rho2 + 1) * eta + 8 * rho2 + 2) *
                lambda5 / 2 +
                (
                    3 * term3 * rho * eta3 / 4 - 21 * term2 * (rho2 + 3 / 14) * eta2 / 2 +
                    (18 * term * rho3 + 24 * term * rho) * eta - 18 * rho2 - 3
                ) * lambda4 -
                (
                    term3 * eta3 - 42 * term2 * rho * eta2 +
                    (240 * term * rho2 + 54 * term) * eta - 192 * rho3 - 192 * rho
                ) *
                eta *
                lambda3 / 8 -
                3 *
                eta2 *
                (term2 * eta2 - 35 * term / 2 * rho * eta + 40 * rho2 + 15 / 2) *
                lambda2 / 4 - 27 * eta3 * (term * eta - 20 * rho / 3) * lambda / 16 -
                21 * eta4 / 16
            ) * elt +
            (
                (-3 / 4 + 3 * term * rho * eta - 3 * term2 * rho2 * eta2 / 2) * lambda4 +
                3 *
                eta *
                (term2 * rho * eta2 + (-4 * term * rho2 - 3 * term / 2) * eta + 4 * rho) *
                lambda3 / 2 -
                3 *
                eta2 *
                (term2 * eta2 - 14 * term * rho * eta + 20 * rho2 + 6) *
                lambda2 / 8 + (-15 / 16 * term * eta4 + 9 * eta3 * rho / 2) * lambda -
                21 * eta4 / 32
            ) * elt2 +
            3 *
            eta2 *
            (
                (term * rho * eta - 1) * lambda2 +
                (-term / 2 * eta2 + 2 * rho * eta) * lambda - eta2 / 2
            ) *
            elt3 / 8 - 3 * eta4 * elt4 / 128 +
            (-6 * term * rho2 - 3 * term / 2) * lambda5 +
            ((6 * term * rho3 + 9 * term * rho) * eta + 18 * rho2 + 15 / 4) * lambda4 -
            9 * eta * ((rho2 + 0.25) * term * eta + 8 * rho3 / 3 + 10 * rho / 3) * lambda3 +
            15 * eta2 * (term * rho * eta + 10 * rho2 + 11 / 5) * lambda2 / 4 +
            (-33 / 2 * eta3 * rho - 15 / 32 * term * eta4) * lambda +
            279 * eta4 / 128
        )
    c4 +=
        u0 / lambda7 * (
            2 *
            eta2 *
            (
                (
                    (term3 * rho3 * eta - 3 * term2 * rho2) * lambda6 -
                    3 *
                    term *
                    (
                        term2 * rho2 * eta2 - 2 * term * rho * (rho2 + 2) * eta +
                        4 * rho2 +
                        2
                    ) *
                    lambda5 / 2 +
                    (
                        3 * term3 * rho * eta3 / 4 - 6 * (rho2 + 3 / 8) * term2 * eta2 +
                        6 * term * rho * (rho2 + 2) * eta - 6 * rho2
                    ) * lambda4 -
                    eta *
                    (
                        term3 * eta3 - 24 * term2 * rho * eta2 +
                        (72 * term * rho2 + 18 * term) * eta - 48 * rho3
                    ) *
                    lambda3 / 8 -
                    3 * eta2 * (term2 * eta2 - 7 * term * rho * eta - 3) * lambda2 / 8 -
                    3 * eta3 * (term * eta + 10 * rho) * lambda / 16 + 3 * eta4 / 8
                ) * elt +
                (
                    (6 * term * rho * eta - 3 * term2 * rho2 * eta2 - 3 / 2) * lambda4 +
                    3 *
                    (
                        term2 * rho * eta2 +
                        (-3 * term * rho2 - 3 * term / 2) * eta +
                        3 * rho
                    ) *
                    eta *
                    lambda3 -
                    3 *
                    eta2 *
                    (term2 * eta2 - 10 * term * rho * eta + 12 * rho2 + 3) *
                    lambda2 / 4 - 9 * eta3 * (term * eta - 10 * rho / 3) * lambda / 8 -
                    3 * eta4 / 8
                ) * elt2 +
                9 *
                eta2 *
                (
                    (term * rho * eta - 1) * lambda2 +
                    (-term / 2 * eta2 + 5 / 3 * rho * eta) * lambda - eta2 / 3
                ) *
                elt3 / 8 - 3 * eta4 * elt4 / 32 -
                6 *
                ((rho2 + 1 / 4) * lambda2 - 5 * lambda * rho * eta / 4 + 5 * eta2 / 16) *
                (lambda * rho * eta - eta2 / 4 - lambda2)
            )
        )
    return c1, c2, c4
end
