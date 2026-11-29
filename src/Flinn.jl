using SpecialFunctions

normcdf(z::T) where {T} = erfc(-z / sqrt(T(2))) / 2

export FlinnCharFuncPricer, priceEuropean, AdaptiveFlinnCharFuncPricer



#Adaptive Flinn with variable transform.
#The adaptive mesh is built on the primal values (ForwardDiff.value) of the integrand, the values stored at the nodes keep
#their full type V (e.g. ForwardDiff.Dual): the mesh is the same as for Float64 parameters and AD differentiates on it.
struct AdaptiveFlinnCharFuncPricer{T,V,VC,PI}
    τ::T
    kcos::Array{V,2}
    vControl::VC
    pi::PI
    function AdaptiveFlinnCharFuncPricer(
        p::CharFunc,
        τ::T;
        qTol::T = sqrt(eps(T)),
        minDepth::Int = 3,
        scale::T = one(T), #u = scale (1+z)/(1-z), see ScaledALTransformation
    ) where {T}
        mcos = Dict{T,Tuple{T,T,T,T}}()
        iPure = oneim(p)
        V = typeof(real(evaluateCharFunc(p, one(T) - iPure / 2, τ)))
        mfull = Dict{T,NTuple{4,V}}()
        @inline function integrandFull(z::T)
            if z == one(T)
                #x=+infty
                return zero(V), zero(V), zero(V), zero(V)
            end
            x = scale * (1 + z) / (1 - z)
            u = x - iPure / 2
            (phi, phi_d) = evaluateCharFuncAndDerivative(p, u, τ) #derivative towards real part of u
            denom = (1 / 4 + x^2)
            phi /= denom
            phi_d = (phi_d - phi * 2 * x) / denom
            factor = 2 * scale / (1 - z)^2
            phi *= factor
            phi_d = phi_d * factor^2 + 2 / (1 - z) * phi
            return V(real(phi)), V(imag(phi)), V(real(phi_d)), V(imag(phi_d))
        end
        @inline function integrand(z::T)::Tuple{T,T,T,T}
            v = get!(() -> integrandFull(z), mfull, z)
            return map(ForwardDiff.value, v)
        end

        @inline function fcos(x::T)::Tuple{T,T}
            v = integrand(x)
            if (x != 1)
                mcos[x] = v
            end
            return (v[1], v[3])
        end
        @inline function fsin(x::T)::Tuple{T,T}
            # v = get!(mcos,x , integrand(x))
            local v
            if haskey(mcos, x)
                v = mcos[x]
            else
                v = integrand(x)
                if (x != 1)
                    mcos[x] = v
                end
            end
            return (v[2], v[4])
        end
        integrateQuinticHermite(fcos, -one(T), one(T), qTol, 16, minDepth=minDepth)
        integrateQuinticHermite(fsin, -one(T), one(T), qTol, 16, minDepth=minDepth)
        #the panel ending at z=1 (x=+infty) is not part of the Flinn grid: extend the grid until what remains is negligible
        zLast = maximum(keys(mcos))
        while true
            vLast = mcos[zLast]
            if hypot(vLast[1], vLast[2]) * (1 - zLast) <= qTol
                break
            end
            zNext = (1 + zLast) / 2
            if zNext >= one(T)
                break
            end
            mcos[zNext] = integrand(zNext)
            zLast = zNext
        end
        sortedKeys = sort!(collect(keys(mcos)))
        kcos = zeros(V, (5, length(mcos) * 2 - 1))
        #convert to original coordinate
        for (i, u) in enumerate(sortedKeys)
            v = mfull[u]
            x = scale * (1 + u) / (1 - u)
            factor = 2 * scale / (1 - u)^2
            kcos[:, i*2-1] = [
                x,
                v[1] / factor,
                v[2] / factor,
                (v[3] - 2 * v[1] / (1 - u)) / factor^2,
                (v[4] - 2 * v[2] / (1 - u)) / factor^2,
            ]
        end
        #add mid points
        for i = 1:length(mcos)-1
            a = @view kcos[:, i*2-1]
            b = @view kcos[:, (i+1)*2-1]
            x = (a[1] + b[1]) / 2
            u = ForwardDiff.value((x - scale) / (x + scale)) #(1-u)*x = s(1+u) => u=(x-s)/(x+s)
            v = integrandFull(u)
            factor = 2 * scale / (1 - u)^2
            kcos[:, i*2] = [
                x,
                v[1] / factor,
                v[2] / factor,
                (v[3] - 2 * v[1] / (1 - u)) / factor^2,
                (v[4] - 2 * v[2] / (1 - u)) / factor^2,
            ]
        end
        #end interval = kcos[1,end]
        vc, piHigh = getControlVariance(p), const_pi(p)
        return new{T,V,typeof(vc),typeof(piHigh)}(τ, kcos, vc, piHigh)
    end

end


function priceEuropean(
    p::AdaptiveFlinnCharFuncPricer{T,V},
    isCall::Bool,
    strike::T,
    forward::T,
    τ::T,
    discountDf::T
) where {T,V}
    if τ != p.τ
        throw(DomainError(τ, string("maturity is different from pricer maturity ", p.τ)))
    end
    #intervals are not equals anymore! => cubic hermite spline f, fp.
    #for now, double the points, note: need to transform f and f' back as well.
    freq = V(log(strike / forward)) #-k
    integral = zero(V)
    kcos = p.kcos
    nx = size(kcos)[2] #cols

    @inbounds for i = 1:2:nx-2
        fp = FlinnParams(freq, kcos[1, i], kcos[1, i+2])
        integral2 = flinnCosSin3Points(
            fp,
            kcos[1, i],
            kcos[1, i+1],
            kcos[1, i+2],
            kcos[2, i],
            kcos[2, i+1],
            kcos[2, i+2],
            kcos[3, i],
            kcos[3, i+1],
            kcos[3, i+2],
            kcos[4, i],
            kcos[4, i+1],
            kcos[4, i+2],
            kcos[5, i],
            kcos[5, i+1],
            kcos[5, i+2],
            freq,
        )
        integral += integral2
    end
    return lewisPrice(isCall, integral, strike, forward, p.τ, discountDf, p.vControl, p.pi)
end

#Flinn with truncation: very fast, but truncation rule not always robust
#as AdaptiveFlinnCharFuncPricer: mesh and truncation from the primal values, node values of full type V.
struct FlinnCharFuncPricer{T,V,VC,PI}
    τ::T
    b::T
    kcos::Array{V,2}
    vControl::VC
    pi::PI
    function FlinnCharFuncPricer(
        p::CharFunc,
        τ::T;
        tTol::T = T(1e-8),
        qTol::T = T(1e-10),
        b::T = Base.zero(T),
        maxTailIterations=16
    ) where {T}
        if b == 0
            b = T(ForwardDiff.value(computeTruncation(p, τ, T(1e-2))))
        end
        mcos = Dict{T,Tuple{T,T,T,T}}()
        iPure = oneim(p)
        V = typeof(real(evaluateCharFunc(p, one(T) - iPure / 2, τ)))
        mfull = Dict{T,NTuple{4,V}}()
        @inline function integrandFull(x::T)
            u = x - 0.5 * iPure
            (phi, phi_d) = evaluateCharFuncAndDerivative(p, u, τ) #derivative towards real part of u
            denom = 0.25 + x^2
            phi /= denom
            phi_d /= denom
            return V(real(phi)),
            V(imag(phi)),
            V(real(phi_d) - real(phi) * 2 * x / denom),
            V(imag(phi_d) - imag(phi) * 2 * x / denom)
        end
        @inline function integrand(x::T)::Tuple{T,T,T,T}
            v = get!(() -> integrandFull(x), mfull, x)
            return map(ForwardDiff.value, v)
        end
        @inline function fcos(x::T)::Tuple{T,T}
            v = integrand(x)
            mcos[x] = v
            return (v[1], v[3])
        end
        @inline function fsin(x::T)::Tuple{T,T}
            # v = get!(mcos,x , integrand(x))
            local v
            if haskey(mcos, x)
                v = mcos[x]
            else
                v = integrand(x)
                mcos[x] = v
            end
            return (v[2], v[4])
        end
        #TODO manual stack management.
        local a = T(0)
        local ic = integrateQuinticHermite(fcos, a, b, qTol, 16)
        local is = integrateQuinticHermite(fsin, a, b, qTol, 16)
        #test if truncation is ok
        local sortedKeys
        for tailIteration = 1:maxTailIterations
            sortedKeys = sort!(collect(keys(mcos)))
            n = length(sortedKeys)
            an = sortedKeys[n-2]
            cn = sortedKeys[n-1]
            bn = sortedKeys[n]
            fan = mcos[an]
            fbn = mcos[bn]
            fcn = mcos[cn]
            tailEstimate = quinticHermiteAux(an, bn, fan[1], fbn[1], fcn[1], fan[3], fbn[3], fcn[3])
            tailEstimateS = quinticHermiteAux(an, bn, fan[2], fbn[2], fcn[2], fan[4], fbn[4], fcn[4])
             #println(tailIteration," tail ",tailEstimate," ", tailEstimate/(bn-an)," ", ic, " ",ic*qTol," b=",b," ",bn-an," is=",is)
            if (abs(tailEstimate)  > tTol *      max(T(1), abs(ic))  || abs(tailEstimateS) > tTol *  max(T(1),abs(is))) && tailIteration < maxTailIterations && all(isfinite, integrand(2b)) #stop at the last finite point
                a = b
                b *= 2
                ic += integrateQuinticHermite(fcos, a, b, qTol, 16, integralEstimate=ic)
                is += integrateQuinticHermite(fsin, a, b, qTol, 16, integralEstimate=is)
            else
                break
            end
        end
        sortedKeys = sort!(collect(keys(mcos)))
        kcos = zeros(V, (5, length(mcos)))
        for (i, u) in enumerate(sortedKeys)
            v = mfull[u]
            kcos[:, i] = [u, v[1], v[2], v[3], v[4]]
        end
        vc, piHigh = getControlVariance(p), const_pi(p)
        return new{T,V,typeof(vc),typeof(piHigh)}(τ, b, kcos, vc, piHigh)
    end
end

function priceEuropean(
    p::FlinnCharFuncPricer{T,V},
    isCall::Bool,
    strike::T,
    forward::T,
    τ::T,
    discountDf::T,
) where {T,V}
    freq = V(log(strike / forward)) #-k
    sqrtEps = sqrt(eps(T))
    integral = zero(V)
    diff = zero(V)
    diff1 = zero(V)
    kcos = p.kcos
    nx = size(kcos)[2] #cols
    local fp::FlinnParams

    @inbounds for i = 1:2:nx-2
        if abs(diff - (kcos[1, i+2] - kcos[1, i])) > 1e-8
            fp = FlinnParams(freq, kcos[1, i], kcos[1, i+2])
            diff = kcos[1, i+2] - kcos[1, i]
        end
        integral2 = flinnCosSin3Points(
            fp,
            kcos[1, i],
            kcos[1, i+1],
            kcos[1, i+2],
            kcos[2, i],
            kcos[2, i+1],
            kcos[2, i+2],
            kcos[3, i],
            kcos[3, i+1],
            kcos[3, i+2],
            kcos[4, i],
            kcos[4, i+1],
            kcos[4, i+2],
            kcos[5, i],
            kcos[5, i+1],
            kcos[5, i+2],
            freq,
        )
        integral += integral2
    end
    return lewisPrice(isCall, integral, strike, forward, p.τ, discountDf, p.vControl, p.pi)
end


struct FlinnParams{T}
    M::T
    N::T
    P::T
    Q::T
    R::T
    S::T
    cost::T
    sint::T
end

function FlinnParams(t::T, x0::T, x2::T) where {T}
    theta = t * (x2 - x0) / 2
    return computeMNPQRS(theta)
end

function belowFlinnThreshold(theta::T)::Bool where {T}
    return abs(theta) <= 29 * eps(T)^0.1 #0.8 for Float64
end

function belowFlinnThreshold(theta::Float64)::Bool
    return abs(theta) <= 0.8
end

@inline function computeMNPQRS(theta::T) where {T}
    theta2 = theta^2
    local M, N, P, Q, R, S
    sint, cost = sincos(theta)

    if belowFlinnThreshold(theta)
        M =
            theta * (
                -16.0 / 105.0 +
                theta2 * (
                    8.0 / 945 +
                    theta2 *
                    (-2.0 / 10395 + theta2 * (1.0 / 405405.0 - theta2 / 48648600.0))
                )
            )
        N =
            16.0 / 15.0 +
            theta2 * (
                -8.0 / 105 +
                theta2 * (2.0 / 945 + theta2 * (-1 / 31185.0 + theta2 / 3243240.0))
            )
        P =
            -1.0 / 15.0 +
            theta2 * (
                2.0 / 105 +
                theta2 *
                (-1.0 / 315 + theta2 * (2.0 / 7425 + theta2 * (-62.0 / 4729725.0)))
            )
        Q =
            theta * (
                -8 / 105.0 +
                theta2 * (
                    16.0 / 945 +
                    theta2 *
                    (-104.0 / 51975 + theta2 * (256.0 / 2027025 - theta2 * 16.0 / 3274425))
                )
            )
        R =
            14.0 / 15.0 +
            theta2 * (
                -16.0 / 105.0 +
                theta2 *
                (22.0 / 945 + theta2 * (-304.0 / 155925 + theta2 * (268.0 / 2837835)))
            )
        S =
            theta * (
                19.0 / 105 +
                theta2 * (
                    -2.0 / 63 +
                    theta2 * (1.0 / 275 + theta2 * (-2.0 / 8775 + theta2 * 34.0 / 3869775))
                )
            )
    else
        theta4 = theta2 * theta2
        theta6 = theta2 * theta4
        M = (16 * theta * (15 - theta2) * cost + 48 * (2 * theta2 - 5) * sint) / theta6
        N = (16 * theta * (3 - theta2) * sint - 48 * theta2 * cost) / theta6
        P =
            (
                2 * theta * (theta2 - 24) * sint * cost +
                15 * (theta2 - 4) * cost * cost +
                theta4 - 27 * theta2 + 60
            ) / theta6
        Q =
            (
                2 * (
                    theta * (12 - 5 * theta2) +
                    15 * (theta2 - 4) * sint * cost +
                    2 * theta * (24 - theta2) * cost * cost
                )
            ) / theta6
        R =
            (
                2 * (
                    theta * (156 - 7 * theta2) * sint * cost +
                    3 * (60 - 17 * theta2) * cost * cost - 15 * (12 - 5 * theta2)
                )
            ) / theta6
        S =
            (
                theta * (theta4 + 8 * theta2 - 24) +
                theta * (7 * theta2 - 156) * cost * cost +
                3 * (60 - 17 * theta2) * sint * cost
            ) / theta6
    end
    return FlinnParams(M, N, P, Q, R, S, cost, sint)
end


@inline function flinnCosSin3Points(
    p::FlinnParams{T},
    x0::T,
    x1::T,
    x2::T,
    fcos0::T,
    fcos1::T,
    fcos2::T,
    fsin0::T,
    fsin1::T,
    fsin2::T,
    fpcos0::T,
    fpcos1::T,
    fpcos2::T,
    fpsin0::T,
    fpsin1::T,
    fpsin2::T,
    t::T,
)::T where {T}
    if x0 == x2
        return T(0)
    end

    h = (x2 - x0) / 2

    st0, ct0 = sincos(t * x0)
    st1 = p.sint * ct0 + p.cost * st0
    ct1 = p.cost * ct0 - p.sint * st0
    st2 = p.sint * ct1 + p.cost * st1
    ct2 = p.cost * ct1 - p.sint * st1

    s2n = fsin0 * st0 / 2
    s2n += fsin2 * st2 / 2

    sp2n = fpsin0 * ct0 / 2
    sp2n += fpsin2 * ct2 / 2

    s2nm1 = fsin1 * st1
    sp2nm1 = fpsin1 * ct1

    value =
        h * (
            p.S * (-fsin2 * ct2 + fsin0 * ct0) +
            h * p.P * (fpsin2 * st2 - fpsin0 * st0) +
            p.R * s2n - h * p.Q * sp2n + p.N * s2nm1 - h * p.M * sp2nm1
        )
    c2n = fcos0 * ct0 / 2
    c2n += fcos2 * ct2 / 2

    cp2n = fpcos0 * st0 / 2
    cp2n += fpcos2 * st2 / 2

    c2nm1 = fcos1 * ct1
    cp2nm1 = fpcos1 * st1

    value +=
        h * (
            p.S * (fcos2 * st2 - fcos0 * st0) +
            h * p.P * (fpcos2 * ct2 - fpcos0 * ct0) +
            p.R * c2n +
            h * p.Q * cp2n +
            p.N * c2nm1 +
            h * p.M * cp2nm1
        )
    return value
end

computeTruncation(p::CVCharFunc, τ::Float64, tol::Float64) =
    computeTruncation(p.main, τ, tol)

function computeTruncation(cf::CharFunc{HestonTSParams{T1,T2}}, τ::T, tol::T) where {T,T1,T2}
    p = model(cf)
    averageParams = average(p, τ)
    return computeTruncation(averageParams, τ, tol)
end
   
function computeTruncation(cf::CharFunc{HestonParams{T}}, τ::TT, tol::TT) where {T,TT}
    p = model(cf)
    return computeTruncation(p, τ, tol)
end
#a truncation point, computed on the primal values of the parameters (it is a discretization choice, not differentiated)
function computeTruncation(p::HestonParams{T}, τ::TT, tol::TT) where {T,TT}
    c_inf = ForwardDiff.value(cinf(p, τ))
    v0τ = ForwardDiff.value(p.v0 * τ)
    u = TT(lambertW(Float64(c_inf / tol))) / c_inf
    if v0τ < 0.1 
         ushort = sqrt(TT(lambertW(Float64(v0τ / (tol^2)))) / v0τ)
         u = max(u,ushort) #sometimes the regular heston cinf is more restrictive. ex: small v0, kappa, theta, large vol of vol, long maturity.
    else
        u = max(u,10.0) #this is an asymptotic formula, it does not make sense for small 
    end
    #println("umax ",u, " tol=",tol)
    return u
end

function computeTruncation(cf::CharFunc{DoubleHestonParams{T}}, τ::TT, tol::TT) where {T,TT}
    p = model(cf)
    c_inf = ForwardDiff.value(cinf(p, τ))
    u = TT(lambertW(Float64(c_inf / tol))) / c_inf
    totalVariance = ForwardDiff.value(p.heston1.v0 * τ + p.heston2.v0*τ)
    if totalVariance < 0.1 
         ushort = sqrt(TT(lambertW(Float64(totalVariance / (tol^2)))) / totalVariance)
         u = ushort
    end
    #u = max(u,10.0)
    #end
    # println("umax ",u)
    return u
end
@inline tuplejoin(x) = x
@inline tuplejoin(x, y) = (x..., y...)
@inline tuplejoin(x, y, z...) = (x..., tuplejoin(y, z...)...)
#fallback for the models without a specific rule (e.g. rough Heston): the point where the Black characteristic function of the
#same half moment E[F^(1/2)], divided by u², falls below tol. The adaptive tail extension of the Filon and Flinn pricers refines it.
function computeTruncation(cf::CharFunc, τ, tol)
    w = ForwardDiff.value(τ * jyControlVariance(cf, τ, LewisContour()))
    tolv = ForwardDiff.value(tol)
    return sqrt(2 * log(1 / tolv) / max(w, eps(typeof(w)))) + 1
end
