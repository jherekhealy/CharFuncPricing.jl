export priceEuropean, AdaptiveFilonCharFuncPricer, FilonCharFuncPricer



# struct CotTransformation <: AbstractTransformation
# end
# transform(t::CotTransformation, z::T) where {T} = cot(z/2)^2
# inverseTransform(t::CotTransformation, x::T) where {T} = acot(sqrt(x))*2
# transformDerivative(t::CotTransformation, z::T) where {T} = 2*sin(z)/(1-cos(z))^2
# interval(t::CotTransformation, ::Type{T}) where {T} = (zero(T),T(pi))
# isinfTransform(::CotTransformation, z::T) where {T} =  z == zero(T) 
#Adaptive Filon with variable transform.

#The mesh is built on the primal values (ForwardDiff.value) of the integrand, the node values keep their full type V
#(e.g. ForwardDiff.Dual): the mesh is the same as for Float64 parameters and AD differentiates on it.
struct AdaptiveFilonCharFuncPricer{T,V,VC,PI}
    τ::T
    kcos::Matrix{V}
    vControl::VC
    pi::PI
    function AdaptiveFilonCharFuncPricer(
        p::CharFunc,
        τ::T;
        qTol::T = sqrt(eps(T)),
        myTrans = ALTransformation(),
        maxRecursionDepth=24
    ) where {T}
        mcos = Dict{T,Tuple{T,T}}()
        iPure = oneim(p)
        V = typeof(real(evaluateCharFunc(p, one(T) - iPure / 2, τ)))
        mfull = Dict{T,Tuple{V,V}}()
        @inline function integrandFull(z::T)
            if isinfTransform(myTrans, z)
                return zero(V), zero(V)
            end
            x = transform(myTrans,z)
            u = x - iPure / 2
            phi = evaluateCharFunc(p, u, τ)
            denom = (x^2 + 1 / 4)
            phi /= denom
            factor = transformDerivative(myTrans,z)
            phi *= factor
            return V(real(phi)), V(imag(phi))
        end
        @inline function integrand(z::T)::Tuple{T,T}
            v = get!(() -> integrandFull(z), mfull, z)
            return map(ForwardDiff.value, v)
        end

        @inline function fcos(x::T)::T where {T}
            v = integrand(x)
            if  !isinfTransform(myTrans, x)
                mcos[x] = v
            end
            return v[1]
        end
        @inline function fsin(x::T)::T where {T}
            # v = get!(mcos,x , integrand(x))
            local v
            if haskey(mcos, x)
                v = mcos[x]
            else
                v = integrand(x)
                if !isinfTransform(myTrans,x)
                    mcos[x] = v
                end
            end
            return v[2]
        end
        (a,b) = interval(myTrans, T)
        integrateSimpsonGG(fcos, a,b, qTol, maxRecursionDepth=maxRecursionDepth) #appears to be the best in practice
        #integrateSimpsonGG(fsin, a,b, qTol, maxRecursionDepth=maxRecursionDepth) #not necessary with AL transform
    # modsim(fcos, a,b, qTol, maxRecursionDepth=maxRecursionDepth)
    #    modsim(fsin, a,b, qTol, maxRecursionDepth=16)
       
        sortedKeys = sort!(collect(keys(mcos)))
        kcos = zeros(V, (3, length(mcos) * 2 - 1))
        #convert to original coordinate
        if (transformDerivative(myTrans, (a+b)/2) < zero(T))
            sortedKeys = reverse(sortedKeys)
        end
        for (i, u) in enumerate(sortedKeys)
            v = mfull[u]
            x = transform(myTrans,u)
            factor = transformDerivative(myTrans, u)
            kcos[:, i*2-1] = [x, v[1] / factor, v[2] / factor]
        end
        #add mid points
        for i = 1:length(mcos)-1
            a = @view kcos[:, i*2-1]
            b = @view kcos[:, (i+1)*2-1]
            x = (a[1] + b[1]) / 2
            u = T(ForwardDiff.value(inverseTransform(myTrans, x))) #(1-u)*x = 1+u => u(1+x) = x-1 => u=(x-1)/(x+1)
            v = integrandFull(u)
            factor = transformDerivative(myTrans, u)
            kcos[:, i*2] = [x, v[1] / factor, v[2] / factor]
        end
        #end interval = kcos[1,end]
        vc, piHigh = getControlVariance(p), const_pi(p)
        return new{T,V,typeof(vc),typeof(piHigh)}(τ, kcos, vc, piHigh)
    end

end
Base.broadcastable(p::AdaptiveFilonCharFuncPricer) = Ref(p)


function priceEuropean(
    p::AdaptiveFilonCharFuncPricer{T,V},
    isCall::Bool,
    strike::T,
    forward::T,
    τ::T,
    discountDf::T,
) where {T,V}
    if τ != p.τ
        throw(DomainError(τ, string("maturity is different from pricer maturity ", p.τ)))
    end
    #intervals are not equals anymore! => cubic hermite spline f, fp.
    #for now, double the points, note: need to transform f and f' back as well.
    freq = V(log(strike / forward)) #-k
    sqrtEps = sqrt(eps(T))
    integral = zero(V)
    diff = zero(T)
    diff1 = zero(T)
    kcos = p.kcos
    nx = size(kcos)[2] #cols

    @inbounds for i = 1:2:nx-2
        fp = FilonParams(freq, kcos[1, i], kcos[1, i+2])
        integral2 = filonCosSin3Points(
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
            freq,
        )
        integral += integral2
    end
    return lewisPrice(isCall, integral, strike, forward, p.τ, discountDf, p.vControl, p.pi)
end

#the range to start the extension from: the Heston rule can overshoot by orders of magnitude for a small tolerance, the integrand is then
#not seen by the first panels. The other rules are bounds on the frequency, which the extension can not replace for a slowly decaying tail.
startingTruncation(cf::CharFunc, τ::T, tol::T) where {T} = computeTruncation(cf, τ, tol)
startingTruncation(cf::CharFunc{HestonParams{T}}, τ::TT, tol::TT) where {T,TT} = computeTruncation(cf, τ, TT(1e-2))
#jumps of finite activity do not change the decay of the Heston characteristic function
startingTruncation(cf::CharFunc{<:Union{SVCJParams{T},HestonJumpParams{T}}}, τ::TT, tol::TT) where {T,TT} = computeTruncation(model(cf).heston, τ, TT(1e-2))

#Filon with truncation: very fast, but truncation rule not always robust
#as AdaptiveFilonCharFuncPricer: mesh and truncation from the primal values, node values of full type.
struct FilonCharFuncPricer{T,V,VC,PI}
    τ::T
    b::T
    kcos::Matrix{V}
    vControl::VC
    pi::PI
    boole::Bool
    function FilonCharFuncPricer(
        p::CharFunc{MAINT,CR},
        τ::T;
        tTol::T = T(1e-8),
        qTol::T = T(1e-8),
        b::T = Base.zero(T),
        maxRecursionDepth::Int=16,
        N=0,
        maxTailIterations::Int=16,
        #boole=true: the leaves of modsim (5 points, accepted on the error of the Boole rule) are integrated with the Filon rule of
        #the quartic interpolant (Richardson combination of the 3-point Filon rules on the leaf and on its two halves) instead of
        #two 3-point Filon rules, and the tolerance is relative to max(1, |integral|) (absolute with a control variate).
        boole::Bool=true,
    ) where {MAINT,CR, T}
        if b == 0
            b = T(ForwardDiff.value(N == 0 ? startingTruncation(p, τ, tTol) : computeTruncation(p, τ, tTol)))
        end
        mcos = Dict{T,Complex{T}}()
        mfull = Dict{T,CR}()
        iPure = oneim(p)
        @inline function integrandFull(x::T)::CR
            u = x - 0.5 * iPure
            phi = evaluateCharFunc(p, u, τ) 
            denom = 0.25 + x^2
            phi /= denom
            return phi
        end
        @inline function integrand(x::T)::Complex{T}
            v = get!(() -> integrandFull(x), mfull, x)
            return complex(ForwardDiff.value(real(v)), ForwardDiff.value(imag(v)))
        end
        @inline function fcos(x::T)::T where {T}
            v = integrand(x)
            mcos[x] = v
            return real(v)
        end
        @inline function fsin(x::T)::T where {T}
            # v = get!(mcos,x , integrand(x))
            local v
            if haskey(mcos, x)
                v = mcos[x]
            else
                v = integrand(x)
                mcos[x] = v
            end
            return imag(v)
        end
        #TODO manual stack management.
        local a = T(0)
        # local ic = integrateSimpsonGG(fcos, a,b, qTol, maxRecursionDepth=maxRecursionDepth)
        # local is = integrateSimpsonGG(fsin, a,b, qTol, maxRecursionDepth=maxRecursionDepth)
        if N == 0
            ic = boole ? modsim(fcos, a, b, qTol, maxRecursionDepth=24, integralEstimate=one(T)) : modsim(fcos, a, b, qTol, maxRecursionDepth=24)
            #extend the range until the integral on the last panel is negligible
            for tailIteration = 1:maxTailIterations
                keysSorted = sort!(collect(keys(mcos)))
                n = length(keysSorted)
                an, cn, bn = keysSorted[n-2], keysSorted[n-1], keysSorted[n]
                fan, fcn, fbn = mcos[an], mcos[cn], mcos[bn]
                tailEstimate = simpsonAux(an, bn, real(fan), real(fbn), real(fcn))
                tailEstimateS = simpsonAux(an, bn, imag(fan), imag(fbn), imag(fcn))
                if (abs(tailEstimate) > tTol * max(T(1), abs(ic)) || abs(tailEstimateS) > tTol * max(T(1), abs(ic))) && tailIteration < maxTailIterations && isfinite(integrand(2b)) #stop at the last finite point
                    a = b
                    b *= 2
                    ic += modsim(fcos, a, b, qTol, maxRecursionDepth=24, integralEstimate=boole ? max(one(T), abs(ic)) : ic)
                else
                    break
                end
            end
        else
            simpson(fcos, a, b, N)
        end
        sortedKeys = sort!(collect(keys(mcos)))
        V = typeof(real(zero(CR)))
        kcos = zeros(V, (3, length(mcos)))
        for (i, u) in enumerate(sortedKeys)
            v = mfull[u]
            kcos[:, i] = [u, real(v),imag(v)]
        end

        # for (i, u) in enumerate(sortedKeys)
        #     v = mcos[u]
        #      kcos[:, i*2-1] = [u, real(v),imag(v)]
        # end
        # #add mid points
        # for i = 1:length(mcos)-1
        #     a = @view kcos[:, i*2-1]
        #     b = @view kcos[:, (i+1)*2-1]
        #     x = (a[1] + b[1]) / 2
        #     v = integrand(x)
        #     kcos[:, i*2] = [x, real(v), imag(v)]
        # end

        vc, piHigh = getControlVariance(p), const_pi(p)
        return new{T,V,typeof(vc),typeof(piHigh)}(τ, b, kcos, vc, piHigh, boole && N == 0)
    end
end

function priceEuropean(
    p::FilonCharFuncPricer{T,V},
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
    if p.boole && mod(nx - 1, 4) == 0
        #one sincos per leaf, the other points by rotation; weights of the leaf width and of its half, reused while the width is unchanged
        width = zero(T)
        pf = pc = computeFilonParams(zero(T))
        @inbounds for i = 1:4:nx-4
            x0, x4 = kcos[1, i], kcos[1, i+4]
            if x4 - x0 != width
                width = x4 - x0
                pf = computeFilonParams(freq * width / 4)
                pc = computeFilonParams(freq * width / 2)
            end
            s0, c0 = sincos(freq * x0)
            s1, c1 = pf.sint * c0 + pf.cost * s0, pf.cost * c0 - pf.sint * s0
            s2, c2 = pf.sint * c1 + pf.cost * s1, pf.cost * c1 - pf.sint * s1
            s3, c3 = pf.sint * c2 + pf.cost * s2, pf.cost * c2 - pf.sint * s2
            s4, c4 = pf.sint * c3 + pf.cost * s3, pf.cost * c3 - pf.sint * s3
            fine = filonLeaf3(pf, width / 4, s0, c0, s1, c1, s2, c2, kcos, i, i + 1, i + 2) +
                   filonLeaf3(pf, width / 4, s2, c2, s3, c3, s4, c4, kcos, i + 2, i + 3, i + 4)
            coarse = filonLeaf3(pc, width / 2, s0, c0, s2, c2, s4, c4, kcos, i, i + 2, i + 4)
            integral += (16 * fine - coarse) / 15
        end
        return lewisPrice(isCall, integral, strike, forward, p.τ, discountDf, p.vControl, p.pi)
    end
    local fp::FilonParams
    @inbounds for i = 1:2:nx-2
        if abs(diff - (kcos[1, i+2] - kcos[1, i])) > 1e-8
            fp = FilonParams(freq, kcos[1, i], kcos[1, i+2])
            diff = kcos[1, i+2] - kcos[1, i]
        end
        integral2 = filonCosSin3Points(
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
            freq,
        )
        integral += integral2
    end
    return lewisPrice(isCall, integral, strike, forward, p.τ, discountDf, p.vControl, p.pi)
end




struct FilonParams{T}
    α::T
    β::T
    γ::T
    cost::T
    sint::T
end

function FilonParams(t::T, x0::T, x2::T) where {T}
    theta = t * (x2 - x0) / 2
    return computeFilonParams(theta)
end

function belowFilonThreshold(theta::T)::Bool where {T}
    return abs(theta) <= 15 * eps(T)^0.125
end

function belowFilonThreshold(theta::Float64)::Bool
    return abs(theta) <= 1.0 / 6.0
end

@inline function computeFilonParams(theta::T) where {T}
    theta2 = theta^2
    local α, β, γ
    sint, cost = sincos(theta)

    if belowFilonThreshold(theta)
        α = theta * (theta2 * (2 / 45 + theta2 * (-2 / 315 + 2 * theta2 / 4725)))
        β =
            2 / 3 +
            theta2 *
            (2 / 15 + (theta2 * (-4 / 105 + theta2 * (2 / 567 - 4 * theta2 / 22275))))
        γ = 4 / 3 + theta2 * (-2 / 15 + theta2 * (1 / 210 - theta2 / 11340))
    else
        theta3 = theta2 * theta
        α = (theta2 + theta * sint * cost - 2.0 * sint * sint) / theta3
        β = (2 * theta + 2 * theta * cost * cost - 4 * sint * cost) / theta3
        γ = 4 * (sint - theta * cost) / theta3
    end
    return FilonParams(α, β, γ, cost, sint)
end


@inline function filonCosSin3Points(
    p::FilonParams{T},
    x0::T,
    x1::T,
    x2::T,
    fcos0::T,
    fcos1::T,
    fcos2::T,
    fsin0::T,
    fsin1::T,
    fsin2::T,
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

    s2nm1 = fsin1 * st1

    value = h * (p.α * (fsin0 * ct0 - fsin2 * ct2) + p.β * s2n + p.γ * s2nm1)
    c2n = fcos0 * ct0 / 2
    c2n += fcos2 * ct2 / 2

    c2nm1 = fcos1 * ct1
    value += h * (p.α * (fcos2 * st2 - fcos0 * st0) + p.β * c2n + p.γ * c2nm1)
    return value
end

#3-point Filon rule of the Lewis integrand on [x_i, x_k] (half width h), the sines and cosines of the frequency at the 3 points given
@inline function filonLeaf3(p::FilonParams, h, st0, ct0, st1, ct1, st2, ct2, kcos, i, j, k)
    @inbounds begin
        fc0, fc1, fc2 = kcos[2, i], kcos[2, j], kcos[2, k]
        fs0, fs1, fs2 = kcos[3, i], kcos[3, j], kcos[3, k]
    end
    value = p.α * (fs0 * ct0 - fs2 * ct2) + p.β * (fs0 * st0 + fs2 * st2) / 2 + p.γ * fs1 * st1
    value += p.α * (fc2 * st2 - fc0 * st0) + p.β * (fc0 * ct0 + fc2 * ct2) / 2 + p.γ * fc1 * ct1
    return h * value
end
