# Cumulants of the log-forward under the half Esscher tilt (alpha = 1/2) for the Heston model, with constant or
# piecewise-constant parameters. K(1/2+ε) = log E[exp((1/2+ε) X)], X = ln(F(T,T)/F(0,T)), is expanded to order ε⁴ and
# the tilted cumulants are c_n = n! [ε^n] K(1/2+ε).
#
# The Riccati solution is written in the linearised form B = -Q(1-E)/(d(1+E)+β(1-E)), E = exp(-dT), which depends on d
# only through d² (no branch choice), and in which the 1/σ² of A is removed with em(x)=eˣ-1-x and lm(y)=log(1+y)-y.
# The closed-form Taylor recurrences (generated code, dimensionless in d₀ = hypot(κ-ρσ/2, σ/2)) are used when
# z₀ = d₀T ≥ 0.05. For short horizons, a double power series in (τ, ε) taken from the Riccati equation avoids the
# cancellation of the O(T) pieces. For piecewise-constant parameters, the series is used while the horizon
# accumulated from maturity Σ d₀Δ stays below 0.05. Validated against 150-digit references to 1e-12 in c₄
# (see the half-contour COS addendum).
const HTTJet = NTuple{5,Float64}
@inline httadd(a::HTTJet, b::HTTJet) = a .+ b
@inline httscale(c, a::HTTJet) = c .* a
@inline httmul(a::HTTJet, b::HTTJet) = (a[1]*b[1],
    a[1]*b[2] + a[2]*b[1],
    a[1]*b[3] + a[2]*b[2] + a[3]*b[1],
    a[1]*b[4] + a[2]*b[3] + a[3]*b[2] + a[4]*b[1],
    a[1]*b[5] + a[2]*b[4] + a[3]*b[3] + a[4]*b[2] + a[5]*b[1])

@inline function httEm(x)
    abs(x) >= 0.5 && return expm1(x) - x
    x * x * evalpoly(x, (0.5, 0.16666666666666666, 0.041666666666666664, 0.008333333333333333, 0.001388888888888889, 0.0001984126984126984, 2.48015873015873e-05, 2.7557319223985893e-06, 2.755731922398589e-07, 2.505210838544172e-08, 2.08767569878681e-09, 1.6059043836821613e-10, 1.1470745597729725e-11, 7.647163731819816e-13, 4.779477332387385e-14, 2.8114572543455206e-15, 1.5619206968586225e-16))
end
@inline function httLm(y)
    abs(y) >= 0.25 && return log1p(y) - y
    t = y / (2 + y); t2 = t * t
    -y * t + t * t2 * evalpoly(t2, (0.6666666666666666, 0.4, 0.2857142857142857, 0.2222222222222222, 0.18181818181818182, 0.15384615384615385, 0.13333333333333333, 0.11764705882352941, 0.10526315789473684))
end

#Taylor coefficients of K(1/2+ε), constant parameters, closed form (generated recurrences).
function httClosed(κ, vbar, σ, ρ, v0, T, μ)
    kp = κ - 0.5ρ*σ
    d0 = hypot(kp, 0.5σ)
    if d0 == 0.0  # κ = σ = 0: K = μθ - v0*T*Q/2
        return (0.5μ - 0.125v0*T, μ, 0.5v0*T, 0.0, 0.0)
    end
    a = kp/d0; b = σ/d0; rb = -ρ*b; b2 = b*b; z0 = d0*T
    d2_1 = 2a*rb; d2_2 = rb*rb - b2
    d_0 = sqrt(1.0)
    d_i2 = 0.5/d_0
    d_1 = d2_1*d_i2
    d_2 = (d2_2 - (d_1*d_1))*d_i2
    d_3 = (-(d_1*d_2 + d_2*d_1))*d_i2
    d_4 = (-(d_1*d_3 + d_2*d_2 + d_3*d_1))*d_i2
    x_0 = (-z0)*d_0
    x_1 = (-z0)*d_1
    x_2 = (-z0)*d_2
    x_3 = (-z0)*d_3
    x_4 = (-z0)*d_4
    e_0 = exp(x_0)
    e_x = expm1(x_0)
    em_0 = httEm(x_0)
    e_1 = (1*x_1*e_0)/1
    em_1 = (1*x_1*e_x)/1
    e_2 = (1*x_1*e_1 + 2*x_2*e_0)/2
    em_2 = (1*x_1*e_1 + 2*x_2*e_x)/2
    e_3 = (1*x_1*e_2 + 2*x_2*e_1 + 3*x_3*e_0)/3
    em_3 = (1*x_1*e_2 + 2*x_2*e_1 + 3*x_3*e_x)/3
    e_4 = (1*x_1*e_3 + 2*x_2*e_2 + 3*x_3*e_1 + 4*x_4*e_0)/4
    em_4 = (1*x_1*e_3 + 2*x_2*e_2 + 3*x_3*e_1 + 4*x_4*e_x)/4
    dE_0 = d_0*(1 + e_0)
    dE_1 = d_0*e_1 + d_1*(1 + e_0)
    dE_2 = d_0*e_2 + d_1*e_1 + d_2*(1 + e_0)
    dE_3 = d_0*e_3 + d_1*e_2 + d_2*e_1 + d_3*(1 + e_0)
    dE_4 = d_0*e_4 + d_1*e_3 + d_2*e_2 + d_3*e_1 + d_4*(1 + e_0)
    bE_0 = a*(-e_x)
    bE_1 = a*(-e_1) + rb*(-e_x)
    bE_2 = a*(-e_2) + rb*(-e_1)
    bE_3 = a*(-e_3) + rb*(-e_2)
    bE_4 = a*(-e_4) + rb*(-e_3)
    den_0 = dE_0 + bE_0
    den_1 = dE_1 + bE_1
    den_2 = dE_2 + bE_2
    den_3 = dE_3 + bE_3
    den_4 = dE_4 + bE_4
    if a >= 0
        bd_0 = a + d_0
        bd_1 = rb + d_1
        bd_2 = d_2
        bd_3 = d_3
        bd_4 = d_4
        mh_iv = 1/bd_0
        mh_0 = -0.25*mh_iv
        mh_1 = (-(bd_1*mh_0))*mh_iv
        mh_2 = (1.0 - (bd_1*mh_1 + bd_2*mh_0))*mh_iv
        mh_3 = (-(bd_1*mh_2 + bd_2*mh_1 + bd_3*mh_0))*mh_iv
        mh_4 = (-(bd_1*mh_3 + bd_2*mh_2 + bd_3*mh_1 + bd_4*mh_0))*mh_iv
    else
        bm_0 = a - d_0
        bm_1 = rb - d_1
        bm_2 = -d_2
        bm_3 = -d_3
        bm_4 = -d_4
        ib2 = 1/b2
        mh_0 = bm_0*ib2
        mh_1 = bm_1*ib2
        mh_2 = bm_2*ib2
        mh_3 = bm_3*ib2
        mh_4 = bm_4*ib2
    end
    qe_0 = 0.25*(-e_x)
    qe_1 = 0.25*(-e_1)
    qe_2 = 0.25*(-e_2) + -1.0*(-e_x)
    qe_3 = 0.25*(-e_3) + -1.0*(-e_1)
    qe_4 = 0.25*(-e_4) + -1.0*(-e_2)
    B_iv = 1/den_0
    B_0 = (-qe_0)*B_iv
    B_1 = ((-qe_1) - (den_1*B_0))*B_iv
    B_2 = ((-qe_2) - (den_1*B_1 + den_2*B_0))*B_iv
    B_3 = ((-qe_3) - (den_1*B_2 + den_2*B_1 + den_3*B_0))*B_iv
    B_4 = ((-qe_4) - (den_1*B_3 + den_2*B_2 + den_3*B_1 + den_4*B_0))*B_iv
    hm_0 = mh_0*em_0
    hm_1 = mh_0*em_1 + mh_1*em_0
    hm_2 = mh_0*em_2 + mh_1*em_1 + mh_2*em_0
    hm_3 = mh_0*em_3 + mh_1*em_2 + mh_2*em_1 + mh_3*em_0
    hm_4 = mh_0*em_4 + mh_1*em_3 + mh_2*em_2 + mh_3*em_1 + mh_4*em_0
    A_iv = 1/d_0
    A_0 = hm_0*A_iv
    A_1 = (hm_1 - (d_1*A_0))*A_iv
    A_2 = (hm_2 - (d_1*A_1 + d_2*A_0))*A_iv
    A_3 = (hm_3 - (d_1*A_2 + d_2*A_1 + d_3*A_0))*A_iv
    A_4 = (hm_4 - (d_1*A_3 + d_2*A_2 + d_3*A_1 + d_4*A_0))*A_iv
    cK = (κ/d0)*(vbar/d0); cB = v0/d0
    if b2 > 1e-280   # below: lm-term ~ b² is negligible and 1/b² would overflow
        ms_0 = b2*mh_0
        ms_1 = b2*mh_1
        ms_2 = b2*mh_2
        ms_3 = b2*mh_3
        ms_4 = b2*mh_4
        my_0 = ms_0*(-e_x)
        my_1 = ms_0*(-e_1) + ms_1*(-e_x)
        my_2 = ms_0*(-e_2) + ms_1*(-e_1) + ms_2*(-e_x)
        my_3 = ms_0*(-e_3) + ms_1*(-e_2) + ms_2*(-e_1) + ms_3*(-e_x)
        my_4 = ms_0*(-e_4) + ms_1*(-e_3) + ms_2*(-e_2) + ms_3*(-e_1) + ms_4*(-e_x)
        dd_0 = 2.0*d_0
        dd_1 = 2.0*d_1
        dd_2 = 2.0*d_2
        dd_3 = 2.0*d_3
        dd_4 = 2.0*d_4
        y_iv = 1/dd_0
        y_0 = my_0*y_iv
        y_1 = (my_1 - (dd_1*y_0))*y_iv
        y_2 = (my_2 - (dd_1*y_1 + dd_2*y_0))*y_iv
        y_3 = (my_3 - (dd_1*y_2 + dd_2*y_1 + dd_3*y_0))*y_iv
        y_4 = (my_4 - (dd_1*y_3 + dd_2*y_2 + dd_3*y_1 + dd_4*y_0))*y_iv
        lm_u = 1/(1 + y_0)
        lm_0 = httLm(y_0)
        lml_1 = (y_1)*lm_u
        lm_1 = (-y_0*y_1)*lm_u
        lml_2 = (y_2 - (1*lml_1*y_1)/2)*lm_u
        lm_2 = (-y_0*y_2 - (1*lml_1*y_1)/2)*lm_u
        lml_3 = (y_3 - (1*lml_1*y_2 + 2*lml_2*y_1)/3)*lm_u
        lm_3 = (-y_0*y_3 - (1*lml_1*y_2 + 2*lml_2*y_1)/3)*lm_u
        lml_4 = (y_4 - (1*lml_1*y_3 + 2*lml_2*y_2 + 3*lml_3*y_1)/4)*lm_u
        lm_4 = (-y_0*y_4 - (1*lml_1*y_3 + 2*lml_2*y_2 + 3*lml_3*y_1)/4)*lm_u
        cA = -2/b2
        K0 = cK*(A_0 + cA*lm_0) + cB*B_0 + 0.5μ
        K1 = cK*(A_1 + cA*lm_1) + cB*B_1 + μ
        K2 = cK*(A_2 + cA*lm_2) + cB*B_2
        K3 = cK*(A_3 + cA*lm_3) + cB*B_3
        K4 = cK*(A_4 + cA*lm_4) + cB*B_4
    else
        K0 = cK*A_0 + cB*B_0 + 0.5μ
        K1 = cK*A_1 + cB*B_1 + μ
        K2 = cK*A_2 + cB*B_2
        K3 = cK*A_3 + cB*B_3
        K4 = cK*A_4 + cB*B_4
    end
    return (K0, K1, K2, K3, K4)
end

#One constant-parameter period of length Δ starting from B(0)=b (ε-series): returns (B, ΔA), closed form.
function httPeriodClosed(bin, κ, vbar, σ, ρ, Δ)
    kp = κ - 0.5ρ*σ
    d0 = hypot(kp, 0.5σ)
    a = kp/d0; b = σ/d0; rb = -ρ*b; b2 = b*b; z0 = d0*Δ
    d2_1 = 2a*rb; d2_2 = rb*rb - b2
    bh_0 = d0*bin[1]; bh_1 = d0*bin[2]; bh_2 = d0*bin[3]; bh_3 = d0*bin[4]; bh_4 = d0*bin[5]
    d_0 = sqrt(1.0)
    d_i2 = 0.5/d_0
    d_1 = d2_1*d_i2
    d_2 = (d2_2 - (d_1*d_1))*d_i2
    d_3 = (-(d_1*d_2 + d_2*d_1))*d_i2
    d_4 = (-(d_1*d_3 + d_2*d_2 + d_3*d_1))*d_i2
    x_0 = (-z0)*d_0
    x_1 = (-z0)*d_1
    x_2 = (-z0)*d_2
    x_3 = (-z0)*d_3
    x_4 = (-z0)*d_4
    e_0 = exp(x_0)
    e_x = expm1(x_0)
    em_0 = httEm(x_0)
    e_1 = (1*x_1*e_0)/1
    em_1 = (1*x_1*e_x)/1
    e_2 = (1*x_1*e_1 + 2*x_2*e_0)/2
    em_2 = (1*x_1*e_1 + 2*x_2*e_x)/2
    e_3 = (1*x_1*e_2 + 2*x_2*e_1 + 3*x_3*e_0)/3
    em_3 = (1*x_1*e_2 + 2*x_2*e_1 + 3*x_3*e_x)/3
    e_4 = (1*x_1*e_3 + 2*x_2*e_2 + 3*x_3*e_1 + 4*x_4*e_0)/4
    em_4 = (1*x_1*e_3 + 2*x_2*e_2 + 3*x_3*e_1 + 4*x_4*e_x)/4
    sb_0 = b2*bh_0
    sb_1 = b2*bh_1
    sb_2 = b2*bh_2
    sb_3 = b2*bh_3
    sb_4 = b2*bh_4
    bs_0 = a - sb_0
    bs_1 = rb - sb_1
    bs_2 = -sb_2
    bs_3 = -sb_3
    bs_4 = -sb_4
    dE_0 = d_0*(1 + e_0)
    dE_1 = d_0*e_1 + d_1*(1 + e_0)
    dE_2 = d_0*e_2 + d_1*e_1 + d_2*(1 + e_0)
    dE_3 = d_0*e_3 + d_1*e_2 + d_2*e_1 + d_3*(1 + e_0)
    dE_4 = d_0*e_4 + d_1*e_3 + d_2*e_2 + d_3*e_1 + d_4*(1 + e_0)
    bE_0 = bs_0*(-e_x)
    bE_1 = bs_0*(-e_1) + bs_1*(-e_x)
    bE_2 = bs_0*(-e_2) + bs_1*(-e_1) + bs_2*(-e_x)
    bE_3 = bs_0*(-e_3) + bs_1*(-e_2) + bs_2*(-e_1) + bs_3*(-e_x)
    bE_4 = bs_0*(-e_4) + bs_1*(-e_3) + bs_2*(-e_2) + bs_3*(-e_1) + bs_4*(-e_x)
    den_0 = dE_0 + bE_0
    den_1 = dE_1 + bE_1
    den_2 = dE_2 + bE_2
    den_3 = dE_3 + bE_3
    den_4 = dE_4 + bE_4
    bb_0 = a*bh_0
    bb_1 = a*bh_1 + rb*bh_0
    bb_2 = a*bh_2 + rb*bh_1
    bb_3 = a*bh_3 + rb*bh_2
    bb_4 = a*bh_4 + rb*bh_3
    b2x_0 = 2.0*bb_0
    b2x_1 = 2.0*bb_1
    b2x_2 = 2.0*bb_2
    b2x_3 = 2.0*bb_3
    b2x_4 = 2.0*bb_4
    n1_0 = 0.25 + b2x_0
    n1_1 = b2x_1
    n1_2 = -1.0 + b2x_2
    n1_3 = b2x_3
    n1_4 = b2x_4
    sbb_0 = sb_0*bh_0
    sbb_1 = sb_0*bh_1 + sb_1*bh_0
    sbb_2 = sb_0*bh_2 + sb_1*bh_1 + sb_2*bh_0
    sbb_3 = sb_0*bh_3 + sb_1*bh_2 + sb_2*bh_1 + sb_3*bh_0
    sbb_4 = sb_0*bh_4 + sb_1*bh_3 + sb_2*bh_2 + sb_3*bh_1 + sb_4*bh_0
    N_0 = n1_0 - sbb_0
    N_1 = n1_1 - sbb_1
    N_2 = n1_2 - sbb_2
    N_3 = n1_3 - sbb_3
    N_4 = n1_4 - sbb_4
    ne_0 = N_0*(-e_x)
    ne_1 = N_0*(-e_1) + N_1*(-e_x)
    ne_2 = N_0*(-e_2) + N_1*(-e_1) + N_2*(-e_x)
    ne_3 = N_0*(-e_3) + N_1*(-e_2) + N_2*(-e_1) + N_3*(-e_x)
    ne_4 = N_0*(-e_4) + N_1*(-e_3) + N_2*(-e_2) + N_3*(-e_1) + N_4*(-e_x)
    dB_iv = 1/den_0
    dB_0 = ne_0*dB_iv
    dB_1 = (ne_1 - (den_1*dB_0))*dB_iv
    dB_2 = (ne_2 - (den_1*dB_1 + den_2*dB_0))*dB_iv
    dB_3 = (ne_3 - (den_1*dB_2 + den_2*dB_1 + den_3*dB_0))*dB_iv
    dB_4 = (ne_4 - (den_1*dB_3 + den_2*dB_2 + den_3*dB_1 + den_4*dB_0))*dB_iv
    if a >= 0
        bd_0 = a + d_0
        bd_1 = rb + d_1
        bd_2 = d_2
        bd_3 = d_3
        bd_4 = d_4
        mh_iv = 1/bd_0
        mh_0 = -0.25*mh_iv
        mh_1 = (-(bd_1*mh_0))*mh_iv
        mh_2 = (1.0 - (bd_1*mh_1 + bd_2*mh_0))*mh_iv
        mh_3 = (-(bd_1*mh_2 + bd_2*mh_1 + bd_3*mh_0))*mh_iv
        mh_4 = (-(bd_1*mh_3 + bd_2*mh_2 + bd_3*mh_1 + bd_4*mh_0))*mh_iv
    else
        bm_0 = a - d_0
        bm_1 = rb - d_1
        bm_2 = -d_2
        bm_3 = -d_3
        bm_4 = -d_4
        ib2 = 1/b2
        mh_0 = bm_0*ib2
        mh_1 = bm_1*ib2
        mh_2 = bm_2*ib2
        mh_3 = bm_3*ib2
        mh_4 = bm_4*ib2
    end
    hm_0 = mh_0*em_0
    hm_1 = mh_0*em_1 + mh_1*em_0
    hm_2 = mh_0*em_2 + mh_1*em_1 + mh_2*em_0
    hm_3 = mh_0*em_3 + mh_1*em_2 + mh_2*em_1 + mh_3*em_0
    hm_4 = mh_0*em_4 + mh_1*em_3 + mh_2*em_2 + mh_3*em_1 + mh_4*em_0
    hb_0 = bh_0*(-e_x)
    hb_1 = bh_0*(-e_1) + bh_1*(-e_x)
    hb_2 = bh_0*(-e_2) + bh_1*(-e_1) + bh_2*(-e_x)
    hb_3 = bh_0*(-e_3) + bh_1*(-e_2) + bh_2*(-e_1) + bh_3*(-e_x)
    hb_4 = bh_0*(-e_4) + bh_1*(-e_3) + bh_2*(-e_2) + bh_3*(-e_1) + bh_4*(-e_x)
    hn_0 = hm_0 + hb_0
    hn_1 = hm_1 + hb_1
    hn_2 = hm_2 + hb_2
    hn_3 = hm_3 + hb_3
    hn_4 = hm_4 + hb_4
    A_iv = 1/d_0
    A_0 = hn_0*A_iv
    A_1 = (hn_1 - (d_1*A_0))*A_iv
    A_2 = (hn_2 - (d_1*A_1 + d_2*A_0))*A_iv
    A_3 = (hn_3 - (d_1*A_2 + d_2*A_1 + d_3*A_0))*A_iv
    A_4 = (hn_4 - (d_1*A_3 + d_2*A_2 + d_3*A_1 + d_4*A_0))*A_iv
    cK = (κ/d0)*(vbar/d0); id0 = 1/d0
    if b2 > 1e-280
        mb_0 = mh_0 - bh_0
        mb_1 = mh_1 - bh_1
        mb_2 = mh_2 - bh_2
        mb_3 = mh_3 - bh_3
        mb_4 = mh_4 - bh_4
        ms_0 = b2*mb_0
        ms_1 = b2*mb_1
        ms_2 = b2*mb_2
        ms_3 = b2*mb_3
        ms_4 = b2*mb_4
        my_0 = ms_0*(-e_x)
        my_1 = ms_0*(-e_1) + ms_1*(-e_x)
        my_2 = ms_0*(-e_2) + ms_1*(-e_1) + ms_2*(-e_x)
        my_3 = ms_0*(-e_3) + ms_1*(-e_2) + ms_2*(-e_1) + ms_3*(-e_x)
        my_4 = ms_0*(-e_4) + ms_1*(-e_3) + ms_2*(-e_2) + ms_3*(-e_1) + ms_4*(-e_x)
        dd_0 = 2.0*d_0
        dd_1 = 2.0*d_1
        dd_2 = 2.0*d_2
        dd_3 = 2.0*d_3
        dd_4 = 2.0*d_4
        y_iv = 1/dd_0
        y_0 = my_0*y_iv
        y_1 = (my_1 - (dd_1*y_0))*y_iv
        y_2 = (my_2 - (dd_1*y_1 + dd_2*y_0))*y_iv
        y_3 = (my_3 - (dd_1*y_2 + dd_2*y_1 + dd_3*y_0))*y_iv
        y_4 = (my_4 - (dd_1*y_3 + dd_2*y_2 + dd_3*y_1 + dd_4*y_0))*y_iv
        lm_u = 1/(1 + y_0)
        lm_0 = httLm(y_0)
        lml_1 = (y_1)*lm_u
        lm_1 = (-y_0*y_1)*lm_u
        lml_2 = (y_2 - (1*lml_1*y_1)/2)*lm_u
        lm_2 = (-y_0*y_2 - (1*lml_1*y_1)/2)*lm_u
        lml_3 = (y_3 - (1*lml_1*y_2 + 2*lml_2*y_1)/3)*lm_u
        lm_3 = (-y_0*y_3 - (1*lml_1*y_2 + 2*lml_2*y_1)/3)*lm_u
        lml_4 = (y_4 - (1*lml_1*y_3 + 2*lml_2*y_2 + 3*lml_3*y_1)/4)*lm_u
        lm_4 = (-y_0*y_4 - (1*lml_1*y_3 + 2*lml_2*y_2 + 3*lml_3*y_1)/4)*lm_u
        cA = -2/b2
        dA0 = cK*(A_0 + cA*lm_0)
        dA1 = cK*(A_1 + cA*lm_1)
        dA2 = cK*(A_2 + cA*lm_2)
        dA3 = cK*(A_3 + cA*lm_3)
        dA4 = cK*(A_4 + cA*lm_4)
    else
        dA0 = cK*A_0
        dA1 = cK*A_1
        dA2 = cK*A_2
        dA3 = cK*A_3
        dA4 = cK*A_4
    end
    return ((bh_0 - dB_0)*id0, (bh_1 - dB_1)*id0, (bh_2 - dB_2)*id0, (bh_3 - dB_3)*id0, (bh_4 - dB_4)*id0), (dA0, dA1, dA2, dA3, dA4)
end

#Constant parameters, (τ, ε) power series from the Riccati equation, for z₀ = d₀T < 0.05.
function httSeries(κ, vbar, σ, ρ, v0, T, μ)
    NTS = 12
    Q = (0.25, 0.0, -1.0, 0.0, 0.0)
    β = (κ - 0.5ρ * σ, -ρ * σ, 0.0, 0.0, 0.0)
    hs2 = 0.5σ * σ
    c = ntuple(_ -> (0.0, 0.0, 0.0, 0.0, 0.0), Val(12))
    c = Base.setindex(c, httscale(-0.5T, Q), 1)
    B = c[1]
    A = httscale(0.5T, c[1])
    @inbounds for j in 1:NTS-1
        conv = (0.0, 0.0, 0.0, 0.0, 0.0)
        for i in 1:j-1
            conv = httadd(conv, httmul(c[i], c[j-i]))
        end
        cj1 = httscale(T / (j + 1), httadd(httscale(-1.0, httmul(β, c[j])), httscale(hs2, conv)))
        c = Base.setindex(c, cj1, j + 1)
        B = httadd(B, cj1)
        A = httadd(A, httscale(T / (j + 2), cj1))
    end
    K = httadd(httscale(κ * vbar, A), httscale(v0, B))
    return (K[1] + 0.5μ, K[2] + μ, K[3], K[4], K[5])
end

#One period with B(0)=b, (τ, ε) power series, adaptive stop when a term is below 1e-17 of the sum in every ε-order.
function httPeriodSeries(b::HTTJet, κ, vbar, σ, ρ, Δ, W::Matrix{Float64})
    q0, q2 = 0.25, -1.0
    β0, β1 = κ - 0.5ρ * σ, -ρ * σ
    hs2 = 0.5σ * σ
    kv = κ * vbar
    @inbounds begin
        for k in 1:5
            W[k, 1] = b[k]
        end
        B = b
        S = httscale(Δ, b)
        for j in 0:size(W, 2)-2
            f = Δ / (j + 1)
            for k in 1:5
                s = 0.0
                for i in 0:j, l in 1:k
                    s += W[l, i+1] * W[k-l+1, j-i+1]
                end
                r = -β0 * W[k, j+1] + (k > 1 ? -β1 * W[k-1, j+1] : 0.0) + hs2 * s
                if j == 0
                    r -= 0.5 * (k == 1 ? q0 : k == 3 ? q2 : 0.0)
                end
                W[k, j+2] = f * r
            end
            cn = (W[1, j+2], W[2, j+2], W[3, j+2], W[4, j+2], W[5, j+2])
            B = httadd(B, cn)
            S = httadd(S, httscale(Δ / (j + 2), cn))
            if j >= 5
                done = true
                for k in 1:5
                    done &= abs(cn[k]) <= 1e-17 * abs(B[k])
                end
                done && break
            end
        end
    end
    return B, httscale(kv, S)
end

"""
    hestonHalfTiltCGF(p, τ)

Taylor coefficients (K₀,…,K₄) of K(1/2+ε) = log E[exp((1/2+ε) ln(F(τ,τ)/F(0,τ)))] for the Heston model with constant
(`HestonParams`) or piecewise-constant (`HestonTSParams`) parameters. The cumulants of the half-tilted density are n! Kₙ.
"""
function hestonHalfTiltCGF(p::HestonParams{Float64}, τ::Float64)
    κ, θ, σ, ρ, v0 = p.κ, p.θ, p.σ, p.ρ, p.v0
    z0 = hypot(κ - 0.5ρ * σ, 0.5σ) * τ
    return z0 < 0.05 ? httSeries(κ, θ, σ, ρ, v0, τ, 0.0) : httClosed(κ, θ, σ, ρ, v0, τ, 0.0)
end

function hestonHalfTiltCGF(p::HestonTSParams{Float64,Float64}, τ::Float64; zc=0.05)
    b = (0.0, 0.0, 0.0, 0.0, 0.0)
    A = b
    zacc = 0.0
    W = Matrix{Float64}(undef, 5, 32)
    n = length(p.startTime)
    tNext = τ
    for i in n:-1:1
        tStart = p.startTime[i]
        if tStart < τ
            Δ = min(tNext, τ) - tStart
            κ, θ, σ, ρ = p.κ[i], p.θ[i], p.σ[i], p.ρ[i]
            d0 = hypot(κ - 0.5ρ * σ, 0.5σ)
            zacc += d0 * Δ
            b, dA = (d0 == 0 || zacc < zc) ? httPeriodSeries(b, κ, θ, σ, ρ, Δ, W) : httPeriodClosed(b, κ, θ, σ, ρ, Δ)
            A = httadd(A, dA)
        end
        tNext = tStart
    end
    return httadd(A, httscale(p.v0, b))
end

function hestonHalfTiltCumulantsRobust(p, τ)
    K = hestonHalfTiltCGF(p, τ)
    return (K[2], 2K[3], 24K[5])
end
