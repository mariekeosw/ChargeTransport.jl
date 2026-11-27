# Fermi-Dirac integrals of order -1/2, 1/2, 3/2 and 5/2 according to
#
#   A. J. MacLeod, "Algorithm 779: Fermi-Dirac functions of order -1/2, 1/2, 3/2, 5/2",
#   ACM Transactions on Mathematical Software 24 (1), 1998, pp. 1-12.
#
# Julia translation of the double precision Fortran 77 code (functions FDM0P5, FDP0P5, FDP1P5,
# FDP2P5 and CHEVAL). The Chebyshev coefficients and machine-dependent constants (IEEE double
# precision) are taken unchanged from the Fortran code. All functions are generic in the argument
# type, so they can be differentiated with ForwardDiff.
#
# Normalization (Eq. (2) in the paper):
#     F_k(x) = 1/Gamma(k+1) * Int_0^Inf t^k / (exp(t - x) + 1) dt,
# hence d/dx F_k(x) = F_{k-1}(x).

"""
$(TYPEDSIGNATURES)

Evaluate the Chebyshev series ``a_1/2 T_0(t) + a_2 T_1(t) + ... + a_N T_{N-1}(t)`` with the
Clenshaw method, using the Reinsch modification for ``|t| ≥ 0.6`` (function CHEVAL in
MacLeod's Algorithm 779).
"""
function chebyshevSeriesMacLeod(a::NTuple{N, Float64}, t::Real) where {N}

    u0 = zero(t); u1 = zero(t); u2 = zero(t)

    if abs(t) < 0.6 # standard Clenshaw method
        tt = t + t
        for i in N:-1:1
            u2 = u1
            u1 = u0
            u0 = tt * u1 + a[i] - u2
        end
        return (u0 - u2) / 2
    else # Reinsch modification
        d1 = zero(t); d2 = zero(t)
        if t > 0
            tt = (t - 0.5) - 0.5
            tt = tt + tt
            for i in N:-1:1
                d2 = d1
                u2 = u1
                d1 = tt * u2 + a[i] + d2
                u1 = d1 + u2
            end
            return (d1 + d2) / 2
        else
            tt = (t + 0.5) + 0.5
            tt = tt + tt
            for i in N:-1:1
                d2 = d1
                u2 = u1
                d1 = tt * u2 + a[i] - d2
                u1 = d1 - u2
            end
            return (d1 - d2) / 2
        end
    end
end

"""
$(TYPEDSIGNATURES)

Common implementation of MacLeod's Fermi-Dirac functions, Eqs. (10)-(12) in the paper:

  - ``x < -1``:       ``F_k(x) = exp(x) g_1(t_1)``,  ``t_1 = 2e exp(x) - 1``,
  - ``-1 ≤ x ≤ 2``:   ``F_k(x) = g_2(t_2)``,          ``t_2 = (2x - 1)/3``,
  - ``x > 2``:        ``F_k(x) = x^{k+1}/Γ(k+2) (1 ± g_3(t_3)/x^2)``,  ``t_3 = (50 - x^2)/(42 + x^2)``,

with the machine-precision shortcuts ``F_k = exp(x)`` for ``x < xmin1``, ``F_k = 0`` for
``x < xmin2`` and ``F_k = x^{k+1}/Γ(k+2)`` for ``x > xhigh1``.
"""
function fermiDiracMacLeod(x::Real, c)

    if x > c.xhigh2
        throw(DomainError(x, "argument too large for the Fermi-Dirac function of order $(c.order) (overflow)"))
    end

    if x < -1                              # Eq. (10)
        if x > c.xmin1
            expx = exp(x)
            t = c.twoe * expx - 1
            return expx * chebyshevSeriesMacLeod(c.arrfd1, t)
        elseif x < c.xmin2
            return zero(exp(x))            # exp(x) below smallest floating point number
        else
            return exp(x)                  # F_k(x) = exp(x) to machine precision
        end
    elseif x <= 2                          # Eq. (11)
        t = (2 * x - 1) / 3
        return chebyshevSeriesMacLeod(c.arrfd2, t)
    else                                   # Eq. (12)
        fd = x^c.m * sqrt(x) / c.gam       # x^(k+1) / Γ(k+2)
        if x <= c.xhigh1
            xsq = x * x
            t = (50 - xsq) / (42 + xsq)
            fd = fd * (1 + c.sgn * chebyshevSeriesMacLeod(c.arrfd3, t) / xsq)
        end
        return fd
    end
end

# coefficients and IEEE double precision constants of FDM0P5 (order -1/2)
const MacLeodFDM0P5 = (
    order = "-1/2",
    arrfd1 = (
        1.7863596385102265, -0.0999372007632333, 0.0064144652216054,
        -0.0004356415371345, 3.0521670031e-5, -2.181064811e-6,
        1.580050781e-7, -1.1562057e-8, 8.52586e-10,
        -6.32529e-11, 4.7159e-12, -3.53e-13,
        2.65e-14, -2.0e-15, 2.0e-16,
    ),
    arrfd2 = (
        1.6877111526052353, 0.5978360226336983, 0.0357226004541669,
        -0.0132144786506426, -0.0004040134207447, 0.0005330011846887,
        -1.48923504863e-5, -2.18863822916e-5, 1.9652084277e-6,
        8.565830466e-7, -1.407723133e-7, -3.05175803e-8,
        8.3524532e-9, 9.02575e-10, -4.455471e-10,
        -1.48342e-11, 2.19266e-11, -6.579e-13,
        -1.0009e-12, 9.36e-14, 4.2e-14,
        -7.1e-15, -1.6e-15, 4.0e-16,
    ),
    arrfd3 = (
        0.8707195029590563, 0.0059833110231733, -0.0432670470895746,
        -0.039308368160859, -0.0191482688045932, -0.0065582880980158,
        -0.0022276691516312, -0.0008466786936178, -0.0002807459489219,
        -9.55575024348e-5, -3.62367662803e-5, -1.09158468869e-5,
        -3.9356701e-6, -1.3108192725e-6, -2.468816388e-7,
        -1.048380311e-7, 2.36181487e-8, 2.27145359e-8,
        1.45775174e-8, 1.53926767e-8, 5.6924772e-9,
        5.0623068e-9, 2.3426075e-9, 1.2652275e-9,
        8.927773e-10, 2.994501e-10, 2.822785e-10,
        9.10685e-11, 6.96285e-11, 3.66225e-11,
        1.24351e-11, 1.45019e-11, 1.6645e-12,
        4.5856e-12, 6.092e-13, 9.331e-13,
        5.238e-13, -5.6e-15, 3.17e-13,
        -9.26e-14, 1.265e-13, -3.27e-14,
        2.76e-14, 3.3e-15, -4.2e-15,
        1.01e-14, -7.3e-15, 6.4e-15,
        -3.7e-15, 2.3e-15, -9.0e-16,
        2.0e-16, 2.0e-16, -3.0e-16,
        4.0e-16, -3.0e-16, 2.0e-16,
        -1.0e-16, 1.0e-16,
    ),
    xmin1 = -36.39023,
    xmin2 = -708.39641,
    xhigh1 = 67108864.0,
    xhigh2 = Inf,
    gam = 0.886226925452758,  # Γ(k+2)
    twoe = 5.43656365691809,  # 2e
    m = 0,  # x^(k+1) = x^m * sqrt(x)
    sgn = -1.0,  # sign in (1 ± g_3/x^2)
)

# coefficients and IEEE double precision constants of FDP0P5 (order 1/2)
const MacLeodFDP0P5 = (
    order = "1/2",
    arrfd1 = (
        1.8862968392734596, -0.0543580817644053, 0.002364497543972,
        -0.000121692936588, 6.8695130622e-6, -4.112076172e-7,
        2.56351628e-8, -1.6465008e-9, 1.081948e-10,
        -7.2392e-12, 4.915e-13, -3.38e-14,
        2.3e-15, -2.0e-16,
    ),
    arrfd2 = (
        2.698249278817061, 1.2389914141133012, 0.2291439379816278,
        0.0090316534687279, -0.0025776524691246, -5.83681605388e-5,
        6.93609458725e-5, -1.8061670265e-6, -2.1321530005e-6,
        1.754983951e-7, 6.6532547e-8, -1.01675977e-8,
        -1.9637597e-9, 5.075769e-10, 4.91469e-11,
        -2.33737e-11, -6.645e-13, 1.0115e-12,
        -3.13e-14, -4.12e-14, 3.8e-15,
        1.6e-15, -3.0e-16, -1.0e-16,
    ),
    arrfd3 = (
        2.5484384198009122, 0.0510439408960652, 0.0077493527628294,
        -0.0075041656584953, -0.0077540826320296, -0.0045810844539977,
        -0.0023431641587363, -0.0011788049513591, -0.0005802739359702,
        -0.0002825350700537, -0.0001388136651799, -6.80695084875e-5,
        -3.35356350608e-5, -1.66533018734e-5, -8.2714908266e-6,
        -4.1425714409e-6, -2.0805255294e-6, -1.0479767478e-6,
        -5.315273802e-7, -2.694061178e-7, -1.374878749e-7,
        -7.02308887e-8, -3.59543942e-8, -1.85106126e-8,
        -9.5023937e-9, -4.9184811e-9, -2.537195e-9,
        -1.3151532e-9, -6.835168e-10, -3.538244e-10,
        -1.853182e-10, -9.58983e-11, -5.04083e-11,
        -2.62238e-11, -1.37255e-11, -7.234e-12,
        -3.7429e-12, -2.0059e-12, -1.0269e-12,
        -5.551e-13, -2.857e-13, -1.52e-13,
        -8.11e-14, -4.1e-14, -2.34e-14,
        -1.1e-14, -6.7e-15, -3.0e-15,
        -1.9e-15, -9.0e-16, -5.0e-16,
        -3.0e-16, -1.0e-16, -1.0e-16,
    ),
    xmin1 = -35.7,
    xmin2 = -708.394,
    xhigh1 = 74546700.0,
    xhigh2 = 3.8392996e+205,
    gam = 1.329340388179137,  # Γ(k+2)
    twoe = 5.43656365691809,  # 2e
    m = 1,  # x^(k+1) = x^m * sqrt(x)
    sgn = 1.0,  # sign in (1 ± g_3/x^2)
)

# coefficients and IEEE double precision constants of FDP1P5 (order 3/2)
const MacLeodFDP1P5 = (
    order = "3/2",
    arrfd1 = (
        1.940654921037865, -0.0287867475518043, 0.0008509157952313,
        -3.32784525669e-5, 1.5171202058e-6, -7.62200874e-8,
        4.0955489e-9, -2.311964e-10, 1.35537e-11,
        -8.187e-13, 5.07e-14, -3.2e-15,
        2.0e-16,
    ),
    arrfd2 = (
        3.5862251615634304, 1.8518290056265752, 0.461234910241715,
        0.0579303976126881, 0.0017043790554875, -0.0003970520122496,
        -7.070249189e-6, 7.6599748792e-6, -1.857811333e-7,
        -1.832237956e-7, 1.39249495e-8, 4.6702027e-9,
        -6.671984e-10, -1.161292e-10, 2.84438e-11,
        2.4906e-12, -1.1431e-12, -2.79e-14,
        4.39e-14, -1.4e-15, -1.6e-15,
        1.0e-16, 1.0e-16,
    ),
    arrfd3 = (
        12.130758173688463, -0.1547501111287255, -0.0739007388850999,
        -0.0307235377959258, -0.0114548579330328, -0.0040567636809539,
        -0.0013980158373227, -0.0004454901810153, -0.0001173946112704,
        -1.48408980093e-5, 1.18895154223e-5, 1.46476958178e-5,
        1.1322874173e-5, 7.5762292948e-6, 4.7120400466e-6,
        2.8132628202e-6, 1.6370517341e-6, 9.351076272e-7,
        5.27868921e-7, 2.95107987e-7, 1.63860019e-7,
        9.05205409e-8, 4.97756975e-8, 2.72955863e-8,
        1.49214585e-8, 8.1420359e-9, 4.43492e-9,
        2.4116032e-9, 1.3105018e-9, 7.109736e-10,
        3.856721e-10, 2.089529e-10, 1.131735e-10,
        6.12785e-11, 3.31448e-11, 1.79419e-11,
        9.6953e-12, 5.2463e-12, 2.8343e-12,
        1.5323e-12, 8.284e-13, 4.472e-13,
        2.421e-13, 1.304e-13, 7.07e-14,
        3.81e-14, 2.06e-14, 1.11e-14,
        6.0e-15, 3.3e-15, 1.7e-15,
        1.1e-15, 5.0e-16, 3.0e-16,
        1.0e-16, 1.0e-16,
    ),
    xmin1 = -35.004,
    xmin2 = -708.396418,
    xhigh1 = 166674733.2,
    xhigh2 = 3.204467e+123,
    gam = 3.323350970447843,  # Γ(k+2)
    twoe = 5.43656365691809,  # 2e
    m = 2,  # x^(k+1) = x^m * sqrt(x)
    sgn = 1.0,  # sign in (1 ± g_3/x^2)
)

# coefficients and IEEE double precision constants of FDP2P5 (order 5/2)
const MacLeodFDP2P5 = (
    order = "5/2",
    arrfd1 = (
        1.9694416685896694, -0.0149691794643492, 0.0003006955816627,
        -8.946248595e-6, 3.298072025e-7, -1.39239298e-8,
        6.455885e-10, -3.20623e-11, 1.6783e-12,
        -9.16e-14, 5.2e-15, -3.0e-16,
    ),
    arrfd2 = (
        4.26428383986553, 2.343742688491287, 0.6727119780052075,
        0.1148826327965569, 0.0109363968046758, 0.0002567173957015,
        -5.05889983911e-5, -7.376215774e-7, 7.352998758e-7,
        -1.66421736e-8, -1.40920499e-8, 9.949192e-10,
        2.991457e-10, -4.01332e-11, -6.3546e-12,
        1.4793e-12, 1.181e-13, -5.24e-14,
        -1.1e-15, 1.8e-15, -1.0e-16,
        -1.0e-16,
    ),
    arrfd3 = (
        30.28956768598026, 1.1678976642060561, 0.6420591800821472,
        0.3461723868407417, 0.1840816790781889, 0.0973092435354509,
        0.0513973292675393, 0.0271709801041757, 0.0143833271401165,
        0.0076264863952155, 0.0040503695767202, 0.0021543961464149,
        0.0011475689901777, 0.0006120622369282, 0.0003268340337859,
        0.0001747145522742, 9.3487845786e-5, 5.00692212553e-5,
        2.68373821846e-5, 1.43957191251e-5, 7.72724407e-6,
        4.1503820336e-6, 2.2305118261e-6, 1.1993697093e-6,
        6.452344369e-7, 3.472822881e-7, 1.869964215e-7,
        1.007300272e-7, 5.42807561e-8, 2.92607829e-8,
        1.57785918e-8, 8.5110768e-9, 4.592276e-9,
        2.4785001e-9, 1.3380255e-9, 7.225103e-10,
        3.90235e-10, 2.108157e-10, 1.139122e-10,
        6.15638e-11, 3.32781e-11, 1.79919e-11,
        9.7288e-12, 5.2617e-12, 2.8461e-12,
        1.5397e-12, 8.331e-13, 4.508e-13,
        2.44e-13, 1.321e-13, 7.15e-14,
        3.87e-14, 2.1e-14, 1.14e-14,
        6.1e-15, 3.3e-15, 1.8e-15,
        1.1e-15, 5.0e-16, 3.0e-16,
        2.0e-16, 1.0e-16,
    ),
    xmin1 = -34.3107854,
    xmin2 = -708.396418,
    xhigh1 = 254599860.5,
    xhigh2 = 2.383665e+88,
    gam = 11.63172839656745,  # Γ(k+2)
    twoe = 5.43656365691809,  # 2e
    m = 3,  # x^(k+1) = x^m * sqrt(x)
    sgn = 1.0,  # sign in (1 ± g_3/x^2)
)

"""
$(TYPEDSIGNATURES)

Fermi-Dirac integral of order -1/2 (normalized with ``1/Γ(1/2)``), accurate to IEEE double
precision, according to A. J. MacLeod, Algorithm 779, ACM TOMS 24 (1998) 1-12.
It is the derivative of [`FermiDiracOneHalfMacLeod`](@ref).
"""
FermiDiracMinusOneHalfMacLeod(x::Real) = fermiDiracMacLeod(x, MacLeodFDM0P5)

"""
$(TYPEDSIGNATURES)

Fermi-Dirac integral of order 1/2 (normalized with ``1/Γ(3/2)``), accurate to IEEE double
precision, according to A. J. MacLeod, Algorithm 779, ACM TOMS 24 (1998) 1-12.
"""
FermiDiracOneHalfMacLeod(x::Real) = fermiDiracMacLeod(x, MacLeodFDP0P5)

"""
$(TYPEDSIGNATURES)

Fermi-Dirac integral of order 3/2 (normalized with ``1/Γ(5/2)``), accurate to IEEE double
precision, according to A. J. MacLeod, Algorithm 779, ACM TOMS 24 (1998) 1-12.
"""
FermiDiracThreeHalvesMacLeod(x::Real) = fermiDiracMacLeod(x, MacLeodFDP1P5)

"""
$(TYPEDSIGNATURES)

Fermi-Dirac integral of order 5/2 (normalized with ``1/Γ(7/2)``), accurate to IEEE double
precision, according to A. J. MacLeod, Algorithm 779, ACM TOMS 24 (1998) 1-12.
"""
FermiDiracFiveHalvesMacLeod(x::Real) = fermiDiracMacLeod(x, MacLeodFDP2P5)

"""
$(TYPEDSIGNATURES)

Derivative ``F'(x)`` of a statistics function. By default computed with ForwardDiff; for the
MacLeod Fermi-Dirac integrals the identity ``F_k' = F_{k-1}`` is used instead.
"""
derivativeStatistics(F, x) = ForwardDiff.derivative(F, x)
derivativeStatistics(::typeof(FermiDiracOneHalfMacLeod), x) = FermiDiracMinusOneHalfMacLeod(x)
derivativeStatistics(::typeof(FermiDiracThreeHalvesMacLeod), x) = FermiDiracOneHalfMacLeod(x)
derivativeStatistics(::typeof(FermiDiracFiveHalvesMacLeod), x) = FermiDiracThreeHalvesMacLeod(x)
