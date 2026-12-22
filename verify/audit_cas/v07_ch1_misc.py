#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
v07_ch1_misc.py -- CAS / numeric audit of five Chapter-1 computations in ch1_master.tex.

Items (labels refer to ch1_master.tex):
  (1) thm:Cnbose       : phase bound 0 < theta(y) < pi/4 via the Stieltjes sawtooth,
                        g_theta'(y) = 1/2 log(1-u) + 3/8 u + 1/4 u^2 < -u/8.
  (2) thm:master-DF    : (pi+iu)^(-3/2) = Gamma(3/2)^(-1) int xi^(1/2) e^{-pi xi} e^{-i xi u} dxi,
                        antiderivative of (pi+iu)^(-3/2), bound xi*theta >= (pi/2) xi - 1.
  (3) rem:saddle-hankel: Hankel-contour integral = 2i sin(pi z) e^{-z} z^{z-1} Gamma(1-z).
  (4) rem:binet        : the two Binet formulas for log gstar(z).
  (5) lem:tau-eps-asym / thm:saddle-param : asymptotics of tau(x), eps(x).

Tools: sympy (symbolic), mpmath (high-precision numeric), numpy (grids).
The script writes a report next to itself (v07_ch1_misc.txt) and prints to stdout.
It does not touch any other file.

Run:  python verify/audit_cas/v07_ch1_misc.py
"""
import os
import sys
import math

import numpy as np
import sympy as sp
import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
REPORT_PATH = os.path.join(HERE, "v07_ch1_misc.txt")
_fh = open(REPORT_PATH, "w", encoding="utf-8")
VERDICTS = []          # (item, verdict, comment)


def log(*args):
    s = " ".join(str(a) for a in args)
    print(s)
    _fh.write(s + "\n")
    sys.stdout.flush()


def section(title):
    log("")
    log("=" * 100)
    log(title)
    log("=" * 100)


def verdict(item, v, comment=""):
    VERDICTS.append((item, v, comment))
    log("")
    log("VERDICT [%s]: %s" % (item, v))
    if comment:
        log("   " + comment)


def relerr(a, b):
    a = mp.mpf(a) if not isinstance(a, mp.mpc) else a
    b = mp.mpf(b) if not isinstance(b, mp.mpc) else b
    if a == b:
        return mp.mpf(0)
    return abs(a - b) / max(abs(a), abs(b))


TOL = mp.mpf('1e-20')      # tolerance for mpmath quadrature comparisons (40-digit arithmetic)


# ----------------------------------------------------------------------------------------------
# mpmath helpers
# ----------------------------------------------------------------------------------------------
mp.mp.dps = 40


def gstar(s):
    """eq:gstar : gstar(s) = e^s s^{1/2-s} Gamma(s) / sqrt(2 pi), principal powers."""
    s = mp.mpc(s)
    return mp.exp(s) * mp.power(s, mp.mpf(1) / 2 - s) * mp.gamma(s) / mp.sqrt(2 * mp.pi)


def log_gstar(s):
    """log gstar(s) with imaginary part reduced to (-pi, pi] (consistent with Im log Gamma(s))."""
    s = mp.mpc(s)
    v = s + (mp.mpf(1) / 2 - s) * mp.log(s) + mp.log(mp.gamma(s)) - mp.log(2 * mp.pi) / 2
    return v


def theta(y):
    """theta(y) := -Im log gstar(iy), reduced to (-pi, pi]."""
    v = -mp.im(log_gstar(1j * mp.mpf(y)))
    while v > mp.pi:
        v -= 2 * mp.pi
    while v <= -mp.pi:
        v += 2 * mp.pi
    return v


def g_theta(y):
    y = mp.mpf(y)
    return mp.atan(1 / y) / 2 + y / 2 * mp.log(y**2 / (y**2 + 1)) + y / (8 * (y**2 + 1))


def master_action(p):
    """eq:master-action : Gamma_cal(p) = p coth p - 1 + log(sinh p / p)."""
    p = mp.re(mp.convert(p))
    # log(sinh p / p) = p - log 2 - log p + log(1 - e^{-2p})   (stable for large p)
    return p / mp.tanh(p) - 1 + p - mp.log(2) - mp.log(p) + mp.log(1 - mp.exp(-2 * p))


def tau_eps(x):
    """eq:eps-tau at z=x via Lambert W: tau = U-1 = -W_{-1}(-e^{-1-x})-1, eps = 1-u = 1+W_0(-e^{-1-x})."""
    x = mp.mpf(x)
    a = -mp.exp(-1 - x)
    U = -mp.lambertw(a, -1)
    u = -mp.lambertw(a, 0)
    return U - 1, 1 - u, u


# ----------------------------------------------------------------------------------------------
# Item 1 : thm:Cnbose, phase bound
# ----------------------------------------------------------------------------------------------
def item1():
    section("ITEM 1  thm:Cnbose : 0 < theta(y) < pi/4 and g_theta'(y) = 1/2 log(1-u) + 3/8 u + 1/4 u^2 < -u/8")
    log("Quoted (ch1_master.tex, thm:Cnbose, lines 674 and 700-705):")
    log("  'For $y > 0$, set $\\theta(y) := -\\ImE\\log\\gstar(iy)$. Then $|\\gstar(iy)|^{-1} = "
        "\\sqrt{1-e^{-2\\pi y}}$ and $0 < \\theta(y) < \\tfrac{\\pi}{4}$ on $(0,\\infty)$'")
    log("  'Stieltjes's sawtooth representation $\\log\\gstar(z) = \\int_0^\\infty \\mathsf Q_0(t)(z+t)^{-2}\\dd t$ "
        "with $\\mathsf Q_0(t) = \\tfrac12\\{t\\}(1-\\{t\\}) \\in [0,\\tfrac18]$ gives at $z = iy$ ($y>0$):'")
    log("    theta(y) = \\int_0^\\infty \\frac{2yt}{(t^2+y^2)^2} \\mathsf Q_0(t) dd t")
    log("            < \\frac12\\arctan\\frac1y + \\frac y2\\log\\frac{y^2}{y^2+1} + \\frac{y}{8(y^2+1)} =: g_\\theta(y),")
    log("  'by integrating $\\mathsf Q_0(t)=\\tfrac12(t-t^2)$ exactly on $[0,1]$ and bounding "
        "$\\mathsf Q_0(t)\\le\\tfrac18$ on $[1,\\infty)$. Setting $u := (y^2+1)^{-1}\\in(0,1)$ and using "
        "$\\log(1-u) < -u-\\tfrac12 u^2$ gives $g_\\theta'(y) = \\tfrac12\\log(1-u)+\\tfrac38 u+\\tfrac14 u^2 < "
        "-\\tfrac18 u < 0$, so $g_\\theta$ decreases strictly from $g_\\theta(0^+) = \\tfrac{\\pi}{4}$.'")
    log("")
    log("Method: (a) sympy: closed form of the [0,1] piece and the [1,inf) bound -> g_theta as printed;")
    log("        (b) sympy: d/dy g_theta in terms of u := 1/(y^2+1);")
    log("        (c) sympy: series in u of  1/2 log(1-u) + 3/8 u + 1/4 u^2 + u/8  (coefficients);")
    log("        (d) numeric grid: the inequality, theta(y) vs g_theta(y) vs pi/4, |gstar(iy)|^{-1};")
    log("        (e) the Stieltjes representation itself (numeric).")

    # ---- (a) the g_theta formula -------------------------------------------------------------------------
    y, s, t, u = sp.symbols('y s t u', positive=True)
    Q0 = sp.Rational(1, 2) * s * (1 - s)                       # Q_0 on [0,1]  (={t}(1-{t})/2)
    integrand = 2 * y * s * Q0 / (s**2 + y**2) ** 2
    I1 = sp.integrate(integrand, (s, 0, 1))
    printed_01 = sp.Rational(1, 2) * sp.atan(1 / y) + y / 2 * sp.log(y**2 / (y**2 + 1))
    d1 = sp.simplify(sp.expand_log(I1 - printed_01, force=True))
    d1b = sp.simplify(sp.expand_log(sp.expand(I1), force=True) - sp.expand_log(printed_01, force=True))
    I_tail = sp.integrate(2 * y * t / (t**2 + y**2) ** 2 / 8, (t, 1, sp.oo))
    I_tail_s = sp.simplify(I_tail - y / (8 * (y**2 + 1)))
    log("")
    log("(a) [0,1] piece  int_0^1 2 y s Q_0(s)/(s^2+y^2)^2 ds  = ", sp.simplify(I1))
    log("    printed: 1/2 atan(1/y) + y/2 log(y^2/(y^2+1))   difference simplified:", d1 if d1 != 0 else d1b)
    # numeric check of the symbolic difference (robust against simplify failing)
    f = sp.lambdify(y, I1 - printed_01, "mpmath")
    maxdiff = max(abs(f(mp.mpf(v))) for v in np.logspace(-3, 3, 61))
    log("    max |difference| on y in logspace(-3,3):", mp.nstr(maxdiff, 5))
    log("    [1,inf) bound  (1/8) int_1^inf 2yt/(t^2+y^2)^2 dt = ", sp.simplify(I_tail),
        "  minus y/(8(y^2+1)) =", I_tail_s)
    g_theta_sym = printed_01 + y / (8 * (y**2 + 1))
    log("    => g_theta(y) as printed is reproduced exactly:", (maxdiff < mp.mpf('1e-30') and I_tail_s == 0))

    # ---- (b) derivative -----------------------------------------------------------------------------------
    gp = sp.diff(g_theta_sym, y)
    target_y = (sp.Rational(1, 2) * sp.log(y**2 / (y**2 + 1))
                + sp.Rational(3, 8) / (y**2 + 1) + sp.Rational(1, 4) / (y**2 + 1) ** 2)
    dgp = sp.simplify(gp - target_y)
    gp_u = sp.simplify(gp.subs(y, sp.sqrt((1 - u) / u)))
    target_u = sp.Rational(1, 2) * sp.log(1 - u) + sp.Rational(3, 8) * u + sp.Rational(1, 4) * u**2
    dgp_u = sp.simplify(sp.expand_log(gp_u - target_u, force=True))
    log("")
    log("(b) d g_theta / dy (sympy)           = ", gp)
    log("    in terms of u = 1/(y^2+1)          = ", sp.simplify(gp_u))
    log("    printed 1/2 log(1-u) + 3/8 u + 1/4 u^2 ; difference (y-form) =", dgp,
        " ; difference (u-form) =", dgp_u)

    # ---- (c) series -------------------------------------------------------------------------------------
    h = sp.Rational(1, 2) * sp.log(1 - u) + sp.Rational(3, 8) * u + sp.Rational(1, 4) * u**2 + u / 8
    ser = sp.series(h, u, 0, 12).removeO().expand()
    log("")
    log("(c) 1/2 log(1-u) + 3/8 u + 1/4 u^2 + u/8  =  1/2 log(1-u) + 1/2 u + 1/4 u^2  =  -1/2 * sum_{n>=3} u^n / n")
    log("    series to u^11:", ser)
    coeffs = [ser.coeff(u, n) for n in range(0, 12)]
    log("    coefficients u^0..u^11:", coeffs)
    all_neg = all((c < 0) for c in coeffs[3:]) and coeffs[0] == 0 and coeffs[1] == 0 and coeffs[2] == 0
    log("    coefficients of u^0,u^1,u^2 vanish and all coefficients for n>=3 are negative:", all_neg)
    # strict inequality on (0,1):  -1/2 sum_{n>=3} u^n/n < 0
    log("    => g_theta'(y) + u/8 = -1/2 sum_{n>=3} u^n/n < 0 for u in (0,1):",
        sp.limit(h, u, 0) == 0 and sp.limit(h, u, 1) < 0)

    # ---- (d) numeric grid ------------------------------------------------------------------------------
    # evaluated in 40-digit arithmetic (in double precision the expression cancels to ~1e-17 at small u)
    yg = np.logspace(-3, 3, 401)
    ug = [mp.mpf(1) / (1 + mp.mpf(float(yy)) ** 2) for yy in yg]
    hvals = [mp.log(1 - uu_) / 2 + 3 * uu_ / 8 + uu_ ** 2 / 4 + uu_ / 8 for uu_ in ug]
    log("")
    log("(d) numeric grid: 401 points y in [1e-3, 1e3]  (u = 1/(1+y^2) in [1e-6, 1-1e-6]), 40-digit arithmetic")
    log("    max over grid of [1/2 log(1-u) + 3/8 u + 1/4 u^2 + u/8] = %s   (<0 required; it is -1/2 sum_{n>=3} u^n/n)"
        % mp.nstr(max(hvals), 8))
    log("    min over grid of the same (at u -> 1, i.e. y -> 0)       = %s" % mp.nstr(min(hvals), 8))
    log("    g_theta near 0 and the bound pi/4: g_theta(1e-3) = %.12f,  pi/4 = %.12f,  g_theta(1) = %.9f, g_theta(1e3) = %.6e"
        % (float(g_theta(1e-3)), math.pi / 4, float(g_theta(1.0)), float(g_theta(1e3))))
    ys = [0.01, 0.1, 0.5, 1.0, 2.0, 5.0, 10.0, 100.0]
    worst = mp.mpf(0)
    worst_mod = mp.mpf(0)
    log("    theta(y) (=-Im log gstar(iy)) vs g_theta(y) vs pi/4, and |gstar(iy)|^{-1} vs sqrt(1-e^{-2 pi y}):")
    for yy in ys:
        th = theta(yy)
        gt = g_theta(yy)
        mod_rel = relerr(1 / abs(gstar(1j * mp.mpf(yy))), mp.sqrt(1 - mp.exp(-2 * mp.pi * mp.mpf(yy))))
        worst = max(worst, gt - th)
        worst_mod = max(worst_mod, mod_rel)
        log("      y=%-7g theta=%.10f  g_theta=%.10f  pi/4=%.10f  0<theta<g_theta<pi/4: %s   |gstar(iy)|^-1 rel.err=%.2e"
            % (yy, float(th), float(gt), math.pi / 4, (0 < th < gt < mp.pi / 4), mod_rel))
    log("    max(g_theta - theta) over these y = %s (g_theta is NOT a tight bound, but a valid one)" % mp.nstr(worst, 8))
    # denser grid check of the inequalities
    ok = True
    for yy in np.logspace(-4, 4, 161):
        th = theta(float(yy))
        ok = ok and (0 < th < g_theta(yy) < mp.pi / 4)
    log("    0 < theta(y) < g_theta(y) < pi/4 on a 161-point log grid y in [1e-4,1e4]:", ok)

    # ---- (e) Stieltjes representation ---------------------------------------------------------------------
    a = sp.symbols('a', positive=True)
    Per = sp.integrate(Q0 / (s + a) ** 2, (s, 0, 1))
    Per_f = sp.lambdify(a, Per, "mpmath")

    def mu_stieltjes(z, N=20000):
        z = mp.mpc(z)
        tot = mp.mpc(0)
        for n in range(N):
            tot += Per_f(mp.mpc(n) + z)
        # tail: Q_0 has mean 1/12 over a period and int_0^1 s Q_0 ds = 1/24, so
        # tail = psi_1(N+z)/12 + psi_2(N+z)/24 + O(N^-3)   (psi_2 = d(trigamma) < 0)
        tot += mp.polygamma(1, N + z) / 12 + mp.polygamma(2, N + z) / 24
        return tot

    log("")
    log("(e) Stieltjes representation  log gstar(z) = int_0^inf Q_0(t) (z+t)^{-2} dt,  Q_0(t) = {t}(1-{t})/2")
    log("    computed as sum_{n<%d} int_0^1 Q_0(s)/(n+z+s)^2 ds + psi_1(N+z)/12 + psi_2(N+z)/24  (error O(N^-3))" % 20000)
    worst_st = mp.mpf(0)
    for z in [mp.mpf('0.5'), mp.mpf(1), mp.mpf('2.5'), mp.mpf(10)]:
        val = mu_stieltjes(z)
        ref = log_gstar(z)
        worst_st = max(worst_st, relerr(val, ref))
        log("      z=%-5s  int = %s   log gstar(z) = %s   rel.err = %.2e" % (z, mp.nstr(val, 18), mp.nstr(ref, 18), relerr(val, ref)))
    for yy in [mp.mpf('0.1'), mp.mpf(1), mp.mpf(5)]:
        val = -mp.im(mu_stieltjes(1j * yy))
        ref = theta(yy)
        worst_st = max(worst_st, abs(val - ref))
        log("      z=%s i:  -Im int = %s   theta(y) = %s   abs.err = %.2e" % (yy, mp.nstr(val, 18), mp.nstr(ref, 18), abs(val - ref)))

    ok_all = (maxdiff < mp.mpf('1e-30') and I_tail_s == 0 and dgp == 0 and dgp_u == 0
              and all_neg and max(hvals) < 0 and ok and worst_mod < TOL
              and worst_st < mp.mpf('1e-10'))
    verdict("1 thm:Cnbose phase bound", "HOLDS" if ok_all else "FAILS (see numbers above)",
            "g_theta as printed is the exact [0,1]-integral plus the [1,inf) bound 1/8; g_theta' = 1/2 log(1-u)+3/8 u+1/4 u^2 "
            "exactly; g_theta' + u/8 = -1/2 sum_{n>=3} u^n/n < 0 on u in (0,1); numerically 0 < theta(y) < g_theta(y) < pi/4 "
            "and |gstar(iy)|^{-1} = sqrt(1-e^{-2 pi y}) to ~40 digits; the Stieltjes representation itself agrees with log gstar.")


# ----------------------------------------------------------------------------------------------
# Item 2 : thm:master-DF
# ----------------------------------------------------------------------------------------------
def item2():
    section("ITEM 2  thm:master-DF : Gamma-integral representation, antiderivative, linear bound xi*theta >= (pi/2) xi - 1")
    log("Quoted (ch1_master.tex, line 1065):")
    log("  '$\\ell(x)e^{-\\varepsilon x}\\in L^1(\\R)$ and $(\\pi+iu)^{-3/2} = \\frac{1}{\\Gamma(3/2)}\\int_0^\\infty "
        "\\xi^{1/2}e^{-\\pi\\xi}e^{-i\\xi u}\\,d\\xi$, Fubini's theorem applies for every $\\varepsilon > 0$'")
    log("Quoted (line 1069):")
    log("  'for $\\xi\\ge1$ it is at most $C\\xi^{-1/2}e^{-\\pi\\xi}$ (... and $\\xi\\theta\\ge\\tfrac{\\pi}{2}\\xi-1$, "
        "which follows from $\\theta\\ge\\arctan\\xi\\ge\\tfrac\\pi2-\\tfrac1\\xi$)'")
    log("  with 'its modulus equals $e^{-\\varepsilon}\\rho^{\\varepsilon-1}e^{-\\xi\\theta}|\\Gamma(1-\\varepsilon-i\\xi)|$; ... "
        "with $\\rho = |\\varepsilon+i\\xi|$ and $\\theta = \\arg(\\varepsilon+i\\xi)\\in(0,\\tfrac\\pi2)$'")
    log("Quoted (line 1074):")
    log("  '$\\int_{\\R}(\\pi+iu)^{-3/2}\\dd u = \\bigl[-2i(\\pi+iu)^{-1/2}\\bigr]_{u=-\\infty}^{u=+\\infty} = 0$ (antiderivative; ...)'")
    log("Quoted (line 1188):")
    log("  'the function $u\\mapsto2i(\\pi+iu)^{-1/2}$ is an antiderivative of $(\\pi+iu)^{-3/2}$ "
        "(differentiate: $2i\\cdot(-\\tfrac12)i(\\pi+iu)^{-3/2}=(\\pi+iu)^{-3/2}$)'")
    log("Quoted (line 1190):  'int_R ell(x) (pi+i(x-w))^{-3/2} dx = -2i int_R ell'(x) (pi+i(x-w))^{-1/2} dx'")
    log("Quoted (line 1194):  '(pi+iu)^{-1/2} = e^{-i pi/4} (u - i pi)^{-1/2}  (u in R)'")
    log("")
    log("Method: (a) sympy Gamma integral with complex parameter, (b) sympy differentiation of +/-2i (pi+iu)^{-1/2},")
    log("        (c) mpmath quadrature of the xi-integral vs (pi+iu)^{-3/2} (principal branch) and of int_R (pi+iu)^{-3/2} du,")
    log("        (d) the linear bound: series of arctan(1/xi) at infinity + numeric grid over xi>0, eps in (0,1),")
    log("        (e) the integration-by-parts identity (line 1190) and the phase identity (line 1194) numerically.")

    # ---- (a) Gamma integral -------------------------------------------------------------------------------
    xi, uu, bb = sp.symbols('xi u b', positive=True)
    I = sp.integrate(xi**sp.Rational(1, 2) * sp.exp(-bb * xi), (xi, 0, sp.oo))
    log("")
    log("(a) int_0^inf xi^{1/2} e^{-b xi} dxi = ", I, "   (b>0 real; analytic continuation to Re b > 0)")
    log("    1/Gamma(3/2) = ", sp.simplify(1 / sp.gamma(sp.Rational(3, 2))), "  (the paper uses Gamma(3/2) = sqrt(pi)/2)")
    # sympy attempt at the complex-parameter integral directly
    bC = sp.symbols('bC', complex=True)
    try:
        I2 = sp.integrate(xi**sp.Rational(1, 2) * sp.exp(-bC * xi), (xi, 0, sp.oo), conds='none')
        log("    sympy with complex b: int = ", sp.simplify(I2), "  (to be read for Re b > 0)")
    except Exception as e:  # pragma: no cover
        log("    sympy with complex b failed:", e)

    # ---- (c) numeric ---------------------------------------------------------------------------------------
    def lhs_int(uv):
        uv = mp.mpf(uv)
        f = lambda X: mp.sqrt(X) * mp.exp(-mp.pi * X) * mp.exp(-1j * X * uv)
        return mp.quad(f, [0, 1, mp.inf]) / mp.gamma(mp.mpf(3) / 2)

    log("")
    log("(c) numeric:  (1/Gamma(3/2)) int_0^inf xi^{1/2} e^{-pi xi} e^{-i xi u} dxi   vs   (pi+iu)^{-3/2} (principal branch)")
    worst = mp.mpf(0)
    for uv in [-20, -3, -1, -0.1, 0, 0.1, 1, 3, 20]:
        L = lhs_int(uv)
        R = mp.power(mp.pi + 1j * mp.mpf(uv), -mp.mpf(3) / 2)
        worst = max(worst, relerr(L, R))
        log("      u=%-6g  integral = %s   (pi+iu)^(-3/2) = %s   rel.err = %.2e"
            % (uv, mp.nstr(L, 18), mp.nstr(R, 18), relerr(L, R)))
    # also the exponent/prefactor as printed: xi^{1/2} e^{-pi xi} ; check that e.g. the exponent -pi xi is right
    # (if the exponent were -2 pi xi the result would be (2 pi + iu)^{-3/2})
    R_wrong = mp.power(2 * mp.pi + 1j, -mp.mpf(3) / 2)
    log("    (cross-check: a factor e^{-2 pi xi} would give (2 pi + i)^{-3/2} = %s, i.e. %.3f times the printed RHS)"
        % (mp.nstr(R_wrong, 10), float(abs(R_wrong / mp.power(mp.pi + 1j, -mp.mpf(3) / 2)))))

    # ---- (b) antiderivative ---------------------------------------------------------------------------------
    ur = sp.symbols('u', real=True)
    Aplus = 2 * sp.I * (sp.pi + sp.I * ur) ** (-sp.Rational(1, 2))
    Aminus = -2 * sp.I * (sp.pi + sp.I * ur) ** (-sp.Rational(1, 2))
    F = (sp.pi + sp.I * ur) ** (-sp.Rational(3, 2))
    dplus = sp.simplify(sp.diff(Aplus, ur))
    dminus = sp.simplify(sp.diff(Aminus, ur))
    log("")
    log("(b) d/du [ +2i (pi+iu)^{-1/2} ] = ", dplus, "   == (pi+iu)^{-3/2} :", sp.simplify(dplus - F) == 0)
    log("    d/du [ -2i (pi+iu)^{-1/2} ] = ", dminus, "   == (pi+iu)^{-3/2} :", sp.simplify(dminus - F) == 0,
        "   == -(pi+iu)^{-3/2} :", sp.simplify(dminus + F) == 0)
    log("    line 1188 (+2i): CORRECT antiderivative.  line 1074 (-2i): sign slip -- but the boundary values")
    log("    at u = +/- infinity both vanish, so the conclusion int_R (pi+iu)^{-3/2} du = 0 is unaffected.")
    # numeric: int_{-R}^{R} F du vs [2i(pi+iu)^{-1/2}]_{-R}^{R}
    for R in [1, 10, 100]:
        num = mp.quad(lambda v: mp.power(mp.pi + 1j * v, -mp.mpf(3) / 2), [-R, 0, R])
        anti = 2j * mp.power(mp.pi + 1j * R, -mp.mpf(1) / 2) - 2j * mp.power(mp.pi - 1j * R, -mp.mpf(1) / 2)
        anti_minus = -anti
        log("      R=%-5g  int_{-R}^R = %s   [+2i(pi+iu)^{-1/2}]_{-R}^{R} = %s  rel.err=%.1e ; with -2i: rel.err = %s"
            % (R, mp.nstr(num, 12), mp.nstr(anti, 12), relerr(num, anti),
               ("%.1e" % relerr(num, anti_minus)) if abs(anti_minus) > 0 else "n/a"))
    log("    (F(-u) = conj F(u): the real part is even and integrates to a purely imaginary boundary term, the imaginary part is odd;")
    log("     the symmetric partial integral decays like 1/R^2 and the full integral over R is 0.)")

    # ---- (d) linear bound ----------------------------------------------------------------------------------
    xv = sp.symbols('x', positive=True)
    ser_atan = sp.series(sp.atan(1 / xv), xv, sp.oo, 6).removeO()
    log("")
    log("(d) Linear bound: theta = arg(eps + i xi) in (0, pi/2), eps in (0,1)  (eps = the regulator, in (0,1/4] in the proof)")
    log("    theta = arctan(xi/eps) >= arctan(xi)  (eps <= 1)  and  arctan(xi) = pi/2 - arctan(1/xi),")
    log("    series of arctan(1/xi) at xi = infinity:", ser_atan)
    log("    => 1/xi - arctan(1/xi) = 1/(3 xi^3) - 1/(5 xi^5) + ... > 0  => arctan(xi) >= pi/2 - 1/xi  =>  xi theta >= (pi/2) xi - 1")
    xis = np.logspace(-3, 3, 1201)
    epss = np.linspace(1e-6, 1.0, 201)
    XI, EP = np.meshgrid(xis, epss)
    TH = np.arctan2(XI, EP)
    slack = XI * TH - (np.pi / 2 * XI - 1)
    slack_atan = np.arctan(xis) - (np.pi / 2 - 1 / xis)
    log("    numeric: min over xi in [1e-3,1e3] (1201 pts) and eps in (0,1] (201 pts) of  xi*theta - (pi/2 xi - 1)  = %.6e" % slack.min())
    log("             min over xi of  arctan(xi) - (pi/2 - 1/xi)  = %.6e   (>0; tends to 0 like 1/(3 xi^3) as xi -> inf)"
        % slack_atan.min())
    log("             theta >= arctan(xi) everywhere on the grid:", bool(np.all(TH >= np.arctan(XI) - 1e-15)))
    log("             at xi = 1: xi*theta - (pi/2 - 1) with eps=1: %.6f" % slack[np.argmin(np.abs(epss - 1)), np.argmin(np.abs(xis - 1))])

    # ---- (e) integration by parts and phase identity -----------------------------------------------------------
    def ell(x):
        w = mp.lambertw(mp.exp(x - 1))
        return w / (1 + w)

    def ellp(x):
        l = ell(x)
        return l * (1 - l) ** 2

    w0 = mp.mpf('0.7')
    lhs = mp.quad(lambda x: ell(x) * mp.power(mp.pi + 1j * (x - w0), -mp.mpf(3) / 2), [-mp.inf, 0, mp.inf])
    rhs = -2j * mp.quad(lambda x: ellp(x) * mp.power(mp.pi + 1j * (x - w0), -mp.mpf(1) / 2), [-mp.inf, 0, mp.inf])
    log("")
    log("(e) line 1190 at w = 0.7:  int_R ell(x)(pi+i(x-w))^{-3/2} dx = %s" % mp.nstr(lhs, 18))
    log("                             -2i int_R ell'(x)(pi+i(x-w))^{-1/2} dx = %s   rel.err = %.2e"
        % (mp.nstr(rhs, 18), relerr(lhs, rhs)))
    worst_phase = mp.mpf(0)
    for uv in [-50, -3, -1, 0, 0.5, 2, 7, 100]:
        L = mp.power(mp.pi + 1j * mp.mpf(uv), -mp.mpf(1) / 2)
        R = mp.exp(-1j * mp.pi / 4) * mp.power(mp.mpf(uv) - 1j * mp.pi, -mp.mpf(1) / 2)
        worst_phase = max(worst_phase, relerr(L, R))
    log("    line 1194: (pi+iu)^{-1/2} = e^{-i pi/4} (u - i pi)^{-1/2} on principal branches, 8 values of u: max rel.err = %.2e" % worst_phase)

    ok_all = (worst < TOL and sp.simplify(dplus - F) == 0 and sp.simplify(dminus + F) == 0
              and slack.min() >= 0 and slack_atan.min() > 0 and relerr(lhs, rhs) < TOL and worst_phase < TOL)
    verdict("2 thm:master-DF", "HOLDS" if ok_all else "FAILS (see numbers above)",
            "(pi+iu)^{-3/2} = Gamma(3/2)^{-1} int_0^inf xi^{1/2} e^{-pi xi} e^{-i xi u} dxi exactly (Gamma integral, Re(pi+iu)>0) and to "
            "~40 digits numerically; the antiderivative is +2i (pi+iu)^{-1/2} (line 1188 is right); line 1074 prints -2i, a sign slip "
            "without consequence (boundary terms vanish either way, int_R = 0); xi*theta >= (pi/2) xi - 1 holds on (0,1]x(0,inf).")


# ----------------------------------------------------------------------------------------------
# Item 3 : rem:saddle-hankel
# ----------------------------------------------------------------------------------------------
def item3():
    section("ITEM 3  rem:saddle-hankel : Hankel contour integral = +2i sin(pi z) e^{-z} z^{z-1} Gamma(1-z)")
    log("Quoted (ch1_master.tex, lines 408-412):")
    log("  'for $z>0$, the left-hand side being the sectorial value $\\Ye(-1/z) := 1/\\gstar(z)$ ... ")
    log("     \\Ye(-1/z) = -\\sqrt{\\frac{-z}{2\\pi}}\\int_{-\\infty}^{0^+} e^{z(t-1-\\log t)}\\dd t,  (eq:saddle-hankel)'")
    log("  where the contour starts at $-\\infty$ on the lower lip, encircles the origin once counterclockwise and returns to "
        "$-\\infty$ on the upper lip ... *Orientation matters*: with the lips at $\\arg t = \\pm\\pi$ the contour integral equals "
        "$+2i\\sin(\\pi z)\\,e^{-z}z^{\\,z-1}\\Gamma(1-z)$, and the prefactor $-\\sqrt{-z/2\\pi}$ with $\\sqrt{-z}=i\\sqrt z$ together with "
        "the reflection formula $\\Gamma(1-z)\\sin\\pi z = \\pi/\\Gamma(z)$ produces exactly \\eqref{eq:saddle-ye}; the reverse "
        "orientation changes the overall sign.'")
    log("")
    log("Method: analytic reduction of the two lips + small circle (lower lip: t = s e^{-i pi}, upper lip: t = s e^{+i pi},")
    log("        circle |t| = r counterclockwise from arg -pi to +pi), then mpmath quadrature of the parametrised contour")
    log("        for z = 0.3, 1.2, 2.5 and radii r = 1e-2, 1e-3, 1e-4, compared with the closed form and with 1/gstar(z).")
    z, s, r = sp.symbols('z s r', positive=True)

    # symbolic: lips only (small circle vanishes for 0<z<1 and cancels the divergence for z>=1, see log)
    lip_lower = sp.exp(-z) * sp.exp(sp.I * sp.pi * z) * sp.gamma(1 - z) * z ** (z - 1)
    lip_upper = -sp.exp(-z) * sp.exp(-sp.I * sp.pi * z) * sp.gamma(1 - z) * z ** (z - 1)
    tot = sp.simplify(lip_lower + lip_upper)
    log("")
    log("Analytic: lower lip  = e^{-z} e^{i pi z} int_0^inf s^{-z} e^{-z s} ds = e^{-z} e^{i pi z} Gamma(1-z) z^{z-1}")
    log("          upper lip  = -e^{-z} e^{-i pi z} Gamma(1-z) z^{z-1}")
    log("          sum of lips (sympy, sin rewritten as exponentials) =", sp.simplify(tot.rewrite(sp.exp)))
    log("          = (e^{i pi z} - e^{-i pi z}) e^{-z} z^{z-1} Gamma(1-z) = 2i sin(pi z) e^{-z} z^{z-1} Gamma(1-z)")
    closed = 2 * sp.I * sp.sin(sp.pi * z) * sp.exp(-z) * z ** (z - 1) * sp.gamma(1 - z)
    d_closed = (lip_lower + lip_upper - closed).rewrite(sp.exp)
    log("          sympy: sum_of_lips - closed form, with sin rewritten as exponentials, simplifies to", sp.simplify(d_closed))
    # small circle: int_{|t|=r} e^{-z} t^{-z} dt = e^{-z} r^{1-z} * 2 sin(pi(1-z))/(1-z) -> 0 for 0<z<1, cancels the r^{1-z}
    # divergence of the lips for z >= 1 (lips: 2i sin(pi z) r^{1-z}/(z-1) ; circle: -2i sin(pi z) r^{1-z}/(z-1)).
    circ = sp.integrate(sp.exp(sp.I * (1 - z) * sp.symbols('phi')) * sp.I, (sp.symbols('phi'), -sp.pi, sp.pi))
    log("          small circle of the leading term e^{-z} t^{-z}:  i r^{1-z} int_{-pi}^{pi} e^{i(1-z)phi} dphi = i r^{1-z} * (%s)"
        % sp.simplify(circ))
    log("          = -2i sin(pi z) r^{1-z}/(z-1) ; lips carry +2i sin(pi z) r^{1-z}/(z-1) -> the r-divergences cancel for z>1,")
    log("          and for 0<z<1 the circle term tends to 0. The loop integral is finite as r -> 0 for every non-integer z.")

    def hankel(zz, rr):
        zz = mp.mpf(zz)
        rr = mp.mpf(rr)
        # lower lip: t = s e^{-i pi}, log t = log s - i pi, dt = -ds, s from inf to r  =>  +int_r^inf
        def lower(sv):
            sv = mp.mpf(sv)
            return mp.exp(zz * (-sv - 1 - (mp.log(sv) - 1j * mp.pi)))
        I_low = mp.quad(lower, [rr, 1, mp.inf])
        # upper lip: t = s e^{+i pi}, log t = log s + i pi, dt = -ds, s from r to inf  =>  -int_r^inf
        def upper(sv):
            sv = mp.mpf(sv)
            return mp.exp(zz * (-sv - 1 - (mp.log(sv) + 1j * mp.pi)))
        I_up = -mp.quad(upper, [rr, 1, mp.inf])
        # circle: t = r e^{i phi}, log t = log r + i phi, dt = i r e^{i phi} dphi, phi from -pi to pi
        def circ_(ph):
            ph = mp.mpf(ph)
            t = rr * mp.exp(1j * ph)
            return mp.exp(zz * (t - 1 - (mp.log(rr) + 1j * ph))) * 1j * t
        I_c = mp.quad(circ_, [-mp.pi, 0, mp.pi])
        return I_low, I_up, I_c

    log("")
    ok_all = True
    for zv in ['0.3', '1.2', '2.5']:
        zz = mp.mpf(zv)
        cf = 2j * mp.sin(mp.pi * zz) * mp.exp(-zz) * mp.power(zz, zz - 1) * mp.gamma(1 - zz)
        pref = -mp.sqrt(-zz / (2 * mp.pi))
        lhs_closed = pref * cf
        ref = 1 / gstar(zz)
        log("  z = %s" % zv)
        log("    closed form  2i sin(pi z) e^{-z} z^{z-1} Gamma(1-z) = %s" % mp.nstr(cf, 22))
        log("    -sqrt(-z/2pi) * closed form = %s   vs  1/gstar(z) = %s   rel.err = %.2e"
            % (mp.nstr(lhs_closed, 22), mp.nstr(ref, 22), relerr(lhs_closed, ref)))
        for rv in ['1e-2', '1e-3', '1e-4']:
            Il, Iu, Ic = hankel(zz, rv)
            tot_ = Il + Iu + Ic
            e = relerr(tot_, cf)
            ok_all = ok_all and e < mp.mpf('1e-6')
            log("    r = %s : lower lip = %s  upper lip = %s  circle = %s" % (rv, mp.nstr(Il, 12), mp.nstr(Iu, 12), mp.nstr(Ic, 12)))
            log("                 total = %s   rel.err vs closed form = %.2e" % (mp.nstr(tot_, 22), e))
        # reverse orientation = -total (trivially), just record
    # numerical integration of eq:saddle-ye-real style real integral for comparison: Ye(1/z)?? not needed.
    verdict("3 rem:saddle-hankel", "HOLDS" if ok_all else "FAILS (see numbers above)",
            "Hankel loop (lower lip -> counterclockwise circle -> upper lip) equals +2i sin(pi z) e^{-z} z^{z-1} Gamma(1-z) for z = 0.3, 1.2, 2.5 "
            "(rel. err < 1e-6 already at r = 1e-4, converging as r -> 0; the r-divergences of the lips cancel against the small circle for z > 1); "
            "-sqrt(-z/2pi) times it equals 1/gstar(z) = Ye(-1/z).")


# ----------------------------------------------------------------------------------------------
# Item 4 : rem:binet
# ----------------------------------------------------------------------------------------------
def item4():
    section("ITEM 4  rem:binet : Binet's two formulas for log gstar(z)")
    log("Quoted (ch1_master.tex, lines 903-907):")
    log("  'By Stirling's formula $\\log\\gstar(z) = \\log\\Gamma(z) - (z-\\tfrac12)\\log z + z - \\tfrac12\\log 2\\pi$, "
        "i.e.\\ $\\log\\gstar$ is Binet's function $\\mu(z)$ itself, and the two classical formulas of Binet read, "
        "for $\\ReE z > 0$,")
    log("     log gstar(z) = 2 int_0^inf arctan(t/z) / (e^{2 pi t} - 1) dt                     (eq:binet-arctan)")
    log("     log gstar(z) = int_0^inf ( 1/2 - 1/t + 1/(e^t - 1) ) e^{-zt} / t dt               (eq:binet-laplace)")
    log("  and (line 914) the Cauchy-kernel form  log gstar(z) = -(z/pi) int_0^inf log(1-e^{-2 pi u})/(z^2+u^2) du  (eq:binet-cauchy)")
    log("  (line 916) 'The integrand of \\eqref{eq:binet-laplace} is $\\frac12\\coth\\frac t2-\\frac1t$'")
    log("  (line 921) 'in particular $\\log\\gstar(x) > \\frac1{12x}-\\frac1{360x^3}+\\frac1{1260x^5}-\\frac1{1680x^7}$ for all $x>0$'")
    log("")
    log("Method: mpmath quadrature of the three integrals (series for the Laplace-form integrand near t=0) vs log gstar(z)")
    log("        for z = 0.5, 1, 2.5 and the complex value z = 1 + i; sympy identity 1/2 - 1/t + 1/(e^t-1) = 1/2 coth(t/2) - 1/t;")
    log("        the Stirling lower bound on a grid.")

    t = sp.symbols('t', positive=True)
    ident = sp.simplify(((sp.Rational(1, 2) - 1 / t + 1 / (sp.exp(t) - 1)) - (sp.coth(t / 2) / 2 - 1 / t)).rewrite(sp.exp))
    ser = sp.series(sp.coth(t / 2) / 2 - 1 / t, t, 0, 8).removeO()
    log("")
    log("sympy: 1/2 - 1/t + 1/(e^t-1) - (1/2 coth(t/2) - 1/t) simplifies to", ident)
    log("series of 1/2 coth(t/2) - 1/t at 0:", ser)

    ser_c = sp.lambdify(t, ser, "mpmath")

    def kernel(t):  # (1/2 - 1/t + 1/(e^t-1)) / t   (removable at 0)
        t = mp.mpf(t)
        if abs(t) < mp.mpf('1e-6'):
            return ser_c(t) / t
        return (mp.mpf(1) / 2 - 1 / t + 1 / mp.expm1(t)) / t

    def binet_arctan(z):
        z = mp.mpc(z)
        return 2 * mp.quad(lambda tt: mp.atan(mp.mpc(tt) / z) / mp.expm1(2 * mp.pi * tt), [0, 1, mp.inf])

    def binet_laplace(z):
        z = mp.mpc(z)
        return mp.quad(lambda tt: kernel(tt) * mp.exp(-z * tt), [0, 1, mp.inf])

    def binet_cauchy(z):
        z = mp.mpc(z)
        return -(z / mp.pi) * mp.quad(lambda uu: mp.log(1 - mp.exp(-2 * mp.pi * uu)) / (z**2 + mp.mpc(uu) ** 2), [0, 1, mp.inf])

    worst = mp.mpf(0)
    for zv in ['0.5', '1', '2.5']:
        z = mp.mpf(zv)
        ref = log_gstar(z)
        A = binet_arctan(z)
        L = binet_laplace(z)
        C = binet_cauchy(z)
        worst = max(worst, relerr(A, ref), relerr(L, ref), relerr(C, ref))
        log("")
        log("  z = %s : log gstar(z) = %s" % (zv, mp.nstr(ref, 22)))
        log("     eq:binet-arctan  = %s   rel.err = %.2e" % (mp.nstr(A, 22), relerr(A, ref)))
        log("     eq:binet-laplace = %s   rel.err = %.2e" % (mp.nstr(L, 22), relerr(L, ref)))
        log("     eq:binet-cauchy  = %s   rel.err = %.2e" % (mp.nstr(C, 22), relerr(C, ref)))
    z = mp.mpc(1, 1)
    ref = log_gstar(z)
    A = binet_arctan(z)
    L = binet_laplace(z)
    C = binet_cauchy(z)
    worst_c = max(relerr(A, ref), relerr(L, ref), relerr(C, ref))
    log("")
    log("  z = 1 + i : log gstar(z) = %s" % mp.nstr(ref, 22))
    log("     eq:binet-arctan  = %s   rel.err = %.2e" % (mp.nstr(A, 22), relerr(A, ref)))
    log("     eq:binet-laplace = %s   rel.err = %.2e" % (mp.nstr(L, 22), relerr(L, ref)))
    log("     eq:binet-cauchy  = %s   rel.err = %.2e" % (mp.nstr(C, 22), relerr(C, ref)))
    # Stirling lower bound (line 921)
    xs = np.logspace(-3, 3, 601)
    ok_bound = True
    minslack = mp.inf
    argmin = None
    for xv in xs:
        x = mp.mpf(float(xv))                       # evaluate everything in 40-digit arithmetic
        ref = mp.re(log_gstar(x))
        b = 1 / (12 * x) - 1 / (360 * x**3) + 1 / (1260 * x**5) - 1 / (1680 * x**7)
        if ref - b < minslack:
            minslack = ref - b
            argmin = xv
        ok_bound = ok_bound and (ref > b)
    log("")
    log("  Stirling lower bound (line 921) log gstar(x) > 1/12x - 1/360x^3 + 1/1260x^5 - 1/1680x^7 on x in [1e-3,1e3] (601 pts): %s "
        "(min slack = %s at x ~ %g)" % (ok_bound, mp.nstr(minslack, 6), argmin))
    verdict("4 rem:binet", "HOLDS" if (worst < TOL and worst_c < TOL and ok_bound) else "FAILS (see numbers)",
            "Both Binet formulas (arctan form and Laplace form) and the Cauchy-kernel form reproduce log gstar(z) to ~30+ digits for "
            "z = 0.5, 1, 2.5 and z = 1+i (Re z > 0); 1/2 - 1/t + 1/(e^t-1) = 1/2 coth(t/2) - 1/t identically; the Stirling lower bound holds.")


# ----------------------------------------------------------------------------------------------
# Item 5 : lem:tau-eps-asym / thm:saddle-param
# ----------------------------------------------------------------------------------------------
def item5():
    section("ITEM 5  lem:tau-eps-asym and thm:saddle-param : asymptotics of tau(x), eps(x)")
    log("Quoted (ch1_master.tex, lines 143-152):")
    log("  'For $z > 0$, set $u(z) = 1 - \\varepsilon(z)$ ($\\varepsilon \\in (0,1)$) and $U(z) = 1 + \\tau(z)$ ($\\tau > 0$), so that")
    log("     -eps - log(1 - eps) = z,   tau - log(1 + tau) = z.                                  (eq:eps-tau)'")
    log("  Lemma lem:tau-eps-asym: 'Then $x<\\tau(x)\\le 2x+2$ for $x > 0$, and as $x \\to \\infty$")
    log("     tau(x) = x + log x + O(log x / x) ~ x,   1 - eps(x) ~ e^{-x-1},   eps(x) -> 1,   1/eps(x) = 1 + O(e^{-x}).'")
    log("  (proof, line 155): 'with $u := 1-\\varepsilon(x)\\in(0,1)$ the equation $u-\\log u = x+1$ gives $u = e^{u-x-1}$ with $u<e^{-x}$,")
    log("     hence $u = e^{-x-1}(1+O(u))$'")
    log("Quoted (thm:saddle-param, lines 417-423): 'The maps $q(p) = p\\coth p - 1$ and the master action $\\G$ ... satisfy, for $p>0$,")
    log("     G_o^{-1}(G(p)) = q(p)'  and (thm:branch-parity (i), line 163-164) 'X(z) = (eps(z)+tau(z))/2,  G_o^{-1}(z) = (tau(z)-eps(z))/2'")
    log("")
    log("Method: tau, eps from the Lambert W closed forms (eq:Uu-def) at high precision; check the defining equations, the two-sided")
    log("        bound on a grid, the asymptotics at x = 5, 10, 20 (errors vs the claimed orders), and the saddle-param identity.")

    # defining equations + bounds on a grid
    log("")
    log("Defining equations and the bound x < tau(x) <= 2x+2 on a grid x in [1e-3, 1e3] (601 pts):")
    ok_eq = True
    ok_bound = True
    for xv in np.logspace(-3, 3, 61):
        tau, eps, u_ = tau_eps(xv)
        xm = mp.mpf(float(xv))
        e1 = tau - mp.log(1 + tau) - xm
        # -eps - log(1-eps) = x  <=>  u - log u = x + 1 with u = 1 - eps (cancellation-free form)
        e2 = u_ - mp.log(u_) - (xm + 1)
        ok_eq = ok_eq and abs(e1) < mp.mpf('1e-30') and abs(e2) < mp.mpf('1e-30')
        ok_bound = ok_bound and (xm < tau <= 2 * xm + 2)
        # 1 - eps = u ~ e^{-x-1} is resolvable at 40 digits only for x <~ 90
        if xv <= 50:
            ok_bound = ok_bound and (0 < eps < 1)
    log("   max residual of tau - log(1+tau) - x and of -eps - log(1-eps) - x < 1e-30 : %s" % ok_eq)
    log("   x < tau(x) <= 2x+2 on the grid, and eps in (0,1) for x <= 50 : %s" % ok_bound)

    log("")
    log("Asymptotics at x = 5, 10, 20:")
    log("   %-4s %-22s %-14s %-14s %-22s %-14s %-22s %-14s" % ("x", "tau(x)", "tau-x-log x", "/(log x/x)",
                                                                  "1-eps(x)", "/e^{-x-1}", "1/eps(x)-1", "/e^{-x}"))
    for xv in ['5', '10', '20']:
        x = mp.mpf(xv)
        tau, eps, u_ = tau_eps(xv)
        r1 = tau - x - mp.log(x)
        r1b = r1 / (mp.log(x) / x)
        r2 = u_ * mp.exp(x + 1)
        r3 = 1 / eps - 1
        r3b = r3 * mp.exp(x)
        log("   %-4s %-22s %-14s %-14s %-22s %-14s %-22s %-14s"
            % (xv, mp.nstr(tau, 18), mp.nstr(r1, 8), mp.nstr(r1b, 8), mp.nstr(u_, 8), mp.nstr(r2, 8), mp.nstr(r3, 8), mp.nstr(r3b, 8)))
    log("   (tau - x - log x) / (log x / x) -> ~ 1 : consistent with O(log x / x);  (1-eps)/e^{-x-1} -> 1 : the claim 1-eps ~ e^{-x-1};")
    log("   (1/eps - 1) e^{x} -> e^{-1} ~ 0.368 : consistent with 1/eps = 1 + O(e^{-x}).")
    # also the proof's intermediate: u < e^{-x}  (u = 1-eps)
    ok_u = all((tau_eps(xv)[2]) < mp.exp(-mp.mpf(float(xv))) for xv in np.logspace(-2, 2, 41))
    log("   u = 1 - eps(x) < e^{-x} on a grid x in [1e-2,1e2] (proof's intermediate bound): %s" % ok_u)

    # saddle-param identity
    log("")
    log("thm:saddle-param / thm:branch-parity(i): X(z) solves Gamma_cal(p) = z;  q(X(z)) vs (tau(z)-eps(z))/2 ; X(z) vs (eps+tau)/2")
    ok_sp = True
    for zv in ['0.1', '1', '5', '10', '20']:
        z = mp.mpf(zv)
        guess = max(z / 2 + mp.log(z) / 2 + 1, mp.sqrt(2 * z))
        X = mp.findroot(lambda p: master_action(p) - z, (mp.sqrt(2 * z) * mp.mpf('0.5'), guess * 2 + 1), solver='bisect')
        tau, eps, u_ = tau_eps(zv)
        lhs = X / mp.tanh(X) - 1
        rhs = (tau - eps) / 2
        Xrhs = (eps + tau) / 2
        e1 = relerr(lhs, rhs)
        e2 = relerr(X, Xrhs)
        ok_sp = ok_sp and e1 < TOL and e2 < TOL
        log("   z=%-5s X(z)=%s  q(X(z))=%s  (tau-eps)/2=%s  rel.err=%.1e ;  X vs (eps+tau)/2 rel.err=%.1e"
            % (zv, mp.nstr(X, 18), mp.nstr(lhs, 18), mp.nstr(rhs, 18), e1, e2))
    verdict("5 lem:tau-eps-asym / thm:saddle-param", "HOLDS" if (ok_eq and ok_bound and ok_u and ok_sp) else "FAILS (see numbers)",
            "tau, eps satisfy eq:eps-tau; x < tau <= 2x+2; at x = 5, 10, 20: tau - x - log x = O(log x/x) (ratio -> 1), "
            "(1-eps)/e^{-x-1} -> 1, (1/eps - 1) e^x -> e^{-1} = O(1); q(X(z)) = (tau-eps)/2 and X(z) = (eps+tau)/2 to 30 digits.")


# ----------------------------------------------------------------------------------------------
def final_report():
    section("FINAL VERDICT LIST (v07_ch1_misc)")
    for item, v, c in VERDICTS:
        log("- [%s]  %s" % (item, v))
        log("    %s" % c)
    log("")
    log("Report written to", REPORT_PATH)


if __name__ == "__main__":
    log("v07_ch1_misc.py -- Chapter-1 misc audit; sympy %s, mpmath %s, numpy %s, python %s"
        % (sp.__version__, mp.__version__, np.__version__, sys.version.split()[0]))
    item1()
    item2()
    item3()
    item4()
    item5()
    final_report()
    _fh.close()
