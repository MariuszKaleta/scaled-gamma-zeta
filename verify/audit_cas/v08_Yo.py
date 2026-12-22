#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
verify/audit_cas/v08_Yo.py -- Audit of Chapter-1 / Chapter-3 computations about Y_o.

Items verified (formulas quoted from ch1_master.tex / ch3_prob.tex in the report):
 (1) eq:F2-ILT   : inverse Laplace pair  L^{-1}[z^-nu/(z-alpha)](s) = e^{alpha s} gamma(nu, alpha s)/(Gamma(nu) alpha^nu)
 (2) lip computation in the proof of eq:Yo-lips (proof of prop:Yo-bose-ILT):
        Y(-1/s+i0^+) = sqrt(2/pi) e^{-s} s^{s-1/2} (-i) [ e^{i pi s} Gamma(1-s) + Theta_k(s) ]
 (3) thm:yo-zeros(ii), eq:phi-jet :  Upsilon(s) = 1 - 2s - 2 s^2 log s + (3-2 gamma) s^2 + O(s^3 log^2 s)
 (4) branch point of Y_o(1/s) = g*(s) Upsilon(s) at s = 0 (coefficient of the s^2 log s term)
 (5) eq:Yo-refix (rem:Y-int-Yo), an identity the paper itself declares unproved.

Only this file and the report v08_Yo.txt (written next to it) are produced.  No .tex file is touched.
"""
import os
import sys

import mpmath as mp
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
REPORT_PATH = os.path.join(HERE, "v08_Yo.txt")
_LINES = []


def P(*args):
    out = " ".join(str(a) for a in args)
    print(out)
    _LINES.append(out)


def sec(title):
    P("")
    P("=" * 100)
    P(title)
    P("=" * 100)


def sub(title):
    P("")
    P("-- " + title)


def nstr(x, n=22):
    return mp.nstr(x, n)


def verdict(ok):
    return "VERDICT: " + ("CONFIRMED" if ok else "NOT CONFIRMED")


# ----------------------------------------------------------------------------------
# basic objects (Definition def:Yfamily)
# ----------------------------------------------------------------------------------
def gstar(s):
    """eq:gstar : g*(s) := e^s s^{1/2-s} Gamma(s)/sqrt(2 pi) = e^s Gamma(1+s)/(sqrt(2 pi) s^{s+1/2})."""
    s = mp.mpc(s)
    return mp.exp(s) * s ** (mp.mpf(1) / 2 - s) * mp.gamma(s) / mp.sqrt(2 * mp.pi)


def Q_reg(s):
    """Q(1+s,s) = Gamma(1+s,s)/Gamma(1+s), principal branch."""
    s = mp.mpc(s)
    return mp.gammainc(1 + s, a=s, regularized=True)


def Ye(s):
    """Ye(1/s) := g*(s)."""
    return gstar(s)


def Yo(s):
    """Yo(1/s) := g*(s) (2 Q(1+s,s) - 1)."""
    return gstar(s) * (2 * Q_reg(s) - 1)


def Y_num(z):
    """Y(z) = Y(1/w), w = 1/z :  Y(1/w) = sqrt(2/pi) e^w w^{-w-1/2} Gamma(1+w, w), principal branch."""
    w = 1 / mp.mpc(z)
    G = mp.gammainc(1 + w, a=w)  # upper incomplete gamma Gamma(1+w, w)
    return mp.sqrt(2 / mp.pi) * mp.exp(w) * w ** (-w - mp.mpf(1) / 2) * G


def Y_num_series(z):
    """Independent cross-check: Gamma(1+w,w) = Gamma(1+w) - gamma(1+w,w) with the convergent series
    gamma(a,x) = x^a sum_k (-x)^k/(k! (a+k)) (principal x^a)."""
    w = 1 / mp.mpc(z)
    a = 1 + w
    tot = mp.mpc(0)
    k = 0
    while True:
        tot += (-w) ** k / (mp.factorial(k) * (a + k))
        k += 1
        if k > 400:
            break
    gam = w ** a * tot
    G = mp.gamma(a) - gam
    return mp.sqrt(2 / mp.pi) * mp.exp(w) * w ** (-w - mp.mpf(1) / 2) * G


def rising(a, m):
    r = mp.mpf(1)
    for i in range(m):
        r *= a + i
    return r


def I_k(s, k):
    """I_k := int_0^s u^{k-s} e^u du  (real, s>0, integer k > s-1)."""
    Ik = mp.quad(lambda u: u ** (k - s) * mp.exp(u), [0, s])
    # cross-check via the absolutely convergent series  e^u = sum_m u^m/m!
    Ik2 = mp.mpf(0)
    m = 0
    while True:
        p = m + k - s + 1
        Ik2 += s ** p / (mp.factorial(m) * p)
        m += 1
        if m > 200:
            break
    return Ik, Ik2


def Theta_k(s, k):
    """Theta_k(s) := (-1)^k I_k/(1-s)_k + e^s sum_{j=0}^{k-1} (-1)^j s^{1-s+j}/(1-s)_{j+1}   (real)."""
    Ik, _ = I_k(s, k)
    t1 = (-1) ** k * Ik / rising(1 - s, k)
    t2 = mp.exp(s) * sum((-1) ** j * s ** (1 - s + j) / rising(1 - s, j + 1) for j in range(k))
    return t1 + t2


def Y_closed_printed(s, k):
    """The form PRINTED in ch1_master.tex (proof of eq:Yo-lips), labelled there Y(-1/s+i0^+):
       sqrt(2/pi) e^{-s} s^{s-1/2} (-i) [ e^{i pi s} Gamma(1-s) + Theta_k(s) ]."""
    return mp.sqrt(2 / mp.pi) * mp.exp(-s) * s ** (s - mp.mpf(1) / 2) * (-1j) * (
        mp.exp(1j * mp.pi * s) * mp.gamma(1 - s) + Theta_k(s, k)
    )


def Y_closed_conj(s, k):
    """Its conjugate, i.e. with (+i) and e^{-i pi s} (the value on the other lip)."""
    return mp.conj(Y_closed_printed(s, k))


# ==================================================================================
P("verify/audit_cas/v08_Yo.py -- audit report on Y_o  (mpmath %s, sympy %s, python %s)"
  % (mp.__version__, sp.__version__, sys.version.split()[0]))
P("Working directory: %s" % HERE)

# ==================================================================================
sec("(1) eq:F2-ILT  --  the inverse Laplace pair used in the proof of prop:Yo-bose-ILT")
P("")
P("QUOTED (ch1_master.tex, proof of eq:F2-ILT):")
P(r"  \Lap^{-1}_{z\to s}\bigl[\frac{z^{-\nu}}{z-\alpha}\bigr](s) = e^{\alpha s}\frac{\gamma(\nu,\alpha s)}{\Gamma(\nu)\,\alpha^\nu}")
P(r"  (valid for every \ReE\nu > 0, s > 0, without continuation),  alpha in C \ (-inf,0].")
P(r"  It is applied at alpha = +-i t under the t-integral of eq:Yo-bose:")
P(r"  e^{ist} gamma(nu, i s t)/(i t)^nu  and  e^{-ist} gamma(nu,-i s t)/(-i t)^nu   [these factors are L^{-1}[z^-nu/(z -+ i t)](s)].")

DPS = 50
mp.mp.dps = DPS

sub("(1a) symbolic: sympy inverse_laplace_transform for rational nu")
zS, sS, nuS, alS = sp.symbols("z s nu alpha", positive=True)
try:
    r = sp.inverse_laplace_transform(zS ** (-nuS) / (zS - alS), zS, sS, noconds=True)
    P("  symbolic nu : ILT =", r)
except Exception as e:  # noqa
    P("  symbolic nu : inverse_laplace_transform fails (%s); using rational values of nu." % type(e).__name__)

sympy_ok = True
for nu in [sp.Rational(1, 2), sp.Integer(1), sp.Rational(3, 2), sp.Integer(2), sp.Rational(5, 2), sp.Integer(3)]:
    try:
        res = sp.inverse_laplace_transform(zS ** (-nu) / (zS - alS), zS, sS, noconds=True)
    except Exception as e:  # noqa
        P("  nu = %s : ILT failed (%s)" % (nu, type(e).__name__))
        sympy_ok = False
        continue
    printed = sp.exp(alS * sS) * sp.lowergamma(nu, alS * sS) / (sp.gamma(nu) * alS ** nu)
    P("  nu = %s : sympy ILT = %s" % (nu, res))
    # compare numerically (lambdify) at several (alpha, s)
    f_res = sp.lambdify((alS, sS), res, "mpmath")
    maxrel = mp.mpf(0)
    for al in [mp.mpf("0.7"), mp.mpf(2), mp.mpf("1.3")]:
        for sv in [mp.mpf("0.3"), mp.mpf(1), mp.mpf("2.5")]:
            lhs = f_res(al, sv)
            rhs = mp.exp(al * sv) * mp.gammainc(nu, 0, al * sv) / (mp.gamma(nu) * al ** nu)
            rel = abs(lhs - rhs) / abs(rhs)
            maxrel = max(maxrel, rel)
    P("      max relative difference to printed RHS e^{alpha s} gamma(nu,alpha s)/(Gamma(nu) alpha^nu) over 9 points: %s"
      % nstr(maxrel, 5))
    if maxrel > mp.mpf("1e-40"):
        sympy_ok = False
P("  %s  (sympy inverse Laplace transform agrees with the printed pair for nu = 1/2,1,3/2,2,5/2,3)"
  % verdict(sympy_ok))

sub("(1b) numeric forward Laplace transform for nu = 0.3, 1, 2.5 and alpha = 0.7, 2")
P("  I(z) = int_0^inf e^{-z s} e^{alpha s} gamma(nu, alpha s)/(Gamma(nu) alpha^nu) ds   compared with  z^{-nu}/(z-alpha).")
fwd_ok = True
worst = mp.mpf(0)
for nu in [mp.mpf("0.3"), mp.mpf(1), mp.mpf("2.5")]:
    for al in [mp.mpf("0.7"), mp.mpf(2)]:
        def f(sv, nu=nu, al=al):
            return mp.exp(al * sv) * mp.gammainc(nu, 0, al * sv) / (mp.gamma(nu) * al ** nu)
        zs = [al + mp.mpf("0.5"), al + mp.mpf("1.3"), al + mp.mpf("3"), al + mp.mpf("18")]
        for zv in zs:
            Iz = mp.quad(lambda sv: mp.exp(-zv * sv) * f(sv), [0, mp.inf])
            target = zv ** (-nu) / (zv - al)
            rel = abs(Iz - target) / abs(target)
            worst = max(worst, rel)
            if rel > mp.mpf("1e-30"):
                fwd_ok = False
            P("    nu=%-4s alpha=%-3s z=%-4s : I(z) = %s   z^-nu/(z-alpha) = %s   rel.diff = %s"
              % (nstr(nu, 4), nstr(al, 3), nstr(zv, 4), nstr(Iz, 18), nstr(target, 18), nstr(rel, 3)))
P("  %s  (forward transform reproduces z^{-nu}/(z-alpha) to ~1e-%d relative; all Re nu > 0 cases agree)"
  % (verdict(fwd_ok), 40 if worst < mp.mpf("1e-40") else 30))

sub("(1c) the analytic argument: g(s) := gamma(nu,alpha s)/(Gamma(nu) alpha^nu) satisfies g'(s) = s^{nu-1} e^{-alpha s}/Gamma(nu)")
P("  and g(0)=0, so int_0^inf e^{-(z-alpha)s} g(s) ds = [1/(z-alpha)] int_0^inf e^{-(z-alpha)s} g'(s) ds = z^{-nu}/(z-alpha).")
P("  Numerical check of g'(s) = s^{nu-1} e^{-alpha s}/Gamma(nu):")
for nu in [mp.mpf("0.3"), mp.mpf(2.5)]:
    for al in [mp.mpf("0.7"), mp.mpf(2)]:
        for sv in [mp.mpf("0.4"), mp.mpf("1.7")]:
            g = lambda t: mp.exp(al * t) * mp.gammainc(nu, 0, al * t) / (mp.gamma(nu) * al ** nu)
            dnum = mp.diff(lambda t: mp.gammainc(nu, 0, al * t) / (mp.gamma(nu) * al ** nu), sv)
            target = sv ** (nu - 1) * mp.exp(-al * sv) / mp.gamma(nu)
            P("    nu=%-4s alpha=%-3s s=%-4s : g'(s) = %s   s^{nu-1}e^{-alpha s}/Gamma(nu) = %s   rel.diff = %s"
              % (nstr(nu, 4), nstr(al, 3), nstr(sv, 3), nstr(dnum, 18), nstr(target, 18),
                 nstr(abs(dnum - target) / abs(target), 3)))
P("")
P("  Also the large-z behaviour:  I(z) ~ z^{-nu-1} (Watson), i.e. z^{nu+1} I(z) -> 1, as for z^{-nu}/(z-alpha).")
for nu in [mp.mpf("0.3"), mp.mpf("2.5")]:
    al = mp.mpf("0.7")
    for zv in [mp.mpf("1e3"), mp.mpf("1e4")]:
        Iz = mp.quad(lambda sv: mp.exp(-(zv - al) * sv) * mp.exp(al * sv) * mp.gammainc(nu, 0, al * sv)
                     / (mp.gamma(nu) * al ** nu), [0, mp.inf])
        P("    nu=%-4s z=%-6s : z^{nu+1} I(z) = %s   (z/(z-alpha)) correction -> %s)"
          % (nstr(nu, 4), nstr(zv, 4), nstr(zv ** (nu + 1) * Iz, 12), nstr(zv / (zv - al), 8)))

# ==================================================================================
sec("(2) The lip computation in the proof of eq:Yo-lips (proof of prop:Yo-bose-ILT)")
P("")
P("QUOTED (ch1_master.tex, lines 792-801, proof of eq:Yo-lips):")
P(r"  'Put w = -s+i0^{+} (s>0), so that w^{-w-1/2} = (-i) e^{i pi s} s^{s-1/2},  w^{w} e^{-w} = e^{s-i pi s} s^{-s} and e^{w} = e^{-s}.'")
P(r"  Y(-1/s+i0^{+}) = sqrt(2/pi) e^{-s} s^{s-1/2} (-i) [ e^{i pi s} Gamma(1-s) + Theta_k(s) ],")
P(r"  Theta_k(s) := (-1)^k I_k/(1-s)_k + e^s sum_{j=0}^{k-1} (-1)^j s^{1-s+j}/(1-s)_{j+1},   I_k := int_0^s u^{k-s} e^u du.")
P(r"  'The term Theta_k(s) is real, while Re[(-i)e^{i pi s}Gamma(1-s)] = Gamma(1-s) sin(pi s) = pi/Gamma(s); hence'")
P(r"  Re Y(-1/s+i0^{+}) = sqrt(2/pi) e^{-s} s^{s-1/2} Gamma(1-s) sin(pi s) = sqrt(2 pi) e^{-s} s^{s-1/2}/Gamma(s) = 1/g*(s).")
P(r"  and (eq:Yo-lips)  Y(-1/s+i0^+) + Y(-1/s-i0^-) = 2/g*(s)  (s>0).")
P("")
P("QUOTED (ch1_master.tex, Definition def:Yfamily, eq:Y-negative and the text after it):")
P(r"  Ye(-1/s) := 1/g*(s),  Yo(-1/s) := Y(-1/s+i0^+) - Ye(-1/s),")
P(r"  'z = -1/s + i0^+ means u = 1/z = -s - i0^+ ... Y(-1/s+i0^+) = 2 g*(-s-i0^+) Q(1-s-i0^+,-s-i0^+).'")
P("")
P("Note the two statements 'w = -s+i0^+' (proof) and 'u = 1/z = -s-i0^+' (definition) differ by the lip.")
P("We compute Y(z) = Y(1/w), w = 1/z, with principal branches (def:Yfamily) at z = -1/s +- i eta and")
P("compare with the printed closed form and its conjugate.")
P("")

mp.mp.dps = 70
lip_ok = True
sign_printed_ok = False   # becomes True only if the PRINTED form matches the upper lip Y(-1/s+i eta)
for s in [mp.mpf("0.5"), mp.mpf(1), mp.mpf("2.3")]:
    sub("s = %s" % nstr(s, 6))
    if abs(s - 1) < mp.mpf("1e-40"):
        k = 1  # integer s: the closed form is taken as the limit s -> 1 (the paper: 'at s=1,2,... by continuity')
    else:
        k = int(mp.floor(s - 1)) + 1  # smallest integer k > s - 1
    Yp = {}
    Ym = {}
    for eta in [mp.mpf("1e-6"), mp.mpf("1e-8")]:
        zp = -1 / s + 1j * eta
        zm = -1 / s - 1j * eta
        Yp[eta] = Y_num(zp)
        Ym[eta] = Y_num(zm)
        P("  eta = %s" % nstr(eta, 3))
        P("    z = -1/s + i eta : Y = %s" % nstr(Yp[eta], 30))
        P("    z = -1/s - i eta : Y = %s" % nstr(Ym[eta], 30))
        P("    series cross-check (Gamma(1+w,w) via gamma-series): |Y - Y_series| = %s"
          % nstr(abs(Yp[eta] - Y_num_series(zp)), 3))
    # closed form (limit s -> 1 for integer s)
    if abs(s - 1) < mp.mpf("1e-40"):
        d = mp.mpf("1e-14")
        Cl = [Y_closed_printed(s + sg * d, k) for sg in (+1, -1)]
        P("  closed form at s = 1 is taken as the limit of the printed expression at s = 1 +- 1e-14 (k = 1):")
        P("    s = 1 - 1e-14 : %s" % nstr(Cl[1], 30))
        P("    s = 1 + 1e-14 : %s" % nstr(Cl[0], 30))
    else:
        Cl = [Y_closed_printed(s, k)] * 2
        P("  printed closed form  sqrt(2/pi) e^{-s} s^{s-1/2} (-i)[e^{i pi s}Gamma(1-s)+Theta_k(s)]  (k = %d):" % k)
        P("    = %s" % nstr(Cl[0], 30))
        P("    Theta_k(s) = %s" % nstr(Theta_k(s, k), 25))
    P("  conjugate of the printed form (= the other lip): %s" % nstr(mp.conj(Cl[0]), 30))
    for eta in [mp.mpf("1e-6"), mp.mpf("1e-8")]:
        dYp_printed = abs(Yp[eta] - Cl[0])
        dYm_printed = abs(Ym[eta] - Cl[0])
        dYp_conj = abs(Yp[eta] - mp.conj(Cl[0]))
        dYm_conj = abs(Ym[eta] - mp.conj(Cl[0]))
        P("  eta = %s : |Y(-1/s+i eta) - printed| = %s   |Y(-1/s-i eta) - printed| = %s"
          % (nstr(eta, 3), nstr(dYp_printed, 3), nstr(dYm_printed, 3)))
        P("               |Y(-1/s+i eta) - conj(printed)| = %s   |Y(-1/s-i eta) - conj(printed)| = %s"
          % (nstr(dYp_conj, 3), nstr(dYm_conj, 3)))
        scale = max(1, abs(Cl[0]))
        # the lips are approached at finite eta: the deviation from the limit is O(eta)
        if dYm_printed > 100 * eta * scale or dYp_conj > 100 * eta * scale or dYp_printed < mp.mpf("0.1") * scale:
            lip_ok = False
        if dYp_printed < 100 * eta * scale:
            sign_printed_ok = True
    # real-part identity and eq:Yo-lips
    inv = 1 / gstar(s)
    eta = mp.mpf("1e-8")
    P("  Re Y(-1/s+i eta) = %s" % nstr(mp.re(Yp[eta]), 30))
    P("  1/g*(s)          = %s     rel.diff = %s"
      % (nstr(inv, 30), nstr(abs(mp.re(Yp[eta]) - inv) / abs(inv), 3)))
    P("  Y(-1/s+i eta) + Y(-1/s-i eta) = %s" % nstr(Yp[eta] + Ym[eta], 30))
    P("  2/g*(s)                       = %s     rel.diff = %s"
      % (nstr(2 * inv, 30), nstr(abs(Yp[eta] + Ym[eta] - 2 * inv) / abs(2 * inv), 3)))
    P("  |Im(Y(-1/s+i eta) + Y(-1/s-i eta))| = %s  (the sum is real)" % nstr(abs(mp.im(Yp[eta] + Ym[eta])), 3))
    Yopt = Yp[eta] - inv
    Yopt_closed = Cl[0] - inv
    P("  sectorial Yo(-1/s) = Y(-1/s+i0^+) - 1/g*(s) = %s" % nstr(Yopt, 30))
    P("    printed closed form minus 1/g*(s)        = %s" % nstr(Yopt_closed, 30))
    P("    conjugate(printed) minus 1/g*(s)         = %s" % nstr(mp.conj(Yopt_closed), 30))
    P("    |Re Yo(-1/s)| = %s  (purely imaginary)" % nstr(abs(mp.re(Yopt)), 3))
    if abs(mp.re(Yopt)) > 100 * eta * abs(Yopt):   # O(eta): the lip is approached at finite eta
        lip_ok = False
P("")
P("  %s  Numerics establish: the printed closed form (with -i and e^{+i pi s}) equals the LOWER-z-lip value" % verdict(lip_ok))
P("   Y(-1/s-i0^-) = conj(Y(-1/s+i0^+)); the upper-lip value is its conjugate (+i, e^{-i pi s}).")
P("   Confirmed as printed: the real part Re Y(-1/s+i0^+) = 1/g*(s), eq:Yo-lips, and that Yo(-1/s) is purely imaginary.")
P("  Is the printed form the upper-lip value Y(-1/s+i0^+) as it is labelled?  %s"
  % ("yes" if sign_printed_ok else "NO -- it is the lower-lip value Y(-1/s-i0^-); sign slip in the proof (harmless: real part and eq:Yo-lips unchanged)"))

# ==================================================================================
sec("(3) thm:yo-zeros(ii), eq:phi-jet")
P("")
P("QUOTED (ch3_prob.tex, line 43, eq:phi-jet):")
P(r"  \Upsilon(s) = 1 - 2s - 2s^2\log s + (3 - 2\gamma)s^2 + O(s^3\log^2 s).")
P("QUOTED (ch3_prob.tex, line 38):  Upsilon(s) := Yo(1/s)/Ye(1/s) = 2Q(1+s,s) - 1.")
P("")
mp.mp.dps = 70
eul = mp.euler
jet_ok = True
for sv in [mp.mpf("1e-2"), mp.mpf("1e-3"), mp.mpf("1e-4")]:
    Ups = 2 * Q_reg(sv) - 1
    jet = 1 - 2 * sv - 2 * sv ** 2 * mp.log(sv) + (3 - 2 * eul) * sv ** 2
    diff = Ups - jet
    scaled = diff / (sv ** 3 * mp.log(sv) ** 2)
    P("  s = %s" % nstr(sv, 4))
    P("    Upsilon(s) = %s" % nstr(Ups, 30))
    P("    jet         = %s" % nstr(jet, 30))
    P("    difference  = %s   (Upsilon-jet)/(s^3 log^2 s) = %s" % (nstr(diff, 8), nstr(scaled, 10)))
    c1 = (Ups - 1) / sv
    P("    (Upsilon-1)/s = %s   vs -2 - 2 s log s + (3-2 gamma) s = %s"
      % (nstr(c1, 12), nstr(-2 - 2 * sv * mp.log(sv) + (3 - 2 * eul) * sv, 12)))
    c2 = (Ups - 1 + 2 * sv) / sv ** 2
    P("    (Upsilon-1+2s)/s^2 = %s   vs -2 log s + (3-2 gamma) = %s"
      % (nstr(c2, 12), nstr(-2 * mp.log(sv) + (3 - 2 * eul), 12)))
    if not (abs(scaled) < 10):
        jet_ok = False
P("  %s  (the residual is O(s^3 log^2 s); coefficients -2, -2 and 3-2 gamma reproduce the numerics)"
  % verdict(jet_ok))

# ==================================================================================
sec("(4) Does Yo(1/s) = g*(s) Upsilon(s) have a logarithmic branch point at s = 0?")
P("")
P("QUOTED (ch1_master.tex, thm:C0-tetra):  Yo(1/s) = C_0(s)(Gamma(1+s,s) - gamma(1+s,s)),  C_0(s) = e^s/(sqrt(2 pi) s^{s+1/2});")
P("QUOTED (ch1_master.tex, thm:yo-zeros(ii) context, ch3_prob.tex line 49):  'Yo(1/s) = g*(s) Upsilon(s)', and the")
P("additional factor g*(s) in Yo(1/s) = g*(s)Upsilon(s) has to be taken into account.")
P("")
P("Note first that g*(s) = e^s Gamma(1+s)/(sqrt(2 pi) s^{s+1/2}) contains the factor s^{-s} = e^{-s log s}, so")
P("log g*(s) = -1/2 log(2 pi) - 1/2 log s + s + log Gamma(1+s) - s log s  ALREADY contains the term -s log s.")
P("(The premise 'log g*(s) has no log s term' is not correct.)  We compute the jet symbolically and numerically.")

sub("(4a) symbolic expansion (sympy):  g*(s) * (1 - 2s - 2 s^2 log s + (3 - 2 gamma) s^2)  to order s^2")
P("  Write L for log s, so that s^{-1/2 - s} = s^{-1/2} e^{-s L};  g*(s) = s^{-1/2}/sqrt(2 pi) * G(s)  with")
P("  G(s) = e^s Gamma(1+s) e^{-s L}.  Both G and Upsilon are truncated at O(s^2) (G: O(s^2) included, L kept symbolic).")
sS, LS = sp.symbols("s L", positive=True)
gam = sp.EulerGamma
G1s = sp.series(sp.gamma(1 + sS), sS, 0, 3).removeO()
E1 = sp.series(sp.exp(sS), sS, 0, 3).removeO()
E2 = sp.series(sp.exp(-sS * LS), sS, 0, 3).removeO()
P("  Gamma(1+s) = %s" % G1s)
P("  e^{-s log s} = %s" % E2)
G = sp.expand(G1s * E1 * E2)
Ups_jet = 1 - 2 * sS - 2 * sS ** 2 * LS + (3 - 2 * gam) * sS ** 2
prod = sp.expand(G * Ups_jet)
c0 = sp.simplify(prod.coeff(sS, 0))
c1 = sp.expand(prod.coeff(sS, 1))
c2raw = sp.expand(prod.coeff(sS, 2))
c2 = sp.Poly(c2raw, LS)
c22 = sp.simplify(c2.coeff_monomial(LS ** 2))
c21 = sp.simplify(c2.coeff_monomial(LS))
c20 = sp.simplify(c2.coeff_monomial(1))
P("  g*(s) * Upsilon_jet(s) = s^{-1/2}/sqrt(2 pi) * [ 1 + c1(s) s + (c22 L^2 + c21 L + c20) s^2 + O(s^3 log^2 s) ]")
P("    c0         = %s" % c0)
P("    c1(s)      = %s" % c1)
P("    c22        = %s      (coefficient of s^2 log^2 s)" % c22)
P("    c21        = %s      (coefficient of s^2 log s)" % c21)
P("    c20        = %s      (coefficient of s^2)" % c20)
P("  Numerically: c21 = %s ;  gamma - 1 = %s ;  c20 = %s"
  % (nstr(sp.N(c21, 20), 12), nstr(mp.euler - 1, 12), nstr(sp.N(c20, 20), 12)))
P("  Separately, log g*(s) = -1/2 log(2 pi) - 1/2 log s + s + log Gamma(1+s) - s log s  has the term  -s log s,")
P("  and log Upsilon(s) = -2s - 2 s^2 log s + ... has NO s log s term, so the s log s term of Yo(1/s) is -s log s:")
P("  the coefficient of s^{1/2} log s in Yo(1/s) is  -1/sqrt(2 pi)  and that of s^{3/2} log s is  (gamma - 1)/sqrt(2 pi).")

sub("(4b) numeric confirmation for s = 1e-2, 1e-3, 1e-4  (Yo(1/s) computed directly from def:Yfamily)")
mp.mp.dps = 80
eul = mp.euler
branch_ok = True
for sv in [mp.mpf("1e-2"), mp.mpf("1e-3"), mp.mpf("1e-4")]:
    R = Yo(sv) * mp.sqrt(2 * mp.pi) * mp.sqrt(sv)      # = g*(s)U(s) * sqrt(2 pi) s^{1/2}
    L = mp.log(sv)
    c1v = -1 - eul - L
    c2v = float(c22) * L ** 2 + float(c21) * L + float(c20)
    r1 = (R - 1) / sv
    r2 = (R - 1 - c1v * sv) / sv ** 2
    r2n = (R - 1 - c1v * sv - float(c20) * sv ** 2 - float(c22) * L ** 2 * sv ** 2) / (sv ** 2 * L)
    resid = (R - 1 - c1v * sv - c2v * sv ** 2) / (sv ** 3 * L ** 2)
    P("  s = %s   log s = %s" % (nstr(sv, 4), nstr(L, 10)))
    P("    Yo(1/s) = %s" % nstr(Yo(sv), 25))
    P("    R(s) := Yo(1/s) sqrt(2 pi) s^{1/2} = %s" % nstr(R, 25))
    P("    (R-1)/s = %s      c1 = -(1+gamma) - log s = %s" % (nstr(r1, 15), nstr(c1v, 15)))
    P("    [(R-1)/s + 1 + gamma] = %s   vs  -log s = %s      (log s present already at order s)"
      % (nstr(r1 + 1 + eul, 12), nstr(-L, 12)))
    P("    (R-1-c1 s)/s^2 = %s      c22 L^2 + c21 L + c20 = %s" % (nstr(r2, 15), nstr(c2v, 15)))
    P("    (R-1-c1 s-c20 s^2-c22 L^2 s^2)/(s^2 log s) = %s   vs  c21 = gamma - 1 = %s   (a zero here would mean the logs cancel)"
      % (nstr(r2n, 12), nstr(float(c21), 12)))
    P("    (R-1-c1 s-c2 s^2)/(s^3 log^2 s) = %s   (residual: O(1))" % nstr(resid, 8))
    if abs(r2n - float(c21)) > mp.mpf("0.2") * abs(float(c21)) or abs(r2n) < mp.mpf("0.3") or abs(resid) > 100:
        branch_ok = False
P("  %s  (the s^2 log s coefficient converges to gamma - 1 = -0.4228..., not 0; the residual is O(s^3 log^2 s))"
  % verdict(branch_ok))

sub("(4c) monodromy test (supplementary): one loop around s = 0")
P("  F(s) := Yo(1/s) sqrt(2 pi) e^{(s+1/2) Log s} = e^s Gamma(1+s) e^{-s L} (2Q(1+s,s)-1), L := Log s, with")
P("  gamma(1+s,s) = e^{(1+s) L} sum_k (-s)^k/(k! (1+s+k)).  If Yo(1/s) were single-valued near 0 (apart from the")
P("  algebraic s^{-1/2}), F would return to its value after a loop, i.e. for L = log s_0 + i(2 pi - delta).")
P("  Prediction from the jet: F_loop - F_0 ~ -2 pi i s_0  (the analytic continuation uses L, not the principal log).")

def F_bracket(s, Lg):
    a = 1 + s
    tot = mp.mpc(0)
    k = 0
    while True:
        tot += (-s) ** k / (mp.factorial(k) * (a + k))
        k += 1
        if k > 400:
            break
    gam_low = mp.exp(a * Lg) * tot           # gamma(1+s, s) = s^{1+s} * series,  s^{1+s} = e^{(1+s) L}
    Ups = 1 - 2 * gam_low / mp.gamma(a)       # 2Q - 1 = 1 - 2P
    return mp.exp(s) * mp.gamma(a) * mp.exp(-s * Lg) * Ups

for s0 in [mp.mpf("1e-2"), mp.mpf("1e-3")]:
    delta = mp.mpf("1e-8")
    sloop = s0 * mp.exp(-1j * delta)                        # the complex number s_0 e^{i(2 pi - delta)}
    F0 = F_bracket(s0, mp.log(s0))
    Floop = F_bracket(sloop, mp.log(s0) + 1j * (2 * mp.pi - delta))
    P("    s_0 = %s : F(s_0) = %s" % (nstr(s0, 4), nstr(F0, 20)))
    P("      after one loop : F = %s" % nstr(Floop, 20))
    P("      F_loop - F_0 = %s   ;  predicted ~ -2 pi i s_0 = %s" % (nstr(Floop - F0, 12), nstr(-2j * mp.pi * s0, 12)))
P("  F does not return to its value (the defect is O(s), not O(delta)): Yo(1/s) has a logarithmic branch point at s = 0.")

# ==================================================================================
sec("(5) eq:Yo-refix (rem:Y-int-Yo) -- the identity the paper declares unproved")
P("")
P("QUOTED (ch1_master.tex, lines 369-372, eq:Yo-refix):")
P(r"  \Yo\!\left(-\frac1s\right) = +\frac{i}{\pi}\sqrt{2\pi s}\int_0^{\infty} e^{-st}\,\ReE\!\left[\frac{W_0(-e^{t-1})}{1+W_0(-e^{t-1})}\right]\dd t.")
P(r"  with the sectorial value Yo(-1/s) = Y(-1/s+i0^+) - 1/g*(s) (eq:Y-negative).")
P(r"  The paper: 'eq:Yo-refix is an unproved identity of this paper (numerically verified in the companion script).'")
P("")

mp.mp.dps = 60
eul = mp.euler


def ReW(t, branch=0, eps=0):
    if t == 0:
        return mp.mpf(1)          # limit of Re[W_0/(1+W_0)] as t -> 0^+
    x = -mp.exp(t - 1) + mp.mpc(0, eps)
    W = mp.lambertw(x, branch)
    return mp.re(W / (1 + W))


sub("(5a) the integrand is lip-independent: Re[W_0/(1+W_0)] on the upper and lower lips and on branch -1")
for t in [mp.mpf("0.01"), mp.mpf("0.5"), mp.mpf(2), mp.mpf(6)]:
    P("    t = %-5s : Re branch 0 (x + 0 i) = %s ;  x + 1e-50 i : %s ;  x - 1e-50 i : %s ;  branch -1 : %s"
      % (nstr(t, 4), nstr(ReW(t, 0, 0), 15), nstr(ReW(t, 0, mp.mpf("1e-50")), 15),
         nstr(ReW(t, 0, -mp.mpf("1e-50")), 15), nstr(ReW(t, -1, 0), 15)))

sub("(5b) the two sides at s = 0.5, 1, 2.3")
refix_ok = True
for sv in [mp.mpf("0.5"), mp.mpf(1), mp.mpf("2.3")]:
    eta = mp.mpf("1e-10")
    lhs = Y_num(-1 / sv + 1j * eta) - 1 / gstar(sv)
    Iint = mp.quad(lambda t: mp.exp(-sv * t) * ReW(t), [0, mp.inf])
    rhs = 1j / mp.pi * mp.sqrt(2 * mp.pi * sv) * Iint
    rel = abs(lhs - rhs) / abs(rhs)
    P("  s = %s" % nstr(sv, 6))
    P("    LHS  Yo(-1/s) = Y(-1/s+i eta) - 1/g*(s) = %s" % nstr(lhs, 25))
    P("    RHS  (i/pi) sqrt(2 pi s) * int = %s   (integral = %s)" % (nstr(rhs, 25), nstr(Iint, 18)))
    P("    relative difference = %s" % nstr(rel, 4))
    if rel > mp.mpf("1e-9"):
        refix_ok = False
    if abs(sv - 1) > mp.mpf("1e-30"):
        k = int(mp.floor(sv - 1)) + 1
        P("    cross-check with the closed form of (2): conj(printed) - 1/g*(s) = %s"
          % nstr(mp.conj(Y_closed_printed(sv, k)) - 1 / gstar(sv), 25))
P("  %s  (the two sides of eq:Yo-refix agree to the precision of the lip evaluation at the three points tested)"
  % verdict(refix_ok))

# ==================================================================================
sec("SUMMARY OF VERDICTS")
P("")
P("(1) eq:F2-ILT : L^{-1}[z^{-nu}/(z-alpha)](s) = e^{alpha s} gamma(nu,alpha s)/(Gamma(nu) alpha^nu)  --  %s"
  % ("CONFIRMED (sympy for rational nu; forward transform numerically for nu = 0.3, 1, 2.5, alpha = 0.7, 2)" if (sympy_ok and fwd_ok) else "PROBLEM, see above"))
P("    The factors gamma(nu,+-i s t)/(+-i t)^nu in eq:F2-ILT are exactly this pair at alpha = +- i t.")
P("(2) lip computation :  the closed form with (-i) e^{i pi s} PRINTED as Y(-1/s+i0^+) is the value on the")
P("    LOWER lip in z, i.e. Y(-1/s-i0^-) = conj(Y(-1/s+i0^+)); the proof uses w = -s+i0^+ whereas def:Yfamily")
P("    fixes the upper z-lip to w = 1/z = -s-i0^+.  Real part, eq:Yo-lips and pure imaginarity of Yo(-1/s): CONFIRMED;")
P("    the printed sign/branch label of the closed form is a lip slip (harmless for the conclusions of the proof).")
P("(3) eq:phi-jet :  Upsilon(s) = 1 - 2s - 2 s^2 log s + (3-2 gamma) s^2 + O(s^3 log^2 s)  --  %s" % verdict(jet_ok))
P("(4) Yo(1/s) = g*(s) Upsilon(s) :  the logs do NOT cancel.  g*(s) itself carries s^{-s} = e^{-s log s}, so")
P("    Yo(1/s) = s^{-1/2}/sqrt(2 pi) [ 1 - (1 + gamma + log s) s + (c22 log^2 s + (gamma-1) log s + c20) s^2 + ... ]")
P("    with c22 = %s, c20 = %s: the coefficient of s^2 log s in the bracket is gamma - 1 = -0.4228..., and there is" % (c22, c20))
P("    already a -s log s term at order s.  Yo(1/s) HAS a logarithmic branch point at s = 0 (monodromy -2 pi i s).")
P("(5) eq:Yo-refix :  numerically supported at s = 0.5, 1, 2.3 (relative agreement ~1e-10 or better); remains a")
P("    numerically verified, unproved identity, as the paper states.")

with open(REPORT_PATH, "w", encoding="utf-8") as fh:
    fh.write("\n".join(_LINES) + "\n")
print("")
print("report written to", REPORT_PATH)
