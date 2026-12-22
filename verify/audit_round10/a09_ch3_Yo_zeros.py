#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
verify/audit_round10/a09_ch3_Yo_zeros.py -- audit of ch3_prob.tex lines 1-119
(sec:Yo-zeros: lem:phiW-conv, thm:yo-zeros, eq:phi-jet, prop:yo-constants, obs:yo-ladder).
Read-only w.r.t. the repository: only this file (and its .txt report) is written.
"""
import os
import sys

import mpmath as mp
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
REPORT = os.path.join(HERE, "a09_ch3_Yo_zeros.txt")
OUT = []


def P(*a):
    s = " ".join(str(x) for x in a)
    print(s)
    OUT.append(s)


def sec(t):
    P("")
    P("=" * 100)
    P(t)
    P("=" * 100)


# ------------------------------------------------------------------ definitions
def gstar(s):
    """eq:gstar  g*(s) = e^s Gamma(1+s)/(sqrt(2 pi) s^{s+1/2}), principal power."""
    s = mp.mpc(s)
    return mp.exp(s) * mp.gamma(1 + s) / (mp.sqrt(2 * mp.pi) * mp.exp((s + mp.mpf(1) / 2) * mp.log(s)))


def Ups(s):
    """Upsilon(s) = 2 Q(1+s,s) - 1, Q = Gamma(1+s,s)/Gamma(1+s) (principal branch)."""
    s = mp.mpc(s)
    return 2 * mp.gammainc(1 + s, a=s) / mp.gamma(1 + s) - 1


def Ups_series(s):
    """Independent evaluation: Upsilon = 1 - 2 P, P = s^{1+s} sum_k (-s)^k/(k!(1+s+k)) / Gamma(1+s)."""
    s = mp.mpc(s)
    tot = mp.mpc(0)
    k = 0
    while True:
        tot += (-s) ** k / (mp.factorial(k) * (1 + s + k))
        k += 1
        if k > 2 * int(abs(s)) + 60:
            break
    gam_low = mp.exp((1 + s) * mp.log(s)) * tot
    return 1 - 2 * gam_low / mp.gamma(1 + s)


def Yo(s):
    """thm:C0-tetra: Yo(1/s) = C_0(s)(Gamma(1+s,s) - gamma(1+s,s)), C_0 = e^s/(sqrt(2pi) s^{s+1/2})."""
    s = mp.mpc(s)
    C0 = mp.exp(s) / (mp.sqrt(2 * mp.pi) * mp.exp((s + mp.mpf(1) / 2) * mp.log(s)))
    return C0 * (mp.gammainc(1 + s, a=s) - mp.gammainc(1 + s, 0, s))


P("a09_ch3_Yo_zeros.py -- audit of ch3_prob.tex lines 1-119  (mpmath %s, sympy %s, python %s)"
  % (mp.__version__, sp.__version__, sys.version.split()[0]))

# ==================================================================================
sec("(A) gstar(s) jet from Stirling's series, and the product with eq:phi-jet (sympy)")
P("QUOTED proof of thm:yo-zeros (line 58): gstar(s) = s^{-1/2}/sqrt(2pi)[1 + (1-gamma-log s)s +")
P("  (1/2 log^2 s + (gamma-1) log s + 1/2 - gamma + gamma^2/2 + pi^2/12) s^2 + O(s^3 log^2 s)]")
P("QUOTED thm:yo-zeros(ii) (line 50): Yo(1/s) = s^{-1/2}/sqrt(2pi)[1-(1+gamma+log s)s+(1/2 log^2 s+(gamma-1) log s")
P("  +3/2-gamma+gamma^2/2+pi^2/12)s^2+O(s^3 log^2 s)]")
s, L, g = sp.symbols("s L gamma")
# log gstar + 1/2 log s + 1/2 log 2pi = s + log Gamma(1+s) - s*log s   (paper, line 49)
logG = sp.series(sp.log(sp.gamma(1 + s)), s, 0, 4).removeO()
P("  sympy series log Gamma(1+s) to O(s^3): %s" % logG)
# check against -gamma s + sum_{k>=2} (-1)^k zeta(k) s^k / k  through s^3
chk = sp.simplify(sp.expand(logG.coeff(s, 1)) + sp.EulerGamma)
chk2 = sp.simplify(sp.expand(logG.coeff(s, 2)) - sp.pi ** 2 / 12)
chk3 = sp.simplify(sp.expand(logG.coeff(s, 3)) + sp.zeta(3) / 3)
P("  check: coeff(s)+gamma = %s ; coeff(s^2)-pi^2/12 = %s ; coeff(s^3)+zeta(3)/3 = %s" % (chk, chk2, chk3))
exponent = s * (1 - L) + logG            # s + log Gamma(1+s) - s L
exponent = sp.expand(exponent).subs(g, sp.EulerGamma)
exp_exp = sp.series(sp.exp(sp.Symbol("t")), sp.Symbol("t"), 0, 4).removeO().subs(sp.Symbol("t"), exponent)
exp_exp = sp.expand(exp_exp)
# truncate everything above s^3 (sympy treats L as independent)
poly = sp.Poly(sp.expand(exp_exp), s)
G_br = sum(poly.coeff_monomial(s ** k) * s ** k for k in range(4))
G_br = sp.expand(G_br)
c1 = sp.expand(G_br.coeff(s, 1))
c2 = sp.Poly(sp.expand(G_br.coeff(s, 2)), L)
c3 = sp.Poly(sp.expand(G_br.coeff(s, 3)), L)
P("  gstar = s^{-1/2}/sqrt(2pi) * [1 + c1 s + c2(L) s^2 + c3(L) s^3 + ...]")
P("    c1 = %s   (paper: 1 - gamma - log s)" % c1)
P("    c2 = (%s) L^2 + (%s) L + (%s)" % (c2.coeff_monomial(L ** 2), c2.coeff_monomial(L), c2.coeff_monomial(1)))
P("       paper: 1/2 L^2 + (gamma-1) L + 1/2 - gamma + gamma^2/2 + pi^2/12")
P("    c3 = " + " + ".join("(%s) L^%d" % (c3.coeff_monomial(L ** k), k) for k in range(4, -1, -1)))
P("    --> the s^3 term of the gstar bracket carries log^3 s (coefficient %s), so the remainder of the"
  % c3.coeff_monomial(L ** 3))
P("        gstar expansion is O(s^3 log^3 s), NOT O(s^3 log^2 s) as printed in the proof.")
Ups_jet = 1 - 2 * s + (-2 * L + 3 - 2 * sp.EulerGamma) * s ** 2
prod = sp.expand(G_br * Ups_jet)
pp = sp.Poly(sp.expand(prod), s)
p1 = sp.expand(pp.coeff_monomial(s))
p2 = sp.Poly(sp.expand(pp.coeff_monomial(s ** 2)), L)
p3 = sp.Poly(sp.expand(pp.coeff_monomial(s ** 3)), L)
P("  product gstar*Upsilon (through s^2):")
P("    coeff s   = %s      (paper: -(1+gamma+log s))" % p1)
P("    coeff s^2 = (%s) L^2 + (%s) L + (%s)" % (p2.coeff_monomial(L ** 2), p2.coeff_monomial(L), p2.coeff_monomial(1)))
P("      paper: 1/2 L^2 + (gamma-1) L + 3/2 - gamma + gamma^2/2 + pi^2/12")
P("    coeff s^3 (for the remainder) = " + " + ".join("(%s) L^%d" % (p3.coeff_monomial(L ** k), k) for k in range(3, -1, -1)))
P("    --> the Yo(1/s) bracket has a log^3 s s^3 term (coefficient %s): the printed remainder O(s^3 log^2 s)"
  % p3.coeff_monomial(L ** 3))
P("        in line 50 is not correct; it should be O(s^3 log^3 s).  (The s^2 coefficients are correct.)")
P("  gamma - 1 = %s  (nonzero)" % sp.N(sp.EulerGamma - 1, 15))

# ==================================================================================
sec("(B) numeric: is the remainder of Yo(1/s) bracket O(s^3 log^2 s) or O(s^3 log^3 s)?")
mp.mp.dps = 60
eul = mp.euler
for sv in [mp.mpf("1e-2"), mp.mpf("1e-3"), mp.mpf("1e-4"), mp.mpf("1e-5")]:
    R = Yo(sv) * mp.sqrt(2 * mp.pi) * mp.sqrt(sv)
    Ls = mp.log(sv)
    c1v = -(1 + eul + Ls)
    c2v = mp.mpf(1) / 2 * Ls ** 2 + (eul - 1) * Ls + mp.mpf(3) / 2 - eul + eul ** 2 / 2 + mp.pi ** 2 / 12
    resid = R - 1 - c1v * sv - c2v * sv ** 2
    P("  s = %s : (R - 1 - c1 s - c2 s^2)/(s^3 log^2 s) = %s ; /(s^3 log^3 s) = %s   (expected -> -1/6 = -0.1667)"
      % (mp.nstr(sv, 3), mp.nstr(resid / (sv ** 3 * Ls ** 2), 10), mp.nstr(resid / (sv ** 3 * Ls ** 3), 10)))

# ==================================================================================
sec("(C) Upsilon(s) = 2Q(1+s,s)-1 = Yo(1/s)/Ye(1/s), and Yo(1/s) = gstar(s) Upsilon(s)")
mp.mp.dps = 40
for sv in [mp.mpf("0.3"), mp.mpf(1), mp.mpf(2.7), mp.mpf(10), mp.mpc(0.5, 0.7), mp.mpc(-2.3, 1.1),
           mp.mpc(-7.25, 0.4)]:
    U1 = Ups(sv)
    U2 = Ups_series(sv)
    ratio = Yo(sv) / gstar(sv)
    P("  s = %-14s Upsilon(gammainc) = %s" % (mp.nstr(sv, 6), mp.nstr(U1, 18)))
    P("                   Upsilon(series)   = %s   rel.diff = %s" % (mp.nstr(U2, 18), mp.nstr(abs(U1 - U2) / abs(U1), 3)))
    P("                   Yo(1/s)/Ye(1/s)   = %s   rel.diff = %s" % (mp.nstr(ratio, 18), mp.nstr(abs(U1 - ratio) / abs(U1), 3)))
# conjugation symmetry (principal branch domain)
zc = mp.mpc(-3.3, 0.9)
P("  Upsilon(conj s) = conj Upsilon(s)?  |diff| = %s" % mp.nstr(abs(Ups(mp.conj(zc)) - mp.conj(Ups(zc))), 3))
# 1-jet
P("  1-jet: (Upsilon(s)-1)/s -> -2 : " + ", ".join("%s" % mp.nstr((Ups(mp.mpf(10) ** -k) - 1) / mp.mpf(10) ** -k, 12) for k in (3, 5, 7)))
# Poisson identity, line 15
mp.mp.dps = 30
for n in (1, 3, 7):
    pois = mp.exp(-n) * sum(mp.mpf(n) ** k / mp.factorial(k) for k in range(n + 1))
    P("  n = %d : Q(1+n,n) = %s ;  e^{-n} sum_{k<=n} n^k/k! = %s" % (n, mp.nstr((1 + Ups(n)) / 2, 15), mp.nstr(pois, 15)))

# ==================================================================================
sec("(D) thm:yo-zeros(i): Upsilon(-n) = -1 ; no real zeros on (-inf,0)")
mp.mp.dps = 30
for n in range(1, 6):
    # P(1-n,-n) = (-n)^{1-n} * gamma*(1-n,-n) with gamma*(a,z) = sum_k (-z)^k/(k! (a+k) Gamma(a)) evaluated by the
    # closed form gamma*(1-n,z) = z^{n-1}  (DLMF 8.4.12 with n -> n-1); cross-check with the mpmath limit from
    # the regularized lower gamma at a = 1-n+eps.
    z = mp.mpc(-n)
    lhs = mp.exp((1 - n) * mp.log(z)) * z ** (n - 1)
    eps = mp.mpf("1e-12")
    gstar_val = mp.gammainc(1 - n + eps, 0, z) / (mp.gamma(1 - n + eps) * z ** (1 - n + eps))
    P("  n = %d : (-n)^{1-n} (-n)^{n-1} = %s ; gamma*(1-n+eps,-n) = %s  (-> (-n)^{n-1} = %s)"
      % (n, mp.nstr(lhs, 8), mp.nstr(gstar_val, 8), mp.nstr(z ** (n - 1), 8)))
xs = [mp.mpf(k) / 10 for k in range(1, 60) if k % 10 != 0]
bad = [x for x in xs if abs(Ups(-x)) < mp.mpf("1e-6")]
P("  min |Upsilon(-x)| over x = 0.1..5.9 : %s ; points with |Upsilon|<1e-6 : %s"
  % (mp.nstr(min(abs(Ups(-x)) for x in xs), 6), bad))

# ==================================================================================
sec("(E) obs:yo-ladder: sqrt(a)(Q(a,a-1)-1/2) -> 2/(3 sqrt(2 pi))")
mp.mp.dps = 30
target = 2 / (3 * mp.sqrt(2 * mp.pi))
P("  2/(3 sqrt(2 pi)) = %s ;  4/(3 sqrt(2 pi))/2 = %s" % (mp.nstr(target, 12), mp.nstr(mp.mpf(2) / (3 * mp.sqrt(2 * mp.pi)), 12)))
for a in (10, 100, 1000, 10000):
    val = mp.sqrt(a) * (mp.gammainc(a, a - 1, mp.inf) / mp.gamma(a) - mp.mpf(1) / 2)
    P("  a = %6d : sqrt(a)(Q(a,a-1)-1/2) = %s" % (a, mp.nstr(val, 12)))

# ==================================================================================
sec("(F) zeros s_n of Upsilon in the strips, vs. the sample values of obs:yo-ladder and eq:yo-zero-asym")
B = 4 / (3 * mp.sqrt(2 * mp.pi))
C = B / (2 * mp.pi)
q = -mp.log(B) / (2 * mp.pi)
P("  B = %s ; C = B/(2 pi) = %s ; q = -log B/(2 pi) = %s ; 2/(3 pi sqrt(2 pi)) = %s ; (1/2pi) log(3 sqrt(2pi)/4) = %s"
  % (mp.nstr(B, 20), mp.nstr(C, 20), mp.nstr(q, 20), mp.nstr(2 / (3 * mp.pi * mp.sqrt(2 * mp.pi)), 20),
     mp.nstr(mp.log(3 * mp.sqrt(2 * mp.pi) / 4) / (2 * mp.pi), 20)))


def zero_in_strip(n, guess):
    f = lambda w: Ups(w)
    try:
        r = mp.findroot(f, guess, tol=mp.mpf(10) ** (-mp.mp.dps + 10), maxsteps=200)
    except Exception as e:  # noqa
        return None, str(e)
    return r, ""


samples = {1: (0.1626, 0.1207), 10: (0.2212, 0.2861), 800: (0.2469, 0.6324), 3000: (0.2484, 0.7376)}
for n in (1, 10, 50, 100, 300):
    mp.mp.dps = 40
    guess = -n - mp.mpf(1) / 4 + 1j * (mp.log(n) / (4 * mp.pi) + q) if n > 1 else mp.mpc(-1.2, 0.12)
    r, err = zero_in_strip(n, guess)
    if r is None:
        P("  n = %d : findroot failed (%s)" % (n, err))
        continue
    delta = -r.real - n
    Im = r.imag
    asym_re = -n - mp.mpf(1) / 4 + B / (2 * mp.pi * mp.sqrt(n))
    asym_im = mp.log(n) / (4 * mp.pi) + q
    P("  n = %4d : s_n = %s ; delta_n = %s, Im_n = %s ; |Upsilon| = %s" % (n, mp.nstr(r, 16), mp.nstr(delta, 8), mp.nstr(Im, 8), mp.nstr(abs(Ups(r)), 3)))
    P("            eq:yo-zero-asym: Re = %s (err %s ~ O(log n/n)=%s), Im = %s (err %s)"
      % (mp.nstr(asym_re, 9), mp.nstr(r.real - asym_re, 3), mp.nstr(mp.log(n) / n, 3), mp.nstr(asym_im, 9), mp.nstr(Im - asym_im, 3)))
    if n in samples:
        P("            paper sample: delta = %s, Im = %s" % samples[n])
for n in (800, 3000):
    mp.mp.dps = 120
    guess = -n - mp.mpf(1) / 4 + 1j * (mp.log(n) / (4 * mp.pi) + q)
    r, err = zero_in_strip(n, guess)
    if r is None:
        P("  n = %d : findroot failed (%s)" % (n, err))
    else:
        P("  n = %4d : delta_n = %s, Im_n = %s ; paper sample: %s ; sqrt(n)(1/4-delta_n) = %s"
          % (n, mp.nstr(-r.real - n, 8), mp.nstr(r.imag, 8), samples[n], mp.nstr(mp.sqrt(n) * (mp.mpf(1) / 4 - (-r.real - n)), 6)))

# ==================================================================================
sec("(G) prop:yo-constants proof: D(a) ~ -iB/sqrt a, the model, and the Rouché constant")
mp.mp.dps = 30
for n in (50, 200, 1000):
    Im = mp.log(n) / (4 * mp.pi) + q
    sv = -n - mp.mpf(1) / 4 + 1j * Im
    a = -1 - sv
    v = mp.exp(2 * mp.pi * 1j * sv)
    Dm = v / (1 - v)                       # D = v/(1-v)  (from v = D/(1+D))
    P("  n = %4d : D = v/(1-v) = %s ; -iB/sqrt(a) = %s ; |D| = %s ; B/sqrt|a| = %s"
      % (n, mp.nstr(Dm, 10), mp.nstr(-1j * B / mp.sqrt(a), 10), mp.nstr(abs(Dm), 10), mp.nstr(B / mp.sqrt(abs(a)), 10)))
    P("            Q(1+s,s)/(1-v) = %s  vs 1/2 - 2i/(3 sqrt(2 pi a)) = %s"
      % (mp.nstr((1 + Ups(sv)) / 2 / (1 - v), 10), mp.nstr(mp.mpf(1) / 2 - 2j / (3 * mp.sqrt(2 * mp.pi * a)), 10)))
c = 2 * mp.pi / 5 + 1 - mp.exp(mp.pi / 5)
P("  c := 2pi/5 + 1 - e^{pi/5} = %s" % mp.nstr(c, 10))
worst = mp.inf
for i in range(-20, 21):
    for j in range(0, 21):
        h = mp.pi / 5 * mp.mpc(i, j) / 20
        if abs(h) <= mp.pi / 5 + 1e-15:
            worst = min(worst, abs(mp.exp(h) - 1) - (2 * abs(h) + 1 - mp.exp(abs(h))))
P("  min over |h|<=pi/5 (grid) of |e^h-1| - (2|h|+1-e^{|h|}) = %s  (>= 0 means the inequality used in the proof holds)"
  % mp.nstr(worst, 6))
# exact zero condition G(s) = e^{2 pi i s} - D(a(s))/(1+D(a(s))),  D(a(s)) = 2R(a(s)) - 1 = (Upsilon(s)+v)/(1-v),
# so G(s) = Upsilon(s)(v-1)/(1+Upsilon(s))  (same zeros as Upsilon);  Rouché against the model v + iB/sqrt n.
mp.mp.dps = 30
n = 100
s0 = -n - mp.mpf(1) / 4 + 1j * (mp.log(n) / (4 * mp.pi) + q)
P("  e^{2 pi i s_n^0} + iB/sqrt n = %s (model at centre)" % mp.nstr(mp.exp(2 * mp.pi * 1j * s0) + 1j * B / mp.sqrt(n), 5))
for th in (0, 0.7, 1.9, 3.0, 4.4, 5.6):
    sv = s0 + mp.mpf("0.1") * mp.exp(1j * th)
    v = mp.exp(2 * mp.pi * 1j * sv)
    Dm = (Ups(sv) + v) / (1 - v)
    G = v - Dm / (1 + Dm)
    model = v + 1j * B / mp.sqrt(n)
    P("    theta=%.1f : |model| = %s ; |G - model| = %s ; |model|/(B/sqrt n) = %s"
      % (th, mp.nstr(abs(model), 6), mp.nstr(abs(G - model), 6), mp.nstr(abs(model) / (B / mp.sqrt(n)), 5)))

# ==================================================================================
sec("(H) lem:phiW-conv: partial products Phi_W on real/complex points; value and derivative at 0")
mp.mp.dps = 40
zeros = []
for n in range(1, 61):
    guess = -n - mp.mpf(1) / 4 + 1j * (mp.log(n) / (4 * mp.pi) + q) if n > 1 else mp.mpc(-1.2, 0.12)
    r, err = zero_in_strip(n, guess)
    if r is not None:
        zeros.append(r)


def PhiW(s, N):
    pr = mp.mpc(1)
    for zn in zeros[:N]:
        for zc in (zn, mp.conj(zn)):
            pr *= (1 - s / zc) * mp.exp(s / zc)
    return mp.exp(-2 * s) * pr


for sv in (mp.mpf("0.05"), mp.mpf("-0.05"), mp.mpf("0.5"), mp.mpc(0.1, 0.2)):
    P("  Phi_W(%s) with N=40,60 : %s , %s   (Upsilon = %s)" % (mp.nstr(sv, 4), mp.nstr(PhiW(sv, 40), 10), mp.nstr(PhiW(sv, 60), 10), mp.nstr(Ups(sv), 10)))
h = mp.mpf("1e-8")
P("  (Phi_W(h)-Phi_W(-h))/(2h) = %s (-> -2) ; Phi_W(0)=1 by construction" % mp.nstr((PhiW(h, 60) - PhiW(-h, 60)) / (2 * h), 10))
P("  |Im s_n| <= C log(2+n): max_n |Im s_n|/log(2+n) over n<=60 : %s" % mp.nstr(max(abs(z.imag) / mp.log(2 + i + 1) for i, z in enumerate(zeros)), 6))

with open(REPORT, "w", encoding="utf-8") as fh:
    fh.write("\n".join(OUT) + "\n")
print("")
print("report written to", REPORT)
