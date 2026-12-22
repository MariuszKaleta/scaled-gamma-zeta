# -*- coding: utf-8 -*-
"""
a02_ch1_range_check.py -- Round-10 audit of ch1_master.tex lines 1-218
(def:Cn, def:Yfamily / eq:gstar / eq:Y-exact / eq:Y-negative, lem:master-monotone,
 eq:Uu-def, lem:tau-eps-asym, thm:branch-parity + eq:W-puiseux, rem:branch-parity-credit,
 cor:cauchy-even).

Pure sympy/mpmath; no LaTeX is run.  Nothing in the repository is modified.
"""
import io
import sympy as sp
import mpmath as mp
from sympy import Rational as R, bernoulli

mp.mp.dps = 50
u, s, t, z, p, y, v = sp.symbols('u s t z p y v')
out = io.StringIO()


def P(*a):
    print(*a)
    print(*a, file=out)


def sec(title):
    P()
    P("=" * 100)
    P(title)
    P("=" * 100)


dfact = lambda k: sp.factorial2(k) if k > 0 else R(1)   # (-1)!! := 1

# ---------------------------------------------------------------------------
# 0.  C[n] from the recursion (eq:Cn-rec) and from Lagrange-Buer mann (eq:Cn-LB)
# ---------------------------------------------------------------------------
sec("0.  C[n] via eq:Cn-rec and via eq:Cn-LB (sympy)")
N = 14
C = [R(1)]
for n in range(1, N + 1):
    acc = sum(C[k] * C[n - k] / (k + 1) for k in range(1, n))
    C.append(sp.simplify(R(n + 1, n + 2) * (C[n - 1] / n - acc)))

# eq:Cn-LB : C[n] = (-1)^n [u^n] A(u)^-(n+1)/2,  A(u) = -2/u^2 (u + log(1-u))
A = sp.series(-2 * (u + sp.log(1 - u)) / u ** 2, u, 0, N + 1).removeO().expand()
C_lb = []
for n in range(N + 1):
    ser = sp.series(A ** sp.Rational(-(n + 1), 2), u, 0, n + 1).removeO()
    C_lb.append(sp.simplify((-1) ** n * ser.coeff(u, n)))
P("A(u) series:", sp.series(A, u, 0, 4))
P("n : C_rec[n] : C_LB[n]")
for n in range(N + 1):
    P(f"{n:2d}  {C[n]}   {C_lb[n]}   equal={sp.simplify(C[n]-C_lb[n])==0}")
P("eq:Cn-rec == eq:Cn-LB for all n <= %d: %s" % (N, all(C[i] == C_lb[i] for i in range(N + 1))))

# odd extraction  C[2m-1] = -[u^{2m-1}] A(u)^{-m}
odd_ok = True
for m in range(1, 7):
    ser = sp.series(A ** (-m), u, 0, 2 * m).removeO()
    val = sp.simplify(-ser.coeff(u, 2 * m - 1))
    odd_ok &= (val == C[2 * m - 1])
P("C[2m-1] = -[u^{2m-1}] A(u)^(-m) for m=1..6:", odd_ok)

# Tables of app_tables.tex
tab_even = {0: R(1), 1: R(1, 12), 2: R(1, 864), 3: R(-139, 777600), 4: R(-571, 261273600),
            5: R(163879, 197522841600)}
tab_d = {1: R(-1, 12), 2: R(1, 288), 3: R(139, 51840), 4: R(-571, 2488320), 5: R(-163879, 209018880)}
tab_odd = {2: R(-2, 135), 3: R(1, 2835), 4: R(1, 25515), 5: R(-281, 151559100), 6: R(-5221, 29554024500)}
P()
P("Table tab:coeffs  C[2m] :", all(tab_even[m] == C[2 * m] for m in tab_even))
P("Table tab:coeffs  d_m = (-1)^m (2m-1)!! C[2m] :",
  all(tab_d[m] == (-1) ** m * dfact(2 * m - 1) * C[2 * m] for m in tab_d))
P("Table tab:odd     C[2m-1]:", all(tab_odd[m] == C[2 * m - 1] for m in tab_odd))
P("line 16 first values:", [C[0], C[1], C[2], C[3], C[4], C[5], C[6]])

# ---------------------------------------------------------------------------
# 1.  eq:gstar identity and the Stirling expansion  alpha_k = (2k-1)!! C[2k]
# ---------------------------------------------------------------------------
sec("1.  eq:gstar, Stirling expansion, alpha_k = (2k-1)!! C[2k]")
K = 6
# log gstar(s) = s + log Gamma(1+s) - 1/2 log 2pi - (s+1/2) log s
#   = s + log Gamma(s) - 1/2 log 2pi - (s-1/2) log s     (Gamma(1+s) = s Gamma(s))
# Stirling: log Gamma(s) ~ (s-1/2) log s - s + 1/2 log 2pi + sum B_{2k}/(2k(2k-1)) s^{1-2k}
#  =>  log gstar(s) ~ sum_{k>=1} B_{2k}/(2k(2k-1)) s^{1-2k}
L = sum(bernoulli(2 * k) / (2 * k * (2 * k - 1)) * s ** (1 - 2 * k) for k in range(1, K + 1))
P("log gstar(s) ~", L)
for sv in [50, 200, 1000]:
    f = sv + mp.loggamma(1 + sv) - mp.log(2 * mp.pi) / 2 - (sv + mp.mpf(1) / 2) * mp.log(sv)
    P(f"  s={sv}: log gstar - series(K={K}) = {mp.nstr(f - float(L.subs(s, sv)), 5)}")
E = sp.series(sp.exp(L), s, sp.oo, K + 1).removeO().expand()
alpha = [sp.simplify(E.coeff(s, -k)) for k in range(K + 1)]
P("alpha_k (from exp of Stirling series):", alpha)
P("alpha_k vs (2k-1)!! C[2k]:", [sp.simplify(alpha[k] - dfact(2 * k - 1) * C[2 * k]) == 0 for k in range(K + 1)])
P("alpha_1, alpha_2, alpha_3 =", alpha[1], alpha[2], alpha[3])
# the two writings of gstar agree numerically (principal powers)
for sv in [mp.mpf('0.3'), 5, 30 + 2j]:
    g1 = mp.e ** sv * sv ** (mp.mpf(1) / 2 - sv) * mp.gamma(sv) / mp.sqrt(2 * mp.pi)
    g2 = mp.e ** sv * mp.gamma(1 + sv) / (mp.sqrt(2 * mp.pi) * sv ** (sv + mp.mpf(1) / 2))
    P(f"  s={sv}: |g1-g2| = {mp.nstr(abs(g1 - g2), 3)}")

# eq:Ye-asym / eq:Yo-asym displayed coefficients
sec("1b. eq:Ye-asym / eq:Yo-asym / eq:logYe")
ye = [sp.simplify(C[2 * k] * sp.gamma(R(1) / 2 + k) * 2 ** k / sp.sqrt(sp.pi)) for k in range(4)]
P("Ye(z) coefficients of z^k, k=0..3:", ye, " expected [1, 1/12, 1/288, -139/51840]:",
  ye == [R(1), R(1, 12), R(1, 288), R(-139, 51840)])
yo = [sp.simplify(C[2 * k + 1] * sp.factorial(k) * 2 ** k) for k in range(3)]
P("Yo(z) = sqrt(2z/pi) * sum; coefficients k=0..2:", yo, " expected [2/3, -4/135, 8/2835]:",
  yo == [R(2, 3), R(-4, 135), R(8, 2835)])
# eq:logYe : log Ye(z) ~ sum B_{2m+2}/((2m+2)(2m+1)) z^{2m+1}
Lz = sum(bernoulli(2 * m + 2) / ((2 * m + 2) * (2 * m + 1)) * z ** (2 * m + 1) for m in range(0, 4))
P("eq:logYe  log Ye(z) ~", Lz)
# formal: log Ye(z) from the alpha-series in z ; compare odd coefficients
Yser = sum(alpha[k] * z ** k for k in range(K + 1))
logY = sp.series(sp.log(Yser), z, 0, 7).removeO().expand()
P("odd part of log(alpha-series in z):", [sp.expand(logY).coeff(z, k) for k in (1, 3, 5)])
P("even coefficients of log(Ye(z)) (should be 0 up to order 6):", [sp.simplify(logY.coeff(z, k)) for k in (0, 2, 4, 6)])
P("logYe vs odd part of log(alpha series):",
  all(sp.simplify(Lz.coeff(z, 2 * m + 1) - logY.coeff(z, 2 * m + 1)) == 0 for m in range(3)))
# eq:bose-refl
mp.mp.dps = 30
for xi in [mp.mpf('0.2'), 1, 3]:
    P(f"  g*(i xi) g*(-i xi) vs 1/(1-e^-2pi xi), xi={xi}: {mp.nstr(mp.gamma(1 + 1j * xi) * mp.gamma(1 - 1j * xi) / (2 * mp.pi * (1j * xi) ** (1j * xi + mp.mpf(1) / 2) * (-1j * xi) ** (-1j * xi + mp.mpf(1) / 2)) - 1 / (1 - mp.e ** (-2 * mp.pi * xi)), 3)}")

# ---------------------------------------------------------------------------
# 2.  eq:Y-negative : upper z-lip  <=>  u = 1/z = -s - i0+
# ---------------------------------------------------------------------------
sec("2.  eq:Y-negative lip convention and numeric values")
mp.mp.dps = 40


def gstar(w):
    return mp.e ** w * mp.gamma(1 + w) / (mp.sqrt(2 * mp.pi) * w ** (w + mp.mpf(1) / 2))


def Yfun(zz):
    w = 1 / zz
    return 2 * gstar(w) * mp.gammainc(1 + w, a=w) / mp.gamma(1 + w)   # 2 g* Q(1+w, w)


eps = mp.mpf('1e-25')
for sv in [mp.mpf(1), mp.mpf(3), mp.mpf(10)]:
    z_up = -1 / sv + 1j * eps
    z_lo = -1 / sv - 1j * eps
    w_up = 1 / z_up
    Yup = Yfun(z_up)
    Ylo = Yfun(z_lo)
    Ye_neg = 1 / gstar(sv)
    Yo_sec = Yup - Ye_neg
    zz = -1 / sv
    Yo_formal = mp.sqrt(2 * zz / mp.pi) * (mp.mpf(2) / 3 - 4 * zz / 135 + 8 * zz ** 2 / 2835)
    P(f"  s={sv}: 1/z (upper z lip) = {mp.nstr(w_up, 12)}   (expected -s - i0)")
    P(f"         Re Y(-1/s+i0+) = {mp.nstr(mp.re(Yup), 20)}   1/g*(s) = {mp.nstr(Ye_neg, 20)}   diff = {mp.nstr(abs(mp.re(Yup)-Ye_neg), 3)}")
    P(f"         Im Yo(-1/s) = {mp.nstr(mp.im(Yo_sec), 20)}, Re Yo(-1/s) = {mp.nstr(mp.re(Yo_sec), 3)}  (purely imaginary?)")
    P(f"         Yo(-1/s) vs 3-term formal sqrt(2z/pi)(2/3-4z/135+8z^2/2835) at z=-1/s: {mp.nstr(Yo_formal, 20)}  rel.diff {mp.nstr(abs(Yo_formal-Yo_sec)/abs(Yo_sec), 3)}")
    P(f"         Y(-1/s-i0-) = conj(Yup)? {mp.nstr(abs(Ylo - mp.conj(Yup)), 3)} ;  Yup+Ylo = {mp.nstr(Yup + Ylo, 20)} vs 2/g* = {mp.nstr(2*Ye_neg, 20)}")

# ---------------------------------------------------------------------------
# 3.  lem:master-monotone
# ---------------------------------------------------------------------------
sec("3.  lem:master-monotone: G', series, asymptotics, imaginary axis")
G = p * sp.coth(p) - 1 + sp.log(sp.sinh(p) / p)
Gp = sp.diff(G, p)
P("G'(p) - [2 coth p - p/sinh^2 p - 1/p] simplified:", sp.simplify(sp.expand(Gp - (2 * sp.coth(p) - p / sp.sinh(p) ** 2 - 1 / p))))
P("q(p)/p + q'(p) with q = p coth p - 1 :",
  sp.simplify(Gp - ((p * sp.coth(p) - 1) / p + sp.diff(p * sp.coth(p) - 1, p))) == 0)
n1 = sp.series(p * sp.cosh(p) - sp.sinh(p), p, 0, 10).removeO()
n2 = sp.series(sp.sinh(p) * sp.cosh(p) - p, p, 0, 10).removeO()
P("p cosh p - sinh p  =", n1)
P("  expected sum 2n/(2n+1)! p^{2n+1}, equal:",
  sp.simplify(n1 - sum(R(2 * k) / sp.factorial(2 * k + 1) * p ** (2 * k + 1) for k in range(1, 5))) == 0)
P("sinh p cosh p - p  =", n2)
P("  expected sum 2^{2n}/(2n+1)! p^{2n+1}, equal:",
  sp.simplify(n2 - sum(R(2 ** (2 * k)) / sp.factorial(2 * k + 1) * p ** (2 * k + 1) for k in range(1, 5))) == 0)
lhs = sp.expand(p * sp.sinh(p) ** 2 * Gp)
P("p sinh^2 p G' = p sinh 2p - p^2 - sinh^2 p :",
  sp.simplify(sp.expand(lhs - (p * sp.sinh(2 * p) - p ** 2 - sp.sinh(p) ** 2))) == 0)
ser = sp.series(p * sp.sinh(2 * p) - p ** 2 - sp.sinh(p) ** 2, p, 0, 12).removeO().expand()
P("series of p sinh^2 p G' :", sp.expand(ser))
P("  coefficient of p^2:", sp.simplify(ser.coeff(p, 2)), " (paper's sum_{n>=1} (2n-1)2^{2n-1}/(2n)! p^{2n} gives 1 at n=1)")
P("  expected sum_{n>=2} (2n-1) 2^{2n-1}/(2n)! p^{2n}, equal:",
  sp.simplify(ser - sum((2 * k - 1) * 2 ** (2 * k - 1) / sp.factorial(2 * k) * p ** (2 * k) for k in range(2, 6))) == 0)
P("  paper's sum_{n>=1} ... minus true series:", sp.expand(ser - sum((2 * k - 1) * 2 ** (2 * k - 1) / sp.factorial(2 * k) * p ** (2 * k) for k in range(1, 6))))
for pv in [mp.mpf('0.3'), 1]:
    lv = pv * mp.sinh(pv) ** 2 * (2 / mp.tanh(pv) - pv / mp.sinh(pv) ** 2 - 1 / pv)
    sv = sum((2 * k - 1) * 2 ** (2 * k - 1) / mp.factorial(2 * k) * pv ** (2 * k) for k in range(1, 40))
    P(f"  numeric p={pv}: p sinh^2 p G' = {mp.nstr(lv, 15)} ; paper's sum n>=1 = {mp.nstr(sv, 15)} ; diff = {mp.nstr(lv - sv, 5)} (= -p^2)")
P("series of G:", sp.series(G, p, 0, 8))
P("series formula  sum 2^{2n} B_{2n}/(2n)! (1+1/(2n)) p^{2n} equal:",
  sp.simplify(sp.series(G, p, 0, 8).removeO() - sum(2 ** (2 * k) * bernoulli(2 * k) / sp.factorial(2 * k) * (1 + R(1, 2 * k)) * p ** (2 * k) for k in range(1, 4))) == 0)
# G_e(t) and the pi-factor in eq:Gimag-decreasing
Ge = 1 - sp.pi * t * sp.cot(sp.pi * t) - sp.log(sp.sin(sp.pi * t) / (sp.pi * t))
Giy = G.subs(p, sp.I * y)
P("numeric G(iy) + G_e(y/pi) at y=0.7:", mp.nstr(complex(Giy.subs(y, 0.7).evalf()) + float(Ge.subs(t, 0.7 / sp.pi).evalf()), 3))
dGiy = sp.diff(Giy, y)
P("d/dy G(iy) - (y sin 2y - y^2 - sin^2 y)/(y sin^2 y) = 0:",
  sp.simplify(sp.expand(dGiy - (y * sp.sin(2 * y) - y ** 2 - sp.sin(y) ** 2) / (y * sp.sin(y) ** 2))) == 0)
P("d/dy G(iy) + (1/pi) G_e'(y/pi) = 0 :",
  sp.simplify(sp.expand(dGiy + sp.diff(Ge, t).subs(t, y / sp.pi) / sp.pi)) == 0)
P("d/dy G(iy) + pi G_e'(y/pi) = 0 ?  (paper's printed factor):",
  sp.simplify(sp.expand(dGiy + sp.pi * sp.diff(Ge, t).subs(t, y / sp.pi))) == 0)
d1 = float(dGiy.subs(y, 0.7).evalf())
ge1 = float(sp.diff(Ge, t).subs(t, 0.7 / sp.pi).evalf())
P(f"numeric at y=0.7: dG/dy = {mp.nstr(d1, 12)} ; -(1/pi)G_e' = {mp.nstr(-ge1/mp.pi, 12)} ; -pi G_e' = {mp.nstr(-mp.pi*ge1, 12)}")
P("d/dy G(iy) + [(y - sin y cos y)^2 + sin^4 y]/(y sin^2 y) = 0:",
  sp.simplify(sp.expand(dGiy + ((y - sp.sin(y) * sp.cos(y)) ** 2 + sp.sin(y) ** 4) / (y * sp.sin(y) ** 2))) == 0)
P("limit y->0+ of G(iy):", sp.limit(Giy, y, 0, '+'), " ; G(iy) at y=0.5:", mp.nstr(complex(Giy.subs(y, 0.5).evalf()), 10))
P("G_e(t) - 1/(1-t) - log(1/(1-t)) as t->1:", sp.limit(Ge - 1 / (1 - t) - sp.log(1 / (1 - t)), t, 1, '-'))
for pv in [20, 100]:
    P(f"  p={pv}: G(p) - (2p - log p - 1 - log 2) = {mp.nstr(float(G.subs(p, pv).evalf(30)) - (2 * pv - mp.log(pv) - 1 - mp.log(2)), 5)}")
# -i G'(iy) vs pi G_e'(y/pi)   (proof of (iii))
P("-i*G'(iy) - (1/pi) G_e'(y/pi) = 0 ?:",
  sp.simplify(sp.expand(-sp.I * sp.diff(G, p).subs(p, sp.I * y) - sp.diff(Ge, t).subs(t, y / sp.pi) / sp.pi)) == 0)
P("-i*G'(iy) - pi G_e'(y/pi) = 0 ?:",
  sp.simplify(sp.expand(-sp.I * sp.diff(G, p).subs(p, sp.I * y) - sp.pi * sp.diff(Ge, t).subs(t, y / sp.pi))) == 0)

# ---------------------------------------------------------------------------
# 4.  eq:Uu-def, eq:eps-tau, lem:tau-eps-asym
# ---------------------------------------------------------------------------
sec("4.  eq:Uu-def / eq:eps-tau / lem:tau-eps-asym")
mp.mp.dps = 40
for xv in [mp.mpf('0.5'), 5, 40]:
    zeta = -mp.e ** (-1 - xv)
    Uv = -mp.lambertw(zeta, -1)
    uv = -mp.lambertw(zeta, 0)
    tau = Uv - 1
    ep = 1 - uv
    P(f"  x={xv}: U={mp.nstr(Uv, 15)}  tau - log(1+tau) - x = {mp.nstr(tau - mp.log(1 + tau) - xv, 3)} ;"
      f"  u={mp.nstr(uv, 15)} ; -eps - log(1-eps) - x = {mp.nstr(-ep - mp.log(1 - ep) - xv, 3)}")
    P(f"         x<tau<=2x+2 ? {bool(xv < tau <= 2 * xv + 2)} ; tau - x - log x = {mp.nstr(tau - xv - mp.log(xv), 8)} ;"
      f" (1-eps)/exp(-x-1) - 1 = {mp.nstr(uv / mp.e ** (-xv - 1) - 1, 8)} ; 1/eps - 1 = {mp.nstr(1 / (1 - uv) - 1, 8)}")

# ---------------------------------------------------------------------------
# 5.  thm:branch-parity
# ---------------------------------------------------------------------------
sec("5.  thm:branch-parity: branch (anti)symmetrisation and eq:W-puiseux (numeric)")
mp.mp.dps = 40


def Gnum(pn):
    return pn / mp.tanh(pn) - 1 + mp.log(mp.sinh(pn) / pn)


def Xnum(zz):
    pn = mp.sqrt(2 * zz) + 1
    for _ in range(300):
        pn = pn - (Gnum(pn) - zz) / (2 / mp.tanh(pn) - pn / mp.sinh(pn) ** 2 - 1 / pn)
    return pn


Xs = lambda zz: sum(C[2 * k] / (2 * k + 1) * (2 * zz) ** (k + mp.mpf(1) / 2) for k in range(0, 7))
Os = lambda zz: sum(C[2 * k + 1] / (2 * (k + 1)) * (2 * zz) ** (k + 1) for k in range(0, 7))
for zz in [mp.mpf(1), mp.mpf(5), 1 + 2j, -3 + 1j, 4 + 3j]:
    zeta = -mp.e ** (-1 - zz)
    W0 = mp.lambertw(zeta, 0)
    Wm1 = mp.lambertw(zeta, -1)
    Xb = (W0 - Wm1) / 2
    Ob = -(W0 + Wm1 + 2) / 2
    pn = Xnum(zz)
    P(f"  z={zz}: |G(X(z)) - z| = {mp.nstr(abs(Gnum(pn) - zz), 3)} ;  X_branch - X_series = {mp.nstr(abs(Xb - Xs(zz)), 3)} ;"
      f"  O_branch - O_series = {mp.nstr(abs(Ob - Os(zz)), 3)} ;  X_branch - X_newton = {mp.nstr(abs(Xb - pn), 3)}")
    P(f"           G_o^-1(z) vs q(X(z)) = X coth X - 1 : {mp.nstr(abs(Ob - (pn / mp.tanh(pn) - 1)), 3)} ;"
      f" U = 1+X+O ? {mp.nstr(abs(1 + Xb + Ob - (-Wm1)), 3)} ; u = 1-X+O ? {mp.nstr(abs(1 - Xb + Ob - (-W0)), 3)}")
# parity structure: odd part of w = 1+W_0 is X (antisymmetric), even part is -O (symmetric)
for zz in [mp.mpf('0.7') + 0.9j, 2 + 1.5j, -1 + 2j]:
    vv = mp.sqrt(2 * zz)
    if mp.re(vv) < 0:
        vv = -vv
    wR = 1 + mp.lambertw(-mp.e ** (-1 - vv ** 2 / 2), 0)          # right half-disc: F_+
    wL = 1 + mp.lambertw(-mp.e ** (-1 - vv ** 2 / 2), -1)         # left half-disc: F_-
    zR = vv ** 2 / 2
    odd = (wR - wL) / 2
    even = (wR + wL) / 2
    P(f"  z={zR}: (F_+(v)-F_-(-v))/2 - X_series = {mp.nstr(abs(odd - Xs(zR)), 3)} ; (F_+ + F_-)/2 + O_series = {mp.nstr(abs(even + Os(zR)), 3)}")
# radius 2 pi : singular behaviour at z = 2 pi i
dzz = mp.mpf('1e-6')
zz = 2j * mp.pi + dzz
zeta = -mp.e ** (-1 - zz)
P("  (zeta+1/e)/(z-2 pi i) at z = 2 pi i + 1e-6:", mp.nstr((zeta + mp.e ** -1) / dzz, 12), " (expected e^-1 =", mp.nstr(mp.e ** -1, 8), ")")
P("  F_+ / sqrt(2(z-2 pi i)) at z = 2 pi i + 1e-6:",
  mp.nstr((1 + mp.lambertw(zeta, 0)) / mp.sqrt(2 * dzz), 10))
P("  (W_0 + W_-1 + 2) / ( -2/3 * 2 e (zeta+1/e) ) at z = 2 pi i + 1e-6:",
  mp.nstr((mp.lambertw(zeta, 0) + mp.lambertw(zeta, -1) + 2) / (-mp.mpf(2) / 3 * 2 * mp.e * (zeta + mp.e ** -1)), 10))
# Lagrange inversion claim  [v^n] w = (-1)^{n-1} C[n-1]/n  (w solves z = w^2 A(w)/2, v = sqrt(2z))
Aser = sp.series(A, u, 0, 9).removeO()
vs = sp.series(u * sp.sqrt(Aser), u, 0, 9).removeO()
# compute the coefficients by the Lagrange formula and then verify w*sqrt(A(w)) = v + O(v^9)
coef = [None] + [(-1) ** (n - 1) * C[n - 1] / n for n in range(1, 9)]
wser = sum(coef[n] * v ** n for n in range(1, 9))
Aofw = sp.series(Aser.subs(u, wser), v, 0, 9).removeO().expand()
resid = sp.series(wser * sp.sqrt(Aofw) - v, v, 0, 9).removeO().expand()
P("w = sum (-1)^{n-1} C[n-1]/n v^n  satisfies  w sqrt(A(w)) = v  up to O(v^9)?  residual:", sp.simplify(resid) == 0)
P("  residual series:", sp.expand(resid))
# direct Lagrange check of the formula: [v^n] w = (1/n)[u^{n-1}] A(u)^{-n/2}
okl = True
for n in range(1, 8):
    ser = sp.series(A ** sp.Rational(-n, 2), u, 0, n).removeO()
    lag = sp.simplify(ser.coeff(u, n - 1) / n)
    okl &= (sp.simplify(lag - (-1) ** (n - 1) * C[n - 1] / n) == 0)
P("Lagrange: (1/n)[u^{n-1}] A^{-n/2} = (-1)^{n-1} C[n-1]/n for n=1..7:", okl)
P("odd/even parts of w from the reversion:", [sp.simplify(coef[k]) for k in range(1, 9)])

# ---------------------------------------------------------------------------
# 6.  cor:cauchy-even
# ---------------------------------------------------------------------------
sec("6.  cor:cauchy-even in Nemes normalisation, and O'Sullivan's c-recursion")
ok = True
for k in range(0, 6):
    S = sum(C[2 * i + 1] * C[2 * (k - i)] / ((1 + i) * (1 + 2 * (k - i))) for i in range(0, k + 1))
    val = (1 + 2 * k) * (k + R(3, 2)) * S
    ok &= (sp.simplify(val - C[2 * k]) == 0)
    P(f"  k={k}: (2k+1)(k+3/2) * sum = {sp.simplify(val)}  C[2k] = {C[2*k]}  {sp.simplify(val - C[2*k]) == 0}")
P("eq:cauchy-even for k=0..5:", ok)
c = {0: sp.Integer(1)}
for k in range(0, 7):
    c[2 * k + 1] = C[2 * k] / (2 * k + 1) * 2 ** (k + sp.Rational(1, 2))
    c[2 * k + 2] = C[2 * k + 1] / (2 * (k + 1)) * 2 ** (k + 1)
okc = True
for n in range(1, 9):
    lhs = sum(x * c[x] * c[n - x] for x in range(0, n + 1))
    okc &= (sp.simplify(lhs - (n * c[n] + 2 * c.get(n - 2, 0))) == 0)
P("sum_{x+y=n} x c_x c_y = n c_n + 2 c_{n-2} for n=1..8 (c_0=1):", okc)
okeq = True
for k in range(0, 6):
    n = 2 * k + 1
    S = sum(c[x] * c[n - x] for x in range(1, n - 1, 2))     # x odd, n-x even >= 2
    okeq &= (sp.simplify(n * S - 2 * c.get(n - 2, 0)) == 0)
P("n * sum_{x odd, n-x even>=2} c_x c_{n-x} = 2 c_{n-2} (n odd; this is eq:XO-ode = O'Sullivan at odd n) :", okeq)
# normalising factors of rem:branch-parity-credit  (O'Sullivan 2022, Prop. 4.1):
#   alpha_r = (2r+1)!!/2^{(2r+1)/2} [t^{r+1/2}]U,   rho_hat_r = -(2r+2)!!/2^{(2r+2)/2} [t^{r+1}]U,
#   with rho_hat_r := rho_r - 1_{r=0} and Ramanujan's theta_n ~ sum rho_r n^{-r}
#   (rho_0 = 1/3, rho_1 = 4/135, rho_2 = -8/2835, rho_3 = -16/8505; see a02_rho_check.py).
P("O'Sullivan normalisation check (rem:branch-parity-credit):  U(t) = 1 + X + O = sum c_j t^{j/2}")
P("  [t^{r+1/2}]U = c_{2r+1} = C[2r]/(2r+1) 2^{r+1/2},  [t^{r+1}]U = c_{2r+2} = C[2r+1]/(2(r+1)) 2^{r+1}")
rho_hat_ramanujan = [R(-2, 3), R(4, 135), R(-8, 2835), R(-16, 8505)]
for r in range(0, 4):
    cot = C[2 * r] / (2 * r + 1) * 2 ** (r + sp.Rational(1, 2))      # [t^{r+1/2}] U
    cev = C[2 * r + 1] / (2 * (r + 1)) * 2 ** (r + 1)                # [t^{r+1}] U
    fac_printed = -dfact(2 * r + 2) / 2 ** (r + 1) * cev
    P(f"   r={r}: (2r+1)!!/2^{{(2r+1)/2}} [t^{{r+1/2}}]U = {sp.simplify(dfact(2*r+1) / 2 ** (r + sp.Rational(1,2)) * cot)}"
      f"  = alpha_r = {alpha[r]} ? {sp.simplify(dfact(2*r+1) / 2 ** (r + sp.Rational(1,2)) * cot - alpha[r]) == 0}")
    P(f"         -(2r+2)!!/2^{{(2r+2)/2}} [t^(r+1)]U = {sp.simplify(fac_printed)}  = rho_hat_r (Ramanujan) = {rho_hat_ramanujan[r]}"
      f" ? {sp.simplify(fac_printed - rho_hat_ramanujan[r]) == 0}")
# eq:XO-ode numeric: (X O)' = X
mp.mp.dps = 30


def Onum(zz):
    pn = Xnum(zz)
    return pn / mp.tanh(pn) - 1


h = mp.mpf('1e-10')
for zz in [mp.mpf('0.5'), mp.mpf(2), 1 + 1j]:
    d = (Xnum(zz + h) * Onum(zz + h) - Xnum(zz - h) * Onum(zz - h)) / (2 * h)
    P(f"  z={zz}: (X O)' - X = {mp.nstr(d - Xnum(zz), 3)}")

with open(__file__.replace('.py', '.txt'), 'w', encoding='utf-8') as fh:
    fh.write(out.getvalue())
out.close()
