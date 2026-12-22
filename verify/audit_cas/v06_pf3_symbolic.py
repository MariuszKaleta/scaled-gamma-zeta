# -*- coding: utf-8 -*-
"""
verify/audit_cas/v06_pf3_symbolic.py

Symbolic / numeric audit of the identities stated in ch3_prob.tex
(thm:pf3, obs:pf3-Q, thm:pf3-strict), lines 255-337.

Setting (paper): t = e^p, rho = rho_{W_0}(t) = L/(1-L), L = -W_0(-e^{-1-t}),
w := 1 + W_0(-e^{-1-t}) in (0,1), so rho = (1-w)/w and t = -w - log(1-w).
Claimed identities:
  (1)  Lambda''(p) = -t (1+rho)^2 [1 - 2 t rho (1+rho)]
  (1b) w^2 [1 - 2 t rho (1+rho)] = g_L(1-w),  g_L(u) = 1 - u^2 + 2 u log u
  (2)  Q := 2 L2^3 + L2*L4 - L3^2 = -2 t^3 (1+rho)^5 C_PF(w),
       C_PF(w) = N(w)/w^7 with
       N(w) = w^6(1+2d) - 2 d w^4(5+4d) t + d w^2(1+23d+12d^2) t^2
              - 6 d^3(3+d) t^3,   d = 1-w.
  (3)  C_PF(w) = sum_{n>=2} c_n w^n, c_2=1/72, c_3=13/360, c_4=1/20, c_5=47/840.

All symbolic computations use exact rational arithmetic (sympy).
Run:  python verify/audit_cas/v06_pf3_symbolic.py
The report is written next to this script as v06_pf3_symbolic.txt.
"""

import os
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
REPORT_PATH = os.path.join(HERE, "v06_pf3_symbolic.txt")

LINES = []


def say(*args):
    s = " ".join(str(a) for a in args)
    print(s)
    LINES.append(s)


def blank():
    say("")


# ----------------------------------------------------------------------
# symbols
# ----------------------------------------------------------------------
w, u = sp.symbols('w u')          # u := log(1-w), treated as independent symbol
ts = sp.symbols('ts')             # ts := t = e^p (independent coordinate)
twu = -w - u                      # t on the path (polynomial identity in w, u)

tS, wS = sp.symbols('tS wS')      # independent coordinates for the claimed formula
rhoS = (1 - wS) / wS
# claimed Lambda''(p) = -t(1+rho)^2 [1 - 2 t rho (1+rho)]
claim = sp.expand(-tS * (1 + rhoS) ** 2 * (1 - 2 * tS * rhoS * (1 + rhoS)))

delta = 1 - w
# claimed numerator N(w) with t = -w-u
N_claim = sp.expand(
    w ** 6 * (1 + 2 * delta)
    - 2 * delta * w ** 4 * (5 + 4 * delta) * twu
    + delta * w ** 2 * (1 + 23 * delta + 12 * delta ** 2) * twu ** 2
    - 6 * delta ** 3 * (3 + delta) * twu ** 3
)

# rho as function of w (path)
rho_w = (1 - w) / w
tlog = -w - sp.log(1 - w)         # t as explicit function of w


def trunc(expr, K):
    """Truncate an expanded polynomial in w at degree K (exact)."""
    expr = sp.expand(expr)
    return sp.Add(*[expr.coeff(w, k) * w ** k for k in range(K + 1)])


say("=" * 78)
say("AUDIT v06_pf3_symbolic.py -- thm:pf3 / obs:pf3-Q / thm:pf3-strict (ch3_prob.tex)")
say("sympy %s, mpmath %s" % (sp.__version__, __import__('mpmath').__version__))
say("=" * 78)

# ======================================================================
# Task 1 -- Lambda'' and the g_L identity
# ======================================================================
blank()
say("-" * 78)
say("TASK 1: Lambda''(p) formula and  w^2[1-2t rho (1+rho)] = g_L(1-w)")
say("-" * 78)

# --- basic consistency of the parametrisation -------------------------
say("[1.0] parametrisation checks (exact):")
chk_dt = sp.simplify(sp.diff(tlog, w) - w / (1 - w))
say("    d/dw (-w - log(1-w)) = w/(1-w)  :",
    "OK" if chk_dt == 0 else "FAIL (" + str(chk_dt) + ")")
# dw/dt = (1-w)/w  <=>  dt/dw = w/(1-w)
# Lambert W defining relation: W = w-1 satisfies W e^W = -e^{-1-t},
# i.e. (1-w) e^{-(1-w)} = e^{-1-t}, which (taking logs) is t = -w-log(1-w).
# Checked without logs (to avoid branch terms): W e^W + e^{-1-t} = 0.
chk_W = sp.simplify((w - 1) * sp.exp(w - 1) + sp.exp(-1 - tlog))
say("    W e^W = -e^{-1-t} with W = w-1, t=-w-log(1-w) :",
    "OK" if chk_W == 0 else "FAIL (" + str(chk_W) + ")")
# rho = L/(1-L), L = 1-w
chk_rho = sp.simplify((1 - w) / w - rho_w)
say("    rho = L/(1-L) = (1-w)/w          :",
    "OK" if chk_rho == 0 else "FAIL (" + str(chk_rho) + ")")

# --- Lambda'' derived from the definition of varrho -------------------
# Lambda(p) = log varrho(p) = -p/2 + log rho(t), t = e^p, rho = L/(1-L).
# Route A: single variable w; d/dp = t (1-w)/w d/dw.
Lambda_w = -sp.log(tlog) / 2 + sp.log(1 - w) - sp.log(w)


def Dw(f):
    return sp.expand(tlog * (1 - w) / w * sp.diff(f, w))


L1_A = Dw(Lambda_w)
L2_A = Dw(L1_A)
blank()
say("[1.1] Lambda' from the definition (route A, variable w):")
L1_claim = sp.expand(-sp.Rational(1, 2) - tlog * (1 + rho_w) ** 2)
d1 = sp.simplify(sp.expand(L1_A - L1_claim))
say("    Lambda'(p) = -1/2 - t(1+rho)^2          :",
   "OK (identically 0)" if d1 == 0 else "FAIL: " + str(d1))

say("[1.2] Lambda'' from the definition (route A):")
d2 = sp.simplify(sp.expand(L2_A - claim.subs({tS: tlog, wS: w})))
say("    Lambda'' = -t(1+rho)^2[1-2t rho (1+rho)] :",
   "OK (identically 0)" if d2 == 0 else "FAIL: " + str(d2))

# Route B: differentiate in t with LambertW kept symbolic.
Lw_ = -sp.LambertW(-sp.exp(-1 - ts))
rho_t = Lw_ / (1 - Lw_)
h = sp.log(rho_t)
# Lambda''(p) = t h'(t) + t^2 h''(t)   (h(t) = log rho(t), t = e^p)
L2_B = sp.expand(ts * sp.diff(h, ts) + ts ** 2 * sp.diff(h, ts, 2))
L2_B2 = L2_B.replace(lambda e: isinstance(e, sp.LambertW), lambda e: w - 1)
say("[1.3] Lambda'' via LambertW (route B):")
say("    residual LambertW terms after substitution W -> w-1 :",
    len(L2_B2.atoms(sp.LambertW)))
say("    residual exp terms after substitution             :",
    len(L2_B2.atoms(sp.exp)))
dB = sp.simplify(sp.expand(
    L2_B2 - claim.subs({tS: ts, wS: w})))
say("    Lambda''(from LambertW) - claimed formula       :",
   "OK (identically 0)" if dB == 0 else "FAIL: " + str(dB))

# --- g_L identity ------------------------------------------------------
blank()
say("[1.4] g_L identity  w^2[1-2t rho(1+rho)] = g_L(1-w):")
gL = 1 - (1 - w) ** 2 + 2 * (1 - w) * sp.log(1 - w)
lhs = sp.expand(w ** 2 * (1 - 2 * tlog * rho_w * (1 + rho_w)))
dL = sp.simplify(sp.expand(lhs - gL))
say("    difference                                      :",
   "OK (identically 0)" if dL == 0 else "FAIL: " + str(dL))
say("    (g_L(1)=0 and g_L'(u)=2(1-u+log u)<0 on (0,1) so g_L>0 there,")
say("     hence the bracket [1-2t rho(1+rho)] is positive on (0,1))")

# ======================================================================
# Task 2 -- Lambda''' , Lambda'''' and Q
# ======================================================================
blank()
say("-" * 78)
say("TASK 2: Q = 2L2^3 + L2*L4 - L3^2 = -2 t^3 (1+rho)^5 C_PF(w)")
say("-" * 78)

# d/dp along the path, acting on functions of (w,u), u = log(1-w):
#   d/dp = t (1-w)/w d/dw,  and  d/dw = d/dw|_u - 1/(1-w) d/du
def D(f):
    return sp.expand(twu / w * ((1 - w) * sp.diff(f, w) - sp.diff(f, u)))


say("[2.0] operator checks:")
say("    D t = t (i.e. d/dp of t=e^p)                     :",
    "OK" if sp.expand(D(twu) - twu) == 0 else "FAIL")
say("    D w = t(1-w)/w  (i.e. dw/dp)                    :",
    "OK" if sp.expand(D(w) - twu * (1 - w) / w) == 0 else "FAIL")

L2 = sp.expand(claim.subs({tS: twu, wS: w}))
L3 = D(L2)
L4 = D(L3)
Q = sp.expand(2 * L2 ** 3 + L2 * L4 - L3 ** 2)

say("[2.1] sizes: Lambda'' has %d monomials, Lambda''' %d, Lambda'''' %d,"
    % (len(L2.as_ordered_terms()), len(L3.as_ordered_terms()),
       len(L4.as_ordered_terms())))
say("      Q has %d monomials (in w, u)." % len(Q.as_ordered_terms()))

# exact identity:  Q = -2 t^3 (1+rho)^5 * N/w^7 = -2 t^3 N / w^12
# (1+rho)^5 = w^-5 on the path; check polynomial identity in (w,u):
ident = sp.expand(Q * w ** 12 + 2 * twu ** 3 * N_claim)
blank()
say("[2.2] exact check  w^12 * Q + 2 t^3 * N(w) = 0  (polynomial identity in")
say("      w and u=log(1-w), hence valid identically on the path):")
say("      ->", "OK (identically 0)" if ident == 0 else
    "FAIL, residual = " + str(ident))
# also verify the rewriting (1+rho)^5 = w^-5 explicitly
say("      (uses (1+rho)^5 = w^-5, checked: %s)"
    % ("OK" if sp.expand(((1 + rho_w) ** 5 - w ** -5)) == 0 else "FAIL"))
# same statement as a division: (w^12 Q) / (-2 t^3) = N(w) exactly.
# Polynomial division in T = t (as independent symbol):
T = sp.symbols('T')
num = sp.expand(Q * w ** 12).subs(u, -T - w)   # u = -T - w  <=>  t = T
quo, rem = sp.div(num, -2 * T ** 3, T)
say("      w^12 Q / (-2 t^3) = N(w)  (poly. division)    :",
    "OK (remainder 0, quotient = N)" if rem == 0 and
    sp.expand(quo - N_claim.subs(u, -T - w)) == 0 else
    "FAIL (remainder = %s)" % rem)

# ======================================================================
# Task 3 -- coefficient series of C_PF(w) = N(w)/w^7
# ======================================================================
blank()
say("-" * 78)
say("TASK 3: power series C_PF(w) = N(w)/w^7 = sum c_n w^n  (exact)")
say("-" * 78)

K = 40
tser = sp.Add(*[w ** k / sp.Integer(k) for k in range(2, K + 1)])
Nser = sp.expand(
    w ** 6 * (1 + 2 * delta)
    - 2 * delta * w ** 4 * (5 + 4 * delta) * tser
    + delta * w ** 2 * (1 + 23 * delta + 12 * delta ** 2) * tser ** 2
    - 6 * delta ** 3 * (3 + delta) * tser ** 3
)
Ntr = trunc(Nser, K)
say("series of t = sum_{{k>=2}} w^k/k truncated at degree %d;" % K)
say("N(w) truncated at degree %d, so c_n is exact for n <= %d."
    % (K, K - 7))
say("low-order structure of N: coefficient of w^7 = %s, of w^8 = %s"
    % (Ntr.coeff(w, 7), Ntr.coeff(w, 8)))

given = {2: sp.Rational(1, 72), 3: sp.Rational(13, 360),
         4: sp.Rational(1, 20), 5: sp.Rational(47, 840)}
blank()
say("    n      c_n (exact)                     paper's value      match")
allpos = True
cvals = {}
for n in range(0, K - 7 + 1):
    c = Ntr.coeff(w, n + 7)
    cvals[n] = c
    if n >= 2 and c < 0:
        allpos = False
for n in range(2, 13):
    c = cvals[n]
    g = given.get(n, None)
    if g is None:
        say("    %-6d %-32s %-19s %s" % (n, c, "-", "-"))
    else:
        ok = (c == g)
        say("    %-6d %-32s %-19s %s" % (n, c, g, "OK" if ok else
                                          "MISMATCH"))
say("    (c_0 = %s, c_1 = %s, so the series starts at n=2)"
    % (cvals[0], cvals[1]))
firstneg = None
for n in range(2, K - 7 + 1):
    if cvals[n] < 0:
        firstneg = n
        break
say("    all computed coefficients c_n, 2 <= n <= %d, are positive: %s"
    % (K - 7, allpos))
if firstneg is None:
    say("    no negative coefficient found up to n = %d" % (K - 7))
else:
    say("    first negative computed coefficient at n = %d" % firstneg)

# ======================================================================
# Task 4 -- numerics (mpmath)
# ======================================================================
blank()
say("-" * 78)
say("TASK 4: numerics (mpmath)")
say("-" * 78)
import mpmath as mp
mp.mp.dps = 50

N_w = sp.expand(N_claim.subs(u, sp.log(1 - w)))
N_f = sp.lambdify(w, N_w, 'mpmath')
C_f = sp.lambdify(w, N_w / w ** 7, 'mpmath')
f2 = sp.lambdify((w, u), L2, 'mpmath')
f3 = sp.lambdify((w, u), L3, 'mpmath')
f4 = sp.lambdify((w, u), L4, 'mpmath')

say("[4.1] N(w) on a grid of 2000 points in (0,1):")
grid = [mp.mpf(i) / 2001 for i in range(1, 2001)]
vals = [N_f(x) for x in grid]
imin = min(range(len(grid)), key=lambda i: vals[i])
say("      min N(w) = %s" % mp.nstr(vals[imin], 12))
say("      attained at w = %s" % mp.nstr(grid[imin], 12))
say("      N(w) > 0 on the whole grid: %s" % (all(v > 0 for v in vals)))
cvals_num = [C_f(x) for x in grid]
iminC = min(range(len(grid)), key=lambda i: cvals_num[i])
say("      min C_PF(w) = N/w^7 on the grid = %s at w = %s"
    % (mp.nstr(cvals_num[iminC], 12), mp.nstr(grid[iminC], 12)))
say("      C_PF at w = 1-1e-3, 1-1e-6, 1-1e-12, 1-1e-24:")
for eps in ['1e-3', '1e-6', '1e-12', '1e-24']:
    x = 1 - mp.mpf(eps)
    say("        w = 1-%-6s  N = %s   C_PF = %s"
        % (eps, mp.nstr(N_f(x), 15), mp.nstr(C_f(x), 15)))
say("      (consistent with C_PF(1^-) = 1 and N(1^-) = 1)")

blank()
say("[4.2] Q(p) at sample points, from the exact expressions for")
say("      Lambda'' , Lambda''' , Lambda'''' (equivalently Q = -2t^3 N/w^12):")


def Lam_def(p):
    tv = mp.exp(p)
    Lv = -mp.lambertw(-mp.exp(-1 - tv))
    rho_v = Lv / (1 - Lv)
    return -p / 2 + mp.log(rho_v)


def wpair(pv):
    """Return (t, w, u=log(1-w)) at p with enough digits to resolve 1-w."""
    tv = mp.exp(pv)
    d1 = -mp.lambertw(-mp.exp(-1 - tv))        # delta = 1-w ~ e^{-1-t}
    need = int(abs(mp.log10(d1))) + 60
    mp.mp.dps = max(50, need)
    tv = mp.exp(pv)
    wv = 1 + mp.lambertw(-mp.exp(-1 - tv))
    uv = mp.log(1 - wv)
    return tv, wv, uv


say("      p        Q(p)                          Q via N(w)                    "
    "Lambda''(p)            Lambda'' by mp.diff    checks")
Qneg = []
for pv in [-20, -10, -5, 0, 3, 8]:
    tv, wv, uv = wpair(pv)
    l2v = f2(wv, uv)
    l3v = f3(wv, uv)
    l4v = f4(wv, uv)
    Qv = 2 * l2v ** 3 + l2v * l4v - l3v ** 2
    QN = -2 * tv ** 3 * N_f(wv) / wv ** 12
    l2num = mp.diff(lambda x: Lam_def(x), pv, 2)
    tol = mp.mpf(10) ** -25 * max(1, abs(Qv))
    okQ = abs(Qv - QN) < tol
    okL = abs(l2v - l2num) < mp.mpf(10) ** -25 * max(1, abs(l2v))
    Qneg.append(bool(Qv < 0))
    say("      %-7s  %-28s  %-28s  %-21s  %-19s  Q<0:%-5s Q=N-form:%-5s L2:%s"
        % (pv, mp.nstr(Qv, 12), mp.nstr(QN, 12), mp.nstr(l2v, 12),
           mp.nstr(l2num, 12), Qv < 0, okQ, okL))
    mp.mp.dps = 50
say("      Q(p) < 0 at all 6 sample points: %s" % all(Qneg))
say("      (for p=8 one has 1-w ~ e^{-1-e^8} ~ 1e-1295, so the working")
say("       precision is raised to ~1300 digits there)")

blank()
say("[4.3] sign of c_819 (first claimed negative coefficient,")
say("      c_819 ~ -3.79e-9): OUT OF REACH for this audit -- computing it")
say("      exactly requires the series of N up to order 819+7 = 826;")
say("      the order-%d series computed here says nothing about it." % K)

# ======================================================================
# Verdict
# ======================================================================
blank()
say("=" * 78)
say("VERDICT")
say("=" * 78)
res = {
    "parametrisation": (chk_dt == 0 and chk_W == 0 and chk_rho == 0),
    "Lambda'": d1 == 0,
    "Lambda''(route A)": d2 == 0,
    "Lambda''(route B, LambertW)": dB == 0,
    "g_L identity": dL == 0,
    "Q identity": ident == 0,
    "coefficients": all(cvals[n] == given[n] for n in given),
}
for k, v in res.items():
    say("  %-32s %s" % (k + ":", "HOLDS EXACTLY" if v else "FAILS"))
say("  Q(p) < 0 at the 6 sampled p                 : %s"
    % ("YES (numerically)" if all(Qneg) else "NO"))
say("  N > 0 on the 2000-point grid in (0,1)       : %s"
    % ("YES (numerically)" if all(v > 0 for v in vals) else "NO"))
say("  (numerical evidence only; the analytic proof of N > 0 on (0,1) is in")
say("  thm:pf3-strict(ii) and is not re-proved here; the sign of c_819 is")
say("  out of reach of this order-%d series.)" % K)
say("")
if all(res.values()) and all(Qneg) and all(v > 0 for v in vals):
    say("  All symbolic identities flagged for verification hold exactly,")
    say("  and the tabulated coefficients c_2..c_5 agree with the paper.")
else:
    say("  AT LEAST ONE IDENTITY FAILED -- see the lines marked FAIL above.")

with open(REPORT_PATH, "w", encoding="utf-8") as fh:
    fh.write("\n".join(LINES) + "\n")
print("\n[report written to %s]" % REPORT_PATH)
