# -*- coding: utf-8 -*-
"""
ch_YeY_productlog_2026-12-10.py
Verification of the x-variable (z-argument) ProductLog representations of Y_e and Y
(Remark rem:YeYW in papers/monograph/V3/frag/p1_gamma_intro.tex), of the committed
one-sided Laplace transforms of the branch densities (rem:branchBoseLaplace),
of the pointwise identity rho_full = rho_even + rho_odd = 2 R(W_{-1}), and of the
p<->x correspondence under x = G(p).

All quantities deterministic (mpmath); no nsimplify/identify; no PSLQ; no RH claims.

Conventions (match the monograph):
  W_j = W_j(-e^{-1-x})   (branch j = 0, -1),   R(W) = W/(1+W)
  eps = 1 + W_0 in (0,1):     -eps - log(1-eps) = x        [h_eps = sum_{k>=2} eps^k/k]
  delta = -1 - W_{-1} > 0:     delta - log(1+delta) = x    [h_del = sum_{k>=2} (-1)^k delta^k/k]
  R(W_0)   = 1 - 1/eps         (-> -1/eps ~ -1/sqrt(2x) as x->0+, -> 0 as x->inf)
  R(W_{-1})= 1 + 1/delta       (-> +1/sqrt(2x) as x->0+,   -> 1 as x->inf)
  rho_even = R(W_{-1}) - R(W_0) = 1/delta + 1/eps          (~ sqrt(2/x), -> 1)
  rho_odd  = R(W_{-1}) + R(W_0) = 2 + 1/delta - 1/eps      (-> 4/3 at 0+, -> 1)
  rho_full = 2 R(W_{-1})        = 2 + 2/delta              (-> 2 at 0+? no: 2+inf) -> 2 as x->inf
  gstar(s) = Gamma(s) e^s / (sqrt(2 pi) s^{s-1/2})          (= Y_e(1/s), Thm C0factor)
  Q(1+s,s) = regularized upper incomplete gamma
  Master action G(p) = p coth p - 1 + log(sinh p / p),  G'(p) = 2 coth p - 1/p - p/sinh^2 p
  q(p) = p coth p - 1,  q'(p) = coth p - p/sinh^2 p
  p<->x:  rho_even(G(X)) G'(X) = 2,  rho_odd(G(X)) G'(X) = 2 q'(X),
          R(W_{-1}) G'(X) = 1 + q'(X),  R(W_0) G'(X) = q'(X) - 1
"""
import mpmath as mp

mp.mp.dps = 30
SQRT2PI = mp.sqrt(2 * mp.pi)

# ---------------------------------------------------------------- branch solvers
def h_eps(e):
    """-e - log(1-e) = sum_{k>=2} e^k/k  (series form avoids cancellation for small e)."""
    if e < mp.mpf('0.5'):
        s = mp.mpf(0)
        p = e * e
        k = 2
        while True:
            t = p / k
            s += t
            if abs(t) < mp.mpf('1e-45') and k > 4:
                break
            p *= e
            k += 1
            if k > 800:
                break
        return s
    return -e - mp.log(1 - e)

def h_del(d):
    """d - log(1+d) = sum_{k>=2} (-1)^k d^k/k."""
    if d < mp.mpf('0.5'):
        s = mp.mpf(0)
        p = d * d
        k = 2
        while True:
            t = (p if k % 2 == 0 else -p) / k
            s += t
            if abs(t) < mp.mpf('1e-45') and k > 4:
                break
            p *= d
            k += 1
            if k > 800:
                break
        return s
    return d - mp.log(1 + d)

def _bisect(h, x, hi0):
    """Solve h(g) = x on [0, hi] for the strictly increasing h; then Newton-polish."""
    lo, hi = mp.mpf(0), hi0
    while h(hi) <= x:
        hi *= 2
    for _ in range(300):
        mid = (lo + hi) / 2
        if h(mid) < x:
            lo = mid
        else:
            hi = mid
        if hi - lo < mp.mpf('1e-60') * max(mp.mpf(1), abs(hi)):
            break
    g = (lo + hi) / 2
    # Newton polish with exact h' where available
    hp = getattr(h, 'hp', None)
    if hp is not None:
        for _ in range(30):
            dg = (h(g) - x) / hp(g)
            g -= dg
            if abs(dg) <= mp.mpf('1e-45') * max(mp.mpf(1), abs(g)):
                break
    return g

def eps_of(x, force_newton=False):
    x = mp.mpf(x)
    if (not force_newton) and x > mp.mpf('1e-2'):
        return 1 + mp.lambertw(-mp.e ** (-1 - x), 0)
    if x <= mp.mpf('1e-2'):
        g = mp.sqrt(2 * x)
        for _ in range(120):
            if g == 0:
                break
            dg = (h_eps(g) - x) * (1 - g) / g      # h' = g/(1-g)
            g = g - dg
            if abs(dg) <= mp.mpf('1e-38') * max(mp.mpf(1), abs(g)):
                break
        return g
    return _bisect(h_eps, x, mp.mpf(1))            # eps in (0,1)

def delta_of(x, force_newton=False):
    x = mp.mpf(x)
    if (not force_newton) and x > mp.mpf('1e-2'):
        return -1 - mp.lambertw(-mp.e ** (-1 - x), -1)
    if x <= mp.mpf('1e-2'):
        g = mp.sqrt(2 * x)
        for _ in range(120):
            if g == 0:
                break
            dg = (h_del(g) - x) * (1 + g) / g      # h' = g/(1+g)
            g = g - dg
            if abs(dg) <= mp.mpf('1e-38') * max(mp.mpf(1), abs(g)):
                break
        return g
    # delta in (x, 2x+log): solve d - log(1+d) = x by bisection on (0, 2x+2)
    return _bisect(h_del, x, 2 * x + 2)

def R0(x):   return 1 - 1 / eps_of(x)        # R(W_0)
def Rm1(x):  return 1 + 1 / delta_of(x)      # R(W_{-1})
def rhoeven(x): return Rm1(x) - R0(x)
def rhoadd(x):  return Rm1(x) + R0(x)
def rhofull(x): return 2 * Rm1(x)

# ---------------------------------------------------------------- standard objects
def gstar(s):
    return mp.gamma(s) * mp.e ** s / (SQRT2PI * s ** (s - mp.mpf('0.5')))

def Qup(s):
    return mp.gammainc(1 + s, s, mp.inf, regularized=True)   # UPPER Q, three-arg

def q(p):      return p * mp.coth(p) - 1
def qprime(p): return mp.coth(p) - p / mp.sinh(p) ** 2
def Gact(p):   return p * mp.coth(p) - 1 + mp.log(mp.sinh(p) / p)
def Gprime(p): return 2 * mp.coth(p) - 1 / p - p / mp.sinh(p) ** 2

def X_of(x):
    x = mp.mpf(x)
    g = mp.sqrt(2 * x)
    for _ in range(120):
        dg = (Gact(g) - x) / Gprime(g)
        g = g - dg
        if abs(dg) <= mp.mpf('1e-38') * max(mp.mpf(1), abs(g)):
            break
    return g

# ---------------------------------------------------------------- Laplace helper
def lap(f, c, s, A=20):
    """int_0^inf f(x) e^{-sx} dx, split [0,A] (x=u^2) + [A,inf) with asymptotic c subtracted."""
    def g(u):
        x = u * u
        return f(x) * mp.e ** (-s * x) * 2 * u
    return (mp.quad(g, [0, mp.sqrt(A)])
            + mp.quad(lambda x: (f(x) - c) * mp.e ** (-s * x), [A, mp.inf])
            + c * mp.e ** (-s * A) / s)

# ---------------------------------------------------------------- report helper
FAILS = []

def rep(name, res, tol):
    ok = abs(res) <= tol
    if not ok:
        FAILS.append(name)
    print(f"{'PASS' if ok else 'FAIL'}  {name:64s} res={mp.nstr(res, 3)}  tol={mp.nstr(mp.mpf(tol), 3)}")

def rel(a, b):
    return abs(a - b) / max(mp.mpf(1), abs(b))

print("=" * 100)
print("T1  branch-solver consistency (Newton series vs mpmath lambertw) -- informational")
for xs in ['1e-8', '1e-6', '1e-4', '1e-3', '1e-2', '1e-1', '1', '5']:
    x = mp.mpf(xs)
    e_n, e_l = eps_of(x, force_newton=True), 1 + mp.lambertw(-mp.e ** (-1 - x), 0)
    d_n, d_l = delta_of(x, force_newton=True), -1 - mp.lambertw(-mp.e ** (-1 - x), -1)
    print(f"  x={xs:>7s}  eps diff={mp.nstr(rel(e_n, e_l), 3):>10s}   del diff={mp.nstr(rel(d_n, d_l), 3):>10s}")

print("=" * 100)
print("T2  derivative identity dW_j/dx = -R(W_j)")
for xv in [mp.mpf('0.5'), mp.mpf(2)]:
    dW0 = mp.diff(lambda t: mp.lambertw(-mp.e ** (-1 - t), 0), xv)
    dWm = mp.diff(lambda t: mp.lambertw(-mp.e ** (-1 - t), -1), xv)
    rep(f"dW0/dx + R(W0) = 0 @x={mp.nstr(xv, 4)}", dW0 + R0(xv), mp.mpf('1e-20'))
    rep(f"dWm1/dx + R(Wm1) = 0 @x={mp.nstr(xv, 4)}", dWm + Rm1(xv), mp.mpf('1e-20'))

print("=" * 100)
print("T3  rho_even = (W0-W_{-1})',  rho_odd = -(W0+W_{-1})'")
for xv in [mp.mpf('0.5'), mp.mpf(2)]:
    dE = mp.diff(lambda t: mp.lambertw(-mp.e ** (-1 - t), 0) - mp.lambertw(-mp.e ** (-1 - t), -1), xv)
    dO = mp.diff(lambda t: mp.lambertw(-mp.e ** (-1 - t), 0) + mp.lambertw(-mp.e ** (-1 - t), -1), xv)
    rep(f"rho_even - (W0-Wm1)' @x={mp.nstr(xv, 4)}", rel(rhoeven(xv), dE), mp.mpf('1e-20'))
    rep(f"rho_odd  + (W0+Wm1)' @x={mp.nstr(xv, 4)}", rel(rhoadd(xv), -dO), mp.mpf('1e-20'))

print("=" * 100)
print("T4  pointwise rho_full = rho_even + rho_odd = 2 R(W_{-1})")
for xv in [mp.mpf('0.1'), mp.mpf(1), mp.mpf(5)]:
    rep(f"rho_even+rho_odd - 2R(Wm1) @x={mp.nstr(xv, 4)}",
        rhoeven(xv) + rhoadd(xv) - 2 * Rm1(xv), mp.mpf('1e-25'))

print("=" * 100)
print("T5  p<->x correspondence under x = G(X)")
for Xv in [mp.mpf('0.5'), mp.mpf(1), mp.mpf(2), mp.mpf(5)]:
    xv = Gact(Xv)
    Gp = Gprime(Xv)
    qp = qprime(Xv)
    rep(f"rho_even*G' - 2 @X={mp.nstr(Xv, 4)}", rel(rhoeven(xv) * Gp, mp.mpf(2)), mp.mpf('1e-20'))
    rep(f"rho_odd *G' - 2q' @X={mp.nstr(Xv, 4)}", rel(rhoadd(xv) * Gp, 2 * qp), mp.mpf('1e-20'))
    rep(f"R(Wm1)*G' - (1+q') @X={mp.nstr(Xv, 4)}", rel(Rm1(xv) * Gp, 1 + qp), mp.mpf('1e-20'))
    rep(f"R(W0)*G' - (q'-1) @X={mp.nstr(Xv, 4)}", rel(R0(xv) * Gp, qp - 1), mp.mpf('1e-20'))

print("=" * 100)
print("T6  committed one-sided Laplace transforms (rem:branchBoseLaplace), s in {1/2, 1, 2}")
for sv in [mp.mpf('0.5'), mp.mpf(1), mp.mpf(2)]:
    gs = gstar(sv)
    Qs = Qup(sv)
    rep(f"L[rho_even](s={mp.nstr(sv, 4)}) - sqrt(2pi/s) gstar(s)",
        rel(lap(rhoeven, 1, sv), SQRT2PI / mp.sqrt(sv) * gs), mp.mpf('1e-18'))
    rep(f"L[rho_odd ](s={mp.nstr(sv, 4)}) - sqrt(2pi/s) gstar(s)(2Q-1)",
        rel(lap(rhoadd, 1, sv), SQRT2PI / mp.sqrt(sv) * gs * (2 * Qs - 1)), mp.mpf('1e-18'))
    rep(f"L[rho_full](s={mp.nstr(sv, 4)}) - sqrt(2pi/s) 2 gstar(s) Q",
        rel(lap(rhofull, 2, sv), SQRT2PI / mp.sqrt(sv) * 2 * gs * Qs), mp.mpf('1e-18'))

print("=" * 100)
print("T7  complex s = 0.5 + 0.3i (one-sided Laplace of rho_even)")
sc = mp.mpc('0.5', '0.3')
rep("L[rho_even](0.5+0.3i) - sqrt(2pi/s) gstar(s)",
    rel(lap(rhoeven, 1, sc), SQRT2PI / mp.sqrt(sc) * gstar(sc)), mp.mpf('1e-15'))

print("=" * 100)
print("T8  BOXED x-variable forms eq:YeW / eq:YW at z in {1/2, 1, 2}")
for zv in [mp.mpf('0.5'), mp.mpf(1), mp.mpf(2)]:
    sz = 1 / zv
    # x-variable integrals (the boxed forms)
    Ye_x = lap(rhoeven, 1, sz) / (SQRT2PI * mp.sqrt(zv))
    Y_x = lap(rhofull, 2, sz) / (SQRT2PI * mp.sqrt(zv))
    # (a) closed forms
    rep(f"Ye({mp.nstr(zv, 4)}) x-form - gstar(1/z)", rel(Ye_x, gstar(sz)), mp.mpf('1e-18'))
    rep(f"Y ({mp.nstr(zv, 4)}) x-form - 2 gstar(1/z) Q(1+1/z,1/z)",
        rel(Y_x, 2 * gstar(sz) * Qup(sz)), mp.mpf('1e-18'))
    # (b) p-variable forms (independent quadrature): Ye = sqrt(2/(pi z)) int e^{-G/z} dp
    Ye_p = mp.sqrt(2 / (mp.pi * zv)) * mp.quad(lambda p: mp.e ** (-Gact(p) / zv), [0, 10, mp.inf])
    Y_p = mp.sqrt(2 / (mp.pi * zv)) * mp.quad(
        lambda p: mp.e ** (-Gact(p) / zv) * (1 + qprime(p)), [0, 10, mp.inf])
    rep(f"Ye({mp.nstr(zv, 4)}) x-form - p-form", rel(Ye_x, Ye_p), mp.mpf('1e-18'))
    rep(f"Y ({mp.nstr(zv, 4)}) x-form - p-form", rel(Y_x, Y_p), mp.mpf('1e-18'))
    # (c) Yo from eq:YoG p-form; Y = Ye + Yo
    Yo_p = mp.sqrt(2 / (mp.pi * zv)) * mp.quad(
        lambda p: mp.e ** (-Gact(p) / zv) * qprime(p), [0, 10, mp.inf])
    rep(f"Y - Ye - Yo (eq:YoG) @z={mp.nstr(zv, 4)}", rel(Y_x - Ye_x, Yo_p), mp.mpf('1e-18'))

print("=" * 100)
print("T9  endpoints")
x0 = mp.mpf('1e-10')
rep("rho_even(1e-10)/sqrt(2/x) - 1", rel(rhoeven(x0), mp.sqrt(2 / x0)), mp.mpf('1e-6'))
rep("rho_odd(1e-10) - 4/3", abs(rhoadd(x0) - mp.mpf(4) / 3), mp.mpf('3e-6'))
rep("rho_full(1e-10) - 2R(Wm1) (-> large)", abs(rhofull(x0) - 2 * Rm1(x0)), mp.mpf('1e-25'))
xL = mp.mpf(40)
# delta = x + log(1+delta) ~ x + log x, so the approach to the limits is
# logarithmic: R(W_{-1}) - 1 = 1/delta ~ 1/(x + log x)  (NOT exp-small).
xLd = xL + mp.log(1 + delta_of(xL))
rep("rho_even(40) - 1 ~ 1/delta", rel(rhoeven(xL) - 1, 1 / xLd), mp.mpf('1e-3'))
rep("rho_full(40) - 2 ~ 2/delta", rel(rhofull(xL) - 2, 2 / xLd), mp.mpf('1e-3'))
rep("rho_odd(40) - 2 ~ 1/delta - 1/eps", abs(rhoadd(xL) - 2 - (1 / xLd - 1 / eps_of(xL))), mp.mpf('1e-6'))

print("=" * 100)
print("T10 Edgeworth: 2Q(1+s,s)-1 ~ (2/3) sqrt(2/(pi s))")
for sv in [mp.mpf(30), mp.mpf(80)]:
    lhs = 2 * Qup(sv) - 1
    rhs = mp.mpf(2) / 3 * mp.sqrt(2 / (mp.pi * sv))
    rep(f"(2Q-1)/[(2/3)sqrt(2/(pi s))] - 1 @s={mp.nstr(sv, 4)}", rel(lhs, rhs), mp.mpf('1e-3'))

print("=" * 100)
print(f"TOTAL: {len(FAILS)} failures" + (f": {FAILS}" if FAILS else " -- all PASS"))
