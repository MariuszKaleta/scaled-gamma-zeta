"""Powers  zst(s)^k = sum_{n>=1} w^{*k}(n) n^{-s}  and the summatory functions T_k(x) = sum_{n<=x} w^{*k}(n), k = 2, 3
(Chapter 2, Section 2.9, Proposition prop:divisor-powers and Remark rem:divisor-powers-numerics).
numpy float64 hyperbola-type grouped sums for T_k, X = 10^6; the main terms are obtained as the residues of
x^s zst(s)^k / s at s = 1 and s = 0 from the Laurent series of zst at s = 1 (1/u + gamma*_0 - gamma*_1 u + ...)
and at s = 0 (-1/(12 s) + c_{zst,0} + c_{zst,1} s + ...), raised to the k-th power (mpmath, 30 digits).

Numbers of the text reproduced here (Remark rem:divisor-powers-numerics):
  T_2(x) - x (log x + 2 gamma*_0 - 1)  =  6.5, 7.6, 21.4, 15.8, 94.0        at x = 10^2 .. 10^6,
  T_3(x) - x P(log x)                  =  21.9, 22.4, 208.7, 491.3, 1970     at x = 10^2 .. 10^6,
  Laurent terms at s = 0 for k = 2 (residues of zst^2 x^s/s): 0.138 and 0.186 at x = 10^3 and 10^6.
Usage:  python ch2_prod_powers.py [X]      (default X = 10^6; the table always lists x <= X among 10^2..10^6)
"""
import os
import sys
import time
import numpy as np
from mpmath import mp

sys.stdout.reconfigure(encoding="utf-8")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ch2_prod_lib import w_array, zst_fast

mp.dps = 30
t0 = time.time()
X = int(sys.argv[1]) if len(sys.argv) > 1 else 10 ** 6
w = w_array(X)
Wp = np.concatenate(([0.0], np.cumsum(w)))
g0 = mp.mpf('0.446510774695811106'); g1 = mp.mpf('-0.15008709943155925486')
c0 = mp.mpf('-0.5398928156574044'); c1 = mp.mpf('-0.9287584711587670')
d1 = -mp.mpf(1) / 12


def grouped(fun):
    def total(x):
        tot = 0.0; d = 1
        while d <= x:
            q = x // d; hi = x // q
            tot += (Wp[hi] - Wp[d - 1]) * fun(q)
            d = hi + 1
        return tot
    return total


T2 = grouped(lambda q: Wp[q])


def T3(x):
    tot = 0.0; d = 1
    while d <= x:
        q = x // d; hi = x // q
        tot += (Wp[hi] - Wp[d - 1]) * T2(q)
        d = hi + 1
    return tot


def pow_series(base, k):
    """base: dict exponent(-1,0,1)->coef; k-th power, exponents -k..0."""
    out = {0: mp.mpf(1)}
    for _ in range(k):
        new = {}
        for e1, c in out.items():
            for e2, d in base.items():
                if e1 + e2 <= 1:      # keep exponent 1 in intermediate products; the final pass drops it
                    new[e1 + e2] = new.get(e1 + e2, mp.mpf(0)) + c * d
        out = new
    out.pop(1, None)
    return out


B1 = {-1: mp.mpf(1), 0: g0, 1: -g1}
B0 = {-1: d1, 0: c0, 1: c1}
LC = {(2, 1): pow_series(B1, 2), (3, 1): pow_series(B1, 3), (2, 0): pow_series(B0, 2), (3, 0): pow_series(B0, 3)}
for key in [(2, 1), (3, 1), (2, 0), (3, 0)]:
    print("zst^%d at s=%d:" % key, {i: mp.nstr(v, 12) for i, v in sorted(LC[key].items())}, flush=True)
for u in [mp.mpf('1e-3'), mp.mpf('1e-4'), mp.mpf('1e-5')]:
    v2 = zst_fast(1 + u) ** 2 - sum(c * u ** e for e, c in LC[(2, 1)].items() if e < 0)
    v3 = (zst_fast(1 + u) ** 3 - sum(c * u ** e for e, c in LC[(3, 1)].items() if e < -1)) * u   # coefficient of u^-1
    print("  check at u=%s: c_0(zst^2,1) = %s (closed %s);  c_-1(zst^3,1) = %s (closed %s)" % (
        u, mp.nstr(v2, 12), mp.nstr(LC[(2, 1)][0], 12), mp.nstr(v3, 12), mp.nstr(LC[(3, 1)][-1], 12)), flush=True)


def residues(k, x):
    """sum over s0 = 1, 0 of the residues of x^s/s * zst^k (Laurent coefficients up to u^0)."""
    L = mp.log(x)
    tot = mp.mpf(0)
    for s0 in (1, 0):
        for e, c in LC[(k, s0)].items():
            m = -1 - e                      # Taylor coefficient g_m of x^s/s at s0 is needed
            if s0 == 1:                     # x^s/s = x e^{uL}/(1+u)
                g = x * sum(L ** j / mp.factorial(j) * (-1) ** (m - j) for j in range(m + 1))
            else:                           # x^s/s = e^{uL}/u
                g = L ** (m + 1) / mp.factorial(m + 1)
            tot += c * g
    return tot


def main_terms(k, x):
    L = mp.log(x)
    if k == 2:
        return x * (L + 2 * g0 - 1)
    return x * (L ** 2 / 2 + (3 * g0 - 1) * L + 1 - 3 * g0 + 3 * g0 ** 2 - 3 * g1)


print("\n   x        T_2(x)           T_2 - x(L+2g0-1)   T_2 - res(1,0)   |   T_3(x)            T_3 - xP(L)        T_3 - res(1,0)", flush=True)
for x in [10 ** 2, 10 ** 3, 10 ** 4, 10 ** 5, 10 ** 6]:
    if x > X:
        break
    xm = mp.mpf(x)
    t2 = T2(x); t3 = T3(x)
    r2 = residues(2, xm); r3 = residues(3, xm)
    print("%9d  %16.6f  %14.6f  %14.6f   |  %18.6f  %14.4f  %14.4f" % (
        x, t2, t2 - float(main_terms(2, xm)), t2 - float(r2), t3, t3 - float(main_terms(3, xm)), t3 - float(r3)), flush=True)
print("   s=0 residues (k=2: c_-2 L + c_-1 ; k=3: c_-3 L^2/2 + c_-2 L + c_-1):", flush=True)
for x in [10 ** 3, 10 ** 6]:
    if x > X:
        break
    L = mp.log(x)
    print("   x=%d:  %s   %s" % (x, mp.nstr(LC[(2, 0)][-2] * L + LC[(2, 0)][-1], 10),
                                mp.nstr(LC[(3, 0)][-3] * L ** 2 / 2 + LC[(3, 0)][-2] * L + LC[(3, 0)][-1], 10)), flush=True)
print("time %.1fs" % (time.time() - t0))
# end
