"""Shared helpers for the numerics of Section 2.9 "The star divisor problem and the product
zeta(s) zst(s)" (Chapter 2): the scripts ch2_prod_laurent.py, ch2_prod_series.py,
ch2_prod_divisor.py, ch2_prod_powers.py, ch2_prod_heat_kernel.py and ch2_prod_mellin.py
import this module.

Contents (numpy + mpmath; sympy only for the exact inverse-Stirling coefficients):
  dcoef(J)         exact rational inverse-Stirling coefficients d_0..d_J (sympy series reversion),
                   so that  w(n) = 1/Gamma*(n) = sum_{j<=J} d_j n^{-j} + e_J(n),  e_J(n) = O(n^{-J-1});
  w_array(N)       float64 array w(1..N);
  w_mp(n)          w(n) at the current mpmath precision;
  zst(s), zst_J(s, dj)
                   zst(s) through the finite-J ladder  zst(s) = sum_j d_j zeta(s+j) + sum_k e_J(k) k^{-s},
                   the tail summed by mpmath's nsum (slow, "exact");
  series_coeffs(Fun, s0, q, M)
                   Laurent coefficients of Fun at s0 (pole of order q) from the symmetric sample
                   points s0 +- k h (never s0 itself);
  zst_fast(s)      zst(s) through the J = 8 ladder, the tail summed in float64 from a precomputed
                   list e_J(k), k <= K = 20000 (relative accuracy ~1e-16; used for the many
                   evaluations needed by series_coeffs);
  div_sums(N)      integer arrays sigma_{-j}(n), j = 0..4, n <= N.
Working precision: the scripts set mp.dps themselves (25 to 50 digits); the float64 parts
limit the accuracy of zst_fast to about 15 significant digits.
"""
import os
import sys
import time
import math
import numpy as np
from scipy.special import gammaln
from mpmath import mp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

# star-Stieltjes constant gamma*_0 and the coefficients c_{zst,0}, c_{zst,1} of zst at s = 0
# (Theorem thm:stieltjes-star, Corollary cor:c1); used as input by several scripts
G0S = '0.446510774695811106'       # gamma*_0
C0 = '-0.5398928156574044'         # c_{zst,0}
C1 = '-0.9287584711587670'        # c_{zst,1}


def dcoef(J):
    """exact inverse-Stirling coefficients d_0..d_J via sympy series reversion."""
    import sympy as sp
    n = sp.symbols('n')
    J = int(J)
    # log G*(n) = sum_{k>=1} B_{2k}/(2k(2k-1)) n^{1-2k}; 1/G* = exp(-that)
    K = J + 2
    ser = sum(sp.bernoulli(2 * k) / (2 * k * (2 * k - 1)) * n ** (1 - 2 * k) for k in range(1, K + 2))
    x = sp.symbols('x')
    ex = sp.series(sp.exp(-ser.subs(n, 1 / x)), x, 0, J + 1).removeO()
    return [sp.nsimplify(ex.coeff(x, j)) for j in range(J + 1)]


def w_float(n):
    return math.exp(0.5 * math.log(2 * math.pi) + (n - 0.5) * math.log(n) - n - math.lgamma(n))


def w_array(N):
    n = np.arange(1, N + 1, dtype=np.float64)
    return np.exp(0.5 * math.log(2 * math.pi) + (n - 0.5) * np.log(n) - n - gammaln(n))


def w_mp(n):
    return mp.sqrt(2 * mp.pi) * n ** (n - mp.mpf(1) / 2) * mp.exp(-n) / mp.gamma(n)


def zst(s, J=4):
    """finite-J ladder, J=4, tail by mpmath nsum."""
    s = mp.mpf(s)
    dj = [mp.mpf(1), -mp.mpf(1) / 12, mp.mpf(1) / 288, mp.mpf(139) / 51840, mp.mpf(-571) / 2488320]
    tail = mp.nsum(lambda k: mp.power(k, -s) * (w_mp(int(k)) - sum(dj[j] * mp.power(k, -j) for j in range(J + 1))), [1, mp.inf])
    return sum(dj[j] * mp.zeta(s + j) for j in range(J + 1)) + tail


def zst_J(s, dj):
    """finite-J ladder with given exact (mpf) coefficients dj[0..J]; tail by mpmath nsum."""
    s = mp.mpf(s)
    J = len(dj) - 1
    tail = mp.nsum(lambda k: mp.power(k, -s) * (w_mp(int(k)) - sum(dj[j] * mp.power(k, -j) for j in range(J + 1))), [1, mp.inf])
    return sum(dj[j] * mp.zeta(s + j) for j in range(J + 1)) + tail


def div_sums(N):
    """sigma_{-j}(n) for n<=N, j=0..4 (integer arrays, index 0 unused)."""
    out = [np.zeros(N + 1, dtype=np.int64) for _ in range(5)]
    for d in range(1, N + 1):
        p = 1
        for j in range(5):
            out[j][d::d] += p
            p *= d
    return out


def series_coeffs(Fun, s0, q, M, h=None, dps=None):
    """Coefficients g[j], j=-q..M-1-q, of the Laurent series Fun(s) = sum_j g[j] (s-s0)^j around s0,
    where Fun has a pole of order q at s0 (q may be 0).  Uses only the 2*(q+M) points s0 +- k*h
    (never s0 itself), dps raised, symmetric Vandermonde systems for the even and odd coefficients of H=(s-s0)^q Fun.
    Returns dict j -> g[j] for j in -q .. M-1-q."""
    old = mp.dps
    mp.dps = dps or 70
    try:
        h = mp.mpf(10) ** (-(mp.dps // 4)) if h is None else mp.mpf(h)
        K = q + M
        H = lambda s: (s - s0) ** q * Fun(s)
        S = [(H(s0 + k * h) + H(s0 - k * h)) / 2 for k in range(1, K + 1)]
        D = [(H(s0 + k * h) - H(s0 - k * h)) / 2 for k in range(1, K + 1)]
        ne = (K + 1) // 2; no = K // 2
        Aeven = mp.matrix([[mp.mpf(k) ** (2 * m) for m in range(ne)] for k in range(1, ne + 1)])
        Aodd = mp.matrix([[mp.mpf(k) ** (2 * m + 1) for m in range(no)] for k in range(1, no + 1)])
        ce = mp.lu_solve(Aeven, mp.matrix(S[:ne]))
        co = mp.lu_solve(Aodd, mp.matrix(D[:no]))
        a = []
        for m in range(K):
            if m % 2 == 0:
                a.append(ce[m // 2] / h ** m)
            else:
                a.append(co[(m - 1) // 2] / h ** m)
        return {m - q: a[m] for m in range(K)}
    finally:
        mp.dps = old


# ---------------- fast zst(s): J = 8 ladder with a precomputed float64 tail list ----------------
J = 8
K = 20000
DPS_TAIL = 50          # working precision for the list e_J(k)
_eJ = None


def eJ_list():
    """(dj, e_J(1..K) as float64 array, k = 1..K); built once, at precision DPS_TAIL."""
    global _eJ
    if _eJ is None:
        t0 = time.time()
        old = mp.dps
        mp.dps = DPS_TAIL
        try:
            dj = [mp.mpf(v) for v in dcoef(J)]
            lst = []
            for k in range(1, K + 1):
                km = mp.mpf(k)
                e = w_mp(k) - sum(dj[j] * km ** (-j) for j in range(J + 1))
                lst.append(e)
        finally:
            mp.dps = old
        _eJ = (dj, np.array([float(v) for v in lst]), np.arange(1, K + 1, dtype=np.float64))
        print("  [eJ list built in %.1fs]" % (time.time() - t0))
    return _eJ


def zst_fast(s):
    dj, lst, kk = eJ_list()
    s = mp.mpf(s)
    tot = sum(dj[j] * mp.zeta(s + j) for j in range(J + 1))
    # tail in float64: terms e_J(k) k^{-s} are all tiny (e_J = O(k^-9)), no cancellation
    return tot + mp.mpf(float(np.dot(lst, kk ** (-float(s)))))
