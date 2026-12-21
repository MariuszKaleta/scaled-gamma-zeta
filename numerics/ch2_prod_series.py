"""Dirichlet series of the product  zeta(s) zst(s) = sum_{n>=1} sigma_*(n) n^{-s},  sigma_*(n) = sum_{d|n} w(d),
w(n) = 1/Gamma*(n)  (Chapter 2, Section 2.9, eq:divisor-product).  numpy float64, N = 10^7.

sigma_*(n) = sum_{j<=4} d_j sigma_{-j}(n) + sum_{d|n} e_4(d)  with the inverse-Stirling coefficients d_j and
e_4(d) = w(d) - sum_{j<=4} d_j d^{-j}; the identity between the sieve value of sigma_*(n) and this ladder is
checked for n <= 10^6.  The partial sum sum_{n<=N} sigma_*(n) n^{-s} (computed by swapping the summation,
sum_d w(d) d^{-s} H^{(s)}_{N/d}) is completed by the tails of the ladder, sum_{n>N} sigma_{-j}(n) n^{-s} =
zeta(s) zeta(s+j) - partial sum, and by the e_4-tail with a rigorous bound; the result is compared with
zeta(s) zst(s) computed with mpmath (J = 4 ladder, nsum tail, 40 digits).

Numbers of the text reproduced here:  zeta(3/2) zst(3/2) = 6.5482539129...  (Proposition prop:divisor-ladder).
Usage:  python ch2_prod_series.py [N]      (default N = 10^7)
"""
import math
import os
import time
import sys
import numpy as np
from mpmath import mp

sys.stdout.reconfigure(encoding="utf-8")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ch2_prod_lib import w_array, zst

mp.dps = 40
N = int(sys.argv[1]) if len(sys.argv) > 1 else 10 ** 7
M = min(10 ** 6, N)          # sieve check of the coefficient identity
t0 = time.time()
w = w_array(N)
n = np.arange(1, N + 1, dtype=np.float64)
dj = [1.0, -1 / 12, 1 / 288, 139 / 51840, -571 / 2488320]
e4 = w - sum(dj[j] * n ** (-j) for j in range(5))
print("N = %d" % N)
print("w built %.1fs; e4(1..5) =" % (time.time() - t0), e4[:5], " N*e4(N)=", N * e4[-1], " N^5 e4(N):", e4[-1] * N ** 5)

# ---- coefficient identity for n <= M (sieve) ----
sig = np.zeros(M + 1); E = np.zeros(M + 1)
sigj = [np.zeros(M + 1) for _ in range(5)]
for d in range(1, M + 1):
    sig[d::d] += w[d - 1]
    E[d::d] += e4[d - 1]
    p = 1.0
    for j in range(5):
        sigj[j][d::d] += p
        p /= d
rhs = sum(dj[j] * sigj[j][1:] for j in range(5)) + E[1:]
print("coefficient identity max|sigma_* - ladder| (n<=%d):" % M, np.max(np.abs(sig[1:] - rhs)), " max|sigma_*| :", sig[1:].max())

# ---- Dirichlet series ----
q = N // np.arange(1, N + 1, dtype=np.int64)
for s in [3.0, 2.0, 1.5]:
    hs = np.concatenate(([0.0], np.cumsum(n ** (-s))))
    part = float(np.dot(w * n ** (-s), hs[q]))          # sum_{n<=N} sigma_*(n) n^{-s} = sum_d w(d) d^{-s} H^{(s)}_{N/d}
    tail_main = 0.0
    for j in range(5):
        pj = float(np.dot(n ** (-j - s), hs[q]))
        tail_main += dj[j] * float(mp.zeta(s) * mp.zeta(s + j) - pj)   # sum_{n>N} sigma_{-j}(n) n^{-s} = zeta(s)zeta(s+j) - partial
    # E-tail: sum_d e4(d) * T(N/d), T(y)=sum_{m>y} m^{-s}
    Mst = q + 1                                             # first m
    T = np.zeros(N)
    mm = Mst.astype(np.float64)
    for k in range(40):
        T += (mm + k) ** (-s)
    T += (mm + 40) ** (1 - s) / (s - 1)                    # EM (bound ~ approx; relative error <= (s-1)/(mm+40))
    tailE = float(np.dot(e4 * n ** (-s), T))
    absT = (q + 1) ** (1 - s) / (s - 1) + (q + 1) ** (-s)   # rigorous: sum_{m>=M} m^-s <= M^{1-s}/(s-1) + M^{-s}, M = q+1
    bndE = float(np.dot(np.abs(e4 * n ** (-s)), absT))
    val = mp.mpf(part) + tail_main + tailE
    exact = mp.zeta(s) * zst(s)
    print("s=%g  series=%.20f\n      zeta*zst=%.20f\n      diff=%.3e   |E-tail|=%.3e (rigorous bound %.3e)  part=%.12f" % (
        s, float(val), float(exact), float(val - exact), tailE, bndE, part))
print("time %.1fs" % (time.time() - t0))
# end
