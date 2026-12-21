"""The star divisor problem (Chapter 2, Section 2.9): S(x) = sum_{n<=x} sigma_*(n) and its remainders.
numpy float64 grid computation with closed-form main terms whose constants are validated numerically
against Laurent coefficients of zeta(s) zst(s) (mpmath, 40 digits, zst through the J = 8 ladder of ch2_prod_lib).

Computed on a grid of x (step 10^3 for X <= 10^6, else 10^4):
  Delta_*(x) = S(x) - [x log x + c* x + (log x)/24 + A + x^{-1}/3456 - c_{-3} x^{-3}],
              c* = gamma + gamma*_0 - 1,  A = zeta(0) c_{zst,0} - zeta'(0)/12,  c_{-3} = residue at s = -3 / 3,
  Delta(x)   = sum_{n<=x} d(n) - [x log x + (2 gamma - 1) x + 1/4 - x^{-1}/144]      (classical),
  Riesz means k = 1, 2 of sigma_* and of d(n), compared with the main terms of Theorem thm:divisor-star(ii),(iii).

Numbers of the text reproduced here:
  Theorem thm:divisor-star:  b = 1.0237264396..., c* = 0.0237264396..., A = 0.3465246189...
      ("Validation of closed main terms against numerical residues": Laurent residues minus the closed
      main terms at s = 1, 0 are printed for k = 0, 1, 2; the s = -1, -2, -3 residues are the
      x^{-1} log x and smaller corrections absorbed by the error terms).
  Remark rem:divisor-delta: decade table (max|Delta_*| = 22.9, 56.3, 126.7 against 23.0, 56.5, 126.9 for
      max|Delta|; correlation coefficient; medians -0.107, -0.110, -0.110 of Delta_* - Delta;
      max|Delta_*| x^{-1/4} = 2.35, 3.43, 4.22) and the last sample row (x = 10^6: Delta_* = 91.73,
      Delta = 91.86, Delta_* - Delta = -0.128).
  Proposition prop:divisor-ladder: residue -1/3456 at s = -1, residue -1.9123e-6 at s = -3, value -8.1642e-5 at s = -2.
Usage:  python ch2_prod_divisor.py [X]      (default X = 10^6)
"""
import os
import sys
import time
import numpy as np
from mpmath import mp

sys.stdout.reconfigure(encoding="utf-8")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ch2_prod_lib import w_array, dcoef, series_coeffs, zst_fast

mp.dps = 40
t0 = time.time()
X = int(sys.argv[1]) if len(sys.argv) > 1 else 10 ** 6
w = w_array(X)
dj = [mp.mpf(v) for v in dcoef(6)]
gam = mp.euler; g0 = mp.mpf('0.446510774695811106'); c0 = mp.mpf('-0.5398928156574044')
b = gam + g0; cstar = b - 1
A = -mp.zeta(0, derivative=1) / 12 + mp.zeta(0) * c0
print("X =", X, " c* = %s  A = %s  b = %s" % (mp.nstr(cstar, 20), mp.nstr(A, 20), mp.nstr(b, 20)))

# ---------- numerical residues from Laurent coefficients, to validate the closed forms ----------
def Fk(k, s):
    return 1 / s if k == 0 else mp.factorial(k) / mp.fprod([s + j for j in range(k + 1)])

ZZ = {}
for s0, p in [(1, 2), (0, 1), (-1, 1), (-2, 0), (-3, 1)]:
    ser = series_coeffs(lambda s: mp.zeta(s) * zst_fast(s), s0, p, 4)
    ZZ[s0] = (p, {i: ser[i] for i in range(-p, 1)})
print("Laurent zeta*zst:", {k: (p, {i: mp.nstr(v, 12) for i, v in d.items()}) for k, (p, d) in ZZ.items()})
Z2 = {}
for s0, p in [(1, 2), (0, 0), (-1, 0), (-2, 0), (-3, 0)]:
    ser = series_coeffs(lambda s: mp.zeta(s) ** 2, s0, p, 4)
    Z2[s0] = (p, {i: ser[i] for i in range(-p, 1)})

def res_numerical(L, x, k, s0list):
    # residue of x^s F_k(s) Fun(s) at s0 = sum_i c_i [u^{-1-i}](x^s F_k),  u = s - s0,  c_i = Laurent coefficients of Fun
    # (pole order p); x^s F_k(s) has a simple pole exactly at s0 = 0, -1, ..., -k (poles of F_k), so q = 1 there;
    # series_coeffs(., s0, q, M) returns g[j] = [u^j](x^s F_k) for j = -q .. M-1-q
    tot = mp.mpf(0)
    for s0 in s0list:
        p, c = L[s0]
        q = 1 if (0 <= -s0 <= k) else 0
        g = series_coeffs(lambda s: x ** s * Fk(k, s), s0, q, p + 2)
        for i, ci in c.items():
            tot += ci * g.get(-1 - i, mp.mpf(0))         # g[j] = [u^j] Fun, so [u^{-1-i}] Fun = g[-1-i] (0 if regular)
    return tot

kappa_m1 = ZZ[-1][1][0]          # finite part of zeta*zst at s=-1
print("finite part at -1: kappa =", mp.nstr(kappa_m1, 15), " residue r =", mp.nstr(ZZ[-1][1][-1], 15))

def main_closed(k, x, star=True):
    """residues at s=1,0,-1 (and -3 for k=0) of x^s F_k(s) Fun(s)."""
    L = mp.log(x)
    if star:
        if k == 0:
            return x * L + cstar * x + L / 24 + A + x ** (-1) / 3456 + x ** (-3) * (-ZZ[-3][1][-1] / 3)
        r = ZZ[-1][1][-1]
        # residues at s = 1, 0 and s = -1 (double pole: residue -k x^{-1} (r (L + 1 - H_{k-1}) + kappa))
        return x / (k + 1) * (L + b - sum(mp.mpf(1) / j for j in range(1, k + 2))) \
            + L / 24 + A - sum(mp.mpf(1) / j for j in range(1, k + 1)) / 24 \
            - k * x ** (-1) * (r * (L + 1 - sum(mp.mpf(1) / j for j in range(1, k))) + kappa_m1)
    if k == 0:
        return x * L + (2 * gam - 1) * x + mp.mpf(1) / 4 - x ** (-1) / 144
    return x / (k + 1) * (L + 2 * gam - sum(mp.mpf(1) / j for j in range(1, k + 2))) + mp.mpf(1) / 4 - k * x ** (-1) / 144

# ---------- grid ----------
if X <= 10 ** 6:
    xs = list(range(10 ** 3, X + 1, 10 ** 3))
else:
    xs = list(range(10 ** 4, X + 1, 10 ** 4))
rows = []
for x in xs:
    d = np.arange(1, x + 1, dtype=np.int64); df = d.astype(np.float64); K = (x // d).astype(np.float64)
    S_cl = float(np.sum(K)); S = float(np.dot(w[:x], K))
    K1 = K - df * K * (K + 1) / (2 * x)
    K2 = K - df * K * (K + 1) / x + df * df * K * (K + 1) * (2 * K + 1) / (6 * x * x)
    R1s, R1c = float(np.dot(w[:x], K1)), float(np.sum(K1))
    R2s, R2c = float(np.dot(w[:x], K2)), float(np.sum(K2))
    xm = mp.mpf(x)
    D0 = S - float(main_closed(0, xm)); D0c = S_cl - float(main_closed(0, xm, False))
    E1 = R1s - float(main_closed(1, xm)); E1c = R1c - float(main_closed(1, xm, False))
    E2 = R2s - float(main_closed(2, xm)); E2c = R2c - float(main_closed(2, xm, False))
    rows.append((x, D0, D0c, E1, E1c, E2, E2c, S - S_cl))
rows = np.array(rows)
print("grid points:", len(rows), " time %.1fs" % (time.time() - t0))

# ---------- numerical residues for a few x, to validate closed main terms ----------
print("\nValidation of closed main terms against numerical residues (x=1e5):")
x = mp.mpf(10 ** 5)
for k in (0, 1, 2):
    rn = res_numerical(ZZ, x, k, [1, 0, -1, -2, -3]); rc = res_numerical(Z2, x, k, [1, 0, -1, -2, -3])
    print("  k=%d: star residues(s=1,0,-1,-2,-3) - closed main (s=1,0 only) = %s ;  classical = %s" % (
        k, mp.nstr(rn - main_closed(k, x), 8), mp.nstr(rc - main_closed(k, x, False), 8)))

# ---------- statistics per decade ----------
print("\n decade        max|Delta_*|  max|Delta_cl|  max|D_*|/x^.25  max|D_*|/x^.33  max|D_*|/x^.5   corr(D_*,D_cl)  best const (D_*-D_cl)  mean(D_*-D_cl)  max|E1|  max|E2|  max|E1|/(x^-1 logx)  max|E2|/(x^-1 logx)  max|E1cl| max|E2cl|")
for lo in [10 ** 3, 10 ** 4, 10 ** 5, 10 ** 6, 10 ** 7]:
    hi = lo * 10
    if hi > X * 10:
        break
    sel = (rows[:, 0] >= lo) & (rows[:, 0] < hi)
    if sel.sum() < 2:
        continue
    r = rows[sel]
    x = r[:, 0]; D0 = r[:, 1]; D0c = r[:, 2]
    corr = np.corrcoef(D0, D0c)[0, 1]
    print("%8d  %12.5f  %12.5f  %12.5f  %12.5f  %12.5f  %14.6f  %14.6f  %14.6f  %10.2e  %10.2e  %12.4f  %12.4f  %10.2e  %10.2e" % (
        lo, np.max(np.abs(D0)), np.max(np.abs(D0c)), np.max(np.abs(D0) / x ** 0.25), np.max(np.abs(D0) / x ** 0.3333), np.max(np.abs(D0) / x ** 0.5),
        corr, np.median(D0 - D0c), np.mean(D0 - D0c), np.max(np.abs(r[:, 3])), np.max(np.abs(r[:, 5])),
        np.max(np.abs(r[:, 3]) * x / np.log(x)), np.max(np.abs(r[:, 5]) * x / np.log(x)), np.max(np.abs(r[:, 4])), np.max(np.abs(r[:, 6]))))
print("\nSample rows: x, Delta_*, Delta_cl, diff, E1, E1cl, E2, E2cl, C(x)=S-D")
for i in list(range(0, len(rows), max(1, len(rows) // 25))) + [len(rows) - 1]:
    r = rows[i]
    print("%9d  %10.5f %10.5f  %10.5f  %10.3e %10.3e  %10.3e %10.3e  %14.4f" % (r[0], r[1], r[2], r[1] - r[2], r[3], r[4], r[5], r[6], r[7]))
print("time %.1fs" % (time.time() - t0))
# end
