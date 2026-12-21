"""Refinement of the zero search of ch2_star_strip_zeros.py near the closest approach of zst to 0 in the strip
0 < Re s <= 0.0326 (Observation obs:muphi-H):  (a) fine t-scan (step 0.0005) on t in [1.2, 2.1] for the four lines
sigma = 0.005, 0.01, 0.02, 0.0325;  (b) sigma-scans (step 0.0005) on (0, 0.06] at fixed t in {1.45, 1.58, 1.62, 1.65};
(c) coarse two-dimensional grid sigma in {0.01, ..., 0.06} x t in [0, 10] (step 0.02).  Same evaluator as
ch2_star_strip_zeros.py (one-step split of ch2_zst_common.py, zeta by mp.zeta, 30 digits).

Quoted in the monograph:  min |zst(sigma+it)| = 0.3333, 0.3349, 0.3380, 0.3419 attained at t = 1.579, 1.593, 1.619, 1.651
on the four lines;  sigma-scans: minima 0.3323, 0.3318, 0.3319, 0.3321 at sigma = 0.0005;  coarse 2D grid: global
minimum 0.3349 at (sigma, t) = (0.01, 1.60).

Usage:  python ch2_star_strip_refine.py     (full run, about 3 minutes).  Runtime is dominated by (c).
"""
import sys, os, time
import numpy as np
import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import ch2_zst_common as zc

mp.mp.dps = 30
mpc = mp.mpc
out = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); out.append(s)

def zst_line(sigma, ts, chunk=64):
    Z = np.empty(len(ts), complex); Rv = np.empty(len(ts), complex)
    for i in range(0, len(ts), chunk):
        tt = ts[i:i + chunk]
        Rv[i:i + chunk] = zc.R_one_step_vec(sigma, tt)
        Z[i:i + chunk] = [complex(mp.zeta(mpc(sigma) + 1j * float(t))) for t in tt]
    return Z, Rv, Z + Rv

t0 = time.time()
P("--- fine t-scan (step 0.0005) on t in [1.2, 2.1] ---")
for sigma in (0.005, 0.01, 0.02, 0.0325):
    ts = np.arange(1.2, 2.1001, 0.0005)
    Z, Rv, F = zst_line(sigma, ts); a = np.abs(F); i = int(np.argmin(a))
    P("sigma=%.4f: min|zst|=%.6f at t=%.4f  (zst=%.5f%+.5fi) ; Re-sign changes %d, Im-sign changes %d" % (
        sigma, a[i], ts[i], F[i].real, F[i].imag, int((np.diff(np.sign(F.real)) != 0).sum()), int((np.diff(np.sign(F.imag)) != 0).sum())))
P("--- sigma-scan (step 0.0005) for fixed t ---")
for t in (1.45, 1.58, 1.62, 1.65):
    sig = np.arange(0.0005, 0.0601, 0.0005)
    vals = []
    for s in sig:
        s = mpc(float(s), t)
        vals.append(complex(mp.zeta(s) + zc.R_one_step(s)))
    vals = np.array(vals); a = np.abs(vals); i = int(np.argmin(a))
    P("t=%.2f: min|zst| over sigma in (0,0.06] = %.6f at sigma=%.4f ; |zst(0.0325)|=%.6f ; Re-sign changes %d, Im-sign changes %d" % (
        t, a[i], sig[i], a[int(np.argmin(np.abs(sig - 0.0325)))], int((np.diff(np.sign(vals.real)) != 0).sum()), int((np.diff(np.sign(vals.imag)) != 0).sum())))
P("--- 2D coarse grid sigma in {0,0.01,...,0.06} x t in [0,10] step 0.02: global min ---")
best = (9, None)
for s in np.arange(0.0, 0.0601, 0.01):
    if s == 0:
        continue
    ts = np.arange(0, 10.0001, 0.02)
    Z, Rv, F = zst_line(float(s), ts); a = np.abs(F); i = int(np.argmin(a))
    P("sigma=%.2f: min|zst|=%.6f at t=%.3f" % (s, a[i], ts[i]))
    if a[i] < best[0]:
        best = (a[i], (s, ts[i]))
P("global min on coarse 2D grid: %.6f at %s" % best)
P("total %.0f s" % (time.time() - t0))
# end
