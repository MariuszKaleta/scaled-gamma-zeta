"""Section 2.10, Remark rem:growth-numerics (last part of the first paragraph) and
Proposition prop:growth-lindelof-moments(ii): uniform bound of the defect R.

On the grid t in [50, 200] (step 0.05) the script computes max |zst(sigma+it)|, |zeta| and |R|
at sigma = 1/4, 1/2, 3/4 and compares max|R| with the sharp uniform bound
    sup_t |R(sigma+it)| = -R(sigma) = sum_n (1-w_n)/n^sigma
and with the bound  sum_n n^{-sigma}|w_n-1| <= zeta(sigma+1)/12  (uses |w_n-1| <= 1/(12n)).
Quoted numbers:  max|R| = 0.1906, 0.1571, 0.1352 ;  -R(sigma) = 0.3755..., 0.2107..., 0.1569... ;
zeta(sigma+1)/12 = 0.3829..., 0.2177..., 0.1635... ;  zeta(3/2)/12 = 0.217697945724...
(the last is also the tolerance delta_K of Remark rem:growth-universality).
R is evaluated through the one-step split (one zeta evaluation per point; rigorous truncation
tail N^{-sigma-1}/(96(sigma+1)) <= 5e-9, since e_1(n) = O(n^{-2})), zeta by mpmath at 20-digit precision.
Usage:  python ch2_lindelof_grid.py [TMAX]     (default 200; TMIN is fixed at 50)
"""
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ch2_zst_common import *   # noqa: F401,F403  (mp, np, R_one_step_vec, R_ladder, ... are provided)
import numpy as np

if __name__ == "__main__":
    mp.mp.dps = 20
    h = 0.05
    TMIN, TMAX = 50.0, float(sys.argv[1]) if len(sys.argv) > 1 else 200.0
    ts = np.arange(TMIN, TMAX + h / 2, h)
    print(f"grid: {len(ts)} points, step {h}, t in [{TMIN:g},{TMAX:g}]")
    for sigma in (mp.mpf('0.25'), mp.mpf('0.5'), mp.mpf('0.75')):
        t0 = time.time()
        Rv = R_one_step_vec(sigma, ts)
        zv = np.array([complex(mp.zeta(mp.mpc(sigma) + 1j * float(t))) for t in ts])
        zsv = zv + Rv
        az, azs, ar = np.abs(zv), np.abs(zsv), np.abs(Rv)
        mz, mzs, mR = float(az.max()), float(azs.max()), float(ar.max())
        tz, tzs, tR = float(ts[az.argmax()]), float(ts[azs.argmax()]), float(ts[ar.argmax()])
        bound = mp.zeta(sigma + 1) / 12
        exact_sup = -R_ladder(sigma)   # sharp uniform bound sup_t |R(sigma+it)| = sum n^{-sigma}(1-w_n)
        print(f"sigma={float(sigma):.2f}: max|zeta|={mz:.6f} (t={tz:.2f})  max|zst|={mzs:.6f} (t={tzs:.2f})  max|R|={mR:.9f} (t={tR:.2f})  mean|R|={float(ar.mean()):.6f}  min|R|={float(ar.min()):.6f}")
        print(f"           bound zeta(sigma+1)/12 = {mp.nstr(bound, 12)} ; sharp sup_|R| = -R(sigma) = {mp.nstr(mp.re(exact_sup), 15)} ; ratio max|R|/bound = {float(mR/bound):.4f} ; one-step tail bound {R_one_tail_bound(sigma):.1e}  ({time.time()-t0:.0f}s)")
    print("zeta(3/2)/12 =", mp.nstr(mp.zeta(mp.mpf('1.5')) / 12, 15))
    print("-R(1) = sum (1-w_n)/n =", mp.nstr(-mp.re(R_ladder(mp.mpf(1))), 20))
    nn = np.arange(1, N_MAX + 1, dtype=float)
    S2 = float(np.sum(W1_MINUS ** 2 / nn))            # n = 1 included: r_1 = w_1 - 1 != 0
    print(f"S_2 = sum (1-w_n)^2/n = {S2:.12f}  (tail <= {1.0 / (288 * N_MAX ** 2):.1e})")
