"""Section 2.10, Remark rem:growth-numerics: second moment on the critical line at
T = 100, 200, 400, 800 (trapezoidal rule, step 0.1), i.e. the table of the remark.

Reports  A(T) = (int_0^T |zst|^2 - T log(T/2pi)) / T  against the candidates
    2 gamma - 1 = 0.1544313...            (classical constant for zeta)
    2 gamma*_0 - 1 + S_2 = -0.0995744...  (constant of Prop. prop:growth-lindelof-moments(iii))
and the pieces  C(T) = int 2 Re(zeta conj R)  ->  2 R(1) T,   Q(T) = int |R|^2 -> S_2 T.
Quoted numbers: the 4 x 4 table (A_zeta, A_zst, C/T, Q/T at T = 100, 200, 400, 800), the limits
0.15443, -0.09957, -0.26141 (2 R(1)), 0.007404 (S_2), the errors C(T)/T - 2R(1) = 0.0263, 0.0125,
0.0080, 0.0047 and their ratios (between 1.5 and 2.1 per doubling), sup_{0<=t<=800}|R| = 0.210731.
R via the one-step split, zeta by mpmath at 15-digit precision.
Usage:  python ch2_meansquare_largeT.py [TMAX]     (default 800; the table lists T = TMAX/8, ..., TMAX)
"""
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ch2_zst_common import *   # noqa: F401,F403
import numpy as np

if __name__ == "__main__":
    mp.mp.dps = 15
    gam = float(mp.euler)
    R1 = float(mp.re(R_ladder(mp.mpf(1))))
    nn = np.arange(1, N_MAX + 1, dtype=float)
    S2 = float(np.sum(W1_MINUS ** 2 / nn))                       # sum (w_n-1)^2/n, tail <= 1/(288 N^2)
    cZ = 2 * gam - 1
    cS = 2 * gam - 1 + 2 * R1 + S2
    print(f"gamma = {gam:.16f}  R(1) = {R1:.16f}  S_2 = {S2:.12f}")
    print(f"identity check: 2 gamma*_0 - 1 = 2(gamma + R(1)) - 1 = {2*(gam+R1)-1:.16f};  (2 gamma - 1) + 2 R(1) = {cZ + 2*R1:.16f};  diff = {abs(2*(gam+R1)-1-(cZ+2*R1)):.1e}")
    print(f"candidates: 2 gamma - 1 = {cZ:.12f};  2 gamma*_0 - 1 + S_2 = (2 gamma - 1) + 2 R(1) + S_2 = {cS:.12f};  2 R(1) + S_2 = {2*R1+S2:.12f}")

    h = 0.1
    Tmax = float(sys.argv[1]) if len(sys.argv) > 1 else 800.0
    ts = np.arange(0.0, Tmax + h / 2, h)
    t0 = time.time()
    Rv = R_one_step_vec(mp.mpf('0.5'), ts)
    print(f"R computed on {len(ts)} points ({time.time()-t0:.0f}s)")
    zv = np.array([complex(mp.zeta(mp.mpc('0.5') + 1j * float(t))) for t in ts])
    print(f"zeta computed ({time.time()-t0:.0f}s)")
    zsv = zv + Rv
    f2, f2s = np.abs(zv) ** 2, np.abs(zsv) ** 2
    fc = 2 * np.real(zv * np.conj(Rv)); fq = np.abs(Rv) ** 2

    def cumtrap(f):
        c = np.cumsum(f)
        return h * (c - 0.5 * f - 0.5 * f[0])

    I2, I2s, C, Q = cumtrap(f2), cumtrap(f2s), cumtrap(fc), cumtrap(fq)
    print(f"sup|R| on [0,{Tmax:g}]: {float(np.max(np.abs(Rv))):.6f};  min|R|: {float(np.min(np.abs(Rv))):.6f}")
    print(f"{'T':>5} {'(I_zeta-Tlog)/T':>17} {'I_zeta':>11} {'E(T)':>9} {'(I_zst-Tlog)/T':>16} {'D/T':>10} {'C/T':>10} {'Q/T':>9} {'D/T-cS':>9}")
    errs = []
    for T in (Tmax / 8, Tmax / 4, Tmax / 2, Tmax):
        k = int(round(T / h))
        main0 = T * np.log(T / (2 * np.pi))
        main = main0 + cZ * T
        Az, As = (I2[k] - main0) / T, (I2s[k] - main0) / T
        D = I2s[k] - I2[k]
        errs.append(C[k] / T - 2 * R1)
        print(f"{T:5.0f} {Az:17.6f} {float(I2[k]):11.4f} {float(I2[k]-main):+9.4f} {As:16.6f} {D/T:+10.6f} {C[k]/T:+10.6f} {Q[k]/T:9.6f} {D/T-cS:+9.6f}")
    print("errors C(T)/T - 2R(1):", " ".join(f"{e:+.4f}" for e in errs), "; ratios (consecutive):", " ".join(f"{errs[i]/errs[i+1]:.2f}" for i in range(len(errs) - 1)))
    print(f"\nincrements on dyadic blocks [T/2,T]  (model: int |zeta|^2 ~ int (log(t/2pi) + 1) dt + (2 gamma - 1) T):")
    for T in (Tmax / 4, Tmax / 2, Tmax):
        a, b = int(round(T / 2 / h)), int(round(T / h))
        dD = I2s[b] - I2s[a] - (I2[b] - I2[a])
        fa, fb = T / 2, T
        intlog = fb * np.log(fb / (2 * np.pi)) - fa * np.log(fa / (2 * np.pi))   # int_a^b (log(t/2pi) + 1) dt
        print(f"[{fa:g},{fb:g}]: D/T = {dD/(T/2):+.6f};  C/T = {(C[b]-C[a])/(T/2):+.6f} (2R(1) = {2*R1:+.6f});  Q/T = {(Q[b]-Q[a])/(T/2):.6f} (S_2 = {S2:.6f});  (I_zeta - int (log(t/2pi)+1) dt)/(T/2) = {(I2[b]-I2[a]-intlog)/(T/2):+.6f} (2 gamma - 1 = {cZ:+.6f})")
    print(f"({time.time()-t0:.0f}s)")
