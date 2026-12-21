"""Section 2.10, Remark rem:growth-numerics (second paragraph): the left half-plane.
R(s) is continued by the ladder  R(s) = sum_{1<=j<=J} d_j zeta(s+j) + sum_n n^{-s} e_J(n),
e_J(n) = w(n) - 1 - sum_{j<=J} d_j n^{-j} = O(n^{-J-1})  (absolutely convergent for Re s > -J-1).
Checks, for sigma in {-1/4,-1/2,-3/4,-1,-3/2,-5/2,-7/2} and t in {50,100,200,400}:
  (i)  identity  zst(s) - chi(s) zst(1-s) = R(s) - chi(s) R(1-s)   (zst(1-s), R(1-s) by absolutely convergent series)
  (ii) growth  |zst(sigma+it)| / (t/2pi)^(1/2-sigma)  -> ~ |zeta(1-sigma-it)|  (bounded, in [0, zeta(1-sigma)])
       |R(sigma+it)| / t^{-sigma/2} (for -1<sigma<0)  resp. / t^{-sigma-1/2} (sigma<-1)  -> bounded
       |D_FE(sigma+it)| / (t/2pi)^(1/2-sigma)  -> ~ |R(1-s)| (so D_FE is NOT bounded on the line)
Quoted numbers (sigma = -1/4, t in {50,100,200,400}):  |D_FE| (t/2pi)^{sigma-1/2} in [0.06, 0.10] (close to |R(1-sigma-it)|),
  |R(sigma+it)| t^{sigma/2} <= 0.16,  |zst(sigma+it)| (t/2pi)^{sigma-1/2} in [0.62, 2.20].
The truncated ladder uses N = 10^5 terms.  The array e_J(n) is formed in 50-digit arithmetic
(e_J(n) is far below double-precision resolution for J >= 3 and large n); the truncation tail is
estimated by the difference of the partial sums with N/2 and N terms (printed), since the general
bound C_J N^{-sigma-J}/(sigma+J) of ch2_zst_common.py is too crude for J >= 2.
zeta and chi by mpmath at 20-digit precision.
"""
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ch2_zst_common import *   # noqa: F401,F403
import numpy as np

if __name__ == "__main__":
    mp.mp.dps = 20

    def eJ_float(J):
        """e_J(n), n <= N_ONE, in 50-digit arithmetic (Horner for the polynomial), then to float."""
        mp.mp.dps = 50
        dj = [mp.mpf(D_FRAC[j].numerator) / D_FRAC[j].denominator for j in range(J + 1)]
        arr = np.empty(N_ONE)
        for n in range(1, N_ONE + 1):
            xn = mp.mpf(1) / n
            p = dj[J]
            for j in range(J - 1, -1, -1):
                p = p * xn + dj[j]
            arr[n - 1] = float(W_MP[n] - p)
        mp.mp.dps = 20
        return arr

    def R_ladderJ(s, eJ, N, J):
        s = mp.mpc(s); sig = float(mp.re(s)); t = float(mp.im(s))
        val = sum(D[j] * mp.zeta(s + j) for j in range(1, J + 1))
        ph = np.exp(-1j * t * LOGN1[:N])
        v = np.dot(eJ[:N] * np.exp(-sig * LOGN1[:N]), ph)
        return val + mp.mpc(float(v.real), float(v.imag))

    def zst_series(s):          # Re s > 1: absolutely convergent
        s = mp.mpc(s); sig = float(mp.re(s)); t = float(mp.im(s))
        v = np.dot(np.array([float(W_MP[n]) for n in range(1, N_ONE + 1)]) * np.exp(-sig * LOGN1), np.exp(-1j * t * LOGN1))
        return mp.mpc(float(v.real), float(v.imag))

    def R_series(s):            # Re s > 0
        s = mp.mpc(s); sig = float(mp.re(s)); t = float(mp.im(s))
        v = np.dot(np.array([float(W_MP[n]) - 1.0 for n in range(1, N_ONE + 1)]) * np.exp(-sig * LOGN1), np.exp(-1j * t * LOGN1))
        return mp.mpc(float(v.real), float(v.imag))

    EJ_CACHE = {}
    def eJ_cached(J):
        if J not in EJ_CACHE:
            EJ_CACHE[J] = eJ_float(J)
        return EJ_CACHE[J]

    print("ladder cross-check at s=1/2+50i: one-step vs J=4 ladder (N=10^5):", mp.nstr(R_one_step(mp.mpc('0.5') + 50j) - R_ladderJ(mp.mpc('0.5') + 50j, eJ_cached(4), N_ONE, 4), 3))
    print(f"{'sigma':>6} {'t':>5} {'|zst|/(t/2pi)^(1/2-sig)':>24} {'|chi*zst(1-s)|/..':>18} {'|R|/t^a':>9} {'a':>5} {'|D_FE|/(t/2pi)^(1/2-sig)':>26} {'|R(1-s)|':>9} {'|zst|':>10} {'id.err':>8}")
    t0 = time.time()
    for sig, J in ((-0.25, 1), (-0.5, 1), (-0.75, 1), (-1.0, 2), (-1.5, 2), (-2.5, 3), (-3.5, 4)):
        a = -sig / 2 if sig > -1 else -sig - 0.5
        eJ = eJ_cached(J)
        s_probe = mp.mpc(sig) + 50j
        half, full = R_ladderJ(s_probe, eJ, N_ONE // 2, J), R_ladderJ(s_probe, eJ, N_ONE, J)
        print(f"ladder J={J}, sigma={sig}: |sum_{{N/2<n<=N}}| at t=50 = {float(abs(full - half)):.1e};  crude bound C_J N^(-sigma-J)/(sigma+J) = {tail_constant(J) * N_ONE ** (-sig - J) / (sig + J):.1e};  max e_J(n) n^(J+1) = {float(np.max(np.abs(eJ) * np.arange(1, N_ONE + 1, dtype=float) ** (J + 1))):.2e}")
        for t in (50.0, 100.0, 200.0, 400.0):
            s = mp.mpc(sig) + 1j * t
            Rs = R_ladderJ(s, eJ, N_ONE, J)
            zs = mp.zeta(s) + Rs
            R1s = R_series(1 - s); zs1 = zst_series(1 - s)
            ch = chi(s)
            lhs = zs - ch * zs1
            rhs = Rs - ch * R1s
            scale = (t / (2 * mp.pi)) ** (mp.mpf(1) / 2 - sig)
            print(f"{sig:6.2f} {t:5.0f} {float(abs(zs)/scale):24.6f} {float(abs(ch*zs1)/scale):18.6f} {float(abs(Rs)/t**a):9.4f} {a:5.2f} {float(abs(rhs)/scale):26.6f} {float(abs(R1s)):9.6f} {float(abs(zs)):10.4f} {float(abs(lhs-rhs)):8.1e}")
    print(f"({time.time()-t0:.0f}s)")
