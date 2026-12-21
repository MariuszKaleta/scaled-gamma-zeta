"""Section 2.10: Stieltjes-type constants of zst from the defect (Prop. prop:growth-quotient(ii))
and the two Lindelof inequalities of Prop. prop:growth-lindelof-moments(ii).
  R(1)   = gamma*_0 - gamma       = sum (w_n-1)/n             (abs. conv.)
  R'(1)  = -(gamma*_1 - gamma_1)  = sum (1-w_n) log n / n     (abs. conv.)
Quoted numbers:  R(1) = -0.1307048902...,  gamma_1 - gamma*_1 = R'(1) = 0.0772712539...,
  -R(sigma) <= zeta(sigma+1)/12 at sigma = 1/4, 1/2, 3/4, 1, 3/2
  (-R(sigma) = 0.3755..., 0.2107..., 0.1569...;  zeta(3/2)/12 = 0.217697945724...).
The truncated series (N_MAX = 2*10^5) carry the rigorous tails  zeta(2)/(12 N)  resp.
(log N + 1)/(12 N)  (from |1-w_n| <= 1/(12n)); R(1), R'(1) themselves come from the finite-J ladder
(mpmath, 25 digits), R'(1) by a central difference of step 1e-6 (truncation ~1e-12, roundoff ~1e-11).
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ch2_zst_common import *   # noqa: F401,F403
import numpy as np

if __name__ == "__main__":
    mp.mp.dps = 25
    nn = np.arange(1, N_MAX + 1, dtype=float)
    L = np.log(nn)
    S0 = float(np.sum(W1_MINUS / nn))                    # sum_{n<=N} (w_n-1)/n   -> R(1)
    S1 = float(np.sum(W1_MINUS * L / nn))                # sum_{n<=N} (w_n-1) log n/n -> -R'(1)
    R1 = mp.re(R_ladder(mp.mpf(1)))
    h = mp.mpf('1e-6')     # the finite sum of the ladder is in double precision: a smaller step only adds roundoff
    R1p = mp.re((R_ladder(mp.mpf(1) + h) - R_ladder(mp.mpf(1) - h)) / (2 * h))
    # tails: |sum_{n>N} (w_n-1)/n| <= zeta(2)/(12N);  |sum_{n>N} (w_n-1) log n/n| <= (log N + 1)/(12 N)
    print(f"sum_{{n<=N}} (w_n-1)/n        = {S0:.15f}   (N = {N_MAX}, tail <= {1.644934/(12*N_MAX):.1e})")
    print(f"R(1) = gamma*_0 - gamma (ladder) = {mp.nstr(R1, 15)}")
    print(f"sum_{{n<=N}} (w_n-1) log n/n    = {S1:.15f}   (tail <= {(np.log(N_MAX)+1)/(12*N_MAX):.1e})")
    print(f"R'(1) = gamma_1 - gamma*_1 (central difference of the ladder) = {mp.nstr(R1p, 15)}")
    print(f"gamma*_1 - gamma_1 = -R'(1) = {mp.nstr(-R1p, 15)};  gamma*_1 = gamma_1 - R'(1) = {mp.nstr(mp.mpf('-0.07281584548367672486') - R1p, 15)}")
    for sig in ('0.25', '0.5', '0.75', '1', '1.5'):
        s = mp.mpf(sig)
        print(f"sigma={sig}: -R(sigma) = {mp.nstr(-mp.re(R_ladder(s)), 15)}  zeta(sigma+1)/12 = {mp.nstr(mp.zeta(s+1)/12, 15)}  ratio = {float(-mp.re(R_ladder(s))/(mp.zeta(s+1)/12)):.4f}")
