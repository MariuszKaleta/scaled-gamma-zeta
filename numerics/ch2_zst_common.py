"""
Shared numerics for the scaled gamma zeta function  zst(s) = zeta(s) + R(s),
    R(s) = sum_{n>=1} n^{-s} (w(n) - 1),   w(n) = 1/Gamma*(n) = sqrt(2 pi) n^{n-1/2} e^{-n} / Gamma(n),
used by the star-function scripts of Chapter 2, Section 2.8 (ch2_star_*.py).

Notation of the monograph: d_j (j >= 0) are the inverse-Stirling coefficients,
    w(n) = sum_{j>=0} d_j n^{-j},   d_0 = 1, d_1 = -1/12, d_2 = 1/288, d_3 = 139/51840, ...
so that  R(s) = sum_{j>=1} d_j zeta(s+j)  (the "ladder").

Two evaluators of R(s) are provided.

(1) Finite-J ladder, J = 6, N = 1000 (reference evaluator):
        R(s) = sum_{1<=j<=J} d_j zeta(s+j) + sum_{n<=N} n^{-s} e_J(n) + tail,
        e_J(n) = w(n) - sum_{0<=j<=J} d_j n^{-j} = O(n^{-J-1}),
    with rigorous tail bound  |e_J(n)| <= C_J n^{-J-1}  (C_J = tail_constant(J), from Robbins' bounds),
    hence  tail <= C_J N^{-sigma-J}/(sigma+J)  by integral comparison.

(2) One-step split, N = 10^5 (ONE zeta evaluation per point; used for the strip scans):
        R(s) = -zeta(s+1)/12 + sum_{n<=N} n^{-s} e_1(n) + tail,
        e_1(n) = w(n) - 1 + 1/(12n) = sum_{j>=2} d_j n^{-j} = 1/(288 n^2) + 1/(360 n^3) + ...
    By Robbins' bounds  e^{-1/(12n)} < w(n) < e^{-1/(12n+1)}, hence
        0 < e_1(n) < e^{-1/(12n+1)} - 1 + 1/(12n) < 1/(12n(12n+1)) + 1/(2(12n+1)^2) <= 1/(96 n^2),
    so the tail is bounded by  sum_{n>N} e_1(n) n^{-sigma} <= N^{-sigma-1} / (96 (sigma+1))
    (R_one_tail_bound).  It is of order 1e-7..1e-8 on the lines tested (NOT 1e-13: e_1 is O(n^-2)).
    Only floating-point roundoff is not controlled (~1e-15 relative).

Also used by the scripts of Section 2.10 (Lindelof exponent, moments on the critical line,
universality): ch2_lindelof_grid.py, ch2_meansquare.py, ch2_meansquare_largeT.py,
ch2_afe_quotient.py, ch2_afe_scale.py, ch2_stieltjes_check.py, ch2_left_halfplane.py, which
reproduce  R(1) = gamma*_0 - gamma = -0.1307048902...,  R'(1) = 0.0772712539...,
-R(1/2) = sup_t |R(1/2+it)| = 0.2107310076...,  S_2 = sum_{n>=1} (1-w_n)^2/n = 0.0074040219...
(n = 1 included),  2 gamma*_0 - 1 + S_2 = -0.0995744286...,  zeta(3/2)/12 = 0.217697945724...
No data file is read: every array (W_MP, W1_MINUS, EJ, E1, LOGN, LOGN1) is regenerated at import
(about half a minute).  Caution: e_J(n) = O(n^{-J-1}) is below double-precision resolution for
J >= 3 and large n; such arrays must be formed in 50-digit arithmetic (as EJ above and in
ch2_left_halfplane.py).
"""
from fractions import Fraction
import math
import numpy as np
import mpmath as mp

mp.mp.dps = 30

# ---- Bernoulli numbers B_2..B_28 (exact) -----------------------------------
BERN = {
    2: Fraction(1, 6), 4: Fraction(-1, 30), 6: Fraction(1, 42), 8: Fraction(-1, 30),
    10: Fraction(5, 66), 12: Fraction(-691, 2730), 14: Fraction(7, 6),
    16: Fraction(-3617, 510), 18: Fraction(43867, 798), 20: Fraction(-174611, 330),
    22: Fraction(854513, 138), 24: Fraction(-236364091, 2730),
    26: Fraction(8553103, 6), 28: Fraction(-23749461029, 870),
}

def inverse_stirling_coeffs(J):
    """d_0..d_J exactly: [u^j] exp( sum_{k>=1} -B_{2k}/(2k(2k-1)) u^{2k-1} )."""
    # polynomial multiplication with Fractions
    poly = [Fraction(1)] + [Fraction(0)] * J   # exp(L) truncated to degree J
    Lpow = [Fraction(1)]           # L^k / k!  running power
    L = [Fraction(0)] * (J + 1)
    for k in range(1, J // 2 + 2):
        idx = 2 * k - 1
        if idx > J:
            break
        L[idx] = -BERN[2 * k] / (2 * k * (2 * k - 1))
    for k in range(1, J + 1):
        # Lpow <- Lpow * L / k
        new = [Fraction(0)] * (J + 1)
        for i, a in enumerate(Lpow):
            if a == 0:
                continue
            for j, b in enumerate(L):
                if b == 0 or i + j > J:
                    continue
                new[i + j] += a * b
        Lpow = [x / k for x in new]
        poly = [p + q for p, q in zip(poly, Lpow)]
    return poly  # d_j = poly[j]

def tail_constant(J):
    """C_J with |e_J(n)| <= C_J n^{-J-1} for n >= 2 (see module docstring)."""
    Lam = Fraction(0)
    for k in range(1, J // 2 + 2):          # coefficients of L itself, indices 2k-1 <= J
        idx = 2 * k - 1
        if idx > J:
            break
        Lam += abs(BERN[2 * k]) / (2 * k * (2 * k - 1))
    # first omitted term of L: index J+1 if odd, else J+2
    k_om = (J + 2) // 2 if J % 2 == 0 else (J + 3) // 2
    first_omitted = abs(BERN[2 * k_om]) / ((2 * k_om) * (2 * k_om - 1))
    return float(math.exp(1 / 12) * first_omitted + math.exp(float(Lam)))

J_LADDER = 6
N_LADDER = 1000
D_FRAC = inverse_stirling_coeffs(J_LADDER)
D = [mp.mpf(d.numerator) / mp.mpf(d.denominator) for d in D_FRAC]
LAM_J = tail_constant(J_LADDER)

# ---- w(n), n <= N_MAX (computed once at high precision) ---------------------
N_MAX = 200000
mp.mp.dps = 50
LOGN_MP = [mp.log(n) for n in range(N_MAX + 1)]
W_MP = [None] * (N_MAX + 1)
for n in range(1, N_MAX + 1):
    # 1/Gamma*(n) = sqrt(2 pi) n^{n-1/2} e^{-n} / Gamma(n)
    lw = 0.5 * mp.log(2 * mp.pi) + (n - mp.mpf('0.5')) * LOGN_MP[n] - n - mp.loggamma(n)
    W_MP[n] = mp.exp(lw)
mp.mp.dps = 30

# e_J(n) for n <= N_LADDER, high precision then to float
mp.mp.dps = 50
EJ_MP = [None] * (N_LADDER + 1)
for n in range(1, N_LADDER + 1):
    acc = W_MP[n]
    for j in range(0, J_LADDER + 1):
        acc -= mp.mpf(D_FRAC[j].numerator) / mp.mpf(D_FRAC[j].denominator) * mp.mpf(n) ** (-j)
    EJ_MP[n] = acc
mp.mp.dps = 30
EJ = np.array([float(EJ_MP[n]) for n in range(1, N_LADDER + 1)])
LOGN = np.array([float(LOGN_MP[n]) for n in range(1, N_LADDER + 1)])

# sums of w(n)-1 in double precision for mean-square constants
W1_MINUS = np.array([float(W_MP[n]) - 1.0 for n in range(1, N_MAX + 1)])


def R_ladder(s):
    """R(s) by the finite-J ladder, J=6, N=1000. Returns mpc."""
    s = mp.mpc(s)
    sigma = mp.re(s)
    val = mp.mpf(0)
    for j in range(1, J_LADDER + 1):
        val += D[j] * mp.zeta(s + j)
    # finite sum in double precision
    t = float(mp.im(s)); sig = float(sigma)
    ph = np.exp(-1j * t * LOGN) * np.exp(-sig * LOGN)
    val += mp.mpf(float(np.dot(EJ, ph).real)) + mp.mpc(0, 1) * mp.mpf(float(np.dot(EJ, ph).imag))
    return val

def R_tail_bound(s):
    sigma = float(mp.re(mp.mpc(s)))
    return LAM_J * N_LADDER ** (-sigma - J_LADDER) / (sigma + J_LADDER)

def R_nsum(s):
    """R(s) by mp.nsum (independent cross-check)."""
    s = mp.mpc(s)
    f = lambda n: (mp.exp(0.5 * mp.log(2 * mp.pi) + (n - mp.mpf('0.5')) * mp.log(n) - n - mp.loggamma(n)) - 1) * mp.exp(-s * mp.log(n))
    return mp.nsum(f, [1, mp.inf], tol=mp.mpf('1e-25'))

def zst(s):
    return mp.zeta(s) + R_ladder(s)

def zeta_star_direct(s, N=None):
    """Direct Dirichlet series sum_{n<=N} w(n) n^{-s} (Re s > 1)."""
    s = mp.mpc(s)
    N = N or 200000
    val = mp.mpf(0)
    for n in range(1, N + 1):
        val += W_MP[n] * mp.exp(-s * LOGN_MP[n])
    return val

def chi(s):
    s = mp.mpc(s)
    return mp.pi ** (s - mp.mpf('0.5')) * mp.gamma((1 - s) / 2) / mp.gamma(s / 2)

# ---- one-step split:  R(s) = -zeta(s+1)/12 + sum_n n^{-s} e_1(n),  e_1(n) = w(n) - 1 + 1/(12n)
# e_1(n) = sum_{j>=2} d_j n^{-j} = 1/(288 n^2) + 1/(360 n^3) - ... > 0;  rigorous bound e_1(n) <= 1/(96 n^2)
# (Robbins: e^{-1/(12n)} < w(n) < e^{-1/(12n+1)}; see module docstring).  Tail(n>N) <= N^{-sigma-1}/(96(sigma+1)).
N_ONE = 100000
E1 = np.array([float(W_MP[n]) - 1.0 + 1.0 / (12.0 * n) for n in range(1, N_ONE + 1)])
LOGN1 = np.array([float(LOGN_MP[n]) for n in range(1, N_ONE + 1)])

def R_one_step(s):
    """R(s) via the one-step split; ONE zeta evaluation per point. Returns mpc."""
    s = mp.mpc(s)
    sig = float(mp.re(s)); t = float(mp.im(s))
    val = np.dot(E1, np.exp(-sig * LOGN1) * np.exp(-1j * t * LOGN1))
    return -mp.zeta(s + 1) / 12 + mp.mpc(float(val.real), float(val.imag))

def R_one_tail_bound(s):
    """Rigorous bound of the tail sum_{n>N} e_1(n) n^{-sigma} (real sigma = Re s)."""
    sig = float(mp.re(mp.mpc(s)))
    return N_ONE ** (-sig - 1) / (96.0 * (sig + 1.0))

def R_one_step_vec(sigma, ts, chunk=250):
    """vectorised over an array of real ordinates ts (chunked, memory ~0.5 GB); returns complex numpy array.
    R(sigma+it) = -zeta(sigma+1+it)/12 + sum_n a_n e^{-i t log n},  a_n = e_1(n) n^{-sigma}."""
    sig = float(sigma); ts = np.asarray(ts, dtype=float)
    out = np.empty(len(ts), dtype=complex)
    a = E1 * np.exp(-sig * LOGN1)
    for i0 in range(0, len(ts), chunk):
        tc = ts[i0:i0 + chunk]
        A = np.outer(tc, LOGN1)
        out[i0:i0 + len(tc)] = (np.cos(A) @ a) - 1j * (np.sin(A) @ a)
        del A
    z1 = np.array([complex(mp.zeta(mp.mpc(sigma) + 1 + 1j * float(t))) for t in ts])
    return out - z1 / 12

def R_two_step(s):
    """R(s) by the J=2 ladder: d_1 zeta(s+1) + d_2 zeta(s+2) + sum n^{-s} e_2(n),  e_2(n) = O(n^-3);
    absolutely convergent for Re s > -3.  Returns mpc."""
    s = mp.mpc(s); sig = float(mp.re(s)); t = float(mp.im(s))
    e2 = np.array([float(W_MP[n]) - 1.0 + 1.0 / (12.0 * n) - 1.0 / (288.0 * n * n) for n in range(1, N_ONE + 1)])
    val = np.dot(e2 * np.exp(-sig * LOGN1), np.exp(-1j * t * LOGN1))
    return -mp.zeta(s + 1) / 12 + mp.zeta(s + 2) / 288 + mp.mpc(float(val.real), float(val.imag))
# end
