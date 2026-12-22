"""Interval-arithmetic certificate for Proposition prop:Flambda-zero(iii) (Chapter 2):
the Liouville surrogate F_L(sigma) = sum_{n>=1} lambda_L(n) n^{-sigma} / Gamma*(n)
satisfies F_L(sigma) > 0 for every sigma > sigma_0.  This is the fact used in Step 6 of the
proof of Theorem thm:Theta-exact.

Part 1 (sigma >= 3/2, analytic; the script only certifies the numbers):
    F_L(sigma) = zeta(2 sigma)/zeta(sigma) + R_L(sigma),   R_L(sigma) = sum_n lambda_L(n) n^{-sigma} (1/Gamma*(n) - 1),
    |R_L(sigma)| <= sum_n n^{-sigma-1}/12 = zeta(sigma+1)/12      (Robbins: 0 < 1 - 1/Gamma*(n) < 1/(12 n)),
    zeta(3)/zeta(3/2) - zeta(5/2)/12 > 0.34, the first term being increasing and the second decreasing in sigma.

Part 2 (U <= sigma <= 3/2, U = C + 2^-28 > sigma_0): F_L is strictly increasing on [U, 3/2], so that
F_L(sigma) >= F_L(U) > 0, the value F_L(U) in [7.86940e-9, 7.87011e-9] being certified in ch2_sigma0_cert.txt.
Identity (e-split, as in ch2_sigma0_cert.py): with e(n) := 1/Gamma*(n) - 1 + 1/(12 n) in (0, 1/(96 n^2)),
    F_L(sigma)  = q(sigma) - q(sigma+1)/12 + E_L(sigma),      q(s) := zeta(2 s)/zeta(s),
    E_L(sigma)  = sum_{n>=1} lambda_L(n) e(n) n^{-sigma},
    F_L'(sigma) = q'(sigma) - q'(sigma+1)/12 + E_L'(sigma),   E_L'(sigma) = - sum_{n>=1} lambda_L(n) log(n) e(n) n^{-sigma},
    |sum_{n>N} lambda_L(n) log(n) e(n) n^{-sigma}| <= (1/96) Int_N^inf log x x^{-sigma-2} dx
                                                     = (1/96) N^{-sigma-1} [ log N/(sigma+1) + 1/(sigma+1)^2 ].
Grid x_j = U + j h, j = 0..M, h = (3/2 - U)/M, M = 468.  By the mean value theorem, for sigma in [x_j, x_{j+1}],
    F_L'(sigma) >= F_L'(x_j) - M_2,j (sigma - x_j) >= F_L'(x_j) - M_2,j h,
where M_2,j bounds |F_L''| on the cell: |F_L''| <= |q''(sigma)| + |q''(sigma+1)|/12 + |E_L''(sigma)| with
    q''(s) = 4 zeta''(2s)/zeta(s) - 4 zeta'(2s) zeta'(s)/zeta(s)^2 - zeta(2s) zeta''(s)/zeta(s)^2 + 2 zeta(2s) zeta'(s)^2/zeta(s)^3,
    |E_L''(sigma)| <= (1/96) sum_n (log n)^2 n^{-sigma-2} <= zeta''(sigma+2)/96,
each |.| being enclosed by evaluating the Euler-Maclaurin enclosures of zeta, zeta', zeta'' on the cell
interval (inclusion monotonicity of interval arithmetic).  F_L'(x_j) is enclosed by the partial sums
n <= N = 2000 (exact 1/Gamma*(n) factors: factorials up to 50, Stirling series beyond) plus the tail bound above,
and the zeta terms by Euler-Maclaurin (N_EM = 40, K_EM = 8), both as in ch2_sigma0_cert.py.
The script prints the smallest certified lower bound of F_L' on the cells and the largest M_2,j.

Usage:  python ch2_Fpos_cert.py          (about 1 min; the report is written to numerics/ch2_Fpos_cert.txt)
"""
import sys, time, math, platform, os, builtins
from fractions import Fraction
from mpmath import mp, iv, mpf, mpi
import mpmath

sys.stdout.reconfigure(encoding="utf-8")
REPORT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "ch2_Fpos_cert.txt")
_log = open(REPORT, "w", encoding="utf-8", newline="\n")


def print(*args, **kw):   # noqa: A001 - deliberate shadowing of the builtin
    builtins.print(*args, **kw)
    builtins.print(*args, file=_log, **kw)


# ----------------------------------------------------------------------------- constants (as in ch2_sigma0_cert.py)
C = Fraction(277191681, 2 ** 28)
U = C + Fraction(1, 2 ** 28)                         # certified: sigma_0 < U, F_L(U) > 0
SB = Fraction(3, 2)
M = 468                                              # cells on [U, 3/2]
N = 2000                                             # partial sum of E_L
IV_DPS = 50
N0 = 50                                              # exact factorials up to here
K_S = 6                                              # Stirling terms
N_EM, K_EM = 40, 8                                   # Euler-Maclaurin parameters


def fr(q):
    """Exact rational -> interval."""
    return mpi(q.numerator) / q.denominator


def absiv(x):
    a, b = x.a, x.b
    if a >= 0:
        return x
    if b <= 0:
        return -x
    return mpi(0, max(-a, b))


def bernoulli_numbers(m):
    """B_0, ..., B_m as exact rationals (B_1 = -1/2), from sum_j C(n+1,j) B_j = 0."""
    B = [Fraction(1)]
    for n in range(1, m + 1):
        B.append(-sum(math.comb(n + 1, j) * B[j] for j in range(n)) / (n + 1))
    return B


BERN = bernoulli_numbers(2 * K_EM + 2)
assert BERN[2] == Fraction(1, 6) and BERN[14] == Fraction(7, 6) and BERN[16] == Fraction(-3617, 510)


# ----------------------------------------------------------------------------- Euler-Maclaurin for zeta, zeta', zeta''
def zeta_em(s):
    """Enclosures (as intervals) of zeta(s), zeta'(s), zeta''(s) for a real interval s > 1
    (valid for every s in the interval by inclusion monotonicity)."""
    Nn, K = N_EM, K_EM
    lN = iv.log(mpi(Nn))
    S0 = S1 = S2 = mpi(0)
    for n in range(1, Nn):
        ln = iv.log(mpi(n))
        w = iv.exp(-s * ln)
        S0 += w
        S1 -= ln * w
        S2 += ln * ln * w
    NS = iv.exp(-s * lN)                                   # N^{-s}
    S0 += NS / 2
    S1 -= lN * NS / 2
    S2 += lN * lN * NS / 2
    u = 1 / (s - 1)
    g = Nn * NS * u                                        # N^{1-s}/(s-1)
    S0 += g
    S1 += g * (-lN - u)
    S2 += g * ((lN + u) ** 2 + u ** 2)
    # Pochhammer symbols (s)_m, their logarithmic derivatives
    P = [mpi(1)]
    for k in range(2 * K):
        P.append(P[-1] * (s + k))
    r = [1 / (s + k) for k in range(2 * K)]
    A = [mpi(0)]
    for k in range(2 * K):
        A.append(A[-1] + r[k])
    Q = [mpi(0)]
    for k in range(2 * K):
        Q.append(Q[-1] + r[k] * r[k])
    P1 = [P[m] * A[m] for m in range(2 * K + 1)]                  # (s)_m'
    P2 = [P[m] * (A[m] ** 2 - Q[m]) for m in range(2 * K + 1)]    # (s)_m''
    for k in range(1, K + 1):
        m = 2 * k - 1
        c = fr(BERN[2 * k]) / math.factorial(2 * k)
        Qn = iv.exp(-(s + m) * lN)                          # N^{-s-2k+1}
        S0 += c * P[m] * Qn
        S1 += c * (P1[m] * Qn - lN * P[m] * Qn)
        S2 += c * (P2[m] * Qn - 2 * lN * P1[m] * Qn + lN * lN * P[m] * Qn)
    # remainder bounds
    m = 2 * K
    c = abs(BERN[m]) / math.factorial(m)
    c = fr(c)
    a = s + m - 1
    Iscale = iv.exp((1 - s - m) * lN)                      # N^{1-s-2K}
    I0 = Iscale / a
    I1 = Iscale * (lN / a + 1 / a ** 2)
    I2 = Iscale * (lN * lN / a + 2 * lN / a ** 2 + 2 / a ** 3)
    rb0 = c * absiv(P[m]) * I0
    rb1 = c * (absiv(P1[m]) * I0 + absiv(P[m]) * I1)
    rb2 = c * (absiv(P2[m]) * I0 + 2 * absiv(P1[m]) * I1 + absiv(P[m]) * I2)
    pm = mpi(-1, 1)
    return S0 + pm * rb0, S1 + pm * rb1, S2 + pm * rb2


# ----------------------------------------------------------------------------- e(n) = 1/Gamma*(n) - 1 + 1/(12n)
LOG2PI = None
B_S = bernoulli_numbers(2 * K_S + 2)
COEF_S = [B_S[2 * k] / (2 * k * (2 * k - 1)) for k in range(1, K_S + 1)]
OM_S = abs(B_S[2 * K_S + 2]) / ((2 * K_S + 2) * (2 * K_S + 1))


def log_gamma_stirling(z):
    """log Gamma(z) for an interval z >= 51: Stirling series, K_S terms, remainder <= first omitted term."""
    main = (z - mpi(1) / 2) * iv.log(z) - z + LOG2PI / 2
    y = 1 / (z * z)
    sgl = fr(COEF_S[K_S - 1])
    for k in range(K_S - 2, -1, -1):
        sgl = fr(COEF_S[k]) + y * sgl
    tail = fr(OM_S) / z ** (2 * K_S + 1)
    return main + sgl / z + mpi(-1, 1) * tail


def compute_e():
    global LOG2PI
    LOG2PI = iv.log(2 * iv.pi)
    es = []
    logn = iv.log(mpi(1))
    for n in range(1, N + 1):
        logn1 = iv.log(mpi(n + 1))
        lg = iv.log(mpi(math.factorial(n))) if n <= N0 else log_gamma_stirling(mpi(n + 1))
        e = iv.log(2 * iv.pi * n) / 2 + n * logn - n - lg
        w = iv.exp(e)
        es.append(w - 1 + 1 / (12 * mpi(n)))
        logn = logn1
    return es


def liouville_upto(n):
    """lambda_L(k) = (-1)^Omega(k) for k <= n."""
    lam = [0] * (n + 1)
    lam[1] = 1
    for k in range(2, n + 1):
        p = smallest_prime_factor[k]
        lam[k] = -lam[k // p]
    return lam


def partial_E(es, lam, sig, j):
    """sum_{n<=N} lambda(n) (log n)^j n^{-sig} e(n)  and the rigorous tail bound (1/96) Int_N^inf ..."""
    S = mpi(0)
    for n in range(1, N + 1):
        lam_n = lam[n]
        if lam_n == 0:
            continue
        ln = iv.log(mpi(n))
        w = iv.exp(-sig * ln) * es[n - 1]
        if j == 0:
            S += lam_n * w
        else:
            S -= lam_n * ln * w
    Nv = mpi(N)
    tail = (Nv ** (-sig - 1)) / (96 * (sig + 1))
    if j == 1:
        tail = tail * (iv.log(Nv) / (sig + 1) + 1 / (sig + 1))
    return S + mpi(-1, 1) * tail


# ----------------------------------------------------------------------------- q(s) = zeta(2s)/zeta(s) and its derivatives
def q_point(s):
    """(q(s), q'(s)) enclosed at the point (interval) s."""
    z1, z1p, _ = zeta_em(s)
    z2, z2p, _ = zeta_em(2 * s)
    return z2 / z1, (2 * z2p * z1 - z2 * z1p) / z1 ** 2


def qpp_bound(s):
    """Enclosure-derived upper bound of |q''(t)| for every t in the interval s:
    q'' = 4 zeta''(2s)/zeta(s) - 4 zeta'(2s) zeta'(s)/zeta(s)^2 - zeta(2s) zeta''(s)/zeta(s)^2 + 2 zeta(2s) zeta'(s)^2/zeta(s)^3
    (q = A/B with A = zeta(2s), B = zeta(s):  q'' = (A'' B - A B'')/B^2 - 2 B'(A' B - A B')/B^3)."""
    z1, z1p, z1pp = zeta_em(s)
    z2, z2p, z2pp = zeta_em(2 * s)
    assert z1.a > 0
    return (4 * absiv(z2pp) / z1 + 4 * absiv(z2p) * absiv(z1p) / z1 ** 2
            + absiv(z2) * absiv(z1pp) / z1 ** 2 + 2 * absiv(z2) * absiv(z1p) ** 2 / z1 ** 3)


def FLp_point(s):
    """F_L'(s) = q'(s) - q'(s+1)/12 + E_L'(s), enclosed."""
    _, qp = q_point(s)
    _, qp1 = q_point(s + 1)
    return qp - qp1 / 12 + partial_E(es, lam, s, 1)


def M2_cell(s):
    """Bound of |F_L''(t)|, t in the interval s."""
    return (qpp_bound(s) + qpp_bound(s + 1) / 12 + absiv(zeta_em(s + 2)[2]) / 96).b


def fmt(x, n=12):
    return "[%s, %s]" % (mp.nstr(mpf(x.a), n), mp.nstr(mpf(x.b), n))


if __name__ == "__main__":
    t0 = time.time()
    print("Certificate for Proposition prop:Flambda-zero(iii) (ch2_zst.tex): F_L(sigma) > 0 for sigma > sigma_0")
    print("Python %s, mpmath %s, %d-digit interval arithmetic (mpmath iv, outward rounding), platform %s"
          % (platform.python_version(), mpmath.__version__, IV_DPS, platform.platform()))
    iv.dps = IV_DPS
    mp.dps = IV_DPS + 10

    # --- Part 1: analytic bound at sigma = 3/2
    sB = fr(SB)
    z32, _, _ = zeta_em(sB)                   # zeta(3/2)
    z3, _, _ = zeta_em(2 * sB)                 # zeta(3)
    z52, _, _ = zeta_em(sB + 1)                # zeta(5/2)
    lb = z3 / z32 - z52 / 12
    print("\nPart 1 (sigma >= 3/2):  F_L(sigma) >= zeta(2 sigma)/zeta(sigma) - zeta(sigma+1)/12")
    print("  at sigma = 3/2 the bound is zeta(3)/zeta(3/2) - zeta(5/2)/12 in %s  > 0.34: %s"
          % (fmt(lb, 12), lb.a > mpf("0.34")))

    # --- sieve for lambda_L, e(n)
    t1 = time.time()
    smallest_prime_factor = list(range(N + 1))
    for i in range(2, int(N ** 0.5) + 1):
        if smallest_prime_factor[i] == i:
            for j in range(i * i, N + 1, i):
                if smallest_prime_factor[j] == j:
                    smallest_prime_factor[j] = i
    lam = liouville_upto(N)
    assert lam[2] == -1 and lam[4] == 1 and lam[6] == 1 and lam[30] == -1 and lam[1] == 1
    es = compute_e()
    print("\ne(n), n <= %d: %.1f s;  0 < e(n) < 1/(96 n^2) for all n <= N: %s"
          % (N, time.time() - t1, all(e.a > 0 and e.b < 1.0 / (96.0 * n * n) for n, e in enumerate(es, start=1))))

    # --- floating-point cross-check of q'' and of F_L' (not part of the certificate)
    def qf(s):
        return mp.zeta(2 * s) / mp.zeta(s)
    for sv in (mpf("1.1"), mpf("1.3")):
        hh = mpf(10) ** -20
        fd = (qf(sv + hh) - 2 * qf(sv) + qf(sv - hh)) / hh ** 2
        z1, z1p, z1pp = mp.zeta(sv), mp.zeta(sv, derivative=1), mp.zeta(sv, derivative=2)
        z2, z2p, z2pp = mp.zeta(2 * sv), mp.zeta(2 * sv, derivative=1), mp.zeta(2 * sv, derivative=2)
        qpp = 4 * z2pp / z1 - 4 * z2p * z1p / z1 ** 2 - z2 * z1pp / z1 ** 2 + 2 * z2 * z1p ** 2 / z1 ** 3
        print("  cross-check q''(%s): formula %s, finite difference %s, agree: %s"
              % (mp.nstr(sv, 6), mp.nstr(qpp, 15), mp.nstr(fd, 15), abs(qpp - fd) < mp.mpf(10) ** -18 * max(1, abs(fd))))

    # --- Part 2: F_L' > 0 on every cell of the grid on [U, 3/2]
    t2 = time.time()
    h = (SB - U) / M
    xs = [U + j * h for j in range(M + 1)]
    hI = fr(h)
    best = None
    worst_j = None
    maxM2 = mpf(0)
    for j in range(M):
        xj = fr(xs[j])
        cell = mpi(xj.a, fr(xs[j + 1]).b)
        dF = FLp_point(xj)
        M2 = M2_cell(cell)
        lb_cell = dF.a - M2 * hI.b                 # lower bound of F_L' on [x_j, x_{j+1}]
        if best is None or lb_cell < best:
            best, worst_j = lb_cell, j
        if M2 > maxM2:
            maxM2 = M2
    dFU = FLp_point(fr(U))
    print("\nPart 2 (U <= sigma <= 3/2), grid of %d cells, h = %s:" % (M, mp.nstr(mpf(hI.a), 12)))
    print("  F_L'(U) in %s" % fmt(dFU, 14))
    print("  largest cell bound M_2,j of |F_L''|: %s" % mp.nstr(maxM2, 8))
    print("  smallest certified lower bound of F_L' over all cells (cell %d): %s  > 0: %s"
          % (worst_j, mp.nstr(best, 12), best > 0))
    ok = best > 0 and lb.a > mpf("0.34")
    print("\nF_L strictly increasing on [U, 3/2] (hence F_L >= F_L(U) > 0 there) and F_L > 0.34 for sigma >= 3/2: %s" % ok)
    print("ALL CHECKS PASSED: %s   (%.1f s)" % (bool(ok), time.time() - t0))
    _log.close()
# end
