"""Interval-arithmetic certificate for Proposition prop:Flambda-zero (Chapter 2):
the Liouville surrogate F_L(sigma) = sum_{n>=1} lambda_L(n) n^{-sigma} / Gamma*(n)
has a simple real zero sigma_0 in the rational bracket [L, U] = [C - 2^-28, C + 2^-28],
C = 277191681 / 2^28, and F_L(1) < 0.

Identity used (e-split).  With  e(n) := 1/Gamma*(n) - 1 + 1/(12n)  and
sum_n lambda_L(n) n^{-s} = zeta(2s)/zeta(s)  (Re s > 1),
    F_L(sigma)  = zeta(2sigma)/zeta(sigma) - (1/12) zeta(2sigma+2)/zeta(sigma+1) + E_L(sigma),
    E_L(sigma)  = sum_{n>=1} lambda_L(n) n^{-sigma} e(n),
    F_L'(sigma) = d/dsigma of both zeta terms  -  sum_{n>=1} lambda_L(n) log(n) n^{-sigma} e(n).
By Robbins' bounds e^{1/(12n+1)} < Gamma*(n) < e^{1/(12n)} one has 0 < e(n) < 1/(96 n^2)
(ch2_zst.tex, proof of Proposition prop:R-floor), hence for sigma > 0
    |sum_{n>N} lambda_L(n) (log n)^j n^{-sigma} e(n)| <= (1/96) * Int_N^inf (log x)^j x^{-sigma-2} dx,
evaluated in closed form for j = 0, 1 (j = 1 by parts: N^{-sigma-1} [log N/(sigma+1) + 1/(sigma+1)^2]).
The partial sums n <= N are evaluated in interval arithmetic; each factor
    1/Gamma*(n) = exp(1/2 log(2 pi n) + n log n - n - log Gamma(n+1))
uses log Gamma(n+1) = log(n!) exactly for n <= 50 and, for n > 50, the Stirling series with
K_S = 6 Bernoulli terms, the remainder being bounded by the first omitted term
|B_14| / (14 * 13 * (n+1)^13).  (Justification: Binet's second formula
log Gamma(z) = (z - 1/2) log z - z + log(2 pi)/2 + 2 Int_0^inf arctan(t/z)/(e^{2 pi t} - 1) dt for z > 0,
the arctangent Taylor polynomial of degree 2K_S - 1 with the Lagrange remainder of size
<= (t/z)^{2K_S+1}/(2K_S+1), and Int_0^inf t^{2K_S+1}/(e^{2 pi t} - 1) dt = |B_{2K_S+2}| / (2 (2K_S+2)).)
zeta, zeta' and zeta'' at the real points L, U, C, C - 2^-17, 1, 2, 4 are enclosed by
Euler-Maclaurin (N_EM = 40, K_EM = 8 Bernoulli terms),
    zeta(s) = sum_{n<N} n^{-s} + N^{-s}/2 + N^{1-s}/(s-1) + sum_{k=1}^{K} B_{2k}/(2k)! (s)_{2k-1} N^{-s-2k+1} + R_K,
    |R_K^{(j)}(s)| <= |B_{2K}|/(2K)! * [ |(s)_{2K}^{(j)}| I_0 + j |(s)_{2K}^{(j-1)}| I_1 + C(j,2) |(s)_{2K}^{(j-2)}| I_2 ],
    I_m = Int_N^inf (log x)^m x^{-s-2K} dx  (closed form),
using sup_{x in [0,1]} |B_{2K}(x - [x])| <= 2 (2K)! zeta(2K)/(2 pi)^{2K} = |B_{2K}| (Fourier series of the
periodic Bernoulli function).  The Euler-Maclaurin evaluation is cross-checked against mpmath's
zeta(s, derivative = j) at higher precision.  All rounding is outward (mpmath interval arithmetic).
Usage:  python ch2_sigma0_cert.py          (about 75 s; the report is written to numerics/ch2_sigma0_cert.txt)
"""
import sys, time, math, platform, os, builtins
from fractions import Fraction
from mpmath import mp, iv, mpf, mpi
import mpmath

sys.stdout.reconfigure(encoding="utf-8")
# the report goes to stdout and, verbatim, to the file reproduced in the repository
REPORT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "ch2_sigma0_cert.txt")
_log = open(REPORT, "w", encoding="utf-8", newline="\n")


def print(*args, **kw):   # noqa: A001 - deliberate shadowing of the builtin
    builtins.print(*args, **kw)
    builtins.print(*args, file=_log, **kw)

# ----------------------------------------------------------------------------- constants of the proof
C = Fraction(277191681, 2 ** 28)
L = C - Fraction(1, 2 ** 28)
U = C + Fraction(1, 2 ** 28)
RDISK = Fraction(1, 2 ** 17)                      # Taylor-Rouche disk radius
N = 10 ** 5                                       # partial sum of E_L
IV_DPS = 50
N0 = 50                                           # exact factorials up to here
K_S = 6                                           # Stirling terms
N_EM, K_EM = 40, 8                                # Euler-Maclaurin parameters

# paper's quoted numbers (ch2_zst.tex, Proposition prop:Flambda-zero and its proof)
PAPER = {
    "F_L(1)": (mpf("-0.0500702316"), mpf("-0.0500685649")),
    "F_L(L)": (mpf("-2.9735e-9"), mpf("-2.9513e-9")),
    "F_L(U)": (mpf("7.8584e-9"), mpf("7.8807e-9")),
    "F_L(C)": (mpf("2.4424e-9"), mpf("2.4647e-9")),
    "F_L'(C)": (mpf("1.453255"), mpf("1.454042")),
    "F_L'(sigma_0)": (mpf("1.453040"), mpf("1.454258")),
}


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
    """Enclosures (as intervals) of zeta(s), zeta'(s), zeta''(s) for a real interval s > 1."""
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


def ratios(sig):
    """Enclosures of zeta(2s)/zeta(s), (zeta(2s)/zeta(s))', (1/12) zeta(2s+2)/zeta(s+1) and its derivative at sig."""
    z1, z1p, _ = zeta_em(sig)
    z2, z2p, _ = zeta_em(2 * sig)
    q = z2 / z1
    qp = (2 * z2p * z1 - z2 * z1p) / z1 ** 2
    w1, w1p, _ = zeta_em(sig + 1)
    w2, w2p, _ = zeta_em(2 * sig + 2)
    qq = w2 / w1
    qqp = (2 * w2p * w1 - w2 * w1p) / w1 ** 2
    return q, qp, qq / 12, qqp / 12


def fmt(x, n=12):
    return "[%s, %s]" % (mp.nstr(mpf(x.a), n), mp.nstr(mpf(x.b), n))


def inside(x, lo, hi):
    return mpf(x.a) >= lo and mpf(x.b) <= hi


if __name__ == "__main__":
    t0 = time.time()
    print("Certificate for Proposition prop:Flambda-zero (ch2_zst.tex)")
    print("Python %s, mpmath %s, %d-digit interval arithmetic (mpmath iv, outward rounding), platform %s"
          % (platform.python_version(), mpmath.__version__, IV_DPS, platform.platform()))
    iv.dps = IV_DPS
    mp.dps = IV_DPS + 10
    pm = mpi(-1, 1)

    # --- exact bracket points
    sL, sU, sC = fr(L), fr(U), fr(C)
    print("C = 277191681/2^28 = %s" % mp.nstr(mpf(sC.a), 25))
    print("L = C - 2^-28      = %s   (> 1.032619476318: %s)" % (mp.nstr(mpf(sL.a), 25), L > Fraction("1.032619476318")))
    print("U = C + 2^-28      = %s   (1.032619483768 < U < 1.032619483769: %s)"
          % (mp.nstr(mpf(sU.b), 25), Fraction("1.032619483768") < U < Fraction("1.032619483769")))

    # --- sieve for lambda_L
    smallest_prime_factor = list(range(N + 1))
    for i in range(2, int(N ** 0.5) + 1):
        if smallest_prime_factor[i] == i:
            for j in range(i * i, N + 1, i):
                if smallest_prime_factor[j] == j:
                    smallest_prime_factor[j] = i
    lam = liouville_upto(N)
    assert lam[2] == -1 and lam[4] == 1 and lam[6] == 1 and lam[30] == -1 and lam[1] == 1

    # --- Euler-Maclaurin self-check against mpmath (higher precision, floating point)
    mp_check_dps = IV_DPS + 10
    print("\nEuler-Maclaurin (N_EM = %d, K_EM = %d) cross-check against mp.zeta(s, derivative = j) at %d digits:"
          % (N_EM, K_EM, mp_check_dps))
    for name, sv in (("L", sL), ("C - 2^-17", fr(C - RDISK)), ("C", sC), ("1+L", sL + 1), ("2L", 2 * sL)):
        z, zp, zpp = zeta_em(sv)
        svf = mpf(sv.a)
        for j, enc in enumerate((z, zp, zpp)):
            ref = mp.zeta(svf, derivative=j)
            ok = mpf(enc.a) - mpf(10) ** -(IV_DPS - 12) <= ref <= mpf(enc.b) + mpf(10) ** -(IV_DPS - 12)
            print("  zeta^%d(%s) in %s  width %.1e  mp.zeta inside: %s" % (j, name, fmt(enc), float(mpf(enc.b) - mpf(enc.a)), ok))

    # --- F_L at L, U, C, 1 and F_L' at C
    t1 = time.time()
    es = compute_e()
    print("\ne(n), n <= %d: %.1f s;  e(1) = %s,  e(2) = %s" % (N, time.time() - t1, fmt(es[0], 14), fmt(es[1], 14)))
    print("consistency with Robbins: 0 < e(n) < 1/(96 n^2) for all n <= N (used only for the tail n > N): %s"
          % all(e.a > 0 and e.b < 1.0 / (96.0 * n * n) for n, e in enumerate(es, start=1)))

    results = {}
    for name, sv in (("L", sL), ("C", sC), ("U", sU)):
        q, _, qq, _ = ratios(sv)
        E = partial_E(es, lam, sv, 0)
        results[name] = q - qq + E
        print("F_L(%s) in %s" % (name, fmt(results[name], 14)))
    # at sigma = 1 the term zeta(2 sigma)/zeta(sigma) tends to 0 (pole of zeta at 1), so F_L(1) = -zeta(4)/(12 zeta(2)) + E_L(1)
    z2, _, _ = zeta_em(mpi(2))
    z4, _, _ = zeta_em(mpi(4))
    FL1 = -(z4 / z2) / 12 + partial_E(es, lam, mpi(1), 0)
    results["1"] = FL1
    print("F_L(1) in %s" % fmt(FL1, 14))

    qC, qpC, qqC, qqpC = ratios(sC)
    E1C = partial_E(es, lam, sC, 1)
    dFC = qpC - qqpC + E1C
    print("F_L'(C) in %s" % fmt(dFC, 14))

    _, _, zppL = zeta_em(sL)
    _, _, zppR = zeta_em(fr(C - RDISK))
    print("zeta''(L) in %s" % fmt(zppL, 14))
    print("zeta''(C - 2^-17) in %s" % fmt(zppR, 14))

    # --- the inequalities quoted in the proof
    print("\nChecks (interval must be contained in the paper's bracket, or satisfy the stated inequality):")
    all_ok = True
    for key, enc in (("F_L(1)", FL1), ("F_L(L)", results["L"]), ("F_L(U)", results["U"]),
                     ("F_L(C)", results["C"]), ("F_L'(C)", dFC)):
        lo, hi = PAPER[key]
        ok = inside(enc, lo, hi)
        all_ok &= ok
        print("  %-10s in paper bracket [%s, %s]: %s" % (key, mp.nstr(lo, 12), mp.nstr(hi, 12), ok))
    neg = results["L"].b < 0 and results["U"].a > 0 and FL1.b < 0
    print("  F_L(L) < 0 < F_L(U) and F_L(1) < 0: %s" % neg)
    all_ok &= neg
    ok = zppL.b <= 57632 and zppR.b <= 57664
    print("  zeta''(L) <= 57632 and zeta''(C - 2^-17) <= 57664: %s" % ok)
    all_ok &= ok
    # F_L' on [L,U] via the mean value theorem: |F_L'(sig) - F_L'(C)| <= zeta''(L) (U - L)/2 = zeta''(L) 2^-28
    shift = zppL.b * mpi(2) ** (-28)
    dflow = dFC.a - shift
    dfup = dFC.b + shift
    ok = dflow >= mpf("1.453040") and dfup <= mpf("1.454258")
    print("  F_L' on [L,U] in [%s, %s]  (paper: [1.453040, 1.454258]): %s" % (mp.nstr(dflow, 12), mp.nstr(dfup, 12), ok))
    all_ok &= ok
    ok = dflow > 0
    print("  F_L' > 0 on [L,U] (zero in (L,U) is simple and unique there): %s" % ok)
    all_ok &= ok
    # Taylor-Rouche margin on |w - C| <= 2^-17
    Rv = mpi(2) ** (-17)
    margin = dFC.a * Rv - absiv(results["C"]).b - zppR.b * Rv ** 2 / 2
    print("  Taylor-Rouche margin F_L'(C) 2^-17 - |F_L(C)| - zeta''(C-2^-17) 2^-34 >= 9.4e-6: %s   (margin lower end %s)"
          % (margin.a >= mpf("9.4e-6"), mp.nstr(mpf(margin.a), 8)))
    all_ok &= margin.a >= mpf("9.4e-6")
    # Newton estimate of sigma_0 (numerical, not part of the certificate)
    sig0 = mpf(sC.a) - mpf(results["C"].a) / mpf(dFC.a)
    print("  numerical Newton estimate of sigma_0 from the certified values: %s" % mp.nstr(sig0, 18))
    print("\nALL CHECKS PASSED: %s   (%.1f s)" % (bool(all_ok), time.time() - t0))
    _log.close()
# end
