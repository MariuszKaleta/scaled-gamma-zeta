"""Numerical observations for the scaled Gamma-star zeta family of the companion note supplementary/scaled/
(scaled_star.tex, Definition def:zst-alpha):

    zeta_{Gamma*,alpha}(s) = sum_{n>=1} n^{-s} Gamma*(n)^{-alpha},   Gamma*(x) = Gamma(x)/(sqrt(2 pi) x^{x-1/2} e^{-x}),
    weights w_n(alpha) = exp(-alpha theta_n),  theta_n = log Gamma*(n) = log Gamma(n) - log(2 pi)/2 - (n-1/2) log n + n.

Parts (Programme items 1 and 6 of the note):
  (i)   the weights w_n(alpha) for a list of alpha;
  (ii)  the coefficients d_j(alpha) of Definition def:dj-alpha, exactly (polynomials in alpha with rational coefficients built
        from the exact inverse Stirling series), checked against Lemma lem:dj-alpha (j = 1, 2, 3) and, at alpha = 1, against the
        monograph's d_j; the remainder e_{J,alpha}(n) of Theorem thm:zst-alpha-J and its O(n^{-J-1}) decay (eq:eJ-alpha);
  (iii) zeta_{Gamma*,alpha}(s) at several (alpha, s) through the direct series (Re s large) and through the finite-J
        representation eq:zst-alpha-J (J > -Re s), each with a documented tail estimate, and the independence of J;
  (iv)  F_{L,alpha}(1) = sum_n lambda_L(n) w_n(alpha) n^{-1} on a grid of alpha in (0, 4] (lambda_L = Liouville's function),
        with the sign pattern (Programme item 1), and beyond the grid (alpha in {5, 10, 20, 23, 24, 30, 50, 80, 120,
        150, 200, 250, 300}, J = 6, N = 60000);
  (iv-b) the signs of the residues d_j(alpha), j <= 14, on a list of alpha (Programme item 4);
  (v)   the reductions alpha = 0 -> zeta and alpha = 1 -> zst, against the monograph (c_{zst,0} of Theorem thm:zst-J(ii)
        and the certified enclosure of F_L(1) of Proposition prop:Flambda-zero).

Tail estimates (n > N, sigma = Re s, real alpha; the constants are printed in the output).  All are rigorous bounds for the
truncated series; the rounding is floating point (mpmath), not interval arithmetic.

  Direct series.  By Robbins' bounds 1/(12n+1) < theta_n < 1/(12n) (eq:theta-bounds), w_n(alpha) = exp(-alpha theta_n)
  <= exp(|alpha|/12), hence for sigma > 1
      |sum_{n>N} n^{-s} w_n(alpha)| <= exp(|alpha|/12) * Int_N^inf x^{-sigma} dx = exp(|alpha|/12) N^{1-sigma}/(sigma-1).

  Finite-J remainder series.  Put t = 1/n and theta(t) = sum_{k>=1} b_k t^{2k-1}, b_k = B_{2k}/(2k(2k-1)) (the Stirling series
  of log Gamma*(1/t)); by Binet's bound |theta(t) - Theta_K(t)| <= |b_{K+1}| t^{2K+1} for Theta_K := sum_{k<=K} b_k t^{2k-1}.
  As formal series exp(-alpha theta(t)) = sum_j d_j(alpha) t^j (Definition def:dj-alpha), and h(t) := exp(-alpha Theta_K(t))
  is an entire function whose Taylor coefficients coincide with d_j(alpha) for j <= 2K.  Hence for J <= 2K and n >= 1,
      e_{J,alpha}(n) = w_n(alpha) - sum_{j<=J} d_j(alpha) n^{-j},    |e_{J,alpha}(n)| <= C_{J,alpha} n^{-J-1},
      C_{J,alpha} := exp(|alpha| B_2) + |alpha| beta exp(|alpha|(B_1 + beta)),
      B_1 = sum_{k<=K} |b_k|,  B_2 = sum_{k<=K} |b_k| 2^{2k-1},  beta = |b_{K+1}|,
   Justification.  On the disc |t| <= 2, |Theta_K(t)| <= sum_{k<=K} |b_k| 2^{2k-1} = B_2, so |h(t)| <= exp(|alpha| B_2)
   there, and Cauchy's estimate gives |a_k| <= exp(|alpha| B_2) 2^{-k} for the Taylor coefficients a_k of h; hence for
   0 < t <= 1 the Taylor remainder of degree J satisfies
   |h(t) - sum_{j<=J} d_j(alpha) t^j| <= exp(|alpha| B_2) sum_{k>J} (t/2)^k = exp(|alpha| B_2) (t/2)^{J+1}/(1 - t/2)
   <= exp(|alpha| B_2) t^{J+1}  (first term).  For real alpha and t > 0, |exp(x) - exp(y)| <= |x - y| exp(max(x, y)) with
   x = -alpha theta(t), y = -alpha Theta_K(t) (mean value form), |theta(t)|, |Theta_K(t)| <= B_1 + beta, and Binet's bound give
   |exp(-alpha theta(t)) - h(t)| <= |alpha| beta t^{2K+1} exp(|alpha|(B_1 + beta)) <= |alpha| beta exp(|alpha|(B_1 + beta)) t^{J+1}
   for J <= 2K (second term).  Therefore, for sigma > -J,
      |sum_{n>N} n^{-s} e_{J,alpha}(n)| <= C_{J,alpha} N^{-sigma-J}/(sigma+J).

  Liouville surrogate at sigma = 1.  Since sum_n lambda_L(n) n^{-s} = zeta(2s)/zeta(s) for Re s > 1, for sigma > 1
      F_{L,alpha}(sigma) = sum_{j<=J} d_j(alpha) zeta(2(sigma+j))/zeta(sigma+j) + sum_n lambda_L(n) n^{-sigma} e_{J,alpha}(n);
  as sigma -> 1+ the term j = 0 tends to 0 (zeta(2)/zeta(1+) = 0), and the remainder is continuous at sigma = 1, so
      F_{L,alpha}(1) = sum_{j=1}^{J} d_j(alpha) zeta(2j+2)/zeta(j+1) + E_J,   |E_J - E_J^{(N)}| <= C_{J,alpha} N^{-J-1}/(J+1),
  the split of Proposition prop:Flambda-zero (there with alpha = 1, J = 1).

Usage:  python scaled_family.py          (about 3-4 minutes; the report is written to numerics/scaled_family.txt)
"""
import sys, os, math, time, platform, builtins
from fractions import Fraction
import mpmath
from mpmath import mp, mpf, mpc, exp, log, loggamma, zeta, sqrt

sys.stdout.reconfigure(encoding="utf-8")
# the report goes to stdout and, verbatim, to the file reproduced in the repository
REPORT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "scaled_family.txt")
_log = open(REPORT, "w", encoding="utf-8", newline="\n")


def print(*args, **kw):   # noqa: A001 - deliberate shadowing of the builtin
    builtins.print(*args, **kw)
    builtins.print(*args, file=_log, **kw)


DPS = 50                 # working precision (digits)
JMAX = 6                 # order of the finite-J representation (eq:zst-alpha-J) used for the reference values
KSTIR = 3                # Stirling terms kept in Theta_K; the remainder bound below is valid for J <= 2 KSTIR
N_DIRECT = 30000         # truncation of the direct series
N_SERIES = 2000          # truncation of the remainder series (finite-J) and of the Liouville remainder
N_BIG = 60000            # truncation of the beyond-the-grid scan of F_{L,alpha}(1) (alpha <= 300)

mp.dps = DPS             # set before any constant is formed (LOG2PI, EULER enter theta_n)
EULER = exp(mpf(1))
LOG2PI = log(2 * mp.pi)


def fr(q):
    """Exact rational -> mpf."""
    return mpf(q.numerator) / q.denominator


def re(x):
    return mpmath.re(x)


def fmt(x, n=20):
    if isinstance(x, mpc):
        return "%s + %s i" % (mp.nstr(x.real, n), mp.nstr(x.imag, n))
    return mp.nstr(x, n)


# =============================================================================
# Exact inverse Stirling coefficients and the polynomials d_j(alpha)
# =============================================================================
BERN = {2: Fraction(1, 6), 4: Fraction(-1, 30), 6: Fraction(1, 42), 8: Fraction(-1, 30),
        10: Fraction(5, 66), 12: Fraction(-691, 2730), 14: Fraction(7, 6)}


def bstir(k):
    """b_k = B_{2k}/(2k(2k-1)), the coefficient of t^{2k-1} in theta(t) = log Gamma*(1/t)."""
    return BERN[2 * k] / (2 * k * (2 * k - 1))


def d_exact(J):
    """d_0, ..., d_J of eq:inverse-stirling: coefficients of t^j in exp(-theta(t)), exact rational arithmetic
    (recurrence of the exponential of a power series)."""
    th = [Fraction(0)] * (J + 1)
    for k in range(1, J // 2 + 2):
        if 2 * k - 1 <= J:
            th[2 * k - 1] = bstir(k)
    e = [Fraction(0)] * (J + 1)
    e[0] = Fraction(1)
    for j in range(1, J + 1):
        e[j] = -sum(k * th[k] * e[j - k] for k in range(1, j + 1)) / j
    return e


def ser_mul(a, b, J):
    """Product of two truncated power series (lists of Fractions of length J+1)."""
    c = [Fraction(0)] * (J + 1)
    for i in range(J + 1):
        if a[i]:
            for j in range(J + 1 - i):
                if b[j]:
                    c[i + j] += a[i] * b[j]
    return c


def polymul(p, q):
    r = [Fraction(0)] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        if a:
            for j, b in enumerate(q):
                if b:
                    r[i + j] += a * b
    return r


def binom_alpha(k):
    """binom(alpha, k) = alpha(alpha-1)...(alpha-k+1)/k! as a polynomial in alpha (list of Fractions)."""
    p = [Fraction(1)]
    for i in range(k):
        p = polymul(p, [Fraction(-i), Fraction(1)])
    f = Fraction(1, math.factorial(k))
    return [c * f for c in p]


def d_alpha_polynomials(J):
    """d_j(alpha), j <= J, as polynomials in alpha (Definition def:dj-alpha):
    (sum_j d_j t^j)^alpha = sum_k binom(alpha,k) u^k with u = sum_{j>=1} d_j t^j, truncated at order J."""
    d = d_exact(J)
    u = d[:]                      # u = sum_{j>=1} d_j t^j (constant term d_0 = 1 removed below)
    u[0] = Fraction(0)
    upow = [None] * (J + 1)
    upow[0] = [Fraction(1)] + [Fraction(0)] * J
    for k in range(1, J + 1):
        upow[k] = ser_mul(upow[k - 1], u, J)
    out = [[Fraction(1)] + [Fraction(0)] * J]           # d_0(alpha) = 1 (padded to length J+1)
    for j in range(1, J + 1):
        p = [Fraction(0)] * (J + 1)
        for k in range(1, j + 1):
            c = upow[k][j]
            if c:
                bp = binom_alpha(k)
                for i, b in enumerate(bp):
                    p[i] += c * b
        out.append(p)
    return d, out


def poly_eval(p, x):
    r = mpf(0)
    for c in reversed(p):
        r = r * x + fr(c)
    return r


def poly_str(p):
    terms = []
    for k, c in enumerate(p):
        if c:
            terms.append((c, k))
    s = ""
    for c, k in terms:
        cs = str(c.numerator) if c.denominator == 1 else "%d/%d" % (c.numerator, c.denominator)
        if k == 0:
            piece = cs
        elif k == 1:
            piece = "%s*alpha" % cs
        else:
            piece = "%s*alpha^%d" % (cs, k)
        if s:
            s += (" + " if not piece.startswith("-") else " - ") + piece.lstrip("-")
        else:
            s = piece
    return s if s else "0"


def tail_const(alpha):
    """C_{J,alpha} of the module docstring, valid for every J <= 2 KSTIR."""
    B1 = sum(abs(bstir(k)) for k in range(1, KSTIR + 1))
    B2 = sum(abs(bstir(k)) * Fraction(2) ** (2 * k - 1) for k in range(1, KSTIR + 1))
    beta = abs(bstir(KSTIR + 1))
    a = abs(alpha)
    return EULER ** (a * fr(B2)) + a * fr(beta) * EULER ** (a * fr(B1 + beta))


def tail_constants_exact():
    B1 = sum(abs(bstir(k)) for k in range(1, KSTIR + 1))
    B2 = sum(abs(bstir(k)) * Fraction(2) ** (2 * k - 1) for k in range(1, KSTIR + 1))
    beta = abs(bstir(KSTIR + 1))
    return B1, B2, beta


# =============================================================================
# theta_n, weights, finite-J evaluation
# =============================================================================
def theta_table(N):
    """theta_n = log Gamma*(n), n = 1..N, from mpmath's log Gamma(n) (50 digits)."""
    return [loggamma(mpf(n)) - LOG2PI / 2 - (mpf(n) - mpf("0.5")) * log(mpf(n)) + n for n in range(1, N + 1)]


def zeta_direct(s, alpha, N, th, lnn):
    """Direct series truncated at n = N; tail bound exp(|alpha|/12) N^{1-sigma}/(sigma-1) (sigma > 1)."""
    tot = mpf(0)
    aalpha = alpha
    for n in range(1, N + 1):
        tot += exp(-s * lnn[n - 1] - aalpha * th[n - 1])
    sigma = re(s)
    tail = exp(abs(alpha) / 12) * mpf(N) ** (1 - sigma) / (sigma - 1)
    return tot, tail


def dj_values(alpha, dpoly, J):
    return [poly_eval(dpoly[j], alpha) for j in range(J + 1)]


def eJ_values(alpha, dpoly, J, N, th):
    """e_{J,alpha}(n) = w_n(alpha) - sum_{j<=J} d_j(alpha) n^{-j} for n <= N."""
    dj = dj_values(alpha, dpoly, J)
    out = []
    for n in range(1, N + 1):
        nf = mpf(n)
        pol = dj[0]
        for j in range(1, J + 1):
            pol += dj[j] * nf ** (-j)
        out.append(exp(-alpha * th[n - 1]) - pol)
    return out


def zeta_J(s, alpha, J, N, th, dpoly):
    """Finite-J representation eq:zst-alpha-J truncated at n = N:
    sum_{j<=J} d_j(alpha) zeta(s+j) + sum_{n<=N} n^{-s} e_{J,alpha}(n),  tail <= C_{J,alpha} N^{-sigma-J}/(sigma+J)."""
    dj = dj_values(alpha, dpoly, J)
    main = mpf(0)
    for j in range(J + 1):
        main += dj[j] * zeta(s + j)
    eJ = eJ_values(alpha, dpoly, J, N, th)
    rem = mpf(0)
    for n in range(1, N + 1):
        rem += exp(-s * log(mpf(n))) * eJ[n - 1]
    sigma = re(s)
    tail = tail_const(alpha) * mpf(N) ** (-sigma - J) / (sigma + J)
    return main + rem, tail


def F_L1(alpha, J, N, th, dpoly, lam):
    """F_{L,alpha}(1) = sum_{j=1}^{J} d_j(alpha) zeta(2j+2)/zeta(j+1) + E_J^{(N)},  tail <= C_{J,alpha} N^{-J-1}/(J+1)."""
    dj = dj_values(alpha, dpoly, J)
    main = mpf(0)
    for j in range(1, J + 1):
        main += dj[j] * zeta(2 * j + 2) / zeta(j + 1)
    eJ = eJ_values(alpha, dpoly, J, N, th)
    rem = mpf(0)
    for n in range(1, N + 1):
        rem += lam[n] * eJ[n - 1] / n
    tail = tail_const(alpha) * mpf(N) ** (-J - 1) / (J + 1)
    return main + rem, tail


def liouville_upto(N):
    """lambda_L(k) = (-1)^Omega(k) for k <= N (sieve of the smallest prime factor)."""
    lam = [0] * (N + 1)
    lam[1] = 1
    spf = list(range(N + 1))
    for i in range(2, int(N ** 0.5) + 1):
        if spf[i] == i:
            for j in range(i * i, N + 1, i):
                if spf[j] == j:
                    spf[j] = i
    for k in range(2, N + 1):
        lam[k] = -lam[k // spf[k]]
    return lam


# =============================================================================
if __name__ == "__main__":
    t0 = time.time()
    print("Numerical observations for the scaled Gamma-star zeta family zeta_{Gamma*,alpha}(s) (supplementary/scaled/scaled_star.tex)")
    print("Python %s, mpmath %s, %d-digit floating point (no interval arithmetic), platform %s"
          % (platform.python_version(), mpmath.__version__, DPS, platform.platform()))
    print("parameters: J = %d, K = %d (remainder bound valid for J <= 2K), N_direct = %d, N_series = %d, N_big = %d"
          % (JMAX, KSTIR, N_DIRECT, N_SERIES, N_BIG))
    mp.dps = DPS

    # ------------------------------------------------------------------ theta_n and Robbins' bounds
    t1 = time.time()
    N_THETA = max(N_DIRECT, N_BIG)
    th = theta_table(N_THETA)
    lnn = [log(mpf(n)) for n in range(1, N_DIRECT + 1)]
    print("\ntheta_n = log Gamma*(n), n <= %d: %.1f s;  theta_1 = %s  (1 - log(2 pi)/2 = %s)"
          % (N_THETA, time.time() - t1, fmt(th[0], 25), fmt(1 - LOG2PI / 2, 25)))
    ok = all(mpf(1) / (12 * n + 1) < th[n - 1] < mpf(1) / (12 * n) for n in range(1, N_THETA + 1))
    print("Robbins' bounds 1/(12n+1) < theta_n < 1/(12n) for all n <= %d (eq:theta-bounds): %s" % (N_THETA, ok))

    # ------------------------------------------------------------------ (i) weights
    print("\n(i) weights w_n(alpha) = Gamma*(n)^(-alpha) = exp(-alpha theta_n)")
    alphas_w = [Fraction(1, 2), Fraction(1), Fraction(2), Fraction(4)]
    print("  n | " + " | ".join("alpha = %-4s" % a for a in alphas_w))
    for n in range(1, 7):
        row = [exp(-fr(a) * th[n - 1]) for a in alphas_w]
        print("  %d | " % n + " | ".join("%s" % fmt(v, 16) for v in row))
    print("  w_n(0) = 1 identically (alpha = 0 gives zeta);  w_1(alpha) = (sqrt(2 pi)/e)^alpha:  %s vs %s"
          % (fmt(exp(-th[0]), 25), fmt(sqrt(2 * mp.pi) / EULER, 25)))
    w6, w2w3 = exp(-th[5]), exp(-th[1]) * exp(-th[2])
    print("  non-multiplicativity at alpha = 1 (Theorem thm:zst-J(iv)):  w_6(1) = %s,  w_2(1) w_3(1) = %s,  difference %s"
          % (fmt(w6, 16), fmt(w2w3, 16), fmt(w6 - w2w3, 8)))
    w6b, w2w3b = exp(-4 * th[5]), exp(-4 * th[1]) * exp(-4 * th[2])
    print("  non-multiplicativity at alpha = 4:                            w_6(4) = %s,  w_2(4) w_3(4) = %s,  difference %s"
          % (fmt(w6b, 16), fmt(w2w3b, 16), fmt(w6b - w2w3b, 8)))

    # ------------------------------------------------------------------ (ii) coefficients d_j(alpha)
    print("\n(ii) coefficients d_j(alpha) (Definition def:dj-alpha), exact rational arithmetic")
    d_ex, dpoly = d_alpha_polynomials(JMAX)
    monograph = [Fraction(1), Fraction(-1, 12), Fraction(1, 288), Fraction(139, 51840), Fraction(-571, 2488320)]
    print("  d_j from the Stirling series, j = 0..%d: %s" % (JMAX, [str(x) for x in d_ex]))
    print("  agreement with the monograph's d_0..d_4 (eq:inverse-stirling): %s" % (d_ex[:5] == monograph))
    ok1 = all(sum(dpoly[j]) == d_ex[j] for j in range(JMAX + 1))       # d_j(1) = sum of the coefficients = d_j
    print("  d_j(1) = d_j exactly for j = 0..%d: %s" % (JMAX, ok1))
    ok0 = all(dpoly[j][0] == 0 for j in range(1, JMAX + 1))            # d_j(0) = constant coefficient = 0
    print("  d_j(0) = 0 for j >= 1: %s" % ok0)
    claimed = {1: [Fraction(0), Fraction(-1, 12)],
               2: [Fraction(0), Fraction(0), Fraction(1, 288)],
               3: [Fraction(0), Fraction(144, 51840), Fraction(0), Fraction(-5, 51840)]}
    for j in (1, 2, 3):
        same = dpoly[j][:len(claimed[j])] == claimed[j] and all(c == 0 for c in dpoly[j][len(claimed[j]):])
        print("  d_%d(alpha) = %s   (Lemma lem:dj-alpha: %s)" % (j, poly_str(dpoly[j]), "agrees" if same else "DISAGREES"))
    for j in (4, 5, 6):
        print("  d_%d(alpha) = %s" % (j, poly_str(dpoly[j])))
    r = sqrt(mpf(144) / 5)
    print("  d_3(alpha) = 0 at alpha = 0 and at alpha = +-sqrt(144/5) = +-%.16f (Lemma lem:dj-alpha):  d_3(sqrt(144/5)) = %s"
          % (float(r), mp.nstr(poly_eval(dpoly[3], r), 3)))

    # ------------------------------------------------------------------ (ii-b) signs of the residues d_j(alpha)
    print("\n(ii-b) signs of the residues d_j(alpha), j = 1..14:")
    _, dpoly14 = d_alpha_polynomials(14)
    for a in ("0.1", "0.5", "1", "2", "4", "5", "5.3665631459994954", "6", "10", "20"):
        x = mpf(a)
        vals = [poly_eval(dpoly14[j], x) for j in range(1, 15)]
        signs = "".join("+" if v > mpf("1e-12") else ("-" if v < -mpf("1e-12") else "0") for v in vals)
        print("  alpha = %-18s  d_1..d_14: %s" % (a, signs))

    # ------------------------------------------------------------------ (ii) remainder decay e_{J,alpha}(n)
    print("\n(ii) remainder e_{J,alpha}(n) of Theorem thm:zst-alpha-J (eq:eJ-alpha): n^{J+1} |e_{J,alpha}(n)|")
    B1, B2, beta = tail_constants_exact()
    print("  constants of the bound C_{J,alpha} = exp(|alpha| B_2) + |alpha| beta exp(|alpha|(B_1+beta)) with K = %d:" % KSTIR)
    print("  B_1 = %s = %.12f,  B_2 = %s = %.12f,  beta = |b_%d| = %s = %.12f"
          % (B1, float(B1), B2, float(B2), KSTIR + 1, beta, float(beta)))
    for a in (Fraction(1, 2), Fraction(1), Fraction(2), Fraction(4)):
        print("  C_{J,%s} = %.12f" % (a, float(tail_const(fr(a)))))
    for J in (3, JMAX):
        for a in (mpf(1), mpf(4)):
            eJ = eJ_values(a, dpoly, J, 10000, th)
            C = tail_const(a)
            vals = [mpf(n) ** (J + 1) * abs(eJ[n - 1]) for n in (10, 100, 1000, 10000)]
            print("  J = %d, alpha = %s: " % (J, fmt(a, 1)) + ", ".join("n=%d: %.3e" % (n, float(v)) for n, v in zip((10, 100, 1000, 10000), vals))
                  + "   (bound C n^{-J-1}: all n^{J+1}|e_J| <= C: %s)" % all(v <= C for v in vals))

    # ------------------------------------------------------------------ (iii) direct series vs finite-J
    print("\n(iii) zeta_{Gamma*,alpha}(s): direct series against the finite-J representation (J = %d)" % JMAX)
    print("  direct tail <= exp(|alpha|/12) N^{1-sigma}/(sigma-1);  finite-J tail <= C_{J,alpha} N^{-sigma-J}/(sigma+J)")
    for a in (Fraction(1, 2), Fraction(1), Fraction(2), Fraction(4)):
        av = fr(a)
        for s in (mpf(4), mpc(4, 2)):
            zd, td = zeta_direct(s, av, N_DIRECT, th, lnn)
            zj, tj = zeta_J(s, av, JMAX, N_SERIES, th, dpoly)
            print("  alpha = %-4s s = %-9s direct = %s   finite-J = %s   |diff| = %.2e   (tails %.1e, %.1e)"
                  % (a, fmt(s, 1), fmt(zd, 22), fmt(zj, 22), float(abs(zd - zj)), float(td), float(tj)))
    print("\n  independence of J at s = 1/2 (Re s > -J for J = 1..%d), N = %d:" % (JMAX, N_SERIES))
    ref = zeta_J(mpf("0.5"), mpf(1), JMAX, N_SERIES, th, dpoly)[0]
    for J in range(1, JMAX + 1):
        v, t = zeta_J(mpf("0.5"), mpf(1), J, N_SERIES, th, dpoly)
        print("    J = %d: %s   tail %.1e   |value - J=%d value| = %.2e" % (J, fmt(v, 22), float(t), JMAX, float(abs(v - ref))))

    # ------------------------------------------------------------------ (iii) reference values
    print("\n(iii) reference values zeta_{Gamma*,alpha}(s) through the finite-J representation (J = %d, N = %d):" % (JMAX, N_SERIES))
    table = [(Fraction(1, 2), mpf(2)), (Fraction(1), mpf(2)), (Fraction(2), mpf(2)), (Fraction(4), mpf(2)),
             (Fraction(1), mpf("0.5")), (Fraction(1), mpf("-0.5"))]
    for a, s in table:
        v, t = zeta_J(s, fr(a), JMAX, N_SERIES, th, dpoly)
        print("  alpha = %-4s s = %-5s :  %s   (tail bound %.1e)" % (a, fmt(s, 1), fmt(v, 22), float(t)))

    # ------------------------------------------------------------------ (v) reductions alpha = 0, 1
    print("\n(v) reductions")
    zd, td = zeta_direct(mpf(4), mpf(0), N_DIRECT, th, lnn)
    print("  alpha = 0: direct series at s = 4 gives %s, zeta(4) = %s, |diff| = %.2e (tail %.1e)"
          % (fmt(zd, 22), fmt(zeta(4), 22), float(abs(zd - zeta(4))), float(td)))
    zj, tj = zeta_J(mpf(4), mpf(0), JMAX, N_SERIES, th, dpoly)
    print("  alpha = 0: finite-J at s = 4 gives %s (d_j(0) = 0 for j >= 1 and e_{J,0} = 0 identically: zeta by construction)" % fmt(zj, 22))
    eps_s = mpf("1e-6")
    cands = {}
    for a in (Fraction(1, 2), Fraction(1), Fraction(2), Fraction(4)):
        av = fr(a)
        fp = zeta_J(eps_s, av, JMAX, N_SERIES, th, dpoly)[0] + av / (12 * eps_s)
        fm = zeta_J(-eps_s, av, JMAX, N_SERIES, th, dpoly)[0] - av / (12 * eps_s)
        cands[a] = (fp + fm) / 2
        print("  alpha = %-4s: zeta_{Gamma*,alpha}(s) + alpha/(12 s) -> c_alpha = %s   (at s = +-1e-6, symmetric average)" % (a, fmt(cands[a], 20)))
    print("  alpha = 1 against the monograph's c_{zst,0} = -0.5398928156574044... (Theorem thm:zst-J(ii)): |diff| = %.2e"
          % float(abs(cands[Fraction(1)] + mpf("0.5398928156574044"))))

    # ------------------------------------------------------------------ (iv) F_{L,alpha}(1)
    print("\n(iv) F_{L,alpha}(1) = sum_n lambda_L(n) w_n(alpha) / n on a grid of alpha in (0, 4]  (J = %d, N = %d)" % (JMAX, N_SERIES))
    lam = liouville_upto(N_SERIES)
    assert lam[1] == 1 and lam[2] == -1 and lam[4] == 1 and lam[6] == 1 and lam[12] == -1 and lam[30] == -1
    grid = ["0.05", "0.1", "0.2", "0.3", "0.4", "0.5", "0.6", "0.7", "0.8", "0.9", "1.0", "1.1", "1.25", "1.5",
            "1.75", "2.0", "2.25", "2.5", "3.0", "3.5", "4.0"]
    vals = []
    for g in grid:
        av = mpf(g)
        v, t = F_L1(av, JMAX, N_SERIES, th, dpoly, lam)
        vals.append((av, v))
        print("  alpha = %-5s  F_{L,alpha}(1) = %s   tail %.1e   sign: %s" % (g, fmt(v, 20), float(t), "-" if v < 0 else "+"))
    neg = [float(a) for a, v in vals if v < 0]
    pos = [float(a) for a, v in vals if v > 0]
    print("  negative at alpha in %s" % neg)
    print("  positive at alpha in %s" % pos)
    dec = all(vals[i][1] > vals[i + 1][1] for i in range(len(vals) - 1))
    print("  strictly decreasing along the grid (in the order of the grid): %s" % dec)
    amin, vmin = min(vals, key=lambda p: p[1])
    amax, vmax = max(vals, key=lambda p: p[1])
    print("  minimum %s at alpha = %s;  maximum %s at alpha = %s" % (fmt(vmin, 12), fmt(amin, 3), fmt(vmax, 12), fmt(amax, 3)))
    # F_L(1) for alpha = 1 against the certified enclosure of Proposition prop:Flambda-zero
    v1, t1 = F_L1(mpf(1), JMAX, N_SERIES, th, dpoly, lam)
    lo, hi = mpf("-0.050069398299"), mpf("-0.050069398297")
    print("  alpha = 1: F_L(1) = %s, inside the certified enclosure [-0.050069398299, -0.050069398297] (Prop. prop:Flambda-zero): %s"
          % (fmt(v1, 22), bool(lo <= v1 <= hi)))
    # independence of J for F at alpha = 1 and alpha = 4
    for a in (mpf(1), mpf(4)):
        ref = F_L1(a, JMAX, N_SERIES, th, dpoly, lam)[0]
        devs = [float(abs(F_L1(a, J, N_SERIES, th, dpoly, lam)[0] - ref)) for J in (1, 2, 3, 4, 5)]
        print("  alpha = %s: |F_J - F_%d| for J = 1..5: %s" % (fmt(a, 1), JMAX, ["%.1e" % x for x in devs]))
    # leading term -alpha pi^2/180 for comparison
    print("  j=1 term d_1(alpha) zeta(4)/zeta(2) = -alpha pi^2/180 at alpha = 1: %s;  at alpha = 0.05: %s"
          % (fmt(-mp.pi ** 2 / 180, 12), fmt(-mpf("0.05") * mp.pi ** 2 / 180, 12)))
    above = [v + a * mp.pi ** 2 / 180 for a, v in vals]
    print("  F_{L,alpha}(1) + alpha pi^2/180 (excess over the j=1 term) at alpha = 0.05, 0.5, 1, 2, 4: %s"
          % ", ".join(fmt(above[grid.index(g)], 12) for g in ("0.05", "0.5", "1.0", "2.0", "4.0")))
    print("  F_{L,alpha}(1) > -alpha pi^2/180 at every grid point: %s" % all(x > 0 for x in above))

    # ------------------------------------------------------------------ (iv-b) F_{L,alpha}(1) beyond the grid
    print("\n(iv-b) F_{L,alpha}(1) beyond the grid: J = %d, N = %d (tail bound C_{J,alpha} N^{-J-1}/(J+1))" % (JMAX, N_BIG))
    lam_big = liouville_upto(N_BIG)
    big_grid = ["5", "10", "20", "23", "24", "30", "50", "80", "120", "150", "200", "250", "300"]
    big_vals = []
    for g in big_grid:
        av = mpf(g)
        v, t = F_L1(av, JMAX, N_BIG, th, dpoly, lam_big)
        big_vals.append((av, v))
        print("  alpha = %-5s  F_{L,alpha}(1) = %s   tail %.1e   sign: %s" % (g, fmt(v, 20), float(t), "-" if v < 0 else "+"))
    print("  negative at every point of the list: %s" % all(v < 0 for a, v in big_vals))
    bmin = min(big_vals, key=lambda p: p[1])
    ibig = [k for k, (a, v) in enumerate(big_vals) if a == bmin[0]][0]
    print("  minimum %s at alpha = %s;  increasing after the minimum in the list: %s"
          % (fmt(bmin[1], 12), fmt(bmin[0], 3),
             all(big_vals[k][1] < big_vals[k + 1][1] for k in range(ibig, len(big_vals) - 1))))

    print("\nAll computations done (%.1f s).  Floating-point evaluation; the tail estimates are rigorous bounds of the truncated series,"
          " the rounding is not enclosed." % (time.time() - t0))
    _log.close()
# end
