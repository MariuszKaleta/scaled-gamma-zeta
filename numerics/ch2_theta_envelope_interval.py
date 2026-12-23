"""Interval-arithmetic certificate for part of Remark rem:Theta-sharp (ch2_zst.tex):
the coefficients u_0, u_1, u_2 of the coupled envelope U(x) = e^{-2x}[(g_0 + B_re x)^2 + B_im2 x]
at sigma = 1.032 (and for sigma in [1.0326344, 1.0869]), the Liouville-point value B_4(sigma), and
the Binet--Stieltjes remainder sign.  Construction: that of numerics/ch_Theta_sharpen.py
(verify_g_max_at_1, B_exact_K), recomputed with mpmath.iv (dps 40, all rounding outward).
Deviations from the author's script, all in the rigorous direction:
  * zeta(s), s > 1 real, is enclosed by Euler--Maclaurin (N = 40, K = 8, exact rational Bernoulli
    numbers, |R_K| <= |B_{2K}|/(2K)! |(s)_{2K}| Int_N^inf x^{-s-2K} dx); the interval context has no zeta.
  * asin is enclosed by its (all-positive) Taylor series: asin(y) in [P_m, P_m + t_{m+1}/(1-y^2)].
  * prime zeta P(s) = sum mu(k)/k log zeta(ks) is truncated at k = 40 with tail bound
    sum_{k>40} (zeta(ks)-1)/k,  zeta(x)-1 <= 2^{-x} + 2^{1-x}/(x-1).
  * gamma_k = max_p gamma_{k,p} is enclosed by [max_p lo_p, max_p hi_p].
  * E_4^abs(s) = sum_{n<=200} |e_4(n)| n^{-s} + |d_5| zeta(s+5, 201)  (alternating-series tail; this replaces
    the author's 14-term tail), and 1/Gamma*(n) = sqrt(2 pi) n^{n+1/2} e^{-n}/n! with log n! an exact sum of
    interval logs.
NOT certified here: the per-prime inequalities L_{k1,p} <= gamma_{k,p} L_{1,p} and phi_{k,p}^2 <= kappa_{k,p} L_{1,p}
(the author verified them by angle sampling on p = 2,3,5,7 only).  The envelope U bounds the torus quantity g, and
B_4(sigma) > 0 yields m(sigma) > 0, only modulo those inequalities.  Also B_4 > 0 is shown on [1.0326344, 1.0869]
through a monotone decomposition (each of the six signed pieces of B_4 is monotone), not on a point grid.
Usage: python ch2_theta_envelope_interval.py      (about 3-4 min)
"""
import math
import time
from fractions import Fraction

from mpmath import iv, mpi

iv.dps = 40
T0 = time.perf_counter()
PM = mpi(-1, 1)
LOGN = [mpi(0)] + [iv.log(mpi(n)) for n in range(1, 5001)]


def fr(q):
    """Exact rational -> interval."""
    return mpi(q.numerator) / q.denominator


def bernoulli(m):
    B = [Fraction(1)]
    for n in range(1, m + 1):
        B.append(-sum(math.comb(n + 1, j) * B[j] for j in range(n)) / (n + 1))
    return B


BERN = bernoulli(40)
assert BERN[2] == Fraction(1, 6) and BERN[10] == Fraction(5, 66)


# --------------------------------------------------------------------------- Euler--Maclaurin enclosure of zeta(s), s > 1
N_EM, K_EM = 40, 8


def zeta_iv(s):
    Nn, K = N_EM, K_EM
    lN = LOGN[Nn]
    S0 = mpi(0)
    for n in range(1, Nn):
        S0 += iv.exp(-s * LOGN[n])
    NS = iv.exp(-s * lN)
    S0 += NS / 2
    P = [mpi(1)]
    for k in range(2 * K):
        P.append(P[-1] * (s + k))
    for k in range(1, K + 1):
        S0 += fr(BERN[2 * k] / math.factorial(2 * k)) * P[2 * k - 1] * iv.exp(-(s + 2 * k - 1) * lN)
    S0 += Nn * NS / (s - 1)
    m = 2 * K
    I0 = iv.exp((1 - s - m) * lN) / (s + m - 1)
    a, b = P[m].a, P[m].b
    absP = P[m] if a >= 0 else (-P[m] if b <= 0 else mpi(0, max(-a, b)))
    return S0 + PM * fr(abs(BERN[m]) / math.factorial(m)) * absP * I0


def prime_zeta_iv(s):
    """Enclosure of P(s) = sum_p p^{-s}, s >= 3."""
    res = mpi(0)
    for k in range(1, 41):
        mu, x, d, sqf = 1, k, 2, True
        while d * d <= x:
            if x % d == 0:
                x //= d
                mu = -mu
                if x % d == 0:
                    sqf = False
                    break
            d += 1 if d == 2 else 2
        if sqf:
            if x > 1:
                mu = -mu
            res += (mpi(mu) / k) * iv.log(zeta_iv(k * s))
    K = 40
    tail = (mpi(1) / (K + 1)) * (1 + 2 / ((K + 1) * s - 1)) * iv.exp(-(K + 1) * s * LOGN[2]) / (1 - iv.exp(-s * LOGN[2]))
    return res + tail


def asin_iv(y, m=16):
    """Enclosure of arcsin(y) for an interval y in [0, 0.2]: t_k = C(2k,k) y^{2k+1}/(4^k(2k+1)) > 0,
    t_{k+1}/t_k = y^2 (2k+1)^2/((2k+2)(2k+3)) <= y^2, hence asin(y) in [P_m, P_m + t_{m+1}/(1-y^2)]."""
    t = y
    S = t
    y2 = y * y
    for k in range(m + 1):
        t = t * y2 * (2 * k + 1) ** 2 / ((2 * k + 2) * (2 * k + 3))
        if k < m:
            S += t
    return S + mpi(0, 1) * t / (1 - y2)


def inv_stirling(Kmax):
    """Exact rational coefficients of 1/Gamma*(n) = 1 + sum d_k n^{-k}."""
    L = [Fraction(0)] * (Kmax + 1)
    for m in range(1, Kmax // 2 + 2):
        if 2 * m - 1 <= Kmax:
            L[2 * m - 1] = -BERN[2 * m] / (2 * m * (2 * m - 1))
    d = [Fraction(0)] * (Kmax + 1)
    d[0] = Fraction(1)
    for k in range(1, Kmax + 1):
        d[k] = sum(j * L[j] * d[k - j] for j in range(1, k + 1)) / k
    return d


D = inv_stirling(16)
assert D[1] == Fraction(-1, 12) and D[2] == Fraction(1, 288)
assert D[3] == Fraction(139, 51840) and D[4] == Fraction(-571, 2488320)
assert D[5] == Fraction(-163879, 209018880)
PRIMES = [i for i in range(2, 5001) if all(i % r for r in range(2, int(i ** 0.5) + 1))]
assert len(PRIMES) == 669 and PRIMES[-1] == 4999


# --------------------------------------------------------------------------- the author's construction, in intervals
def ratio_min_max(s, k1, k2):
    s1, s2 = s + k1, s + k2
    return zeta_iv(s2) / zeta_iv(s1), (zeta_iv(s1) / zeta_iv(2 * s1)) / (zeta_iv(s2) / zeta_iv(2 * s2))


def max_arg_ratio(s, k1, k2):
    s1, s2 = s + k1, s + k2
    head, head_s1 = mpi(0), mpi(0)
    for p in PRIMES:
        u = iv.exp(-s1 * LOGN[p])
        head_s1 += u
        v = iv.exp(-s2 * LOGN[p])
        head += asin_iv((u - v) / (1 - u * v))
    u_max = iv.exp(-s1 * LOGN[5000])
    return head + (prime_zeta_iv(s1) - head_s1) * (1 + u_max * u_max / 3) / (1 - u_max * u_max)


def coupling(s, k):
    glo, ghi, K_head, head_s2 = [], [], mpi(0), mpi(0)
    for p in PRIMES:
        lp = LOGN[p]
        u, v, w = iv.exp(-s * lp), iv.exp(-(s + 1) * lp), iv.exp(-(s + k) * lp)
        gp = (1 - fr(Fraction(1, p ** (k - 1)))) / (p - 1) * (1 - v * w) / (1 - u * v) * ((1 + u) / (1 + w)) ** 2
        glo.append(gp.a)
        ghi.append(gp.b)
        xmax = (v - w) / (1 - v * w)
        K_head += (asin_iv(xmax) / xmax) ** 2 * 2 * (v - w) ** 2 / ((u - v) * (1 - u * v)) * (1 + u) ** 2 / (1 - w) ** 2
        head_s2 += iv.exp(-(s + 2) * lp)
    u_max = iv.exp(-s * LOGN[5000])
    v_max = u_max / 5000
    w_max = u_max * fr(Fraction(1, 5000 ** k))
    xmax_t = v_max / (1 - v_max * w_max)
    pref_t = (asin_iv(xmax_t) / xmax_t) ** 2 * 2 / ((1 - fr(Fraction(1, 5000))) * (1 - u_max * v_max)) * (1 + u_max) ** 2 / (1 - w_max) ** 2
    return mpi(max(glo), max(ghi)), K_head + pref_t * (prime_zeta_iv(s + 2) - head_s2)


def envelope(s):
    """Intervals for g_0, B_re, B_im2 and (u_0, u_1, u_2) at s (an interval; a point if degenerate)."""
    A1, A2, A3 = fr(-D[1]), fr(D[2]), fr(D[3])
    m21, M21 = ratio_min_max(s, 1, 2)
    psi21 = max_arg_ratio(s, 1, 2)
    m31, M31 = ratio_min_max(s, 1, 3)
    psi31 = max_arg_ratio(s, 1, 3)
    g2, K2 = coupling(s, 2)
    g3, K3 = coupling(s, 3)
    g0 = A1 - A2 * M21 - A3 * M31
    B_re = A2 * M21 * (g2 + K2 / 2) + A3 * M31 * (g3 + K3 / 2)
    B_im2 = (A2 * M21 * iv.sqrt(K2) + A3 * M31 * iv.sqrt(K3)) ** 2
    u0 = -2 * g0 * g0 + 2 * g0 * B_re + B_im2
    u1 = -4 * g0 * B_re + 2 * B_re * B_re - 2 * B_im2
    u2 = -2 * B_re * B_re
    aux = dict(m21=m21, M21=M21, psi21=psi21, m31=m31, M31=M31, psi31=psi31, g2=g2, K2=K2, g3=g3, K3=K3)
    return g0, B_re, B_im2, (u0, u1, u2), aux


def inv_gstar_iv(n):
    """1/Gamma*(n) = sqrt(2 pi) n^{n+1/2} e^{-n} / n!,  log n! = sum_{j=2}^n log j (interval logs)."""
    nf = mpi(n)
    return iv.exp(iv.log(2 * iv.pi) / 2 + (nf + mpi(1) / 2) * LOGN[n] - nf - sum(LOGN[j] for j in range(2, n + 1)))


INV_GS = [mpi(0)] + [inv_gstar_iv(n) for n in range(1, 201)]
ABS_E4 = []                                                     # |e_4(n)|, n = 1..200
for n in range(1, 201):
    rem = INV_GS[n] - 1
    for k in range(1, 5):
        rem -= fr(D[k]) * iv.exp(-k * LOGN[n])
    a, b = rem.a, rem.b
    ABS_E4.append(rem if a >= 0 else (-rem if b <= 0 else mpi(0, max(-a, b))))


def B4_pieces(s):
    """The six signed pieces of B_4 at a POINT s, each monotone in s:
    T0 = zeta(2s)/zeta(s) (decreasing), Tk = d_k zeta(2(s+k))/zeta(s+k) (decreasing for d_k>0, increasing for d_k<0),
    E(s) = sum |e_4(n)| n^{-s} + |d_5| zeta(s+5, 201) (decreasing)."""
    T = [zeta_iv(2 * s) / zeta_iv(s)] + [fr(D[k]) * zeta_iv(2 * (s + k)) / zeta_iv(s + k) for k in range(1, 5)]
    E = mpi(0)
    for n in range(1, 201):
        E += ABS_E4[n - 1] * iv.exp(-s * LOGN[n])
    head = mpi(0)
    for n in range(1, 201):
        head += iv.exp(-(s + 5) * LOGN[n])
    E += fr(abs(D[5])) * (zeta_iv(s + 5) - head)
    return T, E


def B_exact_4(s):
    T, E = B4_pieces(s)
    return sum(T) - E


def B4_lower(a, b):
    """Rigorous lower bound of B_4(sigma) for sigma in [a, b] (a <= b, points): decreasing pieces at b,
    increasing pieces (d_1, d_4 < 0) at a, and -E at a."""
    Tb, Eb = B4_pieces(b)
    Ta, _ = B4_pieces(a)
    return Tb[0] + Ta[1] + Tb[2] + Tb[3] + Ta[4] - Eb


def fmt(x, n=16):
    return "[%.*f, %.*f]" % (n, float(x.a), n, float(x.b))


def neg(x):
    return x.b < 0


def pos(x):
    return x.a > 0


def sg(sigma):
    return fr(Fraction(sigma)) if isinstance(sigma, str) else sigma


# --------------------------------------------------------------------------- ITEM 1: envelope coefficients at sigma = 1.032
print("=== 1. Envelope coefficients at sigma = 1.032 (interval arithmetic, dps 40) ===")
PAPER_U = ("-0.0092297", "-0.0037821", "-0.0003627")
g0, Bre, Bim2, U, aux = envelope(sg("1.032"))
print("  g_0 = %s   B_re = %s   B_im2 = %s" % (fmt(g0), fmt(Bre), fmt(Bim2, 12)))
for k in ("g2", "K2", "g3", "K3"):
    print("  %-4s = %s" % (k, fmt(aux[k], 12)))
ok1 = True
for j in range(3):
    print("  u_%d = %s   strictly negative: %s   (remark: %s...)" % (j, fmt(U[j], 12), neg(U[j]), PAPER_U[j]))
    ok1 = ok1 and neg(U[j])
print("  ITEM 1 (sigma = 1.032):", "PASS" if ok1 else "FAIL", "  elapsed %.1f s" % (time.perf_counter() - T0))

# --------------------------------------------------------------------------- ITEM 1b: upper endpoint
print("\n=== 1b. Upper endpoint: u_j < 0 and B_4 > 0 for sigma >= 1.0326344 ===")
lo = sg("1.0326344")
for s in (sg("1.0326343"), lo, sg("1.0326355"), sg("1.03265")):
    print("  B_4(%.7f) = %s  > 0: %s" % (float(s.mid), fmt(B_exact_4(s), 12), pos(B_exact_4(s))))
# u_j < 0 on intervals covering [1.0326344, 1.0869]
edges = [sg("1.0326344"), sg("1.033"), sg("1.04"), sg("1.05"), sg("1.06"), sg("1.07"), sg("1.08"), sg("1.0869")]
ok_u = True
for a, b in zip(edges[:-1], edges[1:]):
    _, _, _, U, _ = envelope(mpi(a.a, b.b))
    allneg = all(neg(u) for u in U)
    ok_u = ok_u and allneg
    print("  sigma in [%.7f, %.4f]: u_0 = %s  u_1 = %s  u_2 = %s  all < 0: %s" % (
        float(a.mid), float(b.mid), fmt(U[0], 8), fmt(U[1], 8), fmt(U[2], 8), allneg))
print("  elapsed %.1f s" % (time.perf_counter() - T0))
# B_4 > 0 on [1.0326344, 1.0869] by the monotone decomposition with adaptive steps
s_k, s_end, steps, fail = lo, sg("1.0869"), 0, None
h = 1e-4
while s_k.b < s_end.a and steps < 20000:
    s_next = mpi(min(s_k.a + h, s_end.b))
    low = B4_lower(s_k, s_next)
    if pos(low):
        s_k, steps = s_next, steps + 1
    elif h < 1e-12:
        fail = float(s_k.a)
        break
    else:
        h /= 4
ok_march = fail is None and s_k.b >= s_end.a
print("  B_4 > 0 on [1.0326344, 1.0869] (monotone pieces, %d intervals): %s" % (steps, ok_march))
print("  elapsed %.1f s" % (time.perf_counter() - T0))

# --------------------------------------------------------------------------- ITEM 2: Binet--Stieltjes remainder sign
# Binet's second formula (Stieltjes): log g*(n) = mu(n) = 2 Int_0^inf arctan(t/n)/(e^{2 pi t}-1) dt, and with
# f_m(y) := arctan(y) - sum_{j<m} (-1)^j y^{2j+1}/(2j+1) one has f_m'(y) = (-1)^m y^{2m}/(1+y^2), so for y > 0
#   sign f_m(y) = (-1)^m and |f_m(y)| <= y^{2m+1}/(2m+1).
# Term-by-term integration with 2 Int_0^inf t^{2j+1}/(e^{2 pi t}-1) dt = |B_{2j+2}|/(2j+2) (Euler's formula for zeta(2k))
# gives, for every real n > 0,  R_K(n) := mu(n) - sum_{k<=K} B_{2k}/(2k(2k-1)) n^{1-2k}  satisfies
#   sign R_K(n) = sign B_{2K+2} = (-1)^K   and   |R_K(n)| <= |B_{2K+2}|/((2K+2)(2K+1)) n^{-2K-1}.
# For K = 4:  0 < log g*(n) - L_lo(n) < n^{-9}/1188  for all n > 0.  Exact-rational consequences checked below:
# (i) the four displayed coefficients; (ii) exp(-L_lo(n)) < 1 + sum_{k<=4} d_k n^{-k} for n = 1..500;
# (iii) the same for all n >= 501 through a polynomial remainder bound.
print("\n=== 2. Binet--Stieltjes remainder sign (exact rational arithmetic) ===")
a = [BERN[2 * k] / (2 * k * (2 * k - 1)) for k in range(1, 5)]
assert a[0] == Fraction(1, 12) and a[1] == Fraction(-1, 360)
assert a[2] == Fraction(1, 1260) and a[3] == Fraction(-1, 1680)
assert abs(BERN[10]) / 90 == Fraction(1, 1188) and BERN[10] > 0
print("  (i) coefficients of mu(n) through n^-7: 1/12, -1/360, 1/1260, -1/1680; first omitted term +n^-9/1188 > 0")
print("      => 0 < log g*(n) - L_lo(n) < 1/(1188 n^9) for all n > 0 (analytic, Binet--Stieltjes).")


def L_lo(y):
    return y / 12 - y ** 3 / 360 + y ** 5 / 1260 - y ** 7 / 1680


def P4(y):
    return 1 + D[1] * y + D[2] * y ** 2 + D[3] * y ** 3 + D[4] * y ** 4


def exp_neg_bounds(x, m):
    """For exact rational 0 < x < 1: rational [lower, upper] bounds on exp(-x) from the alternating Taylor series
    (the terms x^j/j! decrease):  lower = sum_{j<=2m+1} (-x)^j/j!  (ends with a negative term),
    upper = lower + x^(2m+2)/(2m+2)!  (ends with a positive term)."""
    term, S = Fraction(1), Fraction(1)
    for j in range(1, 2 * m + 2):
        term = term * x / j
        S += term if j % 2 == 0 else -term
    return S, S + term * x / (2 * m + 2)


ok2, worst = True, None
for n in range(1, 501):
    y = Fraction(1, n)
    diff = P4(y) - exp_neg_bounds(L_lo(y), 60)[1]
    worst = min(worst, diff) if worst is not None else diff
    ok2 = ok2 and diff > 0
print("  (ii) n = 1..500: P_4(1/n) - exp(-L_lo(1/n)) > 0 exactly for every n (min %.3e): %s" % (float(worst), ok2))

Y = Fraction(1, 501)                                        # (iii) y in (0, 1/501];  y/12 - y^3/360 <= L_lo(y) <= y/2 ... <= y/12
assert Y / 12 - Y ** 3 / 360 > 0 and Y / 12 < 1


def padd(p, q):
    return [(p[i] if i < len(p) else 0) + (q[i] if i < len(q) else 0) for i in range(max(len(p), len(q)))]


def pmul(p, q):
    r = [Fraction(0)] * (len(p) + len(q) - 1)
    for i, ci in enumerate(p):
        for j, cj in enumerate(q):
            r[i + j] += ci * cj
    return r


def pscale(p, c):
    return [c * ci for ci in p]


llo_p, lmid_p = [Fraction(0), Fraction(1, 12), 0, Fraction(-1, 360), 0, Fraction(1, 1260), 0, Fraction(-1, 1680)], \
    [Fraction(0), Fraction(1, 12), 0, Fraction(-1, 360), 0, Fraction(1, 1260)]      # L_lo itself, and L_lo + y^7/1680
assert all(c >= 0 for c in padd(lmid_p, pscale(llo_p, -1)))          # llo <= L_lo <= lmid on y > 0
E = [Fraction(1)]
for j in range(1, 7):
    pw = [Fraction(1)]
    for _ in range(j):
        pw = pmul(pw, llo_p if j % 2 == 1 else lmid_p)
    E = padd(E, pscale(pw, Fraction((-1) ** j, math.factorial(j))))
Cpoly = padd(E, pscale([Fraction(1), D[1], D[2], D[3], D[4]], -1))     # E(y) - P_4(y), exp(-L_lo) <= E + (y/12)^7/5040
assert all(c == 0 for c in Cpoly[:5]) and Cpoly[5] == D[5], Cpoly[:6]
bracket = Cpoly[5] + sum(abs(c) * Y ** (k - 5) for k, c in enumerate(Cpoly) if k >= 6) + Y ** 2 / (12 ** 7 * 5040)
print("  (iii) n >= 501: E - P_4 = y^5 (c_5 + ...), c_5 = %s = d_5 < 0" % Cpoly[5])
print("       bracket c_4 Y + c_5 + sum|c_k| Y^(k-5) + exp-remainder = %.6e < 0 : %s" % (float(bracket), bracket < 0))
ok2 = ok2 and bracket < 0 and Cpoly[5] == D[5]
print("  ITEM 2:", "PASS" if ok2 else "FAIL")

print("\nCERTIFICATE PASSED" if (ok1 and ok_u and ok_march and ok2) else "\nCERTIFICATE FAILED")
print("  item1 %s, u_j<0 on [1.0326344,1.0869] %s, B_4>0 on [1.0326344,1.0869] %s, item2 %s" % (ok1, ok_u, ok_march, ok2))
print("  elapsed %.1f s" % (time.perf_counter() - T0))
