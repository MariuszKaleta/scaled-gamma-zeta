#!/usr/bin/env python3
"""
Chapter 2, Section sec:hurst: the Hurwitz-type star zeta function
    zst(s,a) = sum_{k>=0} w(k+a)/(k+a)^s,      w(x) = 1/Gamma*(x),
evaluated through the finite-J ladder (Theorem thm:hurst-ladder, eq:hurst-J)
    zst(s,a) = sum_{j<=J} d_j zeta(s+j,a) + sum_{k>=0} (k+a)^{-s} e_J(k+a),
    e_J(x) = w(x) - sum_{j<=J} d_j x^{-j},

and its Laurent constants at s = 1 and at s = 0 (deterministic, mpmath, 40-digit
precision, J = 8, 96-node trapezoidal rule for the Cauchy integrals).

(A) Star Hurwitz--Stieltjes constants gamma_n^*(a), n = 0..3, defined by
        zst(s,a) = 1/(s-1) + sum_n (-1)^n gamma_n^*(a) (s-1)^n / n!
    (Proposition prop:hurst-stieltjes), computed by four independent routes:
      R1  Cauchy/Fourier coefficients of zst(s,a) - 1/(s-1) on |s-1| = r with
          r = 1/2 and r = 3/10 (both circles exclude the next pole at s = 0);
      R2  the series eq:gamstar-a-series,
          gamma_n^*(a) = gamma_n(a) + sum_k (log(k+a))^n (w(k+a)-1)/(k+a),
          summed directly for k <= K and through the ladder (exact zeta tails)
          for k > K;
      R3  the ladder eq:gamstar-a-ladder,
          gamma_n^*(a) = gamma_n(a) + (-1)^n [ sum_{1<=j<=J} d_j zeta^(n)(j+1,a)
                          + sum_k (-log(k+a))^n e_J(k+a)/(k+a) ];
      R4  the star Hermite formula eq:gamstar-a-hermite (Abel--Plana formula for
          f_a(u) = (log(u+a))^n (w(u+a)-1)/(u+a)).
    The recurrence eq:gamstar-a-recurrence,
        gamma_n^*(a+1) = gamma_n^*(a) - w(a) (log a)^n / a,
    is checked for a = 1/2 and a = 1.
        -> reproduces the table and the values quoted in Example ex:hurst-values.

(B) Laurent constants at s = 0 (Proposition prop:hurst-laurent),
        zst(s,a) = -1/(12 s) + c_0(a) + c_1(a) s + O(s^2),
    by Cauchy integration of zst(s,a) + 1/(12 s) on |s| = 3/10 and by the closed
    formulas eq:hurst-c0, eq:hurst-c1 with exact tails; the shift identities
        c_0(a+1) = c_0(a) - w(a),   c_1(a+1) = c_1(a) + w(a) log a
    are checked for a = 1/2, 1, 3/2.
        -> reproduces the table quoted in Example ex:hurst-c-values
           (and, for a = 1, c_zst,0 and c_zst,1 of Theorem thm:zst-J / Corollary cor:c1).

Usage:  python ch2_hurst_laurent.py
"""
import sys
import time
import mpmath as mp

mp.mp.dps = 40
pi, exp, log, sqrt = mp.pi, mp.exp, mp.log, mp.sqrt
LOG2PI = log(2 * pi)
II = mp.mpc(0, 1)

# inverse-Stirling coefficients d_j of w(x) = sum_j d_j x^{-j} (eq:dj-asym)
J = 8
d = [mp.mpf(1), -mp.mpf(1) / 12, mp.mpf(1) / 288, mp.mpf(139) / 51840, -mp.mpf(571) / 2488320,
     -mp.mpf(163879) / 209018880, mp.mpf(5246819) / 75246796800, mp.mpf(534703531) / 902961561600,
     -mp.mpf(4483131259) / 86684309913600]

NMAX = 3                                     # highest gamma_n^*(a) computed
NC = 96                                      # Cauchy nodes
R_BIG, R_SMALL = mp.mpf("0.5"), mp.mpf("0.3")
NCAUCHY, NLADDER = 800, 2000                  # terms of the remainder series (Cauchy resp. ladder route)
KSERIES, KHERMITE = 200, 200                   # direct head k <= K of the series resp. Hermite route
ALIST = [mp.mpf(1) / 3, mp.mpf(1) / 2, mp.mpf(1), mp.mpf(3) / 2, mp.mpf(2)]

fails = 0


def ok(name, cond, detail=""):
    global fails
    tag = "PASS" if cond else "FAIL"
    print(f"[{tag}] {name}" + (f"  ({detail})" if detail else ""))
    if not cond:
        fails += 1


def ns(x, n=20):
    return mp.nstr(x, n)


def w(x):
    """w(x) = 1/Gamma*(x) = sqrt(2 pi) x^{x-1/2} e^{-x} / Gamma(x), x > 0."""
    return exp(LOG2PI / 2 + (x - mp.mpf("0.5")) * log(x) - x - mp.loggamma(x))


def e1(x):
    """e_1(x) = w(x) - 1 + 1/(12 x) = 1/(288 x^2) + O(x^{-3})."""
    return w(x) - 1 + 1 / (12 * x)


def e_J(x):
    return w(x) - mp.fsum([d[j] * x ** (-j) for j in range(J + 1)])


def ladder(a, N):
    """Finite-J evaluator of zst(s,a) (eq:hurst-J) with the remainder series truncated
    after N terms; valid for Re s > -J.  Returns a function of s."""
    LY = [log(k + a) for k in range(N)]
    EJ = [e_J(k + a) for k in range(N)]

    def zst(s):
        return mp.fsum([d[j] * mp.zeta(s + j, a) for j in range(J + 1)]) + \
            mp.fsum([exp(-s * LY[k]) * EJ[k] for k in range(N)])
    return zst


def laurent(centre, r, residue, zst, nmax):
    """Coefficients [u^n] (zst(centre+u) - residue/u), n <= nmax, by the NC-point
    trapezoidal rule on the circle |u| = r (the pole at the centre is subtracted)."""
    g = []
    for m in range(NC):
        u = r * exp(2 * II * pi * m / NC)
        g.append(zst(centre + u) - residue / u)
    return [mp.fsum([g[m] * exp(-2 * II * pi * n * m / NC) for m in range(NC)]) / NC / r ** n
            for n in range(nmax + 1)]


def tail_zeta_deriv(a, n, K):
    """sum_{k>K} (log(k+a))^n (w(k+a)-1)/(k+a) = sum_{j>=1} d_j (-1)^n zeta^(n)(j+1, K+1+a)
    up to the (negligible) e_J tail: the exact tail of the series eq:gamstar-a-series."""
    return mp.fsum([d[j] * (-1) ** n * mp.zeta(j + 1, K + 1 + a, derivative=n)
                    for j in range(1, J + 1)])


def gamma_series(a, n, K=KSERIES):
    """Route R2: eq:gamstar-a-series, direct head and exact tail."""
    head = mp.fsum([log(k + a) ** n * (w(k + a) - 1) / (k + a) for k in range(K + 1)])
    return mp.stieltjes(n, a) + head + tail_zeta_deriv(a, n, K)


def gamma_ladder(a, n, N=NLADDER):
    """Route R3: eq:gamstar-a-ladder."""
    rem = mp.fsum([(-log(k + a)) ** n * e_J(k + a) / (k + a) for k in range(N)])
    lad = mp.fsum([d[j] * mp.zeta(j + 1, a, derivative=n) for j in range(1, J + 1)])
    return mp.stieltjes(n, a) + (-1) ** n * (lad + rem)


def gamma_hermite(a, n, K=KHERMITE):
    """Route R4: star Hermite formula eq:gamstar-a-hermite,
    gamma_n^*(a) = gamma_n(a) + f(0)/2 + Int_0^inf f(u) du + i Int_0^inf (f(it)-f(-it))/(e^{2 pi t}-1) dt,
    f(u) = (log(u+a))^n (w(u+a)-1)/(u+a).  Int_K^inf f(u) du is evaluated through the
    inverse-Stirling expansion:  Int_K^inf (log(u+a))^n (u+a)^{-j-1} du
    = sum_{i<=n} (n)_i-down (log(K+a))^{n-i} / j^{i+1}  (substitute t = log(u+a))."""
    def f(u):
        la = log(u + a)
        return la ** n * (w(u + a) - 1) / (u + a)

    def h(t):
        return (f(II * t) - f(-II * t)) / mp.expm1(2 * pi * t)

    def falling(m, i):
        r = 1
        for q in range(i):
            r *= m - q
        return r

    LK = log(K + a)
    tail = mp.fsum([d[j] * (K + a) ** (-j) * mp.fsum([falling(n, i) * LK ** (n - i) / j ** (i + 1)
                                                     for i in range(n + 1)]) for j in range(1, J + 1)])
    t0 = mp.mpf("1e-8")
    i1 = mp.quad(f, [0, 1, 10, 100, K]) + tail
    i3 = II * (mp.quad(h, [t0, mp.mpf("0.05"), 1, 5, 30]) + h(t0) * t0)
    return mp.stieltjes(n, a) + i1 + f(0) / 2 + i3


def c0_formula(a, K=KSERIES):
    """eq:hurst-c0: c_0(a) = (1/2 - a) + psi(a)/12 + sum_k e_1(k+a), with exact tail."""
    head = mp.fsum([e1(k + a) for k in range(K + 1)])
    tail = mp.fsum([d[j] * mp.zeta(j, K + 1 + a) for j in range(2, J + 1)])
    return mp.zeta(0, a) + d[1] * mp.stieltjes(0, a) + head + tail      # d_1*gamma_0(a) = psi(a)/12


def c1_formula(a, K=KSERIES):
    """eq:hurst-c1: c_1(a) = log Gamma(a) - log(2 pi)/2 + gamma_1(a)/12 - sum_k log(k+a) e_1(k+a)."""
    head = mp.fsum([log(k + a) * e1(k + a) for k in range(K + 1)])
    tail = mp.fsum([d[j] * mp.zeta(j, K + 1 + a, derivative=1) for j in range(2, J + 1)])
    return mp.zeta(0, a, derivative=1) - d[1] * mp.stieltjes(1, a) - head + tail


if __name__ == "__main__":
    t0 = time.time()
    print("=== (A) gamma_n^*(a): Cauchy coefficients (two radii), series, ladder, Hermite ===")
    GC = {}          # Cauchy values (r = 1/2)
    worst = mp.mpf(0)
    for a in ALIST:
        zc = ladder(a, NCAUCHY)
        cA = laurent(1, R_BIG, d[0], zc, NMAX)
        cB = laurent(1, R_SMALL, d[0], zc, NMAX)
        GC[a] = [mp.re((-1) ** n * mp.factorial(n) * cA[n]) for n in range(NMAX + 1)]
        gB = [mp.re((-1) ** n * mp.factorial(n) * cB[n]) for n in range(NMAX + 1)]
        print(f"a={ns(a, 4)}")
        for n in range(NMAX + 1):
            gC, gS, gL, gH = GC[a][n], gamma_series(a, n), gamma_ladder(a, n), gamma_hermite(a, n)
            errs = [abs(mp.re(g) - gC) for g in (gB[n], gS, gL, gH)]
            worst = max(worst, *errs)
            print(f"  n={n}  Cauchy r=1/2 : {ns(gC, 21)}")
            print(f"       Cauchy r=3/10: diff {ns(errs[0], 2)}   series: diff {ns(errs[1], 2)}"
                  f"   ladder: diff {ns(errs[2], 2)}   Hermite: diff {ns(errs[3], 2)}")
    print(f"  ({time.time() - t0:.1f} s)")
    ok("(A) the four routes for gamma_n^*(a) agree to at least 15 digits (all a, n <= 3)",
       worst < mp.mpf("1e-15"), f"worst |diff| = {ns(worst, 2)}")

    print("\n  table of Example ex:hurst-values:")
    print("      a       gamma_0^*(a)                 gamma_1^*(a)")
    for a in ALIST:
        print(f"      {ns(a, 4):7s}  {ns(GC[a][0], 21)}   {ns(GC[a][1], 21)}")
    a3 = ALIST[0]
    print(f"  gamma_2^*(1/3) = {ns(GC[a3][2], 21)},  gamma_3^*(1/3) = {ns(GC[a3][3], 21)}")

    w1 = w(1)
    print(f"\n  w(1) = {ns(w1, 21)}   (sqrt(2 pi)/e = {ns(sqrt(2 * pi) / mp.e, 21)})")
    g0s, g1s = GC[1], GC[2]
    rec2 = [g0s[n] - (g1s[n] + w1 * log(1) ** n) for n in range(NMAX + 1)]
    rec12 = [GC[mp.mpf(1) / 2][n] - (GC[mp.mpf(3) / 2][n] + w(mp.mpf(1) / 2) * log(mp.mpf(1) / 2) ** n
                                    / (mp.mpf(1) / 2)) for n in range(NMAX + 1)]
    print(f"  recurrence eq:gamstar-a-recurrence, a=1:   max|gamma_n^*(2)-gamma_n^*(1)+w(1)(log 1)^n| = {ns(max(abs(x) for x in rec2), 2)}")
    print(f"  recurrence eq:gamstar-a-recurrence, a=1/2: max|gamma_n^*(1/2)-gamma_n^*(3/2)-w(1/2)(log 1/2)^n/(1/2)| = {ns(max(abs(x) for x in rec12), 2)}")
    ok("(A) gamma_0^*(2) = gamma_0^*(1) - w(1) and gamma_n^*(2) = gamma_n^*(1) for n >= 1",
       abs(rec2[0]) < mp.mpf("1e-18") and max(abs(rec2[n]) for n in range(1, NMAX + 1)) < mp.mpf("1e-18"))
    ok("(A) recurrence at a = 1/2", max(abs(x) for x in rec12) < mp.mpf("1e-18"))

    print("\n=== (B) Laurent constants c_0(a), c_1(a) at s = 0 ===")
    CC = {}
    worst0 = worst1 = mp.mpf(0)
    for a in ALIST:
        zc = ladder(a, NCAUCHY)
        c = laurent(0, R_SMALL, d[1], zc, 1)
        CC[a] = (mp.re(c[0]), mp.re(c[1]))
        f0, f1 = c0_formula(a), c1_formula(a)
        dif0, dif1 = abs(CC[a][0] - f0), abs(CC[a][1] - f1)
        worst0, worst1 = max(worst0, dif0), max(worst1, dif1)
        print(f"a={ns(a, 4)}  c_0(Cauchy)={ns(CC[a][0], 21)}  c_0(formula)={ns(f0, 21)}  diff={ns(dif0, 2)}")
        print(f"        c_1(Cauchy)={ns(CC[a][1], 21)}  c_1(formula)={ns(f1, 21)}  diff={ns(dif1, 2)}")
    ok("(B) eq:hurst-c0 (formula) == Cauchy coefficient at s = 0 (13 digits)", worst0 < mp.mpf("1e-13"), f"worst {ns(worst0, 2)}")
    ok("(B) eq:hurst-c1 (formula) == Cauchy coefficient at s = 0 (12 digits)", worst1 < mp.mpf("1e-12"), f"worst {ns(worst1, 2)}")

    print("\n  table of Example ex:hurst-c-values:")
    print("      a       c_0(a)                      c_1(a)")
    for a in ALIST[1:]:
        print(f"      {ns(a, 4):7s}  {ns(CC[a][0], 20)}   {ns(CC[a][1], 20)}")
    print(f"  zeta(0,1) + log(2 pi)/2 = {ns(mp.zeta(0, 1) + LOG2PI / 2, 6)} (classical value of c_1(1) without the two corrections)")
    sh0 = [CC[a + 1][0] - (CC[a][0] - w(a)) for a in ALIST[1:3]]
    sh1 = [CC[a + 1][1] - (CC[a][1] + w(a) * log(a)) for a in ALIST[1:3]]
    print(f"  shift identities c_0(a+1) = c_0(a) - w(a), c_1(a+1) = c_1(a) + w(a) log a (a = 1/2, 1):")
    print(f"    max|c_0(a+1) - c_0(a) + w(a)| = {ns(max(abs(x) for x in sh0), 2)}   max|c_1(a+1) - c_1(a) - w(a) log a| = {ns(max(abs(x) for x in sh1), 2)}")
    ok("(B) shift identities for c_0, c_1", max(abs(x) for x in sh0 + sh1) < mp.mpf("1e-15"))
    print(f"\n  total {time.time() - t0:.1f} s; {fails} failure(s)")
    sys.exit(1 if fails else 0)
# end
