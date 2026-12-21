#!/usr/bin/env python3
"""
Chapter 2, Section sec:hurst: the shifted star eta, the two-scale defect D and the
sums over n of zst(n) - w_1  (deterministic, mpmath; 40-digit working precision,
Euler--Hasse series at 80 digits).

    zst(s,a)  = sum_{k>=0} w(k+a)/(k+a)^s          (Theorem thm:hurst-ladder)
    eta_*(s,a)= sum_{k>=0} (-1)^k w(k+a)/(k+a)^s   (Proposition prop:hurst-eta-shift, eq:hurst-eta-def)
    D(s)      = sum_{k>=1} (w(k)-w(2k))/k^s       (Proposition prop:hurst-eta, eq:hurst-D-def)
    eta_*(s)  = (1-2^{1-s}) zst(s) + 2^{1-s} D(s)  (eq:hurst-eta-D)

The finite-J ladders used are eq:hurst-J (zst), eq:hurst-eta-J (eta_*(s,a), with
eta(s,a) = 2^{-s}[zeta(s,a/2) - zeta(s,(a+1)/2)]) and eq:hurst-D-J (D), all with
J = 8; direct sums are truncated at N and completed by the tails of the
inverse-Stirling expansion w(x) = 1 + d_1/x + d_2/x^2 + d_3/x^3 + O(x^{-4}).

Checks:
  (1) eta_*(s,a) at s = 5/2 for a = 1/3, 1/2, 1:  direct alternating series (N = 2*10^5),
      the first identity of eq:hurst-eta-def (eta_*(s,a) = zst(s,a) - 2*odd), the ladder
      eq:hurst-eta-J and the Euler--Hasse series eq:hurst-eta-hasse.  NOTE: with the arguments
      (k+1+a) printed in eq:hurst-eta-hasse the series converges to eta_*(s,a+1); with arguments
      (k+a) (Euler's transformation of sum (-1)^k f(k)) it converges to eta_*(s,a).
  (2) No duplication formula (Remark rem:hurst-duplication):  eq:hurst-w2x for
      x = 1/2, 1/3, 1, 10, 100, and eq:hurst-nodup at s = 2 for a = 1, 10, 100:
      zst(s,a) - 2^{-s}[zst(s,a/2)+zst(s,(a+1)/2)] against zeta(s+1,a)/12 (and the
      direct sum of the middle expression of eq:hurst-nodup, with tails).
  (3) D(s):  ladder eq:hurst-D-J against direct summation (s = 5/2);  the identity
      eq:hurst-eta-D at s = 5/2, 1/2, -1.3, -2.7 with eta_*(s) from the Euler--Hasse series;
      D(1) from the ladder against direct summation with exact tails, and
      eta_*(1) = log 2 + D(1)  (eq:hurst-eta1).
  (4) Sums of Proposition prop:hurst-sums, Example ex:hurst-sums:  the three
      left-hand sides sum_{n>=2}(zst(n)-w_1), sum_{n>=2}(-1)^n(zst(n)-w_1),
      sum_{n>=1}(zst(2n)-w_1) through the finite-J evaluator of zst(n), and the
      right-hand sides sum_k w(k)/(k(k-1)), sum_k w(k)/(k(k+1)), sum_k w(k)/(k^2-1)
      by direct summation with the tails above;  w_1 = w(1) = sqrt(2 pi)/e.

Usage:  python ch2_hurst_eta_sums.py [N]     (N = number of direct terms, default 10^5)
"""
import sys
import time
import mpmath as mp

mp.mp.dps = 40
pi, exp, log, sqrt = mp.pi, mp.exp, mp.log, mp.sqrt
LOG2PI = log(2 * pi)

# inverse-Stirling coefficients d_j (eq:dj-asym)
J = 8
d = [mp.mpf(1), -mp.mpf(1) / 12, mp.mpf(1) / 288, mp.mpf(139) / 51840, -mp.mpf(571) / 2488320,
     -mp.mpf(163879) / 209018880, mp.mpf(5246819) / 75246796800, mp.mpf(534703531) / 902961561600,
     -mp.mpf(4483131259) / 86684309913600]
NLAD = 800          # terms of the remainder series in the ladders (Re s > -J)
NHASSE = 400        # terms of the Euler--Hasse series
DPSH = 80           # working precision of the Euler--Hasse series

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


def e_J(x):
    x = mp.mpf(x)                 # guard: int ** (-j) would silently fall back to 16-digit floats
    return w(x) - mp.fsum([d[j] * x ** (-j) for j in range(J + 1)])


# ---------------- finite-J ladders ----------------
def zst(s, a, N=NLAD):
    """eq:hurst-J, remainder series truncated after N terms (Re s > -J)."""
    return mp.fsum([d[j] * mp.zeta(s + j, a) for j in range(J + 1)]) + \
        mp.fsum([(k + a) ** (-s) * e_J(k + a) for k in range(N)])


def eta_ha(s, a):
    """eta(s,a) = sum_{k>=0} (-1)^k (k+a)^{-s} = 2^{-s}[zeta(s,a/2) - zeta(s,(a+1)/2)]."""
    return mp.mpf(2) ** (-s) * (mp.zeta(s, a / 2) - mp.zeta(s, (a + 1) / 2))


def eta_star(s, a, N=NLAD):
    """eq:hurst-eta-J: eta_*(s,a) = sum_{i<=J} d_i eta(s+i,a) + sum_k (-1)^k (k+a)^{-s} e_J(k+a)."""
    return mp.fsum([d[i] * eta_ha(s + i, a) for i in range(J + 1)]) + \
        mp.fsum([(-1) ** k * (k + a) ** (-s) * e_J(k + a) for k in range(N)])


def eta_hasse(s, a, shift, nmax=NHASSE):
    """Euler--Hasse series  sum_{n>=0} 2^{-n-1} g_n,  g_n = sum_{k<=n} (-1)^k binom(n,k) f(k),
    f(k) = (k+shift+a)^{-s} w(k+shift+a)  (difference table f[k] - f[k+1] of f).
    Euler's transformation of sum_{k>=0} (-1)^k f(k) requires shift = 0 (this gives eta_*(s,a));
    the formula eq:hurst-eta-hasse as printed in the text has shift = 1, i.e. f(k+1), which is
    the series of eta_*(s,a+1);  both are evaluated and compared with the ladder."""
    f = [(k + shift + a) ** (-s) * w(k + shift + a) for k in range(nmax + 1)]
    tot = mp.mpf(0)
    for n in range(nmax + 1):
        tot += mp.mpf(2) ** (-n - 1) * f[0]
        f = [f[k] - f[k + 1] for k in range(len(f) - 1)]
    return tot


def D_ladder(s, N=NLAD):
    """eq:hurst-D-J: D(s) = sum_{1<=j<=J} d_j (1-2^{-j}) zeta(s+j) + sum_k (e_J(k)-e_J(2k))/k^s."""
    return mp.fsum([d[j] * (1 - mp.mpf(2) ** (-j)) * mp.zeta(s + j) for j in range(1, J + 1)]) + \
        mp.fsum([(e_J(k) - e_J(2 * k)) / k ** s for k in range(1, N + 1)])


# ---------------- tails of the inverse-Stirling expansion, k > N ----------------
# w(k) = 1 + c_1/k + c_2/k^2 + c_3/k^3 + O(k^{-4});   Z(m) = zeta(m, N+1)
def T(m, Z, N):   # sum_{k>N} 1/(k^m (k-1))  = 1/N - sum_{2<=i<=m} Z(i)
    return 1 / N - mp.fsum([Z(i) for i in range(2, m + 1)])


def U(m, Z, N):   # sum_{k>N} 1/(k^m (k+1)) = sum_{i=2..m} (-1)^{m-i} Z(i) + (-1)^{m-1}/(N+1)
    return mp.fsum([(-1) ** (m - i) * Z(i) for i in range(2, m + 1)]) + (-1) ** (m - 1) / (N + 1)


def V(m, Z, N):   # sum_{k>N} 1/(k^m (k^2-1)) = (T(m) - U(m))/2  [m >= 1;  m = 0: (1/N + 1/(N+1))/2]
    return (T(m, Z, N) - U(m, Z, N)) / 2


if __name__ == "__main__":
    Ncur = int(sys.argv[1]) if len(sys.argv) > 1 else 10 ** 5
    c1, c2, c3 = d[1], d[2], d[3]
    t0 = time.time()

    print("=== (1) shifted star eta eta_*(s,a) at s = 5/2 ===")
    s = mp.mpf("2.5")
    ND = 200000
    worst = mp.mpf(0)
    for a in [mp.mpf(1) / 3, mp.mpf(1) / 2, mp.mpf(1)]:
        direct = mp.fsum([(-1) ** k * (k + a) ** (-s) * w(k + a) for k in range(ND)])
        odd = mp.fsum([(2 * m + a + 1) ** (-s) * w(2 * m + a + 1) for m in range(ND)])
        lad = eta_star(s, a)
        e1 = abs(direct - (zst(s, a) - 2 * odd))
        e2 = abs(direct - lad)
        mp.mp.dps = DPSH
        aH, sH = mp.mpf(a), mp.mpf(s)
        eh0 = eta_hasse(sH, aH, 0)
        eh1 = eta_hasse(sH, aH, 1)
        mp.mp.dps = 40
        e3 = abs(lad - eh0)
        e4 = abs(eta_star(s, a + 1) - eh1)
        worst = max(worst, e2, e3, e4)
        print(f"a={ns(a, 4):>6s}  direct(N=2e5)={ns(direct, 20)}  zst-2*odd: diff {ns(e1, 2)}"
              f"  ladder eq:hurst-eta-J: diff {ns(e2, 2)}")
        print(f"        Euler-Hasse, f(k)=(k+a)^(-s)w(k+a)           : {ns(eh0, 20)}  diff to ladder {ns(e3, 2)}")
        print(f"        Euler-Hasse as printed (k+1+a) = eta_*(s,a+1) : {ns(eh1, 20)}  diff to ladder(a+1) {ns(e4, 2)}"
              f"   [ladder eta_*(s,a+1) = {ns(eta_star(s, a + 1), 20)}]")
    ok("(1) ladder eq:hurst-eta-J, direct series and Euler--Hasse series agree to 12 digits",
       worst < mp.mpf("1e-12"), f"worst {ns(worst, 2)}")
    ok("(1) the Euler--Hasse series with the arguments (k+1+a) of eq:hurst-eta-hasse equals eta_*(s,a+1), not eta_*(s,a)",
       abs(eta_star(mp.mpf("2.5"), mp.mpf(2)) - eta_hasse(mp.mpf("2.5"), mp.mpf(1), 1)) < mp.mpf("1e-12")
       and abs(eta_star(mp.mpf("2.5"), mp.mpf(1)) - eta_hasse(mp.mpf("2.5"), mp.mpf(1), 1)) > mp.mpf("0.1"))

    print("\n=== (2) no duplication formula (Remark rem:hurst-duplication) ===")
    print("  eq:hurst-w2x:  w(2x) - w(x)^2 sqrt(x) Gamma(x)/Gamma(x+1/2),  and  8x (sqrt(x)Gamma(x)/Gamma(x+1/2) - 1) -> 1")
    worst = mp.mpf(0)
    for x in [mp.mpf(1) / 2, mp.mpf(1) / 3, mp.mpf(1), mp.mpf(10), mp.mpf(100)]:
        h = sqrt(x) * mp.gamma(x) / mp.gamma(x + mp.mpf("0.5"))
        err = abs(w(2 * x) - w(x) ** 2 * h)
        worst = max(worst, err)
        print(f"    x={ns(x, 6):>7s}  w(2x)-w(x)^2 h(x) = {ns(err, 3)}   8x (h(x)-1) = {ns(8 * x * (h - 1), 10)}")
    ok("(2) eq:hurst-w2x holds exactly", worst < mp.mpf("1e-35"), f"worst {ns(worst, 2)}")
    print("  eq:hurst-nodup at s = 2:  LHS = zst(s,a) - 2^{-s}[zst(s,a/2)+zst(s,(a+1)/2)],  RHS_1 = zeta(s+1,a)/12,")
    print("                              LHS - RHS_1 = -zeta(s+2,a)/96 + O(zeta(s+3,a))  [w(x)-w(x/2) = 1/(12x) - 1/(96x^2) - ...]")
    s = mp.mpf(2)
    ND = 100000
    for a in [mp.mpf(1), mp.mpf(10), mp.mpf(100)]:
        lhs = zst(s, a) - mp.mpf(2) ** (-s) * (zst(s, a / 2) + zst(s, (a + 1) / 2))
        rhs1 = mp.zeta(s + 1, a) / 12
        # direct:  sum_{k>=0} (w(k+a) - w((k+a)/2)) / (k+a)^s  with tail  (d_j (1-2^j))_{j>=1}
        direct = mp.fsum([(w(k + a) - w((k + a) / 2)) / (k + a) ** s for k in range(ND)])
        tail = mp.fsum([d[j] * (1 - mp.mpf(2) ** j) * mp.zeta(s + j, ND + a) for j in range(1, 5)])
        direct += tail
        q = mp.zeta(s + 2, a) / 96
        print(f"    a={ns(a, 4):>5s}  LHS={ns(lhs, 20)}  direct={ns(direct, 20)}  diff={ns(lhs - direct, 2)}"
              f"   zeta(3,a)/12={ns(rhs1, 18)}  (LHS-rhs1)/(-zeta(4,a)/96)={ns((lhs - rhs1) / (-q), 8)}")
    ok("(2) eq:hurst-nodup: LHS != 0 and LHS - zeta(3,a)/12 = -zeta(4,a)/96 (1 + O(1/a))",
       abs((zst(2, 100) - mp.mpf(2) ** (-2) * (zst(2, 50) + zst(2, mp.mpf("50.5"))) - mp.zeta(3, 100) / 12)
           / (-mp.zeta(4, 100) / 96) - 1) < mp.mpf("0.03"))

    print("\n=== (3) two-scale defect D(s) and eq:hurst-eta-D ===")
    s = mp.mpf("2.5")
    direct = mp.fsum([(w(k) - w(2 * k)) / k ** s for k in range(1, 100001)])
    direct += mp.fsum([d[j] * (1 - mp.mpf(2) ** (-j)) * mp.zeta(s + j, 100001) for j in range(1, 5)])
    print(f"  D(5/2): ladder={ns(D_ladder(s), 22)}  direct+tails={ns(direct, 22)}  diff={ns(D_ladder(s) - direct, 2)}")
    worst = mp.mpf(0)
    for s in [mp.mpf("2.5"), mp.mpf("0.5"), mp.mpf("-1.3"), mp.mpf("-2.7")]:
        mp.mp.dps = DPSH
        eh = eta_hasse(mp.mpf(s), mp.mpf(1), 0)      # sum_{k>=1} (-1)^{k-1} w(k)/k^s = eta_*(s)
        mp.mp.dps = 40
        NL = NLAD if s > -2 else 8000                  # remainder terms of the ladders (terms ~ k^{-Re s - 9})
        rhs = (1 - mp.mpf(2) ** (1 - s)) * zst(s, 1, NL) + mp.mpf(2) ** (1 - s) * D_ladder(s, NL)
        wrong = (1 - mp.mpf(2) ** (1 - s)) * zst(s, 1)
        worst = max(worst, abs(eh - rhs))
        print(f"  s={ns(s, 5):>6s}  eta_*(s) [Euler-Hasse]={ns(eh, 24)}  (1-2^(1-s))zst+2^(1-s)D={ns(rhs, 24)}"
              f"  diff={ns(eh - rhs, 2)}   classical form (1-2^(1-s))zst: {ns(wrong, 12)}  error={ns(eh - wrong, 6)}")
    ok("(3) eq:hurst-eta-D holds to 13 digits at s = 5/2, 1/2, -1.3, -2.7 (ladders with 8000 terms at s = -2.7)",
       worst < mp.mpf("1e-13"), f"worst {ns(worst, 2)}")

    N = Ncur
    Z = lambda m: mp.zeta(m, N + 1)
    D1 = mp.fsum([(w(k) - w(2 * k)) / k for k in range(1, N + 1)])
    D1 += (d[1] / 2) * Z(2) + (3 * d[2] / 4) * Z(3) + (7 * d[3] / 8) * Z(4) + (15 * d[4] / 16) * Z(5)
    D1l = D_ladder(1)
    print(f"  D(1): ladder eq:hurst-D-J = {ns(D1l, 24)}")
    print(f"        direct (N={N}) + exact tails = {ns(D1, 24)}   diff = {ns(D1l - D1, 2)}")
    print(f"        eta_*(1) = log 2 + D(1) = {ns(log(2) + D1l, 24)}")
    ok("(3) D(1) from the ladder agrees with direct summation (exact tails) to 13 digits",
       abs(D1l - D1) < mp.mpf("1e-13"), f"diff {ns(D1l - D1, 2)}")

    print(f"\n=== (4) sums over n (Proposition prop:hurst-sums, Example ex:hurst-sums), N = {N} ===")
    w1 = w(1)
    print(f"  w_1 = w(1) = {ns(w1, 21)}   sqrt(2 pi)/e = {ns(sqrt(2 * pi) / mp.e, 21)}")
    S1 = mp.fsum([zst(n, 1, 400) - w1 for n in range(2, 161)])
    S2 = mp.fsum([(-1) ** n * (zst(n, 1, 400) - w1) for n in range(2, 161)])
    S3 = mp.fsum([zst(2 * n, 1, 400) - w1 for n in range(1, 81)])
    R1 = mp.fsum([w(k) / (k * (k - 1)) for k in range(2, N + 1)]) + T(1, Z, N) + c1 * T(2, Z, N) + c2 * T(3, Z, N) + c3 * T(4, Z, N)
    R2 = mp.fsum([w(k) / (k * (k + 1)) for k in range(2, N + 1)]) + U(1, Z, N) + c1 * U(2, Z, N) + c2 * U(3, Z, N) + c3 * U(4, Z, N)
    R3 = mp.fsum([w(k) / (k * k - 1) for k in range(2, N + 1)]) + (1 / N + 1 / (N + 1)) / 2 \
        + c1 * V(1, Z, N) + c2 * V(2, Z, N) + c3 * V(3, Z, N)
    for name, L, R in [("sum_{n>=2} (zst(n)-w_1)        ", S1, R1),
                       ("sum_{n>=2} (-1)^n (zst(n)-w_1)  ", S2, R2),
                       ("sum_{n>=1} (zst(2n)-w_1)       ", S3, R3)]:
        print(f"  {name} LHS (zst(n), ladder) = {ns(L, 22)}   RHS (direct + tails) = {ns(R, 22)}   diff = {ns(L - R, 2)}")
    ok("(4) left- and right-hand sides of eq:hurst-sums agree to 13 digits",
       max(abs(S1 - R1), abs(S2 - R2), abs(S3 - R3)) < mp.mpf("1e-13"),
       f"worst {ns(max(abs(S1 - R1), abs(S2 - R2), abs(S3 - R3)), 2)}")
    print(f"\n  total {time.time() - t0:.1f} s; {fails} failure(s)")
    sys.exit(1 if fails else 0)
# end
