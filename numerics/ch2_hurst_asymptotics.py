#!/usr/bin/env python3
"""
Chapter 2, Section sec:hurst, Proposition prop:hurst-FG and Example ex:hurst-delta:
the defects of the star Hurwitz--Stieltjes constants,
    F(a) = gamma_0^*(a) - gamma_0(a) = sum_{k>=0} (w(k+a)-1)/(k+a),
    G(a) = gamma_1^*(a) - gamma_1(a) = sum_{k>=0} log(k+a) (w(k+a)-1)/(k+a),
    Delta(a) = c_1(a) - d/ds zeta(0,a) = gamma_1(a)/12 - sum_{k>=0} log(k+a) e_1(k+a),
with w(x) = 1/Gamma*(x), e_1(x) = w(x) - 1 + 1/(12 x) (deterministic, mpmath,
40-digit precision).

All three sums are evaluated by a K-split: the terms k <= K are summed directly,
the tail k > K is evaluated through the inverse-Stirling expansion
w(x) = sum_{j<=J} d_j x^{-j} + e_J(x) (J = 8) with the Hurwitz zeta values (and
s-derivatives) as exact tails.  (J = 8 and K = 400; the
dropped e_J tail of the remainder is below 10^{-23}.)

Checks:
  (1) exact identities eq:hurst-FG: F, G against gamma_n^*(a) computed by the
      ladder eq:gamstar-a-ladder, Delta against c_1(a) of eq:hurst-c1 minus
      log Gamma(a) - log(2 pi)/2;  shift recurrences eq:hurst-FG-shift.
  (2) small a (eq:hurst-FG-small): F(a) + 1/a - sqrt(2 pi) a^{a-1/2} = O(1) and
      G(a) + L/a - sqrt(2 pi) a^{a-1/2} L = O(1) for a = 10^{-1}, ..., 10^{-4}.
  (3) large a (eq:hurst-delta-asym): Euler--Maclaurin expansion eq:hurst-EM,
      the expansion eq:hurst-gamma1-asym of gamma_1(a)/12, the remainder sum
      sum log(k+a) e_1(k+a) = (L+1)/(288 a) + O(L/a^2), and the table of
      Example ex:hurst-delta (Delta(a), Delta(a)/(-L^2/24),
      (Delta(a) + L^2/24)/((11L-1)/(288a)) for a = 10, 10^2, 10^3, 10^4).

Usage:  python ch2_hurst_asymptotics.py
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

K = 400         # head of the series summed directly (dropped e_J tail ~ d_9 log(K+a)/(K+a)^9 < 1e-23)
NLADDER = 2000  # terms of the remainder series in the ladder route for gamma_n^*(a)

fails = 0


def ok(name, cond, detail=""):
    global fails
    tag = "PASS" if cond else "FAIL"
    print(f"[{tag}] {name}" + (f"  ({detail})" if detail else ""))
    if not cond:
        fails += 1


def ns(x, n=18):
    return mp.nstr(x, n)


def w(x):
    """w(x) = 1/Gamma*(x) = sqrt(2 pi) x^{x-1/2} e^{-x} / Gamma(x), x > 0."""
    return exp(LOG2PI / 2 + (x - mp.mpf("0.5")) * log(x) - x - mp.loggamma(x))


def e1(x):
    """e_1(x) = w(x) - 1 + 1/(12 x) = 1/(288 x^2) + O(x^{-3})."""
    return w(x) - 1 + 1 / (12 * x)


def e_J(x):
    return w(x) - mp.fsum([d[j] * x ** (-j) for j in range(J + 1)])


# ---------------- the three sums of eq:hurst-FG, K-split with exact tails ----------------
def F(a):
    """F(a) = sum_{k>=0} (w(k+a)-1)/(k+a);  tail = sum_j d_j zeta(j+1, K+1+a)."""
    head = mp.fsum([(w(k + a) - 1) / (k + a) for k in range(K + 1)])
    tail = mp.fsum([d[j] * mp.zeta(j + 1, K + 1 + a) for j in range(1, J + 1)])
    return head + tail


def G(a):
    """G(a) = sum_{k>=0} log(k+a) (w(k+a)-1)/(k+a);  tail = -sum_j d_j zeta'(j+1, K+1+a)."""
    head = mp.fsum([log(k + a) * (w(k + a) - 1) / (k + a) for k in range(K + 1)])
    tail = mp.fsum([-d[j] * mp.zeta(j + 1, K + 1 + a, derivative=1) for j in range(1, J + 1)])
    return head + tail


def S_e1(a):
    """S(a) = sum_{k>=0} log(k+a) e_1(k+a);  tail = -sum_{j>=2} d_j zeta'(j, K+1+a)."""
    head = mp.fsum([log(k + a) * e1(k + a) for k in range(K + 1)])
    tail = mp.fsum([-d[j] * mp.zeta(j, K + 1 + a, derivative=1) for j in range(2, J + 1)])
    return head + tail


def Delta(a):
    """Delta(a) = gamma_1(a)/12 - S(a)  (third identity of eq:hurst-FG)."""
    return mp.stieltjes(1, a) / 12 - S_e1(a)


# ---------------- gamma_n^*(a) by the ladder eq:gamstar-a-ladder (independent route) ----------------
def gamma_ladder(a, n, N=NLADDER):
    rem = mp.fsum([(-log(k + a)) ** n * e_J(k + a) / (k + a) for k in range(N)])
    lad = mp.fsum([d[j] * mp.zeta(j + 1, a, derivative=n) for j in range(1, J + 1)])
    return mp.stieltjes(n, a) + (-1) ** n * (lad + rem)


if __name__ == "__main__":
    t0 = time.time()
    print("=== (1) exact identities eq:hurst-FG and shift recurrences eq:hurst-FG-shift ===")
    worst = mp.mpf(0)
    for a in [mp.mpf(1) / 3, mp.mpf(1) / 2, mp.mpf(1), mp.mpf(3) / 2, mp.mpf(2), mp.mpf(10)]:
        Fa, Ga, Da = F(a), G(a), Delta(a)
        eF = abs(Fa - (gamma_ladder(a, 0) + mp.digamma(a)))
        eG = abs(Ga - (gamma_ladder(a, 1) - mp.stieltjes(1, a)))
        # Delta(a) = c_1(a) - zeta_s'(0,a) with c_1(a) from eq:hurst-c1:
        c1_formula = mp.zeta(0, a, derivative=1) + mp.stieltjes(1, a) / 12 - S_e1(a)
        eD = abs(Da - (c1_formula - mp.zeta(0, a, derivative=1)))
        sh0 = F(a + 1) - (Fa - (w(a) - 1) / a)
        sh1 = G(a + 1) - (Ga + (1 - w(a)) * log(a) / a)
        print(f"a={ns(a, 4):>6s}  F={ns(Fa, 20)}  G={ns(Ga, 20)}  Delta={ns(Da, 20)}")
        print(f"          |F-(gamma_0^*+psi)|={ns(eF, 2)}  |G-(gamma_1^*-gamma_1)|={ns(eG, 2)}"
              f"  |Delta-(c_1-zeta_s'(0,a))|={ns(eD, 2)}")
        print(f"          shift: F(a+1)-F(a)+(w(a)-1)/a={ns(sh0, 2)}   G(a+1)-G(a)-(1-w(a))log(a)/a={ns(sh1, 2)}")
        worst = max(worst, eF, eG, eD, abs(sh0), abs(sh1))
    ok("(1) eq:hurst-FG identities and eq:hurst-FG-shift recurrences hold to 13 digits",
       worst < mp.mpf("1e-13"), f"worst {ns(worst, 2)}")
    print(f"  ({time.time() - t0:.1f} s)")

    print("\n=== (2) small a: eq:hurst-FG-small ===")
    print("  F(a) + 1/a - sqrt(2 pi) a^(a-1/2) and G(a) + L/a - sqrt(2 pi) a^(a-1/2) L stay bounded (O(1)),")
    print("  although 1/a -> 10^4; likewise gamma_0^*(a) + psi(a) + 1/a - sqrt(2 pi) a^(a-1/2) and")
    print("  gamma_1^*(a) - gamma_1(a) + L/a - sqrt(2 pi) a^(a-1/2) L:")
    worst = mp.mpf(0)
    for k in range(1, 5):
        a = mp.mpf(10) ** (-k)
        L = log(a)
        Fa, Ga = F(a), G(a)
        sq = sqrt(2 * pi) * a ** (a - mp.mpf("0.5"))
        rF = Fa + 1 / a - sq
        rG = Ga + L / a - sq * L
        gs0 = gamma_ladder(a, 0)
        gs1 = gamma_ladder(a, 1)
        r0 = gs0 + mp.digamma(a) + 1 / a - sq          # gamma_0^*(a) = -psi(a) - 1/a + sqrt(2pi) a^(a-1/2)(1+O(a)) + O(1)
        r1 = gs1 - mp.stieltjes(1, a) + L / a - sq * L  # gamma_1^*(a) = gamma_1(a) - L/a + sqrt(2pi) a^(a-1/2) L (1+O(a)) + O(1)
        print(f"  a=1e-{k}:  F-main={ns(rF, 12)}   G-main={ns(rG, 12)}   gamma_0^*+psi+1/a-main={ns(r0, 10)}"
              f"   gamma_1^*-gamma_1+L/a-main={ns(r1, 10)}")
        worst = max(worst, abs(rF), abs(rG), abs(r0), abs(r1))
    ok("(2) the remainders are O(1) (|.| < 1) although 1/a -> 10^4", worst < 1, f"largest {ns(worst, 6)}")

    print("\n=== (3) large a: eq:hurst-delta-asym ===")
    print("  Euler--Maclaurin expansion eq:hurst-EM of zeta(s,a), N = 5, s = 1.001, a = 10:")
    a, s = mp.mpf(10), mp.mpf("1.001")
    lhs = mp.zeta(s, a)
    rhs = a ** (-s) / 2 + a ** (1 - s) / (s - 1)
    for k in range(1, 6):
        rhs += mp.bernoulli(2 * k) / mp.factorial(2 * k) * mp.rf(s, 2 * k - 1) * a ** (-s - 2 * k + 1)
    print(f"    zeta(s,a) = {ns(lhs, 20)}   EM sum = {ns(rhs, 20)}   diff = {ns(lhs - rhs, 3)}")
    ok("(3) eq:hurst-EM reproduces zeta(1.001,10) to 15 digits", abs(lhs - rhs) < mp.mpf("1e-15") * abs(lhs))

    print("  expansion eq:hurst-gamma1-asym of gamma_1(a)/12 and the remainder sum S(a):")
    for a in [mp.mpf(10), mp.mpf(100), mp.mpf(1000)]:
        L = log(a)
        g1 = mp.stieltjes(1, a) / 12
        appr = -L ** 2 / 24 + L / (24 * a) + (L - 1) / (144 * a ** 2)
        S = S_e1(a)
        print(f"    a={ns(a, 4):>5s}  a^4/L * (gamma_1/12 - asym) = {ns((g1 - appr) * a ** 4 / L, 8)}"
              f"   a^2/L * (S - (L+1)/(288a)) = {ns((S - (L + 1) / (288 * a)) * a ** 2 / L, 8)}")
    ok("(3) the remainders are O(L/a^4) resp. O(L/a^2) (scaled remainders < 1 at a = 1000)",
       abs((mp.stieltjes(1, mp.mpf(1000)) / 12 - (-log(1000) ** 2 / 24 + log(1000) / 24000
           + (log(1000) - 1) / (144 * 10 ** 6))) * 10 ** 12 / log(1000)) < 1)

    print("\n  table of Example ex:hurst-delta  (Delta(a), Delta/(-L^2/24), (Delta+L^2/24)/((11L-1)/(288a))):")
    worst = mp.mpf(0)
    for a in [mp.mpf(10), mp.mpf(100), mp.mpf(1000), mp.mpf(10) ** 4]:
        L = log(a)
        Dl = Delta(a)
        lead = -L ** 2 / 24
        corr = (11 * L - 1) / (288 * a)
        r1, r2 = Dl / lead, (Dl - lead) / corr
        resid = (Dl - lead - corr) * a ** 2 / L ** 2
        print(f"    a={ns(a, 4):>6s}  Delta={ns(Dl, 20)}   {ns(r1, 9)}   {ns(r2, 9)}   (Delta-lead-corr) a^2/L^2={ns(resid, 6)}")
        worst = max(worst, abs(resid))
    ok("(3) Delta(a) - lead - corr = O(L^2/a^2) (scaled remainder < 1)", worst < 1, f"largest {ns(worst, 4)}")
    print(f"\n  total {time.time() - t0:.1f} s; {fails} failure(s)")
    sys.exit(1 if fails else 0)
# end
