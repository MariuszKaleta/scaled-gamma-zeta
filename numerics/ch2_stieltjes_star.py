#!/usr/bin/env python3
"""
Chapter 2 analogues: classical zeta representations -> zeta_Gamma*(s).

Checks (deterministic, mpmath dps 50):
  T1  star-Stieltjes constants gamma_n^*  (Laurent coefficients at s = 1):
        zst(1+w) = 1/w + sum_n (-1)^n gamma_n^* w^n / n!
      three routes: (a) Cauchy/Fourier coefficients of the regular part,
                    (b) gamma_n^* = gamma_n + sum_k (log k)^n (1/G*(k) - 1)/k,
                    (c) Stieltjes-style limit  sum_{k<=N} (log k)^n/(k G*(k)) - (log N)^{n+1}/(n+1)
      plus the exact finite-J ladder and the reconstruction zst(1+w) by the series.
  T2  Gevrey-1 growth: gamma_n^*/n! = sum_{i<=J} d_i i^{-n-1} + O_J((J+1)^{-n})
      (radius of convergence of the Laurent series at s=1 is exactly 1).
  T3  Pole ladder kappa_n^{(j)} at s = 1-j (j = 0,1,2):
        kappa_n^{(j)} = [ d_j (-1)^n gamma_n + sum_{i<j} d_i zeta^{(n)}(1+i-j)
                          + sum_k (-log k)^n k^{j-1} e_j(k) ] / n!
      j = 1 gives c_0 (paper, -0.5398928...) and c_1, the analogue of zeta'(0).
  T4  star-eta A(s) = sum (-1)^{m-1} m^{-s}/G*(m): entire, finite-J form,
      Hasse-type globally convergent Euler transform, values at 0,-1,-2.
  T5  zst(1/2) = -(2/3) sqrt(2 pi) reproduced by the Laurent series at s=1 (w=-1/2).
  T6  star-theta vartheta_st(t) = sum e^{-pi n^2 t}/G*(n): Mellin pair with
      Lambda_*(s) = pi^{-s/2} Gamma(s/2) zst(s); small-t asymptotics with a
      log t term (double pole of Lambda_* at s = 0), no modular law.
  T8  defect D(1/2+it) = R(1/2+it) - chi(1/2+it) R(1/2-it) on the critical line (Prop. prop:D-sharp):
        sup|D| = limsup|D| = 2A with A = sum n^-1/2 (1-w_n) = -R(1/2);  mean square -> 2 S_2, S_2 = sum (1-w_n)^2/n;
        zero of D on the line near t = 10.02.
"""
import sys
import time
from fractions import Fraction
from math import factorial, prod
import mpmath as mp

mp.mp.dps = 50
pi, sqrt, exp, log, mgamma, mz = mp.pi, mp.sqrt, mp.exp, mp.log, mp.gamma, mp.zeta
SQ2PI = sqrt(2 * pi)
II = mp.mpc(0, 1)

fails = 0

def ok(name, cond, detail=""):
    global fails
    tag = "PASS" if cond else "FAIL"
    print(f"[{tag}] {name}" + (f"  ({detail})" if detail else ""))
    if not cond:
        fails += 1

def ns(x, d=20):
    return mp.nstr(x, d)

# ---------------- Nemes coefficients and inverse-Stirling d_j ----------------
C = [Fraction(1)]
for n in range(1, 16):
    s = C[n - 1] / n - sum(C[k] * C[n - k] / (k + 1) for k in range(1, n))
    C.append(Fraction(n + 1, n + 2) * s)
d = [mp.mpf(1)] + [((-1) ** m) * prod(range(1, 2 * m, 2)) * mp.mpf(C[2 * m].numerator)
                   / mp.mpf(C[2 * m].denominator) for m in range(1, 8)]
ok("d_1..d_4 = -1/12, 1/288, 139/51840, -571/2488320",
   d[1] == mp.mpf(-1) / 12 and d[2] == mp.mpf(1) / 288
   and d[3] == mp.mpf(139) / 51840 and d[4] == mp.mpf(-571) / 2488320)

# ---------------- 1/Gamma*(n), remainders e_J(n) ----------------
LOGN = [None] + [log(n) for n in range(1, 4001)]
W = [None] + [exp(0.5 * log(2 * pi) + (n + mp.mpf("0.5")) * LOGN[n] - n - mp.loggamma(1 + n))
              for n in range(1, 4001)]

def e_J(n, J):
    return W[n] - sum(d[i] * mp.power(n, -i) for i in range(J + 1))

EJ = {J: [None] + [e_J(n, J) for n in range(1, 4001)] for J in range(0, 8)}

def zst(s, J=None, N=4000):
    """Finite-J continuation: sum_{i<=J} d_i zeta(s+i) + sum_n n^{-s} e_J(n)."""
    s = mp.mpc(s)
    if J is None:
        J = max(2, int(mp.ceil(-mp.re(s))) + 4)
    tail = mp.fsum([mp.exp(-s * LOGN[n]) * EJ[J][n] for n in range(1, N + 1)])
    return mp.fsum([d[i] * mz(s + i) for i in range(J + 1)]) + tail

# ---------------- Stieltjes constants gamma_n ----------------
GAM = [mp.stieltjes(n) for n in range(0, 30)]

# =============================================================================
print("=== T1: star-Stieltjes constants gamma_n^* ===")
t0 = time.time()
# (a) Cauchy/Fourier coefficients of the regular part on |w| = r
def laurent_coeffs(j, r, M, nmax):
    """kappa_n^{(j)} = [u^n] (zst(1-j+u) - d_j/u), n < nmax, via M-point trapezoid."""
    vals = []
    for k in range(M):
        th = 2 * pi * k / M
        u = r * mp.exp(II * th)
        g = zst(1 - j + u, J=j + 5) - d[j] / u
        vals.append(g)
    out = []
    for n in range(nmax):
        tot = mp.fsum([vals[k] * mp.exp(-II * n * 2 * pi * k / M) for k in range(M)])
        out.append(tot / (M * r ** n))
    return out

r, M, NMAX = mp.mpf("0.4"), 56, 26
K0 = laurent_coeffs(0, r, M, NMAX)
gam_star = [((-1) ** n) * factorial(n) * K0[n] for n in range(NMAX)]
print(f"  Cauchy route done ({time.time()-t0:.1f} s)")

# (b) convergent correction series, truncated at N with the exact tail
#     sum_{k>N} (log k)^n (w_k-1)/k = sum_{j>=1} d_j [(−1)^n zeta^{(n)}(j+1) − sum_{k<=N} (log k)^n k^{-j-1}] + O(d_7)
NTAIL = 4000
def corr_series(n, N=NTAIL, J=6):
    return mp.fsum([(LOGN[k] ** n) * (W[k] - 1) / k for k in range(1, N + 1)]) + \
        mp.fsum([d[j] * (((-1) ** n) * mz(j + 1, derivative=n)
                         - mp.fsum([(LOGN[k] ** n) * mp.power(k, -j - 1) for k in range(1, N + 1)]))
                 for j in range(1, J + 1)])

def gam_star_series(n):
    return GAM[n] + corr_series(n)

worst = 0
for n in range(0, 10):
    a, b = gam_star[n], gam_star_series(n)
    err = abs(a - b) / (1 + abs(b))
    worst = max(worst, err)
    print(f"  n={n}: gamma_n^* = {ns(b, 22)}   gamma_n = {ns(GAM[n], 12)}   rel.diff(Cauchy) = {ns(err, 3)}")
ok("T1(b) gamma_n^* = gamma_n + sum (log k)^n (1/G*(k)-1)/k  == Cauchy coefficients (n=0..9)", worst < mp.mpf("1e-18"), f"worst {ns(worst,3)}")

# (c) Stieltjes-style limit: error ~ (log N)^n/(2N)
print("  Stieltjes-style limit  S_N - (log N)^{n+1}/(n+1):")
for n in range(0, 5):
    prev = None
    line = f"    n={n}:"
    for N in (2000, 4000):
        S = mp.fsum([(LOGN[k] ** n) * W[k] / k for k in range(1, N + 1)])
        S -= (LOGN[N] ** (n + 1)) / (n + 1)
        err = mp.re(S - gam_star[n])
        line += f"  N={N}: err*N/(log N)^n = {ns(err * N / (1 if n == 0 else LOGN[N] ** n), 6)}"
        if prev is not None:
            ratio_ok = abs(err) < abs(prev) * mp.mpf("0.2")
        prev = err
    print(line)
    ok(f"T1(c) n={n}: |S_N - div - gamma_n^*| <= 2 (log N)^n/N at N=4000", abs(err) <= 2 * (LOGN[N] ** n) / N)

# exact finite-J ladder (Gevrey-1 in J; exact for each J)
for J in (1, 2, 3):
    vals = []
    for n in range(0, 6):
        ser = mp.fsum([(( -LOGN[k]) ** n) * EJ[J][k] / k for k in range(1, 3001)])
        lad = mp.fsum([d[j] * mz(j + 1, derivative=n) for j in range(1, J + 1)])
        vals.append(GAM[n] + ((-1) ** n) * (lad + ser))
        print(f"    J={J} n={n}: ladder {ns(vals[-1], 20)}  Cauchy {ns(gam_star[n], 20)}  diff {ns(vals[-1]-gam_star[n], 3)}")

    err = max(abs(vals[n] - gam_star[n]) / (1 + abs(gam_star[n])) for n in range(6))
    # truncation tail of the remainder series: ~ |d_{J+1}| * Gamma(n+1, log N) (n=5 dominant)
    tol = 5 * abs(d[J + 1]) * mp.gammainc(6, a=mp.log(3000)) / 120
    ok(f"T1(d) finite-J ladder J={J}: gamma_n^* = gamma_n + (-1)^n[sum_{{j<=J}} d_j zeta^{{(n)}}(j+1) + sum (-log k)^n e_J(k)/k]", err < tol, f"err {ns(err,3)} <= tol {ns(tol,3)}")

# reconstruction: zst(1+w) = 1/w + sum kappa_n w^n inside the unit disk
for w in (mp.mpf("0.02"), mp.mpf("-0.3"), mp.mpf("0.1") + II * mp.mpf("0.2")):
    appr = 1 / w + mp.fsum([K0[n] * w ** n for n in range(NMAX)])
    tru = zst(1 + w)
    ok(f"T1(e) Laurent series at s=1 reproduces zst(1+w), w={ns(w,6)}", abs(appr - tru) < mp.mpf("1e-14") * (1 + abs(tru)), f"diff {ns(abs(appr-tru),3)}")

# =============================================================================
print("\n=== T2: Gevrey-1 growth gamma_n^*/n! -> d_1 = -1/12 ===")
for n in (5, 10, 15, 20, 25):
    q = gam_star[n] / factorial(n)
    j1 = (q - d[1]) * 2 ** (n + 1)
    j2 = (q - d[1] - d[2] * mp.mpf(2) ** (-n - 1)) * 3 ** (n + 1)
    print(f"  n={n}: gamma_n^*/n! = {ns(q, 16)}  (-1/12 = {ns(d[1],16)})")
    print(f"        (q-d_1)2^(n+1) -> d_2 = 1/288 = {ns(d[2],8)}: {ns(j1, 10)}    (q-d_1-d_2 2^-n-1)3^(n+1) -> d_3 = {ns(d[3],8)}: {ns(j2, 10)}")
q25 = gam_star[25] / factorial(25)
ok("T2 gamma_n^*/n! -> d_1 (|q-d_1| < 1e-9 at n=25) and next term d_2 2^{-n-1} resolved",
   abs(q25 - d[1]) < mp.mpf("1e-9") and abs((q25 - d[1]) * 2 ** 26 - d[2]) < mp.mpf("1e-6"))
print("  (gamma_n/n! -> 0 classically: Laurent series of zeta at s=1 has infinite radius;")
print("   for zst the pole at s=0 caps the radius at exactly 1.)")

# =============================================================================
print("\n=== T3: pole ladder kappa_n^{(j)} at s = 1-j ===")
K1 = laurent_coeffs(1, r, M, NMAX)
K2 = laurent_coeffs(2, r, M, 12)
ok("T3 c_0 = kappa_0^{(1)} = -0.5398928156574044... (Theorem 2.1(ii))",
   abs(K1[0] - mp.mpf("-0.5398928156574044")) < mp.mpf("1e-16"), ns(K1[0], 22))

def kappa_formula(j, n, N=3000, exact=False):
    ser = mp.fsum([((-LOGN[k]) ** n) * mp.power(k, j - 1) * EJ[j][k] for k in range(1, N + 1)])
    low = mp.fsum([d[i] * mz(1 + i - j, derivative=n) for i in range(0, j)])
    if exact:
        # tail  sum_{k>N} (-log k)^n k^{j-1} e_j(k)
        #      = sum_{i>j} d_i [ zeta^{(n)}(i+1-j) - (-1)^n sum_{k<=N} (log k)^n k^{j-i-1} ]  + O(d_8)
        ser += mp.fsum([d[i] * (mz(i + 1 - j, derivative=n)
                               - ((-1) ** n) * mp.fsum([(LOGN[k] ** n) * mp.power(k, j - i - 1) for k in range(1, N + 1)]))
                         for i in range(j + 1, 8)])
    return (d[j] * ((-1) ** n) * GAM[n] + low + ser) / factorial(n)

for j, K in ((1, K1), (2, K2)):
    worst, worst_ratio = 0, 0
    for n in range(0, 6):
        kf = kappa_formula(j, n, exact=True)
        e = abs(kf - K[n]) / (1 + abs(kf))
        worst = max(worst, e)
    ok(f"T3 kappa_n^{{({j})}} closed formula (with exact tail) == Cauchy coefficients (n=0..5)", worst < mp.mpf("1e-18"), f"worst {ns(worst,3)}")

c1 = kappa_formula(1, 1, exact=True)
# closed form c_1 = zeta'(0) + gamma_1/12 - sum_k (log k) e_1(k), tail via zeta'(i+1)
c1_closed = -mp.mpf("0.5") * log(2 * pi) + GAM[1] / 12 - mp.fsum([LOGN[k] * EJ[1][k] for k in range(1, 3001)]) \
    - mp.fsum([d[i] * (-mz(i, derivative=1) - mp.fsum([LOGN[k] * mp.power(k, -i) for k in range(1, 3001)])) for i in range(2, 8)])
ok("T3 c_1 = zeta'(0) + gamma_1/12 - sum log k e_1(k)  (both to 1e-30)", abs(c1 - c1_closed) < mp.mpf("1e-30"))
print(f"  c_1 = {ns(c1, 22)}   [zeta'(0) = -0.5 log(2 pi) = {ns(-mp.mpf('0.5')*log(2*pi), 16)}]")
print("  kappa_n^{(j)} table:")
for j, K in ((0, K0), (1, K1), (2, K2)):
    print(f"    j={j}: " + ", ".join(ns(K[n], 12) for n in range(6)))
for n in (10, 15, 20, 25):
    nxt0 = 2 * abs(d[2]) * 2 ** (-n - 1)            # next term of kappa_n^{(0)} after (-1)^n d_1
    nxt1 = 2 * abs(d[3]) * 2 ** (-n - 1)            # next term of kappa_n^{(1)} after -d_0 + (-1)^n d_2
    ok(f"T3 kappa asymptotic at n={n}: kappa_n^{{(0)}} = (-1)^n d_1 + O(2^-n), kappa_n^{{(1)}} = -d_0 + (-1)^n d_2 + O(2^-n)",
       abs(K0[n] - ((-1) ** n) * d[1]) < nxt0 and abs(K1[n] - (-d[0] + ((-1) ** n) * d[2])) < nxt1,
       f"|k0-(-1)^n d1|={ns(abs(K0[n]-((-1)**n)*d[1]),3)} (next {ns(d[2]*mp.mpf(2)**(-n-1),3)}), |k1-(-d0+(-1)^n d2)|={ns(abs(K1[n]-(-d[0]+((-1)**n)*d[2])),3)}")

# =============================================================================
print("\n=== T4: star-eta A(s) = sum (-1)^(m-1) m^-s / G*(m) ===")
def eta(s):
    return mp.altzeta(s)

def A_finiteJ(s, J=None, N=3000):
    s = mp.mpc(s)
    if J is None:
        J = max(3, int(mp.ceil(-mp.re(s))) + 4)
    return mp.fsum([d[i] * eta(s + i) for i in range(J + 1)]) + \
        mp.fsum([((-1) ** (m - 1)) * mp.exp(-s * LOGN[m]) * EJ[J][m] for m in range(1, N + 1)])

def A_hasse(s, nmax=60):
    """Euler transform: sum_n 2^{-n-1} sum_k (-1)^k C(n,k) (k+1)^{-s}/G*(k+1)."""
    s = mp.mpc(s)
    f = [mp.exp(-s * LOGN[m]) * W[m] for m in range(1, nmax + 2)]
    tot = mp.mpf(0)
    for n in range(nmax + 1):
        dif = mp.fsum([((-1) ** k) * mp.binomial(n, k) * f[k] for k in range(n + 1)])
        tot += dif / 2 ** (n + 1)
    return tot

for s in (mp.mpf(2), mp.mpf("0.5"), mp.mpf(0), mp.mpf(-1), mp.mpf("-2.5"), mp.mpf("0.3") + II * 2):
    a1, a2 = A_finiteJ(s), A_hasse(s)
    ok(f"T4 A({ns(s,8)}): Hasse-type Euler transform == finite-J form", abs(a1 - a2) < mp.mpf("1e-18") * (1 + abs(a1)), f"A = {ns(a1, 20)}, diff {ns(abs(a1-a2),3)}")
# direct alternating partial sums where they converge (s = 2, 1/2): error O(N^{-sigma})
for s, N in ((mp.mpf(2), 2000), (mp.mpf("0.5"), 4000)):
    direct = mp.fsum([((-1) ** (m - 1)) * mp.exp(-s * LOGN[m]) * W[m] for m in range(1, N + 1)])
    ok(f"T4 A({s}) direct alternating sum N={N} agrees to O(N^-sigma)", abs(direct - A_finiteJ(s)) < 3 * N ** (-s))
# structure at non-positive integers: A(-n) = q_n + d_{n+1} log 2 + eps_n
for n in (0, 1, 2):
    qn = mp.fsum([d[i] * mp.mpf(eta(i - n).real if i != n + 1 else 0) for i in range(0, n + 1)])
    qn = mp.fsum([d[i] * (1 - mp.power(2, 1 - (i - n))) * mz(i - n) for i in range(0, n + 1)])
    eps_n = mp.fsum([((-1) ** (m - 1)) * m ** n * EJ[n + 1][m] for m in range(1, 3001)])
    ok(f"T4 A(-{n}) = q_n + d_{n+1} log 2 + eps_n  (q_n rational, eps_n convergent)",
       abs(qn + d[n + 1] * log(2) + eps_n - A_finiteJ(-n)) < mp.mpf("1e-9") * (1 + abs(A_finiteJ(-n))))
    print(f"  A(-{n}) = {ns(A_finiteJ(-n), 20)} = {ns(qn, 14)} + {ns(d[n+1], 10)} log 2 + {ns(eps_n, 14)}")
print(f"  A(1) = log 2 - eta(2)/12 + sum (-1)^(m-1) e_1(m)/m = {ns(A_finiteJ(1), 20)}   (log 2 = {ns(log(2),14)})")
ok("T4 A(1) = log 2 - eta(2)/12 + sum (-1)^(m-1) e_1(m)/m",
   abs(A_finiteJ(1) - log(2) + (pi ** 2 / 12) / 12 - mp.fsum([((-1) ** (m - 1)) * EJ[1][m] / m for m in range(1, 3001)])) < mp.mpf("1e-12"))

# =============================================================================
print("\n=== T5: closed value zst(1/2) = -(2/3) sqrt(2 pi) = -sqrt(2 pi) C[1] via the series at s=1 ===")
appr = 1 / mp.mpf("-0.5") + mp.fsum([K0[n] * mp.mpf("-0.5") ** n for n in range(NMAX)])
tru = -mp.mpf(2) / 3 * SQ2PI
ok("T5 sum_{n<26} kappa_n (-1/2)^n - 2 = -(2/3) sqrt(2 pi)  (tail ~ (1/12) 2^{-26})", abs(appr - tru) < mp.mpf("1e-8"), f"diff {ns(abs(appr-tru),3)}")
# upper branch rational moments through the series? no: direct check zst(3/2+m) = sqrt(2 pi) M_m for m=0
ok("T5 zst(3/2) = sqrt(2 pi) (M_0 = 1)", abs(zst(mp.mpf("1.5")) - SQ2PI) < mp.mpf("1e-18"), ns(zst(mp.mpf("1.5")) - SQ2PI, 3))

# =============================================================================
print("\n=== T6: star-theta vartheta_st(t) = sum e^{-pi n^2 t}/G*(n): Mellin pair with Lambda_*(s) = pi^{-s/2} Gamma(s/2) zst(s) ===")
def theta_star(t):
    nmax = int(mp.ceil(mp.sqrt(50 / (pi * t)))) + 2
    return mp.fsum([W[n] * mp.exp(-pi * n * n * t) for n in range(1, nmax + 1)])

# Lambda_*(s) has simple poles at s = 1-2l (l>=0), double poles at s = -2m (m>=0); with the
# Jacobian 1/2 of Mellin inversion, vartheta_st(t) ~ 1/2 sum_l alpha_l t^{l-1/2} + sum_m t^m (B_m - A_m log t)
def alpha_l(l):
    return mp.power(pi, l - mp.mpf("0.5")) * mgamma(mp.mpf("0.5") - l) * d[2 * l]

def kappa0(j):
    """kappa_0^{(j)} = constant term of zst at s = 1-j (Cauchy on |u| = 0.4)."""
    vals = [zst(1 - j + r * mp.exp(2j * pi * k / M), J=min(j + 5, 6)) - d[j] / (r * mp.exp(2j * pi * k / M)) for k in range(M)]
    return mp.re(mp.fsum(vals) / M)

KAP0 = {j: kappa0(j) for j in (1, 3)}
def A_m(m):
    return mp.power(pi, m) * ((-1) ** m) * d[2 * m + 1] / (2 * factorial(m))

def B_m(m):
    return mp.power(pi, m) * ((-1) ** m) / factorial(m) * (KAP0[2 * m + 1] + (mp.digamma(m + 1) - mp.log(pi)) * d[2 * m + 1] / 2)

c0 = mp.mpf("-0.5398928156574044213258")
ok("T6 kappa_0^{(3)} via Cauchy is finite and the constant term of zst at s=-2 agrees with its ladder formula",
   abs(KAP0[3] - kappa_formula(3, 0, exact=True)) < mp.mpf("1e-15"), ns(KAP0[3], 20))
print(f"  alpha_0/2 = {ns(alpha_l(0)/2, 12)}, alpha_1/2 = {ns(alpha_l(1)/2, 12)}  (-pi/288 = {ns(-pi/288, 12)})")
print(f"  A_0 = {ns(A_m(0), 12)} (-1/24 = {ns(-mp.mpf(1)/24, 12)}),  B_0 = {ns(B_m(0), 20)}  (c_0 + (gamma+log pi)/24 = {ns(c0 + (mp.euler + mp.log(pi))/24, 20)})")
worst = 0
trend = []
for ts in ("1e-2", "1e-3", "1e-4"):
    t = mp.mpf(ts)
    th = theta_star(t)
    appr = alpha_l(0) / 2 * t ** mp.mpf("-0.5") + t ** 0 * (B_m(0) - A_m(0) * log(t)) + alpha_l(1) / 2 * t ** mp.mpf("0.5") \
        + t * (B_m(1) - A_m(1) * log(t))
    resid = (th - appr) / (alpha_l(2) / 2 * t ** mp.mpf("1.5"))       # should -> 1 (next term: simple pole at s=-3)
    trend.append(resid)
    worst = max(worst, abs(resid - 1))
    print(f"  t={ts}: vartheta={ns(th, 20)}  vartheta*sqrt(t)={ns(th*mp.sqrt(t), 12)}  (vartheta-6 terms)/(alpha_2/2 t^3/2) = {ns(resid, 8)}")
ok("T6 small-t expansion: 1/2 t^-1/2 + (1/24) log t + c_0 + (gamma+log pi)/24 - (pi/288) t^1/2 + t(B_1 - A_1 log t) + O(t^3/2)",
   trend[-1] < 1.2 and trend[0] > trend[1] > trend[2] > 1, f"resid/next-term -> 1: {', '.join(ns(x, 4) for x in trend)}")
# no modular law: classically theta_*(t) - 1/2 t^-1/2 -> -1/2 (finite); here vartheta(t) - 1/2 t^-1/2 ~ (1/24) log t -> -infinity
rat = (theta_star(mp.mpf("1e-6")) - mp.mpf("0.5") * mp.mpf("1e-6") ** mp.mpf("-0.5") - B_m(0)) / log(mp.mpf("1e-6"))
ok("T6 no modular law: (vartheta(t) - 1/2 t^-1/2 - B_0)/log t -> 1/24 (classically theta_* - 1/2 t^-1/2 -> -1/2)", abs(rat - mp.mpf(1) / 24) < mp.mpf("1e-5"), ns(rat, 10))
# the classical analogue with the same code (w_n = 1) for calibration
th_c = mp.fsum([mp.exp(-pi * n * n * mp.mpf("1e-4")) for n in range(1, 400)])
ok("T6 classical calibration: theta_*(t) - 1/2 t^-1/2 -> -1/2", abs(th_c - mp.mpf("0.5") * 100 + mp.mpf("0.5")) < mp.mpf("1e-6"), ns(th_c, 15))
print(f"  total time {time.time()-t0:.1f} s")

# =============================================================================
print("\n=== T7: prime-counting analog, functional equation with defect, Hadamard remark ===")
N7 = 3000
# R(s) with exact Stirling tail:  sum_{n<=N} n^-s (w_n-1) + sum_{1<=j<=7} d_j [zeta(s+j) - sum_{n<=N} n^{-s-j}]
def R_exact(s, N=N7):
    s = mp.mpc(s)
    val = mp.fsum([(W[n] - 1) * mp.exp(-s * LOGN[n]) for n in range(1, N + 1)])
    for j in range(1, 8):
        inner = mp.fsum([mp.exp(-(s + j) * LOGN[n]) for n in range(1, N + 1)])
        val += d[j] * (mz(s + j) - inner)
    return val

w1 = W[1]
# c_n = Lambda_a(n)/log n = Dirichlet coefficients of log(zst/w_1) = log_*(A), A_n = w_n/w_1:
#   log(1+z) = sum_k (-1)^{k+1} z^{*k}/k (Dirichlet convolution), z = A - delta_1.
A7 = [None] + [W[n] / w1 for n in range(1, N7 + 1)]
z7 = [mp.mpf(0)] * (N7 + 1)
for n in range(2, N7 + 1):
    z7[n] = A7[n]
c7 = [mp.mpf(0)] * (N7 + 1)
conv = z7[:]
k, sign = 1, 1
while 2 ** k <= N7:
    for n in range(2 ** k, N7 + 1):
        if conv[n] != 0:
            c7[n] += sign * conv[n] / k
    nxt = [mp.mpf(0)] * (N7 + 1)
    for m in range(2 ** k, N7 + 1):
        if conv[m] != 0:
            for r in range(2 * m, N7 + 1, m):
                nxt[r] += conv[m] * z7[r // m]
    conv = nxt
    k += 1
    sign = -sign
# (i) log(zst(s)/w_1) = sum_{n>=2} c_n n^-s   (tail ~ Gamma*(1) sum_{p>N} p^-s)
for s in (mp.mpf(3), mp.mpf(4)):
    lhs = mp.log(zst(s) / w1)
    rhs = mp.fsum([c7[n] * mp.exp(-s * LOGN[n]) for n in range(2, N7 + 1)])
    ok(f"T7(i) log(zst(s)/w_1) == sum c_n n^-s at s={s}", abs(lhs - rhs) < mp.mpf(10) * mp.mpf(N7) ** (1 - s), f"diff {ns(lhs - rhs, 3)}")
# (ii) c_p = Gamma*(1)/Gamma*(p) exactly;  c_{p^2} = A_{p^2} - A_p^2/2
worst = 0
for p in (2, 3, 5, 7, 11, 13, 37, 53):
    worst = max(worst, abs(c7[p] - A7[p]))
    worst = max(worst, abs(c7[p * p] - (A7[p * p] - A7[p] ** 2 / 2)))
ok("T7(ii) c_p = A_p = Gamma*(1)/Gamma*(p) and c_{p^2} = A_{p^2} - A_p^2/2 exactly", worst < mp.mpf("1e-40"), f"worst {ns(worst,3)}")
print(f"  c_p -> Gamma*(1) = {ns(1 / w1, 12)};  c_2={ns(c7[2],10)}, c_4={ns(c7[4],10)}, c_6={ns(c7[6],10)}, c_12={ns(c7[12],10)}")
# (iii) U = log(zst/(w_1 zeta)) regular at s = 1 with U(1) = log(1/w_1);  -U' = -zst'/zst + zeta'/zeta
U = lambda s: mp.log(zst(s) / (w1 * mz(s)))
eps = mp.mpf("1e-25")
U1 = mp.log(zst(1 + eps, J=2) / (w1 * mz(1 + eps)))
ok("T7(iii) U(s) -> log(1/w_1) = 1 - log(2 pi)/2 as s -> 1", abs(U1 - log(1 / w1)) < mp.mpf("1e-18"), ns(U1, 22))
for s in (mp.mpf(3), mp.mpf(4)):
    val = -mp.diff(zst, s) / zst(s) + mp.diff(mz, s) / mz(s)
    ok(f"T7(iii) -U'(s) = -zst'/zst + zeta'/zeta at s={s}", abs(-mp.diff(U, s) - val) < mp.mpf("1e-18") * (1 + abs(val)), f"diff {ns(-mp.diff(U, s) - val, 3)}")
print(f"  U(1) = log(1/w_1) = {ns(log(1 / w1), 22)}")
print(f"  -R(1/2) = zeta(1/2) + (2/3) sqrt(2 pi) = {ns(mz(mp.mpf('0.5')) + mp.mpf(2) / 3 * SQ2PI, 22)}")
# U(s) = sum_{n>=2} b_n n^-s,  b_n = c_n - Lambda(n)/log n  (Lambda(n)/log n = 1/k on n = p^k, else 0)
def ppow(n):
    """(is n a prime power, k)"""
    m, p = n, 2
    while p * p <= m:
        if m % p == 0:
            k = 0
            while m % p == 0:
                m //= p
                k += 1
            return (m == 1, k)
        p += 1
    return (True, 1)
b7 = [mp.mpf(0)] * (N7 + 1)
for n in range(2, N7 + 1):
    isp, kk = ppow(n)
    b7[n] = c7[n] - (mp.mpf(1) / kk if isp else 0)
print(f"  Q(N) = sum_{{n<=N}} (c_n - Lambda(n)/log n) at N={N7}: {ns(mp.fsum(b7[2:]), 10)}")
for s in (mp.mpf(3), mp.mpf(4)):
    lhs = U(s) - mp.fsum([b7[n] * mp.exp(-s * LOGN[n]) for n in range(2, N7 + 1)])
    ok(f"T7(iii) U(s) == sum b_n n^-s (no constant term) at s={s}", abs(lhs) < mp.mpf(10) * mp.mpf(N7) ** (1 - s), f"diff {ns(lhs, 3)}")

# --- functional equation with defect:  zst(s) - chi(s) zst(1-s) = R(s) - chi(s) R(1-s),  0 < Re s < 1
chi = lambda s: mp.power(pi, s - mp.mpf("0.5")) * mgamma((1 - s) / 2) / mgamma(s / 2)
BND = 2 * (mz(mp.mpf("0.5")) + mp.mpf(2) / 3 * SQ2PI)
worst = 0
for s in (mp.mpf("0.5") + 10j, mp.mpf("0.5") + mp.mpf("0.3") * II, mp.mpf("0.3") + 2j, mp.mpf("0.75") + 1j, mp.mpf("0.5") + 40j):
    lhs = zst(s, J=3) - chi(s) * zst(1 - s, J=3)
    rhs = R_exact(s) - chi(s) * R_exact(1 - s)
    worst = max(worst, abs(lhs - rhs) / (1 + abs(rhs)))
    if mp.re(s) == mp.mpf("0.5"):
        ok(f"T7(iv) |D(1/2+{ns(mp.im(s),3)}i)| <= 2|R(1/2)| = {ns(BND,8)}", abs(rhs) <= BND, f"|D|={ns(abs(rhs),8)}")
ok("T7(iv) zst(s) - chi(s) zst(1-s) = R(s) - chi(s) R(1-s)  (defect identity, 0 < Re s < 1)", worst < mp.mpf("1e-15"), f"worst {ns(worst,3)}")
D_half = R_exact(mp.mpf("0.5")) - chi(mp.mpf("0.5")) * R_exact(mp.mpf("0.5"))
ok("T7(iv) D(1/2) = 0", abs(D_half) < mp.mpf("1e-30"), ns(D_half, 3))
ok("T7(iv) |chi(1/2+it)| = 1", abs(abs(chi(mp.mpf("0.5") + 40j)) - 1) < mp.mpf("1e-30") and abs(chi(mp.mpf("0.5")) - 1) < mp.mpf("1e-40"))
print(f"  D(1/2+10i) = {ns(R_exact(mp.mpf('0.5') + 10j) - chi(mp.mpf('0.5') + 10j) * R_exact(mp.mpf('0.5') - 10j), 12)}")
# --- Hadamard remark: xi_*(s) = zst(s)/Gamma(s-1) entire with xi_*(1-j) = (-1)^j j! d_j
for j in (1, 2, 3):
    epsj = mp.mpf("1e-20")
    val = zst(1 - j + epsj, J=j + 3) / mgamma(-j + epsj)
    ok(f"T7(v) xi_*(1-{j}) = (-1)^{j} {j}! d_{j}", abs(val - (-1) ** j * factorial(j) * d[j]) < mp.mpf("1e-12") * abs(val), ns(val, 15))
# --- growth of d_j:  |d_j| (2 pi)^j / j! -> 1  and the period-4 sign law (Nemes recurrence to n = 60)
C60 = [Fraction(1)]
for n in range(1, 61):
    s_ = C60[n - 1] / n - sum(C60[k] * C60[n - k] / (k + 1) for k in range(1, n))
    C60.append(Fraction(n + 1, n + 2) * s_)
d30 = [((-1) ** m) * prod(range(1, 2 * m, 2)) * mp.mpf(C60[2 * m].numerator) / mp.mpf(C60[2 * m].denominator) for m in range(1, 31)]
rat = [abs(d30[m - 1]) * (2 * pi) ** m / factorial(m) for m in range(1, 31)]
print("  |d_j| (2 pi)^j / j!  for j = 1,2,5,10,20,30: " + ", ".join(ns(rat[j - 1], 6) for j in (1, 2, 5, 10, 20, 30)))
print("  (j <= 30) log|d_j| - log(j! (2 pi)^-j): " + ", ".join(ns(mp.log(abs(d30[j - 1])) - (mp.loggamma(j + 1) - j * mp.log(2 * pi)), 5) for j in (10, 20, 30)))
ok("T7(vi) |d_j| is of factorial scale: log|d_j| - log(j!(2pi)^-j) = O(log j), |d_j| -> infinity, sgn(d_j) = (-1)^{floor(j/2)+1}",
   all(abs(mp.log(abs(d30[j - 1])) - (mp.loggamma(j + 1) - j * mp.log(2 * pi))) < 3 * mp.log(j + 1) for j in range(10, 31)) and abs(d30[29]) > 1 and
   all((d30[m - 1] > 0) == (((-1) ** (m // 2 + 1)) == 1) for m in range(1, 31)), f"|d_30|={ns(abs(d30[29]),6)}")
# the pole series sum_j d_j/(s-1+j) diverges: partial sums at s = 0.37
S = {}
for J in (11, 19, 29):
    S[J] = mp.fsum([d30[j - 1] / (mp.mpf("0.37") - 1 + j) for j in range(1, J + 1)])
    print(f"  partial sum sum_{{j<={J}}} d_j/(s-1+j) at s=0.37: {ns(S[J], 10)}")
ok("T7(vi) sum_j d_j/(s-1+j) diverges (|S_29| > 1e3 |S_11|)", abs(S[29]) > 1000 * abs(S[11]))

# --- T8: defect D(1/2+it) = R(1/2+it) - chi(1/2+it) R(1/2-it) on the critical line  (Prop. prop:D-sharp, Ch. 2b)
#   sup |D| = limsup |D| = 2A, A = sum n^-1/2 (1 - w_n) = -R(1/2);  (1/T) int_0^T |D|^2 dt -> 2 S_2,  S_2 = sum (1-w_n)^2 / n
A9 = -R_exact(mp.mpf("0.5"))
ok("T8(i) A = -R(1/2) = 0.210731007611...,  2A = 0.421462015222...", abs(2 * A9 - mp.mpf("0.4214620152221604")) < mp.mpf("1e-16"), ns(A9, 20))
# S_2 with Stirling tail: (1-w_n)^2 = sum_j c_j n^-j, c_j = sum_{i+l=j} d_i d_l,  tail_j = c_j zeta(j+1, N+1)
CS = [None] + [sum(d[i] * d[j - i] for i in range(1, j)) for j in range(1, 8)]
N9 = 3000
S2 = mp.fsum([(1 - W[n]) ** 2 / n for n in range(1, N9 + 1)]) + mp.fsum([CS[j] * mp.zeta(j + 1, N9 + 1) for j in range(2, 8)])
ok("T8(ii) S_2 = sum (1-w_n)^2/n = 0.007404021966...,  2 S_2 = 0.014808043932...", abs(2 * S2 - mp.mpf("0.0148080439325")) < mp.mpf("1e-12"), f"S2 = {ns(S2, 18)}, RMS -> {ns(mp.sqrt(2 * S2), 8)}")
def Dline(t, N=N7):
    s = mp.mpf("0.5") + 1j * t
    return R_exact(s, N) - chi(s) * R_exact(mp.conj(s), N)
ok("T8(iii) |chi(1/2+it)| = 1 (t = 0.3, 7.5, 300)", all(abs(abs(chi(mp.mpf("0.5") + 1j * t)) - 1) < mp.mpf("1e-40") for t in (mp.mpf("0.3"), mp.mpf("7.5"), mp.mpf(300))))
def MS(T, h, N=1000):
    with mp.workdps(20):
        return mp.fsum([abs(Dline(h * k, N)) ** 2 for k in range(0, int(T / h) + 1)]) * h / T
ms100a, ms100b, ms200 = MS(mp.mpf(100), mp.mpf("0.25")), MS(mp.mpf(100), mp.mpf("0.125")), MS(mp.mpf(200), mp.mpf("0.25"))
ok("T8(iv) mean square (1/T) int_0^T |D(1/2+it)|^2 dt -> 2 S_2 (slow, ~1/log T, convergence: T = 100 steps 0.25/0.125 agree to 1e-3; MS(200) closer to 2 S_2 than MS(100))", abs(ms100a - ms100b) < mp.mpf("1e-3") and abs(ms200 - 2 * S2) < abs(ms100b - 2 * S2), f"MS(100) = {ns(ms100b, 6)}, MS(200) = {ns(ms200, 6)}, 2 S_2 = {ns(2 * S2, 6)}")
# D e^{-i arg(chi)/2} is purely imaginary on the line (D = R - chi R-bar, |chi| = 1), so its imaginary part has an ordinary zero
def Dreal(t):
    s = mp.mpf("0.5") + 1j * t
    return mp.im(Dline(t) * mp.exp(-0.5j * mp.arg(chi(s))))
t0z = mp.findroot(Dreal, (mp.mpf("9.8"), mp.mpf("10.3")))
ok("T8(v) zero of D on the line near t = 10.02 (|D| < 1e-30)", abs(Dline(t0z)) < mp.mpf("1e-30"), f"t = {ns(t0z, 8)}, |D(1/2+10i)| = {ns(abs(Dline(10)), 3)}")

print("\n=== %s ===" % ("ALL ANALOGUE CHECKS PASSED" if fails == 0 else f"{fails} CHECK(S) FAILED"))
sys.exit(1 if fails else 0)
