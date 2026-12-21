#!/usr/bin/env python3
"""
inv_L3_zetaderiv.py  --  quantitative study of section 3 of
notes/RESEARCH_PLAN_LAMBERT_POLYLOG.md ("Pochodne zeta z samego ProductLog").
Results: notes/INVESTIGATION_L3_ZETADERIV.md.

Objects.
  L(x)   = W_0(e^{-1-x}) / (1 + W_0(e^{-1-x})),            x >= 0,
  L_{s,j}(x) = sum_{n>=1} n^{-s} (log n)^j L(n x),         Re s < 1,
  M(v)   = int_0^inf x^{v-1} L(x) dx = int_0^{a0} (-1-r-log r)^{v-1} dr,  a0 = W_0(1/e).

Claim under test (plan, section 3):  for every N >= 0 and 0 < delta < 1

  L_{s,j}(x) = x^{s-1} P_{s,j}(log(1/x))
             + (-1)^j sum_{m=0}^N  (L^{(m)}(0)/m!) zeta^{(j)}(s-m) x^m
             + O(x^{N+delta}),
  P_{s,j}(X) = sum_r binom(j,r) M^{(r)}(1-s) X^{j-r},

and the constant term is isolated without knowing P by finite differences in the
dilation S_lambda f(x) = f(lambda x):

  zeta^{(j)}(s) = (-1)^j / L(0) * lim_x E_{N,j} L_{s,j}(x),
  E_{N,j} = prod_{m=1}^N (lambda^m I - S_lambda)/(lambda^m - 1) * D_{lambda,s}^{j+1},
  D_{lambda,s} = (S_lambda - lambda^{s-1} I)/(1 - lambda^{s-1}).

No zeta value enters the computation; mp.zeta is used only as a reference (and in
part 5 inside the contour bound for the remainder, which bounds the error and is
not an input of the computation).

Rigorous tail bound of the sums (cut-off M(y)):
  L(y) <= e^{-1-y}, so for sigma = Re s > 0
  tail <= C_{sigma,j} e^{-1-(M+1)y} / (1 - e^{-y}),  C_{sigma,0} = 1, C_{sigma,j} = (j/(e sigma))^j,
  with M = ceil((E + log(1/y))/y), E = dps*log(10) + 12  this is < 10^{-dps}.
All arguments used are integer multiples of x, so L(m x) is tabulated once per x.

Parts.
  1  ingredients: fast L(x) vs mp.lambertw, Taylor coefficients l_m = L^{(m)}(0)/m! by
     series reversion, M(v), M'(v), M''(v) by quadrature (checks M(1)=a0, M(2)=a0+a0^2/2).
  2  constant-term formula vs mp.zeta(s, derivative=j): s=1/2 (j=0..3), 3/4+2i (j=0,1), 1/3 (j=0).
  3  error as a function of x, N and lambda in {2,3,4} for j=1,2 at s=1/2; noise-floor model.
  4  structure of the remaining terms: the x^{s-1} P term (two coefficients for j=1) and
     the Taylor terms zeta^{(j)}(s-m) x^m; empirical order of the residual.
  5  remainder after full elimination: measured order in x, bound by the vertical integral
     of |M(v) zeta^{(j)}(s+v)| on Re v = -N-delta, and the sharp next-term asymptotic.

Run:  python numerics/inv_L3_zetaderiv.py            (full, ~5 min, 16 processes)
      python numerics/inv_L3_zetaderiv.py quick      (reduced sizes)
Output goes to stdout; use  > numerics/inv_L3_zetaderiv.out  to keep it.
"""
import sys
import time
import math
import numpy as np
import mpmath as mp
import multiprocessing as mpr

QUICK = "quick" in sys.argv
DPS = 50 if not QUICK else 40
mp.mp.dps = DPS
LN10 = math.log(10)
NPROC = min(16, mpr.cpu_count())

T_START = time.time()


def elapsed():
    return time.time() - T_START


def ns(x, d=18):
    return mp.nstr(x, d)


# --------------------------------------------------------------------------- ingredients
A0 = mp.lambertw(mp.exp(-1))          # W_0(1/e) = Omega
L0 = A0 / (1 + A0)                    # L(0)

# W(z) = sum_{n>=1} (-n)^{n-1} z^n / n!  (converges for |z| <= 1/e)
_SER = [mp.mpf((-n) ** (n - 1)) / math.factorial(n) for n in range(1, 11)]
_Z1, _Z2, _Z3, _Z4, _Z5 = (mp.exp(-k) for k in (4, 13, 26, 35, 52))
_SER3, _SER4, _SER6, _SER10 = _SER[2::-1], _SER[3::-1], _SER[5::-1], _SER[8::-1]


def L_direct(x):
    w = mp.lambertw(mp.exp(-1 - x))
    return w / (1 + w)


def _halley(w, z, n):
    for _ in range(n):
        ew = mp.exp(w)
        f = w * ew - z
        w -= f / (ew * (w + 1) - (w + 2) * f / (2 * w + 2))
    return w


def L_of_z(z):
    """L for z = e^{-1-x} <= e^{-1}.  Series for small z, mp.lambertw near the branch point.
    Truncation error of the series after n terms is < (n+1)^n z^(n+1)/(n+1)!; the thresholds
    (in x = -1-log z: 3, 12, 26, 35, 52) keep it below 1e-58."""
    if z > _Z1:                        # x < 3: use mp.lambertw
        w = mp.lambertw(z)
    elif z > _Z2:                      # 3 <= x < 12: 6 series terms + 2 Halley steps
        w = _SER[5]
        for c in _SER6:
            w = c + z * w
        w = _halley(w * z, z, 2)
    elif z > _Z3:                      # 12 <= x < 26: 10 series terms
        w = _SER[9]
        for c in _SER10:
            w = c + z * w
        w = w * z
    elif z > _Z4:                      # 26 <= x < 35: 4 terms
        w = _SER[3]
        for c in _SER4:
            w = c + z * w
        w = w * z
    elif z > _Z5:                      # 35 <= x < 52: 3 terms
        w = _SER[2]
        for c in _SER3:
            w = c + z * w
        w = w * z
    else:                              # x >= 52: 2 terms
        w = z * (1 - z)
    return w / (1 + w)


def L(x):
    return L_of_z(mp.exp(-1 - x))


# ---- power series with mp coefficients (lists indexed by degree)
def series_mul(a, b, N):
    c = [mp.mpf(0)] * (N + 1)
    for i, ai in enumerate(a):
        if ai == 0 or i > N:
            continue
        for j, bj in enumerate(b):
            if i + j > N:
                break
            c[i + j] += ai * bj
    return c


def series_inv(a, N):
    """1/a(x) up to x^N, a(0) != 0."""
    b = [mp.mpf(0)] * (N + 1)
    b[0] = 1 / a[0]
    for n in range(1, N + 1):
        s = mp.fsum(a[k] * b[n - k] for k in range(1, min(n, len(a) - 1) + 1))
        b[n] = -s * b[0]
    return b


def L_taylor(N):
    """l_m = L^{(m)}(0)/m!, m = 0..N, by series reversion.
    With v = 1 - w/Omega:  x = -1 - w - log w = Omega v - log(1-v) = (Omega+1) v + sum_{n>=2} v^n/n,
    w = Omega (1-v), L = w/(1+w).  Lagrange inversion: d_n = (1/n) [u^{n-1}] (u/x(u))^n."""
    A = [(A0 + 1) if n == 0 else mp.mpf(1) / (n + 1) for n in range(N + 1)]   # x = v*A(v)
    B = series_inv(A, N + 1)
    d = [mp.mpf(0)] * (N + 1)
    Bn = [mp.mpf(1)] + [mp.mpf(0)] * (N + 1)
    for n in range(1, N + 1):
        Bn = series_mul(Bn, B, N + 1)
        d[n] = Bn[n - 1] / n
    num = [-A0 * c for c in d]
    num[0] += A0                              # Omega (1 - v(x))
    den = [-A0 * c for c in d]
    den[0] += 1 + A0                          # (1+Omega) - Omega v(x)
    return series_mul(num, series_inv(den, N), N)


def Mgen(v, r=0):
    """M^{(r)}(v) = a0 int_0^inf g(u)^{v-1} (log g(u))^r e^{-u} du, g(u) = u + a0(1-e^{-u}), Re v > 0
    (substitution r = a0 e^{-u} in M(v) = int_0^{a0} (-1-r-log r)^{v-1} dr)."""
    a0 = A0

    def f(u):
        if u == 0:
            return mp.mpf(0)
        g = u + a0 * (1 - mp.exp(-u))
        lg = mp.log(g)
        val = mp.exp((v - 1) * lg - u)
        return val * lg ** r if r else val

    return a0 * mp.quad(f, [0, 1, 5, 20, 60])


def elim_coeffs(lam, s, N, j):
    """Coefficients c_k of E_{N,j} = sum_k c_k S_lambda^k, k = 0..N+j+1 (all factors commute)."""
    a = mp.power(lam, s - 1)
    norm = (1 - a) ** (j + 1)
    poly = [mp.mpf((-1) ** (j + 1 - k)) * a ** (j + 1 - k) * math.comb(j + 1, k) / norm for k in range(j + 2)]
    for m in range(1, N + 1):
        lm = mp.power(lam, m)
        new = [mp.mpf(0)] * (len(poly) + 1)
        for k, c in enumerate(poly):
            new[k] += c * lm / (lm - 1)
            new[k + 1] -= c / (lm - 1)
        poly = new
    return poly


# --------------------------------------------------------------------------- the sums
E_TAIL = DPS * LN10 + 12          # rigorous tail bound below 10^{-dps}; see docstring
XS = [mp.mpf(1) / 2 ** k for k in ((6, 8) if QUICK else (6, 8, 10, 12))]
X_MAIN = XS[1] if QUICK else XS[2]     # x for part 2 (real s)
X_CPLX = XS[1] if QUICK else XS[2]     # x for part 2 (complex s)
s_half = mp.mpf(1) / 2


def cutoff(y):
    return int(math.ceil((E_TAIL + math.log(1 / float(y))) / float(y)))


def build_Ltab(x):
    """L(m x), m = 1..M0, with M0 = max over used arguments of cutoff(y)*mult."""
    fx = float(x)
    M0 = cutoff(x) + 2
    Ltab = [mp.mpf(0)] * (M0 + 1)
    z = mp.exp(-1 - x)
    ex = mp.exp(-x)
    m = 1
    while m <= M0:
        Ltab[m] = L_of_z(z)
        m += 1
        if m % 256 == 0:
            z = mp.exp(-1 - m * x)
        else:
            z *= ex
    return M0, Ltab


def build_logn(M0):
    logn = [mp.mpf(0)] * (M0 + 1)
    for n in range(2, M0 + 1):
        logn[n] = mp.log(n)
    return logn


def weights(logn, s, j):
    M0 = len(logn) - 1
    w = [mp.mpf(0)] * (M0 + 1)
    w[1] = mp.mpf(1) if j == 0 else mp.mpf(0)
    half = isinstance(s, mp.mpf) and s == s_half
    for n in range(2, M0 + 1):
        base = 1 / mp.sqrt(n) if half else mp.exp(-s * logn[n])
        w[n] = base * logn[n] ** j
    return w


def task_vals(args):
    """Worker: L_{s,j}(lam^k x), k = 0..K, for one (x, s, j, lam)."""
    x, s, j, lam, K, Ltab, logn = args
    w = weights(logn, s, j)
    out = []
    for k in range(K + 1):
        mult = lam ** k
        y = x * mult
        M = min(cutoff(y), (len(Ltab) - 1) // mult)   # the tail bound holds a fortiori for a smaller cut-off
        out.append(mp.fsum([w[n] * Ltab[n * mult] for n in range(1, M + 1)]))
    return out


def task_table(x):
    M0, Ltab = build_Ltab(x)
    return M0, Ltab


def zeta_from_vals(vals, s, j, lam, N):
    """(-1)^j/L0 * E_{N,j} L_{s,j}(x) from vals[k] = L_{s,j}(lam^k x), and the noise model."""
    c = elim_coeffs(lam, s, N, j)
    K = N + j + 1
    tot = mp.fsum([c[k] * vals[k] for k in range(K + 1)])
    noise = mp.fsum([abs(c[k]) * abs(vals[k]) for k in range(K + 1)]) * mp.mpf(10) ** (-DPS)
    return (-1) ** j / L0 * tot, noise


def log10(x):
    return math.log10(float(x)) if x > 0 else float("nan")


def ampl_factor(lam, N, j, p, s):
    """E_{N,j} x^p = A_{N,j}(p) x^p with
    A = prod_{m=1}^N (lam^p - lam^m)/(lam^m - 1) * ((lam^p - lam^{s-1})/(1 - lam^{s-1}))^{j+1}   (p > N)."""
    lam = mp.mpf(lam)
    A = mp.mpf(1)
    for m in range(1, N + 1):
        A *= (lam ** p - lam ** m) / (lam ** m - 1)
    return A * ((lam ** p - lam ** (s - 1)) / (1 - lam ** (s - 1))) ** (j + 1)


def tag(x):
    return "2^-%d" % int(round(math.log2(1 / float(x))))


# --------------------------------------------------------------------------- contour bound (part 5)
NTAY = 24


def task_contour(args):
    """C_N = (1/2pi) int_{-T}^T |M(-N-delta+it)| |zeta^{(j)}(s-N-delta+it)| dt / L(0), trapezoid in t (step 1/2).
    For Re v > -h:  M(v) = int_0^1 x^{v-1}[L(x) - sum_{m<h} l_m x^m] dx + sum_{m<h} l_m/(v+m) + int_1^inf x^{v-1} L(x) dx
    (subtracting the Taylor polynomial moves the integrability at 0 to Re v > -h)."""
    j, N, delta, T, h, s_str, ltay_str, dps_bound, nodes_per_unit, step_inv, U = args
    with mp.workdps(dps_bound):
        s = mp.mpf(s_str) if s_str != "half" else mp.mpf(1) / 2
        lt = [mp.mpf(c) for c in ltay_str[:h]]
        xs_, ws_ = np.polynomial.legendre.leggauss(nodes_per_unit)
        nodes = [a + mp.mpf(float(xx + 1)) / 2 for a in range(U) for xx in xs_]
        wts = [mp.mpf(float(ww)) / 2 for a in range(U) for ww in ws_]
        tail_x = [a + 1 + mp.mpf(float(xx + 1)) / 2 for a in range(40) for xx in xs_]       # [1, 41]
        tail_w = [mp.mpf(float(ww)) / 2 for a in range(40) for ww in ws_]
        arg = []
        for u in nodes:
            x = mp.exp(-u)
            arg.append(L(x) - mp.fsum([lt[m] * x ** m for m in range(h)]))
        Ltail = [L(x) for x in tail_x]
        c0 = -N - delta
        tot = mp.mpf(0)
        for tt in range(-step_inv * T, step_inv * T + 1):
            t = mp.mpf(tt) / step_inv
            v = mp.mpf(c0) + 1j * t
            J1 = mp.fsum([w * mp.exp(-v * u) * f for w, u, f in zip(wts, nodes, arg)])
            J2 = mp.fsum([w * x ** (v - 1) * f for w, x, f in zip(tail_w, tail_x, Ltail)])
            Mv = J1 + J2 + mp.fsum([lt[m] / (v + m) for m in range(h)])
            tot += abs(Mv) * abs(mp.zeta(s + v, derivative=j))
        return tot / step_inv / (2 * mp.pi) / L0


def main():
    pool = mpr.Pool(NPROC)
    print("=" * 110)
    print(f"PART 1  ingredients   (dps = {DPS}, quick = {QUICK}, processes = {NPROC})")
    print("=" * 110)
    mp.mp.dps = DPS + 20
    xs_chk = (mp.mpf(0), mp.mpf("0.5"), mp.mpf(2.9), mp.mpf(3), mp.mpf(11.9), mp.mpf(12), mp.mpf(30), mp.mpf(200))
    ref = {x: L_direct(x) for x in xs_chk}
    refM = {v: Mgen(v) for v in (mp.mpf(1), mp.mpf(2), mp.mpf(1) / 2)}
    refMp = {r: Mgen(mp.mpf(1) / 2, r) for r in (1, 2)}
    mp.mp.dps = DPS
    worst = mp.mpf(0)
    for x in xs_chk:
        err = abs(L(x) - ref[x]) / abs(ref[x])
        worst = max(worst, err)
        print(f"  L({ns(x, 6):>7}) = {ns(L(x), 28)}   rel.err vs mp.lambertw = {ns(err, 2)}")
    print(f"  worst relative error of the fast L: {ns(worst, 2)};   L(0) = Omega/(1+Omega) = {ns(L0, 28)}")
    for v in (mp.mpf(1), mp.mpf(2), mp.mpf(1) / 2):
        Mv = Mgen(v)
        print(f"  M({ns(v, 3)}) = {ns(Mv, 28)}   (dps {DPS + 20}: {ns(refM[v], 28)}, diff {ns(abs(Mv - refM[v]), 2)})")
    print(f"  check M(1) = a0: diff = {ns(abs(Mgen(1) - A0), 2)};   M(2) = a0 + a0^2/2: diff = {ns(abs(Mgen(2) - A0 - A0 ** 2 / 2), 2)}")
    with mp.workdps(DPS + 15):        # M^(r) enter the part-4 check multiplied by x^(s-1); keep their error low
        MH = {r: Mgen(1 - s_half, r) for r in (0, 1, 2)}
    for r in (1, 2):
        primes = "'" * r
        print(f"  M{primes}(1/2) = {ns(MH[r], 28)}   (dps {DPS + 20}: diff {ns(abs(MH[r] - refMp[r]), 2)})")
    ltay = L_taylor(NTAY)
    print("  l_m = L^{(m)}(0)/m! (series reversion), m = 0..9:")
    for m in range(10):
        print(f"    l_{m} = {ns(ltay[m], 28)}")
    print(f"  checks: l_1 vs -L0(1-L0)^2: diff = {ns(abs(ltay[1] + L0 * (1 - L0) ** 2), 2)}")
    mp.mp.dps = DPS + 20
    ld2 = mp.diff(L_direct, mp.mpf(0), 2) / 2
    mp.mp.dps = DPS
    print(f"          l_2 vs mp.diff(L,0,2)/2 (dps {DPS + 20}): diff = {ns(abs(ltay[2] - ld2), 2)}")
    rho = [abs(ltay[m] / ltay[m + 1]) for m in range(NTAY - 6, NTAY)]
    print(f"  ratios |l_m/l_(m+1)|, m = {NTAY - 6}..{NTAY - 1}: " + ", ".join(ns(r, 5) for r in rho)
          + "  (-> radius sqrt(1+pi^2) = 3.297; singularities of W_0(e^(-1-x)) at x = -1 +- i pi)")
    ltay_str = [mp.nstr(c, 30) for c in ltay]
    print(f"  ({elapsed():.1f} s)")

    # ------------------------------------------------------------------ tables (parallel)
    t0 = time.time()
    tabs_raw = pool.map(task_table, XS)
    M0max = max(M0 for M0, _ in tabs_raw)
    logn = build_logn(M0max)
    tables = {x: {"M0": M0, "Ltab": Lt} for x, (M0, Lt) in zip(XS, tabs_raw)}
    for x in XS:
        print(f"  table x = {tag(x)}: M0 = {tables[x]['M0']}")
    print(f"  tables built in {time.time() - t0:.1f} s")
    C_tail = lambda y, sigma, j: (mp.mpf(1) if j == 0 else (mp.mpf(j) / (mp.e * sigma)) ** j) * mp.exp(-1 - (cutoff(y) + 1) * y) / (1 - mp.exp(-y))
    print(f"  tail bound at y = x, sigma = 1/2: j=0: {ns(C_tail(XS[-1], s_half, 0), 2)}, j=3: {ns(C_tail(XS[-1], s_half, 3), 2)}")

    # ------------------------------------------------------------------ part 2
    print("\n" + "=" * 110)
    print("PART 2  constant-term formula  zeta^{(j)}(s) = (-1)^j/L(0) * E_{N,j} L_{s,j}(x)   vs mp.zeta(s, derivative=j)")
    print("=" * 110)
    s_cplx = mp.mpf(3) / 4 + 2j
    s_third = mp.mpf(1) / 3
    cases = [(s_half, 0, 2, 6), (s_half, 1, 2, 6), (s_half, 2, 2, 6), (s_half, 3, 2, 6),
             (s_cplx, 0, 4, 4), (s_cplx, 1, 4, 4), (s_third, 0, 2, 6)]
    jobs = [(X_MAIN if s != s_cplx else X_CPLX, s, j, lam, N + j + 1, tables[X_MAIN if s != s_cplx else X_CPLX]["Ltab"], logn)
            for s, j, lam, N in cases]
    vals2 = pool.map(task_vals, jobs)
    print(f"\n  {'s':>8} {'j':>2} {'lam':>4} {'N':>2} {'x':>6}  {'value from ProductLog':>44}  {'abs. error':>9}  {'noise model':>9}")
    for (s, j, lam, N), vals in zip(cases, vals2):
        val, noise = zeta_from_vals(vals, s, j, lam, N)
        refz = mp.zeta(s, derivative=j) if j > 0 else mp.zeta(s)
        err = abs(val - refz)
        print(f"  {ns(s, 8):>8} {j:>2} {lam:>4} {N:>2} {tag(X_MAIN if s != s_cplx else X_CPLX):>6}  {ns(val, 42):>44}  {ns(err, 3):>9}  {ns(noise, 3):>9}")
    print(f"\n  references: zeta(1/2)     = {ns(mp.zeta(s_half), 30)}")
    print(f"              zeta'(1/2)    = {ns(mp.zeta(s_half, derivative=1), 30)}")
    print(f"              zeta''(1/2)   = {ns(mp.zeta(s_half, derivative=2), 30)}")
    print(f"              zeta'''(1/2)  = {ns(mp.zeta(s_half, derivative=3), 30)}")
    print(f"              zeta(3/4+2i)  = {ns(mp.zeta(s_cplx), 30)}")
    print(f"              zeta'(3/4+2i) = {ns(mp.zeta(s_cplx, derivative=1), 30)}")
    print(f"              zeta(1/3)     = {ns(mp.zeta(s_third), 30)}")
    print(f"  ({elapsed():.1f} s)")

    # ------------------------------------------------------------------ part 3
    print("\n" + "=" * 110)
    print("PART 3  log10 |zeta_tilde - zeta^{(j)}(1/2)| for E_{N,j} with lambda, N, x = 2^-k   (s = 1/2)")
    print("=" * 110)
    LAMS = (2, 3, 4)
    NMAX = 8
    refz = {1: mp.zeta(s_half, derivative=1), 2: mp.zeta(s_half, derivative=2)}
    jobs, keys = [], []
    for j in (1, 2):
        for lam in LAMS:
            for x in XS:
                jobs.append((x, s_half, j, lam, NMAX + j + 1, tables[x]["Ltab"], logn))
                keys.append((j, lam, x))
    all_vals = dict(zip(keys, pool.map(task_vals, jobs)))
    print(f"  all sums computed in {time.time() - t0 if False else elapsed():.1f} s (cumulative)")
    results = {}
    for j in (1, 2):
        for lam in LAMS:
            print(f"\n  j = {j}, lambda = {lam}")
            print("    N\\x   " + "".join(f"{tag(x):>10}" for x in XS))
            tab_err = {}
            for x in XS:
                vals = all_vals[(j, lam, x)]
                row = []
                for N in range(0, NMAX + 1):
                    val, noise = zeta_from_vals(vals, s, j, lam, N) if False else zeta_from_vals(vals, s_half, j, lam, N)
                    row.append((abs(val - refz[j]), noise))
                results[(j, lam, x)] = [r[0] for r in row]
                tab_err[x] = row
            for N in range(0, NMAX + 1):
                print(f"    {N:>2}    " + "".join(f"{log10(tab_err[x][N][0]):>10.2f}" for x in XS))
            opt = {x: min(range(NMAX + 1), key=lambda N: tab_err[x][N][0]) for x in XS}
            print("    N_opt " + "".join(f"{opt[x]:>10d}" for x in XS) + "   (argmin over N)")
            print("    -log10(min err)" + "".join(f"{-log10(tab_err[x][opt[x]][0]):>10.2f}" for x in XS))
            for x in XS:
                print(f"      x = {tag(x)}: N_opt = {opt[x]}, min err = {ns(tab_err[x][opt[x]][0], 3)}, err(N=0) = {ns(tab_err[x][0][0], 3)}, "
                      f"err(N=NMAX) = {ns(tab_err[x][NMAX][0], 3)}, noise model at N_opt = {ns(tab_err[x][opt[x]][1], 3)}, "
                      f"largest argument lam^N_opt x = {float(lam ** opt[x] * x):.3g}")
    print(f"  ({elapsed():.1f} s)")

    # ------------------------------------------------------------------ part 4
    print("\n" + "=" * 110)
    print("PART 4  structure:  L_{s,j}(x) = x^(s-1) P(X) + (-1)^j sum_m l_m zeta^{(j)}(s-m) x^m + O(x^(N+delta)),  X = log(1/x)")
    print("=" * 110)
    print(f"  s = 1/2:  M(1/2)   = {ns(MH[0], 28)}")
    print(f"            M'(1/2)  = {ns(MH[1], 28)}")
    print(f"            M''(1/2) = {ns(MH[2], 28)}")
    for j in (1, 2):
        print(f"\n  j = {j}:   Taylor coefficients c_m = (-1)^j l_m zeta^{(j)}(1/2 - m)")
        cz = [(-1) ** j * ltay[m] * mp.zeta(s_half - m, derivative=j) for m in range(0, 10)]
        for m in range(0, 8):
            print(f"    c_{m} = (-1)^j l_{m} zeta^({j})({ns(s_half - m, 3)}) = {ns(cz[m], 22)}")
        for x in XS:
            vals = all_vals[(j, 2, x)]
            F = vals[0]
            X = -mp.log(x)
            if j == 1:
                P = MH[0] * X + MH[1]
            else:
                P = MH[0] * X ** 2 + 2 * MH[1] * X + MH[2]
            xp = x ** (s_half - 1) * P
            R = F - mp.fsum([cz[m] * x ** m for m in range(9)])
            print(f"    x = {tag(x)}:  L_{{s,j}}(x) = {ns(F, 22)}")
            print(f"      x^(s-1) P(X)                 = {ns(xp, 22)}")
            print(f"      L - sum_(m<=8) c_m x^m       = {ns(R, 22)}      ratio to x^(s-1) P(X): {ns(R / xp, 22)}")
            res = []
            for N in range(0, 8):
                T = F - xp - mp.fsum([cz[m] * x ** m for m in range(1, N + 1)])
                res.append(abs(T - cz[0]))
            print("      log10 |L - x^(s-1)P - sum_(1<=m<=N) c_m x^m - c_0|, N = 0..7: " + ", ".join(f"{log10(r):.2f}" for r in res))
            sizes = [abs(cz[m] * x ** m) for m in range(0, 9)]
            noise = abs(F) * mp.mpf(10) ** (-DPS + 1)
            print("      log10 |c_m x^m|, m = 0..8: " + ", ".join(f"{log10(v):.2f}" for v in sizes) + f";  noise ~ |L| 10^(1-dps): {log10(noise):.2f}")
            vis = [m for m in range(9) if sizes[m] > 100 * noise]
            print(f"      Taylor terms visible above the noise: m in {vis}")
    print("\n  j = 1, two-coefficient fit:  R(x) = L_{1/2,1}(x) - sum_(m<=8) c_m x^m  fitted by  x^{-1/2}(A log(1/x) + B)")
    cz1 = [(-1) * ltay[m] * mp.zeta(s_half - m, derivative=1) for m in range(0, 9)]
    pairs = list(zip(XS[:-1], XS[1:]))
    for x1, x2 in (pairs[0], pairs[-1]):
        R = {x: all_vals[(1, 2, x)][0] - mp.fsum([cz1[m] * x ** m for m in range(9)]) for x in (x1, x2)}
        R1 = R[x1] * mp.sqrt(x1)
        R2 = R[x2] * mp.sqrt(x2)
        X1, X2 = -mp.log(x1), -mp.log(x2)
        Afit = (R1 - R2) / (X1 - X2)
        Bfit = R1 - Afit * X1
        print(f"    x = {tag(x1)}, {tag(x2)}:  A = {ns(Afit, 22)}  vs M(1/2) = {ns(MH[0], 22)}  (rel diff {ns(abs(Afit - MH[0]) / abs(MH[0]), 2)})")
        print(f"                      B = {ns(Bfit, 22)}  vs M'(1/2) = {ns(MH[1], 22)}  (rel diff {ns(abs(Bfit - MH[1]) / abs(MH[1]), 2)})")
    print(f"  ({elapsed():.1f} s)")

    # ------------------------------------------------------------------ part 5
    print("\n" + "=" * 110)
    print("PART 5  remainder after full elimination: order in x, bound by the vertical integral on Re v = -N-1/2, sharp next term")
    print("=" * 110)
    DELTA = mp.mpf(1) / 2
    Tb = 15 if QUICK else 30
    jobs, jkeys = [], []
    for j in (1, 2):
        for N in (0, 2, 4, 6):
            jobs.append((j, N, DELTA, Tb, N + 3, "half", ltay_str, 30, 12, 2, 20))
            jkeys.append((j, N))
    for delta in (mp.mpf(1) / 4, mp.mpf(3) / 4):
        jobs.append((1, 2, delta, Tb, 5, "half", ltay_str, 30, 12, 2, 20))
        jkeys.append(("delta", delta))
    for T2 in (Tb // 2,):
        jobs.append((1, 2, DELTA, T2, 5, "half", ltay_str, 30, 12, 2, 20))
        jkeys.append(("T", T2))
    for h2 in (4, 8):
        jobs.append((1, 2, DELTA, Tb, h2, "half", ltay_str, 30, 12, 2, 20))
        jkeys.append(("h", h2))
    jobs.append((1, 2, DELTA, Tb, 5, "half", ltay_str, 40, 24, 2, 20))
    jkeys.append(("prec", (40, 24)))
    cb = dict(zip(jkeys, pool.map(task_contour, jobs)))
    for j in (1, 2):
        print(f"\n  j = {j}, s = 1/2, lambda = 2, delta = 1/2, |t| <= T = {Tb}.  Columns x = " + ", ".join(tag(x) for x in XS))
        print(f"  {'N':>2}  err/x^(N+1/2):" + "".join(f"{tag(x):>12}" for x in XS)
              + f"   {'C_N bound':>11}  {'err/x^(N+1) at last x':>21} {'A_N |l_(N+1) zeta^(j)(s-N-1)|/L0':>32} {'meas/pred':>9} {'bound*amp':>11}")
        for N in (0, 2, 4, 6):
            errs = {x: results[(j, 2, x)][N] for x in XS}
            c_next = abs(ltay[N + 1] * mp.zeta(s_half - N - 1, derivative=j)) / L0
            pred = c_next * ampl_factor(2, N, j, N + 1, s_half)
            last = errs[XS[-1]] / XS[-1] ** (N + 1)
            amp = mp.fsum([abs(ck) * mp.mpf(2) ** (k * (N + DELTA)) for k, ck in enumerate(elim_coeffs(2, s_half, N, j))])
            print(f"  {N:>2}  " + "".join(f"{ns(errs[x] / x ** (N + DELTA), 6):>12}" for x in XS)
                  + f"   {ns(cb[(j, N)], 6):>11}  {ns(last, 8):>21} {ns(pred, 8):>32} {ns(last / pred, 4):>9}"
                  + f"   {ns(cb[(j, N)] * amp, 6):>11}")
            sl = [float(mp.log(errs[x2] / errs[x1]) / mp.log(x2 / x1)) for x1, x2 in zip(XS[:-1], XS[1:])]
            print(f"       empirical order log(e(x/4)/e(x))/log(1/4) between consecutive columns: "
                  + ", ".join(f"{v:.2f}" for v in sl) + f"   (next Taylor term: N+1 = {N + 1})")
    print("  C_N bounds |zeta_tilde - zeta^{(j)}(s)| / x^(N+1/2) up to the truncation |t| <= T and the quadrature error;")
    print("  the predicted size of the dominant next term is  (-1)^j l_(N+1) zeta^{(j)}(s-N-1) x^(N+1) / L(0)  times the")
    print("  amplification  A_N = E_{N,j} x^(N+1) / x^(N+1)  of the elimination operator (column 'A_N |...|/L0').")
    print(f"\n  sensitivity of C_N (j = 1, N = 2, h = 5, T = {Tb}): {ns(cb[(1, 2)], 6)}")
    print(f"    delta = 1/4: {ns(cb[('delta', mp.mpf(1) / 4)], 6)};  delta = 3/4: {ns(cb[('delta', mp.mpf(3) / 4)], 6)}")
    print(f"    T = {Tb // 2}: {ns(cb[('T', Tb // 2)], 6)}")
    print(f"    h = 4: {ns(cb[('h', 4)], 6)};  h = 8: {ns(cb[('h', 8)], 6)}")
    print(f"    quadrature 24 nodes/unit at dps 40: {ns(cb[('prec', (40, 24))], 6)}")
    print(f"  ({elapsed():.1f} s)")
    pool.close()
    print("\nDONE")


def main_fine():
    """Only part 5 with a resolved quadrature of the contour bound (the default run uses step 1/2 in t and
    12 Gauss nodes per unit, which under-resolve the oscillation of M(c+it) in t)."""
    pool = mpr.Pool(NPROC)
    ltay = L_taylor(NTAY)
    ltay_str = [mp.nstr(c, 30) for c in ltay]
    DELTA = mp.mpf(1) / 2
    T, step_inv, npu, U = 30, 10, 64, 20
    jobs, jkeys = [], []
    for j in (1, 2):
        for N in (0, 2, 4, 6):
            jobs.append((j, N, DELTA, T, N + 4, "half", ltay_str, 30, npu, step_inv, U))
            jkeys.append((j, N))
    for T2 in (10, 20):
        jobs.append((1, 2, DELTA, T2, 6, "half", ltay_str, 30, npu, step_inv, U))
        jkeys.append(("T", T2))
    jobs.append((1, 2, DELTA, T, 6, "half", ltay_str, 30, 2 * npu, step_inv, U))
    jkeys.append(("npu", 2 * npu))
    jobs.append((1, 2, DELTA, T, 6, "half", ltay_str, 30, npu, 2 * step_inv, U))
    jkeys.append(("step", 2 * step_inv))
    jobs.append((1, 2, DELTA, T, 10, "half", ltay_str, 30, npu, step_inv, U))
    jkeys.append(("h", 10))
    cb = dict(zip(jkeys, pool.map(task_contour, jobs)))
    print("=" * 110)
    print(f"PART 5 (fine)  C_N = (1/2pi) int_-T^T |M(-N-1/2+it)| |zeta^{{(j)}}(1/2-N-1/2+it)| dt / L(0)   with T = {T}, step 1/{step_inv} in t, {npu} Gauss nodes/unit, h = N+4")
    print("=" * 110)
    print(f"  {'j':>1} {'N':>2}  {'C_N':>12}")
    for j in (1, 2):
        for N in (0, 2, 4, 6):
            print(f"  {j:>1} {N:>2}  {ns(cb[(j, N)], 8):>12}")
    print(f"  sensitivity for j = 1, N = 2 (reference {ns(cb[(1, 2)], 6)}):")
    print(f"    T = 10: {ns(cb[('T', 10)], 6)};  T = 20: {ns(cb[('T', 20)], 6)}")
    print(f"    {2 * npu} nodes/unit: {ns(cb[('npu', 2 * npu)], 6)};  step 1/{2 * step_inv}: {ns(cb[('step', 2 * step_inv)], 6)};  h = 10: {ns(cb[('h', 10)], 6)}")
    print(f"  ({elapsed():.1f} s)")
    pool.close()
    print("\nDONE")


if __name__ == "__main__":
    if "fine" in sys.argv:
        main_fine()
    else:
        main()
