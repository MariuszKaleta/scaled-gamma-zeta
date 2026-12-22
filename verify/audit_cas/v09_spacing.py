r"""
verify/audit_cas/v09_spacing.py  --  audit of the spacing law for the real zeros of zst(s)
on the negative real axis  (ch2_zst.tex, Theorem thm:gap-counts and Theorem thm:zst-realzeros).

Formula used (Theorem thm:zst-J, eq:zst-J of ch2_zst.tex):

    zst(s) = sum_{j=0}^{J} d_j zeta(s+j) + sum_{n>=1} n^{-s} e_J(n),
    e_J(n) := 1/gstar(n) - sum_{j=0}^{J} d_j n^{-j} = O(n^{-J-1}),        valid for Re s > -J,

with d_j the inverse Stirling coefficients ([u^j] exp(L(u)), L(u) = sum_{k>=1} -B_{2k}/(2k(2k-1)) u^{2k-1}),
computed EXACTLY as rationals (same construction as numerics/ch2_zst_common.py: inverse_stirling_coeffs),
and 1/gstar(n) = sqrt(2 pi) n^{n-1/2} e^{-n} / Gamma(n) (eq:zst-def).  For real s = -x, x > 0,

    zst(-x) = sum_{j=0}^{J} d_j zeta(j - x) + sum_{n>=1} n^{x} e_J(n).

Choice of J.  The remainder series converges only for x < J + 1 (hypothesis Re s > -J of the theorem);
its terms behave like d_{J+1} n^{x-J-1} for n > J/(2 pi).  J = 12 is therefore valid for x < 11 only
(it is used there and cross-checked against larger J at x <= 9).  For larger x we take
    J(x) = max(12, 4*ceil((x + 9)/4))   in {12, 16, ..., 72},   so that  J >= x + 12,
which gives a remainder decaying like n^{-13}; it is summed directly (plain partial sums, N = 400),
NOT with mp.nsum (which returns garbage here: the ladder and the remainder cancel to ~1e-11 of their
size and nsum's Euler-Maclaurin derivative estimates are not uniform in n).  The table e_J(n) is formed
at 200-digit precision, because e_J(n) ~ 1e-160 for n ~ 400 is multiplied by n^x ~ 1e157.
The independence of J (a statement of the theorem) is checked numerically at every zero (J vs J+4).
An INDEPENDENT evaluator, the Hankel cut-sum of Lemma lem:cut-sum (eq:cut-sum), is used as a
cross-check at several points (section 0).

Poles and zero detection.  zst(-x) has simple poles at every integer x = m (residue -d_{m+1} in x), so
on a raw grid a sign change across a pole is NOT a zero, and a zero lying within one grid step of a pole
is masked by the pole (this happens: the right zero of the odd gap n = 57 sits at x = 57 - 1.0e-3).
We therefore detect sign changes of the pole-regularised function
    g(x) := zst(-x) * sin(pi x),
which is continuous on R (g(m) = -pi (-1)^m d_{m+1} <> 0 at integers, since no d_j vanishes) and has
exactly the zeros of zst.  Brackets are bisected on g and polished with findroot; the zeros are then
re-checked as zeros of zst itself (residual, nonzero derivative, J-independence).

Working precision: mpmath dps = 30 for all evaluations, bisection and polishing (the tables at 200
digits; the cut-sum cross-check at 80 digits because of its own internal cancellation).

Usage:  python verify/audit_cas/v09_spacing.py          (about 8-10 minutes; writes v09_spacing.txt next to itself)
"""
import os, sys, time, math
from fractions import Fraction
import mpmath as mp

mp.mp.dps = 30
mpf = mp.mpf

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "v09_spacing.txt")
LINES = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LINES.append(s)

T0 = time.time()

# ----------------------------------------------------------------------------------------------
# exact inverse Stirling coefficients d_0..d_J (copied from numerics/ch2_zst_common.py, with Bernoulli
# numbers generated exactly by the standard recursion instead of a fixed table)
# ----------------------------------------------------------------------------------------------
def bernoulli_fractions(N):
    """B_0..B_N exactly, B_1 = -1/2 convention, from  sum_{k<=n} C(n+1,k) B_k = 0 (n >= 1)."""
    from math import comb
    B = [Fraction(0)] * (N + 1)
    B[0] = Fraction(1)
    for n in range(1, N + 1):
        B[n] = -sum(Fraction(comb(n + 1, k)) * B[k] for k in range(n)) / (n + 1)
    return B

def inverse_stirling_coeffs(J):
    """d_0..d_J exactly: [u^j] exp( sum_{k>=1} -B_{2k}/(2k(2k-1)) u^{2k-1} )."""
    BN = bernoulli_fractions(2 * (J // 2 + 1) + 2)
    poly = [Fraction(1)] + [Fraction(0)] * J
    Lpow = [Fraction(1)]
    L = [Fraction(0)] * (J + 1)
    for k in range(1, J // 2 + 2):
        idx = 2 * k - 1
        if idx > J:
            break
        L[idx] = -BN[2 * k] / (2 * k * (2 * k - 1))
    for k in range(1, J + 1):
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
    return poly

# ----------------------------------------------------------------------------------------------
# tables:  DTAB[J] = d_0..d_J (mpf at dps 30),  ETAB[J][n-1] = e_J(n) (formed at 200 digits),  LOGN
# ----------------------------------------------------------------------------------------------
N_SUM = 400
DPS_TABLE = 200
J_LIST = list(range(12, 77, 4))

mp.mp.dps = DPS_TABLE
LOGN_HI = [mp.log(n) for n in range(1, N_SUM + 1)]
W_HI = []
for n in range(1, N_SUM + 1):
    lw = 0.5 * mp.log(2 * mp.pi) + (n - mpf('0.5')) * LOGN_HI[n - 1] - n - mp.loggamma(n)
    W_HI.append(mp.exp(lw))
DTAB, ETAB = {}, {}
for J in J_LIST:
    DF = inverse_stirling_coeffs(J)
    mp.mp.dps = DPS_TABLE
    DH = [mpf(d.numerator) / mpf(d.denominator) for d in DF]
    E = []
    for n in range(1, N_SUM + 1):
        acc = W_HI[n - 1]
        nn = mpf(n)
        for j in range(J, -1, -1):
            acc -= DH[j] * nn ** (-j)
        E.append(acc)
    ETAB[J] = E
    mp.mp.dps = 30
    DTAB[J] = [mpf(d.numerator) / mpf(d.denominator) for d in DF]
mp.mp.dps = 30
LOGN = [mpf(l) for l in LOGN_HI]
P("tables built (%d values of J, N = %d, %d digits) in %.1f s" % (len(J_LIST), N_SUM, DPS_TABLE, time.time() - T0))

def Jrule(x):
    """J(x) = max(12, 4 ceil((x+9)/4)) >= x + 12 : remainder decays like n^{-13}."""
    return max(12, 4 * int(math.ceil((float(x) + 9.0) / 4.0)))

def zst_neg(x, J=None):
    """zst(-x) for real x > 0, x not an integer, by the finite-J representation (eq:zst-J)."""
    x = mpf(x)
    J = J or Jrule(x)
    D = DTAB[J]; E = ETAB[J]
    lad = mpf(0)
    for j in range(J + 1):
        lad += D[j] * mp.zeta(j - x)
    rem = mpf(0)
    for n in range(1, N_SUM + 1):
        rem += mp.exp(x * LOGN[n - 1]) * E[n - 1]
    return lad + rem

def g(x, J=None):
    """pole-regularised function zst(-x) sin(pi x); continuous, with the limit -pi (-1)^m d_{m+1} at integers."""
    x = mpf(x)
    J = J or Jrule(x)
    m = mp.nint(x)
    if abs(x - m) < mpf(10) ** (-mp.mp.dps + 5):
        d = inverse_stirling_coeffs(int(m) + 1)[int(m) + 1]
        return -mp.pi * (-1) ** int(m) * mpf(d.numerator) / mpf(d.denominator)
    return zst_neg(x, J) * mp.sin(mp.pi * x)

def dzst_neg(x, h=None):
    """d/dx zst(-x) by a central difference (simplicity check only)."""
    x = mpf(x)
    h = h or mpf('1e-7')
    return (zst_neg(x + h) - zst_neg(x - h)) / (2 * h)

# ---- independent evaluator: Hankel cut-sum (Lemma lem:cut-sum, eq:cut-sum) ----
def r_cut(th):
    return 1 - th / mp.tan(th) + mp.log(th / mp.sin(th))

def zst_cutsum(x, K=20, dps=80):
    old = mp.mp.dps
    mp.mp.dps = dps
    x = mpf(x); nu = x + mpf('1.5')
    tot = mp.mpc(0)
    for k in range(1, K + 1):
        a = 2j * mp.pi * k
        def integrand(th):
            if th <= 0:
                return a ** (-nu)
            if th >= mp.pi:
                return mpf(0)
            return (r_cut(th) + a) ** (-nu)
        tot += mp.quad(integrand, [0, mp.pi / 4, mp.pi / 2, 3 * mp.pi / 4, mp.pi])
    Sx = 2j * tot
    v = mp.gamma(x + mpf('1.5')) / (mp.sqrt(2 * mp.pi) * mp.sin(mp.pi * x)) * mp.re(mp.exp(-1j * mp.pi * x) * Sx)
    mp.mp.dps = old
    return v

# ----------------------------------------------------------------------------------------------
# 0. cross-checks of the evaluator
# ----------------------------------------------------------------------------------------------
P("\n=== 0. cross-checks of the evaluator (dps 30) ===")
DF12 = inverse_stirling_coeffs(12)
P("d_1 = %s, d_2 = %s, d_3 = %s, d_4 = %s  (expect -1/12, 1/288, 139/51840, -571/2488320)" % (
    DF12[1], DF12[2], DF12[3], DF12[4]))
for xs in ('2.5', '5.5', '9.5', '20.5', '40.5', '59.5'):
    x = mpf(xs); J = Jrule(x)
    v = zst_neg(x, J)
    alt = zst_neg(x, J + 4)
    alt2 = zst_neg(x, J - 4) if J > 12 else None
    s = "x=%5s  J=%2d: zst(-x)=%s   rel.diff(J,J+4)=%.1e" % (xs, J, mp.nstr(v, 22), abs((alt - v) / v))
    if alt2 is not None:
        s += "   rel.diff(J,J-4)=%.1e" % abs((alt2 - v) / v)
    if float(x) < 11:
        s += "   rel.diff(J,12)=%.1e  (J=12 valid only for x<11; tail ~ n^{x-13})" % abs((zst_neg(x, 12) - v) / v)
    P(s)
x1 = mpf('0.223335099793383')
P("zst(-0.223335099793383) = %s (known zero of obs:gap-census, 15 digits given) ; d/dx zst(-x) there = %s" % (
    mp.nstr(zst_neg(x1, 12), 8), mp.nstr(dzst_neg(x1), 12)))
t1 = time.time(); zst_neg(mpf('59.123')); P("one evaluation at x = 59.123 (J = %d): %.3f s" % (Jrule(59.123), time.time() - t1))
P("independent cross-check: Hankel cut-sum (Lemma lem:cut-sum, eq:cut-sum; 80 digits, k <= 20) versus the finite-J ladder:")
for xs in ('5.5', '20.5', '40.5', '56.999', '59.5'):
    x = mpf(xs); v = zst_neg(x); c = zst_cutsum(x)
    P("   x=%8s  ladder: % .12e   cut-sum: % .12e   rel.diff = %.1e" % (xs, float(v), float(c), float(abs((c - v) / v))))

# ----------------------------------------------------------------------------------------------
# 1. all real zeros in (-60, 0): grid of step 0.01 on g, bisection, polishing
# ----------------------------------------------------------------------------------------------
P("\n=== 1. real zeros of zst in (-60,0): grid step 0.01 on g(x) = zst(-x) sin(pi x), bisection + findroot ===")
STEP = mpf('0.01')
grid = [mpf('0.005') + STEP * k for k in range(6000)]
gv = []
t1 = time.time()
for k, xg in enumerate(grid):
    gv.append(g(xg))
    if k % 1000 == 999:
        print("  grid %d/%d, %.0f s" % (k + 1, len(grid), time.time() - t1), file=sys.stderr, flush=True)
P("grid of %d points evaluated in %.1f s" % (len(grid), time.time() - t1))

brackets = [i for i in range(len(grid) - 1) if gv[i] * gv[i + 1] < 0]
P("sign-change brackets of g on the grid: %d" % len(brackets))

zeros = []   # (x0, d/dx zst(-x0), bracket index, |zst(-x0)|/max|zst| on adjacent grid points, polished inside bracket, J)
t1 = time.time()
for i in brackets:
    a, b = grid[i], grid[i + 1]
    fa, fb = gv[i], gv[i + 1]
    while b - a > mpf('1e-12'):              # bisection on g
        m = (a + b) / 2; fm = g(m)
        if fa * fm <= 0:
            b, fb = m, fm
        else:
            a, fa = m, fm
    try:
        x0 = mp.findroot(g, (a, b), solver='secant', tol=mpf('1e-28'), verify=False)
    except Exception:
        x0 = (a + b) / 2
    ok = (a - mpf('1e-9') <= x0 <= b + mpf('1e-9'))
    if not ok:
        x0 = (a + b) / 2
    f0 = zst_neg(x0)
    scale = max(abs(zst_neg(grid[i])), abs(zst_neg(grid[i + 1])))
    d0 = dzst_neg(x0)
    zeros.append((x0, d0, i, abs(f0) / scale, ok, Jrule(x0)))
P("%d zeros polished in %.1f s" % (len(zeros), time.time() - t1))

# J-independence of each zero: re-locate with J+4 and compare
maxshift = mpf(0)
for z in zeros:
    x0 = z[0]; J = z[5]
    try:
        x1 = mp.findroot(lambda t: g(t, J + 4), (x0 - mpf('1e-8'), x0 + mpf('1e-8')), solver='secant', verify=False)
    except Exception:
        x1 = mp.findroot(lambda t: g(t, J + 4), (x0 - mpf('1e-6'), x0 + mpf('1e-6')), solver='bisect', verify=False)
    maxshift = max(maxshift, abs(x1 - x0))
P("max |x0(J) - x0(J+4)| over all zeros (independence of J): %.1e" % maxshift)
P("max residual |zst(-x0)| / max|zst| on the adjacent grid points: %.1e" % max(z[3] for z in zeros))
P("all findroot polishes inside their brackets: %s" % all(z[4] for z in zeros))

P("\nfull list of zeros s = -x, x in (0,60), 30 digits, with d/dx zst(-x):")
for k, z in enumerate(zeros):
    P("%3d  x = %s   gap n = %2d  zst' = %s" % (k + 1, mp.nstr(z[0], 30), int(math.ceil(z[0])), mp.nstr(z[1], 12)))

# ----------------------------------------------------------------------------------------------
# 2. per-gap counts, n = 1..60 (gap n := (-n, -n+1)  <=>  x in (n-1, n)), simplicity
# ----------------------------------------------------------------------------------------------
P("\n=== 2. per-gap counts (gap n := (-n,-n+1), i.e. x in (n-1,n)), n = 1..60 ===")
P("    n parity  #sign-changes inside   #zeros  expected  min|g|/max|g| on grid pts away from brackets  simple  status")
viol = []
counts = {}
for n in range(1, 61):
    lo = n - 1
    idx = [i for i, xg in enumerate(grid) if lo < xg < n]
    v = [gv[i] for i in idx]
    # independent bracket count inside the gap: sign changes of g between consecutive grid points both lying
    # strictly inside (lo, n), plus the pair (g(n-0.005), g(n)) with the exact limit g(n) = -pi (-1)^n d_{n+1}
    # (pairs straddling an integer are poles, not zeros, and are handled through the limit value)
    inside = [k for k in range(len(v) - 1) if lo < grid[idx[k]] and grid[idx[k + 1]] < n]
    nsc = sum(1 for k in inside if v[k] * v[k + 1] < 0) + (1 if gv[idx[-1]] * g(mpf(n)) < 0 else 0)
    nz = sum(1 for z in zeros if lo < z[0] < n)
    counts[n] = nz
    expected = 2 if n % 2 == 1 else 1
    # interior grid points whose two neighbours have the same sign as themselves (no bracket adjacent):
    # a tangential (even-multiplicity) zero would force |g| to be small there
    bset = set(brackets) | set(i + 1 for i in brackets)
    inner = [abs(v[k]) for k in range(1, len(v) - 1) if idx[k] not in bset and v[k - 1] * v[k] > 0 and v[k] * v[k + 1] > 0]
    relmin = min(inner) / max(abs(t) for t in v) if inner else mpf(1)
    simple = all(z[1] != 0 for z in zeros if lo < z[0] < n)
    for z in zeros:   # sign of d/dx zst(-x) at the zero must be the sign of the jump of zst between two points
        if lo < z[0] < n:   # on either side of it that lie on the same side of the nearest pole
            x0 = z[0]; h = min(mpf('1e-4'), abs(x0 - mp.nint(x0))) / 2
            if z[1] * (zst_neg(x0 + h) - zst_neg(x0 - h)) <= 0:
                simple = False
    status = "OK" if (n < 5 or (nz == expected and nsc == expected and simple)) else "VIOLATION"
    if status == "VIOLATION":
        viol.append(n)
    if n <= 12 or n % 10 == 0 or status == "VIOLATION":
        P("  %3d   %s            %d                  %d       %d          %.2e                                        %s   %s" % (
            n, "odd " if n % 2 else "even", nsc, nz, expected if n >= 5 else 0, relmin, simple,
            status if n >= 5 else "(n<5: observation only)"))
P("gaps n = 5..60 violating the theorem (even gap: exactly one zero, odd gap: exactly two, all simple): %s" % (viol if viol else "NONE"))
P("zeros in gaps n = 1..4 (Observation obs:gap-census): %s  (expected 2,1,2,1)" % [counts[n] for n in range(1, 5)])
P("total zeros in (0,60): %d ; in gaps n>=5: %d  (expected 3 per pair of gaps: %d)" % (
    len(zeros), sum(counts[n] for n in range(5, 61)), 3 * 28))

# ----------------------------------------------------------------------------------------------
# 3. short spacings in the odd gaps
# ----------------------------------------------------------------------------------------------
P("\n=== 3. short spacings Delta_short(n) in the odd gaps n = 5,7,...,59 ===")
P("    n      x_A (left zero)          x_B (right zero)       n - x_B      Delta        Delta-2/3     (Delta-2/3)n^{3/2}   (Delta-2/3)n^2   (Delta-2/3)n")
ratios = []
for n in range(5, 60, 2):
    z = sorted(z[0] for z in zeros if n - 1 < z[0] < n)
    if len(z) != 2:
        P("  %3d  -- gap does not contain exactly two zeros --" % n); continue
    d = z[1] - z[0]
    nf = mpf(n)
    r32 = (d - mpf(2) / 3) * nf ** mpf('1.5')
    ratios.append((n, d, r32))
    P("  %3d   %s   %s   %s   %s   %s   %s   %s   %s" % (
        n, mp.nstr(z[0], 18), mp.nstr(z[1], 18), mp.nstr(nf - z[1], 10), mp.nstr(d, 16), mp.nstr(d - mpf(2) / 3, 10),
        mp.nstr(r32, 10), mp.nstr((d - mpf(2) / 3) * nf ** 2, 10), mp.nstr((d - mpf(2) / 3) * nf, 10)))
if ratios:
    r = [t[2] for t in ratios]
    P("\n(Delta-2/3) n^{3/2} over odd n = 5..59: min = %s, max = %s, max|.| = %s" % (
        mp.nstr(min(r), 10), mp.nstr(max(r), 10), mp.nstr(max(abs(t) for t in r), 10)))
    P("first five values (n=5..13): %s" % [mp.nstr(t, 8) for t in r[:5]])
    P("last five values (n=51..59): %s" % [mp.nstr(t, 8) for t in r[-5:]])
    xs_ = [math.log(t[0]) for t in ratios]; ys_ = [math.log(abs(t[1] - 2.0 / 3.0)) for t in ratios]
    xm = sum(xs_) / len(xs_); ym = sum(ys_) / len(ys_)
    slope = sum((a - xm) * (b - ym) for a, b in zip(xs_, ys_)) / sum((a - xm) ** 2 for a in xs_)
    P("least-squares slope of log|Delta_short(n)-2/3| against log n over odd n = 5..59: %.4f  (exponent -3/2 means slope -1.5)" % slope)
    P("signs of Delta-2/3 over odd n = 5..59: %s" % sorted(set("positive (Delta > 2/3)" if t[1] > mpf(2) / 3 else "negative (Delta < 2/3)" for t in ratios)))
    P("Delta_short(n) >= 1/2 for all odd n = 5..59: %s ; min Delta = %s at n = %d" % (
        all(t[1] >= mpf('0.5') for t in ratios), mp.nstr(min(t[1] for t in ratios), 12), min(ratios, key=lambda t: t[1])[0]))
    P("limit check: Delta_short(59) - 2/3 = %s" % mp.nstr(ratios[-1][1] - mpf(2) / 3, 10))

# ----------------------------------------------------------------------------------------------
# 4. counting law N(T) = #{x in (0,T) : zst(-x) = 0} vs 3T/2 on [5,60]
# ----------------------------------------------------------------------------------------------
P("\n=== 4. N_R(T) - 3T/2 on [5,60] ===")
xs_sorted = sorted(z[0] for z in zeros)
def NT(T):
    return sum(1 for x in xs_sorted if x < T)
Ts = [mpf(5) + mpf('0.001') * k for k in range(50001)]
dev = [(NT(T) - mpf('1.5') * T, T) for T in Ts]
mn = min(dev); mx = max(dev)
P("N_R(T) - 1.5 T on [5,60] (T-grid step 0.001): min = %s at T = %s ; max = %s at T = %s" % (
    mp.nstr(mn[0], 10), mp.nstr(mn[1], 8), mp.nstr(mx[0], 10), mp.nstr(mx[1], 8)))
P("bounded: %s (|N_R(T) - 1.5T| <= %s)" % (mx[0] - mn[0] < 2, mp.nstr(max(abs(mn[0]), abs(mx[0])), 8)))
P("N_R(T) at T = 5,10,...,60: %s" % [(T, int(NT(mpf(T)))) for T in range(5, 61, 5)])
P("N_R(60) = %d, 1.5*60 = %d ; N_R(T) - 1.5T at integer T = 5..60: %s" % (
    int(NT(mpf(60))), 90, [float(NT(mpf(T)) - mpf('1.5') * T) for T in range(5, 61)]))

# ----------------------------------------------------------------------------------------------
# 5. verdict
# ----------------------------------------------------------------------------------------------
P("\n=== 5. verdict ===")
c5 = all(counts[n] == (2 if n % 2 else 1) for n in range(5, 61))
simple_all = all(z[1] != 0 for z in zeros)
r = [t[2] for t in ratios]
v_ok = (not viol) and c5 and simple_all and len(zeros) == 90 and max(abs(mn[0]), abs(mx[0])) < 1 \
    and all(t[1] >= mpf('0.5') for t in ratios) and max(abs(t) for t in r) < 1
P("per-gap counts n = 5..60 as in thm:gap-counts (even: 1, odd: 2), no other zeros in (4,60): %s" % c5)
P("all zeros simple (d/dx zst(-x) nonzero at every zero, sign consistent with the sign change): %s" % simple_all)
P("Delta_short(n) = 2/3 + O(n^{-3/2}): (Delta-2/3)n^{3/2} stays bounded (max|.| = %s over odd n = 5..59): %s" % (
    mp.nstr(max(abs(t) for t in r), 8), max(abs(t) for t in r) < 1))
P("Delta_short(n) >= 1/2 for all odd n in [5,59]: %s" % all(t[1] >= mpf('0.5') for t in ratios))
P("N_R(T) - 1.5T bounded on [5,60]: %s (range [%s, %s])" % (max(abs(mn[0]), abs(mx[0])) < 1, mp.nstr(mn[0], 8), mp.nstr(mx[0], 8)))
P("VERDICT: %s" % ("CONFIRMED (on (-60,0], numerically, 30 digits; J-independence checked at every zero, "
                    "evaluator cross-checked against the cut-sum)" if v_ok else "NOT CONFIRMED -- see above"))
P("total time %.0f s" % (time.time() - T0))

with open(OUT, "w", encoding="utf-8") as f:
    f.write("\n".join(LINES) + "\n")
print("report written to", OUT)
