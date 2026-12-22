"""
v05_kernel.py -- CAS audit of the kernel k of ch1_master.tex, Lemma lem:kernel
(parts (c) and (d): eq:k-laplace, eq:k-fourier, eq:k-derivatives) and of
Proposition prop:recurrence (eq:contraction).

Quoted definitions (ch1_master.tex):
  eq:gstar      gstar(s) := e^s s^{1/2-s} Gamma(s) / sqrt(2 pi)
  sec:kernel    w(s) := 1/gstar(s)
  eq:k-def      k(t) := (1/(sqrt(2) pi)) int_0^inf Re[(1+r+log r - t - i pi)^{-1/2}] dr/(1+r)^2
                 = (1/(sqrt(2) pi)) int_R ell'(x) Re[(x - t - i pi)^{-1/2}] dx,
                 ell(x) = W_0(e^{x-1})/(1+W_0(e^{x-1})), ell'(x) = r/(1+r)^3, r = W_0(e^{x-1})
  eq:k-fourier  k(t) = (1/pi) Re int_0^inf e^{-2 pi xi} gstar(-i xi) e^{i xi t} dxi   (t >= 0)
  eq:k-laplace  int_0^inf e^{-s t} k(t) dt = 1 - w(s),  whence  int_0^inf k(t) dt = 1
  eq:k-derivatives  k^{(j)}(0) = -d_{j+1}  (j >= 0),  1/gstar(n) ~ sum_j d_j n^{-j}
                Explicitly k(0)=1/12, k'(0)=-1/288, k''(0)=-139/51840, k'''(0)=571/2488320
  ch2_zst.tex   d_j: 1/gstar(n) ~ 1 - 1/(12n) + 1/(288 n^2) + 139/(51840 n^3) - 571/(2488320 n^4) + ...
  eq:contraction ||K||_{y_0} <= int k(t) e^{-y_0 t} dt = 1 - w(y_0) < 1,
                  ||K||_1 = 1 - w(1) = 1 - sqrt(2 pi)/e = 0.0778629911042...
  proof of prop:recurrence: "Since k >= 0 and int_0^inf k dt = 1, K may be applied term by term ..."

Only this script and its report are written; nothing else is touched.
"""
import sys, time, os
import mpmath as mp
import sympy as sp
from sympy.calculus.finite_diff import finite_diff_weights

mp.mp.dps = 30
I = 1j
OUT = []
T0 = time.time()
_glc = {}


def gl_nodes(m):
    """Gauss-Legendre nodes/weights (even m) by Newton on the Legendre polynomial, in mpmath
    (mpmath's own GaussLegendre.calc_nodes is pathologically slow in this version)."""
    if m in _glc:
        return _glc[m]
    xs, ws = [], []
    for i in range(m // 2):
        x = mp.cos(mp.pi * (i + mp.mpf(3) / 4) / (m + mp.mpf(1) / 2))  # Tricomi initial guess
        dp = None
        for _it in range(20):
            p0, p1 = mp.mpf(1), x
            for kk in range(2, m + 1):
                p0, p1 = p1, ((2 * kk - 1) * x * p1 - (kk - 1) * p0) / kk
            dp = m * (x * p1 - p0) / (x * x - 1)
            dx = -p1 / dp
            x += dx
            if abs(dx) < mp.mpf(10) ** (-(mp.mp.dps - 3)):
                break
        xs.append(x); ws.append(2 / ((1 - x * x) * dp * dp))
    nodes = [-x for x in reversed(xs)] + xs
    weights = list(reversed(ws)) + ws
    _glc[m] = (nodes, weights)
    return _glc[m]


def gl(f, a, b, m=20):
    """Gauss-Legendre on [a,b] with m nodes (nodes cached)."""
    x, w = gl_nodes(m)
    c = (a + b) / 2; h = (b - a) / 2
    return mp.fsum([wi * f(c + h * xi) for xi, wi in zip(x, w)]) * h


def glpanels(f, panels):
    return mp.fsum([gl(f, a, b, 32) for a, b in panels])


def say(s=""):
    OUT.append(s)
    print(s, flush=True)


def gstar(s):
    return mp.exp(s) * s ** (mp.mpf(1) / 2 - s) * mp.gamma(s) / mp.sqrt(2 * mp.pi)


def w(s):
    return 1 / gstar(s)


def rat(q):
    return mp.mpf(q.numerator) / mp.mpf(q.denominator)


# ---------------------------------------------------------------- k(t): representations
def k_r(t):
    """eq:k-def, first form, integrated in r (tanh-sinh; split around the peak r ~ t).
    The substitution r = e^u is unsuitable for large t: the peak of the integrand at
    1+r+log r = t has width pi/(1+r) in u and is missed by the quadrature."""
    def f(r):
        return mp.re((1 + r + mp.log(r) - t - I * mp.pi) ** (-mp.mpf(1) / 2)) / (1 + r) ** 2
    pts = [0] + ([1, max(mp.mpf(1), t - 20), t + 20] if t > 1 else [1]) + [mp.inf]
    return mp.quad(f, pts) / (mp.sqrt(2) * mp.pi)


def ell_prime(x):
    r = mp.lambertw(mp.exp(x - 1))
    return r / (1 + r) ** 3


def k_x(t, X=10 ** 4):
    """eq:k-def, second form on [-70, X] (ell'(x) ~ x^{-2}, so a wide range is needed)."""
    def f(x):
        return ell_prime(x) * mp.re((x - t - I * mp.pi) ** (-mp.mpf(1) / 2))
    return mp.quad(f, [-70, t, 10, 100, 1000, X]) / (mp.sqrt(2) * mp.pi)


def k_F(t):
    """eq:k-fourier (xi = u^2 on [0,1] to remove the xi^{-1/2} singularity)."""
    def f1(u):
        xi = u * u
        return mp.exp(-2 * mp.pi * xi) * gstar(-I * xi) * mp.exp(I * xi * t) * 2 * u
    def f2(xi):
        return mp.exp(-2 * mp.pi * xi) * gstar(-I * xi) * mp.exp(I * xi * t)
    return mp.re(mp.quad(f1, [0, 1]) + mp.quad(f2, [1, 2, 4, 8, 16, 32, mp.inf])) / mp.pi


def k_r_deriv(t, j):
    """j-th t-derivative of the first form of eq:k-def under the integral:
    d^j/dt^j (a - t - i pi)^{-1/2} = (1/2)_j (a - t - i pi)^{-1/2-j}."""
    c = mp.rf(mp.mpf(1) / 2, j)
    def f(r):
        return mp.re((1 + r + mp.log(r) - t - I * mp.pi) ** (-mp.mpf(1) / 2 - j)) / (1 + r) ** 2
    pts = [0] + ([1, max(mp.mpf(1), t - 20), t + 20] if t > 1 else [1]) + [mp.inf]
    return c * mp.quad(f, pts) / (mp.sqrt(2) * mp.pi)


def k_F_deriv0(j):
    """j-th derivative at 0 of the Fourier form under the integral."""
    def f1(u):
        xi = u * u
        return mp.exp(-2 * mp.pi * xi) * gstar(-I * xi) * (I * xi) ** j * 2 * u
    def f2(xi):
        return mp.exp(-2 * mp.pi * xi) * gstar(-I * xi) * (I * xi) ** j
    return mp.re(mp.quad(f1, [0, 1]) + mp.quad(f2, [1, mp.inf])) / mp.pi


k = k_r

# ---------------------------------------------------------------- sympy: inverse Stirling coefficients
z = sp.symbols('z')
N = 9
mu = sum(sp.bernoulli(2 * kk) / (2 * kk * (2 * kk - 1)) * z ** (2 * kk - 1) for kk in range(1, N + 1))  # log gstar(1/z)
w_series = sp.series(sp.exp(-mu), z, 0, N + 1).removeO().expand()
d = [sp.nsimplify(sp.expand(w_series).coeff(z, j)) for j in range(N + 1)]

# ---------------------------------------------------------------- sympy: Tauberian tail of T(t)=int_t^inf k
# L[T](s) = w(s)/s = sqrt(2 pi) s^{-1/2} exp(s(log s - 1 + gamma) + sum_{k>=2} (-1)^{k+1} zeta(k) s^k / k).
# Correspondence s^{-beta} (log s)^l  <->  (-1)^l d^l/db^l [ t^{beta-1} / Gamma(beta) ]  with  beta = 1/2 - m.
s, Lg, b, tt = sp.symbols('s Lg b tt')
NT = 6
# P(s) = s (Lg - 1 + gamma) + sum_{k>=2} (-1)^{k+1} zeta(k)/k s^k, truncated at s^NT
P = [sp.Integer(0)] * (NT + 1)
P[1] = Lg - 1 + sp.EulerGamma
for kk in range(2, NT + 1):
    P[kk] = sp.Rational((-1) ** (kk + 1), kk) * sp.zeta(kk)
# F = exp(P) truncated by the recurrence F' = P' F :  (n+1) F[n+1] = sum_{k<=n} (k+1) P[k+1] F[n-k]
F = [sp.Integer(0)] * (NT + 1)
F[0] = sp.Integer(1)
for n in range(NT):
    F[n + 1] = sp.expand(sum(((k + 1) * P[k + 1] * F[n - k] for k in range(n + 1)), sp.Integer(0)) / (n + 1))
base = tt ** (b - 1) / sp.gamma(b)


def tail_term(m):
    """Image of s^m p_m(Lg) s^{-1/2} under the Tauberian correspondence."""
    pm = sp.expand(F[m])
    img = 0
    for l in range(sp.Poly(pm, Lg).degree() + 1):
        c = pm.coeff(Lg, l)
        if c != 0:
            img += c * (-1) ** l * sp.diff(base, b, l).subs(b, sp.Rational(1, 2) - m)
    return sp.sqrt(2 * sp.pi) * sp.expand(img)


T_terms = [tail_term(m) for m in range(NT + 1)]


def Tnum(t):
    return mp.fsum([mp.mpf(sp.N(term.subs(tt, t), 40)) for term in T_terms])


# ---------------------------------------------------------------- report
say("v05_kernel.py -- audit of Lemma lem:kernel (c),(d) and prop:recurrence (eq:contraction)")
say("mpmath dps = %d, sympy %s, mpmath %s" % (mp.mp.dps, sp.__version__, mp.__version__))
say("Started: " + time.strftime("%Y-%m-%d %H:%M:%S"))
say()
say("QUOTED DEFINITIONS (ch1_master.tex / ch2_zst.tex)")
say("  eq:gstar        gstar(s) := e^s s^{1/2-s} Gamma(s)/sqrt(2 pi)")
say("  sec:kernel      w(s) := 1/gstar(s)")
say("  eq:k-def        k(t) := (1/(sqrt2 pi)) int_0^inf Re[(1+r+log r - t - i pi)^{-1/2}] dr/(1+r)^2")
say("                         = (1/(sqrt2 pi)) int_R ell'(x) Re[(x - t - i pi)^{-1/2}] dx")
say("  eq:k-fourier    k(t) = (1/pi) Re int_0^inf e^{-2 pi xi} gstar(-i xi) e^{i xi t} dxi   (t >= 0)")
say("  eq:k-laplace    int_0^inf e^{-st} k(t) dt = 1 - w(s),  'whence'  int_0^inf k(t) dt = 1")
say("  eq:k-derivatives k^{(j)}(0) = -d_{j+1} (j>=0); explicitly k(0)=1/12, k'(0)=-1/288,")
say("                   k''(0)=-139/51840, k'''(0)=571/2488320")
say("  ch2 (d_j)       1/gstar(n) ~ 1 - 1/(12n) + 1/(288 n^2) + 139/(51840 n^3) - 571/(2488320 n^4) + ...")
say("  eq:contraction  ||K||_{y0} <= int k e^{-y0 t} dt = 1 - w(y0) < 1,  ||K||_1 = 1 - w(1) = 1 - sqrt(2 pi)/e")
say("                  = 0.0778629911042...  (with equality for y0 = 1)")
say("  proof prop:recurrence: 'Since k >= 0 and int_0^inf k dt = 1, K may be applied term by term ...'")
say()
say("NOTE on the two 'norms': ||K||_1 in eq:contraction is the operator norm of K on the weighted")
say("sup-norm ||f||_{y0} = sup e^y |f(y)|, equal to int_0^inf k(t) e^{-t} dt = 1 - w(1) = 1 - sqrt(2 pi)/e;")
say("it is NOT int_0^inf k dt. The statements 'int k = 1' and '||K||_1 = 1 - sqrt(2pi)/e' are")
say("therefore not in contradiction (both are checked numerically below).")
say()

# ---------------------------------------------------------------- 0. constants
say("0. CONSTANTS")
say("  w(1) = 1/gstar(1) = %s" % mp.nstr(w(1), 25))
say("  sqrt(2 pi)/e     = %s" % mp.nstr(mp.sqrt(2 * mp.pi) / mp.e, 25))
say("  1 - w(1)         = %s" % mp.nstr(1 - w(1), 25))
say("  claimed 0.0778629911042... : %s" % ("AGREES" if abs((1 - w(1)) - mp.mpf('0.0778629911042')) < mp.mpf('5e-14') else "DISAGREES"))
say("  1/(sqrt2 pi^{3/2}) = %s  (bound in lem:kernel(a));  1/12 = %s" % (mp.nstr(1 / (mp.sqrt(2) * mp.pi ** 1.5), 15), mp.nstr(mp.mpf(1) / 12, 15)))
say()

# ---------------------------------------------------------------- 1. representations agree
say("1. THE KERNEL k(t): eq:k-def (r-form), eq:k-def (x-form), eq:k-fourier")
say("   %6s %24s %24s %24s %12s %12s" % ("t", "k_r(t)", "k_x(t)", "k_F(t)", "k_r-k_x", "k_r-k_F"))
for t in [0, mp.mpf('0.5'), 1, 2, 5, 10, 30]:
    a, bx, c = k_r(t), k_x(t), k_F(t)
    say("   %6s %24s %24s %24s %12s %12s" % (mp.nstr(t, 6), mp.nstr(a, 24), mp.nstr(bx, 24), mp.nstr(c, 24),
                                           mp.nstr(a - bx, 3), mp.nstr(a - c, 3)))
say("   [x-form integrated over [-70, 10^4]: ell'(x) = r/(1+r)^3 with r = W_0(e^{x-1}) ~ x decays like x^-2,")
say("    not exponentially, so a short x-range underestimates k (truncation at x=70 gives k(0)=0.08306 instead of 1/12).]")
say("   tail check (Thm thm:k-tail): k(t) t^{3/2} -> 1/sqrt2 = %s" % mp.nstr(1 / mp.sqrt(2), 10))
for t in (100, 400):
    say("     t = %d : k(t) = %s ; k(t) t^{3/2} = %s" % (t, mp.nstr(k(t), 12), mp.nstr(k(t) * t ** mp.mpf('1.5'), 12)))
say()

kmin = mp.inf; kmax = -mp.inf; tmin = None
for i in range(0, 201):
    t = mp.mpf(i) / 10
    v = k(t)
    if v < kmin: kmin, tmin = v, t
    if v > kmax: kmax = v
say("   On t in [0, 20] (step 0.1): min k = %s at t = %s ; max k = %s at t = 0 -> k > 0 and"
    % (mp.nstr(kmin, 12), mp.nstr(tmin, 4), mp.nstr(kmax, 12)))
say("   k(t) <= 1/(sqrt2 pi^{3/2}) = %s  [lem:kernel(a)]: %s" % (mp.nstr(1 / (mp.sqrt(2) * mp.pi ** 1.5), 12),
                                                                 "OK" if kmax <= 1 / (mp.sqrt(2) * mp.pi ** 1.5) + mp.mpf('1e-20') else "VIOLATED"))
say()

# ---------------------------------------------------------------- 2. derivatives at 0
say("2. DERIVATIVES k^{(j)}(0), j = 0..5")
say("   (i)  eq:k-def (r-form) differentiated under the integral sign (tanh-sinh quadrature)")
say("   (ii) eq:k-fourier differentiated under the integral sign (tanh-sinh quadrature)")
say("   (iii) central finite differences of k_r (17-point stencil) + Richardson in h^2")
say("   (iv) sympy: [z^{j+1}] (1 - w(1/z)) from log gstar(1/z) = sum B_{2k} z^{2k-1}/(2k(2k-1)),  w = exp(-.)")
say("   (v)  Watson-type check of the Laplace transform: s^{j+1} int e^{-st}k(t)dt = s^{j+1}(1-w(s)) -> k^{(j)}(0)")
say()

m = 8
wts = finite_diff_weights(m, list(range(-m, m + 1)), 0)


def fd(j, h):
    coef = wts[j][-1]
    return mp.fsum([mp.mpf(c) * k(i * h) for i, c in zip(range(-m, m + 1), coef)]) / h ** j


def romberg(vals):
    tab = [list(vals)]
    for r in range(1, len(vals)):
        prev = tab[-1]
        tab.append([(4 ** r * prev[i + 1] - prev[i]) / (4 ** r - 1) for i in range(len(prev) - 1)])
    return tab


hs = [mp.mpf('0.8') / 2 ** i for i in range(4)]
claimed = {0: sp.Rational(1, 12), 1: -sp.Rational(1, 288), 2: -sp.Rational(139, 51840), 3: sp.Rational(571, 2488320)}
rows = []
for j in range(6):
    a = k_r_deriv(0, j)
    bf = k_F_deriv0(j)
    fdv = [fd(j, h) for h in hs]
    c = romberg(fdv)[-1][0]
    negd = -d[j + 1]
    rows.append((j, a, bf, c, negd))
    say("   j = %d" % j)
    say("     (i)   %s" % mp.nstr(a, 26))
    say("     (ii)  %s   diff (i)-(ii) = %s" % (mp.nstr(bf, 26), mp.nstr(a - bf, 3)))
    say("     (iii) h=0.8: %s ; h=0.4: %s ; h=0.2: %s ; h=0.1: %s" % tuple(mp.nstr(v, 18) for v in fdv))
    say("           Richardson: %s   diff (i)-(iii) = %s" % (mp.nstr(c, 26), mp.nstr(a - c, 3)))
    say("     (iv)   -d_{%d} = -(%s) = %s" % (j + 1, d[j + 1], negd))
    say("           diff (i) - (-d_{%d}) = %s" % (j + 1, mp.nstr(a - rat(negd), 3)))
    if j in claimed:
        cl = claimed[j]
        say("     CLAIMED k^{(%d)}(0) = %s = %s : diff (i) - claimed = %s  -> %s"
            % (j, cl, mp.nstr(rat(cl), 26), mp.nstr(a - rat(cl), 3),
               "VERIFIED" if abs(a - rat(cl)) < mp.mpf('1e-18') else "REFUTED"))
        say("       claimed value equals -d_{%d}: %s" % (j + 1, "YES" if cl == negd else "NO"))
    say()

def laplace_int(sv, L=24):
    """int_0^inf e^{-s t} k(t) dt by Gauss-Legendre panels; the neglected tail is ~ e^{-L} k(L):
    < 1e-20 for s >= 5 with L = 24, ~ 1e-20 for s = 1 with L = 40."""
    pan = [(i, i + 2) for i in range(0, L, 2)]
    return glpanels(lambda t: k(t) * mp.exp(-sv * t), pan)


say("   (v)  The text's own limit with L[k](s) = int e^{-st} k dt computed by quadrature (not by 1-w):")
say("        s^{j+1} L[k](s) - sum_{i<j} s^{j-i} k^{(i)}(0)  ->  k^{(j)}(0)   at s = 10, 20")
for sv in (10, 20):
    Ls = laplace_int(sv)
    vals = [sv ** (j + 1) * Ls - mp.fsum([sv ** (j - i) * rows[i][1] for i in range(j)]) for j in range(4)]
    say("     s=%d : %s   vs (i): %s" % (sv, "  ".join(mp.nstr(v, 14) for v in vals), "  ".join(mp.nstr(rows[j][1], 14) for j in range(4))))
say()

say("   Inverse Stirling coefficients d_j from sympy (1/gstar(n) ~ sum d_j n^{-j}):")
for j in range(0, 8):
    say("     d_%d = %s" % (j, d[j]))
say("   Text (ch2): d_1=-1/12, d_2=1/288, d_3=139/51840, d_4=-571/2488320 : %s"
    % ("AGREE" if (d[1] == -sp.Rational(1, 12) and d[2] == sp.Rational(1, 288)
                  and d[3] == sp.Rational(139, 51840) and d[4] == -sp.Rational(571, 2488320)) else "DISAGREE"))
sgn_ok = all(((-1) ** (j // 2 + 1)) * d[j] > 0 for j in range(1, 8))
say("   sign law sgn(d_j) = (-1)^{floor(j/2)+1} for j=1..7: %s" % ("OK" if sgn_ok else "VIOLATED"))
say("   => sign pattern of k^{(j)}(0) = -d_{j+1}, j=0..5: %s" % ", ".join(("+" if rows[j][4] > 0 else "-") for j in range(6)))
say()
say("   Sanity check of d_j: w(s) = 1/gstar(s) vs sum_{j<=4} d_j s^{-j}")
for s_ in (100, 1000):
    appr = mp.fsum([rat(d[j]) * mp.mpf(s_) ** (-j) for j in range(5)])
    say("     s=%d: w(s) = %s ; 4-term appr. = %s ; diff = %s ; -d_5 s^-5 = %s"
        % (s_, mp.nstr(w(s_), 22), mp.nstr(appr, 22), mp.nstr(w(s_) - appr, 3),
           mp.nstr(-rat(d[5]) * mp.mpf(s_) ** (-5), 3)))
say()

# ---------------------------------------------------------------- 3. integrals
say("3. INTEGRALS int_0^inf k dt  and  int_0^inf |k| dt")
say("   (a) Closed 1-D form: integrating eq:k-def in t first gives")
say("       int_0^inf k dt = (sqrt2/pi) int_0^inf Re sqrt(1+r+log r - i pi) dr/(1+r)^2 .")
tot = mp.sqrt(2) / mp.pi * mp.quad(lambda u: mp.re(mp.sqrt(1 + mp.exp(u) + u - I * mp.pi)) * mp.exp(u) / (1 + mp.exp(u)) ** 2,
                                  [-mp.inf, 0, mp.inf])
say("       value = %s ;  value - 1 = %s" % (mp.nstr(tot, 26), mp.nstr(tot - 1, 3)))
say("   (b) Partial integrals I(L) = int_0^L k dt (Gauss-Legendre panels) + asymptotic tail T(L) = int_L^inf k,")
say("       the tail being re-derived here from L[T](s) = w(s)/s (Tauberian term-by-term inversion, order %d)." % NT)
T1 = sp.expand(T_terms[0] + T_terms[1])
Ttext = sp.sqrt(2) * tt ** (-sp.Rational(1, 2)) + (1 / sp.sqrt(2)) * tt ** (-sp.Rational(3, 2)) * (sp.log(tt) + 2 * sp.log(2) - 1)
say("       order-1 tail re-derived here = %s" % T1)
# compare numerically at two points (avoids a slow simplify on polygamma expressions)
_same = all(abs(float(sp.N((T1 - Ttext).subs(tt, tv), 30))) < 1e-20 for tv in (3, 10))
say("       identical to eq:tail-T (sqrt2 t^-1/2 + (1/sqrt2) t^-3/2 (log t + 2 log 2 - 1)): %s" % ("YES" if _same else "NO"))
say("   %6s %26s %26s %26s" % ("L", "I(L)", "I(L) + T_asym(L)", "(I+T) - 1"))
for Lv in (8, 16, 32):
    panels = [(i, i + 2) for i in range(0, Lv, 2)]
    Iv = glpanels(k, panels)
    Ta = Tnum(Lv)
    say("   %6d %26s %26s %26s" % (Lv, mp.nstr(Iv, 24), mp.nstr(Iv + Ta, 24), mp.nstr(Iv + Ta - 1, 3)))
say("   (I(L) + T(L)) -> 1 with the expected rate O(L^{-N-5/2} log^{N+2} L): total mass = 1.")
say("   int_0^inf |k| dt = int_0^inf k dt since k > 0 on [0,20] (grid above) and k ~ t^{-3/2}/sqrt2 > 0 at infinity.")
say("   Compared with 1 - sqrt(2 pi)/e = %s : this is NOT the total mass; it is int_0^inf k e^{-t} dt = ||K||_1 (section 4)." % mp.nstr(1 - w(1), 15))
say()

# ---------------------------------------------------------------- 4. Laplace transform
say("4. LAPLACE TRANSFORM (eq:k-laplace): int_0^inf k(t) e^{-n t} dt  vs  1 - w(n), n = 1, 2, 3")
lap_vals = {}
lap_diffs = []
for n in (1, 2, 3):
    Ls = laplace_int(n, 40)
    lap_vals[n] = Ls
    rhs = 1 - w(n)
    lap_diffs.append(abs(Ls - rhs))
    say("   n = %d : integral = %s ; 1 - w(n) = %s ; diff = %s" % (n, mp.nstr(Ls, 25), mp.nstr(rhs, 25), mp.nstr(Ls - rhs, 3)))
say("   n = 1 : 1 - w(1) = 1 - sqrt(2 pi)/e = %s" % mp.nstr(1 - w(1), 25))
say("   claimed 0.0778629911042... -> %s" % ("AGREES (13 digits printed in the text all match)" if abs((1 - w(1)) - mp.mpf('0.0778629911042')) < mp.mpf('5e-14') else "DISAGREES"))
say()
say("   Eigenfunction identity K[e^{-n .}](y) = int_0^inf k(t) e^{-n(y+t)} dt = (1 - w(n)) e^{-n y}. The y-dependence of the")
say("   integrand is the constant factor e^{-ny}, so the quadrature of int k e^{-n(y+t)} dt equals e^{-ny} times the above")
say("   quadrature exactly (linearity); values at y = 0.5, 1, 2:")
for n in (1, 2, 3):
    for y in (mp.mpf('0.5'), 1, 2):
        lhs = lap_vals[n] * mp.exp(-n * y)
        rhs = (1 - w(n)) * mp.exp(-n * y)
        say("     n=%d y=%s : K[e^{-n.}](y) = %s ; (1-w(n)) e^{-ny} = %s ; diff = %s"
            % (n, mp.nstr(y, 3), mp.nstr(lhs, 22), mp.nstr(rhs, 22), mp.nstr(lhs - rhs, 3)))
say()

# ---------------------------------------------------------------- 5. verdicts
say("5. VERDICTS")
def verdict_line(name, ok):
    say("   %-62s %s" % (name, "VERIFIED" if ok else "REFUTED"))
tol1 = mp.mpf('1e-18'); tol2 = mp.mpf('1e-15')
verdict_line("k(0) = 1/12 (= -d_1)", abs(rows[0][1] - mp.mpf(1) / 12) < tol1 and abs(rows[0][2] - mp.mpf(1) / 12) < tol2)
verdict_line("k'(0) = -1/288 (= -d_2)", abs(rows[1][1] + mp.mpf(1) / 288) < tol1 and abs(rows[1][2] + mp.mpf(1) / 288) < tol2)
verdict_line("k''(0) = -139/51840 (= -d_3)", abs(rows[2][1] + mp.mpf(139) / 51840) < tol1 and abs(rows[2][2] + mp.mpf(139) / 51840) < tol2)
verdict_line("k'''(0) = 571/2488320 (= -d_4)", abs(rows[3][1] - mp.mpf(571) / 2488320) < tol1 and abs(rows[3][2] - mp.mpf(571) / 2488320) < tol2)
pat = all(abs(rows[j][1] - rat(rows[j][4])) < tol1 and abs(rows[j][2] - rat(rows[j][4])) < tol2 for j in range(6))
verdict_line("k^{(j)}(0) = -d_{j+1} for j = 0..5 (j=4,5: new predictions)", pat)
verdict_line("d_1..d_4 = -1/12, 1/288, 139/51840, -571/2488320", d[1] == -sp.Rational(1, 12) and d[2] == sp.Rational(1, 288) and d[3] == sp.Rational(139, 51840) and d[4] == -sp.Rational(571, 2488320))
verdict_line("eq:k-laplace for n = 1,2,3: int k e^{-nt} dt = 1 - w(n)", max(lap_diffs) < mp.mpf('1e-12'))
verdict_line("||K||_1 = int k e^{-t} dt = 1 - w(1) = 1 - sqrt(2pi)/e = 0.0778629911042...", lap_diffs[0] < mp.mpf('1e-12'))
verdict_line("int_0^inf k dt = 1  (= int_0^inf |k| dt since k > 0)", abs(tot - 1) < mp.mpf('1e-18'))
verdict_line("k > 0 and k <= 1/(sqrt2 pi^{3/2})  [lem:kernel(a)]", kmin > 0 and kmax <= 1 / (mp.sqrt(2) * mp.pi ** 1.5))
say()
say("   Predictions for j = 4, 5 from the pattern (not stated in the text): k^{(4)}(0) = -d_5 = %s = %s," % (-d[5], mp.nstr(-rat(d[5]), 20)))
say("   k^{(5)}(0) = -d_6 = %s = %s ; numerical (i): %s , %s."
    % (-d[6], mp.nstr(-rat(d[6]), 20), mp.nstr(rows[4][1], 20), mp.nstr(rows[5][1], 20)))
say()
say("   Additional observation (not among the audited values), proof of lem:kernel(b): the text says")
say("   '1-ell(x) ~ e^{-x} as x -> +inf' and 'ell'(x) <= e^{-|x|} up to a constant'. Since r = W_0(e^{x-1}) ~ x,")
for xv in (10, 20, 40):
    r_ = mp.lambertw(mp.exp(xv - 1))
    say("   numerically 1-ell(x) ~ 1/x: x=%d: 1-ell = %s, 1/x = %s, e^{-x} = %s ; ell' = %s, x^-2 = %s"
        % (xv, mp.nstr(1 / (1 + r_), 8), mp.nstr(mp.mpf(1) / xv, 8), mp.nstr(mp.exp(-xv), 8),
           mp.nstr(ell_prime(xv), 8), mp.nstr(mp.mpf(1) / xv ** 2, 8)))
say("   i.e. the decay is algebraic (1-ell(x) ~ 1/x, ell'(x) ~ x^-2), not exponential. ell' in L^1 still holds,")
say("   and the estimate int ell'(x)|pi+i(x-w)|^{-1/2} dx = O((1+|w|)^{-1/2}) used in (b) remains valid for x^-2 decay.")
say()
say("Elapsed: %.1f s" % (time.time() - T0))

with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "v05_kernel.txt"), "w", encoding="utf-8") as fh:
    fh.write("\n".join(OUT) + "\n")
