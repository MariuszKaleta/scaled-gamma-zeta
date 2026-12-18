# Certificate: the kernel varrho(p) = e^{-p/2} rho(e^p) is strictly PF_3 but not PF_4.
# Fully self-contained (mpmath interval arithmetic, exact rational arithmetic, sympy for one identity).
# Run:  python ch3_pf3_certificate.py      (prints CERTIFICATE PASSED at the end)
#
# Notation (as in Theorem thm:pf3-strict of ch3_prob.tex):
#   t = e^p, w = 1 + W_0(-e^{-1-t}) in (0,1), i.e. the unique root of  t = -w - log(1-w),
#   delta = 1 - w, rho = (1-w)/w,  varrho(p) = e^{-p/2} (1-w)/w,
#   Lambda(p) = log varrho(p),  Q = 2 L''^3 + L'' L'''' - L'''^2,
#   Q = -2 t^3 (1+rho)^5 N(w) / w^7  with
#   N(w) = w^6(1+2d) - 2 d w^4 (5+4d) t + d w^2 (1+23d+12d^2) t^2 - 6 d^3 (3+d) t^3,   d = 1-w.
# Statement certified:
#   (1) N(w) > 0 on (0,1)  [=> Q < 0 on R], (2) a 4x4 minor of varrho at p = -12 is negative,
#   (3) the 3x3 minor with the same kind of nodes is positive.
import sys
from fractions import Fraction as Fr
import mpmath as mp
from mpmath import iv, mpf
import sympy as sp

sys.stdout.reconfigure(line_buffering=True)
ok_all = True


def ok(cond, msg):
    global ok_all
    print(('  ok   ' if cond else '  FAIL ') + msg, flush=True)
    ok_all = ok_all and bool(cond)


def Nval(w, t, d):
    return (w**6 * (1 + 2 * d) - 2 * d * w**4 * (5 + 4 * d) * t
            + d * w**2 * (1 + 23 * d + 12 * d**2) * t**2 - 6 * d**3 * (3 + d) * t**3)


# ------------------------------------------------------------------ (1a) exact Taylor coefficients
print('(1a) Taylor coefficients of N at 0, degrees 9..60, exact rational arithmetic', flush=True)
DEG = 60


def pmul(a, b):
    c = [Fr(0)] * (DEG + 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                if y and i + j <= DEG:
                    c[i + j] += x * y
    return c


def padd(*args):
    c = [Fr(0)] * (DEG + 1)
    for a in args:
        for i, x in enumerate(a):
            c[i] += x
    return c


def pscale(a, s):
    return [x * s for x in a]


one = [Fr(1)] + [Fr(0)] * DEG
w_ = [Fr(0), Fr(1)] + [Fr(0)] * (DEG - 1)
dl = [Fr(1), Fr(-1)] + [Fr(0)] * (DEG - 1)              # 1 - w
tt = [Fr(0)] * DEG + [Fr(0)]
tt = [Fr(0), Fr(0)] + [Fr(1, k) for k in range(2, DEG + 1)]  # sum_{k>=2} w^k / k
t2 = pmul(tt, tt)
t3 = pmul(t2, tt)


def wpow(k):
    r = one
    for _ in range(k):
        r = pmul(r, w_)
    return r


Npoly = padd(
    pmul(wpow(6), padd(one, pscale(dl, 2))),
    pscale(pmul(pmul(pmul(dl, wpow(4)), tt), padd(pscale(dl, 4), [Fr(5)] + [Fr(0)] * DEG)), Fr(-2)),
    pmul(pmul(pmul(dl, wpow(2)), padd(one, pscale(dl, 23), pscale(pmul(dl, dl), 12))), t2),
    pscale(pmul(pmul(pmul(pmul(dl, dl), dl), padd([Fr(3)] + [Fr(0)] * DEG, dl)), t3), -6),
)
low_deg = min(k for k in range(DEG + 1) if Npoly[k] != 0)
print('  lowest degree with nonzero coefficient:', low_deg, flush=True)
ok(low_deg == 9, 'N starts at degree 9')
ok(Npoly[9] == Fr(1, 72) and Npoly[10] == Fr(13, 360) and Npoly[11] == Fr(1, 20), 'c9, c10, c11 = 1/72, 13/360, 1/20')
allpos = all(Npoly[k] > 0 for k in range(9, DEG + 1))
ok(allpos, 'coefficients of degrees 9..60 all positive')
print('  N(w) = w^9 (1/72 + 13 w/360 + w^2/20 + ... + %s w^51)' % Npoly[DEG], flush=True)

# ------------------------------------------------------------------ (1b) tail of the Taylor series on (0, 1/2]
# Coefficient majorant: t(w) = sum_{k>=2} w^k/k <= T(w) := w^2/(2(1-w)) coefficientwise (1/k <= 1/2),
# and a polynomial F with coefficients of both signs satisfies |F| <= F^+ coefficientwise, where
# F^+ has the absolute values of the coefficients.  Since T^m = w^{2m} (2(1-w))^{-m},
#   [w^n] (F^+ (1-w)^{-m}) = sum_i F^+[i] binom(n-i+m-1, m-1),
# a polynomial in n of degree m-1 once n >= deg F^+.  Hence for k >= 10, with c_k = [w^k] N,
#   |c_k| <= beta_k = 15 k^2 - (277/2) k + 1263/4
# (the w^6(1+2d) term has degree 7 and contributes nothing for k >= 61).
print('(1b) tail of the Taylor series of N on (0, 1/2] via the coefficient majorant', flush=True)
FBp = pscale(pmul(dl, padd(pscale(dl, 4), [Fr(5)] + [Fr(0)] * DEG)), -2)      # -2 d (5+4d)
FCp = pmul(dl, padd(one, pscale(dl, 23), pscale(pmul(dl, dl), 12)))            # d (1+23d+12d^2)
FDp = pscale(pmul(pmul(dl, dl), padd([Fr(3)] + [Fr(0)] * DEG, dl)), -6)        # -6 d^2 (3+d);  D-term = FDp * d * t^3
FBp_full = pmul(FBp, wpow(4))                                                  # F_B = FBp w^4
FCp_full = pmul(FCp, wpow(2))                                                  # F_C = FCp w^2
FDp_full = pmul(FDp, dl)                                                       # F_D = -6 d^3 (3+d)


def plus_coeffs(p, n):
    return [abs(p[i]) if i <= DEG else Fr(0) for i in range(n)]


FBc, FCc, FDc = plus_coeffs(FBp, 3), plus_coeffs(FCp, 4), plus_coeffs(FDp_full, 5)
ok([x for x in FBc if x] == [Fr(18), Fr(26), Fr(8)] and [x for x in FCc if x] == [Fr(36), Fr(83), Fr(59), Fr(12)]
   and [x for x in FDc if x] == [Fr(24), Fr(78), Fr(90), Fr(42), Fr(6)],
   'F_B^+ = 18+26w+8w^2 (times w^4), F_C^+ = 36+83w+59w^2+12w^3 (times w^2), F_D^+ = 24+78w+90w^2+42w^3+6w^4')
sB = sum(FBc)
sC1, sC2 = sum(FCc), sum(i * FCc[i] for i in range(len(FCc)))
sD1 = sum(FDc)
sD2 = sum(i * FDc[i] for i in range(len(FDc)))
sD3 = sum(i * i * FDc[i] for i in range(len(FDc)))
ok(sB == 52 and sC1 == 190 and sC2 == 237 and sD1 == 240 and sD2 == 408 and sD3 == 912,
   'coefficient sums of F_B^+, F_C^+, F_D^+: 52; 190, 237; 240, 408, 912')


def beta(k):
    return (Fr(sB, 2) + Fr(sC1 * (k - 5) - sC2, 4)
            + Fr(sD1 * (k - 5) * (k - 4) - sD2 * (2 * k - 9) + sD3, 16))


ok(all(beta(k) == 15 * k * k - Fr(277, 2) * k + Fr(1263, 4) for k in range(10, 200)),
   'beta_k = 15 k^2 - (277/2) k + 1263/4 for k >= 10')
# the closed form is checked against the truncated majorant series Maj = F_B^+ w^4 T + F_C^+ w^2 T^2 + F_D^+ T^3
Tser = [Fr(0), Fr(0)] + [Fr(1, 2)] * (DEG - 1)
Fp = lambda c: c + [Fr(0)] * (DEG + 1 - len(c))
Maj = padd(pmul(Fp(FBc), pmul(wpow(4), Tser)), pmul(Fp(FCc), pmul(wpow(2), pmul(Tser, Tser))),
           pmul(Fp(FDc), pmul(pmul(Tser, Tser), Tser)))
ok(all(Maj[k] == beta(k) for k in range(10, DEG + 1)), 'closed form beta_k agrees with the majorant series on k = 10..60')
ok(all(abs(Npoly[k]) <= Maj[k] for k in range(9, DEG + 1)), '|c_k| <= beta_k for k = 10..60 (exact)')
iv.dps = 40
x = iv.mpf(1) / 2
K = 61
S0 = x**K / (1 - x)
S1 = x**K * (K - (K - 1) * x) / (1 - x)**2
S2 = x**K * (K**2 + (-2 * K**2 + 2 * K + 1) * x + (K - 1)**2 * x**2) / (1 - x)**3
tau = 15 * S2 - iv.mpf(217) / 2 * S1 + iv.mpf(579) / 4 * S0      # sum_{k>=61} beta_k 2^{-k}, closed form
print('  sum_{k>=61} beta_k 2^-k <= %s, 2^9 times it <= %s, 1/72 = %s'
      % (mp.nstr(tau.b, 6), mp.nstr((512 * tau).b, 6), mp.nstr(mp.mpf(1) / 72, 6)), flush=True)
ok(512 * tau.b < mp.mpf(1) / 72,
   'sum_{k>=61} |c_k| w^k <= w^9 sum_{k>=61} beta_k 2^{-(k-9)} < w^9/72 on (0, 1/2], hence N > 0 there')
# ------------------------------------------------------------------ (1c) interval arithmetic on [1/2, 99/100]
print('(1c) interval arithmetic on [1/2, 99/100]', flush=True)
iv.dps = 40
MAXDEPTH = 14
stack = [(iv.mpf(1) / 2, iv.mpf(99) / 100, 0)]
cells = 0
minlow = mp.inf
while stack:
    a, b, depth = stack.pop()
    w = iv.mpf([a, b])
    d = 1 - w
    t = -w - iv.log(1 - w)
    val = Nval(w, t, d)
    if val.a > 0:
        cells += 1
        minlow = min(minlow, val.a)
    else:
        assert depth < MAXDEPTH, ('subdivision failed', a, b, val)
        m = (a + b) / 2
        stack.append((a, m, depth + 1))
        stack.append((m, b, depth + 1))
print('  accepted cells: %d, smallest lower endpoint: %s' % (cells, mp.nstr(minlow, 8)), flush=True)
ok(minlow > 0, 'N > 0 on [1/2, 99/100]')

# ------------------------------------------------------------------ (1d) crude bound on [99/100, 1)
print('(1d) crude bound on [99/100, 1)', flush=True)
eps = mp.mpf(1) / 100
E = eps * (1 + mp.mpf('4.95'))            # d t = d log(1/d) - d w <= eps log(1/eps) < 0.0461 <= eps (1 + 4.95)
main = (1 - eps)**6 - 2 * (5 + 4 * eps) * E
bracket = 1 - 6 * eps * (3 + eps) * E / (1 - eps)**2
print('  eps log(1/eps) = %s, E = %s, (1-eps)^6 - 2(5+4eps)E = %s, bracket = %s'
      % (mp.nstr(eps * mp.log(100), 8), mp.nstr(E, 8), mp.nstr(main, 8), mp.nstr(bracket, 8)), flush=True)
ok(eps * mp.log(100) < E and main > mp.mpf('0.34') and bracket > mp.mpf('0.98'), 'N >= 0.34 on [99/100,1)')

# ------------------------------------------------------------------ (2),(3) minors of varrho at p = -12
print('(2),(3) 3x3 and 4x4 minors at rows p_i = -12 + i/4, columns q_j = j/4', flush=True)
mp.mp.dps = 130
iv.dps = 100


def w_of_t(t):
    """root in (0,1) of -w - log(1-w) = t by bisection; returns the bracket (lo, hi)."""
    lo, hi = mp.mpf('1e-200'), mp.mpf(1) - mp.mpf('1e-60')
    f = lambda w: -w - mp.log(1 - w) - t
    assert f(lo) < 0 < f(hi)
    for _ in range(500):
        m = (lo + hi) / 2
        if f(m) > 0:
            hi = m
        else:
            lo = m
        if hi - lo < mp.mpf(10)**(-120):
            break
    return lo, hi


def varrho_iv(p):
    """interval enclosure of varrho(p) = e^{-p/2}(1-w)/w with w enclosed by bisection."""
    t = mp.exp(p)
    lo, hi = w_of_t(t)
    W = iv.mpf([lo, hi])
    return iv.exp(-p / 2) * (1 - W) / W


def det_iv(mat):
    """determinant by cofactor expansion (mp.det is unreliable on interval matrices)."""
    n = len(mat)
    if n == 1:
        return mat[0][0]
    total = iv.mpf(0)
    for j in range(n):
        minor = [row[:j] + row[j + 1:] for row in mat[1:]]
        term = mat[0][j] * det_iv(minor)
        total = total + (term if j % 2 == 0 else -term)
    return total


P = [mp.mpf(-12) + mp.mpf(i) / 4 for i in range(4)]
Qn = [mp.mpf(j) / 4 for j in range(4)]
A = [[varrho_iv(P[i] - Qn[j]) for j in range(4)] for i in range(4)]
d3 = det_iv([row[:3] for row in A[:3]])
d4 = det_iv(A)


def istr(z):
    return '[%s, %s]' % (mp.nstr(z.a, 12), mp.nstr(z.b, 12))


print('  varrho(-12) in %s' % istr(A[0][0]), flush=True)
print('  3x3 minor in %s' % istr(d3), flush=True)
print('  4x4 minor in %s' % istr(d4), flush=True)
ok(d3.a > 0, '3x3 minor > 0')
ok(d4.b < 0, '4x4 minor < 0  => varrho is not PF_4')

# ------------------------------------------------------------------ (4) identity -w^12 Q/(2 t^3) = N(w)
print('(4) identity -w^12 Q/(2 t^3) = N(w): rational proof and numerical check', flush=True)
# Symbolic proof. With  Lambda'' = -t(1+r)^2(1 - 2 t r(1+r)),  r = (1-w)/w,  t = -w - log(1-w)  and the
# operator D = (dw/dp) d/dw,  dw/dp = t(1-w)/w,  one has  Lambda''' = D Lambda'',  Lambda'''' = D Lambda'''.
# After differentiation, log(1-w) and 1/(1-w) appear; they are replaced by the symbol T (log(1-w) = -w - T). If the numerator vanishes identically in w, T
# the identity holds.
w_, T_ = sp.symbols('w T')
r_ = (1 - w_) / w_
L2_ = -T_ * (1 + r_)**2 * (1 - 2 * T_ * r_ * (1 + r_))
wp_ = T_ * (1 - w_) / w_


def D_(f):
    g = sp.diff(f, w_)
    g = g.subs(sp.log(1 - w_), -w_ - T_)
    return sp.expand(wp_ * g + T_ * sp.diff(f, T_))


L3_ = D_(L2_)
L4_ = D_(L3_)
Q_ = sp.expand(2 * L2_**3 + L2_ * L4_ - L3_**2)
d_ = 1 - w_
N_ = (w_**6 * (1 + 2 * d_) - 2 * d_ * w_**4 * (5 + 4 * d_) * T_
      + d_ * w_**2 * (1 + 23 * d_ + 12 * d_**2) * T_**2 - 6 * d_**3 * (3 + d_) * T_**3)
num_ = sp.expand(sp.numer(sp.together(-w_**12 * Q_ / (2 * T_**3) - N_)))
ok(num_ == 0, 'identity verified symbolically (numerator of the difference is the zero polynomial)')
# numerical check of the same identity at sample points, through the expression in w (60 digits)
wf = sp.symbols('wf', positive=True)
rw = (1 - wf) / wf
tw = -wf - sp.log(1 - wf)
L2w = -tw * (1 + rw)**2 * (1 - 2 * tw * rw * (1 + rw))


def Dw(f):
    return sp.expand(tw * (1 - wf) / wf * sp.diff(f, wf))


Qw = sp.lambdify(wf, 2 * L2w**3 + L2w * Dw(Dw(L2w)) - Dw(L2w)**2, 'mpmath')
mp.mp.dps = 60
mx = 0
for k in range(1, 20):
    wv = mp.mpf(k) / 20
    tv = -wv - mp.log(1 - wv)
    Nv = Nval(wv, tv, 1 - wv)
    diffv = -wv**12 * Qw(wv) / (2 * tv**3) - Nv
    mx = max(mx, abs(diffv))
ok(mx < mp.mpf('1e-45'), 'max |identity residual| at w = 0.05..0.95 (60 digits): %s' % mp.nstr(mx, 4))

print('CERTIFICATE PASSED' if ok_all else 'CERTIFICATE FAILED', flush=True)
sys.exit(0 if ok_all else 1)
