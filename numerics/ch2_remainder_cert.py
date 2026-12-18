"""Rigorous interval-arithmetic certificate for the constants of Lemma rem (Chapter 2):
A_2, A_{2,log}, C_log.  Part 1: Taylor jets over mpmath intervals and the closed forms.

A jet of order n is a list c[0..n] of intervals; for a function f and a base point m the
jet of f(m + t) encloses the Taylor coefficients f^{(k)}(m)/k!.  When the base "point"
is an interval [a,b] (the input jet is ([a,b],1,0,..,0)) the k-th coefficient encloses
f^{(k)}(x)/k! for every x in [a,b] (inclusion monotonicity of interval arithmetic).
"""
import sys
from fractions import Fraction
import mpmath as mp

mp.mp.dps = 80
iv = mp.iv
iv.dps = 40
PI = iv.pi
SQ2 = iv.sqrt(2)


def ivc(x):
    """Convert an int / Fraction / interval to an interval."""
    if isinstance(x, Fraction):
        return iv.mpf(x.numerator) / iv.mpf(x.denominator)
    if isinstance(x, int):
        return iv.mpf(x)
    return x


def lo(x):
    return mp.mpf(x.a)


def hi(x):
    return mp.mpf(x.b)


class J:
    __slots__ = ('c', 'n')

    def __init__(self, c, n):
        assert len(c) == n + 1
        self.c = c
        self.n = n

    def __add__(self, o):
        o = _lift(o, self.n)
        n = max(self.n, o.n)
        a = _pad(self, n); b = _pad(o, n)
        return J([a[i] + b[i] for i in range(n + 1)], n)

    __radd__ = __add__

    def __neg__(self):
        return J([-v for v in self.c], self.n)

    def __sub__(self, o):
        return self + (-_lift(o, self.n))

    def __rsub__(self, o):
        return _lift(o, self.n) - self

    def __mul__(self, o):
        o = _lift(o, self.n)
        n = max(self.n, o.n)
        a = _pad(self, n); b = _pad(o, n)
        out = []
        for k in range(n + 1):
            s = a[0] * b[k]
            for i in range(1, k + 1):
                s = s + a[i] * b[k - i]
            out.append(s)
        return J(out, n)

    __rmul__ = __mul__

    def __truediv__(self, o):
        o = _lift(o, self.n)
        n = max(self.n, o.n)
        a = _pad(self, n); b = _pad(o, n)
        out = []
        for k in range(n + 1):
            s = a[k]
            for i in range(0, k):
                s = s - out[i] * b[k - i]
            out.append(s / b[0])
        return J(out, n)

    def __rtruediv__(self, o):
        return _lift(o, self.n) / self

    def __pow__(self, m):
        assert isinstance(m, int) and m >= 0
        r = _lift(1, self.n)
        for _ in range(m):
            r = r * self
        return r

    def deriv(self):
        """Jet of the derivative (order n-1)."""
        if self.n == 0:
            return J([iv.mpf(0)], 0)
        return J([(k + 1) * self.c[k + 1] for k in range(self.n)], self.n - 1)


def _lift(x, n):
    if isinstance(x, J):
        return x
    return J([ivc(x)] + [iv.mpf(0)] * n, n)


def _pad(x, n):
    return x.c + [iv.mpf(0)] * (n - x.n)


def jvar(m, n):
    """The variable with base point (or base interval) m."""
    c = [ivc(m)] + [iv.mpf(0)] * n
    if n >= 1:
        c[1] = iv.mpf(1)
    return J(c, n)


def jexp(x):
    n = x.n
    y = [iv.exp(x.c[0])]
    xp = x.deriv().c
    for k in range(n):
        s = y[0] * xp[k]
        for i in range(1, k + 1):
            s = s + y[i] * xp[k - i]
        y.append(s / (k + 1))
    return J(y, n)


def jlog(x):
    n = x.n
    x0 = x.c[0]
    y = [iv.log(x0)]
    for k in range(n):
        s = (k + 1) * x.c[k + 1]
        for j in range(0, k):
            s = s - (j + 1) * y[j + 1] * x.c[k - j]
        y.append(s / x0 / (k + 1))
    return J(y, n)


def jsincos(x):
    """(sin x, cos x) as jets."""
    n = x.n
    s = [iv.sin(x.c[0])]
    c = [iv.cos(x.c[0])]
    xp = x.deriv().c
    for k in range(n):
        a = c[0] * xp[k]
        for i in range(1, k + 1):
            a = a + c[i] * xp[k - i]
        b = s[0] * xp[k]
        for i in range(1, k + 1):
            b = b + s[i] * xp[k - i]
        s.append(a / (k + 1))
        c.append(-b / (k + 1))
    return J(s, n), J(c, n)


def jatan(x):
    """arctan x as a jet (x real, |x| small); atan(0) from the complex logarithm."""
    n = x.n
    inv = _lift(1, n) / (_lift(1, n) + x * x)
    x0 = x.c[0]
    L = iv.log(iv.mpc(1, -x0))
    y = [-L.imag]
    xp = x.deriv().c
    for k in range(n):
        a = inv.c[0] * xp[k]
        for i in range(1, k + 1):
            a = a + inv.c[i] * xp[k - i]
        y.append(a / (k + 1))
    return J(y, n)


def jpow(x, alpha):
    """x**alpha for real alpha (x > 0 on the base)."""
    return jexp(_lift(alpha, x.n) * jlog(x))


# ----------------------------- closed forms ---------------------------------
def r_th(t):
    """r_cut(theta) = 1 - theta cot theta + log(theta / sin theta)."""
    s, c = jsincos(t)
    return 1 - t * (c / s) + jlog(t / s)


def r1_th(t):
    s, c = jsincos(t)
    return t / (s * s) + 1 / t - 2 * c / s


def r2_th(t):
    s, c = jsincos(t)
    return (3 * s - 2 * t * c) / (s ** 3) - 1 / (t * t)


def r3_th(t):
    s, c = jsincos(t)
    return (2 * t * s * s - 8 * s * c + 6 * t * c * c) / (s ** 4) + 2 / (t ** 3)


def psi2p_th(t):
    """psi_2'(r(theta)) = -r''/r'^3 + (1/(2 sqrt2)) r^{-3/2} + (1/(12 sqrt2)) r^{-1/2}."""
    rv = r_th(t); d1 = r1_th(t); d2 = r2_th(t)
    return -d2 / (d1 ** 3) + jpow(rv, iv.mpf('-1.5')) / (2 * SQ2) + jpow(rv, iv.mpf('-0.5')) / (12 * SQ2)


def psi2pp_th(t):
    """psi_2''(r(theta)) = v''' - (3/(4 sqrt2)) r^{-5/2} - (1/(24 sqrt2)) r^{-3/2}, v''' = (3 r''^2 - r' r''')/r'^5."""
    rv = r_th(t); d1 = r1_th(t); d2 = r2_th(t); d3 = r3_th(t)
    v3 = (3 * d2 * d2 - d1 * d3) / (d1 ** 5)
    return v3 - jpow(rv, iv.mpf('-2.5')) * (iv.mpf('0.75') / SQ2) - jpow(rv, iv.mpf('-1.5')) / (24 * SQ2)


def g_th(t):
    """g(theta) = psi_2''(r(theta)) r'(theta) = d/dtheta psi_2'(r(theta)); g(0+) = 1/288."""
    return psi2pp_th(t) * r1_th(t)


def w_th(t, k):
    """|log(1 - i r/(2 pi k))| as a jet, k = 1 (w_2), 2 (w_4)."""
    y = r_th(t) / (2 * k * PI)
    return jpow(jlog(1 + y * y) ** 2 * iv.mpf('0.25') + jatan(y) ** 2, iv.mpf('0.5'))


# ----------------------------- self-tests -----------------------------------
def selftest():
    mp.mp.dps = 50
    pts = (mp.mpf('0.9'), mp.mpf('1.7'), mp.mpf('2.6'), mp.mpf('3.0'))
    ok = True
    for th in pts:
        h = mp.mpf('1e-12')
        # finite-difference reference (mp, not rigorous: test of the formulas only)
        f = lambda x: 1 - x / mp.tan(x) + mp.log(x / mp.sin(x))
        d1 = (f(th + h) - f(th - h)) / (2 * h)
        d2 = (f(th + h) - 2 * f(th) + f(th - h)) / h ** 2
        d3 = (f(th + 2 * h) - 2 * f(th + h) + 2 * f(th - h) - f(th - 2 * h)) / (2 * h ** 3)
        t = jvar(iv.mpf(th), 3)
        rt = r_th(t)
        got = [rt.c[0], rt.c[1], 2 * rt.c[2], 6 * rt.c[3]]
        ref = [f(th), d1, d2, d3]
        err = max(abs(mp.mpf(got[i].mid) - ref[i]) / abs(ref[i]) for i in range(4))
        closed = [r1_th(t).c[0], r2_th(t).c[0], r3_th(t).c[0]]
        err2 = max(abs(mp.mpf(closed[i].mid) - ref[i + 1]) / abs(ref[i + 1]) for i in range(3))
        print('theta=%s  jet-vs-FD r, r1, r2, r3 rel err %.1e  closed forms %.1e' % (th, err, err2), flush=True)
        ok = ok and err < 1e-6 and err2 < 1e-6
    # jets of g and psi2' agree with the derivative of the closed form of psi2'
    for th in (mp.mpf('1.0'), mp.mpf('2.0'), mp.mpf('2.6')):
        t = jvar(iv.mpf(th), 3)
        g0 = g_th(t)
        h = mp.mpf('1e-14')
        fp = lambda x: psi2p_th(jvar(iv.mpf(x), 0)).c[0]
        d = (mp.mpf(fp(th + h).mid) - mp.mpf(fp(th - h).mid)) / (2 * h)
        print('theta=%s  g(0th order)=%.12f  d/dtheta psi2p (FD)=%.12f  rel diff %.1e' % (
            th, mp.mpf(g0.c[0].mid), d, abs(mp.mpf(g0.c[0].mid) - d) / abs(d)), flush=True)
    t = jvar(iv.mpf('2.0'), 2)
    w2 = w_th(t, 1); w4 = w_th(t, 2)
    print('w_2(2.0) =', w2.c[0], ' w_4(2.0) =', w4.c[0], flush=True)
    print('selftest:', 'ok' if ok else 'FAIL', flush=True)
    return ok


if __name__ == '__main__' and '--part1' in sys.argv:
    selftest()

# =====================================================================
# Part 2: the certificate.
#
# theta in (0, pi), r = r_cut(theta), g(theta) = psi_2''(r(theta)) r'(theta) = d/dtheta psi_2'(r(theta)),
# so that  A_2 = int_0^pi |g| dtheta,  A_{2,log} = int_0^pi w_2 |g| dtheta,  C_log = int_0^pi w_4 dtheta
# with w_k(r) = |log(1 - i r/(2 pi k))|.
#
# (Z) Near theta = 0 the closed form of g loses digits (three terms of size theta^{-3} cancel), so
#     g is computed from its exact power series there.  With z = theta^2,
#       r = z A(z),  A_n = a_{n+1},  a_n = 2^{2n}|B_{2n}|/(2n)! * (2n+1)/(2n) = 2 zeta(2n)/pi^{2n} * (2n+1)/(2n),
#       r' = 2 theta Q, Q = A + zA',  r'' = 2Q + 4zQ',  r^{-alpha} = theta^{-alpha} A^{-alpha/2},
#       psi_2'(r(theta)) = theta^{-3} S(z),  S = -(Q+2zQ')/(4Q^3) + (1/2)A^{-3/2} + (z/12) A^{-1/2},
#       g = theta^{-4} T(z),  T_n = (2n-3) S_n.
#     With A = (1+phi)/2 one has (1/2)A^{-3/2} = (1+phi)^{-3/2} and (1/12)A^{-1/2} = (1/12)(1+phi)^{-1/2},
#     so all coefficients are rational.  Tail bounds: a_n <= (pi^2/2) pi^{-2n}; (1+phi)^{-alpha} is
#     majorised coefficientwise by (1-Phi)^{-alpha} (positive series Phi); the composite S by its
#     closed-form majorant function Scal(Z) at Z = 2 (Phi(2) < 1), whence |T_n| <= (2n+3) Scal(Z)/Z^n.
#
# (Q) On [1,2] (in theta) and on [DELTA, U1] (in u, theta = pi - u^2) the closed form is well
#     conditioned; each cell is integrated by its order-NJ Taylor polynomial at the midpoint, the
#     remainder being enclosed through the order-(NJ+1) jet over the cell.
#
# (S) Sign of g, verified on every cell: g > 0 on (0, theta_z), g < 0 on (theta_z, pi), theta_z the
#     unique zero (bracketed by bisection in u).
#
# (E) End piece near pi: int_{pi-d^2}^{pi} g dtheta = psi_2'(r(pi^-)) - psi_2'(r(pi-d^2))
#     = -psi_2'(r(pi-d^2)) because |v''(r)| = |r''|/r'^3 -> 0 and r^{-1/2} -> 0 as theta -> pi.
import time
from math import comb, factorial

NSER = 60
ZC = Fraction(2)                 # Cauchy point for the majorant of S
TH0 = Fraction(1)                # series on [0, TH0], closed form beyond
DELTA = Fraction(1, 10 ** 6)     # tail [0, DELTA] in u by (E)
U1 = Fraction(1068, 1000)          # u-region [DELTA, U1] (theta = pi - U1^2 < 2)
NJ = 3
TWOPI = 2 * PI


def bernoulli(M):
    B = [Fraction(0)] * (M + 1)
    B[0] = Fraction(1)
    for m in range(1, M + 1):
        B[m] = -sum(comb(m + 1, k) * B[k] for k in range(m)) / (m + 1)
    return B


def s_mul(a, b, N):
    out = [Fraction(0)] * (N + 1)
    for i in range(N + 1):
        if a[i]:
            for j in range(N + 1 - i):
                if b[j]:
                    out[i + j] += a[i] * b[j]
    return out


def s_inv(q, N):
    out = [Fraction(0)] * (N + 1)
    for k in range(N + 1):
        s = Fraction(1) if k == 0 else Fraction(0)
        for i in range(k):
            s -= out[i] * q[k - i]
        out[k] = s / q[0]
    return out


def s_pow1p(phi, alpha, N):
    """(1+phi)^alpha to order N (phi_0 = 0) by the binomial series."""
    out = [Fraction(0)] * (N + 1)
    out[0] = Fraction(1)
    pk = [Fraction(1)] + [Fraction(0)] * N
    binom = Fraction(1)
    for k in range(1, N + 1):
        pk = s_mul(pk, phi, N)
        binom = binom * (alpha - (k - 1)) / k
        if binom:
            for n in range(N + 1):
                out[n] += binom * pk[n]
    return out


def build_series(N):
    B = bernoulli(2 * N + 4)
    a = [Fraction(0)] * (N + 3)
    for n in range(1, N + 3):
        a[n] = Fraction(2 ** (2 * n)) * abs(B[2 * n]) / factorial(2 * n) * Fraction(2 * n + 1, 2 * n)
    assert a[1] == Fraction(1, 2) and a[2] == Fraction(1, 36) and a[3] == Fraction(1, 405)
    A = a[1:N + 2]
    Q = [(n + 1) * A[n] for n in range(N + 1)]
    R = [(2 * n + 1) * Q[n] for n in range(N + 1)]
    qi = s_inv(Q, N)
    S = s_mul([-v / 4 for v in R], s_mul(s_mul(qi, qi, N), qi, N), N)
    phi = [2 * v for v in A]
    phi[0] = Fraction(0)
    b32 = s_pow1p(phi, Fraction(-3, 2), N)
    b12 = s_pow1p(phi, Fraction(-1, 2), N)
    for n in range(N + 1):
        S[n] += b32[n] + (b12[n - 1] / 12 if n >= 1 else 0)
    T = [(2 * n - 3) * S[n] for n in range(N + 1)]
    A2 = s_mul(A, A, N)
    A3 = s_mul(A2, A, N)
    U = s_mul(A, T, N)
    V = s_mul(A3, T, N)
    # majorants (positive rational series)
    PhiQ = [-2 * v for v in Q]
    PhiQ[0] = Fraction(0)
    q1 = s_pow1p(PhiQ, Fraction(-1), N)
    q3m = s_mul(s_mul(q1, q1, N), q1, N)
    Sm = s_mul([v / 4 for v in R], [8 * v for v in q3m], N)
    Phi = [-2 * v for v in A]
    Phi[0] = Fraction(0)
    b32m = s_pow1p(Phi, Fraction(-3, 2), N)
    b12m = s_pow1p(Phi, Fraction(-1, 2), N)
    for n in range(N + 1):
        Sm[n] += b32m[n] + (b12m[n - 1] / 12 if n >= 1 else 0)
    Tm = [(2 * n + 3) * Sm[n] for n in range(N + 1)]
    assert all(Sm[n] >= abs(S[n]) for n in range(N + 1))
    assert all(Tm[n] >= abs(T[n]) for n in range(N + 1))
    return dict(A=A, A2=A2, A3=A3, Q=Q, S=S, T=T, U=U, V=V, Sm=Sm, Tm=Tm)


def tailW(x, kind, N):
    """sum_{n>N} w_n x^n for w_n = 1, n+1, (n+1)(2n+1), 2n+3 (kind 0..3): closed form minus partial sum."""
    one = iv.mpf(1)
    if kind == 0:
        full = one / (1 - x)
    elif kind == 1:
        full = one / (1 - x) ** 2
    elif kind == 2:
        full = 2 * x * (1 + x) / (1 - x) ** 3 + 3 * x / (1 - x) ** 2 + one / (1 - x)
    else:
        full = 2 * x / (1 - x) ** 2 + 3 * one / (1 - x)
    s = iv.mpf(0)
    xn = iv.mpf(1)
    for n in range(N + 1):
        w = (1, n + 1, (n + 1) * (2 * n + 1), 2 * n + 3)[kind]
        s = s + w * xn
        xn = xn * x
    return full - s


def peval(coeffs, z, nmin=0):
    """sum_{n=nmin..N} coeffs[n] z^n with interval arithmetic."""
    s = iv.mpf(0)
    zn = iv.mpf(1)
    for n in range(nmin):
        zn = zn * z
    for n in range(nmin, len(coeffs)):
        if coeffs[n]:
            s = s + ivc(coeffs[n]) * zn
        zn = zn * z
    return s


def majorant_at(SR, Z):
    """Closed-form majorant functions P (of A), Scal (of S) at the point Z, with Phi(Z), PhiQ(Z)."""
    N = NSER
    A = SR['A']
    z = ivc(Z)
    An = peval(A, z)
    Qn = peval([(n + 1) * A[n] for n in range(N + 1)], z)
    Rn = peval([(2 * n + 1) * (n + 1) * A[n] for n in range(N + 1)], z)
    x = z / PI ** 2
    P = An + tailW(x, 0, N) / 2
    Qf = Qn + tailW(x, 1, N) / 2
    Rf = Rn + tailW(x, 2, N) / 2
    Phi = 2 * (P - iv.mpf('0.5'))
    PhiQ = 2 * Qf - 1
    assert Phi.b < 1 and PhiQ.b < 1, (Phi, PhiQ)
    Scal = (Rf / 4) * (8 * (1 - PhiQ) ** (-3)) + (1 - Phi) ** iv.mpf('-1.5') + (z / 12) * (1 - Phi) ** iv.mpf('-0.5')
    return P, Phi, PhiQ, Scal


def Pfun(z, SR):
    """Majorant function of A at z (exact part + geometric tail)."""
    return peval(SR['A'], z) + tailW(z / PI ** 2, 0, NSER) / 2


def Tstar(z, SR, Scal):
    """Bound of sum_j Tm_j z^j (exact part + Cauchy tail)."""
    return peval(SR['Tm'], z) + Scal * tailW(z / ivc(ZC), 3, NSER)


def conv_leqN(Ac, Tm, N, z):
    """sum_{i+j<=N} Ac_i Tm_j z^{i+j}."""
    s = iv.mpf(0)
    for i in range(N + 1):
        if Ac[i]:
            for j in range(N + 1 - i):
                if Tm[j]:
                    s = s + ivc(Ac[i]) * ivc(Tm[j]) * z ** (i + j)
    return s


def near_zero(SR, h_th, h_u):
    """Enclosures of the integrals over [0, TH0]."""
    N = NSER
    th0 = ivc(TH0)
    z0 = th0 ** 2
    T, U, V, A, A2, A3, Tm = SR['T'], SR['U'], SR['V'], SR['A'], SR['A2'], SR['A3'], SR['Tm']
    P, Phi, PhiQ, Scal = majorant_at(SR, ZC)
    x = z0 / ivc(ZC)
    tauT = Scal * tailW(x, 3, N)                       # >= sum_{n>N} |T_n| z0^n
    I_g = peval(T, z0 * th0, 2)                         # sum T_n th0^{2n-3}/(2n-3) needs weights
    I_g = iv.mpf(0)
    for n in range(2, N + 1):
        if T[n]:
            I_g = I_g + ivc(T[n]) * th0 ** (2 * n - 3) / (2 * n - 3)
    tail_g = tauT * th0 ** (-3) / (2 * N - 1)
    I_g = I_g + iv.mpf([-1, 1]) * tail_g
    # positivity of g on [0, TH0]
    rest = iv.mpf(0)
    for n in range(3, N + 1):
        rest = rest + abs(ivc(T[n])) * th0 ** (2 * n - 4)
    rest = rest + tauT * th0 ** (-4)
    pos = (ivc(T[2]) - rest).a > 0
    # int r|g| = th0^{-2} sum U_n th0^{2n-1}/(2n-1) ... (r|g| = theta^{-2} U(theta^2))
    I_rg = iv.mpf(0)
    for n in range(1, N + 1):
        if U[n]:
            I_rg = I_rg + ivc(U[n]) * th0 ** (2 * n - 1) / (2 * n - 1)
    Pz = Pfun(z0, SR)
    TS = Tstar(z0, SR, Scal)
    tail_U = (Pz * TS - conv_leqN(A, Tm, N, z0)) * th0 ** (-2) / (2 * N - 1)
    I_rg = I_rg + iv.mpf([-1, 1]) * tail_U
    # int r^3|g| = th0^3 sum V_n z0^n/(2n+3)
    I_r3g = iv.mpf(0)
    for n in range(0, N + 1):
        if V[n]:
            I_r3g = I_r3g + ivc(V[n]) * th0 ** 3 * z0 ** n / (2 * n + 3)
    tail_V = (Pz ** 3 * TS - conv_leqN(A3, Tm, N, z0)) * th0 ** 3 / (2 * N + 3)
    I_r3g = I_r3g + iv.mpf([-1, 1]) * tail_V
    # int r = th0^3 sum A_n z0^n/(2n+3);  int r^2 = th0^5 sum A2_n z0^n/(2n+5)
    I_r = iv.mpf(0)
    for n in range(N + 1):
        I_r = I_r + ivc(A[n]) * th0 ** 3 * z0 ** n / (2 * n + 3)
    I_r = I_r + iv.mpf([0, 1]) * tailW(z0 / PI ** 2, 0, N) / 2 * th0 ** 3 / (2 * N + 3)
    I_r2 = iv.mpf(0)
    for n in range(N + 1):
        I_r2 = I_r2 + ivc(A2[n]) * th0 ** 5 * z0 ** n / (2 * n + 5)
    I_r2 = I_r2 + iv.mpf([0, 1]) * (Pz ** 2 - peval(SR['A2'], z0)) * th0 ** 5 / (2 * N + 5)
    # weights
    A2log0 = (I_rg - I_r3g / (12 * PI ** 2)) / TWOPI          # lower
    A2log1 = (I_rg + I_r3g / (32 * PI ** 2)) / TWOPI          # upper
    A2log0 = iv.mpf([A2log0.a, A2log1.b])
    C0 = (I_r - I_r2 / (3 * (4 * PI) ** 2)) / (4 * PI)
    C1 = (I_r + I_r2 / (8 * (4 * PI) ** 2)) / (4 * PI)
    C0 = iv.mpf([C0.a, C1.b])
    return dict(I_g=I_g, pos=pos, A2log=A2log0, C=C0, Scal=Scal, tauT=tauT, tail_g=tail_g,
                tail_U=tail_U, tail_V=tail_V)


def taylor_cell(fjet, a, b):
    """Enclosure of int_a^b f dtheta for the integrand fjet (J -> J)."""
    h = ivc(b) - ivc(a)
    m = (ivc(a) + ivc(b)) / 2
    Jm = fjet(jvar(m, NJ))
    acc = Jm.c[0] * h
    hh = h / 2
    for k in range(2, NJ + 1, 2):
        acc = acc + Jm.c[k] * (2 * hh ** (k + 1) / (k + 1))
    X = ivc(a) + iv.mpf([0, 1]) * h
    JI = fjet(jvar(X, NJ + 1))
    return acc + JI.c[NJ + 1] * (2 * hh ** (NJ + 2) / (NJ + 2))


def cell_range(fjet, a, b):
    """Enclosure of the range of f on [a,b] (plain interval evaluation)."""
    X = ivc(a) + iv.mpf([0, 1]) * (ivc(b) - ivc(a))
    return fjet(jvar(X, 0)).c[0]


def pw_even(x):
    """Enclosure of t^2 for t in x = [-c, c]: [0, c^2] (plain x*x would give [-c^2, c^2])."""
    y = x * x
    alo = abs(mp.mpf(y.a))
    ahi = abs(mp.mpf(y.b))
    c2 = max(alo, ahi)
    c2 = c2 * (1 + mp.mpf(10) ** (-30))
    return iv.mpf([0, c2])


def intersect(x, y):
    """Intersection of two intervals (hull if empty, which cannot happen for enclosures)."""
    l_ = max(mp.mpf(x.a), mp.mpf(y.a))
    h_ = min(mp.mpf(x.b), mp.mpf(y.b))
    if l_ > h_:
        l_ = min(mp.mpf(x.a), mp.mpf(y.a))
        h_ = max(mp.mpf(x.b), mp.mpf(y.b))
    return iv.mpf([l_, h_])


def pw_even(x):
    """Enclosure of t^2 for t in x = [-c, c]: [0, c^2] (plain x*x would give [-c^2, c^2])."""
    y = x * x
    alo = abs(mp.mpf(y.a))
    ahi = abs(mp.mpf(y.b))
    c2 = max(alo, ahi)
    c2 = c2 * (1 + mp.mpf(10) ** (-30))
    return iv.mpf([0, c2])


def intersect(x, y):
    """Intersection of two intervals (hull if empty, which cannot happen for enclosures)."""
    l_ = max(mp.mpf(x.a), mp.mpf(y.a))
    h_ = min(mp.mpf(x.b), mp.mpf(y.b))
    if l_ > h_:
        l_ = min(mp.mpf(x.a), mp.mpf(y.a))
        h_ = max(mp.mpf(x.b), mp.mpf(y.b))
    return iv.mpf([l_, h_])


def cell_range_mv(fjet, a, b):
    """Enclosure of the range of f on [a,b]: intersection of the plain interval evaluation and
    the Taylor forms of order 2 and 4 at the midpoint:
        f(m) + f'(m) d + (1/2) f''(X) d^2,   d = [-h/2, h/2],
        f(m) + f'(m) d + (1/2) f''(m) d^2 + (1/6) f_3(m) d^3 + (1/24) f_4(X) d^4,
    with d^2 = [0, h^2/4], d^4 = [0, h^4/16] computed explicitly."""
    h = ivc(b) - ivc(a)
    m = (ivc(a) + ivc(b)) / 2
    X = ivc(a) + iv.mpf([0, 1]) * h
    J0 = fjet(jvar(X, 0)).c[0]
    Jm2 = fjet(jvar(m, 2)).c
    Jm4 = fjet(jvar(m, 4)).c
    JI2 = fjet(jvar(X, 3)).c[2]
    JI5 = fjet(jvar(X, 5)).c[4]
    hh = h / 2
    d = iv.mpf([-1, 1]) * hh
    d2 = pw_even(hh)
    d4 = pw_even(d2)
    r2 = Jm2[0] + Jm2[1] * d + JI2 * d2
    r4 = Jm4[0] + Jm4[1] * d + Jm4[2] * d2 + Jm4[3] * d2 * d + JI5 * d4
    return intersect(intersect(J0, r2), r4)


def f_g(t):
    return g_th(t)


def f_w2g(t):
    return w_th(t, 1) * g_th(t)


def f_w4(t):
    return w_th(t, 2)


def grid(a, b, h, extra=()):
    """Rational breakpoints from a to b with step <= h, plus the extra points inside (a, b)."""
    n = int((b - a) / h) + 1
    step = (b - a) / n
    pts = [a + i * step for i in range(n + 1)]
    for e in extra:
        if a < e < b:
            pts.append(e)
    pts.sort()
    return pts


def amp(x):
    """max(|x|) of an interval as an mpf."""
    return max(abs(mp.mpf(x.a)), abs(mp.mpf(x.b)))

def integrate_region(Fg, Fw2g, Fw4, pts, sign, name, want_w, tol):
    """Integrate over the cells given by pts.  sign = +1: g > 0 is expected on the cells; -1: g < 0.
    The sign is proven on each cell by the Taylor form of the range; a cell where it cannot be proven
    is split (up to depth 12) and finally bounded by max |g| * h (which is what int |g| needs).
    A cell whose enclosure of int g is wider than tol is also split (up to depth 12).
    Returns (int of |g|, int of w2|g| or None, int of w4, number of undecided cells, number of cells)."""
    Ig = iv.mpf(0); Iw = iv.mpf(0); Ic = iv.mpf(0)
    nund = 0
    ncell = 0

    def rec(a, b, depth):
        nonlocal Ig, Iw, Ic, nund, ncell
        rg = cell_range_mv(Fg, a, b)
        s = 0
        if sign > 0 and rg.a > 0:
            s = 1
        elif sign < 0 and rg.b < 0:
            s = -1
        cell = taylor_cell(Fg, a, b) if s != 0 else None
        if s != 0 and mp.mpf(cell.delta) > tol and depth < 12:
            q = (b - a) / 2
            rec(a, a + q, depth + 1)
            rec(a + q, b, depth + 1)
            return
            return
        if s == 0 and depth < 12:
            q = (b - a) / 4
            x = a
            for _ in range(4):
                rec(x, x + q, depth + 1)
                x = x + q
            return
        ncell += 1
        Ic = Ic + taylor_cell(Fw4, a, b)
        if s != 0:
            Ig = Ig + s * cell
            if want_w:
                Iw = Iw + s * taylor_cell(Fw2g, a, b)
            return
        nund += 1
        h = ivc(b) - ivc(a)
        Ig = Ig + iv.mpf([0, amp(rg)]) * h
        if want_w:
            Iw = Iw + iv.mpf([0, amp(cell_range_mv(Fw2g, a, b))]) * h

    for i in range(len(pts) - 1):
        rec(pts[i], pts[i + 1], 0)
    return Ig, Iw, Ic, nund, ncell



def in_t(fth):
    """Integrand in t = log u for int 2u f(pi-u^2) du = int 2 e^{2t} f(pi-e^{2t}) dt."""

    def F(t):
        u = jexp(t)
        th = (-u * u) + PI
        return (2 * u * u) * fth(th)
    return F


def t_grid(a, b, n, extra=()):
    """Breakpoints a + i (b-a)/n (intervals), plus the extra breakpoints, ordered by midpoint."""
    step = (b - a) / n
    pts = [a + i * step for i in range(n + 1)] + list(extra)
    pts.sort(key=lambda x: mp.mpf(x.mid))
    return pts


def tail_bounds():
    """Bounds on [pi-d^2, pi] (eps = pi - theta in (0, d^2], d = 1e-6, theta >= 3):
    r in [2.9/eps, R(eps)], R = 1 + pi/eps + log(pi/eps);  r' in [3/eps^2, (pi+3)/eps^2];
    |r''| <= (3+2pi)/eps^3;  0 <= r''' <= (8pi+8)/eps^4;  |v'''| <= C1 eps^4/243, C1 = 3(3+2pi)^2 + (pi+3)(8pi+8);
    psi_2'' < 0 and |g| <= C5 eps^{-1/2}.  Returns (C5, eps pieces)."""
    one = iv.mpf(1)
    C1 = 3 * (3 + 2 * PI) ** 2 + (PI + 3) * (8 * PI + 8)
    c53 = (iv.mpf(3) / (4 * SQ2)) * iv.mpf('2.9') ** iv.mpf('-2.5')
    c32 = (iv.mpf(1) / (24 * SQ2)) * iv.mpf('2.9') ** iv.mpf('-1.5')
    C5 = (PI + 3) * (C1 / 243 + c53 + c32)
    # psi_2'' < 0 on the tail: |v'''| < (3/(4 sqrt2)) R(eps)^{-5/2} at eps = d^2 (both monotone in eps)
    d2 = ivc(DELTA * DELTA)
    Ratd = 1 + PI / d2 + iv.log(PI / d2)
    v3 = C1 * d2 ** 4 / 243
    main_term = (iv.mpf(3) / (4 * SQ2)) * Ratd ** iv.mpf('-2.5')
    assert v3.b < main_term.a, 'psi_2 second derivative sign on the tail not certified'
    return C5


def tail_w(Fw, kind):
    """Enclosure of int_0^{d^2} Fw(pi - eps) d eps for Fw = w_k or w_k g (kind 'w' or 'wg'), via dyadic pieces
    eps_k = d^2 2^{-k}, k = 0..K-1, and the explicit bound w_k(r(pi - eps)) <= log(1/(2 eps)) + pi/2.
    On the tail (eps = pi - theta in (0, d^2], theta >= 3) the bounds collected in tail_bounds give, with
    A = (pi+3) C1/243, B = (pi+3) c53, D = (pi+3) c32 (the three terms of |psi_2''| r', each with its own power):
        |g(pi - eps)| <= A eps^2 + B eps^{1/2} + D eps^{-1/2}.
    Pieces [e1, e0]: w_k <= its value at e1 (w_k increases with r, r decreases with eps), and
        int eps^2 = (e0^3 - e1^3)/3,  int eps^{1/2} = (2/3)(e0^{3/2} - e1^{3/2}),  int eps^{-1/2} = 2 (sqrt e0 - sqrt e1).
    Piece [0, eK]:  int_0^{eK} log(1/(2 eps)) eps^a d eps = eK^{a+1} [ log(1/(2 eK)) / (a+1) + 1/(a+1)^2 ]  (a > -1)."""
    K = 60
    tail_bounds()
    d2 = ivc(DELTA * DELTA)
    C1 = 3 * (3 + 2 * PI) ** 2 + (PI + 3) * (8 * PI + 8)
    A = (PI + 3) * C1 / 243
    B = (PI + 3) * (iv.mpf(3) / (4 * SQ2)) * iv.mpf('2.9') ** iv.mpf('-2.5')
    D = (PI + 3) * (iv.mpf(1) / (24 * SQ2)) * iv.mpf('2.9') ** iv.mpf('-1.5')
    pw = [2, iv.mpf('0.5'), iv.mpf('-0.5')]
    co = [A, B, D]

    def int_g(e_lo, e_hi):
        """int_{e_lo}^{e_hi} (A eps^2 + B eps^{1/2} + D eps^{-1/2}) d eps, 0 <= e_lo < e_hi."""
        t1 = A * (e_hi ** 3 - e_lo ** 3) / 3
        t2 = B * (iv.mpf(2) / 3) * (e_hi ** iv.mpf('1.5') - e_lo ** iv.mpf('1.5'))
        t3 = D * 2 * (iv.sqrt(e_hi) - iv.sqrt(e_lo))
        return t1 + t2 + t3

    def w_at(e):
        R = 1 + PI / e + iv.log(PI / e)
        y = R / (4 * PI)
        return iv.sqrt(iv.log(1 + y * y) ** 2 / 4 + (PI / 2) ** 2)      # atan y <= pi/2

    tot = iv.mpf(0)
    for k in range(K):
        e1 = d2 * iv.mpf(2) ** (-(k + 1))
        e0 = d2 * iv.mpf(2) ** (-k)
        wk = w_at(e1)
        if kind == 'w':
            tot = tot + (e0 - e1) * wk
        else:
            tot = tot + wk * int_g(e1, e0)
    eK = d2 * iv.mpf(2) ** (-K)
    L = iv.log(1 / (2 * eK))
    if kind == 'w':
        tot = tot + eK * (L + 1 + PI / 2)
    else:
        for a, c in zip(pw, co):
            ap1 = a + 1
            tot = tot + c * eK ** ap1 * (L / ap1 + 1 / ap1 ** 2)
            tot = tot + (PI / 2) * c * eK ** ap1 / ap1
    assert tot.a >= 0
    return iv.mpf([0, mp.mpf(tot.b)])



def main():
    t0 = time.time()
    SR = build_series(NSER)
    T = SR['T']
    print('series: T_2 = %s (expected 1/288), T_3 = %s, T_0 = T_1 = 0: %s' % (
        T[2], T[3], T[0] == 0 and T[1] == 0), flush=True)
    print('series: first coefficients S_2..S_4 = %s %s %s' % (SR['S'][2], SR['S'][3], SR['S'][4]), flush=True)
    # cross-check of the series against the closed form at theta = 0.5 and 0.9
    for th in (Fraction(1, 2), Fraction(9, 10)):
        val = peval(T, ivc(th) ** 2) / ivc(th) ** 4
        ref = g_th(jvar(ivc(th), 0)).c[0]
        print('  g(%s): series %s  closed form %s  overlap %s' % (th, val, ref, val.a <= ref.b and ref.a <= val.b), flush=True)
    NZ = near_zero(SR, None, None)
    print('near zero [0,%s]: g>0 on the interval: %s' % (TH0, NZ['pos']), flush=True)
    print('  int_0^1 g       in %s   (tail bound %.2e)' % (NZ['I_g'], mp.mpf(NZ['tail_g'].delta) / 2), flush=True)
    print('  int_0^1 w_2 g    in %s' % NZ['A2log'], flush=True)
    print('  int_0^1 w_4      in %s' % NZ['C'], flush=True)
    # ---- zero of g: bracket in t = log u, g < 0 for t < t_lo (u < u_z), g > 0 for t > t_hi ----
    Fg_t = in_t(f_g)
    lo_u, hi_u = Fraction(7, 10), Fraction(77, 100)
    assert cell_range(Fg_t, iv.log(ivc(lo_u)), iv.log(ivc(lo_u))).b < 0
    assert cell_range(Fg_t, iv.log(ivc(hi_u)), iv.log(ivc(hi_u))).a > 0
    for _ in range(90):
        mid = (lo_u + hi_u) / 2
        if cell_range(Fg_t, iv.log(ivc(mid)), iv.log(ivc(mid))).b < 0:
            lo_u = mid
        else:
            hi_u = mid
    t_lo = iv.log(ivc(lo_u)); t_hi = iv.log(ivc(hi_u))
    thz = iv.mpf([mp.mpf((PI - ivc(hi_u * hi_u)).a), mp.mpf((PI - ivc(lo_u * lo_u)).b)])
    print('zero of g: u in [%.25f, %.25f], theta_z in %s' % (mp.mpf(ivc(lo_u).a), mp.mpf(ivc(hi_u).b), thz), flush=True)
    A2_id = 2 * psi2p_th(jvar(thz, 0)).c[0]
    print('  cross-check 2 psi_2(r_z) = %s' % A2_id, flush=True)
    # ---- tail [pi - d^2, pi] ----
    thd = jvar(PI - ivc(DELTA * DELTA), 0)
    Pd = psi2p_th(thd).c[0]
    assert Pd.a > 0
    tailA = Pd                      # int g = 0 - psi_2'(r(pi-d^2)) < 0 (psi_2'' < 0 on the tail), |g| gives +psi_2'
    tail_C = tail_w(None, 'w')
    tail_L = tail_w(None, 'wg')
    print('  tail near pi: int |g| = %s, int w_4 <= %s, int w_2|g| <= %s' % (tailA, tail_C, tail_L), flush=True)
    # ---- regions ----
    Fw2_t = in_t(f_w2g); Fw4_t = in_t(f_w4)
    T0 = iv.log(ivc(DELTA)); T1 = iv.log(iv.sqrt(PI - 2))
    res = {}
    for (h_th, h_t, tol) in ((Fraction(1, 1000), mp.mpf('0.05'), mp.mpf('1e-9')), (Fraction(1, 2000), mp.mpf('0.025'), mp.mpf('1e-10'))):
        Ig = NZ['I_g']; Iw = NZ['A2log']; Ic = NZ['C']
        Ig1, Iw1, Ic1, n1, c1 = integrate_region(f_g, f_w2g, f_w4, grid(TH0, Fraction(2), h_th), +1, 'theta', True, tol)
        n_t = int(mp.ceil((mp.mpf(T1.b) - mp.mpf(T0.a)) / h_t))
        pts_t = t_grid(T0, T1, n_t, extra=(t_lo, t_hi))
        i_lo = [i for i, p in enumerate(pts_t) if p is t_lo][0]
        i_hi = [i for i, p in enumerate(pts_t) if p is t_hi][0]
        assert i_hi == i_lo + 1
        Ig2, Iw2, Ic2, n2, c2 = integrate_region(Fg_t, Fw2_t, Fw4_t, pts_t[:i_lo + 1], -1, 't-small', True, tol)
        Ig3, Iw3, Ic3, n3, c3 = integrate_region(Fg_t, Fw2_t, Fw4_t, pts_t[i_hi:], +1, 't-large', True, tol)
        # zero cell [t_lo, t_hi]
        hz = t_hi - t_lo
        Ig0 = iv.mpf([0, amp(cell_range_mv(Fg_t, t_lo, t_hi))]) * hz
        Iw0 = iv.mpf([0, amp(cell_range_mv(Fw2_t, t_lo, t_hi))]) * hz
        Ic0 = cell_range_mv(Fw4_t, t_lo, t_hi) * hz
        assert Ic0.a >= 0
        sliver = iv.mpf([0, mp.mpf('1e-30')])
        A2 = Ig + Ig1 + Ig2 + Ig3 + Ig0 + tailA + sliver * iv.mpf('0.02')
        A2log = Iw + Iw1 + Iw2 + Iw3 + Iw0 + tail_L + sliver * iv.mpf('0.01')
        Clog = Ic + Ic1 + Ic2 + Ic3 + Ic0 + tail_C + sliver * iv.mpf('0.22')
        res[(h_th, mp.mpf(h_t))] = (A2, A2log, Clog)
        print('step h_theta=%s h_t=%s tol=%s (%.0fs); cells %s/%s/%s; undecided cells: theta-region %s, t-small %s, t-large %s' % (
            h_th, h_t, tol, time.time() - t0, c1, c2, c3, n1, n2, n3), flush=True)
        print('  pieces A_2: [0,1] %s, [1,2] %s, t<t_lo %s, t>t_hi %s, zero cell %s' % (Ig, Ig1, Ig2, Ig3, Ig0), flush=True)
        print('  pieces A_{2,log}: [0,1] %s, [1,2] %s, t<t_lo %s, t>t_hi %s, zero cell %s, tail %s' % (Iw, Iw1, Iw2, Iw3, Iw0, tail_L), flush=True)
        print('  pieces C_log: [0,1] %s, [1,2] %s, t<t_lo %s, t>t_hi %s, zero cell %s, tail %s' % (Ic, Ic1, Ic2, Ic3, Ic0, tail_C), flush=True)
        print('  A_2        in %s  width %.2e' % (A2, mp.mpf(A2.delta)), flush=True)
        print('  A_{2,log}  in %s  width %.2e' % (A2log, mp.mpf(A2log.delta)), flush=True)
        print('  C_log      in %s  width %.2e' % (Clog, mp.mpf(Clog.delta)), flush=True)
    (A2a, A2la, Ca), (A2b, A2lb, Cb) = res.values()
    print('consistency of the two subdivisions: %s' % (
        (A2a.a <= A2b.b and A2b.a <= A2a.b) and (A2la.a <= A2lb.b and A2lb.a <= A2la.b) and (Ca.a <= Cb.b and Cb.a <= Ca.b)), flush=True)
    print('A_2 < 0.0479: %s   A_{2,log} < 0.0725: %s   C_log < 0.968: %s' % (A2b.b < mp.mpf('0.0479'), A2lb.b < mp.mpf('0.0725'), Cb.b < mp.mpf('0.968')), flush=True)
    print('monograph intervals overlap the enclosures: %s %s %s' % (
        A2a.a <= mp.mpf('0.0478607121') and mp.mpf('0.0478607120') <= A2a.b,
        A2la.a <= mp.mpf('0.0724749277') and mp.mpf('0.0724655427') <= A2la.b,
        Ca.a <= mp.mpf('0.9673740045') and mp.mpf('0.9669610154') <= Ca.b), flush=True)
    print('total time %.0fs' % (time.time() - t0), flush=True)


if __name__ == '__main__' and '--part1' not in sys.argv:
    main()
