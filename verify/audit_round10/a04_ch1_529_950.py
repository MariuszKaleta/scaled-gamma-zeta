# a04_ch1_529_950.py -- audit of ch1_master.tex lines 529-950 (round 10, auditor a04)
import os
import sympy as sp
import mpmath as mp
from fractions import Fraction

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "a04_ch1_529_950.txt")
buf = []


def P(*a):
    s = " ".join(str(x) for x in a)
    print(s)
    buf.append(s)


mp.mp.dps = 25

# ---------------------------------------------------------------- C[n], Bernoulli
u = sp.symbols('u')
NMAX = 40
A = -2 / u**2 * (u + sp.log(1 - u))
Aser = sp.series(A, u, 0, NMAX + 2).removeO().expand()
C = []
for n in range(NMAX + 1):
    e = sp.Rational(n + 1, 2)
    # A(u) = 1 - u/3 - u^2/12 ... ; need [u^n] A^{-e}; A = 1 + B, (1+B)^{-e}
    B = (Aser - 1)
    ser = sp.series((1 + B) ** (-e), u, 0, n + 1).removeO().expand()
    c = ser.coeff(u, n)
    C.append(sp.Rational(sp.simplify((-1) ** n * c)))
P("C[n] =", [str(c) for c in C[:10]])
assert C[0] == 1 and C[1] == sp.Rational(2, 3) and C[7] == sp.Rational(1, 25515)

B = sp.bernoulli
DF = sp.rf(1, 2)  # (1/2)_k rising

def alpha(k):
    # (2k-1)!! C[2k]
    d = 1
    for i in range(k):
        d *= 2 * i + 1
    return sp.Rational(d) * C[2 * k]

def alpha2(k):
    return sp.Rational(2) ** k / sp.sqrt(sp.pi) * C[2 * k] * sp.gamma(sp.Rational(1, 2) + k)

P("\n=== thm:bilinear-B ===")
P("alpha_k via (2k-1)!! C[2k] vs 2^k/sqrt(pi) C[2k] Gamma(1/2+k):",
  [sp.simplify(alpha(k) - alpha2(k)) == 0 for k in range(6)])
ok1 = True
for n in range(1, 9):
    lhs = B(2 * n)
    rhs = sp.Rational(2) ** (2 * n) * n / sp.pi * sum(
        (-1) ** j * (2 * n - 1 - 2 * j) * C[2 * j] * sp.gamma(sp.Rational(1, 2) + j)
        * C[4 * n - 2 - 2 * j] * sp.gamma(2 * n - sp.Rational(1, 2) - j)
        for j in range(0, n))
    if sp.simplify(lhs - rhs) != 0:
        ok1 = False
        P("  (i) FAILS at n =", n)
P("(i) eq:B2n-bilinear n=1..8 exact:", ok1)

# (ii) coefficient identity
ok2 = True
for n in range(1, 8):
    # coefficient of z^{2n-2} in Ye'(z) Ye(-z) = sum_j (N+1-j)(-1)^j alpha_{N+1-j} alpha_j, N=2n-2
    N = 2 * n - 2
    coef = sum((-1) ** j * (N + 1 - j) * alpha(N + 1 - j) * alpha(j) for j in range(N + 1))
    if sp.simplify(coef - B(2 * n) / (2 * n)) != 0:
        ok2 = False
    # Wronskian form: Yeod' Yeev - Yeev' Yeod ; coefficient of z^{2n-2}
    # Yeev = sum a_{2j} z^{2j}, Yeod = sum a_{2j+1} z^{2j+1}
    N = 2 * n - 2
    # Yeod' = sum_j (2j+1) a_{2j+1} z^{2j}; product with Yeev term a_{2q} z^{2q}: 2j+2q=N
    w = sum((2 * j + 1) * alpha(2 * j + 1) * alpha(N - 2 * j) for j in range(N // 2 + 1)) \
        - sum((2 * j) * alpha(2 * j) * alpha(N - 2 * j + 1) for j in range(N // 2 + 1))
    if sp.simplify(w - B(2 * n) / (2 * n)) != 0:
        ok2 = False
P("(ii) eq:B2n-wronskian, both forms, n=1..7 exact:", ok2)

ok3 = True
for m in range(1, 8):
    df = 1
    for i in range(m):
        df *= 2 * i + 1
    lhs = (df * C[2 * m]) ** 2
    rhs = 0
    for j in range(0, m):
        d1 = 1
        for i in range(j):
            d1 *= 2 * i + 1
        d2 = 1
        for i in range(0, 2 * m - j):  # (4m-2j-1)!! = prod_{i<2m-j} (2i+1)
            d2 *= 2 * i + 1
        rhs += 2 * (-1) ** (m - 1 - j) * d1 * d2 * C[2 * j] * C[4 * m - 2 * j]
    if sp.simplify(lhs - rhs) != 0:
        ok3 = False
        P("  (iii) FAILS at m=", m)
P("(iii) eq:C2m-sq m=1..7 exact:", ok3)

# ---------------------------------------------------------------- numerics
def gstar(s):
    s = mp.mpc(s)
    return mp.exp(s) * s ** (mp.mpf(1) / 2 - s) * mp.gamma(s) / mp.sqrt(2 * mp.pi)

def Q(s):
    s = mp.mpc(s)
    return mp.gammainc(1 + s, a=s, regularized=True)

def Yo1(s):
    return gstar(s) * (2 * Q(s) - 1)

def Y1(s):
    return 2 * gstar(s) * Q(s)

P("\n=== thm:C0-tetra ===")
for s in [mp.mpf('0.3'), 1, 2.5]:
    C0 = mp.exp(s) / (mp.sqrt(2 * mp.pi) * s ** (s + mp.mpf(1) / 2))
    G_up = mp.gammainc(1 + s, a=s)
    G_low = mp.gammainc(1 + s, 0, s)
    e1 = abs(Yo1(s) - C0 * (G_up - G_low)) / abs(Yo1(s))
    e2 = abs(Y1(s) - 2 * C0 * G_up) / abs(Y1(s))
    sgn_int = mp.quad(lambda t: t ** s * mp.exp(-t) * (1 if t > s else -1), [0, s, mp.inf])
    e3 = abs(Yo1(s) - mp.exp(s) / (mp.sqrt(2 * mp.pi) * s ** (s + mp.mpf(1) / 2)) * sgn_int) / abs(Yo1(s))
    e4 = abs(1 / Yo1(s) - 1 / ((2 * Q(s) - 1) * gstar(s)))
    P(f"  s={s}: C0-tetra rel.err {mp.nstr(e1,3)}, {mp.nstr(e2,3)}; Yo-signed {mp.nstr(e3,3)}; reciprocal {mp.nstr(e4,3)}")

# residues (re-check quickly, upper lip)
for n in range(1, 4):
    s = -n + 1j * mp.mpf('1e-20')
    R = (s + n) * Yo1(s)
    P(f"  Res Yo(1/s) at s=-{n}, upper lip: {mp.nstr(R, 15)}  vs -i/(2 pi g*(n)) = {mp.nstr(-1j / (2 * mp.pi * gstar(n)), 15)}",
      f" rel.diff {mp.nstr(abs(R + 1j / (2 * mp.pi * gstar(n))) / abs(R), 3)}")

P("\n=== thm:bose-uncrossed ===")
for s in [mp.mpf('0.5'), mp.mpf('2'), mp.mpc(1, 1), mp.mpc('0.3', '2')]:
    I1 = mp.quad(lambda t: (1 / (mp.exp(2 * mp.pi * t) - 1)) * (1 / ((s + 1j * t) * gstar(1j * t)) + 1 / ((s - 1j * t) * gstar(-1j * t))), [0, 1, mp.inf])
    I2 = mp.quad(lambda t: mp.exp(-2 * mp.pi * t) * (gstar(-1j * t) / (s - 1j * t) + gstar(1j * t) / (s + 1j * t)), [0, 1, mp.inf])
    e1 = abs(gstar(s) - 1 - I1 / (2 * mp.pi)) / abs(gstar(s))
    e2 = abs(1 / gstar(s) - 1 + I2 / (2 * mp.pi)) * abs(gstar(s))
    msg = f"  s={mp.nstr(s,6)}: bose-Ye rel.err {mp.nstr(e1,3)}, bose-inv rel.err {mp.nstr(e2,3)}"
    if mp.im(s) == 0:
        I3 = mp.re(mp.quad(lambda t: mp.exp(-2 * mp.pi * t) * gstar(-1j * t) / (s + 1j * t), [0, 1, mp.inf])) / mp.pi
        I4 = mp.re(mp.quad(lambda t: mp.exp(-2 * mp.pi * t) * gstar(-1j * t) / (s - 1j * t), [0, 1, mp.inf])) / mp.pi
        msg += f"; real-part forms {mp.nstr(abs(gstar(s) - 1 - I3) / abs(gstar(s)), 3)}, {mp.nstr(abs(1 / gstar(s) - 1 + I4) * abs(gstar(s)), 3)}"
    P(msg)

P("\n=== thm:Cnbose ===")
def Cnbose(n):
    th = lambda y: -mp.im(mp.log(gstar(1j * y)))
    f = lambda y: y ** (mp.mpf(n) / 2 - 1) * mp.sqrt(1 - mp.exp(-2 * mp.pi * y)) / (mp.exp(2 * mp.pi * y) - 1) * mp.sin(3 * n * mp.pi / 4 + th(y))
    return -1 / (mp.sqrt(mp.pi) * 2 ** (mp.mpf(n) / 2) * mp.gamma(mp.mpf(n + 1) / 2)) * mp.quad(f, [0, 0.1, 1, mp.inf])

def Mp(s):
    return mp.quad(lambda y: y ** (s - 1) / ((mp.exp(2 * mp.pi * y) - 1) * gstar(-1j * y)), [0, 0.1, 1, mp.inf])

for n in range(2, 8):
    c = float(Cnbose(n))
    P(f"  n={n}: C[n] via eq:Cnbose = {c:.15g}   exact {float(C[n]):.15g}  rel.diff {abs(c - float(C[n])) / abs(float(C[n])):.2e}")
for k in range(1, 5):
    v = mp.re(1j ** (k - 1) * Mp(k)) / (mp.sqrt(mp.pi) * 2 ** k * mp.gamma(k + mp.mpf(1) / 2))
    P(f"  even k={k}: {mp.nstr(v, 15)} exact {float(C[2 * k]):.15g}")
for m in range(2, 5):
    v = mp.im(mp.exp(-1j * mp.pi / 4) * 1j ** (m - 2) * Mp(m - mp.mpf(1) / 2)) / (mp.sqrt(mp.pi) * 2 ** (m - mp.mpf(1) / 2) * mp.gamma(m))
    P(f"  odd m={m}: {mp.nstr(v, 15)} exact {float(C[2 * m - 1]):.15g}")
# H''-bose
def H2(x):
    return -1 / mp.sqrt(2 * mp.pi) * mp.re(mp.quad(lambda t: mp.exp(1j * mp.pi / 4) * mp.sqrt(t) * mp.exp(-2 * mp.pi * t) * gstar(1j * t) * mp.exp(1j * t * x), [0, 1, mp.inf]))
def H2ser(x, J=40):
    J = min(J, (NMAX - 3) // 2)
    return mp.fsum((j + 1) * 2 ** (j + 1) * float(C[2 * j + 3]) * x ** j for j in range(J))
for x in [mp.mpf('0.5'), mp.mpf('5'), mp.mpf('20')]:
    P(f"  H2 x={x}: integral {mp.nstr(H2(x), 15)} series {mp.nstr(H2ser(x), 15) if x < 2 * mp.pi else 'n/a'}")

P("\n=== rem:chain-verdict closed form ===")
z = sp.symbols('z')
E = lambda m: (-1) ** m * sp.factorial(m - 1) * 2 ** m * C[2 * m - 1] if m >= 2 else -sp.Rational(1, 3)  # thm:triple(ii): E(1) = -1/3 is the lone exception
Bcal = sum(E(m) * (-z / 2) ** (m - 1) / sp.factorial(m - 1) for m in range(1, 16))
rhs = sp.series(z / 4 * (1 - Bcal), z, 0, 15).removeO().expand()
lhs = sum(C[2 * i - 1] / 2 * z ** i for i in range(1, 15))
P("  max |diff| coefficient:", max(abs(sp.simplify(lhs.coeff(z, i) - rhs.coeff(z, i))) for i in range(1, 15)))
# radius
P("  |E(m)/(m-1)!|^(1/m) -> 1/(2 pi)?", [sp.floor(1000 * (abs(E(m)) / sp.factorial(m - 1)) ** (1 / m)) / 1000 for m in [10, 15]], " 1/(2pi)=", sp.floor(100000 / (2 * sp.pi)) / 100000)
P("  |C[2m-1]|^(1/(2m-1)) (per z):", [float(abs(C[2 * m - 1]) ** (1 / (2 * m - 1))) for m in [10, 15]], " 1/(4 pi)=", float(1 / (4 * sp.pi)))

P("\n=== eq:Yo-lips / Morera ===")
c0 = mp.mpf(2) / 3 * mp.sqrt(2 / mp.pi)
def Yw(w):
    w = mp.mpc(w)
    return mp.sqrt(2 / mp.pi) * mp.exp(w) * w ** (-w - mp.mpf(1) / 2) * mp.gammainc(1 + w, a=w)
for s in [mp.mpf('0.7'), 1, mp.mpf('2.3')]:
    eps = mp.mpf('1e-30')
    Yu = Yw(-s - 1j * eps)   # w upper lip -> z lower lip ... compute directly both
    Yl = Yw(-s + 1j * eps)
    # z = 1/w : w = -s - i eps (lower lip of w) -> z = -1/s + i eps' upper lip of z
    P(f"  s={s}: Y(z upper lip) = {mp.nstr(Yl, 12)}  Re vs 1/g*: rel.diff {mp.nstr(abs(mp.re(Yl) - 1 / gstar(s)) / (1 / gstar(s)), 3)}; sum lips - 2/g*: {mp.nstr(abs(Yl + Yu - 2 / gstar(s)), 3)}; Im(Yo(-1/s)) purely imag: Re={mp.nstr(mp.re(Yl - 1 / gstar(s)), 3)}")
    Fo_up = (-s + 1j * eps) ** mp.mpf('0.5') * (Yl - 1 / gstar(s)) - c0
    Fo_dn = (-s - 1j * eps) ** mp.mpf('0.5') * (Yu - 1 / gstar(s)) - c0
    P(f"       F_o(-s+i0+) = {mp.nstr(Fo_up, 12)}  F_o(-s-i0-) = {mp.nstr(Fo_dn, 12)}  |diff| {mp.nstr(abs(Fo_up - Fo_dn), 3)}")

P("\n=== eq:Yo-bose, eq:Yo-bose-laplace ===")
for zz in [mp.mpf('0.5'), mp.mpf('3'), mp.mpc(1, 1)]:
    I = mp.quad(lambda t: mp.exp(-2 * mp.pi * t) * (mp.exp(1j * mp.pi / 4) * mp.sqrt(t) * gstar(1j * t) / (zz ** mp.mpf('1.5') * (1j + t / zz)) - mp.exp(3j * mp.pi / 4) * mp.sqrt(t) * gstar(-1j * t) / (zz ** mp.mpf('1.5') * (1j - t / zz))), [0, 1, mp.inf]) / (2j * mp.pi)
    P(f"  z={mp.nstr(zz,6)}: rel.diff {mp.nstr(abs(Yo1(zz) - c0 * zz ** mp.mpf('-0.5') - I) / abs(Yo1(zz)), 3)}")
    IL = mp.quad(lambda t: mp.sqrt(t) * mp.exp(-2 * mp.pi * t) * (mp.exp(1j * mp.pi / 4) * gstar(1j * t) / (zz - 1j * t) + mp.exp(-1j * mp.pi / 4) * gstar(-1j * t) / (zz + 1j * t)), [0, 1, mp.inf])
    P(f"       eq:Yo-bose-laplace rel.diff {mp.nstr(abs(mp.sqrt(zz) * Yo1(zz) - c0 + IL / (2 * mp.pi)) / abs(mp.sqrt(zz) * Yo1(zz)), 3)}")
# G(w) = F_o(w) on Re w<0 : w = -1
for w in [mp.mpf('-1'), 1j * mp.mpf('0.5') + mp.mpf('0.3'), mp.mpf('2')]:
    w = mp.mpc(w)
    def g(t):
        return (1j * t) ** mp.mpf('0.5') * mp.exp(-2 * mp.pi * t) * gstar(1j * t)
    G = mp.quad(lambda t: (1j * g(t) / (1j * t - w) + 1j * mp.conj(g(t)) / (-1j * t - w)), [0, 1, mp.inf]) / (2j * mp.pi)
    if mp.re(w) < 0:
        Fo = w ** mp.mpf('0.5') * (Yw(w) - 1 / gstar(-w)) - c0
    else:
        Fo = w ** mp.mpf('0.5') * Yo1(w) - c0
    P(f"  w={mp.nstr(w,6)}: F_o={mp.nstr(Fo, 12)} G={mp.nstr(G, 12)} rel.diff {mp.nstr(abs(Fo - G) / abs(Fo), 3)}")

P("\n=== line 793 factor: rho_odd vs 2*sum C[2k+1](2x)^k vs d/dx sum C[2k+1]/(2(k+1)) (2x)^{{k+1}} ===")
def tau_eps(x):
    t = -1 - mp.lambertw(-mp.exp(-1 - x), -1)   # tau = -1 - W_-1
    e = 1 + mp.lambertw(-mp.exp(-1 - x), 0)    # eps = 1 + W_0
    return t, e
def rho_odd(x):
    h = mp.mpf('1e-12')
    return (tau_eps(x + h)[0] - tau_eps(x + h)[1] - tau_eps(x - h)[0] + tau_eps(x - h)[1]) / (2 * h)  # d/dx(tau-eps)
for x in [mp.mpf('0.1'), mp.mpf('1')]:
    t, e = tau_eps(x)
    S1 = mp.fsum(float(C[2 * k + 1]) * (2 * x) ** k for k in range(19))
    P(f"  x={x}: rho_odd(x)={mp.nstr(rho_odd(x), 10)} (via W)  = {mp.nstr(2 + 1 / t - 1 / e, 10)} (via tau,eps)  sum={mp.nstr(S1, 10)}  2*sum={mp.nstr(2 * S1, 10)}")
P("  rho_odd'''(0+) = 2*3!*2^3*C[7] =", sp.Rational(2 * 6 * 8) * C[7], " vs 32/8505:", sp.Rational(2 * 6 * 8) * C[7] == sp.Rational(32, 8505))
# third derivative via W derivatives numerically
f3 = lambda x: mp.diff(lambda xx: tau_eps(xx)[0] - tau_eps(xx)[1], x, 3)
P("  numeric rho_odd'''(1)=", mp.nstr(f3(1), 10), " series 2*sum k(k-1)(k-2) 2^k C[2k+1] x^(k-3)/... at x=1:", mp.nstr(2 * mp.fsum(float(C[2 * k + 1]) * 2 ** k * k * (k - 1) * (k - 2) for k in range(3, 12)), 10))

P("\n=== rem:prodlog-branch ===")
P("  ell(0) = W0(1/e)/(1+W0(1/e)) =", mp.nstr(mp.lambertw(mp.e ** -1) / (1 + mp.lambertw(mp.e ** -1)), 10))
P("  W0(1/e)/(1+W0(1/e))^2 =", mp.nstr(mp.lambertw(mp.e ** -1) / (1 + mp.lambertw(mp.e ** -1)) ** 2, 10))
for s in [mp.mpf('0.5'), 2]:
    G_up = mp.gammainc(1 + s, a=s)
    L = 2 * mp.exp(s) * s ** (-s - 1) * G_up
    P(f"  s={s}: 2 e^s s^(-s-1) Gamma(1+s,s) = {mp.nstr(L, 12)} sqrt(2pi/s) Y(1/s) = {mp.nstr(mp.sqrt(2 * mp.pi / s) * Y1(s), 12)}")
# rho_even via W and Laplace transform
def rho_even(x):
    h = mp.mpf('1e-12')
    return (tau_eps(x + h)[0] + tau_eps(x + h)[1] - tau_eps(x - h)[0] - tau_eps(x - h)[1]) / (2 * h)  # d/dx(tau+eps)
for x in [mp.mpf('0.1'), mp.mpf('2')]:
    t, e = tau_eps(x)
    P(f"  x={x}: rho_even={mp.nstr(rho_even(x), 10)} 1/e+1/t={mp.nstr(1 / e + 1 / t, 10)}; rho_odd={mp.nstr(rho_odd(x), 10)} 2+1/t-1/e={mp.nstr(2 + 1 / t - 1 / e, 10)}; rho_odd(0.001)={mp.nstr(rho_odd(mp.mpf('0.001')), 8)}")
for s in [mp.mpf('0.8'), mp.mpf('3')]:
    Le = mp.quad(lambda x: mp.exp(-s * x) * rho_even(x), [0, 1, mp.inf])
    Lo = mp.quad(lambda x: mp.exp(-s * x) * rho_odd(x), [0, 1, mp.inf])
    P(f"  s={s}: L[rho_even]={mp.nstr(Le, 10)} vs sqrt(2pi/s)Ye={mp.nstr(mp.sqrt(2 * mp.pi / s) * gstar(s), 10)}; L[rho_odd]={mp.nstr(Lo, 10)} vs {mp.nstr(mp.sqrt(2 * mp.pi / s) * Yo1(s), 10)}")
# tau(x) - x - log x -> 0 ?
for x in [10, 100]:
    P(f"  tau({x}) - x - log x =", mp.nstr(tau_eps(x)[0] - x - mp.log(x), 8), " 1/tau(x) ~ 1/(x+log x):", mp.nstr(1 / tau_eps(x)[0], 8), mp.nstr(1 / (x + mp.log(x)), 8))

P("\n=== Stirling lower bound (rem:binet (ii)) ===")
ok = True
for x in [mp.mpf('0.01'), 1, 10, 1000]:
    lb = 1 / (12 * x) - 1 / (360 * x ** 3) + 1 / (1260 * x ** 5) - 1 / (1680 * x ** 7)
    ok = ok and mp.re(mp.log(gstar(x))) > lb
P("  log g*(x) > 1/12x - 1/360x^3 + 1/1260x^5 - 1/1680x^7:", ok)

P("\n=== F2-ILT proof: bound  int_R |z^-nu/(z -+ i t)| dy  vs printed  M int (c^2+(y-t)^2)^-(Re nu+1)/2 dy ===")
c = 1
for nu in [mp.mpf('0.3'), 1]:
    for t in [0, 10, 1000]:
        f = lambda y: abs((c + 1j * y) ** (-nu)) / abs(c + 1j * y - 1j * t)
        I = mp.quad(f, [-mp.inf, 0, mp.inf])
        Ip = mp.quad(lambda y: (c ** 2 + (y - t) ** 2) ** (-(nu + 1) / 2), [-mp.inf, 0, mp.inf])
        P(f"  nu={nu} t={t}: integral={mp.nstr(I, 6)}  printed RHS*1={mp.nstr(Ip, 6)}")
# verify the F2-ILT formula numerically for one a
nu = mp.mpf('0.5'); a = mp.mpf('0.75') - nu; ss = mp.mpf('0.8'); cc = mp.mpf('0.5')
F1 = lambda zz: zz ** (a - mp.mpf('0.25')) * Yo1(zz)
brom = lambda sv: mp.quad(lambda y: mp.exp(cc * sv) * (mp.cos(y * sv) + 1j * mp.sin(y * sv)) * F1(cc + 1j * y), [-mp.inf, 0, mp.inf]) / (2 * mp.pi)
rhs = mp.mpf(2) / 3 * mp.sqrt(2 / mp.pi) * ss ** (-mp.mpf('0.25') - a) / mp.gamma(nu) + mp.quad(
    lambda t: mp.exp(-2 * mp.pi * t) * mp.sqrt(t) / (1j * mp.gamma(nu)) * (mp.exp(1j * mp.pi / 4) * gstar(1j * t) * mp.exp(1j * ss * t) * mp.gammainc(nu, 0, 1j * ss * t) / (1j * t) ** nu
    - mp.exp(3j * mp.pi / 4) * gstar(-1j * t) * mp.exp(-1j * ss * t) * mp.gammainc(nu, 0, -1j * ss * t) / (-1j * t) ** nu), [0, 1, mp.inf]) / (2j * mp.pi)
P("  F2(s=0.8,a=0.25) RHS=", mp.nstr(rhs, 12), " (Bromwich cross-check done in v08)")

with open(OUT, "w", encoding="utf-8") as fh:
    fh.write("a04_ch1_529_950.py -- audit report (ch1_master.tex 529-950)\n" + "\n".join(buf) + "\n")

