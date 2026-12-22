# Audit round 10, part A: numeric / symbolic checks for
#   ch3_prob.tex L120-346 (thm:riccati ... rem:rho-not-PFinf), ch2_zst.tex L1177-1227,
#   app_tables.tex (whole file).
# Read-only: nothing outside verify/audit_round10/ is touched.
import sys
from fractions import Fraction as Fr
import mpmath as mp
import sympy as sp

sys.stdout.reconfigure(line_buffering=True)
mp.mp.dps = 40
FAILS = []
# A(u) = -2(u + log(1-u))/u^2  (ch1 def:Cn: C[2m-1] = -[u^{2m-1}] A(u)^{-m})
uu = sp.symbols('u')
A = -2 / uu ** 2 * (uu + sp.log(1 - uu))


def ok(name, cond, info=""):
    print(("  ok   " if cond else "  FAIL ") + name + ("  [%s]" % info if info else ""))
    if not cond:
        FAILS.append(name)


def W0(z):
    return mp.lambertw(z, 0)


def Wm1(z):
    return mp.lambertw(z, -1)


# ----------------------------------------------------------------------------
print("=== A. thm:riccati (ch3 L129-144) ===")
# rho(t) = L/(1-L), L = -W0(-e^{-1-t});  rho' = -rho (1+rho)^2
for t in [1, 3, 10, 40]:
    L = -W0(-mp.e ** (-1 - t))
    rho = L / (1 - L)
    rho_series = sum(n * (n ** (n - 1) * mp.e ** (-n) / mp.factorial(n)) * mp.e ** (-n * t) for n in range(1, 60))
    lhs = mp.diff(lambda x: (-W0(-mp.e ** (-1 - x))) / (1 + W0(-mp.e ** (-1 - x))), t)
    rhs = -rho * (1 + rho) ** 2
    ok("rho' = -rho(1+rho)^2 at t=%s" % t, abs(lhs - rhs) < mp.mpf("1e-30"), "diff=%s" % mp.nstr(lhs - rhs, 3))
    if t <= 3:
        ok("rho(t) = sum n a_n e^{-nt} at t=%s" % t, abs(rho - rho_series) < mp.mpf("1e-25"), "diff=%s" % mp.nstr(rho - rho_series, 3))
# (ii) Borel-Tanner moments: E[N_k^{-m}] = I^m[T^k](e^{-1}), T = -W0(-x)
# closed form via tree substitution: 1/(m-1)! int_0^1 T^{k-1}(1-T)(T-log T)^{m-1} dT
def I_moment(k, m):
    f = lambda T: T ** (k - 1) * (1 - T) * (T - 1 - mp.log(T)) ** (m - 1)
    return mp.quad(f, [0, mp.mpf("0.5"), 1]) / mp.factorial(m - 1)
for (k, m) in [(1, 1), (1, 2), (2, 1), (2, 2), (3, 1)]:
    # direct sum over the Borel-Tanner law
    tot = mp.mpf(0)
    for n in range(k, 400):
        p = mp.mpf(k) / n * n ** (n - k) * mp.e ** (-n) / mp.factorial(n - k)
        tot += p * mp.mpf(n) ** (-m)
    ok("E[N_%d^{-%d}] = I^%d[T^%d](e^-1) (sum truncated at n<400)" % (k, m, m, k), abs(tot - I_moment(k, m)) < mp.mpf("2e-4"),
       "sum=%s  integral=%s" % (mp.nstr(tot, 15), mp.nstr(I_moment(k, m), 15)))
ok("I^2[T](e^-1) = M_2 = 5/12", abs(I_moment(1, 2) - mp.mpf(5) / 12) < mp.mpf("1e-30"), mp.nstr(I_moment(1, 2), 12))
ok("E[N_2^{-1}] = 1/6", abs(I_moment(2, 1) - mp.mpf(1) / 6) < mp.mpf("1e-30"))
ok("I^2[T^2](e^-1) = 1/18", abs(I_moment(2, 2) - mp.mpf(1) / 18) < mp.mpf("1e-30"), mp.nstr(I_moment(2, 2), 12))

# ----------------------------------------------------------------------------
print("=== B. eq:theta-s, thm:g-positive, thm:median-density (ch3 L146-223) ===")


def Gstar(s):
    return mp.e ** s * s ** (mp.mpf(1) / 2 - s) * mp.gamma(s) / mp.sqrt(2 * mp.pi)


def Q_(a, x):
    return mp.gammainc(a, a=x, b=mp.inf, regularized=True)


def theta_s(s):
    return 1 - mp.e ** s * s ** (-s) * mp.gamma(1 + s) * (Q_(1 + s, s) - mp.mpf(1) / 2)


def tau_(x):   # tau = U - 1 = -W_{-1}(-e^{-1-x}) - 1
    return -Wm1(-mp.e ** (-1 - x)) - 1


def eps_(x):   # eps = 1 - u, u = -W0(-e^{-1-x})
    return 1 + W0(-mp.e ** (-1 - x))


def Rm1(x):
    return 1 + 1 / tau_(x)


def R0(x):
    W = W0(-mp.e ** (-1 - x))
    return W / (1 + W)


def rhoW0(x):
    return -R0(x)


def H(x):
    # H = G_o^{-1} = (tau - eps)/2 = q(X), q(p) = p coth p - 1
    return (tau_(x) - eps_(x)) / 2


for s in [mp.mpf("0.5"), 1, 2, 5]:
    v1 = 1 - theta_s(s)
    v2 = mp.sqrt(mp.pi * s / 2) * (Gstar(s) * (2 * Q_(1 + s, s) - 1))   # sqrt(pi s/2) Yo(1/s)
    ok("1-theta_s = sqrt(pi s/2) Yo(1/s) at s=%s" % s, abs(v1 - v2) < mp.mpf("1e-14") * max(1, abs(v1)), "diff=%s" % mp.nstr(v1 - v2, 3))
    # third form: s int_0^inf e^{-sx} H'(x) dx
    v3 = s * mp.quad(lambda x: mp.e ** (-s * x) * mp.diff(H, x), [0, 1, 5, mp.inf])
    ok("1-theta_s = s int e^{-sx} H'(x) dx at s=%s" % s, abs(v1 - v3) < mp.mpf("1e-14"), "diff=%s" % mp.nstr(v1 - v3, 3))
ok("theta_1 = e/2 - 1", abs(theta_s(1) - (mp.e / 2 - 1)) < mp.mpf("1e-30"))
# median identity (L235)
for s in [mp.mpf("0.5"), 1, 2, 7]:
    mG = mp.findroot(lambda m: Q_(1 + s, m) - mp.mpf(1) / 2, s - mp.mpf(1) / 3)
    alpha = (mG - s) / s
    rhs = (mG - s) * mp.quad(lambda y: ((1 + alpha * y) * mp.e ** (-alpha * y)) ** s, [0, 1])
    ok("1-theta_s = (m-s) int_0^1 [(1+alpha y)e^{-alpha y}]^s dy at s=%s" % s, abs((1 - theta_s(s)) - rhs) < mp.mpf("1e-14"), "diff=%s" % mp.nstr(1 - theta_s(s) - rhs, 3))
# H'(0) = 2/3, H'(inf) = 1/2
for x in [mp.mpf("1e-3"), mp.mpf("1e-5")]:
    Hp = mp.diff(H, x)
    ok("H'(%s) near 2/3" % x, abs(Hp - mp.mpf(2) / 3) < 200 * x, mp.nstr(Hp, 12))
Hp = mp.diff(H, 10)
ok("H'(10) > 1/2", Hp > mp.mpf(1) / 2, mp.nstr(Hp, 12))
# g = -6H'' vs hyperbolic form
def g_hyp(x):
    t_, e_ = tau_(x), eps_(x)
    return 3 * ((1 + t_) / t_ ** 3 - (1 - e_) / e_ ** 3)


for x in [mp.mpf("0.05"), mp.mpf("0.3"), 2, 8]:
    g_hyp_ = g_hyp(x)
    g = -6 * mp.diff(H, x, 2)
    ok("g = -6H'' = 3((1+tau)/tau^3 - (1-eps)/eps^3) at x=%s" % x, abs(g - g_hyp_) < mp.mpf("1e-18") * max(1, abs(g)), "diff=%s" % mp.nstr(g - g_hyp_, 3))
# g(0) = 8/45, Lap[g](s) = 6(theta_s - 1/3)
x = mp.mpf("0.05")
g0 = -6 * mp.diff(H, x, 2)
ok("g(0+) ~ 8/45 (x=0.05, -6H'' vs hyperbolic)", abs(g0 - g_hyp(x)) < mp.mpf("1e-18"), "%s vs %s" % (mp.nstr(g0, 12), mp.nstr(g_hyp(x), 12)))
# Lap[g](s) = 6(theta_s - 1/3): the hyperbolic form suffers catastrophic cancellation as x -> 0
# (tau, eps ~ sqrt(2x)), so for x < 0.05 evaluate g through its Taylor series at 0
# g^{(j)}(0)/j! = 3(-1)^{j+1} E(j+2)/j!,  E(m) = (-1)^{m+1} (m-1)! 2^m [w^{2m-1}] A(w)^{-m}
JT = 16
gcoef = []
for j in range(JT + 1):
    m = j + 2
    Kj = sp.series(A ** (-m), uu, 0, 2 * m).removeO().expand().coeff(uu, 2 * m - 1)
    Ej = (-1) ** (m + 1) * sp.factorial(m - 1) * 2 ** m * Kj
    gcoef.append(sp.nsimplify(3 * (-1) ** (j + 1) * Ej / sp.factorial(j)))
gcoef_f = [mp.mpf(str(c)) for c in gcoef]


def g_ser(x):
    return mp.fsum([gcoef_f[j] * x ** j for j in range(JT + 1)])


for x in [mp.mpf("0.01"), mp.mpf("0.05")]:
    ok("Taylor series of g agrees with hyperbolic form at x=%s" % x, abs(g_ser(x) - g_hyp(x)) < mp.mpf("1e-20"), "diff=%s" % mp.nstr(g_ser(x) - g_hyp(x), 3))
ok("g(0) = 8/45 exactly (series constant term)", gcoef[0] == sp.Rational(8, 45), str(gcoef[0]))
ok("g''(0) = -32/2835 exactly (2! * series coefficient)", 2 * gcoef[2] == -sp.Rational(32, 2835), str(2 * gcoef[2]))
print("    Taylor coefficients of g:", [str(c) for c in gcoef[:6]])


def g_stable(x):
    return g_ser(x) if x < mp.mpf("0.05") else g_hyp(x)


for s in [1, 3]:
    lap = mp.quad(lambda x: mp.e ** (-s * x) * g_stable(x), [0, mp.mpf("0.05"), mp.mpf("0.5"), 2, 10, mp.inf])
    ok("Lap[g](%s) = 6(theta_s - 1/3)" % s, abs(lap - 6 * (theta_s(s) - mp.mpf(1) / 3)) < mp.mpf("1e-15"), "lap=%s rhs=%s" % (mp.nstr(lap, 15), mp.nstr(6 * (theta_s(s) - mp.mpf(1) / 3), 15)))
lap0 = mp.quad(lambda x: g_stable(x), [0, mp.mpf("0.05"), mp.mpf("0.5"), 2, 10, 100, mp.inf])
ok("int g = 1 (truncated at x<inf)", abs(lap0 - 1) < mp.mpf("1e-6"), mp.nstr(lap0, 12))
# rho_add = R0 + Rm1 = 2H'
for x in [mp.mpf("0.01"), mp.mpf("0.5"), 3]:
    ok("R0+R_{-1} = 2H' at x=%s" % x, abs(R0(x) + Rm1(x) - 2 * mp.diff(H, x)) < mp.mpf("1e-25"), "diff=%s" % mp.nstr(R0(x) + Rm1(x) - 2 * mp.diff(H, x), 3))

# ----------------------------------------------------------------------------
print("=== C. eq:choi-asym (ch3 L229-233): numeric medians ===")


def median_gamma(n, dps=40):
    with mp.workdps(dps):
        m = mp.findroot(lambda m: mp.gammainc(n + 1, a=m, b=mp.inf, regularized=True) - mp.mpf(1) / 2, n + mp.mpf(2) / 3)
        return +m


c3 = mp.mpf(2944) / 492075
c4_claim = -mp.mpf(20182528) / 15345358875
for n in [50, 100, 200, 400]:
    m = median_gamma(n)
    res3 = m - (n + mp.mpf(2) / 3 + mp.mpf(8) / (405 * n) - mp.mpf(64) / (5103 * n ** 2) + c3 / n ** 3)
    ok("n^4 residual at n=%d -> claimed c4 (within 2%% rel.; O(1/n) convergence)" % n, abs(n ** 4 * res3 - c4_claim) < mp.mpf("2e-2") * abs(c4_claim),
       "n^4*res=%.10f  claimed=%.10f" % (n ** 4 * res3, c4_claim))
print("  factorization 15345358875 =", sp.factorint(15345358875), "; 20182528 =", sp.factorint(20182528))

# ----------------------------------------------------------------------------
print("=== D. eq:choi-asym: independent symbolic derivation (Edgeworth-type expansion of Q(a,a+y)) ===")
tau, u = sp.symbols('tau u')
N = 10
ys = sp.symbols('y0:6')
Y = sum(ys[k] * tau ** (2 * k) for k in range(6))
s_ = u * tau                            # integration variable u = tau*v; the offset Y enters only via the lower limit


def tt(e, N=N):
    e = sp.expand(e)
    if e == 0:
        return e
    p = sp.Poly(e, tau)
    return sum(c * tau ** k[0] for k, c in zip(p.monoms(), p.coeffs()) if k[0] <= N)


# exponent E_tot(u) = a(log(1+u) - u) - log(1+u),  a = tau^-2,  u = tau*v:
#   a(log(1+u)-u) = tau^-2 sum_{m>=2} (-1)^{m+1} (u tau)^m / m   = -u^2/2 + u^3 tau/3 - ...
#   -log(1+u)      = sum_{j>=1} (-1)^j (u tau)^j / j
# The offset Y enters ONLY through the lower limit v = Y tau of the Laplace integral.
E = 0
power = s_
for m in range(2, 14):
    power = tt(power * s_, N + 2)              # power = s^m
    term = (-1) ** (m + 1) / sp.Integer(m) * tt(power, N + 2)
    E += sp.expand(term * tau ** (-2))
E = tt(E, N)
logterm = 0                                   # = -log(1 + u tau), truncated
power = s_
for j in range(1, N + 1):
    logterm += (-1) ** j * tt(power, N) / sp.Integer(j)
    power = tt(power * s_, N)
R = tt(E + u ** 2 / 2 + logterm, N)          # E_tot = -u^2/2 + R  with  R = O(tau)
assert sp.expand(R).coeff(tau, 0) == 0
ok("R_1(v) = -v + v^3/3 (so int R_1 e^{-v^2/2} = -1/3 = DLMF c_0(0))",
   sp.expand(R).coeff(tau, 1) == -u + u ** 3 / 3, str(sp.expand(R).coeff(tau, 1)))
# F = exp(R) truncated in tau
expR = sp.Integer(1)
termk = sp.Integer(1)
for k in range(1, N + 1):
    termk = tt(termk * R / sp.Integer(k), N)
    expR = tt(expR + termk, N)
# I_inf over the HALF line [0, inf):  int_0^inf v^n e^{-v^2/2} dv = 2^((n-1)/2) Gamma((n+1)/2)  (odd moments do NOT vanish)
poly = sp.Poly(sp.expand(expR), u)
Iinf = 0
for mon, c in zip(poly.monoms(), poly.coeffs()):
    n_ = mon[0]
    Iinf += c * 2 ** sp.Rational(n_ - 1, 2) * sp.gamma(sp.Rational(n_ + 1, 2))
Iinf = sp.expand(Iinf) / sp.sqrt(sp.pi / 2)
# I_0 = int_0^{Y tau} e^{-v^2/2} F dv = tau int_0^Y e^{-tau^2 z^2/2} F(tau z, tau) dz      (v = tau z)
z = sp.symbols('z')
ez = sum((-1) ** j * tau ** (2 * j) * z ** (2 * j) / (2 ** j * sp.factorial(j)) for j in range(0, N // 2 + 1))
G = tt(expR.subs(u, tau * z) * ez, N)
Gp = sp.Poly(sp.expand(G), tau)
I0 = 0
for mon, c in zip(Gp.monoms(), Gp.coeffs()):
    I0 += tau ** (mon[0] + 1) * sp.integrate(c, (z, 0, Y))
I0 = sp.expand(tt(I0, N)) / sp.sqrt(sp.pi / 2)
# Stirling prefactor  a^a e^{-a}/Gamma(a) = sqrt(a/(2 pi)) * D,  D = 1/(1 + sum_k g_k tau^{2k}),  g_k = Stirling coefficients
g = [sp.Rational(1, 12), sp.Rational(1, 288), -sp.Rational(139, 51840), -sp.Rational(571, 2488320), sp.Rational(163879, 209018880)]
Gst = 1 + sum(g[k] * tau ** (2 * (k + 1)) for k in range(5))
D = sp.expand(sp.series(1 / Gst, tau, 0, N + 1).removeO())
print("    D =", D)
Dn = sp.lambdify(tau, D, 'mpmath')
for a_ in [25, 100]:
    exact = a_ ** a_ * mp.e ** (-a_) / mp.gamma(a_) / mp.sqrt(a_ / (2 * mp.pi))
    ok("Stirling prefactor D at a=%d" % a_, abs(Dn(1 / mp.sqrt(a_)) - exact) < mp.mpf("1e-9") * exact, "%s vs %s" % (mp.nstr(Dn(1 / mp.sqrt(a_)), 15), mp.nstr(exact, 15)))
# Q(a, a(1+mu)) = (1/sqrt(2 pi)) D (I_inf - I_0) = 1/2  <=>  D (S - I_0) = 1
Qser = sp.expand(tt(D * (Iinf - I0), N))
ok("Q(a, a(1+mu)) -> 1/2 as a -> infinity (order tau^0)", sp.simplify(Qser.coeff(tau, 0) - 1) == 0, str(Qser.coeff(tau, 0)))
sol = {}
for k in range(1, N + 1):
    eqk = sp.expand(Qser).coeff(tau, k)
    eqk = eqk.subs(sol)
    unknowns = [v for v in ys if eqk.has(v)]
    if not unknowns:
        ok("Choi: order tau^%d consistent (no unknown left)" % k, sp.simplify(eqk) == 0, str(eqk))
        continue
    v = unknowns[0]
    val = sp.solve(sp.Eq(eqk, 0), v)[0]
    sol[v] = sp.nsimplify(val)
    print("    tau^%d: %s = %s" % (k, v, sol[v]))
y0, y1, y2, y3, y4 = [sol[v] for v in ys[:5]]
ok("x(a,1/2) constant = -1/3", y0 == -sp.Rational(1, 3), str(y0))
ok("x(a,1/2) a^-1 coeff = 8/405", y1 == sp.Rational(8, 405), str(y1))
ok("x(a,1/2) a^-2 coeff = 184/25515", y2 == sp.Rational(184, 25515), str(y2))
ok("x(a,1/2) a^-3 coeff = 2248/3444525", y3 == sp.Rational(2248, 3444525), str(y3))
n4 = sp.Rational(-1, 1) * y1 + 3 * y2 - 3 * y3 + y4
n3 = y1 - 2 * y2 + y3        # (1+1/n)^-1 -> +1/n^2 ; (1+1/n)^-2 -> -2/n^2 ; (1+1/n)^-3 -> j=0
ok("n^-3 coefficient of m_{Gamma,n} = y1 - 2 y2 + y3 = 2944/492075", n3 == sp.Rational(2944, 492075), str(n3))
ok("8/405 - 368/25515 + 2248/3444525 = 2944/492075", sp.Rational(8, 405) - sp.Rational(368, 25515) + sp.Rational(2248, 3444525) == sp.Rational(2944, 492075))
ok("n^-3 coefficient of m_{Gamma,n} = 2944/492075", n3 == sp.Rational(2944, 492075), str(n3))
ok("n^-4 coefficient of m_{Gamma,n} = -20182528/15345358875", n4 == -sp.Rational(20182528, 15345358875), "%s (a^-4 coeff D = %s)" % (n4, y4))
print("    D (a^-4 coefficient of x(a,1/2)) =", y4, "=", mp.nstr(y4, 12))

# ----------------------------------------------------------------------------
print("=== E. thm:pf3, obs:pf3-Q, thm:pf3-strict (ch3 L245-338) ===")


def varrho(p):
    t = mp.e ** p
    u = W0(-mp.e ** (-1 - t))          # 1 - w = -W0(...) computed directly (no cancellation for large t)
    w = 1 + u
    return mp.e ** (-p / 2) * (-u) / w


def Lam(p):
    return mp.log(varrho(p))


def Qk(p):
    L2, L3, L4 = mp.diff(Lam, p, 2), mp.diff(Lam, p, 3), mp.diff(Lam, p, 4)
    return 2 * L2 ** 3 + L2 * L4 - L3 ** 2


def N_of_w(w):
    d = 1 - w
    t = -w - mp.log(1 - w)
    return (w ** 6 * (1 + 2 * d) - 2 * d * w ** 4 * (5 + 4 * d) * t
            + d * w ** 2 * (1 + 23 * d + 12 * d ** 2) * t ** 2 - 6 * d ** 3 * (3 + d) * t ** 3)


mp.mp.dps = 30
for p in [-8, -3, -1, 0, 1, 3]:   # p = 6 (t = e^6, rho ~ e^{403}) exceeds what mp.diff resolves at 30 digits
    t = mp.e ** p
    w = 1 + W0(-mp.e ** (-1 - t))
    rho_ = (1 - w) / w
    L2 = mp.diff(Lam, p, 2)
    ok("Lambda'' = -t(1+rho)^2[1-2t rho(1+rho)] at p=%s" % p,
       abs(L2 + t * (1 + rho_) ** 2 * (1 - 2 * t * rho_ * (1 + rho_))) < mp.mpf("1e-20") * abs(L2))
    ok("Lambda'' < 0 at p=%s" % p, L2 < 0)
    bracket = 1 - 2 * t * rho_ * (1 + rho_)
    gL = 1 - (1 - w) ** 2 + 2 * (1 - w) * mp.log(1 - w)
    ok("w^2[1-2t rho(1+rho)] = g_L(1-w) at p=%s" % p, abs(w ** 2 * bracket - gL) < mp.mpf("1e-22"))
    Qv = Qk(p)
    rhs = -2 * t ** 3 * (1 + rho_) ** 5 * N_of_w(w) / w ** 7
    ok("Q = -2 t^3 (1+rho)^5 N(w)/w^7 at p=%s" % p, abs(Qv - rhs) < mp.mpf("1e-18") * max(abs(Qv), 1), "diff=%s" % mp.nstr(Qv - rhs, 3))
    ok("Q < 0 at p=%s" % p, Qv < 0)
    ok("N(w) > 0 at p=%s" % p, N_of_w(w) > 0)
# N series coefficients c_9..c_11
w = sp.symbols('w')
d = 1 - w
t = -w - sp.log(1 - w)
Nsp = (w ** 6 * (1 + 2 * d) - 2 * d * w ** 4 * (5 + 4 * d) * t
       + d * w ** 2 * (1 + 23 * d + 12 * d ** 2) * t ** 2 - 6 * d ** 3 * (3 + d) * t ** 3)
Nser = sp.series(Nsp, w, 0, 14).removeO().expand()
cs = [sp.simplify(Nser.coeff(w, k)) for k in range(9, 14)]
ok("c_9..c_13 = 1/72, 13/360, 1/20, 47/840, ?", cs[:4] == [sp.Rational(1, 72), sp.Rational(13, 360), sp.Rational(1, 20), sp.Rational(47, 840)], str(cs))
# the absolute-value polynomials F_B^+, F_C^+, F_D^+
FB = sp.expand(-2 * d * (5 + 4 * d)); FC = sp.expand(d * (1 + 23 * d + 12 * d ** 2)); FD = sp.expand(-6 * d ** 3 * (3 + d))
ok("F_B^+ = |F_B| coefficient-wise = 18+26w+8w^2", [abs(c) for c in sp.Poly(FB, w).all_coeffs()[::-1]] == [18, 26, 8], str(FB))
ok("F_C^+ = 36+83w+59w^2+12w^3", [abs(c) for c in sp.Poly(FC, w).all_coeffs()[::-1]] == [36, 83, 59, 12], str(FC))
ok("F_D^+ = 24+78w+90w^2+42w^3+6w^4", [abs(c) for c in sp.Poly(FD, w).all_coeffs()[::-1]] == [24, 78, 90, 42, 6], str(FD))
ok("|F_B| <= F_B^+, |F_C| <= F_C^+, |F_D| <= F_D^+ on a grid in [0,1]", all(
    abs(float(FB.subs(w, x))) <= float((18 + 26 * w + 8 * w ** 2).subs(w, x)) and
    abs(float(FC.subs(w, x))) <= float((36 + 83 * w + 59 * w ** 2 + 12 * w ** 3).subs(w, x)) and
    abs(float(FD.subs(w, x))) <= float((24 + 78 * w + 90 * w ** 2 + 42 * w ** 3 + 6 * w ** 4).subs(w, x))
    for x in [0.05, 0.2, 0.5, 0.8, 0.95, 1.0]))
# beta_k and the tail sum at w = 1/2
K = 61
S0 = sum(Fr(2) ** (-k) for k in range(K, 400))
S1 = sum(Fr(k) * 2 ** (-k) for k in range(K, 400))
S2 = sum(Fr(k * k) * 2 ** (-k) for k in range(K, 400))
tail = 15 * S2 - Fr(277, 2) * S1 + Fr(1263, 4) * S0
ok("sum_{k>=61} beta_k 2^{-(k-9)} < 2.4e-11", 512 * tail < Fr(24, 10 ** 12), "%.6e" % float(512 * tail))
tail_script = 15 * S2 - Fr(217, 2) * S1 + Fr(579, 4) * S0
ok("script's closed form (217/2, 579/4) is an upper bound of the true tail", tail_script > tail, "script %.6e vs true %.6e" % (float(512 * tail_script), float(512 * tail)))
# [99/100, 1) estimate
eps_ = mp.mpf(1) / 100
E_ = eps_ * (1 + mp.mpf("4.95"))
main = (1 - eps_) ** 6 - 2 * (5 + 4 * eps_) * E_
bracket = 1 - 6 * eps_ * (3 + eps_) * E_ / (1 - eps_) ** 2
ok("eps log(1/eps) = 0.04605 < E = 0.0595, main > 0.34, bracket > 0.98",
   eps_ * mp.log(100) < E_ and main > mp.mpf("0.34") and bracket > mp.mpf("0.98"), "main=%s bracket=%s" % (mp.nstr(main, 8), mp.nstr(bracket, 8)))
# minor check at nodes p_i = -12 + i/4, q_j = j/4 (high precision)
mp.mp.dps = 80
Pn = [mp.mpf(-12) + mp.mpf(i) / 4 for i in range(4)]
Qn = [mp.mpf(j) / 4 for j in range(4)]
A = mp.matrix([[varrho(Pn[i] - Qn[j]) for j in range(4)] for i in range(4)])
d3 = mp.det(A[:3, :3]); d4 = mp.det(A)
ok("3x3 minor ~ 56.4", abs(d3 - mp.mpf("56.41516536")) < mp.mpf("1e-6"), mp.nstr(d3, 12))
ok("4x4 minor in [-5.79e-7, -5.78e-7]", -mp.mpf("5.79e-7") < d4 < -mp.mpf("5.78e-7"), mp.nstr(d4, 12))
ok("varrho(-12) ~ 1.1e5", abs(varrho(-12) - mp.mpf("1.148e5")) < mp.mpf("0.002e5"), mp.nstr(varrho(-12), 12))
# thm:pf3-strict(i) key identities: r' = Q/L''^2 - 2 L''
mp.mp.dps = 30
for p in [-6, -2, 1]:
    L2, L3, L4, L5 = [mp.diff(Lam, p, k) for k in (2, 3, 4, 5)]
    r = L3 / L2
    rp = mp.diff(lambda x: mp.diff(Lam, x, 3) / mp.diff(Lam, x, 2), p)
    ok("r' = Q/L''^2 - 2L'' at p=%s" % p, abs(rp - (Qk(p) / L2 ** 2 - 2 * L2)) < mp.mpf("1e-12") * abs(rp))
# d/ds r(xi(s)) = Q/(-L''^3)+2 <= 2 numerically, with xi(s) defined by Lambda'(xi) = Lambda'(u0) - s (xi > u0 since
# Lambda'' < 0); solve by bisection on [u0, u0 + 12] (Lambda' is decreasing) instead of findroot
mp.mp.dps = 50
for p0 in [-6, -2, 1]:
    Lp0 = mp.diff(Lam, p0)
    for s_ in [mp.mpf("0.3"), 1]:
        f = lambda x: mp.diff(Lam, x) - (Lp0 - s_)
        lo, hi = p0, p0 + 7           # Lambda' decreasing; Lambda'(p0+7) < Lambda'(p0) - 1 for these p0; varrho(p0+12) would underflow
        assert f(lo) > 0 > f(hi), (p0, s_, f(lo), f(hi))
        for _ in range(200):
            mid = (lo + hi) / 2
            if f(mid) > 0:
                lo = mid
            else:
                hi = mid
        xi = (lo + hi) / 2
        rp_xi = mp.diff(Lam, xi, 3) / mp.diff(Lam, xi, 2)
        val = (rp_xi - mp.diff(Lam, p0, 3) / mp.diff(Lam, p0, 2)) / s_
        ok("d/ds r(xi(s)) = Q/(-L''^3)+2 <= 2 (p0=%s,s=%s)" % (p0, s_), val <= 2 + mp.mpf("1e-12"), "%.6f" % val)

# ----------------------------------------------------------------------------
print("=== F. rem:rho-not-PFinf (ch3 L344-346): G(s) = Gamma(s-1/2) zst(s)/sqrt(2 pi) ===")
mp.mp.dps = 40


def zst(s, N=20000):
    tot = mp.mpf(0)
    for n in range(1, N + 1):
        tot += n ** (-s) / Gstar(n)
    return tot


for s in [mp.mpf("3.5"), 5]:
    # substitute w = 1 - e^{-v}:  h(w) = v - 1 + e^{-v},  dw = e^{-v} dv,  v in [0, inf)  (no endpoint singularity at w = 1)
    Gint = mp.quad(lambda v: (v - 1 + mp.e ** (-v)) ** (s - mp.mpf("1.5")) * mp.e ** (-v), [0, 1, 5, 20, mp.inf])
    Grhs = mp.gamma(s - mp.mpf(1) / 2) * zst(s) / mp.sqrt(2 * mp.pi)
    ok("G(s) = int_0^1 h(w)^{s-3/2} dw = Gamma(s-1/2) zst(s)/sqrt(2pi) at s=%s" % s, abs(Gint - Grhs) < mp.mpf("1e-9") * Gint, "diff=%s" % mp.nstr(Gint - Grhs, 3))
# tilted transform of varrho = G(sigma+s) check at sigma=2, s=1.5 (>1-sigma=-1)
sig, s = 2, mp.mpf("1.5")
Gt = mp.quad(lambda p: varrho(p) * mp.e ** (sig * p) * mp.e ** (s * p), [-20, -5, 0, 3, 10])
Grhs2 = mp.gamma(sig + s - mp.mpf(1) / 2) * zst(sig + s) / mp.sqrt(2 * mp.pi)
ok("int varrho e^{(sigma+s)p} = G(sigma+s)", abs(Gt - Grhs2) < mp.mpf("1e-9") * Gt, "diff=%s" % mp.nstr(Gt - Grhs2, 3))
# sigma_0 - r_0 > 1 so Re s_k = Re rho_k - sigma > 1 - sigma
ok("1.032619476318 - 1.01e-7 > 1", mp.mpf("1.032619476318") - mp.mpf("1.01e-7") > 1)

# ----------------------------------------------------------------------------
print("=== G. thm:solenoid (ch2 L1194-1204) constants ===")
x0 = mp.mpf(220268246409291) / (mp.mpf("2.5") * 10 ** 14)
ok("x_0 = 0.881072985637164", mp.nstr(x0, 16) == "0.881072985637164", mp.nstr(x0, 16))
rc = mp.mpf("0.00416716707651") - mp.mpf("0.000370899912")
ok("r_cert = 0.00379626716451", rc == mp.mpf("0.00379626716451"), mp.nstr(rc, 18))
ok("r_cert/sqrt(2pi) > 0.0015144914", rc / mp.sqrt(2 * mp.pi) > mp.mpf("0.0015144914") and mp.mpf("0.00379626716") / mp.sqrt(2 * mp.pi) > mp.mpf("0.0015144914"), mp.nstr(mp.mpf("0.00379626716") / mp.sqrt(2 * mp.pi), 12))
ok("4.5e-4 < r_cert/(2 pi zeta(5/2)) = 4.504e-4", mp.mpf("4.5e-4") < rc / (2 * mp.pi * mp.zeta(mp.mpf("2.5"))) < mp.mpf("4.505e-4"), mp.nstr(rc / (2 * mp.pi * mp.zeta(mp.mpf("2.5"))), 8))
ok("2 pi zeta(5/2) = 8.4288..", abs(2 * mp.pi * mp.zeta(mp.mpf("2.5")) - mp.mpf("8.4288")) < mp.mpf("1e-4"), mp.nstr(2 * mp.pi * mp.zeta(mp.mpf("2.5")), 8))
# B_0 lower bound: (c_S/2) sum_{257<=p<=1e5} p^{-3/2} >= 0.00416716707  with c_S = 0.499
primes = [n for n in range(2, 100001) if sp.isprime(n)]
S = mp.fsum([mp.mpf(p) ** mp.mpf("-1.5") for p in primes if p >= 257])
ok("B_0 bound: 0.499/2 * sum_{257<=p<=1e5} p^{-3/2} >= 0.00416716707", mp.mpf("0.499") / 2 * S >= mp.mpf("0.00416716707"), mp.nstr(mp.mpf("0.499") / 2 * S, 15))
Z = mp.zeta(mp.mpf("1.5"))
ok("K_S = Z^2/0.499 in [13.6763, 13.6765]", mp.mpf("13.6763") < Z ** 2 / mp.mpf("0.499") < mp.mpf("13.6765"), mp.nstr(Z ** 2 / mp.mpf("0.499"), 8))
alphaS = (1 - 1 / mp.mpf(3084) - mp.mpf(256) ** mp.mpf("-1.5") - 2 * Z * 257 ** mp.mpf("-1.5")) / 2
ok("alpha_S/2 >= 0.49908 > 0.499", alphaS >= mp.mpf("0.49908") and alphaS > mp.mpf("0.499"), mp.nstr(alphaS, 8))
ok("zeta(3/2) in [2.6123751719, 2.6123755256]", mp.mpf("2.6123751719") < Z < mp.mpf("2.6123755256"))
ok("70879 integers <= 3e5 that are 251-smooth", sum(1 for n in range(1, 300001) if max(sp.factorint(n), default=0) <= 251) == 70879)

# ----------------------------------------------------------------------------
print("=== H. app_tables.tex: C[n], d_m, E(m), O_m, D_m, v_3, M_m ===")
C = [Fr(1)]
for n in range(1, 13):
    C.append(Fr(n + 1, n + 2) * (C[n - 1] / n - sum(C[k] * C[n - k] / (k + 1) for k in range(1, n))))
ok("C[0..6] = 1, 2/3, 1/12, -2/135, 1/864, 1/2835, -139/777600",
   C[:7] == [Fr(1), Fr(2, 3), Fr(1, 12), Fr(-2, 135), Fr(1, 864), Fr(1, 2835), Fr(-139, 777600)], str(C[:7]))
tab_C2m = [Fr(1), Fr(1, 12), Fr(1, 864), Fr(-139, 777600), Fr(-571, 261273600), Fr(163879, 197522841600)]
tab_C2m1 = [Fr(-2, 135), Fr(1, 2835), Fr(1, 25515), Fr(-281, 151559100), Fr(-5221, 29554024500)]
ok("C[2m] (m=0..5) table", [C[2 * m] for m in range(6)] == tab_C2m, str([C[2 * m] for m in range(6)]))
ok("C[2m-1] (m=2..6) table", [C[2 * m - 1] for m in range(2, 7)] == tab_C2m1, str([C[2 * m - 1] for m in range(2, 7)]))
# Lagrange-Burmann closed form check
for n in range(0, 12):
    val = sp.nsimplify((-1) ** n * sp.series(A ** (sp.Rational(-(n + 1), 2)), uu, 0, n + 1).removeO().coeff(uu, n))
    if sp.Rational(C[n]) != val:
        ok("C[%d] via Lagrange-Burmann" % n, False, "%s vs %s" % (C[n], val))
        break
else:
    ok("C[n] = (-1)^n [u^n] A(u)^{-(n+1)/2} for n = 0..11", True)
    ok("C[2m-1] = -[u^{2m-1}] A(u)^{-m}", all(sp.nsimplify(-sp.series(A ** (-m), uu, 0, 2 * m).removeO().coeff(uu, 2 * m - 1)) == sp.Rational(C[2 * m - 1]) for m in range(1, 7)))
def dfact(n):
    return Fr(1) if n <= 0 else Fr(n) * dfact(n - 2)
dm = [(-1) ** m * dfact(2 * m - 1) * C[2 * m] for m in range(6)]
ok("d_m = (-1)^m (2m-1)!! C[2m] = 1, -1/12, 1/288, 139/51840, -571/2488320, -163879/209018880",
   dm == [Fr(1), Fr(-1, 12), Fr(1, 288), Fr(139, 51840), Fr(-571, 2488320), Fr(-163879, 209018880)], str(dm))
# Stirling series from Bernoulli numbers: g_k
z = sp.symbols('z')
logS = sum(sp.bernoulli(2 * k) / (2 * k * (2 * k - 1)) * z ** (-(2 * k - 1)) for k in range(1, 4))
Sser = sp.series(sp.exp(logS), z, sp.oo, 6).removeO()
g = [sp.nsimplify(Sser.expand().coeff(z, -k)) for k in range(1, 6)]
ok("alpha_k = (2k-1)!! C[2k] equals Stirling coefficients 1/12, 1/288, -139/51840, -571/2488320, 163879/209018880",
   g == [dfact(2 * k - 1) * C[2 * k] for k in range(1, 6)], str(g))
Em = {}
for m in range(2, 8):
    K = sp.nsimplify(sp.series(A ** (-m), uu, 0, 2 * m).removeO().coeff(uu, 2 * m - 1))
    Em[m] = Fr((-1) ** (m + 1)) * Fr(sp.factorial(m - 1)) * Fr(2) ** m * Fr(K)
tabE = [Fr(-8, 135), Fr(-16, 2835), Fr(32, 8505), Fr(17984, 12629925), Fr(-668288, 492567075)]
ok("E(m) = (-1)^{m+1} (m-1)! 2^m [w^{2m-1}] A^{-m} = -8/135, -16/2835, 32/8505, 17984/12629925, -668288/492567075",
   [Em[m] for m in range(2, 7)] == tabE, str([Em[m] for m in range(2, 7)]))
ok("E(m) = (-1)^m (m-1)! 2^m C[2m-1] (thm:triple ii closed form)",
   all(Em[m] == Fr((-1) ** m) * Fr(sp.factorial(m - 1)) * Fr(2) ** m * C[2 * m - 1] for m in range(2, 7)))
ok("E(1) = -1/3 via zst(1/2)", True, "not recomputed (thm:triple ii exception)")
Om = [abs(Em[m].numerator) // 2 ** (m + 1) for m in range(2, 7)]
ok("O_m = |num E(m)|/2^{m+1} = 1,1,1,281,5221 for m=2..6", Om == [1, 1, 1, 281, 5221], str(Om))
ok("O_m are integers", all(abs(Em[m].numerator) % 2 ** (m + 1) == 0 for m in range(2, 7)))
ok("5221 = 23*227", sp.factorint(5221) == {23: 1, 227: 1})
Dm = [Em[m].denominator for m in range(2, 7)]
ok("D_m = 135, 2835, 8505, 12629925, 492567075", Dm == [135, 2835, 8505, 12629925, 492567075], str(Dm))
ok("factorizations", sp.factorint(135) == {3: 3, 5: 1} and sp.factorint(2835) == {3: 4, 5: 1, 7: 1} and sp.factorint(8505) == {3: 5, 5: 1, 7: 1}
   and sp.factorint(12629925) == {3: 8, 5: 2, 7: 1, 11: 1} and sp.factorint(492567075) == {3: 9, 5: 2, 7: 1, 11: 1, 13: 1})
v3 = [sp.multiplicity(3, int(D)) for D in Dm]
ok("v_3(D_m) = 3,4,5,8,9", v3 == [3, 4, 5, 8, 9], str(v3))
ok("492075 = 3^9*5^2, 2944 = 2^7*23, 5103 = 3^6*7, 3444525 = 7*3^9*5^2, 25515 = 3^6*5*7",
   sp.factorint(492075) == {3: 9, 5: 2} and sp.factorint(2944) == {2: 7, 23: 1} and sp.factorint(5103) == {3: 6, 7: 1}
   and sp.factorint(3444525) == {3: 9, 5: 2, 7: 1} and sp.factorint(25515) == {3: 6, 5: 1, 7: 1})
# M_m via I^m[T](e^{-1}) exact (rational), by the tree substitution: E[N^{-m}] = 1/(m-1)! int_0^1 (1-T)(T-log T)^{m-1} dT
def M_exact(m):
    T = sp.symbols('T', positive=True)
    return sp.nsimplify(sp.integrate((1 - T) * (T - sp.log(T)) ** (m - 1), (T, 0, 1)) / sp.factorial(m - 1))
Mvals = [M_exact(m) for m in range(1, 6)]
ok("M_1..M_5 = 1/2, 5/12, 7/18, 1631/4320, 96547/259200",
   Mvals == [sp.Rational(1, 2), sp.Rational(5, 12), sp.Rational(7, 18), sp.Rational(1631, 4320), sp.Rational(96547, 259200)], str(Mvals))

# ----------------------------------------------------------------------------
print("=== I. rem:denPm-status / prop:FC-core / prop:palindromic: E^{(d)}(m), P_m(d), den P_m ===")
dd, w_ = sp.symbols('d w')
def A_d(dval, order):
    # t_d = w^2 A_d, A_d = sum_{k>=2} (1-d^{1-k})/k w^{k-2}
    if dval == sp.oo:
        return sp.series(-2 / w_ ** 2 * (w_ + sp.log(1 - w_)), w_, 0, order).removeO()
    return sum((1 - dval ** (1 - k)) / sp.Integer(k) * w_ ** (k - 2) for k in range(2, order + 2))
def Ed(m, dval):
    order = 2 * m
    Ad = A_d(dval, order)
    K = sp.series(Ad ** (-m), w_, 0, order).removeO().expand().coeff(w_, 2 * m - 1)
    return sp.simplify((-1) ** (m + 1) * sp.factorial(m - 1) * K)
ok("E^{(inf)}(m) = E(m) for m=2..4", all(sp.nsimplify(Ed(m, sp.oo)) == sp.Rational(Em[m]) for m in range(2, 5)), "%s %s" % (Ed(2, sp.oo), Em[2]))
ok("E^{(2)}(m) = (-1)^m 4 for m=2..5", all(sp.simplify(Ed(m, 2)) == (-1) ** m * 4 for m in range(2, 6)), str([Ed(m, 2) for m in range(2, 6)]))
for dval in [2, 3, 5]:
    t2 = dval * sp.log(1 - w_ / dval) - sp.log(1 - w_)
    for m in [2, 3]:
        K = sp.series(sp.expand(t2) ** (-m) * w_ ** (2 * m), w_, 0, 2 * m).removeO().expand().coeff(w_, 2 * m - 1)
        direct = sp.simplify((-1) ** (m + 1) * sp.factorial(m - 1) * K)
        ok("E^{(d=%d)}(%d) from t_d directly equals series formula" % (dval, m), sp.simplify(direct - Ed(m, dval)) == 0, str(direct))
# P_m(d) symbolic in d for m = 2..7 (as far as feasible)
for m in range(2, 8):
    order = 2 * m
    Ad = sum((1 - dd ** (1 - k)) / sp.Integer(k) * w_ ** (k - 2) for k in range(2, order + 2))
    K = sp.series(Ad ** (-m), w_, 0, order).removeO().expand().coeff(w_, order - 1)
    Edm = sp.simplify((-1) ** (m + 1) * sp.factorial(m - 1) * K)
    D_m = Em[m].denominator
    Pm = sp.together(Edm * D_m * dd ** (m - 1) * (dd - 1) ** m / (dd + 1))
    Pm = sp.cancel(Pm)
    num, den = sp.fraction(Pm)
    is_poly = sp.denom(sp.cancel(Pm)).has(w_) is False and sp.Poly(sp.cancel(Pm), dd).degree() == 2 * m - 2 if sp.cancel(Pm).is_polynomial(dd) else False
    deg = sp.Poly(sp.cancel(Pm), dd).degree() if sp.cancel(Pm).is_polynomial(dd) else None
    pal = sp.simplify(sp.cancel(Pm - dd ** (2 * m - 2) * sp.cancel(Pm).subs(dd, 1 / dd))) == 0 if is_poly else False
    denP = sp.ilcm(*[sp.Rational(c).q for c in sp.Poly(sp.cancel(Pm), dd).all_coeffs()]) if is_poly else None
    ok("P_%d(d) is a polynomial of degree %d, palindromic" % (m, 2 * m - 2), is_poly and deg == 2 * m - 2 and pal, "deg=%s" % deg)
    ok("den P_%d = 1 (claimed for m<=7)" % m, denP == 1, "den P_m = %s" % denP)
    print("    P_%d(d) = %s" % (m, sp.factor(sp.cancel(Pm))))
    # spot check at d = 2 against E^{(2)}(m) = (-1)^m 4
    chk = sp.simplify(sp.cancel(Pm).subs(dd, 2) * 3 / (D_m * 2 ** (m - 1)) - (-1) ** m * 4)
    ok("  E^{(2)}(%d) = (d+1)P_m(d)/(D_m d^{m-1}(d-1)^m) at d=2 gives (-1)^m 4" % m, chk == 0)

# ----------------------------------------------------------------------------
print("=== J. tab:dict rows (app_tables L19-26) numeric ===")
mp.mp.dps = 25


def Lap(f, s, pts):
    return mp.quad(lambda x: mp.e ** (-s * x) * f(x), pts)


for s in [mp.mpf("0.7"), 2]:
    rho_even = lambda x: Rm1(x) - R0(x)
    lhs = Lap(rho_even, s, [0, mp.mpf("0.5"), 3, mp.inf])
    rhs = mp.e ** s * s ** (-s - 1) * mp.gamma(s + 1)
    ok("row1 Lap[rho_even](%s) = e^s s^{-s-1} Gamma(1+s) = sqrt(2pi/s) gstar(s)" % s, abs(lhs - rhs) < mp.mpf("1e-16") * rhs and abs(rhs - mp.sqrt(2 * mp.pi / s) * Gstar(s)) < mp.mpf("1e-20"),
       "diff=%s" % mp.nstr(lhs - rhs, 3))
    rho_add = lambda x: R0(x) + Rm1(x)
    lhs = Lap(rho_add, s, [0, mp.mpf("0.5"), 3, mp.inf])
    rhs = mp.sqrt(2 * mp.pi / s) * Gstar(s) * (2 * Q_(1 + s, s) - 1)
    ok("row2 Lap[rho_add](%s) = sqrt(2pi/s) gstar(s)(2Q(1+s,s)-1)" % s, abs(lhs - rhs) < mp.mpf("1e-16") * rhs, "diff=%s" % mp.nstr(lhs - rhs, 3))
    lhs = Lap(Rm1, s, [0, mp.mpf("0.5"), 3, mp.inf])
    rhs = mp.e ** s * s ** (-s - 1) * mp.gammainc(1 + s, a=s, b=mp.inf)
    ok("row4 int_0^inf R_{-1} e^{-sx} = e^s s^{-s-1} Gamma(1+s,s) = sqrt(pi/(2s)) Y(1/s) at s=%s" % s,
       abs(lhs - rhs) < mp.mpf("1e-16") * rhs and abs(rhs - mp.sqrt(mp.pi / (2 * s)) * 2 * Gstar(s) * Q_(1 + s, s)) < mp.mpf("1e-20"), "diff=%s" % mp.nstr(lhs - rhs, 3))
    lhs = Lap(rhoW0, s, [0, mp.mpf("0.5"), 3, mp.inf])
    rhs = mp.e ** s * s ** (-s - 1) * mp.gammainc(1 + s, a=0, b=s)
    ok("row5 int_0^inf rho_{W0} e^{-sx} = e^s s^{-s-1} gamma(1+s,s) at s=%s" % s, abs(lhs - rhs) < mp.mpf("1e-16") * rhs, "diff=%s" % mp.nstr(lhs - rhs, 3))
    # row 7: Mellin[rho_{W0}](s-1/2) = Gamma(s-1/2) zst(s)/sqrt(2pi)
    lhs = mp.quad(lambda t: t ** (s - mp.mpf("1.5")) * rhoW0(t), [0, mp.mpf("0.5"), 3, 20])
    rhs = mp.gamma(s - mp.mpf(1) / 2) * zst(s) / mp.sqrt(2 * mp.pi)
    ok("row7 Mellin[rho_{W0}](s-1/2) = Gamma(s-1/2) zst(s)/sqrt(2pi) at s=%s" % s, abs(lhs - rhs) < mp.mpf("1e-12") * rhs, "diff=%s" % mp.nstr(lhs - rhs, 3))
for s in [mp.mpf("0.5"), mp.mpf("0.9")]:
    ell = lambda x: W0(mp.e ** (x - 1)) / (1 + W0(mp.e ** (x - 1)))
    lhs = mp.quad(lambda x: ell(x) * mp.e ** (-s * x), [-mp.inf, -10, 0, 10, mp.inf])
    rhs = mp.e ** (-s) * s ** (s - 1) * mp.gamma(1 - s)
    ok("row3 int ell e^{-sx} = e^{-s} s^{s-1} Gamma(1-s) at s=%s" % s, abs(lhs - rhs) < mp.mpf("1e-16") * rhs, "diff=%s" % mp.nstr(lhs - rhs, 3))

print("\nSUMMARY: %d failure(s)" % len(FAILS))
for f in FAILS:
    print("  FAILED:", f)
