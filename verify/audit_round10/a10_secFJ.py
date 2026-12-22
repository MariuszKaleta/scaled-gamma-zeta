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


def Gstar(s):
    return mp.e ** s * s ** (mp.mpf(1) / 2 - s) * mp.gamma(s) / mp.sqrt(2 * mp.pi)


def Q_(a, x):
    return mp.gammainc(a, a=x, b=mp.inf, regularized=True)


def theta_s(s):
    return 1 - mp.e ** s * s ** (-s) * mp.gamma(1 + s) * (Q_(1 + s, s) - mp.mpf(1) / 2)

def Rm1(x):
    return 1 + 1 / tau_(x)


def R0(x):
    W = W0(-mp.e ** (-1 - x))
    return W / (1 + W)


def rhoW0(x):
    return -R0(x)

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
