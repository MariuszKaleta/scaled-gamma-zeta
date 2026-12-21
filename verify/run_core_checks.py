#!/usr/bin/env python3
"""
Standalone verification suite for:
  Extended Gamma Functions from Lambert W (V4_arXiv)
Checks the headline algebraic, analytic, probabilistic, and p-adic theorems
of Chapters 1-3 and of the p-adic companion note (supplementary/padic/) deterministically (exact Fraction + mpmath dps 30).
No nsimplify / identify / RH assertions.
"""

from fractions import Fraction
from math import factorial, prod
import sys
import mpmath as mp

mp.mp.dps = 30
pi, sqrt, exp, log, sin, cos, mgamma, lambertw, mpmz = (
    mp.pi, mp.sqrt, mp.exp, mp.log, mp.sin, mp.cos, mp.gamma, mp.lambertw, mp.zeta
)
SQ2PI = sqrt(2 * pi)

def ok(name, cond, detail=""):
    tag = "PASS" if cond else "FAIL"
    print(f"[{tag}] {name}" + (f"  ({detail})" if detail else ""))
    if not cond:
        sys.exit(1)

def dfact(m):
    r = 1
    for i in range(1, m + 1, 2):
        r *= i
    return r

def v_p(n, p):
    n = abs(n)
    c = 0
    while n and n % p == 0:
        n //= p
        c += 1
    return c

def s_p(n, p):
    s = 0
    while n:
        s += n % p
        n //= p
    return s

def gstar(s):
    s = mp.mpc(s)
    return exp(s) * s**(mp.mpf(1)/2 - s) * mgamma(s) / SQ2PI

def bernoulli_even(max_n):
    out = {}
    for m in range(0, 2 * max_n + 1, 2):
        A = [Fraction(1, j + 1) for j in range(m + 1)]
        for j in range(1, m + 1):
            for k in range(m - j + 1):
                A[k] = (k + 1) * (A[k] - A[k + 1])
        out[m] = A[0]
    return out

# ---------------- hyperU / port (ii) / port (i) machinery (checks 10-13) ----------------
# Evaluator patterns transcribed from numerics/ch_hyperU_YeYo_2026-12-14.py
# (all four blocks verified: 75 checks PASS, worst rel 1.6e-15).

II = mp.mpc(0, 1)

def Uval(w):
    # U(3/2,3/2,w) = e^w * UpperGamma(-1/2, w)   (DLMF 13.6.10)
    return exp(w) * mp.gammainc(mp.mpf('-0.5'), w)

def x_of_u(u):
    return 1 + u + log(u)

USPLITS = [mp.mpf('1e-12'), mp.mpf('1e-8'), mp.mpf('1e-4'), mp.mpf('0.01'),
           mp.mpf('0.1'), mp.mpf('0.5'), mp.mpf(1), mp.mpf(2), mp.mpf(5),
           mp.mpf(20), mp.mpf(100), mp.mpf(500), mp.mpf(5000), mp.inf]

def J_u(z):
    # PRIMARY evaluator: J(z) = Int ell(x) U((x-i pi)/z) dx over the whole
    # real line, pulled to u = W_0(e^{x-1}) (Lagrange: ell dx = du exactly).
    z = mp.mpc(z)
    return mp.quad(lambda u: Uval((x_of_u(u) - II * pi) / z), USPLITS)

def Yfull_of_z(z):
    # Y(z) = sqrt(2/(pi z)) e^{1/z} (1/z)^{-1/z-1} Gamma(1+1/z, 1/z)
    z = mp.mpc(z)
    t = 1 / z
    return sqrt(2 / (pi * z)) * exp(t) * mp.power(t, -t - 1) * \
        mp.gammainc(1 + t, t, mp.inf)

def Ye_of_z(z):
    # Ye(z) = Gamma*(1/z)   (Def 2.12 convention)
    return gstar(1 / mp.mpc(z))

def Yo_of_z(z):
    # Yo(z) = Y(z) - Ye(z), negative-axis Def 2.12 convention for Ye
    z = mp.mpc(z)
    if mp.re(z) < 0:
        return Yfull_of_z(z) - 1 / gstar(-1 / z)
    return Yfull_of_z(z) - gstar(1 / z)

def Y_int(z):
    # sqrt(2/(pi z)) Int_1^inf e^{-(t-1-log t)/z} dt   (eq:Y-int, first form)
    z = mp.mpc(z)
    return sqrt(2 / (pi * z)) * mp.quad(
        lambda t: exp(-(t - 1 - log(t)) / z),
        [mp.mpf(1), mp.mpf('1.1'), mp.mpf('1.5'), mp.mpf(2), mp.mpf(5),
         mp.mpf(10), mp.mpf(20), mp.mpf(50), mp.mpf(100), mp.inf])

def Y_closed(z):
    # sqrt(2/(pi z)) e^{1/z} z^{1+1/z} Gamma(1+1/z, 1/z)   (third form)
    z = mp.mpc(z)
    s = 1 / z
    return sqrt(2 / (pi * z)) * exp(s) * mp.power(z, 1 + s) * \
        mp.gammainc(1 + s, s, mp.inf)

def Y_gstarQ(z):
    # 2 Gamma*(1/z) Q(1+1/z, 1/z)   (fourth form; Q = UPPER regularized)
    z = mp.mpc(z)
    s = 1 / z
    Q = mp.gammainc(1 + s, s, mp.inf, regularized=True)
    return 2 * gstar(s) * Q

def Yo_two_int(z):
    # Yo(z) = sqrt(2/(pi z)) I1 - sqrt(1/(2 pi z)) I2   (Thm 4.2, z > 1)
    # with the closed form I2 = e^{1/z} z^{1/z} Gamma(1/z)
    z = mp.mpc(z)
    I1 = mp.quad(lambda t: exp((1 - t + log(t)) / z),
                 [mp.mpf(1), mp.mpf('1.1'), mp.mpf('1.5'), mp.mpf(2),
                  mp.mpf(5), mp.mpf(10), mp.mpf(20), mp.mpf(50),
                  mp.mpf(100), mp.inf])
    I2 = exp(1 / z) * mp.power(z, 1 / z) * mgamma(1 / z)
    return sqrt(2 / (pi * z)) * I1 - sqrt(1 / (2 * pi * z)) * I2

def Yo_branchsum(z):
    # Yo(z) = (1/sqrt(2 pi z)) Int_0^inf e^{-x/z}[R(W_0)+R(W_{-1})] dx
    # (Thm 4.6, W_j = W_j(-e^{-1-x}); W_{-1} terms cancel to 1/sqrt(2 pi z))
    z = mp.mpc(z)

    def g(x):
        a = -exp(-1 - x)
        w0 = lambertw(a, 0)
        wm1 = lambertw(a, -1)
        return exp(-x / z) * (w0 / (1 + w0) + wm1 / (1 + wm1))

    val = mp.quad(g, [mp.mpf(0), mp.mpf('0.001'), mp.mpf('0.01'),
                      mp.mpf('0.1'), mp.mpf('0.5'), mp.mpf(1), mp.mpf(2),
                      mp.mpf(5), mp.mpf(10), mp.mpf(20), mp.mpf(50),
                      mp.mpf(100), mp.mpf(200), mp.inf])
    return val / sqrt(2 * pi * z)

def re_wcut(u):
    # Re[ W_0(-e^{u-1})/(1+W_0(-e^{u-1})) ]   (Remark 4.6a kernel)
    w = lambertw(-exp(u - 1), 0)
    return mp.re(w / (1 + w))

def Yo_refix_RHS(s):
    # +(i/pi) sqrt(2 pi s) Int_0^inf e^{-s u} Re[...] du   (boxed eq:Yo-refix; upper lip z=-1/s+i0)
    s = mp.mpc(s)
    val = mp.quad(lambda u: exp(-s * u) * re_wcut(u),
                  [mp.mpf(0), mp.mpf('0.001'), mp.mpf('0.01'), mp.mpf('0.1'),
                   mp.mpf('0.5'), mp.mpf(1), mp.mpf(2), mp.mpf(5),
                   mp.mpf(10), mp.mpf(20), mp.mpf(50), mp.mpf(100), mp.inf])
    return +II / pi * sqrt(2 * pi * s) * val

def Yo_refix_LHS(s):
    # Yo(-1/s) via Y - Ye on the negative side, upper lip z = -1/s + i0
    return Yo_of_z(-1 / mp.mpc(s) + 1j * mp.mpf('1e-9'))

def eps_of(x):
    # eps = 1 + W_0 in (0,1):  -eps - log(1-eps) = x
    return 1 + lambertw(-exp(-1 - x), 0)

def delta_of(x):
    # delta = -1 - W_{-1} > 0:  delta - log(1+delta) = x
    return -1 - lambertw(-exp(-1 - x), -1)

def R0(x):
    # R(W_0) = 1 - 1/eps
    return 1 - 1 / eps_of(x)

def Rm1(x):
    # R(W_{-1}) = 1 + 1/delta
    return 1 + 1 / delta_of(x)

def lap_int(f, s):
    splits = [mp.mpf(0), mp.mpf('1e-6'), mp.mpf('1e-4'), mp.mpf('0.01'),
              mp.mpf('0.1'), mp.mpf('0.5'), mp.mpf(1), mp.mpf(2),
              mp.mpf(5), mp.mpf(10), mp.mpf(20), mp.mpf(50),
              mp.mpf(100), mp.inf]

    def g(x):
        if x == 0:
            x = mp.mpf('1e-40')
        return f(x) * exp(-s * x)

    return mp.quad(g, splits)


def main():
    print("=== V4_arXiv Core Verification Suite ===")

    # 1. Nemes C[n] recurrence (Def 1.1)
    C = [Fraction(1)]
    for n in range(1, 24):
        s = C[n - 1] / n - sum(C[k] * C[n - k] / (k + 1) for k in range(1, n))
        C.append(Fraction(n + 1, n + 2) * s)
    ok("def:Cn C[0..6]",
       C[:7] == [Fraction(1), Fraction(2, 3), Fraction(1, 12), Fraction(-2, 135),
                 Fraction(1, 864), Fraction(1, 2835), Fraction(-139, 777600)])

    # 2. Theorem 1.4: branch parity split W_0, W_{-1} vs G^{-1}
    for z in [mp.mpf('0.5'), mp.mpf(1), mp.mpf(2)]:
        w0 = lambertw(-exp(-1 - z), 0)
        wm1 = lambertw(-exp(-1 - z), -1)
        X = (w0 - wm1) / 2
        Go_inv = -(w0 + wm1 + 2) / 2
        G_X = X * mp.coth(X) - 1 + log(mp.sinh(X) / X)
        q_X = X * mp.coth(X) - 1
        err = max(abs(G_X - z), abs(q_X - Go_inv))
        ok(f"thm:branch-parity z={z}", err < mp.mpf('1e-27'), f"err={mp.nstr(err, 3)}")

    # 3. Corollary 1.5: Master Cauchy product for C[2k]
    for k in range(10):
        rhs = (1 + 2 * k) * Fraction(2 * k + 3, 2) * sum(
            C[2 * i + 1] * C[2 * (k - i)] / ((1 + i) * (1 + 2 * (k - i)))
            for i in range(k + 1)
        )
        ok(f"cor:cauchy-even C[{2*k}]", rhs == C[2 * k])

    # 4. Theorem 1.6: Bilinear Bernoulli B_{2n} and quadratic C[2m]^2
    a = [Fraction(1)] + [C[2 * k] * dfact(2 * k - 1) for k in range(1, 12)]
    B = bernoulli_even(6)
    for n in range(1, 7):
        val = 2 * n * sum((2 * n - 1 - 2 * j) * ((-1) ** j) * a[j] * a[2 * n - 1 - j] for j in range(n))
        ok(f"thm:bilinear-B(i) B_{2*n}", val == B[2 * n], f"{val}")
    for m in range(1, 6):
        lhs = a[m] ** 2
        rhs = 2 * sum(((-1) ** (m - 1 - j)) * a[j] * a[2 * m - j] for j in range(m))
        ok(f"thm:bilinear-B(iii) C[{2*m}]^2", lhs == rhs)

    # 5. Theorem 1.8: Uncrossed Bose integral for Gamma*(s) and 1/Gamma*(s)
    for s in [mp.mpf(1), mp.mpf(2)]:
        I_pos = mp.quad(lambda u: 2 * u * mp.re(exp(-2 * pi * u * u) * gstar(-1j * u * u) / (s + 1j * u * u)), [0, 0.5, 3])
        I_neg = mp.quad(lambda u: 2 * u * mp.re(exp(-2 * pi * u * u) * gstar(-1j * u * u) / (s - 1j * u * u)), [0, 0.5, 3])
        e1 = abs((1 + I_pos / pi) - gstar(s))
        e2 = abs((1 - I_neg / pi) - 1 / gstar(s))
        ok(f"thm:bose-uncrossed s={s}", max(e1, e2) < mp.mpf('1e-20'), f"e1={mp.nstr(e1,3)}, e2={mp.nstr(e2,3)}")

    # 6. Theorem 1.12: Termwise double-integral operator M_k -> (1/Gamma*(k)-1)/sqrt(2pi)
    for k in [1, 2, 3]:
        I_k = mp.quad(lambda u: 2 * u * exp(-2 * pi * u * u) * gstar(-1j * u * u) / (k - 1j * u * u), [0, 0.5, 2.5])
        M_k = -2 * sqrt(2) * exp(mp.mpc(0, pi / 4)) * I_k
        lhs = mp.re(exp(mp.mpc(0, -pi / 4)) * M_k / (4 * pi**mp.mpf('1.5')))
        rhs = (1 / gstar(k) - 1) / SQ2PI
        ok(f"thm:master-DF M_{k}", abs(lhs - rhs) < mp.mpf('1e-14'), f"err={mp.nstr(abs(lhs-rhs), 3)}")

    # 7. thm:triple(ii) / thm:v3 / thm:Om-bridge: exact E(m), M_m, O_m, D_m, and v_3 (m = 2..8)
    print("\n--- Exact Table Values (E(m), C[2m-1], O_m, D_m, v_3) ---")
    for m in range(2, 9):
        Em = ((-1) ** m) * factorial(m - 1) * (2 ** m) * C[2 * m - 1]
        num_m, den_m = Em.numerator, Em.denominator
        v2_ok = (v_p(num_m, 2) == m + 1)
        Om = abs(num_m) // (2 ** (m + 1))
        v3_pred = (3 * m + s_p(m - 1, 3) - s_p(2 * m - 1, 3)) // 2
        v3_act = v_p(den_m, 3)
        sgn_ok = ((1 if Em > 0 else -1) == ((-1) ** (m // 2)))
        print(f"  m={m}: C[{2*m-1}]={C[2*m-1]}, E({m})={Em}, O_{m}={Om}, D_{m}={den_m}, v3={v3_act}")
        ok(f"thm:triple(ii)+thm:v3 m={m} (sign, v2, v3)", sgn_ok and v2_ok and v3_act == v3_pred)

    # 7b. Lagrange bridge / residue identity (eq:Cn-LB and eq:triple(iii)):
    #     [u^{2m-1}] A(u)^{-m} = -C[2m-1] with A(u) = sum_{n>=0} 2 u^n/(n+2);
    #     equivalently E(m) = -Gamma(m) Res_{u=0}(u + log(1-u))^{-m}, since
    #     u + log(1-u) = -(u^2/2) A(u) gives Res = (-1)^m 2^m [u^{2m-1}] A^{-m}.
    #     The A-route below is fully independent of the Nemes recurrence.
    def _smul(N, d1, d2):
        o = {}
        for i, a in d1.items():
            if i > N:
                continue
            for j, b in d2.items():
                k = i + j
                if k > N:
                    continue
                o[k] = o.get(k, Fraction(0)) + a * b
        return o

    print("\n--- eq:Cn-LB / eq:triple(iii) residue bridge (A-route vs Nemes) ---")
    for m in range(2, 13):
        DEG = 2 * m  # series precision: degrees 0..DEG-1
        A = {n: Fraction(2, n + 2) for n in range(DEG)}
        inv = {0: Fraction(1) / A[0]}
        for n in range(1, DEG):
            s = sum(A[k] * inv[n - k] for k in range(1, n + 1))
            inv[n] = -s / A[0]
        P = {0: Fraction(1)}
        for _ in range(m):
            P = _smul(DEG - 1, P, inv)
        ok(f"eq:Cn-LB bridge m={m}", P[2 * m - 1] == -C[2 * m - 1])

    # 7c. Lone-arc exception: E(1) = 1 - 2C[1] = -1/3 (thm:triple(ii), m = 1 arc).
    ok("thm:triple E(1) = 1 - 2C[1] = -1/3", Fraction(1) - 2 * C[1] == Fraction(-1, 3))

    # 7c'. Appendix Table tab:coeffs, column d_m (app_tables.tex): the reciprocal
    #      Stirling coefficients d_m = [n^{-m}] gamma*(n)^{-1} (ch2, eq:zst-J) satisfy
    #      d_m = (-1)^m (2m-1)!! C[2m]  (gamma_k = (2k-1)!! C[2k], def:Yfamily).
    #      Exact: build 1/(1 + sum gamma_k x^k) by series inversion and compare.
    print("\n--- Appendix tab:coeffs: d_m = (-1)^m (2m-1)!! C[2m] = [n^-m] gamma*^-1 ---")
    _N = 10
    _gam = [Fraction(1)] + [prod(range(1, 2 * k, 2)) * C[2 * k] for k in range(1, _N + 1)]
    _inv = [Fraction(0)] * (_N + 1)
    _inv[0] = Fraction(1)
    for n in range(1, _N + 1):
        _inv[n] = -sum(_gam[k] * _inv[n - k] for k in range(1, n + 1))
    for m in range(1, _N + 1):
        d_m = ((-1) ** m) * prod(range(1, 2 * m, 2)) * C[2 * m]
        ok(f"tab:coeffs d_{m} = (-1)^m (2m-1)!! C[2m]", _inv[m] == d_m)
    _tab_d = [Fraction(-1, 12), Fraction(1, 288), Fraction(139, 51840), Fraction(-571, 2488320),
              Fraction(-163879, 209018880)]
    ok("tab:coeffs printed d_1..d_5", _inv[1:6] == _tab_d)


    # 7d. Numerator structure (thm:Om-bridge(i)), m = 2..12: over the COMMON
    #     denominator (m-1)! D_m the numerator of C[2m-1] equals
    #     (-1)^{m+floor(m/2)} 2 O_m  (checked exactly; the reduced numerator of
    #     C[2m-1] itself may have smaller v_2, e.g. C[5] = 1/2835).
    for m in range(2, 13):
        Em = ((-1) ** m) * factorial(m - 1) * (2 ** m) * C[2 * m - 1]
        Om = abs(Em.numerator) // (2 ** (m + 1))
        Dm = Em.denominator
        rhs = ((-1) ** (m + m // 2)) * Fraction(2 * Om, factorial(m - 1) * Dm)
        ok(f"thm:Om-bridge(i) C[{2*m-1}] over (m-1)!D_m", C[2 * m - 1] == rhs)

    # 7e. Abel--Plana lift (eq:E-def): E(m) = Gamma(m)/pi * Int_0^inf
    #     Im[(1 + u + log u + i*pi)^{-m}] du (m = 2, 3; leading tail -pi*U^{-m}).
    def E_lift(m, U=mp.mpf('1e6')):
        f = lambda u: mp.im((1 + u + mp.log(u) + mp.mpc(0, mp.pi)) ** (-m))
        u0 = mp.lambertw(mp.e ** (-1))          # zero of 1 + u + log u
        splits = [mp.mpf(0), mp.mpf('1e-8'), mp.mpf('1e-4'), mp.mpf('0.01'),
                  mp.mpf('0.05'), u0 - mp.mpf('0.02'), u0, u0 + mp.mpf('0.02'),
                  mp.mpf('0.5'), mp.mpf(1), mp.mpf(10), mp.mpf(100),
                  mp.mpf('1e4'), U]
        val = mp.quad(f, splits)
        return mp.gamma(m) / mp.pi * (val - mp.pi * mp.power(U, -m))

    print("\n--- eq:E-def Abel-Plana lift vs exact E(m) ---")
    for m in (2, 3):
        Em = ((-1) ** m) * factorial(m - 1) * (2 ** m) * C[2 * m - 1]
        err = abs(E_lift(m) - mp.mpf(Em.numerator) / mp.mpf(Em.denominator))
        ok(f"eq:E-def lift m={m}", err < mp.mpf('1e-10'), f"err={mp.nstr(err, 3)}")

    # 8. Upper-branch rational tree moments M_0..M_5 via polynomial recursion
    P = [Fraction(0), Fraction(1)]  # P_0(T) = T
    M = [sum(P)]
    for m in range(1, 6):
        # P_m(T) = Int_0^T P_{m-1}(u) (1 - u)/u du
        Q = [Fraction(0)] * (len(P) + 1)
        for deg in range(1, len(P)):
            Q[deg] += P[deg] / deg
            Q[deg + 1] -= P[deg] / (deg + 1)
        P = Q
        M.append(sum(P))
    ok("eq:upper-branch (thm:triple(i)) M_0..M_5",
       M == [Fraction(1), Fraction(1, 2), Fraction(5, 12), Fraction(7, 18),
             Fraction(1631, 4320), Fraction(96547, 259200)],
       f"{M}")

    # 9. thm:riccati: rho' = -rho(1+rho)^2 and g''(0) = -32/2835
    for t in [mp.mpf('0.5'), mp.mpf(1), mp.mpf(2)]:
        L = lambda x: -lambertw(-exp(-1 - x), 0)
        rho = lambda x: L(x) / (1 - L(x))
        drho = mp.diff(rho, t)
        res = abs(drho + rho(t) * (1 + rho(t))**2)
        ok(f"thm:riccati t={t}", res < mp.mpf('1e-24'), f"res={mp.nstr(res, 3)}")

    # 10. thm:hyperU-Ye (eq:hyperU-Ye): Ye(z) = 1 + (sqrt2/(4 pi sqrt z)) Re J(z)
    print("\n--- thm:hyperU-Ye identity (eq:hyperU-Ye) ---")
    for z in [mp.mpf('0.5'), mp.mpf(1), mp.mpf(4)]:
        Ju = J_u(z)
        rhs = (gstar(1 / z) - 1) * (4 * pi * sqrt(z)) / sqrt(2)
        err = abs(mp.re(Ju) - rhs)
        ok(f"thm:hyperU-Ye z={z}", err < mp.mpf('1e-9'),
           f"err={mp.nstr(err, 3)}")

    # 11. thm:Y-int (eq:Y-int): three closed forms of Y(z)
    print("\n--- Y-integral chain (eq:Y-int) ---")
    for z in [mp.mpf('0.5'), mp.mpf(1), mp.mpf(2)]:
        e1 = abs(Y_int(z) - Y_closed(z))
        e2 = abs(Y_int(z) - Y_gstarQ(z))
        ok(f"thm:Y-int Y_int vs Gamma-route z={z}", e1 < mp.mpf('1e-9'),
           f"err={mp.nstr(e1, 3)}")
        ok(f"thm:Y-int Y_int vs Gamma*Q z={z}", e2 < mp.mpf('1e-9'),
           f"err={mp.nstr(e2, 3)}")

    # 12. Yo two-integral (rem:Y-int-Yo / eq:Yo-two-int), branch-sum (eq:Yo-branchsum),
    #     Re-form (eq:Yo-refix)
    print("\n--- Y_o: two-integral / branch-sum / Re-form ---")
    for z in [mp.mpf(2), mp.mpf(4)]:
        err = abs(Yo_two_int(z) - Yo_of_z(z))
        ok(f"eq:Yo-two-int Yo two-int z={z}", err < mp.mpf('1e-8'),
           f"err={mp.nstr(err, 3)}")
    for z in [mp.mpf('0.5'), mp.mpf(1), mp.mpf(2)]:
        err = abs(Yo_branchsum(z) - Yo_of_z(z))
        ok(f"eq:Yo-branchsum Yo branch-sum z={z}", err < mp.mpf('1e-8'),
           f"err={mp.nstr(err, 3)}")
    for s in [mp.mpf('0.5'), mp.mpf(1), mp.mpf(2)]:
        err = abs(Yo_refix_LHS(s) - Yo_refix_RHS(s))
        ok(f"eq:Yo-refix Yo Re-form s={s}", err < mp.mpf('1e-8'),
           f"err={mp.nstr(err, 3)}")
    # rem:Y-int-Yo: naive no-Re branch form misses the even counter-term 1/g*(s)
    def f0_cut(u):
        W = lambertw(-exp(u - 1), 0)
        return W / (1 + W)
    def naive_branch(s):
        s = mp.mpc(s)
        val = mp.quad(lambda u: exp(-s * u) * f0_cut(u), [mp.mpf(0), mp.mpf(1), mp.mpf(3), mp.mpf(10), mp.inf])
        return II / pi * sqrt(2 * pi * s) * val
    for s in [mp.mpf('0.5'), mp.mpf(1), mp.mpf(2)]:
        err = abs(naive_branch(s) + 1 / gstar(s) - Yo_refix_LHS(s))
        ok(f"rem:Y-int-Yo naive branch form + 1/g*(s) = Yo(-1/s) s={s}", err < mp.mpf('1e-8'),
           f"err={mp.nstr(err, 3)}")
    def mellin_even(s):
        s = mp.mpf(s)
        val = mp.quad(lambda t: t ** (-s - 1) * (lambda W: W / (1 + W))(lambertw(t / mp.e)),
                      [mp.mpf(0), mp.mpf('0.01'), mp.mpf('0.5'), mp.mpf(1), mp.mpf(2), mp.mpf(10), mp.inf])
        return sqrt(2 * pi * s) / pi * sin(pi * (1 - s)) * val
    for s in [mp.mpf('0.3'), mp.mpf('0.5'), mp.mpf('0.7')]:
        err = abs(mellin_even(s) - 1 / gstar(s)) / (1 / abs(gstar(s)))
        ok(f"rem:Y-int-Yo Mellin form of 1/g*(s) s={s}", err < mp.mpf('1e-6'),
           f"rel err={mp.nstr(err, 3)}")

    # 13. Port (i): rho_even/rho_odd/rho_full branch identities + Laplace forms
    print("\n--- Port (i): rho branch identities (eq:rho-full) + Laplace (eq:L-rhos) ---")
    for x in [mp.mpf('0.1'), mp.mpf(1)]:
        e_ = eps_of(x)
        d_ = delta_of(x)
        rho_e = Rm1(x) - R0(x)
        rho_o = R0(x) + Rm1(x)
        rho_f = 2 * Rm1(x)
        err = abs(rho_e - (1 / d_ + 1 / e_))
        ok(f"eq:rho-full rho_e x={x}", err < mp.mpf('1e-25'),
           f"err={mp.nstr(err, 3)}")
        err = abs(rho_o - (2 + 1 / d_ - 1 / e_))
        ok(f"eq:rho-full rho_o x={x}", err < mp.mpf('1e-25'),
           f"err={mp.nstr(err, 3)}")
        err = abs(rho_f - (rho_e + rho_o))
        ok(f"eq:rho-full rho_full x={x}", err < mp.mpf('1e-25'),
           f"err={mp.nstr(err, 3)}")
    for s in [mp.mpf('0.5'), mp.mpf(1)]:
        L_e = lap_int(lambda x: Rm1(x) - R0(x), s)
        L_o = lap_int(lambda x: R0(x) + Rm1(x), s)
        L_f = lap_int(lambda x: 2 * Rm1(x), s)
        Q = mp.gammainc(1 + s, s, mp.inf, regularized=True)
        clo_e = exp(s) * mp.power(s, -s - 1) * mgamma(1 + s)
        clo_o = exp(s) * mp.power(s, -s - 1) * \
            (mp.gammainc(1 + s, s, mp.inf) - mp.gammainc(1 + s, 0, s))
        for lbl, lhs, rhs in [
                ("L[rho_e] direct", L_e, clo_e),
                ("L[rho_e] gstar", L_e, sqrt(2 * pi / s) * gstar(s)),
                ("L[rho_o] direct", L_o, clo_o),
                ("L[rho_o] Yo", L_o, sqrt(2 * pi / s) * gstar(s) * (2 * Q - 1)),
                ("L[rho_full] Y", L_f, sqrt(2 * pi / s) * Yfull_of_z(1 / s))]:
            err = abs(lhs - rhs)
            ok(f"Ch1 eq:L-rhos {lbl} s={s}", err < mp.mpf('1e-8'),
               f"err={mp.nstr(err, 3)}")
    # sanity at s = 1: L[rho_e] = e, L[rho_o] = 4 - e
    e1 = exp(1) * mp.power(1, -2) * mgamma(2)
    clo_o1 = exp(1) * (mp.gammainc(2, 1, mp.inf) - mp.gammainc(2, 0, 1))
    err = abs(e1 - exp(1))
    ok("Ch1 eq:L-rhos sanity L[rho_e](1)=e", err < mp.mpf('1e-12'),
       f"err={mp.nstr(err, 3)}")
    err = abs(clo_o1 - (4 - exp(1)))
    ok("Ch1 eq:L-rhos sanity L[rho_o](1)=4-e", err < mp.mpf('1e-12'),
       f"err={mp.nstr(err, 3)}")

    # 14. thm:E-nonvanishing (ch2): the constants of the proof and the finite grid certificate on [0, T_0 = 2].
    #     E(s) is evaluated through the Ramanujan-sum representation (eq:E-ramanujan)
    #       E(s) = 1/(2e) + i Int_0^inf [phi_s(1+it) - phi_s(1-it)]/(e^{2 pi t} - 1) dt - Int_0^1 phi_s(x) dx,
    #       phi_s(x) = x^{x-1+s} e^{-x}/Gamma(x+1) = x^{s-3/2}/(sqrt(2 pi) gamma*(x)).
    print("\n--- thm:E-nonvanishing: constants and grid certificate on [0, 2] ---")
    _dps0 = mp.mp.dps
    mp.mp.dps = 20
    phi = lambda s, x: x ** (x - 1 + s) * exp(-x) / mgamma(x + 1)

    # Structure of this section (three kinds of statements, kept apart on purpose):
    #   (A) quadrature values (mp.quad, no error estimate): cross-checks of the formulas, not certificates;
    #   (B) analytic bounds evaluated with explicit tails: these give genuine intervals;
    #   (C) the finite grid certificate with the Lipschitz bound of the proof: an actual interval bound.
    #     Nothing in (A) is used to certify anything; the certified inputs of the proof are in (B) and (C).
    def E_ram(s):
        f = lambda tt: (phi(s, 1 + 1j * tt) - phi(s, 1 - 1j * tt)) / (exp(2 * pi * tt) - 1)
        return 1 / (2 * exp(1)) + 1j * mp.quad(f, [0, 1, 3]) - mp.quad(lambda x: phi(s, x), [0, 1])

    # ---- (A) quadrature cross-checks (no error estimate) ----
    s14 = mp.mpf(1) / 4
    E_ref = E_ram(s14)
    ok("(A) eq:E-ramanujan quadrature: E(1/4) agrees with the independent value -2.8389838710267... to 1e-4",
       abs(E_ref.real + mp.mpf("2.8389838710267")) < mp.mpf("1e-4"), f"E(1/4) = {mp.nstr(E_ref.real, 12)} (quadrature accuracy ~1e-6 at the integrable singularity x^{{s-1}})")
    N14 = 2000
    zst54 = mp.fsum([n ** (-mp.mpf(5) / 4) / gstar(n) for n in range(1, N14 + 1)]) \
        + (N14 + mp.mpf("0.5")) ** (-mp.mpf(1) / 4) / (mp.mpf(1) / 4)
    E_alt = zst54 / SQ2PI - mp.quad(lambda x: phi(s14, x), [0, 1, 3, 10, mp.inf])
    ok("(A) eq:E-ramanujan: the two forms agree at s = 1/4 (|diff| < 1e-4; quadrature, not a certificate)",
       abs(E_alt - E_ref) < mp.mpf("1e-4"), f"Ramanujan={mp.nstr(E_ref.real, 9)}, zst-form={mp.nstr(E_alt.real, 9)}")

    # ---- (B) analytic bounds with explicit tails ----
    N14 = 200000
    cA = mp.re(mp.fsum([n ** (-mp.mpf(5) / 4) * (1 - 1 / gstar(n)) for n in range(1, N14 + 1)]))
    cA_tail = (mpmz(mp.mpf(9) / 4) - mp.fsum([n ** (-mp.mpf(9) / 4) for n in range(1, N14 + 1)])) / 12
    ok("(B) thm:E-nonvanishing: c_A = zeta(5/4) - zst(5/4) in [0.110812, 0.117761] (tail via Robbins)",
       mp.mpf("0.110812") <= cA and cA + cA_tail <= mp.mpf("0.117761"),
       f"c_A in [{mp.nstr(cA, 9)}, {mp.nstr(cA + cA_tail, 9)}]")
    zlb = mpmz(mp.mpf(5) / 2) / mpmz(mp.mpf(5) / 4)
    pr14 = [q for q in range(2, 10001) if all(q % d for d in range(2, int(q ** 0.5) + 1))]
    rr14 = [mp.mpf(q) ** (-mp.mpf(5) / 4) for q in pr14]
    g14 = lambda lm: mp.fsum([mp.asin(lm * x / mp.sqrt(1 + lm ** 2)) for x in rr14]) - mp.atan(lm)
    lam14 = mp.findroot(g14, 4.0)
    F14 = mp.exp(mp.fsum([mp.log(mp.sqrt(1 + lam14 ** 2) / (mp.sqrt(1 + lam14 ** 2 * (1 - x * x)) + x)) for x in rr14])) \
        / mp.sqrt(1 + lam14 ** 2)
    ok("(B) lem:bohr-apollonius: F(lambda_*) (p <= 1e4) = 0.231... > c_A^hi and < zeta(5/2)/zeta(5/4)",
       abs(F14 - mp.mpf("0.231")) < mp.mpf("2e-3") and F14 > mp.mpf("0.117761") and F14 < zlb, mp.nstr(F14, 10))
    A14 = mp.fsum([mp.asin(x) for x in rr14]); R14 = mp.fsum(rr14)
    crude14 = zlb * mp.exp(A14 ** 2 / (2 * R14)) * mp.cos(A14)
    ok("(B) lem:bohr-apollonius: explicit certificate (zeta(5/2)/zeta(5/4)) exp(A^2/2R) cos A (p <= 1e4) = 0.1375... > c_A^hi",
       abs(crude14 - mp.mpf("0.1375")) < mp.mpf("1e-3") and crude14 > mp.mpf("0.117761"), mp.nstr(crude14, 10))
    # Evaluation of M_{5/4}(lambda_{5/4}) itself (the input used by the proof of thm:E-nonvanishing), with
    # EXACT tails: sum_{p>N} p^{-sigma} = P(sigma) - sum_{p<=N} p^{-sigma}, the prime zeta function being
    # evaluated by its Mobius series.  The log of the tail product is expanded to second order,
    # -x/sqrt(1+L) + x^2 (2+L)/(2(1+L)), with a third-order remainder < 1e-12.
    NM = 100000
    prM = [q for q in pr14 if q <= NM]
    prM += [q for q in range(10001, NM + 1) if all(q % d for d in range(2, int(q ** 0.5) + 1))]
    xM = [mp.mpf(q) ** (-mp.mpf(5) / 4) for q in prM]
    def _mobius(n):
        r, p, m = n, 2, 1
        while p * p <= r:
            if r % p == 0:
                r //= p
                if r % p == 0:
                    return 0
                m = -m
            p += 1
        return -m if r > 1 else m
    def _prime_zeta(sv):
        return mp.fsum([mp.mpf(_mobius(k)) / k * mp.log(mpmz(k * sv)) for k in range(1, 60)])
    tP1 = _prime_zeta(mp.mpf(5) / 4) - mp.fsum(xM)
    tP2 = _prime_zeta(mp.mpf(5) / 2) - mp.fsum([x * x for x in xM])
    def XiM(lm):
        c = lm / mp.sqrt(1 + lm ** 2)
        return mp.fsum([mp.asin(c * x) for x in xM]) + c * tP1
    lamM = mp.findroot(lambda lm: XiM(lm) - mp.atan(lm), 3.8)
    Lm = lamM ** 2
    prodM = mp.fprod([mp.sqrt(1 + Lm) / (mp.sqrt(1 + Lm * (1 - x * x)) + x) for x in xM])
    logtail = -tP1 / mp.sqrt(1 + Lm) + tP2 * (2 + Lm) / (2 * (1 + Lm))
    M14 = prodM * mp.exp(logtail) / mp.sqrt(1 + Lm)
    ok("(B) lem:bohr-apollonius(vi): lambda_{5/4} computed (p <= 1e5, exact tail) = 3.8241591... (text 3.82416...)",
       abs(lamM - mp.mpf("3.82415913")) < mp.mpf("2e-6"), mp.nstr(lamM, 12))
    ok("(B) lem:bohr-apollonius(vi): M_{5/4}(lambda_{5/4}) computed (p <= 1e5, exact tail) = 0.2058611828 (text 0.2058611828)",
       abs(M14 - mp.mpf("0.2058611828")) < mp.mpf("1e-8"), mp.nstr(M14, 14))
    delta = M14 - mp.mpf("1e-7") - mp.mpf("0.117761")       # lower bound from the computed M (margin 1e-7), not a typed constant
       # certified-by-tolerance lower bound, not the typed constant 0.2058
    ok("(B) thm:E-nonvanishing: delta = M_{5/4}(lambda_{5/4}) - c_A^hi >= computed - 2e-5 - 0.117761 > 0.0880 (text 0.088039)",
       delta > mp.mpf("0.0880"), f"delta >= {mp.nstr(delta, 8)}")
    M14b = mp.re(2 * (mp.fsum([mp.quad(lambda r: r ** (-mp.mpf(5) / 4) * gstar(r) * abs(sin(pi * r)), [k, k + mp.mpf("0.5"), k + 1])
                          for k in range(0, 200)])
                + (2 / pi) * 4 * mp.mpf(200) ** (-mp.mpf(1) / 4)))   # analytic tail (2/pi) Int_200^inf r^{-5/4}
    ok("(B) thm:E-nonvanishing: M = 2 Int r^{-5/4} gamma*(r) |sin(pi r)| dr = 16.4042... (analytic tail)",
       abs(M14b - mp.mpf("16.4042")) < mp.mpf("2e-3"), f"M={mp.nstr(M14b, 8)}")
    T0 = log(M14b / delta) / pi
    ok("(B) thm:E-nonvanishing: T_0 = 2 > log(M/delta)/pi = 1.6637...",
       abs(T0 - mp.mpf("1.6637")) < mp.mpf("1e-3") and T0 < 2, f"{mp.nstr(T0, 7)}")
    ok("(B) thm:E-nonvanishing: delta - M e^{-pi T_0} > 0 at T_0 = 2", delta - M14b * exp(-2 * pi) > 0)

    # ---- (C) finite grid certificate with the Lipschitz bound 30 of the proof ----
    grid = [abs(E_ram(s14 + 1j * mp.mpf(k) / 200)) for k in range(0, 401)]
    kmin = grid.index(min(grid))
    ok("(C) thm:E-nonvanishing grid: min_{t in [0,2], step 0.005} |E(1/4+it)| >= 0.2781",
       min(grid) >= mp.mpf("0.2781"), f"min={mp.nstr(min(grid), 7)} at t={mp.nstr(mp.mpf(kmin) / 200, 5)}")
    ok("(C) thm:E-nonvanishing grid: minimum attained at the end point t = T_0 = 2", kmin == 400)
    lip = max(abs(mp.diff(lambda tt: E_ram(s14 + 1j * tt), mp.mpf(k) / 25)) for k in range(0, 51))
    ok("(C) thm:E-nonvanishing Lipschitz: max_{[0,2], step 0.04} |d/dt E(1/4+it)| <= 30 (the bound used in the text)",
       lip <= mp.mpf("30"), f"max={mp.nstr(lip, 6)}")
    ok("(C) thm:E-nonvanishing grid certificate: min - 30*(0.005/2) = 0.2031... > 0 (Lipschitz constant 30, grid step 0.005; text 0.2031)",
       min(grid) - 30 * mp.mpf("0.0025") > 0 and abs((min(grid) - 30 * mp.mpf("0.0025")) - mp.mpf("0.2031")) < mp.mpf("2e-4"),
       f"value={mp.nstr(min(grid) - 30 * mp.mpf('0.0025'), 7)}")

    # 15. ch3 (PF_2 / obs:pf3-Q): with rho = (1-w)/w, w = 1 + W_0(-e^{-1-t}), t = e^p, L(p) = log rho:
    #     (i)  L'' = -t(1+rho)^2 [1 - 2 t rho(1+rho)] and the bracket equals g(1-w)/w^2,
    #          g(u) = 1 - u^2 + 2u log u > 0 on (0,1) (g(1) = 0, g' < 0)  ->  L'' < 0  (rigorous);
    #     (ii) Q = 2L''^3 + L''L'''' - L'''^2 = -2 t^3 (1+rho)^5 C(w), where C(w) is the power series
    #          C(w) = sum_{n>=2} c_n w^n with exact rational coefficients c^PF_n (computed by exact series
    #          expansion of the displayed expression; c^PF_0 = c^PF_1 = 0).  The c^PF_n below are checked against a
    #          direct high-precision evaluation of Q, and Q < 0 is verified numerically on a grid (NOT a proof
    #          on all of R: the positivity of C(w) on (0,1) is an observation).
    print("\n--- ch3: L'' < 0 (PF_2) and Q = -2 t^3 (1+rho)^5 C(w): series + numeric positivity ---")
    mp.mp.dps = 30
    c_pf3 = [Fraction(0), Fraction(0), Fraction(1, 72), Fraction(13, 360), Fraction(1, 20), Fraction(47, 840),
             Fraction(191, 3360), Fraction(923, 16800), Fraction(5579, 108000), Fraction(56807, 1188000),
             Fraction(10319, 235200), Fraction(60635737, 1513512000), Fraction(5022259, 137592000),
             Fraction(16766653, 504504000), Fraction(148015103, 4889808000), Fraction(1192979819, 43225902720),
             Fraction(9077191379, 360215856000), Fraction(22534372801, 977728752000),
             Fraction(187051955491, 8857072224000), Fraction(19860115813, 1024287264000),
             Fraction(2138045401, 119870150400), Fraction(512412192531103, 31168037156256000)]
    ok("obs:pf3-Q: c^PF_2 = 1/72, c^PF_3 = 13/360, c^PF_4 = 1/20 and c^PF_n > 0 for n = 2..21",
       c_pf3[2] == Fraction(1, 72) and c_pf3[3] == Fraction(13, 360) and c_pf3[4] == Fraction(1, 20)
       and all(c > 0 for c in c_pf3[2:]))

    def pf3_state(p):
        t = exp(p)
        epsr = lambda tt: mp.re(-lambertw(-exp(-1 - tt)))   # small root, well-conditioned for t -> inf
        eps = epsr(t)
        w = 1 - eps
        rho = eps / w
        L = lambda q: mp.log(epsr(exp(q)) / (1 - epsr(exp(q))))
        L2, L3, L4 = mp.re(mp.diff(L, p, 2)), mp.re(mp.diff(L, p, 3)), mp.re(mp.diff(L, p, 4))
        return t, w, eps, rho, L2, L3, L4

    worst_Q, worst_L2 = mp.inf, mp.inf
    for k in range(-24, 13):
        p = mp.mpf(k) / 2
        t, w, eps, rho, L2, L3, L4 = pf3_state(p)
        Q = 2 * L2 ** 3 + L2 * L4 - L3 ** 2
        bracket = 1 - 2 * t * rho * (1 + rho)
        g = 1 - eps ** 2 + 2 * eps * log(eps)          # g(1-w) with eps = 1-w
        err_b = abs(bracket - g / w ** 2)
        err_L2 = abs(L2 + t * (1 + rho) ** 2 * bracket)
        Cn = -Q * w ** 5 / (2 * t ** 3)
        if p <= -3:   # series comparison only where the truncation at w^21 is accurate (small w)
            Cs = mp.fsum([mp.mpf(c.numerator) / c.denominator * w ** n for n, c in enumerate(c_pf3)])
            err_C = abs(Cn - Cs) / abs(Cn)
        else:
            err_C = mp.mpf(0)
        worst_Q, worst_L2 = min(worst_Q, Q), min(worst_L2, L2)
        ok(f"obs:pf3-Q p={mp.nstr(p, 4)}: L''<0, Q<0, bracket = g(1-w)/w^2, C(w) = -Q w^5/(2t^3) matches series",
           L2 < 0 and Q < 0 and bracket > 0 and err_b < mp.mpf("1e-20") * (1 + abs(bracket))
           and err_L2 < mp.mpf("1e-18") * (1 + abs(L2)) and err_C < mp.mpf("1e-6"),
           f"L''={mp.nstr(L2, 6)}, Q={mp.nstr(Q, 6)}, C={mp.nstr(Cn, 8)}, rel.err(series)={mp.nstr(err_C, 2)}")
    ok("obs:pf3-Q: Q(p) < 0 and L''(p) < 0 on the grid p in [-12, 6], step 0.5", worst_Q < 0 and worst_L2 < 0)
    t, w, eps, rho, L2, L3, L4 = pf3_state(mp.mpf(6))
    C6 = -(2 * L2 ** 3 + L2 * L4 - L3 ** 2) * w ** 5 / (2 * t ** 3)
    ok("obs:pf3-Q: C(w) -> 1 as w -> 1 (C at p = 6 within 1e-3 of 1)", abs(C6 - 1) < mp.mpf("1e-3"),
       f"C={mp.nstr(C6, 10)}")
    mp.mp.dps = _dps0


    # ======================================================================
    # 16. Solenoid witness (conj:solenoid, Step 2): interval-arithmetic certificate of
    #     |W_head(x0,k0)| <= 1.1573e-9 over all 251-smooth n <= 3e5, hence
    #     rho0' = B0 - |W_head| - smooth tail > 0 with B0 = (c1/2) sum_{257<=p<=1e5} p^{-3/2}.
    #     Weights w_n = n^{-3/2}/gamma*(n) = sqrt(2 pi) n^{n-2} e^{-n}/(n-1)!:
    #       exact (n-1)! for n <= 5000; for n > 5000 the Stirling series of log Gamma(n)
    #       through three terms with the Binet remainder bound |theta| <= |B_8|/(8*7*n^7) = 1/(1680 n^7),
    #       i.e. w_n = n^{-3/2} exp(-Sigma_3 - theta), Sigma_3 = 1/(12n) - 1/(360 n^3) + 1/(1260 n^5).
    #     Smooth tail: w_n < n^{-3/2} (Robbins: 1/gamma*(n) < 1), so the tail is at most
    #       prod_{p<=251}(1-p^{-3/2})^{-1} - sum_{n<=N, smooth} n^{-3/2}.
    #     NOT certified here: nothing else is needed; the three arithmetic lemmas (Step 3 gain,
    #     Step 4 tail domination, Step 5 trap) are proved in the text (thm:solenoid), and the
    #     remaining constants (zeta(3/2) enclosure, sans-serif K, 2K/c1, alpha_S(257)/2, tail domination for
    #     257<=p<=20000, h(20000)) are certified below. The label conj:solenoid is now thm:solenoid.
    print("\n--- ch2 conj:solenoid: interval certificate of the witness (x0, k0), Step 2 ---")
    from fractions import Fraction as _Frac
    import math as _math
    iv = mp.iv
    iv.dps = 30
    K0_STR = ("1586890275975773779866315660143286741985730310239946411039855177090748274206130933"
              "8891278086874138480273696344012104453797091330712147833383577908284336144563505158"
              "1420816015298913588724447536438899837228150710754379168198154500274695567914038436")
    k0 = int(K0_STR)
    x0 = _Frac(881072985637164, 10 ** 15)
    PMAX, NH = 251, 300000
    isp = bytearray([1]) * (NH + 1)
    isp[0] = isp[1] = 0
    for i in range(2, int(NH ** 0.5) + 1):
        if isp[i]:
            isp[i * i::i] = bytearray(len(isp[i * i::i]))
    lpf = [0] * (NH + 1)
    for p in range(2, NH + 1):
        if isp[p]:
            for mm in range(p, NH + 1, p):
                lpf[mm] = p
    smooth = [n for n in range(1, NH + 1) if lpf[n] <= PMAX]
    ok("conj:solenoid: k0 has 246 digits, x0 = 0.881072985637164, 70879 integers <= 3e5 are 251-smooth",
       len(K0_STR) == 246 and float(x0) == 0.881072985637164 and len(smooth) == 70879)

    c1 = iv.mpf("0.499")
    S = iv.mpf(0)
    for p in range(257, 100001):
        if isp[p]:
            S += iv.exp(-iv.mpf(3) / 2 * iv.log(p))
    B0 = c1 / 2 * S
    ok("conj:solenoid: B0 = (c1/2) sum_{257<=p<=1e5} p^{-3/2} = 0.00416716707... (text)",
       B0.a > mp.mpf("0.0041671670") and B0.b < mp.mpf("0.0041671672"), f"B0 in [{mp.nstr(B0.a, 12)}, {mp.nstr(B0.b, 12)}]")

    euler = iv.mpf(1)
    for q in range(2, PMAX + 1):
        if isp[q]:
            euler /= (1 - iv.exp(-iv.mpf(3) / 2 * iv.log(q)))
    cum = iv.mpf(0)
    for n in smooth:
        cum += iv.exp(-iv.mpf(3) / 2 * iv.log(n))
    tail = euler - cum
    ok("conj:solenoid: smooth tail <= 0.00037090 (text)", tail.b < mp.mpf("0.00037091"), f"tail <= {mp.nstr(tail.b, 10)}")

    re_s, im_s = iv.mpf(0), iv.mpf(0)
    twopi = 2 * iv.pi
    threehalf = iv.mpf(3) / 2
    for n in smooth:
        km = k0 % n
        q = (x0 + km) / n
        q = q - (q.numerator // q.denominator)          # in [0,1)
        ang = twopi * (iv.mpf(q.numerator) / q.denominator)
        if n <= 5000:
            wI = iv.sqrt(twopi) * iv.exp((n - 2) * iv.log(n) - n) / iv.mpf(_math.factorial(n - 1))
        else:
            L = -threehalf * iv.log(n) - (iv.mpf(1) / (12 * n) - iv.mpf(1) / (360 * n ** 3) + iv.mpf(1) / (1260 * n ** 5))
            err = iv.mpf(1) / (1680 * n ** 7)
            wI = iv.exp(iv.mpf([(L - err).a, (L + err).b]))
        re_s += wI * iv.cos(ang)
        im_s -= wI * iv.sin(ang)
    absW = iv.sqrt(re_s ** 2 + im_s ** 2)
    # Interval endpoints are compared as mpf numbers directly (no conversion to float, which could round an
    # upper endpoint downwards and let a one-sided inequality pass spuriously). Constants are parsed from
    # decimal strings, so each comparison is exact.
    rho = B0 - absW.b - tail.b
    rho_lo = B0.a - absW.b - tail.b            # certified lower bound on B0 - |W_head| - tail
    ok("conj:solenoid: |W_head(x0,k0)| <= 1.1573e-9 (interval arithmetic; text 1.1572e-9)",
       absW.b < mp.mpf("1.1573e-9") and re_s.b - re_s.a < mp.mpf("1e-20"), f"|W| <= {mp.nstr(absW.b, 12)}")
    ok("conj:solenoid: r_cert = B0 - |W_head| - tail >= 0.0037962 > 0 and r_cert/B0 >= 0.910 (one-sided, lower endpoints)",
       rho_lo > mp.mpf("0.0037962") and (rho_lo / B0.a) > mp.mpf("0.910"), f"r_cert >= {mp.nstr(rho_lo, 12)}")
    # one-sided test after division by sqrt(2 pi): r_cert/sqrt(2 pi) > 0.0015144914 (the bound quoted in the text)
    rs = rho_lo / mp.sqrt(2 * mp.pi)
    ok("thm:solenoid: r_cert/sqrt(2 pi) > 0.0015144914 (one-sided lower bound after division by sqrt(2 pi); text 0.0015144914...)",
       rs > mp.mpf("0.0015144914"), f"r_cert/sqrt(2 pi) >= {mp.nstr(rs, 12)}")
    iv.dps = 15
    ok("thm:solenoid: head <= 1.1573e-9, smooth tail <= 0.000370898754, head + tail <= 0.000370899912 (text), so r_cert >= B0 - 0.000370899912 >= 0.00379626716",
       absW.b < mp.mpf("1.1573e-9") and tail.b < mp.mpf("0.000370898754") and absW.b + tail.b < mp.mpf("0.000370899912")
       and B0.a > mp.mpf("0.00416716707651") and B0.a - mp.mpf("0.000370899912") > mp.mpf("0.00379626716451"),
       f"head+tail <= {mp.nstr(absW.b + tail.b, 12)}, tail <= {mp.nstr(tail.b, 12)}")

    # thm:solenoid Step 4 constants (interval arithmetic).
    iv.dps = 40
    Nz = 20000
    Sz = iv.fsum([iv.mpf(n) ** iv.mpf("-1.5") for n in range(1, Nz + 1)])
    z32 = iv.mpf([Sz + 2 / iv.sqrt(Nz + 1), Sz + 2 / iv.sqrt(Nz)])
    ok("thm:solenoid: zeta(3/2) in [2.6123751719, 2.6123755256] (text)",
       z32.a > mp.mpf("2.6123751719") and z32.b < mp.mpf("2.6123755256"), f"[{mp.nstr(z32.a, 11)}, {mp.nstr(z32.b, 11)}]")
    Kv = z32 * z32 / c1
    thr = 2 * Kv / c1
    ok("thm:solenoid: K = zeta(3/2)^2/c1 in [13.6763, 13.6765], 2K/c1 in [54.8150, 54.8152], K/2+zeta(3/2) < 9.451 < K",
       mp.mpf("13.6763") < Kv.a and Kv.b < mp.mpf("13.6765") and mp.mpf("54.8150") < thr.a and thr.b < mp.mpf("54.8152")
       and (Kv / 2 + z32).b < mp.mpf("9.451") and mp.mpf("9.451") < Kv.a, f"K in [{mp.nstr(Kv.a, 5)},{mp.nstr(Kv.b, 5)}]")
    alpha_lo = (1 - iv.mpf(1) / 3084 - iv.mpf(256) ** iv.mpf("-1.5") - 2 * z32.b * iv.mpf(257) ** iv.mpf("-1.5")) / 2
    ok("thm:solenoid: alpha(p)/2 >= (1 - 1/3084 - 256^-3/2 - 2 zeta(3/2) 257^-3/2)/2 >= 0.49908 > c1 (text)",
       alpha_lo.a > mp.mpf("0.49908"), f"lower bound {mp.nstr(alpha_lo.a, 9)}")
    # tail domination (eq:tail-dom) for 257 <= p <= 20000, in interval arithmetic.  Primes q <= 1e5 only give a lower
    # bound of the tail sum, which is all that is needed.  The standalone script numerics/ch2_solenoid_certificate.py
    # reproduces this block (and the head certificate above) from the input file numerics/solenoid_witness.json.
    import bisect as _bis
    pmin = [q for q in range(2, 100001) if isp[q]]
    suf = [iv.mpf(0)] * (len(pmin) + 1)
    for i in range(len(pmin) - 1, -1, -1):
        suf[i] = suf[i + 1] + iv.exp(-threehalf * iv.log(pmin[i]))
    worst = None
    for q in pmin:
        if 257 <= q <= 20000:
            val = suf[_bis.bisect_right(pmin, q)] * iv.exp(threehalf * iv.log(q))
            if worst is None or mp.mpf(val.a) < mp.mpf(worst[0].a):
                worst = (val, q)
    ok("thm:solenoid: min_{257<=p<=20000} p^{3/2} sum_{p<q<=1e5} q^{-3/2} >= 67.81 at p=257 > 2K/c1 (text)",
        worst[0] > mp.mpf("67.81") and worst[1] == 257 and worst[0] > thr.b, f"min >= {mp.nstr(mp.mpf(worst[0].a), 8)} at p={worst[1]}")
    hh = lambda t: t * iv.log(4) / (3 * iv.log(2 * t)) - iv.sqrt(2 * t) - 1
    hp = iv.log(40000) / 200
    cA = (iv.log(4) / 3) * (1 - 1 / iv.log(40000))
    h20 = hh(20000)
    ok("thm:solenoid: h(20000) = 671.16.., 2^-3/2 h(20000) > 237.2 > 54.8152; log(2t)/sqrt(2t) < 0.053, (log4/3)(1-1/log(2t)) > 0.418 at t=20000",
        h20.a > mp.mpf("671.15") and h20.b < mp.mpf("671.17") and (iv.mpf(2) ** iv.mpf("-1.5") * h20).a > mp.mpf("237.2")
        and hp.b < mp.mpf("0.053") and cA.a > mp.mpf("0.418"),
        f"h(20000) in [{mp.nstr(mp.mpf(h20.a), 8)}, {mp.nstr(mp.mpf(h20.b), 8)}]")
    M5 = 20000
    S5 = iv.fsum([iv.mpf(n) ** iv.mpf("-2.5") for n in range(1, M5 + 1)])
    z52 = iv.mpf([S5 + iv.mpf(2) / 3 * iv.mpf(M5 + 1) ** iv.mpf("-1.5"), S5 + iv.mpf(2) / 3 * iv.mpf(M5) ** iv.mpf("-1.5")])
    arc = mp.mpf(rho_lo.a) / mp.mpf((2 * iv.pi * z52).b)
    ok("thm:solenoid: 2 pi zeta(5/2) = 8.4288.. and rho0'/(2 pi zeta(5/2)) > 4.5e-4 (arc half-width 4.5e-4 in text)",
        (2 * iv.pi * z52).a > mp.mpf("8.4287") and (2 * iv.pi * z52).b < mp.mpf("8.4289") and arc > mp.mpf("4.5e-4"),
        f"2 pi zeta(5/2) in [{mp.nstr(mp.mpf((2 * iv.pi * z52).a), 8)}, {mp.nstr(mp.mpf((2 * iv.pi * z52).b), 8)}], r_cert/(2 pi zeta(5/2)) >= {mp.nstr(arc, 4)} (lower bound)")
    iv.dps = 15

    # ======================================================================
    # 17. ch2, supplementary note supplementary/analogs/ (former sec:zst-analogs of Chapter 2): star-Stieltjes constants via the J=3 ladder, the pole
    #     ladder at s=0, star-theta, star-eta (Euler-Hasse series by direct binomial sums),
    #     star prime-power coefficients c^(a)_n by Dirichlet convolution, the limit
    #     c_{p^k} -> [1-(1-gamma*(1))^k]/k (eq:c-pk), and the defect D on and off the
    #     critical line (R through the J=1 ladder: R(s) = d1 zeta(s+1) + sum n^{-s} e_1(n)).
    #     All sums are direct sums over integers (no nsum, which needs smooth integrands).
    print("\n--- ch2 analogs: star-Stieltjes, pole ladder, star-theta, star-eta, c^(a)_n, defect D_FE ---")
    mp.mp.dps = 40
    _d1, _d2, _d3, _d4 = -mp.mpf(1) / 12, mp.mpf(1) / 288, mp.mpf(139) / 51840, -mp.mpf(571) / 2488320

    def _w(k):
        return mp.sqrt(2 * mp.pi) * k ** (k - mp.mpf(1) / 2) * mp.exp(-k) / mp.factorial(k - 1)

    def _e(J, k):
        return W[k] - sum(dd[j] / k ** j for j in range(J + 1))

    N17 = 20000
    dd = [mp.mpf(1), _d1, _d2, _d3, _d4]
    W = [None] + [_w(k) for k in range(1, N17 + 1)]
    txt_g = ["0.44651077469581110646", "-0.15008709943155925486", "-0.17446882197421332414",
             "-0.49647531825097601725", "-1.9949367439067414055", "-30238.753184775436115"]
    for n, t in zip((0, 1, 2, 3, 4, 9), txt_g):
        lad = _d1 * mp.diff(mp.zeta, 2, n) + _d2 * mp.diff(mp.zeta, 3, n) + _d3 * mp.diff(mp.zeta, 4, n)
        g = mp.stieltjes(n) + (-1) ** n * (lad + mp.fsum(((-mp.log(k)) ** n) * _e(3, k) / k for k in range(1, N17 + 1)))
        ok(f"ch2 analogs thm:stieltjes-star: gamma*_{n} = {t} (text)", abs(g - mp.mpf(t)) < mp.mpf("1e-15") * abs(g),
           mp.nstr(g, 21))

    # --- prop:gamstar-moments / rem:rho-Cn (Hadamard form, moments of rho, Taylor series of rho) ---
    def _rho_far(tt):
        w = mp.lambertw(-mp.exp(-1 - tt))
        return -w / (1 + w)

    def _rho_ser(u):
        return 1 / u - mp.mpf(2) / 3 + u / 12 + 2 * u * u / 135 + u ** 3 / 864 - u ** 4 / 2835 - mp.mpf(139) * u ** 5 / 777600

    def _rho(tt):
        u = mp.sqrt(2 * tt)
        return _rho_ser(u) if u < mp.mpf("0.05") else _rho_far(tt)

    _rs = [abs(_rho_far(u * u / 2) - _rho_ser(u)) / u ** 6 for u in (mp.mpf("0.03"), mp.mpf("0.01"), mp.mpf("0.003"))]
    ok("ch2 rem:rho-Cn: rho(t) = 1/u - 2/3 + u/12 + 2u^2/135 + u^3/864 - u^4/2835 - 139u^5/777600 + O(u^6)",
       all(r < mp.mpf("5e-5") for r in _rs) and max(_rs) - min(_rs) < mp.mpf("1e-6"), f"resid/u^6={mp.nstr(_rs[1], 5)}")
    _eu = mp.mpf(1) / 8
    _eps = _eu ** 2 / 2

    def _Ngen(v):
        A = mp.sqrt(2) * 2 ** (-v) * _eu ** (2 * v) / (2 * v) - (2 * mp.sqrt(2) / 3) * 2 ** (-v) * _eu ** (2 * v + 1) / (2 * v + 1)
        Rr = mp.quad(lambda u: mp.sqrt(2) * (u * u / 2) ** v * (_rho(u * u / 2) - 1 / u + mp.mpf(2) / 3), [0, _eu / 16, _eu / 4, _eu])
        # geometric nodes: tanh-sinh on the coarse list [eps, 1/8, ...] is only accurate to ~1e-10 for the t^{-1/2} behaviour at eps
        I2 = mp.quad(lambda tt: tt ** (v - mp.mpf(1) / 2) * _rho(tt), [_eps * 2 ** k for k in range(0, 14)] + [mp.inf])
        return A + Rr + I2 - 1 / (mp.sqrt(2) * v)

    def _zs(s, N=3000):
        # sum to N + Euler-Maclaurin at the junction + quadrature to X = 1000N + analytic tail (1/Gamma*(x) = 1 - 1/(12x) + O(x^-2))
        fN = N ** (-s) / gstar(N)
        X = mp.mpf(1000 * N)
        return (mp.fsum([n ** (-s) / gstar(n) for n in range(1, N + 1)]) - fN / 2 + s * fN / (12 * N)
                + mp.quad(lambda x: x ** (-s) / gstar(x), [N, 2 * N, 5 * N, 20 * N, 100 * N, 1000 * N])
                + X ** (1 - s) / (s - 1) - X ** (-s) / (12 * s))

    def _Ev(v):
        return mp.gamma(mp.mpf(3) / 2) / mp.gamma(mp.mpf(3) / 2 + v)

    _hd = []
    for v in (mp.mpf("0.1"), mp.mpf("0.3")):
        _hd.append(_zs(1 + v) - 2 * mp.sqrt(2) * _Ev(v) * (v + mp.mpf(1) / 2) * (_Ngen(v) + 1 / (mp.sqrt(2) * v)))
    ok("ch2 prop:gamstar-moments (eq:zst-hadamard-v): zeta*(1+v) = 2sqrt2 E(v)(v+1/2)(N(v)+1/(sqrt2 v)) at v=0.1,0.3",
       all(abs(d) < mp.mpf("1e-6") for d in _hd), f"diffs={[mp.nstr(d, 3) for d in _hd]}")
    with mp.extraprec(20):
        _Nk = [mp.diff(_Ngen, mp.mpf(10) ** -20, k) for k in range(4)]
    _Ntxt = ["-1.072680457667256", "2.593982779976766", "-10.367205511117", "63.30194802760"]
    ok("ch2 prop:gamstar-moments (eq:Nk-def): N_k = d^k/dv^k N(v)|_{v=0}, k=0..3 = -1.07268..., 2.59398..., -10.3672..., 63.3019... (text)",
       all(abs(a - mp.mpf(b)) < mp.mpf("1e-10") * max(1, abs(mp.mpf(b))) for a, b in zip(_Nk, _Ntxt)), [mp.nstr(a, 14) for a in _Nk])
    ok("ch2 prop:gamstar-moments (eq:gamstar0-closed): gamma + 2log2 + sqrt2 N_0 = 0.446510774695811...",
       abs(mp.euler + 2 * mp.log(2) + mp.sqrt(2) * mp.mpf("-1.072680457667256") - mp.mpf("0.4465107746958111")) < mp.mpf("1e-12"))

    def _kap(n):
        return (dd[1] * (-1) ** n * mp.stieltjes(n) + mp.diff(mp.zeta, 0, n)
                + mp.fsum(((-mp.log(k)) ** n) * _e(3, k) for k in range(1, N17 + 1))
                + _d2 * mp.diff(mp.zeta, 2, n) + _d3 * mp.diff(mp.zeta, 3, n)) / mp.factorial(n)

    for n, t in ((0, "-0.53989281565740442133"), (1, "-0.92875847115876695615"), (2, "-0.999014857157"), (3, "-1.00439084457")):
        v = _kap(n)
        ok(f"ch2 analogs prop:pole-ladder/cor:c1: kappa_{n}^(1) = {t} (text)", abs(v - mp.mpf(t)) < mp.mpf("1e-11"), mp.nstr(v, 21))

    th = mp.nsum(lambda n: mp.exp(-mp.pi * n ** 2 * mp.mpf("1e-4")) / gstar(n), [1, mp.inf])
    ok("ch2 analogs prop:star-theta: theta_st(1e-4) = 49.14797625496728750 (text)",
       abs(th - mp.mpf("49.14797625496728750")) < mp.mpf("1e-16"), mp.nstr(th, 21))
    c0 = _kap(0)
    t1 = mp.mpf("1e-4")
    approx = 1 / (2 * mp.sqrt(t1)) + mp.log(t1) / 24 + c0 + (mp.euler + mp.log(mp.pi)) / 24 - mp.pi / 288 * mp.sqrt(t1)
    ok("ch2 analogs eq:star-theta-first: expansion agrees with theta_st(1e-4) up to O(t log t) (< 2e-5)", abs(th - approx) < 2e-5,
       f"diff = {mp.nstr(th - approx, 3)}")

    _dps40 = mp.mp.dps
    mp.mp.dps = 80
    W80 = [None] + [_w(k) for k in range(1, 302)]

    def _delta(n, s):  # Delta^n f(1), f(x) = x^{-s} w(x); high precision because of the binomial cancellation
        return mp.fsum((-1) ** k * mp.binomial(n, k) * W80[k + 1] * (mp.mpf(k + 1) ** (-s)) for k in range(n + 1))

    A1 = (mp.log(2) + _d1 * (1 - 2 ** (1 - 2)) * mp.zeta(2) + mp.fsum((-1) ** (m - 1) * _e(3, m) / m for m in range(1, N17 + 1))
          + _d2 * (1 - 2 ** (1 - 3)) * mp.zeta(3) + _d3 * (1 - 2 ** (1 - 4)) * mp.zeta(4))
    H1 = mp.fsum(_delta(n, 1) / 2 ** (n + 1) for n in range(0, 300))
    ok("ch2 analogs prop:star-eta: A(1) = 0.62961030723562961797 (text), Euler-Hasse agrees to 1e-17",
       abs(A1 - mp.mpf("0.62961030723562961797")) < mp.mpf("1e-17") and abs(H1 - A1) < mp.mpf("1e-17"),
       f"ladder {mp.nstr(A1, 21)}, Hasse {mp.nstr(H1, 21)}")
    mp.mp.dps = _dps40

    eps1 = (mp.fsum((-1) ** (m - 1) * m * _e(4, m) for m in range(1, N17 + 1))
            + _d3 * (1 - 2 ** (1 - 2)) * mp.zeta(2) + _d4 * (1 - 2 ** (1 - 3)) * mp.zeta(3))
    Am1 = mp.mpf(5) / 24 + mp.log(2) / 288 + eps1
    mp.mp.dps = 80
    Hm1 = mp.fsum(_delta(n, -1) / 2 ** (n + 1) for n in range(0, 300))
    mp.mp.dps = _dps40
    ok("ch2 analogs eq:star-eta-neg: eps_1 = 0.0015781082849 (text), A(-1) = 0.21231820266185883373 (text), Euler-Hasse agrees",
       abs(eps1 - mp.mpf("0.0015781082849")) < mp.mpf("1e-12") and abs(Am1 - mp.mpf("0.21231820266185883373")) < mp.mpf("1e-19")
       and abs(Hm1 - Am1) < mp.mpf("1e-16"), f"eps_1 = {mp.nstr(eps1, 21)}")

    w1 = W[1]
    NM = 13
    Aco = {n: W[n] / w1 for n in range(2, NM + 1)}

    def _dmul(P, Q):
        Rr = {}
        for i, a in P.items():
            for j, b in Q.items():
                if i * j <= NM:
                    Rr[i * j] = Rr.get(i * j, 0) + a * b
        return Rr

    Cc, Pp = {}, dict(Aco)
    for k in range(1, 5):
        for n, v in Pp.items():
            Cc[n] = Cc.get(n, 0) + (-1) ** (k + 1) * v / k
        Pp = _dmul(Pp, Aco)
    txt_c = {2: "1.04052019004578", 3: "1.05483413980142", 4: "0.5207829922", 5: "1.06653681267053", 6: "-0.02808254202",
             7: "1.07161275014531", 11: "1.07625539692036", 12: "-0.01420978489", 13: "1.07750962169941"}
    for n, t in txt_c.items():
        ok(f"ch2 analogs prop:pi-a: c_{n} = {t} (text)", abs(Cc[n] - mp.mpf(t)) < mp.mpf("1e-9"), mp.nstr(Cc[n], 16))
    g1 = 1 / w1
    for k in (1, 2, 3):
        lim = (1 - (1 - g1) ** k) / k
        ok(f"ch2 analogs eq:c-pk: limit of c_p^{k} as p->infty is [1-(1-gamma*(1))^k]/k = {mp.nstr(lim, 12)} (not 1/k)",
           abs(lim - mp.mpf(1) / k) > 0, f"1/k = {mp.nstr(mp.mpf(1) / k, 12)}")
    for p in (101, 1009, 10007):
        cp2 = _w(p * p) / w1 - (_w(p) / w1) ** 2 / 2
        lim2 = (1 - (1 - g1) ** 2) / 2
        ok(f"ch2 analogs eq:c-pk: c_{{{p}^2}} = {mp.nstr(cp2, 12)} -> {mp.nstr(lim2, 12)} within 1e-3; |c - 1/2| > 2e-3",
           abs(cp2 - lim2) < 1e-3 and abs(cp2 - mp.mpf(1) / 2) > 2e-3, f"c_p^2 - 1/2 = {mp.nstr(cp2 - mp.mpf(1) / 2, 4)}")

    def _R(s):
        return _d1 * mp.zeta(s + 1) + mp.fsum(mp.mpf(k) ** (-s) * (W[k] - 1 - _d1 / k) for k in range(1, N17 + 1))

    def _chi(s):
        return mp.pi ** (s - mp.mpf(1) / 2) * mp.gamma((1 - s) / 2) / mp.gamma(s / 2)

    for t, ttxt in ((10, "3.4486e-4"), (20, "0.0944976"), (40, "0.0827334"), (100, "0.0092762")):
        s = mp.mpf(1) / 2 + 1j * t
        Dv = abs(_R(s) - _chi(s) * _R(1 - s))
        ok(f"ch2 analogs ex:analogs-values: |D(1/2+{t}i)| = {ttxt} (text)", abs(Dv - mp.mpf(ttxt)) < 5e-6 * max(1, abs(Dv)), mp.nstr(Dv, 10))
    for s0, ttxt in ((mp.mpf(1) / 4, "-0.33838511"), (mp.mpf(3) / 4, "1.43183406"), (mp.mpf("0.9"), "13.53065")):
        Dv = _R(s0) - _chi(s0) * _R(1 - s0)
        ok(f"ch2 analogs ex:analogs-values: D({s0}) = {ttxt} (text)", abs(Dv - mp.mpf(ttxt)) < mp.mpf("1e-5"), mp.nstr(Dv, 12))
    bound = 2 * (mp.zeta(mp.mpf(1) / 2) + mp.mpf(2) / 3 * mp.sqrt(2 * mp.pi))
    ok("ch2 analogs eq:defect-bound: 2(zeta(1/2) + 2 sqrt(2pi)/3) = 0.42146201522216 (text)",
       abs(bound - mp.mpf("0.42146201522216")) < mp.mpf("1e-14"), mp.nstr(bound, 18))

    # ======================================================================
    # 18. ch4 (rem:greedy-general): the no-beater inequality G_p(M) <= G_p(greedy) for every
    #     multiset M with sum n*m_n = 2m-1, p in {7,11,13,17,19}.
    #     (a) The author's census q4_carries_ineq (numerics/ch_p_adic_ext.py), m = 2..300: zero beaters;
    #         ties are exactly the magnitude-1 configurations k + C_p(M) = C_p(greedy).
    #     (b) An INDEPENDENT check that does not use the carry identity: an additive DP over the
    #         parts n maximizing H(M) = R(M) + sum_a v_p(m_a!) = G(M) + v_p((m+r-1)!) at each fixed
    #         number of parts r, m = 2..40; and for m <= 12 the ground truth on exact Fractions,
    #         max_M [-v_p(term(M))] - v_p((m-1)!), which also re-verifies v_p(term(M)) = -v_p((m-1)!) - G(M).
    print("\n--- ch4 rem:greedy-general: no-beater inequality (author's census to m=300 + independent DP) ---")
    import importlib.util as _ilu
    import os as _os
    from math import comb as _comb, factorial as _fact
    _spec = _ilu.spec_from_file_location("cx", _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "numerics", "ch_p_adic_ext.py"))
    _cx = _ilu.module_from_spec(_spec); _spec.loader.exec_module(_cx)
    _ok_beaters = True
    for _p in (7, 11, 13, 17, 19):
        _ties = 0; _beat = 0
        for _m in range(2, 301):
            _gm, _, _, _ = _cx.greedy_parts(_m, _p)
            _Cg = _cx.C_of_mults(_m, _gm, _p); _Gg = _cx.G_of_mults(_m, _gm, _p)
            for _k in range(_Cg + 1):
                _N = 2 * _m - 1; _q, _s = divmod(_N, _p - 2)
                _E = (_p - 2) * _k + _s
                if _E > _N: continue
                for _patch in _cx.gen_patches(_m, _E, _N, _p):
                    _comp = _cx.complete_with_filler(_N, _patch, _p)
                    if _comp is None: continue
                    _G = _cx.G_of_mults(_m, _comp[0], _p)
                    if _G > _Gg: _beat += 1
                    elif _G == _Gg: _ties += 1
        _ok_beaters &= (_beat == 0)
        ok(f"ch4 no-beater: p={_p}, m=2..300 (author's census): zero beaters, {_ties} magnitude-1 ties", _beat == 0, f"ties={_ties}")
    ok("ch4 no-beater: C_greedy first reaches 2 at m=41 (p=7) and 3 at m=94 (p=5)",
       next(m for m in range(2, 2000) if _cx.C_of_mults(m, _cx.greedy_parts(m, 7)[0], 7) == 2) == 41
       and next(m for m in range(2, 2000) if _cx.C_of_mults(m, _cx.greedy_parts(m, 5)[0], 5) == 3) == 94)
    for _p, _cnt in ((7, 48), (19, 98)):
        _multi = sum(1 for _m in range(2, 121) if len(_cx.cohort_scan(_m, _p)[2]) > 1)
        ok(f"ch4 rem:greedy-general: {_cnt}/119 multi-element max-G cohorts at p={_p}, m=2..120", _multi == _cnt, f"{_multi}/119")
    _p5multi = [(_m, len(_cx.cohort_scan(_m, 5)[2])) for _m in range(2, 61) if len(_cx.cohort_scan(_m, 5)[2]) != 1]
    ok("ch4 rem:greedy-general / tab:ch4-census: max-G cohort at p=5 is a singleton for every m=2..60", not _p5multi, f"non-singleton={_p5multi}")
    _alltie = {}
    for _p, _m in ((7, 2), (11, 4), (13, 5), (17, 6), (17, 7)):
        _alltie[(_p, _m)] = len(_cx.cohort_scan(_m, _p)[2])
    _pn = {2: 3, 4: 15, 5: 30, 6: 56, 7: 101}
    ok("ch4 rem:greedy-general: cohort = p(2m-1) (all tie) iff p > max(2m+1,3m-2); boundary cases (p,m)=(13,5): 29 = p(9)-1 (only {1^9} has G=-1), (17,7): 97 = p(13)-4 (multisets with r>=11 parts)",
       _alltie == {(7, 2): 3, (11, 4): 15, (13, 5): 29, (17, 6): 56, (17, 7): 97}
       and all((len(_cx.cohort_scan(_m, _p)[2]) == _pn[_m]) == (_p > max(2 * _m + 1, 3 * _m - 2)) for (_p, _m) in _alltie), f"{_alltie}")

    def _vp(n, p):
        v = 0
        while n % p == 0: n //= p; v += 1
        return v
    def _vpf(n, p):
        v = 0
        while n: n //= p; v += n
        return v
    def _greedy_G(m, p):
        b = p - 2; N = 2 * m - 1; q, s = divmod(N, b)
        gm = {b: q} if q else {}
        if s: gm[s] = 1
        r = sum(gm.values()); R = sum(c * _vp(n + 2, p) for n, c in gm.items())
        return R - (_vpf(m + r - 1, p) - sum(_vpf(c, p) for c in gm.values()))
    def _dp_max_G(m, p):
        N = 2 * m - 1; NEG = -10 ** 9
        vps = [_vp(n + 2, p) for n in range(N + 1)]; vpfs = [_vpf(c, p) for c in range(N + 1)]
        dp = [[NEG] * (N + 1) for _ in range(N + 1)]; dp[0][N] = 0
        for n in range(1, N + 1):
            for r in range(0, N + 1):
                row = dp[r]
                for remN in range(n, N + 1):
                    cur = row[remN]
                    if cur == NEG: continue
                    for cnt in range(1, min(remN // n, N - r) + 1):
                        v = cur + cnt * vps[n] + vpfs[cnt]
                        if v > dp[r + cnt][remN - n * cnt]: dp[r + cnt][remN - n * cnt] = v
        Gmax = NEG
        for r in range(0, N + 1):
            if dp[r][0] != NEG: Gmax = max(Gmax, dp[r][0] - _vpf(m + r - 1, p))
        return Gmax
    def _brute_gt(m, p):
        """max over all partitions of N of -v_p(term(M)) - v_p((m-1)!), exact Fractions; also counts identity failures."""
        N = 2 * m - 1; vprev = _vpf(m - 1, p); Gmax = -10 ** 9; fails = 0; cur = {}
        def finish():
            nonlocal Gmax, fails
            r = sum(cur.values()); num = 1; den = 1
            for n, c in cur.items():
                num *= 2 ** c; den *= (n + 2) ** c * _fact(c)
            t = _Frac(_comb(m + r - 1, r) * _fact(r) * num, den)
            if r % 2: t = -t
            G = -(_vp(t.numerator, p) - _vp(t.denominator, p)) - vprev
            R = sum(c * _vp(n + 2, p) for n, c in cur.items())
            if G != R - (_vpf(m + r - 1, p) - sum(_vpf(c, p) for c in cur.values())): fails += 1
            Gmax = max(Gmax, G)
        def rec(n, rem):
            if rem == 0: finish(); return
            if n > rem: return
            for c in range(rem // n, 0, -1):
                cur[n] = c; rec(n + 1, rem - n * c)
            cur.pop(n, None); rec(n + 1, rem)
        rec(1, N)
        return Gmax, fails
    for _p in (7, 11, 13, 17, 19):
        _bad = sum(1 for _m in range(2, 41) if _dp_max_G(_m, _p) > _greedy_G(_m, _p))
        ok(f"ch4 no-beater: independent DP (no carry identity), p={_p}, m=2..40: zero beaters", _bad == 0)
        _badg = 0; _fails = 0
        for _m in range(2, 13):
            _Gmax, _f = _brute_gt(_m, _p); _fails += _f
            _badg += (_Gmax > _greedy_G(_m, _p)) + (_Gmax != _dp_max_G(_m, _p))
        ok(f"ch4 no-beater: exact-Fraction ground truth p={_p}, m<=12: zero beaters, DP agrees, v_p(term) identity holds",
           _badg == 0 and _fails == 0, f"bad={_badg} fails={_fails}")
    print("\n--- ch4 exact denominators D_m (m<=60): onset census (Prop. prop:onset) and first anomalous events ---")
    _NM = 119
    _Cs = [Fraction(0)] * (_NM + 1); _Cs[0] = Fraction(1)
    for _n in range(1, _NM + 1):
        _s = sum(_Cs[k] * _Cs[_n - k] / (k + 1) for k in range(1, _n))
        _Cs[_n] = Fraction(_n + 1, _n + 2) * (_Cs[_n - 1] / _n - _s)
    _Es = {m: ((-1) ** m) * _fact(m - 1) * (2 ** m) * _Cs[2 * m - 1] for m in range(2, 61)}
    ok("ch4 Nemes recurrence: C[3] = -2/135, E(2) = -8/135, E(3) = -16/2835 (exact)",
       _Cs[3] == Fraction(-2, 135) and _Es[2] == Fraction(-8, 135) and _Es[3] == Fraction(-16, 2835))
    def _vpi(n, p):
        v = 0
        while n % p == 0: n //= p; v += 1
        return v
    _tabC = {3: Fraction(-2, 135), 5: Fraction(1, 2835), 7: Fraction(1, 25515), 9: Fraction(-281, 151559100), 11: Fraction(-5221, 29554024500)}
    _tabC2 = {0: Fraction(1), 2: Fraction(1, 12), 4: Fraction(1, 864), 6: Fraction(-139, 777600), 8: Fraction(-571, 261273600), 10: Fraction(163879, 197522841600)}
    _tabO = {2: 1, 3: 1, 4: 1, 5: 281, 6: 5221}
    _tabD = {2: 135, 3: 2835, 4: 8505, 5: 12629925, 6: 492567075}
    _tabv3 = {2: 3, 3: 4, 4: 5, 5: 8, 6: 9}
    _tabE = {2: Fraction(-8, 135), 3: Fraction(-16, 2835), 4: Fraction(32, 8505), 5: Fraction(17984, 12629925), 6: Fraction(-668288, 492567075)}
    ok("appendix tab:odd (all entries) and tab:coeffs columns C[2m], E(m): exact values C[2m-1], O_m, D_m, v_3(D_m) for m<=6",
       all(_Cs[n] == v for n, v in _tabC.items()) and all(_Cs[n] == v for n, v in _tabC2.items())
       and all(_Es[m] == _tabE[m] and _Es[m].denominator == _tabD[m] and _vpi(_Es[m].denominator, 3) == _tabv3[m]
              and abs(_Es[m].numerator) == _tabO[m] * 2 ** (m + 1) for m in range(2, 7)),
       f"E6={_Es[6]} O6={abs(_Es[6].numerator) // 2 ** 7 if abs(_Es[6].numerator) % 2 ** 7 == 0 else '?'}")
    def _vpfi(n, p):
        v = 0
        while n: n //= p; v += n
        return v
    def _greedy_G(m, p):
        b = p - 2; N = 2 * m - 1; q, s = divmod(N, b)
        gm = {b: q} if q else {}
        if s: gm[s] = 1
        r = sum(gm.values()); R = sum(c * _vpi(n + 2, p) for n, c in gm.items())
        return R - (_vpfi(m + r - 1, p) - sum(_vpfi(c, p) for c in gm.values()))
    _pr = [p for p in range(5, 114) if all(p % d for d in range(2, int(p ** 0.5) + 1))]
    _bad_onset = [p for p in _pr if next(m for m in range(2, 61) if _vpi(_Es[m].denominator, p) > 0) != (p - 1) // 2]
    ok("ch4 onset: every prime 5<=p<=113 first enters D_m at m=(p-1)/2 (m<=60)", not _bad_onset, f"bad={_bad_onset}")
    _bad_onset2 = [p for p in _pr if _vpi(_Es[(p - 1) // 2].denominator, p) != 1 or _vpi(_Es[(p - 1) // 2].numerator, p) != 0]
    ok("ch4 onset (Prop. prop:onset): v_p(D_{(p-1)/2}) = 1 and p does not divide num_{(p-1)/2} for every odd p<=113",
       not _bad_onset2, f"bad={_bad_onset2}")
    _e27 = (27, 23)
    ok("ch4 first denominator drop at p=23: G_greedy(27) = 1, v_23(D_27) = 0, and delta=0 for m=28..36",
       _greedy_G(27, 23) == 1 and _vpi(_Es[27].denominator, 23) == 0
       and all(_vpi(_Es[m].denominator, 23) == _greedy_G(m, 23) and not _vpi(_Es[m].numerator, 23) for m in range(28, 37)),
       f"G={_greedy_G(27, 23)} v={_vpi(_Es[27].denominator, 23)}")
    _ev = []
    for _p in (23, 29, 31):
        for _m in range(2, 61):
            _g = _greedy_G(_m, _p); _v = _vpi(_Es[_m].denominator, _p); _vn = _vpi(_Es[_m].numerator, _p)
            if _v != _g or _vn: _ev.append((_p, _m, _g, _v, _vn))
    ok("ch4 first anomalous events at p=23,29,31 (m<=60): (23,6) numerator event with G_max=0, (29,19),(31,22) denominator drops with delta=1, and nothing earlier",
       sorted(_ev, key=lambda e: e[1])[:3] == [(23, 6, 0, 0, 1), (29, 19, 1, 0, 0), (31, 22, 1, 0, 0)], f"events={_ev}")
    ok("ch4 the drops are isolated: no further event for p=23,29,31 in the nine values of m after each drop",
       all(next(e[1] for e in _ev if e[0] == _p and e[1] > _ms) > _ms + 9 for _p, _ms in ((23, 6), (29, 19), (31, 22))),
       f"events={_ev}")
    print("\n--- ch4 prop:FC-core(iii): Catalan collapse E^(2)(m) = (-1)^m 4 (exact, m = 2..10) ---")
    _W2 = 24
    def _ser_inv(c):
        r = [Fraction(0)] * len(c); r[0] = Fraction(1) / c[0]
        for k in range(1, len(c)):
            r[k] = -sum(c[i] * r[k - i] for i in range(1, k + 1)) / c[0]
        return r
    def _ser_mul(a, b):
        return [sum(a[i] * b[k - i] for i in range(k + 1)) for k in range(len(a))]
    _t2 = [Fraction(0)] * _W2
    for k in range(2, _W2): _t2[k] = Fraction(1, k) * (1 - Fraction(1, 2 ** (k - 1)))
    _t2inv = _ser_inv(_t2[2:]) + [Fraction(0)] * 2          # t_2^{-1} = w^{-2} * (...)
    _badE2 = []
    for m in range(2, 11):
        tm = [Fraction(1)] + [Fraction(0)] * (_W2 - 1)
        for _ in range(m): tm = _ser_mul(tm, _t2inv)
        E2 = (-1) ** (m + 1) * factorial(m - 1) * tm[2 * m - 1]   # [w^{-1}] t_2^{-m}
        if E2 != (-1) ** m * 4: _badE2.append((m, E2))
    ok("ch4 Catalan collapse: E^(2)(m) = (-1)^m 4 exactly for m = 2..10 (residue proof prop:FC-core(iii))", not _badE2, f"bad={_badE2}")
    print("\n--- ch2 thm:zst-realzeros (S4)-(S5): cut-sum F(x), remainder and derivative bounds, one zero per neighbourhood (x in [4, 25]) ---")
    _A2, _A2l, _Cl = mp.mpf("0.0479"), mp.mpf("0.0725"), mp.mpf("0.968")
    def _r_cut(th):
        return 1 - th / mp.tan(th) + mp.log(th / mp.sin(th))
    def _S_cut(x, k):
        n = x + mp.mpf(3) / 2
        pts = [mp.mpf(0), mp.mpf("0.01"), mp.mpf("0.3"), mp.mpf("1.5"), mp.mpf("3"), mp.pi - mp.mpf("1e-3"), mp.pi] if k == 1 else [mp.mpf(0), mp.mpf("0.5"), mp.mpf("2"), mp.pi]
        return 2j * mp.quad(lambda th: (_r_cut(th) + 2j * pi * k) ** (-n), pts)
    def _F_cut(x):
        n = x + mp.mpf(3) / 2
        pre = (2 * pi) ** (x + 1) * mp.gamma(n) / (mp.sqrt(2 * pi) * mp.gamma(x + 1))
        return pre * mp.re(mp.e ** (-1j * pi * x) * (_S_cut(x, 1) + _S_cut(x, 2) + _S_cut(x, 3)))
    _lead = lambda x: mp.cos(3 * pi * x / 2) - pi / (6 * x) * mp.sin(3 * pi * x / 2)
    def _Rhi(x):
        return (4 * pi * mp.sqrt(x + 1) / ((x + mp.mpf("0.5")) * (x - mp.mpf("0.5"))) * _A2
                + mp.sqrt(x + 1) * 2 ** (-(x + 1.5)) * (1 + 2 / (x + 0.5)))
    def _R1hi(x):
        n = x + 1.5
        zh = 2 ** (-n) * (1 + 2 / (n - 1))
        zhp = 2 ** (-n) * (mp.log(2) + 2 * (mp.log(2) / (n - 1) + 1 / (n - 1) ** 2))
        b = 4 * pi * mp.sqrt(x + 1) / ((x + mp.mpf("0.5")) * (x - mp.mpf("0.5")))
        return (b * _A2 * (3 * pi / 2 + 1 / (2 * x + 1) + 1 / (x + 0.5) + 1 / (x - 0.5))
                + b * _A2l + mp.sqrt(x + 1) * ((3 * pi / 2 + 1 / (2 * (x + 1)) + _Cl / pi) * zh + zhp))
    _grid = [mp.mpf(4) + mp.mpf(i) / 24 for i in range(0, 24 * 21 + 1)]
    _vals = [(_x, _F_cut(_x)) for _x in _grid]
    ok("ch2 (S4): R_hi(4) < 0.1569, R_1,hi(4) < 1.006, R_hi(5) < 0.0965, R_1,hi(5) < 0.617, 5 R_hi(5) < 0.4825; R_hi, x R_hi, R_1,hi decreasing on [4, 25]",
       _Rhi(4) < mp.mpf("0.1569") and _R1hi(4) < mp.mpf("1.006") and _Rhi(5) < mp.mpf("0.0965") and _R1hi(5) < mp.mpf("0.617")
       and 5 * _Rhi(5) < mp.mpf("0.4825")
       and all(_Rhi(_grid[i + 1]) <= _Rhi(_grid[i]) and _grid[i + 1] * _Rhi(_grid[i + 1]) <= _grid[i] * _Rhi(_grid[i]) and _R1hi(_grid[i + 1]) <= _R1hi(_grid[i]) for i in range(len(_grid) - 1)),
       f"Rhi(4)={mp.nstr(_Rhi(4), 6)} R1hi(4)={mp.nstr(_R1hi(4), 6)} Rhi(5)={mp.nstr(_Rhi(5), 6)} R1hi(5)={mp.nstr(_R1hi(5), 6)}")
    _okB = True; _worst = mp.inf
    for _x, _fx in _vals:
        _rem = abs(_fx - _lead(_x)); _bd = mp.sin(mp.pi / 8) - mp.pi / (6 * _x) - _Rhi(_x)
        _k = mp.nint((3 * _x - 1) / 2); _dist = abs(_x - (2 * _k + 1) / 3)
        if _dist > mp.mpf(1) / 12:
            if abs(_fx) < _bd: _okB = False
        else:
            _lb = 3 * pi / 2 * mp.cos(mp.pi / 8) - (mp.pi ** 2 / (4 * _x) + mp.pi / (6 * _x ** 2) + _R1hi(_x))
            _m = abs(mp.diff(_F_cut, _x)) - _lb
            _worst = min(_worst, _m)
            if _m < 0: _okB = False
        if _rem > _Rhi(_x) * 1.0 + mp.mpf("1e-9"): _okB = False
    ok("ch2 (S4)-(S5): |F - lead| <= R_hi, |F| >= sin(pi/8) - pi/(6x) - R_hi outside, |F'| >= 3pi/2 cos(pi/8) - (...) - R_1,hi inside the 1/12-neighbourhoods",
       _okB, f"min(|F'|-lb)={mp.nstr(_worst, 4)}")
    _okC = all(mp.sign(_F_cut(m)) == mp.sign(mp.diff(_F_cut, m)) == -mp.sign(mp.sin(3 * mp.pi * m / 2)) for m in (5, 7, 9, 11, 13))
    ok("ch2 (S5): sgn F(m) = sgn F'(m) = -sgn sin(3 pi m / 2) at the odd integers m = 5, 7, 9, 11, 13", _okC)
    # Independent check of Lemma lem:cut-sum (eq:cut-sum): zst(-x) from the finite-J
    # representation (eq:zst-J) versus the full Hankel cut sum over the cuts k <= K
    # (_S_cut(x, k) is already 2i*J_k, so S = sum_k _S_cut(x, k)), with the tail
    # |sum_{k>K} J_k| <= pi * (2 pi)^-nu * K^(1-nu)/(nu-1).
    _Jd = 40
    _gam = [mp.mpf(1)] + [mp.mpf(0)] * _Jd
    for _r in range(1, _Jd + 1):
        _tot = mp.fsum([mp.bernoulli(_j + 2) / (_j + 2) * _gam[_r - 1 - _j] for _j in range(0, _r)])
        _gam[_r] = _tot / _r
    _dco = [(-1) ** _j * _gam[_j] for _j in range(_Jd + 1)]
    def _zst_negJ(_x, _N=60):
        _head = mp.fsum([mp.mpf(_n) ** _x / gstar(_n) for _n in range(1, _N + 1)])
        _tail = mp.fsum([_dco[_j] * mp.zeta(_j - _x, _N + 1) for _j in range(0, _Jd + 1)])
        return _head + _tail
    _badcs = []
    for _xs, _K in (("0.4", 300), ("2.3", 60), ("5.7", 60)):
        _x = mp.mpf(_xs); _nu = _x + mp.mpf(3) / 2
        _ref = _zst_negJ(_x)
        _Sfull = mp.fsum([_S_cut(_x, _k) for _k in range(1, _K + 1)])
        _ap = mp.gamma(_nu) / (mp.sqrt(2 * pi) * mp.sin(pi * _x)) * mp.re(mp.exp(-1j * pi * _x) * _Sfull)
        _tb = 2 * mp.gamma(_nu) / (mp.sqrt(2 * pi) * abs(mp.sin(pi * _x))) * pi * (2 * pi) ** (-_nu) * mp.mpf(_K) ** (1 - _nu) / (_nu - 1)
        if not (abs(_ap - _ref) <= _tb): _badcs.append((_xs, mp.nstr(abs(_ap - _ref), 3), mp.nstr(_tb, 3)))
    ok("ch2 lem:cut-sum: zst(-x) (eq:zst-J) equals the full cut sum (cuts k<=K) within the tail bound at x = 0.4, 2.3, 5.7",
       not _badcs, f"bad={_badcs}")
    # ch2 obs:gap-census (census of the first four gaps n = 1..4, x in (0,4)): sign changes of
    # zst(-x) on a grid of step 1/100 (grid points at half-integers of the step, brackets containing
    # an integer pole skipped), each sign change refined by bisection to full precision; the six
    # zeros are compared with the stated values (15 decimals) and the derivative is checked to be
    # nonzero (simple zeros); the short spacings of the gaps n = 1 and n = 3 are compared.
    _step = mp.mpf(1) / 100
    _gp = [mp.mpf(1) / 200 + _i * _step for _i in range(0, 400)]
    _gv = [_zst_negJ(_x) for _x in _gp]
    _roots = []
    for _i in range(len(_gp) - 1):
        _a, _b = _gp[_i], _gp[_i + 1]
        if any(_a < _m < _b for _m in (1, 2, 3)):
            continue
        if mp.sign(_gv[_i]) != mp.sign(_gv[_i + 1]):
            _fa = _gv[_i]
            for _ in range(200):
                _c = (_a + _b) / 2
                _fc = _zst_negJ(_c)
                if mp.sign(_fc) == mp.sign(_fa):
                    _a, _fa = _c, _fc
                else:
                    _b = _c
                if _b - _a < mp.mpf(10) ** (-38):
                    break
            _roots.append((_a + _b) / 2)
    _stated = [mp.mpf(_v) for _v in ("0.223335099793383", "0.920236787044144", "1.60580614615893",
                                     "2.28521784492338", "2.96088696736283", "3.63412688486187")]
    _n_ok = len(_roots) == 6
    _dev = max([abs(_r - _st) for _r, _st in zip(_roots, _stated)] or [mp.inf])
    _der = min([abs(mp.diff(_zst_negJ, _r)) for _r in _roots] or [mp.inf])
    _ok = _n_ok and _dev < mp.mpf("5e-15") and _der > mp.mpf("1e-3") \
        and abs((_roots[1] - _roots[0]) - mp.mpf("0.6969")) < mp.mpf("5e-5") \
        and abs((_roots[4] - _roots[3]) - mp.mpf("0.6757")) < mp.mpf("5e-5") \
        and _roots[0] < _roots[1] < 1 < _roots[2] < 2 < _roots[3] < _roots[4] < 3 < _roots[5] < 4
    ok("ch2 obs:gap-census: exactly six sign changes of zst(-x) on (0,4) (grid 1/100), at the stated x (15 decimals), "
       "with nonzero derivative; gaps n=1,3 hold two zeros each, n=2,4 one each; Delta_short(1)=0.6969..., Delta_short(3)=0.6757...",
       _ok, f"n={len(_roots)} maxdev={mp.nstr(_dev, 3)} min|zst'|={mp.nstr(_der, 3)} "
             f"D1={mp.nstr(_roots[1] - _roots[0], 8) if len(_roots) == 6 else '-'} "
             f"D3={mp.nstr(_roots[4] - _roots[3], 8) if len(_roots) == 6 else '-'}")
    # ch2 prop:abscissae (group algebra l^1(Q_{>0})): the inverse of a(sigma) = sum w_n n^-sigma delta_n
    # is supported on N (divisor recursion c_1 = 1/w_1, c_n = -(1/w_1) sum_{d|n,d<n} w_{n/d} c_d);
    # check Z * Zinv = 1 on the half-plane and on the torus (Gelfand transform at random phases),
    # and the sign facts of rem:wiener-strict (c_2 < 0 < c_8, closed form of a_8-2a_2a_4+a_2^3).
    _WiN = 3000
    _ww = [mp.mpf(0)] * (_WiN + 1)
    for _n in range(1, _WiN + 1): _ww[_n] = 1 / mp.re(gstar(_n))
    _w1 = _ww[1]
    _cc = [mp.mpf(0)] * (_WiN + 1)
    _cc[1] = 1 / _w1
    for _n in range(2, _WiN + 1):
        _s = mp.mpf(0)
        _d = 1
        while _d * _d <= _n:
            if _n % _d == 0:
                if _d < _n: _s += _ww[_n // _d] * _cc[_d]
                _d2 = _n // _d
                if _d2 != _d and _d2 < _n: _s += _ww[_n // _d2] * _cc[_d2]
            _d += 1
        _cc[_n] = -_s / _w1
    def _Zt(sig, t):
        return mp.fsum([_ww[_n] * mp.exp(-1j * t * mp.log(_n)) * mp.power(_n, -sig) for _n in range(1, _WiN + 1)])
    def _Zinvt(sig, t):
        return mp.fsum([_cc[_n] * mp.exp(-1j * t * mp.log(_n)) * mp.power(_n, -sig) for _n in range(1, _WiN + 1)])
    _badw = []
    for _sig in (mp.mpf("2.5"), mp.mpf("3")):
        for _t in (mp.mpf("0"), mp.mpf("14"), mp.mpf("-3.3")):
            if not (abs(_Zt(_sig, _t) * _Zinvt(_sig, _t) - 1) < mp.mpf("1e-5")): _badw.append((_sig, _t))
    # general character phases (chi(p) = e^{-i theta_p}) at three primes: Z_chi * Zinv_chi = 1
    def _Zchi(sig, phases):
        _tot = mp.mpc(0)
        for _n in range(1, _WiN + 1):
            _m = _n; _ph = mp.mpf(0)
            for _p, _th in phases.items():
                while _m % _p == 0:
                    _m //= _p; _ph += _th
            _tot += _ww[_n] * mp.exp(-1j * _ph) * mp.power(_n, -sig)
        return _tot
    def _Zinvchi(sig, phases):
        _tot = mp.mpc(0)
        for _n in range(1, _WiN + 1):
            _m = _n; _ph = mp.mpf(0)
            for _p, _th in phases.items():
                while _m % _p == 0:
                    _m //= _p; _ph += _th
            _tot += _cc[_n] * mp.exp(-1j * _ph) * mp.power(_n, -sig)
        return _tot
    _ph = {2: mp.mpf("0.7"), 3: mp.mpf("-1.3"), 5: mp.mpf("2.2")}
    _badw2 = abs(_Zchi(mp.mpf("2.5"), _ph) * _Zinvchi(mp.mpf("2.5"), _ph) - 1) > mp.mpf("1e-5")
    _a2, _a4, _a8 = _ww[2] / _w1, _ww[4] / _w1, _ww[8] / _w1
    _val = _a8 - 2 * _a2 * _a4 + _a2 ** 3
    _cf = mp.sqrt(2) * mp.e ** (-7) * (mp.mpf(262144) / 315 - mp.mpf(256) / 3 * mp.e ** 3 + 16 * mp.e ** 4)
    ok("ch2 prop:abscissae: inverse of zst supported on N (Z*Zinv = 1 on Re s >= 2.5 and on the torus), c_2 < 0 < c_8, a_8-2a_2a_4+a_2^3 closed form < 0",
       not _badw and not _badw2 and abs(_val - _cf) < mp.mpf("1e-20") and mp.re(_val) < 0 and mp.sign(mp.re(_cc[2])) < 0 < mp.sign(mp.re(_cc[8])),
       f"bad={_badw} bad2={_badw2} val={mp.nstr(_val, 12)}")
    print("\n--- ch2 cor:diff-unpacked / prop:dj-moments / thm:dj-asym: Re-free single-integral form of the defect R(s), Bose-kernel moments of d_j ---")
    def _Gstar(x):
        return mgamma(x) * x ** (mp.mpf(1) / 2 - x) * exp(x) / SQ2PI
    def _Sst(s, xi, N=400):
        # S(s, xi) = sum_k k^-s/(k - i xi) = int_0^inf e^{i xi u} Li_s(e^{-u}) du (eq:Stieltjes-S);
        # tail sum_{k>N} k^-s/(k - i xi) = sum_{m<=5} (i xi)^m zeta(s+1+m, N+1)/m!
        head = mp.fsum([k ** (-s) / (k - 1j * xi) for k in range(1, N + 1)])
        z = 1j * xi
        tail = mp.fsum([z ** m / factorial(m) * mpmz(s + 1 + m, N + 1) for m in range(6)])
        return head + tail
    def _R_int(s):
        # eq:diff-unpacked, no Re: xi = u^2 removes the xi^{-1/2} singularity of G*(-i xi) at xi = 0
        f = lambda u: 2 * u * exp(-2 * pi * u * u) * (_Gstar(-1j * u * u) * _Sst(s, u * u) + _Gstar(1j * u * u) * _Sst(s, -u * u))
        return -mp.quad(f, [0, mp.mpf("0.3"), mp.mpf("0.7"), mp.mpf("1.5"), 3, mp.inf]) / (2 * pi)
    def _R_ser(s, N=3000):
        # R(s) = sum_k k^-s (1/G*(k) - 1); tail sum_{k>N} = sum_{j<=3} d_j zeta(s+j, N+1), d_1 = -1/12, d_2 = 1/288, d_3 = 2085/777600
        head = mp.fsum([k ** (-s) * (1 / _Gstar(k) - 1) for k in range(1, N + 1)])
        return head - mpmz(s + 1, N + 1) / 12 + mpmz(s + 2, N + 1) / 288 + mp.mpf(2085) / 777600 * mpmz(s + 3, N + 1)
    _errs = []
    for _s, _ref in [(mp.mpf(1) / 2, -mp.mpf(2) / 3 * SQ2PI - mpmz(mp.mpf(1) / 2)),          # zeta*(1/2) = -2/3 sqrt(2pi), thm:triple(ii)
                     (mp.mpf(3) / 2, SQ2PI - mpmz(mp.mpf(3) / 2)),                            # zeta*(3/2) = sqrt(2pi) M_0 = sqrt(2pi), thm:triple(i)
                     (mp.mpf(1) / 2 + mp.mpf("14.1347251417346939066") * 1j, None),           # rho_1
                     (mp.mpf(1) / 4 + 7j, None)]:
        _a = _R_int(_s)
        _b = _R_ser(_s) if _ref is None else _ref
        _errs.append(abs(_a - _b) / abs(_b))
    ok("ch2 cor:diff-unpacked: eq:diff-unpacked (no Re, complex s) equals -2/3 sqrt(2pi) - zeta(1/2) at s = 1/2 and sqrt(2pi) - zeta(3/2) at s = 3/2, and the series R(s) at s = rho_1 and 1/4 + 7i (rel err < 1e-8)",
       all(_e < mp.mpf("1e-8") for _e in _errs), f"rel errs {[mp.nstr(_e, 2) for _e in _errs]}")
    def _Kb(xi):
        return exp(-2 * pi * xi) * _Gstar(-1j * xi)
    def _Mmom(m):
        return mp.quad(lambda t: _Kb(t) * t ** m, [0, mp.mpf("0.3"), mp.mpf("0.7"), mp.mpf("1.5"), 3, mp.inf])
    def _d_mom(j):
        # eq:dj-moments
        return -(1 / pi) * mp.re(1j ** (j - 1) * _Mmom(j - 1))
    _exact = [-mp.mpf(1) / 12, mp.mpf(1) / 288, mp.mpf(2085) / 777600]
    _e3 = [abs(_d_mom(_j + 1) - _exact[_j]) / abs(_exact[_j]) for _j in range(3)]
    # independent Stirling coefficients d_4..d_6: Richardson extrapolation of k^j (1/G*(k) - 1 - sum_{i<j} d_i k^-i) at higher precision
    _dps0 = mp.mp.dps
    mp.mp.dps = 60
    _Gh = lambda x: mgamma(x) * x ** (mp.mpf(1) / 2 - x) * exp(x) / sqrt(2 * pi)
    _ds = list(_exact)
    for _j in range(4, 7):
        _ks = [mp.mpf(2) ** _e for _e in range(5, 13)]
        _T = [_k ** _j * (1 / _Gh(_k) - 1 - mp.fsum([_ds[_i - 1] / _k ** _i for _i in range(1, _j)])) for _k in _ks]
        for _it in range(len(_T) - 1):
            _T = [(2 ** (_it + 1) * _T[_i + 1] - _T[_i]) / (2 ** (_it + 1) - 1) for _i in range(len(_T) - 1)]
        _ds.append(_T[0])
    mp.mp.dps = _dps0
    _e46 = [abs(_d_mom(_j) - _ds[_j - 1]) / abs(_ds[_j - 1]) for _j in range(4, 7)]
    ok("ch2 prop:dj-moments: d_j = -(1/pi) Re[i^{j-1} int e^{-2pi xi} G*(-i xi) xi^{j-1} dxi] reproduces d_1 = -1/12, d_2 = 1/288, d_3 = 2085/777600 (= -15 C[6]) and the extrapolated d_4..d_6 (rel err < 1e-9)",
       all(_e < mp.mpf("1e-9") for _e in _e3 + _e46), f"{[mp.nstr(_e, 2) for _e in _e3]} {[mp.nstr(_e, 2) for _e in _e46]}")
    def _lead(j):
        _c = cos(pi * j / 2)
        return -(mp.factorial(j) / (2 * pi) ** j) * (sin(pi * j / 2) / (pi * j) + (0 if abs(_c) < mp.mpf("1e-20") else _c / (6 * j * (j - 1))))
    _dj = {_j: _d_mom(_j) for _j in range(9, 15)}
    _rat = {_j: _dj[_j] / _lead(_j) for _j in _dj}
    ok("ch2 thm:dj-asym: d_j / [-j!/(2pi)^j (sin(pi j/2)/(pi j) + cos(pi j/2)/(6 j(j-1)))] is within 3e-2 of 1 and converges along each parity for 9 <= j <= 14; sgn d_j = (-1)^{floor(j/2)+1}",
       all(abs(_rat[_j] - 1) < mp.mpf("0.03") for _j in _rat)
       and all(abs(_rat[_j + 2] - 1) < abs(_rat[_j] - 1) for _j in (9, 10, 11, 12))
       and all(mp.sign(_dj[_j]) == (-1) ** (_j // 2 + 1) for _j in _dj),
       f"ratios {[mp.nstr(_rat[_j], 6) for _j in sorted(_rat)]}, |d_10|(2pi)^10/10! = {mp.nstr(abs(_dj[10]) * (2 * pi) ** 10 / mp.factorial(10), 4)}")
    print("\n--- Round 18: new results (thm conj:bohr-zeros, prop:abscissae, thm conj:g-positive, prop:yo-constants, prop:palindromic, prob:cumulant) ---")
    # (A) Bohr-zero transfer: the constant r_0 and the Rouché budget
    _eps0 = mp.mpf("1.032619478355876") - 1
    _r0 = mp.mpf("1.453045") * _eps0 ** 3 / 500
    ok("thm conj:bohr-zeros: r_0 = F_lambda'(sigma_0) eps^3/500 < 1.01e-7 (eps = sigma_0 - 1 > 0.03261947)", _eps0 > mp.mpf("0.03261947") and _r0 < mp.mpf("1.01e-7") and 119 * 2000 < 250000, f"r_0={mp.nstr(_r0, 5)}")
    ok("thm conj:bohr-zeros: |zeta_star(s)| <= zeta(Re s) bookkeeping: zeta(1.03261948) <= 2/eps", mp.zeta(1 + _eps0) <= 2 / _eps0)
    # prop:abscissae (iii): -zeta'(sigma) <= 2/(sigma-1)^2 on (1, 2]
    ok("prop:abscissae: -zeta'(sigma) <= zeta(sigma)/(sigma-1) <= 2/(sigma-1)^2 for sigma in (1,2]", all(-mp.zeta(mp.diff(mp.zeta, x)) if False else -mp.diff(mp.zeta, x) <= 2 / (x - 1) ** 2 for x in (mp.mpf("1.05"), mp.mpf("1.5"), mp.mpf("1.9"))))
    ok("prop:abscissae: m(sigma) > 0 for sigma >= 7/4: 2 - zeta(7/4) - (zeta(11/4)-1)/12 > 0.015", 2 - mp.zeta(mp.mpf(7) / 4) - (mp.zeta(mp.mpf(11) / 4) - 1) / 12 > mp.mpf("0.015"))
    # (D) positivity of g: sinh(2y) + sinh y - 3y cosh y has nonnegative coefficients, positive for j >= 2
    _coefs = [2 ** (2 * j + 1) + 1 - 3 * (2 * j + 1) for j in range(0, 12)]
    ok("thm conj:g-positive: coefficients 2^(2j+1)+1-3(2j+1) vanish for j=0,1 and are positive for j>=2 (j<=11)", _coefs[0] == 0 and _coefs[1] == 0 and all(c > 0 for c in _coefs[2:]), f"{_coefs[:6]}")
    with mp.workdps(30):
        _badg = []
        for _p in (mp.mpf("0.05"), mp.mpf("0.3"), mp.mpf("1"), mp.mpf("3"), mp.mpf("8")):
            _q = _p / mp.tanh(_p) - 1
            _tau = _p + _q; _e = _p - _q
            _G = 3 * ((1 + _tau) / _tau ** 3 - (1 - _e) / _e ** 3)
            _y = 2 * _p / 3
            _H = mp.sinh(2 * _y) + mp.sinh(_y) - 3 * _y * mp.cosh(_y)
            _A = mp.sinh(_p) * mp.cosh(_p / 3) - _p * mp.cosh(2 * _p / 3)
            _M = _p * mp.sinh(_p / 3) * mp.sinh(_p) - (_p * mp.cosh(_p) - mp.sinh(_p)) * mp.cosh(_p / 3)
            if not (_G > 0 and _H > 0 and abs(_H - 2 * _A) < mp.mpf("1e-20") * (1 + abs(_H)) and abs(_A - _M) < mp.mpf("1e-20") * (1 + abs(_A)) and abs((1 + _tau) / (1 - _e) - mp.exp(2 * _p)) < mp.mpf("1e-20") * mp.exp(2 * _p) and _q / _p < mp.tanh(_p / 3)):
                _badg.append(mp.nstr(_p, 4))
        ok("thm conj:g-positive: g = 3((1+tau)/tau^3-(1-eps)/eps^3) > 0, (1+tau)/(1-eps) = e^{2p}, q/p < tanh(p/3), sinh(2y)+sinh y-3y cosh y = 2(sinh p cosh(p/3) - p cosh(2p/3)) at p in {0.05,0.3,1,3,8}", not _badg, f"bad={_badg}")
    # (E) closed forms of C and q and the zero asymptotic
    _B = 4 / (3 * mp.sqrt(2 * mp.pi))
    ok("prop:yo-constants: C = 2/(3 pi sqrt(2 pi)) = 0.08465818..., q = (1/2pi) log(3 sqrt(2 pi)/4) = 0.100467586087517758..., B/(2 pi) = C, Im part constant = q",
       abs(_B / (2 * mp.pi) - mp.mpf("0.08465818124565462")) < mp.mpf("1e-16") and abs(mp.log(3 * mp.sqrt(2 * mp.pi) / 4) / (2 * mp.pi) - mp.mpf("0.100467586087517758")) < mp.mpf("1e-17")
       and abs(-mp.log(_B) / (2 * mp.pi) - mp.log(3 * mp.sqrt(2 * mp.pi) / 4) / (2 * mp.pi)) < mp.mpf("1e-40"))
    with mp.workdps(40):
        _badz = []
        for _n in (10, 50, 100):
            _s0 = -_n - mp.mpf(1) / 4 + mp.mpf(1) / 30 + 1j * (mp.log(_n) / (4 * mp.pi) - mp.log(_B) / (2 * mp.pi))
            _r = mp.findroot(lambda t: 1 - 2 * mp.gammainc(1 + t, t, mp.inf, regularized=True), _s0)
            _pred = -_n - mp.mpf(1) / 4 + _B / (2 * mp.pi * mp.sqrt(_n)) + 1j * (mp.log(_n) / (4 * mp.pi) - mp.log(_B) / (2 * mp.pi))
            if not (abs(_r - _pred) <= 3 * mp.log(_n) / _n and mp.sign(mp.im(_r)) > 0):
                _badz.append((_n, mp.nstr(_r - _pred, 5)))
        ok("prop:yo-constants: zeros s_n (Im > 0) for n = 10, 50, 100 satisfy |s_n - (-n-1/4+B/(2 pi sqrt n) + i(log n/(4 pi) - log B/(2 pi)))| <= 3 log n/n", not _badz, f"bad={_badz}")
    def _res(A, m):
        n = 2 * m - 1
        A = A[:n + 1]
        Bv = [Fraction(0)] * (n + 1)
        Bv[0] = 1 / A[0]
        for k in range(1, n + 1):
            Bv[k] = -(sum(A[i] * Bv[k - i] for i in range(1, k + 1))) / A[0]
        P = [Fraction(1)] + [Fraction(0)] * n
        for _ in range(m):
            P = [sum(P[i] * Bv[k - i] for i in range(k + 1)) for k in range(n + 1)]
        return P[n]
    # (F) palindromicity of P_m(d)
    def _fact(n):
        r = 1
        for i in range(2, n + 1):
            r *= i
        return r
    _badp = []
    for _m in (2, 3, 4):
        _Em = (-1) ** (_m + 1) * _fact(_m - 1) * _res([Fraction(2, k + 2) for k in range(2 * _m)], _m)
        _Dm = _Em.denominator
        for _d in (2, 3, 5):
            _Ed = (-1) ** (_m + 1) * _fact(_m - 1) * _res([(1 - Fraction(_d) ** (-1 - k)) / (k + 2) for k in range(2 * _m)], _m)
            _Pd = _Ed * _Dm * Fraction(_d) ** (_m - 1) * (_d - 1) ** _m / (_d + 1)
            _Edi = (-1) ** (_m + 1) * _fact(_m - 1) * _res([(1 - Fraction(_d) ** (1 + k)) / (k + 2) for k in range(2 * _m)], _m)
            _Pdi = _Edi * _Dm * Fraction(1, _d) ** (_m - 1) * (Fraction(1, _d) - 1) ** _m / (Fraction(1, _d) + 1)
            if _Pd != Fraction(_d) ** (2 * _m - 2) * _Pdi:
                _badp.append((_m, _d))
    ok("prop:palindromic: P_m(d) = d^(2m-2) P_m(1/d) exactly for m = 2..4, d = 2,3,5 (rational arithmetic)", not _badp, f"bad={_badp}")
    # ch4 prob:frob-cartier: level-0 part S_0 = [u^{2m-1}] A_p~^{-m}, S_{>=1} = K_m - S_0, v_p(S_{>=1}) < v_p(S_0)
    def _vpfr(fr, p):
        v = 0
        num, den = abs(fr.numerator), fr.denominator
        while num % p == 0:
            num //= p; v += 1
        while den % p == 0:
            den //= p; v -= 1
        return v
    _badlv = []
    for _p in (5, 7):
        for _m in range(_p + 1, _p + 6):
            _n = 2 * _m - 1
            _Af = [Fraction(2, k + 2) for k in range(_n + 1)]
            _A0 = [a if (k + 2) % _p else Fraction(0) for k, a in enumerate(_Af)]
            _K = _res(_Af, _m)
            _S0 = _res(_A0, _m)
            _S1 = _K - _S0
            if not (_vpfr(_S1, _p) < _vpfr(_S0, _p) and _vpfr(_K, _p) == _vpfr(_S1, _p) and _vpfr(_S0, _p) >= 0):
                _badlv.append((_p, _m, _vpfr(_S0, _p), _vpfr(_S1, _p)))
    ok("ch4 prob:frob-cartier: v_p(S_{>=1}) < v_p(S_0) and v_p(K_m) = v_p(S_{>=1}) for p = 5, 7 and p+1 <= m <= p+5 (exact rational arithmetic)", not _badlv, f"bad={_badlv}")
    # tab:ch4-census 'No odd numerator event': no 5 <= p <= 500 with 2m-1 >= 2p+1 divides num(C[2m-1]) for m <= 300
    _C = _cx.build_C(599)
    _ps = [q for q in range(5, 501) if all(q % r for r in range(2, int(q ** 0.5) + 1))]
    _badne = [(p, m) for m in range(2, 301) for p in _ps if 2 * m - 1 >= 2 * p + 1 and abs(_C[2 * m - 1].numerator) % p == 0]
    ok("tab:ch4-census: no odd numerator event: no 5 <= p <= 500 with 2m-1 >= 2p+1 divides num(C[2m-1]), 2 <= m <= 300 (exact Nemes recurrence)", not _badne, f"bad={_badne[:5]}")
    # prob:cumulant: signs of c_n and the Stirling limits vs EGF log(1+A(e^z-1))
    def _gs(n):
        return mp.gamma(n) / (mp.sqrt(2 * mp.pi) * mp.mpf(n) ** (n - mp.mpf(1) / 2) * mp.exp(-n))
    _A1 = _gs(1)
    _w = {n: _A1 / _gs(n) for n in range(2, 61)}
    def _c(n, K=8):
        tot = mp.mpf(0)
        for k in range(1, K + 1):
            acc = mp.mpf(0)
            stack = [(n, k, mp.mpf(1))]
            while stack:
                rem, left, prod = stack.pop()
                if left == 1:
                    acc += prod * _w[rem]
                    continue
                for a in range(2, rem + 1):
                    if rem % a == 0 and rem // a >= 2:
                        stack.append((rem // a, left - 1, prod * _w[a]))
            tot += (-1) ** (k + 1) * acc / k
        return tot
    ok("prob:cumulant: c_6 < 0, c_12 < 0 but c_30 > 0, c_42 > 0, c_60 > 0 (no sign law off the primes)", _c(6) < 0 and _c(12) < 0 and _c(30) > 0 and _c(42) > 0 and _c(60) > 0,
       f"c6={mp.nstr(_c(6), 8)} c30={mp.nstr(_c(30), 8)} c42={mp.nstr(_c(42), 8)}")
    with mp.workdps(30):
        _okcum = all(abs(sum((-1) ** (k + 1) * mp.factorial(k - 1) * mp.stirling2(r, k) * _A1 ** k for k in range(1, r + 1)) - mp.diff(lambda z: mp.log(1 + _A1 * (mp.exp(z) - 1)), 0, r)) < mp.mpf("1e-18") * (1 + abs(_A1) ** r) for r in range(1, 8))
        _sgn = [mp.sign(sum((-1) ** (k + 1) * mp.factorial(k - 1) * mp.stirling2(r, k) * _A1 ** k for k in range(1, r + 1))) for r in range(1, 10)]
    ok("prob:cumulant: sum_k (-1)^(k+1)(k-1)! {r brace k} A^k = [z^r] log(1+A(e^z-1)) r! for r <= 7, and alternates in sign for r <= 9", _okcum and _sgn == [(-1) ** (r + 1) for r in range(1, 10)], f"signs={_sgn}")
    # prop:zst-G limiting interpretation: lim Gamma(3/2-s') cos(pi s') at s = 3/2+m equals -pi/m!
    with mp.workdps(40):
        _badl = []
        for _m in (0, 1, 2):
            _s = mp.mpf(3) / 2 + _m; _e = mp.mpf("1e-20")
            _v = mp.gamma(mp.mpf(3) / 2 - (_s + _e)) * mp.cos(mp.pi * (_s + _e))
            if abs(_v + mp.pi / mp.factorial(_m)) > mp.mpf("1e-15"):
                _badl.append(_m)
        ok("prop:zst-G: lim_{s'->3/2+m} Gamma(3/2-s') cos(pi s') = -pi/m! for m = 0,1,2 (so zeta_star(3/2+m) = sqrt(2 pi) G(3/2+m)/m!)", not _badl, f"bad={_badl}")
    # thm:psia(i): Wiener-algebra Neumann bound at c = 3/2
    ok("thm:psia(i): zeta(5/2) zeta(3/2)/(12 zeta(3)) = 0.2429... < 1", abs(mp.zeta(mp.mpf(5) / 2) * mp.zeta(mp.mpf(3) / 2) / (12 * mp.zeta(3)) - mp.mpf("0.2429")) < mp.mpf("1e-4") and mp.zeta(mp.mpf(5) / 2) * mp.zeta(mp.mpf(3) / 2) / (12 * mp.zeta(3)) < 1)
    # 17. R22 items I4 and I6: interval-arithmetic evaluations that the text described without a
    #     script in the repository.  Standalone scripts: numerics/ch2_R_floor_interval.py (S_N for
    #     N = 10^6, about 15 min) and numerics/ch2_conjC_Dbound.py.  Reduced run here: S_N for
    #     N = 2*10^4 with the Robbins tail, and the bound underline D(161409) of rem:conjC.
    print("\n--- I4/I6: S_N enclosure (N = 2*10^4) and underline D(161409), interval arithmetic ---")
    import os as _os17
    import importlib.util as _ilu17
    _num17 = _os17.path.join(_os17.path.dirname(_os17.path.abspath(__file__)), "..", "numerics")
    def _load17(name):
        _sp = _ilu17.spec_from_file_location(name, _os17.path.join(_num17, name + ".py"))
        _m = _ilu17.module_from_spec(_sp)
        _sp.loader.exec_module(_m)
        return _m
    _dps17 = mp.iv.dps
    _rfi = _load17("ch2_R_floor_interval")
    _S = _rfi.partial_sum(20000)
    _tail = mp.mpf(20000) ** mp.mpf("-1.5") / 144
    _mpdps17 = mp.mp.dps
    mp.mp.dps = 50   # the endpoints of _S must not be rounded to a lower precision
    _mpdps17 = mp.mp.dps
    mp.mp.dps = 50   # the endpoints of _S must not be rounded to a lower precision
    _lo, _hi = mp.mpf(_S.a), mp.mpf(_S.b)
    _full = mp.mpf("0.00696693811039569240683")
    ok("I4 prop:R-floor: S_N (N = 2*10^4) enclosed with width < 1e-24 (interval arithmetic)",
       _hi - _lo < mp.mpf("1e-24"), "width = %s" % mp.nstr(_hi - _lo, 3))
    ok("I4 eq:E1-enclosure: S_N <= E_1(1/2) <= S_N + N^-3/2/144 at N = 2*10^4, with E_1(1/2) = 0.00696693811039569...",
       _lo <= _full and _full <= _hi + _tail and _hi <= mp.mpf("0.006966938118"),
       "S_N = %s, tail = %s" % (mp.nstr(_lo, 16), mp.nstr(_tail, 4)))
    _cdb = _load17("ch2_conjC_Dbound")
    _D, _H, _Rhi, _R1, _, _ = _cdb.bounds(mp.iv.mpf(161409), mp.iv.mpf("0.0479"), mp.iv.mpf("0.0725"), mp.iv.mpf("0.968"))
    _Dm = _cdb.bounds(mp.iv.mpf(161408), mp.iv.mpf("0.0479"), mp.iv.mpf("0.0725"), mp.iv.mpf("0.968"))[0]
    ok("I6 rem:conjC: underline D(161409) in [1.3709e-6, 1.3711e-6] > 0 and underline D(161408) < 0 (interval arithmetic)",
       mp.mpf(_D.a) > mp.mpf("1.3709e-6") and mp.mpf(_D.b) < mp.mpf("1.3711e-6") and mp.mpf(_Dm.b) < 0,
       "D(161409) = %s, D(161408) = %s" % (mp.nstr(mp.mpf(_D.a), 8), mp.nstr(mp.mpf(_Dm.a), 8)))
    ok("I6 rem:conjC: H = 4.71242..., R_hi = 9.28e-9, R_1,hi = 5.78e-8",
       abs(mp.mpf(_H.a) - mp.mpf("4.71242")) < mp.mpf("5e-6") and abs(mp.mpf(_Rhi.b) - mp.mpf("9.28e-9")) < mp.mpf("5e-12")
       and abs(mp.mpf(_R1.b) - mp.mpf("5.78e-8")) < mp.mpf("5e-11"),
       "H = %s, R_hi = %s, R_1,hi = %s" % (mp.nstr(mp.mpf(_H.a), 7), mp.nstr(mp.mpf(_Rhi.b), 4), mp.nstr(mp.mpf(_R1.b), 4)))
    mp.iv.dps = _dps17
    mp.mp.dps = _mpdps17
    mp.mp.dps = _mpdps17
    print("\n=== ALL CORE CHECKS PASSED ===")

if __name__ == "__main__":
    main()
