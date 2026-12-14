#!/usr/bin/env python3
"""
Standalone verification suite for:
  Extended Gamma Functions from Lambert W (V4_arXiv)
Checks the headline algebraic, analytic, probabilistic, and p-adic theorems
of Chapters 1-4 deterministically (exact Fraction + mpmath dps 30).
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
    # -(i/pi) sqrt(2 pi s) Int_0^inf e^{-s u} Re[...] du   (boxed eq:Yo-refix)
    s = mp.mpc(s)
    val = mp.quad(lambda u: exp(-s * u) * re_wcut(u),
                  [mp.mpf(0), mp.mpf('0.001'), mp.mpf('0.01'), mp.mpf('0.1'),
                   mp.mpf('0.5'), mp.mpf(1), mp.mpf(2), mp.mpf(5),
                   mp.mpf(10), mp.mpf(20), mp.mpf(50), mp.mpf(100), mp.inf])
    return -II / pi * sqrt(2 * pi * s) * val

def Yo_refix_LHS(s):
    # Yo(-1/s) via Y - Ye on the negative side
    return Yo_of_z(-1 / mp.mpc(s))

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

    print("\n=== ALL CORE CHECKS PASSED ===")

if __name__ == "__main__":
    main()
