# -*- coding: utf-8 -*-
"""
a02_rho_check.py -- Round-10 audit, rem:branch-parity-credit (ch1_master.tex line 189).

Ramanujan's theta_n := (e^n/2 - sum_{k<n} n^k/k!) * n!/n^n  has the asymptotic
theta_n ~ sum_{r>=0} rho_r n^{-r}  (rho_0 = 1/3; Ramanujan Entry 48).
Here rho_0..rho_3 are extracted numerically by solving a small linear system at large n and
compared with the coefficients of U(z) = 1 + X + O = sum_j c_j z^{j/2} of eq:W-puiseux,
     [z^{r+1/2}]U = c_{2r+1} = C[2r]/(2r+1) 2^{r+1/2},   [z^{r+1}]U = c_{2r+2} = C[2r+1]/(2(r+1)) 2^{r+1},
multiplied by the normalising factors printed in the remark,
     (2r+1)!!/2^{(2r+1)/2}   (Stirling alpha_r),   -(2r+2)!!/2^{(2r+2)/2}   (Ramanujan rho_hat_r = rho_r - 1_{r=0}).
Pure mpmath/sympy; nothing in the repository is modified.
"""
import io
import mpmath as mp
import sympy as sp
from sympy import Rational as R

mp.mp.dps = 60
out = io.StringIO()


def P(*a):
    print(*a)
    print(*a, file=out)


def theta(n):
    n = int(n)
    S = mp.fsum([mp.mpf(n) ** k / mp.factorial(k) for k in range(n)])
    return (mp.e ** n / 2 - S) * mp.factorial(n) / mp.mpf(n) ** n


# theta(n) = rho_0 + rho_1/n + rho_2/n^2 + ... ; solve for rho_0..rho_3 at large n
for Ns in ([2000, 4000, 8000, 16000], [3000, 6000, 12000, 24000]):
    A = mp.matrix([[mp.mpf(1) / n ** r for r in range(4)] for n in Ns])
    rho = mp.lu_solve(A, mp.matrix([theta(n) for n in Ns]))
    P("Ramanujan rho_0..rho_3 from theta_n at n = %s:" % Ns, [mp.nstr(rho[r], 22) for r in range(4)])

C = [R(1), R(2, 3), R(1, 12), R(-2, 135), R(1, 864), R(1, 2835), R(-139, 777600), R(1, 25515)]
dfact = lambda k: sp.factorial2(k) if k > 0 else R(1)
alpha = [R(1), R(1, 12), R(1, 288), R(-139, 51840)]
P()
P("r : (2r+1)!!/2^{(2r+1)/2} [z^{r+1/2}]U : alpha_r : -(2r+2)!!/2^{(2r+2)/2} [z^{r+1}]U : rho_r - 1_{r=0} (numeric)")
ok = True
for r in range(0, 4):
    cot = C[2 * r] / (2 * r + 1) * 2 ** (r + sp.Rational(1, 2))
    cev = C[2 * r + 1] / (2 * (r + 1)) * 2 ** (r + 1)
    a_val = sp.simplify(dfact(2 * r + 1) / 2 ** (r + sp.Rational(1, 2)) * cot)
    rho_hat = sp.simplify(-dfact(2 * r + 2) / 2 ** (r + 1) * cev)
    num = rho[r] - (1 if r == 0 else 0)
    # 4-point Richardson on a doubling grid loses ~3-4 digits per order; r=3 is only good to ~1e-6
    tol = mp.mpf('1e-7') if r < 3 else mp.mpf('1e-6')
    ok &= (a_val == alpha[r]) and abs(mp.mpf(sp.N(rho_hat, 30)) - num) < tol
    P(f"{r} : {a_val} : {alpha[r]} : {rho_hat} = {mp.nstr(mp.mpf(sp.N(rho_hat, 30)), 18)} : {mp.nstr(num, 18)}"
      f"   diff = {mp.nstr(mp.mpf(sp.N(rho_hat, 30)) - num, 4)}")
P("normalising factors printed in rem:branch-parity-credit reproduce alpha_r and rho_hat_r:", ok)
P("rho_0 (numeric) =", mp.nstr(rho[0], 15), " ; rho_0 - 1 =", mp.nstr(rho[0] - 1, 15), " (printed -2/3)")

with open(__file__.replace('.py', '.txt'), 'w', encoding='utf-8') as fh:
    fh.write(out.getvalue())
out.close()
