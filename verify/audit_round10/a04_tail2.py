# a04_tail2.py -- follow-up numerics for ch1 lines 529-950 (radius of rem:chain-verdict, eq:rho-full limits)
import os
import mpmath as mp

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "a04_tail2.txt")
buf = []


def P(*a):
    s = " ".join(str(x) for x in a)
    print(s)
    buf.append(s)


mp.mp.dps = 60
# C[n] via eq:Cn-rec in high precision
NMAX = 160
C = [mp.mpf(1)]
for n in range(1, NMAX + 1):
    S = mp.fsum(C[k] * C[n - k] / (k + 1) for k in range(1, n))
    C.append((n + 1) / (n + 2) * (C[n - 1] / n - S))
P("C[7] =", mp.nstr(C[7], 12), " exact 1/25515 =", mp.nstr(mp.mpf(1) / 25515, 12))

P("\n=== rem:chain-verdict: radius of sum_i C[2i-1]/2 z^i ===")
for m in [10, 20, 40, 80]:
    a = abs(C[2 * m - 1] / 2) ** (1 / mp.mpf(m))
    P(f"  m={m}: |C[2m-1]/2|^(1/m) = {mp.nstr(a, 8)}   1/(4pi) = {mp.nstr(1 / (4 * mp.pi), 8)}")
for m in [10, 20, 40, 80]:
    E = mp.factorial(m - 1) * 2 ** m * abs(C[2 * m - 1])
    law = mp.sqrt(2) * (2 * mp.pi) ** (-m) * m ** (-mp.mpf(1) / 2)
    P(f"  m={m}: |E(m)/(m-1)!|^(1/m) = {mp.nstr(E ** (1 / mp.mpf(m)), 8)}   1/(2pi) = {mp.nstr(1 / (2 * mp.pi), 8)}"
      f"   E/law = {mp.nstr(E / law, 6)}")

P("\n=== eq:rho-full limits ===")
tau = lambda x: -1 - mp.lambertw(-mp.exp(-1 - x), -1)
eps = lambda x: 1 + mp.lambertw(-mp.exp(-1 - x), 0)
rho_even = lambda x: 1 / tau(x) + 1 / eps(x)
rho_odd = lambda x: 2 + 1 / tau(x) - 1 / eps(x)
for x in [mp.mpf('1e-2'), mp.mpf('1e-4'), mp.mpf('1e-6')]:
    P(f"  x={x}: rho_even={mp.nstr(rho_even(x), 10)} sqrt(2/x)={mp.nstr(mp.sqrt(2 / x), 10)} ratio={mp.nstr(rho_even(x) / mp.sqrt(2 / x), 8)}"
      f"   rho_odd={mp.nstr(rho_odd(x), 10)}")
for x in [10, 100, 1000]:
    P(f"  x={x}: rho_even={mp.nstr(rho_even(x), 12)} rho_odd={mp.nstr(rho_odd(x), 12)} rho_full={mp.nstr(rho_even(x) + rho_odd(x), 12)}"
      f"  1/tau={mp.nstr(1 / tau(x), 10)} 1/(x+log x)={mp.nstr(1 / (x + mp.log(x)), 10)}")

P("\n=== line 793 chain at x=0.5 (|x|<2pi) ===")
x = mp.mpf('0.5')
H = (tau(x) - eps(x)) / 2
Hp = mp.diff(lambda t: (tau(t) - eps(t)) / 2, x)
S = mp.fsum(C[2 * k + 1] / (2 * (k + 1)) * (2 * x) ** (k + 1) for k in range(60))
dS = mp.fsum(C[2 * k + 1] * (2 * x) ** k for k in range(60))
P(f"  H={mp.nstr(H, 12)} series={mp.nstr(S, 12)}; H'={mp.nstr(Hp, 12)} d/dx(series)={mp.nstr(dS, 12)}"
  f" rho_odd={mp.nstr(rho_odd(x), 12)} 2*dS={mp.nstr(2 * dS, 12)}")

with open(OUT, "w", encoding="utf-8") as fh:
    fh.write("a04_tail2.py -- report\n" + "\n".join(buf) + "\n")
