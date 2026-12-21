"""Heat kernel D_*(v) of zeta zst and the Mellin-product kernel Q(v); numerical verification
(Chapter 2, Section 2.9: Theorem thm:divisor-heat, Theorem thm:divisor-mellin, Remark rem:divisor-mellin-status).
numpy/scipy float64 + mpmath (25 digits; zst through the J = 8 ladder of ch2_prod_lib).

  D_*(v) = sum_d w(d)/(e^{dv}-1) = sum_n sigma_*(n) e^{-nv};   (1/Gamma(s)) int_0^inf v^{s-1} D_*(v) dv = zeta(s) zst(s)
  Q(v) = int_0^1 h(w)^{-3/2}/(e^{v/h(w)}-1) dw = v^{-1/2} int_0^inf rho(v/u) u^{-1/2}/(e^u-1) du,  rho the density of
  Proposition prop:zst-G (rho(t) dt = dw, t = h(w));
         sqrt(2pi)/(Gamma(s) Gamma(s-1/2)) int_0^inf v^{s-1} Q(v) dv = zeta(s) zst(s)      (formal identity, verified)
  Small-v asymptotics (eq:divisor-Q-asym):
         Q(v) = (log(1/v) + kappa)/(sqrt2 v) + c_{1/2} v^{-1/2} + O(log(1/v)),
         kappa = gamma*_0 - gamma - 2 log 2,   c_{1/2} = -(2/3) sqrt(pi) zeta(1/2).

Numbers of the text reproduced here (Remark rem:divisor-mellin-status):
  agreement of the two integral representations of Q at v = 1/2, 1, 3 (to ~1e-31),
  sqrt2 v Q(v) - log(1/v) = -0.828, -1.283, -1.441, -1.493 at v = 10^-1 .. 10^-4,
  (Q(v) - (log(1/v)+kappa)/(sqrt2 v)) sqrt(v) = 1.540, 1.653, 1.698, 1.716,
  kappa = -1.5169992513..., c_{1/2} = 1.7256073152...,
  Mellin-product identity: the direct quadrature of int_0^inf v^{s-1} Q(v) dv (ch2_prod_mellin.py) is the evaluation
  quoted in the text (s = 2: absolute difference ~2.7e-5, relative ~1.0e-5; s = 3 slow).  The split evaluation used
  here (quadrature above v0 = 0.1, closed form below v0) is faster but less accurate: about 2e-3 (relative 8e-4) at
  s = 2 and 1.5e-2 (relative 1e-2) at s = 3, which does not reproduce the quoted 2.7e-5; the s = 3 part is the slow
  one (several nested quadratures; "python ch2_prod_heat_kernel.py 0" skips it).
  heat-kernel identity at s = 2, 3: difference ~3e-16.
Usage:  python ch2_prod_heat_kernel.py [s3]      (s3 = 0 skips the Mellin-product check at s = 3; default 1)
"""
import os
import sys
import time
import numpy as np
from scipy.special import gammainc, gammaincc
from mpmath import mp

sys.stdout.reconfigure(encoding="utf-8")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ch2_prod_lib import w_array, zst_fast

mp.dps = 25
t0 = time.time()
Z = lambda s: mp.zeta(s) * zst_fast(s)
N = 2 * 10 ** 5
w = w_array(N)
nf = np.arange(1, N + 1, dtype=np.float64)


def sieve(M):
    sig = np.zeros(M + 1)
    for d in range(1, M + 1):
        sig[d::d] += w[d - 1]
    return sig[1:]


def Dstar(v):
    if v >= 0.5:
        M = int(50 / v) + 5
        return float(np.dot(sieve(M), np.exp(-np.arange(1, M + 1) * v)))
    dmax = int(50 / v) + 5
    return float(np.dot(w[:dmax], 1 / np.expm1(nf[:dmax] * v)))


print("(c) the two series for D_*(v)", flush=True)
for v in [0.05, 0.3, 0.5, 1.0, 2.0, 5.0]:
    a = float(np.dot(sieve(int(50 / v) + 5), np.exp(-np.arange(1, int(50 / v) + 6) * v)))
    dmax = int(50 / v) + 5
    b_ = float(np.dot(w[:dmax], 1 / np.expm1(nf[:dmax] * v)))
    print("   v=%5.2f  sigma-series=%.15f  w-series=%.15f  diff=%.1e" % (v, a, b_, a - b_), flush=True)


def mellin_D(s, v0=0.1):
    """int_0^inf v^{s-1}D_*(v)dv by Fubini, split at v0:
       A (v>=v0): Gamma(s) sum_n sigma_*(n) n^{-s} Q(s, n v0);
       B (v<v0):  Gamma(s) sum_{d,m} w(d)(dm)^{-s} P(s, dm v0) = Gamma(s) [zeta zst(s) - sum_{dm<=N0} w(d)(dm)^{-s} Q(s,dm v0)],
       with P(s,z) = 1 - Q(s,z), Q(s,z) <= e^{-z}, N0 = 60/v0."""
    M = int(60 / v0) + 5
    n = np.arange(1, M + 1, dtype=np.float64)
    A = float(np.dot(sieve(M) * n ** (-s), gammaincc(s, n * v0)))
    N0 = int(60 / v0)
    d = nf[:N0]
    dm = d[:, None] * nf[None, :N0]
    B = float(Z(s)) - float(np.sum(w[:N0][:, None] * dm ** (-s) * gammaincc(s, dm * v0)))
    return mp.gamma(s) * (A + B), A, B


print("(c) Mellin identity (1/Gamma(s)) int v^{s-1} D_*(v) dv = zeta(s) zst(s):", flush=True)
for s in [3.0, 2.0]:
    I, A, B = mellin_D(s)
    lhs = I / mp.gamma(s)
    print("   s=%g:  lhs = %s\n          rhs = %s\n          diff = %s   (parts A=%.12f B=%.3e)" % (s, mp.nstr(lhs, 25), mp.nstr(Z(s), 25), mp.nstr(lhs - Z(s), 3), mp.re(A), mp.re(B)), flush=True)
for s in [2.0]:
    v0 = 0.5
    q = mp.quad(lambda v: v ** (s - 1) * Dstar(float(v)), [v0, 1, 2, 5, 10, 30])
    M = int(60 / v0) + 5; n = np.arange(1, M + 1, dtype=np.float64)
    cf = mp.gamma(s) * float(np.dot(sieve(M) * n ** (-s), gammaincc(s, n * v0)))
    print("   quadrature check of int_{1/2}^inf v^{s-1}D_*(v)dv at s=2: quad = %s  closed = %s  diff = %s" % (mp.nstr(q, 20), mp.nstr(cf, 20), mp.nstr(q - cf, 3)), flush=True)
print("   time %.1fs" % (time.time() - t0), flush=True)

# ------------------------- (f) kernel Q -------------------------
def h(w_):
    """h(w) = -w - log(1-w) = sum_{n>=2} w^n/n, 0 < w < 1.  For small w the logarithm form loses all
    significant digits (cancellation of two numbers of size w to leave ~w^2/2), so the series is used."""
    if w_ < mp.mpf('1e-12'):
        return w_ ** 2 * (mp.mpf(1) / 2 + w_ * (mp.mpf(1) / 3 + w_ * (mp.mpf(1) / 4 + w_ / 5)))
    return -w_ - mp.log(1 - w_)
def rho(t):
    W = mp.lambertw(-mp.exp(-1 - t))
    return -W / (1 + W)
def Q_w(v):
    def integrand(w_):
        if w_ <= 0 or w_ >= 1:
            return mp.mpf(0)
        hh = h(w_)
        return hh ** mp.mpf('-1.5') / mp.expm1(v / hh)
    return mp.quad(integrand, [0, mp.mpf('0.5'), mp.mpf('0.9'), mp.mpf('0.99'), 1])
def Q(v):
    return v ** mp.mpf('-0.5') * mp.re(mp.quad(lambda u: rho(v / u) * u ** mp.mpf('-0.5') / mp.expm1(u), [0, 1, 3, 10, 50, mp.inf]))
print("\n(f) the two integral representations of Q(v)", flush=True)
for v in [mp.mpf('0.5'), mp.mpf(1), mp.mpf(3)]:
    a, b_ = Q_w(v), Q(v)
    print("   v=%s: Q_w = %s   Q_rho = %s   diff = %s" % (v, mp.nstr(a, 18), mp.nstr(b_, 18), mp.nstr(a - b_, 3)), flush=True)
print("   time %.1fs" % (time.time() - t0), flush=True)


def mellin_Q(s, v0=0.1):
    """int_0^inf v^{s-1} Q(v) dv = int_{v0}^inf v^{s-1}Q(v)dv (quadrature)
       + Gamma(s) int_0^1 h(w)^{s-3/2} [sum_{m<=k} m^{-s} P(s, m v0/h) + sum_{m>k} m^{-s}] dw,  k = 60 h/v0 (P ~ 1 beyond k)."""
    A = mp.quad(lambda v: v ** (s - 1) * Q(v), [v0, mp.mpf('0.3'), 1, 3, 10, 30])
    def inner(w_):
        if w_ <= 0 or w_ >= 1:
            return mp.mpf(0)
        hh = float(h(w_))
        k = max(int(60 * hh / v0), 1)
        mm = np.arange(1, k + 1, dtype=np.float64)
        return mp.mpf(float(np.sum(mm ** (-float(s)) * gammainc(float(s), mm * v0 / hh))) + 1 / ((float(s) - 1) * k ** (float(s) - 1)))
    B = mp.gamma(s) * mp.quad(lambda w_: h(w_) ** (s - mp.mpf('1.5')) * inner(w_), [0, mp.mpf('0.5'), mp.mpf('0.9'), mp.mpf('0.99'), 1])
    return A + B, A, B
print("(f) Mellin-product identity  sqrt(2pi)/(Gamma(s)Gamma(s-1/2)) int v^{s-1}Q(v)dv = zeta(s) zst(s):", flush=True)
s3 = (sys.argv[1] if len(sys.argv) > 1 else "1") != "0"
for s in ([mp.mpf(2), mp.mpf(3)] if s3 else [mp.mpf(2)]):
    I, A, B = mellin_Q(s)
    lhs = mp.re(mp.sqrt(2 * mp.pi) / (mp.gamma(s) * mp.gamma(s - mp.mpf('0.5'))) * I)
    print("   s=%s: lhs = %s\n           rhs = %s\n           diff = %s   (A=%.10f, B=%.10f)" % (s, mp.nstr(lhs, 22), mp.nstr(Z(s), 22), mp.nstr(lhs - Z(s), 3), mp.re(A), mp.re(B)), flush=True)
    print("   time %.1fs" % (time.time() - t0), flush=True)

kappa = mp.mpf('0.446510774695811106') - mp.euler - 2 * mp.log(2)
c_half = -mp.mpf(2) / 3 * mp.sqrt(mp.pi) * mp.zeta(mp.mpf('0.5'))
print("(f) small-v asymptotics: Q(v) = (log(1/v)+kappa)/(sqrt2 v) + c_{1/2} v^{-1/2} + O(log(1/v));  kappa = %s,  c_{1/2} = %s" % (mp.nstr(kappa, 15), mp.nstr(c_half, 15)), flush=True)
for v in [mp.mpf('0.1'), mp.mpf('0.01'), mp.mpf('0.001'), mp.mpf('0.0001')]:
    q = Q(v)
    k_app = q * v * mp.sqrt(2) - mp.log(1 / v)
    nxt = (q - (mp.log(1 / v) + kappa) / (mp.sqrt(2) * v)) * mp.sqrt(v)
    nxt2 = (q - (mp.log(1 / v) + kappa) / (mp.sqrt(2) * v) - c_half / mp.sqrt(v)) * 12 * mp.sqrt(2) / mp.log(1 / v)
    print("   v=%s  Q=%.12f   sqrt2 v Q - log(1/v) = %.8f  (kappa=%.8f)\n            (Q-1st) sqrt(v) = %.6f (c_half=%.6f)   12sqrt2 (Q-1st-2nd)/log(1/v) = %.6f" % (
        v, q, k_app, kappa, nxt, c_half, nxt2), flush=True)
print("time %.1fs" % (time.time() - t0))
# end
