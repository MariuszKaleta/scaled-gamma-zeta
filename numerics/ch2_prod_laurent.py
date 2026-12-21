"""Laurent coefficients of zeta(s) zst(s) at s = 1, 0, -1, -2, -3, -4 (Chapter 2, Section 2.9).

zst(s) is evaluated through the finite-J ladder zst_J with J = 6 (exact inverse-Stirling
coefficients d_0..d_6, tail summed by mpmath's nsum), and the Laurent coefficients are obtained by
series_coeffs (symmetric sample points around the pole, 70-digit working precision).

Numbers of the text reproduced here:
  Proposition prop:divisor-ladder:
    double pole 1/(s-1)^2 + b/(s-1) at s = 1 with b = gamma + gamma*_0 = 1.0237264396...,
    simple pole at s = 0 of residue 1/24 with constant term
        A = zeta(0) c_{zst,0} - zeta'(0)/12 = 0.3465246189...                 (eq:divisor-A)
    residue d_2 zeta(-1) = -1/3456 at s = -1, residue d_4 zeta(-3) = -1.9123e-6 at s = -3,
    value d_3 zeta'(-2) = -8.1642e-5 at s = -2, value d_5 zeta'(-4) = -6.2596e-6 at s = -4.
  Theorem thm:divisor-star(iv): the first term of the residue series is d_2 zeta(-1)/(1-2) x^{-1}
    = x^{-1}/3456.
Usage:  python ch2_prod_laurent.py
"""
import os
import sys
import time
from mpmath import mp

sys.stdout.reconfigure(encoding="utf-8")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ch2_prod_lib import series_coeffs, dcoef, zst_J

mp.dps = 40
t0 = time.time()
dj = [mp.mpf(v) for v in dcoef(6)]
F = lambda s: mp.zeta(s) * zst_J(s, dj)

# (s0, pole order): the product has a double pole at s = 1, simple poles at s = 0, -1, -3 and is
# regular at s = -2, -4 (Proposition prop:divisor-ladder)
for s0, p in [(1, 2), (0, 1), (-1, 1), (-2, 0), (-3, 1), (-4, 0)]:
    c = series_coeffs(F, s0, p, 4)
    print("s0=%d (pole order %d):" % (s0, p), {i: mp.nstr(v, 12) for i, v in c.items() if i <= 0}, flush=True)

b = mp.euler + mp.mpf('0.446510774695811106')
A = -mp.zeta(0, derivative=1) / 12 + mp.zeta(0) * mp.mpf('-0.5398928156574044')
print("closed forms: b = gamma + gamma*_0 =", mp.nstr(b, 15))
print("             A = zeta(0) c_{zst,0} - zeta'(0)/12 =", mp.nstr(A, 15))
print("             1/24 =", mp.nstr(mp.mpf(1) / 24, 15), "  -1/3456 =", mp.nstr(-mp.mpf(1) / 3456, 15))
print("             d_2 zeta(-1) =", mp.nstr(dj[2] * mp.zeta(-1), 15), " d_4 zeta(-3) =", mp.nstr(dj[4] * mp.zeta(-3), 12))
print("             d_3 zeta'(-2) =", mp.nstr(dj[3] * mp.diff(mp.zeta, -2), 12), " d_5 zeta'(-4) =", mp.nstr(dj[5] * mp.diff(mp.zeta, -4), 12))
c = series_coeffs(mp.zeta, 1, 1, 4)
print("zeta at 1:", {i: mp.nstr(v, 15) for i, v in c.items()}, mp.nstr(mp.euler, 15))
print("time %.1fs" % (time.time() - t0))
# end
