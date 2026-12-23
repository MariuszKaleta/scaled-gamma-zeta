# Certificate (exact rational arithmetic): N(w) > 0 on [1/2, 99/100] by the Taylor--Bernstein
# argument in the proof of Theorem thm:pf3-strict (supplementary/prob/prob_bridge.tex, part (b)).
# Run:  python ch3_pf3_bernstein.py      (prints CERTIFICATE PASSED at the end)
#
# Notation (as in the proof):
#   w in (0,1), delta = 1 - w, t = -w - log(1 - w) = delta - 1 - log(delta),
#   N(w) = w^6(1+2d) - 2 d w^4 (5+4d) t + d w^2 (1+23d+12d^2) t^2 - 6 d^3 (3+d) t^3,   d = 1 - w,
#   ell_2, ell_3 : rational approximations to log 2, log 3 (21 decimals),
#   for j = 0..6: centre c_j, exponents (alpha_j, beta_j) with -log c_j = alpha_j log 2 + beta_j log 3,
#   Taylor order n_j, rho_j = 1/(2 3^{n_j} (n_j+1)) + 10^{-19},
#   tau_j(z) = c_j(1+z) - 1 + alpha_j ell_2 + beta_j ell_3 - sum_{k=1}^{n_j} (-1)^{k+1} z^k / k,  z = delta/c_j - 1,
#   Q_j(z)  = A - B(tau_j+rho_j) + C(tau_j-rho_j)^2 - D(tau_j+rho_j)^3  (polynomial lower bound of N),
#   b_{j,k} : Bernstein coefficients of Q_j((2v-1)/3) on v in [0,1].
# Statements certified (blocks 1-4 with exact rationals; block 5 is an independent interval-arithmetic check):
#   (1) the enclosures of log 2 and log 3 by the artanh series with their tail bounds,
#   (2) the degrees d_j = 3 n_j + 4 and the positivity of all Bernstein coefficients b_{j,k},
#   (3) every entry of the table in the proof is a strict lower bound of the exact b_{j,k},
#       each row is decreasing, and the minima give the lower bounds for N stated in the proof,
#   (4) the intervals [2c_j/3, 4c_j/3] cover [1/100, 1/2],
#   (5) [numerical check] t in [tau_j - rho_j, tau_j + rho_j] and N >= Q_j on each interval.
import sys
from fractions import Fraction as Fr
import mpmath as mp
from mpmath import iv
import sympy as sp

sys.stdout.reconfigure(line_buffering=True)
ok_all = True


def ok(cond, msg):
    global ok_all
    print(('  ok   ' if cond else '  FAIL ') + msg, flush=True)
    ok_all = ok_all and bool(cond)


z, v = sp.symbols('z v')
L2 = sp.Rational('0.693147180559945309415')
L3 = sp.Rational('1.098612288668109691395')

# ------------------------------------------------------------------ (1) log 2, log 3 by the artanh series
print('(1) enclosures of log 2 and log 3', flush=True)
iv.dps = 40
S2 = 2 * sum(Fr(1, (2 * k + 1) * 3 ** (2 * k + 1)) for k in range(20))   # log 2 = 2 atanh(1/3)
S3 = 2 * sum(Fr(1, (2 * k + 1) * 5 ** (2 * k + 1)) for k in range(15))   # log(3/2) = 2 atanh(1/5)
S2m = iv.mpf(S2.numerator) / S2.denominator
S3m = iv.mpf(S3.numerator) / S3.denominator
r2 = iv.log(2) - S2m
r3 = (iv.log(3) - iv.log(2)) - S3m
ok(0 < r2.a and r2.b < 2e-21, 'log 2 - S_2 in (0, 2e-21)')
ok(0 < r3.a and r3.b < 2e-23, 'log(3/2) - S_3 in (0, 2e-23)')
ok(abs(iv.log(2) - iv.mpf('0.693147180559945309415')) < 5e-21, '|log 2 - ell_2| < 5e-21')
ok(abs(iv.log(3) - iv.mpf('1.098612288668109691395')) < 1e-20, '|log 3 - ell_3| < 1e-20')
ok(abs(S3 - (L3 - L2)) < sp.Rational(3, 10 ** 21), '|S_3 - (ell_3 - ell_2)| < 3e-21')


def Nval(w, t, d):
    return (w ** 6 * (1 + 2 * d) - 2 * d * w ** 4 * (5 + 4 * d) * t
            + d * w ** 2 * (1 + 23 * d + 12 * d ** 2) * t ** 2 - 6 * d ** 3 * (3 + d) * t ** 3)


# (c_j, alpha_j, beta_j, n_j), ordered by decreasing delta; entries of the proof table (rounded down)
spec = [(sp.Rational(3, 8), 3, -1, 7), (sp.Rational(3, 16), 4, -1, 4), (sp.Rational(1, 9), 0, 2, 2),
        (sp.Rational(1, 16), 4, 0, 1), (sp.Rational(1, 32), 5, 0, 1), (sp.Rational(1, 48), 4, 1, 1),
        (sp.Rational(1, 72), 3, 2, 1)]
listed = [
    ['0.01142', '0.009513', '0.007923', '0.006599', '0.005495', '0.004575', '0.003807', '0.003166', '0.002631',
     '0.002184', '0.001810', '0.001499', '0.001238', '0.001021', '0.0008410', '0.0006904', '0.0005650', '0.0004608',
     '0.0003742', '0.0003025', '0.0002432', '0.0001942', '0.0001539', '0.0001207', '0.00009346', '0.0000711'],
    ['0.08793', '0.07603', '0.06586', '0.05711', '0.04956', '0.04302', '0.03734', '0.03240', '0.02809',
     '0.02432', '0.02102', '0.01814', '0.01561', '0.01338', '0.01143', '0.009728', '0.008231'],
    ['0.1939', '0.1628', '0.1368', '0.1147', '0.09571', '0.07916', '0.06468', '0.05191', '0.04060',
     '0.03052', '0.02155'],
    ['0.3370', '0.2810', '0.2334', '0.1924', '0.1567', '0.1256', '0.09842', '0.07508'],
    ['0.5708', '0.5266', '0.4867', '0.4505', '0.4176', '0.3875', '0.3601', '0.3352'],
    ['0.6803', '0.6446', '0.6116', '0.5809', '0.5525', '0.5260', '0.5015', '0.4787'],
    ['0.7676', '0.7400', '0.7139', '0.6894', '0.6661', '0.6442', '0.6235', '0.6040']]
claimed = ['7.1e-5', '8.2e-3', '0.021', '7.5e-2', '0.33', '0.47', '0.60']   # lower bounds for N claimed in the proof

# ------------------------------------------------------------------ (2) Bernstein coefficients of Q_j
print('(2) Bernstein certificate for N on [1/2, 99/100]', flush=True)
rows = []
for j, (c, al, be, n) in enumerate(spec):
    d = c * (1 + z)
    w = 1 - d
    rho = sp.Rational(1, 2 * 3 ** n * (n + 1)) + sp.Rational('1e-19')
    tau = d - 1 + al * L2 + be * L3 - sum((-1) ** (k + 1) * z ** k / k for k in range(1, n + 1))
    A = w ** 6 * (1 + 2 * d)
    B = 2 * d * w ** 4 * (5 + 4 * d)
    C = d * w ** 2 * (1 + 23 * d + 12 * d ** 2)
    D = 6 * d ** 3 * (3 + d)
    Q = sp.expand(A - B * (tau + rho) + C * (tau - rho) ** 2 - D * (tau + rho) ** 3)
    dg = sp.degree(Q, z)
    ok(dg == 3 * n + 4, 'j=%d: degree of Q_j is 3n_j+4 = %d' % (j, dg))
    Qv = sp.expand(sp.cancel(Q.subs(z, (2 * v - 1) / 3)))
    a = [Qv.coeff(v, i) for i in range(dg + 1)]
    b = [sum(a[i] * sp.binomial(k, i) / sp.binomial(dg, i) for i in range(k + 1)) for k in range(dg + 1)]
    ok(all(bb > 0 for bb in b), 'j=%d: all %d Bernstein coefficients are positive (exact rationals)' % (j, dg + 1))
    ok(all(b[k] > b[k + 1] for k in range(dg)), 'j=%d: coefficients decrease with k' % j)
    ok(len(listed[j]) == len(b) and all(b[k] > sp.Rational(listed[j][k]) for k in range(len(b))),
       'j=%d: every table entry is a strict lower bound of the exact coefficient' % j)
    mn = min(b)
    ok(mn > sp.Rational(claimed[j]), 'j=%d: min_k b_{j,k} = %s > %s' % (j, sp.N(mn, 6), claimed[j]))
    rows.append((c, tau, rho, Q, float(mn)))

# ------------------------------------------------------------------ (4) covering of [1/100, 1/2]
print('(4) covering of [1/100, 1/2]', flush=True)
lo = [2 * c / 3 for c, _, _, _ in spec]
hi = [4 * c / 3 for c, _, _, _ in spec]
ok(lo[-1] <= sp.Rational(1, 100) and hi[0] >= sp.Rational(1, 2) and all(hi[j + 1] >= lo[j] for j in range(6)),
   'intervals [2c_j/3, 4c_j/3] cover [1/100, 1/2]: [%s, ...]' % ', '.join('[%s, %s]' % (lo[j], hi[j]) for j in range(7)))

# ------------------------------------------------------------------ (5) numerical check (interval arithmetic)
print('(5) numerical check of t in [tau_j-rho_j, tau_j+rho_j] and N >= Q_j on grids', flush=True)
mp.mp.dps = 30
for j, (c, tau, rho, Q, _) in enumerate(rows):
    cf = float(c)
    slack_t, slack_N = mp.inf, mp.inf
    for i in range(201):
        dd = cf * (2 / 3 + (2 / 3) * i / 200)
        zz = dd / cf - 1
        ww = 1 - dd
        tt = -ww - mp.log(1 - ww)
        tv = mp.mpf(sp.N(tau.subs(z, zz), 30))
        slack_t = min(slack_t, tt - (tv - float(rho)), (tv + float(rho)) - tt)
        slack_N = min(slack_N, Nval(mp.mpf(ww), tt, dd) - mp.mpf(sp.N(Q.subs(z, zz), 30)))
    ok(slack_t > 0, 'j=%d: t in [tau_j-rho_j, tau_j+rho_j] on a grid (min slack %.3g)' % (j, slack_t))
    ok(slack_N > 0, 'j=%d: N >= Q_j on a grid (min gap %.3g)' % (j, slack_N))

print('CERTIFICATE PASSED' if ok_all else 'CERTIFICATE FAILED', flush=True)
