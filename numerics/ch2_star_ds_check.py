"""Checks of Proposition prop:muphi-series(i)-(ii) (Section 2.8).

(A) The Dirichlet series  sum mu*(n) n^{-s} = 1/zst(s),  sum lambda*(n) n^{-s} = zst(2s)/zst(s),
    sum phi*(n) n^{-s} = zst(s-1)/zst(s)  at s = 3/2, 2, 5/2, 3, partial sums up to N against the function values
    (zst by the finite-J ladder with J = 4 and the remainder sum by mp.nsum, 40 digits); the truncation error is
    estimated by the sum over the last half decade.  Also the residue of zst(s-1)/zst(s) at s = 2 against 1/zst(2).
(B) Values at primes and prime powers: mu*(p^k), lambda*(p^k), phi*(p^k) by the exact composition formula
        c_{p^k} = g sum_{m=1}^k (-1)^m sum_{a_1+...+a_m = k, a_i >= 1} prod_i (w_{p^{a_i}}/w_1)
    (eq:muphi-composition of the proof of Prop. prop:muphi-series(ii)) for large p, against the limits
    (-1)^k g^2 eps_Gamma^{k-1}, (-1)^k g sum_j eps_Gamma^j, g p^k ;  mu*(pq) against g^2(2g-1) for large p, q ;
    consistency of the formula with the tables of ch2_star_coeff.py.

Usage:  python ch2_star_ds_check.py [N]      (default N = 10^7 if the table star_data/star_coeff_N.npz exists, else
10^5 computed in memory).  The limits quoted in Prop. prop:muphi-series(ii) (-g^2 = -1.1760048..., g^2 eps = 0.0992990...,
g/(2-g) = 1.1844496...) are printed by ch2_star_coeff.py.
"""
import sys, os, time
import numpy as np
from mpmath import mp, mpf, mpc, nsum, zeta, inf

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import ch2_star_coeff as sc

mp.dps = 40
d = [mpf(1), -mpf(1) / 12, mpf(1) / 288, mpf(139) / mpf(51840), -mpf(571) / mpf(2488320)]


def wmp(n):
    n = mpf(n)
    return mp.sqrt(2 * mp.pi) * n ** (n - mpf('0.5')) * mp.e ** (-n) / mp.gamma(n)


def zst(s, J=4):
    s = mpc(s)
    main = sum(d[j] * zeta(s + j) for j in range(J + 1))
    tail = nsum(lambda k: k ** (-s) * (wmp(k) - sum(d[j] * k ** (-j) for j in range(J + 1))), [1, inf], tol=mpf('1e-36'))
    return main + tail


t0 = time.time()
names = ("1/zst", "zst(2s)/zst(s)", "zst(s-1)/zst(s)")
print("zst(3/2) = %s   sqrt(2pi) = %s" % (mp.nstr(zst('1.5'), 20), mp.nstr(mp.sqrt(2 * mp.pi), 20)))
N = int(sys.argv[1]) if len(sys.argv) > 1 else (10 ** 7 if os.path.exists(sc.savepath(10 ** 7)) else 10 ** 5)
a = sc.load_or_compute(N)
C, LAM, PHS, n = a["C"], a["LAM"], a["PHS"], np.arange(len(a["C"]), dtype=np.float64)
print("(A) Dirichlet series, partial sums up to N = %d" % N)
for s, which in ((1.5, (0, 1)), (2.0, (0, 1)), (2.5, (0, 1, 2)), (3.0, (0, 1, 2))):
    Z = zst(s)
    refs = (1 / Z, zst(2 * s) / Z, zst(s - 1) / Z if s > 2 else None)   # zst(s-1) has a pole at s = 2
    wgt = n[1:] ** (-s)
    sums = (np.dot(C[1:], wgt), np.dot(LAM[1:], wgt), np.dot(PHS[1:], wgt))
    est = [np.dot(arr[N // 2:N], n[N // 2:N] ** (-s)) for arr in (C, LAM, PHS)]
    for i in which:
        print("s=%.1f  %-14s series=%.15f  func=%.15f  diff=%+.2e  (last-half-decade sum %.1e)" % (
            s, names[i], sums[i], float(refs[i].real), sums[i] - float(refs[i].real), est[i]))
for h in ('1e-3', '1e-4'):
    v = zst(mpf(2) + mpf(h) - 1) / zst(mpf(2) + mpf(h)) * mpf(h)
    print("  (s-2)*zst(s-1)/zst(s) at s=2+%s : %s   1/zst(2) = %s" % (h, mp.nstr(v, 12), mp.nstr(1 / zst(2), 12)))
print("(A) done %.0fs" % (time.time() - t0))

# ---------- (B) prime powers via composition formula (exact for any p)
w1 = wmp(1); g = 1 / w1; eps = g - 1
print("\n(B) w1=%.15f  g = Gamma*(1) = 1/w1 = %.15f  eps = g-1 = %.15f" % (w1, g, eps))


def c_pk(p, k):
    """c_{p^k}, k>=0, by c_n = (1/w1) sum_m (-1)^m sum_{a_1+..+a_m=k, a_i>=1} prod wt(p^{a_i}),  wt = w/w1"""
    if k == 0:
        return g
    wp = [wmp(p ** a) / w1 for a in range(k + 1)]
    # dynamic: P[m][k] = sum over compositions of k into m parts of prod wt
    P = [[mpf(0)] * (k + 1) for _ in range(k + 1)]
    P[0][0] = mpf(1)
    for m in range(1, k + 1):
        for kk in range(1, k + 1):
            P[m][kk] = sum(P[m - 1][kk - a] * wp[a] for a in range(1, kk + 1))
    return sum((-1) ** m * P[m][k] for m in range(1, k + 1)) / w1


def lam_pk(p, k):
    return sum(wmp(p ** i) * c_pk(p, k - 2 * i) for i in range(k // 2 + 1))


def phi_pk(p, k):
    return sum(p ** i * wmp(p ** i) * c_pk(p, k - i) for i in range(k + 1))


lim_mu = lambda k: (-1) ** k * g * g * (g - 1) ** (k - 1)
lim_lam = lambda k: (-1) ** k * g * sum((g - 1) ** j for j in range(k))
for p in (101, 1009, 100003, 1000003, 2000003):
    print("p=%d" % p)
    for k in range(1, 5):
        cm, lm, pm = c_pk(p, k), lam_pk(p, k), phi_pk(p, k)
        print("  k=%d  mu*=%+.12f (lim %+.12f, p*(diff)=%+.4f)  lam*=%+.12f (lim %+.12f)  phi*/p^k=%.12f (lim %.12f)" % (
            k, cm, lim_mu(k), p * (cm - lim_mu(k)), lm, lim_lam(k), pm / p ** k, g))


def mu_pq(p, q):
    return -(wmp(p) * c_pk(q, 1) + wmp(q) * c_pk(p, 1) + wmp(p * q) / w1) / w1


lim_pq = g * g * (2 * g - 1)
print("lim mu*(pq) = g^2(2g-1) = %.12f" % lim_pq)
for p, q in ((1009, 1013), (100003, 1000033), (1000003, 2000003)):
    print("  mu*(%d*%d) = %+.12f ;  mu*(p)mu*(q) = %+.12f ;  difference = %+.12f (limit -g^2(g-1)^2 = %+.12f)" % (
        p, q, mu_pq(p, q), c_pk(p, 1) * c_pk(q, 1), mu_pq(p, q) - c_pk(p, 1) * c_pk(q, 1), -g * g * (g - 1) ** 2))


# phi*(pq)/(pq):  sum_{d|pq} d w(d) c_{n/d} /(pq) = w(pq) c_1 + w(p)c_q/q + w(q)c_p/p + w1 c_{pq} / (pq)
def phi_pq_ratio(p, q):
    return wmp(p * q) * g + wmp(p) * c_pk(q, 1) / q + wmp(q) * c_pk(p, 1) / p + w1 * mu_pq(p, q) / (p * q)


for p, q in ((1009, 1013), (1000003, 2000003)):
    print("  phi*(%d*%d)/(pq) = %.12f  (limit g = %.12f) ;  phi*(p)phi*(q)/(pq) = %.12f" % (
        p, q, phi_pq_ratio(p, q), g, phi_pk(p, 1) * phi_pk(q, 1) / (p * q)))
# consistency: compare composition formula with the arrays for p^k <= N
def last_prime_below(x):
    return max(q for q in range(int(x), max(int(x) - 200, 1), -1) if q >= 2 and all(q % r for r in range(2, int(q ** 0.5) + 1)))
p4, p3, p2 = last_prime_below(N ** 0.25), last_prime_below(N ** (1 / 3)), last_prime_below(N ** 0.5)
print("array vs formula (N = %d): c_%d^4: %.3e ; lam %d^2: %.3e ; phi %d^3: %.3e" % (
    N, p4, C[p4 ** 4] - float(c_pk(p4, 4)), p2, LAM[p2 ** 2] - float(lam_pk(p2, 2)), p3, PHS[p3 ** 3] - float(phi_pk(p3, 3))))
print("(B) done %.0fs" % (time.time() - t0))
# end
