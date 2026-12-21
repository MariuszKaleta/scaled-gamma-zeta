"""Referee check of Step 5 of the proof of Theta_* = sigma_0 (Theorem thm:Theta-exact, Chapter 2).

(1) p = 2: bound on M_2(1) through the corrected identity
        b(2^k m) = sum_{e | m} mu(e)/e [ a(2^k m/e) - a(2^{k-1} m/e)/2 ]   (m odd).
    The finite part (k <= 17, odd d <= 4000) is evaluated at 30 digits; the remainder is bounded
    by |a(N) - a(N/2)/2| <= c1/N^2 + 3 c2/N^3 + 9 c3/N^4 + 17 c4/N^5.
(2) p >= 3: bound p M_p(1) <= sum_j c_j E_p^(j) with the Euler-product formula
        E_p^(j) = Z (W + V G2) + p zeta(s) (F_s E_v + E_Ov),   s = j + 2.
(3) Brute-force values of M_2(1) (n <= 20000) and of b for a few n, as a check of the identity.
"""
import mpmath as mp

mp.mp.dps = 30
z = mp.zeta
Z = z(2) / z(4)
P = [q for q in range(2, 1000001) if all(q % r for r in range(2, int(q ** 0.5) + 1))]


def F(s):
    return mp.fsum([mp.mpf(q) ** (-s) / (1 - mp.mpf(q) ** (-s)) for q in P])


def G2(excl=None):
    return mp.fsum([1 / (mp.mpf(q) ** 2 + 1) for q in P if q != excl])


Fo = {s: mp.fsum([mp.mpf(q) ** (-s) / (1 - mp.mpf(q) ** (-s)) for q in P if q > 2]) for s in (3, 4, 5, 6)}
A0 = mp.fprod([1 + mp.mpf(q) ** (-2) for q in P if q > 2])
A1 = A0 * mp.fsum([1 / (mp.mpf(q) ** 2 + 1) for q in P if q > 2])


def logw(n):
    return mp.log(2 * mp.pi) / 2 + (n - mp.mpf(1) / 2) * mp.log(n) - n - mp.loggamma(n)


def a(n):
    return 12 * (1 - mp.exp(logw(n))) - mp.mpf(1) / n


# ---------- (1) p = 2 ----------
D0 = 4000
K = 17
Omega = {}
for d in range(1, D0 + 1, 2):
    m, o, q = d, 0, 3
    while q * q <= m:
        while m % q == 0:
            o += 1
            m //= q
        q += 2
    Omega[d] = o + (1 if m > 1 else 0)
tot = mp.mpf(0)
for k in range(1, K + 1):
    sk = mp.fsum([abs(a((1 << k) * d) - a((1 << (k - 1)) * d) / 2) / d * (A0 * (k + Omega[d]) + A1)
                  for d in range(1, D0 + 1, 2)])
    tot += mp.mpf(k) / mp.mpf(2) ** k * sk
print('p = 2: finite part (k <= %d, d <= %d) = %s' % (K, D0, mp.nstr(tot, 12)))
c = {1: mp.mpf(1) / 24, 2: mp.mpf(139) / 4320, 3: mp.mpf(1) / 360, 4: mp.mpf(1) / 105}
kap = {1: 3, 2: 5, 3: 9, 4: 17}
tail = mp.mpf(0)
for j in range(1, 5):
    s = j + 2
    q = mp.mpf(2) ** (-s)
    sk1 = q / (1 - q) ** 2
    sk2 = q * (1 + q) / (1 - q) ** 3
    full = (1 - q) * z(s)
    full_om = (1 - q) * z(s) * Fo[s]
    pom = mp.fsum([mp.mpf(d) ** (-s) * Omega[d] for d in range(1, D0 + 1, 2)])
    pfull = mp.fsum([mp.mpf(d) ** (-s) for d in range(1, D0 + 1, 2)])
    val = c[j] * kap[j] * (A1 * sk1 * (full - pfull) + A0 * (sk1 * (full_om - pom) + sk2 * (full - pfull)))
    r1 = mp.fsum([k * q ** k for k in range(K + 1, K + 80)])
    r2 = mp.fsum([k * k * q ** k for k in range(K + 1, K + 80)])
    val += c[j] * kap[j] * (A1 * r1 * full + A0 * (r1 * full_om + r2 * full))
    tail += val
print('p = 2: remainder bound = %s' % mp.nstr(tail, 6))
print('p = 2: M_2(1) <= %s   (Step 6 needs < (28/225)/2.71 = %s)' % (mp.nstr(tot + tail, 10), mp.nstr(mp.mpf(28) / 225 / mp.mpf('2.71'), 8)))

# ---------- (2) p >= 3 ----------
def E(p, j):
    s = j + 2
    x = mp.mpf(p) ** (-s)
    V = p * z(s) * x / (1 - x)
    W = p * z(s) * (x * (1 + x) / (1 - x) ** 2 + x / (1 - x) * (F(s) - x / (1 - x)))
    Ev = Z / (p * p + 1)
    EOv = Z / (p * p + 1) * (1 + G2(p))
    return Z * (W + V * G2()) + p * z(s) * (F(s) * Ev + EOv)


vals = []
Ej = {j: [] for j in range(1, 5)}
for p in [3, 5, 7, 11, 13, 17]:
    for j in range(1, 5):
        Ej[j].append(E(p, j))
    b = mp.fsum([c[j] * E(p, j) for j in range(1, 5)])
    vals.append(b)
    print('p = %d: sum_j c_j E_p^(j) = %s' % (p, mp.nstr(b, 10)))
print('p >= 3: bound decreasing on 3..17:', all(vals[i] > vals[i + 1] for i in range(len(vals) - 1)))
print('p = 3: bound = %s  (Step 6 needs < (11/48)/(2.71/2) = %s)' % (mp.nstr(vals[0], 10), mp.nstr(mp.mpf(11) / 48 / (mp.mpf('2.71') / 2), 8)))
print('Step 6: C_H M_2 < 2.71 * bound = %s < 28/225 = %s' % (mp.nstr(mp.mpf('2.71') * (tot + tail), 8), mp.nstr(mp.mpf(28) / 225, 8)))
print('Step 6: (C_H/2) pM_p < 1.355 * bound = %s < 11/48 = %s' % (mp.nstr(mp.mpf('1.355') * vals[0], 8), mp.nstr(mp.mpf(11) / 48, 8)))

# ---------- (3) brute force ----------
N = 20000
av = [mp.mpf(0)] * (N + 1)
for n in range(1, N + 1):
    av[n] = a(n)
mu = [0] * (N + 1)
mu[1] = 1
for i in range(1, N + 1):
    for jj in range(2 * i, N + 1, i):
        mu[jj] -= mu[i]
Om = [0] * (N + 1)
for i in range(2, N + 1):
    if Om[i] == 0:
        for jj in range(i, N + 1, i):
            Om[jj] += 1
b = [mp.mpf(0)] * (N + 1)
for m in range(1, N + 1):
    if mu[m] != 0:
        f = mp.mpf(mu[m]) / m
        for d in range(1, N // m + 1):
            b[d * m] += av[d] * f
def v2(n):
    v = 0
    while n % 2 == 0:
        n //= 2
        v += 1
    return v


M2 = mp.fsum([abs(b[n]) * Om[n] * v2(n) / n for n in range(2, N + 1, 2)])
print('brute force: M_2(1) truncated n <= %d = %s' % (N, mp.nstr(M2, 10)))
for n in (6, 12, 24, 40):
    k = 0
    m = n
    while m % 2 == 0:
        m //= 2
        k += 1
    ident = mp.fsum([mp.mpf(mu[e]) / e * (av[n // e] - av[n // (2 * e)] / 2) for e in range(1, m + 1) if m % e == 0 and mu[e] != 0])
    print('n = %d: b = %s, identity = %s' % (n, mp.nstr(b[n], 12), mp.nstr(ident, 12)))
