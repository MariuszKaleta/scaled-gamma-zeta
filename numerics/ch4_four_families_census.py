"""Four-family irregularity census (Kummer, odd/even Nemes, Choi), Chapter 4.

Predicates (odd primes p):
  Kummer-irregular : p | num(B_{2k}) for some 2 <= 2k <= p-3.
  Odd-Nemes        : C[2m-1] == 0 mod p for some 2m-1 <= p-3.
  Even-Nemes       : C[2k]   == 0 mod p for some 2k   <= p-3.
  Choi-irregular   : the trajectory k -> v_p(den c_k), k = 1..K, has a drop,
                     i.e. v_p(den c_k) < v_p(den c_{k-1}) for some k <= K.
  Here c_k are the Cornish--Fisher rationals of the Gamma median,
  lambda(s) = s + 2/3 + sum_k c_k s^{-k}  (Choi 1994), c_1 = 8/405,
  c_2 = -64/5103, c_3 = 2944/492075.

Algorithms (all deterministic; exact integers, no floating point).
  Nemes coefficients mod p: the exact recurrence of Definition 1.1,
    C[0] = 1,  C[n] = (n+1)/(n+2) * (C[n-1]/n - sum_{k=1}^{n-1} C[k]C[n-k]/(k+1)),
    checked against the exact values of Tables A.1 and A.2.
  Bernoulli numbers mod p: the standard recurrence sum_k binom(m+1,k) B_k = 0.
  Choi coefficients c_k: the ODE reversion of the Gamma median (pole
  removal).  With D_c(u) = 2/3 + sum_{i>=1} c_i u^i the recursion is
    E_m(y) = sum_{r=1}^m (-1)^r [u^{m-r}] D_c(u)^{r+1} y^{r+1} / (r+1),
    h_n = (n+1) E_{n+1},  f_0 = 1,  f_{n+1} = (sum_{j=0}^n h_j f_{n-j}) / (n+1),
    c_k = (1/2)(-1)^{k-1} E(k+1) - int_0^1 ( (2/3) f_k + sum_{i=1}^{k-1} c_i f_{k-i} ) dy,
  where E(m) = (-1)^m (m-1)! 2^m C[2m-1] (m >= 2) and E(1) = -1/3.
  The powers of D_c are never formed as series: the table
  T[t][d] = [u^d] D_c^t is built diagonal by diagonal (t + d = k + 1),
    T[t][d] = sum_{i=0}^d c_i T[t-1][d-i]   (c_0 := 2/3, T[t][0] = (2/3)^t).
  (a) Validation: c_1..c_60 are computed as exact rationals and compared
      with the published values c_1..c_12.
  (b) Census: for every prime p the recursion is run in Z/p^N (N = NPREC)
      with the p-adic valuation carried along; since c_k is in lowest terms,
      v_p(den c_k) = max(0, -v_p(c_k)).  The trajectories are compared with
      those of the exact rationals for k <= 60.

Caveat (recorded in the observation): a prime with no drop for k <= K is
"regular through K" only; the first drop can occur far beyond the onset
k_c = (p-3)/2 (p = 19: onset 8, first drop at k = 60, i.e. c_60 against c_59).

Usage:  python ch4_four_families_census.py [P_MAX] [K]
Output: census summary on stdout and numerics/_census_p{P_MAX}_K{K}.json.
"""
import sys
import time
import json
from fractions import Fraction
from itertools import product

if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(encoding="utf-8", line_buffering=True)

NPREC = 200          # p-adic precision (powers of p) of the census run
KVAL = 60            # exact-rational validation range
INF = 10 ** 9


def sieve(n):
    is_c = bytearray([1]) * (n + 1)
    is_c[0] = is_c[1] = 0
    i = 2
    while i * i <= n:
        if is_c[i]:
            is_c[i * i::i] = bytearray(len(range(i * i, n + 1, i)))
        i += 1
    return [i for i in range(n + 1) if is_c[i]]


# ------------------------------ Nemes, exact ------------------------------
def nemes_exact(NMAX):
    C = [Fraction(0)] * (NMAX + 1)
    C[0] = Fraction(1)
    for n in range(1, NMAX + 1):
        s = Fraction(0)
        for k in range(1, n):
            s += C[k] * C[n - k] / (k + 1)
        C[n] = Fraction(n + 1, n + 2) * (C[n - 1] / n - s)
    return C


def fact(n):
    r = 1
    for i in range(2, n + 1):
        r *= i
    return r


def E_of_m(C, m):
    if m == 1:
        return Fraction(-1, 3)
    return (-1) ** m * 2 ** m * C[2 * m - 1] * fact(m - 1)


# ------------------------------ modular -----------------------------------
def inv_table(p):
    inv = [0] * p
    inv[1] = 1
    for i in range(2, p):
        inv[i] = (p - (p // i)) * inv[p % i] % p
    return inv


def nemes_mod(p, NMAX=None):
    """C[0..NMAX] mod p (NMAX <= p-3); all divisors of the recurrence are p-units."""
    if NMAX is None:
        NMAX = p - 3
    inv = inv_table(p)
    C = [0] * (NMAX + 1)
    C[0] = 1
    for n in range(1, NMAX + 1):
        acc = C[n - 1] * inv[n] % p
        for k in range(1, n):
            acc -= C[k] * C[n - k] * inv[k + 1]
        acc %= p
        C[n] = (n + 1) * inv[n + 2] % p * acc % p
    return C


def bernoulli_mod(p):
    """B[0..p-3] mod p."""
    fact_ = [1] * p
    for i in range(1, p):
        fact_[i] = fact_[i - 1] * i % p
    invfact = [0] * p
    invfact[p - 1] = pow(fact_[p - 1], p - 2, p)
    for i in range(p - 1, 0, -1):
        invfact[i - 1] = invfact[i] * i % p
    B = [0] * p
    B[0] = 1
    for m in range(1, p - 2):
        sm = 0
        for k in range(m):
            sm += fact_[m + 1] * invfact[k] * invfact[m + 1 - k] * B[k]
        sm %= p
        B[m] = (-sm) % p * invfact[m + 1] * fact_[m] % p
    return B


def kummer_irregular(p):
    B = bernoulli_mod(p)
    return [2 * k for k in range(1, (p - 3) // 2 + 1) if B[2 * k] == 0]


def nemes_zero_indices(p):
    C = nemes_mod(p)
    odd = [s for s in range(1, p - 2, 2) if C[s] == 0]
    even = [s for s in range(2, p - 2, 2) if C[s] == 0]
    return odd, even


# --------------------- Choi c_k: exact rationals ---------------------------
def choi_cfrac_exact(K, C):
    """c[0..K] as exact Fractions (used for validation at small K)."""
    Z = Fraction(0)
    c = [None] * (K + 1)
    Dc = [Fraction(2, 3)]
    T = {}
    base = [Fraction(2, 3) ** t for t in range(K + 2)]

    def get_T(t, d):
        if d == 0:
            return base[t]
        if t == 1:
            return Dc[d] if d < len(Dc) else Z
        return T[(t, d)]

    h = []
    f = [[Fraction(1)]]
    for k in range(1, K + 1):
        for t in range(2, k + 2):
            d = k + 1 - t
            acc = Z
            for i in range(0, d + 1):
                sub = get_T(t - 1, d - i)
                dc = Dc[i] if i < len(Dc) else Z
                if sub != 0 and dc != 0:
                    acc += dc * sub
            T[(t, d)] = acc
        ea = [Fraction(0)] * (k + 2)
        for r in range(1, k + 1):
            v = get_T(r + 1, k - r)
            if v != 0:
                ea[r + 1] = v / (r + 1) if (r & 1) == 0 else -v / (r + 1)
        h.append([Fraction(0)] + [k * v for v in ea[1:]])
        acc = [Fraction(0)] * (len(h[k - 1]) + len(f[k - 1]) - 1)
        for j in range(k):
            hj = h[j]
            fj = f[k - 1 - j]
            for a in range(len(hj)):
                if hj[a] == 0:
                    continue
                for b in range(len(fj)):
                    if fj[b] != 0:
                        acc[a + b] += hj[a] * fj[b]
        f.append([v / k for v in acc])
        integrand = [Fraction(2, 3) * v for v in f[k]]
        for i in range(1, k):
            if c[i] != 0:
                fi = f[k - i]
                for a in range(len(fi)):
                    if fi[a] != 0:
                        integrand[a] += c[i] * fi[a]
        rk = sum((v / (j + 1) for j, v in enumerate(integrand)), Fraction(0))
        c[k] = Fraction(1, 2) * (-1) ** (k - 1) * E_of_m(C, k + 1) - rk
        Dc.append(c[k])
    return c


def vp_den(F, p):
    d = F.denominator
    v = 0
    while d % p == 0:
        d //= p
        v += 1
    return v


KNOWN_C = {
    1: Fraction(8, 405), 2: Fraction(-64, 5103), 3: Fraction(2944, 492075),
    4: Fraction(-20182528, 15345358875), 5: Fraction(-8465604608, 12567848918625),
    6: Fraction(527611584512, 1696659604014375),
    7: Fraction(101756461251198976, 136284182692454671875),
    8: Fraction(-1091865798741131264, 2118599567309977171875),
    9: Fraction(-113445250854901086814208, 103821971796025431307734375),
    10: Fraction(188986533236068276352319488, 173582350537431749959508203125),
    11: Fraction(140359054398115632025068634112, 52803751033486738337682395390625),
    12: Fraction(-122834986466715962736247558897664, 35642531947603548377935616888671875),
}
# first drop: index k of the coefficient c_k at which the trajectory decreases
KNOWN_DROP = {5: 2, 7: 3, 11: 8, 13: 10, 17: 35, 19: 60, 29: 23, 31: 21, 37: 48,
              43: 22, 53: 46, 67: 37, 101: 59}


# --------------------- Choi c_k: p-adic (Z/p^N with valuations) -------------
ZERO = (INF, 0)
P = 2
PN = 2
N = 1
LOST = 0


def pad_setup(p, n):
    global P, PN, N, LOST
    P, PN, N, LOST = p, p ** n, n, 0


def pnorm(v, u):
    if u == 0:
        return ZERO
    if u % P == 0:
        while u % P == 0:
            u //= P
            v += 1
    return (v, u)


def padd(x, y):
    if x[0] >= N:
        return y
    if y[0] >= N:
        return x
    v1, u1 = x
    v2, u2 = y
    if v1 == v2:
        return pnorm(v1, (u1 + u2) % PN)
    if v1 < v2:
        if v2 - v1 >= N:
            return x
        return pnorm(v1, (u1 + u2 * pow(P, v2 - v1, PN)) % PN)
    if v1 - v2 >= N:
        return y
    return pnorm(v2, (u2 + u1 * pow(P, v1 - v2, PN)) % PN)


def psub(x, y):
    return padd(x, (y[0], (PN - y[1]) % PN if y[0] < N else 0))


def pmul(x, y):
    v = x[0] + y[0]
    if v >= N:
        return ZERO
    return (v, x[1] * y[1] % PN)


def pint(m):
    """The integer m as a p-adic number."""
    if m == 0:
        return ZERO
    v = 0
    if m % P == 0:
        while m % P == 0:
            m //= P
            v += 1
    return (v, m % PN)


def pmul_int(x, m):
    """x * m for an integer m (m may be negative)."""
    if m == 0 or x[0] >= N:
        return ZERO
    neg = m < 0
    if neg:
        m = -m
    v = x[0]
    if m % P == 0:
        while m % P == 0:
            m //= P
            v += 1
    if v >= N:
        return ZERO
    u = x[1] * m % PN
    return (v, PN - u if neg else u)


def pdiv_int(x, m):
    """x / m for a nonzero integer m."""
    global LOST
    if x[0] >= N:
        return ZERO
    neg = m < 0
    if neg:
        m = -m
    v = x[0]
    if m % P == 0:
        while m % P == 0:
            m //= P
            v -= 1
    if v <= -N:
        LOST += 1
        return ZERO
    u = x[1] * pow(m, -1, PN) % PN
    return (v, PN - u if neg else u)


def pfrac(F):
    """The rational F as a p-adic number."""
    a, b = F.numerator, F.denominator
    x = pint(a)
    return pdiv_int(x, b)


def padd_poly(A, B):
    n = max(len(A), len(B))
    out = [ZERO] * n
    for i in range(n):
        x = A[i] if i < len(A) else ZERO
        y = B[i] if i < len(B) else ZERO
        if x[0] < N or y[0] < N:
            out[i] = padd(x, y)
    return out


def choi_trajectory_padic(p, n, K, C):
    """v_p(den c_k), k = 1..K, from the recursion run in Z/p^n."""
    global LOST
    pad_setup(p, n)
    c = [None] * (K + 1)
    Dc = [pfrac(Fraction(2, 3))]
    base = [pfrac(Fraction(2, 3) ** t) for t in range(K + 2)]
    T = {}
    h = []
    f = [[pint(1)]]
    maxneg = 0
    lost_total = 0
    t0 = time.time()
    for k in range(1, K + 1):
        for t in range(2, k + 2):
            d = k + 1 - t
            acc = ZERO
            for i in range(0, d + 1):
                if t - 1 == 1:
                    sub = Dc[d - i] if d - i < len(Dc) else ZERO
                else:
                    di = d - i
                    sub = base[t - 1] if di == 0 else T[(t - 1, di)]
                if sub[0] < N:
                    dc = Dc[i] if i < len(Dc) else ZERO
                    if dc[0] < N:
                        acc = padd(acc, pmul(dc, sub))
            T[(t, d)] = acc
        ea = [ZERO] * (k + 2)
        for r in range(1, k + 1):
            v = base[r + 1] if k - r == 0 else T[(r + 1, k - r)]
            if v[0] < N:
                ea[r + 1] = pmul_int(pdiv_int(v, r + 1), 1 if (r & 1) == 0 else -1)
        hk = [ZERO] + [pmul_int(v, k) for v in ea[1:]]
        h.append(hk)
        acc = [ZERO] * (len(hk) + len(f[k - 1]) - 1)
        for j in range(k):
            hj = h[j]
            fj = f[k - 1 - j]
            for a in range(len(hj)):
                if hj[a][0] < N:
                    xa = hj[a]
                    off = a
                    for b in range(len(fj)):
                        if fj[b][0] < N:
                            acc[off + b] = padd(acc[off + b], pmul(xa, fj[b]))
        f.append([pdiv_int(v, k) for v in acc])
        fk = f[k]
        integrand = [pmul_int(v, 2, ) for v in fk]
        integrand = [pdiv_int(v, 3) for v in integrand]
        for i in range(1, k):
            if c[i][0] < N:
                ci = c[i]
                fi = f[k - i]
                for a in range(len(fi)):
                    if fi[a][0] < N:
                        integrand[a] = padd(integrand[a], pmul(ci, fi[a]))
        rk = ZERO
        for j in range(len(integrand)):
            if integrand[j][0] < N:
                rk = padd(rk, pdiv_int(integrand[j], j + 1))
        b = pfrac(Fraction(1, 2) * (-1) ** (k - 1) * E_of_m(C, k + 1))
        ck = psub(b, rk)
        c[k] = ck
        Dc.append(ck)
        if -ck[0] > maxneg:
            maxneg = -ck[0]
    traj = [max(0, -c[k][0]) if c[k][0] < INF else 0 for k in range(1, K + 1)]
    return traj, maxneg, LOST, time.time() - t0, c


def first_drop(traj):
    drops = [k + 1 for k in range(1, len(traj)) if traj[k] < traj[k - 1]]
    onset = next((k + 1 for k, v in enumerate(traj) if v > 0), None)
    return (drops[0] if drops else None), onset, drops


def selftest():
    exact = [Fraction(1), Fraction(2, 3), Fraction(1, 12), Fraction(-2, 135),
             Fraction(1, 864), Fraction(1, 2835), Fraction(-139, 777600),
             Fraction(1, 25515), Fraction(-571, 261273600), Fraction(-281, 151559100),
             Fraction(163879, 197522841600), Fraction(-5221, 29554024500)]
    p = 1000003
    assert all(v.denominator % p != 0 for v in exact)
    C = nemes_mod(p, len(exact) - 1)
    for n, v in enumerate(exact):
        assert C[n] == v.numerator * pow(v.denominator, p - 2, p) % p, n
    assert nemes_zero_indices(5) == ([], [])
    assert 32 in kummer_irregular(37) and 44 in kummer_irregular(59)
    assert all(kummer_irregular(q) == [] for q in (5, 7, 11, 13, 17, 19, 23, 31))
    print("selftest: Nemes recurrence (12 exact values) and Bernoulli recurrence: ok", flush=True)


if __name__ == "__main__":
    P_MAX = int(sys.argv[1]) if len(sys.argv) > 1 else 523
    K = int(sys.argv[2]) if len(sys.argv) > 2 else 360
    selftest()
    t0 = time.time()
    Cx = nemes_exact(2 * K + 6)
    print("Nemes exact coefficients to C[%d]: %.1fs" % (2 * K + 6, time.time() - t0), flush=True)
    cex = choi_cfrac_exact(KVAL, Cx)
    assert all(cex[k] == v for k, v in KNOWN_C.items()), "c_k mismatch with published values"
    print("selftest: exact reversion, c_1..c_12 == published values: ok (%.1fs)" % (time.time() - t0), flush=True)
    primes = [p for p in sieve(P_MAX) if p >= 5]
    N = len(primes)
    rec = {}
    for p in primes:
        odd, even = nemes_zero_indices(p)
        traj, maxneg, lost, dt, _ = choi_trajectory_padic(p, NPREC, K, Cx)
        traj_ex = [vp_den(cex[k], p) for k in range(1, KVAL + 1)]
        assert traj[:KVAL] == traj_ex, ("p-adic trajectory disagrees with exact rationals", p)
        drop, onset, drops = first_drop(traj)
        rec[p] = dict(kummer=kummer_irregular(p), nodd=odd, neven=even, traj=traj,
                     onset=onset, first_drop=drop, drops=drops, maxneg=maxneg, lost=lost)
        print("  p=%3d  max v_p(den c_k)=%3d  precision losses=%d  (%.0fs)  onset=%s first drop=%s" % (
            p, maxneg, lost, dt, onset, drop), flush=True)
    KUM = {p for p in primes if rec[p]["kummer"]}
    NODD = {p for p in primes if rec[p]["nodd"]}
    NEVEN = {p for p in primes if rec[p]["neven"]}
    CHOI = {p for p in primes if rec[p]["first_drop"] is not None}
    NEM = NODD | NEVEN
    print("p-adic trajectories agree with the exact rationals for k <= %d on all %d primes: ok" % (KVAL, N))
    print("census range: 5 <= p <= %d, N = %d odd primes; Choi predicate through K = %d" % (P_MAX, N, K))
    print("  Kummer-irregular        : %d" % len(KUM))
    print("  Nemes-odd-irregular     : %d" % len(NODD))
    print("  Nemes-even-irregular    : %d" % len(NEVEN))
    print("  Nemes (odd or even)     : %d" % len(NEM))
    print("  Choi-irregular          : %d  %s" % (len(CHOI), sorted(CHOI)))
    print("  exclusively Choi        : %s" % sorted(CHOI - KUM - NEM))
    print("  Choi & Kummer = %d (independence null %.2f)" % (len(CHOI & KUM), len(CHOI) * len(KUM) / N))
    print("  Choi & Nemes  = %d (independence null %.2f)" % (len(CHOI & NEM), len(CHOI) * len(NEM) / N))
    print("  Kummer & Nemes = %d" % len(KUM & NEM))
    print("  triple K & N & C: %s" % sorted(CHOI & KUM & NEM))
    print("  known first drops (this run / expected):",
          [(p, rec[p]["first_drop"], kd) for p, kd in sorted(KNOWN_DROP.items()) if p <= P_MAX])
    print("  onset (p-3)/2 check:", all(rec[p]["onset"] == (p - 3) // 2 for p in CHOI))
    print("  largest first drop among the Choi primes:", max(rec[p]["first_drop"] for p in CHOI))
    print("2x2x2x2 table (Kummer, Nemes-odd, Nemes-even, Choi):")
    tab = {}
    for bits in product([0, 1], repeat=4):
        mem = [p for p in primes if ((p in KUM) == bool(bits[0])) and ((p in NODD) == bool(bits[1]))
               and ((p in NEVEN) == bool(bits[2])) and ((p in CHOI) == bool(bits[3]))]
        tab["".join(str(b) for b in bits)] = mem
        print("   %s : %3d  %s" % ("".join(str(b) for b in bits), len(mem), mem))
    with open("numerics/_census_p%d_K%d.json" % (P_MAX, K), "w", encoding="utf-8") as fh:
        json.dump(dict(P_MAX=P_MAX, K=K, NPREC=NPREC, primes=primes, table=tab,
                       choi={str(p): dict(onset=rec[p]["onset"], first_drop=rec[p]["first_drop"],
                                          drops=rec[p]["drops"]) for p in CHOI},
                       nemes_odd={str(p): rec[p]["nodd"] for p in NODD},
                       nemes_even={str(p): rec[p]["neven"] for p in NEVEN},
                       kummer={str(p): rec[p]["kummer"] for p in KUM}), fh)
    print("total time %.0fs" % (time.time() - t0))
