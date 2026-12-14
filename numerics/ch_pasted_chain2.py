# Verification of the corrected pasted chain (2026-12-14), part 2.
# Blocks:
#   A: corrected identity  C[2i-1] = 2 * sum_k C[2k] G(1/2+k) (-1)^{k+i}
#      2^{k-1/2-i} zeta(3/2+k-i) / (pi G(i))  -- optimal truncation, i=1..4,
#      target C[2i-1]/2.
#   B: polylog (Jonquiere) replacement: inner sum sum_{j>=1} (-1)^j z^j
#      zeta(3/2+k-j)/(2^j G(j))  vs  (-z/2)[Li_{1/2+k}(e^{-z/2}) -
#      G(1/2-k)(z/2)^{k-1/2}], k=0..6, z=0.5, 1.
#   C: LHS sum_i C[2i-1] z^i / 2 partial sums + closed form (z/4)[1-B(-z/2)],
#      B(w)=sum_{m>=1} E(m) w^{m-1}/(m-1)!.
#   D: outer-k ladder term magnitudes (Gevrey-1 growth), i=1, k=0..30.
# Deterministic mpmath; no nsimplify/identify; no PSLQ; no RH claims.
import mpmath as mp

mp.mp.dps = 40

# --- Nemes coefficients C[n] (recurrence, AGENTS.md) ---
NMAX = 141
C = [mp.mpf(0)] * (NMAX + 1)
C[0] = mp.mpf(1)
for n in range(1, NMAX + 1):
    s = mp.mpf(0)
    for k in range(1, n):
        s += C[k] * C[n - k] / (k + 1)
    C[n] = (mp.mpf(n + 1) / (n + 2)) * (C[n - 1] / n - s)

# hand anchors
assert abs(C[1] - mp.mpf(2) / 3) < mp.mpf('1e-38')
assert abs(C[2] - mp.mpf(1) / 12) < mp.mpf('1e-38')
assert abs(C[3] + mp.mpf(2) / 135) < mp.mpf('1e-38')
assert abs(C[4] - mp.mpf(1) / 864) < mp.mpf('1e-38')

# --- E(m) tree moments: E(1)=-1/3 exception, E(m)=(-1)^m (m-1)! 2^m C[2m-1] ---


def E(m):
    if m == 1:
        return -mp.mpf(1) / 3
    return (-1) ** m * mp.factorial(m - 1) * (mp.mpf(2) ** m) * C[2 * m - 1]


assert abs(E(2) + mp.mpf(8) / 135) < mp.mpf('1e-35')
assert abs(E(3) + mp.mpf(16) / 2835) < mp.mpf('1e-33')
assert abs(E(4) - mp.mpf(32) / 8505) < mp.mpf('1e-31')

# ============================================================
print('Block A: corrected identity, optimal truncation, target C[2i-1]/2')
print('=' * 60)


def correct_identity(i, K):
    # C[2i-1]/2 = sum_{k=0}^{K} C[2k] G(1/2+k) (-1)^{k+i} 2^{k-1/2-i}
    #             zeta(3/2+k-i) / (pi G(i))
    total = mp.mpf(0)
    for k in range(0, K + 1):
        total += C[2 * k] * mp.gamma(mp.mpf(1) / 2 + k) * ((-1) ** (k + i)) \
            * (mp.mpf(2) ** (k - mp.mpf(1) / 2 - i)) * mp.zeta(mp.mpf(3) / 2 + k - i)
    return total / (mp.pi * mp.gamma(i))


for i in range(1, 5):
    target = C[2 * i - 1] / 2
    best = None
    bestK = None
    for K in range(0, 45):
        v = correct_identity(i, K)
        err = abs(v - target)
        if best is None or err < best:
            best = err
            bestK = K
    # magnitude of the next term (K=bestK+1) to show optimal truncation
    k = bestK + 1
    nxt = abs(C[2 * k] * mp.gamma(mp.mpf(1) / 2 + k) * (mp.mpf(2) ** (k - mp.mpf(1) / 2 - i))
              * mp.zeta(mp.mpf(3) / 2 + k - i) / (mp.pi * mp.gamma(i)))
    # term-magnitude profile and coefficient ratios (diagnose the divergence)
    terms = [abs(C[2 * k] * mp.gamma(mp.mpf(1) / 2 + k) * (mp.mpf(2) ** (k - mp.mpf(1) / 2 - i))
                 * mp.zeta(mp.mpf(3) / 2 + k - i) / (mp.pi * mp.gamma(i))) for k in range(0, 31)]
    ratios = [terms[k + 1] / terms[k] for k in range(0, 30)]
    rmin = min(range(0, 30), key=lambda k: ratios[k])
    print('i=%d  K*=%2d  err=%s  next-term=%s  target=%s' %
          (i, bestK, mp.nstr(best, 3), mp.nstr(nxt, 3), mp.nstr(target, 12)))
    print('   |term_k| k=0,5,10,15,20,25: %s' %
          ', '.join(mp.nstr(terms[k], 3) for k in (0, 5, 10, 15, 20, 25)))
    print('   ratios t_{k+1}/t_k min at k=%d: %s; k=6: %s; k=10: %s; k=16: %s; k=20: %s'
          % (rmin, mp.nstr(ratios[rmin], 4), mp.nstr(ratios[6], 4),
             mp.nstr(ratios[10], 4), mp.nstr(ratios[16], 4), mp.nstr(ratios[20], 4)))

# ============================================================
print()
print('Block B: polylog replacement vs inner j-ladder')
print('=' * 60)


def inner_j_sum(k, z, J=80):
    # sum_{j>=1} (-1)^j z^j zeta(3/2+k-j) / (2^j G(j))
    total = mp.mpf(0)
    for j in range(1, J + 1):
        total += ((-1) ** j) * (z ** j) * mp.zeta(mp.mpf(3) / 2 + k - j) \
            / ((mp.mpf(2) ** j) * mp.gamma(j))
    return total


def polylog_form(k, z):
    # (-z/2) [ Li_{1/2+k}(e^{-z/2}) - G(1/2-k) (z/2)^{k-1/2} ]
    u = z / 2
    return (-z / 2) * (mp.polylog(mp.mpf(1) / 2 + k, mp.e ** (-u))
                       - mp.gamma(mp.mpf(1) / 2 - k) * u ** (k - mp.mpf(1) / 2))


for z in [mp.mpf('0.5'), mp.mpf(1)]:
    for k in range(0, 7):
        a = inner_j_sum(k, z)
        b = polylog_form(k, z)
        print('z=%-4s k=%d  series=%s  polylog=%s  diff=%s'
              % (mp.nstr(z, 3), k, mp.nstr(a, 12), mp.nstr(b, 12),
                 mp.nstr(abs(a - b), 3)))

# ============================================================
print()
print('Block C: LHS sum_i C[2i-1] z^i / 2 vs closed form (z/4)[1-B(-z/2)]')
print('=' * 60)


def B(w, M=70):
    # B(w)=sum_{m>=1} E(m) w^{m-1}/(m-1)!
    total = mp.mpf(0)
    for m in range(1, M + 1):
        total += E(m) * (w ** (m - 1)) / mp.factorial(m - 1)
    return total


for z in [mp.mpf('0.5'), mp.mpf(1), mp.mpf(2)]:
    partial = mp.mpf(0)
    last = None
    for i in range(1, 61):
        partial += C[2 * i - 1] * (z ** i) / 2
    closed = (z / 4) * (1 - B(-z / 2))
    print('z=%-4s  partial(60)=%s  closed=%s  diff=%s'
          % (mp.nstr(z, 3), mp.nstr(partial, 15), mp.nstr(closed, 15),
             mp.nstr(abs(partial - closed), 3)))
    # show convergence of partial sums
    ps = mp.mpf(0)
    seq = []
    for i in range(1, 41):
        ps += C[2 * i - 1] * (z ** i) / 2
        if i in (10, 20, 30, 40):
            seq.append(mp.nstr(ps, 12))
    print('   partials i=10,20,30,40: %s' % ', '.join(seq))

# ============================================================
print()
print('Block D: outer-k ladder term magnitudes (i=1), Gevrey-1 check')
print('=' * 60)
print('k : |term_k| for i=1')
for k in range(0, 31):
    t = abs(C[2 * k] * mp.gamma(mp.mpf(1) / 2 + k)
            * (mp.mpf(2) ** (k - mp.mpf(1) / 2 - 1)) * mp.zeta(mp.mpf(3) / 2 + k - 1)
            / (mp.pi * mp.gamma(1)))
    print('%2d  %s' % (k, mp.nstr(t, 5)))
print()
print('DONE')
