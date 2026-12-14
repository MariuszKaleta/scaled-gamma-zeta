# Verification of the pasted branch-pair identities (2026-12-14).
# The user's pasted forms re-dress the verified chain as the Lambert-W branch pair:
#   W_0   = -1 + X(z) - G_o^{-1}(z)      (+ sign on the even Puiseux half)
#   W_-1  = -1 - X(z) - G_o^{-1}(z)      (- sign)
# with X(z) = G^{-1}(z) (convergent Puiseux in sqrt(2z), radius 2pi) and the shared
# bracket G_o^{-1}(z) written as the double half-zeta ladder (Formula (2) of
# notes/NOTE_ProductLog_zeta_expansion.md; F4 split).
#
# Blocks:
#   T1: branch pair from X, G_o^{-1} vs mp.lambertw branches 0 and -1
#       (branch 0 already verified in ch02_ProductLog_zeta_expansion.py; branch -1 NEW);
#       plus the two Puiseux halves separately vs X(z), G_o^{-1}(z).
#   T2: pasted double ladder (Formula (2)) vs G_o^{-1}(z) at K=I=4,8,12,16
#       -> expect the asymptotic signature of section 3.7 (~1e-4 at optimum).
#   T3: assembled pasted branch forms vs mp.lambertw (both branches).
#   T4: diagnostic - partial sums of the second (zeta(1/2+i)) outer term at
#       z=0.5 (divergent side) vs z=2 (Laurent-convergent side).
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

# hand anchors (AGENTS.md)
assert mp.nstr(C[1], 30) == mp.nstr(mp.mpf(2) / 3, 30)
assert mp.nstr(C[2], 30) == mp.nstr(mp.mpf(1) / 12, 30)


# --- master action G(p) and its inverse X(z) ---
def Gact(p):
    # G(p) = p coth p - 1 + log(sinh p / p); series near 0 for safety
    if abs(p) < mp.mpf('0.05'):
        # G = p^2/2 - p^4/36 + p^6/405 - ...
        w = p * p
        return w / 2 - w * w / 36 + w ** 3 / 405 - 202 * w ** 4 / 2551500
    return p * mp.coth(p) - 1 + mp.log(mp.sinh(p) / p)


def Xinv(z):
    # X(z) = G^{-1}(z) > 0, unique positive solution of G(p) = z
    p0 = mp.sqrt(2 * z)
    p = mp.findroot(lambda t: Gact(t) - z, p0)
    return p


def qact(p):
    # q(p) = p coth p - 1; G_o^{-1}(z) = q(X(z))
    return p * mp.coth(p) - 1


def Goinv(z):
    return qact(Xinv(z))


# --- the two Puiseux halves (Formula (1)) ---
def Xeven(z, K=65):
    # X(z) = sum_k C[2k] (2z)^{k+1/2} / (1+2k)   (convergent, radius 2pi)
    tot = mp.mpf(0)
    for k in range(0, K + 1):
        tot += C[2 * k] * (2 * z) ** (k + mp.mpf('0.5')) / (1 + 2 * k)
    return tot


def Oodd(z, K=65):
    # G_o^{-1}(z) = sum_k C[2k+1] (2z)^{k+1} / (2(k+1))  (formal; converges for z<2pi here)
    tot = mp.mpf(0)
    for k in range(0, K + 1):
        tot += C[2 * k + 1] * (2 * z) ** (k + 1) / (2 * (k + 1))
    return tot


# --- Formula (2): the pasted double half-zeta ladder ---
def Dladder(z, K, I):
    z1 = mp.mpf(1) / 2
    sq2pi = mp.sqrt(2)
    # part 1: sum_k C[2k] G(1/2+k) (2z)^k * [ sum_i zeta(1/2-i)(-1)^{1+i} z^{1+i}/(sqrt2 pi G(2+i+k)) ]
    part1 = mp.mpf(0)
    for k in range(0, K + 1):
        inner = mp.mpf(0)
        for i in range(0, I + 1):
            inner += mp.zeta(z1 - i) * (-1) ** (1 + i) * (z ** (1 + i)) \
                     / (sq2pi * mp.pi * mp.gamma(2 + i + k))
        part1 += C[2 * k] * mp.gamma(z1 + k) * (2 * z) ** k * inner
    # part 2: sum_i zeta(1/2+i)(-1)^i/(pi sqrt2) * [ sum_{k>=i} G(1/2+k) C[2k] 2^k / G(2+k-i) z^{1+k-i} ]
    part2 = mp.mpf(0)
    for i in range(1, I + 1):
        inner = mp.mpf(0)
        for k in range(i, K + 1):
            inner += mp.gamma(z1 + k) * C[2 * k] * (2 ** k) / mp.gamma(2 + k - i) \
                     * (z ** (1 + k - i))
        part2 += mp.zeta(z1 + i) * ((-1) ** i) / (mp.pi * sq2pi) * inner
    return part1 - part2


ZLIST = [mp.mpf('0.5'), mp.mpf(1), mp.mpf(2)]

# ============================================================
print('T1: branch pair from X(z), G_o^-1(z) vs mp.lambertw branches 0 / -1')
print('=' * 68)
for z in ZLIST:
    xz = Xinv(z)
    go = Goinv(z)
    w0 = -1 + xz - go
    wm1 = -1 - xz - go
    t0 = mp.lambertw(-mp.e ** (-1 - z), 0)
    tm1 = mp.lambertw(-mp.e ** (-1 - z), -1)
    print('z=%-5s G(p)=z resid=%.2e' % (mp.nstr(z, 3), abs(Gact(xz) - z)))
    print('   W_0  formula=%s' % mp.nstr(w0, 18))
    print('        branch0=%s  diff=%.3e' % (mp.nstr(t0, 18), abs(w0 - t0)))
    print('   W_-1 formula=%s' % mp.nstr(wm1, 18))
    print('        bran-1=%s  diff=%.3e' % (mp.nstr(tm1, 18), abs(wm1 - tm1)))
    # Puiseux halves separately
    xe = Xeven(z)
    oo = Oodd(z)
    print('   even half vs X(z): diff=%.3e   odd half vs G_o^-1: diff=%.3e'
          % (abs(xe - xz), abs(oo - go)))
print()

# ============================================================
print('T2: pasted double ladder (Formula (2)) vs G_o^-1(z)')
print('=' * 68)
for z in ZLIST:
    go = Goinv(z)
    print('z=%-5s  G_o^-1 = %s' % (mp.nstr(z, 3), mp.nstr(go, 15)))
    for KI in (4, 8, 12, 16):
        d = Dladder(z, KI, KI)
        print('   K=I=%2d  diff=%.3e   (part1=%.6f, part2=%.6f)'
              % (KI, abs(d - go), mp.nstr(mp.re(Dladder(z, KI, KI) - 0), 8)
                 if False else abs(d - go), 0))
print()

# ============================================================
print('T3: assembled pasted branch forms vs mp.lambertw')
print('=' * 68)
for z in ZLIST:
    xe = Xeven(z)
    t0 = mp.lambertw(-mp.e ** (-1 - z), 0)
    tm1 = mp.lambertw(-mp.e ** (-1 - z), -1)
    for KI in (8, 12):
        d = Dladder(z, KI, KI)
        w0f = -1 + xe - d
        wm1f = -1 - xe - d
        print('z=%-5s K=I=%2d  W_0 diff=%.3e   W_-1 diff=%.3e'
              % (mp.nstr(z, 3), KI, abs(w0f - t0), abs(wm1f - tm1)))
print()

# ============================================================
print('T4: diagnostic - second outer term (zeta(1/2+i) ladder) partial sums')
print('=' * 68)
z1 = mp.mpf(1) / 2
sq2pi = mp.sqrt(2)
for z in [mp.mpf('0.5'), mp.mpf(2)]:
    print('z=%s' % mp.nstr(z, 3))
    for KI in (4, 8, 12, 16):
        part2 = mp.mpf(0)
        for i in range(1, KI + 1):
            inner = mp.mpf(0)
            for k in range(i, KI + 1):
                inner += mp.gamma(z1 + k) * C[2 * k] * (2 ** k) / mp.gamma(2 + k - i) \
                         * (z ** (1 + k - i))
            part2 += mp.zeta(z1 + i) * ((-1) ** i) / (mp.pi * sq2pi) * inner
        print('   I=K=%2d  part2=%s' % (KI, mp.nstr(part2, 12)))
print()
print('DONE')
