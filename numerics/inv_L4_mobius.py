# -*- coding: utf-8 -*-
r"""
inv_L4_mobius.py -- numerical checks for §4 of notes/RESEARCH_PLAN_LAMBERT_POLYLOG.md
(Möbius twist  Q(x) = sum_{n>=1} mu(n) n^{-1/2} L(nx),  L(x) = W_0(e^{-1-x})/(1+W_0(e^{-1-x}))).

Companion of notes/INVESTIGATION_L4_MOBIUS.md.   Run:  python numerics/inv_L4_mobius.py

Everything here is floating point (float64 for the sums, mpmath for the
special functions); no interval arithmetic.  Sizes: x in [1e-5, 1],
n_max = ceil(58/x) + 20  (L(y) <= e^{-1-y}).
"""
import math, time, sys
import numpy as np
import mpmath
from mpmath import mp

T0 = time.time()
def lap(msg):
    print(f"[{time.time()-T0:7.1f} s] {msg}", flush=True)

XMIN = 1e-5
NMAX = int(math.ceil(58.0 / XMIN)) + 20
QUICK = "--quick" in sys.argv

# ------------------------------------------------------------------
# 1. Möbius sieve (pure Python)
# ------------------------------------------------------------------
def sieve_mu(N):
    isp = bytearray([1]) * (N + 1)
    isp[0:2] = b"\x00\x00"
    mu = [1] * (N + 1)
    mu[0] = 0
    for p in range(2, N + 1):
        if isp[p]:
            for m in range(2 * p, N + 1, p):
                isp[m] = 0
            for m in range(p, N + 1, p):
                mu[m] = -mu[m]
            for m in range(p * p, N + 1, p * p):
                mu[m] = 0
    return mu

lap(f"sieving mu up to {NMAX} ...")
mu_list = sieve_mu(NMAX)
MU = np.array(mu_list, dtype=np.int8)
del mu_list
NZ = np.nonzero(MU)[0]; NZ = NZ[NZ >= 1]          # indices with mu != 0
Mert = np.cumsum(MU.astype(np.int64))
lap(f"sieve done; M(10^4)={Mert[10**4]}, M(10^5)={Mert[10**5]}, M(3*10^5)={Mert[3*10**5]}, M(NMAX)={Mert[NMAX]}")
print("   (expected M(10^4)=-23, M(10^5)=-48)")
# sum mu(n)/n^2 vs 1/zeta(2)
s2 = math.fsum(MU[n] / float(n * n) for n in range(1, NMAX + 1))
with mp.workdps(30):
    err = abs(s2 - float(1 / mpmath.zeta(2)))
print(f"   |sum_{{n<={NMAX}}} mu(n)/n^2 - 1/zeta(2)| = {err:.3e}  (tail ~ 1/(N log N))")

# ------------------------------------------------------------------
# L(x) in float64 (Halley iteration for W) and in mpmath
# ------------------------------------------------------------------
def R_np(y):
    """r = W_0(e^{-1-y}) for an array y >= 0 (float64, ~1 ulp)."""
    a = np.exp(-1.0 - y)
    r = np.where(a < 0.25, a * (1.0 - a + 1.5 * a * a), 0.27)
    for _ in range(6):
        e = np.exp(r)
        f = r * e - a
        r = r - f / (e * (r + 1.0) - (r + 2.0) * f / (2.0 * r + 2.0))
    return r

def L_np(y):
    r = R_np(y)
    return r / (1.0 + r)

def n_max(x):
    return int(math.ceil(58.0 / x)) + 20

def Q64(x):
    """Q(x) = sum mu(n) n^{-1/2} L(nx), float64 terms, exactly rounded sum (math.fsum)."""
    idx = NZ[NZ <= n_max(x)]
    y = idx.astype(np.float64) * x
    terms = (MU[idx].astype(np.float64)) * L_np(y) / np.sqrt(idx.astype(np.float64))
    return math.fsum(terms)

def Q64_raw(x):
    """Same sum with plain (uncompensated) float64 accumulation, for comparison."""
    idx = NZ[NZ <= n_max(x)]
    y = idx.astype(np.float64) * x
    return float(np.sum((MU[idx].astype(np.float64)) * L_np(y) / np.sqrt(idx.astype(np.float64))))

def L45(y):
    """L(y) at >=45 digits from the float64 start (1 Halley step: 1e-16 -> 1e-48)."""
    r0 = float(R_np(np.array([float(y)]))[0])
    a = mp.exp(-1 - y)
    r = mp.mpf(r0) if r0 > 0 else a
    e = mp.exp(r); f = r * e - a
    r = r - f / (e * (r + 1) - (r + 2) * f / (2 * r + 2))
    return r / (1 + r)

def Q45(x, nmax):
    """High-precision Q(x) with n <= nmax (tail bounded by e^{-1} e^{-nmax x}/(sqrt(nmax) x))."""
    x = mp.mpf(x)
    idx = NZ[NZ <= nmax].astype(np.float64)
    r0 = R_np(idx * float(x))
    tot = mp.mpf(0)
    xl = float(x)
    sgn = MU[NZ[NZ <= nmax]].astype(np.float64)
    sq = np.sqrt(idx)
    # process in chunks to limit memory of mp lists
    CH = 20000
    for c0 in range(0, len(idx), CH):
        sl = slice(c0, c0 + CH)
        al = [mp.exp(-1 - mp.mpf(float(yy))) for yy in (idx[sl] * xl)]
        rr = []
        for r0f, aa in zip(r0[sl], al):
            r = mp.mpf(float(r0f)) if r0f > 0 else aa
            e = mp.exp(r); f = r * e - aa
            r = r - f / (e * (r + 1) - (r + 2) * f / (2 * r + 2))
            rr.append(r / (1 + r))
        for s_, q_, l_ in zip(sgn[sl].tolist(), sq[sl].tolist(), rr):
            tot += mp.mpf(s_) * l_ / mp.mpf(q_)
    tail = mp.exp(-1 - nmax * x) / (mp.sqrt(nmax) * x)
    return tot, tail

# check L against its alternating series  L(y) = (1/sqrt(2pi)) sum (-1)^{m-1} w(m) m^{-1/2} e^{-m y}
def gstar(m):
    return mp.gamma(m) * mp.power(m, mp.mpf(1) / 2 - m) * mp.exp(m) / mp.sqrt(2 * mp.pi)
with mp.workdps(50):
    for yv in [mp.mpf('0.2'), mp.mpf('1'), mp.mpf('3')]:
        ser = mp.fsum([(-1) ** (m - 1) / gstar(m) / mp.sqrt(m) * mp.exp(-m * yv) for m in range(1, 400)]) / mp.sqrt(2 * mp.pi)
        d = abs(ser - L45(yv))
        print(f"L series check: y={float(yv)}  |series - L| = {mp.nstr(d, 3)}  L={mp.nstr(ser, 25)}")
    for yv in [0.0, 0.3, 2.0, 10.0]:
        d = abs(float(L_np(np.array([yv]))[0]) - float(L45(mp.mpf(yv))))
        print(f"L float64 vs 45-digit at y={yv}: |diff| = {d:.2e}")
    print(f"L(0) = {mp.nstr(L45(mp.mpf(0)), 30)}  e^{{-1}} = {mp.nstr(mp.exp(-1), 30)}")

# ------------------------------------------------------------------
# 2. Euler–Hasse series for eta_*(s)  (120 terms, dps 90)
# ------------------------------------------------------------------
EH_TERMS = 120
def eta_star(s, terms=EH_TERMS, dps=90):
    with mp.workdps(dps):
        s = mp.mpf(s) if isinstance(s, (int, float, mp.mpf)) else mp.mpc(s)
        f = [mp.power(k + 1, -s) / gstar(k + 1) for k in range(terms + 1)]
        tot = mp.mpf(0)
        for n in range(terms + 1):
            inner = mp.fsum([mp.mpf(math.comb(n, k)) * f[k] for k in range(n + 1) if k % 2 == 0]) \
                  - mp.fsum([mp.mpf(math.comb(n, k)) * f[k] for k in range(n + 1) if k % 2 == 1])
            tot += inner / mp.power(2, n + 1)
        return +tot

lap("eta_*(s) by Euler–Hasse ...")
with mp.workdps(90):
    e_half = eta_star(0.5)
    e_half2 = eta_star(0.5, terms=140)
    print(f"eta_*(1/2) [120 terms] = {mp.nstr(e_half, 40)}")
    print(f"eta_*(1/2) [140 terms] = {mp.nstr(e_half2, 40)}   |diff| = {mp.nstr(abs(e_half - e_half2), 3)}")
    print(f"L(0)*sqrt(2pi)        = {mp.nstr(L45(mp.mpf(0)) * mp.sqrt(2 * mp.pi), 40)}  (should be eta_*(1/2))")
with mp.workdps(50):
    c0_mp = eta_star(0.5) / (mp.sqrt(2 * mp.pi) * mpmath.zeta(0.5))
    print(f"zeta(1/2) = {mp.nstr(mpmath.zeta(0.5), 40)}")
    print(f"c_0 = eta_*(1/2)/(sqrt(2pi) zeta(1/2)) = {mp.nstr(c0_mp, 40)}")
    c0 = float(c0_mp)

# ------------------------------------------------------------------
# 3. Validation of the float64 sums against 45-digit evaluation
# ------------------------------------------------------------------
lap("validation of float64 Q against mpmath (dps 45)")
if not QUICK:
    for xv, nm in [(1e-3, n_max(1e-3)), (1e-4, 10**5)]:
        with mp.workdps(45):
            q45, tail = Q45(xv, nm)
        # add the float64 part beyond nm (its absolute size is < 1e-8, float64 error negligible)
        idx = NZ[NZ > nm]; idx = idx[idx <= n_max(xv)]
        rest = math.fsum(MU[idx].astype(np.float64) * L_np(idx.astype(np.float64) * xv) / np.sqrt(idx.astype(np.float64)))
        q45 = float(q45) + rest
        q64 = Q64(xv); qraw = Q64_raw(xv)
        print(f"x={xv:g}: Q45 (mpmath for n<={nm:g}, float64 beyond) = {q45:.18f}   mpmath tail-of-sum bound {mp.nstr(tail, 2)}")
        print(f"          Q64(fsum) - Q45 = {q64 - q45:+.3e}   Q64(plain) - Q45 = {qraw - q45:+.3e}")
        sys.stdout.flush()
with mp.workdps(45):
    for xv in [0.3, 0.05, 5e-3]:
        q45, tail = Q45(xv, n_max(xv))
        print(f"x={xv:g}: Q64(fsum) - Q45 = {Q64(xv) - float(q45):+.3e}   Q64(plain) - Q45 = {Q64_raw(xv) - float(q45):+.3e}")

# ------------------------------------------------------------------
# 4. Q(x) on a grid; behaviour of Q(x) - c_0; Taylor residues r_j
# ------------------------------------------------------------------
lap("Q(x) on the grid [1e-5, 1]")
with mp.workdps(50):
    rj = []
    for j in range(0, 9):
        val = (-1) ** j * eta_star(0.5 - j, terms=120) / (mp.factorial(j) * mp.sqrt(2 * mp.pi) * mpmath.zeta(0.5 - j))
        rj.append(val)
    print("Taylor-type residues  r_j = (-1)^j eta_*(1/2-j) / (j! sqrt(2pi) zeta(1/2-j)):")
    for j in range(0, 9):
        print(f"   j={j}:  r_j = {mp.nstr(rj[j], 22)}")
rj_f = [float(v) for v in rj]
with mp.workdps(50):
    tm = []
    print("Trivial-zero residues  t_m = Gamma(-2m-1/2) eta_*(-2m) / (sqrt(2pi) zeta'(-2m)),  poles at v = -2m-1/2, terms t_m x^{2m+1/2}:")
    for m in range(1, 4):
        zp = mpmath.zeta(-2 * m, derivative=1)
        val = mp.gamma(-mp.mpf(1) / 2 - 2 * m) * eta_star(-2 * m, terms=120) / (mp.sqrt(2 * mp.pi) * zp)
        tm.append(val)
        print(f"   m={m}:  zeta'({-2*m}) = {mp.nstr(zp, 22)},  eta_*({-2*m}) = {mp.nstr(eta_star(-2 * m, terms=120), 22)},  t_m = {mp.nstr(val, 22)}")
    print(f"   check: zeta'(-2) should be -zeta(3)/(4 pi^2) = {mp.nstr(-mp.zeta(3) / (4 * mp.pi**2), 22)}")
tm_f = [float(v) for v in tm]

def asym(x, J=8, M=3):
    """c_0 + Taylor-type terms (Gamma poles) + trivial-zero terms."""
    return c0 + sum(rj_f[j] * x ** j for j in range(1, J + 1)) + sum(tm_f[m - 1] * x ** (2 * m + 0.5) for m in range(1, M + 1))

xs = np.geomspace(XMIN, 1.0, 61)
Qs = np.array([Q64(float(x)) for x in xs])
lap("grid done")
print("\nTable 3: Q(x), Q(x)-c_0, and the ratio to x  (float64, exactly rounded sums)")
print("| x | Q(x) | Q(x)-c_0 | (Q(x)-c_0)/x | Q(x) - [c_0 + sum_{j<=8} r_j x^j + sum_{m<=3} t_m x^{2m-1/2}] |")
print("|---:|---:|---:|---:|---:|")
for x, q in zip(xs, Qs):
    if x > 0.4 and abs(math.log10(x) % 1.0) > 0.3:   # print a subset
        continue
    tay = asym(x)
    print(f"| {x:.3e} | {q:.15f} | {q - c0:+.6e} | {(q - c0) / x:+.6f} | {q - tay:+.3e} |")

# ------------------------------------------------------------------
# 5. Mellin identity  int x^{v-1} Q(x) dx = Gamma(v)/sqrt(2pi) * eta_*(1/2+v)/zeta(1/2+v)
# ------------------------------------------------------------------
lap("Mellin identity check (x = e^{-u}, Gauss–Legendre, 64 nodes per unit panel)")
nodes, weights = np.polynomial.legendre.leggauss(64)
def mellin_lhs(v):
    U1 = 11.5
    tot = 0j
    panels = [(a, a + 1.0) for a in range(-6, 11)] + [(11.0, U1)]
    for a, b in panels:
        u = 0.5 * (b - a) * nodes + 0.5 * (b + a)
        w = 0.5 * (b - a) * weights
        if a >= 6:
            # x < e^{-6}: the direct sum has > 2.3e4..6.4e6 terms; use the residue model instead
            # (Q - asym = O(1.1e-11) there, weighted by e^{-1.5 u} <= e^{-9}: error < 1e-15)
            qv = np.array([asym(float(math.exp(-uu))) for uu in u])
        else:
            qv = np.array([Q64(float(math.exp(-uu))) for uu in u])
        tot += np.sum(w * np.exp(-u * v) * qv)
    # tail u > U1 (x < e^{-U1}): Q(x) = asym(x) + O(1.1e-11) there, integrate the model exactly
    for j in range(0, 9):
        tot += rj_f[j] * np.exp(-U1 * (v + j)) / (v + j)
    for m in range(1, 4):
        tot += tm_f[m - 1] * np.exp(-U1 * (v + 2 * m + 0.5)) / (v + 2 * m + 0.5)
    return tot

with mp.workdps(50):
    vs = [mp.mpf('1.5'), mp.mpf(2), mp.mpc('2.5', '0.3')]
    print("\nTable 2: Mellin identity")
    print("| v | LHS (integral of Q) | RHS = Gamma(v) eta_*(1/2+v)/(sqrt(2pi) zeta(1/2+v)) | relative error |")
    print("|---|---:|---:|---:|")
    for v in vs:
        lhs = mellin_lhs(complex(v))
        rhs = mp.gamma(v) * eta_star(0.5 + v, terms=120) / (mp.sqrt(2 * mp.pi) * mpmath.zeta(0.5 + v))
        rel = abs(lhs - complex(rhs)) / abs(complex(rhs))
        print(f"| {mp.nstr(v, 6)} | {lhs.real:.15f}{lhs.imag:+.3e}i | {mp.nstr(rhs, 25)} | {rel:.2e} |")
        sys.stdout.flush()

# ------------------------------------------------------------------
# 6. Zeros, residues c_rho, fit of the first oscillation
# ------------------------------------------------------------------
lap("zeros of zeta and residues")
K = 8
with mp.workdps(40):
    c = []
    for k in range(1, K + 1):
        rho = mpmath.zetazero(k)
        zp = mpmath.zeta(rho, derivative=1)
        ck = mp.gamma(rho - mp.mpf(1) / 2) * eta_star(rho, terms=120) / (mp.sqrt(2 * mp.pi) * zp)
        c.append((rho, ck))
        print(f"rho_{k} = {mp.nstr(rho, 25)}   c_{k} = {mp.nstr(ck, 22)}   |c_{k}| = {mp.nstr(abs(ck), 8)}")
        sys.stdout.flush()
    rho1, c1 = c[0]
    print(f"reference value: Re = 5.1365828737109086640e-12, Im = 1.5813123610957603009e-12")
    print(f"here:            Re = {mp.nstr(mp.re(c1), 22)}, Im = {mp.nstr(mp.im(c1), 22)}")
    gam1 = float(mp.im(rho1)); cf = complex(c1)
    print(f"eta_*(rho_1) = {mp.nstr(eta_star(rho1, terms=120), 22)},  zeta'(rho_1) = {mp.nstr(mpmath.zeta(rho1, derivative=1), 22)}")
    print(f"sum_{{k=2..{K}}} 2|c_k| = {mp.nstr(2 * sum(abs(ck) for _, ck in c[1:]), 8)}")

# fit  D(x) = Q(x) - asym(x; J, M)  ~  a cos(gamma1 u) + b sin(gamma1 u),  u = log(1/x)
def fit(xs_, J, M=3):
    u = -np.log(xs_)
    D = np.array([Q64(float(x)) for x in xs_]) - np.array([asym(x, J, M) for x in xs_])
    A = np.column_stack([np.cos(gam1 * u), np.sin(gam1 * u)])
    coef, *_ = np.linalg.lstsq(A, D, rcond=None)
    resid = D - A @ coef
    cfit = (coef[0] - 1j * coef[1]) / 2
    return cfit, resid, D

print("\nTable 5: fit of the first oscillation (model a cos(g1 u) + b sin(g1 u), u = log(1/x))")
print("| x-range | (J Taylor terms, M trivial-zero terms) removed | fitted c_1 | theory c_1 | |fit-theory|/|c_1| | max|residual| | rms|residual| |")
print("|---|---:|---:|---:|---:|---:|---:|")
for (lo, hi, J, M) in [(1e-5, 1e-4, 8, 3), (1e-5, 1e-3, 8, 3), (1e-4, 1e-3, 8, 3), (1e-4, 1e-3, 8, 0), (1e-5, 1e-3, 0, 0), (1e-3, 1e-2, 8, 3), (1e-3, 1e-2, 8, 0)]:
    xg = np.geomspace(lo, hi, 40)
    cfit, resid, D = fit(xg, J, M)
    print(f"| [{lo:g}, {hi:g}] | ({J}, {M}) | {cfit.real:+.6e}{cfit.imag:+.3e}i | {cf.real:+.6e}{cf.imag:+.3e}i | {abs(cfit - cf) / abs(cf):.2e} | {np.max(np.abs(resid)):.2e} | {np.sqrt(np.mean(resid ** 2)):.2e} |")
    sys.stdout.flush()

print(f"\namplitude 2|c_1| = {2 * abs(cf):.6e};   2|c_2| = {2 * abs(complex(c[1][1])):.3e};   period in u = {2 * math.pi / gam1:.4f}")
print("Taylor-term sizes at x=1e-5: " + ", ".join(f"|r_{j}|x^{j}={abs(rj_f[j]) * 1e-5 ** j:.1e}" for j in range(1, 6)))
print("Taylor-term sizes at x=1e-3: " + ", ".join(f"|r_{j}|x^{j}={abs(rj_f[j]) * 1e-3 ** j:.1e}" for j in range(1, 8)))
print("Trivial-zero term sizes at x=1e-3: " + ", ".join(f"|t_{m}|x^{{2m+1/2}}={abs(tm_f[m - 1]) * 1e-3 ** (2 * m + 0.5):.1e}" for m in range(1, 4)))
print("Trivial-zero term sizes at x=1e-5: " + ", ".join(f"|t_{m}|x^{{2m+1/2}}={abs(tm_f[m - 1]) * 1e-5 ** (2 * m + 0.5):.1e}" for m in range(1, 4)))

# ------------------------------------------------------------------
# 7. Binet bound and margin (task 6)
# ------------------------------------------------------------------
with mp.workdps(40):
    sig = mp.mpf(1) / 2
    bound = (1 - mp.power(2, -sig)) / 12 * mpmath.zeta(2 * sig + 2) / mpmath.zeta(sig + 1) \
            - mpmath.zeta(sig + 2) / 288 - mpmath.zeta(sig + 3) / 360
    actual = abs(e_half - (1 - mp.sqrt(2)) * mpmath.zeta(sig))
    crude = (mp.mpf(2) / 7 / 12) * (mp.mpf(9) / 8 + mp.mpf(1) / 27) / (1 + mp.mpf(25) / 14) - mp.mpf(5) / 3 / 288 - mp.mpf(7) / 5 / 360
    print("\nTable 6: Binet margin at sigma = 1/2")
    print(f"   bound (exact zeta values)      = {mp.nstr(bound, 20)}")
    print(f"   bound (rational bounds of §4)  = {mp.nstr(crude, 20)}   (> 2.5e-4: {crude > mp.mpf('2.5e-4')})")
    print(f"   |eta_*(1/2) - eta(1/2)| actual = {mp.nstr(actual, 20)}")
    # the Binet-type inequality itself
    worst = 0
    for n in range(1, 2001):
        wn = 1 / gstar(n)
        lhs = wn - 1 + mp.mpf(1) / (12 * n)
        rhsb = mp.mpf(1) / (288 * n * n) + mp.mpf(1) / (360 * n ** 3)
        worst = max(worst, float(lhs / rhsb))
        assert lhs > 0 and lhs < rhsb, n
    print(f"   0 < w(n)-1+1/(12n) < 1/(288n^2)+1/(360n^3) verified for n<=2000; max ratio lhs/rhs = {worst:.4f}")
    for n in [1, 2, 5, 10]:
        wn = 1 / gstar(n)
        print(f"   n={n}: w(n)-1+1/(12n) = {mp.nstr(wn - 1 + mp.mpf(1) / (12 * n), 12)},  bound = {mp.nstr(mp.mpf(1) / (288 * n * n) + mp.mpf(1) / (360 * n ** 3), 12)}")

lap("done")
