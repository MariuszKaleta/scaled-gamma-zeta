# -*- coding: utf-8 -*-
# ch_critline_checks_2026-12-14.py
# Numerical verification ON the critical line (Re s = 1/2), first zeta zero rho_1.
# Reuses machinery from ch_D_proof_2026-12-13.py (gstar, GL panels, Mk_1d Fourier
# route) and ch13_C_rouche.py (phi_s / E_series / R_of_w for C(s)).
#
# Blocks (run separately via TBLK env var; checkpoints to _critline_checks.log):
#   T1  R(rho_1) by three routes, agreement, |R| bracket
#   T1b route (iii): Fourier master double-integral at complex weight (split)
#   T2  zeta_*(rho_1) + Newton zero w_1^* = rho_1 - R/zeta'
#   T3  Ramanujan sum: sqrt(2pi) E(1 - i g1) = zeta(1/2 + i g1) + C(1 - i g1)
#   T4  height sweep R(1/2+it), two routes, agreement
#   T5  one-sided law Re R(1/2+it) < 0
#
# Deterministic mpmath only; no nsimplify/identify; NO RH claims.

import os, sys, time
from fractions import Fraction

import mpmath as mp
import numpy as np

mp.mp.dps = 40

# ---------------------------------------------------------------- console/log
LOG = open("numerics/_critline_checks.log", "a", encoding="utf-8")
def p(s=""):
    try:
        print(s)
    except Exception:
        s = s.encode("ascii", "replace").decode("ascii")
        print(s)
    try:
        LOG.write(s + "\n"); LOG.flush()
    except Exception:
        pass
def ns(x, d=25):
    return mp.nstr(x, d)

mpf = mp.mpf; mpc = mp.mpc
pi = mp.pi; exp = mp.exp; log = mp.log; sqrt = mp.sqrt
gamma = mp.gamma; loggamma = mp.loggamma
zeta = mp.zeta
SQ2PI = sqrt(2*pi); INV_SQ2PI = 1/SQ2PI

# ------------------------------------------------------------------ constants
G1 = mp.zetazero(1)                 # 1/2 + 14.134725141734693... i
TG1 = mp.im(G1)
RHO1 = mpc(mp.mpf("0.5"), TG1)

R_HALF_ANCHOR = mp.mpf("-0.210731007611081")     # R(1/2) anchor
R_32_ANCHOR   = mp.mpf("-0.105747074054488")     # R(3/2) anchor
E1_HALF_BOUND = mp.mpf("0.0069669381")           # |E_1| <= E_1(1/2) = 0.00697
R_ABS_LO = mp.mpf("0.0313780143")                # 1/12 * zeta(3)/zeta(3/2) ... floor
R_ABS_HI = mp.mpf("0.210731")                    # -R(1/2)

# inverse-Stirling coefficients d_j:  1/Gamma*(n) - 1 = sum_j d_j n^{-j}
# PROGRAMMATIC generator (the previously hand-recorded DJ[6]/DJ[7] were WRONG,
# see the erratum in notes/NOTE_critline_checks_2026-12-14.md):
#   log Gamma*(x) = sum_{n>=1} B_{2n}/(2n(2n-1)) x^{-(2n-1)} =: h(1/x), so
#   1/Gamma*(x) = exp(-h(u)) as a power series in u = 1/x; coefficients from
#   the recursion k*a_k = -sum_{m>=1} m*h_m*a_{k-m}.  Exact-rational check below.
def build_cs(N):
    h = [mpf(0)] * (N + 1)
    for n in range(1, (N // 2) + 2):
        k = 2 * n - 1
        if k <= N:
            h[k] = mp.bernoulli(2 * n) / (2 * n * (2 * n - 1))
    a = [mpf(0)] * (N + 1)
    a[0] = mpf(1)
    for k in range(1, N + 1):
        sacc = mpf(0)
        for m in range(1, k + 1):
            sacc += m * h[m] * a[k - m]
        a[k] = -sacc / k
    return a

CS_ALL = build_cs(30)               # c_j = coefficient of x^{-j} in 1/Gamma*(x)
DJ = [CS_ALL[j + 1] for j in range(29)]   # d_j = c_{j+1}  (d_0 = c_1 = -1/12)
DJ_C = [CS_ALL[j] for j in range(30)]     # c_j with c_0 = 1
# exact rational cross-check on the verified entries (j = 1..6 confirmed by
# independent numeric extraction at dps 70, x = 600; the OLD hand list had
# DJ[6] = -534703531/902043072000 and DJ[7] = +4483131259/86684309913600 --
# both WRONG: the true signs are + and -, and the DJ[6] denominator was garbled)
for _j, _fr in [(1, Fraction(-1, 12)), (2, Fraction(1, 288)),
                (3, Fraction(139, 51840)), (4, Fraction(-571, 2488320)),
                (5, Fraction(-163879, 209018880)),
                (6, Fraction(5246819, 75246796800)),
                (7, Fraction(534703531, 902961561600)),
                (8, Fraction(-4483131259, 86684309913600))]:
    assert abs(DJ[_j - 1] - mpf(_fr.numerator) / mpf(_fr.denominator)) < mpf(10)**-30, _j

# Stirling-expansion coefficients b_k of log Gamma*(x) = sum_k b_k x^{1-2k}
BB = [mpf("0.08333333333333333333333333333333"),       # 1/12
      mpf("-0.002777777777777777777777777777778"),     # -1/360
      mpf("0.0007936507936507936507936507936508"),     # 1/1260
      mpf("-0.0005952380952380952380952380952381"),    # -1/1680
      mpf("0.0008417508417508417508417508417508"),     # 1/1188
      mpf("-0.001917526917526917526917526917527"),     # -691/360360
      mpf("0.002530835443011544301154430115443"),      # 7/612
      mpf("-0.002086795535645417946700286484257")]     # -3617/510

def inv_gstar_int(n):
    """1/Gamma*(n) for positive integer n: sqrt(2pi) n^{n+1/2} e^{-n} / n!."""
    n = int(n)
    return SQ2PI * mp.power(n, n + mp.mpf("0.5")) * exp(-n) / mp.factorial(n)

def inv_gstar(x):
    """1/Gamma*(x) for real x >= 1 (series for large x, exact form otherwise)."""
    x = mpf(x)
    if x > 8:
        s = mpf(0)
        for k, bk in enumerate(BB, start=1):
            s += bk * x**(mpf(1) - 2*k)
        return exp(-s)
    return exp(-loggamma(x) + log(SQ2PI) + (x - mpf("0.5"))*log(x) - x)

# ------------------------------------------------- R(w): head + Hurwitz tail
def R_of_w(w, N=400, J=None):
    """R(w) = sum_n n^{-w}(1/Gamma*(n)-1), partial sum + inverse-Stirling tail."""
    w = mpc(w)
    if J is None:
        J = len(DJ)
    acc = mp.fsum([mp.power(n, -w) * (inv_gstar_int(n) - 1) for n in range(1, N+1)])
    tail = mp.fsum([DJ[j] * mp.zeta(w + 1 + j, N+1) for j in range(J)])
    return acc + tail

# ------------------------------------------- GL panels for Laplace-type integrals
_XG, _WG = np.polynomial.legendre.leggauss(20)
XG = [mpf(x) for x in _XG]
WG = [mpf(w) for w in _WG]

def gl(f, a, b, npan=8):
    """Composite Gauss-Legendre panels on [a,b]."""
    a = mpf(a); b = mpf(b)
    tot = mpf(0)
    for i in range(npan):
        lo = a + (b - a) * mpf(i)/npan
        hi = a + (b - a) * mpf(i+1)/npan
        mid = (lo + hi)/2; half = (hi - lo)/2
        vals = [WG[j] * f(mid + half*XG[j]) for j in range(20)]
        try:
            tot += half * mp.fsum(vals)          # real path (fast, exact)
        except TypeError:
            tot += half * sum(vals)              # complex values: fsum is real-only
    return tot

# ------------------------------------------------------------------ Gamma*(s)
def gstar(s):
    s = mpc(s)
    return exp(s) * mp.power(s, mpf("0.5") - s) * gamma(s) / SQ2PI

# ============================================================ T1: R(rho_1)
def T1():
    p("="*74)
    p("T1  R(rho_1), rho_1 = zetazero(1) = %s" % ns(RHO1, 20))
    p("="*74)
    p("  rho_1 = %s" % ns(RHO1, 30))

    # route (i): head + Hurwitz tail
    N = 1000
    t0 = time.time()
    Ri = R_of_w(RHO1, N=N)
    p("  (i) head+Hurwitz (N=%d):      R = %s" % (N, ns(Ri, 18)))
    p("      time %.1f s" % (time.time()-t0))
    # refine: larger N
    Ri2 = R_of_w(RHO1, N=2000)
    p("  (i) refined (N=2000):         R = %s   diff %.2e" % (ns(Ri2, 18), abs(Ri2-Ri)))

    # route (ii): Bose-Stirling split R = -zeta(w+1)/12 + E_1(w)
    def R_split(w):
        # E_1(w) = sum_n n^{-w}(1/Gamma*(n)-1+1/(12n));
        # 1/G*(n)-1+1/(12n) = sum_{j>=2} d_j n^{-j}  (the d_1 term cancels exactly)
        acc = mp.fsum([mp.power(n, -w)*(inv_gstar_int(n) - 1 + mpf(1)/(12*n))
                       for n in range(1, 400+1)])
        tail = mp.fsum([DJ[j] * mp.zeta(w + 1 + j, 401) for j in range(1, len(DJ))])
        return -zeta(w+1)/12 + acc + tail
    Rii = R_split(RHO1)
    p("  (ii) Bose-Stirling split:     R = %s" % ns(Rii, 18))
    p("      |E_1(rho_1)| = %s  (bound E_1(1/2) = %s)"
      % (ns(abs(Rii + zeta(RHO1+1)/12), 12), ns(E1_HALF_BOUND, 12)))
    d12 = abs(Ri - Rii)
    p("  routes (i)-(ii) diff: %.2e" % d12)

    p("  |R(rho_1)| = %s  in bracket [0.0313780143, 0.210731]? %s"
      % (ns(abs(Ri), 15), R_ABS_LO <= abs(Ri) <= R_ABS_HI))
    p("  anchors: R(1/2)=%s  R(3/2)=%s (checked below)" % (ns(R_HALF_ANCHOR,15), ns(R_32_ANCHOR,15)))
    a1 = R_of_w(mpf("0.5"), N=600); a2 = R_of_w(mpf("1.5"), N=600)
    p("  R(1/2) computed = %s  diff %.2e" % (ns(a1, 15), abs(a1-R_HALF_ANCHOR)))
    p("  R(3/2) computed = %s  diff %.2e" % (ns(a2, 15), abs(a2-R_32_ANCHOR)))
    return Ri

# ==================================== T1b: route (iii) -- Fourier (D-proof)
# Ported from ch_D_proof_2026-12-13.py (T7a / what / _UNODES-UPAN): the master
# double-integral operator
#   T(c) = e^{-i pi/4} D(c) / (4 pi^{3/2}),
#   D(c) = -2 sqrt(2) e^{i pi/4} Int_0^inf e^{-2 pi xi} Gamma*(-i xi) W_c(xi) dxi,
#   W_c(xi) = sum_k c_k / (k - i xi)   (head N + Hurwitz tail),
# with the termwise identity Re T(e_k) = (1/Gamma*(k) - 1)/sqrt(2 pi) at REAL
# weights only (A_k = e^{-i pi/4} M_k / (4 pi^{3/2}) is genuinely complex:
# Im A_1 = -0.02495 from _D_proof.log T5).  For a complex weight c_k = k^{-s}
# the honest evaluation SPLITS the weight c = a + i b (a_k = Re c_k,
# b_k = Im c_k):
#   R(s)/sqrt(2 pi) = Re T(a) + i Re T(b),
# while the naive Re T(c) = Re T(a) - Im T(b) misses the -Im T(b) piece.

FOURPI32 = 4*pi**(mpf(3)/2)

UPAN = [(mpf(0), mpf("0.05")), (mpf("0.05"), mpf("0.15")), (mpf("0.15"), mpf("0.35")),
        (mpf("0.35"), mpf("0.7")), (mpf("0.7"), mpf("1.2")),
        (mpf("1.2"), mpf("1.8")), (mpf("1.8"), mpf("2.3"))]
_UNODES = []
for _a, _b in UPAN:
    _h2 = (_b - _a)/2; _mid = (_a + _b)/2
    for _xn, _wn in zip(XG, WG):
        _UNODES.append((_mid + _h2*_xn, _wn*_h2))

_BASE3 = None
def get_base3():
    """Cached base integrand 2*u*w*e^{-2 pi xi} Gamma*(-i xi), xi = u^2."""
    global _BASE3
    if _BASE3 is None:
        _BASE3 = [(2*u*w*exp(-2*pi*u*u)*gstar(-1j*u*u), u*u) for u, w in _UNODES]
    return _BASE3

_JW = 9  # Hurwitz tail depth (as in reference T7a)

def route3(s, N=400):
    """Return (Re T(a), Re T(b), T(c)) for the complex weight c_k = k^{-s}."""
    s = mpc(s)
    c = [mp.power(mpf(k), -s) for k in range(1, N+1)]
    a = [mp.re(x) for x in c]
    hz  = [mp.zeta(s + 1 + j, N+1) for j in range(_JW)]
    hza = [mp.re(z) for z in hz]
    e4   = exp(mpc(0, pi/4)); e45m = exp(mpc(0, -pi/4))
    tot_c = mpc(0); tot_a = mpc(0)
    for base, xi in get_base3():
        isi = -1j*xi
        dsum_c = mpc(0); dsum_a = mpc(0)
        for k in range(1, N+1):
            d = k + isi
            dsum_c += c[k-1]/d; dsum_a += a[k-1]/d
        ip = mpc(1); ixi = 1j*xi
        for j in range(_JW):
            dsum_c += ip*hz[j]; dsum_a += ip*hza[j]
            ip = ip*ixi
        tot_c += base*dsum_c; tot_a += base*dsum_a
    Dc = -2*sqrt(2)*e4*tot_c
    Da = -2*sqrt(2)*e4*tot_a
    Tc = e45m*Dc/FOURPI32
    Ta = e45m*Da/FOURPI32
    Tb = -1j*(Tc - Ta)          # T(c) = T(a) + i T(b)
    return mp.re(Ta), mp.re(Tb), Tc

def T1b():
    p("="*74)
    p("T1b  route (iii): Fourier master double-integral (split weights)")
    p("="*74)
    # --- sanity at real weights: split must reduce to the naive route,
    #     and Im T(c) should be NONZERO (realness premise Im A_k != 0)
    for sr in [mpf("1.5"), mpf(2)]:
        t0 = time.time()
        rRe, rReb, Tc = route3(sr)
        rhs = R_of_w(sr, N=400)/SQ2PI
        p("  sanity s=%s : ReT=%s  rhs=%s  diff %.2e" % (ns(sr,4), ns(rRe,16), ns(rhs,16), abs(rRe-rhs)))
        p("      Im T(c) = %s  (expect nonzero; Im A_1 = -0.02495)  [%.1f s]"
          % (ns(mp.im(Tc),12), time.time()-t0))
    # --- main: s = rho_1
    t0 = time.time()
    rea, reb, Tc = route3(RHO1)
    lhs_split = rea + 1j*reb
    rhs = R_of_w(RHO1, N=400)/SQ2PI
    p("  s=rho_1:")
    p("    lhs_split (ReT(a)+i ReT(b)) = %s" % ns(lhs_split, 18))
    p("    rhs  R(rho_1)/sqrt(2pi)     = %s" % ns(rhs, 18))
    p("    diff split                  = %.3e" % abs(lhs_split - rhs))
    p("    naive Re T(c)               = %s   diff vs Re rhs %.3e"
      % (ns(mp.re(Tc), 18), abs(mp.re(Tc) - mp.re(rhs))))
    p("    correction Re T(c) - Re T(a) = -Im T(b) = %s" % ns(mp.re(Tc) - rea, 12))
    p("    full T(c) = %s" % ns(Tc, 15))
    p("    time %.1f s" % (time.time()-t0))

# ============================================================ T2: zero w_1^*
def zst_of(s, N=800):
    """zeta_*(s) = zeta(s) + R(s)  (valid on/near the line)."""
    return zeta(s) + R_of_w(s, N=N)

def zst_prime(s, N=800, h=None):
    if h is None:
        h = mp.power(10, mp.mpf(-25)) if mp.mp.dps > 30 else mp.mpf("1e-20")
    return (zst_of(s+h, N) - zst_of(s-h, N)) / (2*h)

def T2():
    p("="*74)
    p("T2  zeta_*(rho_1) and the perturbed zero w_1^*")
    p("="*74)
    zs = zst_of(RHO1)
    p("  zeta_*(rho_1) = %s   |.| = %s" % (ns(zs, 18), ns(abs(zs), 12)))
    zp = zst_prime(RHO1)
    p("  zeta_*(rho_1)' = %s" % ns(zp, 18))
    d1 = -zs/zp
    w1 = RHO1 + d1
    p("  delta_1 = -R/zeta' = %s" % ns(d1, 18))
    p("  w_1^* = rho_1 + delta_1 = %s" % ns(w1, 18))
    # Newton polish on zeta_*
    for it in range(3):
        f = zst_of(w1); fp = zst_prime(w1)
        w1 = w1 - f/fp
    p("  Newton-polished w_1^* = %s" % ns(w1, 18))
    p("  |zeta_*(w_1^*)| = %s" % ns(abs(zst_of(w1)), 10))
    p("  Re w_1^* = %s  (expect in [0.528, 0.555])" % ns(mp.re(w1), 15))
    p("  |zeta(rho_1)| = %s (zero check of zeta itself)" % ns(abs(zeta(RHO1)), 6))
    return w1

# ============================================================ T3: Ramanujan E
# NOTE: at Re s = 1 the literal sum sum_n phi_s(n) and the literal integral
# I(s) = sqrt(2pi) Int phi_s BOTH diverge (phi_s(x) ~ x^{s-3/2}/sqrt(2pi)).
# The honest routes at Re s = 1 are:
#   (a) E_Ram: Ramanujan raised-abscissa boundary form (convergent Re s > 0),
#   (b) E_series: partial sum + Hurwitz tail + u-substituted integral (sigma >= 0.25),
#   (c) I_cont: I(s) by exact asymptotic-subtraction continuation
#       (1/Gamma*(x) = sum_j c_j x^{-j}, subtract the poles, integrate the
#        remainder, re-sum the tail at X0) -- valid 0 < Re s < J+3/2.
# phi_s (complex argument) defined above.

# phi_s(x) = x^{x-1+s} e^{-x} / Gamma(x+1)  (complex argument allowed:
# Ramanujan boundary values 1 +- it)
def phi_s(s, x):
    x = mpc(x)
    return exp((x - 1 + s)*log(x) - x - loggamma(x+1))

def invgstar(x):
    """1/Gamma*(x) for real x > 0 (exact exponential form)."""
    x = mpf(x)
    return exp(-loggamma(x) + log(SQ2PI) + (x - mpf(1)/2)*log(x) - x)

def E_Ram(s, md=12):
    """Ramanujan raised-abscissa form (Remark 2.10.3): convergent for Re s > 0.
    E(s) = 1/(2e) - Int_0^1 phi_s + i Int_0^inf [phi_s(1+it)-phi_s(1-it)]/(e^{2pi t}-1) dt."""
    s = mpc(s)
    A = 1/(2*mp.e) - mp.quad(lambda x: phi_s(s, x), [0, 1])
    f = lambda t: (phi_s(s, 1 + 1j*t) - phi_s(s, 1 - 1j*t)) / mp.expm1(2*pi*t)
    B = 1j * mp.quad(f, [0, mpf("0.5"), 1, 2, 4, 8, mp.inf], maxdegree=md)
    return A + B

def I_lit(s, md=14):
    """Literal I(s) = Int_0^inf x^{s-3/2}/Gamma*(x) dx (convergent only 0 < Re s < 1/2)."""
    s = mpc(s)
    return mp.quad(lambda x: mp.power(x, s - mpf("1.5")) * invgstar(x),
                   [0, mpf("0.25"), mpf("0.5"), 1, 3, 10, mp.inf], maxdegree=md)

def I_cont(s, J=10, K=14, X0=12):
    """I(s) by exact asymptotic subtraction: valid 0 < Re s < J+3/2 minus poles
    s = j+1/2 (j = 0..J); realizes |I(1+it)| = O(e^{-pi t}) on the line."""
    s = mpc(s)
    cs = CS_ALL
    t1 = mp.quad(lambda x: mp.power(x, s - mpf("1.5")) * invgstar(x),
                 [0, mpf("0.25"), mpf("0.5"), 1])
    pole = mp.fsum([cs[j] / (j + mpf("0.5") - s) for j in range(J + 1)])

    def remfun(x):
        ps = mp.fsum([cs[j] * mp.power(x, -j) for j in range(J + 1)])
        return mp.power(x, s - mpf("1.5")) * (invgstar(x) - ps)
    rem = mp.quad(remfun, [1, 2, 4, X0])
    tail = mp.fsum([cs[j] * mp.power(X0, s - j - mpf("0.5")) / (j + mpf("0.5") - s)
                    for j in range(J + 1, J + K + 1)])
    return t1 + pole + rem + tail

def E_series_of(s, N=60, J=18, md=8):
    """E(s) via partial sum + u-substituted integral + Hurwitz tails (valid sigma >= 0.25).
    E = sum_{n<=N} phi_s(n) - Int_0^N phi_s + Tsum - Tint."""
    s = mpc(s)
    tot = mp.fsum([phi_s(s, mpf(n)) for n in range(1, N + 1)])
    I01 = mp.quad(lambda t: phi_s(s, mp.e**(-t)) * mp.e**(-t), [0, 1, 3, mp.inf], maxdegree=md)
    T = log(mpf(N)); pts = [mpf(0)]
    while pts[-1] < T:
        pts.append(min(pts[-1] + mpf(1), T))
    I1N = mp.quad(lambda t: phi_s(s, mp.e**t) * mp.e**t, pts, maxdegree=md)
    Tsum = INV_SQ2PI * mp.fsum([DJ_C[j] * mp.zeta(mpf("1.5") + j - s, N + 1) for j in range(J + 1)])
    Tint = INV_SQ2PI * mp.fsum([DJ_C[j] * (mp.power(N, s - mpf("0.5") - j) / (j + mpf("0.5") - s))
                                for j in range(J + 1) if abs(j + mpf("0.5") - s) > mpf("1e-8")])
    return tot - (I01 + I1N) + Tsum - Tint

def T3():
    p("="*74)
    p("T3  Ramanujan sum at s = 1 - i g1:  sqrt(2pi) E = zeta(rho_1) + R(rho_1) - I")
    p("    (literal sum/integral DIVERGE at Re s = 1; only E_Ram/E_series/I_cont are honest)")
    p("="*74)
    sE = mpc(1, -TG1)          # s = 1 - i g1
    # ---- validation anchors
    t0 = time.time()
    E14 = E_Ram(mpf(1)/4)
    p("  anchor E_Ram(1/4) = %s   diff to -2.83898387153708: %.2e"
      % (ns(E14, 18), abs(E14 + mp.mpf("2.83898387153708"))))
    E2r = E_Ram(2)
    p("  anchor E_Ram(2)   = %s   diff to -8/135: %.2e" % (ns(E2r, 18), abs(E2r + mpf(8)/135)))
    I14l = I_lit(mpf(1)/4); I14c = I_cont(mpf(1)/4)
    p("  I_lit(1/4)        = %s" % ns(I14l, 18))
    p("  I_cont(1/4)       = %s   diff %.2e" % (ns(I14c, 18), abs(I14c - I14l)))
    lhs14 = SQ2PI*E14; rhs14 = zeta(mpf("1.25")) + R_of_w(mpf("1.25")) - I14c
    p("  identity at 1/4:  |sqrt(2pi)E - zeta(5/4) - R(5/4) + I| = %.2e" % abs(lhs14 - rhs14))
    I1 = I_cont(1)
    p("  C(1) = R(1/2) - I(1) = %s   (anchor 0.6248)" % ns(R_of_w(mpf("0.5")) - I1, 12))
    p("  (%.1fs)" % (time.time()-t0))
    # ---- decay check I(1+it) = O(e^{-pi t})
    for t in [mpf(5), TG1]:
        Ic = I_cont(mpc(1, t))
        p("  I(1+%si) = %s   |I| = %.3e   e^{-pi t} = %.2e"
          % (ns(t, 8), ns(Ic, 10), float(abs(Ic)), float(mp.e**(-pi*t))))
    # ---- main target s = 1 - i g1
    Er = E_Ram(sE)
    p("  E_Ram(1 - i g1)   = %s" % ns(Er, 18))
    Esr = E_series_of(sE)
    p("  E_series(1 - i g1)= %s   diff %.2e" % (ns(Esr, 18), abs(Esr - Er)))
    lhs = SQ2PI*Er
    I1g = I_cont(sE)
    Rr = R_of_w(RHO1)
    zr = zeta(RHO1)
    resid = lhs - zr - Rr + I1g
    p("  I(1 - i g1)       = %s   |I| = %.3e  (e^{-pi g1} = %.2e)"
      % (ns(I1g, 12), float(abs(I1g)), float(mp.e**(-pi*TG1))))
    p("  R(rho_1)          = %s   |R| = %.10f" % (ns(Rr, 18), float(abs(Rr))))
    p("  |zeta(rho_1)|     = %.3e" % float(abs(zr)))
    p("  sqrt(2pi) E_Ram   = %s" % ns(lhs, 18))
    p("  C(1 - i g1) = R - I = %s   |C| = %.10f" % (ns(Rr - I1g, 18), float(abs(Rr - I1g))))
    p("  identity residual |sqrt(2pi)E - zeta(rho_1) - R(rho_1) + I| = %.2e" % abs(resid))
    p("  (R(rho_1) dominates: zeta(rho_1)=0, |I| ~ e^{-pi g1})")
    return Er

# ============================================================ T4/T5: sweep
def T45():
    p("="*74)
    p("T4/T5  height sweep R(1/2+it); one-sided law Re R < 0")
    p("="*74)
    ts = [mpf(1), mpf(5), mpf(10), TG1, mpf(30), mpf(100)]
    ok_onesided = True
    for t in ts:
        w = mpc(mp.mpf("0.5"), t)
        Ri = R_of_w(w, N=800)
        Rii = -zeta(w+1)/12 + mp.fsum(
            [mp.power(n, -w)*(inv_gstar_int(n) - 1 + mpf(1)/(12*n)) for n in range(1, 301)]) \
            + mp.fsum([DJ[j]*mp.zeta(w + 1 + j, 301) for j in range(1, len(DJ))])
        p("  t = %-12s R = %-40s  routes diff %.1e" % (mp.nstr(t, 8), ns(Ri, 14), abs(Ri-Rii)))
        p("      Re R = %s   (< 0 ? %s)   |R| = %s"
          % (ns(mp.re(Ri), 12), mp.re(Ri) < 0, ns(abs(Ri), 12)))
        if mp.re(Ri) >= 0:
            ok_onesided = False
    p("  one-sided law Re R(1/2+it) < 0 on grid: %s" % ok_onesided)
    p("  floor claim |R| >= 0.0313780143 holds: %s"
      % all(abs(R_of_w(mpc(mp.mpf("0.5"), t), N=600)) >= R_ABS_LO for t in ts))

# ================================================================ main
if __name__ == "__main__":
    blk = os.environ.get("TBLK", "T1")
    p("\n#### block %s  (dps=%d) ####" % (blk, mp.mp.dps))
    if blk == "T1": T1()
    elif blk == "T1b": T1b()
    elif blk == "T2": T2()
    elif blk == "T3": T3()
    elif blk == "T45": T45()
    p("#### end %s ####" % blk)
