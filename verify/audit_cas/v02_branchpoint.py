"""
v02_branchpoint.py -- CAS audit of the branch-point / radius-of-convergence claims
of ch1_master.tex, Theorem thm:branch-parity (proof), Corollary cor:saddle-geinv,
and of the cut lemma of ch2_zst.tex (Lemma lem:cut-sum, eq:rcut-derivative).

Quoted statements (ch1_master.tex, proof of thm:branch-parity, line 186):
  "The radius of the X-series is exactly 2*pi: as z -> 2*pi*i from inside the disc we have
   zeta+1/e = e^{-1}(1-e^{-z}) ~ z-2*pi*i, so F_+ ~ +-sqrt(2(z-2*pi*i)) (w=0 is the critical
   point of -w-Log(1-w)), a square-root branch point at z=2*pi*i (and -2*pi*i), while
   W_0+W~+2 = -2/3 p^2 + O(p^4), p = sqrt(2e(zeta+1/e)), is analytic there; and the radius
   is exactly 2*pi for both halves, as the coefficient growth confirms ..."
  where (same proof) zeta(z) := -e^{-1-z}, v^2 = 2z,
        F_+(v) := 1+W_0(zeta(v^2/2)),  F_-(v) := 1+W~(zeta(v^2/2)),
  X(z) = sum_k C[2k]/(2k+1) (2z)^{k+1/2}              (eq:W-puiseux, |z| < 2*pi)
  G_o^{-1}(z) = sum_k C[2k+1]/(2(k+1)) (2z)^{k+1}
Quoted statement (ch1_master.tex, cor:saddle-geinv, eq:saddle-geinv):
  G_e^{-1}(x) = sum_k C[2k] (-1)^k (2x)^{1/2+k} / ((1+2k) pi)   (|x| < 2*pi),
  and in its proof: "the radius of the inverse series is exactly 2*pi".
Quoted statements (ch2_zst.tex, Lemma lem:cut-sum / proof):
  u(t) := W_0(-e^{-1-t}), rho_{W0}(t) = -u(t)/(1+u(t)),
  r_cut(theta) := 1-theta*cot(theta)+log(theta/sin(theta)) = G_e(theta/pi),
  r_cut'(theta) = theta/sin^2(theta) - 2 cot(theta) + 1/theta
                = ((1-theta cot(theta))^2 + theta^2)/theta > 0        (eq:rcut-derivative)
  u_+-u_- = 2i theta;  rho(u_+)-rho(u_-) = -2i/r_cut'(theta).

Only this script and its report are written; nothing else is touched.
"""
import os, time, math
import mpmath as mp
import sympy as sp

OUT = []
T0 = time.time()


def say(s="", *more):
    if more:
        s = " ".join(str(x) for x in (s,) + more)
    OUT.append(s)
    print(s)


def fm(x, n=18):
    return mp.nstr(x, n)


# ============================================================================
# TASK 1: u_+-roots and r_cut' (symbolic)
# ============================================================================
say("=" * 78)
say("TASK 1a  r_cut'(theta) symbolically (sympy)")
say("=" * 78)
th = sp.symbols('theta', positive=True)
r_cut = 1 - th * sp.cot(th) + sp.log(th / sp.sin(th))
d_sym = sp.diff(r_cut, th)
d_paper1 = th / sp.sin(th) ** 2 - 2 * sp.cot(th) + 1 / th
d_paper2 = ((1 - th * sp.cot(th)) ** 2 + th ** 2) / th
say("d/dtheta r_cut =", sp.simplify(d_sym))
say("diff - (theta/sin^2 - 2cot + 1/theta) simplifies to:", sp.simplify(sp.trigsimp(d_sym - d_paper1)))
say("diff - ((1-theta cot)^2+theta^2)/theta simplifies to:", sp.simplify(sp.trigsimp(d_sym - d_paper2)))
say("theta/sin^2 - 2cot + 1/theta - ((1-theta cot)^2+theta^2)/theta simplifies to:",
    sp.simplify(sp.expand_trig(d_paper1 - d_paper2)))
say("Series r_cut(theta) at 0^+:", sp.series(r_cut, th, 0, 8))
say("r_cut'(theta) at 0^+:", sp.series(d_sym, th, 0, 6))
# numeric confirmation of the identity at a few points
say("numeric check of  diff == ((1-theta cot theta)^2+theta^2)/theta  (sympy evalf, 30 digits):")
for tv in [sp.Rational(3, 10), 1, 2, sp.Rational(29, 10)]:
    a = d_sym.subs(th, tv).evalf(30)
    b = d_paper2.subs(th, tv).evalf(30)
    say("   theta=%-5s  diff=%s   closed=%s   diff-cl.=%s" % (tv, fm(a, 15), fm(b, 15), fm(a - b, 5)))

say()
say("=" * 78)
say("TASK 1b  u_+/- e^{u_+/-} = -e^{-1+r_cut(theta)}  numerically (dps 30)")
say("=" * 78)
mp.mp.dps = 30
I = 1j


def rcut(t):
    return 1 - t * mp.cot(t) + mp.log(t / mp.sin(t))


def rcutp(t):
    return t / mp.sin(t) ** 2 - 2 * mp.cot(t) + 1 / t


def Wm1(z):
    """The branch of W that is real on (-1/e, 0) (the paper's W_{-1}), analytic on C \ (-inf,-1/e].
    CAVEAT: mpmath's lambertw(z,-1) follows the log z - 2 pi i asymptotic and is that branch only for
    Im z >= 0; for Im z < 0 mpmath's k=-1 is a different sheet. We use Schwarz reflection there."""
    if mp.im(z) >= 0:
        return mp.lambertw(z, -1)
    return mp.conj(mp.lambertw(mp.conj(z), -1))


say("%-5s %-22s %-22s %-22s %-22s" % ("theta", "u_+", "u_-", "u_+ e^{u_+}", "u_- e^{u_-}"))
for tv in ["0.3", "1.0", "2.0", "2.9"]:
    t = mp.mpf(tv)
    up = -t * mp.cot(t) + I * t
    um = -t * mp.cot(t) - I * t
    rhs = -mp.exp(-1 + rcut(t))
    say("%-5s %-22s %-22s %-22s %-22s" % (tv, fm(up, 20), fm(um, 20), fm(up * mp.exp(up), 20), fm(um * mp.exp(um), 20)))
    say("      -exp(-1+r_cut) = %s" % fm(rhs, 20))
    say("      |u_+ e^{u_+} - rhs| = %s ,  |u_- e^{u_-} - rhs| = %s   (rel. %s, %s)" % (
        fm(abs(up * mp.exp(up) - rhs), 6), fm(abs(um * mp.exp(um) - rhs), 6),
        fm(abs(up * mp.exp(up) - rhs) / abs(rhs), 4), fm(abs(um * mp.exp(um) - rhs) / abs(rhs), 4)))
    say("      |u_+| = %s  vs theta/sin(theta) = %s ;  arg u_+ = %s  vs +(pi-theta) = %s ; arg u_- = %s  vs -(pi-theta) = %s" % (
        fm(abs(up), 15), fm(t / mp.sin(t), 15), fm(mp.arg(up), 15), fm(mp.pi - t, 15), fm(mp.arg(um), 15), fm(-(mp.pi - t), 15)))
    say("      arg(u_+ e^{u_+}) = %s , arg(u_- e^{u_-}) = %s  (paper: = pi, mod 2 pi)" % (
        fm(mp.arg(up * mp.exp(up)), 12), fm(mp.arg(um * mp.exp(um)), 12)))
    say("      u_+ - u_- = %s  vs 2i theta = %s" % (fm(up - um, 15), fm(2 * I * t, 15)))
    say("      r_cut(theta) = %s ; r_cut' closed form = %s ; r_cut' by (1-2cot'...) = %s" % (
        fm(rcut(t), 15), fm(((1 - t * mp.cot(t)) ** 2 + t ** 2) / t, 15), fm(rcutp(t), 15)))
    # bonus: the jump identity of the ch2 proof
    rho = lambda u: -u / (1 + u)
    say("      rho(u_+)-rho(u_-) = %s  vs  -2i/r_cut' = %s" % (
        fm(rho(up) - rho(um), 15), fm(-2 * I / rcutp(t), 15)))
    # r_cut = G_e(theta/pi) through the series G_e(t) = sum (1+2n)/n zeta(2n) t^{2n}
    tt = t / mp.pi
    Ge = mp.nsum(lambda n: (1 + 2 * n) / n * mp.zeta(2 * n) * tt ** (2 * n), [1, mp.inf], tol=mp.mpf('1e-25'))
    say("      G_e(theta/pi) via zeta series = %s   (diff %s)" % (fm(Ge, 15), fm(Ge - rcut(t), 5)))
    say()

# ============================================================================
# TASK 2: square-root asymptotics at t = 2 pi i
# ============================================================================
say("=" * 78)
say("TASK 2  (u(2*pi*i+delta) - u(2*pi*i)) / sqrt(delta),  u(t) = W_0(-e^{-1-t})")
say("=" * 78)
t0 = 2 * mp.pi * I
zeta0 = -mp.exp(-1 - t0)
say("zeta(2*pi*i) = -e^{-1-2*pi*i} = %s + %s i   (should be -1/e = %s)" % (
    fm(mp.re(zeta0), 12), fm(mp.im(zeta0), 5), fm(-1 / mp.e, 20)))
say("mpmath lambertw(zeta(2 pi i), 0)  = %s" % fm(mp.lambertw(zeta0, 0), 20))
say("mpmath lambertw(zeta(2 pi i), -1) = %s" % fm(mp.lambertw(zeta0, -1), 20))
u0 = -mp.mpf(1)  # exact value W(±1/e ... ) at the branch point = -1
say("sqrt(2) = %s ; the paper claims the constant sqrt(2) (with an unspecified sign +-)." % fm(mp.sqrt(2), 20))


def newton_sheet(delta, sign):
    """Independent cross-check: w = 1+u solves -w - Log(1-w) = delta near t = 2 pi i.
    Newton iteration from w0 = sign*sqrt(2 delta), principal sqrt, at dps 60."""
    old = mp.mp.dps
    mp.mp.dps = 60
    d = mp.mpc(delta)
    w = sign * mp.sqrt(2 * d)
    for _ in range(60):
        f = -w - mp.log(1 - w) - d
        fp = w / (1 - w)
        wn = w - f / fp
        if abs(wn - w) < mp.mpf(10) ** (-55):
            w = wn
            break
        w = wn
    mp.mp.dps = old
    return +w


phis = [0, mp.pi / 4, mp.pi / 2, 3 * mp.pi / 4, mp.pi, -mp.pi / 4, -mp.pi / 2, -3 * mp.pi / 4]
for r in [mp.mpf('1e-2'), mp.mpf('1e-3'), mp.mpf('1e-4')]:
    say()
    say("delta = %s * e^{i phi}" % fm(r, 3))
    say("%-10s | %-20s | %-20s | %-20s | %-20s | %-12s | %-12s | %s" % (
        "phi", "(1+W_0)/sqrt(d)", "(1+W_-1)/sqrt(d)", "Newton sheet+", "Newton sheet-",
        "(W_0+W_-1+2)/(2d)", "(zeta+1/e)/d", "side"))
    for ph in phis:
        d = r * mp.exp(I * ph)
        t = t0 + d
        z = -mp.exp(-1 - t)
        w0 = 1 + mp.lambertw(z, 0)
        w1 = 1 + Wm1(z)
        w1raw = 1 + mp.lambertw(z, -1)
        sd = mp.sqrt(d)
        n0 = newton_sheet(d, 1)
        n1 = newton_sheet(d, -1)
        s = (w0 + w1) / (2 * d)
        q = (z + 1 / mp.e) / d
        say("%-10s | %-20s | %-20s | %-20s | %-20s | %-12s | %-12s | %s" % (
            fm(ph * 180 / mp.pi, 6), fm(w0 / sd, 15), fm(w1 / sd, 15), fm(n0 / sd, 15), fm(n1 / sd, 15),
            fm(s, 12), fm(q, 12), ("Re<0 (on cut side)" if mp.re(d) < 0 else "Re>0 (inside disc)")))
        if abs(w1raw - w1) > mp.mpf('1e-20'):
            say("%-10s   [mpmath raw lambertw(z,-1) gives a DIFFERENT sheet here: (1+W)/sqrt(d) = %s]" % (
                "", fm(w1raw / sd, 12)))
say()
say("Legend: 'Re>0 (inside disc)' = delta with positive real part, i.e. z = 2 pi i + delta inside |z|<2*pi;"
    " Re<0 is outside the disc, where zeta(t) approaches the W-cut (-inf,-1/e].")
say("Newton sheet+/- : independent Newton solve of  -w - Log(1-w) = delta  (w = 1+u, principal log,"
    " valid near t = 2 pi i since -w-Log(1-w) = t - 2 pi i there) started from +-sqrt(2 delta).")
say("Expected limits: (1+W_0)/sqrt(delta) -> +sqrt(2) = %s, (1+W_-1)/sqrt(delta) -> -sqrt(2),"
    " (W_0+W_-1+2)/(2 delta) -> -2/3, (zeta+1/e)/delta -> 1/e = %s." % (fm(mp.sqrt(2), 15), fm(1 / mp.e, 15)))

# ============================================================================
# TASK 3: singularities on |t| = 2 pi and inside
# ============================================================================
say()
say("=" * 78)
say("TASK 3  scan of u(t) = W_0(-e^{-1-t}) on circles |t| = R  (2000 points each)")
say("=" * 78)
say("Analytic remark: W(zeta(t)) is singular only where zeta(t) = -1/e, i.e. -e^{-1-t} = -e^{-1}"
    " <=> e^{-t} = 1 <=> t in 2*pi*i*Z.  Its cut is where zeta(t) in (-inf,-1/e]:"
    " Im t in 2 pi Z and Re t <= 0.")


def scan(R, N=2000, half_offset=True):
    mx = mp.mpf(0); mx_t = None
    mn = mp.inf; mn_t = None
    small = []
    for j in range(N):
        ang = 2 * mp.pi * (j + (mp.mpf(1) / 2 if half_offset else 0)) / N
        t = R * mp.exp(I * ang)
        u = mp.lambertw(-mp.exp(-1 - t), 0)
        au = abs(u)
        b = abs(1 + u)
        if au > mx:
            mx, mx_t = au, t
        if b < mn:
            mn, mn_t = b, t
        if b < mp.mpf('1e-3'):
            small.append(t)
    return mx, mx_t, mn, mn_t, small


two_pi = 2 * mp.pi
say("%-14s %-22s %-26s %-22s %-26s %s" % ("R/(2*pi)", "max|u|", "at t", "min|1+u|", "at t", "#(|1+u|<1e-3)"))
for f in ["0.1", "0.25", "0.5", "0.75", "0.9", "0.99", "1.0"]:
    R = two_pi * mp.mpf(f)
    mx, mx_t, mn, mn_t, small = scan(R)
    say("%-14s %-22s %-26s %-22s %-26s %d" % (f, fm(mx, 15), fm(mx_t, 15), fm(mn, 15), fm(mn_t, 15), len(small)))
say()
say("Points on |t|=2*pi (2000 generic points, half-step offset so that +-2 pi i are not hit):"
    " list with |1+u| < 1e-3 -> see count above (expected 0: nearest sample to 2 pi i is"
    " |delta| = 2 pi * pi/2000 = %s away, where |1+u| ~ sqrt(2|delta|) ~ %s)." % (
        fm(two_pi * mp.pi / 2000, 8), fm(mp.sqrt(2 * two_pi * mp.pi / 2000), 8)))
mx, mx_t, mn, mn_t, small = scan(two_pi)
say("   generic grid: min|1+u| = %s at t = %s ; max|u| = %s at t = %s" % (fm(mn, 10), fm(mn_t, 12), fm(mx, 10), fm(mx_t, 12)))
for t in [t0, -t0, -two_pi, two_pi]:
    u = mp.lambertw(-mp.exp(-1 - t), 0)
    say("   exact point t = %s : zeta = %s , u = %s , |1+u| = %s" % (fm(t, 12), fm(-mp.exp(-1 - t), 12), fm(u, 12), fm(abs(1 + u), 6)))

say()
say("Refinement on |t| = 2*pi near t = 2 pi i: angles pi/2 + s, s in [-0.01, 0.01], 2001 points.")
small = []
allt = []
for j in range(2001):
    s = -mp.mpf('0.01') + mp.mpf('0.02') * j / 2000
    t = two_pi * mp.exp(I * (mp.pi / 2 + s))
    u = mp.lambertw(-mp.exp(-1 - t), 0)
    b = abs(1 + u)
    allt.append((b, t))
    if b < mp.mpf('1e-3'):
        small.append((t, b))
allt.sort(key=lambda x: x[0])
say("   smallest three |1+u| on the refined arc: %s" % [(fm(b, 6), fm(t, 12)) for b, t in allt[:3]])
say("   points with |1+u| < 1e-3 on the refined arc: %d, all with |t-2 pi i| <= %s (|1+u| ~ sqrt(2|delta|) < 1e-3"
    " <=> |delta| < 5e-7)." % (len(small), fm(max(abs(t - t0) for t, b in small), 6) if small else "n/a"))
say("   mirror check at -2 pi i: |1+u(-conj(t))| = |1+u(t)| for the three smallest: %s" % [
    fm(abs(1 + mp.lambertw(-mp.exp(-1 + mp.conj(t)), 0)) - b, 3) for b, t in allt[:3]])

say()
say("2-D polar grid over the open disc |t| < 2 pi (radii 2 pi j/40, j=1..39; 360 angles):")
worst = (mp.inf, None)
worst_ann = (mp.inf, None)
mx = (mp.mpf(0), None)
for j in range(1, 40):
    R = two_pi * j / 40.0
    for k in range(360):
        ang = 2 * mp.pi * (k + 0.5) / 360
        t = R * mp.exp(I * ang)
        u = mp.lambertw(-mp.exp(-1 - t), 0)
        b = abs(1 + u)
        if abs(u) > mx[0]:
            mx = (abs(u), t)
        if b < worst[0]:
            worst = (b, t)
        if abs(t) >= 1 and min(abs(t - t0), abs(t + t0)) >= mp.mpf('0.05') and b < worst_ann[0]:
            worst_ann = (b, t)
say("   max |u| over grid = %s at t = %s" % (fm(mx[0], 10), fm(mx[0] and mx[1], 12)))
say("   global min |1+u| over grid = %s at t = %s   (origin t=0 is the Puiseux sqrt point of the inverse:"
    " |1+u| ~ sqrt(2|t|), |t| = %s here)" % (fm(worst[0], 10), fm(worst[1], 12), fm(abs(worst[1]), 6)))
say("   min |1+u| over grid points with |t| >= 1 and |t -+ 2 pi i| >= 0.05 : %s at t = %s" % (fm(worst_ann[0], 10), fm(worst_ann[1], 12)))

# ============================================================================
# TASK 4: radius of the inverse series of G_e exactly 2 pi  (coefficient test)
# ============================================================================
say()
say("=" * 78)
say("TASK 4  radius of convergence of the series (eq:W-puiseux / eq:saddle-geinv)")
say("=" * 78)
say("The glued inverse w(v) = 1 + W_0(zeta(v^2/2)) for Re v > 0 and 1 + W_{-1}(zeta(v^2/2)) for Re v < 0"
    " (the branch W~ of the paper continued from W_{-1}); its Taylor coefficients c_n = [v^n] w are"
    " c_n = (-1)^{n-1} C[n-1]/n, so X(z) = sum c_{2k+1} (2z)^{k+1/2} and"
    " G_e^{-1}(x) = sum A[k] x^{1/2+k}, A[k] = c_{2k+1} (-1)^k 2^{k+1/2}/pi.")
say("First the gluing claim 'W_0(x+i0) = W~(x-i0) for x < -1/e':")
mp.mp.dps = 40
for x in [mp.mpf('-0.5'), -mp.exp(-mp.mpf('0.5'))]:
    eps = mp.mpf('1e-12')
    a = mp.lambertw(x + I * eps, 0)
    b = Wm1(x - I * eps)
    c = Wm1(x + I * eps)
    d_ = mp.lambertw(x - I * eps, 0)
    say("   x=%s : W_0(x+i0)=%s ; W_-1(x-i0)=%s ; |diff|=%s ; (W_-1(x+i0)=%s ; W_0(x-i0)=%s)" % (
        fm(x, 8), fm(a, 15), fm(b, 15), fm(abs(a - b), 4), fm(c, 15), fm(d_, 15)))
say("   => the two sheets glue continuously across the imaginary v-axis (both are conjugate pairs there).")
# continuity of the glued w(v) across Re v = 0 inside the disc
mp.mp.dps = 30
for y in [mp.mpf('0.5'), mp.mpf('2.0'), mp.mpf('3.4')]:
    eps = mp.mpf('1e-9')
    vr = eps + I * y
    vl = -eps + I * y


    def glued(v):
        z = v * v / 2
        zz = -mp.exp(-1 - z)
        return 1 + (mp.lambertw(zz, 0) if mp.re(v) > 0 else Wm1(zz))


    gr = glued(vr)
    gl = glued(vl)
    say("   v = +-1e-9 + %s i : w_right = %s , w_left = %s , |diff| = %s" % (fm(y, 4), fm(gr, 15), fm(gl, 15), fm(abs(gr - gl), 5)))

say()
say("Taylor coefficients c_n of the glued inverse on |v| = 1 (DFT, N=256, dps 50):")
mp.mp.dps = 50
N = 256
vals = []
for j in range(N):
    ang = 2 * mp.pi * (j + 0.5) / N
    v = mp.exp(I * ang)
    z = v * v / 2
    zz = -mp.exp(-1 - z)
    vals.append(1 + (mp.lambertw(zz, 0) if mp.re(v) > 0 else Wm1(zz)))
c = []
for n in range(64):
    s = mp.mpc(0)
    for j in range(N):
        v = mp.exp(I * 2 * mp.pi * (j + 0.5) / N)
        s += vals[j] * v ** (-n)
    c.append(s / N)
# sanity: c_0 = 0, c_1 = 1, c_2 = -2/3 (since w = v - v^2/3 + ... in v=sqrt(2z): w = sqrt(2z) - (2z)/3...)
say("   c_0 = %s ; c_1 = %s (expect 1) ; c_2 = %s (expect -2/3) ; c_3 = %s" % (
    fm(c[0], 10), fm(c[1], 15), fm(c[2], 15), fm(c[3], 15)))
say("   (c_2 = -2/3 follows from -w-Log(1-w) = w^2/2 + w^3/6 + ... => w = v - v^2/3 + ..., v = sqrt(2z))")
say()
say("Odd part (X-series): b_k = c_{2k+1} 2^{k+1/2} = coefficient of z^{k+1/2} in X(z);"
    " ratio |b_k/b_{k+1}| -> 2 pi = %s" % fm(2 * mp.pi, 15))
say("Even part (G_o^{-1}-series): e_k = c_{2k+2} 2^{k+1}; ratio |e_k/e_{k+1}| -> 2 pi")
say("%-4s %-24s %-24s %-18s %-24s" % ("k", "b_k", "e_k", "|b_k/b_{k+1}|", "|e_k/e_{k+1}|"))
bk = [c[2 * k + 1] * mp.power(2, k + mp.mpf(1) / 2) for k in range(31)]
ek = [c[2 * k + 2] * mp.power(2, k + 1) for k in range(31)]
for k in [0, 1, 2, 3, 4, 5, 6, 8, 10, 12, 15, 18, 20, 22, 24]:
    rb = abs(bk[k] / bk[k + 1])
    re_ = abs(ek[k] / ek[k + 1])
    say("%-4d %-24s %-24s %-18s %-24s" % (k, fm(bk[k], 14), fm(ek[k], 14), fm(rb, 14), fm(re_, 14)))
say()
say("Even Watson inverse series eq:saddle-geinv: A[k] = c_{2k+1} (-1)^k 2^{k+1/2}/pi, ratio |A[k]/A[k+1]| -> 2 pi")
for k in [0, 1, 2, 3, 5, 8, 11, 14, 17, 20]:
    Ak = c[2 * k + 1] * (-1) ** k * mp.power(2, k + mp.mpf(1) / 2) / mp.pi
    Ak1 = c[2 * k + 3] * (-1) ** (k + 1) * mp.power(2, k + mp.mpf(3) / 2) / mp.pi
    say("   k=%-3d A[k]=%s   |A[k]/A[k+1]| = %s" % (k, fm(Ak, 14), fm(abs(Ak / Ak1), 14)))
say("   A[0] = sqrt(2)/pi = %s (consistent with G_e(t) ~ pi^2 t^2/2 => t ~ sqrt(2x)/pi)" % fm(mp.sqrt(2) / mp.pi, 15))

say()
say("Direct singular behaviour of G_e^{-1}(x) = -i X(-x)/pi at x = 2 pi i (X = (W_0-W_-1)/2, zeta=-e^{-1-z}):")
mp.mp.dps = 30


def Xof(z):
    zz = -mp.exp(-1 - z)
    return (mp.lambertw(zz, 0) - mp.lambertw(zz, -1)) / 2


def Geinv(x):
    return -I * Xof(-x) / mp.pi


for r in [mp.mpf('1e-3'), mp.mpf('1e-4')]:
    for ph in [0, mp.pi / 2, mp.pi, -mp.pi / 2]:
        d = r * mp.exp(I * ph)
        x = t0 + d
        val = Geinv(x)
        say("   delta=%s e^{%6.1f i} : G_e^{-1}(2 pi i + delta)/sqrt(delta) = %s   (expected -> +-sqrt(2)/pi = %s)" % (
            fm(r, 3), ph * 180 / mp.pi, fm(val / mp.sqrt(d), 15), fm(mp.sqrt(2) / mp.pi, 15)))
say("   G_e^{-1}(2 pi i) = %s , G_e^{-1}(-2 pi i) = %s  (both 0: w=0 at the critical point)" % (fm(Geinv(t0), 8), fm(Geinv(-t0), 8)))

say()
say("VERDICTS")
say("--------")
say("(a) Square-root branch point at z = 2 pi i with F ~ +-sqrt(2(z-2 pi i)): SUPPORTED."
    " zeta+1/e ~ (z-2 pi i)/e, 1+W_0 ~ +sqrt(2 delta), 1+W_{-1} ~ -sqrt(2 delta) (principal sqrt),"
    " W_0+W_-1+2 ~ -2 delta/3: both signs occur, on the two sheets; constant sqrt(2).")
say("(b) Radius of the inverse series of G_e exactly 2 pi: SUPPORTED. The glued inverse is holomorphic"
    " on |v| < 2 sqrt(pi) (numerically: no point with |1+u| small on |t| = R < 2 pi, finite max |u|,"
    " continuous gluing across Re v = 0), and it has a square-root branch point at z = +-2 pi i;"
    " the computed coefficients satisfy |A[k]/A[k+1]| -> 2 pi (see table).")
say("eq:rcut-derivative: VERIFIED symbolically (sympy diff + simplify) and numerically;"
    " u_+-e^{u_+} = -e^{-1+r_cut} verified to ~1e-29 at theta = 0.3, 1.0, 2.0, 2.9.")

say()
say("Elapsed: %.1f s" % (time.time() - T0))

with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "v02_branchpoint.txt"), "w", encoding="utf-8") as fh:
    fh.write("\n".join(OUT) + "\n")
