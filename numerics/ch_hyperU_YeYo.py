# -*- coding: utf-8 -*-
"""
ch_hyperU_YeYo_2026-12-14.py

Deliverable for the V4_arXiv closeout of the hyperU-Y_e block rewrite and the
two ports (i)/(ii) in ch1_master.tex.

Blocks (run separately to avoid long foreground runs):
  python ch_hyperU_YeYo_2026-12-14.py A
      hyperU identity  Ye(z) = 1 + (sqrt2/(4 pi sqrt z)) * Re J(z),
      J(z) = Int ell(x) U(3/2,3/2,(x-i pi)/z) dx, with the u-form
      J_u_fine (PRIMARY) vs the x-form J_x_honest (cross-check) vs the
      closed Ye(z) = gstar(1/z).   z in {0.5, 1, 4}.
  python ch_hyperU_YeYo_2026-12-14.py B
      direct I_+ = (1/(2 pi i)) Int_0^40 i z e^{-2 pi t} gstar(-it)/(1+i z t) dt
      vs  sqrt(2)/(8 pi sqrt z) * J(z);  and  1 + 2 Re I_+ = Ye(z).
  python ch_hyperU_YeYo_2026-12-14.py C
      port (ii): Y-integral chain (eq:Y-int), Yo two-integral (eq:Yo-two-int),
      Yo branch-sum (eq:Yo-branchsum, Thm 4.6), Yo universal Re-form
      (eq:Yo-refix, Remark 4.6a).
  python ch_hyperU_YeYo_2026-12-14.py D
      port (i): rho_even / rho_odd / rho_full pointwise branch identities
      (eq:rho-full, eq:YeY-branch), Laplace forms (eq:L-rhos, eq:rho-full-L),
      boundary asymptotics (rho_odd(0+) = 4/3, rho_even ~ sqrt(2/x),
      R(W_{-1}) - 1 = 1/(x+log x)).

Conventions (match the monograph / verified probes):
  gstar(s) = e^s s^(1/2-s) Gamma(s)/sqrt(2 pi)      (Gamma*(1) = e/sqrt(2 pi))
  Ye(z) = gstar(1/z)                                 (Def 2.12)
  hyperU block:  ell(x) = R(W_0(e^{x-1})),  u = W_0(e^{x-1}),  x = 1+u+log u
  port (i):      W_j = W_j(-e^{-1-x}),  eps = 1+W_0,  delta = -1-W_{-1},
                 R(W_0) = 1 - 1/eps,  R(W_{-1}) = 1 + 1/delta
  U(3/2,3/2,w) = e^w UpperGamma(-1/2, w)             (DLMF 13.6.10)

All quantities deterministic (mpmath); no nsimplify/identify; no PSLQ;
no RH claims.
"""
import sys
from mpmath import (mp, mpf, mpc, gamma, gammainc, exp, sqrt, pi, power,
                    lambertw, log, quad, inf, nstr, rf)

mp.dps = 35
II = mpc(0, 1)
SQ2PI = sqrt(2 * pi)
PASSED = []
FAILED = []


def check(name, lhs, rhs, tol=1e-9):
    lhs = mpc(lhs)
    rhs = mpc(rhs)
    diff = abs(lhs - rhs)
    denom = abs(rhs) if abs(rhs) > 0 else mpf(1)
    rel = diff / denom
    ok = rel < tol
    (PASSED if ok else FAILED).append(name)
    print("  [%s] %s : |diff|=%s rel=%s" % ("PASS" if ok else "FAIL", name,
                                            nstr(diff, 3), nstr(rel, 3)))
    return ok


# ---------------- core functions ----------------

def gstar(s):
    s = mpc(s)
    return exp(s) * power(s, mpf('0.5') - s) * gamma(s) / SQ2PI


def Ye(z):
    # Ye(z) = Gamma*(1/z)   (Def 2.12 convention)
    return gstar(1 / mpc(z))


def Yfull_of_z(z):
    # Y(z) = sqrt(2/(pi z)) e^{1/z} (1/z)^{-1/z-1} Gamma(1+1/z, 1/z)
    z = mpc(z)
    t = 1 / z
    return sqrt(2 / (pi * z)) * exp(t) * power(t, -t - 1) * gammainc(1 + t, t, inf)


def Yo_of_z(z):
    # Yo(z) = Y(z) - Ye(z), with the Def 2.12 negative-axis convention for Ye
    z = mpc(z)
    if mp.re(z) < 0:
        return Yfull_of_z(z) - 1 / gstar(-1 / z)
    return Yfull_of_z(z) - gstar(1 / z)


# ---------------- hyperU machinery (block A / B) ----------------

def Uval(w):
    # U(3/2,3/2,w) = e^w * UpperGamma(-1/2, w)     (DLMF 13.6.10)
    return exp(w) * gammainc(mpf('-0.5'), w)


def W0tree(x):
    # W_0(e^{x-1})  -- the tree/Lagrange branch (hyperU block variable)
    return lambertw(exp(x - 1), 0)


def ell(x):
    w = W0tree(x)
    return w / (1 + w)


def x_of_u(u):
    return 1 + u + log(u)


def tail_U(z, R, K=30):
    # asymptotic tail of Int_R^inf ell(x) U((x-i pi)/z) dx with ell ~ 1:
    # z^{3/2} sum_k (-1)^k (3/2)_k z^k (R - i pi)^{-1/2-k} / (k+1/2)
    z = mpc(z)
    R = mpc(R)
    acc = mpc(0)
    for k in range(K + 1):
        acc += (-1) ** k * rf(mpf('1.5'), k) * power(z, k) \
               * power(R - II * pi, mpf('-0.5') - k) / (k + mpf('0.5'))
    return power(z, mpf('1.5')) * acc


USPLITS = [mpf('1e-12'), mpf('1e-8'), mpf('1e-4'), mpf('0.01'), mpf('0.1'),
           mpf('0.5'), mpf('1'), mpf('2'), mpf('5'), mpf('20'), mpf('100'),
           mpf('500'), mpf('5000'), inf]


def J_u_fine(z):
    # PRIMARY evaluator: single convergent integral over u = W_0(e^{x-1})
    z = mpc(z)
    f = lambda u: Uval((x_of_u(u) - II * pi) / z)
    return quad(f, USPLITS)


XSPLITS = [-inf, mpf('-100'), mpf('-50'), mpf('-20'), mpf('-10'), mpf('-5'),
           mpf('-2'), mpf('-1'), mpf('-0.5'), mpf('-0.2'), mpf('-0.1'),
           mpf('0'), mpf('0.1'), mpf('0.2'), mpf('0.5'), mpf('1'), mpf('2'),
           mpf('5'), mpf('10'), mpf('20'), mpf('50'), mpf('100'), mpf('2000')]


def J_x_honest(z):
    # x-form cross-check: ell(x) U((x-i pi)/z) over the whole real line + tail
    z = mpc(z)
    f = lambda x: ell(x) * Uval((x - II * pi) / z)
    return quad(f, XSPLITS) + tail_U(z, mpf('2000'))


def Iplus_direct(z):
    # I_+ = (1/(2 pi i)) Int_0^40 i z e^{-2 pi t} gstar(-it)/(1+i z t) dt
    z = mpc(z)
    f = lambda t: II * z * exp(-2 * pi * t) * gstar(-II * t) / (1 + II * z * t)
    return quad(f, [mpf(0), mpf('40')]) / (2 * II * pi)


# ---------------- port (ii) machinery (block C) ----------------

def Y_int(z):
    # sqrt(2/(pi z)) Int_1^inf e^{-(t-1-log t)/z} dt     (eq:Y-int, first form)
    z = mpc(z)
    f = lambda t: exp(-(t - 1 - log(t)) / z)
    return sqrt(2 / (pi * z)) * quad(f, [mpf('1'), mpf('1.1'), mpf('1.5'),
                                         mpf('2'), mpf('5'), mpf('10'),
                                         mpf('20'), mpf('50'), mpf('100'), inf])


def Y_closed(z):
    # sqrt(2/(pi z)) e^{1/z} z^{1+1/z} Gamma(1+1/z, 1/z)   (third form)
    z = mpc(z)
    s = 1 / z
    return sqrt(2 / (pi * z)) * exp(s) * power(z, 1 + s) * gammainc(1 + s, s, inf)


def Y_gstarQ(z):
    # 2 gstar(1/z) Q(1+1/z, 1/z)                            (fourth form)
    z = mpc(z)
    s = 1 / z
    Q = gammainc(1 + s, s, inf, regularized=True)
    return 2 * gstar(s) * Q


def Yo_two_int(z):
    # Yo(z) = sqrt(2/(pi z)) I1 - sqrt(1/(2 pi z)) I2   (Thm 4.2, z > 1)
    # I2 closed form: e^{1/z} z^{1/z} Gamma(1/z);  also verified by quadrature
    z = mpc(z)
    f = lambda t: exp((1 - t + log(t)) / z)
    I1 = quad(f, [mpf('1'), mpf('1.1'), mpf('1.5'), mpf('2'), mpf('5'),
                  mpf('10'), mpf('20'), mpf('50'), mpf('100'), inf])
    I2_closed = exp(1 / z) * power(z, 1 / z) * gamma(1 / z)
    I2_quad = quad(f, [mpf('0'), mpf('0.01'), mpf('0.1'), mpf('0.5'),
                       mpf('1'), mpf('2'), mpf('5'), mpf('10'), mpf('20'),
                       mpf('50'), mpf('100'), inf])
    check("C2a z=%s I2(int_0^inf) vs closed e^{1/z} z^{1/z} Gamma(1/z)" % z,
          I2_quad, I2_closed, tol=1e-9)
    return sqrt(2 / (pi * z)) * I1 - sqrt(1 / (2 * pi * z)) * I2_closed


def Yo_branchsum(z):
    # Yo(z) = (1/sqrt(2 pi z)) Int_0^inf e^{-x/z} [R(W_0) + R(W_{-1})] dx
    # (Thm 4.6, W_j = W_j(-e^{-1-x}))
    z = mpc(z)

    def g(x):
        a = -exp(-1 - x)
        w0 = lambertw(a, 0)
        wm1 = lambertw(a, -1)
        return exp(-x / z) * (w0 / (1 + w0) + wm1 / (1 + wm1))

    val = quad(g, [mpf('0'), mpf('0.001'), mpf('0.01'), mpf('0.1'), mpf('0.5'),
                   mpf('1'), mpf('2'), mpf('5'), mpf('10'), mpf('20'),
                   mpf('50'), mpf('100'), mpf('200'), inf])
    return val / sqrt(2 * pi * z)


def re_wcut(u):
    # Re[ W_0(-e^{u-1}) / (1 + W_0(-e^{u-1})) ]   (Remark 4.6a kernel)
    w = lambertw(-exp(u - 1), 0)
    return mp.re(w / (1 + w))


def Yo_refix_RHS(s):
    # -(i/pi) sqrt(2 pi s) Int_0^inf e^{-s u} Re[...] du   (boxed eq:Yo-refix)
    s = mpc(s)
    val = quad(lambda u: exp(-s * u) * re_wcut(u),
               [mpf('0'), mpf('0.001'), mpf('0.01'), mpf('0.1'), mpf('0.5'),
                mpf('1'), mpf('2'), mpf('5'), mpf('10'), mpf('20'),
                mpf('50'), mpf('100'), inf])
    return -II / pi * sqrt(2 * pi * s) * val


def Yo_refix_LHS(s):
    # Yo(-1/s) via Y - Ye on the negative side:  Yfull(-1/s) - 1/gstar(s)
    return Yo_of_z(-1 / mpc(s))


# ---------------- port (i) machinery (block D) ----------------

def W0b(x):
    # W_0(-e^{-1-x})   (master-action variable, x >= 0)
    return lambertw(-exp(-1 - x), 0)


def Wm1b(x):
    return lambertw(-exp(-1 - x), -1)


def eps_of(x):
    # eps = 1 + W_0 in (0,1):  -eps - log(1-eps) = x
    return 1 + W0b(x)


def delta_of(x):
    # delta = -1 - W_{-1} > 0:  delta - log(1+delta) = x
    return -1 - Wm1b(x)


def R0(x):
    # R(W_0) = 1 - 1/eps
    return 1 - 1 / eps_of(x)


def Rm1(x):
    # R(W_{-1}) = 1 + 1/delta
    return 1 + 1 / delta_of(x)


def lap_int(f, s):
    splits = [mpf('0'), mpf('1e-6'), mpf('1e-4'), mpf('0.01'), mpf('0.1'),
              mpf('0.5'), mpf('1'), mpf('2'), mpf('5'), mpf('10'),
              mpf('20'), mpf('50'), mpf('100'), inf]

    def g(x):
        if x == 0:
            x = mpf('1e-40')
        return f(x) * exp(-s * x)

    return quad(g, splits)


# ---------------- blocks ----------------

def block_A():
    print("=== BLOCK A: hyperU identity  Ye(z) = 1 + (sqrt2/(4 pi sqrt z)) Re J(z) ===")
    print("  CAND = sqrt(2)/(4 pi) =", nstr(sqrt(2) / (4 * pi), 20))
    for z in (mpf('0.5'), mpf('1'), mpf('4')):
        Ju = J_u_fine(z)
        Jx = J_x_honest(z)
        rhs = (Ye(z) - 1) * (4 * pi * sqrt(z)) / sqrt(2)
        # x-form residuals are the documented tail residuals of the
        # z^k-corrected tail (taildiag run: 6.7e-7 at z<=1, 5.97e-5 at z=4),
        # so the cross-check tolerance is 1e-4; the PRIMARY identity check
        # (A2, u-form) stays strict.
        check("A1 z=%s |J_u - J_x| (cross-check, tail-limited)" % z, Ju, Jx,
              tol=1e-4)
        check("A2 z=%s Re J_u vs (Ye-1)*4pi*sqrt(z)/sqrt2" % z,
              mp.re(Ju), rhs, tol=1e-9)
        check("A3 z=%s Re J_x vs same (cross-check, tail-limited)" % z,
              mp.re(Jx), rhs, tol=1e-4)
        print("    (info) Ye(%s) = %s ; Re J_u = %s" %
              (z, nstr(Ye(z), 15), nstr(mp.re(Ju), 15)))


def block_B():
    print("=== BLOCK B: direct I_+ vs sqrt(2)/(8 pi sqrt z) J(z);  1+2 Re I_+ = Ye(z) ===")
    for z in (mpf('0.5'), mpf('1'), mpf('4')):
        Ip = Iplus_direct(z)
        Jv = J_u_fine(z)
        rhs = sqrt(2) * Jv / (8 * pi * sqrt(z))
        check("B1 z=%s I_+ vs sqrt2 J_u/(8 pi sqrt z)" % z, Ip, rhs, tol=1e-8)
        check("B2 z=%s 1 + 2 Re I_+ vs Ye(z)" % z, 1 + 2 * mp.re(Ip), Ye(z),
              tol=1e-9)
        print("    (info) I_+(%s) = %s" % (z, nstr(Ip, 12)))


def block_C():
    print("=== BLOCK C: port (ii) — Y-int chain, Yo two-integral / branch-sum / Re-form ===")
    for z in (mpf('0.5'), mpf('1'), mpf('2')):
        check("C1a z=%s Y_int vs Y_closed(Gamma route)" % z, Y_int(z),
              Y_closed(z), tol=1e-9)
        check("C1b z=%s Y_int vs 2 gstar(1/z) Q(1+1/z,1/z)" % z, Y_int(z),
              Y_gstarQ(z), tol=1e-9)
    for z in (mpf('2'), mpf('4')):
        check("C2b z=%s Yo two-integral vs Y - Ye" % z, Yo_two_int(z),
              Yo_of_z(z), tol=1e-8)
    for z in (mpf('0.5'), mpf('1'), mpf('2'), mpf('4')):
        check("C3 z=%s Yo branch-sum (Thm 4.6) vs Y - Ye" % z,
              Yo_branchsum(z), Yo_of_z(z), tol=1e-8)
    for s in (mpf('0.3'), mpf('0.5'), mpf('1'), mpf('2'), mpf('3')):
        check("C4 s=%s Yo(-1/s) Re-form (Remark 4.6a)" % s,
              Yo_refix_LHS(s), Yo_refix_RHS(s), tol=1e-8)


def block_D():
    print("=== BLOCK D: port (i) — rho_even / rho_odd / rho_full branch identities ===")
    for x in (mpf('0.01'), mpf('0.1'), mpf('1'), mpf('10')):
        e_ = eps_of(x)
        d_ = delta_of(x)
        check("D0a x=%s -eps-log(1-eps)=x" % x, -e_ - log(1 - e_), x, tol=1e-20)
        check("D0b x=%s delta-log(1+delta)=x" % x, d_ - log(1 + d_), x,
              tol=1e-20)
        rho_e = Rm1(x) - R0(x)
        rho_o = R0(x) + Rm1(x)
        rho_full = 2 * Rm1(x)
        check("D1 x=%s rho_e = R_{-1}-R_0 = 1/delta+1/eps" % x,
              rho_e, 1 / d_ + 1 / e_, tol=1e-25)
        check("D2 x=%s rho_o = R_0+R_{-1} = 2+1/delta-1/eps" % x,
              rho_o, 2 + 1 / d_ - 1 / e_, tol=1e-25)
        check("D3 x=%s rho_full = 2 R_{-1} = rho_e + rho_o" % x,
              rho_full, rho_e + rho_o, tol=1e-25)
    print("  --- Laplace forms (eq:L-rhos, eq:rho-full-L) ---")
    for s in (mpf('0.5'), mpf('1'), mpf('2')):
        L_e = lap_int(lambda x: Rm1(x) - R0(x), s)
        L_o = lap_int(lambda x: R0(x) + Rm1(x), s)
        L_f = lap_int(lambda x: 2 * Rm1(x), s)
        Q = gammainc(1 + s, s, inf, regularized=True)
        clo_e = exp(s) * power(s, -s - 1) * gamma(1 + s)
        clo_o = exp(s) * power(s, -s - 1) * (gammainc(1 + s, s, inf) -
                                             gammainc(1 + s, 0, s))
        clo_f = 2 * exp(s) * power(s, -s - 1) * gammainc(1 + s, s, inf)
        check("D4 s=%s L[rho_e] direct vs e^s s^{-s-1} Gamma(s+1)" % s,
              L_e, clo_e, tol=1e-8)
        check("D5 s=%s L[rho_e] vs sqrt(2 pi/s) gstar(s)" % s,
              L_e, sqrt(2 * pi / s) * gstar(s), tol=1e-8)
        check("D6 s=%s L[rho_o] direct vs e^s s^{-s-1}(Gam-gam)" % s,
              L_o, clo_o, tol=1e-8)
        check("D7 s=%s L[rho_o] vs sqrt(2 pi/s) Yo(1/s)" % s,
              L_o, sqrt(2 * pi / s) * gstar(s) * (2 * Q - 1), tol=1e-8)
        check("D8 s=%s L[rho_full] direct vs 2 e^s s^{-s-1} Gamma(s+1,s)" % s,
              L_f, clo_f, tol=1e-8)
        check("D9 s=%s L[rho_full] vs sqrt(2 pi/s) Y(1/s)" % s,
              L_f, sqrt(2 * pi / s) * Yfull_of_z(1 / s), tol=1e-8)
    print("  --- boundary asymptotics ---")
    xs = mpf('1e-10')
    rho_o_small = R0(xs) + Rm1(xs)
    check("D10 rho_o(0+) -> 4/3 (x=1e-10)", rho_o_small, mpf(4) / 3, tol=5e-5)
    rho_e_small = Rm1(xs) - R0(xs)
    check("D11 rho_e(x) sqrt(x/2) -> 1 (x=1e-10)",
          rho_e_small * sqrt(xs / 2), mpf(1), tol=1e-4)
    xbig = mpf('1e6')
    d_ = delta_of(xbig)
    check("D12 delta ~ x + log x (x=1e6)", d_, xbig + log(xbig), tol=1e-6)


if __name__ == '__main__':
    blk = sys.argv[1].upper() if len(sys.argv) > 1 else ''
    if blk == 'A':
        block_A()
    elif blk == 'B':
        block_B()
    elif blk == 'C':
        block_C()
    elif blk == 'D':
        block_D()
    else:
        print("usage: python ch_hyperU_YeYo_2026-12-14.py [A|B|C|D]")
        sys.exit(2)
    print("  passed=%d failed=%d" % (len(PASSED), len(FAILED)))
    if FAILED:
        print("  FAILED: " + "; ".join(FAILED))
        sys.exit(1)
    print("  ALL %s CHECKS PASSED" % blk)
