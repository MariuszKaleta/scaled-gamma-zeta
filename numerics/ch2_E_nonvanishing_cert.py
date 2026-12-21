#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
numerics/ch2_E_nonvanishing_cert.py

Rigorous certificate (Arb ball arithmetic, outward rounding) of the finite grid
hypothesis (H) in the proof of Theorem thm:E-nonvanishing (ch2_zst.tex):

    (H)    |E(1/4 + i t_k)| >= 0.24   at   t_k = k/200,   k = 0, 1, ..., 600.

By the Schwarz symmetry E(1/4 - it) = conj(E(1/4 + it)) this covers all |k| <= 600.

E(s) is evaluated through the Ramanujan-sum / Abel--Plana representation
eq:E-ramanujan of the paper,

    E(s) = 1/(2e) + i Int_0^inf [ j_s(1+it) - j_s(1-it) ] / (e^{2 pi t} - 1) dt
                 - Int_0^1 j_s(x) dx,
    j_s(x) = x^{x-1+s} e^{-x} / Gamma(x+1),

which is the identity under which (H) is stated in the proof.  Each of the
three integrals is enclosed as follows.

(Abel--Plana integral, t in [0, T].)
  * [0, d0]: the integrand has a removable singularity at t = 0 (0/0), which
    ball arithmetic cannot evaluate.  With g(sigma) := j_s(1 + i sigma) we have
    g(t) - g(-t) = Int_{-t}^{t} g'(sigma) dsigma, hence |g(t) - g(-t)| <=
    2 t sup_{|sigma| <= t} |g'(sigma)|, and e^{2 pi t} - 1 >= 2 pi t, so
        | Int_0^{d0} f dt | <= d0 * sup_{|sigma|<=d0} |g'(sigma)| / pi,
    where g'(sigma) = i j_s(1+i sigma) [Log(1+i sigma) + (s + i sigma)/(1 + i sigma)
    - 1 - psi(2 + i sigma)]  (psi = digamma) is free of singularities and its
    supremum is enclosed by one ball evaluation on |sigma| <= d0.
  * [d0, T]: Arb's rigorous Gauss--Legendre quadrature (acb.integral), which
    bounds the error through derivative bounds on rectangles enclosing the
    subintervals; the integrand is analytic there (Re(1 +- i t) = 1 > 0 for
    the principal Log and Log Gamma, and e^{2 pi t} - 1 != 0 for Re t >= d0 > 0).
  * [T, inf): explicit tail.  For x = 1 +- i t and s = 1/4 + i tau, |tau| <= 3,
        Re[(x - 1 + s) Log x] <= (1/4) log|x| + (t + 3) pi/2,
        |Gamma(2 +- i t)|^{-1} = sqrt( sinh(pi t) / (pi t (1 + t^2)) )   (exact),
    so, with sinh(y) <= e^y, |e^{-x}| = e^{-1}, |1 +- i t|^{1/4} <= (2t)^{1/4},
    sqrt(pi t (1+t^2)) >= sqrt(pi) t^{3/2} and e^{2 pi t} - 1 >= e^{2 pi t}/2 (t >= 1),
        |f(t)| <= 4 e^{-1} e^{3 pi/2} 2^{1/4} / sqrt(pi) * t^{-5/4} e^{-pi t},
        | Int_T^inf f dt | <= 4 e^{-1} e^{3 pi/2} 2^{1/4} / (pi^{3/2}) * T^{-5/4} e^{-pi T}.

(Real integral, x in [0, 1].)  For real x > 0, |j_s(x)| = x^{x-3/4} e^{-x} /
Gamma(1+x).  On (0, 1], x^x <= 1, e^{-x} <= 1 and Gamma(1+x) >= 1 (log-convexity
of Gamma on [1,2]: log Gamma(1+x) >= (1-x) log Gamma(1) + x log Gamma(2) = 0), so
    | Int_0^{d1} j_s(x) dx | <= Int_0^{d1} x^{-3/4} dx = 4 d1^{1/4}.
On [d1, 1] the algebraic singularity x^{-3/4} is removed by the substitution
x = u^4 (dx = 4 u^3 du):
    Int_{d1}^1 j_s(x) dx = 4 Int_{d1^{1/4}}^1 u^{4u^4 - 1 + 4s} e^{-u^4} / Gamma(1+u^4) du,
whose integrand is real-analytic on (0, 1] and is enclosed by acb.integral.

Output: numerics/ch2_E_nonvanishing_cert.txt (this log) and stdout.
"""
import sys
import time
import platform

import flint
from flint import acb, arb, ctx

# ------------------------------------------------------------------ parameters
SIG = arb(1) / 4            # Re s
H_GRID = arb(1) / 200       # grid step h (t_k = k/200)
KMAX = 600                  # |k| <= 600  (k = 0..600 certified, rest by Schwarz)
BOUND = arb("0.24")         # the bound in hypothesis (H)
TAUMAX = arb(KMAX) / 200    # = 3
PREC = 100                  # working precision (bits)
ABSTOL = arb(10) ** -9      # absolute tolerance requested from acb.integral
D0 = arb(2) ** -14          # lower split of the Abel--Plana integral
T_TRUNC = arb(12)           # truncation of the Abel--Plana integral
D1 = arb(2) ** -120         # lower split of the real integral (u starts at 2^-30)


def log_line(fh, s=""):
    print(s)
    fh.write(s + "\n")
    fh.flush()


def js(s, x):
    """j_s(x) = x^{x-1+s} e^{-x} / Gamma(x+1);  rgamma is entire, so balls are safe."""
    return (x ** (x - 1 + s)) * acb.exp(-x) * acb.rgamma(x + 1)


def f_ap(s, t, _):
    """Abel--Plana integrand i [j_s(1+it) - j_s(1-it)] / (e^{2 pi t} - 1)."""
    x = acb(1, 0) + acb(0, 1) * t
    xm = acb(1, 0) - acb(0, 1) * t
    return acb(0, 1) * (js(s, x) - js(s, xm)) / (acb.exp(2 * arb.pi() * t) - 1)


def g_prime(s, sig):
    """d/dsigma of g(sigma) = j_s(1 + i sigma); no singularity on |sigma| <= D0."""
    x = acb(1, 0) + acb(0, 1) * sig
    return acb(0, 1) * js(s, x) * (x.log() + (x - 1 + s) / x - 1 - (x + 1).digamma())


def f_u(s, u, _):
    """Int j_s(x) dx on [D1,1] after x = u^4:  4 u^{4u^4 - 1 + 4s} e^{-u^4} / Gamma(1+u^4)."""
    x = u ** 4
    return 4 * (x ** (x - 1 + s)) * acb.exp(-x) * acb.rgamma(x + 1) * u ** 3


def small_t_bound(s):
    """|Int_0^{D0} f_ap dt| <= D0 * sup_{|sigma|<=D0} |g'(sigma)| / pi."""
    ball = acb(0, 1) * arb.union(arb(-1), arb(1)) * D0        # |sigma| <= D0, imaginary
    sup = g_prime(s, ball).abs_upper()
    return D0 * sup / arb.pi()


def tail_bound(T):
    """|Int_T^inf f_ap dt| <= 4 e^{-1} e^{3 pi/2} 2^{1/4} pi^{-3/2} T^{-5/4} e^{-pi T}."""
    return 4 * arb(1).exp() ** -1 * (3 * arb.pi() / 2).exp() * arb(2) ** (arb(1) / 4) \
        / arb.pi() ** (arb(3) / 2) * T ** (arb(-5) / 4) * (-arb.pi() * T).exp()


def ball(r):
    """Complex ball of 'radius' r: the square |Re|, |Im| <= r (acb has no add_error in this binding)."""
    u = arb.union(arb(-1), arb(1)) * r
    return acb(u, u)


def E_enclosure(tau):
    """Rigorous acb ball containing E(1/4 + i tau), and the three error radii used."""
    s = SIG + acb(0, 1) * arb(tau)
    I_mid = acb.integral(lambda t, p: f_ap(s, t, p), D0, T_TRUNC, abs_tol=ABSTOL)
    I_u = acb.integral(lambda u, p: f_u(s, u, p), D1 ** (arb(1) / 4), arb(1), abs_tol=ABSTOL)
    r_small = small_t_bound(s)                 # radius of the [0, D0] piece (complex)
    r_tail = tail_bound(T_TRUNC)               # radius of the [T, inf) piece (complex)
    r_x = 4 * D1 ** (arb(1) / 4)                # radius of the [0, D1] piece (real, sign +)
    E = 1 / (2 * arb(1).exp()) + I_mid + ball(r_small) + ball(r_tail) - I_u - ball(r_x)
    return E, r_small, r_tail, r_x


def abs_lower(E):
    """Lower bound of |E| for E = (re +- rr) + i (im +- ir):  sqrt(max(|re|-rr,0)^2 + max(|im|-ir,0)^2)."""
    a = E.real.abs_lower()
    b = E.imag.abs_lower()
    return (a * a + b * b).sqrt()


def main():
    fh = open("numerics/ch2_E_nonvanishing_cert.txt", "w", encoding="utf-8")
    ctx.prec = PREC
    t_start = time.time()
    log_line(fh, "Certificate of hypothesis (H) of Theorem thm:E-nonvanishing (ch2_zst.tex)")
    log_line(fh, "python %s on %s" % (platform.python_version(), platform.system()))
    log_line(fh, "python-flint %s (Arb), mpmath not used; working precision %d bits" % (flint.__version__, PREC))
    log_line(fh, "grid: t_k = k/200, k = 0..%d (|k| <= %d by Schwarz symmetry); bound |E(1/4+i t_k)| >= %s" % (KMAX, KMAX, BOUND))
    log_line(fh, "split of the Abel--Plana integral: [0, 2^-14] (sup bound), [2^-14, 12] (Arb quadrature), [12, inf) (tail)")
    log_line(fh, "split of the real integral: [0, 2^-120] (bound 4 d^{1/4}), [2^-120, 1] in x = u^4 (Arb quadrature)")
    log_line(fh, "")

    # ---- sanity: E(1/4) against the independent value quoted in verify/run_core_checks.py
    E0, r0, rt0, rx0 = E_enclosure(arb(0))
    log_line(fh, "E(1/4) = %s" % E0)
    log_line(fh, "  (paper/verify quotes -2.8389838710267...; containment of -2.8389838710267: %s)"
             % ((E0.real.lower() <= arb("-2.8389838710267") <= E0.real.upper()) and (E0.imag.rad() > 0)))
    log_line(fh, "  radii: small-t %s, tail %s, x-small %s" % (r0, rt0, rx0))
    log_line(fh, "")

    # ---- the grid
    n_nodes = KMAX + 1
    worst = None
    worst_k = None
    n_fail = 0
    all_ok = True
    t0 = time.time()
    for k in range(0, KMAX + 1):
        E, _, _, _ = E_enclosure(arb(k) * H_GRID)
        lo = abs_lower(E)
        if worst is None or lo < worst:
            worst, worst_k = lo, k
        ok = lo >= BOUND
        if not ok:
            all_ok = False
            n_fail += 1
        if k % 100 == 0 or not ok:
            log_line(fh, "k=%4d  t=%s   E = %s   |E| >= %s" % (k, arb(k) * H_GRID, E, lo))
        if k % 100 == 99:
            log_line(fh, "  ... nodes k=%d..%d done (min so far %s at k=%d), %.1f s"
                     % (k - 99, k, worst, worst_k, time.time() - t0))
    log_line(fh, "")
    log_line(fh, "smallest certified lower bound of |E(1/4 + i t_k)| over the %d nodes: %s  (at k = %d, t = %s)"
             % (n_nodes, worst, worst_k, arb(worst_k) * H_GRID))
    log_line(fh, "number of nodes certified: %d of %d" % (n_nodes - n_fail, n_nodes))
    log_line(fh, "nodes failing the bound %s: %d" % (BOUND, n_fail))
    verdict = "CERTIFIED" if all_ok else "NOT CERTIFIED"
    log_line(fh, "VERDICT: hypothesis (H) %s" % verdict)
    log_line(fh, "total runtime %.1f s" % (time.time() - t_start))
    fh.close()
    return 0 if all_ok else 1


if __name__ == "__main__":
    sys.exit(main())
