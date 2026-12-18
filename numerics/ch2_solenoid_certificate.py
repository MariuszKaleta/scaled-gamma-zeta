"""Standalone interval-arithmetic certificate for the two finite computations in the proof of
Theorem thm:solenoid (solenoid non-invertibility of the tree measure), Chapter 2.

Inputs are read from numerics/solenoid_witness.json:
    x0   (string, numerator/denominator)   the real witness point x_0
    k0   (string of digits)                the integer witness k_0 (eq:k0)
    N    300000,  pmax 251,  qmax 100000,  c_S 0.499,  N_zeta 20000
Output: numerics/solenoid_certificate.out  (all enclosures, [lower, upper], full precision).

Arithmetic: mpmath.iv, 40 decimal digits, outward rounding.  The phases are reduced modulo 1 in
exact rational arithmetic before entering the interval evaluation, so no argument reduction of
the trigonometric functions happens inside the interval arithmetic.

Computation (i), the witness.  With w_n := n^{-3/2}/g*(n) = sqrt(2 pi) n^{n-2} e^{-n}/(n-1)!,
    |W_head(x0,k0)| = | sum_{n <= N, P+(n) <= pmax} w_n e^{-2 pi i (x0 + (k0 mod n))/n} |,
where w_n is evaluated exactly (integer factorial) for n <= 5000 and, for n > 5000, through the
Stirling series of log Gamma(n) with the Binet remainder bound |theta| <= 1/(1680 n^7).
The smooth tail is bounded by
    prod_{q <= pmax} (1 - q^{-3/2})^{-1} - sum_{n <= N, P+(n) <= pmax} n^{-3/2}      (w_n < n^{-3/2}, Robbins),
and the budget by B0 = (c_S/2) sum_{257 <= p <= qmax} p^{-3/2}  (dropping primes p > qmax only decreases it).

Computation (ii), prime-tail domination.  With Z = zeta(3/2) enclosed by the integral comparison,
    min_{257 <= p <= 20000} p^{3/2} sum_{p < q <= qmax} q^{-3/2}  is compared with  2 K_S / c_S,  K_S = Z^2 / c_S.
"""
import io
import json
import math
import os
import sys
import time
from fractions import Fraction

import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
IN = os.path.join(HERE, 'solenoid_witness.json')
OUT = os.path.join(HERE, 'solenoid_certificate.out')

iv = mp.iv
iv.dps = 40
PI = iv.pi


def sieve(n):
    isp = bytearray([1]) * (n + 1)
    isp[0] = isp[1] = 0
    for i in range(2, int(n ** 0.5) + 1):
        if isp[i]:
            isp[i * i::i] = bytearray(len(isp[i * i::i]))
    return isp


def main():
    t0 = time.time()
    with io.open(IN, encoding='utf8') as f:
        cfg = json.load(f)
    x0 = Fraction(cfg['x0'])
    k0 = int(cfg['k0'])
    N = int(cfg['N'])
    pmax = int(cfg['pmax'])
    qmax = int(cfg['qmax'])
    c_S = iv.mpf(str(cfg['c_S']))
    Nz = int(cfg['N_zeta'])
    p_dom_lo, p_dom_hi = int(cfg['p_dom_lo']), int(cfg['p_dom_hi'])
    lines = []


    def say(s):
        lines.append(s)
        print(s, flush=True)

    say('solenoid certificate: mpmath.iv, dps=%d' % iv.dps)
    say('inputs: x0 = %s = %s, k0 has %d digits, N = %d, pmax = %d, qmax = %d, c_S = %s, N_zeta = %d' % (
        cfg['x0'], iv.mpf(x0.numerator) / iv.mpf(x0.denominator), len(str(k0)), N, pmax, qmax, cfg['c_S'], Nz))

    isp = sieve(max(N, qmax))
    lpf = [0] * (N + 1)
    for p in range(2, N + 1):
        if isp[p]:
            for m in range(p, N + 1, p):
                lpf[m] = p
    smooth = [n for n in range(1, N + 1) if lpf[n] <= pmax]
    say('integers n <= N with P+(n) <= pmax: %d' % len(smooth))

    # ---- (i) head ----
    re_s = iv.mpf(0)
    im_s = iv.mpf(0)
    twopi = 2 * PI
    for n in smooth:
        q = (Fraction(x0) + (k0 % n)) / n
        q -= (q.numerator // q.denominator)                       # exact reduction mod 1, in [0, 1)
        ang = twopi * (iv.mpf(q.numerator) / iv.mpf(q.denominator))
        if n <= 5000:
            w = iv.sqrt(twopi) * iv.exp((n - 2) * iv.log(n) - n) / iv.mpf(math.factorial(n - 1))
        else:
            L = -iv.mpf(3) / 2 * iv.log(n) - (iv.mpf(1) / (12 * n) - iv.mpf(1) / (360 * n ** 3) + iv.mpf(1) / (1260 * n ** 5))
            err = iv.mpf(1) / (1680 * n ** 7)
            w = iv.exp(iv.mpf([(L - err).a, (L + err).b]))
        re_s += w * iv.cos(ang)
        im_s -= w * iv.sin(ang)
    absW = iv.sqrt(re_s ** 2 + im_s ** 2)
    say('|W_head(x0,k0)| in [%.12e, %.12e]' % (mp.mpf(absW.a), mp.mpf(absW.b)))

    # ---- (i) smooth tail and budget ----
    euler = iv.mpf(1)
    for q in range(2, pmax + 1):
        if isp[q]:
            euler /= (1 - iv.exp(-iv.mpf(3) / 2 * iv.log(q)))
    cum = iv.mpf(0)
    for n in smooth:
        cum += iv.exp(-iv.mpf(3) / 2 * iv.log(n))
    tail = euler - cum
    S = iv.mpf(0)
    for p in range(p_dom_lo, qmax + 1):
        if isp[p]:
            S += iv.exp(-iv.mpf(3) / 2 * iv.log(p))
    B0 = c_S / 2 * S
    rho_lo = mp.mpf(B0.a) - mp.mpf(absW.b) - mp.mpf(tail.b)
    say('prod_{q <= pmax} (1 - q^-3/2)^-1 in [%.15f, %.15f]' % (mp.mpf(euler.a), mp.mpf(euler.b)))
    say('smooth tail  <= %.15e' % mp.mpf(tail.b))
    say('B0 = (c_S/2) sum_{%d <= p <= %d} p^-3/2 in [%.15f, %.15f]' % (p_dom_lo, qmax, mp.mpf(B0.a), mp.mpf(B0.b)))
    say('r_cert = B0 - |W_head| - tail >= %.15f' % rho_lo)
    ok1 = mp.mpf(absW.b) < mp.mpf('1.1573e-9') and rho_lo > mp.mpf('0.00379626716')
    say('CHECK (i): |W_head| <= 1.1573e-9 and r_cert >= 0.00379626716: %s' % ok1)
    rs = rho_lo / mp.sqrt(2 * mp.pi)
    say('CHECK (i): r_cert/sqrt(2 pi) >= %.12f > 0.0015144914: %s' % (rs, rs > mp.mpf('0.0015144914')))

    # ---- (ii) prime-tail domination ----
    Sz = iv.fsum([iv.mpf(n) ** iv.mpf('-1.5') for n in range(1, Nz + 1)])
    z32 = iv.mpf([Sz + 2 / iv.sqrt(Nz + 1), Sz + 2 / iv.sqrt(Nz)])
    Kv = z32 * z32 / c_S
    thr = 2 * Kv / c_S
    say('Z = zeta(3/2) in [%.10f, %.10f]' % (mp.mpf(z32.a), mp.mpf(z32.b)))
    say('K_S = Z^2/c_S in [%.6f, %.6f],  2 K_S/c_S in [%.6f, %.6f]' % (
        mp.mpf(Kv.a), mp.mpf(Kv.b), mp.mpf(thr.a), mp.mpf(thr.b)))
    primes = [q for q in range(2, qmax + 1) if isp[q]]
    suf = [iv.mpf(0)] * (len(primes) + 1)
    for i in range(len(primes) - 1, -1, -1):
        suf[i] = suf[i + 1] + iv.exp(-iv.mpf(3) / 2 * iv.log(primes[i]))
    worst = None
    for i, q in enumerate(primes):
        if p_dom_lo <= q <= p_dom_hi:
            val = iv.exp(iv.mpf(1.5) * iv.log(q)) * suf[i + 1]
            if worst is None or val.a < worst[0].a:
                worst = (val, q)
    say('min_{%d <= p <= %d} p^3/2 sum_{p < q <= %d} q^-3/2 >= %.6f (at p = %d)' % (p_dom_lo, p_dom_hi, qmax, mp.mpf(worst[0].a), worst[1]))
    ok2 = worst[0].a > thr.b
    say('CHECK (ii): the minimum exceeds the upper endpoint of 2 K_S/c_S: %s' % ok2)

    # ---- elementary constants quoted in Step 4 (interval versions) ----
    alpha_lo = (1 - iv.mpf(1) / 3084 - iv.mpf(256) ** iv.mpf('-1.5') - 2 * z32.b * iv.mpf(257) ** iv.mpf('-1.5')) / 2
    say('alpha_S(257)/2 >= %.9f > c_S = 0.499: %s' % (mp.mpf(alpha_lo.a), alpha_lo.a > c_S.b))
    h = lambda t: t * iv.log(4) / (3 * iv.log(2 * t)) - iv.sqrt(2 * t) - 1
    say('h(20000) in [%.4f, %.4f],  2^-3/2 h(20000) >= %.4f' % (mp.mpf(h(20000).a), mp.mpf(h(20000).b), mp.mpf((iv.mpf(2) ** iv.mpf('-1.5') * h(20000)).a)))
    say('log(40000)/200 in [%.6f, %.6f]' % (mp.mpf((iv.log(40000) / 200).a), mp.mpf((iv.log(40000) / 200).b)))
    cA = (iv.log(4) / 3) * (1 - 1 / iv.log(40000))
    say('(log 4/3)(1 - 1/log 40000) in [%.6f, %.6f]' % (mp.mpf(cA.a), mp.mpf(cA.b)))
    M5 = 20000
    S5 = iv.fsum([iv.mpf(n) ** iv.mpf('-2.5') for n in range(1, M5 + 1)])
    z52 = iv.mpf([S5 + iv.mpf(2) / 3 * iv.mpf(M5 + 1) ** iv.mpf('-1.5'), S5 + iv.mpf(2) / 3 * iv.mpf(M5) ** iv.mpf('-1.5')])
    say('zeta(5/2) in [%.10f, %.10f],  2 pi zeta(5/2) in [%.6f, %.6f]' % (
        mp.mpf(z52.a), mp.mpf(z52.b), mp.mpf((2 * PI * z52).a), mp.mpf((2 * PI * z52).b)))
    arc = rho_lo / mp.mpf((2 * PI * z52).b)
    say('CHECK: r_cert/(2 pi zeta(5/2)) >= %.9f > 4.5e-4: %s' % (arc, arc > mp.mpf('4.5e-4')))
    say('all checks passed: %s  (%.0fs)' % (ok1 and ok2 and rs > mp.mpf('0.0015144914') and arc > mp.mpf('4.5e-4'), time.time() - t0))
    with io.open(OUT, 'w', encoding='utf8', newline=chr(10)) as f:
        f.write(chr(10).join(lines) + chr(10))


if __name__ == '__main__':
    main()
