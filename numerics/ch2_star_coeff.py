"""Dirichlet coefficients of the star functions of Section 2.8 (Proposition prop:muphi-series):

    mu*(n) = c_n      : 1/zst(s) = sum c_n n^{-s},   c = W^{-1} (Dirichlet convolution inverse of w),
    lambda*(n)        : zst(2s)/zst(s) = sum lambda*(n) n^{-s},  lambda*(n) = sum_{m^2 | n} w_m c_{n/m^2},
    phi*(n)           : zst(s-1)/zst(s) = sum phi*(n) n^{-s},     phi*(n)  = sum_{d | n} d w_d c_{n/d},
    and the classical mu, lambda, phi (sieves).

Recurrence (eq:muphi-recurrence):  c_1 = g = 1/w_1,  c_n = -g sum_{d|n, d>1} w_d c_{n/d},  processed in increasing n
(hybrid python/numpy: small divisors by blocks of width B, large divisors d > sqrt(N) in one vectorised pass).

Usage:   python ch2_star_coeff.py [N] [--save]       (default N = 10^7, the size of the numbers quoted in
Remark rem:muphi-numerics; the table star_data/star_coeff_N.npz is written with --save and is NOT shipped).

Output reproduced in the monograph:  g = Gamma*(1) = 1.0844375514..., eps_Gamma = g - 1 = 0.0844375514...,
the limits of Proposition prop:muphi-series(ii) (-g^2, g^2 eps_Gamma, g/(2-g)) and the check
lambda*(6) = 1.1256587616... != lambda*(2) lambda*(3) = 1.0975762196... of Remark rem:muphi-numerics.
The table is consumed by ch2_star_abscissae.py and ch2_star_summatory.py (load_or_compute).
"""
import sys, os, math, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "star_data")


def log_w_series_coeffs(K=7):
    """coefficients a_k of  log w(x) = sum_{k>=1} a_k x^{-(2k-1)} = -1/(12x) + 1/(360 x^3) - 1/(1260 x^5) + ...
    (a_k = -B_{2k}/(2k(2k-1))), exact."""
    from fractions import Fraction
    B = {2: Fraction(1, 6), 4: Fraction(-1, 30), 6: Fraction(1, 42), 8: Fraction(-1, 30), 10: Fraction(5, 66),
         12: Fraction(-691, 2730), 14: Fraction(7, 6), 16: Fraction(-3617, 510), 18: Fraction(43867, 798)}
    return [float(-B[2 * k] / (2 * k * (2 * k - 1))) for k in range(1, K + 1)]


def weights(N, NSER=1000):
    """w(n) = 1/Gamma*(n) = sqrt(2 pi) n^{n-1/2} e^{-n}/Gamma(n), n = 0..N (w(0) := 0), float64.
    For n < NSER from lgamma (the exponent ~ n log n is evaluated in float64: relative error < 1e-12);
    for n >= NSER from the asymptotic series of log w (no cancellation: relative error ~ 1e-16; the first
    omitted term is < 1e-45 at n = 1000)."""
    n = np.arange(N + 1, dtype=np.float64)
    W = np.zeros(N + 1)
    lo = min(NSER, N)
    lg = [math.lgamma(int(k)) for k in range(1, lo + 1)]
    m = np.arange(1, lo + 1, dtype=np.float64)
    W[1:lo + 1] = np.exp(0.5 * math.log(2 * math.pi) + (m - 0.5) * np.log(m) - m - np.array(lg))
    if N >= NSER:
        x = n[NSER:]
        y = 1.0 / (x * x)
        s = np.zeros_like(x)
        a = log_w_series_coeffs()
        for k in range(len(a) - 1, -1, -1):          # Horner in 1/x^2, times 1/x
            s = a[k] + y * s
        W[NSER:] = np.exp(s / x)
    return W


def mu_star(W):
    """c = mu*: convolution inverse of W:  sum_{d|n} W[d] c[n/d] = delta_{n1};  c[n] = -(1/w1) sum_{d|n, d>1} W[d] c[n/d]."""
    N = len(W) - 1
    w1 = W[1]
    C = np.zeros(N + 1)
    C[1] = 1.0 / w1
    D = int(math.ceil(math.sqrt(N)))      # threshold divisor
    B = min(N, max(2 * D, 10**5))         # initial pure-python phase for n < B, then blocks of width B
    # initial phase, n < B, pure python (n increasing)
    for m in range(1, (B - 1) // 2 + 1):
        cm = C[m]
        if cm != 0.0:
            for d in range(2, (B - 1) // m + 1):
                C[d * m] -= (W[d] / w1) * cm
    # large divisors d > D with n = d*m >= B (n < B is complete after the initial phase);
    # then m <= N/D <= sqrt(N) < B and C[m] is final from the initial phase
    mmax = N // D
    for m in range(1, mmax + 1):
        cm = C[m]
        dv = np.arange(max(D + 1, -(-B // m)), N // m + 1)
        if dv.size:
            C[dv * m] -= (W[dv] / w1) * cm
    # block phase: blocks [k, k+B), divisors 2 <= d <= D; C[n/d] with n/d < k is final
    k = B
    while k <= N:
        hi = min(N, k + B - 1)
        dmax = min(D, hi // 2)
        d = np.arange(2, dmax + 1)
        if d.size:
            lo_m = -(-k // d)                    # ceil(k/d)
            for di in range(d.size):
                dv = int(d[di])
                m0 = int(lo_m[di])
                mm = np.arange(m0, hi // dv + 1)
                C[mm * dv] -= (W[dv] / w1) * C[mm]
        k = hi + 1
    return C


def classical(N):
    """mu, lambda, phi up to N (numpy sieves); lambda(n) = sum_{m^2|n} mu(n/m^2).
    NOTE: every prime p <= N must be processed (not only p <= sqrt(N)), otherwise mu(p) = phi(p) = p... are wrong."""
    MU = np.ones(N + 1, dtype=np.int8); MU[0] = 0
    PHI = np.arange(N + 1, dtype=np.int64)
    is_p = np.ones(N + 1, dtype=bool); is_p[:2] = False
    for p in range(2, int(N ** 0.5) + 1):
        if is_p[p]:
            is_p[p * p::p] = False
    for p in np.flatnonzero(is_p):                     # all primes <= N
        MU[p::p] *= -1
        PHI[p::p] -= PHI[p::p] // p
        if p * p <= N:
            MU[p * p::p * p] = 0
    LA = np.zeros(N + 1, dtype=np.int64)
    for m in range(1, int(N ** 0.5) + 1):
        LA[m * m::m * m] += MU[np.arange(m * m, N + 1, m * m) // (m * m)]
    return MU, LA, PHI


def classical_bruteforce(n):
    """(mu(n), lambda(n), phi(n)) by trial division (reference for small n)."""
    m, omega, Omega, squarefree, phi, k = n, 0, 0, True, n, 2
    while k * k <= m:
        if m % k == 0:
            phi -= phi // k
            omega += 1
            e = 0
            while m % k == 0:
                m //= k
                e += 1
            Omega += e
            squarefree &= (e == 1)
        k += 1
    if m > 1:
        omega += 1
        Omega += 1
        phi -= phi // m
    return (0 if not squarefree else (-1) ** omega), (-1) ** Omega, phi


def coefficients(N):
    """All tables up to N (dict of numpy arrays)."""
    W = weights(N)
    C = mu_star(W)
    MU, LA, PHI = classical(N)
    # ---- lam* : lam[n] = sum_{m^2 | n} W[m] c[n/m^2]
    LAM = np.zeros(N + 1)
    for m in range(1, int(N ** 0.5) + 1):
        q = m * m
        idx = np.arange(q, N + 1, q)
        LAM[idx] += W[m] * C[idx // q]
    # ---- phi* : phi[n] = sum_{d|n} d W[d] c[n/d]
    PHS = np.zeros(N + 1)
    Dp = int(math.ceil(math.sqrt(N)))
    for d in range(1, Dp + 1):
        mm = np.arange(1, N // d + 1)
        PHS[mm * d] += d * W[d] * C[mm]
    for m in range(1, N // Dp + 1):
        dv = np.arange(Dp + 1, N // m + 1)
        PHS[dv * m] += dv * W[dv] * C[m]
    return dict(W=W, C=C, LAM=LAM, PHS=PHS, MU=MU, LA=LA, PHI=PHI)


def savepath(N):
    return os.path.join(DATA, "star_coeff_%d.npz" % N)


def load_or_compute(N):
    """Load the saved table if present, otherwise compute it in memory (no file written)."""
    p = savepath(N)
    if os.path.exists(p):
        return dict(np.load(p))
    return coefficients(N)


def report(a, N):
    W, C, LAM, PHS, MU, LA, PHI = (a[k] for k in ("W", "C", "LAM", "PHS", "MU", "LA", "PHI"))
    w1 = W[1]
    print("N = %d" % N)
    print("w1 = %.15f  err vs sqrt(2pi)/e = %.2e" % (w1, w1 - math.sqrt(2 * math.pi) / math.e))
    g = 1.0 / w1
    eps = g - 1
    print("g = 1/w1 = %.10f   eps_Gamma = g-1 = %.10f" % (g, eps))
    print("limits of Prop. prop:muphi-series(ii):  -g^2 = %.7f   g^2 eps = %.7f   g/(2-g) = %.7f   g^2(2g-1) = %.7f   -g^2(g-1)^2 = %.7f   g(g-1) = %.7f" % (
        -g * g, g * g * eps, g / (2 - g), g * g * (2 * g - 1), -g * g * (g - 1) ** 2, g * (g - 1)))
    print("lambda*(6) = %.10f   lambda*(2) lambda*(3) = %.10f   (multiplicativity defect %.3e)" % (LAM[6], LAM[2] * LAM[3], LAM[6] - LAM[2] * LAM[3]))
    # values at large prime powers (Prop. prop:muphi-series(ii)): p <= N and p^2 <= N
    def is_prime(n):
        return n >= 2 and all(n % q for q in range(2, int(n ** 0.5) + 1))
    p1 = max(q for q in range(N, N - 200, -1) if is_prime(q))
    p2 = max(q for q in range(int(N ** 0.5), int(N ** 0.5) - 200, -1) if is_prime(q))
    print("mu*(p) for p = %d: %.7f (limit -g^2 = %.7f) ; mu*(p^2), p = %d: %.7f (limit g^2 eps = %.7f)" % (p1, C[p1], -g * g, p2, C[p2 * p2], g * g * eps))
    print("lambda*(p), p = %d: %.7f (limit -g = %.7f) ; lambda*(p^2), p = %d: %.7f (limit g^2 = %.7f) ; phi*(p)/p = %.7f (limit g)" % (
        p1, LAM[p1], -g, p2, LAM[p2 * p2], g * g, PHS[p1] / p1))
    # ---- checks: inversion identity sum_{d|n} w_d c_{n/d} = delta_{n1}
    ok = True
    for nn in [k for k in [2, 6, 12, 30, 60, 210, 2310, 30030, 720720] if k <= N]:
        dv = [d for d in range(1, nn + 1) if nn % d == 0]
        s = sum(W[d] * C[nn // d] for d in dv)
        s2 = sum(C[d] * W[nn // d] for d in dv)
        print("n=%d  (W*c)_n = %.3e   (c*W)_n = %.3e" % (nn, s, s2))
        ok &= abs(s) < 1e-12 and abs(s2) < 1e-12
    print("convolution check:", "PASS" if ok else "FAIL")
    print("c_2=%.12f c_3=%.12f lam_2*lam_3=%.10f" % (C[2], C[3], LAM[2] * LAM[3]))
    print("classical checks: sum_{d|30} mu(d)=%d ; lambda(30)=%d (mu(30)=%d) ; phi(30)=%d" % (
        sum(MU[d] for d in range(1, 31) if 30 % d == 0), LA[30], MU[30], PHI[30]))
    # brute-force cross-check of the classical tables on a sample (values for n > sqrt(N) are the critical ones)
    chk = [n for n in range(1, 1001)] + [n for n in range(N - 500, N + 1) if n >= 2]
    bad = sum(1 for n in chk if (int(MU[n]), int(LA[n]), int(PHI[n])) != classical_bruteforce(n))
    print("classical tables vs trial division on %d sampled n (incl. n > sqrt(N)): %s" % (len(chk), "PASS" if bad == 0 else "FAIL (%d)" % bad))
    print("M(10^k) = %s" % [int(MU[1:10 ** k + 1].sum()) for k in range(1, 8) if 10 ** k <= N])


if __name__ == "__main__":
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    N = int(args[0]) if args else 10**7
    save = "--save" in sys.argv
    t0 = time.time()
    a = coefficients(N)
    print("tables done  %.1fs" % (time.time() - t0))
    report(a, N)
    if save:
        os.makedirs(DATA, exist_ok=True)
        np.savez_compressed(savepath(N), **a)
        print("saved %s" % savepath(N))
    print("total %.1fs" % (time.time() - t0))
# end
