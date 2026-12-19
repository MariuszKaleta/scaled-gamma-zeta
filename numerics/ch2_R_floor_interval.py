"""Interval-arithmetic evaluation of the partial sum
    S_N = sum_{n<=N} n^{-1/2} (1/Gamma*(n) - 1 + 1/(12 n)),   N = 10^6,
of Proposition prop:R-floor (enclosure eq:E1-enclosure), Chapter 2.

Each factor 1/Gamma*(n) = exp(1/2 log(2 pi n) + n log n - n - log Gamma(n+1)) is an interval.
For n <= N0 the value log Gamma(n+1) = log(n!) is the interval logarithm of an exact integer.
For n > N0, log Gamma(n+1) is evaluated through the Stirling series with K = 6 Bernoulli
terms; the remainder is bounded by the first omitted term |B_14| / (14 * 13 * z^13)
(the series is alternating with decreasing terms for z = n+1 >= 2).  All rounding is
outward (mpmath interval arithmetic).  Usage:  python ch2_R_floor_interval.py [N]
"""
import sys, time, math
from fractions import Fraction
from mpmath import mp, iv, mpf, mpi

sys.stdout.reconfigure(encoding="utf-8")
iv.dps = 50
N0 = 50   # exact factorials up to here
K = 6     # Bernoulli terms of the Stirling series
B2k = [Fraction(1, 6), Fraction(-1, 30), Fraction(1, 42), Fraction(-1, 30), Fraction(5, 66), Fraction(-691, 2730)]
B14 = Fraction(7, 6)
coef = [B2k[k - 1] / (2 * k * (2 * k - 1)) for k in range(1, K + 1)]  # B_{2k}/(2k(2k-1))
om = abs(B14) / ((2 * K + 2) * (2 * K + 1))                          # |B_14|/(14*13)
LOG2PI = None


def fr(q):
    return mpi(q.numerator) / q.denominator


def log_gamma_stirling(z):
    """log Gamma(z), z >= N0+1 an interval: Stirling series with K terms and a rigorous remainder."""
    main = (z - mpi(1) / 2) * iv.log(z) - z + LOG2PI / 2
    y = 1 / (z * z)
    s = fr(coef[K - 1])
    for k in range(K - 2, -1, -1):
        s = fr(coef[k]) + y * s
    tail = fr(om) / (z ** (2 * K + 1))
    return main + s / z + mpi(-1, 1) * tail


def partial_sum(N):
    global LOG2PI
    LOG2PI = iv.log(2 * iv.pi)
    S = mpi(0)
    logn = iv.log(mpi(1))
    for n in range(1, N + 1):
        logn1 = iv.log(mpi(n + 1))            # reused as log n of the next term
        lg = iv.log(mpi(math.factorial(n))) if n <= N0 else log_gamma_stirling(mpi(n + 1))
        e = iv.log(2 * iv.pi * n) / 2 + n * logn - n - lg
        w = iv.exp(e)
        S += (w - 1 + 1 / (12 * mpi(n))) / iv.sqrt(n)
        logn = logn1
    return S


if __name__ == "__main__":
    N = int(sys.argv[1]) if len(sys.argv) > 1 else 10 ** 6
    t0 = time.time()
    S = partial_sum(N)
    dt = time.time() - t0
    mp.dps = iv.dps + 5   # endpoints must not be rounded to the default mp precision
    lo, hi = mpf(S.a), mpf(S.b)
    tail = mpf(N) ** mpf("-1.5") / 144
    print("N = %d, %d-digit interval arithmetic, %.1f s" % (N, iv.dps, dt))
    print("S_N in [%s, %s]" % (mp.nstr(lo, 25), mp.nstr(hi, 25)))
    print("width %s, tail bound N^(-3/2)/144 = %s" % (mp.nstr(hi - lo, 3), mp.nstr(tail, 4)))
    ok = lo >= mpf("0.006966938110") and hi + tail <= mpf("0.006966938118")
    print("eq:E1-enclosure (0.006966938110 <= S_N <= E_1(1/2) <= S_N + N^-3/2/144 <= 0.006966938118):", ok)
# end
