"""Interval-arithmetic check of the lower bound
    underline D(x) > 0  for  x = 2k + 1/6 >= 161409   (k >= 80705)
of Remark rem:conjC (Chapter 2): zeta*_Gamma* has at least three zeros in every odd gap
(-2k-1, -2k), k >= 80705.

With Z(x) = zeta*_Gamma*(-x) = B(x) F(x), D(x) = Z'(x)/B(x) and H(x) = log(x/(2 pi)) - pi sqrt 3,
the proof of the remark gives
    (-1)^k D(2k+1/6) >= underline D(x) := ((1 - pi/(6x))/sqrt2 - R_hi(x)) H(x)
                                    - (3 pi/2 + pi^2/(4x))/sqrt2 - R_{1,hi}(x),
where R_hi and R_{1,hi} are the bounds of Lemma lem:remainder, written with the certified
constants A_2 <= 0.0479, A_{2,log} <= 0.0725, C_log <= 0.968 and with
    g(x) = 4 pi sqrt(x+1) / ((x+1/2)(x-1/2)),   b(x) = g(x) A_2,   nu = x + 3/2,
    R_hi = b + sqrt(x+1) z,                   z  = 2^{-nu} (1 + 2/(nu-1)),
    R_{1,hi} = b (3 pi/2 + 1/(2x+1) + 1/(x+1/2) + 1/(x-1/2)) + g A_{2,log}
             + sqrt(x+1) ((3 pi/2 + 1/(2x+1) + C_log/pi) z + z'),   z' = dz/dx.
Everything is an interval (mpmath interval arithmetic, outward rounding).
Usage:  python ch2_conjC_Dbound.py
"""
import sys
from mpmath import mp, iv, mpf, mpi

sys.stdout.reconfigure(encoding="utf-8")
iv.dps = 40
PI = iv.pi
LOG2 = iv.log(mpi(2))


def bounds(x, A2, A2log, Clog):
    g = 4 * PI * iv.sqrt(x + 1) / ((x + mpi(1) / 2) * (x - mpi(1) / 2))
    b = g * A2
    nu = x + mpi(3) / 2
    q = 1 / (nu - 1)
    z = mpi(2) ** (-nu) * (1 + 2 * q)
    zd = mpi(2) ** (-nu) * (LOG2 + 2 * (LOG2 * q + q * q))
    Rhi = b + iv.sqrt(x + 1) * z
    c = 3 * PI / 2 + 1 / (2 * x + 1)
    R1 = b * (c + 1 / (x + mpi(1) / 2) + 1 / (x - mpi(1) / 2)) + g * A2log \
        + iv.sqrt(x + 1) * ((c + Clog / PI) * z + zd)
    H = iv.log(x / (2 * PI)) - PI * iv.sqrt(3)
    first = (1 - PI / (6 * x)) / iv.sqrt(2) - Rhi
    middle = (3 * PI / 2 + PI ** 2 / (4 * x)) / iv.sqrt(2)
    return first * H - middle - R1, H, Rhi, R1, first * H, middle


if __name__ == "__main__":
    # upper bounds of the three constants (Lemma lem:remainder, certified interval enclosures)
    A2, A2log, Clog = mpi("0.0479"), mpi("0.0725"), mpi("0.968")
    x = mpi(161409)
    D, H, Rhi, R1, T1, T2 = bounds(x, A2, A2log, Clog)
    print("underline D(161409) in [%s, %s]" % (mp.nstr(mpf(D.a), 12), mp.nstr(mpf(D.b), 12)))
    print("H = %s, R_hi = %s, R_1,hi = %s" % (mp.nstr(mpf(H.a), 12), mp.nstr(mpf(Rhi.b), 8), mp.nstr(mpf(R1.b), 8)))
    print("first two terms: %s, %s" % (mp.nstr(mpf(T1.a), 12), mp.nstr(mpf(T2.b), 12)))
    Dm, _, _, _, _, _ = bounds(mpi(161408), A2, A2log, Clog)
    print("underline D(161408) in [%s, %s]" % (mp.nstr(mpf(Dm.a), 8), mp.nstr(mpf(Dm.b), 8)))
    print("threshold at x = 161409 (k = 80705):", D.a > 0 and Dm.b <= 0)
    # consistency with the text: 1.371e-6, H = 4.71242, R_hi = 9.28e-9, R_1,hi = 5.78e-8
    near = lambda v, t, tol: abs(v - mpf(t)) < mpf(tol)
    print("endpoints as in the text:", (near(mpf(D.a), "1.371e-6", "5e-10") or near(mpf(D.b), "1.371e-6", "5e-10"))
          and near(mpf(H.a), "4.71242", "5e-6") and near(mpf(Rhi.b), "9.28e-9", "5e-12") and near(mpf(R1.b), "5.78e-8", "5e-11"))
# end
