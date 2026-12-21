"""Summatory functions of the star functions of Section 2.8 on x <= N (Remark rem:muphi-numerics):

    M*(x) = sum_{n<=x} mu*(n),   L*(x) = sum_{n<=x} lambda*(n),   Phi*(x) = sum_{n<=x} phi*(n),
    and the classical M(x), L(x), Phi(x);  growth ratios;  main terms
    L*(x) ~ c_L sqrt(x) with c_L = 1/zst(1/2) = -3/(2 sqrt(2 pi))  (Theorem thm:muphi-omega),
    Phi*(x) ~ x^2/(2 zst(2))  (Corollary cor:muphi-phi);  identities of Proposition prop:muphi-series(iii)
    Phi*(x) = sum_{d<=x} d w(d) M*(x/d),  L*(x) = sum_{d^2<=x} w(d) M*(x/d^2)  are checked at a few x.

Quoted in the monograph (N = 10^7):  M*(10^7) = 2254.66... (text: 2254.63, from a less accurate float64 evaluation of w(n)),
M(10^7) = 1037 (text: 663688, from a sieve that processed only primes <= sqrt(N)), M*(x)/sqrt(x) = -0.39, -0.30, 0.38, 0.71
at x = 10^4..10^7, max_{x<=X}|M*(x)| = 4.40, 15.85, 67.92, 244.1, 717.8, 2520 for X = 10^2..10^7 (decade factors
2.9..4.3);  L*(10^7) = 885.9..., L*(x)/sqrt(x) = -0.063, -0.29, -1.03, -1.05, -0.37, 0.28 at x = 10^2..10^7, mean of
L*(x)/sqrt(x) over [10^6, 10^7] = -0.625 (main term c_L = -0.598);  Phi*(10^7) = 3.22454072e13 against
x^2/(2 zst(2)) = 3.22454058e13, i.e. (Phi* - main)/x^2 = 1.2e-8 (text: 1.4e-8; classical analogue for Phi at 10^7:
1.3e-8, text: 1.1e-5).

Usage:  python ch2_star_summatory.py [N]      (default N = 10^7; the coefficient table star_data/star_coeff_N.npz is
used if present, otherwise computed in memory by ch2_star_coeff.py: about 1-2 minutes for N = 10^7).
"""
import sys, os, math, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import ch2_star_coeff as sc


def main(N):
    a = sc.load_or_compute(N)
    C, LAM, PHS, MU, LA, PHI = a["C"], a["LAM"], a["PHS"], a["MU"].astype(np.float64), a["LA"].astype(np.float64), a["PHI"].astype(np.float64)
    W = a["W"]
    Mst = np.concatenate(([0.0], np.cumsum(C[1:])))
    Lst = np.concatenate(([0.0], np.cumsum(LAM[1:])))
    Fst = np.concatenate(([0.0], np.cumsum(PHS[1:])))
    Mc = np.concatenate(([0.0], np.cumsum(MU[1:])))
    Lc = np.concatenate(([0.0], np.cumsum(LA[1:])))
    Fc = np.concatenate(([0.0], np.cumsum(PHI[1:])))
    K = int(round(math.log10(N)))
    # identities  Phi*(x) = sum_{d<=x} d w(d) M*(x/d),  L*(x) = sum_{d^2<=x} w(d) M*(x/d^2)  (check at a few x)
    for xx in sorted(set(min(xx, N) for xx in (1000, 9999, 123456))):
        d = np.arange(1, xx + 1)
        print("x=%d  Phi*: %.6f vs %.6f ;  L*: %.6f vs %.6f" % (
            xx, Fst[xx], np.sum(d * W[1:xx + 1] * Mst[xx // d]), Lst[xx], np.sum(W[1:int(xx ** 0.5) + 1] * Mst[xx // (np.arange(1, int(xx ** 0.5) + 1) ** 2)])))
    zst2 = 1.55060849037725434485   # zst(2), see ch2_star_poles.py
    cL = -3 / (2 * math.sqrt(2 * math.pi))
    print("\n%-9s %-22s %-22s | %-10s %-10s %-10s %-10s | %-10s %-10s" % ("x", "M*(x)", "M(x)", "M*/x^.5", "M*/x^.75", "M*/x^.9", "M*/x", "M/x^.5", "M/x"))
    for k in range(2, K + 1):
        xx = 10 ** k
        print("%-9d %-22.6f %-22.6f | %-10.5f %-10.5f %-10.5f %-10.6f | %-10.5f %-10.6f" % (
            xx, Mst[xx], Mc[xx], Mst[xx] / xx ** .5, Mst[xx] / xx ** .75, Mst[xx] / xx ** .9, Mst[xx] / xx, Mc[xx] / xx ** .5, Mc[xx] / xx))
    print("\nmax_{x<=X}|M*|, |M| and the ratios")
    mm = []
    for k in range(2, K + 1):
        xx = 10 ** k
        m1 = np.abs(Mst[1:xx + 1]).max(); m2 = np.abs(Mc[1:xx + 1]).max(); mm.append(m1)
        print("X=%-9d max|M*|=%-12.4f max|M|=%-10.4f | max|M*|/X^.5=%-8.4f /X^.75=%-8.4f /X^.9=%-8.4f /X=%-9.6f | max|M|/X^.5=%-8.4f" % (
            xx, m1, m2, m1 / xx ** .5, m1 / xx ** .75, m1 / xx ** .9, m1 / xx, m2 / xx ** .5))
    print("\nL*: %-9s %-20s %-20s %-10s %-10s %-10s %-10s" % ("x", "L*(x)", "L(x)", "L*/x^.5", "L*/x^.75", "L*/x^.9", "L*/x"))
    for k in range(2, K + 1):
        xx = 10 ** k
        print("%-9d %-20.6f %-20.6f %-10.5f %-10.5f %-10.5f %-10.6f" % (
            xx, Lst[xx], Lc[xx], Lst[xx] / xx ** .5, Lst[xx] / xx ** .75, Lst[xx] / xx ** .9, Lst[xx] / xx))
    print("max|L*|, |L|:")
    for k in range(2, K + 1):
        xx = 10 ** k
        m1 = np.abs(Lst[1:xx + 1]).max(); m2 = np.abs(Lc[1:xx + 1]).max()
        print("X=%-9d max|L*|=%-12.4f max|L|=%-10.4f | max|L*|/X^.5=%-8.4f /X^.75=%-8.4f /X^.9=%-8.4f | max|L|/X^.5=%-8.4f" % (
            xx, m1, m2, m1 / xx ** .5, m1 / xx ** .75, m1 / xx ** .9, m2 / xx ** .5))
    print("\nPhi*:  main term x^2/(2 zst(2)), zst(2)=%.15f ; classical x^2/(2 zeta(2)) = 3x^2/pi^2" % zst2)
    for k in range(2, K + 1):
        xx = 10 ** k
        main = xx ** 2 / (2 * zst2); mainc = 3 * xx ** 2 / math.pi ** 2
        print("x=%-9d Phi*=%.8e  main=%.8e  (Phi*-main)/x^2=%+.6e  /x^1.5=%+.5f ; Phi=%.6e main=%.6e (Phi-main)/x^2=%+.3e /x^1.5=%+.5f" % (
            xx, Fst[xx], main, (Fst[xx] - main) / xx ** 2, (Fst[xx] - main) / xx ** 1.5, Fc[xx], mainc, (Fc[xx] - mainc) / xx ** 2, (Fc[xx] - mainc) / xx ** 1.5))
    print("\nL* main term -3/(2 sqrt(2pi)) sqrt(x), c_L = %.6f" % cL)
    for k in range(3, K + 1):
        xx = 10 ** k
        print("x=%-9d L*/sqrt(x)=%+.5f   L/sqrt(x)=%+.5f" % (xx, Lst[xx] / xx ** .5, Lc[xx] / xx ** .5))
    # local averages of L*/sqrt(x) and M*/sqrt(x) over the last decade
    xs = np.arange(10 ** (K - 1), 10 ** K + 1)
    print("mean over [1e%d,1e%d]: M*/sqrt(x)=%+.5f  L*/sqrt(x)=%+.5f ; M/sqrt(x)=%+.5f L/sqrt(x)=%+.5f" % (
        K - 1, K, np.mean(Mst[xs] / xs ** .5), np.mean(Lst[xs] / xs ** .5), np.mean(Mc[xs] / xs ** .5), np.mean(Lc[xs] / xs ** .5)))
    # per-decade growth factors of max|M*| and max|L*|
    print("max|M*| per decade:", ["%.2f" % v for v in mm], " factors:", ["%.3f" % (mm[i + 1] / mm[i]) for i in range(len(mm) - 1)])
    ml = [np.abs(Lst[1:10 ** k + 1]).max() for k in range(2, K + 1)]
    print("max|L*| per decade:", ["%.2f" % v for v in ml], " factors:", ["%.3f" % (ml[i + 1] / ml[i]) for i in range(len(ml) - 1)])
    # rms-type: sqrt(mean of (M*/sqrt x)^2) per decade, estimates of 'exponent' between .5 and 1
    for k in range(4, K + 1):
        xs = np.arange(10 ** (k - 1) // 2, 10 ** k + 1)
        r = math.sqrt(np.mean((Mst[xs] / xs ** .5) ** 2)); s = math.sqrt(np.mean((Mst[xs] / xs) ** 2))
        print("rms M*/sqrt(x) on [0.5e%d,1e%d] = %.4f ; rms M*/x = %.6f" % (k, k, r, s))
    # ---- summary of the numbers quoted in Remark rem:muphi-numerics
    xx = 10 ** K
    xs = np.arange(10 ** (K - 1), 10 ** K + 1)
    print("\n=== summary at x = 10^%d (Remark rem:muphi-numerics quotes 10^7) ===" % K)
    print("M*(x) = %.2f   M(x) = %d" % (Mst[xx], int(Mc[xx])))
    print("M*(x)/sqrt(x) at x = 10^2..10^%d: %s" % (K, ", ".join("%.2f" % (Mst[10 ** k] / 10 ** (0.5 * k)) for k in range(2, K + 1))))
    print("max_{x<=X}|M*(x)|, X = 10^2..10^%d: %s ; decade factors: %s" % (
        K, ", ".join("%.4g" % v for v in mm), ", ".join("%.3f" % (mm[i + 1] / mm[i]) for i in range(len(mm) - 1))))
    print("L*(x) = %.1f   L*(x)/sqrt(x) at x = 10^2..10^%d: %s ; mean over [10^%d, 10^%d]: %.5f  (c_L = %.5f)" % (
        Lst[xx], K, ", ".join("%.3f" % (Lst[10 ** k] / 10 ** (0.5 * k)) for k in range(2, K + 1)), K - 1, K, np.mean(Lst[xs] / xs ** .5), cL))
    xs = np.arange(10 ** (K - 1), 10 ** K + 1)
    print("Phi*(x) = %.8e  main = %.8e  (Phi*-main)/x^2 = %.4e ;  Phi(x) = %.8e, 3x^2/pi^2 = %.8e,  (Phi - 3x^2/pi^2)/x^2 = %.4e" % (
        Fst[xx], main, (Fst[xx] - main) / xx ** 2, Fc[xx], mainc, (Fc[xx] - mainc) / xx ** 2))


if __name__ == "__main__":
    t0 = time.time()
    N = int(sys.argv[1]) if len(sys.argv) > 1 else 10 ** 7
    main(N)
    print("total %.1fs" % (time.time() - t0))
# end
