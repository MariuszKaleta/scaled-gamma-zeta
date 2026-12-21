"""Abscissa of absolute convergence of  sum mu*(n) n^{-s} = 1/zst(s)  and  sum lambda*(n) n^{-s} = zst(2s)/zst(s)
(Proposition prop:muphi-series(i), Remark rem:muphi-numerics).

Partial sums S_sigma(N) = sum_{n<=N} |a_n| n^{-sigma}, per-decade increments Delta_k = S(10^k) - S(10^{k-1}),
ratios Delta_k/Delta_{k-1} and the heuristic exponent estimate sigma_a ~ sigma + log10(ratio) (valid if
sum_{n<=x}|a_n| ~ c x^{sigma_a} without log factors).  Extra rows at sigma = 1, 1.03 for discrimination.

Quoted in the monograph (N = 10^7, k = 7):  Delta_7/Delta_6 = 0.962, 0.857, 0.681, 0.341, 0.108 (mu*) and
0.961, 0.856, 0.680, 0.341, 0.108 (lambda*) for sigma = 1.05, 1.1, 1.2, 1.5, 2, against 10^{sigma_0 - sigma}
= 0.961, 0.856, 0.680, 0.341, 0.108 and 10^{1-sigma} = 0.891, 0.794, 0.631, 0.316, 0.100; at sigma = 1 the
increments grow by 7.5-8 % per decade; the exponent sigma + log10(Delta_7/Delta_6) is 1.0331 (mu*) and 1.0326 (lambda*).

Usage:  python ch2_star_abscissae.py [N]      (default N = 10^7; the coefficient table star_data/star_coeff_N.npz is
used if present, otherwise computed in memory by ch2_star_coeff.py: about 1-2 minutes for N = 10^7).
"""
import sys, os, math, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import ch2_star_coeff as sc

SIGMA0 = 1.032619478355876   # sigma_0 (Theorem thm:bohr-zeros / Remark rem:Theta-sharp)


def main(N):
    a = sc.load_or_compute(N)
    n = np.arange(len(a["C"]), dtype=np.float64)
    Ks = [10 ** k for k in range(2, int(round(math.log10(N))) + 1)]
    print("N = 10^%d ; columns N = 1e2..1e%d ; increments Delta_k for k = 3..%d ; ratios Delta_k/Delta_{k-1} for k = 4..%d" % (
        int(round(math.log10(N))), len(Ks) + 1, len(Ks) + 1, len(Ks) + 1))
    summary = {}
    for name in ("C", "LAM"):
        label = "mu*" if name == "C" else "lambda*"
        arr = np.abs(a[name][1:].astype(np.float64))
        print("\n--- %s ---" % label)
        summary[label] = {}
        for sigma in (1.0, 1.03, 1.05, 1.1, 1.2, 1.5, 2.0):
            cs = np.cumsum(arr * n[1:] ** (-sigma))
            S = [cs[Nk - 1] for Nk in Ks]
            D = [S[i] - S[i - 1] for i in range(1, len(S))]
            rat = [D[i] / D[i - 1] for i in range(1, len(D))]
            est = [sigma + math.log10(r) for r in rat]
            summary[label][sigma] = (rat, est)
            print("sigma=%-5s S: " % sigma + "  ".join("%.6f" % v for v in S))
            print("        Delta: " + "  ".join("%.6f" % v for v in D) + "   ratios: " + "  ".join("%.4f" % r for r in rat))
            print("        implied sigma_a = sigma + log10(ratio): " + "  ".join("%.4f" % e for e in est) + "   (predicted: sigma_a=1 -> %.4f, sigma_a=sigma_0 -> %.4f)" % (
                10 ** (1 - sigma), 10 ** (SIGMA0 - sigma)))
        # finer blocks for the last three decades at sigma = 1.05 (noise check): increments over [m 10^5, (m+1) 10^5]
        if N >= 10 ** 7:
            cs = np.cumsum(arr * n[1:] ** (-1.05))
            blocks = [cs[min(Nk + 10 ** 5, 10 ** 7) - 1] - cs[Nk - 1] for Nk in range(5 * 10 ** 5, 10 ** 7, 10 ** 5)]
            print("sigma=1.05 increments over consecutive 10^5-blocks from 5e5: " + " ".join("%.4f" % b for b in blocks[::3]))
        # contributions of the largest coefficients: share of the last decade increment coming from the 20 largest |a_n| in (N/10, N]
        sel = np.arange(N // 10 + 1, N + 1)
        contrib = arr[sel - 1] * n[sel] ** (-1.05)
        top = np.argsort(contrib)[::-1][:10]
        print("sigma=1.05: last-decade increment %.6f, share of its 10 largest terms %.3f ; top terms (n, |a_n|, contribution): %s" % (
            contrib.sum(), contrib[top].sum() / contrib.sum(), ", ".join("(%d, %.3f, %.2e)" % (sel[k], arr[sel[k] - 1], contrib[k]) for k in top[:5])))
        print("count |a_n| > 1: %d ; max |a_n| = %.3f at n = %d" % (int((arr > 1).sum()), arr.max(), int(n[1 + int(np.argmax(arr))])))
    # ---- summary of the numbers quoted in Remark rem:muphi-numerics (last decade, k = log10(N))
    k = int(round(math.log10(N)))
    print("\n=== summary for k = %d (Remark rem:muphi-numerics quotes k = 7) ===" % k)
    sigs = (1.05, 1.1, 1.2, 1.5, 2.0)
    for label in ("mu*", "lambda*"):
        row = [summary[label][s] for s in sigs]
        print("%-8s Delta_%d/Delta_%d at sigma = 1.05, 1.1, 1.2, 1.5, 2: %s ; implied sigma_a: %s" % (
            label, k, k - 1, ", ".join("%.3f" % rat[-1] for rat, _ in row), ", ".join("%.4f" % est[-1] for _, est in row)))
        allk = [e for s in sigs for e in summary[label][s][1]]
        print("         implied sigma_a over all decades k and these sigma: min %.4f, max %.4f (last decade %.4f)" % (min(allk), max(allk), summary[label][2.0][1][-1]))
    print("predicted 10^(sigma_0-sigma) = %s ; 10^(1-sigma) = %s" % (
        ", ".join("%.3f" % 10 ** (SIGMA0 - s) for s in sigs), ", ".join("%.3f" % 10 ** (1 - s) for s in sigs)))
    for label in ("mu*", "lambda*"):
        r1 = summary[label][1.0][0]
        print("%-8s at sigma = 1: increment ratios per decade %s (growth %.1f-%.1f %% per decade)" % (
            label, ", ".join("%.4f" % r for r in r1), 100 * (min(r1) - 1), 100 * (max(r1) - 1)))


if __name__ == "__main__":
    t0 = time.time()
    N = int(sys.argv[1]) if len(sys.argv) > 1 else 10 ** 7
    main(N)
    print("total %.1fs" % (time.time() - t0))
# end
