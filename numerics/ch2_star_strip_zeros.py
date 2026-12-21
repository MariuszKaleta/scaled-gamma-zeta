"""Zero search for zst(s) = zeta(s) + R(s) in the strip 0 < Re s <= sigma_0 - 1 = 0.03262... (Observation obs:muphi-H,
hypothesis (H) of Corollary cor:muphi-phi), Chapter 2, Section 2.8.

Vertical lines sigma in {0.005, 0.01, 0.02, 0.0325}, 0 <= t <= 300 (zst(s-bar) = conj zst(s): real coefficients),
step 0.05 everywhere, step 0.005 for t <= 20 (9667 points per line); real segment sigma in (0, 0.0326], step 0.0005.
zst is evaluated as zeta(s) + R(s) with R(s) by the ONE-STEP split of ch2_zst_common (N = 10^5; rigorous tail bound
N^{-sigma-1}/(96(sigma+1)) < 1e-7, see ch2_zst_common.py) and zeta(s) by mp.zeta at 30 digits (cross-checked against
chi(s) zeta(1-s)); R is cross-checked against the J = 6 ladder and an independent J = 8 ladder with mp.nsum.
Per-line certificate (up to the tail bound and float64 roundoff of the e_1-sum): |zst(s)| >= | |zeta(s)| - |R(s)| | pointwise.

Quoted in the monograph: on the four lines the minimum of |zst(sigma+it)| is 0.3333, 0.3349, 0.3380, 0.3419 (fine
t-scan of ch2_star_strip_refine.py), the certificate ||zeta|-|R|| has positive minimum 5.7e-3, 1.7e-3, 7.5e-3,
7.8e-3 near t = 0.16 where |zeta| and |R| are both close to 0.5, and Re zst, Im zst never change sign in the same grid
interval; zst < 0 on the real segment.

Usage:  python ch2_star_strip_zeros.py [TMAX] [sigma1 sigma2 ...]     (defaults: TMAX = 300, the four lines above;
about 3-4 minutes per line).  A reduced run, e.g.  python ch2_star_strip_zeros.py 30 0.005 0.0325, takes a few minutes.
"""
import sys, os, math, time
import numpy as np
import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import ch2_zst_common as zc

mp.mp.dps = 30
mpf = mp.mpf
mpc = mp.mpc
lines = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); lines.append(s)

# ---------- exact d_j, J = 8 ladder (own reference evaluator) ----------
DJ = zc.inverse_stirling_coeffs(8)
D8 = [mpf(d.numerator) / mpf(d.denominator) for d in DJ]
def wmp(n):
    n = mpf(n); return mp.sqrt(2 * mp.pi) * n ** (n - mpf('0.5')) * mp.e ** (-n) / mp.gamma(n)
def zst_ladder8(s):
    s = mpc(s); J = 8
    return sum(D8[j] * mp.zeta(s + j) for j in range(J + 1)) + mp.nsum(lambda k: k ** (-s) * (wmp(k) - sum(D8[j] * k ** (-j) for j in range(J + 1))), [1, mp.inf], tol=mpf('1e-28'))

def zst_line(sigma, ts, chunk=64):
    Z = np.empty(len(ts), complex); Rv = np.empty(len(ts), complex)
    for i in range(0, len(ts), chunk):
        tt = ts[i:i + chunk]
        Rv[i:i + chunk] = zc.R_one_step_vec(sigma, tt)
        Z[i:i + chunk] = [complex(mp.zeta(mpc(sigma) + 1j * float(t))) for t in tt]
    return Z, Rv, Z + Rv

t0 = time.time()
P("=== cross-checks ===")
for s in (mpc('0.02', '14.134725'), mpc('0.0325', '100'), mpc('0.005', '0.5'), mpc('0.0326', '0')):
    z1 = mp.zeta(s); z2 = zc.chi(s) * mp.zeta(1 - s)
    r1 = zc.R_one_step(s); r2 = zc.R_ladder(s); r3 = zst_ladder8(s) - z1
    P("s=%s: zeta=%s  chi*zeta(1-s)=%s  |diff|=%.1e" % (s, mp.nstr(z1, 20), mp.nstr(z2, 20), abs(z1 - z2)))
    P("     R_one_step=%s  R_ladder(J=6,N=1e3)=%s  R(J=8 nsum ladder)=%s" % (mp.nstr(r1, 20), mp.nstr(r2, 20), mp.nstr(r3, 20)))
    P("     |R_one_step - R_ladder| = %.1e  |R_ladder - R(J=8)| = %.1e  rigorous tail bound of the one-step split = %.1e" % (
        abs(r1 - r2), abs(r2 - r3), zc.R_one_tail_bound(s)))
    zs = z1 + r1
    P("     zst = %s   (|zst| = %.6e)" % (mp.nstr(zs, 20), abs(zs)))
# known real zero of zst  (x1 = 0.223335099793383)
x1 = mpf('0.223335099793383')
P("zst(-x1) via one-step: %s ; via J=8 nsum ladder: %s" % (mp.nstr(mp.zeta(-x1) + zc.R_one_step(-x1), 8), mp.nstr(zst_ladder8(-x1), 8)))
P("cross-checks %.1f s" % (time.time() - t0))

# ---------- real segment ----------
P("\n=== real segment sigma in (0, 0.0326], zst(sigma) = zeta(sigma) + R(sigma) ===")
sig_re = np.arange(0.0005, 0.0326001, 0.0005)
vals = np.array([complex(zc.zst(mpc(float(s)))).real for s in sig_re])
P("all negative: %s ; zst(0.0326)=%.6f  zst(0.03)=%.6f  zst(0.02)=%.6f  zst(0.01)=%.6f  zst(0.005)=%.6f  zst(0.0005)=%.3f" % (
    bool(np.all(vals < 0)), vals[-1], vals[np.argmin(abs(sig_re - 0.03))], vals[np.argmin(abs(sig_re - 0.02))], vals[np.argmin(abs(sig_re - 0.01))], vals[np.argmin(abs(sig_re - 0.005))], vals[0]))
P("min |zst| on the real segment = %.6f at sigma = %.4f ; sign changes: %d" % (np.abs(vals).min(), sig_re[np.argmin(np.abs(vals))], int(np.sum(np.diff(np.sign(vals)) != 0))))
P("(zst(sigma) ~ d_1/sigma = -1/(12 sigma) as sigma -> 0+; proof that zst<0 on (0,1): zeta(sigma)<0 and R(sigma)=sum(w_n-1)n^{-sigma}<0)")
z05, z09, z15 = (complex(zc.zst(mpc(v))).real for v in ('0.5', '0.9', '1.5'))
P("further: zst(0.5)=%.6f (should be -2/3 sqrt(2pi) = %.6f) ; zst(0.9)=%.6f ; zst(1.5)=%.6f" % (
    z05, -2.0 / 3.0 * float(mp.sqrt(2 * mp.pi)), z09, z15))

# ---------- vertical lines ----------
P("\n=== vertical lines ===")
allmin = (1e9, None)
args = [float(v) for v in sys.argv[1:]]
TMAX = args[0] if args else 300.0
SIGMAS = args[1:] or [0.005, 0.01, 0.02, 0.0325]
eps = np.finfo(float).eps
for sigma in SIGMAS:
    t1 = time.time()
    ts = np.unique(np.concatenate([np.arange(0, TMAX + 0.0001, 0.05), np.arange(0, 20.0001, 0.005)]))
    Z, Rv, F = zst_line(sigma, ts)
    aF, aZ, aR = np.abs(F), np.abs(Z), np.abs(Rv)
    cert = np.abs(aZ - aR)                       # pointwise lower bound for |zst|
    i = int(np.argmin(aF)); j = int(np.argmin(cert))
    # local minima of |zst|
    loc = np.where((aF[1:-1] < aF[:-2]) & (aF[1:-1] <= aF[2:]))[0] + 1
    loc = loc[np.argsort(aF[loc])][:6]
    sR = np.sign(F.real); sI = np.sign(F.imag)
    chR = np.where(np.diff(sR) != 0)[0]; chI = np.where(np.diff(sI) != 0)[0]
    # candidate zeros: Re and Im change sign in the same grid interval
    both = [k for k in chR if k in set(chI)]
    P("line sigma=%.4f: %d grid points, %.0f s" % (sigma, len(ts), time.time() - t1))
    P("   min|zst| = %.6e at t = %.3f ;  median|zst| = %.4f ; max|zst| = %.4f at t=%.2f" % (aF[i], ts[i], np.median(aF), aF.max(), ts[int(np.argmax(aF))]))
    P("   smallest local minima of |zst|: " + ", ".join("%.4e (t=%.2f)" % (aF[k], ts[k]) for k in loc))
    P("   certificate  min_t ||zeta|-|R||| = %.6e at t = %.3f  (|zeta|=%.4f, |R|=%.4f there)  -> line %s" % (
        cert[j], ts[j], aZ[j], aR[j], "ZERO-FREE" if cert[j] > 1e-9 else "NOT certified"))
    P("   sign changes: Re zst %d, Im zst %d, same-interval (Re&Im): %d %s" % (len(chR), len(chI), len(both), [round(float(ts[k]), 3) for k in both[:10]]))
    P("   min Re|zst| = %.4e at t=%.3f ; min Im|zst| = %.4e at t=%.3f" % (np.abs(F.real).min(), ts[np.argmin(np.abs(F.real))], np.abs(F.imag).min(), ts[np.argmin(np.abs(F.imag))]))
    P("   range of |zeta|: [%.4f, %.4f] ; range of |R|: [%.4f, %.4f] ; fraction of t with |R|>|zeta|: %.3f" % (
        aZ.min(), aZ.max(), aR.min(), aR.max(), np.mean(aR > aZ)))
    # roundoff of the e_1-sum: sum |e_1(n)| n^{-sigma} ~ 0.008 (terms >= 1e5 in count); estimates
    S1 = np.abs(zc.E1 * np.exp(-sigma * zc.LOGN1)).sum()
    P("   tail bound of the one-step split: %.2e ; float64 rounding of the e_1-sum (sum|e_1| n^-sigma = %.5f): worst case n*eps*sum = %.1e, pairwise-summation estimate log2(n)*eps*sum = %.1e" % (
        zc.R_one_tail_bound(sigma), S1, zc.N_ONE * eps * S1, math.log2(zc.N_ONE) * eps * S1))
    for k in (0, 1, 2, 5, 10, 20, 50, 100, 200, 299):
        kk = int(np.argmin(np.abs(ts - k)))
        P("      t=%7.3f  zst=%.6f%+.6fi  |zst|=%.5f" % (ts[kk], F[kk].real, F[kk].imag, aF[kk]))
    if aF[i] < allmin[0]:
        allmin = (aF[i], (sigma, ts[i]))
P("\nGLOBAL: min |zst| over the %d line(s) tested = %.6e at s = %s" % (len(SIGMAS), allmin[0], allmin[1]))
P("total %.0f s" % (time.time() - t0))
# end
