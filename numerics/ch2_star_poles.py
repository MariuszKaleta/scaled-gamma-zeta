"""Analytic structure of  L*(s) = zst(2s)/zst(s)  and  P*(s) = zst(s-1)/zst(s)  (the Dirichlet series of lambda* and
phi* of Proposition prop:muphi-series(i), Theorem thm:muphi-omega, Corollary cor:muphi-phi): principal parts /
removable values at s = 1/2, 1, 0, (1-j)/2, 1-j, verified by limits h -> 0 of  h F(s0 + h)  and  F(s0 + h).
zst is evaluated by the finite-J ladder with J = 8 and the remainder sum by mp.nsum (40 digits).

Quoted in the monograph:  zst(2) = 1.5506084903772543... and the residue of zst(s-1)/zst(s) at s = 2,
1/zst(2) = 0.644908115882...  (Prop. prop:muphi-series(i));  the residue of zst(2s)/zst(s) at s = 1/2,
1/(2 zst(1/2)) = -3/(4 sqrt(2 pi)) = -0.2992067..., and c_L = 1/zst(1/2) = -3/(2 sqrt(2 pi)) = -0.59841...
(Theorem thm:muphi-omega).  Also checks that L* has a zero at -x1/2 and P* a zero at -x1-1 (x1 = 0.2233... the
positive real zero of zst) and poles at the zero -x1 of zst.

Usage:  python ch2_star_poles.py     (about 1 minute).
"""
import time
from mpmath import mp, mpf, mpc, nsum, zeta, inf, sqrt, pi, e

mp.dps = 40
t0 = time.time()
d = [mpf(1), -mpf(1) / 12, mpf(1) / 288, mpf(139) / mpf(51840), -mpf(571) / mpf(2488320), -mpf(163879) / mpf(209018880),
     mpf(5246819) / mpf(75246796800), mpf(534703531) / mpf(902961561600), -mpf(4483131259) / mpf(86684309913600)]   # exact inverse-Stirling coefficients
c0 = -mpf('0.53989281565740442133')   # c_{zst,0}: constant term of zst at s = 0


def wmp(n):
    n = mpf(n); return sqrt(2 * pi) * n ** (n - mpf('0.5')) * e ** (-n) / mp.gamma(n)


def zst(s, J=8):
    s = mpc(s)
    return sum(d[j] * zeta(s + j) for j in range(J + 1)) + nsum(lambda k: k ** (-s) * (wmp(k) - sum(d[j] * k ** (-j) for j in range(J + 1))), [1, inf], tol=mpf('1e-36'))


def f(x, k=15):
    """format a (real-axis) value"""
    return mp.nstr(mp.re(x), k)


L = lambda s: zst(2 * s) / zst(s)
P = lambda s: zst(s - 1) / zst(s)
h = mpf('1e-7')
print("--- values ---")
print("zst(2) = %s ;  1/zst(2) = %s" % (f(zst(2), 16), f(1 / zst(2), 12)))
print("zst(1/2) = %s  (-2/3 sqrt(2 pi) = %s) ;  c_L = 1/zst(1/2) = %s  (-3/(2 sqrt(2pi)) = %s)" % (
    f(zst(mpf('0.5')), 12), f(-2 * sqrt(2 * pi) / 3, 12), f(1 / zst(mpf('0.5')), 12), f(-3 / (2 * sqrt(2 * pi)), 12)))
print("--- L*(s) = zst(2s)/zst(s) ---")
print("res_{1/2} L* : limit %s   formula 1/(2 zst(1/2)) = -3/(4 sqrt(2pi)) = %s" % (f(h * L(mpf('0.5') + h)), f(-3 / (4 * sqrt(2 * pi)))))
print("L*(1+h)/h -> zst(2): %s   zst(2) = %s" % (f(L(1 + h) / h), f(zst(2))))
print("L*(h) -> 1/2 : %s ; slope (L*(h)-1/2)/h = %.9f ; predicted slope c0/(2 d1) = -6 c0 = %.9f" % (
    f(L(h)), float(mp.re((L(h) - mpf('0.5')) / h)), float(c0 / (2 * d[1]))))
for k in range(0, 4):
    print("L*(-%d+h) -> %s   d_{2k+1}/(2 d_{k+1}) = %s" % (k, f(L(-k + h)), f(d[2 * k + 1] / (2 * d[k + 1]))))
for k in range(1, 4):
    s0 = mpf(1) / 2 - k
    print("res_{1/2-%d} L* : %s   d_{2k}/(2 zst(1/2-%d)) = %s ; zst(1/2-%d) = %s" % (
        k, f(h * L(s0 + h)), k, f(d[2 * k] / (2 * zst(s0))), k, f(zst(s0), 12)))
print("--- P*(s) = zst(s-1)/zst(s) ---")
print("res_2 P* : %s   1/zst(2) = %s" % (f(h * P(2 + h)), f(1 / zst(2))))
for j in range(0, 5):
    print("P*(%d+h) -> %s   d_{j+1}/d_j = %s" % (1 - j, f(P(1 - j + h)), f(d[j + 1] / d[j])))
print("--- singularities coming from zeros of zst (real zero -x1, x1 = 0.2233...) ---")
x1 = mpf('0.223335099793383')
print("zst(-x1) = %.3e" % float(mp.re(zst(-x1))))
print("L*(-x1/2) = %.6e   (ZERO of L*: numerator zst(2s) vanishes)" % float(mp.re(L(-x1 / 2))))
print("P*(-x1-1) = %.6e   (zero of P*: numerator zst(s-1) vanishes)" % float(mp.re(P(-x1 - 1))))
for hh in ('1e-4', '1e-5', '1e-6'):
    hh = mpf(hh)
    print("h*P*(-x1+h) = %.9f ; h*P*(-x1-h) = %.9f   (pole of P* at the zero of zst; residue = zst(-x1-1)/zst'(-x1))" % (float(mp.re(hh * P(-x1 + hh))), float(mp.re(hh * P(-x1 - hh)))))
for hh in ('1e-4', '1e-5'):
    hh = mpf(hh)
    print("h*L*(-x1+h) = %.9f ; h*L*(-x1-h) = %.9f   (pole of L* at the zero of zst)" % (float(mp.re(hh * L(-x1 + hh))), float(mp.re(hh * L(-x1 - hh)))))
print("total %.0f s" % (time.time() - t0))
# end
