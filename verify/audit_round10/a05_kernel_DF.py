# Audit of ch1_master.tex lines 951-1328 (thm:master-DF ... prop:k-alpha)
# Numerical checks only; no LaTeX is run.
import mpmath as mp
import numpy as np

mp.mp.dps = 30
pi = mp.pi
sq2pi = mp.sqrt(2*pi)


def gstar(s):
    s = mp.mpc(s)
    return mp.e**s * s**(mp.mpf(1)/2 - s) * mp.gamma(s) / sq2pi


def w(s):
    return 1/gstar(s)


def ell(x):
    t = mp.lambertw(mp.e**(x-1))
    return t/(1+t)


def ellp(x):
    l = ell(x)
    return l*(1-l)**2


# k(t) from eq:k-def (first form), r = e^v
def k(t):
    t = mp.mpf(t)
    def f(v):
        r = mp.e**v
        z = 1 + r + v - t - 1j*pi
        return mp.re(z**(-mp.mpf(1)/2)) * r/(1+r)**2
    # integrand peak near v ~ log(t - log t); weight e^v/(1+e^v)^2 ~ e^{-|v|}
    return mp.quad(f, [-80, 0, 10, 80])/(mp.sqrt(2)*pi)


# k(t) from eq:k-fourier
def kF(t):
    t = mp.mpf(t)
    def f(xi):
        return mp.re(mp.e**(-2*pi*xi)*gstar(-1j*xi)*mp.e**(1j*xi*t))
    return mp.quad(f, [0, 1, 5, 20, mp.inf])/pi


print("=== (A) eq:k-def vs eq:k-fourier, and eq:k-laplace ===")
for t in [0, 0.25, 1, 2, 5]:
    print(f"t={t}: k_def={k(t)}  k_F={kF(t)}")
for s in [1, 2, 3]:
    val = mp.quad(lambda t: mp.e**(-s*t)*k(t), [0, 1, 5, 20, mp.inf])
    print(f"s={s}: L[k](s)={val}  1-w(s)={1-w(s)}")
print("1-w(1) =", 1-w(1))

print("\n=== (B) contraction norm counterexample (line 1149/1158/1151) ===")
# K[e^{-.}](y) = (1-w(1)) e^{-y};  ||K e^{-.}||_{y0} = sup e^y (1-w(1)) e^{-y} = 1-w(1)
for y0 in [1, 2, 3, 5]:
    print(f"y0={y0}: ||K e^-.||_y0 = {1-w(1)}   claimed bound 1-w(y0) = {1-w(y0)}")
# ratio ||B-B_0||_{y0}/||B||_{y0} = weighted average of (1-w(n)) with weights n^{-1/2}e^{-n y0} e^{y0}
for y0 in [1, 2, 3, 5]:
    num = mp.mpf(0); den = mp.mpf(0)
    for n in range(1, 400):
        num += (1-w(n))*mp.power(n, -mp.mpf(1)/2)*mp.e**(-n*y0)
        den += mp.power(n, -mp.mpf(1)/2)*mp.e**(-n*y0)
    print(f"y0={y0}: ||B-B_0||_y0/||B||_y0 = {num/den}   claimed <= 1-w(y0) = {1-w(y0)}")

print("\n=== (C) Li_{1/2}(e^{-z}) across the cut (line 1050) ===")
for u in [0.5, 1, 2, 4]:
    zu = -u + 1j*mp.mpf('1e-25')
    zd = -u - 1j*mp.mpf('1e-25')
    Lu = mp.polylog(mp.mpf(1)/2, mp.e**(-zu))
    Ld = mp.polylog(mp.mpf(1)/2, mp.e**(-zd))
    jump = Lu - Ld
    print(f"u={u}: Li(upper)={mp.nstr(Lu, 12)}  Li(lower)={mp.nstr(Ld, 12)}")
    print(f"       jump(upper-lower)={mp.nstr(jump, 12)}   2i*sqrt(pi)*z^(-1/2) [upper z] = {mp.nstr(2j*mp.sqrt(pi)*zu**(-mp.mpf(1)/2), 12)}")
    print(f"       leading term upper: -i sqrt(pi) u^-1/2 = {mp.nstr(-1j*mp.sqrt(pi)/mp.sqrt(u), 12)};  lower: +i sqrt(pi) u^-1/2 = {mp.nstr(1j*mp.sqrt(pi)/mp.sqrt(u), 12)}")
    print(f"       real parts: Re Lu={mp.nstr(mp.re(Lu), 12)}  Re Ld={mp.nstr(mp.re(Ld), 12)}")
# direct evaluation of the DLMF 25.12.12 expansion at z = -u+i0
for u in [1, 4]:
    z = -u
    series = sum(mp.zeta(mp.mpf(1)/2 - kk)*(-z)**kk/mp.factorial(kk) for kk in range(0, 60))
    print(f"u={u}: power-series part = {mp.nstr(series, 12)}; sqrt(pi)*z^(-1/2) upper = {mp.nstr(mp.sqrt(pi)*(-u+1j*mp.mpf('1e-25'))**(-mp.mpf(1)/2), 12)}")

print("\n=== (D) rho_{W_-1}(z)+1 vs -1/z (line 1050/1055) ===")
for z in [10, 100, 1000]:
    tau = -1 - mp.lambertw(-mp.e**(-1-z), -1)
    rho = -1 - 1/tau
    print(f"z={z}: rho+1={mp.nstr(rho+1, 12)}  -1/z={mp.nstr(-1/mp.mpf(z), 12)}  z(rho+1)={mp.nstr(z*(rho+1), 12)}")

print("\n=== (E) rem:three-meanings: Yo(-1/s) purely imaginary? ===")


def Qreg(a, z):
    return mp.gammainc(a, z)/mp.gamma(a)


for s in [0.5, 1.5, 2.5, 3.5]:
    sp = -s - 1j*mp.mpf('1e-20')
    Y = 2*gstar(sp)*Qreg(1+sp, sp)
    Ye = 1/gstar(s)
    Yo = Y - Ye
    print(f"s={s}: Y(-1/s+i0)={mp.nstr(Y, 12)}  Re - 1/gstar(s) = {mp.nstr(mp.re(Y)-Ye, 5)}  Im={mp.nstr(mp.im(Y), 12)}")
    # compare with Li_{1/2}(e^{1/s}) / sqrt(2pi) ?  or 2 sqrt(pi) ... ?
    u = 1/s
    Li = mp.polylog(mp.mpf(1)/2, mp.e**(-(-u+1j*mp.mpf('1e-25'))))
    print(f"       Li_(1/2)(e^(-z))|_(z=-1/s+i0)/sqrt(2pi) = {mp.nstr(Li/sq2pi, 12)};  sqrt(2 pi s)*(Li/sq2pi) = {mp.nstr(mp.sqrt(2*pi*s)*Li/sq2pi, 12)}")

print("=== (F) num:kernel (i): relative error of two-term formula (line 1253) ===")
for t in [20, 50, 100, 200, 500, 1000, 2000]:
    h = (1/mp.sqrt(2))*mp.power(t, -mp.mpf(3)/2)*(1 + (mp.mpf(3)/2*mp.log(t) + 3*mp.log(2) - mp.mpf(5)/2)/t)
    kv = k(t)
    print(f"t={t}: k={mp.nstr(kv, 12)}  (k-h)/h = {mp.nstr((kv-h)/h, 6)}   log^2 t / t^2 = {mp.nstr(mp.log(t)**2/t**2, 6)}")
T20 = mp.quad(lambda y: k(y), [20, 25, 40, 80, mp.inf])
approx = mp.sqrt(2)*20**(-mp.mpf(1)/2) + (1/mp.sqrt(2))*mp.power(20, -mp.mpf(3)/2)*(mp.log(20)+2*mp.log(2)-1)
print(f"T(20)={mp.nstr(T20, 12)} two-term={mp.nstr(approx, 12)} diff={mp.nstr(T20-approx, 6)}")

print("\n=== (G) num:kernel (ii): recurrence errors at y=1 ===")
errs = []
for m in range(6):
    e = -(1/sq2pi)*sum(mp.power(n, -mp.mpf(1)/2)*(1-w(n))**(m+1)*mp.e**(-n) for n in range(1, 200))
    errs.append(e)
print("B_m - B:", [mp.nstr(e, 4) for e in errs])
print("ratios:", [mp.nstr(errs[i+1]/errs[i], 4) for i in range(5)])
errs2 = []
for m in range(7):
    e = -(1/sq2pi)*sum((-1)**(n+1)*mp.power(n, -mp.mpf(1)/2)*(1-w(n))**(m+1)*mp.e**(-n) for n in range(1, 200))
    errs2.append(e)
print("G_m - G:", [mp.nstr(e, 4) for e in errs2])
print("ratios:", [mp.nstr(errs2[i+1]/errs2[i], 4) for i in range(6)])

print("\n=== (H) rem:kernel-exponent identity (line 1163) for a=1, y=0.5 ===")
a = 1; y = mp.mpf('0.5')
lhs = mp.polylog(a, mp.e**(-y))/sq2pi
rhs = sum(mp.power(n, -a)*w(n)*mp.e**(-n*y) for n in range(1, 200))/sq2pi + sum(mp.power(n, -a)*(1-w(n))*mp.e**(-n*y) for n in range(1, 200))/sq2pi
print(f"LHS={lhs}  RHS={rhs}")

print("\n=== (I) num:k2 values (line 1314): k2 = 2k - k*k at t=1/4,1,2,5,10 ===")
# Simpson on a grid in v = log r for k is too slow; instead use k via r-form on a numpy grid with mp
import time
t0 = time.time()
# compute k(t) on grid t in [0, 20] step 0.05 with mp (k*t ~ up to 2000 evaluations of mp.quad) -> too slow;
# use the Fourier form with numpy-accelerated gstar? gstar(-i xi) = e^{-i xi} (-i xi)^{1/2+i xi} Gamma(-i xi)/sqrt(2pi)
# numpy has no gamma for complex; use mpmath vectorized evaluation on grid of xi and then integrate in t by np.trapz
Nxi = 4000
xis = np.linspace(1e-9, 8, Nxi)
gv = np.array([complex(mp.e**(-2*pi*mp.mpf(x))*gstar(-1j*mp.mpf(x))) for x in xis])
print("gstar grid done", time.time()-t0)
ts = np.linspace(0, 12, 1201)
kt = np.array([float(k(tt)) for tt in ts])
print("k grid done", time.time()-t0)
print("k(0) grid:", kt[0], "exact 1/12 =", 1/12)
for tq in [0.25, 1, 2, 5, 10]:
    # convolution
    tt = ts[ts <= tq]
    kk = np.interp(tt, ts, kt)*np.interp(tq-tt, ts, kt)
    conv = np.trapz(kk, tt)
    kq = np.interp(tq, ts, kt)
    print(f"t={tq}: k={kq:.5f}  k*k={conv:.5f}  k2={2*kq-conv:.4f}")
print("T(20) two-term check:")
T = np.trapz(kt, ts)  # ~ int_0^12 k + tail
Tfull = T + mp.quad(lambda t: k(t), [12, 20, 40, 80, mp.inf])
print("T(0)=int k =", Tfull)
for t in [10, 20]:
    Tt = mp.quad(lambda y: k(y), [t, t+5, t+20, t+60, t+150, mp.inf])
    approx = mp.sqrt(2)*t**(-mp.mpf(1)/2) + (1/mp.sqrt(2))*mp.power(t, -mp.mpf(3)/2)*(mp.log(t)+2*mp.log(2)-1)
    print(f"t={t}: T={mp.nstr(Tt, 12)}  two-term={mp.nstr(approx, 12)}  diff={mp.nstr(Tt-approx, 6)}  scale t^-5/2 log^2 t={mp.nstr(mp.power(t, -mp.mpf(5)/2)*mp.log(t)**2, 6)}")
