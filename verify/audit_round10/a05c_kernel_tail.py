# Audit of ch1_master.tex lines 951-1328: num:kernel (i) two-term tail errors (line 1253).
# Quadrature in r around the exact peak r0 = W_0(e^{t-1}) (1 + r0 + log r0 = t), where the
# integrand has O(1) width (in v = log r the width is ~1/t and gets missed by quadrature).
import mpmath as mp
import time

mp.mp.dps = 25
pi = mp.pi


def k(t):
    t = mp.mpf(t)
    r0 = mp.lambertw(mp.e**(t-1))
    def f(r):
        return mp.re((1 + r + mp.log(r) - t - 1j*pi)**(-mp.mpf(1)/2))/(1+r)**2
    pts = [mp.mpf(0), r0/2, r0, r0 + 1, r0 + 5, r0 + 50, r0 + 2000]
    return mp.quad(f, pts)/(mp.sqrt(2)*pi)


def h(t):
    return (1/mp.sqrt(2))*mp.power(t, -mp.mpf(3)/2)*(1 + (mp.mpf(3)/2*mp.log(t) + 3*mp.log(2) - mp.mpf(5)/2)/t)


t0 = time.time()
print("=== (F) num:kernel (i): relative error (k-h)/h of two-term formula (line 1253) ===")
for t in [20, 50, 100, 200, 500, 1000, 2000]:
    kv = k(t)
    print(f"t={t}: k={mp.nstr(kv, 14)}  (k-h)/h={mp.nstr((kv-h(t))/h(t), 6)}  log^2 t/t^2={mp.nstr(mp.log(t)**2/t**2, 6)}")
T20 = mp.quad(k, [20, 21, 25, 40, 80, mp.inf])
approx = mp.sqrt(2)*20**(-mp.mpf(1)/2) + (1/mp.sqrt(2))*mp.power(20, -mp.mpf(3)/2)*(mp.log(20)+2*mp.log(2)-1)
print(f"T(20)={mp.nstr(T20, 12)} two-term={mp.nstr(approx, 12)} diff={mp.nstr(T20-approx, 6)} scale t^-5/2 log^2 t={mp.nstr(mp.power(20, -mp.mpf(5)/2)*mp.log(20)**2, 6)}")
print("time", round(time.time()-t0, 1))
