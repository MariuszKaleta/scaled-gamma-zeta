# Audit of ch1_master.tex lines 951-1328: num:kernel (i) two-term tail errors (line 1253)
# and num:k2 values (line 1314). Light-weight version of sections (F),(I) of a05_kernel_DF.py.
import mpmath as mp
import numpy as np
import time

mp.mp.dps = 20
pi = mp.pi


def k(t):
    t = mp.mpf(t)
    def f(v):
        r = mp.e**v
        return mp.re((1 + r + v - t - 1j*pi)**(-mp.mpf(1)/2)) * r/(1+r)**2
    # peak near v ~ log(t - log t); weight e^v/(1+e^v)^2 ~ e^{-|v|}
    return mp.quad(f, [-60, 0, 10, 60])/(mp.sqrt(2)*pi)


def h(t):
    return (1/mp.sqrt(2))*mp.power(t, -mp.mpf(3)/2)*(1 + (mp.mpf(3)/2*mp.log(t) + 3*mp.log(2) - mp.mpf(5)/2)/t)


t0 = time.time()
print("=== (F) num:kernel (i): relative error (k-h)/h of two-term formula (line 1253) ===")
for t in [20, 50, 100, 200, 500, 1000, 2000]:
    kv = k(t)
    print(f"t={t}: k={mp.nstr(kv, 12)}  (k-h)/h={mp.nstr((kv-h(t))/h(t), 6)}  log^2 t/t^2={mp.nstr(mp.log(t)**2/t**2, 6)}")
T20 = mp.quad(k, [20, 25, 40, 80, mp.inf])
approx = mp.sqrt(2)*20**(-mp.mpf(1)/2) + (1/mp.sqrt(2))*mp.power(20, -mp.mpf(3)/2)*(mp.log(20)+2*mp.log(2)-1)
print(f"T(20)={mp.nstr(T20, 12)} two-term={mp.nstr(approx, 12)} diff={mp.nstr(T20-approx, 6)} scale t^-5/2 log^2 t={mp.nstr(mp.power(20, -mp.mpf(5)/2)*mp.log(20)**2, 6)}")
print("time", round(time.time()-t0, 1))

print("\n=== (I) num:k2 (line 1314): k2 = 2k - k*k at t=1/4,1,2,5,10 ===")
ts = np.linspace(0, 12, 601)
kt = np.array([float(k(tt)) for tt in ts])
print("k grid done", round(time.time()-t0, 1), "k(0)=", kt[0], "1/12=", 1/12)
for tq in [0.25, 1, 2, 5, 10]:
    tt = ts[ts <= tq]
    conv = np.trapz(np.interp(tt, ts, kt)*np.interp(tq-tt, ts, kt), tt)
    kq = np.interp(tq, ts, kt)
    print(f"t={tq}: k={kq:.5f}  k*k={conv:.5f}  k2={2*kq-conv:.4f}")
print("int_0^12 k =", np.trapz(kt, ts))
