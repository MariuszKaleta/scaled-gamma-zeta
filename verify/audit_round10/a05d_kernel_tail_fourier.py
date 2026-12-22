import mpmath as mp, time
mp.mp.dps = 25
pi = mp.pi
sq2pi = mp.sqrt(2*pi)
def gstar(s): return mp.e**s * s**(mp.mpf(1)/2 - s) * mp.gamma(s)/sq2pi
def g(xi): return mp.e**(-2*pi*xi)*gstar(-1j*xi)
def kF(t):
    t = mp.mpf(t); per = 2*pi/t
    pts = [0] + [mp.mpf(i)*per/4 for i in range(1, int(12/(per/4))+1)]
    return mp.quad(lambda x: mp.re(g(x)*mp.e**(1j*x*t)), pts)/pi
def h(t): return (1/mp.sqrt(2))*mp.power(t, -mp.mpf(3)/2)*(1 + (mp.mpf(3)/2*mp.log(t) + 3*mp.log(2) - mp.mpf(5)/2)/t)
for t in [1000, 2000]:
    t0 = time.time(); a = kF(t)
    print(f"t={t}: kF={mp.nstr(a, 14)} (kF-h)/h={mp.nstr((a-h(t))/h(t), 6)} log^2t/t^2={mp.nstr(mp.log(t)**2/t**2, 4)} [{round(time.time()-t0, 1)}s]")
