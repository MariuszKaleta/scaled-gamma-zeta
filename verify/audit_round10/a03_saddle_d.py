import mpmath as mp
mp.mp.dps = 30
pi = mp.pi
def gstar(s): return mp.exp(s)*s**(mp.mpf(1)/2-s)*mp.gamma(s)/mp.sqrt(2*pi)
def Yo(z):
    s = 1/z
    return gstar(s)*(2*mp.gammainc(1+s, s, mp.inf)/mp.gamma(1+s) - 1)
def W0(t): return mp.lambertw(-mp.e**(-1-t), 0)
def Wm1(t): return mp.lambertw(-mp.e**(-1-t), -1)
def qp(p): return 1/mp.tanh(p) - p/mp.sinh(p)**2
def G(p): return p/mp.tanh(p)-1+mp.log(mp.sinh(p)/p)
pts = [0, mp.mpf('0.5'), 1, 3, 10, 40, mp.inf]
for z in [mp.mpf('0.7'), 2]:
    val = Yo(z)
    two = mp.sqrt(2/(pi*z))*mp.quad(lambda t: mp.e**(-(t-1-mp.log(t))/z), [1,3,10,mp.inf]) \
        - mp.sqrt(1/(2*pi*z))*mp.quad(lambda t: mp.e**(-(t-1-mp.log(t))/z), [0,mp.mpf('0.5'),1,3,10,mp.inf])
    bs = 1/mp.sqrt(2*pi*z)*mp.quad(lambda t: mp.e**(-t/z)*(W0(t)/(1+W0(t))+Wm1(t)/(1+Wm1(t))), pts)
    sad = mp.sqrt(2/(pi*z))*mp.quad(lambda p: mp.e**(-G(p)/z)*qp(p), [0,1,3,10,mp.inf])
    print(f"z={z}: Yo={mp.nstr(val,18)}")
    print(f"   two-integral  : {mp.nstr(two,18)}  reldiff={mp.nstr(two/val-1,6)}")
    print(f"   branchsum     : {mp.nstr(bs,18)}  reldiff={mp.nstr(bs/val-1,6)}")
    print(f"   saddle eq:saddle-yo : {mp.nstr(sad,18)}  reldiff={mp.nstr(sad/val-1,6)}")
