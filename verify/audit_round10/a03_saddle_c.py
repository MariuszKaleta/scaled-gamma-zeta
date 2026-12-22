import mpmath as mp
mp.mp.dps = 30
pi = mp.pi
def gstar(s): return mp.exp(s)*s**(mp.mpf(1)/2-s)*mp.gamma(s)/mp.sqrt(2*pi)
def W0(t): return mp.lambertw(-mp.e**(t-1), 0)
def Wm1(t): return mp.lambertw(-mp.e**(t-1), -1)
for s in [mp.mpf('0.5'), mp.mpf('2')]:
    e = mp.mpf('1e-9')
    zs = -s - 1j*e
    Qv = mp.gammainc(1+zs, zs, mp.inf)/mp.gamma(1+zs)
    Y = 2*gstar(zs)*Qv
    Ye = 1/gstar(s)
    Yo = Y - Ye
    pre = 1j/pi*mp.sqrt(2*pi*s)
    naive = pre*mp.quad(lambda t: mp.e**(-s*t)*W0(t)/(1+W0(t)), [0,1,3,10,mp.inf])
    refix = pre*mp.quad(lambda t: mp.e**(-s*t)*mp.re(W0(t)/(1+W0(t))), [0,1,3,10,mp.inf])
    branchsum = 1/mp.sqrt(2*pi*s)*mp.quad(lambda t: mp.e**(-t/s)*(W0(t)/(1+W0(t))+Wm1(t)/(1+Wm1(t))), [0,1,3,10,mp.inf])
    Yo_pos = 2*gstar(s)*mp.gammainc(1+s,s,mp.inf)/mp.gamma(1+s)-gstar(s)
    print(f"s={s}")
    print(f"   Re Y(-1/s+i0) - Ye : {mp.nstr(mp.re(Y)-Ye,8)}")
    print(f"   Yo(-1/s)            : {mp.nstr(Yo,18)}")
    print(f"   naive (no Re)       : {mp.nstr(naive,18)}")
    print(f"   refix (with Re)     : {mp.nstr(refix,18)}")
    print(f"   branchsum eq (z=1/s) : {mp.nstr(branchsum,18)}")
    print(f"   naive - Yo          : {mp.nstr(naive-Yo,8)}")
    print(f"   naive - (Yo-Ye)     : {mp.nstr(naive-(Yo-Ye),8)}")
    print(f"   refix - Yo          : {mp.nstr(refix-Yo,8)}")
    print(f"   branchsum - Yo(1/s) : {mp.nstr(branchsum-Yo_pos,8)}")
