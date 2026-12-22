import mpmath as mp
from fractions import Fraction
from itertools import product
mp.mp.dps = 30
pi = mp.pi
def gstar(s): return mp.exp(s)*s**(mp.mpf(1)/2-s)*mp.gamma(s)/mp.sqrt(2*pi)

print("== A. line 403: 1/gstar(s) = sqrt(2 pi s)/pi sin(pi(1-s)) int_0^inf t^{-s-1} W0(t/e)/(1+W0(t/e)) dt")
for s in [mp.mpf('0.3'), mp.mpf('0.5'), mp.mpf('0.8')]:
    f = lambda t: t**(-s-1)*mp.lambertw(t/mp.e)/(1+mp.lambertw(t/mp.e))
    I = mp.quad(f, [0, mp.mpf('0.5'), 1, 2, 10, mp.inf])
    rhs = mp.sqrt(2*pi*s)/pi*mp.sin(pi*(1-s))*I
    print(f"  s={s}: rhs={mp.nstr(rhs,20)}  1/gstar={mp.nstr(1/gstar(s),20)}  reldiff={mp.nstr(rhs*gstar(s)-1,5)}")
    # variant with -t/e
    g = lambda t: t**(-s-1)*mp.lambertw(-t/mp.e)/(1+mp.lambertw(-t/mp.e))
    I2 = mp.quad(g, [0, mp.mpf('0.5'), 0.99, 1, 2, 10, mp.inf])
    print(f"        variant -t/e: rhs={mp.nstr(mp.sqrt(2*pi*s)/pi*mp.sin(pi*(1-s))*I2,20)}")

print("== B. line 403: naive no-Re form equals Yo(-1/s) - Ye(-1/s)")
for s in [mp.mpf('0.5'), 1, 2]:
    Ye = 1/gstar(s)
    Y = 2*gstar(-s-1j*mp.mpf('1e-30'))*mp.gammainc(1-s, -s, mp.inf)/mp.gamma(1-s) if False else None
    # Y(-1/s+i0) = 2 gstar(-s-i0) Q(1-s-i0, -s-i0); use limit with tiny imaginary part
    e = mp.mpf('1e-12')
    zs = -s - 1j*e
    Qv = mp.gammainc(1+zs, zs, mp.inf)/mp.gamma(1+zs)
    Y = 2*gstar(zs)*Qv
    Yo = Y - Ye
    naive = 1j/pi*mp.sqrt(2*pi*s)*mp.quad(lambda t: mp.e**(-s*t)*mp.re(mp.lambertw(-mp.e**(t-1),0)/(1+mp.lambertw(-mp.e**(t-1),0))), [0,1,mp.inf])
    print(f"  s={s}: naive={mp.nstr(naive,15)}  Yo-Ye={mp.nstr(Yo-Ye,15)}")

print("== C. eq:saddle-lb-bridge: sum_{m<=K} m beta_m [u^{K-m}] F^K = 2^{K-1} C[2K-1]")
from fractions import Fraction as F
def B(n): return mp.bernoulli(n)
N=8
# exact: beta_m = 2^{2m} B_{2m}/(2m)! with Bernoulli rational via mp.bernoulli -> use sympy
import sympy as sp
beta = [None]+[sp.Rational(2**(2*m))*sp.bernoulli(2*m)/sp.factorial(2*m) for m in range(1,N)]
b = [None]+[beta[m]*(1+sp.Rational(1,2*m)) for m in range(1,N)]
f = sum(b[n+1]*sp.Symbol('u')**n for n in range(N-2))
Fser = sp.series(1/f, sp.Symbol('u'), 0, N).removeO().expand()
u = sp.Symbol('u')
def C(n):
    # Nemes recursion
    C=[sp.Rational(1)]
    for n in range(1,9):
        s = sum(C[k]*C[n-k]/(k+1) for k in range(1,n))
        C.append(sp.Rational(n+1,n+2)*(C[n-1]/n - s))
    return C
Cs = C(8)
for K in range(1,7):
    FK = sp.expand(Fser**K)
    lhs = sum(m*beta[m]*FK.coeff(u,K-m) for m in range(1,K+1))
    rhs = sp.Rational(2**(K-1))*Cs[2*K-1]
    print(f"  K={K}: lhs={lhs}  rhs={rhs}  equal={sp.simplify(lhs-rhs)==0}")
