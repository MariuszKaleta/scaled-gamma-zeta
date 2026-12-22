import mpmath as mp
from fractions import Fraction
mp.mp.dps = 40
pi = mp.pi

def Ge(t):
    return 1 - pi*t/mp.tan(pi*t) - mp.log(mp.sin(pi*t)/(pi*t))
def G(p):
    return p/mp.tanh(p) - 1 + mp.log(mp.sinh(p)/p)
def q(p):
    return p/mp.tanh(p) - 1
def gstar(s):
    return mp.exp(s)*s**(mp.mpf(1)/2-s)*mp.gamma(s)/mp.sqrt(2*pi)
def X(z):
    return mp.findroot(lambda p: G(p)-z, mp.sqrt(2*z)*(1+z/18))

print("== 1. eq:saddle-ye : Ye(-1/z) = sqrt(2 pi z) int_0^1 exp(-z Ge(t)) dt, vs 1/gstar(z)")
for z in [mp.mpf('0.3'), 1, 2.5, 7]:
    I = mp.quad(lambda t: mp.e**(-z*Ge(t)), [0, mp.mpf('0.5'), mp.mpf('0.9'), 1])
    lhs = mp.sqrt(2*pi*z)*I
    print(f"  z={z}: lhs-lhs={mp.nstr(lhs,20)}  1/gstar={mp.nstr(1/gstar(z),20)}  reldiff={mp.nstr(lhs/(1/gstar(z))-1,5)}")

print("== 2. eq:Ge-series coefficients (1+2n) zeta(2n)/n")
for n in range(1,4):
    c = (1+2*n)*mp.zeta(2*n)/n
    print(f"  n={n}: {mp.nstr(c,25)}")
# series check at t=0.5
t = mp.mpf('0.5')
S = mp.nsum(lambda n: (1+2*n)*mp.zeta(2*n)/n*t**(2*n), [1, mp.inf])
print("  series(0.5)=", mp.nstr(S,25), " Ge(0.5)=", mp.nstr(Ge(t),25))

print("== 3. eq:saddle-geinv: A[k]=C[2k](-1)^k 2^{k+1/2}/((1+2k) pi); G_e^{-1}(x) vs series")
C2 = [Fraction(1), Fraction(1,12), Fraction(1,864), Fraction(-139,777600), Fraction(-571,261273600)]
def A(k):
    return mp.mpf(C2[k].numerator)/C2[k].denominator * (-1)**k * 2**(k+mp.mpf('0.5')) / ((1+2*k)*pi)
print("  A[0] vs sqrt(2)/pi:", mp.nstr(A(0)-mp.sqrt(2)/pi,5))
for x in [mp.mpf('0.1'), 1, 4]:
    # true inverse: solve Ge(t)=x on [0,1)
    t0 = mp.findroot(lambda t: Ge(t)-x, mp.mpf('0.5'))
    Ss = sum(A(k)*x**(k+mp.mpf('0.5')) for k in range(5))
    print(f"  x={x}: true inv={mp.nstr(t0,20)}  5-term series={mp.nstr(Ss,20)}  reldiff={mp.nstr(Ss/t0-1,5)}")

print("== 4. local identity G_e^{-1}(x) = -i X(-x)/pi near 0")
for x in [mp.mpf('0.05'), mp.mpf('0.5')]:
    t0 = mp.findroot(lambda t: Ge(t)-x, mp.sqrt(2*x)/pi)
    rhs = -1j*X(-x)/pi
    print(f"  x={x}: inv={mp.nstr(t0,20)}  -iX(-x)/pi={mp.nstr(rhs,20)}  diff={mp.nstr(t0-rhs,5)}")

print("== 5. density asymptotics (cor:saddle-measure)")
for x in [mp.mpf('1e-4'), mp.mpf('1e-6')]:
    t0 = mp.findroot(lambda t: Ge(t)-x, mp.sqrt(2*x)/pi)
    d = 1/(pi*(t0/mp.tan(pi*t0))**-1*0+1)  # placeholder
    Gp = pi*(pi*t0/mp.sin(pi*t0)**2 - 2/mp.tan(pi*t0) + 1/(pi*t0))
    dens = 1/Gp
    print(f"  x={x}: dens={mp.nstr(dens,20)}  1/(pi sqrt(2x))={mp.nstr(1/(pi*mp.sqrt(2*x)),20)}  ratio={mp.nstr(dens*pi*mp.sqrt(2*x),10)}")
for x in [mp.mpf('1e3'), mp.mpf('1e5')]:
    t0 = mp.findroot(lambda t: Ge(t)-x, (1-mp.mpf('1.5')/x, 1-mp.mpf('1')/x), solver='secant', tol=mp.mpf('1e-30'))
    Gp = pi*(pi*t0/mp.sin(pi*t0)**2 - 2/mp.tan(pi*t0) + 1/(pi*t0))
    dens = 1/Gp
    print(f"  x={x}: dens={mp.nstr(dens,20)}  x^-2={mp.nstr(x**-2,20)}  ratio={mp.nstr(dens*x**2,10)}")

print("== 6. eq:eps-tau and thm:saddle-param")
for z in [mp.mpf('0.5'), 2, 10]:
    U = -mp.lambertw(-mp.e**(-1-z), -1); u = -mp.lambertw(-mp.e**(-1-z), 0)
    tau = U-1; eps = 1-u
    r1 = tau-mp.log(1+tau)-z; r2 = -eps-mp.log(1-eps)-z
    Xz = X(z)
    print(f"  z={z}: eps-tau residuals {mp.nstr(r1,3)},{mp.nstr(r2,3)}; X vs (eps+tau)/2 diff={mp.nstr(Xz-(eps+tau)/2,3)}; q(X) vs (tau-eps)/2 diff={mp.nstr(q(Xz)-(tau-eps)/2,3)}")

print("== 7. rem:saddle-masterinv: p^2(z) series and G^{-1}(z) bracket series")
p2c = [2, Fraction(2,9), Fraction(4,405), Fraction(-26,42525), Fraction(-68,1148175), Fraction(31964,3978426375)]
br = [1, Fraction(1,18), Fraction(1,1080), Fraction(-139,680400), Fraction(-571,146966400), Fraction(163879,67898476800)]
# consistency: G^{-1}(z)=sqrt(2z)(1+z/18+...), so p^2 = 2z*br^2 -> check
import itertools
def conv(a,b):
    return [sum(a[i]*b[k-i] for i in range(k+1)) for k in range(len(a))]
sq = conv(br,br)
print("  2*br^2 coefficients vs p^2 table:", [Fraction(2)*sq[k]==p2c[k] for k in range(6)])
# consistency with X(z)=sum C[2k]/(2k+1) (2z)^{k+1/2}: coefficient of z^{k+1/2} is C[2k]/(2k+1) 2^{k+1/2}
for k in range(5):
    ck = mp.mpf(C2[k].numerator)/C2[k].denominator/(2*k+1)*2**(k+mp.mpf('0.5'))
    # coefficient of z^{k+1/2} in sqrt(2z)*br: sqrt2 * br[k]
    print(f"   k={k}: sqrt2*br[k]={mp.nstr(mp.sqrt(2)*mp.mpf(br[k].numerator)/br[k].denominator,15)}  C[2k]2^(k+1/2)/(2k+1)={mp.nstr(ck,15)}")
for z in [mp.mpf('0.2'), 1]:
    p = X(z)
    print(f"  z={z}: X(z)={mp.nstr(p,20)}  bracket series={mp.nstr(mp.sqrt(2*z)*sum(mp.mpf(br[k].numerator)/br[k].denominator*z**k for k in range(6)),20)}")

print("== 8. rem:saddle-branches displays")
for z in [mp.mpf('0.7'), 3]:
    Xz = X(z)
    w0 = mp.lambertw(-mp.e**(-1-z), 0); wm1 = mp.lambertw(-mp.e**(-1-z), -1)
    print(f"  z={z}: w0 vs -X(cothX-1): {mp.nstr(w0+Xz*(1/mp.tanh(Xz)-1),3)} ; wm1 vs -X(cothX+1): {mp.nstr(wm1+Xz*(1/mp.tanh(Xz)+1),3)}")
    print(f"         product: {mp.nstr(w0*wm1,20)} vs (X/sinhX)^2: {mp.nstr((Xz/mp.sinh(Xz))**2,20)} vs exp(2(q(X)-z)): {mp.nstr(mp.e**(2*(q(Xz)-z)),20)}")
# complex branches k=1: y_1 root of G(iy)=z in (2pi,3pi)
for z in [mp.mpf('0.5')]:
    def Gimag(y): return y*mp.cos(y)/mp.sin(y) - 1 + mp.log(mp.sin(y)/y)  # = -G_e(y/pi) real? sin y/y>0 -> log real
    # careful: G(iy)= y cot y -1 + log(sin y / y)
    y1 = mp.findroot(lambda y: y/mp.tan(y)-1+mp.log(mp.sin(y)/y)-z, 2*pi+mp.mpf('0.7'))
    wk = -y1/mp.tan(y1) + 1j*y1
    print(f"  z={z}: y_1={mp.nstr(y1,15)} in (2pi,3pi): {2*pi<y1<3*pi}")
    print(f"    w_1={mp.nstr(wk,20)}  W_1={mp.nstr(mp.lambertw(-mp.e**(-1-z),1),20)}  diff={mp.nstr(wk-mp.lambertw(-mp.e**(-1-z),1),3)}")
    print(f"    arg w_1={mp.nstr(mp.arg(wk),10)}  3pi - y_1={mp.nstr(3*pi-y1,10)}")
    print(f"    W_{{-2}}={mp.nstr(mp.lambertw(-mp.e**(-1-z),-2),20)} vs conj: {mp.nstr(mp.conj(wk),20)}")

print("== 9. G_e'(t) expansion at t->1: 1/(1-t)^2 + 1/(1-t) + O(1)")
for s in [mp.mpf('0.1'), mp.mpf('0.01')]:
    t = 1-s/pi
    Gp = pi*(pi*t/mp.sin(pi*t)**2 - 2/mp.tan(pi*t) + 1/(pi*t))
    print(f"  1-t={mp.nstr(1-t,8)}: G_e'={mp.nstr(Gp,15)}  (1-t)^-2+(1-t)^-1={mp.nstr((1-t)**-2+(1-t)**-1,15)}  diff={mp.nstr(Gp-((1-t)**-2+(1-t)**-1),8)}")
