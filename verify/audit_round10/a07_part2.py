# Audit a07 part 2: arithmetic checks of rem:realzeros-status caution, rem:conjC, thm:psia, (S5) constants.
from mpmath import mp, mpf, zeta, pi, sqrt, log, cos, sin, cot, exp
mp.dps = 30

print("=== A. caution: 'right-hand zero within 1e-2 of the pole x=n-1 for odd n>=23' ===")
# right-hand zeros x_B of odd gaps n from verify/audit_cas/v09_spacing.txt (sec. 3)
xB = {5: '4.97616081752843456', 7: '6.9833471265019034', 9: '8.98728315861866577', 11: '10.9897102427770733',
      13: '12.9913481415490969', 15: '14.9925291327989544', 17: '16.9934227663234924', 19: '18.9941236131350161',
      21: '20.9946885299551650', 23: '22.9951538360488485', 25: '24.9955438796521048'}
for n in sorted(xB):
    d = mpf(n) - mpf(xB[n])
    print(f"n={n:2d}: x_B={xB[n]}  dist to pole x=n : {float(d):.5f}   dist to pole x=n-1: {float(1-d):.4f}   within 1e-2 of x=n: {d<mpf('0.01')}")
first = min(n for n in xB if mpf(n)-mpf(xB[n]) < mpf('0.01'))
print("first odd n in table with x_B within 1e-2 of x=n:", first)
# does a 0.01 grid (multiples of 0.01) miss it? zero in (n-0.01, n) with n a pole
for n in [11, 13, 15, 21, 23]:
    d = mpf(n)-mpf(xB[n])
    print(f"n={n}: zero lies between grid point {n-0.01} and pole/grid point {n}: {d < mpf('0.01')}")

print("\n=== B. rem:conjC: D_underline at x=161409 and 161408 ===")
A2 = mpf('0.0479'); A2log = mpf('0.0725'); Clog = mpf('0.968')
def brem(x): return 4*pi*sqrt(x+1)/((x+mpf(1)/2)*(x-mpf(1)/2))*A2
def zhi(nu): return 2**(-nu)*(1+2/(nu-1))
def zhid(nu): return 2**(-nu)*(log(2)+2*(log(2)/(nu-1)+1/(nu-1)**2))
def Rhi(x): return brem(x)+sqrt(x+1)*zhi(x+mpf(3)/2)
def R1hi(x):
    nu = x+mpf(3)/2
    return brem(x)*(3*pi/2+1/(2*x+1)+1/(x+mpf(1)/2)+1/(x-mpf(1)/2)) + 4*pi*sqrt(x+1)/((x+mpf(1)/2)*(x-mpf(1)/2))*A2log + sqrt(x+1)*((3*pi/2+1/(2*x+1)+Clog/pi)*zhi(nu)+zhid(nu))
for x in [161408, 161409]:
    x = mpf(x); H = log(x/(2*pi))-pi*sqrt(3)
    t1 = ((1-pi/(6*x))/sqrt(2)-Rhi(x))*H
    t2 = (3*pi/2+pi**2/(4*x))/sqrt(2)
    t3 = R1hi(x)
    print(f"x={x}: H={mp.nstr(H,8)} Rhi={mp.nstr(Rhi(x),4)} R1hi={mp.nstr(R1hi(x),4)} term1={mp.nstr(t1,8)} term2={mp.nstr(t2,8)} D={mp.nstr(t1-t2-t3,8)}")
print("H(x)>0 first for x >", mp.nstr(2*pi*exp(pi*sqrt(3)), 8))
print("|L| at x=2k+1/6 (k even): (1-pi/(6x))/sqrt2 at x=161409:", mp.nstr((1-pi/(6*161409))/sqrt(2), 6), " vs claimed '|L|>=1-pi/24>0.86'")

print("\n=== C. thm:psia constants ===")
print("zeta(3)/zeta(3/2) - zeta(5/2)/12 =", mp.nstr(zeta(3)/zeta(1.5)-zeta(2.5)/12, 8), " (paper 0.3483)")
print("zeta(5/2)zeta(3/2)/(12 zeta(3)) =", mp.nstr(zeta(2.5)*zeta(1.5)/(12*zeta(3)), 8), " (paper 0.2429)")
print("monotone check of lower bound in sigma:", [mp.nstr(zeta(2*s)/zeta(s)-zeta(s+1)/12, 6) for s in [1.5, 1.6, 1.8, 2.0]])

print("\n=== D. (S5) constants ===")
print("sin(pi/8)=", mp.nstr(sin(pi/8), 6), " pi/24=", mp.nstr(pi/24, 6), " 3pi/2 cos(pi/8)=", mp.nstr(3*pi/2*cos(pi/8), 6), " pi^2/16=", mp.nstr(pi**2/16, 6), " pi/(6*16)=", mp.nstr(pi/96, 6))
print("4.3536-0.6169-0.0328-1.006 =", 4.3536-0.6169-0.0328-1.006)
print("1.006/2.69 =", 1.006/2.69, " ; 2/3-0.374/(7-2/3)-0.374/7 =", 2/3-0.374/(7-2/3)-0.374/7)
print("0.2532/2.86=", 0.2532/2.86, " 0.2012/3.19=", 0.2012/3.19, " 2/3-0.0886-0.0631=", 2/3-0.0886-0.0631)
print("D(4) =", mp.nstr(3*pi/2*cos(pi/8)-(pi**2/16+pi/96)-R1hi(4), 6))
print("pi/6+5*Rhi(5) =", mp.nstr(pi/6+5*Rhi(5), 6))
print("spacings from census: D(1)=", mp.nstr(mpf('0.920236787044144')-mpf('0.223335099793383'), 6), " D(3)=", mp.nstr(mpf('2.96088696736283')-mpf('2.28521784492338'), 6))
