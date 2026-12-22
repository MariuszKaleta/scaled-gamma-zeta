# Audit a07 part 1: lem:remainder bounds vs direct zst(-x) via eq:zst-J (large J).
import sys
from mpmath import mp, mpf, gamma, zeta, sin, cos, pi, sqrt, log, quad, sign
mp.dps = 40

# d_j from the asymptotic expansion of 1/Gamma*(n) via Stirling series (Nemes C[n])
# Use sympy to generate exact rational d_j.
import sympy as sp
N = 80
t = sp.symbols('t')
# log Gamma(z) ~ (z-1/2)log z - z + 1/2 log(2pi) + sum B_{2k}/(2k(2k-1) z^{2k-1})
# 1/Gamma*(z) = exp(-(log Gamma(z) - (z-1/2)log z - z + ...)) with log z replaced by log n
# = exp(-sum ...) ; then 1/Gamma*(n) = sum d_j n^{-j}
lg = sum(sp.bernoulli(2*k)/(2*k*(2*k-1))*t**(2*k-1) for k in range(1, N//2+1))
es = sp.series(sp.exp(-lg), t, 0, N).removeO().expand()
dj = [sp.Rational(es.coeff(t, j)) for j in range(N)]
dj_f = [mpf(sp.N(v, 45)) for v in dj]
assert abs(dj_f[1] + mpf(1)/12) < 1e-30 and abs(dj_f[2] - mpf(1)/288) < 1e-30
assert abs(dj_f[3] - mpf(139)/51840) < 1e-30 and abs(dj_f[4] + mpf(571)/2488320) < 1e-30

def zst_ladder(x, J):
    s = -x
    tot = sum(dj_f[j]*zeta(s+j) for j in range(J+1))
    n = 1
    while True:
        e = 1/gamma(n+1) - sum(dj_f[j]*mpf(n)**(-j) for j in range(J+1))
        term = mpf(n)**(-s)*e
        tot += term
        if n > 50 and abs(term) < mpf(10)**(-36)*abs(tot):
            break
        n += 1
    return tot

def zstJ(x, J):
    return zst_ladder(x, J)

def F_exact(x):
    return (2*pi)**(x+1)/gamma(x+1)*sin(pi*x)*zstJ(x, int(x)+20)

def L(x):
    return cos(3*pi*x/2) - pi/(6*x)*sin(3*pi*x/2)

def zhi(nu):
    return 2**(-nu)*(1 + 2/(nu-1))
def zhid(nu):
    return 2**(-nu)*(log(2) + 2*(log(2)/(nu-1) + 1/(nu-1)**2))

A2 = mpf('0.0479'); A2log = mpf('0.0725'); Clog = mpf('0.968')
def brem(x):
    return 4*pi*sqrt(x+1)/((x+mpf(1)/2)*(x-mpf(1)/2))*A2
def Rhi(x):
    return brem(x) + sqrt(x+1)*zhi(x+mpf(3)/2)
def R1hi(x):
    nu = x+mpf(3)/2
    return brem(x)*(3*pi/2 + 1/(2*x+1) + 1/(x+mpf(1)/2) + 1/(x-mpf(1)/2)) \
        + 4*pi*sqrt(x+1)/((x+mpf(1)/2)*(x-mpf(1)/2))*A2log \
        + sqrt(x+1)*((3*pi/2 + 1/(2*x+1) + Clog/pi)*zhi(nu) + zhid(nu))

print("=== 1. lem:remainder: |F-L| <= R_hi at sample points ===")
for x in ['0.6', '1.3', '2.7', '3.5', '4.1', '4.5', '5.3', '7.2', '10.5', '20.3', '40.7']:
    x = mpf(x)
    F = F_exact(x)
    d = abs(F - L(x))
    R = Rhi(x)
    print(f"x={float(x):6.2f}  |F-L|={float(d):.3e}  R_hi={float(R):.3e}  ok={d<=R}  ratio={float(d/R):.3f}")

print("\n=== 2. derivative bound |d/dx(F-L)| <= R_1,hi (finite difference h=1e-6) ===")
for x in ['2.1', '4.1', '4.5', '5.3', '10.5']:
    x = mpf(x); h = mpf('1e-6')
    dF = (F_exact(x+h) - F_exact(x-h))/(2*h)
    dL = -(3*pi/2)*sin(3*pi*x/2) - (pi/6)*(-1/x**2*sin(3*pi*x/2) + (1/x)*cos(3*pi*x/2)*3*pi/2)
    d = abs(dF - dL)
    print(f"x={float(x):6.2f}  |(F-L)'|={float(d):.3e}  R_1,hi={float(R1hi(x)):.3e}  ok={d<=R1hi(x)}")

print("\n=== 3. stated values at x=4,5 ===")
print("R_hi(4)  =", mp.nstr(Rhi(4), 8),  " claimed < 0.1569")
print("R_hi(5)  =", mp.nstr(Rhi(5), 8),  " claimed < 0.0965")
print("R1hi(4)  =", mp.nstr(R1hi(4), 8), " claimed < 1.006")
print("R1hi(5)  =", mp.nstr(R1hi(5), 8), " claimed < 0.617")
print("5*R_hi(5) =", mp.nstr(5*Rhi(5), 8), " claimed < 0.4825")
print("D(4) = 3pi/2 cos(pi/8) - (pi^2/16 + pi/96) - R1hi(4) =", mp.nstr(3*pi/2*cos(pi/8) - (pi**2/16 + pi/96) - R1hi(4), 8), " claimed > 2.69")
print("D(51/12) =", mp.nstr(3*pi/2*cos(pi/8) - (pi**2/(4*mpf(51)/12) + pi/(6*(mpf(51)/12)**2)) - R1hi(mpf(51)/12), 8), " claimed > 2.86")
print("D(59/12) =", mp.nstr(3*pi/2*cos(pi/8) - (pi**2/(4*mpf(59)/12) + pi/(6*(mpf(59)/12)**2)) - R1hi(mpf(59)/12), 8), " claimed > 3.19")
print("(pi/6+Rhi(5))/5 = (pi/(6*a1)+Rhi(a1))/a1 with a1=13/3:", mp.nstr((pi/(6*mpf(13)/3)+Rhi(mpf(13)/3)), 8), " claimed < 0.2532")
print("pi/(6*5)+Rhi(5) =", mp.nstr(pi/30 + Rhi(5), 8), " claimed < 0.2012")
print("sin(pi/8) =", mp.nstr(sin(pi/8), 8), " 0.3826 ;  pi/(6*4) =", mp.nstr(pi/24, 8), " 0.1309")
print("3pi/2 cos(pi/8) =", mp.nstr(3*pi/2*cos(pi/8), 8), " 4.3536; pi^2/16+pi/96 =", mp.nstr(pi**2/16+pi/96, 8), " 0.6169 ; R1hi(4)/? 0.0328")

print("\n=== 4. verify g(m) = -pi (-1)^m d_{m+1} at integers (for the scan caution) ===")
for m in [1, 2, 5, 7, 22, 23]:
    # zst(s) ~ d_{m+1}/(s+m) near s=-m ; zst(-x) sin(pi x) ~ d_{m+1}/(m-x) * pi (-1)^m (x-m)
    # = -pi (-1)^m d_{m+1}
    pass
# limit numerically
for m in [1, 2, 5, 23]:
    x = mpf(m) + mpf('1e-8')
    g = zstJ(x, m+20)*sin(pi*x)
    print(f"m={m}: g(m) numeric = {mp.nstr(g,10)}  -pi(-1)^m d_(m+1) = {mp.nstr(-pi*(-1)**m*dj_f[m+1],10)}")
