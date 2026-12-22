# Audit a08: ch2_zst.tex lines 645-1176 (Bohr zeros, Liouville surrogate, explicit formula, Theta-exact, E-nonvanishing)
import mpmath as mp
import sympy as sp
from fractions import Fraction
mp.mp.dps = 30

def section(t):
    print("\n" + "=" * 90 + "\n" + t + "\n" + "=" * 90)

def gs(z):
    # Gamma*(z) = e^z z^{1/2-z} Gamma(z)/sqrt(2 pi), principal Log
    return mp.e**z * mp.exp((mp.mpf(1)/2 - z)*mp.log(z)) * mp.gamma(z)/mp.sqrt(2*mp.pi)

def inv_gs(z):
    return mp.sqrt(2*mp.pi)*mp.exp((z+mp.mpf(1)/2)*mp.log(z))*mp.e**(-z)/mp.gamma(1+z)

section("1. Identity 1/gamma*(-r +- i0) = 2 gamma*(r) sin(pi r) e^{+- i pi (1/2 - r)}")
for r in [mp.mpf('0.3'), mp.mpf('0.7'), mp.mpf('1.3'), mp.mpf('2.5')]:
    above = inv_gs(-r + mp.mpf(10)**-25*1j)   # approached from above the cut
    below = inv_gs(-r - mp.mpf(10)**-25*1j)
    f_above = 2*gs(r)*mp.sin(mp.pi*r)*mp.exp(1j*mp.pi*(mp.mpf(1)/2-r))
    f_below = 2*gs(r)*mp.sin(mp.pi*r)*mp.exp(-1j*mp.pi*(mp.mpf(1)/2-r))
    print("r=%s  +i0: direct %s  formula %s  rel.err %.1e" % (r, mp.nstr(above, 12), mp.nstr(f_above, 12),
          abs(above-f_above)/abs(f_above)))
    print("        -i0: direct %s  formula %s  rel.err %.1e" % (mp.nstr(below, 12), mp.nstr(f_below, 12),
          abs(below-f_below)/abs(f_below)))
    # jump
    jump = above - below
    print("        jump = %s   2i gamma*(r) sin(2 pi r) = %s" % (mp.nstr(jump, 10), mp.nstr(2j*gs(r)*mp.sin(2*mp.pi*r), 10)))
print("gamma*(1) =", gs(1), " sqrt(2 pi)/e =", mp.sqrt(2*mp.pi)/mp.e)
print("1/gamma*(1) via inv_gs =", inv_gs(1))

section("2. Liouville surrogate F_L: F_L(1), sigma_0, F_L'(sigma_0), bracket, r_0")
N = 100000
d = [mp.mpf(1), -mp.mpf(1)/12, mp.mpf(1)/288, mp.mpf(139)/51840, -mp.mpf(571)/2488320]
lam = [0]*(N+1); lam[1] = 1
for n in range(2, N+1):
    lam[n] = lam[n//2]*(-1 if n % 2 == 0 else 1) if False else 0
# sieve for lambda and Omega
omp = [0]*(N+1); lam = [1]*(N+1)
for p in range(2, N+1):
    if omp[p] == 0:
        for k in range(p, N+1, p):
            m = k
            while m % p == 0:
                omp[k] += 1; m //= p
for n in range(2, N+1):
    lam[n] = -1 if omp[n] % 2 else 1
e = [mp.mpf(1)/gs(n) - 1 + mp.mpf(1)/(12*n) for n in range(1, N+1)]
def EL(sig, der=False):
    s = mp.mpf(0)
    for n in range(1, N+1):
        term = lam[n]*mp.power(n, -sig)*e[n-1]
        s += term*(-mp.log(n)) if der else term
    return s  # tail |sum_{n>N}| <= N^{-sigma-1}/(96(sigma+1)) ~ 5e-14, negligible at this precision
def FL(sig, der=False):
    if not der:
        if sig == 1:
            return EL(1)
        return mp.zeta(2*sig)/mp.zeta(sig) - mp.mpf(1)/12*mp.zeta(2*sig+2)/mp.zeta(sig+1) + EL(sig)
    zp = mp.diff(lambda s: mp.zeta(2*s)/mp.zeta(s), sig) if sig != 1 else mp.zeta(2)
    gp = mp.diff(lambda s: mp.zeta(2*s+2)/mp.zeta(s+1), sig)
    return zp - mp.mpf(1)/12*gp + EL(sig, True)
print("F_L(1) = R_L(1) =", mp.nstr(FL(1), 20), " (text: in [-0.050069398299, -0.050069398297])")
print("  tail bound N^-2/(96*2) =", mp.nstr(N**-2/192, 5))
sig0 = mp.findroot(FL, 1.0326)
print("sigma_0 =", mp.nstr(sig0, 18), " (text 1.032619478355876)")
print("eps = sigma_0 - 1 =", mp.nstr(sig0-1, 12), " (text 0.03261948...)")
v = FL(sig0, True)
print("F_L'(sigma_0) =", mp.nstr(v, 12), " (text in [1.453040, 1.454258]; script 1.4538448)")
C = Fraction(277191681, 2**28); L = C - Fraction(1, 2**28); U = C + Fraction(1, 2**28)
print("C = %.12f  L = %.12f  U = %.12f   (text bracket 1.032619476318 < s0 < 1.032619483768)" % (float(C), float(L), float(U)))
print("sigma_0 in (L,U):", float(L) < float(sig0) < float(U), " sigma_0 vs C: ", mp.nstr(sig0 - mp.mpf(C.numerator)/C.denominator, 5))
print("F_L(L) =", mp.nstr(FL(mp.mpf(L.numerator)/L.denominator), 10), " F_L(U) =", mp.nstr(FL(mp.mpf(U.numerator)/U.denominator), 10))
r0 = v*(sig0-1)**3/500
print("r_0 = F_L' eps^3/500 =", mp.nstr(r0, 10), " < 1.01e-7 :", r0 < mp.mpf('1.01e-7'))
print("x = e r0/eps =", mp.nstr(mp.e*r0/(sig0-1), 10), " < 1/2")
print("119/250000 < 1/2000 :", mp.mpf(119)/250000 < mp.mpf(1)/2000, " 119/250000=", mp.mpf(119)/250000, " 1/2000=", mp.mpf(1)/2000)
print("Taylor bound: 16 e^2 =", mp.nstr(16*mp.e**2, 6), " < 119")
# is F_L > 0 on (sigma_0, inf)?  numerical grid
mins = (mp.inf, None)
for k in range(0, 400):
    s = sig0 + mp.mpf(10)**-7 + (mp.mpf(10) - sig0)*mp.mpf(k)/399
    val = FL(s)
    if val < mins[0]: mins = (val, s)
print("min of F_L on grid (sigma_0+1e-7, 10]:", mp.nstr(mins[0], 10), "at sigma =", mp.nstr(mins[1], 8))
# F_L' sign on [1.03,10]
neg = [(s, FL(s, True)) for s in [1.03 + mp.mpf(k)*mp.mpf('0.01') for k in range(0, 900)] if FL(s, True) <= 0]
print("number of grid points in [1.03, 12] with F_L' <= 0:", len(neg), neg[:3])
print("F_L' on [1.03,12]: min", mp.nstr(min(FL(s, True) for s in [1.03 + mp.mpf(k)*mp.mpf('0.01') for k in range(0, 970)]), 8))
# for sigma in [1, 1.0326): F_L(1)<0, F_L(sigma_0)=0: sign changes?
sigs = [1 + mp.mpf(k)*mp.mpf('0.0005') for k in range(0, 66)]
vals = [FL(s) for s in sigs]
sc = sum(1 for a, b in zip(vals, vals[1:]) if a*b < 0)
print("sign changes of F_L on [1,1.0325] grid:", sc, " values at 1.0,1.01,1.02,1.03:", [mp.nstr(x, 8) for x in (FL(1), FL(1.01), FL(1.02), FL(1.03))])

section("3. lem:bohr-apollonius: P(sigma), A(sigma), lambda_sigma, M_sigma, rho_-(s_p) identity")
def primes_upto(n):
    return list(sp.primerange(2, n+1))
PR = primes_upto(10**6)
def P(sig): return mp.fsum([mp.mpf(p)**(-sig) for p in PR])
def A(sig): return mp.fsum([mp.asin(mp.mpf(p)**(-sig)) for p in PR])
for sig in [mp.mpf('1.5'), mp.mpf('1.25')]:
    print("sigma=%s  P=%s  A=%s  A<pi/2: %s" % (sig, mp.nstr(P(sig), 10), mp.nstr(A(sig), 10), A(sig) < mp.pi/2))
print("P(3/2) text 0.8496...;  P(5/4) text 1.3436...; zeta(3)/zeta(3/2) =", mp.nstr(mp.zeta(3)/mp.zeta(mp.mpf(1.5)), 12), "(text 0.460139...)")
print("zeta(5/2)/zeta(5/4) =", mp.nstr(mp.zeta(mp.mpf('2.5'))/mp.zeta(mp.mpf('1.25')), 10), "(text 0.2919...)")
def Xi(sig, lam_):
    return mp.fsum([mp.asin(lam_*mp.mpf(p)**(-sig)/mp.sqrt(1+lam_**2)) for p in PR])
def Mfun(sig, lam_):
    return mp.fprod([(mp.sqrt(1+lam_**2)/(mp.sqrt(1+lam_**2*(1-mp.mpf(p)**(-2*sig)))+mp.mpf(p)**(-sig))) for p in PR])/mp.sqrt(1+lam_**2)
lam54 = mp.findroot(lambda l: Xi(mp.mpf('1.25'), l) - mp.atan(l), 3.8)
print("lambda_5/4 =", mp.nstr(lam54, 12), " (text 3.82416...)", " M_5/4 =", mp.nstr(Mfun(mp.mpf('1.25'), lam54), 12), " (text 0.20586...)")
# rho_-(s_p) identity:  rho_-(s_p) = sqrt(1+L^2)/(sqrt(1+L^2(1-x^2))+x)
x = mp.mpf(2)**(-mp.mpf('1.25')); L_ = lam54
sp_ = mp.asin(L_*x/mp.sqrt(1+L_**2))
rho_minus = (mp.cos(sp_) - mp.sqrt(x**2 - mp.sin(sp_)**2))/(1 - x**2)
print("rho_-(s_p) direct =", mp.nstr(rho_minus, 15), " closed form =", mp.nstr(mp.sqrt(1+L_**2)/(mp.sqrt(1+L_**2*(1-x**2))+x), 15))
# l' and l'' formulas
r = mp.mpf('0.3'); s = mp.mpf('0.2')
l = lambda s: mp.log((mp.cos(s) - mp.sqrt(r**2 - mp.sin(s)**2))/(1 - r**2))
print("l'(s) numeric =", mp.nstr(mp.diff(l, s), 12), " formula sin s/sqrt(r^2-sin^2 s) =", mp.nstr(mp.sin(s)/mp.sqrt(r**2 - mp.sin(s)**2), 12))
print("l''(s) numeric =", mp.nstr(mp.diff(l, s, 2), 12), " formula r^2 cos s/(r^2-sin^2 s)^{3/2} =", mp.nstr(r**2*mp.cos(s)/(r**2 - mp.sin(s)**2)**mp.mpf('1.5'), 12))
print("l'' - cos s/(r(1-sin^2 s/r^2)^{3/2}) =", mp.nstr(r**2*mp.cos(s)/(r**2 - mp.sin(s)**2)**mp.mpf('1.5') - mp.cos(s)/(r*(1 - mp.sin(s)**2/r**2)**mp.mpf('1.5')), 5))
print("l(0) = -log(1+r)?", mp.nstr(l(0) + mp.log(1+r), 5), " l''(0) = 1/r ?", mp.nstr(r**2/(r**2)**mp.mpf('1.5'), 8), mp.nstr(1/r, 8))
# certificate value with exact P, A via Mobius series
Pexact = lambda sig: mp.fsum([mp.mpf(mu)*mp.zeta(sig*k) for k in range(1, 60) for mu in [mp.mobius(k)]])
Aexact = lambda sig: mp.fsum([mp.fsum([mp.mpf(sp.factorial(2*j-1))/mp.mpf(sp.factorial(2)**(2*j-1)*sp.factorial(j)*sp.factorial(j-1) if j > 1 else 1)*(mp.mpf(p)**(-sig*(2*j+1))) for p in PR[:20000]]) for j in range(0, 3)])
P54 = Pexact(mp.mpf('1.25')); A54 = Aexact(mp.mpf('1.25'))
print("P(5/4) Mobius-series =", mp.nstr(P54, 15), "  A(5/4) approx =", mp.nstr(A54, 12), " (v03 exact: 1.343564570250944, 1.36040188655166)")
cert = mp.zeta(mp.mpf('2.5'))/mp.zeta(mp.mpf('1.25'))*mp.exp(A54**2/(2*P54))*mp.cos(A54)
print("certificate =", mp.nstr(cert, 15), " (text 0.12140188...)")
Pf = mp.mpf('1.3436')
print("f'(S) check: f = e^{S^2/2P} cos S;  f' numeric vs e^{..}cos S (S/P - tan S):")
for S in [mp.mpf('0.3'), mp.mpf('1.0'), mp.mpf('1.36')]:
    f = lambda S: mp.exp(S**2/(2*P54))*mp.cos(S)
    print("   S=%s  f' num=%s  formula=%s  S/P - tan S=%s" % (S, mp.nstr(mp.diff(f, S), 12), mp.nstr(f(S)*(S/P54 - mp.tan(S)), 12), mp.nstr(S/P54 - mp.tan(S), 8)))
print("A(5/4) < pi/2:", A54 < mp.pi/2, "  P(5/4) > 1:", P54 > 1)
# min over sampled t of Re zeta(5/4 - it) >= M?
mn = mp.inf
for k in range(0, 3000):
    t = mp.mpf(k)*mp.mpf('0.37') + mp.mpf(k)**2*mp.mpf('0.0013')
    val = mp.re(mp.zeta(mp.mpf('1.25') - 1j*t))
    if val < mn: mn = val
print("min over 3000 sampled t of Re zeta(5/4 - it):", mp.nstr(mn, 10), " >= M_5/4 =", mn >= Mfun(mp.mpf('1.25'), lam54))
mn = mp.inf
for k in range(0, 3000):
    t = mp.mpf(k)*mp.mpf('0.37') + mp.mpf(k)**2*mp.mpf('0.0013')
    val = mp.re(mp.zeta(mp.mpf('1.5') - 1j*t))
    if val < mn: mn = val
print("min over sampled t of Re zeta(3/2 - it):", mp.nstr(mn, 10), " vs zeta(3)/zeta(3/2) =", mp.nstr(mp.zeta(3)/mp.zeta(mp.mpf('1.5')), 10))

section("4. thm:E-nonvanishing constants: M, |J'| bound, c_A, E(1/4), 12 c_zeta0, grid min")
def integrand_M(r): return 2*r**(-mp.mpf('1.25'))*gs(r)*abs(mp.sin(mp.pi*r))
M = mp.quad(integrand_M, [0, mp.mpf('0.5'), 1, 2, 5, 20, 100, 400])
print("M = 2 Int r^{-5/4} gamma*(r)|sin pi r| =", mp.nstr(M, 10), " (v04: 16.4044)")
print("  sub-bounds: 8e^{1/12} =", mp.nstr(8*mp.e**(mp.mpf(1)/12), 6), "<9 ;", " 8e 2^{3/2}(2^{1/4}-1)/sqrt(2pi) =", mp.nstr(8*mp.e*2**mp.mpf('1.5')*(2**mp.mpf('0.25')-1)/mp.sqrt(2*mp.pi), 6), "<5 ;",
      " 4 sqrt(2pi) 2^{-1/4} e^{1/2+1/e} =", mp.nstr(4*mp.sqrt(2*mp.pi)*2**(-mp.mpf('0.25'))*mp.e**(mp.mpf('0.5')+1/mp.e), 6), "<21")
Jp_bound = mp.quad(lambda r: r**(-mp.mpf('1.25'))*abs(mp.log(r))/gs(r), [0, mp.mpf('0.5'), 1, 2, 10, 100])
print("Int r^-5/4 |log r|/gamma*(r) =", mp.nstr(Jp_bound, 10), " <= 16+16 sqrt(2pi) =", mp.nstr(16 + 16*mp.sqrt(2*mp.pi), 6))
print("-zeta'(5/4) =", mp.nstr(-mp.diff(mp.zeta, mp.mpf('1.25')), 10), "<16 ; sum (1-1/g*) log n n^-5/4 =", mp.nstr(mp.nsum(lambda n: (1-1/gs(n))*mp.log(n)*n**(-mp.mpf('1.25')), [1, mp.inf]), 10), "<0.05")
tot = 16 + mp.mpf('0.05') + 16 + 16*mp.sqrt(2*mp.pi)
print("sqrt(2pi)|E'| <", mp.nstr(tot, 8), "< 73.2 :", tot < mp.mpf('73.2'), " 73.2/sqrt(2pi) =", mp.nstr(mp.mpf('73.2')/mp.sqrt(2*mp.pi), 8), "<= 30")
cA = mp.nsum(lambda n: n**(-mp.mpf('1.25'))*(1-1/gs(n)), [1, mp.inf])
print("c_A =", mp.nstr(cA, 12), " <= 0.1155 :", cA <= mp.mpf('0.1155'), " 0.1214-0.1155-0.00291 =", mp.mpf('0.1214')-mp.mpf('0.1155')-mp.mpf('0.00291'))
print("36 e^{-3 pi} =", mp.nstr(36*mp.e**(-3*mp.pi), 12), "< 0.00291")
print("(1/pi) log(36/0.088) =", mp.nstr(mp.log(36/mp.mpf('0.088'))/mp.pi, 8), "(text 1.9143)")
# E(1/4) via zeta + R - J with J = Int x^{s-3/2}/gamma*(x) dx
def J(s):
    return mp.quad(lambda x: x**(s-mp.mpf('1.5'))/gs(x), [0, mp.mpf('0.25'), mp.mpf('0.5'), 1, 2, 5, 20, 100])
def Rfun(s):
    return -mp.mpf(1)/12*mp.zeta(s+1) + mp.nsum(lambda n: n**(-s)*e[n-1] if n-1 < N else mp.mpf(0), [1, N])
def E(s):
    return (mp.zeta(mp.mpf('1.5')-s) + Rfun(mp.mpf('1.5')-s) - J(s))/mp.sqrt(2*mp.pi)
E14 = E(mp.mpf('0.25'))
print("E(1/4) =", mp.nstr(E14, 16), " (v04: -2.838983871537)")
print("sqrt(2pi) E(1/4) lower bound 0.1214-0.1155-M =", mp.nstr(mp.mpf('0.1214')-mp.mpf('0.1155')-M, 8), " (true Re part =", mp.nstr(mp.sqrt(2*mp.pi)*E14, 10), ")")
cz0 = mp.zeta(0) - mp.euler/12 + mp.nsum(lambda n: e[n-1] if n-1 < N else 0, [1, N])
print("c_zeta,0 = -1/2 - gamma/12 + sum e(n) =", mp.nstr(cz0, 18), " (text -0.5398928156574044) ; 12c =", mp.nstr(12*cz0, 18), " (text -6.478713787888853)")
# residue of zeta_* at 0 via J=1 representation
print("residue check: d_0 zeta(s) + d_1 zeta(s+1) + sum n^-s e_1(n): 1/s coefficient = d_1 = -1/12 ->", -mp.mpf(1)/12)
# grid of |E(1/4+it)| floating point
vals = []
for k in [0, 100, 200, 300, 400, 500, 600]:
    t = mp.mpf(k)/200
    vals.append((t, abs(E(mp.mpf('0.25')+1j*t))))
for t, v in vals: print("   t=%s |E|=%s" % (mp.nstr(t, 6), mp.nstr(v, 12)))
print("covering: 0.24 - 30*0.005/2 =", mp.mpf('0.24') - 30*mp.mpf('0.005')/2, "; 0.2476002 - 0.075 =", mp.mpf('0.2476002') - mp.mpf('0.075'), "; 0.2781045-0.075 =", mp.mpf('0.2781045')-mp.mpf('0.075'))

section("5. thm:Theta-exext Step 2: coefficients a(n), expansion, eq:U0, eq:T-bound, C_H, M_2(1), pM_p(1)")
w = [None] + [1/gs(n) for n in range(1, N+1)]
a = [None] + [12*(1-w[n]) - mp.mpf(1)/n for n in range(1, N+1)]
for n in [1, 2, 3, 10]:
    approx = 1/(24*mp.mpf(n)**2) + mp.mpf(139)/(4320*mp.mpf(n)**3)
    print("-a(%d) = %s   1/(24n^2)+139/(4320n^3) = %s   eps_n = %s  bounds (-1/360n^4-1/105n^5, 1/41472n^4+1/8640n^5) = (%s, %s)" % (
        n, mp.nstr(-a[n], 12), mp.nstr(approx, 10), mp.nstr(-a[n]-approx, 8), mp.nstr(-1/(360*mp.mpf(n)**4)-1/(105*mp.mpf(n)**5), 8), mp.nstr(1/(41472*mp.mpf(n)**4)+1/(8640*mp.mpf(n)**5), 8)))
print("a(1) =", mp.nstr(a[1], 12), " (text -0.0656...)  check 12(1-sqrt(2pi)/e)-1 =", mp.nstr(12*(1-mp.sqrt(2*mp.pi)/mp.e)-1, 12))
mu = [0]*(N+1)
# mobius sieve
mu = [1]*(N+1); mu[0] = 0
is_comp = [False]*(N+1)
for i in range(2, N+1):
    if not is_comp[i]:
        for k in range(i, N+1, i): is_comp[k] = True; mu[k] *= -1
        for k in range(i*i, N+1, i*i): mu[k] = 0
b = [mp.mpf(0)]*(N+1)
# b = a * (mu/id):  b(n) = sum_{d m = n} a(d) mu(m)/m
for d in range(1, N+1):
    ad = a[d]
    if ad == 0: continue
    for m in range(1, N//d + 1):
        if mu[m]:
            b[d*m] += ad*mu[m]/m
c = [mp.mpf(1)/24, mp.mpf(139)/4320, mp.mpf(1)/360, mp.mpf(1)/105]
Z2Z4 = mp.zeta(2)/mp.zeta(4)
U0 = (Z2Z4-1)*abs(a[1]) + Z2Z4*mp.fsum([c[j-1]*(mp.zeta(j+2)-1) for j in range(1, 5)])
print("U0 bound =", mp.nstr(U0, 8), "<0.052 :", U0 < mp.mpf('0.052'), "  actual sum_{n>=2}|b(n)|/n =", mp.nstr(mp.fsum([abs(b[n])/n for n in range(2, N+1)]), 10))
F_s = lambda s: mp.nsum(lambda q: 1/(mp.mpf(q)**s-1), PR)
G2 = mp.nsum(lambda q: 1/(mp.mpf(q)**2+1), PR)
print("G_2 =", mp.nstr(G2, 8), " (text 0.3891...)  F_3,F_4,F_5,F_6 =", [mp.nstr(F_s(s), 6) for s in [3, 4, 5, 6]], " (text 0.1941, 0.0813, 0.0368, 0.0173)")
TB = mp.fsum([abs(b[n])/n*omp[n] for n in range(2, N+1)])
Tbound = abs(a[1])*Z2Z4*G2 + Z2Z4*mp.fsum([c[j-1]*(mp.zeta(j+2)*F_s(j+2) + G2*(mp.zeta(j+2)-1)) for j in range(1, 5)])
print("T bound =", mp.nstr(Tbound, 8), "<0.066 :", Tbound < mp.mpf('0.066'), "  actual T_B =", mp.nstr(TB, 8))
UB = abs(1 + a[1]) + mp.fsum([abs(b[n])/n for n in range(2, N+1)])
Bl = (1 + a[1]) + mp.fsum([b[n]*lam[n]/n for n in range(2, N+1)])
print("U_B =", mp.nstr(UB, 8), "<0.987 ;  B_lambda(1) =", mp.nstr(Bl, 8), ">0.882 ;  b_1 = 1+a(1) =", mp.nstr(1+a[1], 8))
print("C_H bound 2(0.987+0.066)/0.882^2 =", mp.nstr(2*(mp.mpf('0.987')+mp.mpf('0.066'))/mp.mpf('0.882')**2, 8), "< 2.71")
# M_p(1) = sum |b(n)| Omega(n) v_p(n) / n
for p in [2, 3]:
    Mp = mp.mpf(0)
    for n in range(p, N+1, p):
        m = n; vp = 0
        while m % p == 0: vp += 1; m //= p
        Mp += abs(b[n])/n*omp[n]*vp
    print("M_%d(1) (n<=%d) = %s ;  p M_p(1) = %s  (text: M_2(1)<0.0217, pM_p(1)<0.086)" % (p, N, mp.nstr(Mp, 10), mp.nstr(p*Mp, 10)))
# A_0, A_1
A0 = mp.fprod([1 + mp.mpf(q)**(-2) for q in PR if q % 2 == 1])
A1 = A0*mp.nsum(lambda q: 1/(mp.mpf(q)**2+1), [q for q in PR if q % 2 == 1])
print("A_0 =", mp.nstr(A0, 8), "(text 1.2159)  A_1 =", mp.nstr(A1, 8), "(text 0.2299)")
# check identity Z_chi = zeta_chi (1 - H_chi) numerically for chi = lambda at sigma = 2
sig = mp.mpf(2)
Zc = mp.fsum([w[n]*lam[n]*n**(-sig) for n in range(1, N+1)])
zc = mp.zeta(2*sig)/mp.zeta(sig)
Bc = 1 + mp.fsum([b[n]*lam[n]*n**(-sig) for n in range(1, N+1)])
Hc = mp.mpf(1)/12*mp.zeta(2*sig+2)/mp.zeta(2*sig+1)*Bc
print("Z_lambda(2) direct =", mp.nstr(Zc, 12), " zeta_lambda(1-H) =", mp.nstr(zc*(1-Hc), 12))
print("w_n = 1 - (1/n + a(n))/12 check n=5:", mp.nstr(1 - (mp.mpf(1)/5 + a[5])/12 - w[5], 5))
print("Gain/loss coefficients: g(1/3)-1/3 =", mp.nstr(1/(mp.mpf(4)/3)**2 - mp.mpf(1)/3, 8), "= 11/48 :", 1/(mp.mpf(4)/3)**2 - mp.mpf(1)/3 == mp.mpf(11)/48,
      " g(1/2)-1/2 g(1/4) =", mp.nstr(1/(mp.mpf('1.5'))**2 - mp.mpf('0.5')/(mp.mpf('1.25')**2), 8), "= 28/225 :", abs(1/(mp.mpf('1.5'))**2 - mp.mpf('0.5')/(mp.mpf('1.25')**2 - 0) - mp.mpf(28)/225) < mp.mpf('1e-25'))
print("2.71*0.0217 =", 2.71*0.0217, " 28/225 =", 28/225, " 1.36*0.086 =", 1.36*0.086, " 11/48 =", 11/48)
print("(1+x)/(1-x)^2 at x=1/27:", (1+1/27)/(1-1/27)**2, " 756/676 =", 756/676, " 1/(1-x) =", 27/26)
# E_p^{(j)} identity check for p=3, j=1
print("756/676+27/26*(F_3+G_2) =", mp.nstr(mp.mpf(756)/676 + mp.mpf(27)/26*(F_s(3)+G2), 8))
print("total time done")
