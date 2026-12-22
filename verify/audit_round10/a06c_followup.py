# Follow-up to a06_ch2_lines1_259.py: corrected Phi quadrature (u in (0,1] via u=e^{-T},
# u in [1,inf) directly), dj-asym loop from j=2, M_m tail with the correct Stirling constant.
# Read-only; mpmath/sympy only.
import sys, time
sys.stdout.reconfigure(encoding="utf-8")
import mpmath as mp
import sympy as sp
from fractions import Fraction
t0 = time.time()
def say(*a):
    print(*a); sys.stdout.flush()

# exact C[n]
NMAX = 12
C = [Fraction(0)]*(NMAX+1); C[0] = Fraction(1)
for n in range(1, NMAX+1):
    s_ = sum(C[k]*C[n-k]/(k+1) for k in range(1, n))
    C[n] = Fraction(n+1, n+2)*(C[n-1]/n - s_)
def Cn(n): return mp.mpf(C[n].numerator)/C[n].denominator
def gstar_inv(n):
    return mp.exp(mp.mpf('0.5')*mp.log(2*mp.pi*n) + n*mp.log(n) - n - mp.loggamma(n+1))
def a_n(n): return mp.exp((n-1)*mp.log(n) - n - mp.loggamma(n+1))

mp.mp.dps = 30
say("=== E (corrected tail constant 1/sqrt(2 pi)). M_m = sum a_n n^-m ===")
Mtext = [Fraction(1), Fraction(1,2), Fraction(5,12), Fraction(7,18), Fraction(1631,4320), Fraction(96547,259200)]
for m in range(0, 4):
    Nn = 100000
    Mn = mp.fsum([a_n(n)*mp.power(n, -m) for n in range(1, Nn+1)])
    tail = (1/mp.sqrt(2*mp.pi))*(2*mp.power(Nn, -mp.mpf(1)/2 - m)/(1+2*m) - mp.mpf(1)/12*2*mp.power(Nn, -mp.mpf(3)/2 - m)/(3+2*m))
    Mt = mp.mpf(Mtext[m].numerator)/Mtext[m].denominator
    say(f"  m={m}: partial {mp.nstr(Mn, 12)} + tail {mp.nstr(tail, 6)} = {mp.nstr(Mn+tail, 12)}   text {mp.nstr(Mt, 12)}   rel diff {mp.nstr(abs(Mn+tail-Mt)/Mt, 2)}")
say(f"  [time {time.time()-t0:.0f}s]")

say("\n=== H (corrected). E(s) = Gamma(s) Phi(s)/(2 pi i)  vs  zst(3/2-s)/sqrt(2pi) - int_0^inf j_s  and the Abel-Plana middle expression ===")
mp.mp.dps = 40
def Phi(s):
    f = lambda u: (1 + u + mp.log(u) + 1j*mp.pi)**(-s) - (1 + u + mp.log(u) - 1j*mp.pi)**(-s)
    g = lambda T: mp.exp(-T)*f(mp.exp(-T))        # u in (0,1]  <->  T in [0,inf)
    I1 = mp.quad(g, [0, 1, 5, 20, 100, mp.inf])
    I2 = mp.quad(f, [1, 2, 5, 20, 100, mp.inf])
    return I1 + I2, I1, I2
def h(w): return -w - mp.log(1-w)
def G(s): return mp.quad(lambda w: h(w)**(s - mp.mpf('1.5')), [0, mp.mpf('0.5'), mp.mpf('0.9'), 1])
def zst_sigma(sig):   # Re sig > 1 via prop:zst-G
    return mp.sqrt(2*mp.pi)/mp.gamma(sig - mp.mpf('0.5'))*G(sig)
def j_s(x, s): return mp.exp((x - 1 + s)*mp.log(x) - x - mp.loggamma(x + 1))
def int_j(s): return mp.quad(lambda x: j_s(x, s), [0, mp.mpf('0.5'), 1, 5, 20, mp.inf])
def E_form1(s): return mp.gamma(s)*Phi(s)[0]/(2j*mp.pi)
def E_form2(s): return zst_sigma(mp.mpf('1.5') - s)/mp.sqrt(2*mp.pi) - int_j(s)/mp.sqrt(2*mp.pi)
def E_ap(s):
    core = lambda t: (j_s(1 + 1j*t, s) - j_s(1 - 1j*t, s))/(mp.exp(2*mp.pi*t) - 1)
    return 1/(2*mp.e) + 1j*mp.quad(core, [0, mp.mpf('0.5'), 2, 10, mp.inf]) - mp.quad(lambda x: j_s(x, s), [0, 1])
# the plain sum sum_n j_s(n) and int_0^inf j_s for the strip 0<s<1/2
def E_sum(s):
    N = 200000
    S = mp.fsum([j_s(n, s) for n in range(1, N+1)])
    # tail ~ (1/sqrt(2pi)) sum_{n>N} n^{s-3/2} ~ (1/sqrt(2pi)) N^{s-1/2}/(1/2-s)
    S += (1/mp.sqrt(2*mp.pi))*mp.power(N, s - mp.mpf('0.5'))/(mp.mpf('0.5') - s)
    return S - int_j(s)
for s in (mp.mpf('0.3'), mp.mpf('0.45'), mp.mpc('0.25', '0.4'), mp.mpc('0.1', '0.2')):
    a = E_form1(s); b = E_form2(s); c = E_ap(s); d = E_sum(s) if mp.im(s) == 0 else mp.nan
    say(f"  s={mp.nstr(s,8)}:")
    say(f"    Gamma Phi/(2 pi i)                 = {mp.nstr(a,18)}")
    say(f"    zst(3/2-s)/sqrt(2pi) - int j_s     = {mp.nstr(b,18)}   rel diff {mp.nstr(abs(a-b)/abs(a),3)}")
    say(f"    Abel-Plana middle expression        = {mp.nstr(c,18)}   rel diff {mp.nstr(abs(a-c)/abs(a),3)}")
    if mp.im(s) == 0:
        say(f"    sum_n j_s(n) - int_0^inf j_s (direct)= {mp.nstr(d,18)}   rel diff {mp.nstr(abs(a-d)/abs(a),3)}")
say(f"  [time {time.time()-t0:.0f}s]")

say("\n=== I (corrected). E(m), m = 1..6: Gamma(m)Phi(m)/(2 pi i) vs (-1)^m (m-1)! 2^m C[2m-1] ===")
def Res_h(m):
    z = sp.symbols('z'); A = -2/z**2*(z + sp.log(1-z))
    return 2**m*sp.series(A**(-m), z, 0, 2*m).removeO().coeff(z, 2*m-1)
for m in range(1, 7):
    lhs = E_form1(m)
    rhs = (-1)**m*mp.factorial(m-1)*2**m*Cn(2*m-1)
    res = sp.Rational(Res_h(m)); resv = mp.mpf(res.p)/res.q
    say(f"  m={m}: E(m) via Phi = {mp.nstr(lhs,18)} ; closed form = {mp.nstr(rhs,18)} ; (-1)^(m+1) Gamma(m) Res h^(-m) = {mp.nstr((-1)**(m+1)*mp.gamma(m)*resv,18)}  all equal: {abs(lhs-rhs)<mp.mpf('1e-12') and abs(lhs-(-1)**(m+1)*mp.gamma(m)*resv)<mp.mpf('1e-12')}")
say(f"  [time {time.time()-t0:.0f}s]")

say("\n=== J. Theorem thm:dj-asym (d_j from the formal Stirling series at 2600 digits) ===")
JJ = 320
mp.mp.dps = 2600
Lc2 = [mp.mpf(0)]*(JJ+1)
for m in range(1, JJ//2 + 1):
    Lc2[2*m-1] = mp.bernoulli(2*m)/(2*m*(2*m-1))
E2 = [mp.mpf(0)]*(JJ+1); E2[0] = mp.mpf(1)
for n in range(1, JJ+1):
    E2[n] = sum(k*(-Lc2[k])*E2[n-k] for k in range(1, n+1) if Lc2[k] != 0)/n
DJ = [mp.nstr(E2[j], 60) for j in range(JJ+1)]
mp.mp.dps = 50
def djj(j): return mp.mpf(DJ[j])
def asym(j):
    return -(mp.factorial(j)/mp.power(2*mp.pi, j))*(mp.sin(mp.pi*j/2)/(mp.pi*j) + mp.cos(mp.pi*j/2)/(6*j*(j-1)))
for j in (2, 3, 4, 5, 10, 51, 52, 101, 102, 201, 202, 301, 302):
    d_ = djj(j); a_ = asym(j)
    say(f"  j={j:4d}: d_j = {mp.nstr(d_,12)}   asym = {mp.nstr(a_,12)}   ratio d_j/asym = {mp.nstr(d_/a_,8)}")
j = 300
br_true = -djj(j)*mp.power(2*mp.pi, j)/mp.factorial(j)
br_asym = mp.sin(mp.pi*j/2)/(mp.pi*j) + mp.cos(mp.pi*j/2)/(6*j*(j-1))
say(f"  j=300: true bracket {mp.nstr(br_true,12)} vs asymptotic {mp.nstr(br_asym,12)} ; relative error {mp.nstr(abs(br_true-br_asym)/abs(br_asym),3)} (text: 2e-5)")
for j in (299, 301, 303):
    say(f"  odd  j={j}: |d_j| (2 pi)^j / j! * pi j = {mp.nstr(abs(djj(j))*mp.power(2*mp.pi, j)/mp.factorial(j)*mp.pi*j, 10)} (->1)")
for j in (300, 302, 304):
    say(f"  even j={j}: |d_j| (2 pi)^j / j! * 6 j (j-1) = {mp.nstr(abs(djj(j))*mp.power(2*mp.pi, j)/mp.factorial(j)*6*j*(j-1), 10)} (->1)")
say(f"  sign law sgn d_j = (-1)^(floor(j/2)+1) for all 1<=j<={JJ}: {all((1 if djj(j) > 0 else -1) == (-1)**((j//2)+1) for j in range(1, JJ+1))}")
say(f"  [time {time.time()-t0:.0f}s]")

say("\n=== K. growth law |E(m)| ~ sqrt(2) (m-1)! (2 pi)^(-m) m^(-1/2) (ch1 line 729, attributed to thm:dj-asym) ===")
mp.mp.dps = 1500
NC = 2*161 + 1
Cf = [mp.mpf(0)]*(NC+1); Cf[0] = mp.mpf(1)
for n in range(1, NC+1):
    acc = mp.fsum([Cf[k]*Cf[n-k]/(k+1) for k in range(1, n)])
    Cf[n] = mp.mpf(n+1)/(n+2)*(Cf[n-1]/n - acc)
mp.mp.dps = 50
for m in (101, 121, 141, 161):
    Em = (-1)**m*mp.factorial(m-1)*2**m*Cf[2*m-1]
    ratio = abs(Em)/(mp.sqrt(2)*mp.factorial(m-1)*mp.power(2*mp.pi, -m)*mp.power(m, -mp.mpf('0.5')))
    say(f"  m={m}: |E(m)| / [sqrt2 (m-1)! (2pi)^(-m) m^(-1/2)] = {mp.nstr(ratio, 8)}")
for m in (100, 120, 140, 160):
    Em = (-1)**m*mp.factorial(m-1)*2**m*Cf[2*m-1]
    ratio = abs(Em)/(mp.factorial(m-1)*mp.power(2*mp.pi, -m)*mp.power(m, -mp.mpf('0.5')))
    say(f"  m={m}: |E(m)| / [(m-1)! (2pi)^(-m) m^(-1/2)] = {mp.nstr(ratio, 8)}")
# also: |C[2m-1]| (4 pi)^m ~ ?
for m in (101, 121, 141, 161):
    say(f"  m={m}: |C[2m-1]| (4 pi)^m m^(1/2) = {mp.nstr(abs(Cf[2*m-1])*mp.power(4*mp.pi, m)*mp.sqrt(m), 8)}")
say(f"\nTotal time {time.time()-t0:.1f} s")
