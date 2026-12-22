# Audit of ch2_zst.tex lines 1-259 (finite-J representation, E(s), triple unification, d_j asymptotics).
# Read-only: uses mpmath/sympy only; never runs LaTeX.
import sys, time
sys.stdout.reconfigure(encoding="utf-8")
import mpmath as mp
import sympy as sp
from fractions import Fraction

t0 = time.time()
def say(*a):
    print(*a); sys.stdout.flush()

# =============================================================================
# A. d_j as coefficients of 1/Gamma*(z), symbolically (sympy, exact rationals)
# =============================================================================
say("=== A. inverse Stirling coefficients d_j via sympy (exact) ===")
x = sp.symbols('x')   # x = 1/z
K = 8
L = sum(sp.Rational(sp.bernoulli(2*m), (2*m)*(2*m-1)) * x**(2*m-1) for m in range(1, K+1))
ser = sp.series(sp.exp(-L), x, 0, 7).removeO().expand()
d = [sp.Rational(ser.coeff(x, j)) for j in range(7)]
say("  d_0..d_6 =", [str(v) for v in d])
say("  d_1..d_4 match the text:", [d[j] for j in range(1,5)] == [-sp.Rational(1,12), sp.Rational(1,288), sp.Rational(139,51840), -sp.Rational(571,2488320)])
serG = sp.series(sp.exp(L), x, 0, 3).removeO().expand()
say("  Gamma*(z) ~ 1 + s_1/z + s_2/z^2 with s_1 =", serG.coeff(x,1), ", s_2 =", serG.coeff(x,2), " (text: 1/12, 1/288)")

# C[n] by the recursion of Definition def:Cn (exact rationals)
NMAX = 12
C = [Fraction(0)]*(NMAX+1); C[0] = Fraction(1)
for n in range(1, NMAX+1):
    s_ = sum(C[k]*C[n-k]/(k+1) for k in range(1, n))
    C[n] = Fraction(n+1, n+2) * (C[n-1]/n - s_)
say("  C[1..6] =", [str(C[n]) for n in range(1,7)], " text: 2/3,1/12,-2/135,1/864,1/2835,-139/777600")
say("  C[7] =", C[7], " C[8] =", C[8], " C[9] =", C[9], " C[11] =", C[11])
def dfck(j): return Fraction(d[j].p, d[j].q)
def odd_df(j):
    r = 1
    for k in range(1, 2*j, 2): r *= k
    return r
say("  d_j = (-1)^j (2j-1)!! C[2j] for j=1..6:", all(dfck(j) == (-1)**j*odd_df(j)*C[2*j] for j in range(1,7)))
say("  sign law sgn(d_j)=(-1)^(floor(j/2)+1) for j=1..6:", all((1 if dfck(j) > 0 else -1) == (-1)**((j//2)+1) for j in range(1,7)))

# =============================================================================
# B. numeric machinery: d_j (mpmath, high precision), table of 1/Gamma*(n) and n^{-j}
# =============================================================================
JJ = 320
mp.mp.dps = 2600
Lc2 = [mp.mpf(0)]*(JJ+1)
for m in range(1, JJ//2 + 1):
    Lc2[2*m-1] = mp.bernoulli(2*m)/((2*m)*(2*m-1))
E2 = [mp.mpf(0)]*(JJ+1); E2[0] = mp.mpf(1)
for n in range(1, JJ+1):
    E2[n] = sum(k*(-Lc2[k])*E2[n-k] for k in range(1, n+1) if Lc2[k] != 0)/n
DJ = [mp.nstr(E2[j], 60) for j in range(JJ+1)]
mp.mp.dps = 30
def dj(j): return mp.mpf(DJ[j])
say("\n=== B. d_j numeric (j=1..8) ===")
for j in range(1, 9):
    say(f"  d_{j} = {mp.nstr(dj(j), 16)}")

NTAB = 100000
JTAB = 14
say(f"  building table n<={NTAB}, j<={JTAB} ...")
GT = [None]*(NTAB+1)
PT = [None]*(NTAB+1)
for n in range(1, NTAB+1):
    GT[n] = mp.exp(mp.mpf('0.5')*mp.log(2*mp.pi*n) + n*mp.log(n) - n - mp.loggamma(n+1))
    inv = 1/mp.mpf(n); p = mp.mpf(1); row = [mp.mpf(1)]
    for j in range(1, JTAB+1):
        p *= inv; row.append(p)
    PT[n] = row
say(f"  table built in {time.time()-t0:.1f} s")
DJT = [[dj(j) for j in range(J+1)] for J in range(JTAB+1)]
EJ = {}
for J in range(0, JTAB+1):
    djl = DJT[J]
    EJ[J] = [mp.mpf(0)] + [GT[n] - sum(djl[j]*PT[n][j] for j in range(J+1)) for n in range(1, NTAB+1)]
say(f"  e_J table built in {time.time()-t0:.1f} s")

def zst_J(s, J, N=NTAB):
    """finite-J representation eq:zst-J (valid for Re s > -J), partial sum to N (<= NTAB)."""
    s = mp.mpmathify(s)
    tail = mp.fsum([mp.power(n, -s)*EJ[J][n] for n in range(1, N+1)])
    main = sum(dj(j)*mp.zeta(s+j) for j in range(J+1))
    return main + tail

say("\n=== C. eq:zst-J: independence of J (N = 10^5, 30 digits; tail ~ N^{-(sigma+J+1)}) ===")
for s, Js in ((mp.mpf(2), (0, 1, 3)), (mp.mpf('1.5'), (2, 5)), (mp.mpf('0.3'), (2, 4)),
              (mp.mpf('-0.5'), (3, 5)), (mp.mpf('-2.5'), (4, 6)), (mp.mpf('-5.5'), (7, 10)),
              (mp.mpc('0.25', '0.4'), (2, 5)), (mp.mpf('-1.5'), (3, 6))):
    vals = [zst_J(s, J) for J in Js]
    rel = max(abs(vals[i]-vals[0])/max(abs(vals[0]), mp.mpf('1e-30')) for i in range(len(vals)))
    say(f"  s={mp.nstr(s,10):>14}  J={Js}:  {mp.nstr(vals[0], 22)}   max rel diff over J = {mp.nstr(rel,3)}")
s = mp.mpf(2)
partial = mp.fsum([PT[n][2]*GT[n] for n in range(1, NTAB+1)])
full = zst_J(s, 1)
say(f"  s=2: direct partial Dirichlet sum N=1e5 = {mp.nstr(partial, 14)} ; finite-J value = {mp.nstr(full, 14)} ; diff = {mp.nstr(partial-full, 4)} (~ -(1/12)/N = {mp.nstr(-1/(12*NTAB),4)})")

say("\n=== D. constant term c_{zst,0} at s=0 (Theorem thm:zst-J(ii)) ===")
N = NTAB
e1 = EJ[1]
S1 = mp.fsum(e1[1:])
c0 = mp.zeta(0) - mp.euler/12 + S1 + mp.mpf(1)/(288*N)
say(f"  sum_{{n<=N}} e_1(n) = {mp.nstr(S1, 16)} ; tail ~ 1/(288N) = {mp.nstr(1/(288*N), 6)}")
say(f"  c_zst,0 = zeta(0) - gamma/12 + sum e_1(n) = {mp.nstr(c0, 20)}   text: -0.5398928156574044...")
for eps in ('1e-2', '1e-3'):
    e = mp.mpf(eps)
    v = zst_J(e, 1)
    say(f"  zst({eps}) + 1/(12 eps) = {mp.nstr(v + 1/(12*e), 16)}  (-> c_zst,0 + O(eps))")

say("\n=== E. Theorem thm:triple(i): zst(3/2+m) = sqrt(2 pi) M_m and the M_m values ===")
def a_n(n): return mp.exp((n-1)*mp.log(n) - n - mp.loggamma(n+1))
Mtext = [Fraction(1), Fraction(1,2), Fraction(5,12), Fraction(7,18), Fraction(1631,4320), Fraction(96547,259200)]
for m in range(0, 6):
    Nn = NTAB
    Mn = mp.fsum([a_n(n)*PT[n][m] for n in range(1, Nn+1)])
    tail = mp.exp(-1)*(2*mp.power(Nn, -mp.mpf(1)/2 - m)/(1+2*m) - mp.mpf(1)/12*2*mp.power(Nn, -mp.mpf(3)/2 - m)/(3+2*m))
    Mt = mp.mpf(Mtext[m].numerator)/Mtext[m].denominator
    say(f"  m={m}: partial {mp.nstr(Mn, 12)} + tail {mp.nstr(tail, 6)} = {mp.nstr(Mn+tail, 12)}   text {mp.nstr(Mt, 12)}   rel diff {mp.nstr(abs(Mn+tail-Mt)/Mt, 2)}")
for m in (0, 1, 2, 3):
    v = zst_J(mp.mpf('1.5') + m, 2*m + 3)
    Mt = mp.mpf(Mtext[m].numerator)/Mtext[m].denominator
    say(f"  zst(3/2+{m}) = {mp.nstr(v, 18)} ;  sqrt(2 pi) M_{m} = {mp.nstr(mp.sqrt(2*mp.pi)*Mt, 18)}")

say("\n=== F. Proposition prop:zst-G: G(s) = int_0^1 h(w)^(s-3/2) dw ===")
def h(w): return -w - mp.log(1-w)
def G(s):
    return mp.quad(lambda w: h(w)**(s - mp.mpf('1.5')), [0, mp.mpf('0.5'), mp.mpf('0.9'), 1])
for s in (mp.mpf(2), mp.mpf('1.5'), mp.mpf('1.2')):
    lhs = mp.sqrt(2*mp.pi)/mp.gamma(s - mp.mpf('0.5'))*G(s)
    rhs = zst_J(s, 2)
    say(f"  s={s}: sqrt(2pi)/Gamma(s-1/2) G(s) = {mp.nstr(lhs, 20)}")
    say(f"           zst(s) (finite J)           = {mp.nstr(rhs, 20)}   rel diff = {mp.nstr(abs(lhs-rhs)/abs(rhs),3)}")
for m in (0, 1, 2):
    s = mp.mpf('1.5') + m
    val = mp.sqrt(2*mp.pi)*G(s)/mp.factorial(m)
    say(f"  third form at s=3/2+{m}: sqrt(2 pi) G(s)/m! = {mp.nstr(val, 18)}  vs zst(s) = {mp.nstr(zst_J(s, 2*m+3), 18)}")
s = mp.mpf('2.3')
lhs = mp.sqrt(2*mp.pi)/mp.gamma(s - mp.mpf('0.5'))*G(s)
rhs3 = -mp.sqrt(2/mp.pi)*mp.gamma(mp.mpf('1.5') - s)*mp.cos(mp.pi*s)*G(s)
say(f"  s=2.3: first form {mp.nstr(lhs,20)} ; third form {mp.nstr(rhs3,20)} ; rel diff {mp.nstr(abs(lhs-rhs3)/abs(lhs),3)}")
mp.mp.dps = 50
for m in (0, 2):
    s = mp.mpf('1.5') + m + mp.mpf('1e-20')
    say(f"  Gamma(3/2-s)cos(pi s) at s=3/2+{m}+1e-20: {mp.nstr(mp.gamma(mp.mpf('1.5')-s)*mp.cos(mp.pi*s),8)}  (text: -pi/m! = {mp.nstr(-mp.pi/mp.factorial(m),8)})")
mp.mp.dps = 30

say("\n=== G. Lemma lem:zst-hadamard / Remark rem:rho-Cn: local expansion of rho(t) ===")
def rho(t):
    W = mp.lambertw(-mp.exp(-1 - t))
    return -W/(1+W)
def Cn(n): return mp.mpf(C[n].numerator)/C[n].denominator
for t in (mp.mpf('1e-2'), mp.mpf('1e-3'), mp.mpf('1e-4')):
    u = mp.sqrt(2*t)
    r = rho(t) - 1/u + mp.mpf(2)/3
    series6 = sum((-1)**j*Cn(j)*u**(j-1) for j in range(0, 6))
    say(f"  t={mp.nstr(t,4)}: rho={mp.nstr(rho(t),15)}  series(j<=5)={mp.nstr(series6,15)}  rho-1/u+2/3={mp.nstr(r,8)}  r/u={mp.nstr(r/u,6)} (->1/12)")
t = mp.mpf('0.3'); w = 1 + mp.lambertw(-mp.exp(-1-t))
say(f"  t=0.3: h(1+W_0(-e^(-1-t))) = {mp.nstr(h(w),15)}  (should be 0.3);  1/w-1 = {mp.nstr(1/w-1,15)}  rho = {mp.nstr(rho(t),15)}")
say("  sum n a_n e^{-n t} (nsum) vs rho(0.3):", mp.nstr(mp.nsum(lambda n: n*a_n(n)*mp.exp(-n*t), [1, mp.inf]), 15))

say("\n=== H. eq:E-def / eq:E-ramanujan: E(s) = Gamma(s) Phi(s)/(2 pi i) vs the Abel-Plana / zst form ===")
def Phi(s):
    f = lambda u: (1 + u + mp.log(u) + 1j*mp.pi)**(-s) - (1 + u + mp.log(u) - 1j*mp.pi)**(-s)
    g = lambda T: mp.exp(-T)*f(mp.exp(-T))       # u = e^{-T}
    return mp.quad(g, [0, 1, 5, 20, 100, mp.inf])
def j_s(x, s):
    return mp.exp((x - 1 + s)*mp.log(x) - x - mp.loggamma(x + 1))
def int_j(s):
    return mp.quad(lambda x: j_s(x, s), [0, mp.mpf('0.5'), 1, 5, 20, mp.inf])
def E_form1(s): return mp.gamma(s)*Phi(s)/(2j*mp.pi)
def E_form2(s): return zst_J(mp.mpf('1.5') - s, 4)/mp.sqrt(2*mp.pi) - int_j(s)/mp.sqrt(2*mp.pi)
def E_ap(s):
    core = lambda t: (j_s(1 + 1j*t, s) - j_s(1 - 1j*t, s))/(mp.exp(2*mp.pi*t) - 1)
    return 1/(2*mp.e) + 1j*mp.quad(core, [0, mp.mpf('0.5'), 2, 10, mp.inf]) - mp.quad(lambda x: j_s(x, s), [0, 1])
for s in (mp.mpf('0.3'), mp.mpf('0.45'), mp.mpc('0.25', '0.4'), mp.mpc('0.1', '0.2')):
    a = E_form1(s); b = E_form2(s); c = E_ap(s)
    say(f"  s={mp.nstr(s,8)}: Gamma Phi/(2 pi i) = {mp.nstr(a,18)}")
    say(f"              zst(3/2-s)/sqrt(2pi) - int j = {mp.nstr(b,18)}   rel diff {mp.nstr(abs(a-b)/abs(a),3)}")
    say(f"              Abel-Plana middle expr           = {mp.nstr(c,18)}   rel diff {mp.nstr(abs(a-c)/abs(a),3)}")

say("\n=== I. Theorem thm:triple(ii): E(m) = (-1)^m (m-1)! 2^m C[2m-1] for m = 1..6 ===")
def Res_h(m):
    z = sp.symbols('z'); A = -2/z**2*(z + sp.log(1-z))
    return 2**m*sp.series(A**(-m), z, 0, 2*m).removeO().coeff(z, 2*m-1)
for m in range(1, 7):
    lhs = E_form1(m)
    rhs = (-1)**m*mp.factorial(m-1)*2**m*Cn(2*m-1)
    res = sp.Rational(Res_h(m))
    resv = mp.mpf(res.p)/res.q
    say(f"  m={m}: E(m) via Phi = {mp.nstr(lhs,18)} ; (-1)^m (m-1)! 2^m C[2m-1] = {mp.nstr(rhs,18)} ; -Gamma(m) Res h^(-m) = {mp.nstr(-mp.gamma(m)*resv,18)}")
say("  exact: E(2) =", Fraction(4)*C[3], " E(3) =", Fraction(-16)*C[5], " E(4) =", Fraction(96)*C[7], " E(5) =", Fraction(-768)*C[9], " E(6) =", Fraction(1152)*C[11])
say("  text:   E(2) = -8/135, E(3) = -16/2835, E(4) = 32/8505, E(5) = 17984/12629925")
for m in (2, 3, 4):
    v = zst_J(mp.mpf('1.5') - m, 2*m + 4)
    say(f"  zst(3/2-{m}) = {mp.nstr(v,18)} ; sqrt(2 pi)/2 E({m}) = {mp.nstr(mp.sqrt(2*mp.pi)/2*E_form1(m),18)}")

say("\n=== J. Theorem thm:dj-asym ===")
def djj(j): return mp.mpf(DJ[j])
def asym(j):
    return -(mp.factorial(j)/mp.power(2*mp.pi, j))*(mp.sin(mp.pi*j/2)/(mp.pi*j) + mp.cos(mp.pi*j/2)/(6*j*(j-1)))
for j in (1, 2, 3, 4, 5, 10, 51, 52, 101, 102, 201, 202, 301, 302):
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
say(f"  sign law sgn d_j = (-1)^(floor(j/2)+1) for all 1<=j<={JJ}:", all((1 if djj(j) > 0 else -1) == (-1)**((j//2)+1) for j in range(1, JJ+1)))

say("\n=== K. growth law |E(m)| ~ sqrt(2) (m-1)! (2 pi)^(-m) m^(-1/2) (cited as 'of Theorem thm:dj-asym' in ch1) ===")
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

say(f"\nTotal time {time.time()-t0:.1f} s")
