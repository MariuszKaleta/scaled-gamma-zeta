# Small independent checks for ch2_zst.tex lines 1-259 (read-only; mpmath only).
import sys
sys.stdout.reconfigure(encoding="utf-8")
import mpmath as mp
mp.mp.dps = 40

def gstar_inv(n):
    return mp.exp(mp.mpf('0.5')*mp.log(2*mp.pi*n) + n*mp.log(n) - n - mp.loggamma(n+1))

print("=== line 35: Euler-product counterexample 1/Gamma*(6) vs 1/G*(2)*1/G*(3) ===")
lhs = gstar_inv(6); rhs = gstar_inv(2)*gstar_inv(3)
print(f"  1/G*(6) = {mp.nstr(lhs, 15)}")
print(f"  1/G*(2)*1/G*(3) = {mp.nstr(rhs, 15)}   text: '0.986... and 0.933...'")

print("\n=== line 156: Gamma(1/2-m) = (-4)^m m! sqrt(pi)/(2m)! ===")
for m in range(0, 5):
    print(f"  m={m}: {mp.nstr(mp.gamma(mp.mpf('0.5')-m), 15)} vs {mp.nstr((-4)**m*mp.factorial(m)*mp.sqrt(mp.pi)/mp.factorial(2*m), 15)}")

print("\n=== line 33: c_zst,0 via J=1 finite-J representation near s=0 and via partial sum ===")
# zst(s) = d_0 zeta(s) + d_1 zeta(s+1) + sum n^{-s} e_1(n), e_1(n) = 1/G*(n) - 1 + 1/(12n)
N = 200000
e1 = [mp.mpf(0)] + [gstar_inv(n) - 1 + 1/(12*mp.mpf(n)) for n in range(1, N+1)]
S1 = mp.fsum(e1[1:])
c0 = mp.zeta(0) - mp.euler/12 + S1 + 1/(288*mp.mpf(N))
print(f"  sum e_1(n) (N={N}) + 1/(288N) = {mp.nstr(S1 + 1/(288*mp.mpf(N)), 18)}")
print(f"  c_zst,0 = {mp.nstr(c0, 20)}   text -0.5398928156574044...")

print("\n=== line 243-250: Watson-lemma moments M_m = m!/(2 pi)^(m+1) [1 + i pi/(6m) + O(m^-2)] ===")
def gstar(s): return mp.gamma(s)*mp.power(s, mp.mpf('0.5')-s)*mp.exp(s)/mp.sqrt(2*mp.pi)
def K(xi): return mp.exp(-2*mp.pi*xi)*gstar(-1j*xi)  # Gamma*(-i xi)
def M(m): return mp.quad(lambda xi: K(xi)*xi**m, [0, 1, mp.inf])
for m in (5, 10, 20, 40):
    Mm = M(m)
    lead = mp.factorial(m)/mp.power(2*mp.pi, m+1)
    print(f"  m={m}: M_m/lead = {mp.nstr(Mm/lead, 12)}   predicted 1 + i pi/(6m) = {mp.nstr(1 + 1j*mp.pi/(6*m), 12)}")

print("\n=== line 218: d_j = -(1/pi) Re[ i^(j-1) M_(j-1) ] ===")
for j in (1, 2, 3, 4, 6):
    val = -(1/mp.pi)*mp.re(1j**(j-1)*M(j-1))
    print(f"  j={j}: {mp.nstr(val, 15)}")

print("\n=== line 210/212: bracket relative error at j=300 (text: 2e-5) ===")
# d_j from the Stirling series at very high precision (formal exponentiation)
JJ = 304
mp.mp.dps = 3000
Lc = [mp.mpf(0)]*(JJ+1)
for m in range(1, JJ//2 + 1):
    Lc[2*m-1] = mp.bernoulli(2*m)/(2*m*(2*m-1))
E = [mp.mpf(0)]*(JJ+1); E[0] = mp.mpf(1)
for n in range(1, JJ+1):
    E[n] = sum(k*(-Lc[k])*E[n-k] for k in range(1, n+1) if Lc[k] != 0)/n
mp.mp.dps = 50
for j in (299, 300, 301, 302, 303):
    br = -E[j]*mp.power(2*mp.pi, j)/mp.factorial(j)
    ap = mp.sin(mp.pi*j/2)/(mp.pi*j) + mp.cos(mp.pi*j/2)/(6*j*(j-1))
    print(f"  j={j}: bracket = {mp.nstr(br, 14)}  asym = {mp.nstr(ap, 14)}  rel err = {mp.nstr(abs(br-ap)/abs(ap), 3)}")
