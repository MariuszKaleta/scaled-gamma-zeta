"""inv_L5_twist.py -- §6(4): twisty pierwiastkami jednosci, tozsamosc Lamberta, transformata Mellina, bieguny."""
import time
import numpy as np
import mpmath as mp
from fractions import Fraction

T0 = time.time()
mp.mp.dps = 20
a = b = mp.mpf(1) / 2
XI = mp.exp(2 * mp.pi * 1j / 3)
LXI = complex(mp.log(XI))


def gstar(s):
    return mp.gamma(s) * s ** (mp.mpf(1) / 2 - s) * mp.e ** s / mp.sqrt(2 * mp.pi)


# ---- szeregi formalne: Gamma*(1/x)=exp(sum c_k x^{2k-1}), w ~ sum d_j x^j
J = 12
L = [Fraction(0)] * (2 * J + 2)
for k in range(1, J + 1):
    mp.mp.dps = 80
    L[2 * k - 1] = Fraction(mp.nstr(mp.bernoulli(2 * k), 70)) / (2 * k * (2 * k - 1))
    mp.mp.dps = 20
E = [Fraction(0)] * (J + 1)
E[0] = Fraction(1)
for n in range(1, J + 1):
    E[n] = sum(k * L[k] * E[n - k] for k in range(1, n + 1)) / n
D = [Fraction(0)] * (J + 1)
D[0] = Fraction(1)
for n in range(1, J + 1):
    D[n] = -sum(E[k] * D[n - k] for k in range(1, n + 1))
print("d_1..d_4 =", [str(D[j]) for j in range(1, 5)])
print("float:", [float(D[j]) for j in range(1, 5)])
s = mp.mpf(100)
print("w(100)=", mp.nstr(1 / gstar(100), 18), " szeregowo=", mp.nstr(sum(D[j] * s ** (-j) for j in range(J + 1)), 18))
d = [mp.mpf(D[j].numerator) / D[j].denominator for j in range(J + 1)]
df = [float(x) for x in d]

NMAX = 600000
_n = np.arange(1, NMAX + 1).astype(float)
# w(n) = exp(-sum_k B_{2k}/(2k(2k-1)) n^{1-2k}); dla n>=30 szereg z 12 wyrazow jest dokladny do 1e-16
mp.mp.dps = 80
Bc = [float(mp.bernoulli(2 * k)) / (2 * k * (2 * k - 1)) for k in range(1, 13)]
mp.mp.dps = 20
expo = np.zeros(NMAX)
for k in range(1, 13):
    expo += Bc[k - 1] * _n ** (1 - 2 * k)
wn = np.exp(-expo)
for n in range(1, 30):
    wn[n - 1] = float(1 / gstar(n))
nn = np.arange(1, NMAX + 1)
nf = _n

# ---- Li_s(z) blisko okregu jednostkowego: rozwiniencie Jonquiere'a
K = 45
zt = {}
for s in [mp.mpf(1) / 2 + j for j in range(0, 11)]:
    zt[float(s)] = np.array([complex(mp.zeta(s - k)) for k in range(K)])
karr = np.arange(K)
fact = np.array([float(mp.factorial(k)) for k in range(K)])


def li_jonq(s, mu):
    """Li_s(e^mu), |mu|<2pi, s niecalkowite; mu: numpy complex array."""
    zk = zt[float(s)]
    mu_p = np.ones_like(mu, dtype=complex)
    acc = np.zeros_like(mu, dtype=complex) + zk[0]
    for k1 in range(1, K):
        mu_p = mu_p * mu
        acc += zk[k1] * mu_p / fact[k1]
    term = complex(mp.gamma(1 - s)) * (-mu) ** (float(s) - 1)
    return term + acc


def li_dir(s, z, kmax=60):
    """Li_s(z) szeregiem, |z|<=0.7."""
    zp = np.ones_like(z, dtype=complex)
    acc = np.zeros_like(z, dtype=complex)
    for k1 in range(1, kmax + 1):
        zp = zp * z
        acc += zp / k1 ** float(s)
    return acc


YDIR = 1.2  # dla y >= YDIR (|q|<=0.3) szeregi bezposredni jest szybki
LAL = {1: 0j, -1: 1j * np.pi}
ALN = {1: np.ones(NMAX), -1: 1 - 2 * (nn % 2)}  # al^n


def Fb(al, y):
    """F_b(al*e^{-y}) dla numpy array y (al = +-1); czesc rzeczywista (jest rzeczwysta)."""
    y = np.atleast_1d(np.asarray(y, dtype=float))
    out = np.zeros(len(y), dtype=complex)
    big = y >= YDIR
    if big.any():
        n = nn[:40]
        q = (al ** n) * wn[None, :40] * n[None, :] ** (-float(b)) * np.exp(-y[big][:, None] * n[None, :])
        out[big] = q.sum(axis=1)
    sm = ~big
    if sm.any():
        mu = LAL[al] - y[sm]
        for j in range(0, 11):
            out[sm] += df[j] * li_jonq(b + j, mu)
        n = nn[:80]
        eJ = wn[:80] - sum(df[j] * nf[:80] ** (-j) for j in range(0, 11))
        out[sm] += ((ALN[al][:80]) * eJ * nf[:80] ** (-float(b)) * np.exp(-y[sm][:, None] * n[None, :])).sum(axis=1)
    return out


def Li_a_xi(x, nmax):
    """Li_a(xi e^{-n x}) dla n=1..nmax."""
    y = nf[:nmax] * x
    out = np.zeros(nmax, dtype=complex)
    big = y >= YDIR
    if big.any():
        out[big] = li_dir(a, complex(XI) * np.exp(-y[big]))
    sm = ~big
    if sm.any():
        out[sm] = li_jonq(a, LXI - y[sm])
    return out


def G_rhs(al, x):
    nmax = int(min(NMAX, 45 / x))
    n = nn[:nmax]
    terms = ALN[al][:nmax] * wn[:nmax] * n ** (-float(b)) * Li_a_xi(x, nmax)
    return terms.sum()


def G_lhs(al, x):
    mmax = int(45 / x) + 1
    m = nf[:mmax]
    fb = Fb(al, m * x)
    return (complex(XI) ** m.astype(int) * m ** (-float(a)) * fb).sum()


print("== 4a. tozsamosc Lamberta z twistem, xi=e^{2pi i/3}, a=b=1/2 ==")
for al in [1, -1]:
    for x in [0.3, 1.0, 3.0]:
        Lh = G_lhs(al, x)
        R = G_rhs(al, x)
        print("alpha=%+d x=%4.1f  LHS=%s  RHS=%s  |diff|/|RHS|=%.2e" % (
            al, x, mp.nstr(mp.mpc(Lh.real, Lh.imag), 16), mp.nstr(mp.mpc(R.real, R.imag), 16), abs(Lh - R) / abs(R)))


def Fb_direct(al, y, N):
    n = nf[:N]
    return float(np.sum(wn[:N] * n ** (-float(b)) * (ALN[al][:N]) * np.exp(-y * n)))


print("-- kontrola F_b: postac z d_j vs suma bezposrednia")


def li_mp(s, al, y):
    return mp.polylog(s, (al + 0j) * mp.exp(-mp.mpf(y)))


for al in [1, -1]:
    for y in [0.05, 0.5]:
        N = int(45 / y) + 5
        val_d = Fb(al, np.array([y]))[0].real
        val_dir = Fb_direct(al, y, N)
        # kontrola niezalezna: mpmath polylog dla y = 0.5 (suma bezposrednia zbyt droga dla y=0.05)
        print("alpha=%+d y=%s: d_j-postac=%.15f  bezposrednio(N=%d)=%.15f  diff=%.1e" % (al, y, val_d, N, val_dir, abs(val_d - val_dir)))
print("kontrola li_jonq vs mp.polylog dla s=1/2, 3/2, 9/2 przy |mu|<2.1:")
for s in [mp.mpf(1) / 2, mp.mpf(3) / 2, mp.mpf(9) / 2]:
    for mu in [LXI, LXI - 0.3, 1j * np.pi - 0.3]:
        v = li_jonq(s, np.array([mu]))[0]
        r = mp.polylog(s, mp.exp(mu.real + 1j * mu.imag))
        print("  s=%s mu=%.2f%+.2fi  jonq=%s  polylog=%s  diff=%.1e" % (s, mu.real, mu.imag, mp.nstr(v.real, 10), mp.nstr(r.real, 10), abs(v - complex(r))))


# ---- zeta_*(s; alpha) przez d_j + reszte
def Lam(u, al):
    if al == 1:
        return mp.zeta(u)
    return mp.polylog(u, -1)  # Li_u(-1) = sum (-1)^n n^{-u}


def zeta_star(sig, al, N=300):
    sig = mp.mpf(sig)
    tot = sum(d[j] * Lam(sig + j, al) for j in range(0, 11))
    n = nf[:N]
    eJ = wn[:N] - sum(df[j] * n ** (-j) for j in range(0, 11))
    terms = (ALN[al][:N]) * eJ * n ** (-float(sig))
    return tot + mp.mpf(np.sum(terms))


zs_dir = lambda sig, al, N=100000: float(np.sum((ALN[al][:N]) * wn[:N] * nf[:N] ** (-float(sig))))
print("zeta_*(3;+1): d_j-postac=%.15f  bezposrednio(N=1e5)=%.12f" % (zeta_star(3, 1), zs_dir(3, 1)))
print("zeta_*(3;-1): d_j-postac=%.15f  bezposrednio(N=1e5)=%.12f" % (zeta_star(3, -1), zs_dir(3, -1)))
print("zeta_*(1/2;-1)=%.15f  zeta_*(1/2;+1) przez kontynuacje = %.15f (biegun w s=1, brak sensu w 1/2)" % (
    zeta_star(mp.mpf(1) / 2, -1), zeta_star(mp.mpf(1) / 2, 1)))
print("zeta_*(2;+1)=%.15f  zeta_*(2;-1)=%.15f" % (zeta_star(2, 1), zeta_star(2, -1)))


# ---- Mellin: I(v)=int_0^inf x^{v-1}G(x)dx przez kwadrature
X1 = 1e-4


def mellin_quad(al, v):
    v = mp.mpf(v)
    u1 = mp.mpf('0.01')            # x = u^2, x <= 1e-4
    u2 = mp.mpf('0.1')             # x <= 1e-2
    # calka po x in [1e-4,1e-2] w zmiennej u: x^{v-1}dx = 2 u^{2v-1} du
    Iu = mp.quad(lambda u: 2 * u ** (2 * v - 1) * G_rhs(al, float(u * u)), [u1, u2])
    I1 = mp.quad(lambda x: x ** (v - 1) * G_rhs(al, float(x)), [1e-2, 0.1, 1, 10, 100])
    if al == 1:   # G(x) ~ x^{-1/2}(c0 + c1 x + ...), c0,c1 z wartosci w X1 i 2X1
        g1 = G_rhs(al, 1e-4)
        g2 = G_rhs(al, 2e-4)
        c0 = g1 * u1
        c1 = (g2 * u1 * mp.sqrt(2) - c0) / 1e-4
        I0 = c0 * u1 ** (2 * v - 1) / (v - mp.mpf(1) / 2) + c1 * u1 ** (2 * v + 1) / (v + mp.mpf(1) / 2)
    else:          # G -> const
        I0 = G_rhs(al, 1e-4) * mp.mpf(1e-4) ** v / v
    return I0 + Iu + I1


def mellin_formula(al, v):
    v = mp.mpf(v)
    return mp.gamma(v) * mp.polylog(a + v, XI) * zeta_star(b + v, al)


print("== 4b. transformata Mellina: int x^{v-1}G(x)dx = Gamma(v) Li_{a+v}(xi) zeta_*(b+v;alpha) ==")
for al in [1, -1]:
    for v in ([0.75, 1.5, 2] if al == 1 else [1.5, 2]):
        Iq = mellin_quad(al, v)
        If = mellin_formula(al, v)
        print("alpha=%+d v=%s  quad=%s  formula=%s  |diff|/|formula|=%.2e" % (al, v, mp.nstr(Iq, 14), mp.nstr(If, 14), abs(Iq - If) / abs(If)))

print("== 4c. struktura biegunow przy v=1/2 (a=b=1/2) ==")
mp.mp.dps = 30
print("(i) xi=1, alpha=1: M(v)=Gamma(v) zeta(1/2+v) zeta_*(1/2+v) -- biegun podwojny; (v-1/2)^2 M(v) -> sqrt(pi)=%s" % mp.nstr(mp.sqrt(mp.pi), 12))
for dk in [1, 2, 3, 4]:
    dl = mp.mpf(10) ** (-dk)
    v = mp.mpf(1) / 2 + dl
    Mv = mp.gamma(v) * mp.zeta(v + mp.mpf(1) / 2) * zeta_star(1 + dl, 1)
    print("  delta=1e-%d: (v-1/2)^2 M = %.12f   blad = %.1e" % (dk, float((v - mp.mpf(1) / 2) ** 2 * Mv), abs(float((v - mp.mpf(1) / 2) ** 2 * Mv) - float(mp.sqrt(mp.pi)))))
print("(ii) xi=e^{2pi i/3}, alpha=1: biegun prosty; (v-1/2)M(v) -> sqrt(pi) Li_1(xi) = %s" % mp.nstr(mp.sqrt(mp.pi) * mp.polylog(1, XI), 14))
res = mp.sqrt(mp.pi) * mp.polylog(1, XI)
for dk in [2, 3, 4]:
    v = mp.mpf(1) / 2 + mp.mpf(10) ** (-dk)
    Mv = mellin_formula(1, v)
    print("  delta=1e-%d: (v-1/2) M = %s   blad = %.1e" % (dk, mp.nstr((v - mp.mpf(1) / 2) * Mv, 12), abs((v - mp.mpf(1) / 2) * Mv - res)))
print("(iii) alpha=-1: M(v) regularne w v=1/2")
for v in [mp.mpf(1) / 2 - mp.mpf('0.1'), mp.mpf(1) / 2, mp.mpf(1) / 2 + mp.mpf('0.1')]:
    print("  v=%s: M(v) = %s" % (v, mp.nstr(mellin_formula(-1, v), 12)))
mp.mp.dps = 20
Iq = mellin_quad(-1, mp.mpf(1) / 2)
If = mellin_formula(-1, mp.mpf(1) / 2)
print("alpha=-1, v=1/2 (calka zbiezna): quad=%s  formula=%s  |diff|/|formula|=%.2e" % (mp.nstr(Iq, 14), mp.nstr(If, 14), abs(Iq - If) / abs(If)))
print("czas %.1f s" % (time.time() - T0))
