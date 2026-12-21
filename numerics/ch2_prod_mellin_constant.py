"""Small-v expansion of the kernel W (Theorem on the small-v asymptotics of the kernel W,
subsection on the star divisor problem).

    W(v) = (log(1/v) + kappa_W) / (sqrt(2) v) + c_{1/2} v^{-1/2} - log(1/v) / (12 sqrt 2) + C_W + O(v^delta)

with kappa_W = gamma*_0 - gamma - 2 log 2, c_{1/2} = -(2/3) sqrt(pi) zeta(1/2) and
C_W = -sqrt(2) (A + (psi(-1/2) - gamma) / 24), A the constant term of zeta*zst at s = 0.

The constant C_W is evaluated from the closed formula (A from the J = 8 ladder) and compared
with the quadrature of the third form of W (Proposition on the integral representation through
one density for rho) at v = 1e-4, 1e-6, 1e-8, after subtracting the three leading terms.

Usage: python ch2_prod_mellin_constant.py   (mpmath, about a minute at the default precision)
"""
import mpmath as mp

mp.mp.dps = 30
L2 = mp.log(2 * mp.pi) / 2

# inverse-Stirling coefficients d_0..d_8 (exact)
d = [mp.mpf(1), -mp.mpf(1) / 12, mp.mpf(1) / 288, mp.mpf(139) / 51840, -mp.mpf(571) / 2488320,
     -mp.mpf(163879) / 209018880, mp.mpf(5246819) / 75246796800, mp.mpf(534703531) / 902961561600,
     -mp.mpf(4483131259) / 86684309913600]


def wfun(z):
    return mp.exp(L2 + (z - mp.mpf('0.5')) * mp.log(z) - z - mp.loggamma(z))


def eJ(y):
    return wfun(y) - sum(d[j] * y ** (-j) for j in range(9))


def zst(s, N=400):
    return sum(d[j] * mp.zeta(s + j) for j in range(9)) + sum(k ** (-s) * eJ(k) for k in range(1, N + 1))


def rho(t):
    W = mp.lambertw(-mp.exp(-1 - t))
    return -W / (1 + W)


def W(v):
    return v ** mp.mpf('-0.5') * mp.quad(lambda u: mp.re(rho(v / u)) * u ** mp.mpf('-0.5') / mp.expm1(u),
                                         [0, v, mp.sqrt(v), 1, 5, 20, 50, mp.inf])


# A = lim_{s->0} (zeta(s) zst(s) - 1/(24 s)) = zeta(0) c_{zst,0} - zeta'(0) / 12 (Prop. on the pole ladder)
s0 = mp.mpf('1e-10')
c_zst_0 = (zst(s0) + zst(-s0)) / 2   # the odd part c_{zst,1} s cancels
A = mp.zeta(0) * c_zst_0 - mp.zeta(0, derivative=1) / 12
gamma = mp.euler
kappa = mp.mpf('0.446510774695811106') - gamma - 2 * mp.log(2)
c_half = -mp.mpf(2) / 3 * mp.sqrt(mp.pi) * mp.zeta(mp.mpf('0.5'))
psi_mhalf = mp.digamma(mp.mpf('-0.5'))
C_W = -mp.sqrt(2) * (A + (psi_mhalf - gamma) / 24)
print("A =", mp.nstr(A, 25))
print("kappa_W =", mp.nstr(kappa, 20))
print("c_{1/2} =", mp.nstr(c_half, 20))
print("C_W (closed formula) =", mp.nstr(C_W, 20))
print("--- W(v) minus the three leading terms -> C_W ---")
for v in ['1e-2', '1e-4', '1e-6', '1e-8']:
    v = mp.mpf(v)
    L = -mp.log(v)
    r = W(v) - (L + kappa) / (mp.sqrt(2) * v) - c_half * v ** mp.mpf('-0.5') + L / (12 * mp.sqrt(2))
    print(v, mp.nstr(r, 16), " difference =", mp.nstr(r - C_W, 4))

