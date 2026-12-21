"""Mellin-product identity for zeta(s)*zst(s) (Theorem on the Mellin-product identity, subsection on the
star divisor problem) and the small-v asymptotics of the kernel Q (Conjecture on Q).

    zeta(s) zst(s) = sqrt(2pi) / (Gamma(s) Gamma(s-1/2)) * int_0^inf v^{s-1} Q(v) dv      (Re s > 1),
    Q(v) = int_0^1 h(w)^{-3/2} / (e^{v/h(w)} - 1) dw = int_0^inf rho(t) t^{-3/2} / (e^{v/t} - 1) dt
         = v^{-1/2} int_0^inf rho(v/u) u^{-1/2} / (e^u - 1) du,

with h(w) = -w - log(1-w), rho(t) = -W_0(-e^{-1-t})/(1+W_0(-e^{-1-t})) (density of Proposition on the
integral representation through one density), and zst evaluated by the J = 8 ladder.

The identity is proved analytically (Tonelli); the quadrature here is an independent numerical check
(relative agreement 1e-19 at s = 2, 3 and 8e-16 at s = 3/2 with 25-digit arithmetic), using the third
form of Q, whose integrand decays like e^{-u} at infinity and like e^{-v/u} at the origin.
Also printed: the expansion rho(t) = (2t)^{-1/2} - 2/3 + O(t^{1/2}) at the origin, which is the
heuristic origin of the constants of the conjecture, and the two numerical tests of the conjecture
quoted in the remark (the values of sqrt(2) v Q(v) - log(1/v) and of the scaled remainder at
v = 1e-1, 1e-2, 1e-3, 1e-4).

Usage: python ch2_prod_mellin_identity.py   (mpmath, about 15 min at the default precision)
"""
import mpmath as mp

mp.mp.dps = 25
L2 = mp.log(2 * mp.pi) / 2


def rho(t):
    W = mp.lambertw(-mp.exp(-1 - t))
    return -W / (1 + W)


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


def Q(v):
    return v ** mp.mpf('-0.5') * mp.quad(lambda u: mp.re(rho(v / u)) * u ** mp.mpf('-0.5') / mp.expm1(u),
                                        [0, v, 1, 5, 20, 50, mp.inf])


print("--- rho(t) against (2t)^(-1/2) - 2/3 at the origin (remainder divided by (2t)^{1/2} -> 1/12) ---")
for t in ['1e-2', '1e-4', '1e-6', '1e-8']:
    t = mp.mpf(t)
    r = rho(t)
    print(t, mp.nstr(r, 20), " (rho - (2t)^-1/2 + 2/3)/(2t)^{1/2} =",
          mp.nstr((r - (2 * t) ** mp.mpf('-0.5') + mp.mpf(2) / 3) / (2 * t) ** mp.mpf('0.5'), 10))
print("c_{1/2} = -(2/3) sqrt(pi) zeta(1/2) =", mp.nstr(-mp.mpf(2) / 3 * mp.sqrt(mp.pi) * mp.zeta(mp.mpf('0.5')), 20))
kappa = mp.mpf('0.446510774695811106') - mp.euler - 2 * mp.log(2)   # gamma*_0 - gamma - 2 log 2
print("kappa = gamma*_0 - gamma - 2 log 2 =", mp.nstr(kappa, 20))

print("--- Q(v) as v -> 0: sqrt(2) v Q(v) - log(1/v) -> kappa;  (.. + 1.517)/sqrt(2v) -> c_{1/2} ---")
for v in ['1e-1', '1e-2', '1e-3', '1e-4']:
    v = mp.mpf(v)
    q = mp.re(Q(v))
    L = -mp.log(v)
    print(v, mp.nstr(q, 15), " sqrt2 v Q - L =", mp.nstr(mp.sqrt(2) * v * q - L, 12),
          " (sqrt2 v Q - L + 1.517)/sqrt(2v) =", mp.nstr((mp.sqrt(2) * v * q - L + mp.mpf('1.517')) / mp.sqrt(2 * v), 12))

print("--- the Mellin-product identity ---")
for s in [mp.mpf(2), mp.mpf(3), mp.mpf('1.5')]:
    I = mp.quad(lambda v: v ** (s - 1) * Q(v), [0, mp.mpf('0.01'), mp.mpf('0.1'), 1, 10, 100, mp.inf])
    rhs = mp.sqrt(2 * mp.pi) / (mp.gamma(s) * mp.gamma(s - mp.mpf('0.5'))) * I
    lhs = mp.zeta(s) * zst(s)
    print("s =", s, " RHS =", mp.nstr(rhs, 18), " zeta*zst =", mp.nstr(lhs, 18),
          " relative difference =", mp.nstr(rhs / lhs - 1, 5))
