"""inv_L5_alpha.py -- §5 planu RESEARCH_PLAN_LAMBERT_POLYLOG: dodatniosc 1-w(s)^alpha, momenty, 2k-k*k."""
import time
import numpy as np
import mpmath as mp

T0 = time.time()
mp.mp.dps = 30


def gstar(s):
    return mp.gamma(s) * s ** (mp.mpf(1) / 2 - s) * mp.e ** s / mp.sqrt(2 * mp.pi)


def w(s):
    return 1 / gstar(s)


def f(a, s):
    return 1 - w(s) ** a


def b(s):
    return w(s) / mp.sqrt(2 * mp.pi * s)


print("== 1. Calkowita monotonicnosc f_a = 1-w^alpha, (-1)^n f^(n) >= 0, n<=6 ==")
grid = ['0.05', '0.2', '0.5', '1', '2', '4', '8']
for a in ['0.25', '0.5', '1', '1.5', '2']:
    a = mp.mpf(a)
    worst = mp.inf
    for s in grid:
        s = mp.mpf(s)
        vals = [(-1) ** n * mp.diff(lambda x: f(a, x), s, n) for n in range(7)]
        worst = min(worst, min(vals))
        print("a=%s s=%s :" % (a, s), " ".join(mp.nstr(v, 7) for v in vals))
    print("alpha=%s  min (-1)^n f^(n) = %s" % (a, mp.nstr(worst, 8)))

print("-- Bineta: (log b)' = -L[h], L[h](s)=int e^{-st}(1/t-1/(e^t-1))dt")


def h(t):
    if t < mp.mpf('1e-8'):
        return mp.mpf(1) / 2 - t / 12 + t ** 3 / 720 - t ** 5 / 30240
    return 1 / t - 1 / mp.expm1(t)


def Lh(s):
    return mp.quad(lambda t: mp.e ** (-s * t) * h(t), [0, 1, mp.inf])


for s in ['0.5', '1', '3']:
    s = mp.mpf(s)
    print("s=%s  (log b)'=%s  -L[h]=%s" % (s, mp.nstr(mp.diff(lambda x: mp.log(b(x)), s), 15), mp.nstr(-Lh(s), 15)))

print("-- wzor na f' = -a(2pi)^{a/2} s^{a/2-1} b^a L[-h']")


def Lmh(s):
    return mp.quad(lambda t: mp.e ** (-s * t) * (1 / t ** 2 - 1 / (4 * mp.sinh(t / 2) ** 2)), [0, 1, mp.inf])


for a in ['0.5', '1', '2']:
    a = mp.mpf(a)
    for s in ['0.5', '1', '3']:
        s = mp.mpf(s)
        lhs = mp.diff(lambda x: f(a, x), s)
        rhs = -a * (2 * mp.pi) ** (a / 2) * s ** (a / 2 - 1) * b(s) ** a * Lmh(s)
        print("a=%s s=%s f'=%s  wzor=%s  roznica=%s" % (a, s, mp.nstr(lhs, 15), mp.nstr(rhs, 15), mp.nstr(lhs - rhs, 3)))

print("-- alpha>2: f_a''(s) przy malych s (warunek konieczny f''>=0)")
for a in ['2', '2.1', '3', '4']:
    a = mp.mpf(a)
    out = []
    for s in ['0.001', '0.01', '0.1', '0.5', '1', '2', '4', '8']:
        s = mp.mpf(s)
        out.append("%s:%s" % (s, mp.nstr(mp.diff(lambda x: f(a, x), s, 2), 6)))
    print("alpha=%s  f''=" % a, "  ".join(out))

print("== 2. m1 = lim_{s->0} w(s)^alpha / s ==")
mp.mp.dps = 40
for a in ['0.5', '1', '1.5', '2', '2.1', '3']:
    a = mp.mpf(a)
    out = []
    for k in [2, 4, 8, 12, 16, 20]:
        s = mp.mpf(10) ** (-k)
        out.append("%s:%s" % (k, mp.nstr(w(s) ** a / s, 10)))
    print("alpha=%s " % a, "  ".join(out))
print("2pi =", mp.nstr(2 * mp.pi, 10), " (s*w^2/s-2pi)/log(1/s) dla alpha=2:")
for k in [4, 8, 12]:
    s = mp.mpf(10) ** (-k)
    print("  s=1e-%d  %s" % (k, mp.nstr((w(s) ** 2 / s - 2 * mp.pi) / mp.log(1 / s), 10)))
mp.mp.dps = 30

print("== 3. jadro k i 2k-k*k ==")


def make_nodes(a=-45.0, b=45.0, panels=180, deg=16):
    x, wt = np.polynomial.legendre.leggauss(deg)
    edges = np.linspace(a, b, panels + 1)
    mid = (edges[1:] + edges[:-1]) / 2
    half = (edges[1:] - edges[:-1]) / 2
    u = (mid[:, None] + half[:, None] * x[None, :]).ravel()
    wu = (half[:, None] * wt[None, :]).ravel()
    return u, np.exp(u), wu


U, R, WU = make_nodes()
C = 1 / (np.sqrt(2) * np.pi)


def k_np(t):
    z = 1 + R + U - t - 1j * np.pi
    return C * (np.real(z ** (-0.5)) * R / (1 + R) ** 2) @ WU


# kontrola wysokoprecyzyjna postaci z r
def k_mp(t):
    t = mp.mpf(t)

    def phi(r):
        return mp.re((1 + r + mp.log(r) - t - 1j * mp.pi) ** (-mp.mpf(1) / 2)) / (1 + r) ** 2

    return mp.quad(phi, [0, mp.mpf('0.1'), mp.mpf('0.5'), 1, 5, 50, 1e6, mp.inf]) / (mp.sqrt(2) * mp.pi)


for t in ['0', '0.7', '4', '15']:
    print("k(%s): numpy=%r  mp=%s  roznica=%s" % (t, k_np(float(t)), mp.nstr(k_mp(t), 18), mp.nstr(mp.mpf(repr(k_np(float(t)))) - k_mp(t), 2)))

H = 0.01
T = 80.0
ts = np.arange(0, T + H / 2, H)
ks = np.array([k_np(t) for t in ts])
N = len(ts)
mass = np.trapz(ks, ts)
tail_est = 2 * T * ks[-1]  # k ~ c t^{-3/2} => int_T^inf ~ 2T k(T)
print("masa na [0,%g] = %.12f, szac. ogon ~ %.3e, L[k](1)=%.12f, p=%.12f" % (T, mass, tail_est, np.trapz(np.exp(-ts) * ks, ts), float(1 - w(1))))


def conv_trap(k1, k2, h):
    """trapez dla int_0^t k(u)k(t-u)du na siatce h: conv - (f_0+f_j)/2 = conv - k(0)k(t)."""
    c = np.convolve(k1, k2)[:len(k1)]
    return h * (c - k1[0] * k2[:len(k1)])


def conv_rich(k1, h):
    """Richardson: trapezoid na siatce h i h/2 (bląd O(h^2) -> O(h^4)); siatka h/2 wyliczona osobno."""
    c1 = conv_trap(k1[::2], k1[::2], 2 * h)
    c2 = conv_trap(k1, k1, h)
    return (4 * c2[::2] - c1) / 3


kk_half = conv_trap(ks, ks, H)
ks2 = np.array([k_np(t) for t in np.arange(0, T + H / 4, H / 2)])
t2 = np.arange(0, T + H / 4, H / 2)
kk2_full = conv_trap(ks2, ks2, H / 2)
kk2 = kk2_full[::2][:N]
kk = (4 * kk_half - kk2) / 3
g = 2 * ks - kk
print("2k-k*k: min = %.6e na t=%.2f ; wartosci:" % (g.min(), ts[g.argmin()]))
for t in [0, 0.5, 1, 2, 4, 8, 16, 32, 60]:
    i = int(round(t / H))
    print("  t=%5.1f  2k=%.10f  k*k=%.10f  2k-k*k=%.6e  (2k-k*k)/(2k)=%.3e" % (t, 2 * ks[i], kk[i], g[i], g[i] / (2 * ks[i])))
print("-- transformata Laplace'a: trapez h, trapez h/2, Richardson; siatka konczy sie na T=%g" % T)
g_h = 2 * ks - kk_half
g_2 = 2 * ks2 - kk2_full
print("min(2k-k*k): trapez h = %.6e, trapez h/2 = %.6e, Richardson = %.6e" % (g_h.min(), g_2.min(), g.min()))
for s in ['0.25', '1', '3']:
    e = np.exp(-float(s) * ts); e2 = np.exp(-float(s) * t2)
    ref = float(1 - w(mp.mpf(s)) ** 2); refk = float(1 - w(mp.mpf(s)))
    L1 = np.trapz(e * g_h, ts); L2 = np.trapz(e2 * g_2, t2); Lr = (4 * L2 - L1) / 3
    K1 = np.trapz(e * ks, ts); K2 = np.trapz(e2 * ks2, t2); Kr = (4 * K2 - K1) / 3
    print("s=%s  L[2k-k*k]: h=%.10f h/2=%.10f Rich=%.10f  1-w^2=%.10f  blad(h)=%.1e blad(h/2)=%.1e blad(Rich)=%.1e" % (
        s, L1, L2, Lr, ref, L1 - ref, L2 - ref, Lr - ref))
    print("      L[k]    : h=%.10f h/2=%.10f Rich=%.10f  1-w  =%.10f  blad(Rich)=%.1e" % (K1, K2, Kr, refk, Kr - refk))
print("masa 2k-k*k na [0,%g]: trapez h=%.8f  Richardson=%.8f (ogon: g~2k(t)*2c/sqrt(t/2), k~c t^-3/2 => ogon ~ 2*sqrt(2)*T*g(T)/... )" % (T, np.trapz(g_h, ts), np.trapz(g, ts)))
print("czas %.1f s" % (time.time() - T0))
