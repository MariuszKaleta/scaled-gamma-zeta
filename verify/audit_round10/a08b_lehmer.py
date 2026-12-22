# Audit a08 (part 2): Lehmer pair remark and cluster-Rouche observation (ch2_zst.tex lines 1074-1086)
import mpmath as mp
mp.mp.dps = 20

def gs(z):
    return mp.e**z * mp.exp((mp.mpf(1)/2 - z)*mp.log(z)) * mp.gamma(z)/mp.sqrt(2*mp.pi)

N = 60000
# e(n) = 1/gamma*(n) - 1 + 1/(12n); R(s) = -zeta(s+1)/12 + sum n^{-s} e(n)   (abs. conv. for Re s > -1)
e = [mp.mpf(1)/gs(n) - 1 + mp.mpf(1)/(12*n) for n in range(1, N+1)]
logn = [mp.log(n) for n in range(1, N+1)]

def R(s):
    # sum_{n<=N} e(n) n^{-s}, tail ~ sum n^{-sigma-2} = O(N^{-sigma-1})
    acc = mp.mpc(0)
    for n in range(N, 0, -1):
        acc += e[n-1]*mp.exp(-s*logn[n-1])
    return acc - mp.zeta(s+1)/12

def Z(s):
    return mp.zeta(s) + R(s)

ta = mp.mpf('7005.062866174921'); tb = mp.mpf('7005.100564672647')
print("zeta(1/2+i t_a) =", mp.nstr(mp.zeta(mp.mpf('0.5')+1j*ta), 6))
print("zeta(1/2+i t_b) =", mp.nstr(mp.zeta(mp.mpf('0.5')+1j*tb), 6))
# refine the two zeros
f = lambda t: mp.zeta(mp.mpf('0.5')+1j*t)
rho_a = mp.mpf('0.5') + 1j*mp.findroot(lambda t: f(t), ta)
rho_b = mp.mpf('0.5') + 1j*mp.findroot(lambda t: f(t), tb)
print("refined zeros: t_a =", mp.nstr(mp.im(rho_a), 15), " t_b =", mp.nstr(mp.im(rho_b), 15), " |zeta| there:", abs(f(mp.im(rho_a))), abs(f(mp.im(rho_b))))
# max |zeta| between
mx = (0, 0)
for k in range(0, 381):
    t = mp.im(rho_a) + (mp.im(rho_b)-mp.im(rho_a))*k/380
    v = abs(f(t))
    if v > mx[0]: mx = (v, t)
print("max |zeta| on segment:", mp.nstr(mx[0], 8), "at t =", mp.nstr(mx[1], 12), " (text: 0.00396736 at 7005.08186)")
mx2 = (0, 0)
for k in range(0, 41):
    t = ta - mp.mpf(10)**-6 + (tb - ta + 2*mp.mpf(10)**-6)*k/40
    v = abs(f(t))
    if v > mx2[0]: mx2 = (v, t)
print("max |zeta| on [t_a-1e-6, t_b+1e-6] (41 samples):", mp.nstr(mx2[0], 8), " <= 0.0039877:", mx2[0] <= mp.mpf('0.0039877'))
# |R| on critical line near there
for t in [ta, tb, mp.mpf('7005.08')]:
    print("|R(1/2+i t)| at t=%s :" % mp.nstr(t, 10), mp.nstr(abs(R(mp.mpf('0.5')+1j*t)), 8))

# cluster-Rouche: quotient |zeta|/|R| on circle |s - 1/2 - 7005.0817 i| = 0.20
c = mp.mpf('0.5') + 1j*mp.mpf('7005.0817')
qmin = (mp.inf, 0); qmin2 = (mp.inf, 0)
for k in range(32):
    th = 2*mp.pi*k/32
    s = c + mp.mpf('0.20')*mp.exp(1j*th)
    q = abs(mp.zeta(s))/abs(R(s))
    if q < qmin[0]: qmin = (q, th)
for k in range(200):
    th = 2*mp.pi*(k+mp.mpf('0.5'))/200
    s = c + mp.mpf('0.20')*mp.exp(1j*th)
    q = abs(mp.zeta(s))/abs(R(s))
    if q < qmin2[0]: qmin2 = (q, th)
print("min |zeta|/|R| on 32 boundary points:", mp.nstr(qmin[0], 6), " (text 3.031);  on 200 offset points:", mp.nstr(qmin2[0], 6), " (text 3.030)")

# the two zeros of zeta_* near the Lehmer pair
w1 = mp.mpc('0.588765428387796') + 1j*mp.mpc('7005.048942323589')
w2 = mp.mpc('0.434124015081109') + 1j*mp.mpc('7005.101391127471')
print("zeta_*(w1*) =", mp.nstr(Z(w1), 6), " zeta_*(w2*) =", mp.nstr(Z(w2), 6), "  |zeta_*(w1)|=", mp.nstr(abs(Z(w1)), 5), " |zeta_*(w2)|=", mp.nstr(abs(Z(w2)), 5))
print("dist(w1, centre) =", mp.nstr(abs(w1-c), 5), " dist(w2, centre) =", mp.nstr(abs(w2-c), 5), " (text 0.095, 0.069)")
# refine
g = lambda s: Z(s)
try:
    r1 = mp.findroot(g, (w1 - mp.mpf('0.01') - 1j*mp.mpf('0.01'), w1 + mp.mpf('0.01') + 1j*mp.mpf('0.01')), solver='anderson', tol=mp.mpf('1e-16'))
    print("refined zero near w1*:", mp.nstr(r1, 15), " |Z| =", mp.nstr(abs(Z(r1)), 4))
except Exception as ex:
    print("refinement w1 failed:", ex)
try:
    r2 = mp.findroot(g, (w2 - mp.mpf('0.01') - 1j*mp.mpf('0.01'), w2 + mp.mpf('0.01') + 1j*mp.mpf('0.01')), solver='anderson', tol=mp.mpf('1e-16'))
    print("refined zero near w2*:", mp.nstr(r2, 15), " |Z| =", mp.nstr(abs(Z(r2)), 4))
except Exception as ex:
    print("refinement w2 failed:", ex)
