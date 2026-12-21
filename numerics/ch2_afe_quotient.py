"""Section 2.10: approximate functional equation and the quotient zst/zeta
(Proposition prop:growth-quotient, Remark rem:growth-universality, Remark rem:growth-numerics).
(A) Approximate functional equation (Hardy--Littlewood, 2 pi x y = t) and the 'approximate defect identity'
    zst(s) = P_x(s) + chi(s) D_y(s) + R_N(s) + r(s;x,y) + rho_N(s),
    P_x = sum_{n<=x} n^{-s},  D_y = sum_{n<=y} n^{s-1},  R_N = sum_{n<=N} (w_n-1) n^{-s},
    |rho_N(s)| <= sum_{n>N} n^{-sigma}|w_n-1| <= N^{-sigma}/(12 sigma)   (crude bound |w_n-1| <= 1/(12n));
    the remainder r is the classical one and dominates the truncation rho_N of R
    (last display of Remark rem:growth-universality; the scale of r is quantified by ch2_afe_scale.py).
(B) Quotient-defect identity of Prop. prop:growth-quotient(iii) at s = 1/4 + 3i.
(C) Laurent expansion of zst/zeta at s = 1 (Prop. prop:growth-quotient(ii)):
    zst/zeta = 1 + (gamma*_0 - gamma) u + (gamma_1 - gamma*_1 + gamma(gamma - gamma*_0)) u^2 + ...
    quoted constants  gamma*_0 - gamma = R(1) = -0.1307048902...,  gamma_1 - gamma*_1 = R'(1) = 0.0772712539...
(D) Dirichlet series zst/zeta = w_1 + sum_{n>=2} c_n n^{-s}, c_n = sum_{d|n} mu(d)(w_{n/d}-1), at sigma = 2:
    quoted numbers  zst(2)/zeta(2) = 0.9426569257...,  sum |c_n| n^-2 = 0.1029...,
    bound zeta(2) zeta(3)/12 = 0.1648...;  also S_2 = 0.0074040219... and 2 gamma*_0 - 1 + S_2 = -0.0995744...
R by the finite-J ladder (J = 6) and by direct absolutely convergent series (N = 10^5); zeta by mpmath at 25 digits.
"""
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ch2_zst_common import *   # noqa: F401,F403
import numpy as np

if __name__ == "__main__":
    mp.mp.dps = 25
    gam = float(mp.euler)
    w1 = float(W_MP[1])

    def dsum(coeffs, s, x):
        """sum_{n<=x} coeffs[n-1] n^{-s}"""
        x = int(x)
        ph = np.exp(-1j * float(mp.im(s)) * LOGN1[:x]) * np.exp(-float(mp.re(s)) * LOGN1[:x])
        v = np.dot(coeffs[:x], ph)
        return mp.mpc(float(v.real), float(v.imag))

    ONES = np.ones(N_ONE)
    Wv = np.array([float(W_MP[n]) for n in range(1, N_ONE + 1)])
    WM1 = Wv - 1.0

    print("=== (A) AFE at s = 1/2 + 50 i and 1/2 + 200 i (2 pi x y = t) ===")
    for t in (50.0, 200.0):
        s = mp.mpc('0.5') + 1j * t
        sig = 0.5
        for (x, y) in [(np.sqrt(t / (2 * np.pi)), np.sqrt(t / (2 * np.pi))), (np.sqrt(t / (2 * np.pi)) / 2, 2 * np.sqrt(t / (2 * np.pi)))]:
            xf, yf = float(x), float(y)
            P = dsum(ONES, s, xf)
            Ps = dsum(Wv, s, xf)
            Dl = dsum(ONES, 1 - s, yf)   # sum_{n<=y} n^{(1-s)-1} = sum n^{s-1}
            RN = dsum(WM1, s, N_ONE)
            rAFE = mp.zeta(s) - P - chi(s) * Dl                   # classical AFE remainder r
            E = zst(s) - P - chi(s) * Dl - RN                      # = r (since zst = zeta + R, R ~ R_N up to 1e-14)
            Es = zst(s) - Ps - chi(s) * Dl                         # 'star main sum' version
            rho_bound = N_ONE ** (-sig) / (12 * sig)
            print(f"t={t}: x={xf:.3f} y={yf:.3f}: r = zeta - P_x - chi D_y = {mp.nstr(rAFE, 8)}, |r| = {float(abs(rAFE)):.3e}")
            print(f"        zst - P_x - chi D_y - R_N = {mp.nstr(E, 8)}  (|.| = {float(abs(E)):.3e});  R_N tail bound N^-sigma/(12 sigma) = {rho_bound:.1e};  N = {N_ONE}")
            print(f"        zst - P*_x - chi D_y (P*_x = sum w_n n^-s, 'star main sum') = {float(abs(Es)):.3e}  vs |zst| = {float(abs(zst(s))):.4f};  |R| = {float(abs(R_ladder(s))):.4f}")
            # classical error scale: (x^{-sigma} + y^{sigma-1} t^{1/2-sigma}) log t
            scale = (xf ** (-sig) + yf ** (sig - 1) * t ** (0.5 - sig)) * np.log(t)
            print(f"        classical error scale (x^-sigma + y^(sigma-1) t^(1/2-sigma)) log t = {scale:.3e}")

    print("\n=== (A') long one-sum truncation at s = 1/2 + 50 i: zst(s) - sum_{n<=x} w_n n^-s ===")
    s = mp.mpc('0.5') + 50j
    for x in (1000, 10000, 100000):
        tailR = x ** (-0.5) / 6.0
        E = zst(s) - dsum(Wv, s, x)
        print(f"x={x}: zst - sum_{{n<=x}} w_n n^-s = {mp.nstr(E, 6)}, |.| = {float(abs(E)):.3e}; tail of R-part <= x^(-1/2)/6 = {tailR:.2e}; this is dominated by the Dirichlet-series tail of zeta itself.")

    print("\n=== (B) quotient-defect identity at s = 1/4 + 3i ===")
    s = mp.mpc('0.25') + 3j
    lhs = zst(s) / mp.zeta(s) - zst(1 - s) / mp.zeta(1 - s)
    rhs = R_ladder(s) / mp.zeta(s) - R_ladder(1 - s) / mp.zeta(1 - s)
    print(f"LHS = {mp.nstr(lhs, 20)}\nRHS = {mp.nstr(rhs, 20)}\n|LHS-RHS| = {mp.nstr(abs(lhs - rhs), 3)}")

    print("\n=== (C) Laurent expansion of zst/zeta at s = 1 ===")
    g0s = mp.mpf('0.446510774695811106'); g1s = mp.mpf('-0.15008709943155925486'); g1 = mp.mpf('-0.07281584548367672486')
    c1 = g0s - mp.euler
    c2 = g1 - g1s + mp.euler * (mp.euler - g0s)
    print(f"gamma*_0 - gamma = {mp.nstr(c1, 20)};  predicted u^2 coefficient = gamma_1 - gamma*_1 + gamma(gamma - gamma*_0) = {mp.nstr(c2, 15)}")
    for hh in ('1e-1', '1e-2', '1e-3', '1e-4', '1e-5'):
        u = mp.mpf(hh)
        ratio = zst(1 + u) / mp.zeta(1 + u)
        est1 = (ratio - 1) / u
        est2 = (ratio - 1 - c1 * u) / u ** 2
        print(f"h={hh}: (zst/zeta - 1)/h = {mp.nstr(est1, 18)}  diff from gamma*_0-gamma: {mp.nstr(est1 - c1, 3)};  2nd coeff estimate = {mp.nstr(est2, 10)}")
    print(f"R(1) from ladder = {mp.nstr(R_ladder(mp.mpf(1)), 22)}")
    print(f"R'(1) estimate (gamma*_1 - gamma_1 = -R'(1)) : gamma*_1 - gamma_1 = {mp.nstr(g1s - g1, 15)}")
    # direct check of R'(1) via -sum (w_n-1) log n / n + ladder correction: use finite difference of R_ladder
    h = mp.mpf('1e-6')
    print(f"R'(1) by central difference = {mp.nstr((R_ladder(1 + h) - R_ladder(1 - h)) / (2 * h), 15)};  -(gamma*_1 - gamma_1) = {mp.nstr(-(g1s - g1), 15)}")

    print("\n=== (D) Dirichlet series zst/zeta = w_1 + sum_{n>=2} c_n n^-s at sigma = 2 ===")
    N = N_ONE
    M = np.ones(N + 1, dtype=np.int64); M[0] = 0
    is_comp = np.zeros(N + 1, dtype=bool)
    primes = []
    for i in range(2, N + 1):
        if not is_comp[i]:
            primes.append(i); M[i] = -1
        for p in primes:
            ip = i * p
            if ip > N: break
            is_comp[ip] = True
            if i % p == 0:
                M[ip] = 0; break
            else:
                M[ip] = -M[i]
    c = np.zeros(N + 1)
    for d in range(1, N + 1):
        if M[d] == 0: continue
        seg = c[d::d]
        c[d::d] += float(M[d]) * WM1[:len(seg)]
    print(f"mobius check: mu(1..10) = {M[1:11].tolist()}")
    print(f"c_1 = {c[1]:.12f} (expect w_1-1 = {w1-1:.12f}); c_2 = {c[2]:.12f} (expect w_2-w_1 = {float(W_MP[2])-w1:.12f}); c_4 = {c[4]:.12f} (expect w_4-w_2 = {float(W_MP[4])-float(W_MP[2]):.12f}); c_12 = {c[12]:.12f}")
    for Nn in (1000, 10000, 100000):
        val = mp.mpf(w1) + mp.mpf(float(np.sum(c[2:Nn + 1] * np.exp(-2 * LOGN1[1:Nn]))))
        tail = Nn ** (-1) * float(mp.zeta(4)) / 12
        print(f"N={Nn}: w_1 + sum_{{n>=2}} c_n/n^2 = {mp.nstr(val, 15)};  zst(2)/zeta(2) = {mp.nstr(zst(2)/mp.zeta(2), 15)}; diff = {mp.nstr(val - zst(2)/mp.zeta(2), 3)}; tail bound zeta(2 sigma)/(12(sigma-1) N^(sigma-1)) = {tail:.1e}")
    # also at sigma = 1.5
    Nn = 100000
    val = mp.mpf(w1) + mp.mpf(float(np.sum(c[2:Nn + 1] * np.exp(-1.5 * LOGN1[1:Nn]))))
    S2 = float(np.sum(WM1 ** 2 / np.arange(1, N_ONE + 1, dtype=float)))
    print(f"S_2 = sum (1-w_n)^2/n (incl. n=1) = {S2:.12f};  2R(1)+S_2 = {2*float(mp.re(R_ladder(mp.mpf(1))))+S2:.12f};  2 gamma*_0 - 1 + S_2 = {2*float(g0s)-1+S2:.12f}")
    print(f"sigma=1.5, N={Nn}: w_1 + sum c_n n^-1.5 = {mp.nstr(val, 15)};  zst(1.5)/zeta(1.5) = {mp.nstr(mp.sqrt(2*mp.pi)/mp.zeta(mp.mpf('1.5')), 15)}")
    print(f"sum |c_n| n^-2 (N={N}) = {float(np.sum(np.abs(c[1:]) * np.exp(-2 * LOGN1))):.6f}; bound zeta(3)/(12 zeta(2)) = {float(mp.zeta(3)/(12*mp.zeta(2))):.6f}")
    print(f"bound zeta(2) zeta(3)/12 of Prop. prop:growth-quotient(i) at sigma = 2: {float(mp.zeta(2)*mp.zeta(3)/12):.6f}")
