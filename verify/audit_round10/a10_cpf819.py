# Audit round 10, part B: exact check of the numeric claim in ch3_prob.tex L268 (obs:pf3-Q):
#   "The coefficients c^PF_n are positive for 2 <= n <= 818, and the first negative one is
#    c^PF_819 ~ -3.79e-9"
# where C_PF(w) = N(w)/w^7 with (delta = 1-w, t = -w - log(1-w) = sum_{k>=1} w^k/k)
#   N(w) = w^6(1+2d) - 2 d w^4 (5+4d) t + d w^2 (1+23d+12d^2) t^2 - 6 d^3 (3+d) t^3.
# Read-only; exact rational arithmetic (Kronecker substitution for the polynomial products).
import math
import sys
from fractions import Fraction as Fr

sys.stdout.reconfigure(line_buffering=True)
M = 826                       # highest w-power needed (c^PF_819 = [w^826] N)
L = math.lcm(*range(1, M + 1))
# t = -w - log(1-w) = sum_{k>=2} w^k/k = h(w)  (starts at w^2/2);  t = T/L,  T(w) = sum_{k>=2} (L/k) w^k
T = [0, 0] + [L // k for k in range(2, M + 1)]
B = 3 * L.bit_length() + 64   # bits of padding per coefficient (t^3 coefficients ~ L^3)


def pack(coeff):
    x = 0
    for k in range(len(coeff) - 1, -1, -1):
        x = (x << B) | coeff[k]
    return x


def unpack(x, n):
    out = []
    mask = (1 << B) - 1
    for _ in range(n + 1):
        out.append(x & mask)
        x >>= B
    return out


X = pack(T)
X2 = unpack(X * X, M)
X3 = unpack(X * X * X, M)
L2, L3 = L * L, L ** 3
# [w^n] t = 1/n (n>=2), [w^n] t^2 = X2[n]/L^2, [w^n] t^3 = X3[n]/L^3
assert Fr(X2[4], L2) == Fr(1, 4)            # t^2 = w^4/4 + ...
assert Fr(X3[6], L3) == Fr(1, 8)            # t^3 = w^6/8 + ...
assert Fr(X3[7], L3) == Fr(1, 4)            # ... + w^7/4 + ...


def t1(n):
    return Fr(1, n) if n >= 2 else Fr(0)


def t2(n):
    return Fr(X2[n], L2) if n >= 0 else Fr(0)


def t3(n):
    return Fr(X3[n], L3) if n >= 0 else Fr(0)


def Ncoef(n):
    # w^6 (1 + 2(1-w)) = 3w^6 - 2w^7
    v = Fr(3 if n == 6 else (-2 if n == 7 else 0))
    # -2 d w^4 (5+4d) t = -2 w^4 (9 - 13w + 4w^2) t
    v += -2 * (9 * t1(n - 4) - 13 * t1(n - 5) + 4 * t1(n - 6))
    # d w^2 (1+23d+12d^2) t^2 = w^2 (36 - 83w + 59w^2 - 12w^3) t^2
    v += 36 * t2(n - 2) - 83 * t2(n - 3) + 59 * t2(n - 4) - 12 * t2(n - 5)
    # -6 d^3 (3+d) t^3 = -6 (4 - 13w + 15w^2 - 7w^3 + w^4) t^3
    v += -6 * (4 * t3(n) - 13 * t3(n - 1) + 15 * t3(n - 2) - 7 * t3(n - 3) + t3(n - 4))
    return v


c = {}                      # c^PF_n = [w^{n+7}] N
for n in range(2, 820):
    c[n] = Ncoef(n + 7)
first_neg = min(n for n in c if c[n] < 0)
print("c^PF_2..c^PF_6 =", [str(c[n]) for n in range(2, 7)])
print("all c^PF_n > 0 for 2 <= n <= 818 :", all(c[n] > 0 for n in range(2, 819)))
print("first negative index              :", first_neg)
print("c^PF_819 =", c[819], "=", float(c[819]), "  (text: ~ -3.79e-9)")
print("c^PF_819 to 3 s.f.:", "%.3e" % float(c[819]))
# N(1): delta = 0, t = 1  =>  N(1) = 1 - 0 + 0 - 0 = 1, so C_PF(1^-) = N(1)/1 = 1
print("N(1) = 1 (delta=0, t=1) => C_PF(1^-) = 1  [exact by substitution]")
