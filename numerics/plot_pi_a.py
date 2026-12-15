#!/usr/bin/env python3
"""
Plot of the star prime-power counting function
    Pi_a(x) = sum_{n<=x} Lambda_a(n)/log n = sum_{n<=x} c_n,
the inverse Mellin transform of log(zeta_G*(s)/w_1), compared with the
classical Riemann Pi(x) = sum_{p^k<=x} 1/k, the jumps c_n, and the defect
Q(x) = Pi_a(x) - Pi(x) up to x = 10^6 (numpy / float64).

Output: numerics/plots/pi_a.png
"""
import os
import math
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.special import gammaln

N = 10 ** 6
n = np.arange(N + 1, dtype=float)
logn = np.log(np.maximum(n, 1.0))
w = np.exp(0.5 * math.log(2 * math.pi) + (n + 0.5) * logn - n - gammaln(n + 1))
w[0] = 0.0
A = w / w[1]
logA = A * logn
logA[0] = logA[1] = 0.0

# c = log_*(A):  log(1+z) = sum_k (-1)^{k+1} z^{*k}/k under Dirichlet convolution,
# with z = A - delta_1 (z_1 = 0, z_n = A_n for n >= 2);  only k <= log2(N) matter.
z = A.copy()
z[0] = z[1] = 0.0
c = np.zeros(N + 1)
conv = z.copy()
k, sign = 1, 1.0
while 2 ** k <= N:
    c += sign * conv / k
    nxt = np.zeros(N + 1)
    for m in range(2 ** k, N // 2 + 1):
        if conv[m] != 0.0:
            nxt[2 * m::m] += conv[m] * z[2:N // m + 1]
    conv = nxt
    k += 1
    sign = -sign
# cross-check on n <= 2000 against the direct route
#   Lambda_a(n) = (log(.) A) * b,  b = convolution inverse of A,  c_n = Lambda_a(n)/log n
N0 = 2000
b = np.zeros(N0 + 1)
b[1] = 1.0
for kk in range(2, N0 + 1):
    b[kk] = -sum(A[dd] * b[kk // dd] for dd in range(2, kk + 1) if kk % dd == 0)
La = np.zeros(N0 + 1)
for dd in range(1, N0 + 1):
    m = np.arange(1, N0 // dd + 1)
    La[m * dd] += (A[m] * logn[m]) * b[dd]
c_direct = np.zeros(N0 + 1)
c_direct[2:N0 + 1] = La[2:N0 + 1] / logn[2:N0 + 1]
print("max |c_n(log-series) - c_n(convolution)|, n<=%d: %.2e" % (N0, np.max(np.abs(c[2:N0 + 1] - c_direct[2:N0 + 1]))))
assert np.max(np.abs(c[2:N0 + 1] - c_direct[2:N0 + 1])) < 1e-10

# classical Lambda(n)/log n
lam = np.zeros(N + 1)
spf = np.zeros(N + 1, dtype=np.int64)
for i in range(2, N + 1):
    if spf[i] == 0:
        spf[i::i][spf[i::i] == 0] = i
nn = np.arange(2, N + 1)
p = spf[nn]
q = nn // p
k2 = np.ones(len(nn), dtype=int)
mask = (q % p) == 0
while mask.any():
    q[mask] //= p[mask]
    k2[mask] += 1
    mask = (q % p) == 0
lam[nn[q == 1]] = 1.0 / k2[q == 1]

Pi_a = np.cumsum(c)
Pi_c = np.cumsum(lam)
Q = Pi_a - Pi_c
xs = np.arange(N + 1, dtype=float)

fig, ax = plt.subplots(3, 1, figsize=(9, 11))

# (a) jumps c_n for n <= 60
n0 = 60
ns = np.arange(2, n0 + 1)
primes = [k for k in ns if spf[k] == k]
ppowers = [k for k in ns if lam[k] != 0 and spf[k] != k]
others = [k for k in ns if lam[k] == 0]
ax[0].stem(primes, c[primes], linefmt="C0-", markerfmt="C0o", basefmt=" ", label="primes p:  $c_p=\\Gamma^*(1)/\\Gamma^*(p)$")
ax[0].stem(ppowers, c[ppowers], linefmt="C1-", markerfmt="C1s", basefmt=" ", label="prime powers $p^k$, $k\\geq2$  ($\\approx 1/k$)")
ax[0].stem(others, c[others], linefmt="C2-", markerfmt="C2.", basefmt=" ", label="all other n (small, signed)")
ax[0].axhline(1, color="k", lw=0.5, ls=":")
ax[0].axhline(0, color="k", lw=0.5)
ax[0].set_xlim(0, n0 + 1)
ax[0].set_xlabel("n")
ax[0].set_ylabel("$c_n=\\Lambda_a(n)/\\log n$")
ax[0].set_title("(a) Jumps of $\\Pi_a$:  $\\log(\\zeta_{\\Gamma^*}(s)/w_1)=\\sum_{n\\geq2} c_n n^{-s}$")
ax[0].legend(loc="lower right", fontsize=8)

# (b) Pi_a vs Pi for x <= 200, with li
xb = 200
li = np.array([float(__import__("mpmath").li(x)) if x > 1 else 0.0 for x in range(0, xb + 1)])
ax[1].step(xs[:xb + 1], Pi_a[:xb + 1], where="post", color="C0", label="$\\Pi_a(x)$")
ax[1].step(xs[:xb + 1], Pi_c[:xb + 1], where="post", color="C1", ls="--", label="$\\Pi(x)=\\sum_{p^k\\leq x}1/k$")
ax[1].plot(xs[:xb + 1], li, color="k", lw=0.8, ls=":", label="$\\mathrm{li}(x)$")
ax[1].set_xlabel("x")
ax[1].set_ylabel("count")
ax[1].set_title("(b) Star prime-power counting vs. Riemann's $\\Pi(x)$")
ax[1].legend(loc="upper left", fontsize=8)

# (c) |Q| on log-log axes up to 1e6, with x^{1/2} and x^{1.0326} guides
sl = slice(10, N + 1)
ax[2].loglog(xs[sl], np.abs(Q[sl]), color="C0", lw=0.6, label="$|Q(x)|=|\\Pi_a(x)-\\Pi(x)|$")
ax[2].loglog(xs[sl], 0.03 * xs[sl] ** 0.5, color="k", ls="--", label="$0.03\\,x^{1/2}$ (classical zero scale)")
ax[2].loglog(xs[sl][::50], 0.5 * xs[sl][::50] ** 1.0326, color="C3", ls=":", label="$0.5\\,x^{1.0326}$ (if $\\Theta_*=1.0326$ dominated)")
ax[2].set_xlabel("x")
ax[2].set_ylabel("$|Q(x)|$")
ax[2].set_title("(c) The defect is unbounded and grows like the classical PNT error ($\\sim x^{1/2}$), not like $\\log x$")
ax[2].legend(loc="upper left", fontsize=8)
ax[2].grid(True, which="major", alpha=0.3)

plt.tight_layout()
outdir = os.path.join(os.path.dirname(os.path.abspath(__file__)), "plots")
os.makedirs(outdir, exist_ok=True)
out = os.path.join(outdir, "pi_a.png")
plt.savefig(out, dpi=150)
print("wrote", out)
for lo, hi in ((1, 10 ** 3), (10 ** 3, 10 ** 4), (10 ** 4, 10 ** 5), (10 ** 5, 10 ** 6)):
    i = np.argmax(np.abs(Q[lo:hi + 1])) + lo
    print("x in [%d,%d]: max|Q| = %.3f at x=%d ; /sqrt(x) = %.4f" % (lo, hi, abs(Q[i]), i, abs(Q[i]) / math.sqrt(i)))
print("Pi_a(1e6)=%.3f  Pi(1e6)=%.3f  li=%.3f" % (Pi_a[N], Pi_c[N], float(__import__("mpmath").li(N))))
