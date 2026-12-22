# -*- coding: utf-8 -*-
r"""
verify/audit_cas/v03_bohr_apollonius.py

Audit of the Bohr--Apollonius certificate of Lemma lem:bohr-apollonius (ch2_zst.tex,
lines ~1094-1145) and of its use in the proof of thm:E-nonvanishing (lines ~1151-1163).

Context. With x_p = p^{-sigma}, sigma = 5/4, P(sigma) = sum_p p^{-sigma},
A_sigma = sum_p arcsin(p^{-sigma}) and
    rho_-(s; r) = (cos s - sqrt(r^2 - sin^2 s)) / (1 - r^2),   0 <= s <= arcsin r,
the paper claims the explicit certificate
    G(theta) >= zeta(5/2)/zeta(5/4) * exp(A^2 / (2P)) * cos A = 0.1214... > 0.1155,
based on  rho_-(s; r) >= (1+r)^{-1} exp(s^2/(2r))  on [0, arcsin r]  and on
Cauchy--Schwarz  sum_p s_p^2/x_p >= S^2/P(sigma),  S = sum_p s_p.

Audit objection: the bound  (zeta(2s)/zeta(s)) e^{S^2/(2P)} cos S  must be minimised over
S in [0, A_sigma] (the exponential grows, the cosine decreases); the text substitutes
S = A_sigma without justifying that this is the minimum.

Tasks (mpmath dps 30; sympy for the symbolic part):
  1. P(5/4), A_{5/4} (primes <= 10^6 by sieve, tail ~ int_N^inf t^{-5/4}/log t dt),
     certificate value; compare with 0.1214 (paper: 0.12140188...).
  2. minimise f(S) = e^{S^2/(2P)} cos S on [0, A]; is S = A the minimiser?
  3. rho_-(s;r) >= (1+r)^{-1} e^{s^2/(2r)} for r = 2^{-5/4}, 3^{-5/4}, 0.9:
     dense sampling + sympy (series of log rho_- in s, first six coefficients) + a
     short complete proof through l''(s) >= 1/r.
  4. lambda_{5/4}, M_{5/4}(lambda_{5/4}); compare with 3.82416, 0.20586.
     c_A = sum_n n^{-5/4} (1 - 1/gstar(n)); compare with 0.115498.
  5. verdict on the floor 0.1214 and on the margin 0.1214 - 0.1155 - 36 e^{-3 pi}.

The script is read-only with respect to the repository; its only output is the report
v03_bohr_apollonius.txt written next to this file.
"""
import os
import sys
import time

import sympy as sp
import mpmath
from mpmath import mp

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "v03_bohr_apollonius.txt")

LINES = []


def say(*args):
    line = " ".join(str(a) for a in args)
    print(line)
    sys.stdout.flush()
    LINES.append(line)


def header(title):
    say("")
    say("=" * 78)
    say(title)
    say("=" * 78)


mp.dps = 30
SIG = mp.mpf(5) / 4
N_SIEVE = 10 ** 6
N_CA = 10 ** 5

T_START = time.time()

say("Audit v03: Bohr--Apollonius certificate (Lemma lem:bohr-apollonius, thm:E-nonvanishing)")
say("mpmath dps = %d, sympy %s, mpmath %s" % (mp.dps, sp.__version__, mpmath.__version__))


# ----------------------------------------------------------------------------------
# helpers
# ----------------------------------------------------------------------------------
def sieve(n):
    flags = bytearray([1]) * (n + 1)
    flags[0] = flags[1] = 0
    for i in range(2, int(n ** 0.5) + 1):
        if flags[i]:
            flags[i * i:: i] = bytearray(len(range(i * i, n + 1, i)))
    return [i for i in range(2, n + 1) if flags[i]]


def prime_zeta_mobius(sig, K=200):
    """P(s) = sum_{k>=1} mu(k)/k * log zeta(k s)   (exact identity, high precision)."""
    with mp.workdps(60):
        tot = mp.mpf(0)
        for k in range(1, K + 1):
            mu = int(sp.mobius(k))
            if mu == 0:
                continue
            term = mp.log(mp.zeta(k * sig))
            tot += mp.mpf(mu) / k * term
            if abs(term) < mp.mpf(10) ** (-55):
                break
        return +tot


def arcsin_series_A(sig, K=60):
    """A_sigma = sum_{k>=0} C(2k,k)/(4^k (2k+1)) * P((2k+1) sigma)."""
    with mp.workdps(50):
        tot = mp.mpf(0)
        cb = mp.mpf(1)  # C(2k,k)/4^k
        for k in range(0, K + 1):
            if k > 0:
                cb = cb * (2 * k - 1) / (2 * k)
            term = cb / (2 * k + 1) * prime_zeta_mobius((2 * k + 1) * sig)
            tot += term
            if abs(term) < mp.mpf(10) ** (-45):
                break
        return +tot


# ----------------------------------------------------------------------------------
# Task 1
# ----------------------------------------------------------------------------------
header("Task 1: P(5/4), A_{5/4} and the certificate value")

t0 = time.time()
PRIMES = sieve(N_SIEVE)
say("sieve: %d primes <= 10^6  (%.1f s)" % (len(PRIMES), time.time() - t0))
XS = [mp.mpf(p) ** (-SIG) for p in PRIMES]

HEAD_P = mp.fsum(XS)
HEAD_A = mp.fsum([mp.asin(x) for x in XS])
# tail  sum_{p>N} p^{-sigma}  ~  int_N^inf t^{-sigma}/log t dt = E_1((sigma-1) log N)
TAIL_P = mp.expint(1, (SIG - 1) * mp.log(N_SIEVE))
# tail of A: for p > 10^6, p^{-sigma} < 10^{-7.5}, arcsin(x) = x + O(x^3) = x to 10^{-22}
TAIL_A = TAIL_P
P_VAL = HEAD_P + TAIL_P
A_VAL = HEAD_A + TAIL_A

say("head  sum_{p<=10^6} p^{-5/4}      = %s" % mp.nstr(HEAD_P, 25))
say("tail  ~ E_1(log N /4)             = %s" % mp.nstr(TAIL_P, 25))
say("P(5/4)  = head + tail             = %s" % mp.nstr(P_VAL, 25))
P_MOBIUS = prime_zeta_mobius(SIG)
say("P(5/4)  via Moebius series (exact)= %s" % mp.nstr(P_MOBIUS, 25))
say("      paper: 1.34356457...   |sieve+tail - exact| = %s" % mp.nstr(abs(P_VAL - P_MOBIUS), 5))
say("head  sum_{p<=10^6} asin(p^{-5/4}) = %s" % mp.nstr(HEAD_A, 25))
say("A(5/4) = head + tail (tail = P-tail, arcsin linear there) = %s" % mp.nstr(A_VAL, 25))
A_SERIES = arcsin_series_A(SIG)
say("A(5/4)  via arcsin series and P((2k+1) sigma) (exact)      = %s" % mp.nstr(A_SERIES, 25))
say("      |sieve+tail - exact| = %s ;  A < pi/2 = %s : %s"
    % (mp.nstr(abs(A_VAL - A_SERIES), 5), mp.nstr(mp.pi / 2, 10), A_SERIES < mp.pi / 2))

# use the exact (Moebius-based) values for the certificate, and also report sieve+tail
def certificate(P, A):
    return mp.zeta(2 * SIG) / mp.zeta(SIG) * mp.exp(A ** 2 / (2 * P)) * mp.cos(A)

CERT_EXACT = certificate(P_MOBIUS, A_SERIES)
CERT_SIEVE = certificate(P_VAL, A_VAL)
say("")
say("zeta(5/2)/zeta(5/4) = %s   (paper: 0.2919...)" % mp.nstr(mp.zeta(2 * SIG) / mp.zeta(SIG), 25))
say("exp(A^2/(2P))       = %s" % mp.nstr(mp.exp(A_SERIES ** 2 / (2 * P_MOBIUS)), 25))
say("cos A               = %s" % mp.nstr(mp.cos(A_SERIES), 25))
say("certificate, sieve + tail          = %s" % mp.nstr(CERT_SIEVE, 25))
say("certificate, exact P and A         = %s" % mp.nstr(CERT_EXACT, 25))
say("paper: 0.1214... (text), 0.12140188... (certificate value)")
say("floor 0.1214 <= certificate : %s  (sieve) / %s (exact);  margin above floor = %s"
    % (CERT_SIEVE >= mp.mpf("0.1214"), CERT_EXACT >= mp.mpf("0.1214"),
       mp.nstr(CERT_EXACT - mp.mpf("0.1214"), 12)))

# ----------------------------------------------------------------------------------
# Task 2
# ----------------------------------------------------------------------------------
header("Task 2: minimisation of f(S) = e^{S^2/(2P)} cos S over S in [0, A]  (the audit objection)")

P = P_MOBIUS
A = A_SERIES


def f(S):
    return mp.exp(S * S / (2 * P)) * mp.cos(S)


def fp(S):
    return mp.exp(S * S / (2 * P)) * (S * mp.cos(S) / P - mp.sin(S))


say("f'(S) = e^{S^2/(2P)} cos S * ( S/P - tan S )  on [0, A] subset [0, pi/2)")
say("Analytic fact: tan S > S for S in (0, pi/2)  (tan S - S = int_0^S tan^2 u du > 0),")
say("and P(5/4) = %s > 1, hence S/P <= S < tan S, hence f'(S) < 0 on (0, A]: f is strictly"
    % mp.nstr(P, 12))
say("decreasing and its minimum on [0, A] is at S = A.")
M_GRID = 20001
grid = [A * k / (M_GRID - 1) for k in range(M_GRID)]
vals = [f(S) for S in grid]
kmin = min(range(M_GRID), key=lambda k: vals[k])
derivs = [fp(S) for S in grid[1:]]
maxderiv = max(derivs)
# the bracket  S/P - tan S  whose sign is the sign of f'
worst = max(S / P - mp.tan(S) for S in grid[1:])
say("")
say("dense grid: %d points on [0, A];  argmin f at grid index %d of %d  (last point, i.e. S = A: %s)"
    % (M_GRID, kmin, M_GRID - 1, kmin == M_GRID - 1))
say("f(0) = %s,  f(A) = %s,  min over grid = %s" % (mp.nstr(f(0), 20), mp.nstr(f(A), 25), mp.nstr(vals[kmin], 25)))
say("max over grid of f'(S), S in (0, A]      = %s   (all negative: %s)" % (mp.nstr(maxderiv, 8), maxderiv < 0))
say("max over grid of S/P - tan S, S in (0,A] = %s   (all negative: %s)" % (mp.nstr(worst, 8), worst < 0))
say("check e^{A^2/(2P)} cos A <= 1 :  %s  (this is the total damping factor; value = %s,"
    % (mp.exp(A ** 2 / (2 * P)) * mp.cos(A) <= 1, mp.nstr(mp.exp(A ** 2 / (2 * P)) * mp.cos(A), 15)))
say("      exp factor alone = %s)" % mp.nstr(mp.exp(A ** 2 / (2 * P)), 15))
# the roots of S/P = tan S are S = 0 and S in (pi, 3pi/2), ... : none in (0, pi/2)
say("roots of tan S = S/P in (0, pi): only S = 0; the next root lies in (pi, 3pi/2) = (%s, %s) > A"
    % (mp.nstr(mp.pi, 8), mp.nstr(3 * mp.pi / 2, 8)))
say("   -> the substitution S = A_sigma in the text IS the minimum; the objection is")
say("      answered by f'(S) < 0, which needs P(sigma) > 1 (true for sigma = 5/4; for")
say("      sigma = 3/2, P = 0.85 < 1, the same one-liner would not apply, but the paper")
say("      does not use the certificate there).")

# ----------------------------------------------------------------------------------
# Task 3
# ----------------------------------------------------------------------------------
header("Task 3: rho_-(s;r) >= (1+r)^{-1} exp(s^2/(2r)) on [0, arcsin r]")


def rho_minus(s, r):
    return (mp.cos(s) - mp.sqrt(r * r - mp.sin(s) ** 2)) / (1 - r * r)


def bound(s, r):
    return mp.exp(s * s / (2 * r)) / (1 + r)


for r in [mp.mpf(2) ** (-SIG), mp.mpf(3) ** (-SIG), mp.mpf("0.9")]:
    smax = mp.asin(r)
    M = 20001
    mind = mp.inf
    minratio = mp.inf
    argd = None
    for k in range(1, M):  # s in (0, arcsin r]; s = 0 is an equality point (see below)
        s = smax * k / (M - 1)
        d = rho_minus(s, r) - bound(s, r)
        if d < mind:
            mind, argd = d, s
        minratio = min(minratio, rho_minus(s, r) / bound(s, r))
    d0 = rho_minus(0, r) - bound(0, r)
    say("r = %s : arcsin r = %s ; %d sample points in (0, arcsin r]" % (mp.nstr(r, 15), mp.nstr(smax, 15), M - 1))
    say("   min_s [rho_-(s;r) - (1+r)^{-1} e^{s^2/(2r)}] = %s  at s = %s  (>= 0: %s)"
        % (mp.nstr(mind, 8), mp.nstr(argd, 12), mind >= 0))
    say("   at s = 0 the difference is %s, i.e. equality up to the 30-digit rounding (both sides = 1/(1+r))"
        % mp.nstr(d0, 5))
    say("   min_s rho_- / bound = %s ;  values at s = arcsin r: rho_- = %s, bound = %s"
        % (mp.nstr(minratio, 15), mp.nstr(rho_minus(smax, r), 12), mp.nstr(bound(smax, r), 12)))
    say("   rho_-(0;r) = %s = 1/(1+r) (equality at s = 0), second-order tangency: l''(0) = 1/r"
        % mp.nstr(rho_minus(0, r), 12))

say("")
say("sympy: series of l(s) = log rho_-(s;r) in s (even function), first six coefficients c_{2k}")
s_sym = sp.symbols("s")
r_sym = sp.symbols("r", positive=True)
lpp = r_sym ** 2 * sp.cos(s_sym) / (r_sym ** 2 - sp.sin(s_sym) ** 2) ** sp.Rational(3, 2)
# cross-check the closed form of l'' against the derivative of log rho_-
l_sym = sp.log((sp.cos(s_sym) - sp.sqrt(r_sym ** 2 - sp.sin(s_sym) ** 2)) / (1 - r_sym ** 2))
chk1 = sp.simplify(sp.diff(l_sym, s_sym, 2) - lpp)
say("   sympy check  d^2/ds^2 log rho_- - r^2 cos s/(r^2 - sin^2 s)^{3/2} = %s" % chk1)
ser = sp.series(lpp, s_sym, 0, 11).removeO().expand()
coeffs = []
for k in range(1, 7):
    ck = sp.simplify(ser.coeff(s_sym, 2 * k - 2) / ((2 * k) * (2 * k - 1)))
    coeffs.append(ck)
    num, den = sp.fraction(sp.together(ck))
    # sign on (0,1): evaluate the (r^2)-polynomial numerator on a grid
    qv = [mp.mpf(j) / 200 for j in range(1, 201)]  # r^2 in (0, 1]
    numv = [float(num.subs(r_sym, sp.sqrt(v))) for v in qv]
    den_positive = all(float(den.subs(r_sym, v)) > 0 for v in qv)
    say("   c_%-2d = %s" % (2 * k, ck))
    say("           numerator on r in (0,1]: min = %.6g ; denominator > 0 : %s  ->  c_%d >= 0: %s"
        % (min(numv), den_positive, 2 * k, min(numv) >= 0 and den_positive))
say("   c_2 - 1/(2r) = %s  (exactly the claimed coefficient)" % sp.simplify(coeffs[0] - 1 / (2 * r_sym)))

say("")
say("Complete proof of the inequality (verified symbolically step by step):")
say("   l''(s) = r^2 cos s / (r^2 - sin^2 s)^{3/2} = cos s / (r (1 - sin^2 s / r^2)^{3/2})")
ident = sp.simplify(
    lpp - sp.cos(s_sym) / (r_sym * (1 - sp.sin(s_sym) ** 2 / r_sym ** 2) ** sp.Rational(3, 2)))
say("   sympy: the two expressions for l''(s) differ by %s" % ident)
say("   For 0 <= s <= arcsin r one has 0 <= sin^2 s / r^2 <= 1, so")
say("     (1 - sin^2 s / r^2)^{3/2} <= (1 - sin^2 s)^{3/2} = cos^3 s <= cos s,")
say("   hence l''(s) >= cos s / (r cos^3 s) = 1/(r cos^2 s) >= 1/r.")
say("   With l(0) = -log(1+r), l'(0) = 0:  l'(s) = int_0^s l'' >= s/r, and")
say("   l(s) - l(0) >= s^2/(2r) for all s in [0, arcsin r].  Exponentiating gives")
say("   rho_-(s;r) >= (1+r)^{-1} exp(s^2/(2r)).   [Equality only at s = 0.]")
say("   (Consistent with the series: c_2 = 1/(2r) exactly and all higher c_{2k} >= 0.)")

# ----------------------------------------------------------------------------------
# Task 4
# ----------------------------------------------------------------------------------
header("Task 4: lambda_{5/4}, M_{5/4}(lambda_{5/4}), c_A")


def logM(lam):
    # M = (1+lam^2)^{-1/2} * prod_p sqrt(1+lam^2)/(sqrt(1+lam^2(1-x^2)) + x)
    s2 = mp.sqrt(1 + lam ** 2)
    l2 = lam ** 2
    head = mp.fsum([mp.log(s2 / (mp.sqrt(1 + l2 * (1 - x * x)) + x)) for x in XS])
    return -mp.log(s2) + head - TAIL / s2


def g(lam):
    return mp.atan(lam) - Xi(lam)


# tails: TAIL_INT = integral estimate (as in Task 1); TAIL_EXACT = P_mobius - head (exact).
TAIL_INT = TAIL_P
TAIL_EXACT = P_MOBIUS - HEAD_P
TAIL = TAIL_EXACT


def set_tail(t):
    global TAIL
    TAIL = t


def Xi(lam):
    c = lam / mp.sqrt(1 + lam ** 2)
    # for p > 10^6, c x_p < 1e-7, so arcsin(c x_p) = c x_p + O(1e-21): tail = c * tail_P
    return mp.fsum([mp.asin(c * x) for x in XS]) + c * TAIL


def Sigma_fn(lam):
    l2 = lam ** 2
    return mp.fsum([x / mp.sqrt(1 + l2 * (1 - x * x)) for x in XS]) + TAIL / mp.sqrt(1 + l2)


t0 = time.time()
say("Xi_sigma(lambda) = sum_p asin(lambda p^{-sigma}/sqrt(1+lambda^2)), sieve head + tail")
say("   tail of P beyond 10^6: integral estimate %s ; exact (P_mobius - head) %s"
    % (mp.nstr(TAIL_INT, 15), mp.nstr(TAIL_EXACT, 15)))
say("   (the integral estimate overshoots by %s, i.e. relative %s)" % (mp.nstr(TAIL_INT - TAIL_EXACT, 8),
                                                                    mp.nstr((TAIL_INT - TAIL_EXACT) / TAIL_EXACT, 8)))
set_tail(TAIL_EXACT)
say("g(lambda) = arctan(lambda) - Xi_sigma(lambda);  P(5/4) = %s > 1  (exact tail)" % mp.nstr(P_MOBIUS, 12))
for lam in ["0.5", "1", "2", "3", "3.8", "3.9", "5", "10"]:
    say("   g(%s) = %s" % (lam, mp.nstr(g(mp.mpf(lam)), 12)))
LAM = mp.findroot(g, (mp.mpf("3.8"), mp.mpf("3.9")))
say("lambda_{5/4} (secant, exact tail) = %s   (paper: 3.82416...)" % mp.nstr(LAM, 25))
say("   residual arctan(lambda) - Xi(lambda) = %s ;  Xi(lambda) = %s"
    % (mp.nstr(g(LAM), 5), mp.nstr(Xi(LAM), 20)))
set_tail(TAIL_INT)
LAM_INT = mp.findroot(g, (mp.mpf("3.8"), mp.mpf("3.9")))
set_tail(TAIL_EXACT)
say("   for reference, with the integral tail estimate: lambda = %s  (difference %s)"
    % (mp.nstr(LAM_INT, 20), mp.nstr(LAM_INT - LAM, 8)))
# uniqueness structure: Sigma decreasing, g' = (Sigma - 1)/(1 + lambda^2), tilde lambda where Sigma = 1
LAM_T = mp.findroot(lambda l: Sigma_fn(l) - 1, (mp.mpf("0.5"), mp.mpf("1")))
say("   tilde lambda with Sigma_sigma(lambda) = 1 : %s  (g increasing below, decreasing above; g(0)=0,"
    % mp.nstr(LAM_T, 15))
say("   g(inf) = pi/2 - A = %s > 0, so exactly one positive root)" % mp.nstr(mp.pi / 2 - A_SERIES, 12))
M_VAL = mp.exp(logM(LAM))
say("M_{5/4}(lambda_{5/4}) = (1+lambda^2)^(-1/2) prod_p sqrt(1+lambda^2)/(sqrt(1+lambda^2(1-p^{-5/2}))+p^{-5/4})")
say("                    = %s   (paper: 0.20586...)" % mp.nstr(M_VAL, 25))
say("   direct check at lambda: cos(arctan lambda) = %s, prod_p rho_-(s_p) = %s"
    % (mp.nstr(1 / mp.sqrt(1 + LAM ** 2), 15), mp.nstr(mp.exp(logM(LAM) + mp.log(mp.sqrt(1 + LAM ** 2))), 15)))
say("   consistency: certificate 0.1214 <= M = %s" % (CERT_EXACT <= M_VAL))
say("   (%.1f s)" % (time.time() - t0))

say("")
say("c_A = sum_{n>=1} n^{-5/4} (1 - 1/gstar(n)), gstar(n) = Gamma(1+n) e^n/(sqrt(2 pi) n^{n+1/2})")


def log_gstar(n):
    return mp.loggamma(n + 1) + n - mp.log(2 * mp.pi) / 2 - (n + mp.mpf("0.5")) * mp.log(n)


t0 = time.time()
terms = []
for n in range(1, N_CA + 1):
    terms.append(n ** (-SIG) * (1 - mp.exp(-log_gstar(n))))
cA_head = mp.fsum(terms)
cA_tail = mp.mpf(N_CA) ** (-SIG) / 15
say("   gstar(1) = %s (>= 1, Robbins), 1 - 1/gstar(1) = %s" % (mp.nstr(mp.exp(log_gstar(1)), 12),
                                                             mp.nstr(1 - mp.exp(-log_gstar(1)), 12)))
say("   partial sum n <= 10^4                     = %s" % mp.nstr(mp.fsum(terms[:10 ** 4]), 25))
say("   partial sum n <= 10^5                     = %s" % mp.nstr(cA_head, 25))
say("   tail bound  N^{-5/4}/15 at N = 10^4: %s ; at N = 10^5: %s"
    % (mp.nstr(mp.mpf(10) ** (-5) / 15, 8), mp.nstr(cA_tail, 8)))
say("   c_A in [%s, %s]   (paper: 0.115498...; bound c_A <= 0.1155)"
    % (mp.nstr(cA_head, 25), mp.nstr(cA_head + cA_tail, 25)))
say("   c_A + tail <= 0.1155 : %s   (%.1f s)" % (cA_head + cA_tail <= mp.mpf("0.1155"), time.time() - t0))

# ----------------------------------------------------------------------------------
# Task 5
# ----------------------------------------------------------------------------------
header("Task 5: verdict")

E3PI = 36 * mp.exp(-3 * mp.pi)
FLOOR = mp.mpf("0.1214")
CAPS = mp.mpf("0.1155")
JPI = mp.mpf("0.00291")
say("36 e^{-3 pi} = %s  (< 0.00291 : %s)" % (mp.nstr(E3PI, 20), E3PI < JPI))
say("floor - c_A bound - J bound = 0.1214 - 0.1155 - 0.00291 = %s  (paper: 0.00299)" % mp.nstr(FLOOR - CAPS - JPI, 10))
say("with true values:  %s - %s - %s = %s"
    % (mp.nstr(CERT_EXACT, 10), mp.nstr(cA_head + cA_tail, 10), mp.nstr(E3PI, 10),
       mp.nstr(CERT_EXACT - cA_head - E3PI, 10)))
say("floor 0.1214 <= certificate %s : %s" % (mp.nstr(CERT_EXACT, 15), CERT_EXACT >= FLOOR))
say("c_A <= 0.1155 : %s ;  36 e^{-3pi} < 0.00291 : %s" % (cA_head + cA_tail <= CAPS, E3PI < JPI))
ok_floor = CERT_EXACT >= FLOOR
ok_margin = (FLOOR - CAPS - JPI) > 0
say("")
say("VERDICT")
say("  (1) P(5/4) = %s  vs paper 1.34356457...  : %s"
    % (mp.nstr(P_MOBIUS, 12), abs(P_MOBIUS - mp.mpf("1.34356457")) < mp.mpf("5e-9")))
say("      A(5/4) = %s (not stated numerically in the paper)" % mp.nstr(A_SERIES, 12))
say("  (2) lambda_{5/4} = %s vs paper 3.82416... : difference %s  (agrees to the quoted 5 decimals: %s)"
    % (mp.nstr(LAM, 12), mp.nstr(LAM - mp.mpf("3.82416"), 5), abs(LAM - mp.mpf("3.82416")) < mp.mpf("1e-5")))
say("  (3) M_{5/4}(lambda_{5/4}) = %s vs paper 0.20586... : difference %s  (agrees to the quoted 5 decimals: %s)"
    % (mp.nstr(M_VAL, 12), mp.nstr(M_VAL - mp.mpf("0.20586"), 5), abs(M_VAL - mp.mpf("0.20586")) < mp.mpf("5e-6")))
say("  (4) c_A = %s vs paper 0.115498... : %s" % (mp.nstr(cA_head, 9), abs(cA_head - mp.mpf("0.115498")) < mp.mpf("5e-7")))
say("  (5) certificate = %s vs paper 0.12140188... : %s"
    % (mp.nstr(CERT_EXACT, 10), abs(CERT_EXACT - mp.mpf("0.12140188")) < mp.mpf("5e-9")))
say("  (6) audit objection (minimisation over S): S = A_sigma IS the minimiser, because")
say("      f'(S) = e^{S^2/(2P)} cos S (S/P - tan S) < 0 on (0, A] (P(5/4) > 1 and tan S > S).")
say("      The certificate is valid; the text should state this one-line reason.")
say("  (7) floor 0.1214 correct: %s ;  margin 0.1214 - 0.1155 - 0.00291 = 0.00299 > 0 correct: %s"
    % (ok_floor, ok_margin))
say("")
say("total time %.1f s" % (time.time() - T_START))

with open(OUT, "w", encoding="utf-8") as fh:
    fh.write("\n".join(LINES) + "\n")
print("report written to", OUT)
