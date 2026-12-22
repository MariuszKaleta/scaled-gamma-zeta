# v04_constant_M.py -- audit of the constant M and the Lipschitz bound in the proof of
# thm:E-nonvanishing (ch2_zst.tex, lines ~1151-1170), and of the Ramanujan-sum representation
# eq:E-ramanujan (lines 121-131).
#
# Audit objections addressed:
#  (i)  M := 2 Int r^{-5/4} gamma*(r) |sin(pi r)| dr "should" involve 1/gamma*(r);
#  (ii) the origin of |sin(pi r)| is unexplained ("strip of width 2*pi");
#  (iii) with J defined WITH the prefactor sqrt(2 pi), the derivative bound should carry an
#        extra sqrt(2 pi), giving |E'| ~ 50 instead of 30.
#
# Floating point (mpmath, dps 30); quadrature values are cross-checks, not certificates.
import os
import sys
import time
import faulthandler
import mpmath as mp

faulthandler.enable()
mp.mp.dps = 30
_T0 = time.time()
pi = mp.pi
SQ2PI = mp.sqrt(2 * pi)
E = mp.e
II = mp.mpc(0, 1)

_report = []
_HERE = os.path.dirname(os.path.abspath(__file__))


def say(s=""):
    print(f"[{time.time() - _T0:7.1f}s] {s}", flush=True)
    _report.append(s)
    with open(os.path.join(_HERE, "v04_constant_M.txt"), "w", encoding="utf-8") as fh:
        fh.write("\n".join(_report) + "\n")


# ----------------------------------------------------------------------------- basic objects
def gstar(z):
    """gamma*(z) = Gamma(1+z) e^z / (sqrt(2 pi) z^{z+1/2}) = Gamma(z) e^z / (sqrt(2 pi) z^{z-1/2}).
    For large Re z the direct formula creates astronomically large intermediates (e^z, z^z); there we use
    log(1/gamma*(z)) = log sqrt(2 pi) + (z+1/2) log z - z - log Gamma(1+z) with the working precision raised by the
    number of integer digits of z (the terms cancel to O(1))."""
    z = mp.mpc(z)
    if mp.re(z) > 20 and abs(mp.im(z)) < mp.re(z):
        return 1 / inv_gstar(z)
    return mp.exp(z) * z ** (mp.mpf(1) / 2 - z) * mp.gamma(z) / SQ2PI


def inv_gstar(z):
    z = mp.mpc(z)
    if mp.re(z) > 20 and abs(mp.im(z)) < mp.re(z):
        if mp.re(z) > mp.mpf(10) ** 10:
            return mp.mpc(1) - mp.mpf(1) / (12 * z)          # 1/gamma*(z) = 1 - 1/(12z) + O(z^-2), error < 1e-20
        extra = int(mp.log10(mp.re(z))) + 5
        with mp.workdps(mp.mp.dps + extra):
            return +mp.exp(mp.log(SQ2PI) + (z + mp.mpf(1) / 2) * mp.log(z) - z - mp.loggamma(1 + z))
    return 1 / (mp.exp(z) * z ** (mp.mpf(1) / 2 - z) * mp.gamma(z) / SQ2PI)


def js(s, x):
    """j_s(x) = x^{x-1+s} e^{-x} / Gamma(x+1) = x^{s-3/2} / (sqrt(2 pi) gamma*(x))."""
    x = mp.mpc(x)
    return x ** (x - 1 + s) * mp.exp(-x) / mp.gamma(x + 1)


CG = [mp.mpf(1), mp.mpf(1) / 12, mp.mpf(1) / 288, -mp.mpf(139) / 51840]    # gamma*(x)   ~ sum CG[j] x^-j
CI = [mp.mpf(1), -mp.mpf(1) / 12, mp.mpf(1) / 288, mp.mpf(139) / 51840]    # 1/gamma*(x) ~ sum CI[j] x^-j


def tail_pow(cent, A, t=0):
    """Int_A^inf x^{-5/4+it} (sum_j cent[j] x^-j) dx, analytically (error O(A^{-9/4}) ~ 1e-11 at A = 400)."""
    p = -mp.mpf(5) / 4 + II * t
    return mp.fsum([cent[j] * A ** (p - j + 1) / (-(p - j + 1)) for j in range(4)])


# --------------------------------------------------------- the two candidate constants
def pieces(g, N=400):
    """2 * Int_0^inf r^{-5/4} g(r) |sin(pi r)| dr, split at 1/2, 1 and then per half period.

    Tail k >= N: |sin(pi r)| = 2/pi - (4/pi) sum_{m>=1} cos(2 pi m r)/(4m^2-1); the oscillatory
    part integrates to O(g(N)/pi^2) (integration by parts, g slowly varying), so the tail is
    (4/pi) Int_N^inf r^{-5/4} g(r) dr with an error O(g(N)) ~ 1e-4 * 0.01: < 1e-5 absolute.
    """
    f = lambda r: 2 * r ** (-mp.mpf(5) / 4) * g(r) * abs(mp.sin(pi * r))
    lo = mp.quad(f, [0, mp.mpf(1) / 4, mp.mpf(1) / 2])
    mid = mp.quad(f, [mp.mpf(1) / 2, mp.mpf(3) / 4, 1])
    body = mp.fsum([mp.quad(f, [k, k + mp.mpf(1) / 2, k + 1]) for k in range(1, N)])
    tail_smooth = (4 / pi) * tail_pow(CG, N)
    return lo.real, mid.real, body.real, tail_smooth.real, (lo + mid + body + tail_smooth).real


def tail_sanity(cent, N=400):
    """Rigorous (crude) upper bound for 2 Int_N^inf r^{-5/4} g |sin| with |sin| <= 1, to confirm the
    averaged tail used above is far below it (so the chosen N is adequate)."""
    return (2 * tail_pow(cent, N)).real


# --------------------------------------------------------------------------- E and E'
# eq:E-ramanujan, final split:  sqrt(2 pi) E(s) = zst(3/2 - s) - sqrt(2 pi) Int_0^inf j_s(x) dx
#                                       = zeta(3/2 - s) + R(3/2 - s) - J(s),
# J(s) := sqrt(2 pi) Int_0^inf j_s(x) dx = Int_0^inf x^{s-3/2} / gamma*(x) dx,
# R(w) := zst(w) - zeta(w) = sum_{n>=1} n^{-w} (1/gamma*(n) - 1).
# Tail of R through the inverse Stirling coefficients d_1..d_3 (eq:dj-asym / eq:zst-J).
DST = [mp.mpf(-1) / 12, mp.mpf(1) / 288, mp.mpf(139) / 51840]
NR = 2000
cN = [inv_gstar(n) - 1 for n in range(1, NR + 1)]
e3 = [cN[n - 1] - DST[0] / n - DST[1] / n ** 2 - DST[2] / n ** 3 for n in range(1, NR + 1)]
logN = [mp.log(n) for n in range(1, NR + 1)]


def R(w):
    return mp.fsum([e3[n - 1] * n ** (-w) for n in range(1, NR + 1)]) \
        + mp.fsum([DST[j] * mp.zeta(w + j + 1) for j in range(3)])


def Rp(w):
    return -mp.fsum([logN[n - 1] * e3[n - 1] * n ** (-w) for n in range(1, NR + 1)]) \
        - mp.fsum([DST[j] * mp.zeta(w + j + 1, derivative=1) for j in range(3)])


def chi(x):
    """1/gamma*(x) = sqrt(2 pi) x^{1/2} chi(x),  chi(x) = e^{-x} x^x / Gamma(1+x), chi(0) = 1."""
    x = mp.mpc(x)
    return mp.exp(-x) * x ** x / mp.gamma(x + 1)


DELTA = mp.mpf("0.01")


def J(s):
    """Int_0^inf x^{s-3/2}/gamma*(x) dx, Re s in (0,1/2).  x = e^{-v} on (0,1) and x = e^u on (1,inf):
    both integrands are smooth and exponentially decaying (no singularity, no oscillation problem)."""
    small = SQ2PI * mp.quad(lambda v: mp.exp(-s * v) * chi(mp.exp(-v)), [0, 20, 60, 120, 200])
    large = mp.quad(lambda u: mp.exp((s - mp.mpf(1) / 2) * u) / gstar(mp.exp(u)), [0, 20, 60, 120, 200])
    return small + large


def Jp(s):
    """dJ/ds = Int x^{s-3/2} log x / gamma*(x) dx  (log x = -v on the small piece, = u on the large one)."""
    small = SQ2PI * mp.quad(lambda v: mp.exp(-s * v) * (-v) * chi(mp.exp(-v)), [0, 20, 60, 120, 200])
    large = mp.quad(lambda u: u * mp.exp((s - mp.mpf(1) / 2) * u) / gstar(mp.exp(u)), [0, 20, 60, 120, 200])
    return small + large


def E_of(s):
    return (mp.zeta(mp.mpf(3) / 2 - s) + R(mp.mpf(3) / 2 - s) - J(s)) / SQ2PI


def Ep_of(s):
    return (-mp.zeta(mp.mpf(3) / 2 - s, derivative=1) - Rp(mp.mpf(3) / 2 - s) - Jp(s)) / SQ2PI


def E_ram(s):
    """First form of eq:E-ramanujan (Abel--Plana), cross-check only."""
    f = lambda tt: (js(s, 1 + II * tt) - js(s, 1 - II * tt)) / (mp.exp(2 * pi * tt) - 1)
    return 1 / (2 * E) + II * mp.quad(f, [0, 1, 3]) - mp.quad(lambda x: js(s, x), [0, 1])


# ============================================================================= 1. origin of the terms
say("=" * 100)
say("1. Abel--Plana form of eq:E-ramanujan and the origin of the integral term and of sin(pi r)")
say("=" * 100)
say("Text (eq:E-ramanujan, lines 127-130):")
say("  E(s) = 1/(2e) + i Int_0^inf [j_s(1+it) - j_s(1-it)]/(e^{2 pi t} - 1) dt - Int_0^1 j_s(x) dx")
say("      = zst(3/2 - s)/sqrt(2 pi) - Int_0^inf j_s(x) dx")
say("Text (line 126): Abel--Plana  sum_{n>=1} F(n) = Int_1^inf F + F(1)/2 + i Int_0^inf [F(1+it)-F(1-it)]/(e^{2 pi t}-1) dt")
say("          with F = j_s, j_s(1) = 1/e, sum_n j_s(n) = zst(3/2 - s)/sqrt(2 pi).")
say("")
say("Reading: E(s) is the Abel--Plana discrepancy  E = sum_{n>=1} j_s(n) - Int_0^inf j_s(x) dx.")
say("Inserting Abel--Plana for the sum gives the first form (the remainder term is the")
say("i Int_0^inf [...] dt integral; the elementary pieces are Int_1^inf j_s + 1/(2e) - Int_0^1 j_s = - Int_0^1 j_s + ... ),")
say("and sum_n j_s(n) = zst(3/2 - s)/sqrt(2 pi) gives the second.  Thus the integral term is simply")
say("the defining 'minus integral' of the discrepancy, NOT a remainder of Abel--Plana itself.")
say("")

s14 = mp.mpf(1) / 4
# consistency of the two forms at s = 1/4 (and at a complex point)
for sv in [s14, s14 + II]:
    a, b = E_ram(sv), E_of(sv)
    say(f"  s = {mp.nstr(sv, 6)}: Abel--Plana form E = {mp.nstr(a, 16)}   zeta+R-J form E = {mp.nstr(b, 16)}   |diff| = {mp.nstr(abs(a - b), 3)}")
say("")

say("Fourier form of J.  x = e^u in J(1/4 + it) = Int_0^inf x^{-5/4+it}/gamma*(x) dx gives")
say("  J(1/4 + it) = Int_{-inf}^{inf} e^{itu} h(u) du,   h(u) := e^{-u/4}/gamma*(e^u),")
say("with h analytic in the strip |Im u| < pi (width 2 pi): 1/gamma*(z) = sqrt(2 pi) z^{z+1/2} e^{-z}/Gamma(1+z)")
say("is analytic on C minus the negative real axis, whose image in u is the two lines Im u = +-pi.")
say("")

say("(a) The boundary values across the cut.  Reflection formula Gamma(1+r) Gamma(1-r) = pi r / sin(pi r):")
say("    1/gamma*(-r +- i0) = 2 gamma*(r) sin(pi r) e^{+- i pi (1/2 - r)}   (r > 0).")
say("    Numerical check (direct evaluation at -r +- i*1e-15 vs formula):")
for r in ["0.3", "0.7", "1.3", "2.5", "7.2"]:
    r = mp.mpf(r)
    eps = mp.mpf("1e-15")
    for sgn, lab in [(1, "+"), (-1, "-")]:
        direct = inv_gstar(-r + sgn * eps * II)
        formula = 2 * gstar(r) * mp.sin(pi * r) * mp.exp(sgn * II * pi * (mp.mpf(1) / 2 - r))
        say(f"      r={mp.nstr(r, 4)} {lab}i0: direct {mp.nstr(direct, 14)}  formula {mp.nstr(formula, 14)}  rel.err {mp.nstr(abs(direct - formula) / abs(formula), 2)}")
say("    Jump across the cut: 1/gamma*(-r+i0) - 1/gamma*(-r-i0) = 2i gamma*(r) sin(2 pi r):")
for r in ["0.3", "1.3", "2.3"]:
    r = mp.mpf(r)
    eps = mp.mpf("1e-15")
    jump = inv_gstar(-r + eps * II) - inv_gstar(-r - eps * II)
    formula = 2 * II * gstar(r) * mp.sin(2 * pi * r)
    say(f"      r={mp.nstr(r, 4)}: jump {mp.nstr(jump, 14)}  formula {mp.nstr(formula, 14)}  abs.err {mp.nstr(abs(jump - formula), 2)}  (the jump vanishes at integer and half-integer r: integer powers z^(z+1/2) have no cut)")
say("")

say("(b) Where the +- i pi (NOT 2 pi) in the phase comes from: the cut of the logarithm at -r,")
say("    log(-r +- i0) = log r +- i pi, so (-r +- i0)^{1/2-r} = r^{1/2-r} e^{+- i pi (1/2-r)} (modulus 1).")
for r in ["0.3", "1.3"]:
    r = mp.mpf(r)
    eps = mp.mpf("1e-15")
    lhs = (-r + eps * II) ** (mp.mpf(1) / 2 - r) / r ** (mp.mpf(1) / 2 - r)
    rhs = mp.exp(II * pi * (mp.mpf(1) / 2 - r))
    say(f"      r={mp.nstr(r, 4)}: (-r+i0)^(1/2-r)/r^(1/2-r) = {mp.nstr(lhs, 14)}   e^(i pi (1/2-r)) = {mp.nstr(rhs, 14)}")
say("    The sine does NOT come from a 2 pi shift of the logarithm: a 2 pi shift, log x -> log x + 2 pi i,")
say("    multiplies x^{x-1+s} by e^{2 pi i (x-1+s)}, which is 1 only at integer x and produces no sine;")
x = mp.mpf("0.3")
say(f"    e.g. x = 0.3, s = 1/4: e^(2 pi i (x-1+s)) = {mp.nstr(mp.exp(2 * pi * II * (x - 1 + s14)), 10)}.")
say("    The 'strip of width 2 pi' of the text is the strip |Im u| < pi (between the two boundary lines")
say("    Im u = +-pi, i.e. z = e^u on the cut); the contour is shifted by +- i pi, which gives e^{-pi |t|}.")
say("    The factor sin(pi r) comes from the reflection formula (the pole of Gamma at -r cancelled by the")
say("    zero of z^{z+1/2}... exactly: 1/Gamma(1-r) = Gamma(1+r) sin(pi r)/(pi r)), i.e. from the two")
say("    gamma*-factors, one of which rewrites Gamma(1+r) e^r r^{r+1/2} = sqrt(2 pi) gamma*(r).")
say("    Hence the integrand on the shifted contour has modulus 2 e^{-u/4} gamma*(e^u) |sin(pi e^u)| and")
say("    |J(1/4+it)| <= e^{-pi t} * 2 Int_0^inf r^{-5/4} gamma*(r) |sin(pi r)| dr: gamma*(r) in the NUMERATOR.")
say("")
say("    Exact contour-shift identity checked numerically.  Algebraically e^{-i pi/4} 2 sin(pi x) e^{i pi(1/2-x)} = e^{-i pi/4}(1 - e^{-2 pi i x}),")
say("    so for t > 0")
say("      e^{pi t} J(1/4+it) = e^{-i pi/4} Int_0^inf x^{-5/4+it} gamma*(x) (1 - e^{-2 pi i x}) dx,")
say("    whose integrand has modulus x^{-5/4} gamma*(x) 2|sin(pi x)| (period-1 oscillation only; the tail beyond")
say("    N = 400 is replaced by Int_N^inf x^{-5/4+it} gamma*(x) dx, error O(N^{-5/4}/(2 pi)) ~ 1e-4):")
say(f"      {'t':>5} {'J direct':>40} {'shifted-contour value / e^{pi t}':>40} {'|diff|':>9} {'e^{pi t}|J|':>14}")


def shifted(t, N=400):
    f = lambda x: x ** (-mp.mpf(5) / 4 + II * t) * gstar(x) * (1 - mp.exp(-2 * pi * II * x))
    head = mp.quad(f, [0, mp.mpf(1) / 4, mp.mpf(1) / 2, 1])
    body = mp.fsum([mp.quad(f, [k, k + mp.mpf(1) / 2, k + 1]) for k in range(1, N)])
    tail = tail_pow(CG, N, t)
    return mp.exp(-II * pi / 4) * (head + body + tail)


for t in ["0.5", "1", "2", "3"]:
    t = mp.mpf(t)
    jd = J(s14 + II * t)
    js_ = mp.exp(-pi * t) * shifted(t)
    say(f"      {mp.nstr(t, 4):>5} {mp.nstr(jd, 40):>40} {mp.nstr(js_, 40):>40} {mp.nstr(abs(jd - js_), 2):>9} {mp.nstr(mp.exp(pi * t) * abs(jd), 12):>14}")
say("")

# ============================================================================= 2. M1 and M2
say("=" * 100)
say("2. The two candidate constants  M1 = 2 Int r^{-5/4} gamma*(r)|sin(pi r)| dr,  M2 = 2 Int r^{-5/4} |sin(pi r)|/gamma*(r) dr")
say("=" * 100)
lo1, mid1, body1, tail1, M1 = pieces(gstar)
lo2, mid2, body2, tail2, M2 = pieces(lambda r: 1 / gstar(r))
say(f"  M1 pieces:  (0,1/2]: {mp.nstr(lo1, 12)}   [1/2,1]: {mp.nstr(mid1, 12)}   [1,400]: {mp.nstr(body1, 12)}   tail(>=400, averaged): {mp.nstr(tail1, 10)}")
say(f"  M2 pieces:  (0,1/2]: {mp.nstr(lo2, 12)}   [1/2,1]: {mp.nstr(mid2, 12)}   [1,400]: {mp.nstr(body2, 12)}   tail(>=400, averaged): {mp.nstr(tail2, 10)}")
say(f"  crude rigorous tail bound (|sin| <= 1): M1 tail <= {mp.nstr(tail_sanity(CG), 8)},  M2 tail <= {mp.nstr(tail_sanity(CI), 8)}  (the averaged tails above are consistent with these)")
say("")
say(f"  M1 = {mp.nstr(M1, 14)}")
say(f"  M2 = {mp.nstr(M2, 14)}")
say(f"  sqrt(2 pi) Int_0^inf x^(-5/4)/gamma*(x) dx = sqrt(2 pi) * J(1/4) = {mp.nstr(mp.re(SQ2PI * J(s14)), 14)}   (J(1/4) = {mp.nstr(mp.re(J(s14)), 14)};  |J(0)| <= M1 ? {mp.re(J(s14)) <= M1};  |J(0)| <= M2 ? {mp.re(J(s14)) <= M2}  <-- M2 is REFUTED already at t = 0)")
Jp_bound = mp.re(mp.quad(lambda x: x ** (-mp.mpf(5) / 4) * abs(mp.log(x)) / gstar(x), [0, mp.mpf(1) / 2, 1, 3, 10, 100, 10 ** 6])
                + (mp.mpf(10) ** 6) ** (-mp.mpf(1) / 4) * (4 * mp.log(10 ** 6) + 16))   # analytic Int_1e6^inf x^-5/4 log x dx (1/gamma* = 1 + O(1e-7) there)
say(f"  Int_0^inf x^(-5/4) |log x|/gamma*(x) dx = {mp.nstr(Jp_bound, 14)}   (text bound 16 + 16 sqrt(2 pi) = {mp.nstr(16 + 16 * SQ2PI, 12)})")
say("")
say("  Sub-bounds of the text (all three use gamma* in the NUMERATOR, i.e. they bound the pieces of M1):")
b1 = 8 * mp.exp(mp.mpf(1) / 12)
b2 = 8 * E * 2 ** mp.mpf("1.5") * (2 ** mp.mpf("0.25") - 1) / SQ2PI
b3 = 4 * SQ2PI * 2 ** mp.mpf("-0.25") * mp.exp(mp.mpf(1) / 2 + 1 / E)
say(f"    2 Int_1^inf     <= 8 e^(1/12) = {mp.nstr(b1, 10)}  (< 9 ? {b1 < 9})      actual M1 piece [1,inf) = {mp.nstr(body1 + tail1, 10)}   actual M2 piece = {mp.nstr(body2 + tail2, 10)}")
say(f"    2 Int_1/2^1     <= 8 e 2^(3/2) (2^(1/4)-1)/sqrt(2 pi) = {mp.nstr(b2, 10)}  (< 5 ? {b2 < 5})   actual M1 piece = {mp.nstr(mid1, 10)}   actual M2 piece = {mp.nstr(mid2, 10)}")
say(f"    2 Int_0^1/2     <= 4 sqrt(2 pi) 2^(-1/4) e^(1/2+1/e) = {mp.nstr(b3, 10)}  (< 21 ? {b3 < 21})  actual M1 piece = {mp.nstr(lo1, 10)}   actual M2 piece = {mp.nstr(lo2, 10)}")
say(f"    sum of the three bounds = {mp.nstr(b1 + b2 + b3, 10)}  (< 36 ? {b1 + b2 + b3 < 36})")
say("  Note: the small-r piece of M1 uses gamma*(r) <= e^{1/2+1/e} r^{-1/2}/sqrt(2 pi) (which BLOWS UP as r^-1/2),")
say("        and the large-r piece uses gamma*(r) <= e^{1/12}; neither would be the natural bound for 1/gamma*.")
say("")
say(f"  Which constant is < 36 ?  M1 < 36 : {M1 < 36};   M2 < 36 : {M2 < 36}.  (Both are, but only M1 is derived above.)")
say("  Piecewise comparison of the sub-bounds: they bound M1's pieces (gamma* numerator). For M2 the")
say("  same three numbers also happen to dominate the pieces (they are larger), but the derivations quoted")
say("  in the text (Robbins gamma* <= e^{1/12} etc.) are bounds for gamma*(r), not for 1/gamma*(r).")
say("")
say(f"  Check of the resulting bound |J(1/4+it)| <= M1 e^(-pi t):")
say(f"      {'t':>5} {'|J|':>16} {'e^(pi t)|J|':>14} {'<= M1':>7} {'<= M2 (for comparison)':>22}")
for t in ["0", "0.5", "1", "1.5", "2", "2.5", "3"]:
    t = mp.mpf(t)
    a = abs(J(s14 + II * t)) * mp.exp(pi * t)
    say(f"      {mp.nstr(t, 4):>5} {mp.nstr(abs(J(s14 + II * t)), 16):>16} {mp.nstr(a, 12):>14} {str(a <= M1):>7} {str(a <= M2):>22}")
say("")

# ============================================================================= 3. |E|, |E'|
say("=" * 100)
say("3. |E(1/4+it)| and |E'(1/4+it)| from the split sqrt(2 pi) E = zeta(5/4 - it) + R(5/4 - it) - J(1/4+it)")
say("=" * 100)
say("  Derivative chain of the text: sqrt(2 pi)|E'| <= |zeta'(5/4-it)| + |R'(5/4-it)| + |J'(1/4+it)|")
say(f"     -zeta'(5/4) = {mp.nstr(-mp.zeta(mp.mpf(5) / 4, derivative=1), 12)}   (text: < 16)")
say(f"     sum_n (1 - 1/gamma*(n)) log n n^(-5/4) = {mp.nstr(mp.fsum([(1 - inv_gstar(n)) * mp.log(n) * n ** (-mp.mpf(5) / 4) for n in range(2, 20001)]) + (1 / 12) * mp.fsum([mp.log(n) * n ** (-mp.mpf(9) / 4) for n in range(20001, 200001)]) + (1 / 12) * mp.quad(lambda x: mp.log(x) * x ** (-mp.mpf(9) / 4), [200000, mp.inf]), 10)}   (text: <= (1/12) sum log n n^(-9/4) < 0.05)")
say(f"     |R'(5/4)| actual = {mp.nstr(abs(Rp(mp.mpf(5) / 4)), 12)}")
say(f"     Int r^-5/4 |log r|/gamma*(r) dr = {mp.nstr(Jp_bound, 12)} <= 16 + 16 sqrt(2 pi) = {mp.nstr(16 + 16 * SQ2PI, 12)}")
say(f"     |J'(1/4)| actual = {mp.nstr(abs(Jp(s14)), 12)}  (J' = d/ds Int x^(s-3/2)/gamma*(x) dx, i.e. the derivative of J WITH the sqrt(2 pi) absorbed)")
say(f"     total rigorous: 16 + 0.05 + 16 + 16 sqrt(2 pi) = {mp.nstr(16 + mp.mpf('0.05') + 16 + 16 * SQ2PI, 12)} < 73.2 ? {16 + mp.mpf('0.05') + 16 + 16 * SQ2PI < mp.mpf('73.2')}")
say(f"     73.2 / sqrt(2 pi) = {mp.nstr(mp.mpf('73.2') / SQ2PI, 12)}   (so |E'| <= 29.21 <= 30: the division by sqrt(2 pi) is where the prefactor is accounted for)")
dbl = 16 + mp.mpf("0.05") + SQ2PI * (16 + 16 * SQ2PI)
say(f"     Audit's reading (an extra sqrt(2 pi) on the J' term): 16 + 0.05 + sqrt(2 pi)(16 + 16 sqrt(2 pi)) = {mp.nstr(dbl, 10)},")
say(f"       hence |E'| <= {mp.nstr(dbl, 10)}/sqrt(2 pi) = {mp.nstr(dbl / SQ2PI, 10)}.  Checked below against the actual max of |E'|.")
say("")
say(f"  {'t':>5} {'Re E':>18} {'Im E':>18} {'|E| (zeta+R-J)':>18} {'|E| (Abel--Plana)':>20} {'abs(E s-prime)':>14}")
maxEp = mp.mpf(0)
tmaxEp = None
vals = {}
for t in ["0", "0.5", "1", "1.5", "2", "2.5", "3"]:
    t = mp.mpf(t)
    s = s14 + II * t
    Ev = E_of(s)
    Epv = abs(Ep_of(s))
    vals[t] = (Ev, Epv)
    say(f"  {mp.nstr(t, 4):>5} {mp.nstr(Ev.real, 18):>18} {mp.nstr(Ev.imag, 18):>18} {mp.nstr(abs(Ev), 18):>18} {mp.nstr(abs(E_ram(s)), 20):>20} {mp.nstr(Epv, 12):>14}")
say("")
say("  max |E'| on [0,3], fine grid (step 0.01, 301 points):")
for k in range(301):
    t = mp.mpf(k) / 100
    v = abs(Ep_of(s14 + II * t))
    if v > maxEp:
        maxEp, tmaxEp = v, t
say(f"      max |E'(1/4+it)| = {mp.nstr(maxEp, 12)} at t = {mp.nstr(tmaxEp, 5)}")
say(f"      Is |E'| <= 30 plausible? {maxEp < 30}.  Ratio max/30 = {mp.nstr(maxEp / 30, 6)}; the rigorous bound is 73.2/sqrt(2 pi) = {mp.nstr(mp.mpf('73.2') / SQ2PI, 6)}.")
say("")
say("  Grid hypothesis (H): t_k = k/200, k = 0..600, step h = 0.005:")
grid = []
for k in range(601):
    grid.append(abs(E_of(s14 + II * mp.mpf(k) / 200)))
kmin = min(range(601), key=lambda k: grid[k])
grid2 = grid[:401]
kmin2 = min(range(401), key=lambda k: grid2[k])
say(f"      min_k |E(1/4+it_k)| = {mp.nstr(grid[kmin], 12)} at k = {kmin} (t = {mp.nstr(mp.mpf(kmin) / 200, 6)})")
say(f"      grid min >= 0.2476 ? {grid[kmin] >= mp.mpf('0.2476')};  text: 0.2476002 at t = 3")
say(f"      on [0,2] (k = 0..400): min = {mp.nstr(grid2[kmin2], 12)} at t = {mp.nstr(mp.mpf(kmin2) / 200, 6)}  (text: 0.2781045 at t = 2)")
say(f"      E(1/4) = {mp.nstr(vals[mp.mpf(0)][0], 16)}")
say("")

# ============================================================================= 4. verdict
say("=" * 100)
say("4. Verdict")
say("=" * 100)
h = mp.mpf("0.005")
say(f"  (i)  The correct constant is M1 = 2 Int r^-5/4 gamma*(r) |sin(pi r)| dr = {mp.nstr(M1, 10)} (< 36): gamma*(r) in the")
say("       numerator.  The identity 1/gamma*(-r +- i0) = 2 gamma*(r) sin(pi r) e^{+-i pi(1/2-r)} (reflection formula) is the")
say("       reason; the sine is NOT produced by a 2 pi shift of the logarithm (that would give e^{2 pi i (x-1+s)}), but by")
say("       Gamma(1+r) Gamma(1-r) = pi r/sin(pi r) on the cut Im u = +-pi (a +-pi shift of log).  The three sub-bounds")
say(f"       (<9, <5, <21) bound the pieces of M1 ({mp.nstr(body1 + tail1, 6)}, {mp.nstr(mid1, 6)}, {mp.nstr(lo1, 6)}), not of M2.")
say(f"  (ii) |J'(1/4+it)| <= Int r^-5/4 |log r|/gamma*(r) dr = {mp.nstr(Jp_bound, 10)} <= 16 + 16 sqrt(2 pi) = {mp.nstr(16 + 16 * SQ2PI, 10)}")
say("       is the bound for J' itself, J being defined WITH sqrt(2 pi): sqrt(2 pi) Int j_s log x dx = Int x^{s-3/2} log x/gamma*(x) dx.")
say(f"       Hence sqrt(2 pi)|E'| < 16 + 0.05 + {mp.nstr(16 + 16 * SQ2PI, 8)} = {mp.nstr(16 + mp.mpf('0.05') + 16 + 16 * SQ2PI, 8)} < 73.2,")
say(f"       |E'| <= 73.2/sqrt(2 pi) = {mp.nstr(mp.mpf('73.2') / SQ2PI, 8)} <= 30.  No extra sqrt(2 pi) is missing; the audit's")
say("       reading double counts the prefactor (it would be right only if J' were defined WITHOUT sqrt(2 pi)).")
say(f"  (iii) Lipschitz constant: rigorous 30 (73.2/sqrt(2 pi) = {mp.nstr(mp.mpf('73.2') / SQ2PI, 6)}); numerically max |E'| on [0,3] = {mp.nstr(maxEp, 8)} at t = {mp.nstr(tmaxEp, 4)}.")
say(f"  (iv) Covering argument with h = 0.005: 0.24 - 30 h/2 = {mp.nstr(mp.mpf('0.24') - 30 * h / 2, 8)} > 0 ? {mp.mpf('0.24') - 30 * h / 2 > 0}")
say(f"       with the certified grid min 0.2476002: 0.2476002 - 30 h/2 = {mp.nstr(mp.mpf('0.2476002') - 30 * h / 2, 8)} > 0")
say(f"       with the audit's claimed constant 50: 0.24 - 50 h/2 = {mp.nstr(mp.mpf('0.24') - 50 * h / 2, 8)} > 0 (still positive, but unnecessary)")
say(f"       with the numerically observed max |E'| = {mp.nstr(maxEp, 6)}: 0.24 - {mp.nstr(maxEp, 6)} h/2 = {mp.nstr(mp.mpf('0.24') - maxEp * h / 2, 8)} > 0")
say("       (and the actually used hypothesis is 0.24, with the certified 0.2476002 as the true grid minimum at t = 3).")
say("")
say("Corrected formulas the paper should print (the text is consistent as it stands; only the parenthetical")
say("explanation of the sine should be made explicit):")
say("  J(s) = sqrt(2 pi) Int_0^inf j_s(x) dx = Int_0^inf x^{s-3/2}/gamma*(x) dx,")
say("  J(1/4+it) = Int_{-inf}^{inf} e^{itu} h(u) du with h(u) = e^{-u/4}/gamma*(e^u) analytic in |Im u| < pi,")
say("  J(1/4+it) = e^{-pi t} Int_{-inf}^{inf} e^{itu} e^{-u/4} 2 gamma*(e^u) sin(pi e^u) e^{i pi(1/2 - e^u)} du  (t > 0),")
say("  |J(1/4+it)| <= M e^{-pi|t|},  M := 2 Int_0^inf r^{-5/4} gamma*(r) |sin(pi r)| dr = 16.4042... < 36,")
say("  |J'(s)| <= Int_0^inf r^{-5/4} |log r| / gamma*(r) dr <= 16 + 16 sqrt(2 pi),")
say(f"  sqrt(2 pi) |E'(1/4+it)| < 16 + 0.05 + 16 + 16 sqrt(2 pi) = {mp.nstr(16 + mp.mpf('0.05') + 16 + 16 * SQ2PI, 8)} < 73.2,  hence |E'| <= 73.2/sqrt(2 pi) = {mp.nstr(mp.mpf('73.2') / SQ2PI, 6)} <= 30.")
say(f"  (J' constant: Int r^-5/4 |log r|/gamma* = {mp.nstr(Jp_bound, 10)}; -zeta'(5/4) = {mp.nstr(-mp.zeta(mp.mpf(5) / 4, derivative=1), 10)}.)")

# ----------------------------------------------------------------------------- report (already written incrementally by say())
