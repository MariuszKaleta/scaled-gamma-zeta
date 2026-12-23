"""
Exact computation of the Fuss--Catalan d-analogue polynomials P_m(d)
=====================================================================

Definitions (app_tables.tex, Remark rem:denPm-status; supplementary/padic/ch4_padic.tex,
Prop. prop:FC-core, Prop. prop:palindromic):

    t_d(w)   = sum_{k>=2} (1 - d^{1-k}) w^k / k  = d*log(1-w/d) - log(1-w)
    E^(d)(m) = (-1)^{m+1} (m-1)! [w^{-1}] t_d(w)^{-m}
             = (-1)^{m+1} (m-1)! [w^{2m-1}] A_d(w)^{-m},
               A_d(w) := sum_{k>=0} (1 - d^{-1-k})/(k+2) w^k          (t_d = w^2 A_d)
    E(m)     = E^(oo)(m) = (-1)^{m+1}(m-1)! [w^{2m-1}] A(w)^{-m} 2^m,   A(w) = sum 2/(k+2) w^k
    D_m      = den E(m)
    P_m(d)   defined by   E^(d)(m) = (d+1) P_m(d) / (D_m d^{m-1} (d-1)^m).

Companion-note identities used (all re-derived/checked here):
    with b := 1/d,   A_d(w) = (1-b) B_b(w),   B_b(w) = sum_{j>=0} (1+b+...+b^j)/(j+2) w^j
    J_m(b) := [w^{2m-1}] B_b(w)^{-m}   in Q[b],  deg_b J_m = 2m-1,  J_m(b) = b^{2m-1} J_m(1/b)
    E^(d)(m) = (-1)^{m+1} (m-1)! (1-b)^{-m} J_m(b),   E(m) = (-1)^{m+1} (m-1)! J_m(0)
    P_m(d)   = (-1)^{m+1} (m-1)! D_m J_m(d) / (1+d)     (polynomial identity; J_m(d) = J_m at b=d)

All arithmetic is exact (fractions.Fraction).  A truncated power series in w is a list whose
n-th entry is a polynomial in b (list of Fractions, index = degree in b).  Since the coefficient
of w^j in B_b has b-degree j and both degrees add under products, the coefficient of w^n in any
power of B_b^{-1} has b-degree <= n; so truncating b-degree at N = 2m-1 is exact for [w^N].

Checks performed:
  (C1) E(m) for m=2..6 against Table tab:coeffs / tab:odd of app_tables.tex.
  (C2) J_m(1/b) = b^{-(2m-1)} J_m(b) (palindromic), J_m(-1) = 0, (1+d) | J_m(d) exactly.
  (C3) P_m palindromic of degree 2m-2, constant = leading coefficient = num_m = (-1)^{m+1}... E(m).
  (C4) Independent evaluation of E^(d)(m) directly from the definition in d (no b-variable) for a
       list of integer d, compared with (d+1)P_m(d)/(D_m d^{m-1}(d-1)^m).
  (C5) Catalan collapse E^(2)(m) = (-1)^m 4.
Outputs den P_m (lcm of coefficient denominators), its factorisation, and tests of the
companion-note claims: den P_m | lcm(2..2m+1); channel A: every odd prime p <= 2m+1 with p ∤ D_m
has v_p(den P_m) = 1.

Usage:  python denPm_exact.py [M] [m1,m2,...]      (default M = 30; an explicit list of m overrides 2..M)
"""
import sys
from fractions import Fraction
from math import factorial, gcd

# ---------------------------------------------------------------- polynomial helpers (in b)
def _lcm(a, b):
    return a // gcd(a, b) * b


def pmul(x, y, Bmax):
    """product of two polynomials in b (lists of Fractions), truncated to degree Bmax."""
    out = [Fraction(0)] * (min(len(x) + len(y) - 1, Bmax + 1))
    for i, a in enumerate(x):
        if i > Bmax:
            break
        if a == 0:
            continue
        for j, c in enumerate(y):
            if i + j > Bmax:
                break
            if c:
                out[i + j] += a * c
    return out


def smul(A, B, N, Bmax):
    """product of two truncated series in w (lists of b-polynomials), truncated at w-degree N, b-degree Bmax."""
    out = []
    for n in range(N + 1):
        acc = [Fraction(0)] * (Bmax + 1)
        for i in range(0, n + 1):
            if i >= len(A):
                break
            a = A[i]
            if not any(a):
                continue
            j = n - i
            if j >= len(B):
                continue
            b = B[j]
            for p, av in enumerate(a):
                if av == 0:
                    continue
                for q, bv in enumerate(b):
                    if bv:
                        acc[p + q] += av * bv
        out.append(acc)
    return out


def sinv(bcoef, N, Bmax):
    """inverse of the series with coefficient list bcoef (bcoef[0] = constant polynomial, a unit)."""
    b0 = bcoef[0]
    assert len(b0) == 1
    inv0 = Fraction(1) / b0[0]
    c = [[inv0]]
    for n in range(1, N + 1):
        acc = [Fraction(0)] * (Bmax + 1)
        for k in range(1, n + 1):
            prod = pmul(bcoef[k], c[n - k], Bmax)
            for i, v in enumerate(prod):
                acc[i] += v
        c.append([-inv0 * v for v in acc])
    return c


def spow(S, e, N, Bmax):
    """e-th power (e >= 1) of a truncated series by binary exponentiation."""
    result = None
    base = S
    while e:
        if e & 1:
            result = base if result is None else smul(result, base, N, Bmax)
        e >>= 1
        if e:
            base = smul(base, base, N, Bmax)
    return result


def b_series(N, Bmax):
    """coefficients of B_b(w) = sum_j (1+b+...+b^j)/(j+2) w^j, j = 0..N."""
    return [[Fraction(1, j + 2)] * (min(j, Bmax) + 1) for j in range(N + 1)]


def J_poly(m):
    """J_m(b) = [w^{2m-1}] B_b(w)^{-m} as a list of Fractions (index = degree in b)."""
    N = 2 * m - 1
    B = b_series(N, N)
    inv = sinv(B, N, N)
    C = spow(inv, m, N, N)
    J = C[N]
    while len(J) > 1 and J[-1] == 0:
        J.pop()
    return J


def poly_eval(P, x):
    """Horner evaluation of a coefficient list (index = degree) at rational x."""
    acc = Fraction(0)
    for c in reversed(P):
        acc = acc * x + c
    return acc


def divide_by_1_plus_d(P):
    """exact division of the polynomial P (index = degree) by (1+d); raises if not exact."""
    n = len(P)
    Q = [Fraction(0)] * (n - 1)
    # write P = (1+d) Q and compare ascending coefficients:
    # P[0] = Q[0]; P[k] = Q[k] + Q[k-1] (1 <= k <= n-2); P[n-1] = Q[n-2] (the remainder test)
    Q[0] = P[0]
    for k in range(1, n - 1):
        Q[k] = P[k] - Q[k - 1]
    rem = P[n - 1] - Q[n - 2]
    if rem != 0:
        raise ValueError("P not divisible by (1+d): remainder %s" % rem)
    return Q


def den_poly(P):
    d_ = 1
    for c in P:
        d_ = _lcm(d_, c.denominator)
    return d_


def is_palindromic(P):
    return all(P[i] == P[len(P) - 1 - i] for i in range(len(P)))


def factorint(n):
    f = {}
    n2 = n
    p = 2
    while p * p <= n2:
        while n2 % p == 0:
            f[p] = f.get(p, 0) + 1
            n2 //= p
        p += 1 if p == 2 else 2
    if n2 > 1:
        f[n2] = f.get(n2, 0) + 1
    return f


def fmt_factor(f):
    if not f:
        return "1"
    return " * ".join("%d^%d" % (p, e) if e > 1 else "%d" % p for p, e in sorted(f.items()))


# ---------------------------------------------------------------- direct evaluation in d (check C4)
def direct_Ed(m, d):
    """E^(d)(m) from the definition, with rational coefficients in d only (no b-variable)."""
    N = 2 * m - 1
    coef = []
    for k in range(0, N + 1):
        # 1 - d^{-1-k}
        term = 1 - Fraction(d) ** (-1 - k)
        coef.append([term / (k + 2)])
    inv = sinv(coef, N, 0)
    C = spow(inv, m, N, 0)
    return (-1) ** (m + 1) * factorial(m - 1) * C[N][0]


# ---------------------------------------------------------------- main
def main(M, mlist=None):
    mrange = mlist if mlist else list(range(2, M + 1))
    print("m | deg P_m | den P_m | factorisation | palindromic | den|lcm(2..2m+1) | D_m factorisation")
    results = {}
    all_ok = True
    for m in mrange:
        J = J_poly(m)
        N = 2 * m - 1
        # (C2) palindromic in b of degree exactly 2m-1, J_m(-1) = 0
        assert len(J) == N + 1 and J[-1] != 0, (m, len(J))
        assert is_palindromic(J), ("J_m not palindromic", m)
        assert poly_eval(J, Fraction(-1)) == 0, ("J_m(-1) != 0", m)
        # E(m), D_m, num_m
        Em = Fraction((-1) ** (m + 1) * factorial(m - 1)) * J[0]
        Dm = Em.denominator
        numm = Em.numerator
        # (C1) check against the tables of app_tables.tex
        table = {2: Fraction(-8, 135), 3: Fraction(-16, 2835), 4: Fraction(32, 8505),
                 5: Fraction(17984, 12629925), 6: Fraction(-668288, 492567075)}
        if m in table:
            assert Em == table[m], (m, Em, table[m])
        # P_m = (-1)^{m+1} (m-1)! D_m J_m(d) / (1+d)
        scaled = [Fraction((-1) ** (m + 1) * factorial(m - 1) * Dm) * c for c in J]
        P = divide_by_1_plus_d(scaled)
        assert len(P) == 2 * m - 2 + 1
        assert P[0] == numm and P[-1] == numm, (m, P[0], P[-1], numm)
        assert is_palindromic(P), ("P_m not palindromic", m)
        denP = den_poly(P)
        L = 1
        for k in range(2, 2 * m + 2):
            L = _lcm(L, k)
        divides = (L % denP == 0)
        # channel A: odd primes p <= 2m+1 with p ∤ D_m must have v_p(den P_m) = 1
        chanA_ok = True
        for p in range(3, 2 * m + 2, 2):
            if is_prime(p) and Dm % p != 0:
                if denP % p != 0 or denP % (p * p) == 0:
                    chanA_ok = False
        # (C4) direct evaluation at integer d
        dlist = [2, 3, 4, 5, 7, 11, 50, 1000]
        ok_direct = True
        for d in dlist:
            Ed = direct_Ed(m, d)
            rhs = Fraction(d + 1) * poly_eval(P, d) / (Dm * Fraction(d) ** (m - 1) * (d - 1) ** m)
            if Ed != rhs:
                ok_direct = False
            if d == 2 and Ed != (-1) ** m * 4:
                ok_direct = False
        all_ok &= ok_direct and divides and chanA_ok
        results[m] = dict(P=P, denP=denP, Dm=Dm, Em=Em, J=J)
        print("%2d | %2d | %s | %s | %s | %s | %s" % (
            m, len(P) - 1, denP, fmt_factor(factorint(denP)), is_palindromic(P),
            divides, fmt_factor(factorint(Dm)) if denP != 1 else ("(D_m factored only when den P_m>1)")))
        if not ok_direct:
            print("   !! direct evaluation check FAILED for m=%d" % m)
        if not chanA_ok:
            print("   !! channel-A check FAILED for m=%d" % m)
    print("\nall checks passed:", all_ok)
    # coefficient lists for m <= 6
    print("\nCoefficient lists P_m(d) = sum_k c_k d^k, ascending, for m <= 6:")
    for m in sorted(results):
        if m > 6:
            break
        P = results[m]["P"]
        print("m=%d: %s" % (m, [str(c) for c in P]))
    # summary
    first_fail = [m for m in results if results[m]["denP"] != 1]
    print("\nfirst m with den P_m != 1:", first_fail[:10])
    print("den P_m = 1 for all 2 <= m <= %d: %s" % (M, not first_fail))
    print("max den P_m over range:", max(results[m]["denP"] for m in results))
    # channel B: primes dividing den P_m that also divide D_m
    print("\nPrimes in den P_m, with v_p(D_m) for comparison (channel A: v_p(D_m)=0; channel B: v_p(D_m)>0):")
    for m in results:
        denP = results[m]["denP"]
        if denP != 1:
            f = factorint(denP)
            desc = []
            for p, e in sorted(f.items()):
                vD = 0
                x = results[m]["Dm"]
                while x % p == 0:
                    x //= p
                    vD += 1
                desc.append("p=%d: v_p(denP)=%d, v_p(D_m)=%d" % (p, e, vD))
            print("m=%d: den P_m=%s; %s" % (m, denP, "; ".join(desc)))
            Pm = results[m]["P"]
            bad = [(k, Pm[k].denominator) for k in range(len(Pm)) if Pm[k].denominator != 1]
            print("   non-integral coefficients (index k, denominator): %s" % bad)
            print("   den J_m = %s" % den_poly(results[m]["J"]))
    print("\nall m with non-integral P_m:", [m for m in results if results[m]["denP"] != 1])
    return results


def is_prime(n):
    if n < 2:
        return False
    i = 2
    while i * i <= n:
        if n % i == 0:
            return False
        i += 1
    return True


if __name__ == "__main__":
    M = int(sys.argv[1]) if len(sys.argv) > 1 else 30
    mlist = [int(x) for x in sys.argv[2].split(",")] if len(sys.argv) > 2 else None
    main(M, mlist)
