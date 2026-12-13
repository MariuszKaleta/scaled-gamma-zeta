# ch_p_adic_ext_2026-12-14.py
# ============================================================
# Problem 4.5 extension: p-adic irregularity census beyond p=5.
# Pure exact arithmetic (Fraction / int) only.  No floats, no
# mpmath beyond cross-checks, no nsimplify/identify, no PSLQ,
# no RH claims (zeta-free arithmetic).
#
# Questions:
#  Q1  singleton max-G cohort for p in {7,11,13,17,19}, m<=120?
#  Q2  closed-form fit for G_7 (t-floor law) vs absence; same
#      probe for p=11,13 (small fit scans).
#  Q3  cohort diagnosis at first drops p=23,29,31 (m*=27,19,22):
#      cohort size, parity balance, delta=1; resolve the
#      41/116/6 discrepancy of NOTE_p5_noaccel L31-33.
#  Q4  carries inequality C_g - C_c <= k-1 to m=300,
#      p in {5,7,11,13}.
#  Q5  channel-B onset table (m<=400; 2m-1<=p-3 numerator
#      events; beyond that den drops via trial division).
#
# Reused machinery (ch_p5_noaccel_2026-12-13.py): vp, vp_frac,
# vp_fact (Legendre), sp (digit sum), Nemes C[n] recurrence,
# series cross-check C[2m-1] = -[u^{2m-1}] A(u)^{-m},
# A(u) = sum 2/(n+2) u^n; greedy filler b = p-2; patch back-
# tracking over candidates n with xn = n - b*vp(n+2,p),
# 1 <= xn <= E_tot; term valuation
#   v_p(term) = -v_p((m-1)!) - G(M),
#   G(M) = R - P, R = sum_a m_a v_p(n_a+2),
#   P = v_p((m+r-1)!) - sum_a v_p(m_a!).
# Greedy for general p: N = 2m-1 = q*b + s, b = p-2;
#   greedy parts {b x q} plus {n = s+1 if s>0};
#   R_g = q*v_p(b+2) + v_p(s+3) = q + v_p(s+3)   (b+2 = p).
# ============================================================

from fractions import Fraction
from math import factorial
import sys, json, os

OUT = {}
CKPT = "numerics/_p_adic_ext_ckpt.json"


def save():
    with open(CKPT, "w") as f:
        json.dump(OUT, f)


def load():
    global OUT
    if os.path.exists(CKPT):
        with open(CKPT) as f:
            OUT = json.load(f)
    else:
        OUT = {}


# ---------- valuation utilities (exact) ----------

def vp(n, p):
    """v_p(n) for integer n (0 for n=0)."""
    n = abs(int(n))
    if n == 0:
        return 0
    v = 0
    while n % p == 0:
        n //= p
        v += 1
    return v


def vp_frac(fr, p):
    """v_p of a Fraction (numerator minus denominator valuation)."""
    fr = Fraction(fr)
    return vp(fr.numerator, p) - vp(fr.denominator, p)


def vp_fact(n, p):
    """Legendre: v_p(n!)."""
    n = int(n)
    if n < 0:
        return 0
    v = 0
    while n:
        n //= p
        v += n
    return v


def sp(n, p):
    """Digit sum of n in base p (Legendre form)."""
    s = 0
    n = int(n)
    while n:
        s += n % p
        n //= p
    return s


# ---------- Nemes recurrence for C[n] (exact Fractions) ----------

NMAX = 261  # C[n] needed up to n = 2*300-1 for Q4/Q5 tails


def build_C(nmax=NMAX):
    C = [Fraction(1)]
    for n in range(1, nmax + 1):
        acc = C[n - 1] / n
        for k in range(1, n):
            acc -= C[k] * C[n - k] / (k + 1)
        C.append(Fraction(n + 1, n + 2) * acc)
    return C


C = None  # built lazily


def get_C():
    global C
    if C is None:
        C = build_C()
    return C


# ---------- series cross-check of the bridge ----------

def series_mul(A, B, N):
    o = {}
    for i in A:
        if i > N:
            continue
        ai = A[i]
        for j in B:
            k = i + j
            if k > N:
                continue
            o[k] = o.get(k, Fraction(0)) + ai * B[j]
    return o


def series_inv(A, N):
    inv = {0: Fraction(1) / A[0]}
    for n in range(1, N + 1):
        s = Fraction(0)
        for k in range(1, n + 1):
            s += A.get(k, 0) * inv[n - k]
        inv[n] = -s / A[0]
    return inv


def A_coeffs(N):
    """A(u) = sum_{n>=0} 2/(n+2) u^n."""
    return {n: Fraction(2, n + 2) for n in range(N + 1)}


# ---------- greedy filler for general p ----------

def greedy_parts(m, p):
    """Greedy patch decomposition of N = 2m-1 with filler b = p-2.
    Returns (mults, R_g) where mults maps n -> multiplicity."""
    b = p - 2
    N = 2 * m - 1
    q = N // b
    s = N % b
    mults = {}
    if q > 0:
        mults[b] = q
    if s > 0:
        # residual part has degree s (matches p5 reference greedy_G5)
        mults[s] = mults.get(s, 0) + 1
    R_g = q * vp(b + 2, p) + vp(s + 2, p)
    return mults, R_g, q, s


def G_of_mults(m, mults, p):
    """G(M) = R - P (exact)."""
    R = 0
    r = 0
    for n, mult in mults.items():
        R += mult * vp(n + 2, p)
        r += mult
    P = vp_fact(m + r - 1, p)
    for n, mult in mults.items():
        P -= vp_fact(mult, p)
    return R - P


def term_exact(m, mults):
    """Exact Fraction multiset coefficient (closed form).
    term(M) = (-1)^r * C(m+r-1, r) * prod_a (2/(n_a+2))^{m_a} * r!/prod m_a!.
    Valid for sum_a n_a m_a = N = 2m-1 (zero contribution otherwise
    handled by caller)."""
    r = 0
    num = 1
    den = 1
    for n, mult in mults.items():
        num *= 2 ** mult
        den *= (n + 2) ** mult
        den *= factorial(mult)
        r += mult
    val = Fraction(binom(m + r - 1, r) * factorial(r) * num, den)
    if r % 2 == 1:
        val = -val
    return val


def term_valuation(m, mults, p):
    """v_p of term(M) = C(M) - R(M)  (odd p; 2^{sum m_a} is a p-unit).
    Also equals -v_p((m-1)!) - G(M)."""
    r = 0
    R = 0
    for n, mult in mults.items():
        R += mult * vp(n + 2, p)
        r += mult
    Cc = (sp(m - 1, p) + sum(sp(mult, p) for mult in mults.values())
          - sp(m + r - 1, p)) // (p - 1)
    return Cc - R


def binom(a, b):
    if b < 0 or b > a:
        return 0
    r = 1
    for i in range(b):
        r = r * (a - i) // (i + 1)
    return r


# ---------- patch enumeration (backtracking, k <= C_g pruning) ----------

def gen_patches(m, E_tot, max_N, p, G_bound=None):
    """All non-filler multisets (dicts n -> mult) with
        sum xn*mult = E_tot   (xn = n - b*vp(n+2,p), b = p-2),
        n != b,  n <= max_N,  sum n*mult <= max_N.
    The filler b is added by the caller.  Each multiset yielded
    exactly once (fixed part order).  Optional G(M) <= G_bound
    pruning needs the completed multiset, so pruning is done by
    the caller via C-carry bounds instead (see layer enumeration)."""
    b = p - 2
    cands = []
    for n in range(1, max_N + 1):
        if n == b:
            continue
        xn = n - b * vp(n + 2, p)
        if 1 <= xn <= E_tot:
            cands.append((n, xn))
    results = []

    def backtrack(idx, rem_x, rem_n, cur):
        if rem_x == 0:
            results.append(dict(cur))
            return
        if idx == len(cands):
            return
        n, xn = cands[idx]
        max_cnt = min(rem_x // xn, rem_n // n)
        for cnt in range(max_cnt + 1):
            if cnt > 0:
                cur[n] = cnt
            backtrack(idx + 1, rem_x - cnt * xn, rem_n - cnt * n, cur)
            if cnt > 0:
                del cur[n]

    backtrack(0, E_tot, max_N, {})
    return results


def complete_with_filler(N, patch, p):
    """Add filler b = p-2 to cover N - sum(patch degrees).
    Returns (mults, filler_count) or None if impossible."""
    b = p - 2
    rem = N - sum(n * cnt for n, cnt in patch.items())
    if rem < 0 or rem % b != 0:
        return None
    mults = dict(patch)
    f = rem // b
    if f > 0:
        mults[b] = f
    return mults, f


def C_of_mults(m, mults, p):
    """Carries count C(M) = (s_p(m-1) + sum s_p(m_a) - s_p(m+r-1))/(p-1)."""
    r = sum(mults.values())
    num = sp(m - 1, p) + sum(sp(cnt, p) for cnt in mults.values()) - sp(m + r - 1, p)
    assert num % (p - 1) == 0, (m, mults, p, num)
    return num // (p - 1)


# =========================== Q1: cohort census ===========================

def greedy_parts(m, p):
    """Greedy decomposition of N = 2m-1 into parts n with valuation -v_p(n+2)."""
    b = p - 2
    N = 2 * m - 1
    q, s = divmod(N, b)
    mults = {}
    if q > 0:
        mults[b] = q
    if s > 0:
        mults[s] = mults.get(s, 0) + 1
    return mults, q, s, N


def R_of_mults(mults, p):
    b = p - 2
    R = 0
    for n, cnt in mults.items():
        R += cnt * vp(n + 2, p)
    return R


def G_of_mults(m, mults, p):
    """G(M) = R - P, P = vp_fact(m+r-1) - sum vp_fact(cnt)  (reference form)."""
    R = 0
    r = 0
    for n, mult in mults.items():
        R += mult * vp(n + 2, p)
        r += mult
    P = vp_fact(m + r - 1, p)
    for n, mult in mults.items():
        P -= vp_fact(mult, p)
    return R - P


def cohort_scan(m, p, max_N=None):
    """Enumerate all decompositions M (via xn-budget + filler) and return
    (G_g, cohort_mults with G == G_max, beaters). Greedy always included
    as a candidate (patch {s:1} at k=0, or all-filler if s=0)."""
    b = p - 2
    N = 2 * m - 1
    q, s = divmod(N, b)
    gmults, _, _, _ = greedy_parts(m, p)
    Cg = C_of_mults(m, gmults, p)
    Gg = G_of_mults(m, gmults, p)
    if max_N is None:
        max_N = N
    results = {}
    for k in range(Cg + 1):
        E_tot = b * k + s
        if E_tot > N:
            continue
        for patch in gen_patches(m, E_tot, max_N, p):
            comp = complete_with_filler(N, patch, p)
            if comp is None:
                continue
            mults, f = comp
            G = G_of_mults(m, mults, p)
            key = tuple(sorted(mults.items()))
            if key not in results or G > results[key][0]:
                results[key] = (G, mults)
    # greedy may be missing from patches only if s>0 and xn(s)<=0 -- impossible
    # for s in 0..p-3 (since s+2 in 2..p-1, not divisible by p).  Add it anyway.
    gkey = tuple(sorted(gmults.items()))
    if gkey not in results:
        results[gkey] = (Gg, gmults)
    G_max = max(v[0] for v in results.values())
    cohort = [v[1] for v in results.values() if v[0] == G_max]
    beaters = [v[1] for v in results.values() if v[0] > Gg]
    return Gg, G_max, cohort, beaters


def q1_cohort_census(ps=(7, 11, 13, 17, 19), mmax=120):
    out = {}
    for p in ps:
        multi = []   # m with |cohort| > 1 (G_max not attained uniquely)
        gnot = []    # m where greedy does NOT attain G_max
        for m in range(2, mmax + 1):
            Gg, Gm, cohort, beaters = cohort_scan(m, p)
            if len(cohort) > 1:
                multi.append((m, len(cohort), [tuple(sorted(c.items())) for c in cohort]))
            gm, _, _, _ = greedy_parts(m, p)
            if Gg < Gm:
                gnot.append((m, Gg, Gm))
        out[p] = (multi, gnot)
        print("p=%d: multi-cohort %d/%d, greedy-not-max %d/%d"
              % (p, len(multi), mmax - 1, len(gnot), mmax - 1))
        for m, cs, comps in multi[:6]:
            print("  multi m=%d |cohort|=%d comps=%s" % (m, cs, comps))
        if len(multi) > 6:
            print("  ... (%d more multi)" % (len(multi) - 6))
        for m, g, gx in gnot[:6]:
            print("  gnot  m=%d G_g=%d G_max=%d" % (m, g, gx))
        if len(gnot) > 6:
            print("  ... (%d more gnot)" % (len(gnot) - 6))
    return out


def set_NMAX(n):
    global C
    if n > 260:
        C = build_C(n)


def G_closed(m, p):
    """Closed form: G = q - P_g, q=floor(N/b), s=N mod b, r=q+[s>0],
    P_g = vp((m+r-1)!) - vp(q!) - vp(s!)*[s>0].  (R_g = q for p>=7
    since v_p(s+2)=0; for p=5 the filler v_5(5)=1 enters via R only
    in the uniform form R = q*v_p(p) + v_p(s+2).)"""
    b = p - 2
    N = 2 * m - 1
    q, s = divmod(N, b)
    r = q + (1 if s > 0 else 0)
    P = vp_fact(m + r - 1, p) - vp_fact(q, p)
    if s > 0:
        P -= vp_fact(s, p)
    R = q * vp(b + 2, p) + (vp(s + 2, p) if s > 0 else 0)
    return R - P


def q2_vdenE(ps=(7, 11, 13, 17, 19), mmax=300, tfit=(2, 3, 4, 5)):
    set_NMAX(2 * mmax + 1)
    C = get_C()
    print("=== Q2: v_p(den E(m)) vs closed form G = q - P_g, m=2..%d ===" % mmax)
    for p in ps:
        mism = []
        numhits = 0
        for m in range(2, mmax + 1):
            c = C[2 * m - 1]
            vC = vp_frac(c, p)
            if vp(c.numerator, p) > 0:
                numhits += 1
            mults, Rg, q, s = greedy_parts(m, p)
            Gg = G_of_mults(m, mults, p)
            if vC != -vp_fact(m - 1, p) - Gg:
                mism.append(m)
            # cross-check the independent closed form
            Gc = G_closed(m, p)
            assert Gc == Gg, (p, m, Gc, Gg)
        print("p=%2d: v_p(denE)==G_g for %d/%d m; numerator events: %d %s"
              % (p, (mmax - 1) - len(mism), mmax - 1, numhits,
                 ("first mism " + str(mism[:5])) if mism else ""))
    # single-t fit scan for p=7: t + v_7((2t-1)!) - v_7((t-1)!), t=floor((m+1)/a)
    C = get_C()
    for p in ps:
        best = None
        for a in tfit:
            ok = 0
            for m in range(2, min(mmax, 60) + 1):
                t = (m + 1) // a
                Gt = t + vp_fact(2 * t - 1, p) - vp_fact(t - 1, p)
                mults, Rg, q, s = greedy_parts(m, p)
                Gg = G_of_mults(m, mults, p)
                if Gt == Gg:
                    ok += 1
            if best is None or ok > best[1]:
                best = (a, ok)
        print("p=%2d: best single-t fit a=%d, %d/59 match (p=5 reference form)" % (p, best[0], best[1]))


def q3_drops(ps=(23, 29, 31), mmax=60):
    """First drop per p: v_p(den E(m)) < G_max. Then at m*: cohort size,
    greedy in cohort?, delta, sign split of cohort terms, cohort-sum lift."""
    set_NMAX(2 * mmax + 1)
    C = get_C()
    print("=== Q3: first drops p=23,29,31 (m=2..%d) ===" % mmax)
    for p in ps:
        drop = None
        for m in range(2, mmax + 1):
            c = C[2 * m - 1]
            vdenE = -vp_frac(c, p) - vp_fact(m - 1, p)  # v_p(den E)
            Gg, Gmax, cohort, beaters = cohort_scan(m, p)
            if vdenE < Gmax:
                drop = (m, Gmax, vdenE, cohort)
                break
        if drop is None:
            print("p=%d: no drop up to m=%d" % (p, mmax))
            continue
        m, Gmax, vdenE, cohort = drop
        delta = Gmax - vdenE
        mults_g, _, _, _ = greedy_parts(m, p)
        in_g = any(g == mults_g for g in cohort)
        # sign split and cohort-sum lift
        vterm0 = -vp_fact(m - 1, p) - Gmax
        pos = neg = 0
        bad = 0
        ssum = Fraction(0)
        for g in cohort:
            tv = term_valuation(m, g, p)
            if tv != vterm0:
                bad += 1
            ssum += term_exact(m, g)
            if sum(g.values()) % 2 == 0:
                pos += 1
            else:
                neg += 1
        vsum = vp_frac(ssum, p)
        lifted = vsum - vterm0
        print("p=%d: drop at m=%d  G_max=%d  v_p(denE)=%d  delta=%d" % (p, m, Gmax, vdenE, delta))
        print("   cohort |%d|  greedy in cohort: %s  (beaters %d)  sign +/-%d/%d"
              % (len(cohort), in_g, len(beaters), pos, neg))
        print("   all cohort terms at v_p = -v_p((m-1)!)-G_max: %s  cohort-sum lift = %d (delta=%d)"
              % (bad == 0, lifted, delta))
        comps = [tuple(sorted(g.items())) for g in cohort]
        print("   cohort comps (first 8): %s" % (comps[:8],))
        # neighbor check: does the drop persist / recover?
        nxt = []
        for mm in range(m + 1, min(m + 8, mmax + 1)):
            c2 = C[2 * mm - 1]
            v2 = -vp_frac(c2, p) - vp_fact(mm - 1, p)
            _, G2, _, _ = cohort_scan(mm, p)
            nxt.append((mm, G2, G2 - v2))
        print("   next m: (m, G_max, delta) = %s" % (nxt,))


if __name__ == "__main__":
    q1_cohort_census()
    q2_vdenE()
    q3_drops()



# ============================== Q4: carries inequality (dagger) ==============================
# (dagger):  C_c >= C_g - (k-1),  i.e.  k + C_c >= C_g + 1,  k = q - R(M).
# Derived identity:  G(M) = q - k - C(M) - v_p((m-1)!)  =>  G(M) > G_g  <=>  k + C(M) < C_g,
# G(M) == G_g  <=>  k + C(M) == C_g  (magnitude-1 tie).  Violations of (dagger) are exactly
# the ties (k + C = C_g); beaters (k + C < C_g) would be genuine drops.
# Enumeration over k <= C_g is exhaustive for beaters/ties: k >= C_g forces k + C >= C_g.

def q4_carries_ineq(ps=(5, 7, 11, 13), mmax=300):
    print("=== Q4: carries inequality (dagger) k + C_c >= C_g + 1, m=2..%d ===" % mmax)
    for p in ps:
        b = p - 2
        ties = 0
        beaters = 0
        max_depth = 0
        beater_ex = None
        tie_ex = None
        for m in range(2, mmax + 1):
            N = 2 * m - 1
            q, s = divmod(N, b)
            gm, _, _, _ = greedy_parts(m, p)
            Cg = C_of_mults(m, gm, p)
            Gg = G_of_mults(m, gm, p)
            for k in range(Cg + 1):
                E_tot = b * k + s
                if E_tot > N:
                    continue
                for patch in gen_patches(m, E_tot, N, p):
                    comp = complete_with_filler(N, patch, p)
                    if comp is None:
                        continue
                    mults, _ = comp
                    Cc = C_of_mults(m, mults, p)
                    Rm = R_of_mults(mults, p)
                    kc = q - Rm
                    Gm = G_of_mults(m, mults, p)
                    # cross-check the structural identity
                    Gpred = q - kc - Cc - vp_fact(m - 1, p)
                    assert Gpred == Gm, (p, m, mults, Gpred, Gm)
                    tot = kc + Cc
                    if tot == Cg:
                        ties += 1
                        if tie_ex is None:
                            tie_ex = (m, tuple(sorted(mults.items())), k, Cc)
                    elif tot < Cg:
                        beaters += 1
                        d = Cg - tot
                        if d > max_depth:
                            max_depth = d
                        if beater_ex is None:
                            beater_ex = (m, tuple(sorted(mults.items())), k, Cc)
        print("p=%2d: ties(k+C==Cg)=%d  beaters(k+C<Cg)=%d  max violation depth=%d"
              % (p, ties, beaters, max_depth))
        if tie_ex:
            print("   first tie: m=%d mults=%s k=%d C=%d" % tie_ex)
        if beater_ex:
            print("   FIRST BEATER: m=%d mults=%s k=%d C=%d  <-- (dagger) broken beyond tie!"
                  % beater_ex)
    return None




# ============================== Q5: channel-B onset table (m<=400) ==============================
# Reduction law (NOTE_sporadic_channelB_2026-12-06):  p in channel B at m
#   <=>  v_p(D_m) > 0  AND  v_p(c1) < v_p(c_g),
#   c_g = [w^{2m-1}] g^{-m},  g = sum_j w^j/(j+2) = -A/2,
#   c1 = [w^{2m-1}] H^{-m},  H = (w g)' = 1/(1-w) - g = sum_k (k+1)/(k+2) w^k,
#   D_m = den E(m),  E(m) = (-1)^{m+1}(m-1)! c_g.
# Cheap keys (from the C list):
#   v_p(D_m) = v_p(den E(m)) = -v_p(C[2m-1]) - v_p((m-1)!)   (>0 iff event),
#   v_p(c_g) = v_p(C[2m-1]) + m*v_p(2)  = v_p(C[2m-1]) for odd p   (c_g = -2^m C[2m-1]).

def _mul_ser(A, B, N):
    o = {}
    for i in range(N + 1):
        ai = A.get(i, 0)
        if ai == 0:
            continue
        for j in range(N + 1 - i):
            bj = B.get(j, 0)
            if bj == 0:
                continue
            o[i + j] = o.get(i + j, Fraction(0)) + ai * bj
    return o


def _inv_ser(ser, N):
    a0 = ser[0]
    o = {0: Fraction(1, a0)}
    for n in range(1, N + 1):
        s = Fraction(0)
        for k in range(1, n + 1):
            s += ser.get(k, 0) * o.get(n - k, 0)
        o[n] = -s / a0
    return o


def _pow_ser(ser, m, N):
    if m == 0:
        return {0: Fraction(1)}
    if m < 0:
        return _inv_ser(_pow_ser(ser, -m, N), N)
    r = {0: Fraction(1)}
    b = dict(ser)
    e = m
    while e:
        if e & 1:
            r = _mul_ser(r, b, N)
        e >>= 1
        if e:
            b = _mul_ser(b, b, N)
    return r


def q5_events(mmax=400, ps_known=(23, 29, 31, 41, 43, 53, 59, 67, 71, 101, 103, 109)):
    """Phase A: cheap event scan  v_p(denE)>0  for all odd primes p<=2m+1."""
    set_NMAX(2 * mmax + 1)
    C = get_C()
    ev = {}
    for m in range(2, mmax + 1):
        N = 2 * m - 1
        c = C[N]
        for p in _primes_upto(N + 2):
            if p == 2:
                continue
            vf = vp_fact(m - 1, p)
            vC = vp_frac(c, p)
            if vC < -vf:
                # v_p(denE) = -vC - vf > 0
                ev.setdefault(p, []).append(m)
    return ev


from math import isqrt as _isqrt

def _primes_upto(n):
    if n < 2:
        return []
    sieve = bytearray([1]) * (n + 1)
    sieve[0] = sieve[1] = 0
    for i in range(2, _isqrt(n) + 1):
        if sieve[i]:
            sieve[i * i::i] = bytearray(len(sieve[i * i::i]))
    return [i for i in range(2, n + 1) if sieve[i]]


CKPT_Q5 = "numerics/_q5_c1levels_ckpt.json"


def _e_series(DEG):
    """e = H^{-1} as a list of Fractions, degrees 0..DEG-1."""
    h = [Fraction(k + 1, k + 2) for k in range(DEG)]
    a = [Fraction(0)] * DEG
    a[0] = Fraction(1) / h[0]
    for n in range(1, DEG):
        s = Fraction(0)
        for k in range(1, n + 1):
            s += h[k] * a[n - k]
        a[n] = -s / h[0]
    return a


def q5_levels(mmax=400, resume=True, ckpt_every=25, verbose=True):
    """Phase B: c1_m = [w^{2m-1}] H(w)^{-m} for m=1..mmax, via the verified
    two-level recurrence
        A_{m+1,N+1} = (2m-N-1)/m * A_{m,N+1} - (N+2)*S1_N + S2_N,
    with S1_N, S2_N the running prefix sums of level m+1 (re-verified in
    numerics/_dbg_q5_rec.py against direct series multiplication, m=1..4)."""
    set_NMAX(2 * mmax + 1)
    C = get_C()
    done = {}
    if resume and os.path.exists(CKPT_Q5):
        with open(CKPT_Q5) as f:
            done = {int(k): tuple(int(x) for x in v)
                for k, v in json.load(f).items()}
    DEG = 2 * mmax  # need A_m[2m-1] <= 2*mmax-1; full array needed (no band limit)
    A_prev = _e_series(DEG)          # level 1
    c1tab = {}
    if 1 in done:
        c1tab[1] = Fraction(done[1][0], done[1][1])
    else:
        c1tab[1] = A_prev[1]
    for m in range(1, mmax):
        if (m + 1) in done:
            c1tab[m + 1] = Fraction(done[m + 1][0], done[m + 1][1])
        # build level m+1 from level m
        A_next = [Fraction(0)] * DEG
        A_next[0] = Fraction(2) ** (m + 1)
        S1 = A_next[0]
        S2 = Fraction(0)
        for N in range(DEG - 1):
            A_next[N + 1] = Fraction(2 * m - N - 1, m) * A_prev[N + 1] \
                - (N + 2) * S1 + S2
            S1 = S1 + A_next[N + 1]
            S2 = S2 + Fraction(N + 1) * A_next[N + 1]
        A_prev = A_next
        if (m + 1) not in done:
            c1 = A_prev[2 * (m + 1) - 1]
            c1tab[m + 1] = c1
            done[m + 1] = [c1.numerator, c1.denominator]
        if (m + 1) % ckpt_every == 0 or m + 1 == mmax:
            with open(CKPT_Q5, "w") as f:
                json.dump(done, f)
            if verbose:
                print("   level m=%d done (c1 = %s)"
                      % (m + 1, str(done[m + 1][0])[:12] + "/" + str(done[m + 1][1])[:12]))
    return c1tab


def q5_channelB(mmax=400):
    """Full Q5: Phase A (events) + Phase B (exact c1 per level, checkpointed)."""
    set_NMAX(2 * mmax + 1)
    C = get_C()
    ev = q5_events(mmax)
    print("=== Q5 phase A: v_p(denE)>0 events, m=2..%d ===" % mmax)
    tot = sum(len(v) for v in ev.values())
    print("   %d events over %d primes" % (tot, len(ev)))
    for p in sorted(ev):
        print("   p=%3d: %s" % (p, ev[p]))
    c1tab = q5_levels(mmax, verbose=False)
    # Phase B criterion: channel B <=> p|D_m AND v_p(c1) < v_p(c_g)
    tab = {}
    for p in sorted(ev):
        for m in ev[p]:
            N = 2 * m - 1
            c1 = c1tab[m]
            vc1 = vp_frac(c1, p)
            vcg = vp_frac(C[N], p)  # c_g = -2^m C[N]; v_p = v_p(C) for odd p
            isB = vc1 < vcg
            if isB:
                tab.setdefault(p, []).append(m)
    print("=== Q5 channel-B table (m<=%d) ===" % mmax)
    for p in sorted(tab):
        ms = tab[p]
        spac = [ms[i + 1] - ms[i] for i in range(len(ms) - 1)]
        print("   p=%3d (p-2)=%d: %s  spacing=%s" % (p, p - 2, ms, spac))
    return tab


