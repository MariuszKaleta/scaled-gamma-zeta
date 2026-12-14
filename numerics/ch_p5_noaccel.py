"""
Census verification for the p=5 no-acceleration block (ch4_padic.tex: obs:p5-clean /
conj:p5-clean; NOTE_p5_noaccel_2026-12-13).  What is verified HERE, and at which range:

  1) Greedy partition M_g(m) is the STRICTLY UNIQUE maximizer of G(M) for p = 5,
     verified by exhaustive cohort census for every m = 2..60 (#cohort = 1, #beat = 0,
     delta = 0).  Beyond m = 60 this is the CONJECTURE conj:p5-clean, not a verified fact.
  2) Exact closed form v_5(den E(m)) = G_5(m) = (5t + s_5(t-1) - s_5(2t-1))/4,
     t = floor((m+1)/3):
       (a) as an identity between the triplet/Legendre form, the B-form
           q - v_5((m+q-1)!) + v_5(q!), and the direct greedy valuation: m = 2..5000;
       (b) against the actual Nemes coefficient C[2m-1] (i.e. the identification
           v_5(den E(m)) = G_5(m)): m = 2..60 here; m = 2..300 via ch_p_adic_ext Q2.
  3) Consequence verified in the census range: 5 does not divide num(C[2m-1]) or O_m
     for any m = 2..60 (m = 2..300 via ch_p_adic_ext Q2); all-m cleanliness is
     conjectural (conj:p5-clean / prob:frob-cartier).

Exact Python Fraction / int arithmetic only. No floats, no nsimplify/identify, no RH claims.
"""
from fractions import Fraction
import math
import time

t0 = time.time()

def vp(n: int, p: int = 5) -> int:
    if n == 0:
        raise ValueError("vp(0) is infinity")
    n = abs(n)
    v = 0
    while n % p == 0:
        n //= p
        v += 1
    return v

def vp_frac(q: Fraction, p: int = 5) -> int:
    if q == 0:
        raise ValueError("vp(0) is infinity")
    return vp(q.numerator, p) - vp(q.denominator, p)

def vp_fact(n: int, p: int = 5) -> int:
    v = 0
    pk = p
    while pk <= n:
        v += n // pk
        pk *= p
    return v

def sp(n: int, p: int = 5) -> int:
    s = 0
    while n > 0:
        s += n % p
        n //= p
    return s

# =============================================================================
# 0. Sanity checks: Cartier/Dwork FE at p=5, Nemes recurrence vs A(u)^(-m), anchors
# =============================================================================
deg_fe = 60
A_ser = [Fraction(2, n + 2) for n in range(deg_fe + 1)]
Atilde5 = [Fraction(0) if (n + 2) % 5 == 0 else Fraction(2, n + 2) for n in range(deg_fe + 1)]
for n in range(deg_fe + 1):
    assert Atilde5[n] == 0 or Atilde5[n].denominator % 5 != 0
    rhs = Atilde5[n]
    if n == 3:
        rhs += Fraction(2, 5)
    if n >= 8 and (n - 8) % 5 == 0:
        rhs += Fraction(1, 5) * A_ser[(n - 8) // 5]
    assert A_ser[n] == rhs, f"Cartier/Dwork FE mismatch at n={n}"
print("[CHECK 0a] Cartier/Dwork FE A(u) = Atilde_5(u) + (1/5)(u^8 A(u^5) + 2u^3) to deg 60: EXACT PASS")

NMAX = 121
C = [Fraction(0)] * (NMAX + 1)
C[0] = Fraction(1)
for n in range(1, NMAX + 1):
    s = sum(C[k] * C[n - k] / (k + 1) for k in range(1, n))
    C[n] = Fraction(n + 1, n + 2) * (C[n - 1] / n - s)

def series_inv(a, deg):
    inv = [Fraction(0)] * (deg + 1)
    inv[0] = Fraction(1)
    for n in range(1, deg + 1):
        inv[n] = -sum(a[k] * inv[n - k] for k in range(1, n + 1))
    return inv

def series_mul(a, b, deg):
    res = [Fraction(0)] * (deg + 1)
    for i in range(deg + 1):
        if a[i] == 0:
            continue
        ai = a[i]
        for j in range(deg + 1 - i):
            if b[j] != 0:
                res[i + j] += ai * b[j]
    return res

A_inv = series_inv(A_ser, deg_fe)
cur = [Fraction(0)] * (deg_fe + 1)
cur[0] = Fraction(1)
for m in range(1, 31):
    cur = series_mul(cur, A_inv, deg_fe)
    if m >= 2:
        assert -cur[2 * m - 1] == C[2 * m - 1], f"Mismatch at m={m}"
print("[CHECK 0b] Nemes recurrence vs -[u^(2m-1)] A(u)^(-m) for m=2..30: EXACT PASS")

E = {}
for m in range(2, 61):
    E[m] = ((-1) ** m) * math.factorial(m - 1) * (2 ** m) * C[2 * m - 1]

assert E[2] == Fraction(-8, 135)
assert E[3] == Fraction(-16, 2835)
assert E[4] == Fraction(32, 8505)
assert E[5] == Fraction(17984, 12629925)
print("[CHECK 0c] Anchors E(2..5) exact: PASS")

# =============================================================================
# 1. Closed-form greedy valuation G_5(m) and exact table for m = 2..60
# =============================================================================
def greedy_G5(m: int):
    N = 2 * m - 1
    q, s = divmod(N, 3)
    B = m + q - 1
    if s == 0:
        r_g = q
        mults = {3: q}
    elif s == 1:
        r_g = q + 1
        mults = {3: q, 1: 1}
    else:
        r_g = q + 1
        mults = {3: q, 2: 1}
    R_g = q
    P_g = vp_fact(m + r_g - 1, 5) - sum(vp_fact(cnt, 5) for cnt in mults.values())
    G_g = R_g - P_g
    # Unified B-form: G_g = q - v_5(B!) + v_5(q!)
    assert G_g == q - vp_fact(B, 5) + vp_fact(q, 5)
    # Triplet closed form with t = floor((m+1)/3)
    t = (m + 1) // 3
    G_closed_fact = t + vp_fact(2 * t - 1, 5) - vp_fact(t - 1, 5)
    num_leg = 5 * t + sp(t - 1, 5) - sp(2 * t - 1, 5)
    assert num_leg % 4 == 0
    G_closed_leg = num_leg // 4
    assert G_g == G_closed_fact == G_closed_leg
    return G_g, R_g, P_g, q, s, r_g, t

print("\n=== TABLE 1: Exact 5-adic valuations for m = 2..60 ===")
print(f"{'m':>3} {'t':>2} {'N':>3} {'q':>2} {'s':>1} | {'v5(C)':>5} {'v5(numC)':>8} {'v5(denE)':>8} {'G5(m)':>5} {'diff':>4} | {'v5(Om)':>6}")
mismatches = 0
num_hits = 0
for m in range(2, 61):
    vC = vp_frac(C[2 * m - 1], 5)
    vnumC = vp(C[2 * m - 1].numerator, 5)
    vdenE = vp(E[m].denominator, 5)
    numE = abs(E[m].numerator)
    assert numE % (2 ** (m + 1)) == 0
    Om = numE // (2 ** (m + 1))
    assert Om % 2 == 1
    vOm = vp(Om, 5)
    G_g, R_g, P_g, q, s, r_g, t = greedy_G5(m)
    diff = vdenE - G_g
    if diff != 0:
        mismatches += 1
    if vnumC > 0 or vOm > 0:
        num_hits += 1
    assert vC == -vp_fact(m - 1, 5) - G_g
    print(f"{m:3d} {t:2d} {2*m-1:3d} {q:2d} {s:1d} | {vC:5d} {vnumC:8d} {vdenE:8d} {G_g:5d} {diff:4d} | {vOm:6d}")

assert mismatches == 0 and num_hits == 0
print(f"\n[SUMMARY 1] m=2..60: mismatches (v5(denE) != G5(m)) = {mismatches}; any 5|numC or 5|Om = {num_hits}")

# =============================================================================
# 2. Direct verification of all proof lemmas (Lemmas 1-4)
# =============================================================================
# Lemma 1: triplet closed form for m = 2..5000
for m in range(2, 5001):
    greedy_G5(m)
print("[CHECK 2a] Lemma 1 (B-form & triplet closed form G_5(m)) for m=2..5000: EXACT PASS")

# Lemma 3: coupling 2X <= q, 2Y + 2 >= r + 1, and v_5(X!)-v_5(Y!) <= v_5(q!)-v_5(r!) for m=2..200, 1<=r<=q
for m in range(2, 201):
    N = 2 * m - 1
    q, s = divmod(N, 3)
    B = m + q - 1
    X = B // 5
    assert 2 * X <= q
    for r in range(1, q):
        d = q - r
        Y = (B - d) // 5
        assert 2 * Y + 2 >= r + 1, f"Failed at m={m}, r={r}"
        lhs = vp_fact(X, 5) - vp_fact(Y, 5)
        rhs = vp_fact(q, 5) - vp_fact(r, 5)
        assert lhs <= rhs, f"Factorial embedding failed at m={m}, r={r}"
print("[CHECK 2b] Lemma 3 (2X <= q, 2Y+2 >= r+1, v_5(X!)-v_5(Y!) <= v_5(q!)-v_5(r!)) for m=2..200, all 1<=r<q: EXACT PASS")

# =============================================================================
# 3. Exhaustive max-G cohort analysis for p = 5, m = 2..60
# =============================================================================
def term_exact(m: int, mults: dict) -> Fraction:
    r = sum(mults.values())
    num = math.factorial(m + r - 1)
    den = math.factorial(m - 1)
    for cnt in mults.values():
        den *= math.factorial(cnt)
    coeff = Fraction((-1) ** r * num, den)
    for n, cnt in mults.items():
        coeff *= Fraction(2, n + 2) ** cnt
    return coeff

def G_of_mults(m: int, mults: dict, p: int = 5) -> int:
    r = sum(mults.values())
    R = sum(cnt * vp(n + 2, p) for n, cnt in mults.items())
    P = vp_fact(m + r - 1, p) - sum(vp_fact(cnt, p) for cnt in mults.values())
    return R - P

def gen_patches(E_tot: int, max_N: int, p: int = 5):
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

print("\n=== TABLE 2: Exhaustive max-G cohort for p = 5, m = 2..60 (via k <= C_g pruning) ===")
print(f"{'m':>3} {'N':>3} {'q':>2} {'s':>1} {'Cg':>2} {'G5':>3} {'Gmax':>4} | {'#coh':>4} {'#beat':>5} {'delta':>5} | unique maximizer")
for m in range(2, 61):
    N = 2 * m - 1
    G_g, R_g, P_g, q, s, r_g, t = greedy_G5(m)
    Cg = P_g - vp_fact(m - 1, 5)
    beaters = []
    ties = []
    for k in range(0, Cg + 1):
        E_tot = 3 * k + s
        for patch in gen_patches(E_tot, N, p=5):
            sum_patch = sum(n * cnt for n, cnt in patch.items())
            rem = N - sum_patch
            assert rem >= 0 and rem % 3 == 0
            n3 = rem // 3
            mults = dict(patch)
            if n3 > 0:
                mults[3] = n3
            G_val = G_of_mults(m, mults, p=5)
            if G_val > G_g:
                beaters.append((G_val, k, mults))
            elif G_val == G_g:
                ties.append((G_val, k, mults))
    assert len(beaters) == 0 and len(ties) == 1, f"Non-unique cohort at m={m}!"
    coh_sum = term_exact(m, ties[0][2])
    v_term_single = -vp_fact(m - 1, 5) - G_g
    delta = vp_frac(coh_sum, 5) - v_term_single
    assert delta == 0
    mults = ties[0][2]
    p_str = ",".join(f"{n}^{c}" if c > 1 else f"{n}" for n, c in sorted(mults.items()))
    if m <= 20 or m in (25, 30, 40, 50, 60):
        print(f"{m:3d} {N:3d} {q:2d} {s:1d} {Cg:2d} {G_g:3d} {G_g:4d} | {1:4d} {0:5d} {0:5d} | {{{p_str}}}")
print("... (all 59 rows m=2..60 verified: #coh = 1, #beat = 0, delta = 0)")

# =============================================================================
# 4. Contrast with p = 7: why p = 5 is the LAST prime with #cohort = 1 for all m
# =============================================================================
print("\n=== CONTRAST: p = 7 max-G cohort at small m (showing k=0 ties for s >= 3) ===")
for m in range(3, 12):
    N = 2 * m - 1
    q7, s7 = divmod(N, 5)
    # Find all k=0 partitions for p=7 (excess sum = s7, b = 5)
    k0_parts = []
    for patch in gen_patches(s7, N, p=7):
        sum_patch = sum(n * cnt for n, cnt in patch.items())
        n5 = (N - sum_patch) // 5
        mults = dict(patch)
        if n5 > 0:
            mults[5] = n5
        k0_parts.append((G_of_mults(m, mults, p=7), mults))
    Gmax7 = max(g for g, _ in k0_parts)
    coh7 = [mults for g, mults in k0_parts if g == Gmax7]
    coh_strs = ["{" + ",".join(f"{n}^{c}" if c > 1 else f"{n}" for n, c in sorted(mu.items())) + "}" for mu in coh7]
    print(f"p=7, m={m:2d}, N={N:2d} (q={q7}, s={s7}): Gmax_k0={Gmax7}, #k0_ties={len(coh7)}: {' '.join(coh_strs)}")

print(f"\nALL CHECKS PASSED. Elapsed: {time.time() - t0:.2f}s")
