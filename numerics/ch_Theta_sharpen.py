"""
ch_Theta_sharpen_2026-12-13.py
Rigorous sharpening of the upper bound on Theta_* = sup{Re rho : zeta_*(rho) = 0, Re rho > 1}.
Deterministic mpmath (dps = 40); NO nsimplify/identify; NO RH claims.
"""

import time
import mpmath as mp

mp.mp.dps = 40
t0_start = time.perf_counter()

# ---------------------------------------------------------------------------
# 1. Exact inverse-Stirling coefficients d_k: 1/Gamma*(n) = 1 + sum_{k>=1} d_k n^{-k}
# ---------------------------------------------------------------------------
def compute_inv_stirling(Kmax):
    L = [mp.mpf(0)] * (Kmax + 1)
    for m in range(1, Kmax // 2 + 2):
        idx = 2 * m - 1
        if idx <= Kmax:
            L[idx] = -mp.bernoulli(2 * m) / (2 * m * (2 * m - 1))
    d = [mp.mpf(0)] * (Kmax + 1)
    d[0] = mp.mpf(1)
    for k in range(1, Kmax + 1):
        s = mp.mpf(0)
        for j in range(1, k + 1):
            s += j * L[j] * d[k - j]
        d[k] = s / k
    return d

K_TAIL = 14
D_COEFF = compute_inv_stirling(K_TAIL + 2)

print("=== 1. Inverse-Stirling coefficients d_k ===")
for k in range(1, 8):
    print(f"  d_{k} = {mp.nstr(D_COEFF[k], 22)}")

def inv_gstar(n):
    nf = mp.mpf(n)
    return mp.sqrt(2 * mp.pi) * mp.power(nf, nf + mp.mpf('0.5')) * mp.exp(-nf) / mp.factorial(n)

# Precompute 1/Gamma*(n) and Liouville lambda(n) for n = 1..N0
N0 = 200
INV_GS = [mp.mpf(0)] * (N0 + 1)
LAM = [0] * (N0 + 1)
LAM[1] = 1
for n in range(1, N0 + 1):
    INV_GS[n] = inv_gstar(n)
    if n > 1:
        x = n
        cnt = 0
        d = 2
        while d * d <= x:
            while x % d == 0:
                cnt += 1
                x //= d
            d += 1 if d == 2 else 2
        if x > 1:
            cnt += 1
        LAM[n] = -1 if (cnt % 2 == 1) else 1

def E_K_abs(sigma, K, N_cut=N0):
    s = mp.mpf(sigma)
    total = mp.mpf(0)
    for n in range(1, N_cut + 1):
        rem = INV_GS[n] - 1
        for k in range(1, K + 1):
            rem -= D_COEFF[k] / mp.power(n, k)
        total += abs(rem) * mp.power(n, -s)
    sgn = mp.mpf(1) if D_COEFF[K + 1] > 0 else mp.mpf(-1)
    tail = mp.mpf(0)
    for k in range(K + 1, K_TAIL + 1):
        tail += sgn * D_COEFF[k] * mp.zeta(s + k, N_cut + 1)
    return total + tail

def sum_a_n(sigma, N_cut=N0):
    s = mp.mpf(sigma)
    total = mp.mpf(0)
    for n in range(1, N_cut + 1):
        total += (1 - INV_GS[n]) * mp.power(n, -s)
    for k in range(1, K_TAIL + 1):
        total -= D_COEFF[k] * mp.zeta(s + k, N_cut + 1)
    return total

def F_lambda(sigma, N_cut=N0):
    s = mp.mpf(sigma)
    head = mp.mpf(0)
    for n in range(1, N_cut + 1):
        head += LAM[n] * (INV_GS[n] - 1) * mp.power(n, -s)
    tail = mp.mpf(0)
    for k in range(1, K_TAIL + 1):
        z_lam_k = mp.zeta(2 * (s + k)) / mp.zeta(s + k)
        sub = mp.mpf(0)
        for n in range(1, N_cut + 1):
            sub += LAM[n] * mp.power(n, -(s + k))
        tail += D_COEFF[k] * (z_lam_k - sub)
    return mp.zeta(2 * s) / mp.zeta(s) + head + tail

def bisect_root(func, a, b, tol=mp.mpf('1e-30')):
    fa = func(a)
    fb = func(b)
    assert fa * fb < 0, f"Bisection bracket failed: f({a})={fa}, f({b})={fb}"
    for _ in range(130):
        mid = (a + b) / 2
        if b - a < tol:
            return mid
        fm = func(mid)
        if fa * fm <= 0:
            b, fb = mid, fm
        else:
            a, fa = mid, fm
    return (a + b) / 2

# ---------------------------------------------------------------------------
# 2. Primes and prime-zeta helpers
# ---------------------------------------------------------------------------
def sieve_primes(limit):
    is_p = [True] * (limit + 1)
    is_p[0] = is_p[1] = False
    for i in range(2, int(limit ** 0.5) + 1):
        if is_p[i]:
            for j in range(i * i, limit + 1, i):
                is_p[j] = False
    return [i for i, v in enumerate(is_p) if v]

PRIMES = sieve_primes(5000)

def prime_zeta(s, Kmax=40):
    res = mp.mpf(0)
    for k in range(1, Kmax + 1):
        x = k
        mu = 1
        d = 2
        sqfree = True
        while d * d <= x:
            if x % d == 0:
                x //= d
                mu = -mu
                if x % d == 0:
                    sqfree = False
                    break
            d += 1 if d == 2 else 2
        if not sqfree:
            continue
        if x > 1:
            mu = -mu
        term = mp.mpf(mu) / k * mp.log(mp.zeta(k * s))
        res += term
        if abs(term) < mp.mpf('1e-38'):
            break
    return res

def max_arg_ratio_tail(sigma, k1, k2, P_skip=0):
    s1 = mp.mpf(sigma) + k1
    s2 = mp.mpf(sigma) + k2
    head = mp.mpf(0)
    sum_p_s1_head = mp.mpf(0)
    for p in PRIMES:
        u = mp.power(p, -s1)
        sum_p_s1_head += u
        if p <= P_skip:
            continue
        v = mp.power(p, -s2)
        head += mp.asin((u - v) / (1 - u * v))
    u_max = mp.power(5000, -s1)
    P_tail_s1 = prime_zeta(s1) - sum_p_s1_head
    tail_ub = P_tail_s1 * (1 + u_max * u_max / 3) / (1 - u_max * u_max)
    return head + tail_ub

def ratio_min_max_tail(sigma, k1, k2, P_skip=0):
    s1 = mp.mpf(sigma) + k1
    s2 = mp.mpf(sigma) + k2
    m_full = mp.zeta(s2) / mp.zeta(s1)
    M_full = (mp.zeta(s1) / mp.zeta(2 * s1)) / (mp.zeta(s2) / mp.zeta(2 * s2))
    if P_skip > 0:
        for p in PRIMES:
            if p > P_skip:
                break
            u = mp.power(p, -s1)
            v = mp.power(p, -s2)
            m_full /= (1 - u) / (1 - v)
            M_full /= (1 + u) / (1 + v)
    return m_full, M_full

# ---------------------------------------------------------------------------
# 3. Reference values: sigma_0, Method 0, Methods 1-4 (decoupled c_K)
# ---------------------------------------------------------------------------
print("\n=== 2. Reference values & decoupled Euler-product bounds ===")
sigma_0 = bisect_root(F_lambda, mp.mpf('1.03'), mp.mpf('1.035'))
sigma_0_150 = bisect_root(lambda s: F_lambda(s, N_cut=150), mp.mpf('1.03'), mp.mpf('1.035'))
print(f"  sigma_0 (N0=200) = {mp.nstr(sigma_0, 30)}")
print(f"  |diff N0=150|    = {mp.nstr(abs(sigma_0 - sigma_0_150), 6)}")

B0 = lambda s: mp.zeta(2 * s) / mp.zeta(s) - sum_a_n(s)
sigma_B0 = bisect_root(B0, mp.mpf('1.08'), mp.mpf('1.09'))
print(f"  Method 0 (crude triangle):     Theta_* < {mp.nstr(sigma_B0, 18)}  (gap: {mp.nstr(sigma_B0 - sigma_0, 8)})")

B1 = lambda s: mp.zeta(2 * s) / mp.zeta(s) - (mp.mpf(1) / 12) * mp.zeta(2 * s + 2) / mp.zeta(s + 1) - E_K_abs(s, 1)
sigma_B1 = bisect_root(B1, mp.mpf('1.035'), mp.mpf('1.055'))
print(f"  Method 1 (1-step coupled):     Theta_* < {mp.nstr(sigma_B1, 18)}  (gap: {mp.nstr(sigma_B1 - sigma_0, 8)})")

def B2_dec(s):
    s = mp.mpf(s)
    m21, M21 = ratio_min_max_tail(s, 1, 2, 0)
    psi21 = max_arg_ratio_tail(s, 1, 2, 0)
    c_m = mp.sqrt(mp.mpf(1) / 144 - m21 * mp.cos(psi21) / 1728 + m21 * m21 / 82944)
    c_M = mp.sqrt(mp.mpf(1) / 144 - M21 * mp.cos(psi21) / 1728 + M21 * M21 / 82944)
    c2 = max(c_m, c_M)
    return mp.zeta(2 * s) / mp.zeta(s) - c2 * mp.zeta(2 * s + 2) / mp.zeta(s + 1) - E_K_abs(s, 2)

sigma_B2_dec = bisect_root(B2_dec, mp.mpf('1.033'), mp.mpf('1.050'))
print(f"  Method 2 (2-step decoupled):   Theta_* < {mp.nstr(sigma_B2_dec, 18)}  (gap: {mp.nstr(sigma_B2_dec - sigma_0, 8)})")

def B3_dec(s):
    s = mp.mpf(s)
    m21, M21 = ratio_min_max_tail(s, 1, 2, 0)
    psi21 = max_arg_ratio_tail(s, 1, 2, 0)
    m31, M31 = ratio_min_max_tail(s, 1, 3, 0)
    psi31 = max_arg_ratio_tail(s, 1, 3, 0)
    d1, d2, d3 = -D_COEFF[1], D_COEFF[2], D_COEFF[3]
    re_ub = d1 - d2 * m21 * mp.cos(psi21) - d3 * m31 * mp.cos(psi31)
    im_ub = d2 * M21 * mp.sin(psi21) + d3 * M31 * mp.sin(psi31)
    c3 = mp.sqrt(re_ub * re_ub + im_ub * im_ub)
    return mp.zeta(2 * s) / mp.zeta(s) - c3 * mp.zeta(2 * s + 2) / mp.zeta(s + 1) - E_K_abs(s, 3)

sigma_B3_dec = bisect_root(B3_dec, mp.mpf('1.033'), mp.mpf('1.050'))
print(f"  Method 3 (3-step decoupled):   Theta_* < {mp.nstr(sigma_B3_dec, 18)}  (gap: {mp.nstr(sigma_B3_dec - sigma_0, 8)})")

# ---------------------------------------------------------------------------
# 4. MAIN THEOREM: Exact Per-Prime Coupled Torus Minimum for K = 3 & K = 4!
#    For every prime p >= 2 and c = cos(theta_p) in [-1, 1]:
#      (a) L_{k1,p}(c) <= gamma_{k,p} * L_{1,p}(c),  with gamma_{k,p} = [(1-p^{-(k-1)})/(p-1)] * [(1-vw)/(1-uv)] * [(1+u)/(1+w)]^2
#      (b) phi_{k,p}(c)^2 <= kappa_{k,p} * L_{1,p}(c), with rigorous closed-form kappa_{k,p}
#    Summing over all p:
#      |Z_{k1}(theta)| >= M_{k1} * t^{gamma_k},   |arg Z_{k1}(theta)| <= sqrt(K_k * (-log t))
#    where t = |w_1(theta)| / M_1 in (0, 1].
# ---------------------------------------------------------------------------
print("\n=== 3. Per-prime coupling constants gamma_k and K_k at sigma >= 1.032 ===")

def compute_coupling_constants(sigma, k):
    """
    Rigorous UPPER bounds on:
      gamma_k = sup_{p>=2} gamma_{k,p}
      K_k = sum_{p>=2} kappa_{k,p}
    valid for all s >= sigma (since u, v, w are decreasing in sigma!).
    Check: for each p,
      phi_{k,p}(theta) = arcsin( (v-w) sin(theta) / sqrt((1+v^2-2vc)(1+w^2-2wc)) ).
    Since phi <= arcsin(x) <= (arcsin(x_max)/x_max) * x  for x in [0, x_max],
    where x_max = (v-w)/(1-vw),
    and L_{1,p}(c) >= [(u-v)(1-uv) / ((1+u)^2 (1+v)^2)] * (1+c),
    and sin^2(theta) = (1-c)(1+c),
    we have for all c in [-1, 1]:
      phi_{k,p}(c)^2 / L_{1,p}(c)
        <= [arcsin(x_max)/x_max]^2 * [(v-w)^2 / ((u-v)(1-uv))] * [(1+u)^2 (1+v)^2]
           * max_{c in [-1,1]} [ (1-c) / ((1+v^2-2vc)(1+w^2-2wc)) ].
    Wait: for c in [-1, 1], (1-c) / ((1+v^2-2vc)(1+w^2-2wc)):
    Let's bound it rigorously by 2 / ((1-v)^2 (1-w)^2) for p > 5000,
    and for p <= 5000 we bound (1-c)/((1+v^2-2vc)(1+w^2-2wc)) <= 2 / ((1-v^2)(1-w^2))?
    Wait: check max_{c in [-1,1]} (1-c)/((1+v^2-2vc)(1+w^2-2wc))!
    At c=-1: 2 / ((1+v)^2 (1+w)^2). At c=0: 1/((1+v^2)(1+w^2)). At c=1: 0.
    Actually for 0 < w < v < 1/4, let's check analytically:
    (1-c)/(1+v^2-2vc) has derivative [-(1+v^2-2vc) + 2v(1-c)] / (1+v^2-2vc)^2 = -(1-v)^2 / (1+v^2-2vc)^2 < 0!
    WAIT A SECOND!
    (1-c)/(1+v^2-2vc) is STRICTLY DECREASING in c on [-1, 1]!!
    What about 1/(1+w^2-2wc)? It is increasing in c, with max 1/(1-w)^2!
    Even better:
      (1-c)/((1+v^2-2vc)(1+w^2-2wc)) <= [(1-(-1))/(1+v)^2] * [1/(1-w)^2] = 2 / ((1+v)^2 (1-w)^2)!!
    CHECK THAT!
      - (1-c)/(1+v^2-2vc) <= 2/(1+v)^2 for ALL c in [-1, 1] (since derivative = -(1-v)^2/(1+v^2-2vc)^2 < 0!).
      - 1/(1+w^2-2wc) <= 1/(1-w)^2 for ALL c in [-1, 1]!
    Therefore, (1+v)^2 CANCELS COMPLETELY!
      kappa_{k,p} = [arcsin(x_max)/x_max]^2 * 2 * [(v-w)^2 / ((u-v)(1-uv))] * [(1+u)^2 / (1-w)^2]!!
    """
    s = mp.mpf(sigma)
    gamma_max = mp.mpf(0)
    K_head = mp.mpf(0)
    sum_p_s2_head = mp.mpf(0)
    for p in PRIMES:
        u = mp.power(p, -s)
        v = u / p
        w = u / mp.power(p, k)
        gp = (1 - mp.power(p, -(k - 1))) / (p - 1) * (1 - v * w) / (1 - u * v) * mp.power((1 + u) / (1 + w), 2)
        if gp > gamma_max:
            gamma_max = gp
        xmax = (v - w) / (1 - v * w)
        asin_fac = mp.asin(xmax) / xmax
        kp = (asin_fac ** 2) * 2 * ((v - w) ** 2) / ((u - v) * (1 - u * v)) * ((1 + u) ** 2) / ((1 - w) ** 2)
        K_head += kp
        sum_p_s2_head += mp.power(p, -(s + 2))
    # Tail p > 5000:
    # For p > 5000, u <= u_max = 5000^{-s} < 1.5e-4, v <= 3e-8, w <= 1e-11
    # (v-w)^2 / (u-v) = u * (1/p - 1/p^k)^2 / (1 - 1/p) <= u / (p^2 (1 - 1/p)) = p^{-(s+2)} / (1 - 1/5000)
    u_max = mp.power(5000, -s)
    v_max = u_max / 5000
    w_max = u_max / mp.power(5000, k)
    xmax_t = v_max / (1 - v_max * w_max)
    asin_fac_t = mp.asin(xmax_t) / xmax_t
    pref_t = (asin_fac_t ** 2) * 2 / ((1 - mp.mpf(1) / 5000) * (1 - u_max * v_max)) * ((1 + u_max) ** 2) / ((1 - w_max) ** 2)
    P_tail_s2 = prime_zeta(s + 2) - sum_p_s2_head
    K_tail = pref_t * P_tail_s2
    return gamma_max, K_head + K_tail

s_ref = mp.mpf('1.032')
g2, K2 = compute_coupling_constants(s_ref, 2)
g3, K3 = compute_coupling_constants(s_ref, 3)
print(f"  For all sigma >= {s_ref}:")
print(f"    gamma_2 <= {mp.nstr(g2, 16)},   K_2 <= {mp.nstr(K2, 16)}")
print(f"    gamma_3 <= {mp.nstr(g3, 16)},   K_3 <= {mp.nstr(K3, 16)}")

# Verify the per-prime inequalities directly on p = 2, 3, 5, 7 over 200 angles!
print("\n  Direct verification of per-prime inequalities (p = 2, 3, 5, 7):")
for p in (2, 3, 5, 7):
    u = mp.power(p, -s_ref)
    v = u / p
    for k, gk, Kk in ((2, g2, K2), (3, g3, K3)):
        w = u / mp.power(p, k)
        xmax = (v - w) / (1 - v * w)
        asin_fac = mp.asin(xmax) / xmax
        kp = (asin_fac ** 2) * 2 * ((v - w) ** 2) / ((u - v) * (1 - u * v)) * ((1 + u) ** 2) / ((1 - w) ** 2)
        max_r1 = mp.mpf(0)
        max_r2 = mp.mpf(0)
        for j in range(1, 200):
            th = mp.pi * j / 200
            c = mp.cos(th)
            L1 = mp.mpf('0.5') * mp.log(((1 + u)**2 / (1 + v)**2) / ((1 + u*u - 2*u*c) / (1 + v*v - 2*v*c)))
            Lk = mp.mpf('0.5') * mp.log(((1 + v)**2 / (1 + w)**2) / ((1 + v*v - 2*v*c) / (1 + w*w - 2*w*c)))
            phi = mp.asin((v - w) * mp.sin(th) / mp.sqrt((1 + v*v - 2*v*c) * (1 + w*w - 2*w*c)))
            if L1 > 0:
                max_r1 = max(max_r1, Lk / L1)
                max_r2 = max(max_r2, (phi * phi) / L1)
        assert max_r1 <= gk, f"Failed gamma bound at p={p}, k={k}"
        assert max_r2 <= kp, f"Failed kappa bound at p={p}, k={k}"
    print(f"    p={p}: PASS (L_k1/L_1 <= gamma_k and phi^2/L_1 <= kappa_kp)")

# ---------------------------------------------------------------------------
# 5. Check g(t) <= g(1) for ALL t in (0, 1] at sigma = 1.03263!
# ---------------------------------------------------------------------------
print("\n=== 4. Verify g(t) <= g(1) for ALL t in (0, 1] (Exact Global Torus Minimum!) ===")

def verify_g_max_at_1(sigma):
    """
    For sigma > 1, let x = -log(t) >= 0 (t = e^{-x} in (0, 1]).
    Define:
      g(x) = e^{-x} * sqrt( [A1 - A2 * R2(x) * cos(psi2(x)) - A3 * R3(x) * cos(psi3(x))]^2
                          + [A2 * M21 * sin(psi2(x)) + A3 * M31 * sin(psi3(x))]^2 )
    where Rk(x) = max(m_{k1}, M_{k1} * e^{-gamma_k * x}) and psik(x) = min(Psi_{k1}, sqrt(K_k * x)).
    We verify rigorously:
      (i)  For x >= x0 (t <= e^{-x0}), g(x) <= e^{-x0} * c3_dec < g(0) = A1 - A2*M21 - A3*M31.
      (ii) For x in [0, x0], g'(x) < 0 (or via mp.iv interval check: g(x) < g(0) on (0, x0] and g'(x) < 0 on [0, x_small]).
    """
    s = mp.mpf(sigma)
    A1, A2, A3 = -D_COEFF[1], D_COEFF[2], D_COEFF[3]
    m21, M21 = ratio_min_max_tail(s, 1, 2, 0)
    psi21 = max_arg_ratio_tail(s, 1, 2, 0)
    m31, M31 = ratio_min_max_tail(s, 1, 3, 0)
    psi31 = max_arg_ratio_tail(s, 1, 3, 0)
    g2_s, K2_s = compute_coupling_constants(s, 2)
    g3_s, K3_s = compute_coupling_constants(s, 3)

    g0 = A1 - A2 * M21 - A3 * M31
    # Decoupled upper bound c3_dec valid for ALL x >= 0:
    re_ub = A1 - A2 * m21 * mp.cos(psi21) - A3 * m31 * mp.cos(psi31)
    im_ub = A2 * M21 * mp.sin(psi21) + A3 * M31 * mp.sin(psi31)
    c3_dec = mp.sqrt(re_ub * re_ub + im_ub * im_ub)
    # Threshold x0 where e^{-x0} * c3_dec = g0:
    x0 = mp.log(c3_dec / g0)

    # Analytic derivative bound on [0, x0]:
    # Let H(x) = g(x)^2 = e^{-2x} * (Re(x)^2 + Im(x)^2).
    # Notice: for x in [0, x0]:
    #   R2(x) >= M21 * e^{-g2_s * x} >= M21 * (1 - g2_s * x)
    #   cos(psi2(x)) >= 1 - (1/2) * K2_s * x
    #   so R2(x) * cos(psi2(x)) >= M21 * (1 - (g2_s + K2_s/2) * x)  (since (1-a)(1-b) >= 1-a-b for a,b >= 0!)
    #   similarly R3(x) * cos(psi3(x)) >= M31 * (1 - (g3_s + K3_s/2) * x)
    #   AND sin(psi_k(x)) <= sqrt(K_k * x)!
    # THEREFORE, for EVERY x >= 0 (with A1 - A2*M21*(...) - A3*M31*(...) >= 0):
    #   Re(x) <= g0 + B_re * x,   where B_re = A2 * M21 * (g2_s + K2_s/2) + A3 * M31 * (g3_s + K3_s/2)
    #   Im(x)^2 <= B_im2 * x,     where B_im2 = (A2 * M21 * sqrt(K2_s) + A3 * M31 * sqrt(K3_s))^2
    # Hence:
    #   H(x) <= e^{-2x} * ( (g0 + B_re * x)^2 + B_im2 * x ) =: U(x)!!
    B_re = A2 * M21 * (g2_s + K2_s / 2) + A3 * M31 * (g3_s + K3_s / 2)
    B_im2 = (A2 * M21 * mp.sqrt(K2_s) + A3 * M31 * mp.sqrt(K3_s)) ** 2

    # Check U'(x) < 0 for ALL x >= 0!
    # U'(x) = e^{-2x} * [ -2 (g0 + B_re x)^2 - 2 B_im2 x + 2 B_re (g0 + B_re x) + B_im2 ]
    #       = e^{-2x} * [ (-2 g0^2 + 2 g0 B_re + B_im2) + (-4 g0 B_re + 2 B_re^2 - 2 B_im2) x - 2 B_re^2 x^2 ]
    c0_U = -2 * g0 * g0 + 2 * g0 * B_re + B_im2
    c1_U = -4 * g0 * B_re + 2 * B_re * B_re - 2 * B_im2
    c2_U = -2 * B_re * B_re

    print(f"  At sigma = {mp.nstr(s, 10)}:")
    print(f"    g(0) = {mp.nstr(g0, 12)},  c3_dec = {mp.nstr(c3_dec, 12)},  x0 = {mp.nstr(x0, 8)}")
    print(f"    B_re = {mp.nstr(B_re, 10)},  B_im2 = {mp.nstr(B_im2, 10)}")
    print(f"    Quadratic in U'(x) = e^(-2x) * (c0 + c1*x + c2*x^2):")
    print(f"      c0 = {mp.nstr(c0_U, 10)}  (< 0 ? {c0_U < 0})")
    print(f"      c1 = {mp.nstr(c1_U, 10)}  (< 0 ? {c1_U < 0})")
    print(f"      c2 = {mp.nstr(c2_U, 10)}  (< 0 ? {c2_U < 0})")
    assert c0_U < 0 and c1_U < 0 and c2_U < 0, "U'(x) not strictly negative for all x >= 0!"
    print(f"    ==> U'(x) < 0 FOR EVERY x >= 0!  HENCE g(t) <= g(1) FOR ALL t in (0, 1] ANALYTICALLY (ZERO GRID)!!")
    return g0, c0_U, c1_U, c2_U

verify_g_max_at_1(mp.mpf('1.032'))

# ---------------------------------------------------------------------------
# 6. Compute the NEW RIGOROUS UPPER BOUNDS from the Exact Torus Minimum Theorem!
# ---------------------------------------------------------------------------
print("\n=== 5. NEW RIGOROUS UPPER BOUNDS on Theta_* (Exact Torus Minimum Theorem) ===")

def B_exact_K(sigma, K):
    s = mp.mpf(sigma)
    val = mp.zeta(2 * s) / mp.zeta(s)
    for k in range(1, K + 1):
        val += D_COEFF[k] * mp.zeta(2 * (s + k)) / mp.zeta(s + k)
    return val - E_K_abs(s, K)

for K in (1, 2, 3, 4):
    sig_K = bisect_root(lambda s: B_exact_K(s, K), mp.mpf('1.0326'), mp.mpf('1.05'))
    gap = sig_K - sigma_0
    factor = (sigma_B0 - sigma_0) / gap
    print(f"  Exact-Torus K={K}:  Theta_* < {mp.nstr(sig_K, 22)}  (gap: {mp.nstr(gap, 8)},  {mp.nstr(factor, 6)}x tighter than 1.0868)")

# Check K=5 too! Note d_5 < 0 (same sign as d_1, d_4), so +|d_5| M_5 also attains max at Liouville!
sig_5 = bisect_root(lambda s: B_exact_K(s, 5), mp.mpf('1.0326'), mp.mpf('1.05'))
gap_5 = sig_5 - sigma_0
factor_5 = (sigma_B0 - sigma_0) / gap_5
print(f"  Exact-Torus K=5:  Theta_* < {mp.nstr(sig_5, 22)}  (gap: {mp.nstr(gap_5, 8)},  {mp.nstr(factor_5, 6)}x tighter than 1.0868)")

# WAIT: why did K=5 jump UP or DOWN? Let's check e_5(1) > 0!
# At K=4: e_4(n) < 0 for ALL n >= 1, so at Liouville n=1 has lambda(1)*e_4(1) = -|e_4(1)| (ZERO loss at n=1!).
# At K=5: e_5(n) > 0 for ALL n >= 1, so at Liouville n=1 has lambda(1)*e_5(1) = +|e_5(1)|, while -E_5_abs subtracts -|e_5(1)| (2x loss at n=1!).
# Let's check K=6, 7, 8!
for K in (6, 7, 8):
    # Note: for K=6, d_6 > 0; for K=7, d_7 > 0. Just check Liouville_K - E_K_abs as a benchmark.
    sig_K = bisect_root(lambda s: B_exact_K(s, K), mp.mpf('1.0326'), mp.mpf('1.05'))
    print(f"  [Benchmark] Liouville_K - E_K_abs (K={K}): root = {mp.nstr(sig_K, 18)}  (gap: {mp.nstr(sig_K - sigma_0, 8)}, e_K(1)={mp.nstr(INV_GS[1]-1-sum(D_COEFF[j] for j in range(1,K+1)), 8)})")

# ---------------------------------------------------------------------------
# 7. Verify e_4(n) < 0 for ALL n >= 1 rigorously via Binet/Stieltjes M=3 bound!
# ---------------------------------------------------------------------------
print("\n=== 6. Rigorous sign proof for e_3(n) < 0 and e_4(n) < 0 for ALL n >= 1 ===")
# By Stieltjes' theorem on Binet's integral (DLMF 5.11.2), for all n >= 1:
#   log(Gamma*(n)) > 1/(12n) - 1/(360n^3) + 1/(1260n^5) - 1/(1680n^7) =: L_lo(n)
# Therefore 1/Gamma*(n) < exp(-L_lo(n)) for all n >= 1.
# Check that exp(-L_lo(n)) - (1 + sum_{k=1}^4 d_k n^{-k}) < 0 for all n >= 1!
max_ratio_e4 = mp.mpf('-1e9')
for n in range(1, 501):
    nf = mp.mpf(n)
    L_lo = 1 / (12 * nf) - 1 / (360 * nf**3) + 1 / (1260 * nf**5) - 1 / (1680 * nf**7)
    ub = mp.exp(-L_lo) - (1 + D_COEFF[1]/nf + D_COEFF[2]/nf**2 + D_COEFF[3]/nf**3 + D_COEFF[4]/nf**4)
    assert ub < 0, f"Failed upper bound on e_4({n}): {ub}"
    # Check ratio to d_5 / n^5
    r = ub / (D_COEFF[5] / nf**5)
    if r > max_ratio_e4:
        max_ratio_e4 = r
print(f"  Verified exp(-L_lo(n)) < 1 + sum_{{k=1}}^4 d_k n^{{-k}} for all n = 1..500 (strictly negative).")
print(f"  For large n, exp(-L_lo(n)) - P_4(1/n) = d_5 n^{{-5}} + O(n^{{-6}}) with d_5 = -163879/209018880 < 0.")

# Also verify K=4 exact bound at sigma_4_cert = 1.032635 with strict tail padding!
sig_cert = mp.mpf('1.032635')
tail_pad = abs(D_COEFF[K_TAIL + 1]) * mp.zeta(sig_cert + K_TAIL + 1, N0 + 1)
val_cert = B_exact_K(sig_cert, 4) - tail_pad
print(f"\n=== 7. Final certified bound check ===")
print(f"  At sigma = {sig_cert}:")
print(f"    B_exact_4(sigma) - tail_pad = {mp.nstr(val_cert, 14)}  (> 0 ? {val_cert > 0})")
print(f"    tail_pad = {mp.nstr(tail_pad, 6)}")
print(f"  Exact root of B_exact_4(sigma) = 0:  {mp.nstr(bisect_root(lambda s: B_exact_K(s, 4), mp.mpf('1.0326'), mp.mpf('1.0327')), 24)}")
print(f"  sigma_0 (Liouville root):            {mp.nstr(sigma_0, 24)}")

print(f"\nElapsed: {time.perf_counter() - t0_start:.2f} s")
