"""Exact-rational run of the Choi coefficients c_k to K, with checkpoints,
followed by the four-family census.  Run from the repository root:
    python -u numerics/ch4_choi_exact_run.py [P_MAX] [K]
State: numerics/_choi_ckpt_K{K}.pkl (c, Dc, T, h, f, k) every 10 steps.
"""
import sys, os, time, json, pickle
from fractions import Fraction
from itertools import product
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ch4_four_families_census as m

K = int(sys.argv[2]) if len(sys.argv) > 2 else 360
P_MAX = int(sys.argv[1]) if len(sys.argv) > 1 else 523
CK = "numerics/_choi_ckpt_K%d.pkl" % K
Z = Fraction(0)


def run_exact(K, C):
    t0 = time.time()
    if os.path.exists(CK):
        with open(CK, "rb") as fh:
            st = pickle.load(fh)
        c, Dc, T, h, f, k0 = st["c"], st["Dc"], st["T"], st["h"], st["f"], st["k"]
        print("resumed from checkpoint at k=%d (%.0fs)" % (k0, time.time() - t0), flush=True)
    else:
        c, Dc, T, h, f, k0 = [None] * (K + 1), [Fraction(2, 3)], {}, [], [[Fraction(1)]], 0
    base = [Fraction(2, 3) ** t for t in range(K + 2)]

    def get_T(t, d):
        if d == 0:
            return base[t]
        if t == 1:
            return Dc[d] if d < len(Dc) else Z
        return T[(t, d)]

    for k in range(k0 + 1, K + 1):
        tk = time.time()
        for t in range(2, k + 2):
            d = k + 1 - t
            acc = Z
            for i in range(0, d + 1):
                sub = get_T(t - 1, d - i)
                dc = Dc[i] if i < len(Dc) else Z
                if sub != 0 and dc != 0:
                    acc += dc * sub
            T[(t, d)] = acc
        ea = [Z] * (k + 2)
        for r in range(1, k + 1):
            v = get_T(r + 1, k - r)
            if v != 0:
                ea[r + 1] = v / (r + 1) if (r & 1) == 0 else -v / (r + 1)
        hk = [Z] + [k * v for v in ea[1:]]
        while hk and hk[-1] == 0:
            hk.pop()
        h.append(hk)
        acc = [Z] * (2 * k + 1)          # deg f_k = 2k exactly
        for j in range(k):
            hj = h[j]
            fj = f[k - 1 - j]
            for a in range(len(hj)):
                xa = hj[a]
                if xa == 0:
                    continue
                for b in range(len(fj)):
                    xb = fj[b]
                    if xb != 0:
                        acc[a + b] += xa * xb
        fk = [v / k for v in acc]
        while fk and fk[-1] == 0:
            fk.pop()
        f.append(fk)
        integrand = [Fraction(2, 3) * v for v in fk]
        for i in range(1, k):
            ci = c[i]
            if ci != 0:
                fi = f[k - i]
                for a in range(len(fi)):
                    if fi[a] != 0:
                        integrand[a] += ci * fi[a]
        rk = sum((v / (j + 1) for j, v in enumerate(integrand)), Z)
        c[k] = Fraction(1, 2) * (-1) ** (k - 1) * m.E_of_m(C, k + 1) - rk
        Dc.append(c[k])
        # sanity: c_1..c_12 vs published values
        if k <= 12:
            assert c[k] == m.KNOWN_C[k], ("c_k mismatch", k)
        if k % 10 == 0 or k == K:
            with open(CK, "wb") as fh:
                pickle.dump(dict(c=c, Dc=Dc, T=T, h=h, f=f, k=k), fh, protocol=pickle.HIGHEST_PROTOCOL)
            print("k=%d  den c_k has %d digits  step %.0fs  total %.0fs" % (
                k, len(str(c[k].denominator)), time.time() - tk, time.time() - t0), flush=True)
    return c


def main():
    t0 = time.time()
    C = m.nemes_exact(2 * K + 6)
    print("Nemes exact coefficients to C[%d]: %.1fs" % (2 * K + 6, time.time() - t0), flush=True)
    c = run_exact(K, C)
    assert all(c[k] == v for k, v in m.KNOWN_C.items())
    with open("numerics/_choi_cfrac_K%d.txt" % K, "w", encoding="utf-8") as fh:
        for k in range(1, K + 1):
            fh.write("%d %d %d\n" % (k, c[k].numerator, c[k].denominator))
    primes = [p for p in m.sieve(P_MAX) if p >= 5]
    N = len(primes)
    rec = {}
    for p in primes:
        odd, even = m.nemes_zero_indices(p)
        traj = [m.vp_den(c[k], p) for k in range(1, K + 1)]
        drop, onset, drops = m.first_drop(traj)
        rec[p] = dict(kummer=m.kummer_irregular(p), nodd=odd, neven=even, onset=onset,
                      first_drop=drop, drops=drops, maxv=max(traj))
    KUM = {p for p in primes if rec[p]["kummer"]}
    NODD = {p for p in primes if rec[p]["nodd"]}
    NEVEN = {p for p in primes if rec[p]["neven"]}
    CHOI = {p for p in primes if rec[p]["first_drop"] is not None}
    NEM = NODD | NEVEN
    print("exact c_k to K=%d; all published values reproduced" % K)
    print("census range: 5 <= p <= %d, N = %d odd primes; Choi predicate through K = %d" % (P_MAX, N, K))
    print("  Kummer-irregular        : %d  %s" % (len(KUM), sorted(KUM)))
    print("  Nemes-odd-irregular     : %d" % len(NODD))
    print("  Nemes-even-irregular    : %d" % len(NEVEN))
    print("  Nemes (odd or even)     : %d" % len(NEM))
    print("  Choi-irregular          : %d  %s" % (len(CHOI), sorted(CHOI)))
    print("  exclusively Choi        : %s" % sorted(CHOI - KUM - NEM))
    print("  Choi & Kummer = %d (independence null %.2f)" % (len(CHOI & KUM), len(CHOI) * len(KUM) / N))
    print("  Choi & Nemes  = %d (independence null %.2f)" % (len(CHOI & NEM), len(CHOI) * len(NEM) / N))
    print("  Kummer & Nemes = %d" % len(KUM & NEM))
    print("  triple K & N & C: %s" % sorted(CHOI & KUM & NEM))
    print("  first drops:", [(p, rec[p]["first_drop"], rec[p]["onset"]) for p in sorted(CHOI)])
    print("  onset (p-3)/2 check:", all(rec[p]["onset"] == (p - 3) // 2 for p in CHOI))
    print("2x2x2x2 table (Kummer, Nemes-odd, Nemes-even, Choi):")
    tab = {}
    for bits in product([0, 1], repeat=4):
        mem = [p for p in primes if ((p in KUM) == bool(bits[0])) and ((p in NODD) == bool(bits[1]))
               and ((p in NEVEN) == bool(bits[2])) and ((p in CHOI) == bool(bits[3]))]
        tab["".join(str(b) for b in bits)] = mem
        print("   %s : %3d  %s" % ("".join(str(b) for b in bits), len(mem), mem))
    with open("numerics/_census_p%d_K%d.json" % (P_MAX, K), "w", encoding="utf-8") as fh:
        json.dump(dict(P_MAX=P_MAX, K=K, primes=primes, table=tab,
                       choi={str(p): dict(onset=rec[p]["onset"], first_drop=rec[p]["first_drop"],
                                          drops=rec[p]["drops"], maxv=rec[p]["maxv"]) for p in CHOI},
                       nemes_odd={str(p): rec[p]["nodd"] for p in NODD},
                       nemes_even={str(p): rec[p]["neven"] for p in NEVEN},
                       kummer={str(p): rec[p]["kummer"] for p in KUM}), fh)
    print("total time %.0fs" % (time.time() - t0))


if __name__ == "__main__":
    main()
