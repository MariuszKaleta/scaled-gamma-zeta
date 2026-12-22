#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
verify/audit_cas/v01_residues.py  (v01)

Numerical (mpmath) and symbolic (sympy) verification of the residue claim in
Theorem thm:C0-tetra (ch1_master.tex, proof), namely

    Res_{s=-n} gstar(s) = i / (2*pi*gstar(n)),
    "from Res_{s=-n} Gamma(s) = (-1)^n/n! and
     (-n)^{n+1/2} = (-1)^n i n^{n+1/2} on the upper lip",

with  gstar(s) := Gamma(1+s) e^s / (sqrt(2*pi) s^{s+1/2})     (eq:C0-tetra)
              =  Gamma(s) e^s s^{1/2-s} / sqrt(2*pi)          (eq:gstar)

A competing "preliminary analytic estimate" from the audit claims instead

    Res_{s=-n} gstar(s) = - i e^{-n} n^{-n+1/2} / ((n-1)! sqrt(2*pi))  (upper lip),
    with the opposite sign on the lower lip.

Method
------
gstar(s) = A(s) * Gamma(1+s),  A(s) = e^s / (sqrt(2*pi) s^{s+1/2}) analytic and
nonzero near s = -n on a fixed branch of Log.  The pole at s = -n is simple, and

    Res = lim_{s->-n} (s+n) gstar(s) = A(-n) * Res_{s=-n} Gamma(1+s)
        = A(-n) * (-1)^{n-1} / (n-1)!.

Upper lip:  arg s -> +pi  (s = -n + i*eta),  Log s = log(n) + i*pi.
Lower lip:  arg s -> -pi  (s = -n - i*eta),  Log s = log(n) - i*pi.

NOTE.  The two lips are DIFFERENT branches of s^{s+1/2}: their ratio at s = -n
tends to exp(2*pi*i*(s+1/2)) -> exp(i*pi) = -1.  Hence the two boundary residues
are opposite (conjugates of each other), and the symmetric "jump" estimator
    R_jump = (i*eta/2) * ( gstar(-n+i*eta) - gstar(-n-i*eta) )
returns  Re(Res_upper) ~ 0  instead of the residue: it is NOT a valid estimator for
this function (it would be one for a function meromorphic across the axis).
It is nevertheless computed below, as requested, and reported.
The valid estimators are the one-sided ones  R = (s+n) * gstar(s)  on each lip.
"""

import inspect
from pathlib import Path


def _import_or_install(name):
    try:
        return __import__(name)
    except ImportError:
        import subprocess
        import sys
        subprocess.check_call([sys.executable, "-m", "pip", "install", name])
        return __import__(name)


mpmath = _import_or_install("mpmath")
try:
    import sympy as sp
    HAVE_SYMPY = True
except Exception:          # pragma: no cover
    sp = None
    HAVE_SYMPY = False

from mpmath import mp

mp.dps = 30
I = mpmath.mpc(0, 1)
SQRT2PI = mp.sqrt(2 * mp.pi)

OUT = []


def P(txt=""):
    OUT.append(txt)
    print(txt)


def fz(z, nd=22):
    """Format a complex mp number compactly."""
    z = mpmath.mpc(z)
    im = mp.nstr(abs(z.imag), nd)
    return f"({mp.nstr(z.real, nd)} {'+' if z.imag >= 0 else '-'} {im}j)".replace(" ", "")


def gstar(s):
    s = mpmath.mpc(s)
    return mp.gamma(1 + s) * mp.exp(s) / (SQRT2PI * s ** (s + mp.mpf("0.5")))


def gstar_real(n):
    """gstar(n) for a positive integer n (real, via Gamma(s) e^s s^{1/2-s})."""
    n = mp.mpf(n)
    return mp.gamma(n) * mp.exp(n) * n ** (mp.mpf("0.5") - n) / SQRT2PI


def rel(a, b):
    b = mpmath.mpc(b)
    if abs(b) == 0:
        return mp.nan
    return abs(mpmath.mpc(a) - b) / abs(b)


def cand_paper(n):
    """(i) the paper's closed form  i/(2*pi*gstar(n))."""
    return I / (2 * mp.pi * gstar_real(n))


def cand_est(n):
    """(ii) the audit's preliminary estimate, upper lip."""
    n = mp.mpf(n)
    return -I * mp.exp(-n) * n ** (-n + mp.mpf("0.5")) / (mp.factorial(n - 1) * SQRT2PI)


def cand_derived(n):
    """Closed form derived symbolically below (upper lip)."""
    n = mp.mpf(n)
    return I * mp.exp(-n) * n ** (n - mp.mpf("0.5")) / (mp.factorial(n - 1) * SQRT2PI)


# =============================================================================
P("=" * 100)
P("verify/audit_cas/v01_residues.py  --  residue of gstar(s) at s = -n  (numerical + symbolic)")
P("=" * 100)
P(f"mpmath {mpmath.__version__}, dps = {mp.dps};  sympy "
  f"{sp.__version__ if HAVE_SYMPY else 'NOT AVAILABLE (symbolic part skipped)'}")

P("")
P("[1] Statement audited (quoted from ch1_master.tex)")
P("-" * 100)
P("  Theorem thm:C0-tetra (l. 590): '... has simple poles at s=-n (n>=1) with residues")
P("     Res_{s=-n} Yo(1/s) = - i/(2*pi*gstar(n)) -> -i/(2*pi).'")
P("  Proof (l. 594): 'At s=-n, Q(1-n,-n)=0 gives 2Q-1 = -1, and")
P("     Res_{s=-n} gstar(s) = i/(2*pi*gstar(n)), from Res_{s=-n} Gamma(s) = (-1)^n/n!")
P("     and (-n)^{n+1/2} = (-1)^n i n^{n+1/2} on the upper lip.'")
P("  Definition (l. 25-26, eq:gstar): gstar(s) := e^s s^{1/2-s} Gamma(s)/sqrt(2*pi);")
P("  equivalently (l. 580-582) gstar(s) = C_0(s) Gamma(1+s), C_0(s) = e^s/(sqrt(2*pi) s^{s+1/2}).")
P("  Competing preliminary estimate of the audit:")
P("     Res_{s=-n} gstar(s) = - i e^{-n} n^{-n+1/2} / ((n-1)! sqrt(2*pi))  (upper lip),")
P("     opposite sign on the lower lip.")

# =============================================================================
P("")
P("[2] NUMERICAL RESIDUES (principal branch of s**(s+1/2); mpmath)")
P("-" * 100)
P("  One-sided (valid):  R_up = (s+n)*gstar(-n+i*eta),  R_dn = (s+n)*gstar(-n-i*eta).")
P("  Symmetric jump (INVALID here, see docstring): R_jump = (i*eta/2)*(g(-n+i eta)-g(-n-i eta)).")
P("  |dR_up|/|R_up| is the relative change when eta -> eta/100 (expect O(eta)).")
P("")

numerics = {}
for n in (1, 2, 3):
    gn = gstar_real(n)
    P(f"  n = {n}:  gstar(n) = {mp.nstr(gn, 25)}")
    P(f"  {'eta':<8} {'R_up = (s+n)g(-n+i eta)':<46} {'R_dn = (s+n)g(-n-i eta)':<46} {'R_jump':<30} {'|dR_up|/|R_up|':<14}")
    prev = None
    numerics[n] = {}
    for eta in (mp.mpf("1e-6"), mp.mpf("1e-8"), mp.mpf("1e-10")):
        su = -n + I * eta
        sd = -n - I * eta
        gu, gd = gstar(su), gstar(sd)
        R_up = (su + n) * gu
        R_dn = (sd + n) * gd
        R_jump = (I * eta / 2) * (gu - gd)
        d = rel(R_up, prev) if prev is not None else mp.nan
        P(f"  {mp.nstr(eta, 3):<8} {fz(R_up):<46} {fz(R_dn):<46} {fz(R_jump):<30} {mp.nstr(d, 4):<14}")
        numerics[n][eta] = (R_up, R_dn, R_jump)
        prev = R_up
    P("")

# =============================================================================
P("[3] COMPARISON WITH THE CANDIDATE CLOSED FORMS (eta = 1e-10)")
P("-" * 100)
P("  (i)  C_paper   =  i/(2*pi*gstar(n))                                      [paper]")
P("  (ii) C_est     = -i e^{-n} n^{-n+1/2}/((n-1)! sqrt(2*pi))               [audit estimate, upper lip]")
P("       -C_est    =  opposite sign                                          [audit estimate, lower lip]")
P("  (iii)C_derived =  i e^{-n} n^{n-1/2}/((n-1)! sqrt(2*pi))                 [symbolic derivation, see [4]]")
P("       and  |C_derived - C_paper|/|C_paper| is printed to confirm C_derived = C_paper.")
P("")
for n in (1, 2, 3):
    eta = mp.mpf("1e-10")
    R_up, R_dn, R_jump = numerics[n][eta]
    c_p, c_e, c_d = cand_paper(n), cand_est(n), cand_derived(n)
    P(f"  n = {n}")
    P(f"    C_paper   = {fz(c_p)}")
    P(f"    C_est     = {fz(c_e)}")
    P(f"    C_derived = {fz(c_d)}    |C_derived-C_paper|/|C_paper| = {mp.nstr(rel(c_d, c_p), 5)}")
    P(f"    {'':<12}{'vs C_paper':<16}{'vs C_est':<16}{'vs -C_est':<16}{'vs C_derived':<16}")
    for lab, R in (("R_up", R_up), ("R_dn", R_dn), ("R_jump", R_jump)):
        P(f"    {lab:<12}{mp.nstr(rel(R, c_p), 4):<16}{mp.nstr(rel(R, c_e), 4):<16}"
          f"{mp.nstr(rel(R, -c_e), 4):<16}{mp.nstr(rel(R, c_d), 4):<16}")
    P("")

# auxiliary claim of the proof: (-n)^{n+1/2} = (-1)^n i n^{n+1/2} (upper lip = principal value)
P("  Auxiliary identity of the proof, (-n)^{n+1/2} = (-1)^n i n^{n+1/2} (principal value):")
for n in (1, 2, 3):
    n_ = mp.mpf(n)
    lhs = (-n_) ** (n_ + mp.mpf("0.5"))
    rhs = (-1) ** n * I * n_ ** (n_ + mp.mpf("0.5"))
    P(f"    n = {n}:  lhs = {fz(lhs)},  rhs = {fz(rhs)},  rel.diff = {mp.nstr(rel(lhs, rhs), 3)}")
P("")

# =============================================================================
if HAVE_SYMPY:
    P("[4] SYMBOLIC DERIVATION (sympy)")
    P("-" * 100)
    P("  Write s = -n + w, so that -s = n - w > 0 near w = 0 and")
    P("     upper lip:  Log s = log(n-w) + I*pi      lower lip:  Log s = log(n-w) - I*pi")
    P("     gstar(-n+w) = e^{-n+w}/sqrt(2*pi) * exp(-(w+1/2-n)*Log s) * Gamma(1-n+w).")
    P("  Exact identity Gamma(1+w) = w(w-1)...(w-m) Gamma(w-m)  =>  residue of Gamma(w-m) at w=0")
    P("  is (-1)^m/m!.  The analytic factor is evaluated at w = 0.")
    w = sp.symbols("w")
    res_sym = {}
    for nc in (1, 2, 3, 4):
        m = nc - 1
        # exact identity check (numerical, symbolic structure)
        ident = sp.gamma(1 + w) - w * sp.prod([w - j for j in range(1, m + 1)]) * sp.gamma(w - m)
        chk = complex(ident.subs(w, sp.Rational(3, 10)).evalf(30))
        # residue of Gamma(w-m) at w = 0 via the rational factorisation
        Gm = sp.gamma(1 + w) / (w * sp.prod([w - j for j in range(1, m + 1)]))
        res_G = sp.simplify(sp.residue(Gm, w, 0))
        res_G_ref = sp.Integer((-1) ** m) / sp.factorial(m)
        res_sym[nc] = {}
        for lip, sgn in (("upper", 1), ("lower", -1)):
            A = sp.exp(-nc + w) / sp.sqrt(2 * sp.pi) * sp.exp(-(w + sp.Rational(1, 2) - nc)
                                                             * (sp.log(nc - w) + sgn * sp.I * sp.pi))
            A0 = sp.simplify(A.subs(w, 0))
            R = sp.simplify(A0 * res_G)
            R = sp.simplify(sp.expand_complex(R))
            # comparison with i/(2 pi gstar(n)), gstar(n) = e^n n^{1/2-n} (n-1)!/sqrt(2 pi)
            gn = sp.exp(nc) * nc ** (sp.Rational(1, 2) - nc) * sp.factorial(nc - 1) / sp.sqrt(2 * sp.pi)
            C_paper = sp.I / (2 * sp.pi * gn)
            C_der = sp.I * sp.exp(-nc) * nc ** (nc - sp.Rational(1, 2)) / (sp.factorial(nc - 1) * sp.sqrt(2 * sp.pi))
            diff_paper = sp.simplify(sp.expand_complex(R - C_paper))
            diff_der = sp.simplify(sp.expand_complex(R - C_der))
            res_sym[nc][lip] = R
            P(f"  n = {nc}, {lip} lip:  Res = {R}")
            P(f"      identity Gamma(1+w) = w..(w-m) Gamma(w-m) check at w=0.3: |diff| = {abs(chk):.2e}")
            P(f"      Res Gamma(w-m) = {res_G}  (expected (-1)^m/m! = {res_G_ref}: "
              f"{'OK' if sp.simplify(res_G - res_G_ref) == 0 else 'MISMATCH'})")
            P(f"      |Res - i/(2 pi gstar(n))| simplifies to {diff_paper};   "
              f"|Res - C_derived| simplifies to {diff_der}")
        P(f"      Res_upper + Res_lower = {sp.simplify(res_sym[nc]['upper'] + res_sym[nc]['lower'])}  (conjugate lips)")
        P("")
    P("  General-n closed form (from the derivation):")
    P("     Res_{s=-n} gstar(s)|upper = e^{-n} exp((n-1/2)(log n + I*pi)) (-1)^{n-1}/(n-1)!/sqrt(2*pi)")
    P("                              = i e^{-n} n^{n-1/2} / (sqrt(2*pi) (n-1)!) = i/(2 pi gstar(n)),")
    P("     since exp(i pi (n-1/2)) = (-1)^n (-i) = (-1)^{n+1} i and (-1)^{n+1}(-1)^{n-1} = 1.")
    P("     Lower lip: exp(-i pi (n-1/2)) = (-1)^n i, giving the opposite sign.")
    P("     Numerical check of the general closed form i e^{-n} n^{n-1/2}/(sqrt(2 pi)(n-1)!) against")
    P("     one-sided residues at eta = 1e-10:")
    for n in range(1, 9):
        eta = mp.mpf("1e-10")
        R_up = (I * eta) * gstar(-n + I * eta)
        P(f"       n = {n}:  R_up = {fz(R_up, 16)},  C_derived = {fz(cand_derived(n), 16)},  rel.diff = {mp.nstr(rel(R_up, cand_derived(n)), 3)}")
    P("")

# =============================================================================
P("[5] BONUS: the residue of Yo(1/s) = gstar(s)(2Q(1+s,s)-1) stated in the theorem")
P("-" * 100)
try:
    t = mp.gammainc(3, 1, mp.inf)
    unreg = 5 * mp.exp(-1)
    sig = inspect.signature(mp.gammainc)
    P(f"  mpmath.gammainc signature: {sig}")
    if "regularized" in sig.parameters:
        def Q(a, x):
            return mp.gammainc(a, x, mp.inf, regularized=True)
    else:
        def Q(a, x):
            return mp.gammainc(a, x, mp.inf) / mp.gamma(a)
    P(f"  self-check Q(3,1) = {mp.nstr(Q(3, 1), 20)}  (expected 5e^-1/2 = {mp.nstr(unreg / 2, 20)})")
    for n in (1, 2, 3):
        gn = gstar_real(n)
        P(f"  n = {n}:  claimed Res Yo(1/s) = -i/(2 pi gstar(n)) = {fz(-I / (2 * mp.pi * gn))}")
        for eta in (mp.mpf("1e-6"), mp.mpf("1e-8")):
            s = -n + I * eta
            q = Q(1 + s, s)
            Yo = gstar(s) * (2 * q - 1)
            RYo = (s + n) * Yo
            P(f"    eta = {mp.nstr(eta, 3)}:  2Q-1 = {fz(2 * q - 1, 14)},  Res Yo = {fz(RYo)},  "
              f"rel.diff vs claim = {mp.nstr(rel(RYo, -I / (2 * mp.pi * gn)), 3)}")
except Exception as e:  # pragma: no cover
    P(f"  Q(a,x) could not be evaluated by mpmath for these arguments: {type(e).__name__}: {e}")
P("")

# =============================================================================
P("[6] CONCLUSION")
P("-" * 100)
for n in (1, 2, 3):
    R_up, R_dn, R_jump = numerics[n][mp.mpf("1e-10")]
    c_p, c_e = cand_paper(n), cand_est(n)
    P(f"  n = {n}:  R_up = {fz(R_up)}")
    P(f"           matches  i/(2 pi gstar(n))                (rel.diff {mp.nstr(rel(R_up, c_p), 3)})")
    P(f"           vs audit estimate  -i e^-n n^(-n+1/2)/...  (rel.diff {mp.nstr(rel(R_up, c_e), 3)})")
    P(f"           and its negative (rel.diff {mp.nstr(rel(R_up, -c_e), 3)})")
    P(f"           R_dn = {fz(R_dn)} = conjugate of R_up;  R_jump = {fz(R_jump)} ~ 0 (estimator not applicable)")
P("  The paper's formula Res_{s=-n} gstar(s) = i/(2 pi gstar(n)) on the upper lip is CORRECT;")
P("  the audit's preliminary estimate has the wrong sign and the wrong power of n")
P("  (it amounts to using s^{s+1/2} instead of its reciprocal; n^{-n+1/2} should read n^{n-1/2}).")
P("  No correction of the paper is needed.")

report_path = Path(__file__).resolve().parent / "v01_residues.txt"
report_path.write_text("\n".join(OUT) + "\n", encoding="utf-8")
print(f"\n[report written to {report_path}]")
