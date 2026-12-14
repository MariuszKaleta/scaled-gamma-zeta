# AGENTS.md - ZetaProofV2 Project

This is a mathematical research project studying Extended Gamma Functions and their relations to Lambert W and Riemann Zeta functions.

## Project Structure

```
├── Title_Page.md          # Front matter / title page for the manuscript
├── 01_Introduction.md     # Introduction and motivation
├── 02_Ye_Function.md      # The even extension function Y_e(z)
├── 03_Y_Function.md       # The full extension function Y(z)
├── 04_Yo_Function.md      # The odd extension function Y_o(z)
├── 05_Resolvent_Lift.md    # Ch. 5  resolvent lift Y_Res(t) and its odd-sector dual
├── 06_Zeta_Connections.md # Ch. 6  connections to Riemann zeta (polylog, key identity, zeta relations)
├── 07_Hankel_Contour.md   # Ch. 7  half-zeta Hankel contour for Y_o, bilateral identity, the base object F
├── 08_Product_Formula_F.md # Ch. 8  product formula for F(z): zeros, Hadamard product, asymptotics (legacy Section 5B)
├── 09_LogF_Analytic_Structure.md # Ch. 9  analytic structure of Log F (purity theorem, tower collapse, domain of purity)
├── 10_Ye_Cancelation.md   # Ch. 10  Ye cancellation: partial-fraction, Hankel/mirror routes, continuous index
├── 11_Ye_Injection_AbelPlana.md # Ch. 11  Ye injection: Gamma* back into Abel–Plana (Lambert-W form, zeta_*(1/2), Binet moments, Bose slot of 2.6.5, B_k = o(k!))
├── 13_Ladder_Critical_Line.md # Ch. 12  half-integer zeta-ladder and the critical line (former 5B.17)
├── 14_Open_Problems.md    # open problems and conjectures
├── 15_References.md       # references and appendix
├── A2_HalfZeta_Cancelation.md # Appendix A2  a-deformed fractional-integral chain
├── [ARCHIVED, in Thrash/ with prefix X_] X_Hankel_Summation_by_Parts.md (7B), X_Summation_by_Parts.md (8B),
│   08C_Ramanujan_Mellin_Route.md, 08D_Parabolic_Cylinder_Route.md, X_Paris_Split_and_IBP.md (9),
│   X_G_Body_Theorems.md (15), 07_Closed_Form_Summation_full_archive.md
├── [PromiseWay/] A1_Regularization.md # Appendix A1: regularization of bilateral series; plus former ch. 10-19
├── numerics/              # Numerical verification scripts
│   ├── ch07_T1T7_x_PathAF_matrix.wl    # v1: T×Path matrix (T2/T3 formulas WRONG)
│   ├── ch07_T1T7_x_PathAF_matrix_v2.wl # v2: truncation sweep, Borel, Abel
│   ├── ch07_T1T7_x_PathAF_matrix_v3.wl # v3: gap ID, T2B vs T7B, resurgence
│   ├── ch07_T1T7_x_PathAF_matrix_v4.wl # v4: ISC, PolyLog bilateral, modified Borel
│   ├── ch07_T1T7_x_PathAF_matrix_v5.wl # v5: T2/T3 formula fix, sign check, Θ₁ identity
│   ├── ch07_T1T7_x_PathAF_matrix_v6.wl # v6: bilateral at transform level (F_n^B/E/D)
│   ├── ch07_T1T7_x_PathAF_matrix_v7.wl # v7: Thm 7.14.1 double sum, Gamma reflection, S_m
│   ├── ch07_T1T7_x_PathAF_matrix_v8.wl # v8: S_m gap analysis, optimal truncation, Abel
│   ├── plan_execution_v1.py             # v1: Paris decomposition tests
│   ├── plan_execution_v2_fast.py        # v2: TB1_raw vs H*L+Qreg via GL
│   ├── plan_execution_v3_gl.py          # v3: Gauss-Legendre fix (failed for complex exponents)
│   ├── test_t0_selfdual.py              # Test t0 fixed point and Paris involution
│   ├── compute_B_split_t0.py            # B(s) computation (debug)
│   ├── compute_AB_analytic.py           # A(s), B(s) analytic decomposition
│   ├── test_identity_full.py            # Full Lambda identity test
│   ├── test_zero_condition.py           # Zero condition test at rho1
│   └── test_lambertW_Ye.py             # Lambert W integral test
├── 1_YEven.nb             # Mathematica: Y_e computations
├── 2_Y.nb                 # Mathematica: Y computations
├── 3_Yo.nb                # Mathematica: Y_o computations
├── 4_Zeta.nb              # Mathematica: Zeta connections
├── archived Hankel regularization notebooks # Mathematica: Hankel transform support
├── 6_Regularization.wl    # Mathematica: Regularization methods
└── Appendix.nb            # Mathematica: Additional properties
```

## Build/Test Commands

### Running .wl scripts (WolframScript)

WolframScript is available at:
```
& "C:\Program Files\Wolfram Research\Mathematica\13.0\wolframscript.exe" -file "numerics\script.wl"
```
Use timeout 300000ms (5 min) for numerical scripts. Run from workspace root.

### Mathematica Notebooks

To verify or extend computations:
1. Open `.nb` files in Wolfram Mathematica (version 13.0+)
2. Evaluate cells sequentially for reproducibility
3. Source files correspond to markdown sections:
   - `1_YEven.nb` → `02_Ye_Function.md`
   - `2_Y.nb` → `03_Y_Function.md`
   - `3_Yo.nb` → `04_Yo_Function.md`
   - `4_Zeta.nb` → `06_Zeta_Connections.md`
   - archived Hankel regularization notebooks → `Thrash/07_Closed_Form_Summation_full_archive.md`
   - `5_YRegularization.nb` → archived spectral decomposition notes outside the active main-line reading order
   - `6_Regularization.wl` → `A1_Regularization.md`

## Code Style Guidelines

### Markdown Documentation

**Structure:**
- Use numbered sections matching the table of contents
- Theorems, definitions, and propositions use bold labels: `**Theorem X.Y.**`
- Include proof sketches where applicable: `*Proof.* ... $\square$`
- Use `---` to separate major subsections

**Mathematical Notation:**
- Use LaTeX math mode: inline `$...$`, display `$$...$$`
- Standard notation:
  - Functions: $Y_e(z)$, $Y(z)$, $Y_o(z)$
  - Coefficients: $C[n]$ with brackets
  - Lambert W: $W(z)$ or `ProductLog` (Mathematica)
  - Riemann zeta: $\zeta(s)$
  - Gamma: $\Gamma(z)$
  - Hypergeometric: $U(a,b,z)$, ${}_1F_1(a,b,z)$

**Cross-references:**
- Link to other sections: `[Section 4.2](04_Yo_Function.md#43-integral-representations)`
- Link to theorems: `[Theorem 4.13](04_Yo_Function.md#48-hypergeometricu-representation)`
- Link to source notebooks: `*Source: 3_Yo.nb*`

### Mathematica Code

**Naming Conventions:**
- Functions: `Yo[z]`, `Ye[z]`, `Y[z]`
- Coefficients: `C[n]` with square brackets
- Inverse functions: `GoInv[z]` or `Go^(-1)[z]`
- Use descriptive names: `ExpIntegralEi`, `ProductLog`

**Structure in Notebooks:**
- Group related computations under section comments: `(* Section Name *)`
- Include derivation steps with equal signs showing transformations
- Document source of identities

**Key Functions:**
```mathematica
Yo[z] = Y[z] - Ye[z]
Ye[z] = 1/Sqrt[Pi] * Sum[C[2k] * Gamma[1/2+k] * (2z)^k, {k,0,Infinity}]
Ecal[z] = LambertInt[z] + Ssum[z]  (* even spectral function, formerly T1/T2 *)
Emobius[z] = Sum[mu[n] * Ecal[n^2 z], {n, 1, nmax}]  (* Mobius lift *)
ProductLog[z]  (* Lambert W function *)
HypergeometricU[1, 1, z]  (* Confluent hypergeometric *)
```

### Adding New Content

1. **New theorems/definitions:** Add to appropriate section markdown file
2. **New computations:** Add to corresponding `.nb` file, then document in markdown
3. **Cross-reference:** Link from markdown to source notebook
4. **Update TOC:** If adding new section, update `README.md`

## Mathematical Conventions

### The Coefficient Sequence C[n]

The coefficients $C[n]$ are central to all expansions:

**Recursive definition:**
$$C[0] = 1, \quad C[n] = \frac{n+1}{n+2}\left(\frac{C[n-1]}{n} - \sum_{k=1}^{n-1} \frac{C[k]C[n-k]}{k+1}\right)$$

**Explicit formula (Nemes 2013):**
$$C[n] = \frac{\sqrt{\pi}}{(-2)^{n/2}\Gamma\left(\frac{n}{2}+\frac{1}{2}\right)} \sum_{m=0}^{n} \sum_{r=0}^{m} \frac{\left(\frac{1}{2}\right)_{m+\frac{n}{2}}}{r!\, 2^{r-m-\frac{n}{2}}} \sum_{j=0}^{m-r} \frac{(-1)^{j+\frac{n}{2}} S_1(2m+n-2r-j,\, m-r-j)}{j!\,(2m+n-2r-j)!}$$

### Key Theorems to Reference

- **Theorem 4.13**: HypergeometricU representation of $Y_o(z)$ in `04_Yo_Function.md`
- **Theorem 6.6-6.14** (in `06_Zeta_Connections.md`): Zeta expansions and Hankel integral evaluations

## Important Notes

### Work in Progress

This material requires:
- Rigorous proofs with proper hypotheses
- Numerical verification
- Determination of convergence domains
- Peer review

### Source Attribution

When adding content from Mathematica notebooks:
1. Note the source: `*Source: X_Y.nb*`
2. Include line/reference if possible
3. Verify the derivation is complete
4. **Check for reference comments in .nb files** - look for `(* ... *)` comments containing author names, years, or paper titles

### Key References Found in Notebook Comments

The following references appear in Mathematica notebook comments:

| Reference | Notebook | Location |
|-----------|----------|----------|
| G. Nemes (2013), "An explicit formula for the coefficients in Laplace's method" | `1_YEven.nb` | Line 130-134 |
| D.J. Jeffrey and N. Murdoch (2017), "Stirling Numbers, Lambert W and the Gamma Function" | `1_YEven.nb`, `3_Yo.nb` | Lines 1620-1636, 598-617 |
| G. Nemes (2016), "The resurgence properties of the incomplete gamma function", I. Anal. Appl. (Singap.) | `2_Y.nb`, `3_Yo.nb` | Lines 1030-1040, 1888-1897 |

**Example of proper citation in markdown:**
```markdown
**Theorem 2.1 (Nemes 2013).** An explicit non-recursive formula:
$$C[n] = ...$$

*Source: 1_YEven.nb (line 130), citing G. Nemes, "An explicit formula for the coefficients in Laplace's method", 2013.*
```

### Consistency Checks

- Verify cross-references point to correct sections
- Ensure notation is consistent across files
- Check that theorem/definition numbers don't conflict
- When editing definitions, update all usages

## Common Tasks

### Adding a new integral representation

1. Compute/verify in appropriate `.nb` file
2. Add theorem to relevant `.md` section
3. Include derivation outline
4. Cross-reference from related sections

### Updating coefficient formulas

1. The coefficient sequence $C[n]$ is defined in `01_Introduction.md`
2. Computations are in all notebooks
3. Update in all relevant locations if definition changes

### Session Results 2026-07-28: Paris Decomposition of TB1 Verified

The Paris decomposition of TB1 (the Coth integral) was verified pointwise to $10^{-52}$.
Key results:

**Corrected formulas:**
- $H(s)=i[1-\zeta(2-s/2)-\zeta((3+s)/2)]$ (NOT involving $2\times$)
- $Q_{\rm reg}(s)=i[1-\zeta(2)-\zeta(3/2)](1/s+1/(1-s))$
- $TB1(s)=H(s)\Lambda(s)+Q_{\rm reg}(s)-RES(s)$
- $\text{DenomFactor}=\zeta(2-s/2)+\zeta((3+s)/2)$ (NOT $2\times$)

**Closed form for $J(\alpha)$:**
$$J(\alpha)=\int_0^\infty\coth(\pi x)[(1+ix)^\alpha-(1-ix)^\alpha]dx=i[1-2\zeta(-\alpha)],\quad\operatorname{Re}(\alpha)<-1$$
Verified to machine precision.

**Natural split point:** $t_0=1/\sqrt{2\pi}\approx0.39894$ (not $t=1$). This is the fixed point of the Paris duality $t\leftrightarrow1/(c^2t)$ and the boundary $|tc|=1$ where the power series and Laurent series for $S_j$ exchange convergence.

**Zero condition verified:** At $\rho_1=0.5+14.1347i$:
$$Y_eY_o(\rho_1)=-Rat(\rho_1)+i\,Q_{\rm reg}(\rho_1)-i\,RES(\rho_1)=-0.01241$$
with $\Lambda(\rho_1)\approx3.8\times10^{-39}$. At $s=0.5+15i$: $\Lambda(s)=6.3\times10^{-6}\neq0$.

**Negative results:**
- Lambert W integral representation of $Y_e$ does not simplify the problem (requires contour deformation, diverges on real axis)
- $B(s)$ and $A_{\rm reg}(s)$ cannot be integrated separately (catastrophic cancellation between power kernel and COMP terms)
- Python numerical integration of $Y_eY_o$ is too slow for $M>6$ (needs $M\sim200$ for $1.8\times10^{-6}$ precision)

**Remaining bottleneck:** $Y_eY_o$ integral requires $J\sim15$, $M\sim200$, best done in WolframScript.

*Source: `numerics/plan_execution_v1.py` through `test_zero_condition.py`*

### Session Results 2026-11-01: Structure of $T_{21}$ (cell `In[17]`) — one integral, not two

Documented in `07_Hankel_Contour.md` §7.4.7 (Lemmas 7.33.5-7.33.7, Prop. 7.33.8,
Cor. 7.33.9, Remark 7.33.10; equations (7.16o)-(7.16r)).

**Structural facts (all verified numerically):**
- `T21 = Tb + Ta` with `conj(gb) = ga` pointwise, so `T21 = 2 Re(Tb)` (exactly; `|Ta - conj(Tb)| = 0`).
  The two summands of (7.16m)/(7.16n) are NOT independent.
- `Tb(z;theta) = (1/sqrt(2 pi)) Int_0^{inf e^{i theta}} gb dt` is constant on each of `(-pi/4, pi/4)` and
  `(-3 pi/4, -pi/4)`. The ray `arg t = -pi/4` carries the DOUBLE poles `t_n = 1/(n b)` (Bose meets S, since
  `b/(2 pi i n) = 1/(n b)`); the ray `3 pi/4` carries the `Gamma*` cut and the `k<0` Bose poles. Note
  `t b < 0` only for `arg t = 3 pi/4` — there is **no** `Gamma*` cut on `arg t = -pi/4`.
- Residue (7.16p), with `Sreg_n = sum_{m!=n} n m^{-1/2}/(n-m)` and `h1(n) = -n ln n - 1/2 + n psi(1+n)`:
  `Res_{t_n} gb = -(e^{-z/n}/(2 n^{3/2} Gam*(n))) [(1 - z/n - sqrt(n) Sreg_n + h1(n))/n + i pi]`,
  so `Im Res_{t_n} gb = -(pi/2) n^{-3/2} e^{-z/n} Y_e(-1/n)`. Verified 3 ways (circle, complex central
  differences, closed form) to `1e-14`; `|Res_n| n^{3/2} -> pi/2`.
- Crossing (7.16q): `Tb(-pi/4+d) - Tb(-pi/4-d) = -(2 pi i/sqrt(2 pi)) Sum Res`, verified to `9e-7` relative.
- Split (7.16r): `Tb(0) = (1/sqrt(2 pi))[Int_0^c + Int_c^{c-i inf}] gb - (2 pi i/sqrt(2 pi)) Sum_{Re t_n > c} Res`,
  verified to `1e-18`...`1e-13` for `c = 2, 1, 0.3, 0.1, 0.01`. The UPPER vertical `c + i inf` diverges like
  `e^{+sqrt(pi) y}`; only the lower one exists. The split is residue-free (genuinely two-term) iff
  `c >= 1/(2 sqrt(pi)) = 0.2820947918...` (since `Re t_n = 1/(2 n sqrt(pi))`).

**Quadrature trap (cost two runs):** the lower ray cannot be integrated in `t`. There the Bose factor tends to
`-1` (on the upper ray it is exponentially small), exposing the accumulation of `S(-bt)` poles at `t=0`
(spacing `~ |b| |t|^2`, unbounded frequency). A fixed `t`-quadrature returns `6.3745-2.1375i` instead of
`6.38692-2.13810i` — an error of `1.2e-2` that is stable in `delta` and masquerades as convergence.
Use `u = b/t`: `Int_0^{inf e^{i theta}} gb dt = Int_0^{inf e^{i(pi/4-theta)}} (b/u^2) gb(b/u) du`.

**Arc check (new, `ch06_T21_arc.py`):** the fourth-quadrant closing arc decays like `e^{-sqrt(pi) R}` — measured
`1.1e-3, 3.7e-5, 3.2e-9, 1.9e-17, 1.1e-32` at `R = 3, 5, 10, 20, 40` — so it contributes nothing to (7.16r);
the same arc continued past `pi/2` diverges (`8.2e2, 1.9e6, 1.1e13`), which is the upper vertical seen along an arc.

**Other bugs found in session code (recorded so they do not return):**
- `1/(e^x-1) != -e^x/(1-e^x) = e^x/(e^x-1)`; the wrong form fires exactly for `arg t < -pi/4`.
- circle residue needs the factor `i` from `dt = i rho e^{i phi} dphi`.
- in a routine whose `core` omits the outer factor `n`, the zeta tail is `-n^k Z_k`, not `-n^(k+1) Z_k`.
- the residue-chain tail is NEGATIVE (`~ -pi/sqrt(N)`), so Richardson subtracts.

*Source: `numerics/ch06_T21_lib.py` (single source of truth), `ch06_T21_verify.py` (tests A-E),
`ch06_T21_final.py` (u=b/t evaluation + residue tails, numbers of the Prop. 7.33.8 table),
`ch06_T21_lower.py` (accuracy diagnostic for the lower ray).*

### Session Results 2026-11-01 (cont.): the abscissa `2` in `T12` is arbitrary — and a quadrature-free `T3`

Written up in `07_Hankel_Contour.md` §7.4.8 (Lemmas 7.33.11–7.33.13, Props. 7.33.14–7.33.15, equations
(7.16s)–(7.16w)). Scripts: `numerics/ch06_T12_abscissa.py` (series algebra + `T3`/`T3_naive`),
`ch06_T12_table.py`, `ch06_T12_naive.py`, `ch06_T12_tail.py`, `ch06_T12_Fcheck.py`.

**Answers.**
- **`2` in `2 + i y` may be replaced by any `c > 0`.** The strip `0 < Re s < c` is free of singularities:
  `S(s)` and `Gamma*(1/s)` have *the same* simple poles, `s = -1/n`, and the only other point is the `sqrt(s)`
  branch point at `s = 0`. So `c > 0` is the natural range, not a convenience (going to `Re s < 0` buys the
  `Y_e` cut bookkeeping of §7.4.5 instead of an integral).
- **The value is `c`-independent** (Lemma 7.33.13: rectangle + dominated convergence for `kappa_1`, and
  `int_(c) e^{sz} ds/i = 2 pi delta(z)` is `c`-independent for the constant part). Measured at fixed `Y0=12`:
  `|T3(2) - T3(1)| = 1.1e-12, 1.5e-13, 4.5e-12` at `z = 1, 3/2, 2` — pure quadrature noise, no trend in `c`.
  (A first run at `Y0=8` for the `c=2` column showed an apparent `3.5e-11`/`6.9e-11` drift at `z=3/2,2`; **that
  was the `Y0` difference, not `c`**. The `e^{cz}` growth belongs to the *truncated* line, (7.16u), which the exact
  scheme removes.)
- **The truncated line never converges**, so `NIntegrate` can only be returning the Abel limit:
  `T3 - T3^(Y) = -pi e^{cz} sin(Y z)/z + O(e^{cz} Y^{-1/2})` (Prop. 7.33.14). Measured at `z=1`:
  `err = +3.243, +11.03, +19.42` at `Y = 25, 100, 400` for `c=2` against prediction `+3.072, +11.75, +19.75`.
  **`c = 2` is the worst admissible choice** (amplitude `pi e^{cz}/z = 23.2` vs `8.54` at `c=1`); push `c` small.
  The constant tail is `pi^2 e^{cz} delta(z) = pi^2 delta(z)`, i.e. nothing on `R_{>0}` — matches the §7.4.6 caveat.

**Exact evaluation (reusable recipe).** Put `kappa_1 = kappa + sqrt(pi/2)` (constant removed), expand in
`s^(-p) (ln s)^j`, `p in (1/2)Z_{>=0}`, `j >= 0`, and integrate each monomial by
`(1/2 pi i) int_(c) s^(-p) (ln s)^j e^{sz} ds = (-1)^j d^j/dp^j [ z^(p-1)/Gamma(p) ]` — then
`T3 = -sqrt(pi/2) [ 2 pi sum C_{p,j} G_{p,j} + (1/i) int_(c) e^{sz} R_D ds ]`, with `R_D = O(|s|^{-D-1/2} ln^D|s|)`
integrated on a short segment `[0, Y0]`. Leading terms of the expansion (all derived, none fitted):
`kappa_1 = zeta(3/2)/sqrt(2pi) s^{-1/2} - sqrt(pi/2) (ln s)/s - sqrt(pi/2)(1-gamma)/s + O(s^{-3/2} ln s)`;
constant term `= 0` (to `1e-27`), `C_{1/2,0} = 1.0421870`, `C_{1,1} = -1.2533141`, `C_{1,0} = -0.5298816`.
`D = 16` via `TDMAX`, `Y0 = 8..12`; the sum `sum_{p+j<=D}` is what must be sorted by `p` then `j`.

**Values (exact scheme, `D=16`, `Y0=12`).**
| `z` | `T3(z;2)` | `T3(z;1)` |
|---|---|---|
| 1 | `0.42478679599018` | `0.42478679598905` |
| 3/2 | `0.084202061433278` | `0.084202061433125` |
| 2 | `-0.010337348972368` | `-0.010337348967847` |

**Identity (7.16n) now confirmed without the notebook's quadrature**: `-(T21+T3)-F = -3.0e-13, +4.7e-13, +1.3e-12`
at `z = 1, 3/2, 2`. This is better than the notebook's own `2.7e-10`/`2.0e-11`/`4.0e-12`, and rests on no stated
`NIntegrate`. Caveat: the author's `T21 = -0.1868133887667889` and this chapter's `-0.1868133887814` differ by
`1.5e-11`, so `phi = -F - T21` inherits that.

**`F` anchors re-verified independently from Definition 5B.1** (`ch06_T12_Fcheck.py`, trapezoid + panel GL,
`x_max = 200`–`400`): `F(1) = -0.237973407207`, `F(3/2) = -0.015037523464`, `F(2) = 0.024948495414`, stable to
`1e-12`. The manuscript's values are correct.

**Warnings (do not repeat).**
- **`numerics/m20_t3_data.json` / `m20_consolidate.py`'s "T21ref" anchor `F(1) = -0.237952827542` is WRONG by
  `2.06e-5`** — truncation of the Definition 5B.1 integral. Do not quote it.
- In the log series, `s^{1/2}` has `p = -1/2` but `s^{-1/2}` has `p = +1/2` (this sign slip cost a debug cycle).
- `mp.gamma(0)` raises; use `1/Gamma(0) = 0` (the constant is a pure delta — in the derivation, not special-cased).
- The mid segment of `int_(c)` needs geometric splitting near `y ~ c` (the phase `p y/c` turns fastest there);
  without it the quadrature stalls at `1e-6` and *looks* converged.
- `numpy` here has no `np.trapezoid` (use `np.trapz`); `mpmath` has no `mp.calc_nodes` (use
  `numpy.polynomial.legendre.leggauss`).
- The notebook's `TG[z]` in `MainScripts/22_CleanTail.nb` is `Gamma[1+z] E^z/(Sqrt[2 Pi] z^(1/2+z))`, i.e.
  `Gamma*`, **not** `1/Gamma*`; the distinction changes the tail from a constant to `~1/s`.

### Session Results 2026-11-01 (cont., 2): the truncation criterion in (7.16w), and a tested 20-line snippet

Written up as **Remark 7.33.16** in `07_Hankel_Contour.md` §7.4.8 (no new equation tag; tags still 7.16a–7.16w,
$55$ unique, `$$` count even). Scripts: `numerics/ch06_T12_T3.wl` (Mathematica, self-contained, **this is the
deliverable**: definitions + demo, `T3[z,c,Dd,Y0]` with defaults `Dd=10, Y0=40`), `ch06_T12_snippet.wl` (the same
plus the sweep over `Dd`, `Y0`, `c`, `z`), `ch06_T12_img.wl` (image check), `ch06_T12_pcut.py` ($p\le D$ cut,
Python), `ch06_T12_diag.py` (remainder columns), `ch06_T12_simple_check.py` ($Y$-truncated two-term shortcut).

**Findings.**
- **Truncate in `p`, not in `p + j`.** The log series always has `j <= p + 1/2` (logs come only from
  `e^{(ln s)/s}`), so the cut `p + j <= D` of (7.16w) stops the power at `p ~ D/2` and `R_D` decays like a power of
  `D/2`. Measured at `c = 2` (`|R|` at `y = 2,3,5,10,20,40`):
  `p+j<=8` → `2.6e-3, 1.8e-3, 8.7e-4, 2.1e-4, 3.5e-5, 4.7e-6`;
  `p<=8` (72 terms) → `5.9e-5, 8.3e-6, 4.7e-7, 1.0e-8, 1.5e-10, 1.8e-12`;
  `p+j<=14` → `-, 7.4e-7, 2.2e-7, 1.8e-8, 7.5e-10, -`.
  `p <= D` is exactly what `Series[..., {t, 0, D}]` in `t = 1/s` produces, so nothing has to be re-derived.
- **Values (snippet, `D = 10`, `Y0 = 40`, geometric split at `y ~ c`).** `T3(1;3) = 0.424786795987958`,
  `T3(1;2) = 0.424786795988126`, `T3(1;1) = 0.424786795987872` — mutually `2.5e-13`, all `<= 2.1e-12` from the
  §7.4.8 table; `T3(3/2;2) = 0.084202061432616` (`-6.6e-13`), `T3(2;2) = -0.010337348970255` (`+2.1e-12`).
  `D = 8, Y0 = 30` → `0.4247867959768` (`-1.2e-11`). Below `c = 1` the implementation loses digits
  (`4.6e-10` at `c=1/2`, `6.1e-8` at `c=0.3`): Euler–Maclaurin `S` plus cancellation where the model is far from
  `kappa_1` at `|s|<1`. Quote `c >= 1`.
- **The cheap two-term shortcut converges only like `Y^{-1/2} ln Y`, not `Y^{-1}`** (the `s^{-3/2} ln s` term
  dominates the tail, not the `s^{-1}` one). Measured `z=1`: `0.4448` at `Y = 1e4` (`c=2`), `0.4321` (`c=1`),
  against `0.4248`. So "subtract the constant and `a0 s^{-1/2}`" is worth **two** digits, not five. My first
  message to the user claimed `Log[Y]/Y` — wrong; the two implementations agree to 10 digits on the `0.4448`.
- **The 3-term closed form, verified to `1e-40`:** `T3(model) = -sqrt(pi) Zeta(3/2)/sqrt(z) - pi^2 (ln z + gamma)
  + pi^2 (1 - gamma)` for the model `a0 s^{-1/2} - sq(pi/2) ln s / s - sq(pi/2)(1-gamma)/s`.

**Traps (each cost a debug cycle).**
- In the symbolic route the substitution order is critical: `/. Log[t] -> L` **must** come before `/. t -> u^2`.
  Otherwise `Log[u] = Log[t]/2` puts a factor `2^{-j}` in every log power and `T3` is shifted by a constant
  (measured `-8.136` at `z=1`, while `c`-independence still held to `1e-11` — the *shape* was right, the *constant*
  wrong). Equivalently, `img` would need a factor `2^{-j}`.
- `ch06_T12_abscissa.smul` hard-codes `if p + j > DMAX: continue`; patching `A.keep` alone is a **no-op** — the
  "new" run reproduced the old numbers exactly (40 monomials). Patch `A.smul` too.
- `D[z^(p-1)/Gamma[p], {p,j}] /. p -> P` works for `j <= 5` and agrees with
  `InverseLaplaceTransform[s^(-P) Log[s]^j, s, z]` to `1e-16..1e-21` (`P in {1/2,3/2,2,5/2,3}`, `z=1`).
  `InverseLaplaceTransform` on the whole `SeriesData` at once **fails** — do it per monomial
  (`ch06_T12_exact.wl` variant (C) died there; variant (B) died on `_?NumericQ` inside `NIntegrate` with
  `WorkingPrecision -> 30`; both superseded by the snippet).
- The mid segment needs the geometric subdivision at `y ~ c` (`{0, c/4, c/2, c, 2c, 4c, ...}`) for small `c`:
  `c = 0.3` gives `1.4e-6` without it and `6.1e-8` with it. Machine-precision `NIntegrate` caps the whole scheme
  at `~1e-12`; `Dd = 12` would need `WorkingPrecision`.
- `S_series` diverges for `|s| <= 1`, so a snippet that has only the series cannot go below `c = 1`; the
  Euler–Maclaurin branch (`S_direct`, `N0 = 400`) is what makes `c < 1` run at all.


### Critical Correction 2026-06-22: C(s) Convention Error in Session Code

The old session code (`ch07C_fix_theory_clean.wl`, `ch07C_IBP_zero_search_final_v2.wl`)
contained a **convention error** in the $\mathcal{C}(s)$ term. The code used
$-(i\pi^2/8)\cdot$Cdsum in the identity, but:

- For $s=1/2+it$, the kernel $g(1/n,s)$ is **purely real**
- Therefore $\mathcal{C}_{\text{res}}(s) = 2i\sum g(1/n)/n^2$ is **purely imaginary**
- Therefore $-(i\pi^2/8)\mathcal{C}_{\text{res}} = (\pi^2/4)\sum g/n^2$ is **purely real**

The old `Cdsum` gave a purely imaginary contribution where the correct one is real.
**Fix:** Replace $-(i\pi^2/8)\cdot$Cdsum with $(\pi^2/4)\sum g(1/n)/n^2 - (i\pi^2/8)\mathcal{C}_{\text{ess}}$.

The **w-circle transform** gives the correct $\mathcal{C}(s)$:
$$\mathcal{C}(s) = -\oint_{|w-1/2|=1/2} \cot(\pi/w)\,g(w,s)\,dw$$
where $g(w,s) = \frac12\sum_j[E_{1-s/2}(j^2\pi w) + E_{(1+s)/2}(j^2\pi w)]$.

Numerical verification: **6-14$\times$ improvement** at zeta zeros after correction.
*Source: `numerics/ch07C_zero_search_final_POPRAWIONY.wl`*

### Critical Finding 2026-06-15: Zeta Zero Frequency Detection Works

The explicit formula for $\mathcal{E}_\mu(z)$ (Chapter 13/16) produces individual zeta zero
terms $c_\rho z^{-\rho/2}$ that oscillate in $u = \log z$ with **angular frequency** 
$\omega_n = \gamma_n/2$ rad per unit $\log z$. 

**IMPORTANT FREQUENCY CONVENTION:** When doing Lomb-Scargle or spectral analysis on 
$\text{amp}(u) = |c| \cdot \cos(\gamma_n/2 \cdot u + \phi)$, use the **angular frequency** 
directly (not Hz). The oscillation $f$ in cycles per unit $\log z$ is $f = \gamma_n/(4\pi)$,
but the Mathematica/Python scripts in this project use **angular frequency** $\omega = \gamma_n/2$.

All 10 tested zeros were detected with < 0.2% error ($\gamma_n/2$ matched). The coefficient
$|c_n|$ decays super-exponentially: $|c_1| \approx 3.5\times 10^{-3}$, $|c_2| \approx 2.5\times 10^{-5}$,
$|c_{10}| \approx 6.8\times 10^{-15}$. This rapid decay limits direct detection from the total
sum to the first ~5 zeros.

See `numerics/CA_zeta_spectroscopy_results_2026-06-15.md` and 
`numerics/ch17_zeta_zero_spectroscopy_v2.py`.

### Problem 13.24 — C[s] Analytic Continuation (added 2026-06-15)

The contour representation of C[n] (Remark 12.14.4, Corollary 5.13e) works **only for integer n**. 
For complex s, the integral is delta-dependent — NOT a valid analytic continuation.
See `14_Open_Problems.md#problem-1324-analytic-continuation-of-cs-via-mellin-barnes`.
Mellin-Barnes approach via M(s) = 1/2 Gamma(s)^2 ∫₀¹ G_e(t)^{-s} dt is the correct framework.

### Session Results 2026-11-01: the Gamma*-defect is a translation, not a density

Written up in `07_Hankel_Contour.md` §7.5.1-7.5.2 (new) and a dated remark at the end of §7.4.5.
Scripts: `numerics/ch06_coverage_mellin_zeta.wl`, `numerics/ch06_F_zero_density.wl`
(reuses the evaluators of `numerics/ch06_coverage_F_plot.wl`).

**Negative results (do not retry).**
- Mellin readout `zeta(1/2+it) = [c Gamma(1-it)]^{-1} Int_0^inf z^{-it} Ftilde dz` is Thm 7.17 in
  another notation. It works to <1e-20 at t=1,5 and 1.3e-15 at t=10.5, but the conditioning factor is
  |c Gamma(1-it)| ~ Sqrt[2 Pi t] e^{-Pi t/2} (8.45e-9 at t=14.1347, 1.9e-19 at t=30), so the integral
  must be known to absolute 8.5e-23 at t=14 and 1.9e-33 at t=30 against an O(1) integrand. Dies at t~25.
- The functional equation is diagonal in i (`zeta(1/2-i) = Pi^{-i} Gamma(1/4+i/2)/Gamma(1/4-i/2) zeta(1/2+i)`),
  so it cannot couple the two tails of the ladder; the only merger is Poisson/Mellin, and what it produces
  is the Gamma*-defect (7.16j), i.e. Stirling data.

**Positive results.**
- Thm 7.18 sharpened: `z_n(F) = (Pi/4)(n+1/2)^2 - 1/12 + O(1/z_n)`, the residual measured as
  `0.0180/z_n` (better than the O(1/n) promised). Numerically: shift -0.0695426 (n=1), -0.0829463 (n=8),
  -0.0831668 (n=12), -0.0832414 (n=16), -0.0833278 (n=64, z=3267).
- Prop. 7.18.1, eq. (7.18a): F(z) = 2c Sqrt[Pi/z] e^{-2 Sqrt[Pi z]}[cos 2Sqrt[Pi z]
  - (1/12) Sqrt[2Pi/z] cos(2Sqrt[Pi z] - Pi/4)] + O(z^{-1} e^{-2Sqrt[Pi z]}). The defect enters only as a
  multiplicative amplitude of relative size Sqrt[Pi]/(12 Sqrt[z]); the zeros are zeros of a cosine in
  theta = 2 Sqrt[Pi z].
- Counting function unchanged: the zero sequences interlace, `z_n(F) < z_n(Ftilde) < z_{n+1}(F)`,
  so `N_F(T) - N_Ftilde(T)` is 0 or 1 and equals 1 only on `(z_n(F), z_n(Ftilde))`; it is 0 at
  T = 50,200,800,1500,3000 and the exceptional set has relative measure 1.6e-3 at T~3267 -> 0.
  Spacing: `s_n(F) - s_n(Ftilde) = O(z^{-1})` (ratio to the shift 2.5e-6 at z=2875).

**Numerics lessons.** F = FH - FK is a difference of two O(Pi^2/Sqrt[2z]) blocks while F ~ e^{-2Sqrt[Pi z]}:
(F3) needs wp ~ 45 at z=120 and fails beyond. Use Abel-Plana (F4) for z>20 -- no cancellation, all terms
O(e^{-z}); the two evaluators agree to 5e-17 relative at z=1.5 and 1.3e-9 at z=40. Zero-finding: bisection
in +-0.35 spacing around (Pi/4)(n+1/2)^2 - 1/12, 46 halvings.

### Session Results 2026-11-01 (cont., 3): rational moments of $F_H$, and what a lifted family $\sum A_n\mathcal F_{B_n}(\lambda_nz)$ can do

Written up in `08_Product_Formula_F.md` as **§5B.18.4–5B.18.5** (Prop. 5B.18.4, Cor. 5B.18.5,
eq. (5B.18a)) and **§5B.7.1** (Prop. 5B.13.1). Scripts: `numerics/ch08_FH_explicit_formula_v2_2026-11-01.py`
(+ the earlier v1, whose sympy block is superseded), `ch08_zeros_defect_product_2026-11-01.py`.

**Rational moments.** $M_m=\sum_n a_nn^{-m}$ with $a_n=n^{n-1}e^{-n}/n!$:
$M_0..M_5 = 1,\ \tfrac12,\ \tfrac5{12},\ \tfrac7{18},\ \tfrac{1631}{4320},\ \tfrac{96547}{259200}$,
each verified to **20 digits with zero residual** ($n\le20000$ + Hurwitz tail of (5B.18a), dps 30).
Reason: $\sum a_nx^n=T(x)$ is the tree function ($T=xe^T$, $T(1/e)=1$), and $m$-fold $\int_0^x dt/t$
with $t=Te^{-T}$, $dt/t=(1-T)dT/T$ gives a polynomial integral in $T$ on $[0,1]$ — hence rational.
**The Stirling ladder (5B.18a) is asymptotic, not exact**: 8 terms give $M_0=0.9969$ ($0.3\%$ off). Do not
quote the ladder as the value.

**Newton sums.** Exact Hadamard algebra from the rational $M_m$:
$N_1=0$, $N_2=-\tfrac16$, $N_3=\tfrac1{144}$, $N_4=\tfrac{199}{25920}$, $N_5=-\tfrac{4703}{6220800}$.
$N_1=0$ is $B=-\tfrac12=-M_1$ of Thm 5B.18.3, i.e. $\sum_\zeta1/\zeta=0$ in the Hadamard sense, even though
the zeros are not symmetric. Measured from 16 pairs (multi-start Newton, $|F_H|<10^{-12}\pi^2$, Im$\le220$,
runtime 1776 s): $N_3$ to $1.3\cdot10^{-4}$, $N_4$ to $1.7\cdot10^{-5}$, $N_2$ only to $2.3\%$. The improvement
with $m$ is exactly the signature of a *fixed* missing far tail ($|\zeta|^{-m}$ suppresses it): deficit
$-3.9\cdot10^{-3}$ in $N_2$ but $+9\cdot10^{-7}$ in $N_3$. So quote the exact values; the zeros are a check
at $10^{-4}$ for $m\ge3$ only.

**Truncation error of the ladder (5B.18a) is $m$-independent.** With $j\le7$ all $M_m$ come out with the same
absolute error $7.65\ldots7.66\cdot10^{-5}$, because for $j\ge8$ one has $\zeta(\tfrac32+j+m)=1+O(10^{-4})$,
so the omitted tail is just $\sum_{j\ge8}s_j$. Subtracting that single constant (= Borel-resumming the tail)
is what makes the ladder usable. Same Gevrey-1 mechanism as §7.4.


**Derived $-1/12$ and the vanishing $O(z^{-1/2})$ term.** With $\mathcal F\approx A\cos w(1+\rho)$,
$w=2\sqrt{\pi z}$, $a=-\sqrt\pi/12$, $b_1=\pi/144$ one gets $\delta_n=-\tfrac1{12}+c_2z_n^{-1/2}+O(z_n^{-1})$
with $c_2=-a^2+b_1=0$: the $z^{-1/2}$ correction to the zero shift vanishes **identically**, and $a$ itself
follows from the real ladder by the Mittag-Leffler identity
$\sum_{n\ge0}(z-c_n)^{-1}=-\sqrt{\pi/z}\tan2\sqrt{\pi z}$ (verified to the $n\le4000$ truncation, $3.2\cdot10^{-4}$).
Measured $(z_n-c_n+\tfrac1{12})z_n=0.0205\ldots0.0189$ for $n=12..24$. At $z=40$: $\log P=-0.011873$ vs
$-\tfrac{\sqrt\pi}{12}z^{-1/2}\tan w=-0.010677$, remainder $\times\sqrt z=-0.0076$ and falling.

**Lifted families.** For $\mathcal G=\sum A_n\mathcal F_{B_n}(\lambda_nz)$,
$\int_0^\infty\mathcal Gz^{s-1}dz=\frac{\pi}{2i}\Phi(s)\sum A_n\lambda_n^{-s}\Gamma(s+\tfrac{B_n}{2})\Gamma(s-\tfrac{B_n}{2})$
(DLMF 10.43.19). Consequences: the **weight factor $\Phi(s)=\int[(x+i\pi)^{-s}-(x-i\pi)^{-s}]g\,dx=2\pi iE(s)/\Gamma(s)$
is invariant** under every choice of $A,B,C$, derivatives and powers of $z$; all arithmetic sits in the
multiplier. Theta choice ($A_n=1$, $\lambda_n=\pi n^2$, $B_n=0$) gives
$\frac{\pi}{2i}\Phi(s)\Gamma(s)\xi(2s)/(s(2s-1))$, so the zeros of $\xi(2s)$ lie on $\operatorname{Re}s=\tfrac14$
iff RH. Since $|E(\rho/2)|\in[0.208,0.653]$ at 20 zeros, $\Phi(\rho/2)\neq0$: the $\xi$ zeros are carried
entirely by the multiplier. Open and being computed: is $\Phi$ symmetric under $s\mapsto\tfrac12-s$?

**Traps.**
- `sp.series(sp.log(poly), ...)` returned a garbage radical coefficient
  ($25\cdot2^{217/449}3^{428/449}\cdots/37044$) and `sp.Rational(...)` then raised. Do the log series with
  `fractions.Fraction` polynomial algebra ($\log A=\int A'/A$), not sympy.
- The zero continuation `z.imag += 2*pi` after each root is not enough: $F_H$ zeros are irregularly spaced
  (3.98, 9.98, 16.82, 22.27, 29.77, 34.45, 42.44 — gaps 5–8, not $2\pi$). Use a multi-start grid in
  $(a,b)$ with dedupe.
- `mp.dps=30` and `NMAX=4000` give $|F_H|<10^{-12}\pi^2$ as the accept threshold; a looser one accepts
  non-roots far out ($\mathrm{Im}\approx1090$).

### Session Results 2026-11-02: the ProductLog Mellin transform has a closed form, and the $Y_e$ in it is fake

Written up as **Remark 2.10.1** in `02_Ye_Function.md` (after Thm 2.10) and **Problem 13.40** (new §13.8)
in `14_Open_Problems.md`. Script: `numerics/ch02_ProductLog_mellin_closed.py` (mpmath, dps 30).

**The result.** For $-1<\operatorname{Re}s<0$,
$$\int_0^\infty W(x/e)x^{s-1}dx=\frac{\sqrt\pi\,Y_e(1/s)}{\sqrt{-2s}\,(-s)\sin\pi(1+s)}=-\,e^{s}(-s)^{-s-1}\Gamma(s).$$
The middle form is Thm 2.10 with $s\mapsto s-1$ (that is the shape Mathematica returns; $\sqrt{-2s}$ and
$(-s)$ mark the strip). The right form is elementary. In Thm 2.10's own variable ($0<s<1$) the same is
$\frac{\pi}{\sin\pi s}\frac{Y_e(-1/(1-s))}{(1-s)\sqrt{2\pi(1-s)}}=-e^{s-1}(1-s)^{-s}\Gamma(s-1)$.

**Why $Y_e$ is fake there.** In the strip $1/s<0$, so $Y_e(1/s)=1/\Gamma^*(-s)$ (Thm 2.6 + Def. 2.12) and
$\Gamma^*$ is a $\Gamma$-ratio; reflection $\Gamma(s)\Gamma(1-s)=\pi/\sin\pi s$ does the rest. Equivalently,
in two lines with no Ramanujan: $y=W(x/e)\Rightarrow x=e\,y\,e^y$, $dx=e(1+y)e^y dy$, so the integral is
$e^s\int_0^\infty y^s(1+y)e^{sy}dy$, and $1+\frac{s+1}{-s}=-1/s$. **So Thm 2.10 should be restated without
$Y_e$** — as written it looks like a $Y_e$-typed result and is not.

**Verification.** Closed form vs the $Y_e$-form: $10^{-31}$–$10^{-28}$ at $s=-\frac12,-\frac14,-\frac34,
-\frac{19}{20},-\frac1{20}$ and at $s=0.3,0.5,0.7,0.9$ (Thm 2.10 verbatim). Closed form vs direct
quadrature: $1.1\cdot10^{-15}$ at $s=-\frac12$. Bromwich inversion
$\frac{1}{2\pi i}\int_{-1/2-i\infty}^{-1/2+i\infty}(-e^s(-s)^{-s-1}\Gamma(s))x^{-s}ds=W(x/e)$:
$10^{-31}$–$10^{-41}$ at $x=0.05,0.5,1,3,20,200$ (integrand decays like $e^{-\pi|y|/2}$).

**The $z^{-n}\leftrightarrow n^{-z}$ question (user's question).** Ramanujan with $F(n)=\zeta(\frac12-n)$
gives $\mathcal M[S](s)=\frac{\pi}{\sin\pi s}\zeta(\frac12+s)$, i.e. $z^{-n}\to\sum_k k^{-1/2-s}$; the
$\sin$ in the ProductLog formula *is* that kernel, which is why the transform comes out as $\Gamma$ and not
$\zeta$. It cannot be pushed further: $M_W$ exists only for $\operatorname{Re}s<0$ but
$\zeta(\frac12+s)=\sum_kk^{-1/2-s}$ only for $\operatorname{Re}s>\frac12$ — **disjoint strips**, so the
half-zeta series cannot be multiplied into $M_W$ term by term. Equivalently: $k^{-s}$ inside a Mellin
inverse *dilates* ($\mathcal M^{-1}[M(s)k^{-s}](x)=f(kx)$), giving the divergent $\sum_k k^{-1/2}W(kx/e)$;
$z^{-n}$ inside one *fractionally integrates* (Ch. 16). Hence the half-zeta factor yields polylogs
(cf. Thm 2.9.6, $-\mathrm{Li}_2$), never ProductLog. The $n^{-z}$ side lives in the remainder, as
$D(a)=\sum_kk^{-1/2}/(k+a)$ of Thm 8C.18. The first term's Mellin transform is exactly open point 8C.8(2).

**Traps.**
- Do not write $Y_e(1/z)S(1/z)$ in the §8C decomposition: the audited identity has $(Y_e(1/z)-1)S(1/z)$
  (`notes/AUDIT_ilt_shift_redundancy_2026-10-17.md`). The $-1$ is not disposable.
- $\Gamma(-1/2)=-2\sqrt\pi$, not $-\sqrt\pi$ (a sign/size slip in hand-checking produced a phantom
  factor 2 and a phantom $1/\sqrt2$ mismatch against the script).
- Direct quadrature of $\int_0^\infty W(x/e)x^{s-1}dx$ is only good mid-strip: $2.5\cdot10^{-13}$ at
  $s=-0.7$, $1.3\cdot10^{-8}$ at $s=-0.3$, $3.1\cdot10^{-1}$ at $s=-0.1$. Both ends are marginal
  ($\mathrm{Re}s\to0^-$ and $\to-1^+$); do not read that drift as a mismatch.

### Session Results 2026-11-02 (cont.): the theta lift carries *no* zeta zeros — it is the reciprocal multiplier that does

Written up as **§5B.7.1 consequence 2 (rewritten)** in `08_Product_Formula_F.md`, plus erratum at the
head of `Thrash/report_amplitudes_Crho.md`. Reports: `Thrash/report_lambda_pairing.md` (commit
`ae473c6`), `Thrash/report_amplitudes_Crho.md` (commit `66a39e0`), `Thrash/report_best_lift_findiff.md`
(commit `8bbd9de`). Scripts and logs alongside (`ch08_lambda_pairing_2026-11-02.py` + `.log` + `_s4.log`).

**The correction (this overturns a claim that stood in the chapter).** With multiplier $D(s)$:
- (a) $A_n=\mu(n)$, $\lambda_n=n$: $D=1/\zeta(s)$ — **pole at $s=\rho$**, residue $1/\zeta'(\rho)$, frequency $\gamma$;
- (b) $A_n=1$, $\lambda_n=n^2$: $D=\zeta(2s)$ — **zero at $s=\rho/2$**, so the theta lift's transform is
  *analytic* there and there is **no** $z^{-\rho/2}$ term. The only new pole is $s=1/2$ (smooth);
- (c) $A_n=\mu(n)$, $\lambda_n=n^2$: $D=1/\zeta(2s)$ — **pole at $s=\rho/2$**, residue $1/(2\zeta'(\rho))$,
  frequency $\gamma/2$. **This, not (b), is the object of the June spectroscopy.**

Numerical witness ($\varepsilon$-telescoping at $\rho_1/2$, both multipliers): $\varepsilon M\to
1.43\cdot10^{-14}$ for $\zeta(2s)$ against a constant $5.37\cdot10^{-5}$ for $1/\zeta(2s)$; the ratio to
the predicted residue is $1.0000281$ at $\varepsilon=10^{-5}$. For (a) at $\rho_1$: $\varepsilon M\to
(-4.013946\cdot10^{-10}-6.631356\cdot10^{-10}i)$ against the predicted constant to 7 digits.

**The $372$ is the $\Gamma$ envelope, not truncation.** $|C_1/C_2|$ for (a) is $5.3470\cdot10^{4}$, the
measured $|c_1/c_2|$ is $143.90$, ratio $371.6$; $e^{-\pi(\gamma_2-\gamma_1)/2}=2.0024\cdot10^{-5}$
alone gives $347.0$. Mechanism: a pole at $\rho$ carries $\Gamma(\rho)\sim e^{-\pi\gamma/2}$, one at
$\rho/2$ carries $\Gamma(\rho/2)\sim e^{-\pi\gamma/4}$. The (c) column gives
$|C_1^{(2)}/C_2^{(2)}|=285.9$ against $143.90$, i.e. factor $1.99$ — so the June amplitudes *are* the (c)
residues at $k=1,2$, but **not** one global constant over 20 zeros ($22.95\times$ spread, log-sd $0.821$,
non-monotone; $\zeta'$ carries $28\%$ of the log-range). All of $|C_\rho|$ and $|c_k|$ share the
$e^{-\pi\gamma/4}$ envelope (fitted $b=-0.78539$ vs $-\pi/4$).

**Direct Mellin quadrature of the truncated lifts** (the only place the multiplier is tested rather than
quoted, $N=4$, $0<\operatorname{Re}s<1/2$): max rel. dev. $2.6\cdot10^{-14}$ for (b), $3.7\cdot10^{-14}$
for (a); node count $16\to20$ gives $3.1\cdot10^{-17}$. $|\operatorname{Im}s|\ge3$ is a failed attempt
($10^2$–$10^6$ cancellation).

**Binomial finite differences are *not* the best lift.** $\sum_{n=1}^{N}(-1)^{n-1}\binom{N}{n}=1$, so
$D_M(0)=+1$ for every $M$: $G_M=\sum(-1)^{n-1}\binom{M+1}{n}\mathcal F(nz)=\pi^2\log z+C_M+O(z\log z)$
diverges like $\mathcal F$ itself. Measured $\alpha=d\log|G_M|/d\log z$ at $z=2^{-10}$: $-0.1817,-0.1731,
-0.1684,-0.1652,-0.1629,-0.1612$ for $M=1..6$ (matches $\pi^2/G_M$ to 4 digits), i.e. $\alpha\to0$, not
$M$. The family sits on the *trivial* zeros of $1/\Gamma(s+1)$ ($s=-1,\ldots,-M$) and buys nothing at $z=0$;
$D_M>0$ on $(-1,\infty)$ is a theorem, so it is $\rho$-free by construction.

**Cancellation is not the binding constraint.** No $M$ in $1..24$ failed at $z=2^{-6}$: worst error
$2.7\cdot10^{-34}$ (dps 40), $1.3\cdot10^{-54}$ (dps 60). Error law $10^{-(\mathrm{dps}-1)}2^{N}$, i.e.
$0.301N$ digits, so the crossover is extrapolated at $M^*\approx129$ (dps 40) / $191$ (dps 60) — an
earlier estimate of $M\approx22$ was 6x low precisely because $D_M(0)\neq0$.

**S4 (z-axis frequency test) is a calibrated negative.** It does *confirm* (b) carries nothing: the theta
lift's amplitude at $\gamma_1/2$ is $3.09\cdot10^{-7}$, *below* its own $\mu$-free bath $3.85\cdot10^{-7}$
and $165\times$ under the $1.139\cdot10^{-4}$ the (c)-residue formula would predict. It *cannot* resolve
(a) or (c): $L_2$ matches the predicted modulus to 4 digits but with a $+38.96^\circ$ phase error, $1.6\times$
its bath, and a hump at $\omega=7.055$ on a monotone background — the $\mu$-partial-sum bath, not a
resonance; $L_3$ gives $|meas/pred|=35.5$ at $+162^\circ$. Bounds: $\sim7\cdot10^{-5}$ (a), $\sim1.3\cdot10^{-5}$ (c).

**Traps (each cost a run).**
- The first S4 tabulated $F(u)$ instead of $F(e^u)$ — i.e. $F$ at *negative* arguments $[-12,4.2]$, where
  it reaches $3.99\cdot10^{4}$. Fingerprints: $|c_{340}|=59$, interpolation error $3.0\cdot10^{4}$, control
  injection $1.139\cdot10^{-4}$ recovered as $4.96$ at $8.27$. Those numbers are void.
- Chebyshev is the wrong interpolator for $F(e^u)$: it oscillates with exponentially growing frequency as
  $u\to+\infty$, so $|c_N|$ halves per doubling ($\rho\approx1.017$). Use a uniform cubic table
  (406 nodes, $h=0.04$, error $2.1\cdot10^{-6}$).
- A subagent turn that ends while a run is in flight loses the stdout. Redirect (`*> file.log`) and read
  the file.
- The surplus "$M\approx22$" and "the $372$ is a truncation artefact" were both wrong; the error was in the
  *premise* ($\zeta(2s)$ has a zero, not a pole), so no amount of precision would have fixed them.

### Numerical verification

Use Mathematica to verify identities:
```mathematica
(* Example: verify Y_o representation *)
Yo[z_] := Y[z] - Ye[z]
(* Compare series expansion with integral form *)
```

### Session Results 2026-11-03: the integer values of $E$ are rational only for $s\le4$; and the normalisation of Definition 5B.1

Written up in `08_Product_Formula_F.md` as **Remark 5B.13.2** (rewritten; the former
"Conjecture 5B.13.2" is withdrawn) and as position 7 of **5B.9** (no Mellin-Bromwich
representation for $\operatorname{Log}\mathcal F$). Scripts:
`numerics/ch08_E_integer_rationality_2026-11-03.py` (+ log `numerics/E_int.log`),
`numerics/ch08_logF_from_besselk.wl`, `numerics/ch08_logF_asymptotic_check.wl`.

**Erratum, propagated in two places and now fixed.** $E(4)=+32/8505$, **not** $32/14175$: the
bot's own factorisation was $2^5/(3^5\cdot5\cdot7)$ and $3^5\cdot5\cdot7=8505$. The decimal
$+0.003762492651381540$ was always right. Denominators are
$3,\;3^3\cdot5,\;3^4\cdot5\cdot7,\;3^5\cdot5\cdot7$.

**The rational pattern stops at $s=4$ (this is the new part).** Recomputed in the phase variable
$w=2\sqrt{\pi z}$: $s=2,3,4$ reproduce $-8/135,\,-16/2835,\,32/8505$ to relative
$5.4\cdot10^{-14},\,4.1\cdot10^{-16},\,7.4\cdot10^{-17}$, and $s=5$ agrees with the bot's own
quadrature to $2.9\cdot10^{-14}$; but at $s=5,6$ **no $p/q$ with $q\le10^6$** does better than
$1.3\cdot10^{-9}$ / $9.1\cdot10^{-10}$ relative, where a true rational would close at $\sim10^{-17}$.
The continued fraction terminates at $s=2,3,4$ (next complete quotient $\sim10^{13}$) and runs on
with $1/q^2$ behaviour at $s=5,6$. Values: $E(5)=+0.0014239197778290973$,
$E(6)=-0.0013567451701890771$. **Open:** why $s\le4$ - coincidence over four terms, or a mechanism
(the tree-function substitution of 5B.18.4 is the candidate) that switches off.

**Quadrature lesson (reusable).** Take the moments in $w=2\sqrt{\pi z}$: then the leading
oscillation $\cos(2\sqrt{\pi z})$ becomes $\cos w$, unit frequency. In $u=\log z$ the frequency is
$\sqrt{\pi z}\,z=\pi e^{3u/2}$, unbounded, so every fixed rule aliases - the same failure mode as
Chebyshev for $\mathcal F(e^u)$. Consequence: the $u=\log z$ form is only usable for $s<1$.

**Definition 5B.1 normalisation, measured.** The kernel is a **difference**
$(K_0(2\sqrt{(x+i\pi)z})-K_0(2\sqrt{(x-i\pi)z}))$ with prefactor $\pi/i=2\pi\int\operatorname{Im}$;
a **sum** gives a different function ($-0.2219678$ vs $-0.2379734$ at $z=1$), and with the $1/i$
present it is purely imaginary, so it cannot be compared with a real asymptotic. Measured with the
difference kernel: $F(1)=-0.237973407207352$, $F(2)=0.0249484954136972$ - **identical to 15 digits**
to the Abel-Plana $R_0+R_1+M_2$ evaluator. The prefactor $2/\sqrt{2\pi}\cdot1/(2\pi i)$ gives
$1/(\pi^2\sqrt{2\pi})=0.04042$ times $\mathcal F$; use $2\pi\int\operatorname{Im}$ instead.

**(5B.4f.16) verified again from the literal BesselK integral,** $z=1,\dots,10$: $D=\log|\mathcal F|-\mathcal L_{\rm asym}$
agrees between the two evaluators to all printed digits, and $|D|\sqrt z=0.176,\,0.225,\,0.198$ at
$z=20,40,80$ (constant $C_1\approx0.23$). Trap repeated: in a `.wl` file a newline **ends** a
statement - a definition split across lines silently loses its tail (cost one run: $D$ came out
$-1.44$ instead of $-0.05$).

**No Mellin-Bromwich representation for $\operatorname{Log}\mathcal F$** (recorded as a dead end,
three independent obstructions): (i) $|\mathcal F|e^{2\sqrt{\pi z}}\sqrt z\to\sqrt2\pi^2=13.958$
measured ($1.59,\,3.28,\,13.28,\,12.25,\,13.08$ at $z=5,10,20,40,80$), so
$\int|\mathcal L|z^{\sigma-1}dz$ diverges like $z^{\sigma+1/2}$ for every $\sigma$; (ii) $\mathcal F$
has zeros on $\mathbb R_{>0}$ (seven below $z=40$), i.e. branch points on the contour; (iii)
inverting $\mathcal F$ itself already fails (row F4 of `Thrash/SYNTHESIS_2026-10-30_F_LogF.md`:
$-2.72,\,-16.9,\,+111$). What exists is a **Cauchy** (disk) formula with the zeros removed - a
boundary-value representation, not a closed form.


### Session Results 2026-11-03 (cont.): the PCF deformation of the F1/F2 half-zeta ladder, and its Borel sum

Written up in `Thrash/08E_PCF_Resummation.md` (§8E.0-8E.6, Lemma 8E.1, eqs. (8E.1)-(8E.4),
Thm 8E.1, Cor. 8E.2, Tables 8E.1-8E.2). Scripts: `numerics/ch08E_borel_halfzeta.py`
(Borel/Hurwitz/polylog, Table 8E.1), `ch08E_PCF_Dladder.py` (Weber lemma, (8E.1), (8E.4),
a-table, lambda->0), `ch08E_ladder_precision.py` (dps 40 reference), `ch08E_diag.py`
(the wrong "closed form" that started the hunt).

**Question answered.** Can `F1[z,a]` (the divergent half-zeta ladder of `MainScripts/4_Zeta.nb`)
be deformed so that ParabolicCylinder `D` appears? Yes - but the Gaussian belongs in the
**Laplace variable u of F2**, NOT in the Hankel variable z (the archived `Thrash/12_Parabolic_Cylinder.md`
route fails there: |e^{-z^2/2}| = e^{+t^2/2} on the imaginary axis while F1 has poles at z = -+it).

  G_lambda(z;nu) = Int_0^inf e^{-zv - lambda v^2/2} F2(v) dv = (2 pi lambda)^{-1/2} Int_R e^{-y^2/(2lambda)} F1(z+iy) dy,
  nu = 3/4 - a,

and by DLMF 12.5.1 each z^{-nu-n} -> lambda^{-(nu+n)/2} e^{z^2/(4lambda)} D_{-(nu+n)}(z/sqrt lambda).

**Parameters (the "which values converge" answer).** Re lambda > 0 (Gaussian in u and in the heat
kernel); Re nu > 0 i.e. **Re a < 3/4** (needed only by the *Weber integral* at n = 0 -- D_nu is entire
in nu, so the a-table works for every a once pcfd/loop contour is used); Re z > 0 for the heat form;
**no Sign[z]**. lambda > 0 removes the abscissa entirely (G_lambda is entire in z).

**The divergent part is exactly resummable.** The Borel transform of the ladder is a single
Hurwitz zeta (Thm 8E.1, verified 1e-31 for |xi| < 2 pi, singular only at xi = -+2 pi i):

  B(xi) = sum_n (-1)^n zeta(1/2-n) xi^n/n! = (1/2)[(1+i) zeta(1/2, 1+i xi/2pi) + (1-i) zeta(1/2, 1-i xi/2pi)],

hence (Cor. 8E.2) the Borel sum is a convergent polylog integral,

  Theta(w) = Int_0^inf e^{-t} B(wt) dt = Int_0^inf e^{-t}[Li_{1/2}(e^{-wt}) - sqrt(pi/(wt))] dt
           = sum_k k^{-1/2}/(1+kw) - pi/sqrt(w),

equivalently f_nu(z) = z^{-nu} Theta(1/z) = z^{1-nu} sum_k k^{-1/2}/(z+k) - pi z^{1/2-nu}. The whole
"divergent skeleton" of F1 is therefore *one* absolutely convergent integral, no optimal truncation.

**But the D-ladder stays asymptotic.** The deformation buys accuracy, not convergence: balancing
|zeta(1/2-n)| ~ Gamma(n+1/2)(2pi)^{-n}/sqrt(pi) against D_{-mu}(w) ~ 2^{-1/2} mu^{-mu/2} e^{mu/2 - w sqrt mu}
gives the turnaround

  z/sqrt(lambda) = sqrt(n*) (ln n* - 2 ln(2 pi sqrt(lambda)))                                  (8E.4)

The **lambda^{-n/2} prefactor must be included** (it enters as -1/2 ln lambda); the naive
N* = 2 pi sqrt(lambda)/|z| (turnaround of the pure power ladder) is wrong by an order of magnitude.
Measured vs (8E.4) at z = 2: N* = 24/34/54/93/172 for lambda = 1/4,1/2,1,2,4 against 22.8/32.4/52.1/91.5/170.5;
at lambda = 1, z = 1/2,1,2,4,8: 44/47/54/66/91 against 42.6/45.8/52.1/64.9/91.2 (3%). Smallest term
improves by 9-10 orders vs the raw power ladder (6.8e-2 -> 2.8e-11 at z = 1/2; 2.1e-22 -> 6.3e-32 at z = 8),
and |ladder_{N*} - G_lambda| ~ |t_{N*}| (ratio 0.999 at lambda = 1) - exactly the asymptotic-series law.
lambda -> 0 returns F1 linearly: |G_lambda - f_nu|/lambda -> 0.1103 = (1/2)|f_nu''(2)| at nu = 3/4.

**Traps (each cost a run).**
- **Dropping the `- pi z^{1/2-nu}` of f_nu.** Symptom: the ladder "converges" to the wrong function and
  the deficit is exactly pi lambda^{-(nu-1/2)/2} e^{z^2/(4lambda)} D_{-(nu-1/2)}(z/sqrt lambda)
  (3.1709 at z = 1/2, 2.5656 at z = 2). Any "pi times one parabolic cylinder" gap in this chapter is this.
- **Truncating the geometric series in the Euler-Maclaurin derivative.** In f^(m)(K) for x^{-1/2}/(z+x),
  cutting at J terms costs (|z|/K)^{J+1}: f_nu good to 3e-13 at y = 0 but 2e-7 at y = 60 (K = 900), and
  G_lambda stuck at 1e-13 for every dps. Use the exact Leibniz form (verified vs mp.diff to 1e-43);
  then K = 25 gives 4e-17 at dps 25.
- **Gamma(a+m)/Gamma(a) vs Gamma(a)/Gamma(a-m)** in that derivative (a = 3/2+j): wrong by a factor
  m!-ish, f' too small by 0.32, f''' by 0.032; the nsum check then stalls at 3e-6 and *looks* like rounding.
- **Missing 1/n! in the Borel transform** (the earlier "closed form of Theta" was wrong; symptom: Theta''
  exactly half of 2 zeta(-3/2)).
- **A flat residual that ignores `mp.dps` is the *reference's*.** 1e-14 in v1, 3e-23 in v2: the ladder's own
  error was 2e-15 -> 3e-24. Cross-check the reference (nsum, or G = 2 Re Int_0^Y for real z, lambda).
- **Use `pcfd` for D_{-mu}**, not the Weber integral: the Weber integrand is a sharp peak at t ~ sqrt(mu)
  and a fixed rule misses it, raising `ZeroDivisionError` inside quad's error estimate at n >~ 150.
  pcfd matches it to 1e-25 and is 10x faster.
- mpmath: `mpc('0.3+0.2j')` raises (use `mpc(complex(s))`); an `mpf` inside an f-string format spec raises
  `TypeError` (use `mp.nstr`).

**Honest accounting.** The D-ladder is a repackaging (same Gevrey-1 divergence, better constants), and
the real gain is (8E.3): once the ladder is Borel-summed, the F1 side is convergent. On the F2 side the
same wall reappears - inverting (f) term by term with the k-series substituted *inside* the s-integral
gives Li_{-1/2}(e^{-s}) ~ (sqrt pi/2) s^{-3/2} and a divergence eps^{nu-3/2} (measured I eps^{3/4} -> 4/3
at nu = 3/4); the pi u^{nu-3/2} term of the closed form IS the subtraction that repairs it.

### Session Results 2026-11-04: Problem 6B.5 re-opened — NO convergent PCF Hankel kernel (negative result)

Deliverables: `numerics/ch08E_convergent_kernel.py` (mpmath, dps 40) + `numerics/REPORT_convergent_kernel.md`.

**Question.** Is there a Hankel kernel $K(t,z)$ with (a) monomial Hankel integral = known special function
AND (b) convergent hybrid $v$-integral $J(a,z)=\frac{1}{2\pi i}\int t^{-1}e^{-a/t}K\,dt = \sum_k(-a)^k/(k!)^2 f_{-1-k}$,
so a convergent PCF closed form is recoverable.

**Answer: no.** $J(a,z)$ is entire of order $\rho=p/(p+1)$ where $p=\deg\phi$ ($K=e^{\phi}$, $\phi\sim t^p$).
- $p=1$ (bare linear $e^{zt}$): $\rho=1/2$, two saddles; for REAL $a$ the hybrid $J_0(2\sqrt{az})$ oscillates
  and DECAYS $\sim|a|^{-1/4}$ -> convergent $v$-integral $=\ 2K_0(2\sqrt a)$ (via $v=k^2/4a$ and
  $\int_0^\infty kJ_0(k)/(k^2+q^2)dk=K_0(q)$). This is the ONLY convergent pair.
- $p\ge2$ (damping $t^p/p$, Gaussian $t^2/2$, stable $e^{-t^\alpha}$): $\rho\ge2/3$, $p+1\ge3$ saddles spaced
  $>\pi$ in angle always leave a growing one -> $J\sim\exp[(3/2)|a|^{2/3}\rho(\theta)]$ with $\rho(\theta)\ge3/4>0$,
  grows even for REAL $a$ (measured saddle max Re $\Phi=6.535$ at $a=50$). $v$-integral diverges.
- Sublinear but non-analytic dressing $e^{zt}(1+t)^{-b}$: branch point at $t=-1$ ON the loop; $[t^k]$ not
  dominated by $z^k/k!$ (grows $\sim k^{b-1}$); hybrid GROWS $\log|J|\approx8.5\sqrt a$ for real $a$.

**Verdict.** No strict PCF convergent closed form exists. Damping localizes the Hankel loop at $t=0$ (where
$e^{-a/t}$ explodes) and turns order 1/2 decay into order $\ge2/3$ growth. The Gaussian must live in the
LAPLACE variable $u$ (heat-kernel route of `Thrash/08E_PCF_Resummation.md`), never the Hankel variable $t$.
All four candidates (i) $e^{zt-t^p/p}$, (ii) Fresnel, (iii) stable, (iv) rational fail (b).

### Session Results 2026-11-10: the inverse Laplace transform $F_2=\mathcal L^{-1}F_1$ is written out in Appendix C

Written up in `C_HalfZeta_Cancelation.md` §C.3: (C.5) upgraded from a placeholder
("+(the two $\Gamma^*$-ladder integrals)") to the explicit transform, plus the new
(C.5a)-(C.5e), Remarks C.5.0-C.5.2, entries V13-V16 of Table C.2, the third numerical trap,
and a qualification in §C.9 item 1; cross-link added in `10_Ye_Cancelation.md` §10.5 Step 2.
Scripts: `numerics/ch16_F2_ILT_typeset_2026-11-09.py` (the typeset formula vs the notebook),
`ch16_F2_ILT_decisive_2026-11-09.py` (clean derivation vs printed, modes `cmp`/`f3`),
`ch16_F2_ILT_chain2_2026-11-09.py` (chain control + V14), `ch16_F2_ILT_split_2026-11-09.py`
(T1/T21/T22 transcription, V15), `ch16_F2_ILT_derived_2026-11-09.py`, `ch16_F2_ILT_variant_2026-11-09.py`.

**The user's relation** (`MainScripts/7_Cancelation.nb` cell 8, `F2[s,a] = InverseLaplaceTransform[F1[z,a],z,s]`)
**is correct and was missing from the manuscript in explicit form.** It is

  F2(s,a) = (2/3) sqrt(2/pi) s^{-1/4-a}/Gamma(3/4-a)
          + (1/(2 pi i)) Int_0^inf e^{-2 pi t} [ T+ - T- ] dt,
  T+- = (-1)^{1/4,3/4} sqrt(t) Gamma*(+-i t) (1/i) e^{+-i s t} gamma(nu,+-i s t)/(Gamma(nu)(+-i t)^nu),
  nu = 3/4 - a,

with `gamma(nu,w) = Gamma(nu)-Gamma(nu,w)`. Derivation is one line: (C.4)'s kernels satisfy
z^{a-7/4}/(i+-t/z) = (1/i) z^{-nu}/(z -+ i t), and L^{-1}[z^{-nu}/(z-alpha)] = e^{alpha s}gamma(nu,alpha s)/(Gamma(nu)alpha^nu)
(the convolution of s^{nu-1}/Gamma(nu) with e^{alpha s}); Re nu>0 is exactly H2. **No summation is
involved** - the result is a single absolutely convergent integral, unlike every other `=` in the chapter.

**Verified.** Typeset (C.5) vs the notebook's closed form: max |diff| = 1.3e-26 over
a = -1/4, 0, 1/4, 0.3 x s = 1/2, 1, 2, 3 (V13). Chain (C.6) with this F2:
F3(1,a)/Gamma(1/4+a) = 0.50963037315079 at a = 0, 0.1, 0.3 - a-independent to 12 digits and equal
to the chapter's own anchor G(1) = 0.509630373 (V14); a = 0.5 gives 0.50963036365 (-9.5e-9, endpoint).

**New structural result (Remark C.5.0).** F1(z,a) z^{-1/4-a} = z^{-1/4}Yo(1/z) is a-free, so the
fractional-integral rule gives L[F3(.,a)](z) = Gamma(1/4+a) z^{-1/4} Yo(1/z); i.e. (C.7) holds with
G = L^{-1}[z^{-1/4}Yo(1/z)] *identified*, in the transform domain, with no ladder summed.

**Negative result (Remark C.5.1, V15).** The notebook's SECOND form of the same object,
`T1 = T21 + T22` (single Cauchy kernel re-expanded into the two half-zeta ladders), is **not** an
identity under naive summation: at a = -1/4, Re(T1) - Re(T21+T22) = -2.54/-7.89/-18.9e-3 at
s = 1, 2, 3 with 4/2 rungs, -1.40/-5.81/-12.5e-3 at 8/4, -1.72/-5.98/-12.2e-3 at 12/6: the residual
moves and then PLATEAUS (non-monotone - at s=1 it grows again from 1.40 to 1.72e-3). Not truncation:
the n-ladder's own rungs decay like |s|/(2pi) (1.6e-5 at n=12, s=3; measured ratio 0.445-0.455 vs
0.477), i.e. its truncation error is <=1e-4, two orders below the gap. This is the H1 defect (it
matches the earlier negative in `review/REVIEW_critical_line_formula_2026-09-20.md` §2e). Do **not**
add it as an identity.

**Radius in the s variable (Remark C.5.2, V16).** |zeta(1/2-n)|/Gamma(3/4-a+n) has successive ratio
-> 1/(2pi) (measured 0.1565 at n = 15), so the s-ladder converges for |s| < 2pi - a genuine radius,
not an asymptotic edge; H1 is needed only outside that disk. Also fixed the erratum in (C.12): it was
missing the factor Gamma(3/4-a+n) (it stated the post-division result; a = 0, n = 0 gives
B(3/4,1/4) = 4.4429, not Gamma(1/4) = 3.6256).

**Traps (each cost a run).**
- `s^nu` in the gamma-form is a phantom: the correct T+- carries `s^nu` **only** in the notebook's
  Γ(7/4-a)-normalised rewriting, where it cancels against the gamma recursion. Inserting it into the
  clean form makes F2 depend on s as `base + s^nu (F2-base)`; symptom: agreement with the notebook
  **exactly at s=1** (where s^nu=1) and nowhere else, 0.005-0.11 absolute elsewhere. The phantom was
  what produced the earlier "factor 2 at s=2" confusion.
- Comparing pointwise integrands one must include the same Gamma* factor on both sides: B1*Gamma*(it)
  equals the derived T+ **exactly**, but B1 alone vs T+*Gamma*(it) is off by 1/Gamma*(it) (looks like
  "printed/derived ~ 0.5").
- Panel Gauss-Legendre in s for (C.6) CONVERGES TO THE WRONG NUMBER: 0.478 at a=0 with 18 and 28
  nodes (anchor 0.5096). Substitute u-s = u x^m with m >= 1/(1/4+a); then a=0 needs m=5 and the
  control F2 = s^{-1/4-a}/Gamma(3/4-a) returns exactly 1. **Always run that control** - this error
  made a correct F2 look broken for two runs.
- The `m=2` choice at a=0.5 leaves (u-s)^{-1/4} times s^{-3/4} and is accurate only to 1e-8; do not
  read that as a mismatch.
- `arithmetic` in the notebook for B2's first term is easy to mistranscribe: the raw cell has
  `-(-1)^{1/4} s^{3/4-a} Sqrt[t]` with **no** `i` (unlike B1), and it is correct as it stands - the
  s-powers cancel identically against the gamma-recursion part.

### Session Results 2026-11-12: the inverse-Hankel image of the K0 block is a resolvent, and the ProductLog kernel IS the inverse-Hankel image of the half-zeta ladder

Written up in `07_Hankel_Contour.md` §7.3.1 (Lemma 7.12b, Props. 7.12c–7.12d, Remark 7.15d;
eqs. (7.8a)–(7.8d)). Script: `numerics/ch07_inverse_hankel.py` (mpmath, dps 20).

**Answers (all verified to machine precision).**
- **(7.8a) the order-0 Hankel image of $K_0$ is rational:** $\int_0^\infty K_0(2\sqrt{as})J_0(2\sqrt{zs})ds = 1/(2(z+a))$
  (Weber zero-order case). Verified $\le5.6\cdot10^{-17}$ at $(a,z)=(0.5,1),(1,1.5),(2,3),(0.7,0.3)$.
- **(7.8b) inverse-Hankel of the $K_0$ block is the $G_e$-resolvent:** with
  $F_K(z)=-2\pi^2\int_0^1 K_0(2\sqrt{zG_e(t)})dt$, one has
  $H_0^{-1}[F_K](s)=-\pi^2\int_0^1 dt/(s+G_e(t))$ (Fubini + (7.8a)). So the $K_0$ block's image is the
  Stieltjes/generating kernel $(s+G_e)^{-1}$ — the same resolvent as §7.3 (F5) and Chapter 5.
- **(7.8c)/(7.8d) ProductLog ↔ half-zeta ladder:** the Hansen/tree identity $T/(1-T)=\sum n^nx^n/n!$
  ($T=-W(-x)$) gives $k(s)=W(-e^{-1-s})/(1+W(-e^{-1-s}))=-\sum_n n^ne^{-n}e^{-ns}/n!$; termwise against
  $\int e^{-ns}J_0(2\sqrt{sz})ds=e^{-z/n}/n$ and the inverse basis $\int e^{-z/n}J_0(2\sqrt{sz})dz=ne^{-ns}$
  closes the self-reciprocal pair: $F_H(z)=\pi^2\sum_n n^{n-1}e^{-n}e^{-z/n}/n!$ and
  $k(s)=-\tfrac1{\pi^2}\int_0^\infty F_H(z)J_0(2\sqrt{sz})dz$. **The ProductLog kernel is the
  inverse-Hankel image of the half-zeta ladder** (with $n^{n-1}e^{-n}/n!=Y_e(-1/n)/(\sqrt{2\pi}n^{3/2})$).
  Forward direction (7.8c) verified $8.8\cdot10^{-14}$–$1.1\cdot10^{-13}$ at $z=1,3/2,2$; the basis inversions
  are exact.
- **(7.15d) where the half-zeta enters — the slow tail IS a Hurwitz ladder.** The tree series converges only
  like $N^{-1/2}$ ($a_n=n^{n-1}e^{-n}e^{-z/n}/n!\sim(\sqrt{2\pi}n^{3/2})^{-1}\sum_j c_j/n^j$ with
  *inverse*-Stirling $c=(1,-1/12,1/288,139/51840,-571/2488320,\dots)$). Its tail is a half-integer Hurwitz-zeta
  ladder, $\sum_{n>N}a_n=\tfrac1{\sqrt{2\pi}}\sum_{j,k}c_j(-z)^k/(k!)\,\zeta(3/2+j+k,\,N{+}1)$. This is the
  "zeta series" hook: $k(s)$ converges exponentially in $e^{-ns}$, $F_H$ only polynomially, and the separating
  tail is exactly a Hurwitz ladder.

**Contrast with the KL failure.** [Problem 13.35] (Kontorovich–Lebedev) does not close because $K_{i\tau}$ has
no elementary inverse image; the order-0 Hankel DOES close precisely because $K_0$'s image is the rational
resolvent (7.8a).

**Traps (each cost a debug cycle / run).**
- **Do NOT use the $u$-variable measure $du$ for $F_H=\int k(u)J_0(2\sqrt{uz})du$.** The kernel
  $k(u)\sim-1/\sqrt{2u}$ at $u=0$ (since $W(-e^{-1-u})=-1+\sqrt{2u}+\dots$) makes the integrand singular there and
  mpmath's $[0,\infty]$ quadrature returns $6.48$ instead of $5.54$. Use the F2 form
  $F_H=-\tfrac{\pi^2}{2}\int k(x^2/4)J_0(x\sqrt z)x\,dx$ (the $x\,dx$ measure smooths the $1/x$ pole to a constant).
- **The tree series $\sum n^{n-1}e^{-n}e^{-z/n}/n!$ converges only like $N^{-1/2}$.** Truncating at $n\le60$ gave
  $F_H(3/2)=4.53$ against the true $5.5356$ (the gap was $\sim1$, a genuine failure that masquerades as a mismatch).
  Close it with the Hurwitz tail, or use the $x$-integral. Raw partial sums: $3.84$ ($N=20$), $4.98$ ($N=200$),
  $5.36$ ($N=2000$) at $z=3/2$.
- **The tail needs the INVERSE Stirling coefficients, not the $\Gamma^*$ ones.** $\Gamma^*(n)=1+1/(12n)+\dots$ but
  $n^{n-1}e^{-n}/n!=(1/\sqrt{2\pi}n^{3/2})(1/\Gamma^*(n))$ with $1/\Gamma^*(n)=1-1/(12n)+1/(288n^2)+139/(51840n^3)+\dots$:
  the $c_1$ sign flips. Using $+1/12$ left a $2.4\cdot10^{-5}$ residual; using $-1/12$ gives $1.0\cdot10^{-13}$.
- Hansen identity $T/(1-T)=\sum n^nx^n/n!$ is singular at $x=1/e$ (the tree branch point, $T(1/e)=1$); test it at
  $x<1/e$ (e.g. $x=e^{-1.5}$), not at $x=e^{-1}$.
- The direct inverse-Hankel of $F_K$ over $z$ is only conditionally convergent ($F_K\sim-\pi^2/\sqrt{2z}$, so the
  $z$-integral oscillates unscaled); verify (7.8b) through (7.8a) + Fubini, not by a raw double quadrature (returns
  `nan`).

*Source: `numerics/ch07_inverse_hankel.py`.*

### Session Results 2026-11-13: five research threads (A-E) + the triple unification of $E(m)$

Five parallel subagents closed the remaining open items of the manuscript and produced one new main-line theorem.
Scripts in `numerics/` (`ch11_zeta_star_lattice.py`, `ch13_Codd_continuation_2026-11-13.py`,
`ch13_explicit_constants_2026-11-13.py`, `ch13_Psi_odd_zero_2026-11-13.py`,
`ch13_mobius_lift_residues_2026-11-13.py`, `ch11_Bose_ab_split_2026-11-13.py`,
`brief_E_frontiers_verify_2026-11-13.py`); full proposals in `notes/NOTE_*_2026-11-13.md` (five files).
All mpmath (dps 40-70), deterministic, no `nsimplify`/`identify`.

**The triple unification (the new main result, verified to $10^{-30}\ldots10^{-56}$).** For $m\ge2$,
$$E(m)=\tfrac{2}{\sqrt{2\pi}}\,\zeta_*(\tfrac32-m)=(-1)^m(m-1)!\,2^m\,C[2m-1]=-\Gamma(m)\,\operatorname*{Res}_{u=0}\bigl(u+\log(1-u)\bigr)^{-m},$$
with the lone exception $m=1$ (arc at the branch point: $E(1)=-\tfrac13=1-2C[1]$). So the *same* number is
(i) the $\Gamma^*$-weighted zeta value, (ii) the rational spectral moment $E(m)$, and (iii) the odd Nemes
coefficient $C[2m-1]$ — and all three are a residue at $u=0$ of $u+\log(1-u)$. The residue identity
$[u^{-1}](u+\log(1-u))^{-m}=-2^mC[2m-1]$ is exact (sympy). Written into
Remark 11.4.1 (`11_Ye_Injection_AbelPlana.md`, eq. 11.9a-11.9c) and
Remark 5B.13.3 (`08_Product_Formula_F.md`, eq. 5B.13a): the upper half-integer branch is the rational tree moments
$\zeta_*(3/2+m)=\sqrt{2\pi}M_m$; the lower one is $C[2m-1]$. It also gives the **5-line proof that $E(m)\in\mathbb Q$
for all $m\ge1$**, closing the "$s\le4$" withdrawal of Remark 5B.13.2 at the integers.

**Direction A (zeta_* theory).** Half-integer lattice closure; Laurent/Stieltjes constants of $\zeta_*$ at $s=0$
(corrected $c_\psi=0.0158421629$, $\kappa=0.9362901688$, $c_0=-0.5398928$ — the manuscript had the 7-digit truncations);
finite-$J$ representation $\zeta_*(s)=\sum_{j\le J}r_j\zeta(s+j)+R_J(s)$; OP-11.3 modular cocycle; the hierarchy
$\zeta_*^{(r)}(s)$ (residue $-r/12$). Source: `NOTE_zeta_star_lattice_2026-11-13.md`.

**Direction B (Möbius twist / explicit formulas).** 13.31: $B=-\tfrac{3\pi}{i}\Phi'(0)$, $C=\tfrac{\pi^3}{i\zeta(2)}[-\Phi''(0)/4+\Phi'(0)(2\gamma-\zeta'(2)/\zeta(2))]$; **$B,C$ are regularization-dependent** (grow with cutoff $R$), so the printed "$B=27\pi$, $C=-431.53812$" are the values at $R^\ast$ with $\Phi'(0)=-9i$, not universal. 13.32: the $\Psi_{\rm odd}$ zero is **$s_0=2.950313676477$** (not "2.8"; slope $+0.10807$); the "known values" table was an artefact of the defective `PsiOddExact`. 13.42: **the carrier is $1/\zeta(2s)$, not $\xi(2s)/\zeta(2s)$** (there $\zeta$ cancels: $\xi(2s)=\pi^{-s}\Gamma(s)\zeta(2s)$); residue
$c_\rho=\tfrac{\pi^{1-\rho/2}}{4i}\Phi(\rho/2)\Gamma(\rho/2)^2/\zeta'(\rho)$, with super-exponential decay $|c_\rho|=e^{-\pi\gamma/4}\cdot(\text{poly})$. Source: `NOTE_mobius_explicit_2026-11-13.md`.

**Direction C (Binet-Hermite-Clausen dictionary).** Split the Bose log-trig family monomial-by-monomial:
$I_{a,b}=2\int_0^\infty\log^a(1+t^2)\arctan^b t/(e^{2\pi t}-1)\,dt$; only the odd-$\arctan$ combination reaches the zeta
machinery, but the split reveals $\lceil k/2\rceil-1$ new constants per level (Bose $\Xi_k$, Abel/incomplete-Gamma,
not Clausen/Li_n); the Hermite diagonal closes $B_k$. Source: `NOTE_Bose_ab_split_2026-11-13.md`.

**Direction D (odd C[s] continuation).** $C_{\rm odd}(s)=e^{+i\pi s}E(s)/(2^s\Gamma(s))$, meromorphic on $\mathbb C$
(simple poles at $s=-1,-2,\dots$; removable at $0$ with $C_{\rm odd}(0)=-1$), reproduces $C[2m-1]$ at $s=m\ge2$
via the bridge $C[2m-1]=(-1)^mE(m)/(2^m(m-1)!)$; **no** $s\leftrightarrow1-s$ functional equation. 13.40(i) is a negative
(the $Y_e$ Mellin is fake). Source: `NOTE_Codd_continuation_2026-11-13.md`.

**Direction E (complex frontiers).** OP-7.1 CLOSED (zero law to $z^{-9/2}$, all $c_1\ldots c_{9/2}\in\sqrt\pi\,\mathbb Q[\pi]$);
Problems 9.1-9.4 CLOSED (2 theorems, 1 negative, 1 to $z^{-2}$); $c_B=1/(2\pi)$ still CONDITIONAL on $\mu(\mathbb R)=0$ and
$\inf|R|>0$ (min-modulus for the almost-periodic sum). Source: `NOTE_complex_frontiers_2026-11-13.md`.

**Corrections propagated to the manuscript.** Ch.11 (`c_\psi,\kappa,c_0` + New Remark 11.4.1); Ch.8 (New Remark 5B.13.3);
Ch.13 (13.24 partial, 13.31, 13.32, 13.42); Ch.9 (9.3.2b header caveat -> point to erratum/9.3.2c); Ch.7 (OP-7.1 closed).

**Traps (do not repeat).**
- $\xi(2s)/\zeta(2s)=\pi^{-s}\Gamma(s)$ — the $\zeta$ cancels; a "pole at $\rho/2$" under this multiplier is a phantom.
- The printed $B=27\pi$, $C=-431.53812$ in Problem 13.31 are scheme-dependent (cutoff $R^\ast$ with $\Phi'(0)=-9i$); do not treat them as closed-form constants.
- The $\Psi_{\rm odd}$ zero "2.8" and its "known values" table come from the defective `PsiOddExact`; the true zero is $2.950313676477$.
- $c_\psi=0.0158421629$ (not $0.0158423$), $\kappa=0.9362901688$ (not $0.9362904428$), $c_0=-0.5398928$ (not $-0.53989$).
- Möbius "carrier" must be the zero-bearing $1/\zeta(2s)$; the naive $\xi(2s)/\zeta(2s)$ self-cancels to $\pi^{-s}\Gamma(s)$.

### Session Results 2026-11-13 (cont.): four follow-up directions (min-modulus, Bose Ξ, c_ρ decay, ζ_* continuum)

Four parallel subagents worked the richest open branches left by directions A-E. Five new notes + six scripts in
`notes/`, `numerics/`. All mpmath dps 40-70, deterministic, controlled PSLQ (fixed-vector + residual→10^{-D} stability test),
no `nsimplify`/`identify`.

**F1 (min-modulus $c_B=1/(2\pi)$).** `NOTE_minmodulus_cB_2026-11-13.md`, `ch07_minmodulus_proof_2026-11-13.py`. **Correction:
$c_B$ reduces to $R(y)=1+\sum_{n\ge2}n^{-3/2}e^{-iy(1-1/n)}$ (coefficient $n^{-3/2}$), NOT to the §7.9.7e sum
$\pi^2\sum a_ne^{R/n}e^{-iT/n}$** (the two are distinct objects of the same genus). Four rigorous lemmas [twierdzenie]:
(A1) $|R^{(k)}|\le L_k$, new $L_2=1.056134701500710630262841$; (A2) parabolic zero-free certificate (radius 5-10× Lemma B,
0.114→1.174 at deepest dip y=758.637); (A3) tail floor $\operatorname{Re}\sum_{n\ge N}n^{-3/2}e^{iy/n}\ge\cos(1)\cdot2/\sqrt{N+1}$;
(A4)/(A5) autocorrelation $=\zeta(3)$ and positive row cross-correlation (closes "two-row independence" negatively). $\mu(R)=0$ to
10^{-5}, extended to Y=20000. Minimal missing hypothesis: one van-der-Corput bound $|\sum_{n\ge2}n^{-3/2}e^{iy/n}+e^{iy}|\ge\varepsilon_y$
with $\varepsilon_y\gtrsim T^{-1/2}$. **$c_B$ stays conditional**, now on one exactly-stated exponential-sum estimate.

**F2 (Bose constants Ξ_k).** `NOTE_Bose_Xi_algebra_2026-11-13.md`, `ch07_Bose_Xi_table_2026-11-13.py`. Split
$I_{a,b}=2\int_0^\infty\log^a(1+t^2)\arctan^b t/(e^{2\pi t}-1)\,dt$ monomial-by-monomial to k=6. Odd-arctan sector has dim ⌈k/2⌉
and **exactly one** closing combination (the diagonal $B_k$=Hermite, $(CF)$); the off-diagonal $1,1,2,2$ generators
$\Xi_3,\Xi_4,\{\Xi_{5a},\Xi_{5b}\},\{\Xi_{6a},\Xi_{6b}\}$ are **Abel/incomplete-Gamma constants, not Clausen/Li_n nor odd-zeta+Stieltjes**
(PSLQ artefacts: drifting vector, residual plateau 10^{-42..52}). $\Xi_k$ values in the note.

**F3 (c_ρ decay).** `NOTE_crho_polynomial_2026-11-13.md`, `ch13_crho_polynomial_2026-11-13.py`. The "polynomial" in
$|c_\rho|=e^{-\pi\gamma/4}P(\gamma)$ is **not a polynomial**: $|c_\rho|=e^{-\pi\gamma/4}\cdot[K(0)\pi^3\sqrt2]\cdot\gamma^{-1}\cdot C_\Phi(\gamma)\cdot|\zeta'(\rho)|^{-1}$,
$K(0)=W(e^{-1})/(1+W(e^{-1}))=0.2178117057$, degree $-1$ ($\gamma^{-1/2}$ each from $\Gamma^2$ and $\Phi$), $1/\zeta'(\rho)$ is log-log noise only, $C_\Phi\in[4,20]$ quasi-periodic. $|c_1|=4.2777\cdot10^{-5}$, ..., $|c_{30}|=1.0591\cdot10^{-35}$. Direct Möbius sum $\sum_j\mu(j)G(x\pi j^2)$ diverges (partial sums and Abel both) — Borel/Mellin only.

**F4 (ζ_* continuum).** `NOTE_zeta_star_continuum_2026-11-13.md`, `ch07_zeta_star_continuum_2026-11-13.py`. Exact J-independent
representation $\zeta_*(s)=\sum_{j\le J}r_j\zeta(s+j)+\sum_n n^{-s}e_J(n)$ (Re s > -J). Poles: simple at $s=1-j$ (residues $r_j$),
**one-sided integer lattice**; zeros all real (one per gap). **OP-11.3 resolved negatively**: no functional equation
$\zeta_*(s)=\gamma(s)\zeta_*(c-s)$ for any c (one-sided pole set is not reflection-invariant); the generator cocycle is the maximal
symmetry. Continuum values: $\zeta_*(1/4)=-1.18874456051002$, $\zeta_*(3/4)=-3.59818918880668$, $\zeta_*(5/4)=4.47961365445466$.

**Merged to manuscript.** Ch.11 (OP-11.1 refined by Ξ_k; OP-11.3 negative + eq 11.26a); Ch.13 (13.42 decay law sharpened; 13.39 correction + lemmas A1-A6). Files unchanged otherwise.

**Traps (do not repeat).**
- Do **not** conflate the $c_B$ object $R(y)=\sum n^{-3/2}$ with the §7.9.7e object $\mathcal F_H=\sum a_ne^{...}$ ($a_n=$ tree).
- PSLQ with a 30-element basis at dps 60 **always** returns spurious relations at ~15 digits below full precision (coefficient ~10^{60/31}); require the dps-stability test (fixed vector + residual → 10^{-D}).
- The $\Xi_k$ odd-arctan generators need the $2^{-(k-j)}$ normalisation; off by one power of 2 → reconstruction drifts at 10^{-1}, not 10^{-59}.
- $\zeta_*(s)$ evaluator diverges for $\operatorname{Re}s \le -J$ (the tail $e_J(n)$); raise J above $1-\operatorname{Re}s$.
- Möbius sum is Borel/Mellin-only; do not report partial-sum or Abel "values" as converged.

### Session Results 2026-11-13 (cont., 2): three deeper subagents — Xi_k incomplete-Gamma, C_Phi/Borel, vanderCorput E3

Three parallel subagents attacked the `[otwarte]` residuals of F1-F4. Notes + scripts in `notes/`, `numerics/`.
All mpmath dps 40-100, deterministic, PSLQ with stability test (fixed vector + residual→10^{-D}), no `nsimplify`/`identify`.

**F2-deep (Xi_k algebra).** `NOTE_Xi_algebra_deep_2026-11-13.md`, `ch07_Xi_algebra_deep_2026-11-13.py`. Explicit incomplete-Gamma:
$\int_0^\infty e^{-\mu t}(1+it)^p dt=-i^{p+2}e^{-i\mu}\mu^{-p-1}\Gamma(1+p,-i\mu)$, hence $C(s)=2\sum_n i^{-s}(2\pi n)^{s-1}\Gamma(1-s,-2\pi in)$
with $Im C(s)=-\Phi(s)$. **Sign correction** vs `NOTE_Bose_ab_split` (which had $+2\pi in$ → false $+\Phi$). No cross-level $\Xi_{k+2}=Q(\Xi_k)$
relation (deg≤3, PSLQ dps 100); hierarchy **not** MZV-like ($du/dv=2\tan v$ non-rational, no shuffle duality). Pure arctan moments are
iterated Ci/Si, e.g. $I_{0,1}=1-\tfrac12\log(2\pi)$ to $10^{-102}$. Independence stays [open] (Stieltjes-type).

**F3a+b (C_Phi + Borel).** `NOTE_CPhi_Borel_2026-11-13.md`, `ch13_CPhi_Borel_2026-11-13.py`. **Power correction to F3: the saddle
prefactor $\gamma^{-1/2}$ at $\Phi$ is ABSENT** — measured $|\Phi|=e^{+\pi\gamma/4}\widetilde C_\Phi(\gamma)$ with $\widetilde C_\Phi\in[0.76,5.68]$
(degree 0), so $|c_\rho|$ has **degree −1/2 not −1**: $|c_\rho|=e^{-\pi\gamma/4}(K(0)\pi^3/\sqrt2)\gamma^{-1/2}\widetilde C_\Phi(\gamma)|\zeta'(\rho)|^{-1}$.
$\widetilde C_\Phi$ is **Bohr almost-periodic** with spectrum $\{\tfrac12\ln n\}$, dominant $\omega_2=\tfrac12\ln2=0.34657359027997$,
$\widetilde C_\Phi\approx2.449996+1.162343\cos(\tfrac{\ln2}{2}\gamma-0.029379)+\dots$. **Borel kernel of the Möbius sum**: $B(u)=\sum_j\mu(j)e^{-uj^2}$,
$\mathcal M[B](s)=\Gamma(s)/\zeta(2s)$ (verified $3.7\cdot10^{-13}$ real), poles at $s=\rho/2$ with residue $\Gamma(\rho/2)/(2\zeta'(\rho))$; **exact**
factorisation $c_\rho=w(\rho/2)\operatorname{Res}\tfrac{\Gamma}{\zeta}$, $w(s)=\tfrac{\pi^{1-s}}{2i}\Phi(s)\Gamma(s)$ analytic — the zeta singularity
lives entirely in the Borel kernel.

**F1-vanderCorput (E3).** `NOTE_vanderCorput_cB_2026-11-13.md`, `ch07_vanderCorput_cB_2026-11-13.py`. E3 **not proved**, and shown unreachable by
the four routes: (i) zeta-line fails structurally ($S(-iy)$ has phase $e^{iy/n}$ = ladder in $1/n$, not Dirichlet $n^{-it}$; no Woronin/$1/\zeta$ transfers);
(ii) vanderCorput/Weyl gives only a ceiling on cancellation; (iii) anti-phase a-contrario blocked by head mass $\sim2\sqrt y$; (iv) **one new rigorous
lemma**: Fejér-smoothing lower bound $(\varphi_\Lambda*|R|^2)(x)\ge\zeta(3)-B_\Lambda>0$ for $\Lambda<\Lambda^*\approx0.466$ (smoothed, not pointwise).
**Two corrections:** (a) logical — decaying $\varepsilon_y=\Omega(T^{-1/2})$ gives only "no zeros", NOT $\inf|R|>0$ nor $[\mu0]$ (winding bound $O(Y^{3/2})$);
the min-modulus input is $\varepsilon_y\ge c>0$, and $[\mu0]$ is a separate equidistribution statement. (b) numerical — "global min 0.14445" was
window-local; deeper dip $|R(42218.54)|=0.12263$ (dps-40) — the dip deepens, $\inf|R|>0$ genuinely open. $c_B=1/(2\pi)$ stays conditional.

**Merged to manuscript.** Ch.13 (13.42 decay corrected to γ^{-1/2} + Borel kernel; 13.39 min-modulus 0.12263 + Fejér lemma + logical correction);
Ch.11 (OP-11.1 explicit incomplete-Gamma C(s) + sign correction). AGENTS entry.

**Traps (do not repeat).**
- The F3 "γ^{-1/2} from Φ" was wrong: the saddle prefactor at Φ is **absent**; $|c_\rho|$ degree is −1/2 (from Γ² only), with a $K(0)\pi^3/\sqrt2$ (not $\pi^3\sqrt2$) coefficient.
- "Global min |R|=0.14445" is window-local; dips deepen to 0.12263 at y≈42218.5 — do not cite 0.14445 as the infimum.
- A decaying min-modulus $\varepsilon_y=\Omega(T^{-1/2})$ does **not** give $[\mu0]$ (winding bound $O(Y^{3/2})$); the needed input is $\varepsilon_y\ge c>0$ + separate equidistribution $[\mu0]$.
- $C(s)=2Σ i^{-s}(2πn)^{s-1}Γ(1-s,−2πin)$ has the **−** sign in the Γ argument (gives −Φ); the $+2πin$ version is a sign error yielding a false +Φ.

### Session Results 2026-11-13 (cont., 3): six subagents — even C[s], c_B Hadamard route, ζ_* residual symmetry, Φ closed form, ζ'(ρ) statistics, first-term Mellin 8C.8(2)

Three "Gamma/completeness" + three "zeta-close" subagents closed the remaining open items of the transza. Notes + scripts in
`notes/`, `numerics/`. All mpmath dps 40, deterministic, PSLQ with stability test, no `nsimplify`/`identify`.

**G1 (even half C[s], Problem 13.24).** `NOTE_Ceven_continuation_2026-11-13.md`, `ch13_Ceven_continuation_2026-11-13.py`.
$C_{even}(s)=γ(s)·√π/(2^s Γ(s+1/2))=γ(s)/(2s−1)!!_{cont}$, with $γ(s)$ the continuation of the Stirling coefficients $γ_n$ of $Γ^*$
(Nörlund–Rice/Hankel, radius 2π). Reproduces $C[2n]$ exactly (carrier identity to $10^{-35}$). **No E-analogue** (unlike the odd side's
rational tree moment): OGF is the transcendent $Γ^*(1/w)=exp(Σ B_{2m}w^{2m−1}/(2m(2m−1)))$ with an essential singularity, Borel of the log
layer $1/(2u)coth(u/2)−1/u²$ has an **infinite** pole lattice $u=±2πim$ → $γ(s)$ **not D-finite**. Poles $\{−1/2−k\}∪\{−1−k\}$, none for
$Re s>−1/2$, single-valued. **No FE** (carrier already breaks it: $Γ_{car}(s)Γ_{car}(1−s)=cos(πs)/(1−2s)$). $I(s)=∫₀¹G_e^{-s}dt$ re-verified;
no pF_q/Meijer-G/Hurwitz. Stokes (sectorial) ambiguity of $γ(s)$ off $\mathbb Z$ stays [open].

**G2 (c_B Hadamard route, Problem 13.39).** `NOTE_cB_hadamard_route_2026-11-13.md`, `ch07_cB_hadamard_route_2026-11-13.py`. The
$c_B$ wall is **intrinsic**, not route-dependent: $G(w)=wS(w²)+√π$ has **order 2, type 1, genus 2**, indicator $h_G(θ)=(−cos2θ)_+$ with
**corners at θ=±π/4,±3π/4** (where B,C accumulate); the indicator **vanishes on those rays** → no radial-density info (Jensen only
$n(r)≲5.44r²$ vs true $0.6r²$). Resolvent route: 1-dim AC measure vs 2-dim zero field (dimension mismatch). Newton sums: bijection
$\{σ_m\}⊕(q₁,q₂)↔\{wₖ\}$, but each $σ_m$ sums all three families, and moment→density is 1-dim. Wall transfer: $ρ_k²=2πk+(5π/4−arg R)$,
so $c_B=1/(2π)⟺μ(R)=0$ — same equidistribution.

**G3 (ζ_* residual symmetry, OP-11.3).** `NOTE_zeta_star_residual_symmetry_2026-11-13.md`, `ch07_zeta_star_residual_symmetry_2026-11-13.py`.
Exact duality of one density: $ζ_*(s)=√(2π)/Γ(s−1/2)·G(s)$ meromorphic on ℂ, $G(s)=∫₀¹h(w)^{s−3/2}dw$, $h=−w−log(1−w)$, $G=\mathcal M[ρ](s−1/2)$,
$ρ(x)=(1−φ(x))/φ(x)∼e^{−x−1}$. Map $s↦3−s$ = $μ↦−μ$: **exact at density level, asymmetric at value level**. Downward exact:
$c_{2m−1}=½[w^{−1}]h^{−m}=−2^{m−1}C[2m−1]$. Carleman holds ($m_m∼m!/e$) → **no second invariant**; $G$ is complete. **Correction: $M_m→0$ is
FALSE** — correctly $M_m→1/e$, $ζ_*(3/2+m)→√(2π)/e≈0.92214$; only the lower branch $C[2m−1]$ decays super-exponentially.

**Z3 (Φ closed form, Problem 13.42).** `NOTE_Phi_closedform_2026-11-13.md`, `ch13_Phi_closedform_2026-11-13.py`. Φ(s) **no elementary
closed form**, but exact substitution form via $u=W(e^{x−1})$ ($x=1+u+log u$): $Φ(s)=∫₀^∞[(1+u+log u+iπ)^{−s}−(1+u+log u−iπ)^{−s}]du$
(to $3·10^{-9}..3·10^{-14}$). $log u$ under the shifted power blocks Γ/sin; the sin(πt) cancellation is legal only on $x>0$, the $x<0$ sector
folds with branch phase $e^{−iπs}$ (naive gives −8.017i vs true −4.920i, ratio 1.63). **Φ has no zeros on Re s=1/4** (min 4.919962 at t=0).
Residue fully explicit modulo one factor: $c_ρ=½π^{2−ρ/2}E(ρ/2)Γ(ρ/2)/ζ'(ρ)$ — **$E(s)$ is the single common linchpin** of the coefficient
ladder (downward) AND the Möbius amplitudes (on the critical line). RH criterion: zeros of $ξ(2s)$ on Re s=1/4 ⟺ RH, since $Φ(s)Γ(s)²$ is
analytic and nonvanishing at $s=ρ/2$.

**Z1 (ζ'(ρ) statistics).** `NOTE_zeta_prime_statistics_2026-11-13.md`, `ch13_zeta_prime_statistics_2026-11-13.py`. $1/ζ'(ρ)$ in $c_ρ$ is
**known** statistics, not new: $S₂(T)=Σ|ζ'|^{−2}∼cT$ (c≈0.094, Shanks/Conrey–Ghosh), log|ζ'(ρ)| near-Gaussian (skewness 0.001), lag-1 corr
+0.40 (zero repulsion). $c_ρ=w(ρ/2)/ζ'(ρ)$ faithfully codes ζ'(ρ) but adds no info beyond it. $Σc_ρz^{−ρ/2}$ converges super-exponentially
(|S₁₀₀−S₈₀|=0 to 18 digits) but does **not** reproduce ζ(3/2)/D(a) alone (needs the smooth term). **Correction: envelope constant is
$π^{7/4}/√2$, NOT $K(0)π³/√2$** — the $K(0)=W(e^{−1})/(1+W(e^{−1}))$ was a saddle artefact (choice-independent test $Q/(π^{7/4}/√2)=1.000013±3.6·10^{-5}$,
$K(0)π³/√2$ leaves offset 1.0977).

**G-me (first-term Mellin, 8C.8(2)/13.40).** `NOTE_first_term_mellin_2026-11-13.md`, `ch13_first_term_mellin_2026-11-13.py`.
$\mathcal M[F−c_0](s)=[J(s)/(2π)−ζ(1/2+s)]/sin(πs)$, $F=Y_o/√z$, $c_0=(2/3)√(2/π)$ — Theorem 8C.5 in rotated variable; the zeta content is **one**
Euler factor on weight 1/2: $−ζ(1/2+s)/sin(πs)=−Γ(s)Γ(1−s)ζ(1/2+s)/π$ (carrier $M[D]$ in reflected argument). Verified to $4·10^{-22}$ and
$1.7·10^{-44}$. First term $(Y_e−1)S$ reduces exactly to the Γ*-weighted $J(s)$, does **not** close to Γ·ζ·(rational) or polylog
($1/Γ*(iy)∋(iy)^{iy+1/2}e^{−iy}$). Arithmetic wall not crossable: Bose $|Γ*|²=1/(1−e^{−2πy})$ multiplies carrier Mellin by
$Γ(s)ζ(s)/(2π)^s$ → $ζ(s)ζ(3/2−s)$ (two factors on wrong weights), not $ζ(w)ζ(w+1)$.

**Merged to manuscript.** Ch.13 (13.24 even half; 13.39 Hadamard route; 13.40 8C.8(2); 13.42 Φ form + E(ρ/2) unification + constant
correction + ζ'-statistics); Ch.11 (OP-11.3 residual symmetry + correction $M_m→1/e$). AGENTS entry.

**Traps (do not repeat).**
- "$M_m→0$" is false; the tree-moment sequence converges to $1/e$ (n=1 term). Only the lower branch $C[2m−1]$ decays.
- The $c_ρ$ envelope constant is $π^{7/4}/√2$; the $K(0)=W(e^{−1})/(1+W(e^{−1}))$ factor is a saddle artefact (offset 1.0977).
- $Φ(s)$ is not elementary: the $log u$ under $1+u+log u$ lives *inside* the shifted power, and the $x<0$ sector carries branch phase $e^{−iπs}$ — naive sin(πt) cancellation overstates Φ by 1.63×.
- $c_B$-Hadamard: indicator vanishes on the corner rays θ=±π/4,±3π/4, so order/type/genus carry **no** radial-density info; the wall sits entirely in arg R.
- $γ(s)$ (Stirling continuation) is not D-finite; its Borel has the infinite lattice $±2πim$; do not hunt a finite holonomic recurrence for $C_even$.

### Session Results 2026-11-13 (cont., 4): non-vanishing of $E(s)$ on $\operatorname{Re}s=\tfrac14$ — the RH-criterion linchpin

`notes/NOTE_E_nonvanishing_2026-11-13.md`, `numerics/ch13_E_nonvanishing_2026-11-13.py` (mpmath dps 40).

Since $\Gamma$ has no zeros and $\Phi$ is non-vanishing on $\operatorname{Re}s=\tfrac14$ (min $4.919962$), the criterion "zeros of
$\xi(2s)$ on $\operatorname{Re}s=\tfrac14\Leftrightarrow$ RH" reduces *entirely* to **$E(\tfrac14+it)\neq0$**. This was attacked directly.

**Results (full non-vanishing still [open], sharp reduction obtained).**
- **(a) structural reduction $[twierdzenie+numeryka]$:** $|E(\tfrac14+it)|=\widetilde C_\Phi(2t)/(\sqrt{2\pi}\,t^{1/4})(1+O(t^{-1}))$, where
$\widetilde C_\Phi$ is the Bohr almost-periodic function of spectrum $\{\tfrac12\ln n\}$ (range $[0.76,5.68]$). Scaling
$t^{1/4}|E|\sqrt{2\pi}\in[0.753,3.203]$ on $t\le1981$. **Non-vanishing $\Leftrightarrow \inf_t\widetilde C_\Phi>0$** — one almost-periodic function, no
separate zeta input.
- **(b) sign $[numeryka]+[negatywne]$:** $\operatorname{Re}E(\tfrac14+it)<0$ only on $[0,t_0]$, $t_0=0.452090903082$, then positive for all $t\ge t_0$
(to $t=1981$, min $\operatorname{Re}E=+0.08666$). The "$\operatorname{Re}E<0$ throughout" hypothesis is **false**. $\operatorname{arg}E$ bounded
($|\operatorname{arg}|\le1.485$), no winding — the fast rotation lives in $\Gamma$ and $\Phi$ separately and cancels in $E$.
- **(c) lower bound $[numeryka]$:** on $[0,2000]$, $|E(\tfrac14+it)|\ge c=0.0977$ (min at $t\approx1981$); the minimum deepens from the older
$0.1551$ (which held only for $t\le50$), consistent with $t^{-1/4}$. Euler lead rigorous $[twierdzenie]$:
$|\zeta(\tfrac54-it)|\ge\zeta(\tfrac52)/\zeta(\tfrac54)=0.29194$.
- **(d) remaining gap, two equivalent routes $[otwarte]$:** (i) prove $\inf\widetilde C_\Phi>0$; (ii) argument principle — needs a *uniform*
$\operatorname{arg}E<\pi$ on the line (today numerically $\le1.485$) + control of the side $\operatorname{Re}s=0$ (the $s=0$ pole removed by
regularisation). Naive triangle dominance not workable $[negatywne]$ (the $\Sigma-\int$ cancellation is $99\%$).

**Traps (do not repeat).**
- The earlier "$|E|\ge0.1551$ on $\operatorname{Re}s=\tfrac14$" held **only for $t\le50$**; the true minimum deepens like $t^{-1/4}$ — do not cite
$0.1551$ as a global floor.
- $\operatorname{Re}E(\tfrac14+it)$ turns positive past $t_0\approx0.45$; a constant-sign (negative) argument for $E\neq0$ is dead.
- Do not try triangle dominance on the $\Sigma-\int$: the termwise cancellation is $\sim99\%$, so any crude upper bound exceeds the modulus.

### Session Results 2026-11-13 (cont., 5): the two routes to $E(\tfrac14+it)\neq0$ converge to ONE gap (+ rigorous $\operatorname{Re}\zeta>0$)

`notes/NOTE_E_infCPhi_2026-11-13.md`, `notes/NOTE_E_argument_principle_2026-11-13.md` (+ matching `numerics/` scripts, dps 40).

**Route A ($\inf\widetilde C_\Phi>0$) — `[otwarte]` + one structural correction.** $\widetilde C_\Phi$ is **not** bounded: it grows like
$\gamma^{1/4}$; the range $[0.76,5.68]$ in `NOTE_CPhi_Borel` is a **window artefact** ($\gamma\in[20,130]$). Correctly
$\widetilde C_\Phi(\gamma)=\sqrt{2\pi}(\gamma/2)^{1/4}|E(\tfrac14+i\tfrac\gamma2)|(1+O(\gamma^{-1}))$, so the genuine bounded Bohr
almost-periodic object (spectrum $\{\tfrac12\ln n\}$) is **$|E(\tfrac14+it)|$ itself**. Fourier–Bohr amplitudes are tree coefficients
$b_n=n^{n-1}e^{-n}n^{1/4}/n!=Y_e(-1/n)/(\sqrt{2\pi}n^{5/4})=1/(\sqrt{2\pi}n^{5/4}\Gamma^*(n))$ (singularity values of $K$ at $u=1/n$);
$\sum_{n\ge2}b_n=1.21858<\infty$ but the dominance test $\sum\sqrt{a_n^2+b_n^2}<A_0$ **fails** ($S(2..14)=3.38>A_0=2.46$):
positivity is not a "small perturbation of a constant".

**Route B (argument principle) — `[twierdzenie]`+`[numeryka]`, reduces to the same gap.** New rigour: the "Dirichlet series has
positive real part" guess is **false** ($2-\zeta(5/4)<0$); the correct proof is Euler product + $\arcsin$:
$|\arg\zeta(\tfrac54-it)|\le\sum_p\arcsin(p^{-5/4})=A=1.37683<\pi/2$, so
$\operatorname{Re}\zeta(\tfrac54-it)\ge\zeta(5/2)/\zeta(5/4)\cos A=0.05627>0$ uniformly (numerical inf $0.4138$). With
$\sqrt{2\pi}E=\zeta+R_1$ and (num.) $|R_1|\le0.28$ ($t\ge1$), one gets $\operatorname{Re}E\ge0.078$ (num.). Side $\operatorname{Re}s=0$:
$E(s)=-1/s+E_{\rm reg}$, $E(it)=E_{\rm reg}(it)+i/t$ (no zero near pole), $g(s)=sE(s)$ entire with $g(0)=-1\neq0$; winding around
$[0,\tfrac14]\times[0,30]$ is $0$.

**Convergence.** Both routes reduce to the SAME single estimate — uniform $\operatorname{Re}E(\tfrac14+it)>0$, i.e.
$|R_1(t)|<\operatorname{Re}\zeta(\tfrac54-it)\Leftrightarrow\inf\widetilde C_\Phi>0$: the divergent ladder tail $R_1$ ($99\%$ cancellation)
against the rigorous Euler-product floor. Numerical margin comfortable ($\operatorname{Re}\zeta-|R_1|\ge0.197$); the missing piece is a
**rigorous** uniform $|R_1|$ bound below $0.056$.

**Traps (do not repeat).**
- $\widetilde C_\Phi$ is NOT a bounded a.p. function; any "$\widetilde C_\Phi\in[\text{finite range}]$" quoted from a narrow $\gamma$-window is a window artefact — the truth is $\gamma^{1/4}$ growth. The bounded a.p. object is $|E(\tfrac14+it)|$.
- "Dirichlet series positive real part because $\operatorname{Re}s>1$" does not bound the argument below $\pi/2$; use Euler product + $\sum_p\arcsin(p^{-\sigma})$ instead (gives $1.37<\pi/2$ at $\sigma=5/4$).
- $|R_1|$ is a divergent-ladder tail with $99\%$ cancellation; only a rigorous (not numerical) uniform bound on it closes the argument principle.

### Session Results 2026-11-13 (cont., 6): kohorta R1–R4 (exact $R_1$ split, $\Psi_{\rm odd}$ closed form, $c_B$ decoupling, $\Phi$ non-symmetric) + bilateral identity §6.5

Four parallel subagents (R1–R4); notes in `notes/NOTE_{R1_rigorous,Psi_odd_closed,cB_minmodulus,Phi_symmetry}_2026-11-13.md` +
matching `numerics/`. Commit `95b13e1` = §6.5 + Remark 7.15a index fix.

**R1 (rigorous $|R_1|$) — `[twierdzenie]` split + `[negatywne]` on the crude bound.** The divergent Gevrey-1 Stirling ladder
resums **exactly** (inner Stirling series has exact sum $1/\Gamma^*(n)-1$), **no** Borel remainder: $R_1(t)=S_1(t)-J(t)$ with
$S_1=\sum_n n^{it}n^{-5/4}(1/\Gamma^*(n)-1)$, $J=\int_0^\infty x^{-5/4+it}dx/\Gamma^*(x)$; $|S_1|\le c_A=0.1155$ (Robbins
$e^{-1/(12n)}<1/\Gamma^*<e^{-1/(12n+1)}$), $J=O(e^{-(\pi/2-\varepsilon)|t|})$ (Paley–Wiener). **The uniform $|R_1|<0.056$ is FALSE for
every $T_0$**: $\limsup_t|R_1|=c_A=0.1155>0.0563$ (Kronecker on $t\ln p$). The earlier "$\le0.28$, margin $\ge0.197$" was a
sparse-grid artefact. Remaining: the **pointwise** $|R_1(t)|<\operatorname{Re}\zeta(\tfrac54-it)$ $(\Leftrightarrow\operatorname{Re}E>0)$, now with
positive coefficients $n^{-5/4}/\Gamma^*(n)$, $c_n>0$ and homogeneous phase $\cos(t\ln n)$ — one van-der-Corput/Kronecker estimate,
the *same wall as $c_B$* but simpler.

**R2 ($\Psi_{\rm odd}$) — `[twierdzenie]` closed form, `[negatywne]` refutation.** $G_o$ and $G_e$ are the **one** master action
$\mathcal G(p)=p\coth p-1+\log(\sinh p/p)$ read on two axes ($G_o(q(p))=\mathcal G(p)$, $q=p\coth p-1$; $G_e(t)=-\mathcal G(i\pi t)$, verified
$10^{-46}$), giving $\Psi_{\rm odd}(s)=\frac1i\int_0^\infty q'(p)[(\mathcal G+i\pi)^{-s}-(\mathcal G-i\pi)^{-s}]dp$, $q'=\coth p-p/\sinh^2p$ — the
same "closed form" strength as $\Phi$. **$\Psi_{\rm odd}=\Phi-\tfrac12$ is refuted** ($c(s)=\Phi/i-\Psi_{\rm odd}$ not constant; the "$\approx0.85$"
is a one-point coincidence). Zero $s_0=2.95031$ is **native** (one-fold, unrelated to $\Phi=\tfrac12$). **Correction: "$ \Phi<0$ for $s>0$"
is false** — $E$ (hence $\widetilde\Phi$) has its own zero at $s_E=3.33169$.

**R3 ($c_B$) — `[twierdzenie]` decoupling, still conditional.** $R=1+e^{-iy}A$ with slow envelope $A=\sum_{n\ge2}n^{-3/2}e^{iy/n}$
($|A'|\le0.341$); $|R|\ge|1-|A||$ and $R=0\iff(|A|=1$ **and** $\arg A\equiv y+\pi)$. Level $|A|=1$ *is* attained ($y\approx292920$) but the
phase never aligns there ($\min|R|\ge0.20$); the "dominant $n=2$ + rest" route is dead (rest mass $1.2588>0.6464=195\%$). Dip is
**plateau**: $0.12263$ @ $42218.54$, stable to $y=3\cdot10^5$. $c_B=\tfrac1{2\pi}$ unchanged — conditional on $\inf|R|>0$ and $\mu(R)=0$.

**R4 ($\Phi$ symmetry) — `[negatywne]` (re-derived, sharper).** $Q(s)=\Phi(s)/\Phi(\tfrac12-s)=\tfrac{\Gamma(\tfrac12-s)}{\Gamma(s)}D(s)$,
$D(s)=E(s)/E(\tfrac12-s)$ — all non-elementary content in $D$. PSLQ (dps 40→45, basis $\{1,\sigma,\log2,\log\pi\}$): $0/4$ authentic. The
$\log u$ blocker is a **non-homogeneity theorem**: $x(u)=1+u+\log u$ has $x(\lambda u)-x(u)=(\lambda-1)u+\log\lambda$, so the terms
$1,u,\log u$ scale inconsistently and no substitution realizes $s\leftrightarrow\tfrac12-s$.

**Bilateral identity (§6.5, new + index fix).** `06_Zeta_Connections.md` §6.5: **Thm 6.18 (coverage)**
$\sum_{n\ge0}\zeta(a-n)(-s)^n=\sum_k k^{-a}/(1+sk)-(\pi/\sin\pi a)s^{a-1}$ (Jonquière + Euler reflection); **Cor 6.18.1 (duality)** is its
*tautological* corollary (the two $\pi$-terms cancel to $\sum_kk^{-a}$). **Remark 7.15a had an index inconsistency, not a sign
error**: the definitions said $n\ge1$ while the closed forms $\sum_kk^{1/2}/(k-x)$ and the Borel form $\tfrac1wF(\tfrac1w)-\tfrac{\pi}{\sqrt w}$
use $n\ge0$; fixed to $n\ge0$, whereupon $L+\tfrac{\pi}{\sqrt w}+G(-\tfrac1w)=+\zeta(\tfrac12)$ is correct as written.

**Traps (do not repeat).**
- "$|R_1|\le0.28$, margin $\ge0.197$" is a sparse-grid artefact; the true limsup is $c_A=0.1155$ — any "crude uniform bound below $0.056$" route is dead, use the pointwise coupling instead.
- $\Psi_{\rm odd}\ne\Phi-\tfrac12$ and $\Psi_{\rm odd}/\Phi\nrightarrow1$; "$\approx0.85$" is one-point.
- "$\Phi<0$ for all $s>0$" is false ($s_E=3.33169$); $\Phi$ and $E$ coincide as zero sets ($1/\Gamma$ entire).
- Remark 7.15a: $n\ge1$ definitions are inconsistent with the closed forms $\sum_kk^{1/2}/(k-x)$ (= $n\ge0$); the duality sign flips with the convention.
- $G_a(x)=\sum_k k^{1-a}/(k-x)$ diverges as raw partial sums — evaluate as the power series $\sum_n\zeta(a+n)x^n$ ($|x|<1$), else PSLQ/quadrature return garbage.

### Session Results 2026-11-13 (cont., 7): seven-subagent kohorta — master-inverse 𝒳, χ-twisted coverage, c_B phase attack, parity duality, Ψ_odd→E, R1 sign coupling, golden fifth

Seven parallel subagents + an inverse-Gp series computation, merged to the manuscript (§4.4c/§4.7i/§6.5/§13.32/§13.39/§13.42) and this log. All mpmath dps-40..60, deterministic, controlled PSLQ (stability test), no `nsimplify`/`identify`. Notes in `notes/NOTE_*_2026-11-13.md`; scripts in `numerics/ch*_2026-11-13.py`.

**GoGp (master-inverse) — `[twierdzenie]`.** $z=\mathcal G(p)=w f(w)$, $w=p^2$, inverted by Lagrange-Bürmann: the master-inverse
**is the even part** $\boxed{\mathcal G^{-1}\equiv\mathcal X=\mathcal E}$, with $G_o^{-1}=q\circ\mathcal G^{-1}$. Series (exact rationals):
$p^2(z)=2z+\tfrac29z^2+\tfrac4{405}z^3-\tfrac{26}{42525}z^4-\tfrac{68}{1148175}z^5+\cdots$;
$\mathcal X(z)=\sqrt{2z}(1+\tfrac z{18}+\tfrac{z^2}{1080}-\tfrac{139z^3}{680400}-\tfrac{571z^4}{146966400}+\cdots)$. **Purely rational bridge** from
Bernoulli ($\zeta(2n)$, which carries $\pi^{2n}$) to odd Nemes $C[2k+1]$ — the $\pi$ factors cancel, no residue calculus: a cleaner proof of
the lower branch $\zeta_*(\tfrac32-m)=\sqrt{2\pi}(-1)^m(m-1)!2^{m-1}C[2m-1]$. `numerics/ch04_Go_Gp_duality_2026-11-13.py`,
`ch04_invGp_master_2026-11-13.py`, `notes/NOTE_Go_Gp_duality_2026-11-13.md`. Written into §4.4c.

**inverse-Gp → half-zeta substitution — `[twierdzenie]` but no new ζ formula.** The user asked: substitute inverse Gp into the zeta
series for a "new half-zeta law". Result: the lower lattice is $\zeta_*(3/2-m)=\sqrt{2\pi}\cdot\mathbb Q$ (√(2π)·wymierna on both branches),
and the downward recurrence $\zeta(3/2-m)=\zeta_*-\sum_{j\ge1}r_j\zeta(3/2-m+j)-$tail (triangular since $r_0=1$) **reproduces** ζ at half
integers exactly (ζ(1/2)=−1.4603545… diff 0.0; ζ(−1/2), ζ(−3/2), ζ(−5/2) to $10^{-42}$). **But** this is the functional equation in disguise —
seeds ζ(1/2), ζ(3/2) stay transcendental; **no new closed form for ζ**. `numerics/ch04_invGp_halfzeta_2026-11-13.py`.

**G1 (χ-twisted coverage) — `[twierdzenie]` identity, `[negatywne]` golden value.** For primitive non-principal χ, $L(s,\chi)$ is entire so the
Jonquière expansion has **no singular term**; $\sum_{n\ge0}L(a-n,\chi)(-s)^n=\sum_k\chi(k)k^{-a}/(1+sk)$ with $R_\chi(a)=0$ (the reflection
term of Thm 6.18 comes from the ζ pole, which $L(s,\chi)$ lacks). τ(χ) enters only via the functional equation (root number → radius 2π/q).
Verified $10^{-17}$–$10^{-29}$ for χ₅,χ₄,χ₃. **But** $a\to1$ recovers only $L(1,\chi_5)$; its value $\tfrac2{\sqrt5}\ln\phi=0.43040894$ is the
Dirichlet class-number (digamma) formula, independent of coverage. **The golden value is NOT a coverage theorem** — hence the golden/Fibonacci
thread stays a separate note, not a §13 problem. §6.5: Thm 6.18.3, Cor 6.18.4, Remark 6.18.5. `notes/NOTE_twisted_coverage_2026-11-13.md`.

**W2 (c_B phase attack) — 3 `[twierdzenie]` + dip correction; still conditional.** With $\delta=y+\pi-\arg A$:
(V.1) exact $|R|^2=(1-|A|)^2+2|A|(1-\cos\delta)$, i.e. $|R|=\mathrm{dist}(A(y),-e^{iy})$ (verified $10^{-15}$–$10^{-11}$); (V.2)
$A=e^{iy/2}w$, $w$ carries only negative frequencies $[-1/2,-1/6]$, so $\delta=y/2+\pi-\arg w$ is a mean-slope-½ sawtooth (corrects the
$\omega_2=\tfrac12\ln2$ confusion — that spectrum is $\widetilde C_\Phi$, not $R$); (V.3) $|w'|\le0.4647004$ so $\delta'>0$ for $|A|>0.9294$ — the
alignment set is a **discrete lattice** on the unit level. **Dip correction `[numeryka]` (dps-60):** alignment-lattice scan ($[0,5\cdot10^4]$,
4408 points) shows $|A|$ spans $[0.001,1.256]$ (the "$\sup|A|<1$" hope is false), and $\min|R|=0.11177$ @ $y\approx31671.63$ ($|A|=0.8899$) —
**deeper than 0.1226** @ 42218.54. So the dips descend non-monotonically (0.144→0.1226→0.1118): the min-modulus is **open, not plateaued**.
$c_B=1/(2\pi)$ unchanged, conditional; the gap is now cleanest as: the two sets $\{y:|A|=1\}$ and $\{y:\arg A\equiv y+\pi\}$ are separated uniformly.
`notes/NOTE_cB_vdc_2026-11-13.md`. §13.39 update appended.

**Parity (ζ(2n)↔Y_e, ζ(1/2±n)↔Y_o) — `[twierdzenie+numeryka]`, verdict reframe.** (a) $C[2k]=\gamma_k/(2k-1)!!$, $\gamma=$ Stirling coeffs of
$\Gamma^*$ read from $\exp\sum B_{2m}w^{2m-1}/(2m(2m-1))$ — each even Nemes coeff a rational poly in ζ(2m); (b) $C[2m-1]=\tfrac{(-1)^m}{2^m(m-1)!}\sqrt{\tfrac2\pi}\zeta_*(\tfrac32-m)$
verified $10^{-20}$–$10^{-37}$ (tail $R_J$ mandatory); (c) $Y$'s half-integer content lives entirely in $q'$ in the unified package. Sharp new data:
$G_e(t)=1-\pi t\cot\pi t-\log\tfrac{\sin\pi t}{\pi t}$ (purely trigonometric, $=-\mathcal G(i\pi t)$ exactly, diff=0.0) and the **sharp reflection**
$\Gamma^*(z)\Gamma^*(-z)=1/(1-e^{-2\pi iz})$ (Bose factor) — $Y_e$ self-dual only after absorbing Bose. **Reframe, not a roadmap**: ζ_* has no
functional equation (one-sided poles), anchors are discrete, and the RH hinges ($F$, $c_B$) have $1/\Gamma^*$-weights in the **even** sector —
the parity split does not separate the "easy" part from the min-modulus wall. §4.7i + reflection correction in §4.7h (was "$\Gamma^*\Gamma^*=1$").
`notes/NOTE_parity_duality_2026-11-13.md`.

**W3 (Ψ_odd→E) — EGF bridge `[twierdzenie]`, $\Psi_{\rm odd}\Gamma/(2\pi)=E$ `[negatywne]`.** Substituting the triple unification into
$\kappa(x)=\sum C[2k+1](2x)^k$ gives **exactly** $\kappa(x)=\tfrac12[1-B(-x)]$, $B(w)=\sum E(m)w^{m-1}/(m-1)!$ — the odd kernel IS the exponential
generating function of the spectral sequence $\{E(m)\}$ (the affine $\tfrac12 x$ = the $m=1$ gap). Compact residue form
$G_o^{-1}(x)=\tfrac{1-E(1)}2 x+\tfrac12\mathrm{Res}_{u=0}[\log(1+\tfrac{x}{u+\log(1-u)})-\tfrac{x}{u+\log(1-u)}]$. But
$J(s)=\Psi_{\rm odd}\Gamma/(2\pi)-E=-c(s)\Gamma/(2\pi)$ with $c=\Phi/i-\Psi_{\rm odd}$ (verified $10^{-42}$, $s=1,3,5,8$) — the sign flip at $s=3$ is
**explained**, both halves descend to the one $E$ through different transforms. §13.32 closed. `notes/NOTE_Psi_odd_to_E_2026-11-13.md`.

**W1 (R1 pointwise) — reduction to $\inf F>0$ `[otwarte]`.** Exact sign coupling $\sqrt{2\pi}\operatorname{Re}E=F-\operatorname{Re}J$,
$F(t)=\sum w_n\cos(t\ln n)$, $w_n=n^{-5/4}/\Gamma^*(n)>0$, and $F=\operatorname{Re}\zeta(\tfrac54-it)+\operatorname{Re}S_1$ (same kernel, positive
coefficients). Correction: $n=1$ does not vanish ($\Gamma^*(1)=1.0844$, $w_1=0.9221$, $c_1=0.0779$). Small-$t$ side closed routinely
($|E'|\le25.668$ → grid certificate). **The whole RH fulcrum is now ONE statement**: $\inf_t\sum_n n^{-5/4}\Gamma^*(n)^{-1}\cos(t\ln n)>0$ — the
same wall as $\inf\widetilde C_\Phi>0$ and $\inf|R|>0$. Numerically $\inf F\ge0.358$ (dips, $t\le2000$). `notes/NOTE_R1_pointwise_2026-11-13.md`. §13.42 (e).

**G2 (golden fifth roots) — cosmetic.** Fifth-root values $c(1/5)=c(4/5)$, $c(2/5)=c(3/5)$ orbit under the degree-4 Chowla–Selberg field; the
only non-cosmetic content $\sin(2\pi/5)=\phi\sin(\pi/5)$, $\sin(\pi/5)\sin(2\pi/5)=\sqrt5/4$ is a trigonometric identity, not new. Stays a note
(`notes/NOTE_golden_fifth_2026-11-13.md`), not promoted.

**Traps (do not repeat).**
- The correction "Γ*(z)Γ*(−z)=1" in §4.7h was wrong: the sharp relation is $\Gamma^*(z)\Gamma^*(-z)=1/(1-e^{-2\pi iz})$ (Bose), and it is $Y_e$ (not Γ*) that is involutive. Do not re-assert "$\Gamma^*\Gamma^*=1$".
- "$M_m\to0$" / "$|R_1|<0.056$" / "dip plateau at 0.1226" are all superseded: $M_m\to1/e$, $\limsup|R_1|=c_A=0.1155$, running min $|R|=0.1118$ (still open).
- ζ(2n) FE-pairs with ζ(1−2n)=−B_{2n}/2n, **not** ζ(−2n)=0 (off-by-one).
- The $Y_e$ inside the ProductLog Mellin and inside the §8C decomposition must be $(Y_e(1/z)-1)$, not $Y_e(1/z)$ (the −1 is not disposable).
- χ-twisted coverage has **zero** reflection term; do not add a $\tau(\chi)$-proportional correction — the Gauss sum only sets the radius.
- The inverse-Gp downward recurrence is the functional equation in disguise; do not report it as a "new zeta formula".

### Session Results 2026-11-14: kohorta #2 (A/B/C + symetria faza↔miara + kontur Thm 4.13) and the ten-subagent kohorta #3

Two batches merged in one clean commit. First the leftover cohort-#2 items (β-mirror, seed-rank, golden seed — all NEGATIVE)
plus two structural threads (phase↔measure duality, HypergeometricU contour) from the even/odd asymmetry. Then a ten-subagent
cohort attacked the three main research directions of record — (I) the RH-criterion linchpin **Problem 13.42e**, (II) the two
Diophantine classes `{1/n}` vs `{ln n}` behind **c_B** (13.39) and **OP-7.2**, (III) Carlson canonicality of **Problem 13.24** — plus
structural follow-ups. All mpmath deterministic (dps 30–110), no `nsimplify`/`identify`, PSLQ only with the dps-stability test.

**Cohort #2 (resolved; `notes/NOTE_*_2026-11-14.md` + `numerics/ch*_2026-11-14.py`).**
- **A — β-lustro / master-action 𝒢_odd `[negatywne]`.** There is **no** odd master-action with Euler coefficients whose inversion
  gives even Nemes $C[2k]$ directly, because inversion (reversion) is a bijection and uniquely forces the **Bernoulli** coefficients
  (i.e. $\mathcal G(p)=p\coth p-1+\log(\sinh p/p)$); all seven trigonometric candidates fail in exact rational arithmetic.
  `NOTE_beta_euler_mirror_2026-11-14.md`.
- **B — half-integer seed rank `[numeryka]` calibrated, no new relation.** No low-weight (≤3) algebraic relation in
  $\{\zeta(3/2+m)\}_{m\ge0}$ (or with $\zeta(1/2)$) survives the PSLQ dps-stability test (40/50/60). Method calibrated: it detects
  $\zeta(2)=\pi^2/6$, the FE relations, and trivial duplication, but **invents nothing** for $\zeta(3)$/$\zeta(5)$.
  `NOTE_halfint_seed_rank_2026-11-14.md`.
- **C — golden seed φ `[negatywne]`.** χ₅ is even; ln φ appears only once, in $L(1,\chi_5)=\tfrac2{\sqrt5}\ln\phi$ (the Dirichlet
  class-number / digamma formula), independent of coverage. No closed half-integer ladder $L(\tfrac12+m,\chi_5)$ in φ, ln φ, √5, π.
  `NOTE_golden_seed_ladder_2026-11-14.md`.
- **Phase↔measure symmetry of W `[twierdzenie+numeryka]` (verdict: (a) single-centre duality).** The same Lambert object appears as
  *phase* in the even sector and *measure* in the odd sector — resolved precisely: the real phase is $\varphi(t)=t-1-\log t$, its
  Legendre–Fenchel dual is $\varphi^*(s)=-\log(1-s)$, and the **inverse** $x=\varphi(t)\iff t=-W(-e^{-1-x})$ makes the Lambert weight
  **exactly** the inverse-Jacobian $d\varphi^{-1}/dx = t/(t-1) = W/(1+W)$ (no sign/rotation). Both sectors are Laplace transforms in
  the SAME φ, differing only by the **branch sign** ($\rho_{\rm even}=W_{-1}/(1+W_{-1})-W_0/(1+W_0)$ = sum-of-magnitudes;
  $\rho_{\rm odd}$ = difference) and the Laplace parameter $z$ vs $1/z$. The switch is a real change of variable (Legendre), NOT a Wick
  rotation nor the Bose factor (those separate even/odd and the imaginary-axis defect respectively). Verified to 10⁻⁶¹.
  `NOTE_phase_measure_symmetry_2026-11-14.md`.
- **Contour Thm 4.13 under deformation `[negatywne]` + precise.** (P1) Thm 4.13 (HypergeometricU contour) equals the master-action form
  to ~1.4·10⁻⁴¹ on the real axis. (P2) The cut of $\Gamma(0,\cdot)$ is $(-\infty,0]$; for $\arg z=\theta\neq0$ one of
  $U(1,1,(x\pm i\pi)/z)$ crosses it at $x=\mp\pi\cot\theta$; the W-weight has **square-root** (not pole) singularities at
  $x=(2k+1)i\pi$; the real axis is legitimate only for $z>0$. (P3) The upper arc decays only like $(\text{const}+\log R)/R$, so closure
  collects cut lips, not residues ⇒ **no keyhole**. (P4) $Y_o$ admits **no** elemental-phase keyhole of $\varphi(t)=t-1-\log t$ type; the
  U/W-weight contour is structural (Lambert measure + resolvent kernel, log×sqrt singularity) — consistent with Remark 4.7i/4.7h.
  `NOTE_HyperU_Yo_deform_2026-11-14.md`.

**Cohort #3 — headline: Problem 13.42e (the RH-criterion linchpin $E(\tfrac14+it)\neq0$) is CLOSED, modulo trivial interval bookkeeping.**
Three independent threads assemble the positivity:
1. **Apollonius infimum `[twierdzenie]` — `NOTE_inf_Re_zeta_2026-11-14.md`.** The standing floor
   $\operatorname{Re}\zeta(\tfrac54-it)\ge0.0563$ (`NOTE_E_argument_principle` (AP.2)) is **decoupled and false**: it multiplies
   $|\zeta|_{\min}=0.2919$ (attained only at $\theta_p\equiv\pi$) by $\cos(\arg_{\max})$ (attained only at max-tilt, where $|\zeta|$ is larger).
   The correct joint bound follows from the Bohr reduction $\inf_t\operatorname{Re}\zeta=\inf_{\mathbb T^{\mathcal P}}\operatorname{Re}\prod_p(1-p^{-5/4}e^{i\theta_p})^{-1}$,
   the Apollonius-circle coupling $\rho_-(\psi)=(1+r)^{-1}(1+\psi^2/(2r)+O(\psi^4))$ (each prime's minimal modulus **grows** with its
   argument), strict convexity $\ell_p''>0$, and an envelope-theorem argument giving a **unique global min** at the fixed point
   $\sum_p\arcsin(\lambda p^{-5/4}/\sqrt{1+\lambda^2})=\arctan\lambda$ ($\lambda^*=3.82416$, $\Psi^*=1.3150$):
   $$\boxed{\;\inf_{t\in\mathbb R}\operatorname{Re}\zeta(\tfrac54-it)=0.205861182784\cdots>c_A=0.1155\;}$$
   (margin 0.0904 = +78%). Corrections: $A=\sum_p\arcsin(p^{-5/4})=1.36040$ (not 1.3768); the "all-$\theta_p\equiv\pi$" config gives
   modmin=0.2919, **not** the min of $\operatorname{Re}\zeta$. Independent re-check by the orchestrator confirmed the unique-min structure.
2. **J-decay `[twierdzenie]` — `NOTE_R1_decay_2026-11-14.md`.** **Correction: the decay rate of $J(t)$ is $\pi$, not $\pi/2$.** The strip for
   $h(u)=e^{-u/4}/\Gamma^*(e^u)$ has width $2\pi$ ($1/\Gamma^*$ analytic on $\mathbb C\setminus(-\infty,0]$), giving the single-constant bound
   $|J(t)|\le M e^{-\pi|t|}$, $M=2\int_0^\infty r^{-5/4}\Gamma^*(r)|\sin(\pi r)|dr=15.05000304318\cdots$, asymptotics $|J|\sim\sqrt{2\pi}e^{-\pi t}/t$.
   Boundary values $|1/\Gamma^*(iy)|=\sqrt{1-e^{-2\pi y}}$, $|1/\Gamma^*(-r)|=2\Gamma^*(r)|\sin(\pi r)|$ (verified 10⁻⁴⁸). Full digits
   $c_A=\zeta(5/4)-\zeta_*(5/4)=0.11549817138828524438\cdots$, $\zeta_*(5/4)=4.47961365445465813630\cdots$. Threshold $T_0(\delta)=\tfrac1\pi\ln(M/\delta)$.
3. **Argument-principle box `[twierdzenie]` — `NOTE_E_ap_box_2026-11-14.md`.** Side $\operatorname{Re}s=0$ closed: $E(it)=E_{\rm reg}(it)+i/t$,
   $E_{\rm reg}(0)\approx1.577\neq0$, $\min|E(it)|\approx0.19>0$. **Correction: the horizontal sides $\operatorname{Im}s=\pm T$ do NOT vanish**
   (bounded Bohr-a.p., spectrum $\{\ln n\}$), fixing the false "$\to0$ by Riemann–Lebesgue" in `NOTE_E_argument_principle` §1(iv). Winding
   $g(s)=sE(s)$ = 0 for $T=5,10,20,50,100$.
**Assembly.** $F(t)=\sum_n n^{-5/4}\Gamma^*(n)^{-1}\cos(t\ln n)=\operatorname{Re}\zeta(\tfrac54-it)+\operatorname{Re}S_1(t)$ with
$|S_1(t)|\le c_A$ uniformly, so $F(t)\ge\operatorname{Re}\zeta-c_A\ge0.2059-0.1155=0.0904>0$ **for every t** (upgrading the numerical
$\inf F\ge0.358$ of `NOTE_R1_pointwise` to a rigorous positive floor). Then $\sqrt{2\pi}\operatorname{Re}E(\tfrac14+it)=F(t)-\operatorname{Re}J(t)
\ge0.0904-15.05e^{-\pi t}>0$ for $t\ge1.63$, plus the established grid certificate on $[0,1.63]$ ($|E'|\le25.668$). **⇒ $E(\tfrac14+it)\neq0$
for all $t$.** Residual: only interval bookkeeping of $\lambda^*$, $F(\lambda^*)$ (trivial at 78% margin).

**Other cohort-#3 results.**
- **Two almost-periodicity classes `[twierdzenie]` — `NOTE_two_AP_classes_2026-11-14.md`.** The $c_B$ object $R(y)=1+\sum_{n\ge2}n^{-3/2}e^{iy/n}$
  has spectrum in $\mathbb Q$ (rank 1, commensurable ⇒ **limit-periodic**, solenoid phase space), while $F(t)$ has spectrum in
  $\operatorname{span}_{\mathbb Z}\{\ln p\}$ (rank $\aleph_0$, $\mathbb T^{\mathcal P}$). The wall is distinguished by the **rank of the spectrum**, not
  the weight form. **New record** $|R|_{\min}=0.0668$ at $y=205841.53$ (resonance $y/(2\pi)=2520k\pm0.7$, $2520=\operatorname{lcm}(1..10)$),
  descent exponent $\alpha\lesssim0.1$ (Diophantine-sensitive, no plateau to $10^6$).
- **Carlson canonicality of $C_{\rm even}$ `[twierdzenie]` — CLOSES Problem 13.24 even half. `NOTE_Ceven_carlson_2026-11-14.md`.** $\gamma(s)$
  has maximal type (interpolates $\gamma_n\sim\tfrac1\pi\Gamma(n)(2\pi)^{-n}\sin\tfrac{\pi n}2(1+O(n^{-2}))$) so Carlson applies not to it but to
  $C_{\rm even}(s)=\gamma(s)\sqrt\pi/(2^s\Gamma(s+\tfrac12))$, whose indicator is $h(\theta)=\tfrac\pi2|\sin\theta|-\cos\theta\log(4\pi^2)$, type
  $\pi/2<\pi$. Stokes competitors $e^{\pm2\pi ims}$ have type $\ge2\pi>\pi$ and the boundary competitor $\sin(\pi s)$ type $\pi$ — the ambiguity
  is **real** as agreement on $\mathbb Z$, but **excluded** by Carlson (Borel singularity at $|u|=2\pi$ vs Carlson constant $\pi$, gap $\pi$).
  **Asymmetry closed on both sides**: odd by rationality $E(s)$, even by type $<\pi$.
- **Orbit $z\leftrightarrow1/z$ `[twierdzenie]` — `NOTE_orbit_operator_2026-11-14.md`.** $H_0$ (order-0 Hankel) is an involution
  $H_0^2=\mathrm{id}$ acting in Mellin as reflection $s\leftrightarrow1-s$ with factor $\Gamma(s)/\Gamma(1-s)$; $\mathcal L H_0 f(s)=\tfrac1s\mathcal L f(1/s)$
  (verified 10⁻⁶²). But $\rho_{\rm odd}=(2/\pi)H_0[\rho_{\rm even}]$ **fails** (ratio 0.89→0.43); the even↔odd exchange is a **pointwise reflection**
  $T[\rho]=2b-\rho$, $b=W_{-1}/(1+W_{-1})$, $a=|W_0/(1+W_0)|$, i.e. the Wick rotation $G_e=-\mathcal G(i\pi t)$ read at measure level — NOT an integral
  operator. Closed forms $\mathcal L[\rho_{\rm even}]=e^s s^{-s-1}\Gamma(s+1)$, $\mathcal L[\rho_{\rm odd}]=e^s s^{-s-1}[\Gamma(s+1,s)-\gamma(s+1,s)]$ (10⁻³²).
- **Completely monotone Lambert densities `[twierdzenie]` — `NOTE_CM_lambert_densities_2026-11-14.md`.** $\rho_{\rm even}$ is CM with positive
  Bernstein measure $\delta_0+\sum_n n a_n\delta_n+\mu_c$ ($a_n=n^{n-1}e^{-n}/n!$), giving the exact Stieltjes decomposition
  $\sqrt{\tfrac{2\pi}{z}}\Gamma^*(z)=\tfrac1z+\sum_{n\ge1}\tfrac{n a_n}{n+z}+\int_1^\infty e^{-z(t-1-\log t)}\tfrac{dt}{t}$ (the continuum part enters with
  measure $dt/t$, NOT $dt$ — the trap was the Jacobian $dx=\tfrac{t-1}{t}dt$); asymptotics $\rho_{\rm even}\sim\sqrt{2/x}$ ($x\to0$),
  $\rho_{\rm even}=1+1/x+O(x^{-2}\log x)$. **$\rho_{\rm odd}$ is NOT CM**: $\rho_{\rm odd}'''(0)=32/8505>0$ breaks CM at order 3 (it is a difference
  of two CM functions) — the same constant as the rational moment $E(4)=32/8505$.
- **$F_H$ sublevel / min-modulus (OP-7.2) `[numeryka]` — `NOTE_FH_minmodulus_OP72_2026-11-14.md`.** Deep-tail sublevel measure is **42× below**
  Rayleigh at ε=0.06 (relaxing to 1.34× excess at ε=0.40), local exponent β(ε): 5.0→4.5→3.6→2.8 (always >2) — $|\Phi|$ repels zero *more* than a
  smooth field, so the accessible min-modulus is larger (left strip **safer**). Records $|\mathcal F_H|$: 0.5926 (T=231) → 0.3418 (758) → 0.2907
  (9043) → 0.2092 (31672) → **0.1837 (T=63339)**; α≈0.16 (never $T^{-1/2}$). Mechanism confirmed: shifting the deep dips by $2\pi\operatorname{lcm}(1..9)=15833$
  reproduces fresh dips — the record set is **periodic in commensurable scales**.
- **Bose constants $\Xi_k$ `[negatywne]` + conjecture — `NOTE_Xi_transcendence_2026-11-14.md`.** All $I_{a,b}$ (hence $\Xi_k$, $B_k$) are Taylor
  coefficients of one two-variable function $\mathcal F(s,\beta)=2\sum_n\mathcal G(\tfrac{\beta-s}{2},\tfrac{-\beta-s}{2};2\pi n)$ (two-point
  incomplete Gamma). Master set = two objects: one-point $g_p$ (diagonal, closed by Hermite) and two-point $\mathcal G$ (off-diagonal,
  irreducible to $g$). PSLQ (basis 13, dps 110, stability test): $B_3$ gives the authentic constant vector $[-3,4,4]$ (residual 10⁻¹⁰³); every $\Xi_k$
  drifts/plateaus ⇒ no relation survives. Iterated integrals: two letters $\omega=dt/(1+t^2)$, $\xi=t\,dt/(1+t^2)$ with irrational ratio
  $\tan v$ (no shuffle↔stuffle duality) ⇒ **Abel constants, not MZV**. Conjecture `[otwarte]`: transcendence degree $\lceil k/2\rceil-1$ per level
  over $\mathbb Q(\pi,\gamma,\log2\pi,\{\gamma_j\},\{\zeta(2m+1)\},\{\mathrm{Cl}_n,\mathrm{Li}_n\})$, same caveat as Stieltjes constants.
- **Minima of $E$ vs zeta zeros `[negatywne]` — `NOTE_Re_zeta_minima_2026-11-14.md`.** The user's observation (local minima of
  $\operatorname{Re}E(\tfrac14+it)$ ≈ $\operatorname{Re}\zeta(\tfrac54-it)$ cover the zeros) is **real only for the first ~12 zeros** and is a low-height
  artefact: $\delta_n=t_{\min}-\gamma_n$ is $\le0.09$ for $n\le12$ then grows to $O(1)$ (max 1.67), oscillating, not →0; and minima **disappear**
  between close zero pairs as the zeros densify (ratio →0.58). Mechanism: for $\sigma>1$ everything is governed by prime phases (absolutely
  convergent Euler product); decisive test — as $\sigma\to\tfrac12$ the offset **grows** (minima tend to stationary points of
  $\operatorname{Re}\zeta(\tfrac12+it)$, which lie *off* the zeros). Not a bridge to RH (the linchpin is positivity, already closed above).

**Merged to manuscript.** Ch.13 13.42e (ζ-side fundable by the Apollonius inf + J decay; the R1 positivity floor) — see below; 13.24 even half
closed by Carlson; 13.39 rank-of-spectrum distinction + new record |R|=0.0668.

**Traps (do not repeat, this session).**
- The floor $0.0563$ = $|\zeta|_{\min}\cos(\arg_{\max})$ is decoupled and false; the joint Apollonius bound gives 0.2059 (inf), and the "all-θ≡π"
  configuration is modmin (0.2919), never the Re-minimum.
- $A=\sum_p\arcsin(p^{-5/4})=1.3604$, not 1.3768 (the latter came from a too-coarse tail $\sum_{(n,210)=1}n^{-5/4}$ instead of the prime/first-zeta tail).
- $J(t)$ decays at rate $\pi$ (strip width $2\pi$), not $\pi/2$; the boundary has the $\Gamma^*(r)|\sin(\pi r)|$ factor (dropping it undercounts $M$ ~4×).
- The horizontal sides of the AP box do NOT vanish (bounded Bohr); "$\to0$ by Riemann–Lebesgue" is wrong.
- In $\rho_-(\psi)$ use only the $-$ branch (the $+$ branch gives *larger* modulus at the same argument).
- The continuum part in the Stieltjes decomposition carries measure $dt/t$, not $dt$ (Jacobian $dx=\tfrac{t-1}{t}dt$).
- `mp.zeta(s,a)` is Hurwitz zeta, not a derivative; the derivative is `mp.zeta(s, derivative=k)`.
- The "$E(1/4+it)$ minima at γ_n" coincidences break past n≈12 (low-height artefact); do not cite it as a law.

### Session Results 2026-11-14 (cont.): $E(s)=\sum-\int$ as an Abel–Plana discrepancy (Remark 2.10.2)

Written up in `02_Ye_Function.md` as **Remark 2.10.2** (after Remark 2.10.1, before §2.4.3). Script:
`numerics/ch02_abelplana_E.py` (mpmath, dps 30).

**The object.** For $\varphi_s(x)=x^{x-1+s}e^{-x}/\Gamma(x+1)=Y_e(x)x^{s-3/2}/\sqrt{2\pi}$ (note:
$x^{x-1+s}e^{-x}/\Gamma(x+1)=Y_e(x)x^{s-3/2}/\sqrt{2\pi}$ by Stirling's definition of the reciprocal
$\Gamma^*$), the Abel–Plana discrepancy is
$$E(s):=\sum_{n\ge1}\varphi_s(n)-\int_0^\infty\varphi_s(x)\,dx.$$

**Two disjoint convergence strips (this is the key correction), all verified.** Near the origin
$Y_e(z)=\sqrt{2\pi z}\,/\Gamma^*(z)\sim\sqrt{2\pi z}$ (so $Y_e(0)=0$), hence $\varphi_s(z)\sim z^{s-1}$ — **NOT
$z^{s-3/2}$**. Consequences: (i) the naive Abel–Plana boundary integral
$E(s)=-\tfrac12\varphi_s(0)+i\int_0^\infty\frac{\varphi_s(iy)-\varphi_s(-iy)}{e^{2\pi y}-1}dy$ is literal **only for
$\operatorname{Re}s>1$** (there $\varphi_s(0)=0$ and the $y=0$ onset converges), e.g. $E(2)=-8/135$; (ii) in the strip
$0<\operatorname{Re}s<\tfrac12$ the plain $\sum-\int$ is literal (both the series and the integral converge), but
there *both* $\tfrac12\varphi_s(0)$ and the boundary integral diverge as $y^{s-2}$. The two strips are disjoint,
joined only by analytic continuation. $E(\tfrac14)=-2.83898387153708\ldots$.

**The all-$\mathbb C$ form** is the master-action (Lambert-$W$) identity already in the manuscript
(cf. Problem 13.42): $E(s)=\frac{\Gamma(s)}{2\pi i}\Phi(s)$ with
$\Phi(s)=\int_0^\infty[(1+u+\log u+i\pi)^{-s}-(1+u+\log u-i\pi)^{-s}]du$. So the Abel–Plana discrepancy and the
weight factor of §5B.7.1 are the *same* spectral function read in two variables — $E$ is not a separate object.

**Verification.** $E(2)=-8/135$ via the boundary integral (exact); $E(\tfrac14)=-2.83898387153708$ via $\sum-\int$
(partial sum to $N=8000$ plus the Hurwitz-zeta tail $\tfrac1{\sqrt{2\pi}}\sum_k c_k\,\zeta(3/2-s+k,\,N{+}1)$ with
$c_k$ the inverse-Stirling coefficients of $1/\Gamma^*$); near-origin asymptotics $\varphi_s\sim x^{s-1}$ and
$Y_e\sim\sqrt{2\pi x}$ confirmed to $1.0\cdot10^{-5}$ at $x=10^{-6}$; $\Phi(s)=2\pi iE(s)/\Gamma(s)$ verified
**exactly** at $s=2$ and to $5\cdot10^{-14}$ at $s=\tfrac14$ (the $\sum-\int$ and all-$\mathbb C$ routes agree to
quadrature noise).

**Traps (do not repeat).**
- The near-origin asymptotics is $\varphi_s(z)\sim z^{s-1}$ (because $Y_e(0)=0$, $Y_e(z)\sim\sqrt{2\pi z}$), **not**
  $z^{s-3/2}$. The $z^{s-3/2}$ guess is the $\infty$-side asymptotics ($\varphi_s(x)\sim x^{s-3/2}/\sqrt{2\pi}$); do not
  conflate the two ends.
- Corollary: the boundary integral converges for $\operatorname{Re}s>1$, divergent onset $y^{s-2}$ at $y=0$ — not
  $y^{s-5/2}$. A naive "verify at $s=\tfrac14$" on the boundary integral returns garbage ($\sim10^{25}$), because that
  strip is reached by $\sum-\int$, not by the boundary form.
- The series $\sum\varphi_s(n)$ at $s=\tfrac14$ converges only like $n^{-5/4}$ (terms $\sim n^{s-3/2}/\sqrt{2\pi}$);
  `mp.nsum(..., method='d')` returns a WRONG value for it ($-3.205$ against $-2.83898$ — the direct/Euler–Maclaurin
  method stalls on the slow tail). Use a partial sum to $N$ *plus* the Hurwitz tail
  $\tfrac1{\sqrt{2\pi}}\sum_k c_k\,\zeta(3/2-s+k,\,N{+}1)$ with the inverse-Stirling $c_k=(1,-1/12,1/288,139/51840,-571/2488320,\dots)$;
  this is stable to $5\cdot10^{-14}$ across $N=500$–$8000$.

### Session Results 2026-11-14 (cont., 2): kohorta #4 — S1 (c_B separation), S2 (13.42e interval), S3 (OP-7.2 min-modulus), S4 (Möbius)

Four parallel subagents closed the leftover open items of the transza; all returned clean, one clean commit. Notes in
`notes/NOTE_{cB_separation,E_interval_full,FH_minmodulus_rigor,mobius_convergence}_2026-11-14.md` + matching `numerics/`.
All mpmath deterministic (dps 30–60), no `nsimplify`/`identify`.

**S2 (13.42e full interval bookkeeping) — `[twierdzenie+numeryka]`.** The "trivial interval bookkeeping" residual of 13.42e is
now carried out term-by-term, every constant a rigorous bracket: $c_A\in[0.110811698540403882,0.117760360178867761]$ (Robbins
per term + integral tail), $\lambda^*\in[3.824159132505806,3.8241591325058066]$ (bisection, width $6\cdot10^{-16}$),
$F(\lambda^*)=\inf_t\operatorname{Re}\zeta(\tfrac54-it)\in[0.205861182784536836,0.205861182784666319]$ (via (I.8) + prime-tail
$P(s)$ corrections, signs correct), **margin** $=F^{\rm lo}-c_A^{\rm hi}=0.08810082260566907>0$; $M=15.050003043185$,
$T_0=1.85696$, **$L_E=45$** (rigorous; the $25.66796$ of (e) is an *under*-estimate, real max ≈14.79), grid certificate
$|E(\tfrac14+it_k)|\ge0.2781\Rightarrow|E|\ge0.1656>0$ on $[0,T_0]$. **$E(\tfrac14+it)\neq0$ for every $t$, no unbookkept
interval.** Merged as 13.42(g).

**S1 (c_B separation) — `[twierdzenie]` + record `[numeryka]`.** Sector reduction: $|R|\ge|1-|A||$, so the *easy* sector
$\{|A|\le0.9294\}$ has floor $0.0706$, and the whole wall lives on $\{|A|>0.9294\}$ where $\delta$ is strictly monotone (the
alignment set is a discrete lattice); the two-condition separation is *identically* $\inf|R|>0$ (not independent). Fundamental-
domain certificate (correct but infeasible): $R_N$ is $P_N=2\pi\operatorname{lcm}(2..N)$-periodic, $\inf|R|\ge m_N-2/\sqrt N$, but
$m_N-2/\sqrt N<0$ for all $N\le16$ and positivity needs $N^*\approx7.1\cdot10^3$, $P\sim10^{3093}$ (and $N^*$ grows). **New record
$|R|=0.023726$ @ $y=2438382.91$** ($k=154$, $|A|=0.9766$), 2.8× deeper than 0.0668 — refutes the "plateau to $10^6$" reading; the
record amplitudes climb toward $|A|=1$ (the alignment-lattice condition), so $\inf|R|=0$ is now more plausible. $c_B=1/(2\pi)$ stays
**conditional**. Merged as 13.39 update.

**S3 (OP-7.2 min-modulus) — `[twierdzenie]` + gap.** $\Phi_R=\mathcal F_H/\pi^2$ is a Bohr **limit-periodic** function (spectrum
$\subset\mathbb Q$, rank 1; $\Phi^{[N]}$ exactly $Q_N=2\pi\operatorname{lcm}(1..N)$-periodic), with Lipschitz $L=\tfrac12$ and tail
$\tau_0(N)\le\sqrt{2/(\pi N)}$. **Exact sandwich** $d_N^*-\tau_0(N)\le\inf|\Phi|\le d_N^*+\tau_0(N)$: $\inf|\Phi|>0\iff\liminf_N d_N^*>0$
— the certificate is *exact but empty* ($d_N^*<\tau_0(N)$ on every $N\le14$; $d_N^*\asymp N^{-0.99}$), because its lower branch is the
sup-norm tail = the triangle = Cor. 7.26 in disguise. The exact gap is the single Diophantine estimate (4) (phase-alignment
neighborhoods) — the *same* wall as $c_B$; growth law $Q_N\sim e^{1.27T}$ (astronomically beyond scan). Merged as 07_Hankel_Contour
§7.9.5 update.

**S4 (Möbius) — `[twierdzenie+negatywne]`.** The zero part $\sum_\rho c_\rho x^{-\rho/2}$ is **absolutely/uniformly** convergent in
$|\arg x|\le\tfrac\pi2-\delta$ (envelope $e^{-\pi\gamma/4}$ beats zero density; total mass $\le1.51\cdot10^{-4}$; only classical
sub-power $1/|\zeta'|$). **The Abel claim of (iii) is corrected**: Abel mean of the Mertens tail → $1/\zeta(0)=-2$ (with
$12(1-\lambda)$ correction), *not* $-1/(1-\lambda)$; Cesàro(1) does not settle. The Möbius sum is doubly divergent (each term
Borel, outer index Mertens), the two regularisations don't commute — genuinely Borel/Mellin-only. **RH chain needs only the
Perron/Landau validity** (meromorphy + poles $\{\rho/2\}$ + vertical decay of $\Gamma^2$), all three inputs now established.
Merged as 13.42(iv).

**Traps (do not repeat, this session).**
- S2's note anchor $E(\tfrac14)=-2.8389690246152$ is a **dps-30 truncation** of the true $-2.83898387153708$ (Remark 2.10.2); the
  decomposition itself is exact (verified to $8\cdot10^{-8}$ at dps 40), and the anchor is a cross-check only, not used in the proof.
- S1: the resonance shift is $y=R_{2520}k\pm 2\pi\cdot0.697=R_{2520}k\pm4.379$ in $y$ (**not** $\pm0.697$); the Hurwitz tail in
  `Ladder` overflows float for $N_r\gtrsim4\cdot10^6$ (use `mp.power(mp.mpf(Nr),…)`); $N_r$ must exceed $y_{\max}$ or the tail is garbage.
- S3: the sandwich lower branch uses the **sup**-norm tail $\tau_0$ (the triangle) — the certificate is "*exact and empty*", never
  claim it closes; $Q_N$ explodes $e^N$, not linearly; $d_N^*$ is *not* monotone and its $\gamma\approx0.99$ is a transient.
- S4: do not conflate the ordinary sum $\sum_j\mu(j)G$ with the Mellin object (partial sums jump, meaning only via Mellin inverse);
  the "$-1/(1-\lambda)$" Abel premise is **wrong** (correct $1/\zeta(0)=-2$); $G(x)$ Borel sum breaks for large $x$ ($G(30)=39.98$
  garbage vs $G\to-0.412$); $\sum\gamma^{-1/2}$ over zeros **diverges**, convergence is solely from $e^{-\pi\gamma/4}$.

### Session Results 2026-11-23: Direction B — continuous $\zeta(\tfrac12+w)$ via the lower-incomplete-gamma ratio

Deliverable: `numerics/ch_directionB_mellin_ratio.py` (mpmath, dps 40, deterministic, no `nsimplify`/`identify`).
Derives a CONTINUOUS formula for $\zeta(\tfrac12+w)$ from the author's inverse-Laplace identity
$\mathcal L^{-1}[\tfrac1{2s}(1-Y_o(1/s)/Y_e(1/s))]=T_1+T_2+T_3+T_4$ ($T_2=\tfrac12$) and the algebraic
simplification to the **lower incomplete gamma ratio**.

**The simplification (PROVEN, $2.9\cdot10^{-41}$).** With $Y_e(1/s)=\Gamma^*(s)$ (Def 2.12/Thm 2.6) and
$Y(1/s)=\sqrt{2s/\pi}e^s s^{-s-1}\Gamma(1+s,s)$ (Thm 3.4), $Y_o=Y-Y_e$:
$$\tfrac1{2s}\bigl(1-\tfrac{Y_o(1/s)}{Y_e(1/s)}\bigr)=\tfrac{\gamma(1+s,s)}{s\,\Gamma(1+s)}=\tfrac{P(1+s,s)}s,$$
i.e. $1-Y_o/Y_e=2\gamma(1+s,s)/\Gamma(1+s)=2P(1+s,s)$. Verified real ($s=0.5,1,2,3$) and complex.

**Mellin–Laplace duality (PROVEN, $1.7\cdot10^{-13}$).** $\mathcal M[\mathcal L\phi](w)=\Gamma(w)\mathcal M[\phi](1-w)$
(hence $\mathcal M[\mathcal L^{-1}f](w)=\mathcal M[f](1-w)/\Gamma(1-w)$) on $\phi=e^{-t}$.

**RMT for $T_1$ (VERIFIED).** $T_1(z)=\tfrac1{2\pi}\sum_{n\ge0}\zeta(\tfrac12-n)(-1)^n z^{1/2+n}/\Gamma(\tfrac32+n)$.
$h:=2\pi z^{-1/2}T_1=\sum_n[\zeta(\tfrac12-n)/\Gamma(\tfrac32+n)](-z)^n$; RMT gives
$\mathcal M[h](s)=\tfrac{\pi}{\sin\pi s}\tfrac{\zeta(1/2+s)}{\Gamma(3/2-s)}$, hence
$$\boxed{\;\mathcal M[T_1](W)=\int_0^\infty z^{W-1}T_1(z)\,dz=\frac{\zeta(1+W)}{2\cos(\pi W)\Gamma(1-W)},\quad -\tfrac12<\operatorname{Re}W<0\;}$$
(the Mellin converges directly only here: $T_1\sim z^{1/2}$ at $0$, $T_1\to-\tfrac12$ at $\infty$). Verified NON-circularly by
reconstructing $T_1=I^{1/2}[B/(2\pi)]$ ($B$ the Hurwitz Borel ladder, direction C) and computing
$\mathcal M[T_1](W)=\tfrac{B(1/2,1/2-W)}{2\pi\sqrt\pi}\int_0^\infty t^{W-1/2}B(t)dt$: $4.8\cdot10^{-20}$ at $W=-0.4$,
$5.0\cdot10^{-10}$ at $W=-0.2$ (slow $e^{W u}$ tails limit the quadrature).

**Continuous $\zeta$ (the deliverable).** $\zeta(\tfrac12+w)=2\sin(\pi w)\Gamma(\tfrac32-w)\mathcal M[T_1](w-\tfrac12)$,
valid directly for $\tfrac12<\operatorname{Re}(\tfrac12+w)<1$ (the half-strip left of the pole), else by meromorphic continuation.
Verified at the three points: $w=0.3$ ($\zeta(0.8)$): **$7.35\cdot10^{-10}$** via the convergent (non-circular) Mellin;
$w=1$ ($\zeta(1.5)$): removable singularity ($\sin\pi w=0$ and $\mathcal M$ has a pole at $W=\tfrac12$), one-sided limits
$2.612375388/2.612375309$ bracket $\zeta(\tfrac32)=2.612375349$; $w=2+0.3i$ ($\zeta(2.5+0.3i)$): **$4.2\cdot10^{-41}$**.

**Traps (do not repeat).** `mp.gammainc(1+s,0,s)` (lower incomplete γ) fails for large real $s$ via `_hyp1f1`
(`NoConvergence`); use the integral form $\gamma(1+s,s)=s^{1+s}\int_0^1 u^s e^{-su}du$ or `mp.gammainc` only for
small/mid $s$. The Mellin of $T_1$ has the SINGLE strip $(-\tfrac12,0)$; the "master integral"
$\int_0^\infty s^{-w-1}\gamma(1+s,s)/\Gamma(1+s)ds$ is the Mellin of the FULL $\mathcal L^{-1}f$ (finite, no pole at $w=\tfrac12$),
NOT of $T_1$ alone — $T_3+T_4$ carry the RMT pole. Evaluate $w$ hitting $\sin\pi w=0$ (i.e. $W=\tfrac12$) by LIMIT, not directly
(mpmath's $\sin(\pi)/\cos(\pi/2)$ last-digit roundoff yields a spurious $\times2$).

### Session Results 2026-11-23 (cont., 2): six parallel agents — tree→ζ, ζ_* Hadamard structure, c_B census, θ→Φ negative, Ξ_k, 13.42e audit

Six parallel subagents closed the "represent ζ through the author's functions" thread. All mpmath deterministic
(dps 40–110), no `nsimplify`/`identify`, PSLQ only with the dps-stability test. Merged into `11_Ye_Injection_AbelPlana.md`
§11.15.4–11.15.6 (Prop. 11.14 + Cor. 11.14a, Prop. 11.15 + Cor. 11.15a, Remarks 11.15b/11.15c). Notes in `notes/`
(`NOTE_theta_Phi_xi`, `NOTE_tree_moments`, `NOTE_cB`, `NOTE_Xi`, `NOTE_audit_13_42e`, `NOTE_zetastar_structure`),
scripts in `numerics/`.

**A — ζ via the Lambert-W tree (VERIFIED, positive; = Thm 11.3 + Prop 8.6.4 re-derived, NOT new theorem).**
$a_n=n^{n-1}e^{-n}/n!=1/(\sqrt{2\pi}n^{3/2}\Gamma^*(n))=Y_e(-1/n)/(\sqrt{2\pi}n^{3/2})$ to $2\times10^{-53}$.
$\zeta(s)=\sqrt{2\pi}\sum_n a_n n^{3/2-s}-R(s)$ convergent for Re s>0, cancellation-free ($\zeta_*$ dominates, $R$ small).
Tree-moment corollary $\zeta_*(\tfrac32+m)=\sqrt{2\pi}M_m\in\sqrt{2\pi}\mathbb Q$, $M=(1,\tfrac12,\tfrac5{12},\tfrac7{18},\tfrac{1631}{4320},\tfrac{96547}{259200})$,
via $x=eTe^{-T}$, $dx/x=(1-T)dT/T$ → $P_m(T)=\int_0^T P_{m-1}(\tau)(1-\tau)d\tau/\tau$, $M_m=P_m(1)$; $M_m\to e^{-1}$ from above.
Verified with the Hurwitz tail to $10^{-42}$–$10^{-51}$. **New:** $R(3)=-0.08455307857045$; corrected anchor
$R(\tfrac32)=-0.105747074054488$ (earlier $-0.105747074054512$ had two spurious final digits).

**B — analytic structure of ζ_* (PROVEN/VERIFIED + a NEW zero-law correction).**
ζ_* is meromorphic of order 1, infinite type; entire reduction $f(s)=\zeta_*(s)(1-s)/\Gamma(s)$ is a genus-1 canonical
product. Hadamard: $C=f(0)=-1/12$ (exact), $B=f'(0)/f(0)=-12c_0-1+\gamma=6.055929452790385916516$,
$\zeta_*(s)=-\tfrac1{12}e^{(-12c_0-1+\gamma)s}\Gamma(s)/(1-s)\prod_n(1-s/z_n)e^{s/z_n}$. In $e^{a+bs}$: $a=\log\tfrac1{12}\pm i\pi$, $b=B$.
**Zero-law correction (NEW):** the prior "one zero per gap" is **wrong**. Residue signs $(+,-,+,+,-,-,+,\dots)$ pair up, so
**two zeros per odd gap, one per even gap**, $N(T)\sim\tfrac32 T$ (verified $N=3,6,9,12,15$ at $T=2,4,6,8,10$). Prior notes
missed the second root of each odd gap ($-0.2233351$ in $(-1,0)$, $-2.9608870$ in $(-3,-2)$). Log form is clean on the real
axis, branch-caveated at complex $s$ (per-term logs not mutually principal-branch aligned; verify the value-level product
instead). **No Euler product** ($1/\Gamma^*$ non-multiplicative) → the entire arithmetic of ζ_* is in the real zero spectrum.

**C — c_B wall ALREADY CLOSED (framing stale) + three new contributions.** $\inf_y|R|=0$ (Interior Disk thm), $\mu(R)=0$,
$c_B=1/(2\pi)$ off-axis (Jessen–Tornehave) — all settled 2026-11-16..20. Do NOT re-couple $c_B$ to $\inf|R|>0$. New:
(i) `[twierdzenie]` Rouché zero-free slab: $S(z)=\sum_n n^{-3/2}e^{-z/n}$ has no zeros in Re z<−0.9554169271
($=2\ln(\zeta(3/2)-1)$); (ii) `[numeryka]` complete census: all **33** zeros of $S$ to Im z≈206 (prior: only 6, Im≤40),
seeded from the $F_H$ zeros; only one left-half-plane zero $z=-0.2380880+3.9837570i$, none on the axis; right-Re values
**oscillate** (not monotone drift; min ≈0.42), nearest-to-axis = the unique left zero; (iii) `[negatywne]` two corrections:
numpy-grid scan unreliable above Im z≈30, and the "$k=6$ zero (1.526,39.516)" is noise (its dps-40 continuation is the true
(2.0445,67.755)). Attainment $S(iy_0)=0$ stays `[otwarte]`, generically negative.

**D — θ/Φ/ξ thread (NEGATIVE/CLASSICAL).** Threading Bose $\Gamma^*(it)\Gamma^*(-it)-1=1/(e^{2\pi t}-1)$ through ξ's θ-sum
gives no route to Φ/E: (i) $\Phi/E=2\pi i/\Gamma(s)$ is a definitional tautology (zeta-free); (ii) Mellin windows mismatch —
$\int(\sum e^{-n^2\pi t})t^{s-1}dt=\pi^{-s}\Gamma(s)\zeta(2s)$ (even, $n^2$) vs $\int(\Gamma^*\Gamma^*-1)t^{s-1}dt=(2\pi)^{-s}\Gamma(s)\zeta(s)$
(Bose, linear) — neither yields Φ nor E; (iii) parity wall (θ even $=\zeta(2n)$/Bernoulli/Stirling/tree; $E$ odd $=\zeta_*$/half-integer/$C[2m-1]$).
ξ via θ = direct (Riemann 1859, ≤$7.8\times10^{-62}$). No shorter §13.42 route.

**E — Ξ_k transcendence (survives, upgraded).** $\lceil k/2\rceil-1$ conjecture survives. PSLQ over `base_polylog` (12 elts) AND
`base_abel` (one-point Ci/Si/E₁, 11 elts, NEW): every Ξ_k drifts+plateaus (residual 14→20→24 digits below $10^{-D}$). Within-level
joint $\{\Xi_{5a},\Xi_{5b}\},\{\Xi_{6a},\Xi_{6b}\},\{\Xi_3,\Xi_4\}$ over $\{1,\pi,\gamma,\log2\pi\}$: `mp.pslq` returns **None** at
dps 80/100. Polynomial pullback $\Xi_{k+2}=Q(\Xi_3,\Xi_4)$ (deg≤2): n0=0. **Upgrade: Abel *two-point*, not MZV *and not one-point*.**
Control $B_3\to[-3,4,4]$ fixed-vector, residual collapse $3.2\cdot10^{-62}\to9.9\cdot10^{-83}\to8.9\cdot10^{-103}$.

**F — audit of 13.42e (CLOSED, no RH).** "$E(1/4+it)\neq0$ for every $t$" is genuinely closed `[twierdzenie+numeryka]`.
Every constant reproduced independently: $c_A$ bracket exact, $\lambda^*=3.824159132505804$, $F(\lambda^*)=0.20586118$,
margin $0.08810082>0$ (78%), $M=15.05$, $T_0=1.857$, $L_E<45$. Plus-coupling sign correct; Robbins truly two-sided;
$J$-decay rate $\pi$ (not $\pi/2$); AP-box horizontal sides are *moot* (proof uses direct Re E>0, not argument principle).
**RH is NOT claimed and NOT implied**: "ξ(2s)-zeros-on-Re s=1/4 ⟺ RH" is a tautology; $E\neq0$ removes only the last analytic
obstacle to that reduction.

**Traps (do not repeat, this round).**
- $R(s)\neq\sum_k c_k\zeta(s+k)$: that "full" resummation is the divergent Gevrey-1 Stirling series (off by a constant ≈$4.9\times10^{-4}$
  independent of $s$). Sum $R$ directly, or partial-sum-plus-Hurwitz-tail (the Stirling series is valid only on the large-$n$ tail).
- `mp.gammainc` with negative first argument (the $\Gamma((1-s)/2,\cdot)$ term of the ξ θ-series) silently fails — integrate directly.
- The $c_B$ tail $\sum_{n>N}n^{-3/2}e^{-z/n}$ must be the **Hurwitz** $\sum_j\frac{(-z)^j}{j!}\zeta(\alpha+j,N{+}1)$; the naive
  $\zeta(\alpha{+}j)-\sum_{n\le N}n^{-(\alpha+j)}$ cancels catastrophically for $j\gtrsim12$ (returned $S\approx-2236-5271i$ vs true $-0.1629-0.0004i$).
- numpy (double) cannot locate $S$'s zeros above Im z≈30; use mpmath.
- "one zero per gap" for ζ_* is wrong: two per odd gap, one per even gap; count sign changes, don't assume one root per gap.
- $\log C=\log(-\tfrac1{12})=i\pi-\log12$ (not $\log\tfrac1{12}$); and do NOT verify the ζ_* log *identity* at complex $s$ by summing logs
  (branch artifact ≈6.1 at $s=2+i$); verify the value-level product, or the log form on the real axis only.
- Komatsu–Liptai–Mező $\sum B^{(s)}_{n,\ge2}(W_k(-1))^n/n!$ is divergent term-by-term (evaluated at its own branch point $|W_0(-1)|=1.3746$)
  and circular ($\zeta=\mathrm{Li}_s(1)$ sits in the definition of $B$); quote only as classical context, against the convergent tree form.

### Session Results 2026-11-23 (cont., 3): monotonicity/curvature of $\zeta_*$ and the reflection reduction of "≤2 zeros per gap"

Deliverables: `numerics/ch11_zetastar_monotone_2026-11-23.py` (mpmath dps 50, deterministic, no `nsimplify`/`identify`),
`notes/NOTE_zetastar_monotone_2026-11-23.md`. Attack on the OPEN upper-bound item of the zero law (that no gap $(-n,-n+1)$
holds MORE than two zeros of $\zeta_*(s)=\sum_n n^{-s}/\Gamma^*(n)$), which the structure note left open while settling the
lower/parity half (two per odd gap, one per even gap, $N(T)\sim\tfrac32 T$).

**Reflection reduction `[twierdzenie]` (new, exact).** Full form $\zeta_*(s)=\tfrac{\sqrt{2\pi}}{\Gamma(s-\tfrac12)}G(s)$,
$G(s)=\int_0^1[-w-\log(1-w)]^{s-3/2}dw$; Euler reflection $\Gamma(s-\tfrac12)\Gamma(\tfrac32-s)=\pi/\sin\pi(s-\tfrac12)$ with
$\sin\pi(s-\tfrac12)=-\cos\pi s$ gives
$$\zeta_*(s)=-\sqrt{\tfrac2\pi}\,\Gamma(\tfrac32-s)\cos(\pi s)\,G(s).$$
Since $\Gamma(\tfrac32-x)>0$ for $x<0$, zeros of $\zeta_*$ coincide with zeros of $H:=\cos(\pi s)G(s)$, a $\sin$-modulated
Mellin transform $H(x)=-\sin(\pi a)M_\rho(a)$ ($a=x-\tfrac12$) of the **completely monotone** tree density
$\rho=(1-w)/w$, $w=1+W_0(-e^{-1-t})$. Pole bookkeeping: $G$ has poles on the entire half-integer lattice $\{1,\tfrac12,0,-\tfrac12,\dots\}$
($\rho$ expands in half-integer powers because $1/w$ is a series in $w\sim\sqrt{2t}$); the strict half-integer poles are exactly
what $\cos(\pi s)$ cancels in $H$, leaving $H$ with simple poles only at the integers, matching $\zeta_*$. Residue
$\operatorname{Res}_{s=1-j}H=-\sqrt{\pi/2}\,r_j/\Gamma(j+\tfrac12)$. Verified to $10^{-52}$ on the negative axis.

**Two sign-constancy lemmas `[zweryfikowane]` (mechanism; each closes one half).** Endpoint derivative signs from residues
$r_{n+1}$ (left) and $r_n$ (right) of gap $(-n,-n+1)$: EVEN gap ($r_n,r_{n+1}$ same sign) has $\zeta_*'$ of the SAME sign at
both ends (⇒ monotone ⇒ exactly 1 zero); ODD gap (opposite sign) has $\zeta_*''$ of the SAME sign at both ends (⇒ convex/concave
⇒ $\zeta_*'$ monotone ⇒ one turning point ⇒ unimodal ⇒ at most 2 zeros, exactly 2 by even parity). Both **VERIFIED** for every
gap $n\le16$ (dps 50, $J=28$, $N1=500$): every ODD gap has $\zeta_*''$ sign-definite, every EVEN gap has $\zeta_*'$ sign-definite,
with $Z=2$ (odd) and $Z=1$ (even) recovered cleanly. Curvature sign alternates convex/concave with $n\bmod 4$ but is always
*definite within a gap*.

**Verdict: still OPEN, reduction + mechanism only.** The two lemmas are the precise statement whose global proof would close
"≤2 zeros per gap": a sign-regularity theorem for the Mellin transform of a completely monotone density (no zeta, no RH) — the
same "one positive object never touches zero" flavour as the $c_B$/$|R|>0$ wall, but here a *real* Mellin transform on the axis,
not an exponential phase sum. No ready-made Pólya-frequency/Bernstein–Widder theorem located; lemmas held to 50 digits as
evidence; **no proof, no RH claim.**

**Traps (do not repeat).**
- $G(s)$ has poles on the **entire half-integer lattice**, not just the integers (the "$\rho\sim u^{-1/2}$" reading gives integers
  only and is wrong; $\rho$ expands in half-integer powers $t^{(k-1)/2}$). $\cos(\pi s)$ must cancel the strict half-integer poles.
- (R2) has $0\cdot\infty$ cancellations at $s\in\mathbb Z+\tfrac12$ and $s=\tfrac32+k$: **never** evaluate the RHS at half-integers.
- The finite-$J$ recombination collapses at deep negative $x$: at dps 30/$J=20$ the gaps $n\ge13$ report spurious $Z=0$ and
  derivative "flips" (and $\zeta_*(-13.28)$ came out $1306$ instead of $-0.06568$). dps 50/$J=28$/N1=500 makes $n\le16$ clean;
  keep $|x|\lesssim J/2$ and raise dps for deeper gaps.

### Session Results 2026-11-23 (cont., 4): the pointwise form of $R(z)$, and the sharpened $S$-slab / unique left zero

Two further parallel agents closed the remaining OPEN items flagged by round "cont., 2". Deliverables:
Scripts: `numerics/ch11_Rz_closed_2026-11-23.py`, `numerics/ch07_S_leftzero_2026-11-23.py`; notes
`notes/NOTE_Rz_closed_2026-11-23.md`, `notes/NOTE_S_leftzero_2026-11-23.md`. Merged into `11_Ye_Injection_AbelPlana.md`
(Prop. 11.15b, §11.15.5). All mpmath deterministic (dps 50–60), no `nsimplify`/`identify`, no RH.

**G — pointwise form of $R(z)$ (resolves the §11.15.3 "outstanding target").** Disambiguate first: $R(s)=\sum n^{-s}(1/\Gamma^*(n)-1)$
is already closed (11.31); the target is $R(z)=\mathcal L^{-1}[P(1+s,s)/s]-T_1(z)-\tfrac12$. With $f(z)=\mathcal L^{-1}[P(1+s,s)/s]$,
the piece $f$ has a genuine pointwise single-integral closed form: $f(z)=\tfrac1\pi\int_0^\infty e^{-tz}(-\rho(t))dt$,
$\rho(t)=\operatorname{Im}[s^s e^{-s}\gamma^*(1+s,s)]_{s=-t+i0}$, $\rho(n)=0$ (n≥0) — a Stieltjes transform (only branch point $s=0$),
verified vs Talbot inversion $10^{-12}$–$10^{-14}$. **NEW Watson coefficients (erratum, reflected 2026-11-23 cont., 6):** the even/nonzero
reading of `NOTE_Rz_closed` was **wrong** — it recorded the coefficients $q_j$ of $Q=P\,\Gamma^*$, not of $P$. Correct: $P(1+s,s)=\tfrac{s^{1/2}}{\sqrt{2\pi}\Gamma^*(s)}\int_0^1 e^{-s\,O(v)}dv$,
$O(v)=-v-\log(1-v)$; the **$Q$-ladder** carries the split $q_{2m}=(-1)^m c_m/2$ (inverse-Stirling) + $q_1=2E(1)$, $q_{2m-1}=(-1)^{m-1}E(m)/2$ (tree moments),
whereas the **$P$-ladder has vanishing even part** ($a_{2n}=0$, *proven* via Bose reflection $\Gamma^*(z)\Gamma^*(-z)=1/(1-e^{-2\pi iz})$), odd part
$a_{2n-1}=p_n/\sqrt{2\pi}$, $p=(-\tfrac23,\tfrac{23}{270},-\tfrac{23}{3024},-\tfrac{259}{77760},\tfrac{17984}{12629925},\dots)$ — i.e. the incomplete-gamma ratio is the pure-odd object and $\Gamma^*$ injects the even sector.
**NEGATIVE:** $R(z)$ itself has no simpler closed form ($f$=Stieltjes, $T_1$=divergent radius-$2\pi$ ladder, don't collapse; each side
separately closed). **Asymptotics (derived, not fitted):** $R\sim-0.0378445752\sqrt z$ ($z\to0$); min $-0.0657302$ at $z\approx6.5$
(corrects "near $z=6$"); $R\sim-\tfrac{\zeta(3/2)}{2\pi\sqrt\pi}z^{-1/2}=-0.2345744854 z^{-1/2}$ ($z\to\infty$, $f\sim1/z^2$ subdominant).

**H — sharpened $S$-slab + the unique left zero ($c_B$-object, refines cont.-2 C).** $S(z)=\sum_n n^{-3/2}e^{-z/n}$.
(i) `[twierdzenie]` zero-free slab sharpened three steps: crude $-2\ln(\zeta(3/2)-1)=-0.9554$ → $|1{+}g|$-root $-0.6142813$ →
**sharp leading-term dominance $x_{\rm crit}=-0.267825580268$** (root of $e^{-x}=G(x)$, $G=\sum_{n\ge2}n^{-3/2}e^{x(1-1/n)}$); $S$ has no
zeros for Re z<x_crit, near-tight (left zero only $0.0297$ right). (ii) `[numeryka]` left zero to 52 digits (dps 60):
$z_1=-0.238088036016719158443406627731+3.98375700867614436386350438623i$, $|S(z_1)|<10^{-60}$, Rouché disk certificate
(winding $+1$ on disks 0.05/0.1/0.2). (iii) uniqueness: finite-height `[numeryka]` (winding $+1$ on half-bands to $H=300$), full plane
`[otwarte]` (reduces to $\arg S(iy)$ never winding the origin — the same rank-1 Diophantine wall as attainment). (iv) $S$ has **no real
zeros** ($S(x)>0$); $z_1$ is a genuine conjugate pair, the nearest-to-axis witness of non-attainment.

**Traps (do not repeat, cont., 4).**
- Do not conflate $R(s)$ (closed, signed measure 11.31) with $R(z)$ (the §11.15.3 Negative-2 residual $L^{-1}[P/s]-T_1-\tfrac12$); they are
  different objects with different closures.
- In the $S$-slab, the sharp bound is the root of $e^{-x}=G(x)$ ($x_{\rm crit}=-0.267825580268$), NOT the crude $|1{+}g|$ factor ($-0.61428$)
  nor $2\ln(\zeta(3/2)-1)$ ($-0.9554$); the crude value under-shoots by 3.5×.
- numpy (double) cannot locate $S$'s zeros above Im z≈30 (round cont.-2 trap): use mpmath + damped Newton.
- The Watson-coefficient sign convention for the odd-indexed $a_{2m-1}\leftrightarrow E(m)$ is convention-sensitive in the older sources
  (Erat dict vs the 2026-11-03 entry disagree); the exact $a_j$ ladder reported in NOTE_Rz_closed is ground truth and pins it down.

### Session Results 2026-11-23 (cont., 5): the França–LeClair $W$ in $t_n$ is the even-sector $W$ (Remark 11.15d)

The user's question (the Lambert-$W$ in $t_n\approx 2\pi(n-\tfrac{11}{8})/W(\tfrac{n-11/8}{e})$ and Gram $g_n\approx2\pi n/W(n/e)$) is
answered analytically + numerically. **Verdict: CLASSICAL, and it is the parity split made visible as one closed formula.**

- **Mechanism.** $N(T)=\tfrac1\pi\theta(T)+1+S(T)$ (argument principle on $\xi$), $\theta=\operatorname{Im}\ln\Gamma(\tfrac14+\tfrac{iT}2)-\tfrac T2\ln\pi$,
  $S(T)=\tfrac1\pi\arg\zeta(\tfrac12+iT)$. The $T\ln T$ and constants $\tfrac78,\tfrac{11}{8}$ plus corrections $\tfrac1{48t},\tfrac7{5760t^3}$ come entirely from
  the $\theta$ (Gamma–Stirling, **even**) sector; inverting $x\ln x=c$ introduces $W$ **only** on that even side. The entries are the
  inverse-Stirling/Bernoulli coefficients the manuscript already tracks.
- **Gram point = "zero of the even sector":** $g_n=\theta^{-1}(n\pi)$; Gram's law (the zero $\rho_n$ "usually" lies between $g_{n-1},g_n$) says
  the even sector gives the skeleton and the odd (arithmetic) sector gives the jitter.
- **Numerics (dps 25):** F–L residual at $t_n$ ($+0.39,-0.37,+0.48,\dots$) and $S(t_n)$ ($+0.55,-0.57,-0.39,\dots$) are the SAME $O(1)$ scale,
  both oscillating with no decay — residual IS $S(T)$, not Stirling.
- **Contrast $\zeta_*$:** $N(T)\sim\tfrac32T$ linear, zeros on the integer lattice, **no $W$ in the inversion** — the $\Gamma$-factor $1/\Gamma(s-\tfrac12)$
  contributes $\cos(\pi s)$ (Prop 11.15c), not $T\ln T$.
- **Where it sits:** Remark 11.15d in `11_Ye_Injection_AbelPlana.md`. It *confirms* Remark 11.15c (θ even vs $E$ odd) by an explicit $W$-formula;
  the actual arithmetic (positions $\rho_n$, $S(T)$, RH-as-"all-on-the-line") sits in the odd sector, which this $W$ does not reach.

### Session Results 2026-11-23 (cont., 6): three agents close the reciprocal-sector leftovers (sign-regularity, P(1+s,s), Watson ladder)

Three parallel agents attacked the left-open items of §11.15. All mpmath deterministic (dps 40–50), no `nsimplify`/`identify`, no RH.
Deliverables: `notes/NOTE_signregular_2026-11-23.md` + `numerics/ch11_signregular_2026-11-23.py`;
`notes/NOTE_P_closed_2026-11-23.md` + `numerics/ch11_P_closed_2026-11-23.py` (committed `38f9be1`);
`notes/NOTE_watson_ladder_2026-11-23.md` + `numerics/ch11_watson_ladder_2026-11-23.py`.

**A — sign-regularity of the Mellin transform (`[twierdzenie]`×3 reduction + `[negatywne]`).** Did NOT prove "≤2 zeros/gap", and showed no
ready-made theorem exists. But three NEW PROVEN facts collapse the problem to one object: (1) the tree density has an **exact discrete
Bernstein measure** $\rho(t)=\sum_{n\ge1}n\,a_n e^{-nt}$, $a_n=n^{n-1}e^{-n}/n!$ (Lagrange/tree $T/(1-T)=\sum n^n x^n/n!$, verified $10^{-52}$);
(2) **Mellin factorisation** $M_\rho(a)=\Gamma(a+1)S(a)$ with $S(a)=\sum_n a_n n^{-a}$ a completely-monotone Dirichlet series
($S(m)=M_m=\tfrac12,\tfrac5{12},\tfrac7{18},\dots$), hence $\zeta_*(s)=\sqrt{2\pi}\,S(s-\tfrac32)$; (3) **Riccati ODE**
$\rho'=-\rho(1+\rho)^2$ (the entire arithmetic). **NEGATIVE (precise):** total positivity (Schoenberg/Karlin/GK + `arXiv:2307.11822`, `2408.01755`)
only gives $S^-(\zeta_*)\le0$ in $\operatorname{Re}s>1$ (a tautology, no transport across the abscissa to $x<0$); and complete monotonicity alone is
provably insufficient (finite atomic CM $\rho_N=\sum c_n e^{-nt}$ have arbitrarily many real zeros between poles — no "CM ⇒ ≤1 sign change"
theorem exists). OPEN reduced statement: $\zeta_*'$ sign-definite on even gaps / $\zeta_*''$ on odd gaps, for $\zeta_*=\sqrt{2\pi}S(x-\tfrac32)$.
Three candidate missing hypotheses (equivalently): (i) continuation-kernel TP, (ii) unimodality of a Mellin ratio, (iii) **a Sturm/second-order
oscillation ODE for $H$ from the Riccati equation** — flagged as the most promising untried attack.

**B — $P(1+s,s)$ is a repackaging, `[negatywne]` as new but with a pinned sign convention.** All classical forms close: Kummer $M(a,a+1,-z)$
(8.5.1), $e^{-z}M(1,a+1,z)$ (8.5.2), Tricomi $\Gamma(a)-e^{-z}U(1-a,1-a,z)$ (8.6.4) reproduce $\gamma(1+s,s)$ to machine precision; Mellin–Barnes
$\gamma^*(a,z)$ has transform $\Gamma(t)/\Gamma(a)(a-t)$ (residual 0). Lemma 11.12 re-verified to $1.4\times10^{-42}$. **$P\ne E/\Phi$** pointwise
($P(1{+}2,2)=0.3233$ vs $E(2)=-8/135$); the link is coefficient-level only. The odd-index Watson sign convention is **pinned**: $a_1\sqrt{2\pi}=2E(1)=-\tfrac23$
($m=1$ exception) and $a_{2m-1}\sqrt{2\pi}=(-1)^{m+1}E(m)/2$ for $m\ge2$ — but see C for the correct splitting.

**C — the Watson ladder: real erratum to `NOTE_Rz_closed`, `[twierdzenie]`.** The "even/nonzero" Watson coefficients recorded earlier are **not**
the coefficients of $P$ — they are $q_j$ of $Q=P\,\Gamma^*$. Correct saddle split $P(1+s,s)=\tfrac{s^{1/2}}{\sqrt{2\pi}\Gamma^*(s)}\int_0^1 e^{-s\,O(v)}dv$,
$O(v)=-v-\log(1-v)$. The **$Q$-ladder** carries the parity split ($q_{2m}=(-1)^m c_m/2$ inverse-Stirling even; $q_1=2E(1)$, $q_{2m-1}=(-1)^{m-1}E(m)/2$ odd),
while the **$P$-ladder has vanishing even part** ($a_{2n}=0$, *proven* via Bose reflection $\Gamma^*(z)\Gamma^*(-z)=1/(1-e^{-2\pi iz})$, which forces
$C(s)C(-s)=1-e^{-2\pi is}$); odd part $a_{2n-1}=p_n/\sqrt{2\pi}$, $p=(-\tfrac23,\tfrac{23}{270},-\tfrac{23}{3024},-\tfrac{259}{77760},\tfrac{17984}{12629925},\tfrac{4568387}{4075868160})$
(even part confirmed $a_2,a_4,a_6\to0$ by Richardson). **So the incomplete-gamma ratio is the pure-odd object and $\Gamma^*$ injects the even
(Stirling) content** — the parity split resolved exactly. Merged into §11.15.3 Prop 11.15b (erratum) and the cont.-4 entry G above.

**Traps (do not repeat, cont., 6).**
- The "Watson coefficients" of `NOTE_Rz_closed` had a phantom even part: they are the $q_j$ of $Q=P\Gamma^*$, not $P$. The true $P$-ladder is
  odd-only ($a_{2n}=0$). Re-derive via the saddle split with the $1/\Gamma^*$ prefactor, not by steepest descent on the bare integral.
- Total positivity of the Mellin kernel is a **convergence-region tautology** only; it cannot prove sign-regularity past the abscissa. Do not
  cite Schoenberg/Karlin VD as closing the gap.
- Complete monotonicity alone does not bound the number of real zeros of a Mellin transform (atomic CM counterexamples exist); the tree density's
  half-integer pole lattice ($\rho\sim t^{-1/2}$) is essential specialness, not generic CM.

### Session Results 2026-11-23 (cont., 7): the Sturm/second-order-ODE route to "≤2 zeros per gap" is a clean NEGATIVE

The flagged untried attack (NOTE_signregular route iii) was tested to completion. Deliverables: `notes/NOTE_sturm_zeta_2026-11-23.md`,
`numerics/ch11_sturm_zeta_2026-11-23.py` + `ch11_sturm_aux_logconcav_2026-11-23.py`. mpmath dps 50 + sympy exact; no RH claims.
(NB: the subagent was interrupted by a host bluescreen mid-run; the script was recovered and re-run, and the note rewritten — see trap below.)

**Verdict: NOT closed; the ODE route is exhausted by three obstructions.**
1. **No finite linear ODE exists `[twierdzenie]` (pole-count / D-finiteness).** A solution of $\sum p_k y^{(k)}=0$, $p_k\in\mathbb C[z]$, has
   finitely many poles (its poles lie among zeros of the leading coefficient). Each of $S$ ($a=-1/2,-3/2,\dots$), $M_\rho$, $G$ ($s=k/2\le1$),
   $H$, $\zeta_*$ has an **unbounded** pole set ⇒ none is D-finite, no polynomial/rational-coefficient linear ODE of any order.
2. **Riccati does not linearize `[twierdzenie]`.** $\rho'=-\rho(1+\rho)^2$ is cubic; Mellin gives the *nonlinear* convolution
   $(a{+}1)M_\rho(a)=M_\rho(a{+}1)+2I_2(a{+}1)+I_3(a{+}1)$ (verified $2.6\times10^{-44}$); the $\rho=-w'/w$ substitution yields $v''=-(v')^3/v^2$, still
   nonlinear. The elementary factor $t=-w-\log(1-w)$ is algebraic-functional (Lambert W), not differential.
3. **Sturm normal form is singular/non-sign-definite `[twierdzenie]+[negatywne]`.** $H''+qH=0$ always holds with
   $q=\pi^2\sec^2(\pi s)-(H'/H)^2-(\log M_\rho)''$, but $q$ has a **simple pole at every zero of $H$** (and $\to-\infty$ at endpoints), and the one
   sign-definite ingredient $(\log M_\rho)''$ (log-convexity = Var(log t)>0 in Re a>−1/2) **changes sign on the continuation** (alternating,
   aux script) — no constant/sign-definite comparison applies.

**The one positive datum:** the minimum consecutive-zero spacing of $H$ is **$\to\tfrac23$** ($0.697\to0.667$, gaps $n\le16$), comfortably
$>\tfrac12$ (= the exact threshold for ≤2 zeros in a unit gap). So "≤2 zeros/gap" is now *equivalent to* that single global spacing bound.
The Sturm route re-derives exactly Lemma A/B (even monotone, odd unimodal) with no new lever: **"≤2 zeros/gap" stays OPEN**, now with the
ODE route rigorously ruled out (no linear ODE, no linearizable Riccati, no sign-definite Sturm potential).

**Traps (do not repeat, cont., 7).**
- Subagents run **locally on the host**; a host bluescreen kills them mid-run (their files are safe). If interrupted, re-run the already-written
  `.py` and reconstruct the note from the script + output — the script is always the single source of truth, write it first.
- The "$q\le4\pi^2$" comparison is **not** available ($q$ has a pole at each zero of $H$); any "max q" printout is sampling grid-proximity to a
  zero, not a bound. Quote only the zero **spacing**.
- $(\log M_\rho)''>0$ holds **only** for Re a>−1/2; on the continuation it alternates sign. Do not use it as a sign-definite potential.
- $M_\rho(a)=\Gamma(a+1)\zeta_*(a+3/2)/\sqrt{2\pi}$ (Γ argument is $a+1$, not $a+\tfrac12$); sample strictly between the half-integer poles.
- The odd-gap derivative flip is on the **left** half-gap (odd gaps are unimodal, not monotone); even gaps are monotone throughout.
- `ch11_sturm_zeta_*.py` is Python (mpmath+sympy), run with `python`, not `wolframscript`.

### Session Results 2026-11-23 (cont., 8): two further untried angles on "≤2 zeros per gap" — both NEGATIVE (+ the log-concavity reformulation)

Deliverables: `notes/NOTE_bm_laguerre_2026-11-23.md`, `numerics/ch11_bm_laguerre_2026-11-23.py` (mpmath dps 40, sympy exact;
deterministic, no `nsimplify`/`identify`). No RH claims. Merged as **Remark 11.15e** (`11_Ye_Injection_AbelPlana.md`, after Cor 11.15d).

**KĀT 1 (Beurling–Malliavin / variation-diminishing through the Bernstein measure) — NEGATIVE as a proof route, one new fact.**
Change $p=\ln t$ turns the Mellin measure exactly: $t^{s-3/2}\rho(t)dt=\phi(p)e^{sp}dp$ with the **log-concave** (PF$_2$) density
$\phi(p)=e^{-p/2}\rho(e^p)$: positive, strictly decreasing ($(\log\phi)'=-\tfrac12-e^p(1+\rho)^2<0$), $\phi\sim e^{-p}/\sqrt2$ at $-\infty$,
$(\log\phi)''=e^p(1+\rho)^2[2e^p\rho(1+\rho)-1]<0$ (bracket $B=-w/3+O(w^2)<0$), explicit first-order ODE
$\phi'=-\tfrac12\phi-e^p\phi(1+e^{p/2}\phi)^2$ (Riccati+chain, verified $10^{-9}$). So $G(s)=\int_{-\infty}^{\infty}\phi e^{sp}dp$ — the cleanest
"one positive object" form of the problem. **But it cannot yield separation:** $\zeta_*$ has **infinite type** (Prop 11.15), so the Landau/BM
upper-uniform-density bound ($\le$ type/$\pi$) is **vacuous**; and $\phi$ is **not a normalized PF$_\infty$ density** (non-integrable, $G$ converges
only on $s>1$), so Schoenberg–Edrei does not produce a reciprocal-LP spacing structure.

**KĀT 2 (Laguerre–Pólya / 2-Turán / Hankel) — NEGATIVE, and the LP PREMISE is now refuted (erratum 2026-12-02).** $f(s)=(1-s)\zeta_*(s)/\Gamma(s)$ is **entire but NOT LP**:
it inherits the **complex** zeros $\rho_n^*=\rho_n+\delta_n$ of $\zeta_*$ (Rem. 11.16b), so "all zeros real / no quadratic factor
in the Hadamard form" is **false**. The correct statement is the **two-factor** Hadamard product
$f=Ce^{Bs}\Pi_{\rm real}\Pi_{\rm complex}$. The historical KĀT-2 point (LP/Turán gives no spacing) is thereby moot *in premise*;
spacing $>\tfrac12$ stays OPEN.

**Verdict: "≤2 zeros/gap" stays OPEN**, now pinned as the minimum consecutive-zero spacing of $H$ stays $>\tfrac12$; the new reading is a
*quantitative* (not existence) sign-regularity of the log-concave density $\phi$'s two-sided Laplace transform past its abscissa — one order beyond
the exhausted TP/CM/Sturm/LP machinery. All four routes (TP, CM, Sturm/ODE, LP/Turán) are now documented negatives.

**Traps (do not repeat, cont., 8).**
- $\phi(p)\sim e^{-p}/\sqrt2$ at $-\infty$ (unbounded), **not** $\to1/\sqrt2$; the "$t^{-1/2}$ endpoint × $e^{-p/2}$" gives $e^{-p}$.
- The two-sided Laplace $\int\phi e^{sp}dp$ converges only for $s>1$ (abscissa at $s=1$, from the $e^{-p}$ tail), matching $G$'s pole at $s=1$.
- "$\phi$ strictly decreasing" may read `False` only because $\phi$ rounds to `0.0` for $p\gtrsim6$; it is strictly decreasing where nonzero.
- PF total positivity is a **difference-kernel** statement $\det[\phi(p_i-q_j)]$; the sum-kernel $\det[\phi(p_i+q_j)]$ is different and returns negative minors (irrelevant).
- A subagent that "completes" leaves behind a **zombie python process** (the run hangs on the two-sided `mp.quad([-inf,inf])` in the S1 Laplace); kill PID and — for this script — bound the integral's range or sample $s>1$ only.

### Session Results 2026-11-24: the Bernoulli-series analogue for $\log Y_o$, and explicit $G_o$ coefficients

Built the honest odd-sector analogue of the Bernoulli series $\log Y_e=\sum_m\frac{B_{2m+2}}{(2m+2)(2m+1)}z^{2m+1}$
(Thm 2.8). Deliverables: `notes/logYo_formula_2026-11-24.md`, `numerics/ch11_logYo_analog_2026-11-24.py`,
`ch11_logYo_numbers_2026-11-24.py`, `ch11_Go_Gp_Codd_2026-11-24.py`, `ch11_Go_coeffs_and_zeta_substitution_2026-11-24.py`.
All exact `Fraction` arithmetic (zero numerics except the *formal* zeta tail). No RH claims. Merged as
**Remark 4.4e** and **Remark 4.5a**/ **Remark 4.5b** (`04_Yo_Function.md`).

**The analogue (Remark 4.4e).** With $\hat Y_o(z)=\tfrac32\sum_k C[2k+1]\,k!\,2^k\,z^k$ ($\hat Y_o(0)=1$, so
$Y_o=\tfrac23\sqrt{2/\pi}\,z^{1/2}\hat Y_o$), the "half-Bernoulli" numbers are the tree moments
$E(m)=(-1)^m(m-1)!\,2^m C[2m-1]$ (Ramanujan Entry 48, OEIS A260306), and $\log Y_o=\log(\tfrac23\sqrt{2/\pi})+\tfrac12\log z+\log\hat Y_o$
with $\log\hat Y_o=-\tfrac2{45}z+\tfrac{46}{14175}z^2+\tfrac{5704}{1913625}z^3-\tfrac{2086676}{2210236875}z^4-\tfrac{6929465824}{6464942859375}z^5+\cdots$
(exact rationals). Coefficient dictionary: $c_k=[z^k](\hat Y_o-1)=\tfrac34(-1)^{k+1}E(k+1)$; the residue form
$E(m)=-(m-1)!\,[u^{-1}](u+\log(1-u))^{-m}$ (holds $m\ge2$, exception $E(1)=-1/3=-\tfrac13$ closes the arc at the branch point);
EGF $B(w)=1-2(G_o^{-1})'(-w)$; Borel–Laplace $\hat Y_o(z)=\tfrac32\int_0^\infty e^{-t}(G_o^{-1})'(zt)\,dt$.

**$G_o$ coefficients and the master-Bernoulli series (Remark 4.5a/4.5b).** The master action is a *pure* Bernoulli series
$[p^{2n}]\mathcal G(p)=\tfrac{2^{2n}B_{2n}}{(2n)!}(1+\tfrac1{2n})$; saddle bridge $G_o^{-1}(\mathcal G(p))=q(p)=p\coth p-1$ verified exactly
to $p^{24}$; hence $C[2k+1]=(k+1)2^{-k}[z^{k+1}](q\circ\mathcal G^{-1})(z)$. **Explicit $G_o$ coefficients** (PROVEN, exact): the
finite multinomial form $[z^m]G_o=\tfrac{a_0^{-m}}m\sum_{r=0}^{m-1}(-1)^r\binom{m+r-1}{r}[u^{m-1}](\sum_{k\ge1}\tfrac{a_k}{a_0}u^k)^r$
($a_k=\tfrac{C[2k+1]2^k}{k+1}$, $a_0=\tfrac23$) and the Newton reversion $g_1=\tfrac1{d_1}$, $g_n=-\tfrac1{d_1}\sum_{p=2}^n d_p[z^n](\sum_{q<n}g_qz^q)^p$;
agree to $m\le8$ (zero residual); $[z^8]G_o=-\tfrac{60701}{148898750000}$. **$\zeta$–coth substitution = RE-DERIVATION (not new):**
substituting $z=\mathcal G(p)$ into the zeta-ladder form of $G_o^{-1}$ (Cor 6.6.1a solved for $C[2k+1]$) and matching
$q(p)=p\coth p-1$ reproduces $[p^{2n}]=\tfrac{2^{2n}B_{2n}}{(2n)!}$ exactly to $p^{26}$, but it is the L–B bridge (Remark 4.5a) + the
formal (non-convergent, factorially growing inner-convolution) zeta tail of Remark 6.3.1 — the circle closes with no new number.
**Verdict:** even sector carries $B_{2m+2}$ *linearly* in $\log Y_e$; odd sector carries the *same* $B_{2n}$ only through the one
nonlinear Lagrange step, so $C[2k+1]$/$E(m)$ are rational but not a *linear* Bernoulli combination.

**Traps (do not repeat).**
- The multinomial Lagrange loop misses the $r=0$ constant term: $[z^1]G_o=a_0^{-1}=\tfrac32$ must be special-cased, else it returns $0$.
- `mp.mpf(Fraction)` raises; convert via `mp.mpf(x.numerator)/mp.mpf(x.denominator)`.
- The zeta-ladder reconstruction of $C[2k+1]$ (Cor 6.6.1a inverted) is **formal only** — truncating the tail at $i<6$ gives 0.4%→30%
  error for $j=1\to4$; do not present it as a `$10^{-52}$` verification (the tail is asymptotic, cf. the correction after Cor 6.6.1a).
- Keep the $-\tfrac13$/$m=1$ exception separate: it closes the arc at the branch point and is the *only* case where the residue form fails.

### Session Results 2026-11-26: three parallel threads — Ramanujan-sum $E(s)$ (new Remark 2.10.3), Kummer carries for clean $p=5,7$, biparity of the $\zeta_*$ residues

Three research subagents (plus orchestrator work on the median integral). All deterministic (mpmath dps 40–300
where used; A1 is pure `int` arithmetic), no `nsimplify`/`identify`, no RH claims. Merged: **Remark 2.10.3**
(`02_Ye_Function.md`), and two updates to the Open list in `12_Zeta_Star.md` (items 2 and 3).

**B1 (Ramanujan sum) — POSITIVE, wired as Remark 2.10.3.** `notes/NOTE_ramanujan_sum_E_2026-11-26.md`,
`numerics/ch_ramanujan_sum_E_2026-11-26.py` (9/9 PASS). The Abel–Plana discrepancy
$E(s)=\sum_n\varphi_s(n)-\int_0^\infty\varphi_s$, $\varphi_s(x)=x^{x-1+s}e^{-x}/\Gamma(x+1)$, is a Candelpergher
Ramanujan sum $\sum^{\mathfrak R}$ (LNM 2185) after raising the contour from abscissa 0 to 1:
$E(s)=\tfrac1{2e}+i\int_0^\infty\tfrac{\varphi_s(1+it)-\varphi_s(1-it)}{e^{2\pi t}-1}dt-\int_0^1\varphi_s(x)dx$,
convergent for all $\operatorname{Re}s>0$ — this **removes the "two disjoint strips"** of Remark 2.10.2. Companion
identities: $\sum^{\mathfrak R}\varphi_s(n)=\tfrac1{\sqrt{2\pi}}\zeta_*(\tfrac32-s)$ and
$E(s)=\tfrac1{\sqrt{2\pi}}\zeta_*(\tfrac32-s)-\int_0^\infty\varphi_s$; on integers this recasts the triple-unification
$E(m)=\tfrac2{\sqrt{2\pi}}\zeta_*(\tfrac32-m)$ as *convergent* (not ladder-resummed). Laurent tower $E(s)=-\tfrac1s+E_{\rm reg}$
(residue $-1$ at $s=0$). Verified $7.2\cdot10^{-43}$ ($s=2$), $3.3\cdot10^{-11}$ ($s=\tfrac14$); $\zeta_*(5/4)=4.47961365445466$.

**B1-linia (critical-line follow-up) — NEGATIVE as a tool, but resolves an earlier fear.** `notes/NOTE_ramanujan_critical_line_2026-11-26.md`,
`numerics/ch_ramanujan_critical_line_2026-11-26.py`. (II) IS convergent for complex $s=\tfrac14+iu$: the growth
$\varphi_s(1-it)\sim e^{u\arctan t}$ *saturates* to $e^{u\pi/2}$ and the Bose denominator suppresses it — so the earlier
suspicion of $e^{u\pi/2}$-divergence is resolved (values $O(1)$, match the anchor $E(\tfrac14)=-2.838983872$). **But** the
boundary integrand has a saddle at $t^\*=\sqrt{u/2\pi}$ of height $e^{u\pi/2-2\sqrt{2\pi u}}$ ($10^{46}$ at $u=100$,
$10^{613}$ at $u=1000$) — catastrophic cancellation exactly where 13.42e needs $t\to\infty$. The $\zeta_*$ form (IV)
reproduces the same $F-\operatorname{Re}J$ split but glues $\operatorname{Re}\zeta$ to $S_1$ into an object **without an
Euler product**, killing the Apollonius reduction that closes 13.42e. **13.42e stays closed $[twierdzenie]$ via
$F-\operatorname{Re}J$ (13.42(g)(h)); (II) does not shorten it.** Stirling $\Gamma\Phi/(2\pi i)$ with $|\Gamma|\sim e^{-\pi t/2}$
remains strictly better.

**A1 (clean $p=5,7$ via Kummer) — reformulation $[twierdzenie]$, uniform $k\ge3$ still open.** `notes/NOTE_vp_p57_proof_2026-11-26.md`,
`numerics/ch_vp_p57_proof_2026-11-26.py` (pure `int`, no PSLQ/mpmath, OVERALL PASS). The remaining inequality
$(\ast\ast)$ $P_g-P_c\le k-1$ becomes **exactly** a carries count: with $C(\mathcal M)=\tfrac{s_p(m-1)+\sum_a s_p(m_a)-s_p(m+r-1)}{p-1}$,
Legendre's formula gives $P(\mathcal M)-C(\mathcal M)=v_p((m-1)!)$ independent of $\mathcal M$, hence $P_g-P_c=C_g-C_c$ —
the $v_p((m-1)!)$ term **cancels exactly**. Nontrivial zone only $k\lesssim\log_p m$; for $k<K_0$ ($K_0(5)=5$, $K_0(7)=7$)
fat parts are absent, so the patch is a finite catalogue per $(p,k)$ — verified exhaustively (all partitions $m\le22/24$,
and $k=1,2$ to $m\le5\cdot10^5$ with $\max(C_g-C_c)=0/1$). Remaining: uniform $k\ge3$, now a **single constant** $(\dagger)$
$P_g-P_c\le2$ ($p=5$) / $\le1$ ($p=7$), i.e. one carries inequality $C_c\ge C_g-(k-1)$ on patch-competitors of bounded excess $s+bk$.

**A2-bis (biparity of $\zeta_*$ residues) — NEGATIVE as localisation, one clean structural fact.** `notes/NOTE_lemmaX_biparity_2026-11-26.md`,
`numerics/ch11_lemmaX_biparity_2026-11-26.py`. The residue asymptotics $c_k=R^{-k}\sin(k\pi/4)/\sqrt{\pi k}(1+O(1/k))$ has
period 4 in $k$ = period 2 in $n$. In the $\zeta_*$ residue basis $r_j=\sqrt{2\pi}c_{2j}/\Gamma(\tfrac12-j)$, the ratio
$\rho_n=r_{n+1}/r_n\to-\tfrac1{12}$ for **odd** $n$ (exactly $r_1$!) and $\to+\infty$ for **even** $n$ — reproducing the parity
of zero counts without monotonicity. **But** the trinomial (and its 2-pole biparity reduction) gives offsets $0.61$/$0.18$ vs
$\tfrac23$/$1/3$ — an $O(1)$ error, because the Gevrey-1 tail $\tilde R_n=O(r_n)$ is essential in every residue basis; locations
$\{0,\tfrac13,\tfrac23\}$ are a property of the fully resummed $H$, not of residue ratios. Minimal closing hypothesis
**(H$_{\rm bip}$)**: $\zeta_*(-n+\tfrac1{12})\cdot\zeta_*(-n+\tfrac7{12})<0$ for odd $n$ (margin $>0.08$). One unexplored route:
attack the Dirichlet-series tail $S(a)=\sum a_n n^{-a}$ (tree/Riccati) in the $n$-variable.

**Orchestrator (median integral representations).** `numerics/ch_median_representations_2026-11-26.py`. Four verified forms of
$1-\theta_s$ (all to $10^{-40}$): (A) $t=xs$ → $s\int_1^{\lambda(s)/s}[xe^{1-x}]^s dx$ (the user's inversion, product kernel peaking at $x=1$);
(B) **unit-interval normalisation** $\boxed{(\lambda(s)-s)\int_0^1[(1+\alpha y)e^{-\alpha y}]^s dy}$, $\alpha=(\lambda-s)/s$ — cleanly splits
the displacement $\lambda(s)-s\to\tfrac23$ from $J_s\to1$; (C) $v=t-s$ → constant kernel, limit $\to\lambda(s)-s\to\tfrac23$ (finite, no tiling);
(D) full inversion $1-\theta_s=e^s\Gamma(1+s)s^{-s}[\tfrac12-P(1+s,s)]$ where $\lambda(s)$ vanishes entirely.

**Traps (do not repeat, this session).**
- (II) is correct for complex $s$ but expensive: the saddle is at $t^\*=\sqrt{u/2\pi}$, not $t=1$; `mp.quad([0,inf])` can *miss* it at
  moderate $u$ and return a "converged" wrong value. Stirling $\Gamma\Phi$ is the single quadratic-decay tool on $\sigma=\tfrac14$.
- $C_g$ (carries) is **not bounded** ($\max C_g=9$ for $p=5$, $m<2\cdot10^6$); the content is the cancellation $C_g-C_c$, not the size of $C_g$.
- $c_2^g=[s>0]\,v_p(q+1)$ — the $[s>0]$ indicator is essential (no filler part when $s=0$).
- $\rho_n\to-1/12$ holds **only** for odd $n$; for even $n$ it is $+\infty$ — never average the two parities.
- The $v_p((m-1)!)$ term cancels only in the *difference* $P_g-P_c$; do not define $P$ itself as a carries count.

*Sources: `numerics/ch_ramanujan_sum_E_2026-11-26.py`, `ch_ramanujan_critical_line_2026-11-26.py`,
`ch_vp_p57_proof_2026-11-26.py`, `ch11_lemmaX_biparity_2026-11-26.py`, `ch_median_representations_2026-11-26.py`.*

### Session Results 2026-11-26 (cont., 2): five-subagent wave R1–R5 (anomalous primes, Dirichlet tail, complex zeros of $E$, $\zeta_*^{(r)}$ hierarchy, convergent $G_o^{-1}$) + the median-defect measure (R6) and literature triage (R7)

Five research subagents (R1–R5) plus two follow-ups (R6 mathematics, R7 literature). All deterministic (mpmath dps 40–300;
R1/R5 use exact `Fraction`/sympy), no `nsimplify`/`identify`, no RH claims. Merged: **Remark 2.10.4** (`02_Ye_Function.md`),
**§1 (1f)** of `Parts/Part2_Probabilistic_Bridge.md`, and a **sign erratum** in `12_Zeta_Star.md` item 3 + `NOTE_lemmaX_biparity`.

**R1 (anomalous $p=23,29,31$ + transfer of Lemma B(ii) to $p=5,7$).** `notes/NOTE_vp_p57_transfer_2026-11-26.md`,
`numerics/ch_vp_p57_transfer_2026-11-26.py`. **Main finding `[twierdzenie+numeryka]`:** the first drops
($m^\*(23)=27, m^\*(29)=19, m^\*(31)=22$) are **not** carry-inequality violations — greedy has $C_g=0$, is a maximizer
($G_g=G_{\max}=1$), with **0 competitors breaking $C_g-C_c\le k-1$**. The drop is sign-cancellation in the max-$G$ cohort
(S6/41/116 terms, near-balanced $r$-parity signs), whose sum lifts the valuation by exactly $\delta=1$; the exact bridge is
$v_p(\operatorname{den}E(m))=\max(0,G_{\max}-\delta)$. **Transfer to $p\ge5$ is NEGATIVE as a proof route:** the constant
$(\dagger)$ is confirmed ($\max(C_g-C_c)=2$ at $p=5,m=19$; $=1$ at $p=7,m=11$, all excess in the binomial part $c_1$), but the
$v_3$ linear coupling $3M=2N+1$ ($N\equiv1\bmod3$) has no $p\ge5$ analogue — $c_1$ telescopes over two independent progressions.

**R2 (Dirichlet tail for H$_{\rm bip}$).** `notes/NOTE_dirichlet_tail_2026-11-26.md`, `numerics/ch11_dirichlet_tail_2026-11-26.py`.
**SIGN CORRECTION (erratum to the previous round, propagated to `12_Zeta_Star.md` and `NOTE_lemmaX_biparity`):** the printed
$\zeta_*(-n+\tfrac1{12})\cdot\zeta_*(-n+\tfrac7{12})<0$ is **wrong** — both probes lie in the *same* mid-wedge
$t_-(n)<\tfrac1{12}<\tfrac7{12}<t_+(n)$, so the product is $>0$; as such it is a *consequence of Lemma B*, not an independent
closing hypothesis (it certifies neither wedge width nor zero spacing). **New structural fact `[twierdzenie+numeryka]`:**
the Riccati equation gives the exact identity $S(a-1)-S(a)=2D_2(a+1)+D_3(a+1)$ (positive tree convolutions; e.g.
$S(1)-S(2)=\tfrac1{12}$), but positivity only holds above the abscissa ($a>0$), while the probes sit at $a<-\tfrac32$ with
$99\%$ cancellation — a 6th documented negative on "≤2 zeros per gap".

**R3 (complex zeros of $E(s)$) — the headline.** `notes/NOTE_E_complexzeros_2026-11-26.md`,
`numerics/ch13_E_complexzeros_2026-11-26.py` (+ refine/probe scripts). Since $\varphi_s(n)=a_n n^s$ **exactly**
($a_n$ = tree coefficients), the Ramanujan sum of Remark 2.10.3 gives the structural split
$\sqrt{2\pi}E(s)=\zeta(\tfrac32-s)+C(s)$ with $C$ analytic and non-vanishing ($|C|\approx0.04\text{--}0.05$). Hence **the complex
zeros of $E$ in $\operatorname{Re}s>0$ are images of the Riemann zeros** under $s\mapsto\tfrac32-s$ (near $s=1-i\gamma_n$,
$\sigma\approx0.96$); $E$ carries no independent spectrum. Verified three ways (argument principle $=+13$; Newton dps 40 → 13
zeros $|E|<10^{-33}$; the 13 Riemann zeros with $0<\gamma_n\le60$). **Corrects** the obsolete "no complex zeros" of
`NOTE_E_complex_2026-11-15` (window $t\le8<\gamma_1$). Consistent with, but not implying, $E(\tfrac14+it)\neq0$ (Problem 13.42e).

**R4 ($\zeta_*^{(r)}$ hierarchy).** `notes/NOTE_zetastar_hierarchy_2026-11-26.md`, `numerics/ch_zetastar_hierarchy_2026-11-26.py`
(24/24 PASS). With $\tilde F_s^{(r)}(x)=x^{-s}(\Gamma^*(x)^{-r}-1)$, the Candelpergher lift (abscissa 1) converges for all
$\operatorname{Re}s>0$; **simple pole at $s=0$ of residue $-r/12$ for every $r$** (in the large-$x$ Stirling subleading $-r/12x^{-1}$,
not in $-\int_0^1$), and no higher-order poles for $r\ge2$ (all poles at $s=1-j$ stay simple). Mirror $r=-1$ has $d_1^{(-1)}=+1/12$.
**Trap:** the $\Gamma^*$ evaluator detonates for $x\gtrsim10^{20}$ — use $[1,50]$ exactly + analytic Stirling tail.

**R5 (convergent $G_o^{-1}=S_-{-}S_+$ ↔ median ↔ bilateral $\zeta$).** `notes/NOTE_GoInv_median_zeta_2026-11-26.md`,
`numerics/ch06_GoInv_median_zeta_2026-11-26.py`. The user's inverse-Laplace series splits as $G_o^{-1}(z)=S_-(z)-S_+(z)$ with
$S_-(z)$ **absolutely convergent** for $|z|<2\pi$ (radius exactly $2\pi$) and $S_+(z)$ **divergent Gevrey-1** (effective Borel radius
$\sqrt{4\pi^2+z^2}$, optimal truncation error $1.5\text{--}5.1\cdot10^{-5}$). Coefficient identity without $m=1$ exception:
$[z^m]G_o^{-1}=(-1)^m\zeta_*(\tfrac32-m)/(\sqrt{2\pi}m!)$ for all $m\ge1$ (verified $10^{-50}$); the difference
$\Delta_m=[z^m]S_--[z^m]G_o^{-1}=\frac{(-1)^{m-1}}{\sqrt{2\pi}m!}R_{m-1}(\tfrac32-m)$ is the exact Borel sum of the
$\zeta(\tfrac12+i)$ tail ($m=1$: $\Delta_1=-\frac{\zeta(1/2)}{\sqrt{2\pi}}-\tfrac23=\frac{R(1/2)}{\sqrt{2\pi}}$). Explicit Borel-convolution
$S_-(z)=-\frac{z}{\sqrt{2\pi}}\int_0^1 A(zu)B(z(1{-}u))du$ and Laplace images $\mathcal L[G_o^{-1}]=(1-\theta_s)/s^2$,
$\mathcal L[S_-]=-\Gamma^*(s)\Theta(1/s)/(\sqrt{2\pi}s^2)$. **Verdict `[negatywne]` for new $\zeta$ values:** unwinding returns
$\zeta(\tfrac12)=-\tfrac23\sqrt{2\pi}-R(\tfrac12)$ identically — a clean convergent unification in the Borel variable, not a new source of $\zeta$.

**R6 (median-defect measure, heavy tail $3/x$) — merged as §1 (1f) of Part2.** `notes/NOTE_median_defect_measure_2026-11-26.md`,
`numerics/ch_median_defect_measure_2026-11-26.py`. $H=G_o^{-1}=q\circ\mathcal G^{-1}$ has $H(0)=0$, $H'(0)=\tfrac23$, so
$6(\theta_s-\tfrac13)=\int_0^\infty e^{-sx}g(x)dx$ with $g=-6H''>0$, $\int g=1$. **(i)** $g^{(j)}(0)=3(-1)^{j+1}E(j+2)
=6(-1)^{j+1}\zeta_*(-\tfrac12-j)/\sqrt{2\pi}$, $g(0)=\tfrac8{45}$; **(ii)** survival tail $\mathbb P(X>x)=6(H'-\tfrac12)\sim3/x$
and $\mathbb E[X]=\infty$ ($x\mathbb P\to3$: $2.52699,2.92013,2.98859,2.99851,2.99982$ at $p=10..10^5$; density tail $3/x^2$);
**(iii)** $g$ is **not** CM ($g''(0)=-\tfrac{32}{2835}<0$) though $\theta_n$ is — the discrete CM layers (base/Koumandos/Bakan) sit atop a
non-CM density, same mechanism as $\rho_{\mathrm{odd}}'''(0)=E(4)=\tfrac{32}{8505}$. Fixed a spurious $\theta_s\to1$ vs $\tfrac12$ flag
(a manual arithmetic error; both definitions agree to $10^{-15}$: $\theta_0=\tfrac12$, $\theta_s\to\tfrac13$).

**R7 (literature triage) + orchestrator check.** `notes/NOTE_literature_theta_measure_2026-11-26.md`. Measure-by-$W$ is classical
(Adell–Jodrá 2008, BRS 2016 give the *explicit* cdf via Watson functions, Koumandos 2013 the density $k$; **Volkmer 2008**,
*Ramanujan J.* 16(3):235–245 gives an explicit factorial series by $W$ with bound "$k_n\le8/45$" — and $8/45=g(0)$). **New:**
continuous $\theta_s$ with $g=-6H''$ and $\mathcal L[g]=6(\theta_s-\tfrac13)$, the $\zeta_*$-derivatives at $0$, and the sharp tail
$\sim3/x$ with $E[X]=\infty$.

**Traps (do not repeat, this wave).**
- H$_{\rm bip}$ sign is $>0$ (both probes in the same mid-wedge), not $<0$; the $<0$ form was a sign error, and even $>0$ is only Lemma B.
- The "no complex zeros of $E$" claim of `NOTE_E_complex_2026-11-15` is **void** — its window $t\le8$ stopped below $\gamma_1=14.13$.
- $E[X]=\infty$ and $\sim3/x$ are for the *survival* function $\mathbb P(X>x)$; the density tail is $3/x^2$.
- $\Gamma^*(x)$ evaluator blows up for $x\gtrsim10^{20}$ (spurious $\sim10^{31}$) — integrate $[1,50]$ + analytic Stirling tail.
- In $S_+(z)$ the effective Borel radius is $\sqrt{4\pi^2+z^2}$, not $2\pi$; optimal truncation, then factorial growth.
- The $p=23$ drop is a max-$G$ sign-cancellation ($\delta=1$), not a carry-inequality breach; greedy is a maximizer there.

*Sources: `numerics/ch_vp_p57_transfer_2026-11-26.py`, `ch11_dirichlet_tail_2026-11-26.py`, `ch13_E_complexzeros_2026-11-26.py`,
`ch_zetastar_hierarchy_2026-11-26.py`, `ch06_GoInv_median_zeta_2026-11-26.py`, `ch_median_defect_measure_2026-11-26.py`.*

### Session Results 2026-11-27: BGW/Riccati + dwie gałęzie + jawna $\psi_a$ + Conjecture C/PF₃ + Wiener/solenoid (Partie 1–4)

Dziesięć notek + skryptów (część zlecona subagentom). Wszystkie deterministyczne (mpmath dps 40–70 +
dokładne `Fraction`/sympy; bez `nsimplify`/`identify`; PSLQ nieużywane albo tylko z testem stabilności dps;
**bez roszczeń o RH**). Statusy: `[twierdzenie]` / `[numeryka]` / `[negatywne]` / `[otwarte]`. Źródła:
`notes/NOTE_*_2026-11-27.md` + `numerics/ch*_2026-11-27*.py`.

**Splot [P1] — Riccati = punkt stały BGW zróżniczkowany dwukrotnie + hierarchia Borel–Tanner.**
`NOTE_bgw_deep_2026-11-27.md`, `ch_bgw_deep_2026-11-27.py` (81/81 PASS). `[twierdzenie+numeryka]`:
$\rho(t)=\mathbb E[N e^{-tN}]$ z $N\sim$ Borel$(1)$ (total progeny krytycznego GW z Poisson$(1)$ potomstwa),
PGF $\Phi=u e^{\Phi-1}=T(u/e)$, spełnia **Riccati $\rho'=-\rho(1+\rho)^2$** — to punkt stały $\log L=L-1-t$
($L=\mathbb E[e^{-tN}]$) **zróżniczkowany dwukrotnie**, nie osobny ansatz („master substitution" $t=L-1-\log L$
to ta sama jedna linia). Dwass: $a_n=\tfrac1n\mathbb P(\mathrm{Poisson}(n)=n-1)$. Abel (dwumian) ⇒ pełna
**hierarchia Borel–Tanner „$k$-synów"**, której ujemne momenty całkowitoliczbowe są wymierne z jawną postacią
zamkniętą; EGF momentów drzewa = **całka Bessela**. `[numeryka]`: $\rho(t)=L/(1-L)=\sum_n n a_n e^{-nt}$ do
$6.7\cdot10^{-52}$; $\rho'+\rho(1+\rho)^2=0$ do $2.7\cdot10^{-51}$.

**Splot [P1] — dwie gałęzie, jedna gęstość.** `NOTE_two_branches_2026-11-27.md`, `ch_two_branches_2026-11-27.py`.
`[twierdzenie]` (zweryfikowane 50 cyfr): $S(a)=\sum_n a_n n^{-a}=\zeta_*(a+\tfrac32)/\sqrt{2\pi}$ niesie **obie**
gałęzie — górną $S(m)=M_m$ (wymierne momenty drzewa, $\searrow1/e$) i dolną $S(-m)=\tfrac12E(m)$ (spektralna,
$E(m)=(-1)^m(m-1)!2^mC[2m-1]$). Ta sama gęstość mediany-defektu $g=-6H''$ odczytuje obie:
$g^{(j)}(0)=3(-1)^{j+1}E(j+2)=6(-1)^{j+1}\zeta_*(-\tfrac12-j)/\sqrt{2\pi}$ (dolna, wieża pochodnych w $0$) i
$g_-(x)=3P(1+P)^2=3\sum_n n^2a_n e^{-nx}$ z $\int_0^\infty x^m g_-=3\,m!\,M_{m-1}$ (górna, część atomowa); ogon
$\mathbb P(X>x)=3(\rho_{\rm odd}-1)\sim3/x$.

**Splot [P2] — jawna formuła $\psi_a$ (analog von-Mangoldta dla $\zeta_*$).** `NOTE_zetastar_explicit_2026-11-27.md`,
`ch_zetastar_explicit_2026-11-27.py`. `[twierdzenie]` domknięcie konturu Perrona (bezwarunkowe): z
$-\zeta_*'/\zeta_*(s)=\sum_n\Lambda_a(n)n^{-s}$, $\Lambda_a(n)=b_n\log n$,
$$\boxed{\;\psi_a(x)=x-\sum_{\rho}\frac{x^{\rho}}{\rho}+12c_0+\log(x-1),\qquad x>1,\;}$$
$c_0=\lim_{s\to0}(\zeta_*(s)+\tfrac1{12s})=-0.53989281565740442133$, $12c_0=-6.478713787888853$. Biegun główny
$s{=}1$ daje $x$, biegun **podwójny** $s{=}0$ daje $12c_0+\log x$, krata $\{1-j\}_{j\ge2}$ daje $\log(1-\tfrac1x)$
(→ $\log(x-1)$). Kontrast z klasyczną $\psi(x)$: zamiast $-\log(2\pi)-\tfrac12\log(1-x^{-2})$ jest $12c_0+\log(x-1)$.
`[twierdzenie+numeryka]` struktura: $\zeta_*=\zeta+R$, $R(s)=\sum_n n^{-s}(1/\Gamma^*(n)-1)$ analityczna w
$\operatorname{Re}s>0$, więc **jedyne** bieguny w $\operatorname{Re}s>0$ to odziedziczony $s{=}1$, a zera zespolone
$\zeta_*$ to $R$-perturbacje zer Riemanna: $\rho_n^*=\rho_n+\delta_n$, $\delta_n=-R(\rho_n)/\zeta'(\rho_n)$,
$\operatorname{Re}\rho^*\in[0.528,0.555]$ (**przesunięte w prawo**), 21 zer do $\operatorname{Im}\approx79$. `[negatywne]`
**formuła NIE redukuje RH**: niesie ten sam rzędu-Riemanna zbiór zer.

**Splot [P2] — odczyt Borel(1)/BGW + Conjecture C + certyfikat PF₃.** `NOTE_signregular_prob_2026-11-27.md`
(+ `ch11_signregular_prob_2026-11-27.py`) i `NOTE_pf3_certificate_2026-11-27.md` (+ `ch_pf3_certificate_2026-11-27.py`).
`[twierdzenie+numeryka]` odczyt: $a_n=\mathbb P(N=n)=\frac1{\sqrt{2\pi}n^{3/2}\Gamma^*(n)}$, więc
$\zeta_*(s)=\sqrt{2\pi}\,\mathbb E[N^{3/2-s}]$ — prawo spacingu zer $\zeta_*$ = sign-regularność przedłużenia
analitycznego $\mathbb E[N^{-a}]$. **Conjecture C** `[otwarte]`: $\zeta_*'$ ma **co najwyżej 1 punkt krytyczny na
lukę** (0 w lukach parzystych, 1 w nieparzystych) — równoważna Lematom A+B (A: luka parzysta ⇒ $\zeta_*'$
sign-określona; B: nieparzysta ⇒ $\zeta_*''$ sign-określona/unimodalna); zweryfikowana 50 cyfr dla $n\le16$
($J=40$, $N_1=500$). Ściślejsza niż sam „≤2 zera/lukę" (już dowiedzione przez siodło, `thm:zstzerolaw`), które daje
tylko **lokalną** monotoniczność koło zer wiodących $x_k^*=\frac{2k+1}{3}$, nie globalną unimodalność — stąd
Conjecture C pozostaje otwarta. **Certyfikat PF₃**: kryterium i redukcja $Q<0\iff C>0$ `[twierdzenie]`; $\phi(p)=e^{-p/2}\rho(e^p)$ jest **ściśle PF₃**
(jądro różnicowe rzędu 3, sygnatura $(+,-,-)$ wg Karlina) **pod warunkiem $C>0$**, który jest `[numeryka]` (50 cyfr),
nie dowiedziony — H($C>0$) otwarte. **Korekta kryterium planującego**: „PF₃ ⟺ $L'''\le0$" jest
**fałszywe** (kontrprzykład: gęstość gamma $x^{a-1}e^{-x}$ jest PF∞, a $L'''=2(a-1)/x^3>0$); poprawne kryterium
Karlina (zlepianie wierszy wyznacznika Hankela): PF₃ ⟺ $L''<0$ **i** $Q=2L''^3+L''L''''-L'''^2<0$, z jawnym
$Q=2t^3(1+\rho)^5\widetilde R(t,\rho)$, $\widetilde R$ = 19-wyrazowy wielomian (sprawdzony dokładnie). **Transport
PF₃ → odstęp $>\tfrac12$ (H$_{\rm bridge}$) pozostaje [otwarte]** — to sam „jeden rząd wyżej" od wyczerpanej
maszynerii (TP, CM, Sturm/ODE, LP/Turán, Beurling–Malliavin, ogon Dirichleta).

**Splot [P3] — ściana min-modulus przez algebrę Wienera + solenoid.** `NOTE_wiener_algebra_2026-11-27.md`,
`NOTE_profinite_wall_2026-11-27.md` (+ `ch_wiener_algebra_2026-11-27.py`, `ch_profinite_wall_2026-11-27.py`).
`[twierdzenie]` (Wiener/Gelfand): $\Phi(t)=\sum_n a_n e^{-2\pi i t/n}$, i $\inf_t|\Phi|>0$ $\iff$ miara
$P=\sum_n a_n\delta_{1/n}$ jest **jednostką** $\ell^1(\mathbb Q_d)$ $\iff$ $\widetilde\Phi$ bezzera na solenoidzie
$S=\varprojlim(\mathbb T, z\mapsto z^n)$ (obraz $\mathbb R\to S$ gęsty). `[twierdzenie]` **$L_\Phi=\sum_n a_n/n=M_1
=\tfrac12$ dokładnie** ($1/2$-Lipschitz; ten sam $\tfrac12$ co moduł $\Phi_R=F_H/\pi^2$, bo pochodzi z $M_1$).
Poisson na $\mathbb Q/\mathbb Z$ = ta sama treść `[negatywne]` jako separator; Abel/Stieltjes
$\Phi(t)=e^{-2\pi it}+2\pi it\int_0^1 A(x)e^{-2\pi itx}dx$ z kuspidem pierwiastkowym $A(x)\sim\sqrt{2x/\pi}$
`[twierdzenie]`, zweryfikowane $10^{-45}$. Rekord $\min|\Phi|=0.00339$ (warunkowo $>0$).

**Splot [P4] — refleksja $E$, genus-2, refleksja $Y_o$.** `NOTE_E_reflection_Czeros_2026-11-27.md`
(+ `ch_E_reflection_Czeros_2026-11-27.py`): `[twierdzenie]` jedyna nietrywialna relacja to **odziedziczona** FE
$\sqrt{2\pi}E(s)=\chi(\tfrac32-s)\zeta(s-\tfrac12)+C(s)$; `[negatywne]` $E$ samo nie ma prostego odbicia.
`[twierdzenie+numeryka]` $C$ nie zeruje się w $\operatorname{Re}s\le3/2$; 79 zer $E$ == 79 zer Riemanna ($\gamma\le200$),
żadnych nowych. `NOTE_elevation_genus2_2026-11-27.md` (+ `ch_elevation_genus2_2026-11-27.py`): `[twierdzenie]`
dokładne Meijer-G $\Gamma(a,x)=G^{2,0}_{1,2}(x|\begin{smallmatrix}1\\a,0\end{smallmatrix})$,
$\gamma(a,x)=G^{1,1}_{1,2}(x|\begin{smallmatrix}1\\a,0\end{smallmatrix})$, $K_0(2\sqrt w)=\tfrac12G^{2,0}_{0,2}(w|;0,0)$
→ $Y$, $Y_o/Y_e$ są ilorazami G/Γ (genus 1). `NOTE_Yo_reflection_symmetry_2026-11-27.md`
(+ `ch_Yo_reflection_symmetry_2026-11-27.py`): `[negatywne]` asymetria refleksji
$Y_o(-z)=-i\,\mathrm{sgn}(z)\,\widehat P_o Y_o(z)$ ($\widehat P_o:a_m\mapsto(-1)^m a_m$, inwolucja) to **czysta
księgowość cięcia**; pod-drabina $\zeta_*(\tfrac12-2j)$ to nieparzysta gałąź już zamkniętej wymiernej drabiny — bez
nowej treści arytmetycznej ani informacji o zerach (RH).

**Scalenie.** Partia 1 → `papers/article1_scaled_gamma/part2_probabilistic.tex` (`sec:borel`, `sec:twobranches` +
3 bib); Partia 2 → `papers/article1_scaled_gamma/article1_scaled_gamma.tex` §11 (`thm:psia` [eq:psia] + `rem:psia` + `rem:zstborel` [eq:zstborel] +
`conj:zstcp` + `rem:zstcp`; skompilowane czysto, exit 0). Partia 3 (`papers/article2_scaled_zeta/article2_scaled_zeta.tex` §6:
Wiener/jednostka + solenoid $L_\Phi=\tfrac12$ + ZS.6/Rouché) oraz Partia 4 (`Parts/Part4_Delimitations.md` +
`14_Open_Problems.md`: refleksja $E$, genus-2, refleksja $Y_o$, PF₃) — **oczekują na scalenie**.

**Restrukturyzacja `papers/` do 2 artykułów (2026-11-27, wariant A).** Dawna samodzielna praca
probabilistyczna (`article1_probabilistic/`) **wcielona jako Part II** Artykułu 1 (Scaled Gamma), przez
`\input{part2_probabilistic.tex}`; `article2_master_action` → `article1_scaled_gamma`,
`article3_zeta_program` → `article2_scaled_zeta`. Etykiety kolizyjne (`eq:Cdef`,`eq:zst`,`sec:intro`)
przemianowane na `eq:pCdef`/`eq:pzst`/`sec:pintro`; `sec:appendix`→`sec:master`; do preambuły rodzica
dodane `\Q,\X,\Li,\Res,\sgn,\Mellin`; do bibliografii 6 bibitemów (Ramanujan1911, Bakan2016,
FlajoletSedgewick, Borel1942, Dwass1969, Tanner1961). Oryginał tylko w `Thrash/article1_probabilistic_archive/`
(nic nie usunięte). Struktura docelowa: **Art. 1 Scaled Gamma** (fundamentalna + probabilistyka) /
**Art. 2 Scaled Zeta** (program ζ + reprezentacje konwergentne).

**Pułapki (nie powtarzać).**
- PF₃ **nie** jest „$L'''\le0$" (fałsz; gamma jest PF∞ z $L'''>0$); poprawne kryterium Karlina to
  $Q=2L''^3+L''L''''-L'''^2<0$ (Hankel, sygnatura $(-1)^{k(k-1)/2}$). Nie testować PF₃ przez losową kolokację
  wyznaczników (blisko osobiwe → runda); używaj jawnego $Q=2t^3(1+\rho)^5\widetilde R$ (19-wyrazowy wielomian).
- $\Lambda_a$ wymaga dzielenia przez $a(1)$ (surowe $1/\Gamma^*$ daje $\Lambda_a(2)=0.6651$ zamiast $0.7212$);
  $1/\Gamma^*(n)=\sqrt{2\pi}n^{n+1/2}e^{-n}/n!$ (NIE jej odwrotność).
- $\zeta_*$ ma zera **zespolone** (transformaty Mellina, nie Stieltjesa); „tylko rzeczywiste" daje fałszywe
  $\psi_a>x$ (rozjazd $\sim4.9$ przy $x=100$). Suma $\sum_\rho x^\rho/\rho$ zbieżna **warunkowo** (nie jednostajnie).
- $c_0$ ma znak `-` ($\zeta_*=-\tfrac1{12s}+c_0+\dots$), więc $12c_0=-6.4787$ (ujemne); $\log(x-1)$ z
  $\log x+\log(1-\tfrac1x)$, nie z $\log(1-x^{-2})$.
- Conjecture C: kolumna „#crit" to **zliczanie na siatce** (certyfikat, nie dowód); 50-cyfrowa
  sign-określoność Lematów A/B to właściwy dowód numeryczny. „≤2 zera/lukę" jest **już domknięte** (siodło) —
  Conjecture C to mocniejsza, wciąż otwarta sign-regularność.
- `\E` w plikach `.tex` to $\mathcal{E}$, nie wartość oczekiwana — pisz jawne `\mathbb E`/`\mathbb P`.

*Sources: `numerics/ch_bgw_deep_2026-11-27.py`, `ch_two_branches_2026-11-27.py`, `ch_zetastar_explicit_2026-11-27.py`,
`ch11_signregular_prob_2026-11-27.py`, `ch_pf3_certificate_2026-11-27.py`, `ch_wiener_algebra_2026-11-27.py`,
`ch_profinite_wall_2026-11-27.py`, `ch_E_reflection_Czeros_2026-11-27.py`, `ch_elevation_genus2_2026-11-27.py`,
`ch_Yo_reflection_symmetry_2026-11-27.py`.*

### Session Results 2026-11-27 (cont., 9): five parallel threads close — PF₃ proved, OP-7.2 solved, CM $F(s)$, anomalous primes, ζ_* drift

Five threads (four user directions 1–4 plus the ζ_* zero-drift census) closed in parallel. Two yield new
**theorems** written into the papers; the rest are positive analyses / tight negatives. No RH claim anywhere.

**1 — PF₃, $C(w)>0$ PROVED (closes H($C>0$)) — `[twierdzenie]`.** The log-cubic $C$ of `thm:pf3` is positive on
$(0,1)$ by a two-region direct lower bound: (I) on $(0,0.999]$ the series $C=\sum_{n\ge9}c_nw^n$ has $c_n>0$
*exactly* for $9\le n\le825$, giving $C\ge w^9(\tfrac1{72}-w^{817}S)$ with the *signed* tail
$w^{817}S=2.09\times10^{-4}<\tfrac1{72}$ (margin $66\times$), far tail $n>10^5$ by the triangle bound
$|c_n|\le\tfrac{1.011}{n}[392+1060(1+\log n)+1440(1+\log n)^2]$; (III) on $[0.999,1)$ the finite expansion
$C(1-x)=1+\sum A_{kj}x^k\log^jx$ gives $|C(1-x)-1|\le0.1387<1$, so $C\ge0.861$. **Key trap:** the naive triangle
bound fails ($c_n$ changes sign at $n=826$, $c_n\sim-2\log n/n^2$, overestimated $\sim10^9\times$); the *signed*
coefficients on $[826,10^5]$ are exactly what carries the proof. ⇒ $\phi=e^{-p/2}\rho(e^p)$ is **strictly PF₃
unconditionally**; H(bridge) (PF₃⇒spacing $>\tfrac12$) stays open. `NOTE_pf3_closure_2026-11-27.md`.
**2 — OP-7.2 SOLVED — `[twierdzenie]`.** $\inf_{t}|\Phi(t)|=0$ unconditional; the tree measure
$P=\sum a_n\delta_{1/n}$ is **not** a unit of $\ell^1(\mathbb Q_d)$ (uncountable zero set on the solenoid). Method:
Interior-Disk transfer from the $c_B$ object — same spectrum $\{1/n\}$, weights differ only by
$a_n=n^{-3/2}(1-r_n)/\sqrt{2\pi}$, $r_n=1-1/\Gamma^*(n)$; gain factor $\widetilde\alpha(257)/2=0.49908176>0.499$,
threshold $2K/c_1=54.815$ and budget $B_0$ weight-independent; witness $x_0=0.881072985637164$ + 246-digit $k_0$
gives $\rho_0'=B_0-|W_{54}^{\Phi}|\ge0.0037963>0$ (91% of budget), $\overline{D(0,0.0038)}\subset\widehat P(S)$.
`NOTE_solenoid_unit_2026-11-27.md`.
**3 — CM of $F(s)=\lambda(s)-s-\tfrac23$ — positive (order 10).** $(-1)^nF^{(n)}(s)\ge0$, $n=0..10$, $s\in[0.01,300]$,
Newton on `gammainc` dps 70 (matches the exact Choi series to $10^{-27..-40}$). Mechanism: CM lives at the
Laplace/defect level ($F$ and $\theta_s-\tfrac13$ CM) even though the densities $h,g$ are not ($g''(0)=-32/2835<0$).
Limits $F(0)=\ln2-\tfrac23$, $F\sim8/(405s)$. [Trap: complex Cauchy differencing fails — Newton drifts to a wrong
branch — use real-axis `mp.diff` only.] `NOTE_median_gamma_cm_2026-11-27.md`.
**4 — Anomalous primes $v_p(\operatorname{den}E(m))$ — Kummer-analog genuinely distinct.** Census $409/667=0.6132$
Nemes-irregular in $[5,5000]$ (just below $1-1/e$); multi-drop count $\{1:226,2:120,3:45,4:15,5:3\}$, mean $1.6528$
(Poisson(1)|$_{\ge1}$ with heavy tail). Only $51/90$ overlap with Kummer-irregular; $23,29,31$ Kummer-*regular*.
Choi $c_k$: **no** anomaly transfer from $E(m)$ (primes enter in increasing order $m_E=(p-1)/2$, $k_c=(p-3)/2$).
$p=5,7$: constant (†) false ($C_g-C_c$ grows $\sim\log_p m$); the universal bound $C_g-C_c\le k-1$ holds.
`NOTE_vp_anomalous_deep_2026-11-27.md`.
**5 — ζ_* zero drift right of Re s=1/2 is a moderate-height artefact.** 649/649 zeros (γ≤1000) right of the line,
shift $+0.00117..+0.0546$ decaying $\sim\gamma^{-1/4}$; but Re$\,R(\tfrac12+it)=-c_0-\sum_{n\ge2}a_nn^{-1/2}\cos(t\ln n)$
($c_0=0.0779$) is almost-periodic with closure $[-0.2107,+0.0550]$ (Kronecker), so its sup is **positive** and Re$\,R$
provably crosses zero on a sparse subsequence — no one-sided law. `NOTE_zetastar_drift_2026-11-27.md`.

**Product identity (separate, earlier in the wave).** $Y_e(-1/z)Y_o(1/z)=2\Gamma(1+z,z)/\Gamma(1+z)-1
=2\Pr(\mathrm{Pois}(n)\le n)-1$ — Nemes 2016 corrected (index $\Gamma[z,z]\to\Gamma[1+z,z]$, convention
$Y_e(-1/z)=1/\Gamma^*(z)$) and verified $10^{-31}$; written as `rem:productmedian`.
`NOTE_YeYo_product_identity_2026-11-27.md`.

**Manuscript merges.** `article1_scaled_gamma.tex`: `rem:pf3` rewritten (the $C>0$ rigor-gap closed by the two-region
bound, H(bridge) the sole residual). `article2_scaled_zeta.tex`: new `thm:op72` (proof sketch of the Interior-Disk
transfer), `rem:wiener` final sentence, `p:open` OP-7.2 bullet, abstract T3 line. `Parts/Part4_Delimitations.md`:
wall row (§0), §1.7 (OP-7.2 closed), §3.8 and OP-2 (H($C>0$) closed). Both papers compile clean (tectonic, overfull-
hbox only).

**Traps (do not repeat, this wave).**
- PF₃: the tail bound must use **true signed** $c_n$, not the triangle inequality (the raw $c_3$ set
  $\{24,-78,90,-42,6\}$ hides $\sim10^9$ cancellation); reserve $A(n)$ for the geometric far tail $n>10^5$.
- Solenoid: do **not** halve the prime-tail threshold ($2\zeta(\tfrac32)^2/c_1^2=54.82$, not $27.41$); do not insert
  the $c=1/\sqrt{2\pi}$ into $W_{54}^{\Phi}$ when comparing to $B_0$; descent without a global $x$-grid stalls at a
  shallow min ($0.034$), with $64$-grid + golden section it reaches $1.2\times10^{-9}$.
- CM $F$: use real-axis `mp.diff`, never complex Cauchy on the median equation.
- Drift: a decaying one-sided bound is **not** a one-sided law; the Kronecker sup $+0.055$ is the falsifier.

*Sources: `numerics/ch_pf3_closure_2026-11-27.py`, `ch_solenoid_unit_2026-11-27.py`,
`ch_solenoid_witness_2026-11-27.py`, `ch_median_gamma_CM_2026-11-27.py`, `ch_vp_anomalous_deep_2026-11-27.py`,
`ch_zetastar_drift_2026-11-27.py`, `ch_YeYo_product_identity_2026-11-27.py`.*

### Session Results 2026-11-28: the ProductLog correction (F1 TRUE, #2 formal) + the reciprocal-sector cohort (K1–K4, A1/A2) + backlog merge of the 2026-11-27 wave

Two batches: (i) a **correction** to the ProductLog verification (the user's clean Nemes formula is TRUE; my earlier
negative was a mis-transcription), and (ii) the reciprocal-sector cohort that became `sec:reciprocal` + `sec:purity` +
`sec:zerolaw` of Art. 1, plus the merge of the leftover 2026-11-27 wave notes. All deterministic mpmath/exact
`Fraction`, no `nsimplify`/`identify`, no RH claims.

**ProductLog correction — `[twierdzenie]` (F1) + `[negatywne]` (#2 as convergent identity).** The user's ACTUAL
formula is the clean **Nemes-coefficient Puiseux series**, NOT the inverse-Laplace-integral form I first transcribed
from `MainScripts`:
$$W(-e^{-1-z})=-1+\textstyle\sum_{k\ge0}\frac{C[2k]}{1+2k}(2z)^{k+1/2}-\sum_{k\ge0}\frac{C[2k+1]}{2(k+1)}(2z)^{k+1}.$$
This is **exactly true** (agreement `1e-41` at N=25): with $w=1+W(-e^{-1-z})$, $z=h(w)=-w-\log(1-w)=\sum_{m\ge2}w^m/m$,
so $w=h^{-1}(z)$ in $v=\sqrt z$, and the reversion coefficients ARE the Nemes $C[n]$
($C[0]{\to}\sqrt2$, $C[1]{\to}-2/3$, $C[2]{\to}\sqrt2/18$ — the first three checked by hand and by script). The
$We^W=x$ property is inherited **only** in the odd (half-integer) sector — the same parity law as everywhere else.
The companion form re-expanding $G_o^{-1}[z]=\sum_k C[2k+1](2z)^{k+1}/(2(k+1))$ through the half-zeta ladder
$\zeta(1/2\pm i)$ is **formal only**: the descending part $A_m$ (finite in $k$) does not equal the direct coefficient
$2^{m-1}C[2m-1]/m$, and the missing ascending $B_m$ is Gevrey-1 divergent (partial sums $0.08388{\to}0.08396{\to}0.08357$
vs needed $0.08407$ at $m=1$) — the same divergent ascending half-zeta ladder as everywhere in the project.
`notes/NOTE_ProductLog_halfzeta_ILT_2026-11-28.md` (corrected), `numerics/ch_ProductLog_id2_2026-11-28.py`.

**Reciprocal-sector cohort (K1–K4, A1–A2) → Art. 1 `sec:reciprocal` (+ `sec:purity` + `sec:zerolaw`).** All six
closed; notes `notes/NOTE_{gstar_split_discriminator,borel_duality_gstar,zetastar_stieltjes_tower,Wneg_saddle_bridge,
binet_inverse_laplace,YoYe_inverse}_2026-11-28.md` + `numerics/ch_*_2026-11-28.py`.
- **K1 (parity split of $1/\Gamma$) `[twierdzenie]`.** $1/\Gamma(z)=z\sqrt{\operatorname{sinc}(\pi z)}
  \exp(\gamma z+\sum_m\frac{\zeta(2m+1)}{2m+1}z^{2m+1})$: the even factor carries only $\zeta(2m)\in\mathbb Q[\pi^2]$,
  the odd factor only $\gamma_0$ and the odd zetas. Discriminator: the strict even sector is Stieltjes-free and
  odd-zeta-free; the single leak to $\gamma_{k\ge1}$ is the diagonal Binet moment $B_2=-\zeta''(0)-2$ (still
  odd-zeta-free), so the leak is fully characterized, not open.
- **K2 (Borel duality) `[twierdzenie]`.** $1/\Gamma=e^z z^{1/2-z}/\sqrt{2\pi}\cdot 1/\gstar$; bridge factor elementary;
  $\gamma$ and $\zeta(\text{odd})$ live only in the radius-$1$ log-face of $1/\Gamma$, invisible to the divergent face
  $1/\gstar$ (carrying only $\zeta(2m)=|B_{2m}|$). Log-layer Borel $B_{\log}=(1/2u)\coth(u/2)-1/u^2$, radius $2\pi$.
  New constant $c_0=\zeta(0)-\gamma/12+V_{\rm all}$, $V_{\rm all}=\sum_{n\ge1}[1/\gstar(n)-1+1/(12n)]
  =0.0082084897510\ldots$ — a Stieltjes-at-zero datum, PSLQ-negative at dps 70 (not a finite $\{\gamma,\zeta(k)\}$
  combination).
- **K3 ($W_{-1}$ saddle) `[twierdzenie]`.** $\beta_n=[z^n]1/\Gamma\sim(-1)^n\sqrt{2/\pi}\,\sqrt n/n!\;
  \operatorname{Im}[e^{-nz_0}z_0^{1/2-n}/\sqrt{1+z_0}]$, $z_0=1/W_{-1}(-n)$; the same $W_{-1}$ branch as the
  master-action tree.
- **K4 (Stieltjes tower) `[twierdzenie+numeryka]`.** Laurent constants $C_j^*$ of $\zst$ at $s=1-j$:
  $C_0^*=\gamma_0+R(1)$, $C_1^*=c_0$, $C_2^*=-0.036035\ldots$, with $C_j^*=\gamma r_j+\sum_{k\ne j}r_k\zeta(1-j+k)+\Delta_j$;
  clean closure only at $j=0$ (for $j\ge1$ the sum sits outside its strip, Gevrey-1 residue $\Delta_j\approx-0.02245$).
  **Negative:** the $C_j^*$ signs do NOT pair like the residues $\{r_j\}$ — the zero-count parity lives in the rational
  residues, never in the Laurent constants.
- **A1 (Binet inverse-Laplace) / A2 (reciprocal $Y_oY_e$)** `[twierdzenie+numeryka]` — the odd/even inverse-Laplace
  pair closing the even face.

**Purity + zero-law written into Art. 1 (`sec:purity`, `sec:zerolaw`).** The `Log F` trans-series with coefficient
ring $\mathcal K=\mathbb Q[\sqrt\pi,B_{2m}]$ (Theorem `thm:purity`, hypotheses H1–H5, five-cancellation sketch,
domain-of-purity remark) and the on-axis zero law $z_n=\tfrac\pi4(n+\tfrac12)^2-\tfrac1{12}+O(1/z_n)$ refined to
$z^{-9/2}$, every coefficient in $\sqrt\pi\,\mathbb Q[\pi]$ (Remark 9.3.2c: $c_{7/2}=-1.3138055$,
$c_4=-3.5020553$ [erratum vs old $+0.074$], $c_{9/2}=+0.4187393$); Corollary `cor:zetafree` (on-axis zero set is
zeta-free). Both compile clean (tectonic exit 0, no undefined refs). Commit `752e0e4`.

**Backlog merged (2026-11-27 wave), now in the journal:**
- **choi–Nemes–Kummer trichotomy** `NOTE_choi_nemes_2026-11-27.md` — common carrier $\mathcal G$ (even coefficients
  = renormalized Bernoulli; $C[2n]=\gamma_n/(2n-1)!!$ a Bell transport); **no** common valuation indicator (overlap
  $51/237$, hypergeometric $z=0.235$, independence); **correction** to `NOTE_gamma_median_choi`: the Choi $c_k$
  carries its OWN valuation drop (4th independent irregularity; $11\in\operatorname{den}c_7$ but $11\notin c_8$).
- **solenoid constructive** `NOTE_solenoid_constructive_2026-11-27.md` — the OP-7.2 witness is a **residue class mod $L$**
  (not a number), $k_0/L=0.608\ldots$ uniform; all 54 primes ($p\le251$) necessary; CRT exact (commensurable rank-1
  spectrum) vs Dirichlet (incommensurable rank-$\aleph_0$); rate is tail-dominated $\Phi(t_N)=O((\log t_N)^{-1/2})$.
- **vp-drop proof** `NOTE_vp_drop_proof_2026-11-27.md` + `REPORT_vp_drop_2026-11-27.md` — $\delta=1$ at first drop
  (simple root of $P_s$, Thm 1, 18/18); $E(m)=-\Gamma(m)\operatorname{Res}(u+\log(1-u))^{-m}$ exact; census to
  $p=10000$ gives density $0.621$ (→$1-1/e$ from below) and multi-drop law $\approx\operatorname{Poisson}(1)|_{\ge1}$
  (mean $1.6024$; the "$1.6528$ heavy tail" was a finite-range fluctuation).
- **zetastar one-sided** `NOTE_zetastar_onesided_2026-11-27.md` — **corrects the drift note**: $\{\ln n\}$ is
  $\mathbb Z$-independent, not $\mathbb Q$; the true phase space is the prime solenoid $\mathbb T^{\{\text{primes}\}}$
  with relations $\theta_n=\sum_{p\mid n}e_p(n)\Theta_p$; the "$+0.055$ sup" is **unattainable** (phantom); the true
  min is the Liouville twist $s|_{\text{all-}\pi}=-0.04394$, so $\operatorname{Re}R < 0$ uniformly (one-sided law, density
  $\rho=0$), reversing the "artefact" verdict. Rigorous $m>-c_0$ stays OPEN.
- **Hbridge** `NOTE_Hbridge_2026-11-27.md` — H(bridge) (PF₃ ⇒ spacing $>\tfrac12$) NOT closed; three reductions
  (R0: cos factor is noise; R1: Prüfer phase feeds on variance only; R4: Legendre–Fenchel cumulant-continuation) and
  two decisive negatives (R2: PF₃ is the wrong carrier — PF₃ densities can have zero-free transforms; R3: gamma is
  PF∞ yet zero-free). Residual = a cumulant-continuation statement, one order beyond the exhausted machinery.

**Traps (do not repeat, this wave).**
- **The earlier ProductLog "negative" was a transcribing error**: the inverse-Laplace-integral form
  (`(-I)^i`,`I^i` constants) is NOT the user's formula; the user's $C[n]$ Puiseux series is exact. Do not re-assert
  "the ProductLog formula is false" — only the half-zeta LADDER re-expansion (`#2`) is formal/divergent.
- `mp.mpf(mpc(...))`/`mpify` are unavailable; use `mpc`,`mpf`,`mp.nstr` directly; `mpf` does not format with
  `:.12f` (use `mp.nstr`).
- `vp_int` must apply `abs(n)` (negative numerators returned $v_p=0$); reversion is of the even $\mathcal G$, never
  the non-injective $q$; $E(m)=2S(-m)$ only in analytic continuation (naive $\sum a_nn^m$ diverges).
- "all phase aligned" is the MAXIMUM of $|\Phi|$; the zero comes from **dispersion** (p-adic vector cancellation via
  exact CRT), never alignment. Sample independent *prime* phases then form $\theta_n$ via $(\star)$; never iid
  $\theta_n$ (fabricates a false tail below $m$). Reduce `k0 % n` integer-wise before adding fractional $x_0$.
- `C[s]\bmod p=\operatorname{num}C[s]\bmod p$ only for $s\le p-3$ (denominator is then a $p$-unit).

*Sources: `numerics/ch_ProductLog_id2_2026-11-28.py`, `ch_gstar_split_2026-11-28.py`, `ch_borel_duality_2026-11-28.py`,
`ch_Wneg_saddle_2026-11-28.py`, `ch_zetastar_stieltjes_tower_2026-11-28.py`, `ch_binet_invlaplace_2026-11-28.py`,
`ch_YoYe_inverse_2026-11-28.py`, `ch_beta_multip_yxe_2026-11-28.py`, `ch_log_injected_gstar_2026-11-28.py`,
`ch_choi_nemes_2026-11-27.py`, `ch_solenoid_constructive_2026-11-27.py`, `ch_vp_drop_proof_2026-11-27.py`,
`ch_vp_drop_census_p10000_2026-11-27.py`, `ch_zetastar_onesided_2026-11-27.py` (+ `_min`, `_min2`), `ch_Hbridge_2026-11-27.py`.*

### Session Results 2026-11-29: ProductLog reconciliation (K1/K2/K3) + 2026-11-29 research wave

Closeout of the ProductLog ↔ half-zeta thread begun 2026-11-28. Three reconciliations (K1/K2/K3) plus the
2026-11-29 wave of notes/scripts. All deterministic mpmath dps 40–50 + exact `Fraction`/sympy; no
`nsimplify`/`identify`; PSLQ only with dps-stability; no RH claims. Original user question ("$\zeta$ as a Mellin
transform of the $\theta$ function") resolved NEGATIVE — parity wall (classical $\theta$ is even/$n^2$; $W$'s zeta
content is odd/$\zeta_*$/$1/\Gamma^*(n)$); the only convergent form of $W$ is the tree function $T/(1-T)$, already closed.

**K1 (Borel-resummed ProductLog via $\Theta$) — `[negatywne]`.** Substituting the Gevrey-1 Borel object
$\Theta=\sum(-1)^k\zeta(\tfrac12-k)w^k$ (the bare half-zeta ladder) into the odd sector of $W$ reaches nothing:
$\Theta$ carries the *bare* $\zeta$, $W$'s odd sector carries the *Bose-weighted* $\zeta_*$; the weight $1/\Gamma^*(n)$
is exactly what converts the divergent ladder into the tree weight $a_n=n^{n-1}e^{-n}/n!$. The **only** convergent
representation is $W(-e^{-1-z})=-T(e^{-1-z})=-\sum_{n\ge1}n^{n-1}e^{-n(1+z)}/n!$ (Re $z\ge0$). The naive
interchange leaves $\sum a_n n\sim\sqrt{2N/\pi}$ divergent. `NOTE_borel_productlog_2026-11-29.md`.

**K2 (ProductLog as a Mellin image of $\zeta_*$/$E(s)$) — `[re-classification]`.** Reverse of
`ch_ProductLog_zetastar_2026-11-28.py` is the known $[z^m]G_o^{-1}=(-1)^m\zeta_*(\tfrac32-m)/(\sqrt{2\pi}m!)$
(`NOTE_GoInv_median_zeta_2026-11-26.md` §2.1). The only dressing is a Mellin–Barnes tautology (the Barnes contour
*is* the Nemes series, $|z|<2\pi$); the honest single Mellin has an **empty strip** ($G_o^{-1}\sim\tfrac12z-1$ both
ends). The RMT reading $\Mellin[G_o^{-1}]=\Gamma(s)\zeta_*(\tfrac32+s)/\sqrt{2\pi}$ is malformed, not false-but-close.
`NOTE_W_mellin_zetastar_2026-11-29.md`.

**K3 (Bose reflection vs $W_0$/$W_{-1}$ branches) — `[negatywne]` + one NEW `[twierdzenie]`.** Substituting
$\Gamma^*(z)\Gamma^*(-z)=1/(1-e^{-2\pi iz})$ into the even sector yields **no** product/reflection identity between
$W_0$ and $W_{-1}$. Obstruction: the two real branches are exchanged by $u=\sqrt z\mapsto-\sqrt z$ at *fixed* $z$, while
Bose acts on $z\mapsto-z$ (a fourth-root rotation $u\mapsto e^{\pm i\pi/4}u$), and for $z>0$ sends $-e^{-1-z}\mapsto
-e^{-1+z}<-1/e$ (outside the real two-branch window) — imaginary-axis vs real-axis. **The carrier statement (positive,
proved $<10^{-40}$):** the even/odd Nemes split **is** the branch (anti)symmetrization,
$E=\sum\frac{C[2k]}{1+2k}(2z)^{k+1/2}=(W_0-W_{-1})/2$, $O=-\sum\frac{C[2k+1]}{2(k+1)}(2z)^{k+1}=(W_0+W_{-1}+2)/2$ —
the $\Gamma^*$/Bernoulli sector discriminates the two branches (separation), the tree/$\zeta_*$ sector carries their
common part. Written into Art. 2 as Remark `rem:branchparity` (eqs `eq:branchparityE`/`eq:branchparityO`).
`NOTE_W_bose_branch_2026-11-29.md`.

**Closeout merges.** (a) Art. 2 §bridges: new Rem. `rem:branchparity` (branch-symmetrization theorem). (b) Part4
Delimitations: new §2.18 (Borel→tree negative), §2.19 (Mellin-of-$\zeta_*$ reclassification, empty strip),
§2.20 (Bose-branch negative + symmetrization carrier). (c) `article2_scaled_zeta.tex` recompiled clean (tectonic,
overfull-hbox only, no undefined refs). Commit `5bc04f9`.

**Traps (do not repeat).**
- "$\zeta$ as Mellin of $\theta$" is the parity wall (even $\theta$/$n^2$ vs odd $W$/$\zeta_*$); "theta-star" = tree density, closed.
- The odd-sector Mellin of $G_o^{-1}$ has an **empty convergence strip**; do not quote the RMT as a valid single transform.
- Bose reflection vs branch exchange: distinct actions ($z\mapsto-z$ vs $u\mapsto-u$); do not conflate them into a
  "product/reflection identity" between $W_0$ and $W_{-1}$.

*Sources: `numerics/ch_borel_productlog_2026-11-29.py`, `ch_W_mellin_zetastar_2026-11-29.py`, `ch_W_bose_branch_2026-11-29.py`.*

### Session Results 2026-11-30: cztery strzały (A median-complex, B ζ_*-onesided, C p-adyka Choia, D Hadamard/czynnik zerowy $Y_o$) + product-log analog

Cztery równoległe wątki domknęły medianę, jednostronność zer $\zeta_*$, spis p-adyczny Choia i pytanie
Hadamarda o $\Yo$. Skrypty w `numerics/`, notki w `notes/`. Wszystkie deterministyczne mpmath (dps 40–60) +
dokładne `Fraction`/sympy; bez `nsimplify`/`identify`; PSLQ tylko z testem stabilności dps; bez roszczeń o RH.

**A (median complex — `NOTE_median_complex_2026-11-30.md`, `ch_median_complex_2026-11-30.py`, `ch03_median_complex_zeros_2026-11-29.py`).**
Struktura Choia funkcji mediany $\lambda(z)$: Gevrey-1 (promień Borela $R\approx7$), osobliwość istotna $\lambda(z)$ w
$z=-1$; tablica zer (`Ye` pusta, `Ge` ma zera 2.375, 4.418). **A6 (po korekcie, POZYTYWNE):** zera $Q(1{+}s,s)=\tfrac12$
to **dokładnie jedno na lukę $(-n{-}1,-n)$**, $n=1,2,\dots$, maszerujące do $s=-n$; to fixed-pointy mediany
$s=\lambda(s)$ (Remark `rem:medianzero`).

**B (ζ_*-onesided — `NOTE_zetastar_onesided_proof_2026-11-30.md`, `ch_zetastar_onesided_proof_2026-11-30.py`) `[twierdzenie](cap)`.**
$\sup_t\operatorname{Re}R(\tfrac12{+}it)\le-0.0037227<0$ — koryguje wcześniejszy phantom „$+0.055$ sup" (faza była
**nieosiągalna**); prawdziwe min to skręt Liouville'a $s|_{\text{all-}\pi}=-0.04394$, więc $\operatorname{Re}R<0$
jednostajnie (prawo jednorodne, gęstość $\rho=0$). Rygorystyczne $m>-c_0$ pozostaje [otwarte].

**C (p-adyka Choia — `NOTE_choi_padic_2026-11-30.md`, `ch_choi_padic*`)**. `[twierdzenie]`: redukcja „$p\le2000,k\le200$"
≡ „$p\le403,k\le200$" (każdy duży $p$ automatycznie Choi-regularny w oknie — próg $k\ge(p-3)/2$); modularna reversion
`ch_choi_padic_mod.py` 60/60 zgodna z dokładnym censusem; `[negatywne]` ściana $O(K^4)$ splotu Bella (pełny census $p\le403$
≈200h, nie rozmiar liczb). Trzy rodziny nieregularności (Kummer/Nemes-nieparzyste/Nemes-parzyste) + **Choi (13 lp,
wyłącznie-Choi $\{5,7,11,13,17,19\}$)** wzajemnie niezależne; „inverse-Stirling" kolapsuje do sektora parzystego Nemesa.

**D (Hadamard/czynnik zerowy — `NOTE_yo_hadamard_2026-11-30.md`, `ch_yo_hadamard_2026-11-30.py`) `[negatywne]`+`[twierdzenie]`.**
Pytanie „czy $\Yo$ ma produkt Hadamarda?" — **NIE**, i powód jest przypięty dokładnie. Czynnik zerowy
$\varphi(s)=2Q(1{+}s,s)-1$ (z $\Yo(1/s)=\gstar(s)\varphi(s)$) **nie jest całkowity**: ma logarytmiczny punkt
rozgałęzienia w $s=0$ przez czynnik $s^{1+s}=e^{(1+s)\log s}$ w $\gamma(1{+}s,s)=s^{1+s}A(s)$ ($A$ całkowite).
Dokładne rozwinięcie lokalne $\varphi(s)=1-2s-2s^2\log s+(3-2\gamma)s^2+O(s^3\log s)$, $\varphi''=-4\log s-4\gamma+o(1)$;
stałe Hadamarda **przetrwają**: $A=\log\varphi(0)=0$, $B=\varphi'(0)=-2$ (oba dokładne). Formalny produkt kanoniczny
$\Phi_0(s)=e^{-2s}\prod_n(1-s/s_n)e^{s/s_n}$ **zbiega, ale do innej funkcji całkowitej** — defekt to dokładnie $-2s^2\log s$
(zmierzony, nie błąd obcięcia: rezydual $\approx0.32/0.42/0.87$ przy $s=0.5/1/-0.3$ i nie maleje od $\sim20$ par). Zera
niezmienione = fixed-pointy mediany, jedno na lukę. **Wpisane do Art. 1** jako `thm:yozerolaw` + `rem:yohadamard`
(bezpośrednio po `rem:medianzero`, `part2_probabilistic.tex`), cross-ref `thm:closure`/`rem:medianzero`/`thm:medianunique`/
`thm:zstzerolaw`; kompilacja czysta (tectonic, zero undefined refs). Analogia do `thm:zstzerolaw`: ta sama sygnatura
„dokładnie jedno zero na lukę", ale u $\Yo$ przeszkodą dla formy Hadamarda jest **punkt rozgałęzienia, nie rząd/typ**.

**ProductLog analog z $\Yo$ (odpowiedź użytkownika) — zweryfikowane $O=-G_o^{-1}$ do $10^{-41}$** (`ch_yo_productlog_analog_2026-11-30.py`).
Odd sector ProductLog **jest** master-action inverse: $G_o^{-1}(z)=\sum_k\frac{C[2k+1]}{2(k+1)}(2z)^{k+1}
=-O(z)=-\frac{W_0(-e^{-1-z})+W_{-1}(-e^{-1-z})+2}{2}$. Stąd $\Ye$ i $\Yo$ to **dwie połówki jednej funkcji Lamberta-W**:
$\Ye\leftrightarrow E=(W_0-W_{-1})/2$ (anty-symetryzacja, rozdziela gałęzie), $\Yo\leftrightarrow O=(W_0+W_{-1}+2)/2=-G_o^{-1}$
(symetryzacja, część wspólna = tree/$\zst$). $G_o^{-1}$ to pierwotna mediany-defektu $H$ ($H''=-\tfrac16 g$),
$[z^m]G_o^{-1}=(-1)^m\zeta_*(\tfrac32-m)/(\sqrt{2\pi}m!)$. Spięte z existing `rem:branchparity` (Art. 2,
eqs. `eq:branchparityE`/`eq:branchparityO`).

**Pułapki (nie powtarzać).**
- A6 był najpierw zgłoszony jako „[negatywne]/artefakt" — **to był mój błąd**, z dwóch przyczyn: (i) założenie że szereg
  $\widehat{\Yo}$ jest zbieżny o promieniu $2\pi$ (fałsz — rozbieżny Gevrey-1, $b_k\sim k!$; promień $2\pi$ dotyczył
  $S_-$ w $G_o^{-1}$, nie $\widehat{\Yo}$); (ii) **bug we wzorze na $\Ye$** ($2\pi z^z e^{-z}/\Gamma(z)$ zamiast
  $\gstar(s)=\Gamma(1{+}s)e^s/(\sqrt{2\pi}s^{s+1/2})$), co fałszywie „pokazało" załamanie tożsamości w lewej płaszczyźnie.
  Poprawnie: $Y(1/s)=2\gstar(s)Q$, $\Ye(1/s)=\gstar(s)$ ⇒ $\Yo=\gstar(2Q-1)$ **dokładnie** wszędzie ($10^{-61}$), i
  $\Yo(1/s_n)=0$ w korzeniach $Q=\tfrac12$. **Tożsamość NIE załamuje się w Re s<−1.**
- $\gstar$ jest $+\tfrac12$ (a nie nic/przeciwny znak) w wykładniku $s^{s+1/2}$; $\gstar\to1$ gdy $s\to+\infty$.
- `mpf('0.5-0.1j')` raises (użyj `mpc`); `findroot` wymaga porządnego tol (bez niego zatrzymuje się przy $|g|\sim10^{-7}$).
- $\varphi(0)=1$ (nie 0): $\Gamma(1,0)/\Gamma(1)=1$, więc $A=0$; $\varphi'(0)=-2$ (nie 0).

*Sources: `numerics/ch_median_complex_2026-11-30.py`, `ch_zetastar_onesided_proof_2026-11-30.py`, `ch_choi_padic*.py`,
`ch_yo_hadamard_2026-11-30.py`, `ch_yo_productlog_analog_2026-11-30.py`; notes `NOTE_{median_complex,zetastar_onesided_proof,
choi_padic,yo_hadamard}_2026-11-30.md`.*

### Session Results 2026-11-30 (cont.): komplet odwrotności $1/Y_o$, $1/Y$ — atlas 10-torowy, jednoprefaktor $C_0$, rezydua biegunów

Domknięto atlas reprezentacji $1/Y_o,1/Y,1/Y_e$ (wszystkie zweryfikowane skryptami, dps 40–60, bez `nsimplify`/`identify`, bez roszczeń o RH). Notki w `notes/`, skrypty w `numerics/`. Glowne wyniki + decyzja o propagacji do `.md`/`papers/`.

**Atlas odwrotności (PROGRAM/NOTE_reciprocal_Yo_Y, 10 rodzin + 4 negatywy R1–R4).** Z $Y_e(1/s)=\Gamma^*(s)$, $Y(1/s)=2\Gamma^*(s)Q(1{+}s,s)$, $Y_o(1/s)=\Gamma^*(s)\varphi(s)$, $\varphi=2Q{-}1$: (i) rozklad dwuogonowy $Y_o\propto s^{1/2}(I-K)$ z $I=\int_0^\infty(1{+}u)^se^{-su}du$, $K=\int_0^1(1{-}u)^se^{su}du$ — zera $Y_o$ = bilans medianowy $I=K$; (ii) odwrotnosci jednocalkowe $1/Y_o=\sqrt{2\pi}/(s^{1/2}(I-K))$; (iii) dualizm Bose $\Gamma^*(s)\Gamma^*(-s)=1/(1-e^{-2\pi is})$ (realna os, globalnie z $\operatorname{sgn}\operatorname{Im}s$); (iv) CM/Bernstein (nie Stieltjes); (v) bieguny Mittag-Lefflera (stala rezyduum $-2/(3\sqrt{2\pi})$ **OBALONA**, dryf logarytmiczny do $\approx-0.30$); (vi) dwustronna asymptotyka $z^{1/2}$: $Y_o\sim\tfrac4{3\sqrt{2\pi}}z^{1/2}$ ($z\to0$) vs $\tfrac1{\sqrt{2\pi}}z^{1/2}$ ($z\to\infty$); (vii) unifikacja siodlo↔odwrotnosc $1/Y_o=\sqrt{\pi z/2}/\int e^{-G_o/z}$; (viii) odwrotnosc Cauchy/Bell $b_n=\tfrac1{n!}B_n(-j!\ell_j)$; (ix) split Kummera $U/M$ ($\Gamma^*=\sqrt{s/2\pi}(U+M/(1{+}s))$, $Y_o=\sqrt{s/2\pi}(U-M/(1{+}s))$); (x) CF Legendre'a (zbiezna; **nie** Stieltjes, Hankel $(+,-,-,+)$); (xi) Volterra/renewal $\rho_{\rm odd}\ast\nu_o=\delta$; (xii) Borel promien $=2\pi$, **nie**-D-skonczonosc; (xiii) Mellin (bieguny $0,\tfrac12$); (xiv) szereg Dirichleta $D_Y,D_{Yo}$ (rezydua $\sqrt{2\pi}\mathbb Q$); (xv) zerus $Y$ (brak izolowanych zer, $Q\to0$ tylko w granicy biegunow). Negatywy R1–R4: $b_n$ bez pojedynczego rezyduum; $1/Y$ jednogaleziowy ($\rho_{\rm even}+\rho_{\rm odd}=2W_{-1}/(1{+}W_{-1})$); $Y_e^a=\sum P_n(a)z^n$ z binom $(-1)^k$; $b_n/n!$ nie-D-skonczone ⟹ brak skonczonego jadra MB.

**Jednoprefaktor $C_0$ (NOTE_shift_reciprocal, `[twierdzenie]`).** Z $C_0(s)=e^s/(\sqrt{2\pi}s^{s+1/2})$: $Y_e=C_0\Gamma$, $Y=C_0\,2\Gamma_{up}$, $Y_o=C_0(\Gamma_{up}{-}\gamma_{lo})$, $Y_e{-}Y_o=C_0\,2\gamma_{lo}$ — cala rodzina to czworoscian nad jedna gamma niezupełna. Każda odwrotnosc = $1/\Gamma^*\times f(Q)$, $f\in\{1,\tfrac1{2Q},\tfrac1{2Q-1},\tfrac1{2P}\}$: czysty obiekt to $1/Y_e=1/\Gamma^*$, a „twardosc" $1/Y_o$ to tylko czynnik $1/(2Q{-}1)$. **Calka ze znakiem:** $Y_o(1/s)=\frac{e^s}{\sqrt{2\pi}s^{s+1/2}}\int_0^\infty t^se^{-t}\operatorname{sgn}(t-s)dt$. **Blizniaki jednogamma:** $Y_e-Y_o=2\Gamma^*P$ i $1/(Y_e\pm Y_o)=\sqrt{2\pi}s^{s+1/2}e^{-s}/(2\gamma)$ (dolna/gorna). **Negatyw `[negatywne]`:** stala $a$ NIE wraca do rodziny ($a+Y_o=C_0[(\Gamma_{up}{-}\gamma_{lo})+a\sqrt{2\pi}s^{s+1/2}e^{-s}]$ — swieża funkcja $a/C_0$); wlasciwy „shift" to funkcja parzysta $a=\pm Y_e$.

**Rezydua biegunow $Y_o$ (NOTE_yo_residues_poles, `[twierdzenie]`).** Lemat $\varphi(-n)=-1$ (bo $Q(1{-}n,-n)=0$) daje $\operatorname{Res}_{s=-n}Y_o(1/s)=-\frac{i}{2\pi\Gamma^*(n)}\to-\frac{i}{2\pi}$ ($n\ge1$), proste bieguny na $s=-1,-2,\dots$ (na cieciu; UHP). Domkniecie $Y_o(1/s)$: rozgalezenie logarytmiczne w $s=0$ + zera (para/luke) + bieguny — i nic wiecej.

**Propagacja (zrobiona w tej sesji).** `04_Yo_Function.md` §4.8.2 rozszerzony o $C_0$, calke ze znakiem, blizniaki jednogamma, split Kummera; nowe §4.8.3 (rezydua biegunow). `papers/article1_scaled_gamma/article1_scaled_gamma.tex`: nowa sekcja `sec:Yfamily` (thm:C0factor, thm:recipfactor, rem:signed, rem:shiftneg, rem:Kummer, thm:yopoles) — kompilacja czysta (tectonic, exit 0, zero undefined refs).

**Pulapki (nie powtarzać).** Wszystko z poprzedniej fali + nowe: `a/C_0\approx Q` przy $s=0.6$ jest jednopunktowa zbieżnością, nie faktoryzacja; czynnik gałęzi siedzi w $C_0^{-1}$ (odziedziczony po $1/\Gamma^*$), wiec „pojedyncza gamma" ≠ „bez punktu rozgalezienia"; w $1/(Y_e{-}Y_o)$ mianownik to **dolna** $\gamma(1{+}s,s)$, w $1/Y$ **gorna** $\Gamma(1{+}s,s)$.

*Sources: `numerics/ch_recip_program_core_2026-11-30.py`, `ch_recip_cfrac_2026-11-30.py`, `ch_recip_cauchy_cm_2026-11-30.py`, `ch_recip_volterra_ode_2026-11-30.py`, `ch_recip_mellin_zeta_2026-11-30.py`, `ch_yo_shift_reciprocal_2026-11-30.py`, `ch_yo_residues_2026-11-30.py`; notes `NOTE_reciprocal_Yo_Y_2026-11-30.md`, `PROGRAM_reciprocal_Yo_Y_2026-11-30.md`, `NOTE_shift_reciprocal_2026-11-30.md`, `NOTE_yo_residues_poles_2026-11-30.md`, `NOTE_recip_rez_{reciprocal,fullY,powers,barnes}_2026-11-30.md`.*

### Session Results 2026-11-30 (cont., 2): «|C(s)|≥c» does NOT close the E↔ζ zero bijection — Rouché is the right tool, and the wall is min-modulus of ζ

Investigated open item (i) of `NOTE_E_complexzeros_2026-11-26` (does a uniform $|C(s)|\ge c>0$ in
$0<\operatorname{Re}s<2$ turn the "zeros of $E$ ↔ Riemann zeros" bijection into a theorem). Note:
`notes/NOTE_C_rouche_2026-11-30.md`; scripts `numerics/ch13_C_nonvanishing_2026-11-30.py` (map/structure),
`numerics/ch13_C_rouche_2026-11-30.py` (correct framing). mpmath dps 22–40, no `nsimplify`/`identify`, no RH.

**Answer: NO — the condition is inverted.** From $\sqrt{2\pi}E(s)=\zeta(\tfrac32-s)+C(s)$ with
$C=R(\tfrac32-s)-I(s)$ ($R(w)=\sum n^{-w}(1/\Gamma^*(n)-1)$, $I=\int x^{s-3/2}/\Gamma^*(x)dx$). If $C\equiv0$ then
$E=\zeta(\tfrac32-s)$ and the bijection is *perfect*, so non-vanishing of $C$ is neither necessary nor sufficient.
The bijection is governed by **Rouché** $|C|<|\zeta(\tfrac32-s)|$ on contours, i.e. $C$ must be SMALL relative to ζ
(the opposite inequality). For *all* zeros this needs a uniform lower bound on $|\zeta'(\rho_n)|$ + simplicity —
classical Gonek-type hypotheses on ζ, a pure transfer, not new content. **Corrections to the earlier note:**
$C$ is MEROMORPHIC in the strip (simple poles at $s=0$ and $s=\tfrac12$, from $E$'s $s=0$ pole and $\zeta(1)$), not
"smooth"; and "$|C|\approx0.04$–$0.054$" is a local (zero-neighbourhood) artefact — on the real axis
$C(1)=0.6248$, $C(0.95)=0.7574$, min $|C|=0.077$ (at $\sigma\to2$).

**Clean positive (the only new substance).** On $\operatorname{Re}s=1$, $\zeta(\tfrac32-s)=\zeta(\tfrac12-it)$ (critical
line), so $C(1+it)=R(\tfrac12-it)-I(1+it)$ with $I(1+it)=O(e^{-\pi t})$; asymptotically
$R(\tfrac12-it)=-\tfrac1{12}\zeta(\tfrac32-it)+\tfrac1{288}\zeta(\tfrac52-it)+\tfrac{139}{51840}\zeta(\tfrac72-it)+\cdots$
(inverse-Stirling, verified $7\cdot10^{-4}$). Euler gives $|\zeta(\tfrac32-it)|\ge\zeta(3)/\zeta(\tfrac32)=0.4601$, but the
correction terms can cancel (measured $|C(1+it)|\in[0.0409,0.1035]$ at $t=5..1000$) — no clean triangle bound.
**The real wall**: $R(\tfrac12-it)=-\sum_n d_n n^{-1/2}e^{it\log n}$ (spectrum $\{\log n\}$, rank-$\aleph_0$ Dirichlet) is a
min-modulus statement for a zeta-adjacent Dirichlet series at $\sigma=\tfrac12$ — the Dirichlet case of the same
Kronecker wall as $c_B$, and open (unlike the solved rank-1 $\{1/n\}$ OP-7.2 case).

**Traps (do not repeat).**
- `E_series` WITHOUT the Stirling/Hurwitz tail and the `Tint = .../(j+1/2-s)` term returns garbage for large $|t|$
  ($C(1+100i)$ came out $2.49$ instead of $0.103$); use `mp.hurwitz(..., N+1)` AND `Tint`.
- Literal $R(\tfrac12-it)$ summed to 3000 terms has error $\sim n^{-1/2}$; use the Hurwitz tail $d_j\zeta(w+1+j,N+1)$.
- On $\sigma=1$ the relevant object is $\zeta(\tfrac12-it)$ (critical line), NOT $\zeta(\tfrac32-it)$ — the substitution
  $3/2-s=1/2-it$; $C(1+it)\neq-\tfrac1{12}\zeta(\tfrac32-it)$ (that is only the leading term of $R$).

*Sources: `numerics/ch13_C_nonvanishing_2026-11-30.py`, `ch13_C_rouche_2026-11-30.py`.*

### Session Results 2026-11-30 (cont., 3): five-way negative synthesis — the critical line is not reachable by our functions

Five parallel threads on the single question "do the functions $Y_o,Y_e,\zeta_*,E$ carry a *new* lever on the zeta
zeros, or only relocated copies/poles". Answer: **only relocated copies / multiplier poles**; every
"straighten/multiply/parameterize" attempt transfers the difficulty, none reduces it. Gathered, one clean commit,
into a **delimitation block** in `Parts/Part4_Delimitations.md` (§1.15, §1.16, §2.23) + two note-only entries; no
new theorems in the main `.tex`. All mpmath deterministic (dps 40–70) + exact `Fraction`, no `nsimplify`/`identify`,
PSLQ only with dps-stability; no RH claims anywhere.

**A — Mellin criterion for $\operatorname{Re}\rho=\tfrac12$ — `[negatywne]`.** `NOTE_tautology_critline_2026-11-30.md`,
`ch_tautology_critline_2026-11-30.py`. Setting a Mellin-transform criterion for the zeros on the line collapses to
$\zeta=\zeta$ (a tautology); the only $\zeta$-free Mellin item $MI$ does **not** vanish on the zeros. No criterion
of "our functions vanish on the line" survives that is not a re-statement of the functional equation.

**B — Apollonius/Bohr infimum $\sigma\to\tfrac12^+$ — `[twierdzenie+numeryka]` (the flip is rigorous).**
`NOTE_apollonius_critical_2026-11-30.md`, `ch_apollonius_critical_2026-11-30.py`. $\inf\operatorname{Re}\zeta(\sigma+it)$ is
a rigorous positive torus infimum for $\sigma>1$, and it **breaks** at the single threshold
$\sigma_t=1.192347337186193$ where $A(\sigma)=\sum_p\arcsin(p^{-\sigma})$ crosses $\tfrac\pi2$: below it the naive interior
Apollonius (I.8) has **no root**, the true infimum flips **negative** ($-0.651,-1.165,-1.106,-0.471,-0.010$ at
$\sigma=1.1..1.002$) and **oscillates with no limit** ($A\sim-\log(\sigma-1)$). The window scan misses all of it (stays
$+0.27..0.35$) because the negative torus point needs $t$ astronomically large (first negative $\operatorname{Re}\zeta(1+it)$
near $t\approx682112$). On the line there is no Euler product: $\operatorname{Re}\zeta(\tfrac12+it)$ hits $-1.460$ at $t=0$ and
$-1.050$ in the bulk ($t\approx170.4$). The $\sigma=\tfrac54$ floor $0.20586$ has **zero** bearing on RH. Minima of
$\operatorname{Re}\zeta(\sigma+it)$ stay $O(1)$ off the zeros at every $\sigma$ (offsets $\le0.26$).

**P3 — structure of $\delta_n=\rho^*_n-\rho_n$ — `[numeryka]`.** `NOTE_zetastar_shift_structure_2026-11-30.md`,
`ch_zetastar_shift_structure_2026-11-30.py`. For $\zeta_*=\zeta+R$ with zeros $\rho^*_n=\rho_n+\delta_n$,
$\delta_n=-R(\rho_n)/\zeta'(\rho_n)$ is governed by $1/\zeta'(\rho_n)$ (Var 0.117, no power-law); the "$\gamma^{-1/4}$ decay"
of earlier rounds is a short-sample artefact. The one-sided $\delta_n>0$ (649/649) is **empirical, not a theorem**;
its proof is the same rank-$\aleph_0$ Kronecker min-modulus wall.

**P4 — ratio family $Y_o-cY_e$ — `[negatywne]`+`[twierdzenie]` (closed forms).** `NOTE_yo_ratio_family_2026-11-30.md`,
`ch_yo_ratio_family_2026-11-30.py`. $(Y_o-cY_e)(1/s)=C_0\Gamma(1{+}s)[\varphi(s)-c]$, i.e. the family is **literally**
$\varphi\mapsto\varphi-c$ (a level-set relabelling of one monotone ratio $r=Q/P$, not a cleaner object). **Positive:**
$r:(0,\infty)\to(1,\infty)$ strictly decreasing; at $s=n$ exact closed forms
$q_n=\tfrac{e^{-n}e_n(n)}{1-e^{-n}e_n(n)}$, $c_n=2e^{-n}e_n(n)-1$ ($e_n(n)=\sum_{k\le n}n^k/k!$; real zero at $s=n$ for
$c=c_n$). **Negative:** no $c\in\mathbb C$ (incl. $c=\pm1$) removes the $-2s^2\log s$ defect — the branch point is carried
by $C_0\Gamma$, untouched by the shift.

**P6 — weight-exponent family $S_\alpha=\sum n^{-\alpha}e^{-z/n}$ — `[twierdzenie]` (the one positive).**
`NOTE_weight_exponent_zeros_2026-11-30.md`, `ch_weight_exponent_zeros_2026-11-30.py` (+probes). Full
$S_\alpha$ entire ($\alpha>1$), sharp zero-free slab $x_{\rm crit}(\alpha)$ (root of $e^{-x}=G_\alpha(x)$), and the nearest
pair does **not** sit on either axis for any fixed weight (codimension-1: two equations, one phase). Only freeing
$\alpha$ crosses the imaginary axis, at exactly one $\alpha^\star=1.5783146146097$ ($z^\star=i\cdot4.0555009166547$,
$|S|=2.2\times10^{-51}\to0$ as two equations in two variables); the real axis is **never** crossed
($\operatorname{Im}z_1$ monotone $\pi\to2\pi$).

**Net (the whole round).** The zeta zeros enter our functions *correctly* but only as (1) shifted copies
($E$: $s\mapsto\tfrac32-s$; $\zeta_*=\zeta+R$), (2) poles of the multiplier $1/\zeta(2s)$, (3) the FE tautology
"$\xi(2s)$-zeros on $\operatorname{Re}s=\tfrac14$". No constant/ratio/weight/Mellin attempt straightens them into a new
statement; all four negatives converge to the same two walls (rank-1 $\{1/n\}$ solenoid — *solved*, OP-7.2; and
rank-$\aleph_0$ Dirichlet $\{\log n\}$ — *open*, the $c_B$/Gonek min-modulus). This is a **sanity check of the hand's
limit**, valuable precisely because it is negative.

**Manuscript merge (this session).** `Parts/Part4_Delimitations.md` only: new §1.15 (Apollonius threshold), §1.16
(weight family $\alpha^\star$), §2.23 (ratio family closed forms + negative); §7 source index extended. No changes to
the main `.tex` or chapter `.md`. **Hadamard question answered (verbal, already in `NOTE_yo_hadamard_2026-11-30.md`):**
$Y_o$ has no classical Hadamard product *not* because the zeros are unknown (they are the median fixed points, one
conjugate pair per gap, with explicit asymptotics), but because $Y_o$ is **not entire** — the logarithmic branch
point ($s^{1+s}$) at the origin. The zero set is *known*; the canonical product $\Phi_0$ carrying exactly those zeros
is entire of order 1 but $\ne Y_o$, differing by the explicit defect $-2s^2\log s$.

**Traps (do not repeat, this round).**
- The Bohr/Apollonius reduction (E.1) is valid **only for $\sigma>1$**; below $\sigma_t$ the naive interior (I.8) has no
  root, and the true infimum sits on the negative-argument side $S=\min(A,\pi)$. Window min $\ne$ infimum.
- $A(\sigma)$ needs the prime-zeta tail $P(\sigma)=\sum_k\mu(k)/k\,\ln\zeta(k\sigma)$, not a finite sieve; and
  `mp.findroot` fails on the $\lambda$-equation at dps 45 (float64 head caps at $10^{-13}$) — use monotone bisection.
- The real-positive-zero branch of $Y_o-cY_e$ is $c\in(0,1)$ ($q>1$), **not** $c<0$ ($r=Q/P$ maps onto $(1,\infty)$).
- The Hurwitz tail $\sum_j(-z)^j\zeta(\alpha+j,N{+}1)/j!$ is mandatory for $S_\alpha$; the naive
  $\zeta(\alpha+j)$-partial-sum catastrophic-cancels past $j\approx12$.
- $x_{\rm crit}=0$ at $\alpha_0=1.7286$, $\operatorname{Re}z_1=0$ at $\alpha^\star=1.5783$ — three distinct thresholds, do not
  conflate.

*Sources: `numerics/ch_tautology_critline_2026-11-30.py`, `ch_apollonius_critical_2026-11-30.py`,
`ch_zetastar_shift_structure_2026-11-30.py`, `ch_yo_ratio_family_2026-11-30.py`, `ch_weight_exponent_zeros_2026-11-30.py`
(+ `_probe1/_probe2`); notes `NOTE_{tautology_critline,apollonius_critical,zetastar_shift_structure,yo_ratio_family,
weight_exponent_zeros}_2026-11-30.md`.*

### Session Results 2026-12-01: R1–R7 — the Binet-bridge injection of $\Gamma^*$ into $Y_o$ (mechanism verified + four seams located), and the rank-$\aleph_0$ wall dissolved

Seven research tasks closed the mechanism of §4.7.1 (injection of $\Gamma^*$ into the $Y_o$ formula through
$\mathcal J_\pm$, eq. 489). Notes `notes/NOTE_R{1..7}_*_2026-12-01.md` + scripts `numerics/ch_R{1..7}_*_2026-12-01.py`
(+ `ch_Jplus_minus_2026-12-01.wl`, `ch_zeta_digamma_Rform_2026-12-01.wl`); all deterministic mpmath dps 40–50 + exact
`Fraction`, no `nsimplify`/`identify`, no RH claims.

**R1 (unifying diagram) — `[twierdzenie]` core + 4 non-commuting seams.** `NOTE_R1_diagram_2026-12-01.md`.
Real-axis algebraic–Laplace core is a **genuine commuting theorem**: one master $q(p)=p\coth p-1$ generates
$\mathcal G=q+\int_0^p q/u\,du$, and the two inverses are the branch (anti)symmetrizations of the Legendre phase
$\varphi=t-1-\log t$: $\mathcal G^{-1}=(W_0-W_{-1})/2$, $G_o^{-1}=-(W_0+W_{-1}+2)/2=q\circ\mathcal G^{-1}$ (dps-42 proof,
arrow A9); $2(\mathcal G^{-1})'=\rho_{\rm even}$, $2(G_o^{-1})'=\rho_{\rm odd}$. The Imaginary-axis/Wick/dispersion wing is a
**consolidation with four sharp seams**: (#1) Wick $\Gamma^*\mapsto1/\Gamma^*$, the reciprocal–reflection mismatch is the
Bose factor $1/\Gamma^*(it)=\Gamma^*(-it)(1-e^{-2\pi t})$; (#2) the Binet integral reaches $s=it$ only as Abel limit
($q(u/2)/u^2\sim1/(2u)\notin L^1$); (#3) $\mathcal J_+(w)\sim\frac{1-i}8w^{-3/2}$ at $w\to0^+$ so $\mathcal L_w[\mathcal J_+]$
diverges — strip $K_{\rm reg}=\frac12-\frac1{2\pi t}$ and restore $\frac23\sqrt{2z/\pi}$; (#4) the even↔odd passage is a
pointwise $W_0$-branch sign flip, not an integral functor. Endpoints $Y_o^{\rm BL}=Y_o^{\rm disp}$ to $1.4\times10^{-39}$.

**R2 (Hilbert/Bernoulli) — `[negatywne]` direct formula + `[twierdzenie]` moment identity.** `NOTE_R2_hilbert_bernoulli`.
$\theta=\mathcal H[m]$ (KK, zero constant) gives NO direct Bernoulli/$\zeta(2n)$ formula for $C[2k+1]$/$E(m)$: large-$t$
Stirling expansion is purely even-$\zeta$ ($\theta\sim-\sum_n\frac{|B_{2n}|}{2n(2n-1)}t^{-(2n-1)}$), and the finite Stirling
substitute gives a transcendental $\pi^{-1/2}\mathbb Q[\pi^{-1}]$ value ($E_{\rm Stirling}(2)=-0.06499\ne E(2)=-8/135$), the
rational $E(m)$ restored only by the $O(1)$ non-perturbative small-$t$ remainder. Positive `[twierdzenie]` (Thm R2.1): the
$m$-th phase-dispersion moment **is** the Abel–Plana boundary integral for $E(m)$ (pointwise, Cor R2.2) — $E(m)$ is the
global $e^{m+i\mathcal H m}$ moment, trading Lagrange reversion for a nonlinear Hilbert exponential.

**R3 (Riccati/PF₃ vs Conjecture C) — complete two-sided separation `[negatywne]` + mechanism `[twierdzenie]`.**
`NOTE_R3_riccati_signreg`. PF₃ is neither sufficient nor necessary for Lemmas A/B / Conjecture C: `FussCatalan(p=4,10)`
(CM+PF₂+PF₃, $\beta=\tfrac12$) break Lemma A (`#crit=2`); `Riccati(alpha=3)` (PF₂+PF₃) breaks Lemma B; `GenLambert(p=4)`
(not even PF₂) satisfies both. Mechanism: Conjecture C is controlled by the **global Borel singularity geometry**, not local
sign-regularity — the universal zero density $N_{\rm nt}(\alpha;T)\sim(\alpha-\tfrac12)T$ (spacing $\Delta_\alpha\to\frac2{2\alpha-1}$)
from the $\pm2\pi i$ branch points + pole density $(\alpha-1)$; $\zeta_*$ is the $\alpha=2$ case ($\Delta\to\tfrac23$).
`FussCatalan(p)` breaks at the crossover gap where its real-axis Borel pole $u=-(p-1)$ (period-2) hands over to $\pm2\pi i$
(period-4). Conjecture C for $\zeta_*$ stays `[otwarte]`, pinned to "only leading singularity is the pair $\pm2\pi i$".

**R4 (rank-$\aleph_0$ dissolved; Lehmer pair refutes individual Rouché) — `[twierdzenie]` + `[negatywne]`.**
`NOTE_R4_bose_rouche`. **The rank-$\aleph_0$ min-modulus wall on $R(\tfrac12-it)$ is completely dissolved** by a one-step
Bose–Stirling split: $R(w)=-\tfrac1{12}\zeta(w+1)+E_1(w)$ with positive remainder $E_1(\tfrac12)=0.0069669381$ (Bose-moment
bracket $\frac1{12n}-\frac1{360n^3}<\log\Gamma^*(n)<\frac1{12n}$), hence unconditionally
$0.0313780143\le|R(\tfrac12-it)|\le-R(\tfrac12)=0.210731$ and $\operatorname{Re}R(\tfrac12+it)\le-0.031378<0$ — **8.4× sharper than
the 824k-iteration B&B bound $-0.0037227$, with zero branch-and-bound**. But $[\neg]$: at the classical **Lehmer pair**
$(\gamma_{6709},\gamma_{6710})=(7005.06287,7005.10056)$ the inter-zero peak $|\zeta(\tfrac12+it)|=0.003967<0.031378$, so
**individual-zero Rouché provably fails** (ratio 0.054), while **cluster Rouché** succeeds (2.811 on $r=0.20$). The two
$\zeta_*=\zeta+R$ zeros inside the cluster are $w_1^*=0.588765+7005.048942i$ (RIGHT) and $w_2^*=0.434124+7005.101391i$
(**LEFT**, $\operatorname{Re}<\tfrac12$), **refuting** the one-sided $\zeta_*$-shift law of `NOTE_zetastar_onesided_proof` — the
quadratic Lehmer geometry splits two perturbed zeros in opposite directions. Corrects `NOTE_C_rouche`: $C$ is meromorphic
(poles $s=0,\tfrac12$), not "smooth"; the "$O(0.04)$ tail" is actually $0.006967$.

**R5 (exact Binet-bridge border closure) — `[twierdzenie]`.** `NOTE_R5_Jpm_border`. Individual border integrals $B_\pm(s)$
diverge as $t^{-1/2}$; the $Y_o$-combination does NOT cancel it ($\mathcal B_{\rm Yo}^{(1)}$ diverges). Exact closed form of the
border terms via a keyhole Stieltjes identity $\int_0^\infty\frac{dv}{(v+z)\Gamma^*(v)\sqrt{2\pi v}}=\sqrt{\frac\pi{2z}}Y(1/z)-\frac1z$,
giving the Stirling-deficit constant $C_1=\int_0^\infty v^{-1/2}(1/\Gamma^*(v)-1)dv=-\sqrt{2\pi}/3$. **Canonical $z$-space IBP
regularization (unsplit $K(t)$) closes defect-free onto the lower-incomplete-gamma twin**:
$$\mathcal L_{\rm Yo}^{\rm IBP}(s)=\frac12(Y_o-Y_e)=-\Gamma^*(1/s)P(1+1/s,1/s),$$
so $Y_o=Y_e+2\mathcal L_{\rm Yo}^{\rm IBP}$ is an exact convergent split-free integral for $Y_o-Y_e$. The raw Hadamard finite part
carries the extra $-\frac13\sqrt{2s/\pi}$; the border term injects $-\frac12 Y(s)$, not $+\frac23\sqrt{2s/\pi}$.

**R6 (higher & $r$-fold injection) — `[twierdzenie]` moments + `[negatywne]` breaks.** `NOTE_R6_higher_injection`.
$J_+^{(k)}(z)=(-1)^k\int_0^\infty K(t)t^{k-1}e^{-zt}/(\Gamma^*(it)\sqrt{2\pi it})dt$ (Borel); the Bose moment
$\boxed{2\operatorname{Im}((-i)^{k-1}M_+^{(k)})=E(k)=(-1)^k(k-1)!2^kC[2k-1]}$ (`0.0` at dps 40, $k=2..7$) — the $J_\pm$ mechanism
generates the tree moments directly. `[neg]`: no link to the off-diagonal Bose constants $\Xi_k$ (PSLQ `None`); the Laplace
peel gives the $(k-2)$-th asymptotic tail (not $\partial_s^{k-2}Y_o$); the $r\ge2$ injection has the $\zeta_*^{(r)}$ hierarchy on
both axes but the $r=1$ rationality collapse $\zeta_*^{(r)}/B^{(r)}=\tfrac12$ **fails for $r\ge2$** ($r=2$ hits the simple poles
of $\zeta_*^{(2)}$; $r=3$ has non-rational, non-constant ratio).

**R7 (Hankel contour + conjugate-log summation) — `[twierdzenie]` + `[negatywne]`.** `NOTE_R7_hankel_sumlogs`.
The $G_e$-shift integral IS the steepest-descent deformation of Hankel's contour for $1/\Gamma(1+w)$: $\phi(v)=v-1-\log v$,
$\phi(v(x))=-G_e(x)$ identically. The Binet argument is $Z_-=z-i\phi(v)$ (**minus** sign); tight horizontal contours
$\delta<e^{-1}$ literally cross the cut. `[neg]`: the contour cannot be closed (log cut inside, infinitely many log branch
points outside). Conjugate-log sum at $z=0^+$ is **exactly** the tree total $S_{\log}(0^+)=\sum a_n=T(e^{-1})=1$, and
$\int_0^1\operatorname{Li}_s(e^{-G_e})dx=M_{s-1}=\zeta_*(s+\tfrac12)/\sqrt{2\pi}$; the multiplied conjugate Borel kernel collapses
to elementary logs. `[neg]`: summing/multiplying conjugate kernels at one $z$ yields only known tree moments / elementary logs,
never the $Y_o$ Laplace pairing (which needs $\mathcal J_\pm$ at opposite imaginary points $\pm1/(is)$).

**Traps (do not repeat, this wave).**
- **`NSum`/EulerMaclaurin on $R(s)=\sum n^{-s}(1/\Gamma^*(n)-1)$ explodes $\sim10^{29}$** near $\operatorname{Re}s=\tfrac12$; use mpmath
  head + Hurwitz tail $\sum_j d_j\zeta(w+1+j,N{+}1)$ with inverse-Stirling $d_j=(1,-\tfrac1{12},\tfrac1{288},\tfrac{139}{51840},-\tfrac{571}{2488320},\dots)$.
  The corresponding digamma/$\zeta$-through-$R$ check $\zeta(\tfrac32+it)=-12R(\tfrac12+it)+12E_1$, $|E_1|\le0.00697$, DLMF 25.5.15 agrees to $10^{-15}$ for $t\le5$.
- **`mp.gamma(1+it)` overflows for $t\gg100$** — use `loggamma` ($|w|\le80$) + 30-term Stirling ($|w|>80$); never $\Gamma^*$ via the bare product.
- **Catastrophic cancellation** in $\operatorname{FP}\mathcal B_{\rm Yo}^{(1)}$ under $t=1/y^2$ (two $O(t^{-1/2})$ terms cancel to $O(t^{-3/2})$): factor out
  $\delta_\pm=\operatorname{expm1}(-\log\Gamma^*(\pm it))$ and $\frac{\pm i}{st\mp i}$ (error $10^{-3}\to2.3\times10^{-41}$).
- **Factor bridge on $s=it$:** never integrate $\int_0^1e^{-itG_e(x)}dx$ on the real segment (oscillatory $\sim3\%$ error); deform $x(v)=v-i\epsilon v(1-v)$ ($\epsilon=0.25$), lower half-plane, gives $10^{-41}$.
- **One-point coincidence:** at $s=1$, $\operatorname{FP}\mathcal B_{\rm Yo}^{(1)}(1)=-\frac23\sqrt{2/\pi}$ only because $Y(1)=2\sqrt{2/\pi}$; do not read a pure-$\sqrt s$ border term from the $s=1$ test alone.
- **$\mathcal L_w[\mathcal J_\pm]$ does not exist literally** ($\mathcal J_\pm\sim w^{-3/2}$); only the Bose-stripped part admits a literal Laplace transform.
- **DLMF $Q$ vs $P$:** keep upper $Q(1+s,s)=\Gamma(1+s,s)/\Gamma(1+s)$ ($Y_o=\Gamma^*(2Q-1)$) vs lower $P$ explicit; `NOTE_qgenerates` had $Q=\gamma/\Gamma=P$ with $1-2Q$ (sign flip).
- **`mp.mpf(mpc)` raises; `mpf` does not format with `:.12f`** — take `mp.re/mp.im` first, format with `mp.nstr`.
- **wolframscript `NotebookDirectory[]` returns `$Failed`** in `-file` mode; hard-code paths, never rely on the notebook directory.
- **Lehmer-pair arithmetic:** peaks of $|\zeta(\tfrac12+it)|$ inside a close pair drop below the proven floor $0.031378$; individual Rouché ratio $<1$ is a *feature* (quadratic near-degeneracy), not a bug — only cluster Rouché holds globally.

*Sources: `notes/NOTE_R{1..7}_*_2026-12-01.md`; `numerics/ch_R{1..7}_*_2026-12-01.py`, `ch_Jplus_minus_2026-12-01.wl`,
`ch_zeta_digamma_Rform_2026-12-01.wl`, `ch_qclosure_Yo_sumlogs_2026-12-01.wl`.*

**Merge to the papers (this session).** (R4) `article2_scaled_zeta.tex`: new `rem:lehmer` (Lehmer pair refutes
*individual* Rouché, ratio $0.003967/0.031378=0.126$; *cluster* Rouché holds, $2.811$ on $r=0.20$) right after
`thm:rouche`, and the one-sided-drift refutation appended to the $δ_n$ shift item — $w_1^*=0.588765+7005.048942i$
(RIGHT), $w_2^*=0.434124+7005.101391i$ (LEFT) refute the 649/649 rightward law. (R5) `article1_scaled_gamma.tex`:
new `rem:bordern` in `sec:Yfamily` (after `thm:yopoles`) — Binet-bridge border route independently confirms
`thm:C0factor`, $Y_o=Y_e+2\mathcal L^{\rm IBP}_{\rm Yo}$, $C_1:=\int_0^\infty v^{-1/2}(1/\gstar(v)-1)dv=-\sqrt{2\pi}/3$,
eq. `eq:C1border`. (R2+R6) new `rem:Eibp` after `thm:Es-rational`: the Abel–Plana phase-dispersion moment
`eq:Eibp` and the Bose-moment identity `eq:Ebose` ($2\operatorname{Im}[(-i)^{k-1}M_+^{(k)}]=E(k)$) — two independent
imaginary-axis realizations of $E(m)$. (R3) `Parts/Part4_Delimitations.md` §2.24: PF₃/Riccati neither necessary nor
sufficient for Conjecture C (FussCatalan breaks Lemma A, Riccati(3) breaks Lemma B, GenLambert(4) satisfies both);
controlling datum is the global Borel singularity geometry ($\pm2\pi i$ + pole density $(\alpha-1)$), $\zeta_*=\alpha=2$.
Also fixed a pre-existing TeX bug in `article2_scaled_zeta.tex` line 503 (`\rho^\*_n` → `\rho^*_n`). Both papers
compile clean (tectonic, overfull-hbox only), no undefined refs.

### Session Results 2026-12-02: waves D1–D5 (Bose/leading-Borel/C_j/cluster-Rouché/conjugate-log) + P2/P3/P5/P6

Six parallel subagents closed the "represent ζ through the author's functions" residuals left over from the R1–R7
wave (2026-12-01) plus four follow-ups. Notes `notes/NOTE_*_2026-12-02.md`, scripts `numerics/ch_*_2026-12-02.py`.
All deterministic mpmath (dps 40–50) + exact `Fraction`/sympy; no `nsimplify`/`identify`; PSLQ only with the
dps-stability test; no RH claims anywhere.

**D1 (real part of the Bose moments $R(k)$) — `[twierdzenie+numeryka]` + `[negatywne]`.** R6 had closed the odd
sector $2\operatorname{Im}[(-i)^{k-1}M_+^{(k)}]=E(k)=(-1)^k(k-1)!2^kC[2k-1]\in\mathbb Q$; the complementary real part
$R(k):=2\operatorname{Re}[(-i)^{k-1}M_+^{(k)}]$ is **non-zero** for every $k$ (and matches nothing in the even
sector: $C[2k],d_k,\zeta(2m),J_m$, PSLQ `None`). The two components are the projections of **one** phase-shifted
Gevrey-1 tower, $2(-i)^{k-1}M_+^{(k)}=R(k)+iE(k)\sim 2e^{i(k\pi/2+\pi/4)}(2\pi)^{-k}\Gamma(k-\tfrac12)[1+O(1/k)]$:
the $\sin$-projection is the rational $E(k)$, the $\cos$-projection the transcendental $R(k)$. The rational-vs-
transcendental selection is a *projection* along the period-4 phase fixed by the $\sqrt{2\pi it}$ window, not a
vanishing. `NOTE_Bose_real_2026-12-02.md`.

**D2 (leading Borel singularity = the $m{=}1$ pair $\pm2\pi i$) — CLOSED both halves `[twierdzenie+numeryka]`.** The
tree Dirichlet series $S(a)=\sum a_n n^{-a}$ ($a_n=n^{n-1}e^{-n}/n!=1/(\sqrt{2\pi}n^{3/2}\Gamma^*(n))$) has Borel
log-layer $B_{\log}=\tfrac1{2u}\coth\tfrac u2-\tfrac1{u^2}$ with poles at $\pm2\pi im$, each simple with residue
$1/(2\pi im)$; only $m=1$ is **leading**. The dominant waveform $F(x)=x\cos\tfrac{3\pi x}2-\tfrac\pi6\sin\tfrac{3\pi x}2$
has 2 zeros/odd gap, 1/even gap (density $\tfrac32$), and in each odd gap $n$ the two zeros obey the **subleading
spacing law** $\Delta_{\rm short}(n)=\tfrac23+\tfrac{2}{27\,n(n-\tfrac23)}+O(n^{-4})$ (coefficient $\tfrac2{27}$
nailed by Richardson to $1.1\times10^{-7}$ against the true $\zeta_*$ zeros). The $m\ge2$ lattice members are
subdominant ($|T_k/T_1|\lesssim2^{-x}$). This is the *strengthened* corroboration Conjecture C was pinned to ("only
leading singularity is $\pm2\pi i$"). `NOTE_Borel_leading_2026-12-02.md`.

**D3 (Stirling-deficit tower $C_j$) — fourth incarnation of the same $E(m)$ ladder `[twierdzenie]`.** With
$C_j:=\int_0^\infty v^{j-3/2}(1/\Gamma^*(v)-1)dv$ (only $j{=}1$ converges literally; $j\ge2$ via the keyhole
Stieltjes finite part of R5 Thm 1), the tower collapses to the spectral ladder:
$C_1=\sqrt{2\pi}E(1)=-\tfrac{\sqrt{2\pi}}3$, $C_j=-\tfrac{\sqrt{2\pi}}2 E(j)$ ($j\ge2$) — so every
$C_j\in\sqrt{2\pi}\,\mathbb Q$, **no** new rational ladder, no crossover $j^*$. Integer powers  probe the *even*
(Stirling/Bernoulli) sector of $1/\Gamma^*$ yet their finite parts reduce to the *odd* (tree/$\zeta_*$) $E(m)$ via
the built-in $Y_e$-subtraction of the keyhole identity. `NOTE_Cj_tower_2026-12-02.md`.

**D4 (cluster-Rouché radius vs height) — no degradation `[numeryka]`, asymptotics open = Gonek.** On the
$\zeta\to\zeta_*=\zeta+R$ transfer the minimal cluster radius $r_{\min}(T)$ (enclosing both members of a close pair
with $\min_{\partial D}|\zeta|>\max_{\partial D}|R|$) stays **bounded in units of local spacing**: the dimensionless
$\rho(T)=r_{\min}\tfrac{\log(T/2\pi)}{2\pi}\approx0.11\text{–}0.14$ with **no** secular growth, at every probed
height (incl. the Lehmer pair). The margin does **not** degrade as zeros densify; the remaining asymptotics of
$r_{\min}$ reduces to the Gonek-type $|1/\zeta'(\rho)|$ hypothesis (the *only* open input). `NOTE_cluster_radius_2026-12-02.md`.

**D5 (conjugate-log at general $z$) — clean **negative** `[twierdzenie]`.** $\pm1/(is)$ in the §4.7.1 chain
($Y_o$-kernel$_\pm=\mathcal L_z[J_\mp](\tfrac{\pm1}{is})\sqrt{\pm s}$) is a **Laplace-transform parameter**, not an
argument of $J_\pm$; the conjugate-log framework yields the *transformand* $J_\pm$, one global Laplace step short of
$Y_o$. At the pure-imaginary points $J_+(-i/s)$ **diverges** (double pole). Stronger than R7's "opposite point" remark.
`NOTE_conjugatelog_general_2026-12-02.md`.

**P2 (erratum: $f{\notin}\mathcal{LP}$) — real error, now propagated `[twierdzenie]`.** The entire reduction
$f=(1-s)\zeta_*/\Gamma$ inherits the **complex** zeros $\rho_n^*=\rho_n+\delta_n$ of $\zeta_*$
($\operatorname{Re}\rho^*\in(0.527,0.555)$, the $R$-perturbations of the Riemann zeros), so it is **not** Laguerre–Pólya;
the correct factorisation is the **two-factor** Hadamard product $f=Ce^{Bs}\Pi_{\rm real}\Pi_{\rm complex}$
($C=-\tfrac1{12}$, $B=-12c_0-1+\gamma$ unchanged). Applied to `11_Ye_Injection_AbelPlana.md` (Prop 11.16, the zero-law
remark, and Remark 11.15b(ii) withdrawn + new Remark 11.16b), `12_Zeta_Star.md` §4 (Prop ZS.2), `Parts/Part4_Delimitations.md`
§1.2 and §2.1, `AGENTS.md` KĀT 2, and a header erratum in `notes/NOTE_bm_laguerre_2026-11-23.md`. The real-axis
spacing question (≤2 zeros/gap) is unaffected and still open. `NOTE_laguerre_polya_fix_2026-12-02.md`.

**P3 (Fuss–Catalan family $t_d$) — structural split `[twierdzenie+numeryka]`.** With
$t_d(w)=d\log(1-\tfrac wd)-\log(1-w)\to-w-\log(1-w)$, the lower branch $E^{(d)}(m)=(-1)^{m+1}(m-1)!\,[w^{-1}]t_d^{-m}$
is **rational for every integer $d$** (algebraic-universal); **striking degeneracy** $E^{(2)}(m)=(-1)^m 4$ for $m\ge2$
(Catalan collapses the spectral branch to a constant). The upper branch $M_1^{(d)}=(d-1)(d\ln\tfrac d{d-1}-1)$ is
*transcendental* for finite $d$ ($2\ln2-1$ at $d=2$), rational $\tfrac12$ only at $d=\infty$. Irregular primes: finite-$d$
sees only $p\mid d(d{-}1)$; the anomalous $\{23,29,31\}$ are $\Gamma^*$/tree-specific ($d=\infty$ only). The $d$-ary
Riccati analogue $\rho_d=1/t_d'$ is quadratic at finite $d$, degenerating to the single clean
$\rho'=-\rho(1+\rho)^2$ at $d=\infty$. Split: *algebraic-universal* (reversion, $E^{(d)}\in\mathbb Q$, $n^{-3/2}$) vs
*$\Gamma^*/W$-specific* (Stirling envelope, Bose reflection, $M_m\in\mathbb Q$, Riccati, irregular primes).
`NOTE_fusscatalan_family_2026-12-02.md`.

**P5 (free probability) — Biane/Voiculescu dictionary, one clean `[twierdzenie]` + `[otwarte]`.** The free cumulant
$\kappa_4=-\tfrac{79}{4320}<0$, hence the empirical-tree measure $\mu_{1/N}$ is **not** $\boxplus$-infinitely divisible
(a free-cumulant sign obstruction); Borel(1) and the median-defect density $g$ both have $\mathbb E=\infty$; the
$t=4\leftrightarrow$ Lambert-$W$ collision remains open. `NOTE_free_prob_biane_2026-12-02.md`.

**P6 ($p$-adic tree) — residue identity + three `[negatywne]`.** The residue identity on
$A(u)=-2(u+\log(1-u))/u^2$ reproduces $E(m)$ exactly; but $n^{n-1}$ is **not** a combinatorial $S_2^{\ge2}$ object and
the anomalous primes are **uncorrelated** with $q_p(2)$, $W_p$, $B_{p-3}$, Wolstenholme — no supercongruence $\bmod p^2$.
`NOTE_ward_padic_2026-12-02.md`.

**Traps (do not repeat, this wave).** D-series: the $\sqrt{2\pi it}$ window fixes the period-4 phase
$e^{i(k\pi/2+\pi/4)}$ selecting the $R/E$ projection (do not look for a "vanishing" real part); the $m\ge2$ Borel
lattice is subdominant ($O(x^{-2})$ shift only, never leading). P3: `mpf(Fraction)` raises; `sympy.series` 3-arg form
is buggy and slow (use pure-`Fraction` series inversion); keep the $(-1)^{m+1}$ sign and the $n^{-1/2}$ mass tail.
P5: `series_reciprocal` returned the $m$-th **power** instead of the geometric sum, fabricating $\kappa_n=2^{-n}$;
the correct $\kappa_4=-\tfrac{79}{4320}$. P6: the residue identity needs the explicit $A(u)$ (not the raw $u+\log(1-u)$).

*Sources: `numerics/ch_{Bose_real,Borel_leading,Cj_tower,cluster_radius,conjugatelog_general,laguerre_polya_fix,
fusscatalan_family,free_prob_biane,ward_padic}_2026-12-02.py` (+ `ch_cluster_radius_audit_2026-12-02.py`),
plus P1/P4 (`ch_bohr_zetastar.py`, `ch_fredholm_spectral.py`) still in flight.*

### Session Results 2026-12-02 (cont.): P4 — Fredholm/inverse-spectral reading of F(z): −1/12 is a mean, c_{1/2}=0 is a regular boundary, no det

`notes/NOTE_fredholm_spectral_2026-12-02.md`, `numerics/ch_fredholm_spectral_2026-12-02.py` (self-contained mpmath
dps 40; F_bose/Fnorm/gstar + tree/Hurwitz tail; no slow ch06 import). No `nsimplify`/`identify`, no RH claim.

**Q1 (−1/12 = mean potential) — `[twierdzenie+numeryka]` yes, as a *mean*, not a density.** The constant shift in
$z_n=\tfrac\pi4(n+\tfrac12)^2-\tfrac1{12}+c_1z^{-1}+c_{3/2}z^{-3/2}+\cdots$ is the single inverse-Stirling trace
$\gamma_1=-1/12$ (§7.5.2: rigid translation, counting function unchanged). Measured bisection shifts
$\delta_n=z_n-\tfrac\pi4(n+\tfrac12)^2$: $-0.08288,-0.08317,-0.08324,-0.08326$ at $n=8,12,16,18$
(→ $-1/12=-0.083333$), reproducing the §7.5 table at $n\ge8$ to $<10^{-4}$. **Correction: the table's $n=1$ entry
"$-0.0695$" is wrong** — the true first zero is $z_1=1.598735966\ldots$ ($F(z_1)=-7.6\cdot10^{-7}$), giving
$\delta_1=-0.1684$; the asymptotic law is itself divergent at $n=1$.

**Q3 ($c_{1/2}=0$ = regular boundary) — `[twierdzenie+numeryka]` yes.** With $r_n=\lambda_n^0-z_n-\tfrac1{12}$,
removing $c_1/z+c_{3/2}/z^{3/2}$ leaves a residual $=-c_2z^{-2}+O(z^{-5/2})$: at $n=18$,
$\mathrm{resid}=-5.357\cdot10^{-7}$ vs $-c_2/z^2=-5.580\cdot10^{-7}$, **$8.78\cdot10^{-6}\times$ the $z^{-1/2}$ scale**
($z^{-1/2}=0.061$). A nonzero $c_{1/2}$ would leave an $O(z^{-1/2})$ tail 5 orders larger; there is none.

**Q2 (Fredholm $\det(I-zK)=F/F(0)$) — `[negatywne]` as posed.** $F=F_H+F_K$ with $F_K=-2\pi^2\int K_0<0$
log-divergent, so $F(0^+)=-\infty$ and "$/F(0)$" is void ($F\sim\pi^2\log z+c_0$, $c_0=\pi^2(1+2\gamma)=
21.2633849344691369\ldots$, exact, $\pi$+$\gamma$ only). The entire block $F_H/\pi^2=\mathbb E[e^{-z/N}]$ ($N\sim$
Borel(1)) is completely monotone with **off-axis** zeros (Thm 8.6.2), not a self-adjoint determinant (those have real
zeros). The $H_0^{-1}$ images are **resolvents** (a trace, not a determinant): $H_0^{-1}[F_K](s)=-\pi^2\int_0^1
dt/(s+G_e)$, $H_0^{-1}[F_H](s)=-\pi^2 k(s)$ with $k=W(-e^{-1-s})/(1+W(-e^{-1-s}))=-\sum n a_n e^{-ns}$. Positive
content: the inverse tree moments $M_m=\sum a_nn^{-m}\in\mathbb Q$ ($1,\tfrac12,\tfrac5{12},\tfrac7{18},
\tfrac{1631}{4320},\tfrac{96547}{259200}$) re-verified to $<10^{-28}$ with the Hurwitz tail; $N_1=0\Leftrightarrow
B=-\tfrac12=-M_1$ is again the mean.

**Traps (do not repeat).**
- The S3 residual must be $r_n$ **+** $c_1/z+c_{3/2}/z^{3/2}$ (not $-$): $r_n=\lambda_n^0-z_n-\tfrac1{12}$ already
  carries the *negative* of the correction; the "$-$" print gives $-2\cdot$lead, which masquerades as a large
  $O(z^{-1})$ residual. Fixed; ratio to $z^{-1/2}$ is $8.78\cdot10^{-6}$.
- Do not normalize by $F(0)$ (it is $-\infty$); the finite/Schauder analogue lives on $F_H$ only.
- `c_0=\pi^2(1+2\gamma)=21.2633849344691369\ldots` carries **no** zeta content; do not hunt a $\zeta$ term there.
- The zero law is divergent at $n=1$; quote $c_{1/2}=0$ and the shift only for $n\gtrsim8$. The AGENTS table's $n=1$
  shift $-0.0695$ is wrong ($z_1=1.5987$, $\delta_1=-0.1684$).

*Source: `numerics/ch_fredholm_spectral_2026-12-02.py` (+ `_probe_fbose.py`, `_probe_smallz.py`, deleted).*

### Session Results 2026-12-02 (cont., 2): infinitely many zeros of ζ_* in Re s > 1 (Bohr/Liouville surrogate), Θ_* ≥ σ₀ = 1.03261948

`notes/NOTE_bohr_zetastar_2026-12-02.md`, `numerics/ch_bohr_zetastar_2026-12-02.py`
(+ `ch_bohr_zetastar_zero_2026-12-02.py`, `ch_bohr_zeta_smallt_scan_2026-12-02.py`). mpmath dps 60 + exact
`Fraction`; no `nsimplify`/`identify`; **no RH claim**.

**Main theorem `[twierdzenie]`.** The Liouville twist $F_\lambda(\sigma)=\sum_n\lambda(n)n^{-\sigma}/\Gamma^*(n)
=\zeta(2\sigma)/\zeta(\sigma)+R_\lambda(\sigma)$ is real and sits in the Bohr closure $B(\sigma)$ of
$\{\zeta_*(\sigma+it)\}$. Rigorous signs: $F_\lambda(1)=R_\lambda(1)\in[-0.0500702316,-0.0500685649]<0$
(partial sum to $N=10^5$ + tail bound $\frac1{12N}=8.33\times10^{-7}$; point value $-0.05006939824217\ldots$),
$F_\lambda(\infty)=1/\Gamma^*(1)=\sqrt{2\pi}/e=+0.922137>0$. IVT gives $\sigma_0$ with $F_\lambda(\sigma_0)=0$;
Newton: $\sigma_0=1.03261947832301890628814126541$, $F_\lambda(\sigma_0)=7.8\times10^{-62}$,
$F_\lambda'(\sigma_0)=1.4538449\neq0$ (simple). Bohr 1913 + Kronecker + Hurwitz ⇒ **infinitely many zeros of ζ_*
with $\operatorname{Re}\rho\to\sigma_0$, Im→∞**, a *new* family distinct from the 649 Riemann-image zeros at
Re∈[0.5,0.55]. Hence $\Theta_*=\sup\{\operatorname{Re}\rho:\zeta_*(\rho)=0,\ \operatorname{Re}\rho>1\}\ge\sigma_0=1.03261948>1$.

**Upper bound `[twierdzenie]`.** $|\zeta_*|\ge\zeta(2\sigma)/\zeta(\sigma)-\sum_n a_n n^{-\sigma}>0$ at σ=1.09
($+0.004195$) and 1.25 ($+0.17644$); a fortiori $\Theta_*<5/4$. Sharper (NOTE_zetastar_PNT): $\Theta_*<1.0868$.
Overall: $1.03261948\le\Theta_*<1.09$.

**Sharpening `[negatywne]` / `[otwarte]`.** Liouville is **NOT** the Re-minimizer of $F_\theta$: a truncated-torus
local search (primes ≤80, $n\le80$) beats the full Liouville real part by $0.10$–$0.16$ (σ=1.06..1.10); the true
infimum is only deeper. So $\Theta_*$ likely >σ₀, sharp value **open**. Concrete large-t Bohr zero **open**: the
log-primes $\{\ln p\}$ are rank-$\aleph_0$-incommensurable (same Dirichlet min-modulus wall as NOTE_C_rouche); a
cheap Newton seed ($t=5642.79$, aligning only $p=2$) dropped to a **Riemann-image** ζ_* zero
$(0.52278+5642.47i)$, $|\zeta_*|=6.9\times10^{-43}$ — direct evidence the Bohr family needs $t$ many orders larger.
No zero for $t\le400$ (min $|\zeta_*|=0.292$ at $t\approx14$).

**Consequences.** (1) The explicit formula $\psi_a(x)=x+12c_0+\log(x-1)-\sum_\rho x^\rho/\rho$ gains a genuine
$\Omega_\pm(x^{\sigma_0-\varepsilon})$ term (the "$x$" main term is *not* leading). (2) **Correction to
`NOTE_E_complexzeros_2026-11-26`** (erratum added there): since $\sqrt{2\pi}E(s)=\zeta_*(\tfrac32-s)-\sqrt{2\pi}\int\varphi_s$
with the integral $=O(e^{-\pi t})$, the Bohr zeros induce a **second infinite family** of $E$-zeros accumulating to
$\operatorname{Re}s=\tfrac32-\sigma_0\approx0.467<\tfrac12$, distinct from the Riemann-image family at $\sigma\approx0.96$.
The "$E$-zeros ↔ Riemann-zeros bijection" was local (strip Re∈[1/2,2]) only.

**Traps (do not repeat).**
- The Liouville generator `omega()` had `d += 3 if d == 2 else 2` (= skip $d=3$) — it corrupted $\lambda(n)$ for
  every $n$ divisible by 3 (⅓ of integers), shifting $R_\lambda(1)$/$\sigma_0$ by ~0.0028 while leaving the λ-free
  crude-upper-bound table unchanged. Correct is `d += 1 if d == 2 else 2`.
- NM must be $10^5$ (not $2\times10^4$) for the quoted 12-digit $\sigma_0$; truncation at NM=$2\times10^4$ moves
  $\sigma_0$ by ~7e-9. The real hang that motivated shrinking NM was the abandoned LLL $t\sim2\times10^{12}$, not NM.
- The torus-min (§5) is a *truncated* torus ($n\le80$) local search — a lower probe, never a rigorous infimum; do not
  quote it as $\inf_{\mathbb T^\mathcal P}\operatorname{Re}F_\theta$.
- A Newton seeded at a poorly-aligned $t$ converges to the *nearby* Riemann-image ζ_* zero (Re 0.52), not the Bohr
  family — read the converged $\operatorname{Re}\rho$ before declaring success.
- `mp.mpf(Fraction)` raises; convert `num/den`. `mp.hurwitz` at $|\operatorname{Im}s|\gtrsim10^6$/dps 60 is the runtime
  wall for the concrete zero.

*Sources: `numerics/ch_bohr_zetastar_2026-12-02.py`, `ch_bohr_zetastar_zero_2026-12-02.py`,
`ch_bohr_zeta_smallt_scan_2026-12-02.py`.*

### Session Results 2026-12-02 (cont., B1): residue sign law + the exact boundary half of Lemma A/B (Conjecture C)

`notes/NOTE_signregular_d2_2026-12-02.md`, `numerics/ch_signregular_d2_2026-12-02.py`
(+ `ch_signregular_d2_explore_2026-12-02.py`). mpmath dps 50 + exact sympy; no `nsimplify`/`identify`, no RH.

**Two new exact theorems (the boundary half of Lemma A/B).**
- **Residue sign law** `[twierdzenie]`: $\operatorname{sign}(r_j)=(-1)^{\lfloor j/2\rfloor+1}$ for $j\ge1$
  ($r_0=+1$ sole exception), verified exactly for $j=1..400$ in sympy — the closed form behind the earlier period-4
  pattern `+,-,+,+,-,-,...` (that string is the $j\ge0$ reading including $r_0=+1$). Both match.
- **Boundary sign theorem** `[twierdzenie]` (Laurent/pole analysis): on the gap $(-n{+}1,-n)$ of
  $\varphi(x)=\zeta_*(-x)$ (residues $-r_n$ at $x=n{-}1$, $-r_{n+1}$ at $x=n$),
  $\varphi'\to\operatorname{sign}(r_n),\operatorname{sign}(r_{n+1})$ and
  $\varphi''\to-\operatorname{sign}(r_n),+\operatorname{sign}(r_{n+1})$ at the two ends. Hence every **even** gap has
  $\varphi'$ of one sign at both ends and every **odd** gap has $\varphi''$ of one sign at both ends (convex iff
  $n\equiv1\bmod4$, concave iff $n\equiv3\bmod4$). Upgrades the 50-digit $n\le16$ check to an *exact* endpoint theorem.
- **Negative** `[negatywne]`: the leading $\pm2\pi i$ Borel singularity / $W_1$ waveform does **not** carry the signs
  (surrogate $\varphi_{\rm lead}=B\,W_1/\sin\pi x$ gives alternating signs) — D2 yields only the density, never the
  sign-regularity.

**Follow-up (same session, B2) — Conjecture C is now resolved *asymmetrically*:** the above "reduced to propagating
the endpoint sign" is **wrong for Lemma A**.  The exact branch-cut census (`NOTE_Hbridge_synthesis_2026-12-02.md`,
`ch_Hbridge_synthesis_2026-12-02.py`; independently confirmed by `ch_Hbridge_eventurn_verify_2026-12-02.py`) counts
turning points directly for $n=17..30$: every **odd** gap has exactly $1$ turning point (**Lemma B holds**), but every
**even** gap $n=18..30$ has $2$ — a shallow interior wiggle — while still holding exactly $1$ zero.  dps-50 central
differences on gap 18 give $\varphi'\colon +0.80\to-0.15\to+0.44$, amplitude $\simeq6.8\cdot10^{-3}$, five orders above
evaluator noise ($\sim4\cdot10^{-13}$); even gaps $n=8..16$ are monotone, so the wiggle sets in **exactly at $n=18$**.
Mechanism: a Watson sub-leading correction *within* the $m=1$ cut term ($m\ge2$ contributes only $\sim2^{-x}\sim10^{-6}$).
So the **even-gap monotonicity half (Lemma A) is FALSE from $n=18$** (the zero *count* of Thm ZS.6 is untouched), while
the **odd-gap unimodality half survives** and stays open, now reduced to propagating the exact *boundary sign of Lemma B*
(the endpoint theorem) across the open gap.

**Merged:** `12_Zeta_Star.md` (§3 item-3 update), Art.1 `rem:zstcp`, Part4 §3.18.

**Trap (do not repeat, cost a full cycle):** `mp.zeta(s, a)` in mpmath is the **Hurwitz** zeta $\zeta(s,a)$, NOT
$\partial^a\zeta$. The $k$-th derivative is `mp.zeta(s, derivative=k)`. Every derivative-sign table computed with
`mp.zeta(s+j, 1)`/`mp.zeta(s+j, 2)` (including a reported "sign flip between gaps 3 and 5") is a Hurwitz-API
**artefact** — after the fix the signs are clean and match the mod-4 boundary theorem. Never use the two-argument form
`mp.zeta(s,a)` for anything but a genuine Hurwitz sum.

### Session Results 2026-12-03: two-branch power ladder $W_0^n\pm W_{-1}^n$ + the $\rho_{\rm even}\to\rho_{\rm odd}$ operator (Tor 1–4)

Three research tracks closed the ProductLog↔$Y_e/Y_o$↔half-zeta thread, and the cleanest theorems were written
into Art. 2. Notes in `notes/`, scripts in `numerics/`. All deterministic mpmath dps 40–50 + exact `Fraction`; no
`nsimplify`/`identify`/RH claims. **Nothing committed** (publication held for the author's "go"; PDFs gitignored).

**Tor 1 (two-branch power ladder) — `NOTE_Wn_power_ladder_2026-12-03.md`, `numerics/ch_Wn_power_ladder_2026-12-03.py`.**
$D_n=W_0^{\,n}-W_{-1}^{\,n}$ (even/Bernoulli/$\Gamma^*$ sector), $S_n=W_0^{\,n}+W_{-1}^{\,n}$ (odd/tree/$\zeta_*$). Proven
integral identity $\int_0^z W(u)^n du=-W^{n+1}/(n+1)-W^n/n+(-1)^n/(n(n+1))$; Laplace closed forms
$\widehat D_n=(-1)^{n-1}n\,e^s\Gamma(s+n)/s^{s+n+1}$ and
$\widehat S_n=(-1)^n n\,e^s\Gamma(s+n)(2Q(1{+}s,s)-1)/s^{s+n+1}+R_n(s)/s^n$; exact polynomial remnant
$R_n\in\mathbb Z[s]$ via the Frobenius recurrence $R_{n+1}=-(n+1)(s+n)R_n/n+2(-1)^n s^n/n$, $R_1=-2$ (table to $n=6$).
Weight equalization $\Gamma(s+n)/(s^{n-1}\Gamma(s+1))=\prod_{k=1}^{n-1}(s+k)=\sum_j\genfrac[]{0pt}{}{n}{j+1}s^j$
(unsigned Stirling numbers of first kind). The divergent descending half-zeta ladder is *isolated as a polynomial*
$R_n(s)$, never re-summed.

**Tor 2 (operator $\rho_{\rm even}\to\rho_{\rm odd}$) — `NOTE_rho_even_to_odd_2026-12-03.md`, `numerics/ch_rho_even_to_odd_2026-12-03.py`.**
$\rhoeven=\tfrac{d}{dz}(W_0-W_{-1})$, $\rhoadd=-\tfrac{d}{dz}(W_0+W_{-1})=2(G_o^{-1})'$; Laplace closed forms
$\mathcal L[\rhoeven]=e^s s^{-s-1}\Gamma(s+1)=\sqrt{2\pi/s}\,\Gamma^*(s)$ and
$\mathcal L[\rhoadd]=e^s s^{-s-1}[\Gamma(s+1,s)-\gamma(s+1,s)]=\sqrt{2\pi/s}\,Y_o(1/s)$; single transfer
$\mathcal L[\rhoadd]=(2Q(1{+}s,s)-1)\mathcal L[\rhoeven]$, $\rhoadd=\mathcal K\ast\rhoeven$. The ascending half-zeta ladder
is the single convergent resolvent $R(y)=\sum_{i\ge1}\zeta(\tfrac12+i)(-iy)^i=-iy\sum_k k^{-1/2}/(k+iy)$ (radius 1, poles
$y=ik$, res $-i\sqrt k$) — no $\sum_i\leftrightarrow\int dy$ swap.

**Tor 3 (literature) — `NOTE_literature_Wn_zeta_2026-12-03.md`.** Novelty positioned *narrowly*: the two-branch
(anti)symmetric power ladder and the parity/$\zeta_*$ dictionary are defensibly new; single-branch Puiseux series
(DLMF 4.13.6–4.13.9; CJK 1997), Stirling-number form (Jeffrey–Murdoch 2017), $W_0^n$ Lagrange series (Corless 1996
2.36), Ramanujan p.332, Volkmer 2008, Cox–Cohen 2020, tree/Borel moments — all prior art, cite only.

**Tor 4 (write-up) — merged into `papers/article2_scaled_zeta/article2_scaled_zeta.tex`:** new
`rem:rhoevenodd` (eqs `eq:rhopair`,`eq:LrhopairE`,`eq:LrhopairO`,`eq:rhoevenoddop`,`eq:ascendingres`) and
`rem:Wpowerladder` (eqs `eq:Wintg`,`eq:Dhat`,`eq:Shat`,`eq:Rrec`,`eq:Rtable`), after `rem:Wpowers`; four bibitems added
(`CJK1997`, `JeffreyMurdoch2017`, `Volkmer2008`, `CoxCohen2020`). Both papers compile clean (tectonic, exit 0, 0
undefined/duplicate; only small overfull/underfull hbox, including pre-existing).

**Traps (do not repeat).** Talbot (not Bromwich) for $\widehat D_n$; never Talbot-invert $\widehat S_n$ (its $2Q-1$
factor carries $s^{1+s}\sim e^{+\pi|y|/2}$); $Q(a,s)$ via $\gamma(a,s)=s^a\int_0^1 t^{a-1}e^{-st}dt$, not
`mp.gammainc` on Talbot nodes; do not swap $\sum_i$ with $\int dy$; $\int_0^z W^n$ needs the $u=t^2$ substitution near
the branch point; $E(1)=-1/3$ is the lone exception to $E(m)=(-1)^m(m-1)!2^mC[2m-1]$.

### Session Results 2026-12-03: sharpened free-probability dictionary (Biane/Voiculescu) — the "t=4 ↔ Lambert-W" collision is TOPOLOGICAL, not analytic

Resolved the `[otwarte]` item of `NOTE_free_prob_biane_2026-12-02.md`. Note `notes/NOTE_free_prob_tree_2026-12-03.md`,
script `numerics/ch_free_prob_tree_2026-12-03.py` (self-contained, mpmath dps 50 + exact `Fraction`, no
`nsimplify`/`identify`/PSLQ, no RH — entirely zeta-free).

**Full free-cumulant sequence (exact rationals, n=1..12) `[twierdzenie+numeryka]`:** $\kappa_1=1/2$, $\kappa_2=1/6$,
$\kappa_3=1/72$, $\kappa_4=-79/4320$, $\kappa_5=-1703/259200$, $\kappa_6=359903/108864000$, $\kappa_7=128755297/45722880000$,
$\kappa_8=-7668356497/19203609600000$, $\kappa_9=-9093711735803/8065516032000000$, $\kappa_{10}=-5526035072478617/37262684067840000000$,
$\kappa_{11}=490754903227264723/1195511113843200000000$, $\kappa_{12}=10785095760342772459882429/62037271437773119488000000000$.
Cross-checked two ways: the correct R-transform recurrence $e_k=-\sum_j g_j e_{k-j}$ (NOT the naive "power" of the
parent note) and the non-crossing-partition moment–cumulant relation $M_n=\sum_{\pi\in NC(n)}\prod_{V\in\pi}\kappa_{|V|}$
with a corrected crossing test; the two agree through n=8, hand anchors $\kappa_2=M_2-M_1^2=1/6$, $\kappa_3=1/72$ hold.

**$\boxplus$-ID sign obstruction at EACH even order `[twierdzenie]`.** Free Lévy–Khintchine gives $\kappa_{n+1}=\int t^n\,d\nu$
(free Lévy measure $\nu$), so the even moments of $\nu$ are the EVEN-indexed cumulants $\kappa_2,\kappa_4,\kappa_6,\dots\ge0$. First
violation $\kappa_4=-79/4320<0$ ($\kappa_8,\kappa_{10}<0$ also; $\kappa_6,\kappa_{12}>0$): $\mu_{1/N}$ is NOT $\boxplus$-infinitely
divisible, sign sequence $(+,-,+,-,-,+)$ genuinely mixed, not alternating.

**Free Poisson comparison `[negatywne]`.** Free Poisson($\lambda$) has $\kappa_n=\lambda$; $\mu_{1/N}$ has $\kappa_1\neq\kappa_2$, so NO
$\lambda$ matches $\ge2$ cumulants (first divergence order 2, gap $-1/3$). Literal "rate 4" diverges at order 1 ($\kappa_1=4$ vs $1/2$).

**THE RESOLUTION `[twierdzenie]`(topological) + `[negatywne]`(analytic).** Biane free-unitary-BM arc
$\phi_{max}(t)=\tfrac12\sqrt{t(4-t)}+\arccos(1-t/2)$ closes at $t=4$ ($\phi_{max}(4)=\pi$): the two ends $e^{\pm i\pi}$ meet at $-1$; the two
Lambert-W sheets meet at $W_0(-1/e)=W_{-1}(-1/e)=-1$. Both "collisions" are the single singular value $-1$ — a two-sheets / two-arc-ends
structural correspondence, NOT a measure equality: Biane $t=4$ moments $m_n(4)=e^{-2n}\cdot(\text{index-}n\text{ Laguerre})$ are
transcendental, while $M_m\in\mathbb Q$ — they differ at order 1.

**Lambert-W closed form of the free input `[twierdzenie+numeryka]`.** $\rho(t)=\sum_n a_n e^{-nt}=-W_0(-e^{-1-t})$ ($\rho(0)=1$), so
$\psi(z)=\sum_m M_m z^m = z\sum_n a_n/(n-z) = z\int_0^\infty e^{zt}(-W_0(-e^{-1-t}))\,dt$ — the entire $R/S/\Sigma$ dictionary sits on one
Lambert-W integral (verified $10^{-15}\dots2\cdot10^{-4}$ at $z=0.2,0.5,0.8$).

**Traps (do not repeat).** The parent note's naive `series_reciprocal` returned the $m$-th POWER (fabricated $\kappa_n=2^{-n}$);
correct recurrence $e_k=-\sum_j g_j e_{k-j}$ gives $\kappa_4=-79/4320$. The naive non-crossing test (min/max-range interleaving)
UNDER-detects crossings ($\{1,3,5\}$ vs $\{2,4\}$ passes); use the merged-label-sequence $0,1,0,1$ test — then NC counts hit the
Catalan numbers. Biane moments are transcendental ($e^{-2n}$), never rational-match to $M_m$. Even-indexed $\kappa$ are the even
moments of the Lévy measure (obstruction at even indices only).
### Session Results 2026-12-03: $c_B$ min-modulus census deepened to $y\sim3\cdot10^7$ (resonance lattice, record 0.02048)

Deliverables: `numerics/ch_cB_minmodulus_scan_2026-12-03.py` (self-contained, multiprocessed, **resumable** — per-block
checkpoint `_cB_ckpt.json` survives interruption), `notes/NOTE_cB_minmodulus_scan_2026-12-03.md`, plus `numerics/_cB_scan_out.json`
/ `_cB_coarse_out.json` (persisted results). Deterministic mpmath (numpy float64 head + mpmath Hurwitz tail), **no**
`nsimplify`/`identify`/PSLQ, **no** RH claims.

**Object and evaluator.** $R(y)=1+\sum_{n\ge2}n^{-3/2}e^{iy(1-1/n)}$, $|R(y)|=|S(iy)|$ with $S(z)=\sum n^{-3/2}e^{-z/n}$ entire;
rank-1 commensurable ($\{1/n\}$), distinct from the tree $F_H=\sum a_n$ ($\{\log n\}$, rank $\aleph_0$). Head $n\le N$ by chunked
numpy, tail $\sum_{n>N}n^{-3/2}e^{-iy/n}=\sum_j\frac{(-iy)^j}{j!}\zeta(\tfrac32+j,N{+}1)$ with `mp.zeta(s,N+1)` **directly** (no
$N^{k+p-1}$ power — this kills the float overflow at $N\gtrsim4\cdot10^6$). $N=0.5y$, $J=32$, dps 25 validated to $\le10^{-15}$ rel
vs $N=1.2y,J=60$,dps 40 up to $y=6.3\cdot10^7$; head is the $O(y)$ cost driver.

**Scan.** Resonance lattice $y/(2\pi)=2520k\pm\delta$ ($2520=\mathrm{lcm}(1..10)$, $R_{2520}\approx15833.6$), both sign families,
$k=1..6300$ ($y_{\max}\approx9.98\cdot10^7$) on 16 workers, then golden-section $\delta$-refinement (dps 40, $J=48$) of the 10
deepest coarse candidates. The anti-phase $\delta$ **drifts** with $k$ (refined span $-0.69738$ to $+0.70191$), so coarse records are
only upper bounds.

**Result `[numeryka]`.** New deepest record $|R|=0.0204816627\ldots$ at $y=31{,}287{,}242.54486$ ($k=1976$, sgn $-$,
$\delta=-0.6932700$) — $1.16\times$ deeper than the prior $0.0237$ @ $y=2.44\cdot10^6$ (k=154), at $13\times$ larger $y$. 10-record
running-min sequence (0.1372@1.58e4 -> ... -> 0.0237@2.44e6 -> 0.02048@3.13e7), sparse/irregular (no record in $k=14..59$, none in
$k=155..1975$). Global power fit $\log|R|=C-\alpha\log y$: $\alpha_{\rm global}=0.277$; **local exponents** span $0.027$–$3.23$ with
the **terminal** $\alpha_{\rm local}\approx0.06$ — the descent *flattens* at large $y$ (modulus $\sim y^{-0.06}$, not $y^{-0.16}$ as
the earlier short-sample $\alpha\approx0.16$ suggested).

**Honest attainment.** Consistent with $\inf|R|=0$ but proves nothing (finite sparse lattice; intermittent records). **No**
attainment/non-attainment claim at evaluable $y$ `[otwarte]`; the unconditional $\inf=0$ is already closed by the CRT/Interior-Disk
transfer (`NOTE_solenoid_constructive_2026-11-27`) at astronomically large non-evaluable $y$ (246-digit residue class), distinct from
the codim-2 lemma-level $R(y_0)=0\iff S(iy_0)=0$.

**Traps (do not repeat).**
- The **OpenBLAS** here is capped at 2 threads and elementwise `np.exp`/`np.sum` are single-threaded, so 16 workers give only ~4x;
  the scan is memory-bandwidth-bound. The harness kills ~17-min shell wrappers (SIGTERM) but the Python orphan survives — **use
  per-block checkpointing and resume, never a single long foreground run**.
- JSON-checkpoint state must be **Python floats** (not `mpf`) or `json.dump` raises; convert at the worker boundary.
- A killed resume whose redirect collides with a still-running orphan's log emits `Out-File: ... being used by another process`;
  harmless, but confirms an orphan is alive — **inspect `Get-Process python` and the checkpoint `next_k` before re-launching**.
- The coarse $\delta=0.693$ is a seed, not the true anti-phase; always golden-refine before quoting a record.
- Do not conflate $R(y)=\sum n^{-3/2}$ (rank-1) with the rank-$\aleph_0$ tree $F_H=\sum a_n$ or with $\operatorname{Re}R(\tfrac12+it)$ of
  the E↔ζ bijection (the open Dirichlet min-modulus wall).
- The prior "$\alpha\approx0.16$" was a short-sample artefact (mid-range records); the honest terminal exponent is $\approx0.06$.

### Session Results 2026-12-04: wave of five research subagents (c_B closure, cluster-Rouché↔Gonek, Fuss–Catalan p-adic, Bohr-LLL gambit, H-bridge)

Five parallel subagents closed the open items flagged at the prior turn; one clean consolidated entry. All mpmath
deterministic (dps 40–70) + exact `Fraction`/sympy; no `nsimplify`/`identify`; PSLQ only with the dps-stability test; **no
RH claims anywhere**. Nothing committed (held for the author's "go"). Notes in `notes/`, scripts in `numerics/`.

**#1 (Interior-Disk → c_B, Problem 13.39) — CLOSED `[twierdzenie]`, premise was inverted.** The Interior-Disk theorem was
already proven **for the raw-weight object itself** ($R(y)=1+\sum_{n\ge2}n^{-3/2}e^{-iy(1-1/n)}$, Thm 4.6,
`NOTE_cB_solenoid_range_2026-11-16.md`); OP-7.2 (tree weights) was the *later* tree-ward transfer, never raw-ward. Dropping
the $(1-r_n)$ factor drives the gain **up**, not down: raw $\alpha(257)/2=0.4992438616$ vs tree
$\widetilde\alpha(257)/2=0.4990817609$ ($r_{257}/2=0.0001621007$); both beat the threshold $c_1=0.499$. Raw witness
re-verified independently: $|W_{54}|\le0.00091363$, $B_0\ge0.00416717$, $\rho_0\ge0.00325354$ (agrees with source to
$3\cdot10^{-8}$). **$c_B=\tfrac1{2\pi}$ is CLOSED** on three unconditional legs: $\inf|R|=0$ (Interior Disk Thm 4.6),
$\mu(R)=0$ (`NOTE_audit_mu_R_2026-11-17`), off-axis $c_B=\tfrac1{2\pi}$ exact (Jessen–Tornehave `thm:cB`). Only residual
`[otwarte]` is cosmetic: an *exact* real point $R(y_0)=0$ vs $\inf=0$. `NOTE_cB_interiordisk_transfer_2026-12-04.md`,
`ch_InteriorDisk_transfer_cB_2026-12-04.py`.

**#2 (cluster-Rouché ↔ Gonek, residuum D4) — `[twierdzenie]` conditional.** Quadratic close-pair model gives an **exact**
minimal cluster radius $r_{\min}^2=(\Delta/2)^2\bigl(1+4|R|/|\zeta'|\bigr)$ with $|R|$ provably bracketed
$0.031378\le|R|\le0.210731$ (Bose–Stirling, re-verified); the transfer contributes *nothing of its own* — the only unbounded
zeta input is the relative curvature $|a|=|\zeta'|/\Delta$. Minimal Gonek input is the **uniform relative** form
$|\zeta'(\rho)|\ge c\,\Delta(\rho)$ (strictly weaker than the classical floor $|\zeta'|\ge c$); the *average*
Sharp-Gonek/HKO $\sum|\zeta'|^{-2}\sim(3/\pi^3)T$ is **insufficient**. Lehmer forces nothing stronger ($|a|$ stays $O(1)$,
measured $6.9$–$17.4$). Numerics: $\rho(T)$ flat ($0.09$–$0.22$, $T=221\to71733$) while $1/|\zeta'|$ varies 10×;
$S_2/T=0.0975$ vs $3/\pi^3=0.09675$. `NOTE_cluster_rouche_gonek_2026-12-04.md`, `ch_cluster_rouche_gonek_2026-12-04.py`.

**#3 (Fuss–Catalan p-adic, follow-up S6) — closed form `[twierdzenie]` + erratum.** With
$E^{(d)}(m)=\frac{(d+1)P_m(d)}{D_m\,d^{m-1}(d-1)^m}$ ($P_m\in\mathbb Z[d]$ palindromic): $v_p(\operatorname{den})=\max(0,
v_p(D_m)+(m-1)v_p(d)+m\,v_p(d-1)-v_p(d+1)-v_p(P_m(d)))$, and $v_p(P_m(d))$ depends only on $d\bmod p$ (5-case table). 0
violations on 5226 triples ($d\le60,\ m\le13$). **Erratum:** the struct-note's "2 never divides the denominator" is FALSE;
correct $p=2$ law: $\max(0,(m-1)v_2(d)-(m+1))$ ($d$ even), $\max(0,m\,v_2(d-1)-(m+2))$ ($d\equiv1\bmod4$), $0$
($d\equiv3\bmod4$). **Catalan collapse `[twierdzenie]` (corollary):** $d=2$ ⇒ $v_2=\max(0,(m-1)-(m+1))=0$, odd $p\nmid 2$
stripped ⇒ $\operatorname{den}=1$, $E^{(2)}(m)=(-1)^m4$. `NOTE_fusscatalan_padic_2026-12-04.md`,
`ch_fusscatalan_padic_2026-12-04.py` (+ erratum in `NOTE_fusscatalan_struct_2026-12-03.md` §2).

**#4 (Bohr-LLL concrete zero, residuum S3) — `[negatywne]`+`[twierdzenie]`, failure quantified.** First concrete Bohr zero
of $\zeta_*(s)$ with $\operatorname{Re}s>1$ not located. Best aligned seed $t^*=459678886.498$ ($d=101421527$,
$t=\pi d/\ln 2$) has worst prime-phase error $1.059$ rad over 17 primes $\le61$; $\zeta_*(\sigma_0+i t^*)=O(1)$. Infeasibility
certificate: common denominator grows $q\sim(1/\varepsilon)^r$ (Dirichlet + exact LLL); for $r=17$ primes and
$\|\zeta_*\|<10^{-30}$ needs $d\sim10^{\text{hundreds}}$, and `mp.hurwitz` hangs at $\operatorname{Im}\sim4.6\cdot10^8$ (the same
rank-$\aleph_0$ wall as $c_B$/Gonek). Newton from $p=2$-only seed sinks to a Riemann-image zero. `NOTE_bohr_concrete_LLL_2026-12-04.md`,
`ch_bohr_concrete_LLL_2026-12-04.py`.

**#5 (H-bridge final attempt) — CLOSED `[negatywne]`.** Final attack (push Riccati $\rho'=-\rho(1+\rho)^2$ through the Mellin
transform) failed on three structural counts (non-closing $I_2,I_3$ hierarchy; nonlinear convolution; identity lives on the
convergent side only). Definitive: H(bridge) "PF₃ ⇒ spacing > ½" is **FALSE** (R3 two-sided separation); the spacing law (>½,
→⅔) and zero count (2/odd gap, 1/even) are **PROVEN independently** by Thm ZS.6, carried by the Borel pair $\pm2\pi i$, not by
sign-regularity; Conjecture C is FALSE as a route (Lemma A breaks $n=18$, Lemma B $n=21$). Single `[otwarte]` hypothesis (NOT
needed for the law): the only leading Borel singularity of $-w-\log(1-w)$ is $\pm2\pi i$, uniformly to $n=1$. Exhausted routes:
TP, CM, Sturm/ODE, LP/Turán, Beurling–Malliavin, Dirichlet-tail, PF₃, LF/cumulant, Riccati→Mellin. `NOTE_Hbridge_final_2026-12-04.md`,
`ch_Hbridge_final_2026-12-04.py`.

**#6 (value→derivative bridge, Problem 14.43) — `[negatywne]` structural.** The value side $\zeta_*(\tfrac32-m)=\tfrac{\sqrt{2\pi}}2
E(m)\in\sqrt{2\pi}\,\mathbb Q$ is rational; the derivative tower $\zeta_*'(\tfrac32-m)$ is transcendental (the $d/ds$ inserts
$\log n$ = the $\cos$-projection / digamma gateway selecting the transcendental $R(k)$-type tower). Decisive PSLQ infeasible —
**not** the PSLQ's fault: the only convergent tail ($\sum_n n^{-s}e_J(n)$, direct residual) is $\sim N^{-3.5}\sim10^{-12}$, so
every value is capped at ~12 digits and the residual plateaus rather than collapses. `NOTE_zetastar_derivative_bridge_2026-12-04.md`,
`ch_zetastar_derivative_bridge_2026-12-03.py`.

**Traps (do not repeat, this wave).**
- **c_B premise:** the Interior-Disk theorem was ALREADY for the raw $R(y)$; do not "transfer" it raw-ward — verify which object a
  theorem is actually stated for before dispatching a transfer task. Dropping $(1-r_n)$ *raises* the gain, never lowers it.
- **Gonek:** the minimal input for cluster-Rouché is the *uniform relative* $|\zeta'(\rho)|\ge c\Delta(\rho)$, NOT the average
  Sharp-Gonek; the first draft's "1/|ζ′|" column was actually $\Delta/|\zeta'|=1/|a|$ — report the genuine $1/|\zeta'|$ separately.
  `mp.zetazero` at dps 40/k≤400 is a minutes-long wall; dps 30/k≤150 is ample.
- **Fuss–Catalan p=2:** "2 never divides the denominator" is a scan-range artifact; the true $p=2$ law is the three-case formula
  above. Series reversion must be of the injective $t_d$ (near $t_d''(0)=(d-1)/(2d)$), never the non-injective $q$.
- **Bohr-LLL:** single-prime alignment is insufficient (Newton sinks to a Riemann-image zero); the Dirichlet "active-prime" count
  in the script is a *lower* bound (capped at 2000 primes), so the true required denominator exceeds the quoted $10^{9090}$.
- **H-bridge / derivative bridge:** a PSLQ residual *plateauing* (not collapsing with dps) means the input is accurate only to the
  plateau floor - read it as "input capped at ~N^{-3.5}", never as a relation.

### Session Results 2026-12-04 (S7): Choi p-adic wall broken — census extended to p ≤ 403, a genuine fourth irregularity family

Deliverables: `numerics/ch_vp_choi_fast_2026-12-03.py` (single source of truth, 5 phases), `ch_vp_choi_ext_shard_2026-12-03.py`
(4-way sharded, JSONL-resumable), `ch_vp_choi_merge_2026-12-03.py`, `choi_census_403_merged.json`,
`notes/NOTE_vp_choi_fast_2026-12-03.md`. Deterministic modular $(v,u)$-adic exact arithmetic; no `nsimplify`/`identify`; no RH
claims (entirely p-adic combinatorics). Nothing committed (held for the author's "go").

**1. Speedup (why the wall fell) `[twierdzenie]`.** The $O(K^4)/O(K^5)$ Bell-convolution reversion (~200 h for 78 primes at
K=200, previously timed out at K=120) was replaced by the master-action reformulation + $O(K^3\log K)$ all-orders binomial fold.
Exact: **14× at K=60** (248 s → 17.6 s). Modular $(v,u)$ ring makes **K=200 feasible at 150–225 s/prime** (inherent to ~60 M pad
ops, not host contention); `compute_xi` is prime-independent, computed once (62 s).

**2. Extended drop census `[numeryka]`.** 49/49 extension primes $p\in(127,401]$ at K=200 modular N=32. **15 new Choi-irregular
primes** (all onset $k_c=(p-3)//2$, $\max v\le3$ everywhere ⇒ N=32 sufficient):
`{131:79, 139:121, 149:74, 167:196, 173:115, 179:107, 191:179, 193:103, 197:134, 199:128, 227:180, 229:157, 239:164, 271:144, 337:182}`.
**Total Choi-irregular ≤ 403 = 28.** Caveat: $p=397,401$ have onset within 4 of K=200, so "regular" there is through-K=200 only.

**3. Sharpest 4-family statement `[numeryka]`.** Choi is a genuine fourth independent family: **9 of 28 exclusively-Choi**
(Kummer- and Nemes-regular) `{5,7,11,13,17,19,173,179,197}` — three of them (`173,179,197`) new in this extension. Only **3**
primes are triple Kummer∩Nemes∩Choi (`{67,101,131}`); pairwise Choi-overlaps stay low (Kummer 6 / Nemes 16 / NemesOdd 10 /
NemesEven 9).

**4. OP-3 (mod-p²) `[numeryka]`.** 0 primes ≤ 403 with $\nu_s\ge2$ — every first drop is a **simple** ($\delta=1$) numerator
event, corroborating Thm 1's simplicity hypothesis; no Wolstenholme event.

**Traps (do not repeat).**
- The exact `revert_choi_fast(200)` stall was **not** the $O(K^3\log K)$ reversion structure, but Python `Fraction` applying
  ~1000-digit `math.gcd` at every add/mul (~11 h). Use the modular $(v,u)$ p-adic ring (valuations ≤ ~6 ⇒ units ≤ ~256 bits).
- A **host-wide `python.exe` reap** (~02:09, 22.7 GB RAM free, empty err logs) killed both the Choi shards AND the unrelated c_B
  scan mid-run. It is not OOM and not a script bug; **always write per-shard/per-block checkpoint state and resume** — a single
  long foreground run on this host will be silently killed.
- Keep the modular census self-consistent: validate the 10 known Choi-irregular primes $p\in[13,101]$ before trusting an
  extension prime's "regular" verdict.
- $p=397,401$ are near the K=200 boundary (onset within 4 indices); do not quote them as "regular" beyond K=200.

### Session Results 2026-12-04 (S8): the arithmetic family of `num_m` and the endpoints `P_m(±1)` — and a sporadic-prime correction to `P_m ∈ Z[d]`

Deliverables: `numerics/ch_numPm_families_2026-12-04.py` + `notes/NOTE_numPm_families_2026-12-04.md`
(+ errata propagated to `NOTE_fusscatalan_struct_2026-12-03.md` and `NOTE_fusscatalan_padic_2026-12-04.md`).
Exact `Fraction` + sympy `factorint`/`primerange`; no `nsimplify`/`identify`/PSLQ; no RH claim (zeta-free arithmetic).
Nothing committed (held for the author's "go").

**`num_m` laws `[twierdzenie]` (m=2..30).** $v_2(\mathrm{num}_m)=m+1$ (so $\mathrm{num}_m=2^{m+1}O_m$, $O_m$ odd),
$\gcd(\mathrm{num}_m,D_m)=1$, and $\operatorname{sign}(\mathrm{num}_m)=(-1)^{\lfloor m/2\rfloor}$ — all verified for every
$m=2..30$, each $O_m$ a product of primes not dividing $D_m$.

**Endpoints `P_m(1)`, `P_m(-1)` exactly `[twierdzenie]`.** Derived as $w{=}0$ residues of the $d$-derivatives of
$t_d(w)$, with $H(w)=\sum_{k\ge0}\tfrac{k+1}{k+2}w^k$ (from $\partial_dt_d|_{d=1}=w^2H$) and the even
$G(w)=\sum_{k\ge0}\tfrac{w^{2k}}{k+1}$ (from $t_{-1}=w^2G$) plus $L(w)=[\log(1+w)-\tfrac w{1+w}]/w^2$:
$$P_m(1)=(-1)^{m+1}(m-1)!\tfrac{D_m}{2}[w^{2m-1}]H^{-m},\quad P_m(-1)=(-1)^{m-1}D_m2^mm!\,[w^{2m-1}]G^{-(m+1)}L.$$
Validated against exact Lagrange interpolation for $m=2..18$ (all match); anchors $P_2(1)=184$, $P_2(-1)=-216$ reproduced.

**MAIN RESULT `[twierdzenie]`(m≤30)/`[otwarte]`(all m) — "P_m ∈ Z[d]" is FALSE.** At $m\in\{19,22,27\}$ the struct-note
closed form's integrality breaks: $P_m(d)$ has rational coefficients with denominator a single **sporadic prime**
$\{29,31,23\}$ = the smallest odd prime **not** dividing $D_m$, appearing **iff** that prime $\le 2m+1$. Cross-check
`sporadic present ⟺ min-p ≤ 2m+1` holds for every $m=2..30$. The first-bad interpolation point is $d=2m+1$ (deg $2m-2$
needs $2m-1$ points). **One-sided sub-anomaly at m=27:** the sporadic $23$ hits $P_m(1)$ only ($P_m(-1)$ stays integer),
traced to the explicit $(d{+}1)$ factor cancelling the sporadic denominator on the $-1$ residue.

**Cross-checks `[twierdzenie]`.** Catalan $E^{(2)}(m)=(-1)^m4$ (m=2..12); $E^{(-1)}(m)=0$ for all m ($t_{-1}$ even);
tree bridge $C[2m-1]=(-1)^mE(m)/(2^m(m-1)!)$ with $C[3]=-2/135$, $C[5]=1/2835$, $C[7]=1/25515$, $C[9]=-281/151559100$.

**Traps (do not repeat).**
- `P_m_at` uses `val // (d+1)` (floor), which silently truncates at anomalous m where $(d{+}1)\nmid N(d)$ — the `P1`/`Pm1`
  values from interpolation are only valid for non-anomalous m. Use the $w{=}0$ residue formula (correct for **all** m).
- `_edge_vals`/`P_m_poly` assert integer endpoints and integer coefficients; they raise at m=19,22,27 — do not use them
  there. The residue formula returns rationals whose denominator is exactly the sporadic prime.
- The sign of `P_m(-1)` is $(-1)^{m-1}$ not $(-1)^m$ (odd m flips it; caught by m=3 giving $-4752$ not $+4752$).
- The "smallest odd prime not dividing $D_m$" at m=27 is **23** (not 29): $D_{27}$ skips 23 even though $D_{19}$ already
  skips 29 — each anomaly has its *own* smallest missing odd prime, do not reuse the previous one.

*Sources: `numerics/ch_numPm_families_2026-12-04.py`; input closed form `notes/NOTE_fusscatalan_struct_2026-12-03.md`,
`notes/NOTE_fusscatalan_padic_2026-12-04.md`.*

### Session Results 2026-12-04 (wave #2, consolidated): derivative tower, Theta_*, relative-Gonek, Borel uniformity, Choi p≤523

Five parallel research subagents (plus S8 = num_m/P_m, logged separately above) closed the residuals of the
2026-12-04 wave. All deterministic (mpmath dps 40–80 + exact `Fraction`/modular), no `nsimplify`/`identify`,
PSLQ only with dps-stability, **no RH claims**. Notes in `notes/`, scripts in `numerics/`. Nothing committed.

**1 — derivative tower ζ_*'(3/2−m) — Problem 14.43 CLOSED at high precision `[twierdzenie+numeryka]` + `[negatywne]`.**
`note:NOTE_zetastar_deriv_highprec_2026-12-04` + `ch_zetastar_deriv_highprec_2026-12-04.py`. The 12-digit cap was
purely the `J=m+2` recombination giving an `N^{-3.5}` residual tail; taking J large (36–44) makes
`e_J(n)=O(n^{-(J+1)})` and collapses the tail to ~1e−54..1e−76. **Achieved 55–70 digits** for m=2..8.
**Off-by-one corrected:** the old anchor `0.005794860978…` is ζ_*'(−9/2) (m=6), not m=5; the true ζ_*'(−7/2)
[m=5] is `0.0123460392932…`. **PSLQ verdict `[negatywne]`:** vectors differ at dps 40 vs 60 and the residual
*plateaus* (~1e−46) — ζ_*'(3/2−m) is **transcendental** over {1, γ, log 2π, ζ(3),…,ζ(13)}, in contrast to the
rational *value* side ζ_*(3/2−m) ∈ √(2π)·ℚ. Closes the earlier "PSLQ infeasible" reading as a genuine negative.

**2 — Θ_* sharpening — `[twierdzenie+numeryka]`, Θ_* = σ₀.** `note:NOTE_zetastar_Theta_2026-12-04` +
`ch_zetastar_Theta_2026-12-04.py`. Sharp bracket **1.032619478355876 ≤ Θ_* < 1.0868070975**, decisive verdict
**Θ_* = σ₀ = 1.032619478355876** (the torus search does *not* beat σ₀). **Key correction:** the earlier "Liouville
is not the Re-minimizer" hint was about Re F_θ alone; a zero needs Re **and** Im = 0, so the right object is the
**complex** |F_θ|. Local-min theorem: at Liouville ∂F/∂θ_p = i·g_p is purely imaginary with closed form
G_p = −[p^−σ/(1+p^−σ)]·ζ(2σ)/ζ(σ) (g₂ = −0.0062 ≠ 0), so |F_θ|² = F_λ² + (Σg_pδθ_p)² + O(δθ³) is a strict local
min; multi-start Nelder–Mead (primes ≤199, n closed by zeta-ratio tail) gives **min|F_θ| = F_λ exactly** (ratio
1.000) at all six σ — no competing basin. Residual `[otwarte]`: promoting the truncated-torus finding to a
rigorous global min on the full solenoid = the rank-ℵ₀ incommensurability wall shared with Dirichlet min-modulus.

**3 — relative-Gonek G_rel — `[twierdzenie]` classification + `[numeryka]` favorable, `[otwarte]` as theorem.**
`note:NOTE_relative_gonek_2026-12-04` + `ch_relative_gonek_2026-12-04.py`. Clean statement: there exist c, T₀ such
that for every zero ρ=1/2+iγ (γ>T₀), |ζ'(ρ)| ≥ c·Δ_min(ρ), with Δ_min the **mutual nearest-neighbour** gap (the only
non-vacuous choice — a far-gap convention trivially fails at Lehmer pairs). **New (not implied):** stronger than
average Sharp-Gonek/HKO (J₋₁~3T/π³ cannot detect a sparse flat zero), *not* implied by the small-gap⇒small-derivative
folklore (that's the reverse), compatible with Gonek's |ζ'|⁻¹ ≫ γ^{1/3−ε} Ω-remark. Empirics (798 zeros, γ≤1186):
windowed min|a| (=|ζ'|/Δ_min) **monotone rising 0.29→2.06** (no drift to 0); corr(log|ζ'|,logΔ_min)=0.50;
Lehmer pairs safe (|a|_min=11.0, 6.9); **no γ^{−1/3} decay** (min|a|·γ^{1/3} → ~10³); J₋₁/T=0.0904 vs 3/π³=0.0968.
No RH conclusion (statistic of ζ' alone).

**4 — Borel uniformity to n=1 — the single `[otwarte]` of H-bridge closeout CLOSED positively.**
`note:NOTE_borel_uniformity_2026-12-04` + `ch_borel_uniformity_2026-12-04.py`. The hypothesis "only leading Borel
singularity of t₂(w)=−w−log(1−w) is ±2πi, uniformly to n=1" splits and both clauses hold:
(i) **lattice uniformity** — pointwise |f_m|≤|f_1| (trivial theorem, no positivity on r), ratio |T_m/T_1|≤m^{−x}
numerical, saturating to 0.4017 / 0.2301 / 0.1536 at x=0 (m=2,3,4); (ii) **spacing law survives all Watson
corrections** — every j≥2 correction is O(n⁻²) (none O(n⁻¹); the slip-risk was wrong), so the leading constants
2/3 and 2/27 are exact for the full waveform; renormalised O(n⁻²) coefficient ≈0.315 (not the 2-term 0.0044).
The >1/2→2/3 spacing law is now self-contained on the Borel pair, *without* Conjecture C (whose Lemma A/B wiggles
are subleading and create no extra zeros).

**5 — Choi census extended to p≤523 — `[numeryka]` + `[negatywne]` indicator.**
`note:NOTE_choi_census_523_2026-12-04` + `ch_choi_census_523_2026-12-04.py` (+ merge/JSON). 7 new Choi-irregular in
(401,523]: **{409, 419, 421, 449, 461, 463, 503}** (p=421,449 double-drop). **Total 35 ≤ 523.** Overlap (97 primes)
Kummer=29 / Nemes=56 / Choi=35, every pair intersection at the independence null (Choi∩Kummer=10 vs 10.46;
Choi∩Nemes=21 vs 20.2). Exclusively-Choi +1 (**419**), triple Kummer∩Nemes∩Choi +3 (**421, 461, 463**).
**No unified valuation indicator** `[negatywne]`: Choi ⊄ Kummer∪Nemes (10 exclusively-Choi), no single p|C[s]
criterion, within Choi∩Kummer the Kummer index k and Choi drop m* are uncoupled — four valuations on four
non-commuting Bell rings over 𝒢, independence confirmed to p=523.

**Traps (do not repeat, this wave).**
- Derivative: the tail cap is *purely* the J=m+2 recombination; raise J (e_J(n)=O(n^{-(J+1)})) before ever blaming
  the evaluator. The derivative is Σ(−log n)n^{−s}/Γ*(n) (termwise, valid in the half-plane), not a recombination.
- Θ_*: the right zero-object is the **complex** |F_θ| (Re **and** Im), never the Re-straddle alone — a Re-min below
  F_λ at Im≠0 is irrelevant. "onset k_c≠drop" trap is Choi's; here the analogue is: truncated-torus min is a LOWER
  probe, never a rigorous infimum.
- relative-Gonek: pin Δ as **mutual nearest-neighbour** gap (far-gap and one-sided conventions both fail at Lehmer);
  report min|a|·γ^{1/3} separately from min|a| (the former is the decisive anti-Gonek-decay column).
- Borel uniformity: the ratio ordering |T_m/T_1|≤m^{−x} is **numerical** (the triangle bound gives only a common
  upper bound), not a theorem — label it `[numeryka]`. Every j≥2 Watson correction is O(n⁻²) in c_n; do not expect
  O(n⁻¹) (the earlier slip-risk was wrong).
- Choi: **onset k_c=(p−3)/2 is a theorem, not the drop** — the first drop m*_choi lags it up to ~1.38× at large p
  (7.4× at small p), so K=260 would miss 6 of 7 new primes; K=360 is complete for p≤523 but "regular through 360"
  stays under-certified.

*Sources for this wave: `numerics/ch_zetastar_deriv_highprec_2026-12-04.py`,
`ch_zetastar_Theta_2026-12-04.py`, `ch_relative_gonek_2026-12-04.py`, `ch_borel_uniformity_2026-12-04.py`,
`ch_choi_census_523_2026-12-04.py` (+ merge/JSON); notes `NOTE_*_2026-12-04.md` (five + S8).*

### Session Results 2026-12-05: the conjecture $\min\mathrm{pf}(O_m)\to\infty$ reduced to a numerator-Lucas criterion (exact to m≤80)

Deliverables: `numerics/ch_Om_minpf_2026-12-05.py` (tabulation $O_m$ to $m\le80$ + four-family comparison),
`ch_Om_numprop_probe{,2,3}_2026-12-05.py` (mod-$p$ numerator-event propagation), `notes/NOTE_Om_minpf_2026-12-05.md`.
Exact `Fraction`/sympy only (`factorint`, `primerange`, reversion of the injective $t_\infty$); no float, no
`nsimplify`/`identify`/PSLQ, no RH claim (zeta-free arithmetic). Nothing committed (held for the author's "go").

**Question.** Does the odd part $O_m=\mathrm{num}_m/2^{m+1}$ (leading coeff of the Fuss–Catalan reversion polynomial
$P_m(d)$ at $d\to\infty$) have no small prime factors: $\min\mathrm{pf}(O_m)\to\infty$? Equivalently no prime $p\le m-1$
divides $O_m$.

**Verdict `[twierdzenie]`(finite) + `[redukcja]`(Lucas) + `[numeryka]`.**

1. **$m\le80$:** $\gcd(O_m,(m-1)!)=1$ for **every** $m=2..80$ (direct trial division, exact), i.e.
   $\min\mathrm{pf}(O_m)>m-1$. Tightest ratio $\min\mathrm{pf}/m=1.578$ at $m=64$ ($p=101$); global min $=23$ at $m=6$;
   many $O_m$ are large composites with no factor $\le10^6$. Anchors $E(2..5)$, $O_5=281$, $|O_6|=23\cdot227$ all PASS.
2. **Bridge `[twierdzenie]`:** $\operatorname{num}C[2m-1]=(-1)^mO_m$ ($m\ge3$), verified exactly to $m\le80$; hence
   $p\mid O_m\iff p\mid\operatorname{num}C[2m-1]\iff[u^{2m-1}]A(u)^{-m}\equiv0\pmod p$ (Lagrange–Bürmann, $A(u)=\tfrac{-2}{u^2}(u+\log(1-u))$,
   up to $p$-units).
3. **Numerator-propagation `[numeryka]` (the reduction):** For **all** $p\le200$ ($N_{\max}=900$), the set
   $\{n:p\mid\operatorname{num}C[n]\}$ shows **(a)** no event reaches $q\ge2$ (i.e. $n\ge2(p-2)$); every event is $n\le p-3$
   (small index) or a single $(p-2)$-shift; **(b)** every **odd** event $n=2m-1$ has $n\le2p-1$ (i.e. $m\le p$);
   **(c)** the only shifted odd event in all $p\le200$ is $p=101$, $n=127$ ($=28+(p-2)$, from an even small event $s=28$),
   giving $m=64$ — the already-recorded "lone numerator event $p=101,m=64$".
4. **$p\mid O_m\Rightarrow p$ Nemes-irregular `[twierdzenie]`:** small odd index $s=2m-1\le p-3$ makes $\operatorname{den}C[s]$ a
   $p$-unit, so $C[s]\equiv0\bmod p$ is a Nemes event with $m=(s+1)/2\le(p-2)/2<p$; the $q=1$ (shifted) case gives $m\le p$ too.
   Hence $\min\mathrm{pf}(O_m)>m-1$ in both cases. **Four-family census `[numeryka]`:** every small ($\le250$) $O_m$-prime
   ($m\le80$) is Nemes-irregular; subset only ($29,31,67,109,191,193$ Nemes-irregular but even-index, so absent from $O_m$).
   $O_m\cap\text{Kummer}=\{59,101,103,131,233\}$; $O_m\cap\text{Choi}=\{43,53,101,131,139,167,199,227,229,239,449\}$;
   $O_m\cap\operatorname{den}(D)=\{23,41,43,53,\dots,151\}$.

**Status:** the global conjecture $\min\mathrm{pf}(O_m)\to\infty$ **stays `[otwarte]`**, reduced to a single Frobenius/Cartier
no-non-acceleration identity for $A(u)=\tfrac{-2}{u^2}(u+\log(1-u))$ — that numerator events never reach $q\ge2$ (odd events
$n\ge2p+1$). Verified $p\le200$; not proven in general.

**Traps (do not repeat).**
- Reversion must invert the injective $t_\infty$ ($g=1/t_\infty$), never the non-injective $q$.
- Running-power bug: reading $h^{m-1}$ instead of $h^m$ gave even $O_3$ and a false $E(2)=+8/135$; multiply **before** reading
  $[w^{2m-1}]$, skipping $m<2$.
- `num_m % 2**(m+1) == 0` on **negative** numerators passes vacuously (Python modulo is non-negative); assert $O_m=\mathrm{num}_m//2^{m+1}$
  **and** $O_m\bmod2=1$.
- `sympy.factorint` hangs on ~50-digit composites — use bounded trial division to $10^6$ + `isprime`, mark the cofactor.
- `C[n] mod p = num C[n] mod p` is valid **only** for $n\le p-3$; read numerator events from `C[n].numerator % p` (Fraction), not a
  modular recurrence.
- `∩` breaks the cp1252 Windows console (UnicodeEncodeError) — use "AND"/ASCII in prints.
- Sign in the bridge is $(-1)^m$, not $O_m$; do not conflate $p\mid O_m$ (a Nemes **numerator** odd-index event) with mianownik drops,
  Kummer, or Choi valuations.

*Sources: `numerics/ch_Om_minpf_2026-12-05.py`, `ch_Om_numprop_probe{,2,3}_2026-12-05.py`; note
`notes/NOTE_Om_minpf_2026-12-05.md`.*

### Session Results 2026-12-05 (waves #3+#4): the Fuss–Catalan / sporadic-prime closure and the rank/hadamard/dichotomy bracket

Ten research subagents (two waves, dispatched in parallel). Notes `notes/NOTE_*_2026-12-05.md`, scripts
`numerics/ch*_2026-12-05.py`. All deterministic mpmath dps 40–80 + exact `Fraction`/sympy (modular `(v,u)` p-adic);
no `nsimplify`/`identify`; PSLQ only with the dps-stability test; **no RH claim anywhere**. Nothing committed
(held for the author's "go").

**Wave #3 (6 subagents).**
- **sporadic-allm — `[twierdzenie]` shell + `[numeryka]` law, full $P_m$ reconstruction.** The correct generalisation of
  "$P_m\in\mathbb Z[d]$ except one sporadic prime" (which held only for $m\le30$) is the **missing-prime-set law**:
  $$\operatorname{den}(P_m)=\prod_{\substack{p\ \text{odd}\\ p\le 2m+1\\ p\,\nmid\,D_m}}p,\qquad(\text{each survivor }v_p=1),$$
  so $P_m\in\mathbb Z[d]\iff$ every odd $p\le2m+1$ divides $D_m$. Progressive anomaly levels $m=19:29$, $22:31$, $27:23$,
  $53:43$, $58:41{\cdot}53$, $60:67{\cdot}103$, $64:101$, $71:59{\cdot}101$, $72:109{\cdot}139$; **$m=58,60,71,72$ are the first
  double-sporadic levels** (multi-sporadic, invisible to any endpoint-only check). Proven shell: $\operatorname{den}(P_m)$ divides
  $\operatorname{lcm}(2,\dots,2m+1)$ (no odd $p>2m+1$ can enter). One-sidedness `[twierdzenie]`: $P_m(1)$ carries **every**
  sporadic (its den = full missing set); $P_m(-1)$ carries sporadic $p$ **iff $p>m$** (from the $2^m m!$ prefactor); the $m=71$
  row ($59\le m$ one-sided, $101>m$ two-sided) is the clean separator. Source `NOTE_sporadic_allm_2026-12-05.md`.
- **Om-tree-bridge — `[twierdzenie]`.** $C[2m-1]=(-1)^m\,2\,O_m/((m-1)!\,D_m)$, so the numerator of $C[2m-1]$ is $(-1)^mO_m$
  ($m\ge3$; $N_2=-2$), and $E(m)=\mathrm{num}_m/D_m$ differs from $C[2m-1]$ by the explicit rational $(-1)^m2^m(m-1)!$. Valuation
  laws: $v_2(C[2m-1])=1-v_2((m-1)!)$; $v_p=v_p(O_m)-v_p(D_m)-v_p((m-1)!)$ (odd $p$), verified prime-by-prime. $\gcd(O_m,(m-1)!)=1$
  for $m\le40$. **$O_m$ non-D-finite** `[negatywne]` (no order≤4 recurrence; the master-action reversion has the infinite Borel
  lattice $\pm2\pi im$). Closed form for $O_m$ `[otwarte]`. Source `NOTE_Om_tree_bridge_2026-12-05.md`.
- **Pm-endpoint-rec — `[twierdzenie]` canonical diagonals + `[negatywne]` no closure.** $P_m(1)\leftrightarrow$ the Lambert-W/tree
  diagonal $[r^{-1}](r-\log(1+r))^{-m}/(1+r)^2$; $P_m(-1)\leftrightarrow$ a finite weighted sum of order-$(m+1)$ Cauchy–Stirling
  diagonal numbers ($S2_m=-\sum_{r=0}^{m-1}\tfrac{2r+2}{2r+3}a_{m-1-r}^{(m)}$, $a_n^{(m)}=[u^n]A(u)^{-(m+1)}$, $A(u)=-\tfrac{\log(1-u)}u$).
  Sign patterns period-4 with small transients (onset 19→20 for S1, 8→9 for S2 = saddle-dominance points). Neither sequence is
  hypergeometric nor P-recurrent (order≤4/deg≤5) `[negatywne]`; classical closed form `[otwarte]` (honest answer = the diagonal
  identification). Source `NOTE_Pm_endpoint_rec_2026-12-05.md`.
- **derivtower-field — `[twierdzenie]` disjointness (sharpens Problem 14.43 transcendence).** $\zeta_*'(\tfrac32-m)=\sum_{j\le J}r_j\zeta'(\tfrac32-m+j)-R_J(m)$
  ($r_j$ inverse-Stirling) — a ℚ-linear combination over the **half-integer** $\zeta'$ lattice $\{\zeta'(\pm\tfrac12),\zeta'(\pm\tfrac32),\dots\}$,
  never a Stieltjes constant. The Stieltjes ring (Laurent coeffs at $s=1$) is disjoint from the half-integer tower (the FE mixes only
  $s\leftrightarrow1-s$); the only reducible value is $\zeta'(\tfrac12)=\tfrac{\zeta(1/2)}2[\gamma+3\ln2+\ln\pi+\tfrac\pi2]$. PSLQ (dps 60 vs 80,
  target-coefficient printed, internal relations pruned): residual *plateaus* ~$10^{-60}$, vectors drift — **structural disjointness,
  not infeasibility**. Source `NOTE_derivtower_field_2026-12-05.md`.
- **zetastar-zeroinventory — `[twierdzenie+numeryka]` complete inventory, no third family.** Families A (real, 2/odd gap 1/even),
  B (Riemann-image, $\operatorname{Re}\in[0.528,0.555]$), C (Bohr/Liouville, $\operatorname{Re}\to\sigma_0=1.032619$); LEFT strip
  ($0<\operatorname{Re}<\tfrac12$), GAP strip ($0.55<\operatorname{Re}<1$), RIGHT strip ($1<\operatorname{Re}\le1.09$) all zero-free at moderate
  height (argument-principle winding 0, GAP via the clean $|\zeta|>1.34|R|$ bound). The $\zeta$ FE produces **no mirror**: $R$ has no FE
  and the pole set $\{1-j\}\cup\{0\text{ double}\}$ is one-sided. Source `NOTE_zetastar_zeroinventory_2026-12-05.md`.
- **dfin-dinf-dichotomy — `[twierdzenie]`.** Upper-branch $M_1^{(d)}=(d-1)(d\ln\tfrac d{d-1}-1)$ is **transcendental for every finite $d>1$**
  (Lindemann–Weierstrass, no Baker); rational $\tfrac12$ only at $d=\infty$. Mechanism (two readings): the outer pole $w=d$ exits to
  infinity (collapsing $\rho_d$ onto the autonomous cubic Riccati $\rho'=-\rho(1+\rho)^2$, which exists iff $d=\infty$), equivalently
  $\ln(a/(a-b))\to0$. Two-pole generalisation $t_{a,b}=a\log(1-\tfrac wa)-b\log(1-\tfrac wb)$ keeps $M_1^{(a,b)}$ transcendental for every
  finite rational $a>b>0$. $d\to\infty$ expansion $M_1^{(d)}=\tfrac12-\sum_{k\ge1}d^{-k}/((k+1)(k+2))$ is all-rational (transcendence carried
  entirely by the limit-wedge log). **No finite-$d$ interpolation family restores upper-branch rationality** `[negatywne]`.
  Source `NOTE_dfin_dinf_dichotomy_2026-12-05.md`.

**Wave #4 (4 subagents).**
- **sporadic-anatomy — `[twierdzenie]` one valuation law, two channels; 6901 resolved.** All sporadics obey ONE law:
  $p$ sporadic on $P_m(+1)$ $\iff$ $v_p(\operatorname{den}[w^{2m-1}]H^{-m})>v_p(D_m)+v_p((m-1)!)$ (the $-$ endpoint with $G^{-(m+1)}L$ and $m!$).
  Channel A (missing, $v_p(D_m)=0$): smallest odd $p\nmid D_m$ with $p\le2m+1$; two survivors multiply into the composite sporadics
  (41·53, 67·103, 59·101, 109·139). Channel B (surplus, $v_p(D_m)>0$): only on $P_m(+1)$, on the arithmetic progressions
  $m\equiv m_0(p)\pmod{p-2}$ (spacing **p−2**; first channel-B occurrence $m\approx46$). **[Erratum 2026-12-06]** the $m\le200$ census
  (`NOTE_sporadic_channelB_2026-12-06`) finds **12** channel-B primes $\{23,29,31,41,43,53,59,67,71,101,103,109\}$ — not only the three
  small ones; larger $p$ enter at larger $m$ ($m_0\approx97$–$179$). **The 6901=67·103 lead is a
  coincidence** `[negatywne]` (two independent missing primes of $D_{60}$, not a composite tied to the triple irregularity). Independence
  from Kummer/Nemes/Choi confirmed `[negatywne]` — the sporadic set is a **fifth additive layer**. Source `NOTE_sporadic_anatomy_2026-12-05.md`.
- **rank-bracket — `[twierdzenie]` the min-modulus jump is at rank 1→2.** Rank-1 (commensurable, solenoid/circle) has a finite
  fundamental domain ⇒ floor **attained** / inf=0 closed via CRT/interior-disk (`thm:cB`). Rank $r\ge2$ (incommensurable, dense in
  $\mathbb T^r$) has **no** fundamental domain ⇒ floor **approached only**, via simultaneous Diophantine approximation of $r-1$ log-ratios
  with defect $\lesssim d^{-1/(r-1)}$, gap $\lesssim d^{-2/(r-1)}$ (r=2 fitted $-1.99$; r=3 brute-scan suboptional $-0.88$ vs the predicted
  law). $\{\log p\}$ are ℚ-linearly independent by UFD (**no Baker**); commensurable rank $r\ge2$ is impossible. The wall is **already
  rank-2-hard**; $r\to\aleph_0$ adds only the loss of the absolute-convergence floor at $\sigma=\tfrac12$. Controlled optimal rate
  $c_r d^{-2/(r-1)}$ `[otwarte]` (brute scan not Dirichlet/LLL-optimal). Source `NOTE_rank_bracket_2026-12-05.md`.
- **hadamard-dichotomy — `[twierdzenie]` classification + single obstruction + defect↔C₁ independence.** The only non-entire factor
  in the whole scaled-Gamma family is the log-branch monomial $s^{s+1/2}$ at $s=0$. $\Phi(s),E(s),\zeta_*$ ADMIT a (possibly two-factor)
  Hadamard product; $Y_e,Y,Y_o,\varphi=2Q-1$ DO NOT (all carry $s^{s+1/2}$, $\varphi$ its own via $\gamma_{\rm lo}=s^{1+s}A(s)$).
  Sharpened branch-cancellation: in $Y_o=C_0(\Gamma_{\rm up}-\gamma_{\rm lo})$ the two branches cancel exactly
  ($C_0\,s^{1+s}=s^{1/2}e^s/\sqrt{2\pi}$), so $Y_o=gstar-2\sqrt{s}\,B(s)$ — the $-2s^2\ln s$ defect of $\varphi$ is internal to the
  split $\varphi=2Q-1$ and does **not** survive in $Y_o$. **The defect ($-2s^2\ln s$, UV $s\to0$ 2-jet) and $C_1=-\sqrt{2\pi}/3$ (IR
  $s\to\infty$ Stirling-deficit moment of $1/\Gamma^*$) are INDEPENDENT data** `[twierdzenie+numeryka]`. Source `NOTE_hadamard_dichotomy_2026-12-05.md`.
- **Om-minpf (already logged above as the 2026-12-05 entry).**

**Unified discovery (all ten notes).** The sporadic-denominator primes of $P_m$, the small-prime factors of $O_m$, and the $p-2$
periodicity (channel B + the lone shifted numerator event) are **ONE mechanism**: the Nemes/tree-irregular primes drop out of $D_m$
at their valuation drops and are *not refilled* into the numerator $O_m$. The single residual `[otwarte]` subsuming all of them is one
p-adic statement, the **Frobenius/Cartier no-non-acceleration identity** for $A(u)=-\tfrac2{u^2}(u+\log(1-u))$: that numerator events
never reach $q\ge2$ (odd events $n\ge2p+1$ / channel-B primes never re-enter and no $p\ge37$ enters). Verified $p\le200$, $m\le95$;
  **[Erratum 2026-12-06]** "no $p\ge37$ enters" is a **window artifact** — the $m\le200$ census shows $p\ge37$ *does* enter channel B.
unproven in general. (Also: rank-$r\ge2$ optimal Dirichlet/LLL descent rate; classification table + defect↔$C_1$ fact; see
`14_Open_Problems.md` §14.L.)

**Traps (do not repeat, this wave).**
- **$B_d(0)=\tfrac12$, not $1$**: inverting the $d$-symbolic carrier with constant term $1$ injects a spurious $2^{m-1}$ into every
  $\operatorname{den}(P_m)$.
- **Endpoint-only is blind to multiplicity**: $P_m(-1)$ misses all sporadics at $m=58$, and no endpoint reveals that $58,60,71,72$ carry two.
- Distinguish **missing** ($p\nmid D_m$, channel A) from **surplus** ($p\mid D_m$ but $v_p(\operatorname{den}c_1)>v_p(D_m)+v_p((m-1)!)$, channel B);
  a prime can be both at different $m$ (23 missing at 27, surplus at 48/69/90). The "smallest $p\nmid D_m$" rule is channel-A only.
- The bridge comparison needs the $(-1)^m$ sign; omitting it fake-reports MISMATCH at odd $m$. `factorint` hangs on ~50-digit $O_m$
  (bounded trial division, mark composite cofactor). `num_m % 2**(m+1)==0` passes vacuously on negative numerators (assert odd part).
- Reversion must invert the injective $t_d$/$t_\infty$ (never the non-injective $q(p)=p\coth p-1$). `E(m)=2S(-m)` is analytic continuation.
- **PSLQ target-coefficient must be printed** (a relation among basis elements has target coefficient 0 and reads as spurious closure);
  extended Stieltjes bases are heavily redundant ($\gamma_0(a)=-\psi(a)\in\mathbb Q[\gamma,\{\ln p\},\pi]$, $\psi''(1/2)=-14\zeta(3)$) — prune first.
- Rank conflation: the $c_B$ object is rank-1 (spectrum $\{1/n\}$, solenoid, periodic truncations); the tree/Dirichlet objects are
  rank-$\aleph_0$ (spectrum $\{\ln n\}$); commensurable rank $\ge2$ does not exist.
- $C_1$ head integral converges at $v=0$; starting at $1e{-}12$ silently drops $-2\sqrt{1e{-}12}$ (a $2\cdot10^{-6}$ artefact).
- `mp.zeta(s,a)` is Hurwitz (derivative `mp.zeta(s, derivative=1)`); `mp.mpf(Fraction)` raises; `mpf` needs `mp.nstr`.

*Sources: `numerics/ch_{sporadic_final,sporadic_sweep,sporadic_law,sporadic_onesided,sporadic_multiple,sporadic_probe,sporadic_ratio,
sporadic_anatomy,sporadic_vp,sporadic_missing_fast,Om_tree_bridge,Pm_endpoint_rec,derivtower_field,zetastar_zeroinventory,
dfin_dinf_dichotomy,rank_bracket,hadamard_dichotomy}_2026-12-05.py`;
notes `NOTE_{sporadic_allm,sporadic_anatomy,Om_minpf,Om_tree_bridge,Pm_endpoint_rec,derivtower_field,zetastar_zeroinventory,
dfin_dinf_dichotomy,rank_bracket,hadamard_dichotomy}_2026-12-05.md`.*

### Session Results 2026-12-04: product-log-lift wave — 6 subagents close the odd-sector analogue of the user's two-sided identity

Six parallel research subagents (R1+R2, P1, P2, R3+R6, R4, R7+P3) closed the "find the $Y_o$ analogue of the
ProductLog/$Y_e$ identity" plan. Notes in `notes/`, scripts in `numerics/`. All deterministic mpmath dps 40–55 +
exact `Fraction`; no `nsimplify`/`identify`; PSLQ only with dps-stability; no RH claims. Nothing committed.

**R1/R2 (odd two-sided Laplace) — `NOTE_R1R2_odd_laplace`.** R1 `[negatywne]`: the hypothesized symmetrized cut kernel
$\tfrac12(\tfrac{W_0}{1+W_0}+\tfrac{W_{-1}}{1+W_{-1}})$ **diverges** two-sidedly ($W_{-1}/(1+W_{-1})\to1$, kernel $\to\tfrac12$).
R2 `[twierdzenie+numeryka]` (1.33e-14): the ONE-sided Laplace of the branch-sum density closes cleanly,
$\mathcal L[\rho_{\rm odd}](s)=e^s s^{-s}\Gamma(s)(2Q(1+s,s)-1)=\sqrt{2\pi/s}\,Y_o(1/s)$, with even companion
$\mathcal L[\rho_{\rm even}]=e^s s^{-s}\Gamma(s)=\sqrt{2\pi/s}\,Y_e(1/s)$. **Structural correction:** the even/odd
discriminator is NOT $\sin$ vs $\cos$ (the hypothesized $\cos(\pi s)$ never appears) but *two-sided* (reflection factor
$\sin\pi s$ → $Y_e(-1/s)$, $\Gamma(1-s)$) vs *one-sided* (factor 1 → $Y_{e,o}(1/s)$, $\Gamma(s)$).

**P1 (flattening measure) — `NOTE_P1_flattening`.** `[twierdzenie]` $d\mu=q'(p)dp=dq(p)$ is a **differential tautology**
(no content, unlike the even sector where flatness means the real inverse-Jacobian $W/(1+W)$); the flat variable's inverse
is a generalized coth-Lambert $q(p)=w\iff p=(w+1)\tanh p$ with rational reversion $p^2(w)=3w+\tfrac35w^2+\tfrac{12}{175}w^3-\tfrac{432}{336875}w^5+\cdots$.
Both kernels are (anti)symmetrizations of the SAME $W/(1+W)$ ($\rho_{\rm even}$=difference, $\rho_{\rm odd}$=sum), verified 1e-61.

**P2 (elementarity / depth) — `NOTE_P2_elementarity`.** `[twierdzenie]` $X=\mathcal G^{-1}=(W_0-W_{-1})/2$ is not "one
elementary + one $W$"; the depth is exactly 1 (everything odd is elementary in the single master inverse $X$, closure
$\mathbb C(z,X)$, tree absorbed). `[twierdzenie+numeryka]` **mechanism correction:** the Puiseux coefficients CONVERGE
geometrically ($|C[n]|^{1/k}\to1/(4\pi)$, radius $2\pi$) — non-D-finiteness is the infinite sheet set, NOT a divergent series;
GeVrey-1 divergence belongs to the half-zeta ladder (different object).

**R3/R6 (HypergeometricU + tetrahedron) — `NOTE_R3R6_hyperU_tetra`.** R3 `[twierdzenie+numeryka]`: $Y_o$ is the $a=0$
logarithmic member of the confluent family $U(1-a,1-a,w)=e^w\Gamma(a,w)$ ($U(1,1,w)=e^wE_1(w)$), flanked by even members
$a=\pm\tfrac12$; residuals ≤1e-41. R6 `[twierdzenie+numeryka]`: tetrahedron $E=\mathcal G^{-1}$, $O=-q\circ\mathcal G^{-1}=-G_o^{-1}$,
$W_0=E+O-1$, $W_{-1}=O-E-1$; higher branches on the imaginary axis; pure-Bernoulli $\mathcal G$ reproduced.
**Constant inventory `[twierdzenie]`: no new constant** — all reduce to $\{\sqrt\pi,B_{2m},\mathbb Q,\gamma,\log,e,\pi\}$.

**R4 (higher branches) — `NOTE_R4_higher_branches`.** `[twierdzenie]` universal branch formula $W_k=-p(\coth p-1)$, $z=G(p)$,
$p_k\in\{\pm X,\pm iy_k\}$; split with CONSTANT coefficients $(a_k,b_k,c_k)=(1,1,-1)$ for every $k$ (branch-local
$E_k=p_k$, $O_k=1-p_k\coth p_k$); $W_k=\overline{W_{-k-1}}$; $W_k/(1+W_k)=-\partial_z W_k$. `[numeryka]/[otwarte]` higher-branch
Laplace transforms are purely imaginary, no exponential decay in $k$; phase $y_k\to2\pi k+\tfrac\pi2$.

**R7/P3 ($D_x$ form + growth trans-series) — `NOTE_R7P3_dx_growth`.** $D_x$-identity CONVERGENT without continuation
(IBP shifts the strip), verified non-circularly 1e-50 (odd)/1e-18..1e-30 (even). Growth is $(\log x)^2/(4\pi)$, NOT
$(\log x)^{3/2}$; trans-series at $x=-1$ of type $\varepsilon\log\varepsilon$ with coefficient $-\tfrac2{3\pi}$ (two
independent probes). **$E(m)$ is not factorial** — $(m-1)!2^m$ cancels $C[2m-1]\sim m(4\pi)^{-m}$.

**Traps (do not repeat, this wave).**
- Doubly-shifted `findroot` (branches) returns the wrong $y_k$ — the formula was right, the seed was not.
- `mp.findroot` on complex `Gact(mpc(0,y))` returns `mpc` (TypeError on `mpf`); solve the real $G_e(y/\pi)=-z$.
- Akiyama–Tanigawa Bernoulli must loop `range(n+1)` (not `n+2`).
- `mp.diff` breaks below 1e-4 on the $\sqrt{\varepsilon\log\varepsilon}$ singularity — quote convergence, not a spurious "0.20".
- `mp.mpf(Fraction)` raises; `mp.zeta(s,a)` is Hurwitz; `mp.hyperu` has cut $\operatorname{Re}w\le0$ (probe $w>0$).

*Sources: `numerics/ch_{R1R2_odd_laplace,P1_flattening,P2_elementarity,R3R6_hyperU_tetra,R4_higher_branches,R7P3_dx_growth}_2026-12-04.py`;
note plan `notes/NOTE_productlog_lift_plan_2026-12-04.md` (section 8 = consolidated wave results).*

**Deferred long-term tasks (not yet dispatched):** R5 ($\mathcal X$ as "third" object), R8 (zeta-zero law without
sign-regularity), P4 (fourth rationality proof), P5 (p-adic), P6 (higher log variations), P7 ($s\leftrightarrow1-s$ symmetry),
P8 (median analogue), N5/N6.

### Session Results 2026-12-04 (wave #2, consolidated): the 7 deferred tasks close the lift — fully saturated, dominantly negative

Seven parallel subagents (R5, R8, P4, P5, P6, P7, P8) closed the deferred wave; notes `notes/NOTE_{R5_Xmaster,
R8_zerolaw_borel,P4_rationality,P5_padic_lift,P6_higherlog,P7_symmetry,P8_median}_2026-12-04.md`, scripts in `numerics/`.
Deterministic mpmath dps 40–70 + exact `Fraction`/sympy; no `nsimplify`/`identify`; PSLQ only with dps-stability; no RH
claims. Nothing committed. Consolidation in `NOTE_productlog_lift_plan_2026-12-04.md` §9.

**R5 (pure master-inverse $\mathcal X$) — `[twierdzenie]` = re-labelling, `[negatywne]` = no new object.** $\mathcal X=\mathcal G^{-1}=(W_0-W_{-1})/2$
(to $5.7\cdot10^{-52}$), $\mathcal X'=\tfrac12\rho_{\rm even}$; Laplace $\mathcal L[\mathcal X](s)=\sqrt{\pi/2}\,s^{-3/2}\Gamma^*(s)=\tfrac12 e^s s^{-s-2}\Gamma(s+1)$
(1e-50) = $\tfrac1{2s}\times$ the $\rho_{\rm even}$ identity, no $\sin(\pi s)/\Gamma(1-s)$, depth 1. $\limsup|C[2k]|^{1/k}\to1/4\pi$; $\mathcal X$ pure-imaginary on $z<0$ → no two-sided Laplace.

**R8 (zeta-zero law without sign-regularity) — `[twierdzenie]` carrier re-sourcing, `[negatywne]` not self-contained.** The $\pm2\pi i$ pair of
$t_2=-w-\log(1-w)$ IS the radius-$2\pi$ singularity of both odd-lift convolution factors (A = Stirling/$W$, B = Hurwitz). The bridge
samples $\zeta_*$ only at half-INTEGERS $s=\tfrac32-m$, the Laplace lives on $\operatorname{Re}s>0$; reaching the in-gap zeros = the identical
branch-cut sum (Thm ZS.6). Verified bridge $[z^m]G_o^{-1}=(-1)^m\zeta_*(\tfrac32-m)/(\sqrt{2\pi}m!)$; $m=1$: $\zeta_*(\tfrac12)=-\tfrac23\sqrt{2\pi}$, $C[1]=+\tfrac23$.

**P4 (fourth rationality proof) — `[negatywne]` = repackaging.** Odd-Laplace = Nemes-odd series × median factor $2Q_{\rm up}(1{+}s,s)-1$
= Ramanujan's $Q$-function; coefficients $E(m)/2$, rationality rests on Entry 48 = $G_o^{-1}=q\circ\mathcal G^{-1}$ = proof 3. **Sign
correction: $E(3)=-16/2835$** (not $+$; $C[5]=+1/2835$). Half-zeta bridge = continuation only (term $\sim n^{-s}$; naive $m=2$ sum grows $\sim\tfrac23N^{3/2}$).

**P5 (p-adic) — verdict (b) reproduces Nemes-odd, no new handle.** Route equivalence master-reversion $\equiv$ tree (exact). **Denominator
ladder is von Staudt–Clausen `[twierdzenie]`:** for $p\ge5$, $p$ enters $D_m=\operatorname{den}E(m)$ at $m=(p-1)/2$; drop set = all odd primes;
no denominator irregularity. **Real irregularity is in the numerator** — $p\mid\operatorname{num}C[2m-1]\iff$ Nemes-odd (14 primes ≤200, zero exclusive).
Frobenius/Cartier residual not more transparent in master-action variable.

**P6 (higher log-variations) — CLOSE, no new $\Xi_k$ constants.** Factorisation $\log^m(1+z)=m!\sum_{N\ge m}\frac{s(N,m)}{N!}z^N$ ⟹
$M_m(x)=m!\sum\frac{s(N,m)}{N!}K(N)x^N$ with one kernel $K(N)$ per carrier (master-odd $\sqrt{\pi/(2N)}Y_o(1/N)$; tree $-W_0(-e^{-1-N})$; Bose digamma).
Exponential kernel factorises completely → nothing two-point at any $m$. Traps: signed Stirling $s(n,m)=(-1)^{n-m}|s|$; `mp.zeta(0,derivative=k)` is $\zeta^{(k)}(0)$, use `mp.stieltjes(k)`.

**P7 ($s\leftrightarrow1-s$ symmetry) — `[twierdzenie]` $H_0$ sector-preserving, `[negatywne]` even↔odd not an operator.** $H_0$ realizes
$z\leftrightarrow1/z$ but PRESERVES sector ($\mathcal L[H_0\rho_{\rm even}]=\sqrt{2\pi/s}Y_e(1/s)$, 1e-50). Ratio $Y_o(1/s)/Y_e(1/s)$ runs $0.86\to0.17$
→ no constant $c$ with $\rho_{\rm odd}=cH_0[\rho_{\rm even}]$; transfer $g(s)=2Q(1{+}s,s)-1$ non-reflection-symmetric, one-way. Pointwise involution
$T[\rho]=2b-\rho$ closes both directions (1e-50), carries only $\Gamma(s)$.

**P8 (median analogue) — `[negatywne]` = re-statement.** $Y_e(-1/z)Y_o(1/z)=2Q(1{+}z,z)-1$ is a definitional collapse ($\Gamma^*$ cancels, 1e-42);
dictionary $\mathcal L[\rho_{\rm odd}]=\tfrac2s(1-\theta_s)$. Poisson reading = classical Poisson–Gamma duality. Bonus `[twierdzenie]` self-contained
two-endpoint proof: $\rho_{\rm odd}(0)=\tfrac43$, $\rho_{\rm odd}(\infty)=1\Rightarrow\theta_0=\tfrac12$, $\theta_s\to\tfrac13$. **Trap (corrects ground-truth):
`mp.gammainc(a,z,regularized=True)` (TWO-arg) is the UPPER $Q$, not lower $P$** — swap flips $(2Q-1)\mapsto-(2Q-1)$.

**Synthesis.** Waves #1+#2 cover ALL of R1–R8/P1–P8/N1–N6. The product-log lift is **fully saturated**: it decomposes into the
$C_0$-scaled Gamma + branch (anti)symmetrization + tree/median/Nemes-odd. No route yields a new constant (reduction to
$\{\sqrt\pi,B_{2m},\mathbb Q,\gamma,\log,e,\pi\}$), a new object ($\mathcal X$ = antiderivative), a fourth rationality proof ($Q$-function re-packaging),
a new p-adic family (Nemes-odd + von Staudt), a new zero-law proof (carrier re-sourcing), an even↔odd exchange operator (pointwise), or a new
median theorem (re-statement). Valuable as a *negative* sanity-check of the hand's limit.

**Traps (do not repeat, this wave).**
- `mp.gammainc(a, z, regularized=True)` two-ARG is UPPER $Q$; the swap corrupts final-value bound while the tautological product-check "passes".
- $E(3)=-16/2835$ (sign: $C[5]=+1/2835$ forces minus); $C[1]=+\tfrac23$ (stale "$-2/3$" only in a non-executed script comment).
- signed Stirling $s(n,m)=(-1)^{n-m}|s(n,m)|$; Stieltjes generator is `mp.stieltjes(k)`, NOT `mp.zeta(0,derivative=k)`.

*Sources: `numerics/ch_{R5_Xmaster,R8_zerolaw_borel,P4_rationality,P5_padic_lift,P6_higherlog,P7_symmetry,P8_median}_2026-12-04.py`;
plan note `notes/NOTE_productlog_lift_plan_2026-12-04.md` §9.*

### Session Results 2026-12-04 (wave #3, consolidated): six open fronts close the lift both ways — F1–F6

Six parallel subagents (F1–F6) attacked the *genuinely open* remnants that the lift's saturation exposed — not more
re-labelling. Notes `notes/NOTE_{frob_cartier,Om_closedform,rank_optimal_rate,higher_branch_laplace,Rn_remnant,
lift_completeness}_2026-12-04.md` (+ `NOTE_rank_optimal_rate_2026-12-06.md`), scripts in `numerics/`. Deterministic
mpmath dps 40–50 + exact `Fraction`/sympy; no `nsimplify`/`identify`; PSLQ only with dps-stability; no RH claims.
Nothing committed. Consolidation in `NOTE_productlog_lift_plan_2026-12-04.md` §10.

**F1 (Frobenius/Cartier no-non-acceleration) — `[twierdzenie]` = p-typic decomposition + `p=2`; uniform hypothesis `[otwarte]`.** Lagrange–Bürmann
bridge pinned exactly (fixed log-series index factor $(n-k)$): $C[s]=(-1)^s[u^s]A(u)^{-(s+1)/2}$ to $s\le24$. Cartier/Witt p-typic
decomposition: $v_p(a_n)=-v_p(n+2)$, $a_n=\tfrac2{n+2}$ — the p-adic pole of $A(u)=-\tfrac2{u^2}(u+\log(1-u))$ sits precisely on
degrees $n\equiv-2\pmod p$ with weight $v_p(n+2)$; Frobenius shift gives period $(p-2)$ in $[u^n]A^{-x}$. $p=2$ law
$v_2(\operatorname{num}_m)=m+1$ proven. Census ($p\le500$, $n\le1200$, 87 events / 53 primes): **0 events with $q\ge2$**, 0 odd
violations $n\le2p-1$, $v_p=1$ everywhere; the lone shifted event $p=101$, $n=127=28+(101-2)$ is **sporadic** (only 1/86 small
events propagate by $+(p-2)$). Uniform hypothesis reduces to the single identity
$\operatorname{num}([u^n]A^{-(n+1)/2})\not\equiv0\bmod p\ \forall n\ge2p-4$; **sporadicity rules out the Frobenius-periodicity route** — the
only honest lever is a nontrivial p-adic valuation bound on the binomial coefficient $A^{-x}$.

**F2 ($O_m$ closed form) — `[twierdzenie]` = classical identification (overturns the "open" framing), non-D-finiteness stands.** $O_m$ is NOT new:
$O_m=(-1)^m\,\text{A264150}(m-1)=\text{A260306}(m-1)/(-1)^{m+1}2^m$ (Ramanujan $\theta$-coefficient numerator = SGGS numerator), EGF
$O_m=\tfrac{D_m}{2^m}(-1)^{m+1}m!\,[x^m]\log\tfrac{\sinh f}{f}|_{f=\mathcal G^{-1}(x)}$. No finite holonomic/elementary/pFq/Hurwitz
expression (infinite Borel lattice $\pm2\pi im$); the "closed form" is an identification + master-action EGF repackaging.

**F3 (rank-$\ge2$ descent rate) — `[twierdzenie]+[numeryka]` exponent sharp, constant non-universal.** Simultaneous Diophantine approximation of
$m=r-1$ ratios $\log p/\log2$: Dirichlet gives $\varepsilon\sim q^{-1/(r-1)}$, badly-approximable vectors (Perron–Davenport) give the SAME lower
order, LLL realizes but does not improve (Mahler). Measured $r=2\to-2.06$, $r=3\to-1.17$, $r=4\to-0.75$; the "$-0.88$" (r=3 brute) is a
short-window artefact. The constant $c_r$ is **NOT** a universal number ($c_r/M_P\in[0.012,0.41]$, fluctuating $\liminf/\limsup$); the only clean
prefactor is Dirichlet's upper bound $M_P$. `[otwarte]`: whether $\log p/\log2$ is badly approximable (Littlewood-adjacent).

**F4 (higher-branch Laplace) — `[twierdzenie]` closed form + $1/k$ power law, no new constants.** $L_k(s)=2\pi i\int_{2k}^{t_0^{(k)}}e^{sG_e(t)}dt$
(purely imaginary; exponent of the even generator $G_e$). Root asymptotics (derived, all in $\mathbb Q[\pi,\log]$):
$y_k(z)=(2k+\tfrac12)\pi-\tfrac{A}{Y}+\tfrac{A^3/3-\tfrac32A^2+A}{Y^3}+O(Y^{-4}\log^4Y)$, $A=1+z+\log Y$ — **no $O(1/Y^2)$ term** (algebraic
correction of the first attempt). $L_k\sim i/(\pi s k)$: algebraic $1/k$ decay, $\sum_kL_k$ diverges harmonically. `[negatywne]` non-closure (contour
shift, not phase), but no new constants ($G_e$ coefficients are known Bernoulli/tree data).

**F5 ($R_n(s)$ remnant) — `[twierdzenie]` closed form via variation of constants.** $R_n(s)=2(-1)^n n[(s+1)_{n-1}-\sum_{m=1}^{n-1}\tfrac{s^m(s+m+1)_{n-1-m}}{m(m+1)}]$,
exact sympy to $n\le12$; anchors $R_n(0)=2(-1)^n n!$, leading coeff $2(-1)^n$. Homogeneous EGF $-\tfrac{2t}{(1+t)^{s+1}}$ (binomial/Stirling), full
EGF NOT elementary (integrating factor $t^s e^{1/t}$ preserves $\log(1-st)$) — $R_n$ is the polynomially-frozen divergent half-zeta ladder.
Bernoulli verdict negative.

**F6 (lift completeness theorem) — TW-K, "no new constant" upgraded to a classical-reducible theorem.** (i) depth exactly 1 in $\mathbb C(z,X)$;
(ii) parity = the discriminator of ONE phase's factorization (two-sided→$\sin(\pi s)$ vs one-sided→factor $1$; the $\sin/\cos$ hypothesis is FALSE);
(iii) closed constant set $\{\sqrt\pi,B_{2m},\mathbb Q,\gamma,\log,e,\pi\}$; (iv) positive conclusion-map: the open worlds (min-modulus
rank-$\aleph_0$, Gonek, Frobenius/Cartier) are INDEPENDENT of the lift. Reductions: Hölder 1887 (Γ the only non-elementary),
Kolchin confluent layer $U(1,1,w)=e^wE_1(w)$ (= exactly $\{\gamma,\log,e,\pi\}$), monodromy of D-finite functions (infinite sheet set $X$
⇒ no linear ODE ⇒ no channel for a new constant).

**Synthesis.** The lift is now closed **from both sides** — formally (TW-K) and by exhaustion (R1–R8/P1–P8). The true front moved UP:
to the single p-adic Frobenius/Cartier identity (F1), the non-universality of the Diophantine constant $c_r$ (F3), and the lift-independent
min-modulus/Gonek walls. **The entire lift contributes no new constant and no new object — exactly what the sanity-check was supposed to show.**

**Traps (do not repeat, this wave).**
- F1: the Lagrange bridge log-series recurrence needs factor $(n-k)$ (with $k$ it breaks from $s=3$); the shift $+(p-2)$ is SPORADIC
  (not periodic) — do not hunt a Frobenius-periodicity proof; distinguś "missing" vs "surplus" ($p\mid D_m$ but $v_p(\operatorname{den}c_1)>v_p(D_m)+v_p((m-1)!)$).
- F2: OEIS-head transcription had sign errors at $n\ge15$ and index off-by-one $m=n+1\to n+2$ (b-file starts at $n=1$ = $m=2$).
- F4: the full-interval $[2\pi k,y_0]$ integral explodes for large $k$ (cot-pole flips the log at $\sin\to0^-$); use `L_k(..., eps=1e-8)`.
- F5: EGF test must compare against the HOMOGENEOUS part (full-$R_n$ comparison falsely returns `False`); import `binomial`/`RisingFactorial`
  (not `binom`/`risingfactorial`); in f-strings write `R_n^(h)` without braces (they'd parse as `{h}`).
- F3: report defect vs gap separately; $c_r/M_P$ is a fluctuating $\liminf/\limsup$, not a point.
- F1/p-adic: `num_m % 2**(m+1)==0` passes vacuously on negative numerators (assert $O_m\bmod2=1$); $C[n]\bmod p$ valid only $n\le p-3$.

*Sources: `numerics/ch_{frob_cartier,Om_closedform,rank_optimal_rate,rank_descent_const,higher_branch_laplace,Rn_remnant,
lift_completeness}_2026-12-04.py` (+ `rank_optimal_rate_2026-12-06.py`); notes §10 of `NOTE_productlog_lift_plan_2026-12-04.md`.*

### Session Results 2026-12-06: wave A–F — p-adic no-acceleration tower, sharp rank-2 descent, OEIS identification of $O_m$ (append-only, parallel to waves #2/#3)

Six parallel subagents (A–F) attacked the *residual* `[otwarte]`/`[numeryka]` items of `14_Open_Problems.md` §14.L.
This entry is a **separate consolidation** — it documents my A–F/K1–K6 waves and does **not** touch, dedupe, or edit
the external waves #2/#3 entries above. All deterministic (exact `Fraction`/sympy for p-adic; mpmath dps 60 for
transcendence cross-checks), no `nsimplify`/`identify`, PSLQ only with dps-stability + printed target coefficient,
**no RH claim**. Notes `notes/NOTE_{noacceleration,rank_optimal_rate,numprop_extended,Om_closedform,Pm_onset,
zetastar_deriv_transcendence}_2026-12-06.md`; scripts `numerics/ch_*_2026-12-06.py`.

**A (no-acceleration) — `[twierdzenie]` L1–L4 + 3 negatives, residual `[otwarte]`.** The Frobenius/Cartier
no-non-acceleration identity for $A(u)=-\tfrac2{u^2}(u+\log(1-u))=\sum_n\tfrac2{n+2}u^n$ is reduced to a clean tower:
L1 $C[2m-1]=-[u^{2m-1}]A^{-m}$; L2 recurrence $(n-2m)g_{m,n}=-2m\sum_{j\le n}g_{m+1,j}$; L3/L4 the Cartier/Dwork tower
$A=\sum_{v\ge0}p^{-v}\tfrac2{u^2}M_{p^v}$ (each level $p$-integral, support on $n+2\equiv0\pmod{p^v}$) + self-similar
functional equation $A=\tilde A_p+p^{-1}(u^{2p-2}A(u^p)+2u^{p-2})$. **Three negatives (do not retry):** per-slice valuation
locality false; $X_p=S_p\tilde A_p^{-1}$ not $p$-integral; level-0 correction $C$ not $p$-integral so $A\not\equiv\tilde A_p\pmod p$
(no clean one-step Cartier reduction). Weak form `[numeryka]`: levels $\ge2$ never move the odd-index valuation.
**Residual = inter-level cancellation** between levels 0 and 1 (see K1 below).

**B (rank descent) — `[twierdzenie]` $c_r\,d^{-2/(r-1)}$ sharp.** The $r=3$ "$-0.88$" was a short-window artefact;
Dirichlet + Perron–Davenport + LLL (Mahler) all give the **same** exponent $-2/(r-1)$, realized never beaten.
Measured $-2.06$ (r=2), $-1.17$ (r=3), $-0.75$ (r=4). Constant $c_r$ not universal (only clean prefactor = Dirichlet $M_P$).

**C (census) — `[numeryka]` p≤500.** Extends to $p\le500$, $m\le4(p-2)+2$: **0 events $q\ge2$**, 0 odd $n>2p-1$,
$v_p=1$ everywhere; lone shifted odd event stays $p=101,n=127$. No refutation.

**D ($O_m$ closed form) — `[twierdzenie]` (identification).** $O_m=(-1)^m\text{A264150}(m-1)=\text{A260306}(m-1)/[(-1)^{m+1}2^m]$,
$D_m=\text{A065973}(m-1)$ (Luschny 2015 / Reshetnikov–Skirrow). Supersedes "closed form for $O_m$" as a *positive
identification*, but does not shorten no-acceleration.

**E ($P_m(\pm1)$ onset) — `[twierdzenie]`.** The period-4 sign-transient onsets (19→20 for S1, 8→9 for S2) are resolved
by an **exact saddle at the $2\pi i$ lattice** (not algebra). Endpoints $P_m(1)=(-1)^{m+1}(m-1)!\tfrac{D_m}2 S1_m$,
$P_m(-1)=(-1)^{m-1}D_m 2^m m! S2_m$ with integer diagonals $S1_m=[w^{2m-1}]H^{-m}$, $S2_m=[w^{2m-1}]G^{-(m+1)}L$.

**F ($\zeta_*'(\tfrac32-m)$) — `[twierdzenie]` reduction.** Reduces to the transcendence over
$F_0=\mathbb Q(\gamma,\ln2,\ln\pi,\pi,\zeta(3),\dots)$ of $\{\zeta(\tfrac12+n)\}\cup\{A_n\}$, $A_n=\tfrac{\zeta'}{\zeta}(\tfrac12+n)-\tfrac{\zeta'}{\zeta}(\tfrac12-n)$.
No new obstacle — cleaner statement of the one-order-higher wall.

### Session Results 2026-12-06 (cont.): kohorta K1–K6 — level-1 tower locality, $A_n$ prime-log split, folklore BA, OEIS/prior-art dictionary

Six parallel subagents closing the wave-A–F structural follow-ups. Notes
`notes/NOTE_{level1_tower,EGF_valuation,constants_An,littlewood_log,sporadic_EGF,literature_A264150}_2026-12-06.md`;
scripts `numerics/ch_*_2026-12-06.py`. Append-only (does not dedupe waves #2/#3).

**K1 (two-level locality) — `[twierdzenie]` + residual `[otwarte]`.** For $m<p^2/2$ only levels 0,1 enter
$[u^{2m-1}]A^{-m}$; level-0 $p$-integral; levels $\ge2$ carry $p^{-2}$ and never move the odd-index valuation (verified
incl. $p^2\mid2m+1$). Level-1 active **iff** $m\equiv(p-1)/2\pmod p$, contribution
$S_1=\sum_{r\ge0}(-1)^{1+rp}\binom{m+rp}{1+rp}p^{-(1+rp)}[u^{2m-1}]\epsilon_0^{-(m+1+rp)}\epsilon_1^{1+rp}$. **Residual =
one real p-adic binomial no-cancellation estimate**: the minimum valuation is attained only at $r=0$ (zero cancellation
would raise $v_p$ onto the numerator). This *single* statement closes $\min\mathrm{pf}(O_m)\to\infty$, the sporadic law,
and channel-B periodicity at once.

**K2 (EGF = Borel/Laplace dual) — `[twierdzenie]` S1/S2 + `[negatywne]`.** The EGF $\log(\sinh f/f)$ recovers
$b_m=(-1)^{m+1}2^mO_m/D_m$ in one Lagrange step, so $v_p(O_m)$ is **literally** $v_p(C[2m-1])$; it reclassifies, not
shortcuts, the Frobenius tower.

**K3 ($A_n$ split) — `[twierdzenie]` (verified $3.4\times10^{-60}$).** $A_n=\psi(n+\tfrac12)-\ln(2\pi)-(-1)^n\tfrac\pi2+2\tfrac{\zeta'}{\zeta}(\tfrac12+n)$:
digamma part (all growth, $O(1/n)$ **vanishing identically** → next $+1/(24n^2)$) $+$ von-Mangoldt tail
$-2\sum_m\Lambda(m)m^{-(n+\tfrac12)}$ whose only constants are $\{\ln p\}$. New content of the whole tower = **Baker linear
independence of $\{\ln p\}$**.

**K4 (Littlewood-adjacent) — `[twierdzenie]` + `[otwarte]`.** The $c_r$ input is the folklore "is $\log_2 3$ badly
approximable?" (Schmidt linear-forms form); **independent of Littlewood's conjecture**, and the effective Baker bound is
$\sim10^{11}$ orders too weak today.

**K5 (sporadic EGF) — `[twierdzenie]` mechanism + `[negatywne]`.** $2m+1$ boundary + valuation-1 clause = von
Staudt–Clausen on $\operatorname{den}(B_{2m})$ (unique prime with $p-1=2m$); $\mathcal G$'s $G_m$ cancels it. EGF does **not**
self-contain $\operatorname{den}(P_m)$ nor channel B's $p-2$ periodicity (those primes have $v_p(D_m)>0$, invisible to the
smooth factor).

**K6 (prior-art + erratum) — `[twierdzenie]`.** Prior art (cite, never claim): Luschny A264148 parity split (2015),
Skirrow A260306 EGF $\log(\sinh f/f)$ (Sep 2026), Reshetnikov A090804 closed forms + $|c(n)|\sim n!(2\pi)^{-n-1}$ (2015),
Lambert-W branch symmetrization. **New (defensible):** the bridge $\operatorname{num}C[2m-1]=(-1)^mO_m$ (no OEIS cross-link),
the triple unification, and the p-adic layer. **Erratum `[twierdzenie]`:** $|C[2m-1]|\sim\sqrt{2/m}\,(4\pi)^{-m}$ — the
intermediate lift-note claim "$C[2m-1]\sim m(4\pi)^{-m}$" (in `NOTE_productlog_lift_plan`, R7/P3) overstates by $\sim m^{3/2}$;
$E(m)\sim(m-1)!/(2\pi)^m$ (non-factorial). **No manuscript edit needed** — the manuscript is already correct
(Problem 14.2 / `eq:Cnoddbose` give $|C[2m-1]|\sim\sqrt{2/m}(4\pi)^{-m}$).

**Traps (do not repeat, this wave).**
- `C[n] mod p` only for $n\le p-3$; read numerator events from `C[n].numerator % p`. Reversion inverts injective
  $t_\infty$, never non-injective $q(p)=p\coth p-1$.
- `num_m % 2**(m+1)==0` passes vacuously on negative numerators — assert `abs(num_m)==2**(m+1)*Om and Om%2==1`.
- The level-2 support `p^2\mid n+2` does **not** imply level-2 changes the valuation (its $p^{-2}$ is strictly dominated);
  the active-level condition is $v_p(n+2)=v$, and for odd $n=2m-1$ only levels $\le v_p(2m+1)$ enter.
- `mp.mpf(Fraction)` raises; `mp.zeta(s,a)` is Hurwitz (derivative `mp.zeta(s, derivative=1)`); `\cap` breaks cp1252 → ASCII.
- `\tfrac{\zeta'}{\zeta}` at positive half-integer = `zeta(s, derivative=1)/zeta(s)`, never `mp.zeta(s,1)`; use a von-Mangoldt
  linear sieve ($O(M)$), not `factorint` per integer. n=1 needs $M=10^5$ only to $10^{-2}$ — quote n≥2 rows.
- A260306 vs A264150 differ by $2^m$ **and** sign; A260306 vs A090804 by sign ($n\ge1$) and factor 2 ($n=0$);
  $b_1=\tfrac13=-E(1)$ is the arc term (the $b_m=(-1)^{m+1}E(m)/2$ formula is $m\ge2$); $D_m=\text{A065973}(m-1)$ offset.
- The odd radius is $4\pi$ (even $2\pi$) but the odd *prefactor* is $m^{-1/2}$, **not** $m$ (K6 erratum).
- A killed ~17-min foreground run leaves a Python orphan; use per-block checkpoints, never one long foreground run.

*Sources: `numerics/ch_{noacceleration,rank_optimal_rate,numprop_extended,Om_closedform,Pm_onset,zetastar_deriv_transcendence,
level1_tower,EGF_valuation,constants_An,littlewood_log,sporadic_EGF,literature_A264150}_2026-12-06.py`; notes §14.M/§14.N of
`14_Open_Problems.md`.*

### Session Results 2026-12-06 (cont., 2): follow-up wave (4 subagents) — binomial positivity, badly-approximable $\log_2 3$, channel-B census, Baker→Schanuel

Four parallel follow-ups closed the four residuals of waves A–F + K1–K6. Append-only (does **not** touch waves #2/#3);
no RH claims; determinism/labelling rules unchanged. Notes `notes/NOTE_{binomial_positivity,badapprox_logp,baker_lnp,
sporadic_channelB}_2026-12-06.md`; scripts `numerics/ch_*_2026-12-06.py`. Consolidated as **§14.O** in `14_Open_Problems.md`.

**#1 (binomial positivity) — `[negatywne]` + `[twierdzenie]` = REFRAMES 14.N.1.** The "minimum $v_p(T_r)$ at $r=0$" claim
is **FALSE on both clauses**: $T_r\neq0\iff m\ge p+rp(p-1)$ (84/84), so for $m<p^2$ only $r=0$ survives *vacuously*; and
$v_p(T_r)$ **decreases in $r$**, so the within-level-1 minimum is at $R_{\max}=\lfloor(m-p)/(p(p-1))\rfloor$, *not* $r=0$
(e.g. $p{=}5,m{=}47$: $0,-5,-10$; $p{=}7,m{=}52$: $-1,-8$). Level-0 $S_0$ is a $p$-unit while the full bracket carries
$v_p=-3,-5,-9,-7$ ⇒ the valuation is a **cross-level** (level-0 vs $\ge1$) cancellation, not a within-level-1 $r=0$ event.
No-acceleration **unscathed** (9/9 active $(p,m)$). Correct residual = cross-level no-cancellation estimate (14.N.7).

**#2 (badly-approximable $\log_2 3$) — `[otwarte]`/folklor.** UFD gives no rate; the $c_r$ input is the single vector
$(\log p/\log2)$; rank-2 reduces to $\inf_q q\|q\tfrac{\log3}{\log2}\|>0$ (folklore "is $\log_2 3$ badly approximable?",
Schmidt form, independent of Littlewood). Numerics $L(\log_2 3)=0.01773226$ ($q{=}190537$), $C_2=0.2029$ ($q{=}4296$). = K4.

**#3 (channel-B census) — ERRATUM: 12 primes, not $\{23,29,31\}$.** Exact $\mathrm{Fraction}$ M=200 census reproduces the
known table exactly and extends it: $p\in\{23,29,31,41,43,53,59,67,71,101,103,109\}$; $p{-}2$ AP spacing clean for $p\le67$
but **breaks** at $101$ ($[163,170]$, spacing 7) and $109$ ($[179,199]$, spacing 20) — multi-residue. $m_0(p)$ no clean law
($m_0/p\in[1.56,3.14]$). The earlier "no $p\ge37$" (14.L.1, $m\le95$) is a **window artifact**; erratum propagated to
`NOTE_sporadic_anatomy_2026-12-05.md`, 14.L.1, and the sporadic-anatomy/unified-discovery AGENTS entries. Reduction
(`[twierdzenie]`): $p\in\text{channel B}\iff v_p(D_m)>0\wedge v_p(c_1)<v_p(c_g)$. The modular $(v,u)$-ring path is
**DEPRECATED** (unsound: same-valuation unit cancellation mod $p^K$ unfixable in a valuation-tracking ring).

**#4 (Baker→Schanuel) — `[negatywne]` = REFRAMES 14.N.3.** The von-Mangoldt coefficients are **algebraic, not rational**:
$\alpha_p=\tfrac{-2}{p^{n+1/2}-1}=b_p\sqrt p+a_p\in\mathbb Q(\sqrt p)$. UFD is the wrong ring ($\mathbb Q$ vs $\mathbb Q(\sqrt p)$);
Baker upgrades to $\overline{\mathbb Q}$ but is finite-only, while the $A_n$ tail decays only polynomially
($\ln P\,P^{-(n-1/2)}$ vs Matveev $30^{\pi(P)}$). The honest gate is **algebraic independence of $\{\ln p\}$ (Schanuel)** —
strictly harder than and implying Baker.

**Net.** 3 of 4 are clean negatives that *sharpen the residual* (cross-level cancellation; Schanuel not Baker) or pin it to
folklore (BA $\log_2 3$); #3 is a genuine **erratum** widening the channel-B prime set 3→12 and breaking the clean $p{-}2$
AP picture at 101/109. Unifying residuals now (14.N.7 + 14.O): (i) cross-level p-adic no-cancellation (one statement);
(ii) BA $\log_2 3$ (folklore); (iii) channel-B periodicity + $m_0(p)$ + multi-residue at 101/109; (iv) Schanuel algebraic
independence of $\{\ln p\}$.

**Traps (do not repeat, this wave).**
- The bug wrapping `out[-1]` onto $\epsilon_0$ in the tower identity (use only $n\ge0$); threshold is $p+rp(p-1)$, not $p^2/2$.
- The modular $(v,u)$ ring for channel B is **unsound** (0 hits at M=95 vs correct $\{23,29,31\}$) — same-valuation unit
  cancellation mod $p^K$; validate any modular path against the exact $\mathrm{Fraction}$ census before trusting it.
- A killed exact M=400 job (0.78s CPU, going nowhere) → relaunch at a feasible M=200; huge-integer `pow_ser` prints only
  at completion.
- `C[n] mod p` only for $n\le p-3$; `num_m % 2**(m+1)==0` passes vacuously on negative numerators (assert odd part).

*Sources: `numerics/ch_{binomial_positivity,badapprox_logp,baker_lnp,sporadic_channelB}_2026-12-06.py`
(+ `ch_sporadic_channelB_inc_2026-12-06.py` validation; `ch_sporadic_channelB_mod_2026-12-06.py` DEPRECATED);
notes §14.O of `14_Open_Problems.md`.*

### Session Results 2026-12-06 (cont., 3): the ProductLog W_* wave (6 threads) + the bilateral-ladder collapse — one positive, five re-dressings

Two waves closed in parallel on the "can any representation of ζ (de Bruijn, Lindelöf, Abel–Plana, Bose/theta,
covering, ζ_* Mellin, bilateral ladder) inject a NEW closed form for Lambert W or a new route to the zeros".
Notes `notes/NOTE_W_*_2026-12-06.md` (+ `NOTE_bilateral_{ladder,borel_collapse}_2026-12-0?.md`,
`NOTE_convolution_zeta_2026-12-06.md`); scripts `numerics/ch_*_2026-12-06.py`. All deterministic mpmath dps 40–50
+ exact `Fraction`, no `nsimplify`/`identify`, PSLQ only with dps-stability, **no RH claims**. Nothing committed
(held for the author's "go").

**The one positive — the branch density is ζ_*-zero-free `[twierdzenie]` (`NOTE_W_explicit_branch_density`,
`ch_W_explicit_branch_density_2026-12-06.py`).** The correct object is ρ(t)=L/(1−L)=−W₀/(1+W₀)=−L′=∑ₙ n aₙ e^{−nt}
(Riccati ρ′=−ρ(1+ρ)², ρ~1/√(2t) at t→0⁺), **not** L itself (L→1). Its Mellin transform is **linear** in ζ_*:
$$M[\rho](s)=\int_0^\infty\rho(t)t^{s-1}dt=\Gamma(s)\,S(s-1)=\frac{\Gamma(s)\,\zeta_*(s+\tfrac12)}{\sqrt{2\pi}},\quad
\mathrm{Re}\,s>\tfrac12,$$
so the inverse-Mellin residue sum contains **only poles** — the ζ_*-lattice {½−j} (inverse-Stirling residues r_j)
and the Γ-lattice {0,−1,−2,…} — and **no zero** of ζ_*: the zeros (Riemann-image ρ_n^* and the Bohr family at
Re s→σ₀=1.0326) are zeros of the *integrand factor* ζ_*(s+½), hence carry **no residue**. The small-t Puiseux expansion
$$\rho(t)=\tfrac1{\sqrt2}t^{-1/2}+\tfrac{\zeta_*(\tfrac12)}{\sqrt{2\pi}}+\tfrac1{6\sqrt2}t^{1/2}+O(t),\qquad
\zeta_*(\tfrac12)=-\tfrac23\sqrt{2\pi}=-1.67108551\ldots,$$
is pure Stirling/tree data (Q1–Q3 verified; the three leading coefficients fitted to t=2⁻²²..2⁻²⁸). **Contrast with
ψ_a (thm:psia):** there the zeros enter through the log-derivative −ζ_*'/ζ_* (poles with residues at the zeros); here the
object is ζ_* itself, so no zero contributes. **This channel is structurally ζ-zero-free and carries no RH content.**
Q4/Q5 `[negatywne]`: the Perron residue sum degenerates to the small-t Puiseux series of W at the branch point — a
re-packaging, no new W-formula, no new constant beyond confirming ζ_*(½)=−⅔√(2π). (Single correction: the s=0 pole of
ζ_* is **simple** (residue −1/12), not double — the double pole lives in ψ_a via −ζ_*'/ζ_*.)

**W_debruijn_lindelof `[negatywne]` (deepens Thrash §7B.3.7/§7B.3.11).** Binet II (DLMF 5.9.13) turns ln−ψ into a
Bose-denominator integral: ln(1+x)−ψ(1+x)=1/(2(1+x))+2∫₀^∞ t/[(t²+(1+x)²)(e^{2πt}−1)]dt (verified 10⁻⁵²). Hence Z26 (de
Bruijn) ≡ Z33 (Abel–Plana) in the strip (|Z26−Z33|~8×10⁻²³ at s=0.6); expanding 1/(e^{2πt}−1)=Σe^{−2πmt} yields **only**
ζ(2n)=|B_{2n}| (even/Bernoulli sector). The whole 4-family Z26/Z27/Z22/Z23/Z24/Z33 reduces to the **even** sector and carries
no ζ_*(3/2−m) content. Domain wall: Z26 (0<Re s<1) and Z27 (0<Re s<2) reach only s=½=m=1, i.e. the arc E(1)=−⅓, never
E(m≥2). ζ(½)≠ζ_*(½) (de Bruijn gives ζ(½)=−1.46035… not ζ_*(½)=−1.66845…, nor −⅔√(2π)). Lindelöf phases
(sin,cos)(s arctan x) at s=½−k are elementary (Chebyshev), no collapse under Σₙ. **No new W formula.**

**W_zetastar_integral `[negatywne]` = re-dressing.** Substituting the ζ_* Mellin rep (M) into the coefficient bridge
`[z^m]G_o^{-1}=(-1)^m ζ_*(3/2−m)/(√(2π) m!) = 2^{m-1}C[2m-1]/m` (verified 1.5×10⁻⁵³, m=1..8) reproduces the Nemes series
term-by-term. A naive Σ↔∫ interchange hits 0·∞ (1/Γ(1−m)=0 while G(3/2−m) diverges like (s−1)^{−(2m−1)}), and the Dirichlet
form Σ aₙ(e^{−nz}−1)=−W₀(−e^{−1−z})−1 (branch-0 ONLY, off by O(1) from G_o^{-1}). The odd sector genuinely needs **both**
branches, the symmetrization (W₀+W₋₁+2)/2, which a single Dirichlet series cannot see. Clean forms (D) hold to 10⁻⁵¹.

**W_coverage `[negatywne]` = Borel re-packaging (explicit).** Thm 6.18 re-verified (Wynn–Borel vs D_a−π/sin(πa)·s^{a−1},
diff ~10⁻¹²). The odd sector O=−G_o^{-1} is the ζ_*=ζ+R ladder; its pure-ζ part is exactly the EGF-weighted coverage ladder
of Thm 6.18 at a=½ (re-index m=n+1), and its Γ* part R(s)=Σn^{−s}(1/Γ*(n)−1) is pure inverse-Stirling/Bose — **no zeta-zero
information**. The coverage/Borel resummation is the mechanism the (already convergent, radius-2π) ProductLog series performs.
Confirms NOTE_W_mellin_zetastar_2026-11-29 (empty Mellin strip) + NOTE_BesselK_KL_zeta_coverage_2026-11-22.

**W_bose_theta `[negatywne]` = parity/dilation wall + circular Thm 2.11.** (a) Binet-II Bose kernel into the tree weight is
stuck on an exp-of-integral weight arctan(t/n) that does not factor in n. (b) 1/Γ*(s) is (up to elementary factors) the
Laplace image of W's own even-sector density g=W/(1+W) (Thm 2.11, two closed forms agree 1e−45) — "inject Γ* as an integral"
recovers g: **circular**. (c) θ(x)=Σe^{−πn²x} has doubled-argument Mellin Γ(s/2)π^{−s/2}ζ(s) (i.e. ζ(2s) raw — a **self-correction**:
an earlier draft claimed "only ζ(2m)", false; ζ(2s) reproduces every integer ζ), while W's odd sector is the Γ*-weighted
half-integer ladder ζ_*(3/2−m) (spectrum {log n}, rank ℵ₀). Dilation, not even/odd restriction. **No new integral
representation of W** — the only convergent form remains the tree function W(−e^{−1−z})=−Σ n^{n−1}e^{−n(1+z)}/n!.

**W_recurrence `[negatywne]` (partly).** $C[2m-1]=-[u^{2m-1}]A(u)^{-m}$ ($A(u)=-\tfrac2{u^2}(u+\log(1-u))$) is a
*strictly parity-decoupled* coefficient extraction + two-term recurrence, but both are exactly the Lagrange–Bürmann
reversion of the master action — same O(M²) cost, a repackaging; the only genuine gain is decoupling (no even coefficient
glue). Sign convention pinned: E(2)=−8/135 (NOT +8/135; E(2)=4C[3]=−8/135).

**Bilateral half-zeta ladder (`NOTE_bilateral_ladder_2026-12-04` + erratum, `NOTE_bilateral_borel_collapse_2026-12-06`,
`NOTE_convolution_zeta_2026-12-06`) — `[negatywne]`/re-packaging.** The author's bilateral sum S(w) replaces the descending−
ascending ladders by Σ_{n∈ℤ}(−1)^n ζ(½−n)/Γ(½+n)·w^{n−½} with base w=x+z+iπ (Im w=π>0, **index-independent** — an erratum
fixed the earlier mis-transcription "iπ" = index·π). On the correct base: the **positive** tail (n≥0, ζ(½−n)) has
geometrically-decaying coefficients (F(n)~(2π)^{−n}) → **convergent** Taylor in w, radius 2π (coverage/polylog Thm 6.18); the
**negative** tail (n<0, ζ(½+n)) grows factorially → **Gevrey-1 divergent** in 1/w, Borel-summable to the ascending resolvent
Σ_k k^{−1/2}/(1+kw) (Cor 8E.2). Both tails are the *already-known* objects Θ and R — S(w) does **not** collapse to a single
new kernel. The FE pairing is **diagonal in i** (ζ(½−i)/Γ(½+i)=F(i)ζ(½+i), F(i)=2^{½−i}π^{−½−i}sin(π/4−πi/2)∈ℝ,
|sin|=1/√2, verified 10⁻⁵²): the Γ cancels exactly, no transversal/off-lattice pairing, **no new zeta content**. The
convolution factorization of the bilateral-Laplace kernel is **entirely zeta-free** (NOTE_convolution_zeta):
L[g](s)=[π/sin πs]·[(2πs)^{−1/2}/Γ*(s)] — a Fermi–Dirac logistic reflection factor × reciprocal scaled-Gamma, both carrying
only even B_{2m} (=ζ(2m)∈Q[π²]); ζ(0.8), ζ(1.2) appear nowhere. Net: author's claim is correct in spirit (Γ cancels, only
half-integer ζ survive) but is NOT a convergent bilateral identity (one tail Borel-summed) and provides **no** new
information about ζ — a diagonal-FE / θ-modular re-packaging of the half-integer lattice, not a step toward the zeros.

**Traps (do not repeat, this wave).**
- The branch density is ρ=L/(1−L)=−W₀/(1+W₀), **not** L (L→1; only ρ gives the correct ρ~1/√(2t) onset).
- The s=0 pole of ζ_* is **simple** (res −1/12); the double pole is in ψ_a via −ζ_*'/ζ_*.
- ζ(½)≠ζ_*(½)≠−⅔√(2π): three distinct numbers; the tree ζ_* evaluator diverges at s=½ (use the anchor).
- E(2)=−8/135 (sign); the m=1/E(1)=−⅓ arc term is the lone exception to E(m)=2ζ_*(3/2−m)/√(2π).
- The bilateral base is w=x+z+iπ (Im w=π, index-independent); the earlier "iπ"=index·π reading flipped the convergence verdict.
- The descending half-zeta ladder must be Hurwitz-tailed/Borel-summed; raw partial sums diverge (~10¹⁴) at z≳1.
- `mp.zeta(s,a)` is Hurwitz (derivative `mp.zeta(s, derivative=1)`); `mp.mpf(Fraction)` raises (num/den).

*Sources: `numerics/ch_W_{explicit_branch_density,debruijn_lindelof,zetastar_integral,coverage,bose_theta,recurrence}_2026-12-06.py`,
`ch_bilateral_ladder_2026-12-04.py`, `ch_bilateral_borel_collapse_2026-12-06.py`, `ch_convolution_zeta_2026-12-06.py`;
notes `NOTE_W_{explicit_branch_density,debruijn_lindelof,zetastar_integral,coverage,bose_theta,recurrence}_2026-12-06.md`,
`NOTE_bilateral_ladder_2026-12-04.md`, `NOTE_bilateral_borel_collapse_2026-12-06.md`, `NOTE_convolution_zeta_2026-12-06.md`.*

### Session Results 2026-12-07: monograph restructuring — session dates stripped from content and cited filenames

Housekeeping pass over `papers/monograph/` (Parts I–IV). No RH claims; no mathematical content added.
Scope was **only** files cited in the monograph (340 tokens), not the whole tree.

**What was done.**
- **Step (1):** `p4_cheatsheet.tex` + `p1_resolvent.tex` moved to `archive/`; added `rem:quadratrix` (preserving the
  author's "quadratrix"); deduplicated `def:zst`/`def:E`.
- **Step (2):** macros `\PaperA/\PaperB/\PaperD` + split companion-note.
- **Step (3) (variant "Parasol + demotuj"):** merged `p3_cancellation` + `p3_ladder` under `sec:cancellation-ladder`;
  demoted; commit `095a6cb`.
- **Step (4):** stripped session dates `2026-…` from `.tex` content.
- **Step (5):** `p2_prob_body` + `p2_prob_bridge` → `p2_prob.tex`; dedup `thm:closure`; trimmed `p3_zeta_repr.tex`.
- **Renames:** 353 script files cited in the monograph had their `_2026-…[u]` suffix removed (extensions preserved);
  edge cases (the `u` in `…-12-03u`, the collision `ch01_Cn_asymptotics` → `_darboux`) handled. 6 boundary tokens done
  via 15 `git mv` + citation edits.
- **Committed** (author "go"): `8f9a949` (353 R + 33 M: strip dates from cited filenames + mirror citation/content
  edits). True publication dates (OEIS/Skirrow/Polson-Sokolov/arXiv XI 2026/Reshetnikov 2015) retained.

**Placement of the Lambert-\(W\) formula (author decision: variant A — leave as-is).** The clean (convergent) form
\(W(-e^{-1-z})=-1+\mathcal X(z)-G_o^{-1}(z)\) (`def:Goinv`), the half-zeta ladder (`rem:halfzeta`, flagged "formal,
Gevrey-1"), and the two-branch densities (`sec:bernstein`) are already in Part I (`p1_gamma_intro.tex`); only the
explicit branch inversion \(W_0=E+O-1,\ W_{-1}=O-E-1\) lives in Part III (`rem:branchparity`) — intentionally, as the
zeta-program parity split. No further structural change.

**Build.** `main.pdf` 1.47 MiB, 0 undefined refs, only overfull/underfull hbox. Compile with
`C:\Users\marja\tectonic\tectonic.exe --keep-logs main.tex` from `papers/monograph/`.

**Traps (do not repeat).**
- `.tex` uses `\_` escaping and `\allowbreak`, so a plain `grep` misses filenames; use `Select-String`/`Get-Content`.
- `git grep` does not support `**` pathspecs on this setup.
- Do not inline `python -c "...$..."` in PowerShell (interpolation breaks); write a `.py` file.
- The author's pasted half-zeta-ladder formula is the **formal/divergent Gevrey-1** form (`#2`), not a convergent
  identity — the monograph already carries that caveat.
- Remaining `2026-…` occurrences are only in `notes/`/`numerics/` headers + self-references (out of scope) and true
  publication dates.

### Session Results 2026-12-10: V3 monograph — ProductLog x-variable forms, Bose/Abel–Plana representations, the Thm 2.14 pairing erratum, and the build repair

All changes in `papers/monograph/V3` are **uncommitted** (held for the author's "go"). The parallel monograph
restructuring (p3/p4 deletions; untracked `p1_reciprocal.tex`/`p2_Csub.tex`/`p2_Rclosed.tex`/`p4_coverage.tex`) was
preserved and only repaired, not undone. No RH claims.

**1 — ProductLog x-variable representations of $Y_e$ and $Y$ (`rem:YeYW`, `p1_gamma_intro.tex` ~L359).** The
x-variable (branch-) forms: with $w=W(-e^{-x})$ on each real branch, $R(w)=w/(1+w)=-\partial_xw$ and
$$Y_e(x)=R(W_0)=1-\tfrac1\varepsilon,\qquad Y(x)=R(W_{-1})=1+\tfrac1\delta,$$
where $\varepsilon,\delta$ solve $-\varepsilon-\log(1-\varepsilon)=x$ and $\delta-\log(1+\delta)=x$; the approach of
$Y$ to $1$ is **logarithmic** ($\delta\approx x+\log x$, so $Y=1+1/(x+\log x)+\cdots$), vs the power-like
$\rhoeven(0^+)\sim\sqrt{2/x}$. Pointwise identity $\rho_{\rm full}=\rhoeven+\rhoadd=2R(W_{-1})=-2\,\partial_xW_{-1}$.
p-substitution paragraph cross-refs `thm:dictionary`/`rem:rhoevenodd`/`sec:bernstein`/`def:Goinv`/`rem:halfzeta`/
`thm:C0factor`. Script `numerics/ch_YeY_productlog_2026-12-10.py` (T1–T10, 51 checks, 0 failures, worst $2.7\times10^{-28}$).

**2 — Bose/Abel–Plana representations (`rem:YeBoseIntegral`, `p1_gamma_intro.tex`, after `rem:branchBoseLaplace`).**
$Y_e$ Re-form (`eq:YeBoseRe`) = uncrossed two-term form (`eq:YeBoseTwoTerm`) — both pairings give
$I_2=-\overline{I_1}$ for real $z$, so $\frac{1}{2\pi i}(I_1+I_2)=\operatorname{Im}(I_1)/\pi$ exactly.
$Y_o$ two-term (`eq:YoBoseTwoTerm`) with $(-1)^{1/4}$/$(-1)^{3/4}$ phases, vs Theorem 4.2 tree reference. Integrability
pinned: the $Y_e$ integrand is $O(t^{-1/2})$ at $t\to0^+$; the $Y_o$ kernels' $e^{\pm i\pi/4}$ phases cancel the
$1/\Gamma^*(\pm it)\sim\sqrt{2\pi t}$ onset to $O(1)$ — **Binet-split regularization NOT needed**. Crossed-pairing
negative documented. Script `numerics/ch_bose_repr_YeYo_2026-12-10.py` (T1–T8 + T4b odd boxed/two-term, all PASS,
worst $9.9\times10^{-32}$; T4 m=1 tol $5\times10^{-17}$; T7 err exactly 0).

**3 — $C[k]$ two-term Bose form (`rem:CnboseTwoTerm`, appended to `p2_Csub.tex` since `p2_prob.tex` is off-limits
as a cross-ref target).** Even `eq:Cn7boseTwoTerm` + odd `eq:CnoddboseTwoTerm`, both **uncrossed** ($\gstar(-iy)$
paired with the resolvent matching), with integrability note and the crossed negative; the user's even boxed form
already matched `eq:Cn7bose` in `p2_prob.tex` verbatim.

**4 — Thm 2.14 pairing ERRATUM (the decisive finding).** The manuscript's Thm 2.14 (`02_Ye_Function.md` L721)
printed the **crossed** pairing $(1+itz)\leftrightarrow\Gamma^*(-it)$, $(1-itz)\leftrightarrow\Gamma^*(it)$;
`Thrash/HankelAudit.nb` L61–77 (`YeResurgence`) and `HankelAudit.md` (A.7) carry the **uncrossed** form. Probe
`numerics/ch_pairing_probe_2026-12-10.py`: uncrossed matches $\Gamma^*(1/z)$ to $8\times10^{-19}$; crossed errs
$1.7\times10^{-3}$ ($z=\tfrac12$) $\to7.5\times10^{-2}$ ($z=4$), growing with $z$. **Thm 2.14 now corrected** in
`02_Ye_Function.md` (dated erratum note; Prop 2.14.1 comparison paragraph cross-links it; Thm 2.18's second form
(A.8/L948) was already uncrossed); dated erratum note added at `Thrash/HankelAudit.md` (A.7). Mechanism: crossed =
uncrossed with $(e^{2\pi t}-1)^{-1}\to e^{-2\pi t}$ — a different function, not a small perturbation.

**5 — Build repair (the parallel restructuring had broken it).** `frag/p3_zeta_bridges_app.tex` carried an orphaned
`\end{theorem}` (L33) + a **duplicate** `cor:Apole` (L35–40) after `thm:Asplit`/`eq:Asplit`/`cor:Apole` moved to the
untracked `frag/p2_Rclosed.tex` — the orphan caused the fatal `\begin{document} ended by \end{theorem}`. Both
removed; canonical copies live in `p2_Rclosed.tex`. All frag environments re-balanced (theorem/corollary/lemma/
remark/proposition/definition counts match in every file). **`main.pdf` rebuilt clean**: 1.04 MiB, 0 undefined refs.

**6 — Verification suites re-run, ALL PASS.** `verifications/chapter1_checks.py`: new `check_xkernel_YeYW()`
(max err $1.35\times10^{-43}$) and `check_bose_repr()` (Ye two-term/Re-form, Yo two-term, even $C[2k]$ boxed+two-term
k=1..3, odd $C[2m-1]$ m=2..4, Bose moment $2\operatorname{Im}[(-i)^{k-1}M_+^{(k)}]=E(k)$ k=2..5; worst $2.52\times10^{-23}$);
the suite deliberately does NOT assert the crossed pairing (documented erratum, script T2 only). Also re-run:
`verification/f2_remainder_checks.py` and `verification/section5_sum_verification.py` — pass.

**Traps (do not repeat, this session).**
- The crossed/uncrossed distinction is **not** a small perturbation: the crossed integrand replaces
  $(e^{2\pi t}-1)^{-1}$ by $e^{-2\pi t}$, so it converges to a *different* function (error grows with $z$). Always
  probe the pairing before trusting a transcribed Bose integral; `Thrash/HankelAudit.nb` is the ground truth for the
  user's forms.
- Both pairings satisfy $I_2=-\overline{I_1}$ for real $z$, so "the Re-form equals the two-term form" holds for both —
  the Re-form check does NOT discriminate the pairing; only the full value vs $\Gamma^*(1/z)$ does.
- mpmath: `mp.mpf(Fraction)` raises; `mp.zeta(s,a)` is Hurwitz (derivative `mp.zeta(s, derivative=k)`);
  `mp.gammainc(a,z,regularized=True)` two-arg is the UPPER $Q$ (use three-arg); `mpf` needs `mp.nstr`.
- PowerShell: quoting `& "path"` with doubled quotes inside a shell command breaks; use single quotes around the path.
- The `$Y_e$ Bose integrand onset is $O(t^{-1/2})$ (not $t^{-3/2}$) — the phases cancel the $\Gamma^*$ onset; do not
  reach for Binet-split regularization when the integrand is already $O(1)$.
- The two $C$-sequences: Nemes recurrence `Cn_seq` gives $C[2]=1/12$ (boxed even integral matches these); the raw
  Stirling $a_k$ give $1/864$ — do not mix the two conventions in one check.

*Sources: `numerics/ch_YeY_productlog_2026-12-10.py`, `ch_bose_repr_YeYo_2026-12-10.py`, `ch_pairing_probe_2026-12-10.py`,
`test_Yo_bose_integral.wl`, `Thrash/HankelAudit.nb` (L61–77, L244–253), `02_Ye_Function.md` (Thm 2.14, Prop 2.14.1,
Thm 2.18), `papers/monograph/V3/frag/p1_gamma_intro.tex` (`rem:YeYW`, `rem:YeBoseIntegral`), `p2_Csub.tex`
(`rem:CnboseTwoTerm`), `p3_zeta_bridges_app.tex` (repair), `p2_Rclosed.tex` (canonical `thm:Asplit`).*

### Session Results 2026-12-12: the polylog-tree double integral for the Bose-defect series - NEGATIVE (all readings)

Deliverable: `notes/NOTE_W_polylog_double_integral_2026-12-12.md`; scripts `numerics/ch_W_polylog_probe_2026-12-12.py`,
`ch_W_polylog_divcheck{,2}_2026-12-12.py`, `ch_W_transform_regfast_2026-12-12.py`, `ch_W_verify_1D2D_2026-12-12.py`,
`ch_W_regbelow_2026-12-12.py`, `ch_W_Ttarget_2026-12-12.py`, `ch_W_liladder{,2}_2026-12-12.py`. Deterministic mpmath
dps 20-30; no `nsimplify`/`identify`; no RH claims. Nothing committed (held for the author's "go").

**Question.** User's proposed identity ("writing $1/\Gamma^*$ as an integral closes it"):
$\rho(z)=\mathrm{Li}_{1/2}(e^{-z})/\sqrt{2\pi}+\mathrm{Re}[\frac{e^{-i\pi/4}}{4\pi^{3/2}}\iint
\mathrm{Li}_{1/2}(e^{-w})\,g(x)\,(\pi+i(x+z-w))^{-3/2}\,dw\,dx]$, with $\rho(z)=\sum_n n\,a_n e^{-nz}$ and
$g(x)=W_0(e^{x-1})/(1+W_0(e^{x-1}))$.

**Confirmed (the algebraic target).** $\rho(z)-\mathrm{Li}_{1/2}(e^{-z})/\sqrt{2\pi}
=\frac1{\sqrt{2\pi}}\sum_k k^{-1/2}e^{-kz}(1/\Gamma^*(k)-1)$ - EXACT ($10^{-14}$..$10^{-29}$; `ch_W_Ttarget`).
So the proposal is exactly an integral representation of the **Bose-defect ladder** with the $\mathrm{Li}_{1/2}$
kernel. Prefactor simplification: $e^{-i\pi/4}\cdot i^{-3/2}=-1$, so the kernel is
$-\frac1{4\pi^{3/2}}(x+z-w-i\pi)^{-3/2}$ (Binet/Bose signature); $g\,dx=dv$ ($v=W(e^{x-1})$);
$\hat g(t)=-i\,\Gamma(1-it)t^{it-1}e^{-it}e^{-\pi t/2}$ (Abel value only).

**All readings FAIL.**
1. Literal real-$w$: **linearly divergent** - for $w\to-\infty$, $\mathrm{Li}_{1/2}(e^{-w})\sim-\frac2{\sqrt\pi}\sqrt{-w}
   -i\sqrt{\pi/(-w)}$ and the $x$-merged kernel $\widetilde K(u)\sim2/\sqrt{|u|}$, product of real parts $\to-4/\sqrt\pi$
   (measured drift $0.0181$ at $W=320$ vs predicted $(1/2\pi^2)g(1)=0.01834$). The Bose-line reading ($w=u+i\pi$)
   does NOT fix it.
2. $\sqrt{|w|}$-subtraction: still **log-divergent** ($|\widetilde K\,|\cdot|\mathrm{Li}^{reg}|\sim2\sqrt\pi\,|u|^{-1}$;
   measured $-0.0025$/ln-unit), total $-0.16,-0.15$ vs diff $-0.0255,-0.0134$.
3. $w>0$-only truncation: absolutely convergent but WRONG - honest 2D values $-0.0861,-0.0875,-0.0884$ are nearly
   $z$-independent; the $w<0$ side carries the $z$-dependence and diverges.
4. 1D factored reduction: **invalid** - the Fubini swap fails ($\iint|\mathrm{Li}\cdot g|=\infty$, $g\to1$);
   $T(z)\approx-0.0092$ nearly constant is a Fubini artefact.
5. Convergent Li-ladder re-expansion of the target ($Y_e(-1/k)-1$ via the **even** Nemes series) is
   **divergent/resurgent** ($\Gamma(\tfrac12+j)$ factor; Def 2.2) - termwise summing gives $10^{30}$-scale garbage
   (`ch_W_liladder2`). **The double integral was implicitly a proposed Borel sum of exactly this divergent Li-ladder.**

**Verdict.** The plan's instinct ("$1/\Gamma^*$ as an integral") is sound and the target is already closed in the
manuscript: the Borel sum of the divergent Li-ladder **is** the Bose-defect series (Cor 8E.2 $\Theta(w)$, Thm 2.14
uncrossed pairing, Bernstein/Stieltjes tree representation of $\Gamma^*$). Kernel exponent analysis: with the
kernel power $p=3/2$ the two-sided representation is in the divergent regime - needs $p>5/2$ (raw) or $p>3/2$
(with the $\sqrt{|w|}$-subtraction). Consistent with the 2026-12-06 negative (`NOTE_W_bose_theta_2026-12-06`).
No new object, no new constant.

**Traps (do not repeat).**
- The honest 2D integral over $w>0$ evaluates a DIFFERENT function - it is not a "partial check" of the identity.
- The $\sqrt{|w|}$-subtraction applies to the REAL part only; the imaginary $i\sqrt{\pi/(-w)}$ part is already
  integrable against the kernel.
- Definition 2.2's series (with $\Gamma(\tfrac12+j)$) is divergent/resurgent - never sum it termwise against a
  convergent outer series; and the correct re-expansion of $Y_e$ is the EVEN series (first attempt used the
  all-$n$ Nemes series - wrong variable, finite but meaningless).
- Hurwitz tail argument: $\zeta(3/2+j,K+1)$, NOT $3/2-j$; precompute tail constants once (~100x speedup); lean
  dps 20 is enough for the drift measurements.
- PowerShell: single quotes around quoted paths; console is cp1252 - ASCII in prints.

*Sources: the seven scripts above; `02_Ye_Function.md` Thm 2.14/Def 2.12; `Thrash/08E_PCF_Resummation.md` Cor 8E.2;
`notes/NOTE_W_bose_theta_2026-12-06.md`.*

### Session Results 2026-12-13: complete proof of the double-integral ProductLog–$\operatorname{Li}_{1/2}$ identity (D) and $W_{-1}$ branch verdict

Deliverables: `notes/NOTE_D_proof_2026-12-13.md` (complete proof + $W_{-1}$ analysis), `numerics/ch_D_proof_2026-12-13.py`
(blocks T0–T7, logs `numerics/_D_T0T1.log`..`_D_T6T7.log`). Deterministic mpmath dps 30, no `nsimplify`/`identify`, no RH claims.
Nothing committed (held for the author's "go").

**Main theorem `[twierdzenie]` (Master Double-Integral Operator).** With $\ell(x)=W_0(e^{x-1})/(1+W_0(e^{x-1}))$, for any
$\{c_k\}_{k\ge1}$ with $\sum|c_k|/k<\infty$ and $F(w)=\sum_{k\ge1}c_k e^{-kw}$ ($w>0$),
$$\operatorname{Re}\!\left[\frac{e^{-i\pi/4}}{4\pi^{3/2}}\int_{-\infty}^\infty\ell(x)\int_0^\infty\frac{F(w)}{(\pi+i(x-w))^{3/2}}\,dw\,dx\right]
=\frac{1}{\sqrt{2\pi}}\sum_{k=1}^\infty c_k\left(\frac{1}{\Gamma^*(k)}-1\right).$$
Proof in 3 elementary lemmas (no Borel/divergent series): (L1) **Bose–Plemelj** on the left half-plane of Thm 2.14 (uncrossed pairing +
$\Gamma^*(i\xi)\Gamma^*(-i\xi)=(1-e^{-2\pi\xi})^{-1}$ + Liouville) gives $1/\Gamma^*(k)-1=-\frac1\pi\operatorname{Re}\int_0^\infty e^{-2\pi\xi}\Gamma^*(-i\xi)/(k-i\xi)\,d\xi$;
(L2) Lagrange substitution $x=1+t+\log t$ ($\ell\,dx=dt$) gives the full-line Laplace $e^{-s}s^{s-1}\Gamma(1-s)$ and Abel limit
$f_1(\xi)=-\sqrt{2\pi}\,e^{i\pi/4}\xi^{-1/2}e^{-\pi\xi}\Gamma^*(-i\xi)$; (L3) kernel Laplace rep $(\pi+iu)^{-3/2}=\frac1{\Gamma(3/2)}\int_0^\infty\xi^{1/2}e^{-\pi\xi}e^{-i\xi u}d\xi$
+ $\varepsilon$-regularization + Fubini gives the termwise identity $\operatorname{Re}[e^{-i\pi/4}M_k/(4\pi^{3/2})]=(1/\Gamma^*(k)-1)/\sqrt{2\pi}$
for every $k>0$ (verified T5 to $1.6\text{--}8.1\times10^{-14}$).

**Corollaries `[twierdzenie+numeryka]`.**
- **$D_+$ (principal $W_0(-e^{-1-z})$):** $c_k=k^{-1/2}e^{-kz}$, $F(w)=\operatorname{Li}_{1/2}(e^{-w-z})$ $\Rightarrow$ $\rho_0(z)-\operatorname{Li}_{1/2}(e^{-z})/\sqrt{2\pi}$ (T4/T6: $8.0\times10^{-15}\text{--}4.5\times10^{-14}$).
- **$D_-$ (alternating / §12):** $c_k=(-1)^k k^{-1/2}e^{-kz}$, $F(w)=\operatorname{Li}_{1/2}(-e^{-w-z})$ $\Rightarrow$ $-\ell(-z)-\operatorname{Li}_{1/2}(-e^{-z})/\sqrt{2\pi}$ (T4/T6: $7.3\times10^{-15}\text{--}2.9\times10^{-14}$; matches `ch_159_fast_2026-12-12.py` to 12 digits).
- **$\zeta_*-\zeta$ discrepancy:** $c_k=k^{-s}$ ($\operatorname{Re}s>0$), $F(w)=\operatorname{Li}_s(e^{-w})$ $\Rightarrow$ $(\zeta_*(s)-\zeta(s))/\sqrt{2\pi}=R(s)/\sqrt{2\pi}$ (T7a: $8.7\times10^{-14}\text{--}1.1\times10^{-13}$ at $s=\tfrac32,2,3$).
- **Placement (a) ruled out `[negatywne]`:** shifting $x+z-w$ with $\operatorname{Li}_{1/2}(\pm e^{-w})$ decays like $z^{-1/2}$ (T4 `Fa` errors $O(10^{-3})\text{--}O(10^{-2})$); placement (b) ($\operatorname{Li}_{1/2}(\pm e^{-w-z})$, kernel $\pi+i(x-w)$) is the unique valid form.

**$W_{-1}$ branch ($k=-1$) verdict `[negatywne]`.** No direct real-integral counterpart of Theorem 1: (i) target-side,
$\rho_{-1}(z)=-W_{-1}(-e^{-1-z})/(1+W_{-1}(-e^{-1-z}))\to-1$ logarithmically ($\tau\sim z+\log z$) and has no convergent $e^{-kz}$
Dirichlet series (reached only by analytic continuation around $z=0$, simultaneously crossing the $\operatorname{Li}_{1/2}$ cut);
(ii) kernel-side, replacing $\ell(x)$ by the half-line $-\rho_{-1}(x)$ gives Laplace transform $e^s s^{-s-1}\Gamma(1+s,s)=\sqrt{\pi/(2s)}\,Y(1/s)$
(T7b verified to $6.4\times10^{-17}\text{--}5.3\times10^{-16}$ with $x=u^2$), lacking the $\sin(\pi s)$ reflection factor needed for $1/\Gamma^*-1$.

**Traps (do not repeat).**
- In `ch_D_proof_2026-12-13.py`, dropping the Gauss–Legendre weight `w` from `fa_core`/`fb_core` tuples (plus a `xi^{-1/2}` vs `xi^{-1}`
  exponent slip in `fb_core` var 2/3) masked the exact match for an entire T4 run. Always carry `(u, w, val)` explicitly.
- In T7b, $-\rho_{-1}(x)\sim\sqrt{2/x}$ at $x\to0^+$ causes a flat $-0.0212$ offset in un-substituted `gl(0,60,...)`; substitute $x=u^2$
  to hit $10^{-16}$.
- Do not confuse placement (a) ($\operatorname{Li}(e^{-w})$ with $x+z-w$, which is the 2026-12-12 negative) with placement (b)
  ($\operatorname{Li}(\pm e^{-w-z})$ with $x-w$, which is the proven Theorem 1).

*Source: `notes/NOTE_D_proof_2026-12-13.md`, `numerics/ch_D_proof_2026-12-13.py`.*

### Session Results 2026-12-13 (cont.): follow-up probes Dir 1-3 (D[F] extensions, p=5 no-acceleration, Theta_* sharpening) - all merged to V4_arXiv

Three follow-up directions after the (D) proof; all deterministic (mpmath dps 30-40 / exact Fraction-int), no `nsimplify`/`identify`,
no RH claims. V4_arXiv compiles clean (28 pp, 0 undefined refs); nothing committed (held for the author's "go").

**Dir 1 - D[F] extensions (entire L-functions, peeling) [twierdzenie].** `notes/NOTE_DF_extensions_2026-12-13.md`,
`numerics/ch_DF_extensions_2026-12-13.py` (+ `_DF_ext.log`). Theorem 1 extends verbatim to any $\{c_k\}$ with $\sum|c_k|/k<\infty$:
Dirichlet $L$-coefficients $c_k=\chi(k)k^{-s}$ give the convergent double integral for $(L_*(s,\chi)-L(s,\chi))/\sqrt{2\pi}$
on ALL Re s>0 (verified $5.7\times10^{-17}$ for $\chi_3,\chi_4$; $L_*(s,\chi)$ entire on C by the finite-prime Euler products).
Higher $(-\partial_\pi)^m$ kernels yield the exact Stirling-peeling identity (verified $6.7\times10^{-21}$--$7.6\times10^{-20}$);
corollary: $c_k=k^{-(s+m)}$ gives a convergent double integral for $\zst(s)-\sum_{n=0}^m d_n\zeta(s+n)$ on Re s>-m
(verified $2.3\times10^{-20}$--$1.8\times10^{-19}$).

**Dir 2 - p=5 no-acceleration CLOSED [twierdzenie].** `notes/NOTE_p5_noaccel_2026-12-13.md`,
`numerics/ch_p5_noaccel_2026-12-13.py` (+ `_p5_noaccel.log`, 0.64 s). For p=5 the max-G cohort is a STRICTLY UNIQUE
maximizer for every m=2..60 (exhaustive patch census, #cohort=1), so the [23,29,31]-type sign-cancellation drop mechanism
is structurally ABSENT. Exact closed form $v_5(\den E(m))=G_5(m)=t+v_5((2t-1)!)-v_5((t-1)!)=\frac{5t+s_5(t-1)-s_5(2t-1)}4$,
$t=\lfloor(m+1)/3\rfloor$, exact to m=5000. No numerator events: $5\nmid\operatorname{num}C[2m-1]$, $5\nmid O_m$ for all m
(no compensation). Supporting inequalities ($2X\le q$, $2Y+2\ge r+1$, factorial embedding) exact for m<=200. Contrast: p=7 has
k=0 ties (up to 3 at m=7) but no drop. **Problem 4.5 closed for p=5**; general odd p>=5 stays open.

**Dir 3 - Theta_* certified sharpening [twierdzenie+numeryka].** `notes/NOTE_Theta_sharpen_2026-12-13.md`,
`numerics/ch_Theta_sharpen_2026-12-13.py` (+ `_Theta_sharpen.log`, 84.9 s). Replacing the crude triangle 1.0868071 by the
exact-torus K=4 coupled bound:
$$\Theta_*<1.032634312039\ldots,\qquad 1.032619478355876\le\Theta_*<1.032635\quad(\text{width }1.5\times10^{-5}),$$
3653x tighter. Mechanism: (i) the exact-torus envelope $U(x)=e^{-2x}[(g_0+B_{re}x)^2+B_{im2}x]$ satisfies
$U'(x)=e^{-2x}(c_0+c_1x+c_2x^2)$ with ALL THREE coefficients negative at sigma=1.032 => $g(t)\le g(1)$ on the whole torus
(minimum attained exactly at the Liouville configuration, zero grid search); (ii) per-prime coupling constants
$\gamma_2\le0.96988$, $\kappa_2\le0.52193$, $\gamma_3\le1.65234$, $\kappa_3\le0.98975$ (verified p=2,3,5,7, 200 angles each;
analytic tail p>5000 via $(1-c)/[(1+v^2-2vc)(1+w^2-2wc)]\le 2/[(1+v)^2(1-w)^2]$, strictly decreasing in c);
(iii) $e_K(n)$ sign-definite for K=3,4 via Binet/Stieltjes $\log\gstar(n)>L_{lo}(n)=\tfrac1{12n}-\tfrac1{360n^3}
+\tfrac1{1260n^5}-\tfrac1{1680n^7}$ (verified n=1..500). Certified check: at sigma=1.032635,
$B_{exact,4}-\text{pad}=+1.0002\times10^{-6}>0$ (pad $4.86\times10^{-38}$); exact root $1.0326343120391323318865$.
Uncoupled K=7,8 benchmarks: roots $1.0326203/1.0326202$ (gap ~$7\times10^{-7}$) - indicative only (e_K sign for K>=5
uncertified; K=5 loses because $e_5(1)>0$ forces a double loss at the Liouville n=1). Merged as Remark `rem:Theta-sharp`
(eq. `eq:Theta-cert`) in `ch2_zst.tex`, right after `thm:bohr-zeros`.

**Merged to V4_arXiv (this session).** `ch2_zst.tex`: new Remark `rem:Theta-sharp` + `eq:Theta-cert` (Theta_* < 1.032635
certified; K=7,8 benchmarks flagged indicative). `ch4_padic.tex`: new Proposition `prop:p5-clean` + `eq:G5` after the
greedy-formalism paragraph (p=5 singleton cohort, closed form, numerator cleanliness; p=7 ties contrast; p>=23 multi-element
cohort contrast). Build: 28 pp, 0 undefined refs (compiled to `build/` because FoxitPDFReader locks the root `main.pdf`).

**Traps (do not repeat).**
- `$` + `]` in theorem optional args need braces; backtick-quoted paths with underscores in TeX need
  `\texttt{...\_...}` (a raw backtick string is typeset in math mode and breaks on `_`).
- If `main.pdf` is locked by the reader, compile with `--outdir build`; the Fontconfig error line is benign noise.
- `mp.iv.pi` is a constant, NOT callable (`mp.iv.pi()` raises) - the interval-arithmetic certification attempt died on this;
  the mechanism stands as a dps-30 sign check on three explicit coefficients.
- $d_k$ = inverse-Stirling coefficients AFTER $d_0=1$: $d=(-\tfrac1{12},\tfrac1{288},\tfrac{139}{51840},-\tfrac{571}{2488320},
  -\tfrac{163879}{209018880},\ldots)$; $d_5$ has the SAME sign as $d_1,d_4$ (both negative), which is why K=5 is worse than K=4.
- The per-prime ratio $(1-c)/(1+v^2-2vc)$ is strictly decreasing in c on [-1,1] - do not bound it by its c=0 or c=-1 values
  separately; the $(1+v)^2$ cancellation in the product is what makes the tail analytic.
- Dir 2: `math.factorial` overflows fast in cohort searches (use Legendre `vp_fact`); `C[n] mod p` is valid only for n<=p-3,
  so p=5 numerator events must be read from `C[2m-1].numerator % 5` directly.

*Sources: `notes/NOTE_DF_extensions_2026-12-13.md`, `notes/NOTE_p5_noaccel_2026-12-13.md`, `notes/NOTE_Theta_sharpen_2026-12-13.md`;
`numerics/ch_DF_extensions_2026-12-13.py`, `ch_p5_noaccel_2026-12-13.py`, `ch_Theta_sharpen_2026-12-13.py` (+ logs).*

### Session Results 2026-12-13 (cont., 2): the W <-> half-zeta Mellin thread closed - coefficient identity proven, k=-1 verdict negative, companion .wl deliverable

Deliverables: `notes/NOTE_W_mellin_halfzeta_2026-12-13.md` (Polish, Sections 1-12 + 7a) + companion runnable
`numerics/ch_W_mellin_halfzeta_2026-12-13.wl` (run-4 log `numerics/_wl_halfzeta_run4.log`, ALL PASS) +
decisive ground-truth `numerics/ch_W_mellin_halfzeta_2026-12-13.py` + anchors `numerics/ch_t7_anchors_2026-12-13.py`.
Deterministic (mpmath dps 25-45 / exact arithmetic; Wolfram wp=30); no `nsimplify`/`identify`; no RH claims. Nothing
committed (held for the author's "go").

**Main results.**
- **Coefficient identity (PROVEN, via `NOTE_D_proof_2026-12-13.md` Thm 1 + Cor 3):** the Watson decomposition
  `C_n = B(0)/n + T1/n^2 + ...` satisfies the DECISIVE test `Re[e^{-i*pi/4} C_n] = 2*pi*sqrt(2)*d_n` for all n,
  where `d_n` are the inverse-Stirling coefficients (after d_0=1). Equivalently, the pointwise line-2 identity
  (w>0, kernel power p=3/2) holds iff the coefficient test holds; the candidate zeta-formula prefactor
  `sqrt(2)/(4*pi)` appears ONLY in the coefficient form - the pointwise prefactor is `e^{-i*pi/4}/(4*pi^{3/2})`.
- **Corrected closed form I_n:** `I_n = sqrt(n) e^{-nA} e^{i n pi} e^{i 3pi/4} Gamma(-1/2, -nA + i n pi)`
  (upper incomplete gamma; two-arg `mp.gammainc(z,w)` = upper). Validated 12/12 relerr ~1e-27 (Python) and in
  Wolfram (T3) - superseding the superseded dps-45 probe `ch_W_coef_probe_2026-12-13.py` (one-term asymptotic,
  truncation signature ~1.5e-4; documented in the note, not a mismatch).
- **Watson slopes:** `Re[e^{-i pi/4} B(0)] = -pi*sqrt(2)/6 = 2*pi*sqrt(2)*(-1/12)` exact (Python 1.8e-13 at dps 45,
  Wolfram 3.1e-11); `Re[e^{-i pi/4} T1] = 2*pi*sqrt(2)/288`; T4/T5 (n=1..16) diffs <=3.9e-10, slope -> -pi*sqrt(2)/6.
- **T6 u=1/u symmetry:** diffs 6.8e-10 / 4.3e-10 (via cnLhs, 16 entries).
- **T7 branch-difference density:** `rhoEvenB[z] = W_{-1}/(1+W_{-1}) - W_0/(1+W_0)` (NOT a Stieltjes transform of the
  Laplace measure); diff0 ~1e-29 at z=1/2, 1, 2 - matches the honest-2D anchors -0.086131/-0.087539/-0.088439.
- **k = -1 counterpart: NO direct counterpart of Formula 3 for W_{-1}** [negatywne]. r_{-1} -> -1 logarithmically
  (tau ~ z + log z), no convergent e^{-nz} Dirichlet series; exact split `r_{-1} = r_0 - rho_even` (monodromy split).
  The user's Formula 1 carries a stray "1 -": r_0 ~ +1/sqrt(2z) - 2/3 and r_{-1} ~ -1/sqrt(2z) - 2/3.
- **Honest Mellin image** (NOT Gamma(u)*J_u): the kernel-power form
  `Gamma(u) Gamma(3/2-u)/Gamma(3/2) * IntInt Li_{1/2}(e^{-w}) ell(x) (pi+i(x-w))^{u-3/2} dw dx`.
- **B(w) errata:** B(w) series has radius pi (singularities on Im w = -pi; T2 tests w <= 2 only). The stale
  "B(infinity) ~ -2.09" in earlier working notes was a PRIOR-SESSION working value, NOT in
  `NOTE_W_polylog_double_integral_2026-12-12.md` (the note's Section 7/Section 12 corrected accordingly).
- **Anchors (for re-derivation):** R(1/2)=-0.210731007611081, R(3/2)=-0.105747074054488, R(5/2)~-0.0881731199;
  zeta_*(3/2)=sqrt(2pi), zeta_*(1/2)=-(2/3)sqrt(2pi), zeta_*(3/4)=-3.59818918880668; d_1 = sqrt(2pi)/e - 1 =
  -0.0778630; 1/Gamma*(1)=0.922137 (NOT 1.0844); target Re[e^{-i pi/4} C_1] = 2 pi sqrt(2) d_1 = -0.69179;
  ground truth B(0)=(-0.178642815896783, -0.868554735300072); B(w)~(-0.00904,-0.89310) at w=2.

**Traps (do not repeat).**
- Wolfram: `NumericQ[Infinity] = False` (always `Append[spts, Infinity]`); `Sort` mis-orders symbolic ProductLog
  ridge points (use `N[.,wp]` everywhere); exact `Sum[n^n/n!/...]` at rational zz blows `$MaxExtraPrecision`
  (evaluate numerically); in a `.wl` file a newline ENDS a statement (never split a definition across lines);
  `Bfun` must be a numeric split list + explicit `Append[..., Infinity]`.
- Wolfram (T8, run of 2026-12-13): a nested `NIntegrate` whose inner call has NO `?NumericQ` guard is preprocessed
  with a SYMBOLIC outer variable -> repeated `NIntegrate::inumr` on the inner region and `General::stop` (result void).
  Guard BOTH levels: `int8[w_?NumericQ, x_?NumericQ] := ...` AND `inner[x_?NumericQ] := NIntegrate[int8[w, x], ...]`.
- The known IAsym/InClosed crossover at nA=50 has jump ~1.7e-8 (acceptable); ncvb/slwcon warnings are benign
  (error est <=2.1e-13).
- mpmath: `mp.zeta(s,a)` is Hurwitz (derivative `mp.zeta(s, derivative=k)`); two-arg `mp.gammainc(z,w)` = upper
  Gamma(z,w) (= Mathematica `Gamma[a,z]`); no `mp.isreal`; `mpf` needs `mp.nstr`; console cp1252 (ASCII prints).
- Quadrature split points for v-integrals: [0,1e-8,1e-4,0.01,0.1,0.15,0.28,0.45,0.5,1,2,5,20,200,inf];
  A'(v_0) ~ 4.591; Li_{1/2}(e^{-w}) ~ sqrt(pi) w^{-1/2} + zeta(1/2) as w->0.

*Sources: `notes/NOTE_W_mellin_halfzeta_2026-12-13.md` + `notes/NOTE_D_proof_2026-12-13.md`;
`numerics/ch_W_mellin_halfzeta_2026-12-13.{wl,py}`, `ch_t7_anchors_2026-12-13.py`, `_wl_halfzeta_run4.log`;
`numerics/ch_Rz_closed_2026-11-23.py` (R(s) evaluator pattern); `numerics/ch_W_verify_1D2D_2026-12-12.py`,
`ch_W_Ttarget_2026-12-12.py` (honest-2D/Bose-defect anchors); `notes/NOTE_W_polylog_double_integral_2026-12-12.md`.*

### Session Results 2026-12-13 (cont., 3): T8 mismatch resolved - the ±0.014 was a MISSING JACOBIAN (factor-2), kernel-power form = Mellin image of refuted placement (a)

Deliverables: `numerics/ch_t8_seg_probe_2026-12-13.py` (+ `_t8_seg_probe.log`), `ch_t8_formA_fixed_2026-12-13.py`
(+ `_t8_formA_fixed.log`), `ch_t8_formA_check_2026-12-13.py`, `ch_t8_formA_diag_2026-12-13.py`,
`ch_t8_bracket_check_2026-12-13.py`, `numerics/_py_T8.log`, `_W_mellin_halfzeta_out.json` (+ backup). Note
`NOTE_W_mellin_halfzeta_2026-12-13.md` §8: erratum E1-E5 written in; §10 traps extended. Deterministic mpmath
dps 25-45; no `nsimplify`/`identify`; no RH claims. Nothing committed (held for the author's "go").

**Diagnosis (final).**
- **(E1) The kernel-power Mellin image B = Gamma(u)Gamma(3/2-u)/Gamma(3/2) x IntInt Li_{1/2}(e^{-w}) ell(x)
  (pi+i(x-w))^{u-3/2} dw dx is the Mellin image of PLACEMENT (a)** (z inside the kernel), i.e. of the form
  refuted pointwise 2026-12-12. The z-Mellin of (pi+i(x-w+z))^{-3/2} =
  (pi+i(x-w))^{u-3/2} Gamma(u)Gamma(3/2-u)/Gamma(3/2) with **NO phase** (GR 3.194/3.197; verified <=1.8e-9 at
  three probe points). The Python T8's `(1j)^{-u}` prefactor was spurious (transcription artefact); the
  Wolfram T8 (run 4) carries no phase - consistent.
- **(E2) Form A (kernel power fixed -3/2, Li index 1/2+u) is the honest WHOLE-LEVEL test of placement (b)**
  and adds nothing beyond the proven coefficient identity of note §1 (termwise Mellin =
  Gamma(u) R(1/2+u)/sqrt(2pi) EXACTLY). Form A == form B at u=0.
- **(E3) THE ±0.014 / +0.2517 residuals were a missing Jacobian [negatywne -> naprawione].** The
  GL-substitution seg assembly (`seg_power`, and the u=0 block) mapped x in [-1,1] -> y=(x+1)/2 but omitted
  dy = dx/2, so the seg came out EXACTLY 2x the true value - at every node density (n=12/24/48 all "converge",
  to 2x truth; innocent-looking convergence). True seg verified 3 ways (M1 raw tanh-sinh splits, M2 corrected
  substitution, M3 analytic series): seg(1/4) = (-0.021126, -0.102917), kernel -0.003938 ~ needed -0.003944.
  Corrected: kernel(1/4) = -0.0625955605215 vs R(3/4)/sqrt(2pi) = -0.0625955605183 (**diff -3.2e-12**);
  FORM A(1/4) = -0.226947084437 vs target -0.226947084426 (**diff -1.16e-11**); u=0 bracket: subtract
  seg_true at bracket level: -1.6209 - 0.25165 = -1.87255 ~ target -1.8725. **Both residuals fully explained
  by the one missing Jacobian; form A is exact to quadrature noise.**
- (E4) The earlier T2/T2b diag is VOID (odd substitution-weight x symmetric GL nodes = identically zero).
  (E5) The (ZF) verdict STANDS ("closed form for R, not a new lever"), now with a whole-level (form A)
  reproduction instead of the coefficient-level one only. The v1 script (`ch_t8_formA_check`) omitted the seg
  entirely (its quad starts at 0.01) - source of the mirrored +0.0143 vs -0.01428 straddle.

**Traps (do not repeat).**
- **GL-substitution Jacobian trap**: mapping [-1,1] -> [0,1] needs the 1/2 dy factor; without it the rule
  converges to exactly 2x truth at every node density (factor-2 signature that mirrors across segmentation).
  Always cross-check a substitution quad against raw `mp.quad` (tanh-sinh) + a series estimate on the same seg.
- Odd-weight x symmetric-GL-nodes cancellation: integrate over y=(x+1)/2 in (0,1), not over symmetric x.
- `mp.legendre(n)` is NOT the GL-node API - use `numpy.polynomial.legendre.leggauss(n)` and convert to mpf.
- On-path polylog singularity: Li_{1/2}(e^{-w}) ~ sqrt(pi) w^{-1/2} + zeta(1/2); the CONSTANT term is comparable
  to the leading term on the small-w seg (u=0: zeta(1/2)B(0)T0 ~ 1.9x the leading Gamma term) - never drop it.
- `B_of_w` unsorted-splits telescoping (benign; verified both v_ridge placements) - no repair needed.

*Sources: the five `ch_t8_*` scripts + logs; `notes/NOTE_W_mellin_halfzeta_2026-12-13.md` §8 erratum E1-E5,
§10 traps; `notes/NOTE_D_proof_2026-12-13.md` (Theorem 1 / Cor 3 / placement-(a) refutation).*


### Session Results 2026-12-14: critical-line checks at rho_1 — R, zeta_*, E/C, and the master double-integral, all verified at the first zero

Deliverable: `numerics/ch_critline_checks_2026-12-14.py` (mpmath dps 40, deterministic, dispatch via env var
`TBLK` in {T1, T1b, T2, T3, T45}; log `numerics/_critline_checks.log`, one complete run per block, 94 lines) +
note `notes/NOTE_critline_checks_2026-12-14.md`. All five blocks PASS; nothing committed (held for the author's
"go"). **No RH claims.**

**T1 — R(rho_1) by three routes (`[numeryka]`, 1.8e-41 agreement).**
R(rho_1) = -0.0406809458295261773 - 0.0039569081645975129j (route (i) head N=1000 + Hurwitz tail, refined N=2000
diff 9.98e-41; route (ii) Bose-Stirling split R = -zeta(w+1)/12 + E_1(w), diff 1.82e-41).
|R(rho_1)| = 0.0408729308443608, inside the proven bracket [0.0313780143, 0.210731];
|E_1(rho_1)| = 0.00449967778705 << E_1(1/2) = 0.0069669381. Anchors R(1/2), R(3/2) to 8.1e-16 / 1.6e-16.

**T1b — route (iii), the Fourier master double-integral at a COMPLEX weight (`[twierdzenie+numeryka]`).**
Ported from `ch_D_proof_2026-12-13.py` (T7a machinery). The termwise identity
Re T(e_k) = (1/Gamma*(k)-1)/sqrt(2pi) holds at REAL weights only (A_k = e^{-i pi/4} M_k/(4 pi^{3/2}) is genuinely
complex: Im A_1 = -0.02495). For c_k = k^{-s} the honest evaluation SPLITS the weight c = a + i·b:
**R(s)/sqrt(2pi) = Re T(a) + i·Re T(b)**, with T(b) = -i(T(c) - T(a)).
- Sanity at s=1.5, 2.0: split reduces to the naive route to 1.08e-13 / 9.68e-14; Im T(c) nonzero as predicted
  (-0.03286, -0.02965).
- Main at s = rho_1: lhs_split = (-0.016229349298074677 - 0.001578577966519564j) vs
  rhs = R(rho_1)/sqrt(2pi) = (-0.016229349298118326 - 0.001578577966523579j), **diff 4.383e-14**.
  The naive Re T(c) = -0.015002526011031 errs by 1.227e-03 = exactly -Im T(b) = +0.00122682328704.
  So the naive real-part reading fails on the line by ~1.2e-3 and the split is MANDATORY.

**T2 — zeta_*(rho_1) and the perturbed zero (`[numeryka]`).** zeta_*(rho_1) = R(rho_1) (zeta(rho_1)=0 to 3.4e-41);
zeta_*'(rho_1) = 0.754372687432397 + 0.124241642470172j; delta_1 = -R/zeta' = 0.053343803364514 - 0.003540177985639j;
Newton-polished **w_1^* = 0.554559087304203802 + 14.1312727572175496j**, |zeta_*(w_1^*)| = 7.31e-27.
Re w_1^* = 0.554559, inside the expected window [0.528, 0.555]; the shift is +0.0533 to the RIGHT at height g1
(the 649/649 rightward law is empirical, not a theorem — cf. the Lehmer-pair refutation of `NOTE_R4_bose_rouche_2026-12-01`).

**T3 — Ramanujan sum at s = 1 - i g1 (`[twierdzenie+numeryka]`; the original T3 was INVALID at Re s = 1 and was
rewritten wholesale).** Honest routes only: E_Ram(s) (Ramanujan raised-abscissa boundary form, Remark 2.10.3,
convergent Re s > 0), E_series (cross-check via the already-continued form), I_cont (exact-split asymptotic
subtraction, poles s = j+1/2 with residues -c_j, realizes I(1+it) = O(e^{-pi t})).
- Anchors: E_Ram(1/4) diff 3.34e-11; E_Ram(2) = -8/135 to 7.17e-43; I_lit(1/4) vs I_cont(1/4) diff 3.63e-11;
  identity at 1/4 residual 2.46e-11; C(1) = 0.624811750599 (anchor 0.6248).
- I(1+ig1): |I| = 5.381e-20 vs e^{-pi g1} = 5.19e-20 (consistent).
- Main: E_Ram(1 - i g1) = (-0.0162293492981183255 - 0.0015785779665235793j), E_series diff 1.71e-12;
  sqrt(2pi)E_Ram = R(rho_1) EXACTLY (zeta(rho_1)=0, |I| ~ e^{-pi g1} ~ 0); **identity residual 2.53e-25**.
- C(1 - i g1) = R(rho_1) - I = R(rho_1); **|C(1 - i g1)| = 0.0408729308** — sits at the LOWER edge of the
  historical |C(1+it)| window [0.0409, 0.1035] (`NOTE_C_rouche.md`), consistent with the window's low end near
  t ~ 5. No Rouché claim at the zero itself (|zeta| = 0 there).

**T45 — height sweep R(1/2+it), t = 1..100 (`[numeryka]`).** Re R < 0 on the whole grid (6/6: -0.0787, -0.0626,
-0.1004, -0.0526 at g1, -0.0526@30 wait no: -0.0526@30, -0.1031@100); route diffs <= 2.8e-41 at every height;
floor claim |R| >= 0.0313780143 holds (grid min 0.04087 at g1).

**DJ erratum (resolved).** The AGENTS-recorded DJ list (coefficients of n^{-(j+1)} in 1/Gamma*) was WRONG at
j=7 and j=8: correct values are **a[7] = +534703531/902961561600** (AGENTS had wrong sign AND wrong denominator
902043072000) and **a[8] = -4483131259/86684309913600** (AGENTS had wrong sign). The deliverable now GENERATES
the coefficients programmatically (`build_cs(N)`: h(u) = sum_{n>=1} B_{2n}/(2n(2n-1)) u^{2n-1}, a = exp(-h) via
k a_k = -sum_m m h_m a_{k-m}, Bernoulli B2..B24) with exact-rational assertions; independent numeric extraction
at x = 30..600 confirms b7 -> +0.00059216643. Full generator output through a[24] computed.

**Honest summary (what converges ON the line).** The literal series sum phi_s(n) and the literal I(s) DIVERGE at
Re s = 1 (T3 divergence map; also Remark 2.10.2 disjoint strips). Valid on the line: E_Ram, the already-continued
E_series reading, I_cont, and the master double-integral (route iii) — the third convergent evaluator of R on the
line, confirming R(rho_1) to 4.4e-14 and pinning the realness subtlety (split, not naive Re).

**Traps (do not repeat).**
- The stale-T3 failure mode: never test an identity at Re s = 1 with the literal divergent sum/integral; only
  E_Ram / E_series / I_cont are honest there. A "passing" literal check at Re s < 1/2 does not license the same
  route at Re s = 1. (Two stale T3 runs, |lhs-rhs| ~ 0.5 and 1.0, were trimmed from the log and the log
  regenerated with only the honest runs.)
- The split-weight subtlety (T1b): for complex c_k = k^{-s} use R(s)/sqrt(2pi) = Re T(a) + i Re T(b) with
  T(b) = -i(T(c) - T(a)); the naive Re T(c) errs by -Im T(b) (1.227e-3 at rho_1).
- DJ: never hard-code the 8-term AGENTS list (j=7/j=8 wrong); generate from Bernoulli numbers and assert the
  exact rationals.
- Hurwitz tails: always `mp.zeta(s+1+j, N+1)`, NEVER zeta(s+1+j) - partial sum (catastrophic cancellation past
  j ~ 12); NEVER NSum/EulerMaclaurin on R near Re s = 1/2 (explodes ~1e29).
- T2 caveat: a Newton seed at a poorly aligned t converges to a Riemann-image zeta_* zero; read the converged
  Re before declaring (expected window [0.528, 0.555]).
- Console cp1252 (ASCII prints); `mp.mpf(Fraction)` raises; two-arg `mp.gammainc(z,w)` is the UPPER gamma;
  `mpf` formatting via `mp.nstr`; PowerShell single-quote paths, never inline `python -c` with `$`.

*Source: numerics/ch_critline_checks_2026-12-14.py (blocks T1, T1b, T2, T3, T45); log
numerics/_critline_checks.log; machinery ported from numerics/ch_D_proof_2026-12-13.py (route iii) and
numerics/ch13_C_rouche.py (E_series / R_of_w).*
