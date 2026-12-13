# Extended Gamma Functions from Lambert $W$ (`V4_arXiv`)

Clean, self-contained arXiv/GitHub edition of the monograph:
**Extended Gamma Functions from Lambert $W$: Master Action, Parity Split, the Gamma-Star Zeta Function, and $p$-Adic Arithmetic** (Mariusz Kaleta).

## Structure

- `main.tex` — master LaTeX driver (4 chapters + Appendix A + bibliography)
- `ch1_master.tex` — Chapter 1: Master action $\mathcal{G}(p)$, branch parity split ($W_0/W_{-1}$), Cauchy product for $C[2k]$, bilinear Bernoulli & $C[2m]^2$ identities, $C_0$ tetrahedron, uncrossed Bose integrals, Bernstein asymmetry, and the master double-integral operator $D[F]$
- `ch2_zst.tex` — Chapter 2: The Gamma-star zeta function $\mathcal{Z}_{\Gamma^*}(s)$, triple unification $E(m)$, real zeros and $\psi_a(x)$, Bohr zeros in $\operatorname{Re} s > 1$, Lehmer cluster-Rouché transport, unconditional $E(\tfrac14+it)\neq 0$, and the two delimiting theorems from $\mathcal{F}$ (purity and solenoid non-invertibility)
- `ch3_prob.tex` — Chapter 3: The probabilistic bridge — lower-incomplete-gamma closure, zeros of $Y_{\mathrm{o}}$ and Hadamard obstruction, Borel$(1)$/Galton--Watson trees, Riccati dynamics, median-defect density $g=-6H''$, Choi's expansion, and unconditional strict $\mathrm{PF}_3$ positivity
- `ch4_padic.tex` — Chapter 4: $p$-adic arithmetic — exact $v_3$ theorem, Kummer carries, four independent irregularity families (through $p\le 523$), OEIS numerator bridge $O_m$, Fuss--Catalan sporadic-prime law, and the Frobenius/Cartier open problem *(modular: can also be extracted as a standalone preprint)*
- `app_tables.tex` — Appendix A: compact transform dictionary and exact rational tables
- `bibliography.tex` — clean bibliography (26 entries; literature links only — the mathematical content is self-contained)
- `verify/run_core_checks.py` — standalone deterministic verification suite (Python `Fraction` + `mpmath`)
- `numerics/` — the per-chapter verification scripts cited in the text:
  - `ch_YeY_productlog.py` — the $x$-variable ProductLog forms of $Y_e$, $Y$, the one-sided Laplace transforms, and the boxed $x$-variable identities (`eq:YeW`, `eq:YW`), 51 checks
  - `ch_p5_noaccel.py` — the closed-form 5-adic theorem $G_5(m)$, singleton-cohort census, and the contrast with $p=7$
  - `ch_p_adic_ext.py` — the $p$-adic extension census: greedy form $v_p(\operatorname{den}E(m))=q-P_g$ for $p\in\{7,11,13,17,19\}$, fresh drops at $p=23,29,31$, the carry bound (†) to $m=300$, and Channel-B residue classes
  - `ch_hyperU_YeYo.py` — the $Y_e$/$Y_o$ Hypergeometric-$U$ representations of Chapter 1 (`thm:hyperU-Ye`, the branch-safe ports), 75 checks
  - `ch_critline_checks.py` — the critical-line checks of Chapter 2 at the first zero $\rho_1$: $R(\rho_1)$ by three routes, the master double-integral at complex weight, the perturbed zero $w_1^*$, and the $E$-linchpin identity (run blockwise: `$env:TBLK='T1'` etc.)
  - `ch_Theta_sharpen.py` — the exact-torus certified bound $\Theta_* < 1.032634312039\ldots$ ($\sim3650\times$ tighter than the triangle bound)

## Build & Verify

All scripts are deterministic (fixed precision, no random seeds) and self-contained — only `mpmath` and `sympy` beyond the Python standard library.

```powershell
# Compile PDF (Tectonic / XeLaTeX; pdflatex also works)
tectonic --keep-logs main.tex

# Run all core algebraic, analytic, probabilistic, and p-adic checks (~3 seconds)
python verify/run_core_checks.py

# Per-chapter scripts cited in the text
python numerics/ch_YeY_productlog.py   # ~1 min: 51 checks
python numerics/ch_p5_noaccel.py       # ~1 s: exhaustive 5-adic census

# Requirements
pip install -r requirements.txt        # mpmath, sympy
```

*No statement about the Riemann Hypothesis is asserted anywhere in this work.*
