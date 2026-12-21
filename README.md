# Extended Gamma Functions from Lambert W

Clean, self-contained arXiv/GitHub edition of the monograph:
**Extended Gamma Functions from Lambert W: Master Action, Parity Split, and the Gamma-Star Zeta Function** (Mariusz Kaleta).

## Structure

- `main.tex` — master LaTeX driver (3 chapters + Appendix A + bibliography)
- `ch1_master.tex` — Chapter 1: master action 𝒢(p), the branch parity split (W₀ / W₋₁), Cauchy product for C[2k], bilinear Bernoulli and C[2m]² identities, the C₀ tetrahedron, uncrossed Bose integrals, Bernstein asymmetry, and the master double-integral operator D[F]
- `ch2_zst.tex` — Chapter 2: the Gamma-star zeta function ζ_Γ*(s), triple unification E(m), real zeros and ψ_a(x), Bohr zeros in Re s > 1, Lehmer cluster-Rouché transport (numerical), E(¼+it) ≠ 0 (proved modulo two explicit finite numerical inputs), the exact zero abscissa Θ* = σ₀, and the statements of two delimiting results from 𝓕 (trans-series purity conjecture and solenoid non-invertibility of the tree measure)
- `ch3_prob.tex` — Chapter 3: the probabilistic bridge — lower-incomplete-gamma closure, zeros of Y_o and the Hadamard obstruction, Borel(1)/Galton–Watson trees, the cubic Abel equation and the Borel--Tanner hierarchy, the median-defect density g = −6H″, Choi's expansion, strict PF₂ log-concavity (proved), and the PF₃ analogue (numerical observation)
- `work/padic/` — the former Chapter 4 (p-adic arithmetic of the Nemes, Choi and Fuss--Catalan sequences: exact v₃ theorem, Kummer carries, an incidence census of four irregularity families (through p ≤ 523), the OEIS numerator bridge O_m, the Fuss–Catalan sporadic-prime law, and the Frobenius/Cartier open problem), kept as the draft of a separate paper with its own driver `work/padic/main_padic.tex` (`ch4_padic.tex` is the chapter text)
- `work/analogs/` — the former Sections 2.6--2.11: the analogs of the classical representations of ζ (star-Stieltjes constants, pole ladder, functional-equation defect, star-theta, star-eta, prime-power counting, Lambert index swaps, Möbius-, Liouville- and totient-star functions, the star divisor problem, Lindelöf exponent, moments, universality), with its own driver `work/analogs/main_analogs.tex`
- `work/defect/` — the former Section 2.5: the proof of the solenoid non-invertibility theorem and the proof outline of the trans-series purity conjecture for 𝓕, with its own driver `work/defect/main_defect.tex`
- `work/hyperU/` — the former Section 1.8: the hypergeometric-𝒰 representations of Y_e and Y_o, with its own driver `work/hyperU/main_hyperU.tex`
- `work/hurwitz/` — the supplementary note on the Hurwitz-type star zeta function ζ_Γ*(s, a) (the former Section 2.12, summarized in a closing remark of Chapter 2), with its own driver `work/hurwitz/main_hurwitz.tex`
- `work/work_preamble.tex` — the common preamble of the five standalone notes; the notes are compiled from the repository root (`tectonic --keep-logs work/padic/main_padic.tex`, and likewise for the other four directories) after `main.tex` (`--keep-intermediates --keep-logs`, which provides `main.aux`), cross-references to the monograph being read from `main.aux` (xr-hyper)
- `app_tables.tex` — Appendix A: compact transform dictionary and exact rational tables
- `bibliography.tex` — clean bibliography (42 entries; literature links only — the mathematical content is self-contained)
- `verify/run_core_checks.py` — standalone deterministic verification suite (Python `Fraction` + `mpmath`)
- `numerics/` — the per-chapter verification scripts cited in the text:
  - `ch_YeY_productlog.py` — the x-variable ProductLog forms of Y_e and Y, the one-sided Laplace transforms, and the boxed x-variable identities (`eq:YeW`, `eq:YW`), 51 checks
  - `ch_p5_noaccel.py` — the closed-form 5-adic theorem G₅(m), singleton-cohort census, and the contrast with p = 7
  - `ch_p_adic_ext.py` — the p-adic extension census: greedy form v_p(den E(m)) = q − P_g for p ∈ {7, 11, 13, 17, 19}, fresh drops at p = 23, 29, 31, the carry bound (†) to m = 300, and Channel-B residue classes
  - `ch_hyperU_YeYo.py` — the Y_e / Y_o Hypergeometric-U representations of the supplementary note `work/hyperU/` (the former Section 1.8; `thm:hyperU-Ye`, the branch-safe ports), 75 checks
  - `ch_critline_checks.py` — the critical-line checks of Chapter 2 at the first zero ρ₁: R(ρ₁) by three routes, the master double-integral at complex weight, the perturbed zero w₁*, and the E-linchpin identity (run blockwise: `$env:TBLK='T1'` etc.)
  - `ch2_stieltjes_star.py` - the Stieltjes-star chain of the supplementary note `work/analogs/` (the former Sections 2.6--2.11) and the critical-line defect of Proposition `prop:D-sharp` (blocks T1--T9; the full run takes over half an hour)
  - `ch_Theta_sharpen.py` — the exact-torus certified bound Θ* < 1.032634312039… (≈3650× tighter than the triangle bound)
  - `ch2_remainder_cert.py` — interval-arithmetic certificate of the constants A₂, A₂,log, C_log of Lemma `lem:remainder` (mpmath `iv`, 40 digits)
  - `ch2_solenoid_certificate.py` — interval-arithmetic certificate of the two finite computations behind Theorem `thm:solenoid` (witness in `solenoid_witness.json`, output in `solenoid_certificate.out`)
  - `ch3_pf3_certificate.py` — certificate that the kernel ϱ is strictly PF₃ but not PF₄ (Theorem `thm:pf3-strict`; prints `CERTIFICATE PASSED`)
  - `ch4_four_families_census.py` — four-family irregularity census for the odd primes p ≤ 523 (Kummer and both Nemes predicates by exact recurrences mod p)
  - `ch4_choi_exact_run.py` — exact rational Gamma-median coefficients (written $\mathsf{c}_k$ in the text, `c_k` in the scripts) for the Choi predicate, run with checkpoints (`_choi_ckpt_*.pkl`, not tracked)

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

## Notes

- `notes/OPEN_ITEMS.md` - the items still open after the pre-publication audits (pending proofs and certificates, data to be published, research directions)
- `notes/archive/` - the two referee reports and the original research plan, kept for reference
- `notes/zeta-integral-critical-line.md` - working notes on the critical-line checks

*No statement about the Riemann Hypothesis is asserted anywhere in this work.*
