# Extended Gamma Functions from Lambert W

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25584037.svg)](https://doi.org/10.5281/zenodo.25584037)

Clean, self-contained arXiv/GitHub edition of the monograph:
**Extended Gamma Functions from Lambert W: Master Action, Parity Split, and the Gamma-Star Zeta Function** (Mariusz Kaleta).

The compiled monograph is [`main.pdf`](main.pdf) (102 pages). A short 4-page guide to the main objects, results and their statuses is [`overview.pdf`](overview.pdf) (source `overview.tex`).

## Structure

### Monograph

- `main.tex` — master LaTeX driver (3 chapters + Appendix A + bibliography)
- `ch1_master.tex` — Chapter 1: master action 𝒢(p), the branch parity split (W₀ / W₋₁), Cauchy product for C[2k], bilinear Bernoulli and C[2m]² identities, the C₀ tetrahedron, uncrossed Bose integrals, Bernstein asymmetry, and the master double-integral operator D[F]
- `ch2_zst.tex` — Chapter 2: the Gamma-star zeta function ζ_Γ*(s), triple unification E(m), real zeros and ψ_a(x), Bohr zeros in Re s > 1, Lehmer cluster-Rouché transport (numerical), E(¼+it) ≠ 0 (proved; the grid check on |t| ≤ 3 is certified by `numerics/ch2_E_nonvanishing_cert.py`), the exact zero abscissa Θ* = σ₀, and the statements of two delimiting results from 𝓕 (trans-series purity conjecture and solenoid non-invertibility of the tree measure)
- `ch3_prob.tex` — Chapter 3: the probabilistic interpretation — lower-incomplete-gamma closure, Borel(1)/Galton–Watson reading of the weights of ζ_Γ*, Choi's expansion, the continuous θ_s and the density g = −6H″ (positivity: Watson's theorem, statement only; Laplace transform and derivatives at 0 proved), and a summary of the companion note `supplementary/prob/`
- `app_tables.tex` — Appendix A: compact transform dictionary and exact rational tables
- `bibliography.tex` — clean bibliography (literature links only — the mathematical content is self-contained)

### Supplementary notes (`supplementary/`)

Seven standalone notes, each with LaTeX sources and a compiled PDF; see `supplementary/README.md`. Six of them were
part of an earlier version of the monograph; `scaled/` is a work in progress on a new topic.

| Folder | PDF | Content |
|---|---|---|
| `supplementary/analogs/` | `main_analogs.pdf` | Classical analogs: representations of ζ and their counterparts for ζ_Γ* (star-Stieltjes constants, star-theta, star-eta, Lambert index swaps, Möbius-, Liouville- and totient-star functions, the star divisor problem, Lindelöf exponent, moments, universality) |
| `supplementary/prob/` | `main_prob.pdf` | The probabilistic bridge: zeros of Υ = Y_o/Y_e as Gamma-median fixed points and the Hadamard obstruction, the zero ladder (numerical; closed forms of its constants conditional), Borel–Tanner hierarchy and cubic ODE, hyperbolic proof of Watson's positivity theorem for g = −6H″, Choi's expansion, strict PF₂ and PF₃ (PF₃ analytic modulo an exact-rational Bernstein certificate; the failure of PF₄ computer-assisted) of the kernel ϱ |
| `supplementary/padic/` | `main_padic.pdf` | p-adic arithmetic of the Nemes, Choi and Fuss--Catalan sequences (draft of a separate paper) |
| `supplementary/defect/` | `main_defect.pdf` | The Euler--Maclaurin defect 𝓕: proof of the solenoid non-invertibility theorem, proof outline of the trans-series purity conjecture |
| `supplementary/hurwitz/` | `main_hurwitz.pdf` | The Hurwitz-type star zeta function ζ_Γ*(s, a) |
| `supplementary/hyperU/` | `main_hyperU.pdf` | Hypergeometric-𝒰 representations of Y_e and Y_o |
| `supplementary/scaled/` | `main_scaled.pdf` | The scaled Gamma-star zeta family ζ_Γ*,α(s) = Σ n⁻ˢ/Γ*(n)ᵅ (α = 0: ζ; α = 1: ζ_Γ*): definition, elementary properties (including the sign of F_{L,α}(1) for 0 < α < 11.1369…), pole ladder, programme of study, numerical observations (work in progress) |

- `supplementary/OPEN_PROBLEMS.md` — consolidated open problems and research map of the monograph and the notes
- `supplementary/work_preamble.tex` — common preamble of the notes; the notes are compiled from the repository root after `main.tex`, cross-references to the monograph being read from `main.aux` (xr-hyper)

### Verification

- `verify/run_core_checks.py` — standalone deterministic verification suite (Python `Fraction` + `mpmath`)
- `numerics/` — a selection of the per-chapter verification scripts (most cited in the text; one exploratory script is marked as not referenced):
  - `ch_YeY_productlog.py` — the x-variable ProductLog forms of Y_e and Y, the one-sided Laplace transforms, the branch composites (`eq:YeY-branch`) and the full-sector Laplace transform (`eq:rho-full-L`), 60 checks
  - `ch_pasted_branchpair.py` — the convergent C-series for the Lambert branch pair and the truncated double half-zeta ladder `D_{K,I}` at z = 1/2, 1, 2 (numerics only; the ladder is Gevrey-1 asymptotic, not exact at fixed truncation)
  - `ch_p5_noaccel.py` — the closed-form 5-adic theorem G₅(m), singleton-cohort census, and the contrast with p = 7
  - `ch_p_adic_ext.py` — the p-adic extension census: greedy form v_p(den E(m)) = q − P_g for p ∈ {7, 11, 13, 17, 19}, fresh drops at p = 23, 29, 31, the carry bound (†) to m = 300, and Channel-B residue classes
  - `ch_hyperU_YeYo.py` — the Y_e / Y_o Hypergeometric-U representations of the note `supplementary/hyperU/` (`thm:hyperU-Ye`, the branch-safe ports), 75 checks
  - `ch_critline_checks.py` — the critical-line checks of Chapter 2 at the first zero ρ₁: R(ρ₁) by three routes, the master double-integral at complex weight, the perturbed zero w₁*, and the E-linchpin identity (run blockwise: `$env:TBLK='T1'` etc.)
  - `ch2_stieltjes_star.py` — the Stieltjes-star chain of the note `supplementary/analogs/` and the critical-line defect of Proposition `prop:D-sharp` (blocks T1--T9; the full run takes over half an hour)
  - `ch2_R_floor_interval.py`, `ch2_conjC_Dbound.py` — interval enclosures behind Proposition `prop:R-floor` and Remark `rem:conjC` (reduced runs in the verification suite)
  - `ch_Theta_sharpen.py` — the exact-torus envelope bound Θ* < 1.032634312039… (≈3650× tighter than the triangle bound; dps-40 sign check, conditional on the per-prime inequalities)
  - `ch2_theta_envelope_interval.py` - interval-arithmetic certificate of that envelope (coefficients u0,u1,u2, constants varsigma_k, epsilon_k, and B4(sigma) > 0 on [1.0326344, 1.0869]) and exact proof of the Binet--Stieltjes remainder sign e3, e4 < 0 for all n; certified bound Theta* < 1.0326344, still conditional on the per-prime inequalities (prints `CERTIFICATE PASSED`)
  - `ch2_remainder_cert.py` — interval-arithmetic certificate of the constants A₂, A₂,log, C_log of Lemma `lem:remainder` (mpmath `iv`, 40 digits)
  - `ch2_solenoid_certificate.py` — interval-arithmetic certificate of the two finite computations behind Theorem `thm:solenoid` (witness in `solenoid_witness.json`, output in `solenoid_certificate.out`)
  - `ch2_sigma0_cert.py` — interval-arithmetic certificate for Proposition `prop:Flambda-zero`: the Liouville surrogate F_L has a simple real zero σ₀ in [C − 2⁻²⁸, C + 2⁻²⁸], C = 277191681/2²⁸, and F_L(1) < 0 (e-split identity, Euler–Maclaurin enclosures of ζ, ζ′, ζ″; report `ch2_sigma0_cert.txt`)
  - `ch2_Fpos_cert.py` — interval-arithmetic certificate for Proposition `prop:Flambda-zero`(iii): F_L(σ) > 0 for every σ > σ₀ (analytic on σ ≥ 3/2, monotonicity on a 469-point grid of [U, 3/2]; report `ch2_Fpos_cert.txt`)
  - `ch2_theta_step5.py` — independent check of Step 5 of the proof of Θ* = σ₀ (Theorem `thm:Theta-exact`)
  - `ch2_prod_mellin_constant.py` — the constant C_W of the small-v asymptotics of the kernel W (note `supplementary/analogs/`)
  - `ch3_pf3_certificate.py` — certificate that the kernel ϱ is strictly PF₃ but not PF₄ (Theorem `thm:pf3-strict`; prints `CERTIFICATE PASSED`)
  - `ch3_pf3_bernstein.py` - exact-rational Taylor--Bernstein certificate of N(w) > 0 on [1/2, 99/100] (the analytic part of the strict PF3 property; prints `CERTIFICATE PASSED`)
  - `denPm_exact.py` - exact denominators of the Fuss--Catalan polynomials P_m(d): den P_m = 1 for m <= 18, den P_19 = 29, den P_22 = 31, den P_27 = 23 (no further exceptions for m <= 36)
  - `ch4_four_families_census.py` — four-family irregularity census for the odd primes p ≤ 523 (Kummer and both Nemes predicates by exact recurrences mod p)
  - `ch4_choi_exact_run.py` — exact rational Gamma-median coefficients (written $\mathsf{c}_k$ in the text, `c_k` in the scripts) for the Choi predicate, run with checkpoints (`_choi_ckpt_*.pkl`, not tracked)
  - `inv_L5_alpha.py` — exploratory numerics from §5 of the separate research plan `RESEARCH_PLAN_LAMBERT_POLYLOG` (not referenced in the monograph text): complete monotonicity of 1 − w(s)^α up to n = 6, the behavior of w(s)^α/s as s → 0, and the kernel comparison 2k − k∗k
  - `plot_pi_a.py` — the plot `plots/pi_a.png` used in `supplementary/analogs/`
  - `scaled_family.py` — the numerical observations of the note `supplementary/scaled/`: weights, coefficients d_j(α), reference values of ζ_{Γ*,α}, remainder decay, the signs of the residues d_j(α), and the sign of F_{L,α}(1) on an α-grid and beyond (report `scaled_family.txt`)

## Build & Verify

All scripts are deterministic (fixed precision, no random seeds) and self-contained. Beyond the Python standard library they use `mpmath`, `sympy` and `numpy`; a few optional scripts additionally require `scipy`, `matplotlib` or `python-flint` (see `requirements.txt`).

```powershell
# Compile the monograph (Tectonic / XeLaTeX; pdflatex also works)
tectonic --keep-intermediates --keep-logs main.tex

# Compile the supplementary notes (they read main.aux)
tectonic --keep-logs supplementary/analogs/main_analogs.tex   # likewise prob/, padic/, defect/, hurwitz/, hyperU/, scaled/

# Run all core algebraic, analytic, probabilistic, and p-adic checks
# (about 30-35 minutes on one core; -u streams progress without buffering)
python -u verify/run_core_checks.py

# Per-chapter scripts cited in the text
python numerics/ch_YeY_productlog.py   # ~1 min: 60 checks
python numerics/ch_p5_noaccel.py      # ~1 s: exhaustive 5-adic census
python numerics/scaled_family.py      # ~2.5 min: numerical observations of the note supplementary/scaled/

# Requirements
pip install -r requirements.txt        # core: mpmath, sympy, numpy (see comments for optional packages)
```

## Open problems and research map

See `supplementary/OPEN_PROBLEMS.md`.

## How to cite

Kaleta, M. (2026). *Extended Gamma Functions from Lambert W: Master Action, Parity Split, and the Gamma-Star Zeta Function* (Version 1.0.0). Zenodo. https://doi.org/10.5281/zenodo.25584037

BibTeX entry: `CITATION.bib`; CFF metadata: `CITATION.cff`.

## License

MIT License (see `LICENSE`). Citation metadata is in `CITATION.cff` (CFF) and `CITATION.bib` (BibTeX).

*No statement about the Riemann Hypothesis is asserted anywhere in this work.*
