# Supplementary notes

Standalone notes that accompany the monograph *Extended Gamma Functions from Lambert W: Master Action, Parity Split,
and the Gamma-Star Zeta Function* (`../main.pdf`). The first six notes were part of an earlier, longer version of the monograph;
the monograph keeps a short summary of each and states the results that it uses. The seventh note is a work
in progress on a new topic and is not used by the monograph. Each folder contains the LaTeX
sources, a driver `main_<note>.tex`, the local bibliography `references.tex` and the compiled PDF `main_<note>.pdf`.

| Folder | PDF | Pages | Content | Status of its results |
|---|---|---|---|---|
| `analogs/` | `main_analogs.pdf` | 49 | Classical analogs: the analogs of the classical representations of $\zeta$ for $\zst$ (star-Stieltjes constants, pole ladder, functional-equation defect, star-theta, star-eta, prime-power counting, Lambert index swaps, Möbius-, Liouville- and totient-star functions, the star divisor problem and the small-$v$ asymptotics of the kernel $\mathcal W$, Lindelöf exponent, moments, universality) | proved, except `prob:cumulant` (open), full Voronin universality (open; only weak universality with fixed tolerance $\delta_K$ is proved; see P28), and hypothesis (H) of `cor:muphi-phi` (conditional, not proved; see P22) |
| `prob/` | `main_prob.pdf` | 16 | The probabilistic bridge: the zeros of $\Upsilon=\Yo/\Ye$ as Gamma-median fixed points and the Hadamard obstruction for $\Yo$, the complex zero ladder (numerical; closed forms of the constants $C$, $\omega$ conditional on a uniform remainder bound), the Borel--Tanner hierarchy and its cubic ODE, the hyperbolic proof of Watson's positivity theorem for $g=-6H''$ (statement in the monograph), Choi's expansion and the exact median identity, strict $\mathrm{PF}_2$ (proved) and $\mathrm{PF}_3$ (analytic modulo an exact-rational Taylor--Bernstein certificate) of the kernel $\varrho$, and failure of $\mathrm{PF}_4$ (interval-certified) | strict PF$_2$ proved; strict PF$_3$ proved modulo exact-rational certificate; PF$_4$ failure interval-certified; except `prop:yo-constants` (conditional) and `obs:yo-ladder`, `obs:pf3-Q` (numerical) |
| `padic/` | `main_padic.pdf` | 21 | $p$-Adic arithmetic of the Nemes, Choi and Fuss--Catalan sequences (exact $3$-adic valuation theorem, Kummer carries, four-family incidence census through $p \le 523$, the numerator bridge $O_m$, the Fuss--Catalan sporadic-prime law); a draft of a separate paper | proved, except `conj:p5-clean`, `conj:Om-nonDfinite`, `prob:frob-cartier` (open) |
| `defect/` | `main_defect.pdf` | 11 | Two delimiting results for the Euler--Maclaurin defect $\F$: the proof of the solenoid non-invertibility of the tree measure and the proof outline of the trans-series purity conjecture | theorem proved modulo two interval-arithmetic computations (Certificate, interval arithmetic); conjecture open |
| `hurwitz/` | `main_hurwitz.pdf` | 11 | The Hurwitz-type star zeta function $\zst(s,a)$: series representation, meromorphic continuation, poles, star-Stieltjes constants $\gamma_n^*(a)$ | proved |
| `hyperU/` | `main_hyperU.pdf` | 5 | Hypergeometric-$\mathcal U$ representations of $Y_{\mathrm e}$ and $Y_{\mathrm o}$ | proved |
| `scaled/` | `main_scaled.pdf` | 10 | The scaled Gamma-star zeta family $\zst_\alpha(s)=\sum_{n\ge1}n^{-s}\Gamma^*(n)^{-\alpha}$ ($\alpha=0$: $\zeta$; $\alpha=1$: $\zst$): definition, elementary properties (including $F_{\mathrm L,\alpha}(1)<0$ for $0<\alpha<11.1369\ldots$), zero-free half-plane, pole ladder; programme of study; numerical observations (work in progress) | Sections 1.1-1.2 proved (Proposition 1.4: sign of $F_{\mathrm L,\alpha}(1)$ for $0<\alpha<11.1369\ldots$); Section 1.4 records numerical observations (not proofs); programme (Section 1.3) otherwise open |

`work_preamble.tex` is the common preamble of the notes. The open problems and the research map are consolidated in `OPEN_PROBLEMS.md`.

## Reading order and notation

The notes use the notation of the monograph and the numbering of its results: a reference of the form
"Theorem 2.x" or "Proposition 1.x" points to `../main.pdf`; results of a note are numbered locally within that
note. Literature citations [n] refer to the local bibliography at the end of each note (`references.tex`), which lists the
entries of the monograph's `../bibliography.tex` cited in that note, in order of first citation.

## Building the PDFs

The notes read the labels of the monograph from `main.aux`, so the monograph must be compiled first with the
intermediates kept. From the repository root:

```
tectonic --keep-intermediates --keep-logs main.tex
python verify/make_note_bibliographies.py   # regenerates references.tex (only after editing a note or bibliography.tex)
tectonic --keep-logs supplementary/analogs/main_analogs.tex
tectonic --keep-logs supplementary/padic/main_padic.tex
tectonic --keep-logs supplementary/defect/main_defect.tex
tectonic --keep-logs supplementary/hurwitz/main_hurwitz.tex
tectonic --keep-logs supplementary/hyperU/main_hyperU.tex
tectonic --keep-logs supplementary/scaled/main_scaled.tex
tectonic --keep-intermediates --keep-logs supplementary/prob/main_prob.tex
```

The numerical checks of the notes are part of `../verify/run_core_checks.py`; the numerical observations of the note `scaled/` are produced separately by `../numerics/scaled_family.py` (report `../numerics/scaled_family.txt`).
