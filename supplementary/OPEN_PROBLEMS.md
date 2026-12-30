# Open problems and research map

Consolidated document for the monograph *Extended Gamma Functions from Lambert W: Master Action,
Parity Split, and the Gamma-Star Zeta Function* and its supplementary notes. It merges the curated
list of open problems with the broader research map of 2026-12-27.

The document has two parts:

- **Part I** lists the curated open problems tied directly to results in the PDFs (`main.pdf` and
  `supplementary/<note>/main_<note>.pdf`). Numbers `1.`–`13.` are the canonical `OP` numbers.
- **Part II** is the extended research map with identifiers `P01`–`P56`, taxonomy, priorities,
  relations between problems, greenfield directions and closed items. The two identifications are
  cross-referenced where they overlap.

---

## Part I. Curated open problems

### 1. Zeros of the Gamma-star zeta function $\zeta_{\Gamma^*}$ (monograph, Chapter 2)

Let $\sigma_0 = 1.0326194784\ldots$ be the simple real zero of the Liouville surrogate $F_{\mathrm L}$ and
$\Theta_{*}$ the zero abscissa of $\zeta_{\Gamma^*}$; by `thm:Theta-exact`, $\Theta_{*} = \sigma_0$, and every zero $\rho$ with
$\mathrm{Re}\rho > 1$ satisfies $\mathrm{Re}\rho \le \sigma_0$. The Bohr zeros of `thm:bohr-zeros` lie in
$\sigma_0 - r_0 < \mathrm{Re}\rho \le \sigma_0$ and accumulate at $\sigma_0$, with $r_0 < 1.01\times10^{-7}$.

1. **Zeros on the line.** Is $m(\sigma) = \min_{\boldsymbol\theta}|\Theta_\sigma(\boldsymbol\theta)| > 0$ exactly for
   $\sigma > \sigma_0$? Equivalently, do the zeros with real parts near $\sigma_0$ lie on $\mathrm{Re} s = \sigma_0$?
   (`prop:abscissae`(iii), `rem:Theta-consequences`.) Theorem `thm:Theta-exact` gives only $\mathrm{Re}\rho \le \sigma_0$.
   Map: **P23**.
2. **Ordinates.** Nothing is proved about the ordinates of the zeros beyond the counting law
   $\mathrm{card}\,\{\rho : |\mathrm{Re}\rho - \sigma_0| < r_0,\ |\mathrm{Im}\rho| \le T\} \gg T$; no single zero with $\mathrm{Re} s > 1$ has been
   located numerically. Map: **P24**.
3. **Residue form of the explicit formula for $\psi_a$.** Under which hypotheses does the zero-sum identity of
   `thm:psia-residue` hold as an identity with a convergent sum? Neither of the two hypotheses stated there is proved.
   Map: **P25**.
4. **Certificates for the remaining numerical inputs.** Can (a) the census of the first four gaps
   (`obs:gap-census`) and (b) the four floating-point inequalities $M_2(1)<0.0217$, $pM_p(1)<0.086$, $U_B<0.987$, $T_B<0.066$ in the proof of `thm:Theta-exact` (`numerics/ch2_theta_step5.py`) be replaced by interval-arithmetic certificates? (The grid check on $|t| \le 3$ in the
   proof of $E(\tfrac14 + it) \ne 0$ (`thm:E-nonvanishing`) is already certified by
   `numerics/ch2_E_nonvanishing_cert.py`.) Map: **P26**.

### 2. The Euler--Maclaurin defect $\mathcal{F}$ (monograph, Section 2.5; note `defect`)

5. **Trans-series purity of $\mathrm{Log}\,\mathcal{F}$** (`conj:purity-F`). Every coefficient of the trans-series of
   $\mathrm{Log}\,\mathcal{F}$ lies in $\mathbb{Q}[\sqrt\pi, B_{2m}]$, and the positive real zeros $z_n$ of $\mathcal{F}$ obey
   $z_n = \tfrac{\pi}{4}(n + \tfrac12)^2 - \tfrac1{12} + \tfrac{\pi}{180 z_n} + \tfrac{\sqrt\pi}{60 z_n^{3/2}} + O(z_n^{-2})$.
   A proof outline is given (Remark `rem:purity-outline`, inputs (H1)--(H5)); input (H3) has not been carried out.
   The conjecture is not used elsewhere in the monograph. Map: **P37**.

### 3. Classical analogs (note `analogs`)

6. **Cumulant limit and sign structure of the coefficients $c^{(a)}_n$** (`prob:cumulant`). Numerically, for distinct
   large primes $p_1, \dots, p_r$,
   $c^{(a)}_{p_1 \cdots p_r} \to \sum_{k=1}^{r}(-1)^{k+1}(k-1)!\,\{r \brace k\}\,A_\Gamma^k$ as $p_i \to \infty$,
   with $A_\Gamma = e/\sqrt{2\pi}$; the limit and the sign structure of the $c^{(a)}_n$ are not proved.
   Map: **P45**.

### 4. $p$-Adic arithmetic of the Nemes, Choi and Fuss--Catalan sequences (note `padic`)

7. **Greedy dominance / $p = 5$ is fully clean** (`conj:p5-clean`). For $p = 5$ the max-$G$ cohort is a singleton
   for every $m \ge 2$; equivalently the closed form of $v_5(\mathrm{den} E(m))$ holds for all $m \ge 2$. The underlying
   no-beater inequality is verified exactly to $m = 300$ only. Map: **P41**.
8. **Non-$D$-finiteness of the numerators $O_m$** (`conj:Om-nonDfinite`). Map: **P42**.
9. **Frobenius/Cartier no-acceleration** (`prob:frob-cartier`): level domination
   $v_p(S_{\ge1}) < v_p(S_0)$ for all odd primes $p$ and all $m \ge p+1$, and the two further parts stated there.
   Map: **P43**.

### 5. Probability (monograph, Chapter 3; note `prob`)

10. **Strict PF$_3$ log-concavity beyond the certified range; the remainder bound (R).** `thm:pf3-strict` (note `prob`) is proved modulo a finite
    exact-rational computation (a Taylor--Bernstein certificate on $[1/2,99/100]$, re-evaluated by `numerics/ch3_pf3_bernstein.py`); the failure of PF$_4$ is
    certified in interval arithmetic by `numerics/ch3_pf3_certificate.py`. The closed forms
    of the ladder constants and the uniqueness of the zero per strip (`prop:yo-constants`, note `prob`) are proved only under the
    explicit uniform remainder bound (R) for the DLMF 8.12.8 expansion, which is not proved; the exhaustion of the zeros of $\Upsilon$
    by the located pairs $s_n,\overline{s_n}$ (`thm:yo-zeros`(ii)) is a hypothesis.
    Map: **P03**, **P06**, **P07**, **P33** (P31 is solved; see §8.7).

### 6. Results stated with a missing step

11. Where the monograph states a result with the status of its proof (certificate, conditional or numerical observation), the details are marked at the place where the result occurs; the graded inputs are the four floating-point inequalities in `thm:Theta-exact` (`numerics/ch2_theta_step5.py`, not interval-certified), the grid hypothesis (H) in `thm:E-nonvanishing` (interval-certified by `numerics/ch2_E_nonvanishing_cert.py`), and the interval-arithmetic certificates in `prop:Flambda-zero` (`numerics/ch2_sigma0_cert.py`, `numerics/ch2_Fpos_cert.py`); see also the status remarks in Chapter 2.
12. In the note `padic`, the four-family incidence census runs through $p \le 523$ with the Choi predicate verified
    through $K = 300$ only (the run to $K = 360$ is incomplete); the remaining census counts of its table are
    exact finite computations not reproduced by the verification script. Map: **P44**.

### 7. The scaled Gamma-star zeta family $\zeta_{\Gamma^*,\alpha}$ (note `scaled`)

13. The family $\zeta_{\Gamma^*,\alpha}(s)=\sum_{n\ge1}n^{-s}\Gamma^*(n)^{-\alpha}$ interpolates between $\zeta$ and $\zeta_{\Gamma^*}$. The note
    proves the elementary properties and the pole ladder of the family and lists the directions of study in its
    subsection 1.3 (Programme): Bohr zeros of $\zeta_{\Gamma^*,\alpha}$ for $\alpha\ne1$ and the counterpart of the Liouville surrogate, the functions
    $\sigma_0(\alpha)$ and $\Theta_{*,\alpha}$, the zero-free half-plane, the real zeros away from $\alpha=1$, the bridges between $\zeta$ and
    $\zeta_{\Gamma^*,\alpha}$, and the numerics. Apart from Proposition 1.4 (`prop:FL-small-alpha`, the sign of $F_{\mathrm L,\alpha}(1)$ for
    $0<\alpha<11.1369\ldots$), none of these questions is answered there; subsection 1.4 records numerical observations
    bearing on items 1, 4 and 6 of the programme (observations only, not proofs).
    Map: **P14**–**P21**, **P54**, **P55**, **P46**.

---

## Part II. Extended research map

### 8.1 Scope and conventions

**Scope.** The map covers the normalized (scaled) Gamma function
$\Gamma^*(x)=\Gamma(x)/(\sqrt{2\pi}\,x^{x-1/2}e^{-x})$ (DLMF 5.11.3), its extensions
($Y_e,Y_o$ from Lambert $W$, master action, powers $\Gamma^{*-\alpha}$), Dirichlet series with
$\Gamma^*$-weights ($\zeta_\Gamma^*$, $\zeta_{\Gamma^*,\alpha}$, Hurwitz/Barnes variants, twists),
their zeros and value distribution, the probabilistic bridge (Gamma median, Ramanujan $\theta_n$,
Borel--Tanner, total positivity $\mathrm{PF}_k$), asymptotics/resurgence/Euler--Maclaurin defect,
$p$-adic arithmetic and numerical certification. Outside the map: the Riemann Hypothesis and
$L$-functions (only as classical analogs), random-matrix theory, and general special functions
beyond $\Gamma^*$, $\Gamma(\cdot,\cdot)$ and $W$.

**Types:** **T** theoretical, **M** methodological, **E** empirical, **A** applied, **Z** resource.
**Maturity:** **G** greenfield, **AK** active, **DO** mature-but-open.

**Internal references:** `[SC-k]` = item $k$ of the programme in subsection 1.3 of
`supplementary/scaled/scaled_star.tex`; `[OP-n]` = item $n$ of Part I above;
`ch1:`, `ch2:`, `prob:`, `analogs:`, `padic:` are LaTeX labels in the monograph or notes.

**External sources:**

- `[DLMF 5.11]` https://dlmf.nist.gov/5.11 — $\Gamma^*$, explicit coefficients $g_k$ (Wrench 1968, Spira 1971, Nemes 2013a), asymptotics of $g_k$ (Boyd 1994, Nemes 2015a)
- `[DLMF 8.12]` https://dlmf.nist.gov/8.12 — uniform expansions of $\Gamma(a,z)$, median (8.12.22), Temme 1996
- `[Nemes2015]` *Error bounds and exponential improvements for the asymptotic expansions of the gamma function and its reciprocal*, Proc. Roy. Soc. Edinb. A (2015)
- `[Nemes-I]` arXiv:1408.0674, `[Nemes-II]` arXiv:1411.1645 — resurgence of the incomplete gamma function; resurgent $\Gamma^*$ formulas (Boyd)
- `[Sauzin]` arXiv:2112.15226 — resurgence of $\Gamma^*$, alien calculus, Stokes phenomenon
- `[Dingle]` arXiv:2205.07163 — Dingle rule, Berry transition, Howls conjecture (verified: J. Phys. A 2022)
- `[Howls2025]` Howls et al., Smoothing of the Higher-Order Stokes Phenomenon, Stud. Appl. Math. 2025, doi:10.1111/sapm.70008 — rigorous proof of Berry smoothing
- `[Paris-U]` arXiv:1611.00548, `[Paris-zeta]` arXiv:2203.07863 — uniform expansions of $\Gamma(a,z)$; $\zeta$ on the critical line via normalized $\Gamma(a,z)$
- `[JCAM2002]` *Error bounds for the uniform asymptotic expansion of the incomplete gamma function*, J. Comput. Appl. Math. (2002)
- `[Choi1994]` K. P. Choi, *On the medians of gamma distributions and an equation of Ramanujan*, Proc. Amer. Math. Soc. 121 (1994) — Knuth's question
- `[Alm2003]` S. E. Alm, Bernoulli 9 (2003) — Gamma median and the Ramanujan sequence, Chen–Rubin conjecture
- `[AdellJodra2008]` Trans. Amer. Math. Soc. 360 (2008) — complete monotonicity of $\theta_n$; `[Adell2005]` Stat. Probab. Lett. — sharp median bounds
- `[RamanSeq]` arXiv:1605.05479 — further properties of $\theta_n$ (Bakan–Ruscheweyh–Salinas 2016); `[Koumandos2013]` Ramanujan J. 30 (2013) — Bernstein function related to Ramanujan's $\theta_n$
- `[Lyon2026]` arXiv:2611.14429 — Gamma median without closed form; Berg–Pedersen 2006/2008
- `[PLOS2021]` PLOS One (2021) — conjectured sharp median bounds
- `[Borel-comp]` arXiv:1409.3113; `[Borel-approx]` arXiv:1912.03219 — Borel and Borel–Tanner distributions
- `[KPB1961]` Karlin–Proschan–Barlow, Pacific J. Math. 11 (1961) — moment inequalities for PF functions
- `[TN-powers]` arXiv:2008.05121 — characterization of $\mathrm{PF}_p$, critical exponents, JKS kernel
- `[Bohr-Beurling]` Math. Ann. (2023) *A note on Bohr's theorem for Beurling integer systems* — counterexample to Helson's conjecture
- `[Beurling-univ]` MDPI Axioms 13 (2024); `[Beurling-density]` arXiv:2211.08716; `[GenDS-univ]` arXiv:2402.00656; `[Bohr-last]` arXiv:2603.23336
- `[Barnes-Lind]` arXiv:2606.02407; `[Barnes-mean]` arXiv:2602.06304; `[Barnes-Laurent]` arXiv:2609.16699; `[Barnes-BM]` arXiv:1906.00344; `[Adamchik]` math/0308086; `[Pick-MG]` arXiv:1601.03167
- `[Gamma-interp]` arXiv:2104.00697 / Numer. Algorithms (2021); `[Gamma-mp]` arXiv:2109.08392
- `[Temme1975]` Math. Comp. 29 (1975)

### 8.2 Taxonomy (A–I)

- **A. Scaled $\Gamma^*$: asymptotics, resurgence, numerics** — A1 Stirling series ($g_k$, inverse $d_j$, large-order asymptotics); A2 resurgence and trans-series of $\Gamma^*$; A3 remainder bounds and exponential improvements; A4 arbitrary-precision numerics and rational approximations; A5 extensions from Lambert $W$ ($Y_e/Y_o$, master action, $\Gamma^{*\pm\alpha}$); A6 inequalities and monotonicity (Robbins, log-convexity, CM).
- **B. Gamma spacing ladder: $\Gamma(a,z)$, median, Ramanujan $Q$** — B1 Temme uniform expansions ($\eta$, erfc) and remainders; B2 diagonal case $Q(1+s,s)$, $\Gamma(a,a+\lambda\sqrt a)$; B3 resurgence of the incomplete gamma function; B4 Gamma median $m_\Gamma(s)$ and Ramanujan $Q$; B5 Ramanujan sequence $\theta_n$ (monotonicity, CM, moments).
- **C. Dirichlet series with $\Gamma^*$-weights** — C1 $\zeta_\Gamma^*(s)$ (finite $J$ representation, pole ladder, absence of functional equation); C2 scaled family $\zeta_{\Gamma^*,\alpha}$ ($d_j(\alpha)$, poles, zero-free plane); C3 Hurwitz and Barnes variants; C4 twists (Liouville, Möbius, totient; star-eta, star-theta); C5 star-Stieltjes constants, residue ladders, deformation $\partial_\alpha$.
- **D. Zero theory and value distribution of $\zeta_\Gamma^*$** — D1 real zeros $N_{\mathbb R}(T)=\tfrac32 T+O(1)$ and spacing formula; D2 Bohr zeros in $\mathrm{Re} s>1$ and abscissa $\Theta_{*}=\sigma_0$; D3 cluster Rouché/Lehmer; D4 nonvanishing of $E(\tfrac14+it)$ and zeros of the spectral lift $E(s)$; D5 explicit formula for $\psi_a$ in residue form; D6 universality and Lindelöf analog.
- **E. Probabilistic bridge** — E1 Borel(1)/Borel–Tanner (negative moments, rationality, ODE); E2 inverse master action ($g=-6H''$, heavy tail); E3 total positivity $\mathrm{PF}_k$ of the kernel $\varrho(p)$; E4 Galton–Watson processes (founder hierarchy, $\lambda<1$); E5 statistics (Gamma medians and quantiles in inference).
- **F. Euler--Maclaurin defect and trans-series** — F1 trans-series purity of $\mathrm{Log}\,\mathcal{F}$ (H1–H5); F2 zero law of the defect $z_n$; F3 solenoid and non-invertibility of the tree measure; F4 ProductLog–PolyLog identity, tail expansion, $W_{-1}$ obstruction.
- **G. $p$-Adic arithmetic and rationality** — G1 $p$-adic valuations of denominators $E(m)$ (greedy dominance, $p=5$ clean); G2 non-$D$-finiteness of numerators $O_m$; G3 Frobenius/Cartier no-acceleration; G4 rational negative moments $\mathbb E[N_k^{-m}]$; G5 Stirling-type congruences and $p$-adic gamma.
- **H. Computations and certificates** — H1 interval-arithmetic certificates ($\sigma_0$, $E\ne0$, $\mathrm{PF}_3$, $\Theta_{*}$); H2 reference implementations and reference values for $\zeta_{\Gamma^*,\alpha}$; H3 standards for computer-assisted proofs ("honesty audit"); H4 arbitrary precision for $\Gamma^*$, $W$, $\Gamma(\cdot,\cdot)$.
- **I. Applications and context** — I1 Beurling systems and Bohr's theorem for generalized Dirichlet series; I2 Barnes analogs (multiple zeta, Lindelöf, Laurent); I3 singularity/saddle-point analysis in combinatorics (tree function, Knuth); I4 $\zeta$ regularization and spectral zeta (physics).

### 8.3 Problems P01–P56

#### A. Scaled Gamma function $\Gamma^*$

| ID | Problem | Type | Maturity | Why open / status | Source |
|---|---|---|---|---|---|
| P01 | Large-order asymptotics of $g_k$ and the full trans-series of the Stirling series | T | DO | DLMF gives only asymptotic expansions of $g_k$; a closed form of all Stokes corrections is not derived | `[DLMF 5.11]`; `[Nemes-I]` |
| P02 | ~~Resurgence of $\Gamma^*$: Dingle rule, Berry transition, Howls conjecture~~ — **CLOSED** (folded into P01) | T | — | Howls conjecture verified (J. Phys. A 2022); Berry smoothing rigorously justified (Howls et al. 2025, Thm. 9.1); Stokes phenomenon of $\Gamma^*$ described in alien calculus (Sauzin 2021). Only the full large-order trans-series remains, as P01 | `[Dingle]`; `[Howls2025]`; `[Sauzin]` |
| P03 | Uniform remainder with explicit constants for Temme's transition expansion | T | DO | the expansion is asymptotic and "does not give an explicit constant"; without it there is no explicit $N_0$ | `[JCAM2002]`; `[DLMF 8.12]`; `prob:prop:yo-constants`, assumption (R) |
| P04 | Arbitrary-precision numerics for $\Gamma^*$ and $W$ at branch cuts; certified rational approximations | M | DO | AAA approximations reach machine precision without rigorous remainders; SciPy reports possible failures near $-1/e$ | `[Gamma-interp]`; `[Gamma-mp]`; SciPy docs |
| P05 | ~~Identity `eq:Yo-refix`: contour rotation for $Y_o(-1/s)$~~ — **SOLVED** (proved by `prop:Yo-refix`; rotation explicitly ruled out) | T | — | `ch1:prop:Yo-refix` proves `eq:Yo-refix` for every $s>0$ by identifying the two lips; `ch1:rem:Y-int-Yo` records explicitly that no contour rotation or closing arc exists | `ch1:prop:Yo-refix`; `ch1:rem:Y-int-Yo` |
| P06 | Explicit $N_0$ for the zero ladder of $\Upsilon$ in strips $-n-1<\mathrm{Re} s<-n$ | T | AK | requires the constant in the DLMF 8.12.8 remainder; same gap as P03 | `prob:prop:yo-constants` |
| P07 | Completeness of the zero set of $\Upsilon$ (C1: $n\ge N_0$; C2: $n<N_0$; C3: $\mathrm{Re} s\ge-1$) | E | AK | numerically one winding per strip for $n\le3000$; no proof; under (R), `prob:prop:yo-constants` settles C1 for $n\ge N_0$, leaving C2 and C3; DLMF 8.13 does not cover $Q(a,a-1)$, $a<0$ | `prob:thm:yo-zeros`; `prob:prop:yo-constants` |
| P08 | Higher-order Robbins-type inequalities for $\Gamma^*$ and complex arguments | T | DO | sharp constants for successive orders are not established; extension to $z\in\mathbb C$ has no consensus | `[DLMF 5.11]`; `ch2:prop:R-floor` |

#### B. Gamma spacing ladder

| ID | Problem | Type | Maturity | Why open / status | Source |
|---|---|---|---|---|---|
| P09 | Gamma median without a closed form: sharp bounds and approximations | T | DO | "no known representation in terms of elementary functions"; the bounds $2^{-1/k}(A+Bk)$ are conjectural | `[Lyon2026]`; `[PLOS2021]` |
| P10 | Ramanujan $\theta_n$: full characterization through complete monotonicity and Koumandos transfers | T | DO | CM of $\theta_n$ and of $4/135-n(\theta_n-1/3)$ is proved; classification of monotonicity-preserving transfers is unknown | `[RamanSeq]`; `[AdellJodra2008]`; `thm:g-positive` |
| P11 | Resurgence of $\Gamma(a,z)$ beyond the Stokes lines | T | AK | author: "estimations ... beyond the lines $\arg a=\mp\omega\pm\pi$ may be obtained ... We do not pursue the details here" | `[Nemes-II]` §3 |
| P12 | $\zeta_\Gamma^*$ on the critical line via normalized $\Gamma(a,z)$ — the Paris analog for $\zeta$ | A | G | for $\zeta$ a uniform expansion exists on $s=1/2+it$; the counterpart for $\zeta_\Gamma^*$ is undeveloped | `[Paris-zeta]` |
| P13 | The $n^{-4}$ coefficient of the Gamma median with a proved remainder | T | AK | value $-20182528/15345358875$ checked numerically up to $n=400$, without remainder bound | `eq:choi-asym` |

#### C. Dirichlet series with $\Gamma^*$-weights

| ID | Problem | Type | Maturity | Why open / status | Source |
|---|---|---|---|---|---|
| P14 | Bohr zeros of $\zeta_{\Gamma^*,\alpha}$ for $\alpha\ne1$; sign of $F_{\mathrm L,\alpha}(1)$ for all $\alpha>0$ | E | G | `prop:FL-small-alpha`: $F_{\mathrm L,\alpha}(1)<0$ for $0<\alpha<11.1369\ldots$; numerical scan negative up to $\alpha=300$ (minimum $\approx-0.405$ at $\alpha\approx23$); the sign for all $\alpha>0$ and the interval exclusion between nodes are open | `[SC-1]`; `prop:FL-small-alpha`; `obs:scaled-family` |
| P15 | Functions $\sigma_0(\alpha)$ and $\Theta_{*,\alpha}$: existence, continuity, monotonicity, asymptotics | T | G | item 2 of the programme; Proposition 1.4 (`prop:FL-small-alpha`) addresses only item 1; none of the questions here is answered | `[SC-2]`; `[OP-13]` |
| P16 | Sharpening the zero-free plane; comparison of $\sigma_{\mathrm{free}}(\alpha)$ with $\sigma_0(\alpha)$ | T | G | `prop:alpha-free` gives only a lower bound for $\lvert\zeta_{\Gamma^*,\alpha}\rvert$; from (5), $\sigma_{\mathrm{free}}(\alpha)$ is nondecreasing and $\sigma_{\mathrm{free}}(\alpha)\le1+\alpha/12+O(\alpha^2)$ as $\alpha\to0^+$; the sharpening and comparison with $\sigma_0(\alpha)$ are open | `[SC-3]`; `scaled_star.tex` |
| P17 | Real zeros of $\zeta_{\Gamma^*,\alpha}$: law $3/2\,T+O(1)$ and spacing formula for $\alpha\ne1$ | E | G | proved for $\alpha=1$; nothing for $\alpha\ne1$; `rem:residue-signs`: the signs of $d_j(\alpha)$ change at $\alpha=\sqrt{144/5}$ | `[SC-4]`; `ch2:thm:zst-realzeros`; `rem:residue-signs` |
| P18 | Star-Stieltjes constants and first-order deformation $\partial_\alpha\zeta_{\Gamma^*,\alpha}$ at $\alpha=0$ | T | G | defined, unresolved | `[SC-5]` |
| P19 | Does $\zeta_\Gamma^*$ or $\zeta_{\Gamma^*,\alpha}$ have any functional equation or partial symmetry? | T | DO | absence of a classical functional equation is proved; partial symmetries unknown | `ch2` §2.1 ("absence of a functional equation") |
| P20 | Hurwitz variant $\zeta_\Gamma^*(s,a)$: zeros, monotonicity in $a$, universality | T | G | residues and the full Laurent pole ladder are proved (`thm:hurst-ladder(i)`, `cor:hurst-pole-ladder`); zero, monotonicity and universality questions are not answered | `supplementary/hurwitz/` |
| P21 | Vanishing poles when $d_j(\alpha)=0$ (e.g. $\alpha=\sqrt{144/5}$) — structure of the continuation | T | G | `thm:zst-alpha-J`(i): the pole at $s=1-j$ is removable when $d_j(\alpha)=0$; `rem:residue-signs`: the sign pattern of the residues changes at $\alpha=\sqrt{144/5}$; what replaces the pole there (values, zeros, factorization) is open | `scaled_star.tex` `lem:dj-alpha`, `thm:zst-alpha-J`, `rem:residue-signs` |
| P22 | Möbius/totient-star twists, star-eta, star-theta: zeros and values | T | AK | the Liouville twist has a certified zero $\sigma_0$; the other twists have no analogous theory | `ch2:prop:Flambda-zero`; `[OP-1]` |
| P54 | Complex-$\alpha$ structure of $\zeta_{\Gamma^*,\alpha}$: zeros, poles and zero-free planes as functions of complex $\alpha$; zeros of the entire function $\alpha\mapsto F_{\mathrm L,\alpha}(1)$ | T | G | the note defines $\alpha\in\mathbb C$ but studies real $\alpha$; complex $\alpha$ is white spot 1 in §8.6 | `[SC-1]`; `scaled_star.tex` `prop:FL-small-alpha`; §8.6 |
| P55 | Smoothly weighted Dirichlet series $\sum n^{-s}w_n$ with $w_n=1-c/n+O(n^{-2})$ and non-multiplicative $w_n$: axioms, zero density, universality | T | G | white spot 2 in §8.6; Beurling theory requires multiplicative weights; the Bohr theorem for generalized systems does not cover this case | §8.6; `[Bohr-Beurling]` |

#### D. Zero theory and value distribution of $\zeta_\Gamma^*$

| ID | Problem | Type | Maturity | Why open / status | Source |
|---|---|---|---|---|---|
| P23 | Do zeros with $\mathrm{Re}\rho$ near $\sigma_0$ lie on $\mathrm{Re} s=\sigma_0$? | T | AK | `thm:Theta-exact` gives only $\mathrm{Re}\rho\le\sigma_0$; positivity $m(\sigma)>0$ exactly for $\sigma>\sigma_0$ is unproved | `[OP-1]`; `ch2:prop:abscissae` |
| P24 | Ordinates of zeros in $\mathrm{Re} s>1$; location of the first zero | E | AK | "no single zero with $\mathrm{Re} s>1$ has been located numerically" | `[OP-2]`; `ch2:thm:bohr-zeros` |
| P25 | Explicit formula for $\psi_a(x)$ in residue form: convergence hypotheses | T | AK | neither of the two hypotheses is proved | `[OP-3]`; `ch2:thm:psia-residue` |
| P26 | Interval certificate for the census of the first four gaps and for the four floating-point inequalities of `thm:Theta-exact` | Z | AK | both are numerical; neither is certified yet — the census (`obs:gap-census`) has no certificate, and the inequalities $M_2(1)<0.0217$, $pM_p(1)<0.086$, $U_B<0.987$, $T_B<0.066$ are checked in floating point only (`numerics/ch2_theta_step5.py`) | `[OP-4a]`; `[OP-4b]`; `ch2:obs:gap-census`; `ch2:thm:Theta-exact` |
| P27 | Cluster Rouché/Lehmer for $\zeta_\Gamma^*$: proof | T | AK | numerical observation only | `ch2:obs:cluster-rouche` |
| P28 | Full Voronin universality for $\zeta_\Gamma^*$ (and $\zeta_{\Gamma^*,\alpha}$) | T | AK | weak universality (fixed tolerance $\delta_K$) is proved; full universality (arbitrary $\varepsilon$, positive lower density) is open — the proof for $\zeta$ uses the Euler product, which $\zeta_\Gamma^*$ lacks; the weights are not multiplicative and $R_\omega(s)$ cannot be regularized independently of $\zeta_\omega(s)$ | `supplementary/analogs/analogs_star.tex` `rem:growth-universality` |
| P29 | ~~Lindelöf hypothesis analog for $\zeta_\Gamma^*$~~ — **SOLVED** in the supplementary note | T | — | the Lindelöf exponent of $\zeta_\Gamma^*$ equals that of $\zeta$: $\mu^*(\sigma)=\mu(\sigma)$ for all $\sigma\in\mathbb R$ (including the pole lines $\sigma=1-j$); the Lindelöf hypothesis for $\zeta_\Gamma^*$ holds iff it holds for $\zeta$ | `supplementary/analogs/analogs_star.tex` `prop:growth-lindelof-moments` |
| P30 | Full classification of zeros of the spectral lift $E(s)$ | T | AK | only nonvanishing of $E(\tfrac14+it)$ is proved | `ch2:thm:E-nonvanishing` |

#### E. Probabilistic bridge

| ID | Problem | Type | Maturity | Why open / status | Source |
|---|---|---|---|---|---|
| P31 | ~~Unconditional proof that $\varrho\notin\mathrm{PF}_\infty$~~ — **SOLVED** (by `thm:bohr-zeros`, modulo the certified `prop:Flambda-zero`) | T | — | follows from `thm:bohr-zeros`; the strict $\mathrm{PF}_3$ proof is analytic modulo the exact-rational Taylor--Bernstein certificate (`numerics/ch3_pf3_bernstein.py`), and the failure of $\mathrm{PF}_4$ is certified by interval arithmetic (`numerics/ch3_pf3_certificate.py`); independent reproduction is P47 | `[OP-10]`; `prob:rem:rho-not-PFinf` |
| P32 | Is $\mathrm{PF}_3$ necessary and/or sufficient for the spacing law (Fuss--Catalan densities)? | T | G | "not settled here" | note `prob`, Delimitation remark |
| P33 | erfc–Stokes balance for complex zeros of $\Upsilon$: from heuristic to proof | T | G | the DLMF 8.12.7 expansion is non-uniform near $\arg a\approx\pi$ | `prob:rem:erfc-stokes` |
| P34 | Moment inequalities under partial total positivity $\mathrm{TP}_k$ | T | DO | "implications when we merely know $r_{s-t}$ is $\mathrm{TP}_k$ ($k<\infty$) remain unresolved" | `[KPB1961]` |
| P35 | Classification of powers preserving TN kernels; JKS kernel | T | AK | the authors pose the open question of classifying TN-preserving composition powers | `[TN-powers]` Remark 4.5 |
| P36 | Subcritical Borel–Tanner $\lambda<1$: moments, log-convexity, total positivity | T | G | the monograph treats only $\lambda=1$; the literature studies approximations and concentration, not $\mathrm{PF}_k$ | `[Borel-approx]`; `[Borel-comp]`; `prob:thm:riccati` |

#### F. Euler--Maclaurin defect

| ID | Problem | Type | Maturity | Why open / status | Source |
|---|---|---|---|---|---|
| P37 | Trans-series purity of $\mathrm{Log}\,\mathcal{F}$: input H3 | T | AK | proof sketch with H1–H5; H3 not carried out | `[OP-5]`; `ch2:conj:purity-F` |
| P38 | Zero law of the defect $z_n$ on the real axis | T | AK | numerical evidence only for $n\le12$ | `ch2:conj:purity-F` |
| P39 | Role and optimality of the hypothesis $\sum_k\lvert c_k\rvert/k<\infty$ in the operator $D[F]$ | T | AK | the hypothesis is imposed in `ch1:thm:master-DF`; weakening it is open | `ch1:thm:master-DF` |
| P40 | Extensions of the solenoid theorem to other tree measures | T | G | the theorem concerns one specific measure | `ch2:thm:solenoid` |

#### G. $p$-Adic arithmetic

| ID | Problem | Type | Maturity | Why open / status | Source |
|---|---|---|---|---|---|
| P41 | Greedy dominance: $p=5$ clean for all $m\ge2$ | T | AK | the no-beater inequality is checked exactly only up to $m=300$ | `[OP-7]` |
| P42 | Non-$D$-finiteness of numerators $O_m$ | T | G | conjecture | `[OP-8]` |
| P43 | Frobenius/Cartier no-acceleration for all odd $p$, $m\ge p+1$ | T | AK | conjecture with three parts | `[OP-9]` |
| P44 | Choi predicate to $K=360$, and reproduction of the remaining census counts of the note `padic` | Z | AK | census through $p\le523$ is done; the Choi predicate is verified to $K=300$ only ($K=360$ incomplete); the remaining table counts are exact finite computations not reproduced by the verification script | `[OP-12]` |
| P45 | Cumulant limit and sign structure of $c^{(a)}_n$ | T | AK | limit and signs unproved | `[OP-6]` |

#### H. Computations and certificates

| ID | Problem | Type | Maturity | Why open / status | Source |
|---|---|---|---|---|---|
| P46 | Reference implementation of $\zeta_{\Gamma^*,\alpha}$ and sign certificate for $F_{\mathrm L,\alpha}(1)$ | Z | G | item 6 of the programme: script and grid/beyond-grid scan exist; `prop:FL-small-alpha` covers $0<\alpha<11.1369\ldots$; an interval certificate for $\alpha\ge11.1369\ldots$ is open | `[SC-6]`; `numerics/scaled_family.py` |
| P47 | Independent reproduction of the PF$_3$ Taylor--Bernstein certificate and the PF$_4$ interval certificate | Z | DO | certificates exist in `numerics/`; no independent implementation in a separate system | `numerics/ch3_pf3_bernstein.py`; `numerics/ch3_pf3_certificate.py` |
| P48 | Standard ("honesty audit") for computer-assisted proofs | M | DO | the policy is ad hoc in the monograph; no community standard | `supplementary/OPEN_PROBLEMS.md`; `numerics/` |
| P49 | Certified value of $W_{-1}$ on the lower lip of the branch cut | Z | AK | standard libraries may return the distant branch $W_{-2}$ at the cut instead of the continuation of $W_{-1}$ | FLINT/SciPy documentation |

#### I. Applications and context

| ID | Problem | Type | Maturity | Why open / status | Source |
|---|---|---|---|---|---|
| P50 | Bohr's theorem for generalized systems; Helson's conjecture after the counterexample | T | AK | counterexample to Helson's conjecture; Bohr condition for perturbed systems in progress | `[Bohr-Beurling]` |
| P51 | Lindelöf analog for Barnes $\zeta_r$, general order without a derivative-growth assumption | T | AK | general-order case under polynomial growth of $\zeta_r'$ | `[Barnes-Lind]` |
| P52 | Pick-function conjecture for multiple gamma functions $G_n$ | T | DO | proved only for $n=3$ | `[Pick-MG]` |
| P53 | Closed forms of $\Gamma_n$ at rational arguments | T | DO | the most general result concerns $z=1/2$ | `[Adamchik]` Prop. 2.2 |
| P56 | "Master action" uniformization via Lambert $W$ for other special functions (Barnes $G$, Kummer $U$) | T | G | white spot 4 in §8.6; no literature found | §8.6 |

### 8.4 Relations between problems

- P06 is a subproblem of P07; P06 depends on P03 (explicit $N_0$ needs the explicit uniform remainder constant).
- P03, P06 and P33 share the same barrier: uniform remainders for the incomplete-gamma expansions.
- P02 was to depend on P01; after P02 was closed, the only remaining part is P01.
- P12 depends on P03 and P11; P13 is a subproblem of P09; P10 partially addresses P09 through the exact identity.
- P15 depends on P14; P16 partially addresses P15; P22 is a subproblem of P14; P46 partially addresses P14.
- P28 depended on P29; after P29 was solved, the obstruction to full universality is only the lack of an Euler product, not growth estimates.
- P27 partially addresses P23; P25 depends on P23 and P24; P31 depended on P23 and is now solved (see §8.7); P32 remains open (it used P31); P47 is an independent-verification subproblem of P31.
- P38 depends on P37; P44 partially addresses P43; P41 and P44 are parallel finite-verification extensions.
- P14 is a special case of P50; P49 is related numerically to P07 and P33.

### 8.5 Priorities (top 14 research questions)

Scoring used in the map: $\text{score}=\text{impact}\cdot0.35+\text{feasibility}\cdot0.25+\text{novelty}\cdot0.25+(6-\text{risk})\cdot0.15$.

| # | ID | Problem | Direction | Maturity | Score |
|---|---|---|---|---|---|
| 1 | P14 | Bohr zeros of $\zeta_{\Gamma^*,\alpha}$ and sign of $F_{\mathrm L,\alpha}(1)$ for all $\alpha>0$ | C2 | G | 4.60 |
| 2 | P15 | $\sigma_0(\alpha)$, $\Theta_{*,\alpha}$: existence, continuity, monotonicity, asymptotics | C2 | G | 4.20 |
| 3 | P18 | Star-Stieltjes constants and deformation $\partial_\alpha\zeta_{\Gamma^*,\alpha}$ at $\alpha=0$ | C5 | G | 3.65 |
| 4 | P21 | Vanishing poles when $d_j(\alpha)=0$ — continuation structure | C5 | G | 3.65 |
| 5 | P17 | Real zeros of $\zeta_{\Gamma^*,\alpha}$ for $\alpha\ne1$: law $3/2\,T+O(1)$ and spacing | C5 | G | 3.60 |
| 6 | P24 | Ordinates of zeros in $\mathrm{Re} s>1$; location of the first zero | D2 | AK | 3.60 |
| 7 | P28 | Full Voronin universality for $\zeta_\Gamma^*$ (weak version is proved) | D6 | AK | 3.60 |
| 8 | P23 | Do zeros near $\sigma_0$ lie on $\mathrm{Re} s=\sigma_0$? | D2 | AK | 3.55 |
| 9 | P36 | Subcritical Borel–Tanner $\lambda<1$: moments, log-convexity, $\mathrm{PF}_k$ | E4 | G | 3.25 |
| 10 | P07 | Completeness of the zero set of $\Upsilon$ (C1–C3) | A5 | AK | 3.20 |
| 11 | P41 | Greedy dominance: $p=5$ clean for all $m\ge2$ | G1 | AK | 3.15 |
| 12 | P25 | Explicit formula for $\psi_a(x)$ in residue form: convergence hypotheses | D5 | AK | 2.95 |
| 13 | P32 | Is $\mathrm{PF}_3$ necessary and/or sufficient for the spacing law? | E3 | G | 2.85 |
| 14 | P37 | Trans-series purity of $\mathrm{Log}\,\mathcal{F}$: input H3 | F1 | AK | 2.85 |

(P31 has been removed from the list: it is solved; see §8.7.)

The ordering reflects the map's assessment: positions 1–5 form the coherent greenfield block
$\zeta_{\Gamma^*,\alpha}$ with ready infrastructure ($d_j(\alpha)$, pole ladder, `prop:alpha-free`);
positions 6–8 are the core zero theory of $\zeta_\Gamma^*$ (empirical support exists, proofs do not);
positions 9–14 cover the probabilistic bridge (P36, P07, P32), arithmetic (P41), the convergence hypotheses of the residue form for $\psi_a$ (P25), and trans-series purity of the defect (P37).

### 8.6 White spots (potential greenfield directions)

1. **Complex $\alpha$ in $\zeta_{\Gamma^*,\alpha}$ (P54).** The note defines $\alpha\in\mathbb C$, but the programme and numerics concern real $\alpha$. Zeros, poles and zero-free planes as functions of the complex variable $\alpha$ have no literature; by `prop:FL-small-alpha` the function $\alpha\mapsto F_{\mathrm L,\alpha}(1)$ is entire, so its zeros in $\mathbb C$ are well defined and unstudied.
2. **Smoothly weighted Dirichlet series (P55)** $\sum n^{-s}w_n$ with $w_n\to1$ polynomially (here $w_n=\Gamma^*(n)^{-\alpha}=1-\alpha/(12n)+\cdots$), intermediate between $\zeta$ and Beurling systems. Beurling theory requires multiplicative weights; the Bohr theorem for generalized systems `[Bohr-Beurling]` does not cover this case. Axioms, zero density and universality are missing.
3. **Total positivity for subcritical Borel–Tanner distributions ($\lambda<1$)** (cf. P36). The monograph treats only $\lambda=1$; the literature studies approximation and concentration (`[Borel-approx]`, `[Borel-comp]`) but not $\mathrm{PF}_k$/log-convexity.
4. **"Master action" uniformization via Lambert $W$ for other special functions (P56)** (Barnes $G$, Kummer $U$): no literature found.
5. **Universality and zeros of the Hurwitz variant** $\zeta_\Gamma^*(s,a)$ (cf. P20).

### 8.7 Closed items and status notes

- **P29** is solved: the Lindelöf exponent of $\zeta_\Gamma^*$ equals that of $\zeta$ ($\mu^*=\mu$ for all $\sigma$), see `supplementary/analogs/analogs_star.tex`, `prop:growth-lindelof-moments`.
- **P05** is solved: the identity `eq:Yo-refix` is proved for every $s>0$ in `ch1:prop:Yo-refix` by identifying the two lips of the branch cut; the contour rotation is explicitly ruled out in `ch1:rem:Y-int-Yo` (the two half-plane integrals diverge and no closing arc exists).
- **P02** is closed: the Howls conjecture was verified (J. Phys. A 2022) and Berry smoothing was rigorously justified (Howls et al. 2025); the remaining large-order question is P01.
- **P31** is solved: $\varrho\notin\mathrm{PF}_\infty$ follows from `thm:bohr-zeros` (modulo the interval-arithmetic certificate of `prop:Flambda-zero`), see `ch3_prob.tex` and `prob:rem:rho-not-PFinf`; the independent reproduction of the certificate remains P47.
- **P28** is open with a precise formulation and justification in `rem:growth-universality`; after P29 the obstruction is the absent Euler product.
- **External verification caveat:** P11, P34, P35 and P50 rely on sources found in earlier searches rather than a dedicated verification; P52 was rechecked (Pick conjecture for $G_n$ proved only for $n=3$), P53 (Adamchik does not give general rational-argument forms), P36 (no literature found on $\mathrm{PF}_k$/log-convexity for subcritical Borel–Tanner).
- **Scores** (impact/feasibility/novelty/risk) are analyst assessments, not literature measurements.
