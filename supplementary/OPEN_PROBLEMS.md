# Open problems

Consolidated list of the open problems of the monograph *Extended Gamma Functions from Lambert W: Master Action,
Parity Split, and the Gamma-Star Zeta Function* and of its supplementary notes. Numbers refer to the results of the
PDFs in this repository (`main.pdf` for the monograph, `supplementary/<note>/<note>.pdf` for the notes).

## 1. Zeros of the Gamma-star zeta function $\zst$ (monograph, Chapter 2)

Let $\sigma_0 = 1.0326194784\ldots$ be the simple real zero of the Liouville surrogate $F_{\mathrm L}$ and
$\Theta_*$ the zero abscissa of $\zst$; by `thm:Theta-exact`, $\Theta_* = \sigma_0$, and every zero $\rho$ with
$\ReE\rho > 1$ satisfies $\sigma_0 - r_0 < \ReE\rho \le \sigma_0$ with $r_0 < 1.01\times10^{-7}$.

1. **Zeros on the line.** Is $m(\sigma) = \min_{\boldsymbol\theta}|\Theta_\sigma(\boldsymbol\theta)| > 0$ exactly for
   $\sigma > \sigma_0$? Equivalently, do the zeros with real parts near $\sigma_0$ lie on $\ReE s = \sigma_0$?
   (`prop:abscissae`(iii), `rem:Theta-consequences`.) Theorem `thm:Theta-exact` gives only $\ReE\rho \le \sigma_0$.
2. **Ordinates.** Nothing is proved about the ordinates of the zeros beyond the counting law
   $\#\{\rho : |\ReE\rho - \sigma_0| < r_0,\ |\ImE\rho| \le T\} \gg T$; no single zero with $\ReE s > 1$ has been
   located numerically.
3. **Residue form of the explicit formula for $\psi_a$.** Under which hypotheses does the zero-sum identity of
   `thm:psia-residue` hold as an identity with a convergent sum? Neither of the two hypotheses stated there is proved.
4. **Certificates for the remaining numerical inputs.** Can (a) the census of the first four gaps
   (`obs:gap-census`) be replaced by an interval-arithmetic certificate? [(b) the grid check on $|t| \le 3$ in the
   proof of $E(\tfrac14 + it) \ne 0$ (`thm:E-nonvanishing`) is now certified by
   `numerics/ch2_E_nonvanishing_cert.py`.]

## 2. The Euler--Maclaurin defect $\F$ (monograph, Section 2.5; note `defect`)

5. **Trans-series purity of $\operatorname{Log}\F$** (`conj:purity-F`). Every coefficient of the trans-series of
   $\operatorname{Log}\F$ lies in $\Q[\sqrt\pi, B_{2m}]$, and the positive real zeros $z_n$ of $\F$ obey
   $z_n = \tfrac{\pi}{4}(n + \tfrac12)^2 - \tfrac1{12} + \tfrac{\pi}{180 z_n} + \tfrac{\sqrt\pi}{60 z_n^{3/2}} + O(z_n^{-2})$.
   A proof outline is given (Remark `rem:purity-outline`, inputs (H1)--(H5)); input (H3) has not been carried out.
   The conjecture is not used elsewhere in the monograph.

## 3. Classical analogs (note `analogs`)

6. **Cumulant limit and sign structure of the coefficients $c^{(a)}_n$** (`prob:cumulant`). Numerically, for distinct
   large primes $p_1, \dots, p_r$,
   $c^{(a)}_{p_1 \cdots p_r} \to \sum_{k=1}^{r}(-1)^{k+1}(k-1)!\,\{r \brace k\}\,A_\Gamma^k$ as $p_i \to \infty$,
   with $A_\Gamma = e/\sqrt{2\pi}$; the limit and the sign structure of the $c^{(a)}_n$ are not proved.

## 4. $p$-Adic arithmetic of the Nemes, Choi and Fuss--Catalan sequences (note `padic`)

7. **Greedy dominance / $p = 5$ is fully clean** (`conj:p5-clean`). For $p = 5$ the max-$G$ cohort is a singleton
   for every $m \ge 2$; equivalently the closed form of $v_5(\den E(m))$ holds for all $m \ge 2$. The underlying
   no-beater inequality is verified exactly to $m = 300$ only.
8. **Non-$D$-finiteness of the numerators $O_m$** (`conj:Om-nonDfinite`).
9. **Frobenius/Cartier no-acceleration** (`prob:frob-cartier`): level domination
   $v_p(S_{\ge1}) < v_p(S_0)$ for all odd primes $p$ and all $m \ge p+1$, and the two further parts stated there.

## 5. Probability (monograph, Chapter 3)

10. **Strict PF$_3$ log-concavity beyond the certified range.** `thm:pf3-strict` is proved modulo a finite
    computation certified by `numerics/ch3_pf3_certificate.py`; the PF$_4$ analogue is a numerical observation only.

## 6. Results stated with a missing step

11. Lemma 2.14(iv), Proposition 1.28(51) and Theorem 2.53 of the monograph are stated with the status of their proofs
    at the place where they occur; the missing steps are marked there and remain to be supplied.
12. In the note `padic`, the four-family incidence census runs through $p \le 523$ with the Choi predicate verified
    through $K = 300$ only (the run to $K = 360$ is incomplete); the remaining census counts of its table are
    exact finite computations not reproduced by the verification script.

## 7. The scaled Gamma-star zeta family $\zst_\alpha$ (note `scaled`)

13. The family $\zst_\alpha(s)=\sum_{n\ge1}n^{-s}\Gamma^*(n)^{-\alpha}$ interpolates between $\zeta$ and $\zst$. The note
    proves the elementary properties and the pole ladder of the family and lists the directions of study in its
    Section 3: Bohr zeros of $\zst_\alpha$ for $\alpha\ne1$ and the counterpart of the Liouville surrogate, the functions
    $\sigma_0(\alpha)$ and $\Theta_{*,\alpha}$, the real zeros away from $\alpha=1$, and the bridges between $\zeta$ and
    $\zst_\alpha$. None of these questions is answered there, and no numerical observation about the family is recorded.
