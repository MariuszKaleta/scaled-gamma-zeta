# 1. Introduction and Motivation

## 1.1 Motivation

The Gamma function $\Gamma(z)$ is one of the most important special functions in mathematics, with applications ranging from number theory to quantum physics. The asymptotic behavior of $\Gamma(z)$ and its reciprocal $1/\Gamma(z)$ has been extensively studied, notably through Stirling's formula.

A particularly useful quantity is the scaled Gamma function:

$$\Gamma^*(z) = \frac{e^z \Gamma(z)}{\sqrt{2\pi}\, z^{z-1/2}}, \qquad z > 0.$$

This function admits an asymptotic expansion in inverse powers of $z$. The coefficients in this expansion, when extended to a full series representation, give rise to the functions studied in this work.

## 1.2 The Coefficient Sequence $C[n]$

**Definition 1.1 (Recursive).** The sequence $C[n]$ is defined recursively by:
$$C[0] = 1.$$

For $n \geq 1$:
$$C[n] = \frac{n+1}{n+2}\left(\frac{C[n-1]}{n} - \sum_{k=1}^{n-1} \frac{C[k]\,C[n-k]}{k+1}\right).$$

**Theorem 1.2 (Explicit closed form via the tree function).** For $n \in \mathbb{N}_0$, let $T$ denote the Cayley tree function ($T = x\,e^{T}$, equivalently $T(x) = -W(x)$ for Lambert's $W$). Then, with $[s^{\,m}]$ the coefficient-extraction operator on the analytic branch $1 - T(e^{-1-s^{2}/2}) = s + O(s^{2})$,

$$C[n] = (-1)^{n}\,(n+1)\,[s^{\,n+1}]\,\big(1 - T(e^{-1-s^{2}/2})\big).$$

Equivalently, the generating function $R(s) = \sum_{k\ge1} (-1)^{k-1} \dfrac{C[k-1]}{k}\, s^{k}$ satisfies the Riccati (traction) ODE

$$R(s)\,R'(s) = s\,\big(1 - R(s)\big), \qquad\text{i.e.}\qquad \big(1 - R(s)\big)\,e^{R(s)} = e^{-s^{2}/2},$$

so that $R(s) = 1 + W_0(-e^{-1-s^{2}/2}) = 1 - T(e^{-1-s^{2}/2})$ is a convergent series of radius $2\sqrt{\pi}$ (singular at $s = \pm 2\sqrt{\pi}\,e^{\pm i\pi/4}$), reproducing Definition 1.1 term-by-term.

*Proof.* The recurrence of Definition 1.1 is the coefficient-level form of the ODE $RR' = s(1-R)$: the factor $(n+1)/(n+2)$ comes from the two boundary terms $1 + \tfrac{1}{n+1}$ of the self-convolution, and the kernel $1/(k+1)$ from the $1/n$ Lagrange-inversion denominator. The branch-point resolution $R = 1 - T(e^{-1-s^{2}/2}) = 1 + W_0(-e^{-1-s^{2}/2})$ follows from $(1-R)e^{R} = e^{-s^{2}/2}$, is non-trivial precisely because $T$ has its square-root singularity at $e^{-1}$ (so $R \sim s$ near $s=0$), and reproduces the values of Example 1.4 term-by-term with zero residual to order $s^{24}$. *Source: numerics/ch09_Cn_recurrence.py.* $\square$

**Remark 1.2a (Nemes 2013 -- transcription deferred).** An explicit triple-sum formula attributed to G. Nemes (2013, [Ref. 1](15_References.md#primary-references)) appears in earlier drafts; as transcribed it reproduces Definition 1.1 only for $n \le 1$ and grows factorially for $n \ge 2$ (it yields the *rescaled* Stirling coefficients $g_k\sim(k-1)!/(2\pi)^k$, not $C[n]$). Until the original is re-checked against Nemes (2013), Theorem 1.2 above is the authoritative explicit form. See `numerics/ch01_nemes_check.py`.

**Remark 1.3.** The recurrence in Definition 1.1 arises from the Lagrange inversion formula applied to the functional equation for the inverse of the map $w \mapsto w - 1 - \log w$. It is verbatim the recurrence for the coefficients $d_n$ of Paris (2014) ([Ref. 17](15_References.md#supplementary-references)), who gives the bridge to the Stirling coefficients $\gamma_n=\tfrac{(-2)^n\Gamma(n+\tfrac12)}{\sqrt{\pi}}d_{2n}$; see Jeffrey and Murdoch (2017) ([Ref. 3](15_References.md#primary-references)) for the connection to Stirling numbers and Lambert $W$.

**Example 1.4.** The first few values are:
- $C[0] = 1$
- $C[1] = \frac{2}{3}$
- $C[2] = \frac{1}{12}$
- $C[3] = -\frac{2}{135}$
- $C[4] = \frac{1}{864}$
- $C[5] = \frac{1}{2835}$

**Conjecture 1.5.** The sequence $C[n]$ satisfies $C[2n] \neq 0$ and $C[2n+1] \neq 0$ for all $n \geq 0$ (open).

**Remark 1.5a (Divergence — corrected 2026-10-14).** The earlier claim that the series $Y(z)$, $Y_e(z)$, $Y_o(z)$ have infinite radius of convergence is **false**. Since $Y_e(z)=\Gamma^*(1/z)$ for $z>0$, the series $Y_e(z)=\frac1{\sqrt\pi}\sum_k C[2k]\Gamma(\tfrac12+k)(2z)^k$ is the Stirling series of $\Gamma^*$, whose coefficients grow factorially, $|C[2k]\Gamma(\tfrac12+k)2^k|/\sqrt\pi = O\big((k-1)!/(2\pi)^{k}\big)$ with this rate attained along a subsequence (Boyd 1994; Nemes 2016). Hence all three series have **zero** radius of convergence and are understood as asymptotic (Borel/Stieltjes-summable) expansions; the functions themselves are defined by the closed forms and integral representations of Sections 2–4. See also [Conjecture 13.7](14_Open_Problems.md#conjecture-147).

**Remark 1.6 (Bose-integral form of $C[n]$; the $\Gamma^*$-cancellation made visible at coefficient level — added 2026-11-22).** A third explicit form of $C[n]$, independent of the tree–Lagrange route of Theorem 1.2, expresses each coefficient as a Bose-weighted integral over the *phase* of $\Gamma^*$ on the imaginary axis:

$$C[n]=-\frac{2^{-n/2}}{\sqrt{\pi}\,\Gamma\!\big(\tfrac{n+1}{2}\big)}
\int_0^\infty \frac{y^{n/2-1}\,\sqrt{1-e^{-2\pi y}}}{e^{2\pi y}-1}
\sin\!\Big(\tfrac{3n\pi}{4}-\operatorname{Im}\log\Gamma^*(iy)\Big)\,dy,\qquad n\ge2,$$

valid for **both** parities: $n=2,\dots,40$ were checked against Definition 1.1 to $10^{-58}$–$10^{-62}$ (mpmath dps 60). The integrand separates sharply into two parts:

- the **amplitude** $\sqrt{1-e^{-2\pi y}}$ is exactly $|1/\Gamma^*(iy)|$ — the *reciprocal* Bose factor, a purely elementary trace of the reflection $\Gamma^*(iy)\Gamma^*(-iy)=1/(1-e^{-2\pi y})$ (§4.7h), so that $1/\Gamma^*(iy)=\sqrt{1-e^{-2\pi y}}\,e^{-i\operatorname{Im}\log\Gamma^*(iy)}$;
- the **phase** $\theta(y):=-\operatorname{Im}\log\Gamma^*(iy)$ is the single irreducible (non-elementary) datum.

Equivalently, with the Mellin kernel $M(s)=\int_0^\infty\frac{y^{s-1}}{(e^{2\pi y}-1)\,\Gamma^*(iy)}\,dy$,
$$C[n]=-\frac{2^{-n/2}}{\sqrt{\pi}\,\Gamma\!\big(\tfrac{n+1}{2}\big)}\,\operatorname{Im}\!\big[e^{3in\pi/4}\,M(\tfrac n2)\big],$$
and $M(s)$ is the Bose–Laplace duality (Nemes 2015, arXiv:1310.0166, eq. 3.4; [Ref. 20](15_References.md#supplementary-references)) applied to the Riccati/tree data
$C[n]=2^{-(n+1)/2}\operatorname{Res}_{t=0}\, e^{t}\big/(e^{t}-t-1)^{(n+1)/2}$ (the substitution $1-R=e^{t}$, $e^{t}-t-1=\tfrac12 s^2$ of the generating function $R(s)=1+W_0(-e^{-1-s^2/2})$). Multiplying by the Bose weight folds $\sqrt{1-q}\big/(e^{2\pi y}-1)\cdot(1/\Gamma^*(iy))$ to $q\,e^{i\theta}$ ($q=e^{-2\pi y}$) — exactly the collapse of Lemma 2.9.8 in [§2.4.1c](02_Ye_Function.md#241c-gamma-cancelation-the-convergent-productlog-series-resums-to-erf) read at the coefficient level. **Validity is $n\ge2$ only:** for $n=0,1$ the integral diverges (logarithmically at $n=1$, like $y^{-3/2}$ at $n=0$), and $C[0]=1$, $C[1]=\tfrac23$ remain the boundary data of the recurrence — in particular the integral does *not* support the obsolete "$C[1]=1/4$" reading. Finally $|C[n]|\sim(2\sqrt\pi)^{-n}\,n^{-3/2}$ for both parities (the radius $2\sqrt\pi$ of $R(s)$), with a period-4 oscillation: it is the Stirling coefficients $\gamma_k$, not $C[2k]$, that grow factorially — consistent with Remark 1.5a. *Source: `numerics/ch_verify_Cn_integral.py`.*

---

## Project Status (2026-11-12)

The material formerly inventoried here is now **archived** under `Thrash/`, not part of the live
reading order: the withdrawn $\Lambda(s)$ formula and its Paris split
(`Thrash/X_Paris_Split_and_IBP.md`), the Hankel summation-by-parts route
(`Thrash/X_Hankel_Summation_by_Parts.md`), the bilateral Route B2 source chain
(`Thrash/X_Summation_by_Parts.md`), and the Ramanujan–Mellin route
(`Thrash/08C_Ramanujan_Mellin_Route.md`) — the old "Chapters 8, 8C/8D, 9".

The live main line is chapters 01–14, with chapters 07–11 carrying the
$\mathcal F$ / $\operatorname{Log}\mathcal F$ line (Hankel contour, product formula, Log-$F$
structure, $Y_e$-cancellation, Abel–Plana injection).


---

**Structure of this work.** The manuscript is fronted by [Title_Page.md](Title_Page.md). [Section 2](02_Ye_Function.md) defines the even extension function $Y_e(z)$ and establishes its integral representations and functional relations. [Section 3](03_Y_Function.md) introduces the full extension $Y(z)$, connecting it to the Lambert $W$ function. [Section 4](04_Yo_Function.md) treats the odd extension $Y_o(z)$ and derives its HypergeometricU representation. [Section 5](05_Resolvent_Lift.md) develops the resolvent lift $Y_{\rm Res}(t)$ and its odd-sector dual. [Section 6](06_Zeta_Connections.md) develops the connections to the Riemann zeta function, including the half-zeta expansions that feed the first Hankel route. [Section 7](07_Hankel_Contour.md) develops the half-zeta Hankel contour for $Y_o$, the bilateral identity, and the base object $\mathcal F$. [Section 8](08_Product_Formula_F.md) isolates $\mathcal F$ and establishes its product/Hadamard picture — the genus-${1}$ Weierstrass factorisation and the lifted families $\sum_n A_n\mathcal F_{B_n}(\lambda_n z)$. [Section 9](09_LogF_Analytic_Structure.md) analyses the analytic structure of $\operatorname{Log}\mathcal F$ (purity theorem and tower collapse). [Section 10](10_Ye_Cancelation.md) consolidates the $Y_e$-cancellation programme (partial-fraction identity, Hankel and mirror routes, continuous index), and [Section 11](11_Ye_Injection_AbelPlana.md) injects $Y_e$ back into the Abel–Plana formula (Lambert-$W$ form, Binet moments). [Section 12](13_Ladder_Critical_Line.md) builds the half-integer $\zeta$-ladder and states the critical-line step. [Section 13](14_Open_Problems.md) is the consolidated register of open problems and conjectures, and [Section 14](15_References.md) collects the references and a summary of the main formulas. [Part II](Parts/Part2_Probabilistic_Bridge.md) assembles the probabilistic bridge (Gamma–Poisson median, the three rational lattices Edgeworth→Ramanujan→Cornish–Fisher). [12_Zeta_Star.md](12_Zeta_Star.md) (Part III) develops the $Y_e$-lifted zeta $\zeta_*$. [Part IV](Parts/Part4_Delimitations.md) is the delimitation register and open problems (the 12 delimitation theorems, the exhausted routes, the closed positives *without* RH, the erratum register). [Appendix A1](A1_Regularization.md) records the regularization of the bilateral series, and [Appendix A2](A2_HalfZeta_Cancelation.md) records the $a$-deformed fractional-integral chain of the half-zeta cancellation. Archived research routes (closed-form summation via Hankel transforms, the Paris split and integration-by-parts programme, the Ramanujan-Mellin route, the parabolic-cylinder route) are retained in `Thrash/` and `PromiseWay/`.

---
