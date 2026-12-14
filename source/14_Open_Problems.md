# 14. Critique, Open Problems, and Conjectures

## 14.A Identified Issues in the Original Work

### 14.A.1 Notational Inconsistencies

The original notebooks contain several notational issues:

1. **Arrow notation**: The symbol `->` is used inconsistently. In some places it appears to denote implication, in others a mapping, and occasionally as an informal "equals" or "gives". A proper mathematical exposition should use:
   - $\Rightarrow$ for logical implication
   - $\mapsto$ for mappings
   - $=$ for equalities

2. **Ambiguous integral notation**: Some integrals use the notation $\int_{-\infty}^{(0+)}$ for Hankel contours without a formal definition of the contour. In this work, the Hankel contour is defined in [Section 6](07_Hankel_Contour.md).

3. **Undefined symbols**: The symbol $A$ appears in some formulas without definition. In [Section 4.8](04_Yo_Function.md#48-hypergeometricu-representation), this constant is identified as $A = \sqrt{1/(2\pi)}$.

### 14.A.1a Symbol collisions across chapters (2026-11-04 audit)

The same letter is used for unrelated objects in different chapters; each is a *legitimate* definition in its
own chapter, but the collisions should be flagged to the reader (not renamed wholesale, which would break the
numerics):

- $\gamma_k$ = the Stirling coefficients of $1/\Gamma^*$ (ch. 7, 8, 11) **vs** $\gamma_n$ = the Stieltjes constants (ch. 5, 13, the G-body).
- $E$ = the spectral quantity $\mathcal E$, $E(s)$ (ch. 7–8) **vs** the object $\mathcal E_\mu$ **vs** the notebook-error labels "E1/E2" (ch. 10).
- $B$ = the Borel transform $B(\xi)$ (Thm 8E.1) **vs** the Binet moment $B_k$ (ch. 11) **vs** the Paris block $B(s)$.
- $\Theta$ = the polylog $\Theta(w)$ (Cor 8E.2) **vs** the theta-lift.
- $\kappa$ = $\kappa(x)=d(G_o^{-1})/dx$ (ch. 14.32) **vs** a generic "kernel".
- $\Phi$ vs $\Psi_{\rm odd}$ = the even vs odd Lambert kernel (ratio $\approx0.85$).

### 14.A.2 Missing Hypotheses

Many theorems lack precise conditions:

1. **Convergence conditions**: The series defining $Y(z)$, $Y_e(z)$, and $Y_o(z)$ (see [Definitions 2.2](02_Ye_Function.md#212-definition-of-y_ez), [3.1](03_Y_Function.md#31-definition), [4.1](04_Yo_Function.md#41-definition)) require specification of their domain of convergence.

2. **Contour specifications**: The Hankel contour integrals need precise specification of the contour path and the conditions under which interchange of integration and summation is justified.

3. **Branch choices**: When working with $z^{1/2}$ and logarithms, the branch cuts must be specified. The principal branch is assumed throughout unless stated otherwise.

### 14.A.3 Computational Verification Needed

The following results would benefit from additional numerical verification:

1. The coefficient recurrence relation for $C[n]$ ([Definition 1.1](01_Introduction.md#12-the-coefficient-sequence-cn)) should be tested numerically against the explicit formula ([Theorem 1.2](01_Introduction.md#12-the-coefficient-sequence-cn)) for large $n$.

2. The integral representations in [Section 2](02_Ye_Function.md), [Section 3](03_Y_Function.md), and [Section 4](04_Yo_Function.md) should be verified against the series definitions.

3. The zeta function relations in [Section 6](06_Zeta_Connections.md) need numerical confirmation beyond the initial checks in the numerics directory.

4. Verify numerically for $s=2$, $z=i$ (compare with mpmath `polylog`). — the $\operatorname{PolyLog}[s,E^z]$ contour candidate recorded in [§14.A.4](#14a4-polylog-entry6): the transcribed form fails already at the level of $z$-dependence (RHS $=1/(1-s)$; `numerics/b1_polylog_contour_check.py`), so the check must be re-run on the corrected raw expression.

### 14.A.4 The $\operatorname{PolyLog}[s,E^z]$ contour candidate (catalogue Entry 6 — negative) {#14a4-polylog-entry6}

*This subsection consolidates the former standalone appendix A2 («Catalogue of Integral
Representations», a single-entry catalogue), so that no near-empty appendix file remains in the
manuscript. The entry was recorded but never established, and is kept here as an identified issue.*

**Statement (as transcribed).**

$$\operatorname{Li}_s\!\left(e^{z}\right)\;=\;\frac{i\,\Gamma(1-s)}{2\pi}
\int_{-\infty}^{\infty}
\frac{\left(-i+2x\right)\left(1+ix-x^{2}\right)^{\,s-1}}
     {e^{\,-1-ix+x^{2}}\;\left(1+ix-x^{2}\right)}\;\mathrm{d}x .$$

> **Numbering note.** The user note refers to this as the *6th* integral. No catalogue with
> entries 1–5 of this kind exists in the repository (searched: all manuscript chapters, `PromiseWay/`,
> `Thrash/`, `numerics/`, `MainScripts/`, `user_docs/`, `user_inputs/`, and all remote branches); the
> archived `Thrash/7_HankelPolyLogRepresentations.wl` holds eight labelled polylog representations
> (T1–T8), which is a different enumeration. The number **6** is therefore kept only as the user's own
> label; the earlier entries were not supplied and are not recorded.

> **Remark.** Discovered by user, 2025-07; contour along $\mathbb{R}$, branch cut of
> $(1+ix-x^{2})^{s-1}$ to be specified.

**Provenance / transcription warning.** The formula was transcribed from a Mathematica box output
that was **truncated in transit**; the raw cell is not present anywhere in this repository. The exact
denominator, the exponent signs, and the location of the $z$-dependence therefore cannot be confirmed
against their source.

**Numeric status of the transcription (2026-09-29, mpmath dps 30,
`numerics/b1_polylog_contour_check.py`).** The right-hand side as transcribed is **independent of
$z$**: with $q(x)=1+ix-x^{2}$ the integrand reduces ($-i+2x=-q'(x)$, $1/e^{-q}=e^{q}$) to
$-q'(x)\,q(x)^{\,s-2}e^{q(x)}$, and

$$\frac{i\,\Gamma(1-s)}{2\pi}\int_{-\infty}^{\infty}\cdots\,\mathrm{d}x
   \;=\;\frac{1}{1-s}\qquad(\text{purely real, for every tested }s),$$

e.g. $s=\tfrac32\Rightarrow -2$, $s=\tfrac12\Rightarrow +2$, $s=-\tfrac12\Rightarrow \tfrac23$,
$s=\tfrac14\Rightarrow \tfrac43$ — whereas $\operatorname{Li}_s(e^{z})$ is $z$-dependent and complex.
Hence the transcription above is **not** a representation of the polylogarithm; the $z$-dependence
(presumably an $e^{\,\cdots\,z}$ factor in the denominator, as in the Abel–Plana / $\Gamma^{*}$ forms
used elsewhere in this manuscript) was lost with the truncated box markup.

**Verification checklist.**
- [ ] Verify numerically for $s=2$, $z=i$ (compare with mpmath `polylog`). *Run 2026-09-29 on the
  transcribed form: fails already at the level of $z$-dependence (RHS $=1/(1-s)$; see above) — to be
  re-run once the raw Mathematica expression is supplied.*

*Source: user note recorded in kanban task `t_e95313f4` (raw Mathematica box not available in the
repository).*

---

## 14.B Open Problems

### Problem 14.1 (Convergence)
Determine the exact domain of convergence for the series:
$$Y(z) = \frac{1}{\sqrt{\pi}} \sum_{k=0}^{\infty} C[k]\, (2z)^{k/2}\, \Gamma\!\left(\frac{1+k}{2}\right).$$
See [Definition 3.1](03_Y_Function.md#31-definition).

### Problem 14.2 (Asymptotics of Coefficients)
Find the asymptotic behavior of $C[n]$ as $n \to \infty$. The explicit formula ([Theorem 1.2](01_Introduction.md#12-the-coefficient-sequence-cn)) involves Stirling numbers of the first kind, whose asymptotics are known, so a precise estimate should be derivable.

**Resolved (2026-11-09).** The asymptotics are now closed to $O(n^{-3})$ on all four residue
classes $r=n\bmod 4$, with **period 8 in sign** (the driving factor is
$4\sqrt{2\pi}\cos\tfrac{(n+2)\pi}{4}$, $\arg U=-\pi/4$, from the two right-half-plane branch points
$s=\rho e^{\pm i\pi/4}$, $\rho=2\sqrt\pi$):

$$|C[n]|=\frac{(4\pi)^{-n/2}}{\sqrt{\pi n}}\Big[a_r+\frac{b_r}{n}+\frac{c_r}{n^2}+O\big(n^{-3}\big)\Big],$$

| $r$ | $a_r$ | $b_r$ | $c_r$ |
|---|---|---|---|
| 0 | $\pi\sqrt2/(3n)$ | $9/4$ | $139\pi^2/270+145/32$ |
| 1 | $1$ | $1/4-\pi/3$ | $1/32-\pi^2/18-3\pi/4$ |
| 2 | $\sqrt2$ | $\sqrt2/4$ | $\sqrt2(1/32-\pi^2/18)$ |
| 3 | $1$ | $1/4+\pi/3$ | $1/32-\pi^2/18+3\pi/4$ |

(the $r=0$ entry is the subdominant class, whose leading $t^{1/2}$ amplitude vanishes identically; it is read in
the normalised form $|C[n]|(4\pi)^{n/2}\sqrt{\pi n}=\tfrac{\pi\sqrt2}{3n}(1+\tfrac{9}{4n}+O(n^{-2}))$). This
sharpens Conjectures 14.7 and 14.8. *Source: `numerics/ch01_Cn_asymptotics.py`,
`numerics/ch01_Cn_period8.py`, `numerics/ch01_Cn_period8_residual.py`;
`numerics/ch01_Cn_{asymptotics_darboux,period8,period8_residual}.py`.*

### Problem 14.3 (Zeta at Half-Integers)
Can [Theorems 6.4 and 6.5](06_Zeta_Connections.md#61-key-identity) be used to derive new properties of $\zeta(1/2)$ or to give alternative proofs of known results about zeta values?

**Partially resolved.** The G-body of the archived [G-Body chapter](Thrash/X_G_Body_Theorems.md) supplies new exact
identities involving $\zeta(1/2)$: the closed form $g_0=\zeta(1/2)/(2\sqrt\pi)$ ([Theorem 15.1](Thrash/X_G_Body_Theorems.md#151-the-mellin-closure-and-the-twin)),
the double-pole value $M(1/2)=-\pi$, and the critical-line and whole-strip equivalences
$\zeta(w)=(\cos\pi w\,\Gamma(w-1)/\pi)M(w-\tfrac12)$ ([Corollary 15.1.1](Thrash/X_G_Body_Theorems.md#151-the-mellin-closure-and-the-twin)). An
"alternative proof" of known zeta-value results beyond these closures remains open.

**Partially resolved (negative, structural).** The half-integer ladder reflection gives *structure*, not new
values: the zeta-content of the Ch. 7 Hankel ladder cancels to the zeta-free [Theorem 4.11](04_Yo_Function.md)
closed form for $Y_o(1/z)$ (the constructive zeta-cancellation of [Remark 7.15a](07_Hankel_Contour.md), verified to
$10^{-21}$). So no new property of $\zeta(1/2)$ — and no new zeta-value — follows from this route; the duality
$L(w)+\pi w^{-1/2}+G(-1/w)=\zeta(1/2)$ merely trades the divergent lower ladder for the convergent upper ladder,
leaving the zeta cancellable (the half-integer analogue of the "fake $Y_e$" of Remark 2.10.1).

### Problem 14.4 (Functional Equation)
Is there a functional equation relating $Y(z)$ and $Y(1/z)$ analogous to the functional equation for the Gamma function?

**Partial progress (odd extension only).** For the odd extension the answer is a zeta-free closed form —
[Theorem 4.11](04_Yo_Function.md) for $Y_o(1/z)$ — now reached *constructively* via the ladder reflection
(zeta-cancellation of [Remark 7.15a](07_Hankel_Contour.md), verified to $10^{-21}$). The full functional equation
$Y(z)\leftrightarrow Y(1/z)$ remains open, and the independent M23/M25 check showed $Y_o$ is **not** self-dual
(`review/REVIEW_M23_reciprocal_Yo.md`).

### Problem 14.5 (Riemann Hypothesis Connection)
The values $\zeta(1/2 + n)$ for integer $n$ appear naturally in [Theorem 6.6](06_Zeta_Connections.md#62-expansion-of-y_o-in-zeta-values). Can the formulas in [Section 6](06_Zeta_Connections.md) shed light on the Riemann Hypothesis?

**Partially resolved — obstacle thesis (see [Theorem 15.4](Thrash/X_G_Body_Theorems.md#154-the-rh-obstacle-what-the-integral-definition-of-m-can-and-cannot-prove)).** The G-body
integral $M(s)=\int_0^\infty x^{-1-s}G(x)\,dx$ converges exactly on
$0<\operatorname{Re}s<1$, with the RH line $\operatorname{Re}s=0$ on the **boundary** of this natural
domain. From the integral definition alone one can prove real-axis emptiness
($M(\sigma)<0$ for $0<\sigma<1$) and holomorphy, but **not** simplicity, off-line
emptiness, or any moment/Hankel/positivity route to the zeros (refuted by explicit
bounded-real counterexamples), and the Rouché certificate is confined to bounded
islands ($\sigma^*\approx0.2713$ crossing). The thesis is that an integral-only route to
RH through the bounded real $G$ does not exist without the arithmetic of the
coefficients; see Problem 14.36.

### Erratum 14.5a (Hermite-positivity is **not** a route to RH; a false criterion)

An archived route (`Thrash/07J_RH_Proof_Path.md`) claimed that positivity of the Hermite
coefficients $a_{4m}$ of $\Xi(t)=\xi(\tfrac12+it)$ proves RH via a "Hermite–Biehler" transfer. That
claim is **false**, not merely unproven. The misattributed lemma ("a positive linear combination of
real-zero functions has only real zeros") is false: the Laguerre–Pólya class is closed under
multiplication, **not** under positive linear combination (e.g.
$(x-1)(x-2)+(x+1)(x+2)=2(x^2+2)$ is zero-free). The genuine Hermite–Biehler theorem concerns the
*interlacing* of the real zeros of $\operatorname{Re}f$ and $\operatorname{Im}f$ of a single
$f=P+\mathrm iQ$; it says nothing about positive Hermite-series coefficients. The corrected
positive-kernel criterion is the de Bruijn–Newman/de Branges total positivity, whose positivity
($\Lambda\le0$) is *by definition* equivalent to RH, not a shortcut. The first $\sim20$ coefficients
$a_{4m}$ are indeed positive (a true numerical fact), but this is a curiosity, and positivity *per se*
does not imply RH. *Recorded as a standing warning, not an open problem.*

### Problem 14.6 (Bilateral Series Regularization)
The bilateral series in Theorem 5.16 are formally divergent (Gevrey-2 class, Proposition A.2). Four independent regularization methods are developed in Appendix A:

1. **Mellin-Barnes integral** (Theorem A.5): Achieves machine precision but requires double numerical integration.
2. **Borel-Pad\'e summation** (Algorithm A.10): Practical and efficient; singularity detection via Pad\'e poles reveals the Stokes lattice.
3. **Hyperasymptotic re-expansion** (Theorem A.12): Systematic improvement beyond optimal truncation via terminant functions.
4. **Meijer G-function / Resurgence** (Theorem A.15): The Borel plane singularities at $\xi_k = 2\pi ik z$ connect the perturbative ($C[n]$ series) and non-perturbative (exponentially small) sectors.

The closed-form summation via Hankel transforms, which avoids the divergence entirely, is developed in Section 7 (archived).

Open questions:
- (a) Does the effective Gevrey class reduce from Gevrey-2 to Gevrey-1 due to integral damping (Remark A.2.1)? A rigorous proof is needed.
- (b) Can the Stokes constants (alien derivatives at $\xi_k$) be computed in closed form in terms of $C[n]$?
- (c) Does the resurgent structure extend to complex $z$ where Stokes phenomenon occurs ($\arg z = \pm\pi/2$)?

---

### Problem 14.6a ($\pi i$-shift and the phase obstruction for T5'/T6')
The shifted representation T6' is no longer part of the main Chapter 7 and should be regarded as archived exploratory material. Numerical verification indicates that for half-integer $\nu = 3/2 + n$, the phase $(-\tau)^{\nu-2k} = -i\,\tau^{\nu-2k}$ is **purely imaginary** for all $k$, making the expansion incompatible with the real-valued target $\operatorname{Li}_\nu(-e^{-\tau})$.

Open questions:
- (a) Is there a **different shift** (e.g., $i\pi/2$, or a rotation $\tau \to e^{i\theta}\tau$) that produces a real-valued asymptotic expansion of $\operatorname{Li}_\nu$ for half-integer $\nu$?
- (b) Can the phase obstruction be circumvented by working with $\operatorname{Li}_\nu$ at **integer** $\nu$ (where $(-\tau)^{\nu-2k}$ is real) and then analytically continuing in $\nu$ to half-integers?
- (c) For integer $\nu$, does Borel–Padé resummation of T6' $\times$ PATH B recover the known closed forms?
- (d) Is there a representation of $\operatorname{Li}_{3/2}$ with a **purely real** asymptotic base, or is the complex phase an intrinsic feature of the half-integer polylogarithm's branch structure?

### Problem 14.6b (Inversion approach circularity)

The archived inversion approach decomposes $\operatorname{Li}_\nu(e^{s^2})$ into a convergent series $\operatorname{Li}_\nu(e^{-s^2})$ and a Hurwitz zeta correction. However, its Fourier expansion reintroduces the divergent $e^{ks^2}$ terms, making the decomposition **circular** at the Fourier level.

**Resolved questions:**
- The Hurwitz correction can be written only by subtraction from an already known closed form, so this route does not provide an independent derivation.

**Open questions:**
- (a) Can $\mathcal{H}_0[s\cdot\zeta(-1/2-n, 1+s^2/(2\pi i))](z)$ be computed **without** Fourier-expanding the Hurwitz zeta — e.g., via Mellin–Barnes or distributional methods?
- (b) Is there a non-circular decomposition of $\operatorname{Li}_\nu(e^{s^2})$ into individually transformable pieces?
- (c) Does the asymptotic structure $\zeta(-1/2-n, a) \sim a^{1/2+n}[\frac{1}{2} + \ldots]$ for large $a$ yield useful distributional Hankel pairs?

The supporting exploratory draft remains outside the active main-line manuscript.

---

## 14.C Conjectures

### Conjecture 14.7
The coefficients $C[n]$ satisfy:
$$\lim_{n\to\infty} \frac{|C[n]|}{|C[n-1]|} = 0,$$
implying the series for $Y(z)$ has infinite radius of convergence.

### Conjecture 14.8 (Resolved)
~~There exist closed-form expressions for $C[2n]$ and $C[2n+1]$ in terms of known special functions or Bernoulli numbers.~~

**Resolved (Nemes 2013):** An explicit formula exists; see [Theorem 1.2](01_Introduction.md#12-the-coefficient-sequence-cn) and Nemes (2013) ([Ref. 1](15_References.md#primary-references)):
$$C[n] = \frac{\sqrt{\pi}}{(-2)^{n/2}\,\Gamma\!\left(\frac{n}{2}+\frac{1}{2}\right)} \sum_{m=0}^{n} \sum_{r=0}^{m} \frac{\left(\frac{1}{2}\right)_{m+\frac{n}{2}}}{r!\, 2^{r-m-\frac{n}{2}}} \sum_{j=0}^{m-r} \frac{(-1)^{j+\frac{n}{2}}\, S_1(2m+n-2r-j,\, m-r-j)}{j!\,(2m+n-2r-j)!}.$$

**Open question (settled 2026-11-05):** Can this formula be simplified further, especially for the even-indexed coefficients $C[2n]$?

**Answer — no finite closed form beyond the Stirling identity.** The even subsequence is exactly
$C[2n]=\gamma_n/(2n-1)!!$, i.e. the Stirling coefficients of $\Gamma^*(z)$ divided by the elementary double
factorial; this is the *definition* of $\gamma_n$ ($\gamma_n = 2^n/\sqrt\pi\, C[2n]\,\Gamma(n+\tfrac12) =
C[2n](2n-1)!!$), not an independent reduction. The plausible parity shortcut — "$e^{-1-s^2/2}$ is even, so
only even powers survive" — is **false**: the tree function $T$ has a square-root branch point exactly at
$x=e^{-1}$ ($s=0$), so $R(s)=1-T(e^{-1-s^2/2})$ carries both parities, and no two-term collapse exists. The
$C[2n]$ are **not P-recursive**: an exact-rational nullspace search finds no polynomial-coefficient recurrence
of order $\le5$, degree $\le5$ (also on $\gamma_n$); the only recurrence is the infinite-order Bernoulli one
$n\,\gamma_n=\sum_{m\ge1}\tfrac{B_{2m}}{2m}\gamma_{n-2m+1}$. Sharpened asymptotics: $|C[2n]|\sim\sqrt{\pi/n}\,(4\pi)^{-n}c_n$
with bounded oscillatory $c_n$; $\gamma_n$ has exact period-4 sign pattern $(++,-,-)$, and along the attaining
(odd-$n$) subsequence $|\gamma_n|\sim(n-1)!/(2^n\pi^{n+1})$ with constant $1/\pi$ (even-$n$ is subdominant,
$\sim0.176/n$ softer). *Source: numerics/ch01_C2n_simplify.py.*

### Conjecture 14.9
The function $Y(z)$ satisfies a differential equation of the form:
$$P(z)\,Y''(z) + Q(z)\,Y'(z) + R(z)\,Y(z) = 0,$$
for some rational functions $P, Q, R$.

### Conjecture 14.10
The integral representation of $Y_o(z)$ involving Lambert W ([Theorem 4.6](04_Yo_Function.md#44-relation-to-lambert-w)) can be used to compute $\zeta(1/2 + n)$ efficiently via [Theorems 6.4--6.5](06_Zeta_Connections.md#61-key-identity).

### Problem 14.11 (The Archived Spectral Decomposition of $\Lambda(s)$: Convergence, Zero Condition, Li's Criterion, Stieltjes Sum Rules)

*Consolidated (2026-11-15): this entry merges the archived spectral-cluster items formerly numbered
14.11, 14.12 and 14.13 — all concerning the single object $A(k)$ below (the Stieltjes sum rules of
Problem 14.18 belong to this same cluster and are retained as a separate entry further down). The
Lorentzian zero condition (14.12) is closed as a tautology; the retained open content is the
regularization of the bilateral convolution (14.11 a/c) and Li's criterion (14.13).*

#### 14.11 Spectral Decomposition Convergence
The archived spectral decomposition of the completed zeta function:

$$\pi^{-s/2}\Gamma(s/2)\zeta(s) = -\frac{1}{\pi}\sum_{k=0}^{\infty} A(k)\left(\frac{1}{s-k} - \frac{1}{s+k-1}\right)$$

involves the bilateral zeta convolution $A(k) = \frac{\pi^{(k-1)/2}\sin(k\pi/2)}{\Gamma(1/2+k/2)}\sum_j \zeta(1/2-j)(-1)^{j+1}\zeta(3/2+j-k)$, which is formally divergent.

**Status: PARTIALLY RESOLVED.** Numerical investigation of the archived spectral-coefficient model confirms:
- (b) **RESOLVED.** The bilateral sum is **Gevrey-2 divergent**. Optimal truncation at $|j| \leq 4$ gives ~3 correct digits for $A(1) = -\pi$; for $m \geq 1$ optimal truncation yields **zero reliable digits** (values fluctuate wildly between consecutive truncation points). No useful truncation strategy exists.
- (a) The Mellin-Barnes regularization gives the correct value $A(1) = -\pi$ but the integral for $m \geq 1$ is not evaluable in closed form. Remains open.
- (c) Remains open.

Remaining open question:
- (a) Can the bilateral convolution be regularized in closed form for $m \geq 1$?
- (c) Can the $A(k)$ coefficients be expressed directly in terms of the coefficient sequence $C[n]$ from [Definition 1.1](01_Introduction.md#12-the-coefficient-sequence-cn), bypassing the bilateral zeta convolution?

#### 14.12 Lorentzian Zero Condition (absorbed into Problem 14.11)

**Status (2026-11-04):** the condition below is a reformulation of $\Lambda(\tfrac12+i\gamma)=0$ in terms of
the spectral coefficients $A(2m+1)$ — closed *as a criterion* (a tautology at the zero), retained as a structural
remark and for the inversion questions (a)–(c) only.

The archived Lorentzian model gives the following condition for the zeros of $\zeta(1/2+ix)$ on the critical line:

$$\sum_{m=0}^{\infty} \frac{A(2m+1)(16m+4)}{(1+4m)^2+4\gamma^2} = 0.$$

Open questions:
- (a) Can this condition be inverted to give an explicit formula for the zeros $\gamma_n$ in terms of the coefficients $A(2m+1)$?
- (b) Is the function $g(t) = \sum_m A(2m+1)(16m+4)/((1+4m)^2+4t)$ a Stieltjes or completely monotone function? What is the sign pattern of $A(2m+1)$?
- (c) Can the Mittag-Leffler / Hadamard duality be used to relate the spectral coefficients $A(k)$ to the zero locations $\gamma_n$ via an explicit transform?

**Partial resolution (c).** The archived Hadamard-product calculation provides a direct connection: substituting the Hadamard product $\Lambda(s) = e^{Bs}\prod_\rho(1-s/\rho)e^{s/\rho}/[s(s-1)]$ into the completed zeta form of $A(2m+1)$ expresses each spectral coefficient as a Mellin-Barnes integral of a **double product over all non-trivial zeros** $\rho$. This makes the dependence of $A(k)$ on the zero locations $\gamma_n$ explicit, but the integral form is not an "explicit transform" in the classical sense — the zeros enter through the products $\prod_\rho(1-u/\rho)$ and $\prod_\rho(1-(2m+u)/\rho)$ coupled by the shared integration variable $u$, preventing factorization into individual zero contributions. A closed-form transform $A(k) = \sum_n F(k, \gamma_n)$ remains open.

**Partial resolution (a).** Two numerical inversion methods were developed in the archived spectral-decomposition draft:

1. **Newton's method** applied to the truncated function $g_M(t) = 0$ with $t = \gamma^2$, using the closed-form derivative $g_M'(t)$. Converges quadratically near each simple zero.
2. **Polynomial root-finding**: clearing denominators converts $g_M(t) = 0$ into a degree-$M$ polynomial $P_M(t) = 0$ whose roots approximate $\gamma_n^2$. All roots can be found simultaneously. A **Lagrange-type perturbative correction** refines roots as $M$ increases: $\delta_k \approx -c_{M+1}/((a_{M+1}+t_k^{(M)})\,g_M'(t_k^{(M)}))$.

These give efficient *numerical* inversion, but an explicit *closed-form* inversion remains open.

**Partial resolution (b).** Numerical extraction in the archived spectral-decomposition draft shows $A(2m+1) < 0$ for all $m = 0, 1, \ldots, 7$ (all negative, growing as $\sim m^{1/2}$). The function $g(t)$ is therefore NOT completely monotone (all terms have the same sign, so $g(t) < 0$ for all $t > 0$ and cannot have zeros unless the series is only conditionally convergent). The Lorentzian zero condition $g(\gamma^2) = 0$ relies on **infinite cancellation** — no finite truncation can reproduce it.

**Fundamental obstruction.** The Lorentzian zero condition is a tautological reformulation of $\Lambda(1/2+i\gamma) = 0$: it distributes zero information across infinitely many coefficients with no computational leverage. **Status: CLOSED as a research direction.**

#### 14.13 Li's Criterion via Spectral Coefficients (absorbed into Problem 14.11)
The Taylor coefficients $\beta_n$ of the archived spectral decomposition on the critical line provide an alternative expansion of $\Lambda(1/2+ix)$ in powers of $x^2$. Li's criterion relates the non-negativity of certain sums over zeros to RH.

Open questions:
- (a) Can the Li coefficients $\lambda_n = \sum_\rho (1-(1-1/\rho)^n)$ be expressed in terms of the spectral coefficients $\beta_n$?
- (b) Do the conditions $\lambda_n \geq 0$ translate into verifiable conditions on the bilateral zeta convolutions $A(k)$?

### Problem 14.14 (The $-1/4$ Coefficient: Bilateral Rearrangement and Hurwitz–Hankel Derivation)

The coefficient $-1/4$ in Theorem 6.10 (boxed formula for $\Theta_1(z)$) arises as the product of two factors (see Remark 6.10.0):

- **$+1/2$** from the Jonquière $2\times 2$ system (Theorem 6.9) — this is the per-term coefficient for $\mathcal{T}(s)$ and is rigorously derived.
- **$-1/2$** from the non-commutativity of the bilateral $n$-sum with the Mellin–Barnes residue expansion over $k$ — this is confirmed numerically (Remark 6.10.1: $\sum_n \text{ILT}_n \to -2\,\Theta_1$) but lacks a closed-form derivation.

**Archived.** The Hurwitz–Hankel–Bose–Einstein derivation is no longer part of the cleaned Chapter 7 and should be treated as exploratory archived material rather than a retained main-line derivation.

Remaining open questions:
- (a) **Derive the $-1/2$ bilateral rearrangement factor analytically.** The numerical evidence ($\sum_{n=-N}^N \mathcal{L}^{-1}[\mathcal{T}_n(\sqrt{s})](z) \to -2\,\Theta_1(z)$) is compelling but the factor $-1/2$ needs a rigorous derivation — e.g., via Borel summation of the divergent bilateral series, or via Abel–Plana applied to the $n$-sum. (The Hurwitz–Hankel route circumvents this question but does not explain the mechanism.)
- (b) ~~**Complete the Hurwitz–Hankel prefactor algebra.**~~ Archived as non-core exploratory material; not retained in the cleaned Chapter 7.
- (c) **Analytic continuation of the inner Bromwich integral.** On the Hankel contour, $\alpha_{\pm} = \pm t/(2i\pi)$ are purely imaginary (for $t$ on the negative real axis). The Step 2c derivation uses the Bose–Einstein expansion to bypass the analytic continuation question (the Hankel identity is applied term-by-term to $e^{-jt}$ with $j \geq 1$, where convergence is automatic). A direct verification that $\mathcal{L}^{-1}[e^{-\alpha\sqrt{s}}]$ extends to purely imaginary $\alpha$ remains of independent interest.
- (d) ~~**Evaluate the Hankel integral in closed form.**~~ **RESOLVED** — the Bose–Einstein + Gaussian Hankel identity gives $\sum_m (-1)^m\zeta(1/2-n+2m)/(m!(16\pi^2 z)^m\Gamma(1/2+n-2m))$.

---

### Problem 14.15 (Double Integral Representation and Prefactor Verification)
The archived double integral representation of the completed zeta function:

$$\Lambda(s) = \frac{1}{4\pi\mathrm{i}} \int_{\sigma-\mathrm{i}\infty}^{\sigma+\mathrm{i}\infty} \frac{\zeta(u)}{\cos(\pi u)} \left[\int_0^1 t^{s/2-1}\, \Psi_u(t)\, dt + \int_1^{\infty} t^{-(s+1)/2}\, \Psi_u(t)\, dt \right] du$$

involves the generalized theta function $\Psi_u(t) = \sum_{n=1}^{\infty} n^{u-1} e^{-\pi n^2 t}$. The residue at the pole $u = 1$ of $\zeta(u)$ should recover the classical theta-function integral for $\Lambda(s)$.

Open questions:
- (a) Verify the exact numerical prefactor ($1/(4\pi\mathrm{i})$) by checking the $u = 1$ residue against the known formula $\Lambda(s) = \int_0^1 t^{s/2-1}\frac{\vartheta(t)-1}{2}\,dt + \int_1^{\infty} t^{-(s+1)/2}\frac{\vartheta(t)-1}{2}\,dt + \frac{1}{s(s-1)}$.
- (b) Does the double integral converge absolutely for all $s \in \mathbb{C}$, or only in a restricted region? The inner $t$-integrals converge for appropriate $s$, but the outer $u$-integral requires control of $\zeta(\sigma+\mathrm{i}\tau)$ along the contour.
- (c) Can the double integral be reduced to a single integral by evaluating the inner Mellin transforms of $\Psi_u(t)$ in closed form? For $\Psi_u(t) = \sum_n n^{u-1} e^{-\pi n^2 t}$, the inner integrals are incomplete Gamma functions: $\int_0^1 t^{s/2-1} e^{-\pi n^2 t}\,dt = (\pi n^2)^{-s/2}\gamma(s/2, \pi n^2)$ and $\int_1^{\infty} t^{-(s+1)/2} e^{-\pi n^2 t}\,dt = (\pi n^2)^{(s-1)/2}\Gamma(-(s-1)/2, \pi n^2)$.

### Problem 14.16 (Connection to Moments of $\zeta$ on the Critical Line)

**Status: RESOLVED on the moment side** (G-body [Theorem 15.6](Thrash/X_G_Body_Theorems.md#156-moments-of-zeta12mathrm-it2-through-g-and-the-gue-bridge));
retained below for the open sub-questions (b) (growth of $A(2m+1)$) and (c) (the Fermi–Dirac/$1/\sinh$ kernel). This is the
*moment face* of the Mellin–Barnes convolution of Problem 14.19.

The Mellin-Barnes representation of $A(1)$ in the archived spectral-decomposition draft involves $|\zeta(1/2+\mathrm{i}\tau)|^2/\sinh(\pi\tau)$ on the critical line. This connects the leading spectral coefficient $A(1)$ to the second moment of $\zeta$.

Open questions:
- (a) Can the higher coefficients $A(2m+1)$ for $m \geq 1$ be similarly related to shifted moments $\int |\zeta(1/2+\mathrm{i}\tau)|^2 \cdot \tau^{2m}\,d\tau$ or to the twisted second moments $\int \zeta(\sigma+\mathrm{i}\tau)\,\zeta(1-2m-\sigma-\mathrm{i}\tau)\,d\tau$?
- (b) Do the conjectural asymptotics for moments of $\zeta$ (Keating-Snaith, CFKRS) translate into asymptotic formulas for $A(2m+1)$ as $m \to \infty$?
- (c) The $1/\sinh(\pi\tau)$ kernel in Remark 7.12.2 is the same Fermi-Dirac kernel appearing in the Abel-Plana formula. Is this connection merely formal, or does it reflect a deeper structural link between the spectral decomposition (Chapter 7) and the arithmetic of the closed form (Chapter 6)?

**Resolution (a).** The archived functional-equation calculation provides an affirmative answer: applying the functional equation $\zeta(1-2m-u) = \chi(1-2m-u)\,\zeta(2m+u)$ to the Mellin-Barnes integral gives:

$$A(2m+1) = \frac{(-1)^{m+1}\,\pi^m}{2\,m!}\int_{-\infty}^{\infty}\frac{\chi(1-2m-\sigma-\mathrm{i}\tau)\,\zeta(\sigma+\mathrm{i}\tau)\,\zeta(2m+\sigma+\mathrm{i}\tau)}{\cos(\pi(\sigma+\mathrm{i}\tau))}\,d\tau.$$

The product $\zeta(\sigma+\mathrm{i}\tau)\,\zeta(2m+\sigma+\mathrm{i}\tau)$ is a shifted second moment with shift $h = 2m$, studied by Ingham (1926) and Motohashi (1997). Parts (b) and (c) remain open.

**Moment connection resolved via the G-body (the archived [G-Body chapter](Thrash/X_G_Body_Theorems.md#156-moments-of-zeta12mathrm-it2-through-g-and-the-gue-bridge)).** The
moments of $|\zeta(1/2+\mathrm{i}\tau)|^2$ on the critical line are now fully
explicit through the kernel $G$ ([Theorem 15.6](Thrash/X_G_Body_Theorems.md#156-moments-of-zeta12mathrm-it2-through-g-and-the-gue-bridge)):
the torus/G-bridge identity $|\zeta(1/2+\mathrm it)|^2=W_{\mathrm{tor}}(t)|M(\mathrm it)|^2$
(rel $10^{-60}$), the second moment
$\int_0^T|\zeta|^2\,dt=T\log(T/2\pi)+(2\gamma-1)T+O(T^{1/4})$ with the corrected
secondary coefficient $2\gamma-1=0.1544\ldots$, the fourth moment
$\int_0^T|\zeta|^4\,dt=(1/2\pi^2)T(\log T)^4+\cdots$ (CUE constant $a_2g_2=1/(2\pi^2)$),
and the sixth moment with exact $a_3g_3=5.711919696\times10^{-6}$. These answer the
moment side of the spectral-coefficient connection and feed the GUE zero-statistics
bridge (mean spacing, pair correlation, spacing distribution).

Additionally, the archived analysis identifies a **Mellin-transform obstruction**: the naive approach of extracting $A(2m+1)$ from residues of $\pi^{-w}\Gamma(w)\zeta(2w)$ at $w = -m$ fails because $\zeta(-2m) = 0$ (trivial zeros) for $m \geq 1$. This explains why the $1/\cos(\pi u)$ kernel is necessary.

**Gamma/theta content: pointwise decoupled, but returned in the mean (2026-11-12).** The Gamma/Bose machinery of
Chapter 7 is *pointwise* decoupled from $|\zeta(\tfrac12+it)|$: the $\Gamma^*$ kernel is phase-blind and its
amplitude is the monotone Bose factor $1/(1-e^{-2\pi y})$ (Remark 7.15c; cf. Remark 2.22.1). Yet that same
Gamma (Stirling) content **returns in the mean**: the $\log(T/2\pi)$ main term of the second moment

$$\int_0^T\Big|\zeta\Big(\tfrac12+it\Big)\Big|^2 dt=T\log\frac{T}{2\pi}+(2\gamma-1)T+E(T)$$

is sourced exactly by the Riemann–Siegel angle $\theta(t)=\arg\Gamma(\tfrac14+\tfrac{it}{2})-\tfrac t2\log\pi$,
whose derivative satisfies $\theta'(t)=\tfrac12\log(t/2\pi)+O(t^{-2})$ (verified: the residual is the
$-1/(48t^2)$ term, one order stronger than $O(1/t)$). Concretely $-2\theta'(t)=-\log(t/2\pi)+O(t^{-2})$, which
supplies the full $\log(T/2\pi)$ coefficient of the second moment. The decoupling is therefore a **phase**
decoupling only — the Gamma content is displaced from the pointwise phase into the mean, where it reappears
unchanged as the logarithmic main term. *Source:
`numerics/ch07_moments_log.py`; Remark 7.15c of [Chapter 7](07_Hankel_Contour.md).*

### Problem 14.17 (Even Bilateral Identity and $Y_0$-Hankel Theory)
The even bilateral identity (Theorem 5.16(a)) was originally numerically verified but lacked a downstream development analogous to Chapters 6--7 (which use only identity (b)). The obstruction was that the Sommerfeld evaluation of the $K_0$ sum against the Fermi-Dirac kernel produces the Neumann function $Y_0$ instead of $J_0$ (see the archived analysis in `Thrash/05_PathA_Removed.md`), breaking the standard Hankel transform machinery.

**Status.** Identity (a) has a formal derivation ([Proposition 6.14.5](06_Zeta_Connections.md), argument rotation). A downstream chain via the Neumann-Weber integral was attempted in a previous draft but was **numerically falsified**: the integral exchange introduces non-trivial correction terms, invalidating the predicted closed form and all dependent results. Parts (a)--(g) below are accordingly **open** (or re-opened).

Open questions:

- (a) **$Y_0$-Hankel analysis.** Can the $Y_0$-kernel integral arising from identity (a) be evaluated in closed form? The Neumann-Weber integral approach (converting $Y_0$-transform into a Hilbert transform of the known $J_0$-transform) was attempted but the resulting Bose-Einstein--Legendre form was numerically falsified. Alternative approaches may be needed.

- (b) **Even-parity spectral decomposition.** Does the parallel chain produce an independent spectral decomposition whose coefficients are supported on even $k$, complementary to the odd $k$ of path (b)? The attempted development in the previous draft depended on the falsified closed form.

- (c) **Argument transposition.** The $K_0$ sum in identity (a) uses arguments $(x \pm i\pi)$, while the $Y_e$ representation (Theorem 2.15) uses arguments $(\pi \pm ix)$. These are genuinely different ($\pi + ix$ has real part $\pi$; $x + i\pi$ has real part $x$). Is there an argument transposition identity connecting the two? If so, it would link identity (a) directly to $\mathcal{H}[Y_e]$ and potentially close the even/odd decomposition of the full Hankel integral. **Partially addressed:** [Proposition 6.14.5](06_Zeta_Connections.md) identifies the rotation $\pi + ix = i(x - i\pi)$, $\pi - ix = -i(x + i\pi)$, and shows how the Bessel connection formula $K_\nu(e^{i\pi/4}w)$ decomposes the $(\pi \pm ix)$ kernel $\mathcal{S}_n$ into the $(x \pm i\pi)$ kernels $\mathcal{K}_n^{\pm}$, with phase factors $\cos(\nu\pi/4)$ and $\sin(\nu\pi/4)$. What remains open: (i) the $I_\nu$ correction terms are shown to cancel by conjugate symmetry only in the proof sketch — a rigorous bound on the cancellation is needed; (ii) the transposition does not directly yield $\mathcal{H}[Y_e]$ from identity (a), because $Y_e$ uses scaled arguments $(\pi \pm ix)/\tilde{z}$ (Theorem 2.15) while identity (a) uses $\sqrt{(x \pm i\pi)z}$ — the scaling differs.

- (d) **Numerical test.** Define $\widetilde{F}(z) := (\pi/i)\int_{-\infty}^{\infty} [K_0(2\sqrt{(x+i\pi)z}) + K_0(2\sqrt{(x-i\pi)z})] W(x)\,dx$ and compute the Sommerfeld decomposition numerically (pole + branch-cut contributions) for test values $z \in \{1.5, \ldots, 5.6\}$. Verify the Bose-Einstein--Legendre closed form (Proposition 6.37) agrees with the direct $K_0$-sum computation. **Still open** (numerical verification needed). See also `HankelAudit.md` §H, checkpoints B, C, E, F — which test the foundational argument convention $(\pi \pm ix)$ vs. $(x \pm i\pi)$ (analytically resolved in §G, numerically unconfirmed).

- (e) **Even-parity spectral decomposition of $\Lambda(s)$ via path (a).** Extend the path (a) chain into Chapter 7 territory: derive the analogue of Theorem 7.5 with coefficients supported on even $k$, and determine whether the even-parity decomposition provides independent constraints on the zeta zeros. The previous attempt was invalidated by the numerical falsification of the path (a) closed form.

- (f) **Numerical verification of even coefficients.** If an even-parity spectral decomposition is eventually established, compute $\widetilde{A}(0), \widetilde{A}(2), \widetilde{A}(4)$ numerically and verify the combined critical line form against $\Lambda(1/2+\mathrm{i}x)$ for test values.

- (g) **Even-odd coupling and Möbius correction.** If even spectral coefficients $\widetilde{A}(2m)$ are defined, investigate the coupling between even and odd spectral families. A previous draft developed a Möbius connection mediated by $\zeta(s+1)/\zeta(s)$, but this depended on the falsified closed form and requires independent verification.

### Problem 14.17a (Odd-Sector $G_o$-Kernel Route and Stokes Correction)

The formal $G_o$-kernel rewrite in [Remark 7.5.5](07_Hankel_Contour.md#75-y_e-cancellation-in-mathcal-f-the-function-widetildemathcal-f-and-the-zeros) starts from Corollary 4.6c,

$$Y_o(t)=\sqrt{\frac{2}{\pi t}}\int_0^\infty e^{-G_o(u)/t}\,du,$$

and naively suggests a $J_0$-kernel representation for the Hankel contour. Numerical tests now show that this naive interchange is **false as stated**: the resulting Abel-regularized real $J_0$ integral does not reproduce $\mathcal H[Y_o](z)$.

The full geometric form of Theorem 4.6a points to the likely obstruction. Writing

$$Y_o(t)=\sqrt{\frac{2}{\pi t}}\int_0^\infty e^{-\mathcal G(p)/t}\left(\coth p-\frac{p}{\sinh^2 p}\right)dp,$$

one finds that the positive-real Laplace integral does not analytically continue naively to the Hankel sector, and contour deformation in the $p$-plane encounters a lattice of singular points $p=i\pi n$.

Near $p=i\pi n+\xi$,

$$\mathcal G(i\pi n+\xi)=\frac{i\pi n}{\xi}+\log\!\left(\frac{(-1)^{n+1}i\xi}{\pi n}\right)+O(\xi),$$

$$\coth(i\pi n+\xi)-\frac{i\pi n+\xi}{\sinh^2(i\pi n+\xi)}=-\frac{i\pi n}{\xi^2}+O(1),$$

so the missing term appears to be a **lateral/Stokes correction** rather than a constant phase factor.

Open questions:

- (a) Define rigorous upper and lower lateral continuations $Y_o^{(+)}(t)$ and $Y_o^{(-)}(t)$ of the Theorem 4.6a integral into the Hankel sector.
- (b) Derive an explicit formula for the jump $Y_o^{(+)}(t)-Y_o^{(-)}(t)$ in terms of the singular lattice $p=i\pi n$.
- (c) Determine whether the corrected contour formula yields an exact replacement for the naive $J_0$ kernel, or whether the proper kernel is no longer a pure Hankel--Bessel transform.
- (d) Clarify the resonant case $1/t \in \mathbb Z_{>0}$, where the local gamma-type model develops logarithmic behavior.
- (e) Decide whether this route can ever lead to a numerically stable and conceptually useful alternative derivation of Chapter 6, or whether it should remain only as a cautionary side problem.

### Problem 14.18 (Stieltjes Constants and Spectral Sum Rules — spectral cluster of Problem 14.11)
The Laurent expansion of the spectral decomposition (Theorem 7.5) at $s = 1$, compared with the standard Laurent expansion of $\Lambda(s) = \pi^{-s/2}\Gamma(s/2)\zeta(s)$ using the Stieltjes constants $\gamma_n$, yields an infinite family of exact sum rules (Proposition 7.12.8):

$$\sum_{m=1}^{\infty} A(2m+1)\left[\frac{1}{(2m)^{j+1}} + \frac{(-1)^j}{(2m+1)^{j+1}}\right] = \pi\left[(-1)^j + \lambda_j\right], \qquad j = 0, 1, 2, \ldots$$

where $\lambda_j$ encodes $\gamma_0, \ldots, \gamma_j$ and the Taylor coefficients of $h(s) = \pi^{-s/2}\Gamma(s/2)$ at $s = 1$. The residue matching gives $A(1) = -\pi$. The sum rules can be inverted to express the Stieltjes constants recursively in terms of the spectral coefficients (Proposition 7.12.9).

Open questions:
- (a) **Convergence of the sum rules.** The sums $\sum_{m \geq 1} A(2m+1)/(2m)^{j+1}$ involve the spectral coefficients, whose growth rate as $m \to \infty$ is not known (cf. Problem 14.2 for the analogous question about $C[n]$). Determine conditions on $A(2m+1)$ that ensure convergence for all $j \geq 0$, and verify numerically for $j = 0, 1, 2$. **Partially resolved:** summation by parts reduces the convergence question to the growth rate of the partial sums $\mathcal{A}_M = \sum_{m=1}^{M} A(2m+1)$. If $|\mathcal{A}_M| = O(M^{\alpha})$ for some finite $\alpha$, then the sum rules converge for all $j > \alpha - 1$, and the error in computing $\gamma_j$ from truncation at $M$ is $O(M^{\alpha-j-1})$. The full resolution requires determining $\alpha$ (cf. Problem 14.16(b)).
- (b) **Efficiency of the Stieltjes recursion.** Compare the spectral recursion (Proposition 7.12.9) with existing methods for computing $\gamma_j$ (Keiper, Kreminski, Johansson). Is the spectral method competitive for large $j$, or is it primarily of theoretical interest?
- (c) **Combined even-odd sum rules.** If an even spectral decomposition is eventually established, it should yield analogous sum rules involving even coefficients. Would the combined even-odd sum rules provide additional constraints or improved convergence?
- (d) **Connection to Li's criterion.** The Li coefficients $\lambda_n$ (14.13, within Problem 14.11) and the Stieltjes constants $\gamma_n$ are both determined by the Laurent/Taylor structure of $\zeta(s)$ at $s = 1$. Can the spectral sum rules bridge these two families, expressing Li's criterion directly in terms of the $A(2m+1)$?

### Problem 14.19 (Mellin-Ramanujan Duality and the Trivial-Zero Obstruction)

*Consolidated (2026-11-15): this entry merges the three Mellin–Barnes items formerly numbered 14.19,
14.20 and 14.21 — they all concern the single convolution $A(2m+1)=\tfrac{(-1)^{m+1}\pi^m}{2i\,m!}\int_{(\sigma)}\frac{\zeta(u)\zeta(1-2m-u)}{\cos(\pi u)}\,du$:
the Mellin-Ramanujan/trivial-zero obstruction below, the factorization of the zeta product (14.20), and
the inversion of the bilateral convolution (14.21). The moment side of the same object is Problem 14.16.*

The Mellin transform of the regular part $\Phi(t) = \sum_{n \geq 1}e^{-n^2\pi t} - 1/(2\sqrt{t})$ is $\mathcal{M}[\Phi](w) = \Lambda(2w)$ (Proposition 7.12.10). The Ramanujan Master Theorem applied to the formal power series $\Phi(t) = (2\pi)^{-1}\sum_m A(2m+1)\,t^m$ yields the interpolation $\varphi(w) = \pi^w\zeta(-2w)$ (Proposition 7.12.12), which vanishes at all positive integers $m \geq 1$ due to the trivial zeros $\zeta(-2m) = 0$. This makes the spectral coefficients $A(2m+1)$ for $m \geq 1$ **non-perturbative** — invisible to the Mellin-Ramanujan framework — and deepens the Mellin-transform obstruction of Remark 7.12.5.2 to a precise duality (Remark 7.12.12.3).

Open questions:
- (a) **Stokes constants and resurgent trans-series.** The coefficients $A(2m+1)$ reside in the trans-series sector of the asymptotic expansion of $\Phi(t)$ at $t = 0$. Can they be identified as **Stokes constants** in the Borel-resurgent sense? Specifically, define $\hat{\Phi}(\zeta) = \sum_{m \geq 0} A(2m+1)\zeta^m/(2\pi m!)$ as the formal Borel transform. What is the singularity structure of $\hat{\Phi}$ in the Borel plane, and do the singularity locations correspond to the $n^2\pi$ spacing of exponential corrections $e^{-n^2\pi/t}$? *(Note: the previous "Partially resolved" status has been retracted because it depended on the numerically falsified path (a) closed form. The question remains fully open.)*
- (b) **Quantifying the sign discrepancy.** The formal rightward contour closure in the inverse Mellin (Remark 7.12.12.2) produces a sign discrepancy relative to the Jacobi identity. Quantify the boundary term at infinity that resolves this discrepancy, and determine whether it admits a closed-form expression in terms of the spectral coefficients or theta function values.
- (c) **Even-parity analogue.** Does the Ramanujan Master Theorem applied to the even-parity regular part produce an analogous obstruction? The even coefficients $\widetilde{A}(2m)$ involve $\zeta(1-2m) = -B_{2m}/(2m) \neq 0$ (non-trivial!), suggesting the Ramanujan interpolation **succeeds** for the even family. *(Note: the previous "Resolved" status, based on Section 7.10 material, has been retracted — the even-parity RMT analysis depended on the numerically falsified path (a) closed form. The question remains open, contingent on establishing even spectral coefficients by an alternative route.)*
- (d) **Alternative kernels.** The $1/\cos(\pi u)$ kernel resolves the trivial-zero obstruction by accessing half-integer poles. Are there other kernels with the same property? Characterize the class of Mellin-Barnes kernels $K(u)$ such that $\int_{(\sigma)} K(u)\,\zeta(u)\,\zeta(1-2m-u)\,du$ recovers $A(2m+1)$ exactly.

#### 14.20 Factorization of the Zeta Product (absorbed into Problem 14.19)
Section 7.4.10 develops two approaches to separating the product $\zeta(u)\,\zeta(1-k-u)$ in the Mellin-Barnes integral (Formal Identity 7.12): (I) a formal double sum via the sech kernel (Proposition 7.12.17) and (II) a convergent divisor-function series (Proposition 7.12.18). *(A third approach via Ramanujan coprime factorization was removed from the active text because it depended on the even spectral coefficients via the numerically falsified path (a) closed form.)*

Open questions:
- (a) **Regularization of the formal double sum.** The expression $A(2m+1) = \frac{(-1)^m\pi^m}{m!}\sum_{a,b}b^{2m}\sqrt{ab}/(a+b)$ (Proposition 7.12.17) is a divergent double Dirichlet series whose Mellin-Barnes regularization is exact. Determine whether standard regularization methods (zeta regularization, analytic continuation in auxiliary parameters, Cesàro averaging) reproduce the Mellin-Barnes value. Is there an analogue of the Ramanujan summation for double Dirichlet series that applies here?
- (b) **Explicit evaluation of $K_m(n)$.** The kernel function $K_m(n) = \frac{1}{2\mathrm{i}}\int_{(\sigma)}\chi(-2m-u)\,n^{-u}/\cos(\pi u)\,du$ ($\sigma > 1$) in Proposition 7.12.18 involves the chi factor and $1/\cos(\pi u)$. Evaluate $K_m(n)$ in closed form for small $m$ (especially $m = 0$), and determine its asymptotic behavior as $n \to \infty$ for general $m$. Is $K_m(n)$ expressible in terms of classical special functions (Bessel, hypergeometric, etc.)? *(Status: blocked — since $A(2m+1)$ cannot be computed independently, no numerical validation of $K_m(n)$ evaluations is possible.)*
- (c) **Convergence rate of the divisor-function series.** The sum $\sum_n \sigma_{-(1+2m)}(n)\,K_m(n)$ is convergent for $\sigma > 1$ (Proposition 7.12.18). Quantify the rate of convergence — in particular, does $|K_m(n)| = O(n^{-\alpha})$ for some $\alpha > 0$, and how does $\alpha$ depend on $m$? Is the series efficient enough for numerical computation of $A(2m+1)$?
- (d) ~~**Bernoulli coprime sums for $\widetilde{A}(2m)$.** The coprime factorization expresses $\widetilde{A}(2m)$ as $-B_{2m}/(2m)$ times a coprime pair integral. Evaluate this coprime integral explicitly and determine whether the resulting formula is more tractable than the Mellin-Barnes integral for computing even spectral coefficients. *(Retracted: this depended on the numerically falsified path (a) closed form.)*~~
- (e) **Resolving the $0 \cdot \infty$ indeterminacy.** The removed coprime factorization for odd $A(2m+1)$ produces $\zeta(-2m) \cdot [\text{divergent sum}] = \text{finite}$. Can this indeterminacy be resolved by a limiting procedure (e.g., replacing $\zeta(-2m)$ by $\zeta(-2m+\varepsilon)$ and taking $\varepsilon \to 0$), yielding a coprime-pair representation of $A(2m+1)$ as a distributional limit? The underlying question about the odd coprime obstruction remains valid.

#### 14.21 Inversion of the Bilateral Convolution (absorbed into Problem 14.19)

The Mellin-Barnes integral (Formal Identity 7.12) expresses $A(2m+1)$ as a convolution of $\zeta(u)$ with $\zeta(1-2m-u)$, weighted by the kernel $1/\cos(\pi u)$:

$$A(2m+1) = \frac{(-1)^{m+1}\pi^m}{2i\,m!}\int_{(\sigma)}\frac{\zeta(u)\,\zeta(1-2m-u)}{\cos(\pi u)}\,du, \qquad 0 < \sigma < 1.$$

This is an **auto-convolution** of $\zeta$ (the two factors are both copies of $\zeta$, evaluated at shifted arguments $u$ and $1-2m-u$). The sequence $\{A(2m+1)\}_{m \geq 0}$ determines $\zeta(s)$ uniquely via the **indirect** route:

$$\{A(2m+1)\} \xrightarrow[\text{Cor. 7.12.3}]{\text{formal series}} \Phi(s) = \frac{1}{2\pi}\sum A(2m+1)\,s^m \xrightarrow{\text{Borel resum}} \Phi(u)\;\text{(exact)} \xrightarrow[\text{Prop. 7.12.10}]{\text{Mellin}} \Lambda(2w) = \pi^{-w}\Gamma(w)\zeta(2w).$$

*(Note: the Borel resummation step was previously attributed to the archived Theorem 7.27 (Section 7.10.12), which depended on the numerically falsified path (a) closed form. The theoretical chain is conjectural until Borel resummability of $\Phi$ is established by an alternative route.)*

However, this indirect route passes through Borel resummation (a highly transcendental operation). Open questions:

- (a) **Direct deconvolution.** Is there a direct inversion of the Mellin-Barnes convolution that avoids the Borel intermediary? On the critical line $u = 1/2 + i\tau$, the integral becomes $\int |\zeta(1/2+i\tau)|^2 \cdot K_m(\tau)\,d\tau$ (for $m = 0$), suggesting a connection to the inverse problem of recovering $\zeta(1/2+i\tau)$ from its autocorrelation — a classical phase retrieval problem. For $m \geq 1$, the two zeta factors are at different heights ($\zeta(1/2+i\tau)$ and $\zeta(-2m+1/2-i\tau)$), breaking the autocorrelation symmetry. Can this asymmetry be exploited?

- (b) **Transform-space approach.** In the Mellin convolution picture, the integral $\int \zeta(u)\zeta(w-u)\,K(u)\,du$ with kernel $K = 1/\cos(\pi u)$ can be viewed as a bilinear form in $\zeta$. If $\zeta$ were replaced by a function $f$ with known Mellin transform $\hat{f}$, the convolution theorem would give $(\hat{f} * \hat{f})$ in the dual space. Does the $1/\cos(\pi u)$ kernel admit a factorization that diagonalizes this bilinear form, allowing spectral inversion?

- (c) **Generating function for the convolution.** Define $F(w) := \int_{(\sigma)} \zeta(u)\zeta(w-u)/\cos(\pi u)\,du$ as a function of the continuous parameter $w$ (not just the discrete values $w = -2m$). What are the analytic properties of $F(w)$? In particular, does $F(w)$ satisfy a functional equation, and can analytic continuation in $w$ beyond the even negative integers provide additional constraints on $\zeta$?

- (d) **Comparison with other integral equations.** The present convolution integral determines $\zeta$ from the spectral coefficients $A(2m+1)$. Are there other integral equations for $\zeta$ derivable from the bilateral series framework (e.g., via kernel factorization or change of variables) that might be more tractable for inversion?

---

## 14.E Recommendations for Future Work

1. **Rigorous Proofs**: The formulas in the notebooks should be given rigorous proofs with proper hypotheses, including precise convergence conditions and contour specifications.

2. **Numerical Studies**: Computational verification of the identities would strengthen confidence in the results. The preliminary numerical checks should be extended.

3. **Extension to Complex Analysis**: Study the analytic continuation of $Y(z)$, $Y_e(z)$, and $Y_o(z)$ to the complex plane, including the determination of branch cuts and singularity structure.

4. **Physical Applications**: Explore whether these functions appear in physics (e.g., statistical mechanics, quantum field theory), particularly through the Bessel K representations of [Section 6](07_Hankel_Contour.md).

5. **Computational Implementation**: Create efficient algorithms for computing these functions, leveraging both the series definitions and integral representations.

---

### Problem 14.22 (Canonical Passage from $F$ to Its Arithmetic Shadow)

The direct theta-lift of $F$ is not the $q$-Pochhammer object, but the arithmetic shadow

$$
\mathfrak{F}(z)=-\frac{\pi^2}{2}\log\operatorname{QPochhammer}(e^{-z},e^{-z})
$$

has the exact Mellin factor

$$
\frac{\pi^2}{2}\,\Gamma(w)\zeta(w)\zeta(w+1)
$$

**Erratum (2026-11-09, `numerics/ch13_arith_shadow_2026-11-09.py`).** The factor is $\frac{\pi^2}{2}$, not $1$: with $\mathfrak{F}=-\frac{\pi^2}{2}\log\operatorname{QPochhammer}(e^{-z},e^{-z})$ one has $\mathfrak{F}=\frac{\pi^2}{2}\sum_{n\ge1}\sigma_{-1}(n)e^{-nz}=\frac{\pi^2}{2}\sum_{n\ge1}(\sum_{d\mid n}\tfrac1d)e^{-nz}$, hence $\int_0^\infty\mathfrak{F}\,z^{w-1}dz=\frac{\pi^2}{2}\Gamma(w)\zeta(w)\zeta(w+1)$ (measured ratio $2/\pi^2=0.202642\dots$ against the printed $\Gamma\zeta\zeta$).

and completed form proportional to $\xi(w)\xi(w+1)$.

Open question:

- Can one construct a canonical summation, projection, or regularization map

$$
F \longmapsto \mathfrak{F}
$$

that preserves enough analytic structure to connect the geometric critical-line representation of $F$ with the exact arithmetic structure of $\mathfrak{F}$?

**Answer (2026-11-12, negative).** No such map exists, and the
obstruction is sharp. The carrier $F(a)=D(a)=\sum_k k^{-1/2}/(k+a)$ ([Thm 8C.18](Thrash/08C_Ramanujan_Mellin_Route.md))
has the *single-zeta* Mellin $M[D](s)=\Gamma(s)\Gamma(1-s)\zeta(\tfrac32-s)$, whose integer residues reproduce both
half-integer ladders — lower $\zeta(\tfrac12-n)$ at $s=1+n$, upper $\zeta(\tfrac32+n)$ at $s=-n$ — meeting at the
cusp $\zeta(\tfrac12)$; one Mellin unifies both halves (this is the analytic form of the duality of
[Remark 7.15a](07_Hankel_Contour.md)). The shadow $\mathfrak{F}$ instead has the *double-zeta* Mellin
$\tfrac{\pi^2}{2}\Gamma(w)\zeta(w)\zeta(w+1)$. The two are separated by (i) **one vs two Euler factors per prime**
(the second factor is the divisor convolution $\sigma_{-1}=1*\mathrm{id}^{-1}$) and (ii) **weight $\tfrac12$ vs
weight $1$**. No spectral operation closes the gap: continuation/average/Borel act only on the argument $s$, a
theta/$\rho$-lift multiplies a single Dirichlet factor (scale law $M[D(a/n)]=n^sM[D](s)$), and the natural weight-1
lift lands on $\zeta(w)\zeta(w+\tfrac32)\neq\zeta(w)\zeta(w+1)$ — mis-shifted by the intrinsic $\tfrac12$. The Bose
amplitude $|\Gamma^*(iy)|^2=1/(1-e^{-2\pi y})$ turns out to be the shadow's *own* Lambert kernel $1/(e^{nz}-1)$
against the carrier's rational kernel $1/(k+a)$, confirming the wall rather than crossing it. *Source:
`numerics/ch13_carrier_shadow_2026-11-12.py`.*

### Problem 14.23 (Rigorous Abel-Plana Bridge for the $J_0$-Lambert Object)

The convergent object

$$
H(z)=-\sum_{n=1}^{\infty}\frac{e^{-n-z/n}n^n}{n\,n!}
$$

appears to admit a direct Abel--Plana decomposition whose correction term is formally very close to the original function $F$.

Open questions:

- Can the Abel--Plana representation of $H$ be justified rigorously in the present oscillatory setting?
- Can one prove a clean exact relation, or a controlled asymptotic relation, between $H$ and $F$?
- Does this bridge give a better analytic route to the arithmetic shadow or to stable zeta-coefficient extraction than the older formal bilateral reorganizations?

**Resolved (2026-11-09).** The relation is **exact**, not merely "formally close". Writing
$a_n=n^{n-1}e^{-n}/n!$ (the tree/Stirling coefficients), $H=-\sum a_n e^{-z/n}$, and $F=F_H+F_K$ with
$F_H=\pi^2\sum a_n e^{-z/n}$ ([Prop. 8.2.2](08_Product_Formula_F.md)) and $F_K=-2\pi^2\mathcal K$,
one has the exact identity

$$H(z)=-\frac{F_H(z)}{\pi^2}=\frac{F_K(z)-F(z)}{\pi^2}=-\frac{F(z)}{\pi^2}-2\,\mathcal K(z),$$

i.e. the Euler–Maclaurin/Abel–Plana correction term of $H$ **is** $-F/\pi^2$ exactly (equivalently
$\sum a_ne^{-z/n}-\int_0^\infty a_x e^{-z/x}dx=F/\pi^2$ with $a_x=x^{x-1}e^{-x}/\Gamma(x+1)$), verified to
$\ge24$ digits at $z\in\{\tfrac12,1,2,4,9,16\}$. The old "formally very close to $F$" upgrades to a clean
exact relation; the bridge is tree-to-tree and does **not** by itself reach the arithmetic shadow
$\mathfrak F$ (Problem 14.22) — it *renders explicit* the projection $F\mapsto F_H=-\pi^2H$, which is
arithmetic-free by construction. *Source: `numerics/ch13_HvF_abelplana_2026-11-09.py`.*

6. **Bilateral Series Regularization**: The regularization methods developed in Appendix A1 should be validated across a wider range of $z$ values, and the effective Gevrey classification (Gevrey-1 vs Gevrey-2) should be established rigorously. The Stokes constants warrant further investigation for their potential connection to the zeros of $\zeta(s)$.

7. **Closed-Form Summation via Hankel Transform**: The closed-form expressions obtained in Section 7 (archived) via Hankel transforms --- involving $\log(1 - e^{-s})$ and polylogarithms $\operatorname{Li}_{3/2+i}(e^s)$ --- should be rigorously validated and their equivalence to the regularized bilateral series established.

8. **Even Bilateral Identity (Path (a))**: The even bilateral identity (Theorem 5.16(a)) remains an open problem. The attempted resolution via the Neumann-Weber integral was numerically falsified. Finding an alternative closed form for the $Y_0$-kernel integral, or a different route to an even-parity spectral decomposition, is a key open direction.

9. **Bilateral Zeta Convolution and Divisor Functions**: The bilateral sum $\sum_i (-1)^{i+1}\zeta(1/2-i)\,\zeta(5/2+i)$ **equals** $2\pi\zeta(2) = \pi^3/3$ *exactly* (formerly "at optimal truncation, 4 digits"; now a true equality, see below). More generally, by the bilateral residue calculus (see **9(f)** and `numerics/ch06_bilateral_residue_calculus.py`), the *exact* value is
   $\sum_i (-1)^{i+1}\zeta(1/2-i)\,\zeta(7/2+i-2w) = \pi\,\zeta(3-2w)[1-\sec(2\pi w)]$ (not the previously recorded $\approx 2\pi\zeta(3-2w)$; the old "$\sim12\%$ truncation error away from half-integers" is the factor $[1-\sec(2\pi w)]/2$, which is $1$ at $w=1/2$). The sum is **Gevrey-2 divergent** (not Abel/Borel/Gauss summable) as a term-by-term series, but its regularized value is now closed-form. Approaches to investigate:

   - **(a) Divisor function / $\sigma_k$ representation.** Each product $\zeta(1/2-n)\zeta(1/2-n+2m)$ can be written via functional equation as $\chi(1/2-n)\chi(1/2-n+2m)\sum_j \sigma_{2m}(j)/j^{1/2+n}$ (convergent for $n>2m$, verified). However, the bilateral sum over $i$ of these reflected forms produces a Wright-type bilateral series $\sum_j (-t)^j/\Gamma(1/2+j)$ which remains Gevrey-divergent. **Status: does not regularize.**

   - **(b) Lambert series / Eisenstein series.** The Lambert series $\sum \sigma_k(n)e^{-nt}$ converges for $t>0$ and its Mellin gives $\Gamma(s)\zeta(s)\zeta(s-k)$. For $k$ odd, this relates to Eisenstein series $E_{k+1}(\tau)$ with modular transformation $E_{2m}(-1/\tau)=\tau^{2m}E_{2m}(\tau)$. **TODO:** Investigate whether $\Theta_1(z)$ can be expressed via Eisenstein series and whether the modular properties give new closed forms for $D(k)$.

   - **(c) Rankin–Selberg convolution.** The integral $\int_{\mathcal{F}} |\theta(\tau)|^2 E_s(\tau)\,d\mu$ connects theta functions to $L$-functions via Rankin–Selberg unfolding. Our $\Theta_1(z)$ is a theta derivative; the Rankin–Selberg method might yield a spectral decomposition that avoids the bilateral divergence. **TODO:** Formulate the Rankin–Selberg integral for our specific theta series and determine if it provides convergent access to individual zeta values.

   - **(d) Resurgence / transseries.** The exponential terms $e^{-n^2/(4z)}$ in $\Theta_1(z)$ encode information at **different exponential scales**. Via Stokes analysis / alien calculus, different $\zeta(1/2-n)$ might be separable from the transseries at each exponential level. **TODO:** Identify the Stokes constants of the bilateral asymptotic expansion and determine if they encode individual zeta values at half-integers.

   - **(e) $D(k)$ closed forms — RESOLVED (2026-11-05).** The inner sums $D(k) = \sum_i (-1)^{i+1}\zeta(1/2-i-k)\zeta(1/2+i-k)$ have the
     **exact** value
     $$\boxed{\,D(k)=2\pi\,(-1)^k\,\zeta(-2k)\;}\qquad\Longrightarrow\qquad D(0)=-\pi,\quad D(k)=0\ \ (k\ge1),$$
     obtained by converting the bilateral sum to a residue sum via the exact identity
     $\sum_i(-1)^i g(i)=-\pi\sum_\alpha\operatorname{Res}[g\,\csc(\pi z)]$ (valid here — not asymptotic — because $\zeta$ grows
     only polynomially in $\operatorname{Im}z$ while $\csc(\pi z)$ decays exponentially). The integrand has exactly two poles. The
     earlier "$D(2)\approx-0.01$, factorial growth for $k\gtrsim12$" were **optimal-truncation artefacts** of a divergent series whose
     regularized value is $0$ (partial sums fluctuate around $0$ with growing amplitude). The same device reproduces recommendation 9
     exactly: $\sum_i(-1)^{i+1}\zeta(1/2-i)\zeta(5/2+i)=2\pi\zeta(2)=\pi^3/3$ is a *true equality* (both poles at $z=-\tfrac12,-\tfrac32$
     contribute $\zeta(2)$). **Consequence:** the outer sum terminates, $\sum_k D(k)(-1/(4z))^k/k! = -\,\pi$. *Source:
     numerics/ch06_D_sequence_id.py.*

   - **(f) General bilateral residue calculus — RESOLVED (2026-11-05).** The (e) device is a general
     *exact* identity, not a special-case trick. For any meromorphic $f$ of polynomial growth in
     $\operatorname{Im}z$ with finitely many poles off the integers,
     $\sum_i(-1)^i f(i)=-\pi\sum_\alpha\operatorname{Res}[f\,\csc(\pi z)]$ (rectangle $R_N$; $\zeta$ grows
     polynomially, $\csc$ decays like $2e^{-\pi|\operatorname{Im}z|}$). For $f(z)=\zeta(a-z)\zeta(b+z)$ this gives the closed form
     $$\boxed{\ \sum_i(-1)^i \zeta(a-i)\zeta(b+i)\;=\;-\,\pi\,\zeta(a+b-1)\,[\csc(\pi a)+\csc(\pi b)]\ }\qquad(a,b\notin\mathbb Z,\ a+b\neq 2)$$
     (degenerate $a+b=2$: a double pole with value $\pi^2\csc(\pi a)\cot(\pi a)$, which is $0$ for half-integer $a$). In the
     half-integer family $\zeta(p+\tfrac12-i)\zeta(q+\tfrac12+i)$ this collapses to
     $\sum_i(-1)^{i+1}\zeta(p+\tfrac12-i)\zeta(q+\tfrac12+i)=\pi\,\zeta(p+q)[(-1)^p+(-1)^q]$. Consequences: (i) the basic kernel
     $\sum_i(-1)^i\zeta(\tfrac12-i)\zeta(\tfrac12+i)=\pi$; (ii) rec-9's $w$-family is $\pi\zeta(3-2w)[1-\sec(2\pi w)]$, *not*
     $2\pi\zeta(3-2w)$; (iii) $D(k)=2\pi(-1)^k\zeta(-2k)$ follows as row $p=0,\,q=-2k$. Full table and reconciliation:
     `numerics/ch06_bilateral_residue_calculus.py`.

### Problem 14.24 (Analytic Continuation of $C[s]$ via Mellin-Barnes)

The coefficient sequence $C[n]$ admits the single-contour representation ([Corollary 6.13e](06_Zeta_Connections.md#633-closed-form-kernel-y_ey_o-cancellation)):

$$C[n] = \frac{1}{2\pi i}\oint_{|z|=\delta} \frac{A(z)^{-(n+1)/2}}{z^{n+1}}\,dz,
\qquad A(z)=-\frac{2(\log(1+z)-z)}{z^2},$$

valid for integer $n$ only (the factor $z^{-s-1}$ is multi-valued on the closed contour for non-integer $s$; numerical verification shows $C[s]$ varies by up to $112\times$ with $\delta$ at $s=1.5$). An analytic continuation of $C[s]$ to complex $s$ would open the Ramanujan Master Theorem path to the lifted spectral functions of Chapters 9--10 and 13, bypassing the Stirling-number obstruction of the Nemes triple sum.

The Mellin-Barnes approach (derived from the BesselK origin of $C[n]$) provides the correct framework. The key identity:

$$\int_0^1 K_0\!\bigl(2\sqrt{G_e(t)z}\bigr)\,dt = \frac{1}{2\pi i}\int_{c-i\infty}^{c+i\infty} M(s)\,z^{-s}\,ds,$$

with Mellin kernel:

$$M(s) = \Gamma(s)^2 \int_0^1 G_e(t)^{-s}\,dt,$$

where $G_e(t) = 1 - \pi t\cot(\pi t) + \log(\pi t\csc(\pi t))$ ([Definition 2.3](02_Ye_Function.md#23-lambert-w-connections)). The residues $\operatorname{Res}_{s=k+1/2} M(s)$ recover $C[2k]$.

> **Numerical correction (2026-06-16):** The published definition in earlier drafts contained an incorrect factor of $1/2$: $M(s) = \frac12\,\Gamma(s)^2\int_0^1 G_e(t)^{-s}\,dt$. Numerical verification shows that the factor $1/2$ produces $C[0] = \sqrt{2}\cdot\operatorname{Res}_{s=1/2} M_{\text{half}}(s) \approx 0.5$, not $C[0] = 1$. The corrected kernel $M(s) = \Gamma(s)^2\int_0^1 G_e(t)^{-s}\,dt$ (without $1/2$) reproduces $C[0] = 1$ to within $5\times 10^{-4}$:
> $$C[0] = \sqrt{2}\cdot\lim_{s\to 1/2^-}(s-\tfrac12)M(s) = 0.99983(5).$$
> The $1/2$ factor was a transcription error from the inverse Mellin transform prefactor.

**Open questions:**

1. **Closed form of $\int_0^1 G_e(t)^{-s}\,dt$.** Can this integral be expressed in terms of known special functions (e.g., $\zeta(s)$, $\Gamma(s)$, hypergeometric functions)? The small-$t$ expansion $G_e(t) = (\pi^2/2)t^2 + (\pi^4/36)t^4 + \cdots$ suggests a representation as an infinite sum of Beta integrals or a Meijer $G$-function.

2. **Explicit Mellin-Barnes representation of $C[s]$.** If the Mellin kernel $M(s)$ can be written in closed form, then $C[s]$ can be defined via:

$$C[2s] := -\frac{\pi}{(-1)^s 2^{s-1/2}\Gamma(s+1/2)^2} \cdot \operatorname{Res}_{w=s+1/2} M(w),$$

> **Sign correction (2026-11-05).** The printed formula carried a missing overall minus. With
> $M=\Gamma(s)^2\int_0^1 G_e^{-s}dt$, $\operatorname{Res}_{1/2}M=-\tfrac1{\sqrt2}$ and
> $\operatorname{Res}_{3/2}M=+\tfrac{\sqrt2}{48}$ give $C[0]=-1$, $C[2]=-\tfrac1{12}$ under the old (no-minus)
> reading; the overall minus restores $C[0]=+1$ and $C[2]=+\tfrac1{12}$, matching the recurrence
> $C[0]=1,\ C[1]=\tfrac23,\ C[2]=\tfrac1{12}$. (The earlier "$\sqrt2$" factor in the 2026-06-16 correction is
> *not* the same as this sign; that factor addressed the old $1/2$ in $M$, this addresses the residue-to-$C$ map.)

where for non-half-integer $s$ the residue is understood via analytic continuation of the kernel. Determine whether $C[s]$ defined this way is single-valued and satisfies a functional equation.

3. **Growth of $C[s]$ in $\operatorname{Im}(s)$.** Numerical experiments with the (delta-dependent) contour integral show $|C[-1/2+it]| \sim \exp(c\cdot t^\alpha)$ with $\alpha>1$. Determine the true growth rate from the Mellin-Barnes representation and whether it is compatible with the Ramanujan Master Theorem growth conditions.

4. **Connection to the spectral coefficients $A(2m+1)$.** An analytic continuation of $C[s]$ would provide a tool to study the sums $\sum_k C[k]\,\zeta(k+1)\,x^k$ in the language of analytic continuation, potentially shedding light on the spectral coefficients $A(2m+1)$ and the sum rules of Problem 14.18.

**Partial resolution (2026-11-13, question 2/4) — `numerics/ch13_Codd_continuation_2026-11-13.py`.** The *odd* half of
$C[s]$ has an explicit, single-valued analytic continuation through the spectral function $E(s)$ of
[Prop. 8.7.1](08_Product_Formula_F.md#87-mellin-transform-and-the-möbius-lift), **not** through the
(delta-dependent) contour,
$$
C_{\mathrm{odd}}(s)=e^{+i\pi s}\,\frac{E(s)}{2^s\,\Gamma(s)},
$$
meromorphic on $\mathbb C$) — holomorphic on $\operatorname{Re}s>-1$, with **order-$n$
poles at $s=-n$ ($n\ge1$)** — and regular (removable) at $0$ with
$C_{\mathrm{odd}}(0)=\operatorname*{Res}_{s=0}E=-1=-C[0]$), reproducing $C_{\mathrm{odd}}(m)=C[2m-1]$ for
$m\ge2$ to $10^{-40}$ via the bridge $C[2m-1]=\frac{(-1)^mE(m)}{2^m(m-1)!}$ (the lone exception $m=1$ is the arc at
the branch point: $E(1)=-\tfrac13=1-2C[1]$). **No functional equation** $s\leftrightarrow1-s$ holds: the odd side is
"critical" with no mirror, consistent with. In the rescaled coefficient
$a[n]=C[n]\,2^{n/2}\Gamma(\tfrac{n+1}2)/\sqrt\pi$ the two parities unify — $a[2k]=\gamma_k$ (Stirling) and
$a[2n+1]=\tfrac{(-1)^{n+1}E(n+1)}{\sqrt{2\pi}}$ — i.e. $M(s)$ (inverse window) and $E(s)$ (positive-power window) are
the *same* tree object $T=-\!W(-x)$ with matched residues. The even half ($C[2k]$ from $M(s)$ residues) remains as
before; $C_{\mathrm{odd}}$ is the *odd* completion. `numerics/ch13_Codd_continuation_2026-11-13.py`.

**Meromorphic structure of $\Phi$ closed (2026-11-19) — `numerics/ch13_Phi_meromorphic_structure_2026-11-19.py`,
`numerics/ch13_Laurent_tower_closedform_2026-11-19.py`.** The weight factor $\Phi(s)=2\pi i\,E(s)/\Gamma(s)$ underlying
$C_{\mathrm{odd}}$ is now fully characterized as a *meromorphic* function: **order $2$ / genus $2$** (the pole lattice $\{-n\}$ of
order $n$ forces the Nevanlinna counting function $N(r,\infty)\sim r^2/4$, superseding the "entire / order 1 / type $\pi$" picture), with a
Laurent tower at $s=-n$ in a **single-index closed form** (two structural collapses: $P(-u)\Gamma(1-u)=e^u$; and the unsigned-Stirling
product $\prod_{m=1}^n(1-\tfrac um)=\tfrac1{n!}\sum_\sigma|s(n+1,\sigma+1)|u^\sigma$),
$$a_{n,n-\nu}=-2\pi i\sum_{\rho=0}^{\nu+1}(-1)^{\nu+1-\rho}F_\rho\,\bigl|s(n+1,\nu+2-\rho)\bigr|,\qquad
F_\rho=\frac{(1+\pi^2)^{\rho/2}\sin(\rho\arctan\pi)}{\pi\,\rho!},$$
verified to $10^{-49}$ against the Bell$\times G_k$ double convolution; leading $a_{n,n}=-2\pi i\,n!$ and subleading
$a_{n,n-1}=2\pi i\,n!(H_n-1)$ exact, with **no** "$n!\times f_\nu$" factorization (`[twierdzenie]`: the clean separation is a
convolution of the universal spectrum $\{1\pm i\pi\}$ in $\nu$ against a degree-$2(\nu+1)$ Stirling polynomial in $n$). The genus-2
canonical constants are $q_1=\Phi'(0)/\Phi(0)=-1$ (`[twierdzenie]`; via the tree $S_0=T(e^{-1})=1$ and the finite-part identity
$I_{10}+I_{\infty0}=-\gamma$, itself proved from Binet 1839 + Frullani 1821 + Abel–Plana —
`numerics/ch13_tree_Frullani_gamma_2026-11-19.py`) and
$q_2=-e_1-\frac{(1+\gamma)^2}{2}-\frac{\pi^2}{12}=0.2028964412058024885903\ldots$ (`[numeryka]`; transcendental, governed by the
$\ln$-tree constant $S_1=\sum_m m^{m-1}e^{-m}\ln m\,/\,m!$).

**Laurent tower of $E(s)$ — explicit principal part (2026-11-18) — `numerics/ch13_E_Laurent_tower_2026-11-18.py`.** The *explicit* Bell-tower principal part of the odd half, missing from the
two blocks above, is (`[twierdzenie]`; verified to $10^{-8}$–$10^{-12}$ by Cauchy contour):
$$
E(s)=\sum_{k=0}^{n}\frac{(-1)^{k+1}p_{n-k}}{(s+n)^{k+1}}+E^{\mathrm{reg}}_n,\qquad
p_j=[x^j]P(x),\quad P(x)=\exp\Big((\gamma-1)x-\tfrac{\zeta(2)}2x^2+\tfrac{\zeta(3)}3x^3-\cdots\Big).
$$
The leading coefficient at $s=-n$ is $(-1)^{n+1}$ (an integer $\pm1$), **not** $-d_n$; the $p_j$ are complete **Bell polynomials**
in $(\gamma,\zeta(2),\zeta(3),\dots)$. Low orders:
$$E(s)=-\tfrac1s\ \text{(order 1, }s=0);\qquad
E(s)=\frac1{(s+1)^2}+\frac{1-\gamma}{s+1}\ \text{(order 2, }s=-1);$$
$$E(s)=-\frac1{(s+2)^3}+\frac{\gamma-1}{(s+2)^2}-\frac{\frac{(\gamma-1)^2}{2}-\frac{\pi^2}{12}}{s+2}\ \text{(order 3, }s=-2).$$

**Correction to “$d_n$”.** The inverse-Stirling $d_n$ are **residues of $\zeta_*$**, not of $E$:
$\operatorname{Res}_{s=1-n}\zeta_*(s)=d_n$ (with $d_n=[x^{-n}]\,1/\Gamma^*_{\rm std}(x)$, the UV/Stirling end, rational in
$\zeta(2m)$). $E$'s poles are the *other* (IR/log-singularity) end, the Bell coefficients $p_j$. Only $n=0$ coincides:
$\operatorname{Res}_{s=0}E=-1=-d_0$ (there the pole is genuinely simple); for $n\ge1$ the pole has order $n+1$, so
$\operatorname{Res}_{s=-n}E$ is **undefined**.

> **⚠️ SUPERSEDED by `numerics/ch13_E_Laurent_tower_2026-11-18.py` / `numerics/ch13_Laurent_tower_closedform_2026-11-19.py`** (the
> 2026-11-13 blocks flagged by `numerics/ch13_E_residues_2026-11-15.py` and `numerics/ch13_Codd_continuation_2026-11-13.py` are now
> withdrawn): “$\Phi$ entire” (it is meromorphic, order-$n$ poles at $-n$), “$E$ has simple poles” and
> “$\operatorname{Res}_{s=-n}E=-d_n$” (order $n+1$, leading $(-1)^{n+1}$, $n\ge1$ has no residue), and “$C_{\rm odd}$ entire”
> (it has an order-$n$ pole at $-n$). The recursive value $C_{\rm odd}(m)=C[2m-1]$ for $m\ge2$ is unchanged.

**Even half resolved (2026-11-13) — `numerics/ch13_Ceven_continuation_2026-11-13.py`.**
The *even* half also has a canonical meromorphic continuation, but **no** closed form and **no** $E$-analogue:
$$
C_{\mathrm{even}}(s)=\gamma(s)\,\tfrac{\sqrt\pi}{2^s\,\Gamma(s+\tfrac12)}=\tfrac{\gamma(s)}{(2s-1)!!_{\mathrm{cont}}},
$$
where $\gamma(s)$ is the analytic continuation of the Stirling coefficients $\gamma_n$ of $\Gamma^*$ (Nörlund–Rice/Hankel after
the EGF $B(u)=\sum\gamma_nu^n/n!$, radius $2\pi$). It reproduces $C_{\mathrm{even}}(n)=C[2n]$ **exactly**
(to $10^{-35}$ on the carrier identity $\sqrt\pi/(2^n\Gamma(n+\tfrac12))=1/(2n-1)!!$, values to $10^{-45..-54}$). **Key asymmetry:** the odd side is
closed by a *rational* tree moment $E(s)$ (GF $R_s(T)$ rational in $T$), but the even side has **no** such $E$: its OGF is the transcendenta
$\Gamma^*(1/w)=\exp\bigl(\sum_m\tfrac{B_{2m}}{2m(2m-1)}w^{2m-1}\bigr)$ with an essential singularity at $w=0$, and its logarithmic layer has Borel
transform $B_{\log}(u)=\tfrac1{2u}\coth\tfrac u2-\tfrac1{u^2}$ with an **infinite** pole lattice $u=\pm2\pi im$ (verified to $10^{-41}$) — so
$\gamma(s)$ is **not D-finite**. **Poles of $C_{\mathrm{even}}$:** $\{-\tfrac12-k:k\ge0\}\cup\{-1-k:k\ge0\}$ (half-integer carrier ladder + integer
from $\Gamma(s+1)$), none for $\operatorname{Re}s>-\tfrac12$, single-valued — in contrast to $C_{\mathrm{odd}}$ (poles at
$s=-1,-2,\dots$, of order $n$ at $s=-n$). *(⚠️ Superseded by the 2026-11-18 erratum below: $C_{\rm even}$ and $\gamma(s)$ are
**entire**, no poles; the half-integers $\{-\tfrac12-k\}$ are *zeros*, not poles.)*
**No functional equation** $s\leftrightarrow1-s$ holds (rigorously): the carrier already breaks it
($\Gamma_{\mathrm{car}}(s)\Gamma_{\mathrm{car}}(1-s)=\cos\pi s/(1-2s)$) together with the pole-lattice obstruction. The Mellin kernel
$I(s)=\int_0^1G_e(t)^{-s}dt$ is re-verified (references to $10^{-8..-9}$); no $pF_q$/Meijer-$G$/Hurwitz closure; the strongest form is the left edge
$\tfrac12\sum_jD_j(s)\tfrac{(1/4)^{j+1/2-s}}{j+1/2-s}$ plus two pole lattices. The only remaining [open] is the Stokes (sectorial) ambiguity of
$\gamma(s)$ off $\mathbb Z$. *(⚠️ Superseded — closed by the 2026-11-20 Stokes clarification below: $\gamma(s)$ and $C_{\rm even}(s)$ are
entire, hence carry no Stokes phenomenon; the genuine resurgence lives only in $\Gamma^*$.)*

**Even half *canonical* (2026-11-14) — the Stokes ambiguity is excluded by Carlson: Problem 14.24 even half now closed.**
*(⚠️ Superseded — this "closed by Carlson (type $\pi/2<\pi$)" claim is REFUTED by the 2026-11-18 erratum below: the type is
$\pi$, not $\pi/2$, so Carlson does not apply; the even half is re-opened and then recovered by the ZERO lattice, not by growth.
See the 2026-11-18 erratum, the same-day UPDATE, and the 2026-11-20 Stokes clarification below.)*
`numerics/ch13_Ceven_carlson_2026-11-14.py`. The $\gamma(s)$ continuation has **maximal type**
(it interpolates $\gamma_n\sim\tfrac1\pi\Gamma(n)(2\pi)^{-n}\sin\tfrac{\pi n}2(1+O(n^{-2}))$, so the Carlson constant of *that* function is
$\ge2\pi$ and Carlson's theorem does **not** apply to it). But Carlson does apply to $C_{\mathrm{even}}(s)=\gamma(s)\sqrt\pi/(2^s\Gamma(s+\tfrac12))$,
whose indicator is (`[twierdzenie]`)
$$h(\theta)=\tfrac\pi2|\sin\theta|-\cos\theta\,\log(4\pi^2),\qquad\text{type }\tfrac\pi2<\pi.$$
The Stokes competitors $e^{\pm2\pi ims}$ have type $\ge2\pi>\pi$, and the boundary competitor $\sin(\pi s)$ has type $\pi$ — so the ambiguity
(agreement with $C_{\mathrm{even}}$ on $\mathbb Z_{\ge0}$) is **real** as a formal statement but **excluded** by Carlson: the Borel singularity
of the log layer sits at $|u|=2\pi$, while the Carlson constant is $\pi$ (gap $\pi$). **Symmetry closed on both sides** (`[twierdzenie]`): the odd
half by rationality of the tree moment $E(s)$, the even half by type $<\pi$ — neither admits a nontrivial Carlson/Stokes competitor.

> **⚠️ ERRATUM (2026-11-18) — the even-half "Carlson closure" above is REFUTED, and the "poles" of $C_{\rm even}$ above are wrong.**
>, `numerics/ch13_Ceven_type_diagnosis_2026-11-18.py`
> (`[twierdzenie+numeryka]`, dps 60). Two corrections, both overturning the 2026-11-13/14 blocks:
>
> **(1) $C_{\rm even}$ is ENTIRE, not meromorphic (and $\gamma(s)$ is ENTIRE, no poles).**
> In the Mellin form $\gamma(s)=-\tfrac1{\Gamma(-s)}\int_0^\infty B(-x)x^{-s-1}dx$ the carrier
> $1/\Gamma(-s)$ is entire; equivalently the Hankel integral in $\gamma(s)=\tfrac{\Gamma(s+1)}{2\pi i}\oint B(u)u^{-s-1}du$
> *vanishes* at $s=-1,-2,\dots$ (analytic integrand on a closed loop), cancelling the $\Gamma(s+1)$ poles. Measured:
> $\gamma(-1)=4.8964$, $\gamma(-2)=14.086$, $\gamma(-3)=28.248$ (finite, no poles). Hence $C_{\rm even}=\gamma(s)\sqrt\pi/(2^s\Gamma(s+\tfrac12))$
> is entire, with zeros exactly at the negative half-integers $\{-\tfrac12,-\tfrac32,\dots\}$ and *regular* at $-1,-2,\dots$
> (the "poles at $\{-1/2-k\}\cup\{-1-k\}$" of the 2026-11-13 block are spurious; those are zeros/regular points).
>
> **(2) The type is $\pi$, not $\pi/2$ — so Carlson does NOT apply and the even half is RE-OPENED.**
> The 2026-11-13/14 blocks identified the continuation $\gamma(s)$ with
> $\tfrac1\pi\Gamma(s)(2\pi)^{-s}\sin\tfrac{\pi s}{2}$, but that is *not* a continuation (it forces $\gamma(2m)=0$, contradicting
> $\gamma_{2m}\neq0$). The correct carrier is $\sin(\pi s)$ (period $1$), so
> $|C_{\rm even}(it)|\approx0.1712\,t^{-1/2}e^{\pi t}$: the type is exactly $\pi$. Since Carlson's theorem requires
> type $<\pi$, the boundary competitor $\sin(\pi s)$ — which already vanishes on $\mathbb Z$ — is not excluded, and the
> entire perturbation $C_{\rm even}(s)+c\,\tfrac{\sqrt\pi}{2^s\Gamma(s+\tfrac12)}\sin(\pi s)$ interpolates the same
> $\{C[2n]\}$ at the same type $\pi$ for every $c\neq0$. **Uniqueness of the even half is open again.**
> (The odd half remains closed by rationality of $E(m)$; only the even half is affected.)

> **📌 UPDATE (2026-11-18, same day) — the even half is *recovered*, but by the ZERO lattice, not by growth.**
> + `numerics/ch13_Ceven_uniqueness_reopen_2026-11-18.py`
> (`[twierdzenie]` + `[twierdzenie+numeryka]`, dps 60). Sharpened — non-uniqueness under (a)–(c) but uniqueness under (d):
> **(a) reality on $\mathbb R$ + (b) real-axis decay $(4\pi)^{-x}$ + (c) type $\pi$ with the exact indicator
> $h(\theta)=\pi|\sin\theta|-\cos\theta\log(4\pi)$** are *jointly insufficient*: the edge family
> $f_c=C_{\rm even}+c\,\sin(\pi s)(4\pi)^{-s}$ ($c\in\mathbb R$) shares all three and still interpolates $C[2n]$.
> **(d) the half-integer zero lattice $f(-\tfrac12-k)=0$** restores uniqueness: the reduced competitor
> $g=(f-C_{\rm even})/\phi=\sin(\pi s)\,q(s)$ becomes $\Gamma$-free with type
> $\sqrt{(\pi/2)^2+\log^2(2\pi)}=2.4177<\pi$, so Carlson forces $g\equiv0$.
> **⇒ the canonicality datum is the zero structure, not the growth.** Correction to the *decay* constant:
> $\log(4\pi)=2.53102\ldots$ (the earlier `NOTE_Ceven_type_diagnosis` quoted the wrong $\log(4\pi^2)=3.6757$).
>
> **Zero census (sharpened, `[twierdzenie+numeryka]`):** the *non-real* zero set of $C_{\rm even}$ is **finite** —
> four conjugate pairs in $(4k+1,4k+2)$ ($k=0,1,2,3$; $\operatorname{Im}=0.6152,0.2584,0.1378,0.0406$) that
> **collide with the real axis at $k=4$**, thereafter two real zeros per interval. Real zeros: one per even gap
> $(2m,2m+1)$ ($x_m-2m\to0.3834$ for odd $m$, $\to0$ for even $m$). Contrast: $C_{\rm Bose}(s)$ is real-only (no complex zeros).

> **⚠️ WITHDRAWN (2026-11-19) — the "repelled near-tangencies" are an artefact; $(4k+3,4k+4)$ has ZERO zeros.**
>, `numerics/ch13_Ceven_Z8_factorization_2026-11-18.py`
> (`[twierdzenie]`). The 2026-11-18 block below (now struck) read the $\min_x|D(x)|\sim1.08/n$ dips in the odd
> intervals $(4k+3,4k+4)$ as "asymptotically-degenerate conjugate pairs collapsing onto the real axis". This is
> **false**: the stationary points there are *quadratic degeneracies* — at a critical point $D'(x^*)=0$ one has
> $\operatorname{Im}D(x)=O((x-x^*)^3)$, so $|D|$ has a **cubic** (real-tangency) floor, not a conjugate pair. There is
> **no** pair, no crossing, and no further real-root configuration at large $n$. The correct zero census is the
> $Z_4$ structure: residues $r_n=(-1)^n A_n$ with sign word $(-,-,+,+)$ of period $4$; one real crossing in
> $(4k,4k+1)$ and in $(4k+2,4k+3)$; a local maximum in $(4k+1,4k+2)$; a local minimum — but **zero zeros** — in
> $(4k+3,4k+4)$; counting $N(r)\sim r$; the "four conjugate pairs" above are the finite non-real set (a *paired*
> structure of $Z_4$, not a symmetry), colliding at $k=4$. (The same "repelling pairs" claim is struck from the
> 2026-11-18 zero-census note; see `NOTE_Ceven_Z8_factorization` for the corrected $Z_4$ table.)

> **Stokes ambiguity clarified and closed (2026-11-20) — `numerics/ch13_Stokes_Xi.py`.** The flag "Stokes
> (sectorial) ambiguity of $\gamma(s)$ off $\mathbb Z$" conflates two distinct objects. (i) The genuine resurgence lives in
> $\Gamma^\*$, whose Gevrey-1 series $\sum\gamma_n z^{-n}$ has Borel logarithmic singularities at the lattice $u=\pm2\pi im$ and
> Stokes rays $\arg z=\pm\tfrac\pi2$, with jump given exactly by the two-sector Bose reflection $1/(1-e^{\mp2\pi iz})$
> (verified $10^{-41}$). (ii) $\gamma(s)$ and $C_{\rm even}(s)$ are **entire**, so they carry **no** Stokes phenomenon; their
> "ambiguity" is a *Carlson interpolation* freedom $\gamma(s)\mapsto\gamma(s)+\sin(\pi s)Q(s)$, real but **not** an ambiguity of a
> divergent sum. It is removed by the half-integer zero lattice of the carrier $\Gamma(s+\tfrac12)$ (the $(2n-1)!!$-denominator),
> which reduces any competitor to a $\Gamma$-free function of type $2.4177<\pi$ and lets Carlson apply — the canonical datum is
> the **zero structure**, not growth and not the median. Consequently the even half is *canonical* in the sense (a)–(d) of the note
> (value on $\mathbb Z$, reality on $\mathbb R$, decay $(4\pi)^{-s}$, zeros at $\{-\tfrac12-k\}$), and the word "Stokes" in the flag
> is resolved: it belongs to $\Gamma^\*$, fully captured by the Bose one-loop formula.

#### Numerical Results (2026-06-16)



| Quantity | Value | Error |
|----------|-------|-------|
| $\operatorname{Res}_{s=0.5} M(s)$ | $-0.707146(5)$ | $5\times 10^{-6}$ |
| $C[0]$ (from corrected formula) | $1.00017(5)$ | $0.02\%$ |
| $C[0]$ (direct limit $s\to 0.5^-$) | $0.99983(5)$ | $5\times 10^{-4}$ |

**Pole structure confirmed:** M(s) has poles at $s=0$ (double, from $\Gamma(s)^2$) and $s=0.5$ (simple, from integral divergence). As $s\to 0.5^-$, $M(s) \sim -0.707/(s-0.5)$.

**Integral convergence:** $\int_0^1 G_e(t)^{-s}\,dt$ converges for $\operatorname{Re}(s) < 1/2$. The divergence at $s=0.5$ is logarithmic in the integral but becomes a simple pole after multiplication by $\Gamma(s)^2$. Values for $s < 0.5$ can be computed via analytic subtraction of the $t=0$ singularity.

**Barrier to $k\ge 1$ (now resolved — 2026-11-05):** The earlier claim that computing residues
at $s=1.5,2.5,\dots$ needs a functional equation was **wrong**. Term-by-term integration of the
$t\to0$ ("left edge") of $G_e^{-s}$ is valid for *all* $s$ away from the (now explicit) half-integer poles — no
continuation past $s=\tfrac12$ is required, because the left-edge series
$\tfrac12\sum_j D_j(s)\tfrac{(1/4)^{j+1/2-s}}{j+1/2-s}$ converges with poles only at half-integers. (The fatal
$10^{140}$-span was an artefact of direct quadrature + Padé, which is abandoned.) The right edge
($t\to1$) contributes order-$n$ poles at $s=-n$ from the $-\log(1-t)$ term. With this, the residues are
$\operatorname{Res}_{1/2}I=-\tfrac1{\sqrt2\pi}$, $\operatorname{Res}_{3/2}I=+\tfrac{\sqrt2}{12\pi}$, hence
$\operatorname{Res}_{1/2}M=-\tfrac1{\sqrt2}$, $\operatorname{Res}_{3/2}M=+\tfrac{\sqrt2}{48}$, recovering
$C[0]=1$ and $C[2]=\tfrac1{12}$ to $10^{-12}$ (*Source: numerics/ch13_Cs_mellin.py*). The **closed-form
question** for $I(s)$ remains open (honest negative: no $pF_q$/Meijer-$G$/Hurwitz form, no
$s\leftrightarrow1-s$ equation — the left-edge coefficients $p_j=\tfrac{3+2j}{j+1}\zeta(2j+2)$ are not of
$pF_q(1)$ shape).

---

## 14.F Real-Exponent Lifts and Sparse Lift Classification

These conjectures summarize the current numerical evidence for real-exponent and sparse quadratic lifts.

### Conjecture 14.25 (Real-exponent zero-shift duality)

For all $a>0$ and all zero indices $m$,
$$\delta_m^{(\Theta,a)} + \delta_m^{(\mu,a)} \approx 0,$$
i.e., the theta-shift and Möbius-shift are antisymmetric to first order, with midpoint $z_m(F)$.

### Conjecture 14.26 (Resonance crossings)

The sign of $\delta_n^{(\Theta,a)}$ reverses at exponent values $a_{n,m} \approx \log_2(z_m(F)/z_n(F))$, forming a non-periodic resonance ladder.

### Conjecture 14.27 (Scale-2 dominance)

For any sparse quadratic lift $\mathcal S_{\mathcal A}(z) = \sum_{n\in\mathcal A} F(n^2 z)$ with $1,2\in\mathcal A$, the first-order zero shift satisfies
$$\delta_m^{(\mathcal A)} = \frac{-F(4\,z_m(F))}{F'(z_m(F))} + O\!\left(\sum_{n\ge3} F(n^2 z_m)\right).$$
Numerically verified to 0.5% for $m=1,2$.

### Problem 14.28 (Resonance law derivation)

Derive the resonance law (Conjecture 14.26) from the asymptotic spacing of the zeros of $F$.

### Problem 14.29 (Theta-side golden ratio equation)

Determine whether the theta-side equation $S_a(\varphi)=0$ has a solution for any $a>0$ (golden ratio target).

### Problem 14.30 (Analytic continuation of $F(z)$ to negative $z$)

Establish a rigorous analytic continuation of $F(z)$ to $z<0$ (the branch-average $J_0+Y_0$ model gives candidate values but lacks proof; see 12N §10B).

### Problem 14.31 (Exact form of the constant $C$ in the $\mathcal{E}_\mu$ explicit formula)

The Laurent expansion of $M_{S_\mu}(1+d)$ near $d=0$ yields (archived Chapter 17, §17.8):

$$R_1(z) = z^{-1}\bigl(B\log z + C\bigr),$$

with $B = 27\pi$ (exact, from $\Phi'(0) = -9I$) and $C \approx -431.53812$ (numerical). The exact closed form of $C$ in terms of Stieltjes constants $\gamma_n$ and zeta values remains unknown.

Open question:
- Express $C$ exactly as a combination of $\gamma_n$, $\zeta(k)$, and elementary constants.

**Closed (2026-11-13), with a structural correction —.** The Laurent
coefficients are
$$
B=-\frac{3\pi}{i}\,\Phi'(0),\qquad
C=\frac{\pi^3}{i\,\zeta(2)}\Big[-\frac{\Phi''(0)}{4}+\Phi'(0)\Big(2\gamma-\frac{\zeta'(2)}{\zeta(2)}\Big)\Big],
$$
where $\Phi(s)=\int_{-R}^{R}\frac{W(e^{x-1})}{1+W(e^{x-1})}\big[(x+i\pi)^{-s}-(x-i\pi)^{-s}\big]dx$. **$\gamma_1$ and
$\zeta(\tfrac12)$ do not enter $C$** ($\gamma_1$ appears only in the next coefficient $A_0$). The crucial structural fact:
$\Phi'(0)$, $\Phi''(0)$ diverge logarithmically, so **$B$ and $C$ are regularization-dependent** (they grow with the
cutoff $R$: measured $B=53.22,84.82,121.65,160.85,201.05$ and $C=-257.04,-431.16,-656.93,-923.47,-1224.47$ at
$R=5,10,20,40,80$). The printed "$B=27\pi$" and "$C=-431.53812$" are therefore *not* universal constants: they are
the values at the particular scheme $R^\ast$ with $\Phi'(0)=-9i$ ($R^\ast=10.00143$). An exact closed form *as a
combination of $\gamma_n$ and $\zeta(k)$ alone does not exist*, because the object depends on the cutoff; what does
exist is the above $(\Phi'(0),\Phi''(0))$ parameterization. [negative:] the $M_J$-only route gives the wrong sign
($A_{-2}\approx+48\ldots54$); the full $M_F=M_J-2\pi^2M_K$ is required. `numerics/ch13_explicit_constants_2026-11-13.py`.



## 14.F′ Odd-sector, Mellin–Barnes, and Stieltjes problems (formerly orphaned under §14.F)

### Problem 14.32 ($\Psi_{\text{odd}}(s)$ and the odd-sector spectral function)

The odd-sector analog $\mathcal G_\mu$ ([Section 5](05_Resolvent_Lift.md), the odd-sector dual; archived) depends on the kernel $\Psi_{\text{odd}}(s)$, whose analytic form is not known in closed form:

1. **Analytic form of $\Psi_{\text{odd}}(s)$.** Unlike $\Phi(s)$ (Lambert $W$ kernel in closed form), $\Psi_{\text{odd}}$ depends on $\kappa(x) = d(G_o^{-1})/dx$, known only as a series for $x<2$ and asymptotically for $x\to\infty$.

2. **Even-odd duality.** The ratio $\Psi_{\text{odd}}/\Phi \approx 0.85$. The candidate $\Psi_{\text{odd}}(s)=\Phi(s)-\tfrac12$ is **refuted** (2026-11-13): $c(s)=\Phi(s)/i-\Psi_{\text{odd}}(s)$ is not constant (it runs $-1.01$ at $s{=}0.5$, $+0.004$ at $s{=}2$, $+4.9\cdot10^{-6}$ at $s{=}10$, changing sign), and $\Psi_{\text{odd}}/\Phi\to1$ as $s\to\infty$ also fails (the ratio passes $1$ and grows). The "$\approx0.85$" is a one-point coincidence ($\Psi/\widetilde\Phi(1)=0.884$), not a structural limit.

3. **Zero of $\Psi_{\text{odd}}(s)$ at $s\approx 2.8$** *(corrected below to $s_0=2.950313676477$ in the 2026-11-13 update)*.** $\Psi_{\text{odd}}(s)$ crosses zero (native, simple; see below), introducing a sign change in the residues of $\mathcal G_\mu$. *Correction (2026-11-13):* the contrast with $\Phi$ being "negative for all $s>0$" is **false** — the common spectral function $E(s)$ (hence $\widetilde\Phi$) has its own zero at $s_E=3.33169$, so $\Phi$ changes sign too; and the $\Psi_{\text{odd}}$ zero is **not** a solution of $E=\tfrac12$ (it is a genuine one-fold zero of $\Psi_{\text{odd}}$ itself, unrelated to $\Phi$).

**Numerical closure of items 3–4 (2026-11-13) —
`numerics/ch13_Psi_odd_zero_2026-11-13.py`.** In the verified $p$-parameterization
($G(p)=p\coth p-1+\log(\sinh p/p)$, $q'(p)=\coth p-p/\sinh^2 p$, cross-checked against the series
$\kappa(x)=\frac23-\frac4{135}x+\frac4{2835}x^2+\cdots$ to 14 digits), the zero is **simple at
$s_0=2.950313676477$** (slope $+0.10807$), **not** "$\approx2.8$" (that was a rounding from the defective
`PsiOddExact`). The tail $[200,\infty)$ in $p$ shifts the zero by only $\sim6.4\cdot10^{-7}$. [negative:] the
"known values" table ($\Psi_{\text{odd}}(0.25)=-1.094$, $\Psi_{\text{odd}}(1.0)=-0.996$, …) is an artefact of the
same defective function; the correct values are $\sim\!2\times$ larger in modulus at small $s$ (e.g. $-2.46$ at
$s=0.25$). Item 4 is discharged by the same parameterization: $\Psi_{\text{odd}}(s)$ for complex $s=\rho/2$ follows
from the integral $\frac1i\int_0^\infty q'(p)[(G+i\pi)^{-s}-(G-i\pi)^{-s}]dp$, which converges and needs no $R$-cutoff.

**Analytic closure of items 1–2 (2026-11-13) — `numerics/ch13_Psi_odd_closed.py`.** Item 1 has a **closed form in the same sense as $\Phi$**: the even
and odd saddle functions are the *one* master action $\mathcal G(p)=p\coth p-1+\log(\sinh p/p)$ read on two axes —
$G_o(q(p))=\mathcal G(p)$ with $q=p\coth p-1$ (real axis) and $G_e(t)=-\mathcal G(i\pi t)$ (imaginary axis; verified
$10^{-46}$) — whence $\Psi_{\text{odd}}(s)=\frac1i\int_0^\infty q'(p)[(\mathcal G+i\pi)^{-s}-(\mathcal G-i\pi)^{-s}]dp$ with the
elementary weight $q'=\coth p-p/\sinh^2 p$: a single absolutely convergent integral, non-elementary (the same
$\log$ under a shifted power as $\Phi$), but structurally closed, and both sectors descend to the one spectral
function $E(s)=\Phi\,\Gamma/(2\pi i)$ ($E(1..4)$ reproduced exactly). Item 2 is the refutation recorded above.

**The EGF bridge — the odd kernel IS the exponential generating function of $E(m)$ (2026-11-13, closes items 1–2)
— `numerics/ch13_Psi_odd_to_E_2026-11-13.py`.** Substituting the triple
unification $C[2m-1]=\tfrac{(-1)^m}{2^m(m-1)!}E(m)$ ($m\ge2$; the lone exception $m=1$, $E(1)=-\tfrac13=1-2C[1]$) into
$\kappa(x)=\sum_{k\ge0}C[2k+1](2x)^k$ gives, **exactly** (rational arithmetic, $k=0..13$),

$$\kappa(x)=\frac{d}{dx}G_o^{-1}(x)=\frac12\big[1-B(-x)\big],\qquad B(w)=\sum_{m\ge1}\frac{E(m)}{(m-1)!}\,w^{m-1},$$

equivalently $G_o^{-1}(x)=\tfrac{1-E(1)}2 x+\tfrac12\sum_{m\ge2}(-1)^m\tfrac{E(m)}{m!}x^m$ — the affine part $\tfrac12 x$
is exactly the $m{=}1$ gap. So the odd kernel is (up to an affine term) the **exponential generating function of the
spectral sequence** $\{E(m)\}$, and the fully explicit reduction to $E$ at kernel level is
$G_o^{-1}(x)=\tfrac{1-E(1)}2 x+\tfrac12\operatorname*{Res}_{u=0}\big[\log(1+\tfrac{x}{u+\log(1-u)})-\tfrac{x}{u+\log(1-u)}\big]$
(compact single residue of the master action $u+\log(1-u)$; coefficient-wise exact $m{=}2..8$). **But**
$\Psi_{\text{odd}}\Gamma/(2\pi)=E$ is **[negative]** in general — the sign flip at $s{=}3$ is *explained*, not an error:
$J(s):=\Psi_{\text{odd}}\tfrac{\Gamma(2)}{2\pi}-E(s)=-c(s)\tfrac{\Gamma(s)}{2\pi}$ with $c(s)=\tfrac{\Phi(s)}i-\Psi_{\text{odd}}(s)$
(verified $10^{-42}$ at $s=1,3,5,8$). Both halves descend to the *one* $E$, but through **different** transforms: even via
$\Phi=\tfrac{2\pi i}{\Gamma}E$, odd via the EGF $\kappa=\tfrac12[1-B(-x)]$; the nonzero difference $c(s)$ is why the naive
identification fails. *At $s=\rho/2$: $|E(\rho/2)|\in\{0.3945,0.4882,0.3345\}$ ($\rho=14.13,21.02,25.01$), consistent with the
$[0.208,0.653]$ range — nonsingular weight, no breakdown of the criterion.*

4. **Verification of $\mathcal G_\mu$ formula via $\zeta$ zeros.** The prefactor $\frac12\Gamma(s)^2\Psi_{\text{odd}}(s)/\zeta'(\rho)$ requires evaluation for complex $s=\rho/2$. The current `PsiOddExact` function does not correctly handle complex $s$ — a contour integral reformulation is needed.



### Problem 14.33 (Canonical Mellin-Barnes completion for the integer-zeta logarithmic lift)

The global Mellin-Barnes completion of $\mathcal H_s[\Lambda_o(-e^{-u})](z)$ for the integer-zeta logarithmic lift (former Chapter 11) remains prescription-sensitive:

1. The raw Mellin-Barnes integral is sensitive to the vertical-line truncation window, making it unsuitable as a canonical global object.

2. The $r=0$-regularized version (subtracting the explicit residue) is numerically more stable but not yet proven to be the correct analytic completion.

3. The damped-hybrid surrogate (Gaussian-damped remainder) is the most stable global object presently known, but is a numerical construct without analytic justification.

4. A Borel-Pad\'e regularization of the arithmetic simple-pole layer is plausible but not yet numerically stabilized.

Open questions:
- (a) Derive the exact contour-shift identity for the finite-cutoff Dirichlet/Mellin-Barnes integrand, with explicit bookkeeping of crossed residues and correction terms.
- (b) Determine how the formal infinite zeta-shifted contour (double-pole/local-coefficient structure) emerges from the finite-cutoff contour as the truncation parameter $m_{\max} \to \infty$, together with any required regularization or subtraction scheme.
- (c) Identify the operation that changes the finite part of the residue calculus — i.e., the bridge from cutoff subtraction to a canonical prescription (Abel/Borel reorganization, contour-dependent summation, or exchange-of-limits formula).





---

### Problem 14.34 (Stieltjes decomposition: formal only, despite infinite radius)

The Laurent expansion of $\zeta$ at $s=1$,

$$\zeta(s) = \frac{1}{s-1} + \sum_{n\ge 0} \frac{\gamma_n}{n!}\,(1-s)^n,$$

(Stieltjes constants $\gamma_n$) substituted at $s = \tfrac12 - i$ produces the formal decomposition

$$T(x) = \underbrace{\frac{2(\sqrt{x}-\operatorname{atanh}\sqrt{x})}{\sqrt{x}}}_{A_{\text{closed}}(x)}
+ \sum_{n\ge 0} \frac{\gamma_n}{n!}\,x\,\operatorname{LerchPhi}\bigl(x,-n,\tfrac32\bigr).$$

**Obstruction.** The regular part $\zeta(s)-1/(s-1)$ is **entire**, so the Stieltjes series has
**infinite** radius of convergence; there is **no** radius obstruction. The real difficulty is that
every evaluation point $s=\tfrac12-i$ ($i\ge1$) satisfies $|s-1|\ge\tfrac32$, where the terms
$\gamma_n(1-s)^n/n!$ grow ($\sim10^{14}$) before the tail eventually re-sums: the substitution is
*formal in practice* (extremely slow convergence far from $s=1$), not radius-limited. Numerically the
"Stieltjes–Lerch" partial sums only converge (ansatz-wise)
at $x=0.1$ (rel $3\times10^{-11}$); at $x=0.5$ and $x=0.8$ the terms blow up
($\sim10^9$–$10^{14}$). Conclusion recorded in [Section 6.4.3](06_Zeta_Connections.md#643-remarks-z3-kontorovichlebedev-and-z4-stieltjes-decomposition):
the decomposition is **asymptotic/formal only**, not a zeta-free convergent representation; the
convergent zeta-free form is the Borel one of Theorem 6.17, not this one.

### Problem 14.35 (Kontorovich–Lebedev closure failure for the Borel kernel)

Inserting the Kontorovich–Lebedev pair $f(t) = \int_0^\infty K_{i\tau}(t)F(\tau)d\tau$ into the
convergent kernel $G_B(x/k)$ of Theorem 6.17 does **not** close the sum: $K_{i\tau}(x/k)$ has no
elementary antiderivative against $G_B$, and the resulting $\tau$-integral reproduces (not
simplifies) the original problem. This mirrors the earlier Abel-plane negative (M20). KL is
therefore **not** a route to simplify or disambiguate $T_B$; the single-integral form of
Theorem 6.17 remains the effective closed form. See [Section 6.4.3](06_Zeta_Connections.md#643-remarks-z3-kontorovichlebedev-and-z4-stieltjes-decomposition).

---

## 14.G The G-Body: Solved Problems and the Obstacle-Thesis Program

The consolidated G-body results of the archived [G-Body chapter](Thrash/X_G_Body_Theorems.md) resolve a cluster of
earlier open items and state a new structural obstruction to RH:

**Solved / consolidated by the G-Body chapter:**
- **Mellin closure** — $M(s)=\int_0^\infty x^{-1-s}G(x)\,dx=-\pi\zeta(1/2+s)/(\Gamma(s-\tfrac12)\sin\pi s)=\zeta(1/2+s)\Gamma(\tfrac32-s)\cot(\pi s)$, $0<\mathrm{Re}s<1$; poles at $\mathbb Z$, zeros at
  $\tfrac12-k$, $M(\tfrac12)=-\pi$. (Theorem 15.1; "SOLVED" — was open in the 4-wing/user chain of
  Problem 14.19 (now absorbing former 14.21) and statements 14.22/14.24.)
- **Riemann–Siegel unification** — $Z_G(\tau)=e^{\mathrm i\theta(\tau)}Q(\tau)M(\mathrm i\tau)=Z(\tau)$
  exactly (rel $<10^{-60}$), real, even, zeros $=$ zeros of $\zeta$ on the line
  (29/29 at $T=100$, 649/649 at $T=1000$, no spurious); correct phase law
  $\arg\Lambda\equiv\theta+\arg M\pmod\pi$, and the "constant $c$" variant refuted.
  (Theorem 15.2.)
- **Corrected LHS / $R(t)$** — $\Phi(t)=|\zeta|^2R(t)$,
  $R(t)=\frac{t^2}{t^2+1/4}\frac{(1-e^{-2\pi t})^2}{1+e^{-2\pi t}}\to1$ monotone; the identity
  $|\Gamma(\mathrm it-\tfrac12)|^2=\Gamma^*(\mathrm it)\Gamma^*(-\mathrm it)$ refuted; seven
  zeta-line properties of $\Phi$ pass; $\Phi(0)=\zeta(1/2)^2=2.132635\ldots$. (Theorem 15.3.)
- **RH obstacle theorem** — integral-only: provable = real-axis emptiness, holomorphy in the
  strip, sign of $G$; not provable = simplicity, off-line emptiness, moment/Hankel/positivity
  routes; Rouché islands bounded ($\sigma^*\approx0.2713$); RH sits on the boundary of the
  natural domain. (Theorem 15.4; closes the "can Chapter 6 shed light on RH" question in the
  negative-as-stated sense — Problem 14.5.)
- **Four-wing/Borel verdict** — the 4-wing identity $W_1+W_2+W_3+W_4=M$ is false as
  transcribed; W4 is Borel-summable (radius $2\pi$, branch points $\pm2\pi\mathrm i$) but with the
  intrinsically complex sum $e^{\mathrm i\pi/8}\rho(s)$, so not a real shadow of $M$; the
  single Mellin closure is the convergent object. (Theorem 15.5.)
- **Moments + GUE** — Parseval via the regularized kernel, $I_2=T\log(T/2\pi)+(2\gamma-1)T+\Delta$
  ($\Delta=O(T^{1/4})$), $I_4=(1/2\pi^2)T\log^4T+\cdots$, $I_6=a_3g_3T\log^9T+\cdots$ with
  $a_3g_3=5.711919696\times10^{-6}$ exact, and the spacing/pair-correlation/spacing-distribution
  bridge equal to GUE. (Theorem 15.6; answers Problem 14.16(a) on the moment side.)

### Problem 14.36 (RH from the arithmetic of the coefficients — the obstacle-thesis problem)

By [Theorem 15.4(g)](Thrash/X_G_Body_Theorems.md#154-the-rh-obstacle-what-the-integral-definition-of-m-can-and-cannot-prove):
no integral-only condition on the bounded real kernel $G$ — built only from integrals of $G$
against $x^{\pm}$, $\log x$, or their powers on $0<\mathrm{Re}s<1$ — can force the Abel-limit
zeros of $M_G$ onto $\mathrm{Re}\,s=0$, because the $\sigma_0$-family
$g_{\sigma_0}(u)=(u^2-\tfrac12-\sigma_0^2/4)e^{-u^2}$ satisfies every such hypothesis with an
off-line zero. The sole unexploited resource is the **arithmetic of the coefficients**
$\zeta(\tfrac12+\mathrm i)$ inside $G$.

Open questions:

- (a) **Arithmetic lower bound.** Prove a lower bound on $|M(\sigma+\mathrm it)|$ in terms of
  arithmetic data (e.g. products over $\zeta(\tfrac12+k)$ or divisor sums defining $G$) that is
  positive on $\sigma\ne0$ and zero only on the critical line $\mathrm{Re}\,s=0$. Any such bound would
  exclude the $\sigma_0$-family and constitute a genuinely new theorem.

  *First achievable step — the Möbius/Euler bound (A1).* For $\sigma>\tfrac12$ the Dirichlet series
  $\zeta(\tfrac12+s)=\sum_n n^{-1/2-s}$ and its inverse $1/\zeta(\tfrac12+s)=\sum_n\mu(n)n^{-1/2-s}$
  converge absolutely; the triangle inequality on the Möbius sum,
  $\bigl|\sum_n\mu(n)\,n^{-\frac12-\sigma-\mathrm it}\bigr|\le\sum_n n^{-\frac12-\sigma}=\zeta(\tfrac12+\sigma)$,
  gives $|\zeta(\tfrac12+\sigma+\mathrm it)|\ge 1/\zeta(\tfrac12+\sigma)>0$. Feeding this through the Mellin
  closure $M(s)=\zeta(\tfrac12+s)\,\Gamma(\tfrac32-s)\cot(\pi s)$ (Theorem 15.1) yields the arithmetic lower bound

  $$|M(\sigma+\mathrm it)|\ \ge\ \frac{\pi}{|\Gamma(\sigma-\tfrac12+\mathrm it)|\,|\sin\pi(\sigma+\mathrm it)|\,\zeta(\tfrac12+\sigma)}\ >\ 0\qquad(\sigma>\tfrac12),$$

  so $M$ has no zeros in $\mathrm{Re}\,s>\tfrac12$ (equivalently, no $\zeta$-zero with $\mathrm{Re}>1$ — the
  classical result). Every $\sigma_0$-family member with $\sigma_0>\tfrac12$ has $M_g(\sigma_0)=0$ and therefore
  **violates (A1)**; (A1) is thus a purely *arithmetic* condition — its data are the Euler-product/divisor-sum
  values $\zeta(\tfrac12+\sigma)$ — that excludes the $\sigma_0$-family on the right half-strip. It is provable
  now (Möbius triangle inequality + closure; verified in `brief_1336_poc.py`, B2). The honest limit: (A1) stops
  at $\sigma=\tfrac12$; for $0<\sigma<\tfrac12$ the Euler product and the Möbius inversion cease to converge, and
  any positive off-line bound there is exactly RH (the $\sigma\to0^+$ boundary value is a Tauberian limit of RH
  strength, Theorem 15.4(g)). The only classical extension shifts the threshold to
  $\mathrm{Re}\,s>\tfrac12-c/\log|t|$ via the known zero-free region of $\zeta$, excluding $\sigma_0$ on a strip
  but still not reaching $\sigma\to0$.

  *Closed form of the test family.* For the $\sigma_0$-family
  $g_{\sigma_0}(u)=(u^2-\tfrac12-\sigma_0^2/4)e^{-u^2}$ the Mellin transform is elementary and entire,

  $$M_g(s):=\int_{\mathbb R}e^{-su}g_{\sigma_0}(u)\,du=\frac{\sqrt\pi}{4}\bigl(s^2-\sigma_0^2\bigr)e^{s^2/4},$$

  with zeros exactly at $s=\pm\sigma_0$ (verified to $\sim10^{-12}$ against Gauss–Legendre); $M_g$ is even
  (trivial functional equation $s\leftrightarrow-s$, no gamma factor) and of order $2$. The contrast with the
  true $M$ — poles at every $s\in\mathbb Z$, $M(s)/M(-s)\ne1$, $g_0\ne0$ — is the arithmetic-vs-integration
  distinction used in (b).
- (b) **Arithmetic out of the $\sigma_0$-family.** Characterize exactly which property of the
  $\sigma_0$-family fails for $G$: is it the Dirichlet-series origin of the coefficients, the
  functional equation of $M$ on continuation, or a coefficient-growth law? The obstacle thesis
  says the answer must be *arithmetic*, not integration-theoretic.
- (c) **Counting function $N(T)$, argument $S(\tau)$ and the zero-finder from $G$.**
  With $Z_G=Z$ now zeta-free (Theorem 15.2), derive $N(T)$ and $S(\tau)$ from the G-body alone,
  and push the G-only evaluation of $\zeta(\tfrac12+\mathrm it)$ past the $|t|\lesssim10$
  conditioning wall (digit law $0.682t$, Theorem 15.6§7) toward an independent zero-finder
  (tasks `t-nt`, `t-zf`).
- (d) **X-wing / W4 resurrection and the eighth moment.** The Borel branch points $\pm2\pi\mathrm i$
  of W4 (Theorem 15.5) and the exact CUE constants of $I_6$ (Theorem 15.6§5) open two concrete
  next steps: identify the real Stokes shadow of the deficit, and compute $I_8\sim a_4g_4T\log^{16}T$
  with the torus identity to the $10^{-250}$-class (tasks `t-xw`, `t-i8`).
- (e) **Ye cancellation: fourteen analytic problems.** The half-zeta ladder's partial-fraction
  realisation ([Box 10.1](10_Ye_Cancelation.md#101-the-main-identity), formerly Box 7I.1) is verified but not
  proved; the consolidated list OP-1…OP-14 in [§10.12](10_Ye_Cancelation.md#1012-open-problems)
  (OP-13/14 concern the closed form of the Bose integral and the Möbius test of the notebook route)
  supersedes and replaces the scattered items formerly carried here and in §8.18 / §7H. The three
  that gate the critical-line formula are OP-1 (Gevrey-1 interchange), OP-5 (the $\sigma\to0^+$ boundary
  value) and OP-6 (its first numerical confirmation); OP-9 is the continuous-index (off-lattice) gap
  between the discrete ladder and a formula in $t$, answered in
  [§10.11](10_Ye_Cancelation.md#1011-what-survives-when-ntonu) — the cancellation is proved off the lattice, the removal of the index
  is proved impossible because the index carries the $\zeta$-value (Thm 7J.10), and the residual step
  is OP-12 there.

---

### Problem 14.37 (Resurgence of the Binet moments vs. the Nemes coefficients) — closed 2026-10-28

[Prop. 11.5](11_Ye_Injection_AbelPlana.md#117-binet-moments-y_e-is-the-s1-coefficient-of-the-zeta-abelplana-integral)
identifies the Taylor coefficients of $\zeta$ at $s=0$ with the imaginary moments of
$L(t)=\log(1+it)$ against the Bose kernel,

$$B_k=2\int_0^\infty\frac{\operatorname{Im}\bigl[L(t)^k\bigr]}{e^{2\pi t}-1}\,dt,
\qquad \zeta^{(k)}(0)=(-1)^{k+1}B_k-k! ,$$

with $B_1=\log\Gamma^*(1)=1-\tfrac12\log(2\pi)$ (Binet).

**The question was.** Is the resurgence (trans-series, Borel singularities, Stokes constants) of
$\{\zeta^{(k)}(0)\}_{k}$ — equivalently of $\{B_k\}$ — the *same* trans-series as the Nemes
resurgence of the Stirling coefficients $\{C[n]\}$, which obey
$|C[2k]\Gamma(\tfrac12+k)2^k|/\sqrt\pi=O\bigl((k-1)!/(2\pi)^k\bigr)$
(Remark [1.5a](01_Introduction.md#12-the-coefficient-sequence-cn))? A positive answer would give a
resurgence-theoretic route from $C[n]$ to the Stieltjes constants $\gamma_n$.

**Answer: no, and the obstruction is structural** ([§11.11](11_Ye_Injection_AbelPlana.md#1111-large-order-binet-moments-no-factorial-growth-no-nemes-resurgence)).
$\Phi(s)=\zeta(s)-\frac1{s-1}-\frac12$ is *entire*, so $B_k/k!$ are the Taylor coefficients of an
entire function and $B_k=o(k!)$ superexponentially (Thm 11.10, Cauchy estimates). The earlier
reading "$B_k=O(k!)$ with $2\pi$ spacing" was wrong: the $2\pi$ is the pole spacing of
$\mathfrak B(t)=1/(e^{2\pi t}-1)$ on the imaginary $t$-axis, not a Borel radius of $\zeta$, and the
degeneracy $L(i)=\log0$ sits at distance $1$, not $2\pi$. Numerically (T12)
$|B_k|(2\pi)^k/(k-1)!$ falls from $0.509$ at $k=1$ to $6.5\cdot10^{-21}$ at $k=50$, while
$|B_{50}|/50!=1.6\cdot10^{-62}$, i.e. $\zeta^{(50)}(0)/50!=-1+O(10^{-62})$. The saddle envelope
$\max_t\{k\log|L(t)|-2\pi t\}$ turns positive only at $k_c=35.49$ ($t_*=2.8289$), and even then it
grows like $|L(t_*)|^k\ll k!$ ($|B_{100}|\sim10^{19}$ against $100!\approx9.3\cdot10^{157}$).

So the dictionary (11.11) is a **Borel duality** — resurgent (Gevrey-1) series on the $Y_e$ side,
entire Taylor series on the $\zeta$ side — and there is no Stokes phenomenon to transfer. This also
settles sub-task (b) (the large-order asymptotics of $B_k$): the saddle is at
$k=2\pi/\frac{d}{dt}\log|L(t)|$, i.e. $t_*\approx k/(2\pi\log t_*)$ for large $k$. Sub-tasks (a) and
(c) remain open: the closed form of $B_k$ for $k\ge2$
([OP-11.1](11_Ye_Injection_AbelPlana.md#1113-open-problems)), and whether any Ye-type weight
restores modularity ([OP-11.3](11_Ye_Injection_AbelPlana.md#1113-open-problems) and
[Prop. 11.6](11_Ye_Injection_AbelPlana.md#118-the-theta-side-modularity-dies-logarithmically)).

### Problem 14.38 (No non-real zeros of $\mathcal F$: the strip $(\mathrm{E3})$)

**Falsified 2026-10-29 — the claim "no non-real zeros" is false.** Thirty-eight conjugate pairs of
non-real zeros of $\mathcal F$ are certified at $\arg z/\pi=0.456$–$0.499$ (see [§8.4](08_Product_Formula_F.md#84-large-z-asymptotics-zeros-and-the-envelope));
the "all zeros real and positive" census quoted below is therefore only the *real-axis* part. The problem is
re-scoped as [Conjecture 8.4a′](08_Product_Formula_F.md): prove a zero-free sub-sector $\lvert\arg z\rvert<\theta_0$,
and give the asymptotics of the off-axis family (family C of $H$, [Problem 14.39](14_Open_Problems.md#problem-1439-the-three-zero-families-of-the-ladder-object-h-asymptotics-and-the-constant-q_2)).
The strip programme below survives only as a bound on the *real* zeros.

This was [OP-7.2](07_Hankel_Contour.md#79-zeros-of-mathcal-f-the-state-of-op-72), the analytic form of
[Conjecture 8.4a](08_Product_Formula_F.md#84-large-z-asymptotics-zeros-and-the-envelope); the state of the art
is the table in §7.9 of [the Hankel-contour chapter](07_Hankel_Contour.md).

**Established.** $\mathcal F$ is analytic on $\mathbb C\setminus(-\infty,0]$, real on $\mathbb R_{>0}$,
with $\mathcal F(\bar z)=\overline{\mathcal F(z)}$; all its zeros found numerically are real and positive
(the first ten: $1.5987$, $4.8381$, $9.5582$, $15.8253$, $23.6743$, $33.0999$, $44.0959$, $56.6621$,
$70.7992$, $86.5071$). There are no non-real zeros with $\lvert z\rvert\le60$, $\operatorname{Re}z\ge-20$,
nor in the strip $-2<\operatorname{Re}z<-0.05$, $10\le\lvert\operatorname{Im}z\rvert\le60$ (argument
principle on ten rectangles, winding $=$ number of real zeros; [Res. 7.23](07_Hankel_Contour.md#794-numerical-result-723-argument-principle)),
and none for $\operatorname{Re}z\le-0.7017$ ([Cor. 7.26](07_Hankel_Contour.md#796-the-zeta-ladder-the-moments-of-a_n-and-the-sharp-left-threshold)).

**What remains.** On $\operatorname{Re}z=-R$ the function splits exactly into
$\mathcal F=\mathcal F_H-\mathcal F_K$ with $\mathcal F_K=c\sqrt{\pi/z}(1-\frac1{24z}+O(z^{-2}))$ and
$\mathcal F_H(-R+iT)=\pi^2\sum_na_ne^{R/n}e^{-iT/n}$ a Bohr almost-periodic sum with no dominant term.
A zero would require $\lvert\mathcal F_H\rvert=\lvert\mathcal F_K\rvert=c\sqrt{\pi/T}$, so the single
sufficient condition is the modulus inequality

$$\lvert\mathcal F_H(-R+iT)\rvert>c\sqrt{\frac{\pi}{T}}\qquad(0<R\le0.70,\ T\ge60),$$

satisfied numerically with margin $1.29$-$7.61$ on the range $0<R\le0.70$ (and $1.29$-$40$ if $R\le1.9$
is allowed); at $T\approx231.2$ the bound $c\sqrt{\pi/T}=0.4590$ is a factor $9$-$17$
below the rms $\bigl(\pi^4\sum a_n^2e^{2R/n}\bigr)^{1/2}=4.01$-$7.66$ of
[Prop. 7.28](07_Hankel_Contour.md#797-the-strip--2operatornamerez0-is-not-an-asymptotic-problem). Two
refinements of the numerical status: (i) a *certificate* replaces the grid by the continuum - the Lipschitz
bound $\lvert\partial_T\mathcal F_H\rvert\le\pi^2S_1(R)$ (with $S_1(0)=\frac12$ exact), mesh $0.02$ on
$60\le T\le2000$ and $0.05$ on $2000\le T\le8000$ give margin $\ge1.15$ on the whole range, with the
global minimum at $R=0$, $T=758.64$ ($\lvert\mathcal F_H\rvert=0.34197\ge0.29262>0.25338$), and
$2.305,\,5.077$ at $R=0.25,\,0.7$; (ii) beyond $T=758$ the margins are $\ge2.3$ and do not decay with
$T$ (the drifting minimum of $\lvert\mathcal F_H\rvert$ falls only $1.84\times$ over $29\times$ in $T$,
$0.5926\to0.3218$, where $T^{-1/2}$ would give $5.4\times$), so the tight point moves only once,
$T=231.12$ (certified margin $1.18$, sampled $1.29$) $\to$ $T=758.64$ (margin $1.15$), and what has to be proved is a *rate*,
$\min_{T\le T_{\max}}\lvert\mathcal F_H\rvert\gtrsim T_{\max}^{-1/2}$ - not an infimum, since
$\inf_T\lvert\mathcal F_H\rvert>0$ is neither proved nor needed. (Two cautions from the scan: a grid of step
$0.5$ understates the dips - $0.4795$ at $T=758.5$ against $0.34197$ at $758.64$ - and $h=0.1$ is too coarse
to certify the last window, ratio $0.886$, while $h=0.05$ gives $2.343$.) Three routes
are spent and recorded as such: the triangle
inequality (it dies at $R_*=0.6948$ for *every* phases-free estimate), summation by parts (the mass-carrying
block $n\lesssim\sqrt T$ has weight variation $\approx0.15$ but an exponential sum of size $T^{1/4}$, so the
estimate is unbounded), and positivity of $\operatorname{Im}\widetilde{\mathcal F}$ in
$\mathbb H$ (false: $-5.50$ at $-1+i$). Sub-tasks: (a) the modulus inequality above, in the form of the rate
$\min_{T\le T_{\max}}\lvert\mathcal F_H(-R+iT)\rvert\gtrsim T_{\max}^{-1/2}$ — on the tight band
$60\le T\le1000$ the margins are only $1.15$-$1.25$, while the whole range $60\le T\le8000$ is certified, so what is missing is a
Kronecker-type effective almost-periodicity estimate; the rationality of the moments
$S_k=\sum_na_nn^{-k}$ ([Prop. 7.25](07_Hankel_Contour.md#796-the-zeta-ladder-the-moments-of-a_n-and-the-sharp-left-threshold))
is the only structural handle known; (b) the uniform two-term saddle estimate $(H_\sigma)$ / (E1), shared
with [Theorem 8.4.1](08_Product_Formula_F.md#84-large-z-asymptotics-zeros-and-the-envelope) and
[Theorem 8.9.3](08_Product_Formula_F.md#893-the-left-half-plane-needs-no-asymptotics); (c) the Rouché
comparison in the wedge $\lvert\arg z\rvert<\delta$ (E2).

### Problem 14.39 (The three zero families of the ladder object $H$: asymptotics and the constant $q_2$)

**Established** ([Theorem 7.34 and Num. Res. 7.35](07_Hankel_Contour.md#798-hadamard-sum-rules-of-the-ladder-object-three-zero-families)).
For $H(w)=wS(w^2)-\sqrt\pi$ with $S(z)=\sum_nn^{-3/2}e^{-z/n}$ (entire in $w$, order 2, real coefficients),
the Hadamard/Newton sum rules $\sigma_m:=\sum_kw_k^{-m}=-m\,[v^m]\log(H(v)/H(0))$ hold for $m\ge3$, with
explicit right sides in half-integer zeta values, e.g.
$\sigma_3=\zeta(3/2)^3/\pi^{3/2}-3\zeta(5/2)/\sqrt\pi=0.9311500682\ldots$ and
$\sigma_4=\zeta(3/2)^4/\pi^2-4\zeta(3/2)\zeta(5/2)/\pi=0.2568918825\ldots$; the Hadamard constants are
$q_1=\ell_1=-\zeta(3/2)/\sqrt\pi$ and $q_2=\ell_2=-\zeta(3/2)^2/(2\pi)$, and the genus is 2 (forced: the real
zeros $w_n=\sqrt{z_n}$ have linear density, so $\sum\lvert w_k\rvert^{-1}$ diverges). Numerically the zeros of
$H$ in $\lvert w\rvert<7.2$ are 22 and fall into three families — real ($=\sqrt{z_k}$, Thm 7.18);
$\operatorname{Re}w<0$ with $\arg w\to\pm\frac34\pi$; $\operatorname{Re}w>0$ with $\arg w\to\pm\frac14\pi$ — the
list is complete in $\lvert w\rvert<6.2$ (argument principle, plus the contour identity (7.28) verified to
$10^{-21}$), and the real zeros alone carry $0.6334617$ of $\sigma_3$: the missing $0.2977$ is carried by the
off-axis families ($+0.30202532$ from the $\pm\frac34\pi$ family, $-0.01947749$ from the $\pm\frac14\pi$ one,
$+0.02972674$ from the remaining tail). The $\pm\frac14\pi$ family is a set of **non-real zeros of
$\widetilde{\mathcal F}$**, at $z=w^2=2.80009+19.61760i$ and $1.61784+31.98159i$ (near field; Prop. 7.21's
threshold at that argument is $R\approx89$), so the "zeros are the $m=1$ wave on $\mathbb R_{>0}$" picture of
Thm 7.18 and §7.9.2 is asymptotic only. The $\pm\frac34\pi$ family solves $wS(w^2)=-\sqrt\pi$ and is invisible
from $\widetilde{\mathcal F}$ altogether.

**Open.** (a) Asymptotics of the two off-axis families: are their arguments exactly $\pm\frac34\pi$ and
$\pm\frac14\pi$ in the limit, and what are their radial densities (numerically one pair per $\approx0.6$ and per
$\approx1.2$ in $\lvert w\rvert$)? The natural tool is a saddle/stationary-phase analysis of
$\Sigma(u)=\sum_me^{-2\sqrt{\pi m}u}\cos(2\sqrt{\pi m}u)$ at $\operatorname{Im}u\to\operatorname{Re}u$, where
one of the two exponentials stops decaying. (b) The counting function $n(R)=\#\{w_k:\lvert w_k\rvert<R\}$: is
$n(R)=cR+O(1)$, and is $c$ closed-form? (c) A proof of the genus-2 factorization of $H$ that does not go
through the zero asymptotics — e.g. a Jensen formula for $H$ on a large circle — would make (7.27) a theorem
with fully explicit constants and would pin $q_2$ independently. (d) Consequence for
[OP-7.2](07_Hankel_Contour.md#79-zeros-of-mathcal-f-the-state-of-op-72): family C gives non-real zeros of
$\widetilde{\mathcal F}$ in the near field, but $\lvert z\rvert\le60$ is already excluded for $\mathcal F$ by
[Res. 7.23](07_Hankel_Contour.md#794-numerical-result-723-argument-principle), and family B is invisible from
$\widetilde{\mathcal F}$; so no statement about the zeros of $\mathcal F$ (Conjecture 8.4a) follows. What the two
families do show is that "the zeros are the $m=1$ Poisson wave" holds only asymptotically, and that the ladder
identity cannot be turned into new relations among zeta values — it is the Taylor series of
$\widetilde{\mathcal F}$ read backwards (see §7.9.8 and [Appendix A2](A2_HalfZeta_Cancelation.md)).

***Update 2026-10-30 (supersedes the last clause of (d)).*** The sentence "no statement about the zeros of
$\mathcal F$ follows" is now **withdrawn**, and with it the reason given for it. It rested on family C being
visible only in the near field and on $\lvert z\rvert\le60$ being excluded for $\mathcal F$ by Res. 7.23; the census
of [Chapter 8](08_Product_Formula_F.md#84-large-z-asymptotics-zeros-and-the-envelope) now reaches
$\operatorname{Im}z=208$ (23 pairs), and the comparison
`Thrash/report_zero_family.md` settles the matter the other way: **23 of 23** zeros of $\mathcal F$ match distinct
zeros of $\widetilde{\mathcal F}$, at distances $0.0793$–$0.0822$ (mean $0.0803$, i.e. $0.0066$–$0.0130$ of the
local ladder spacing), with no leftover model zero in the band. So family C **is** the non-real zero family of
$\mathcal F$, displaced by $-1/12$ plus a constant Stirling offset of mean $3.04\cdot10^{-3}$ (*status:
**numerical***; the $-1/12$ itself is Theorem 7.18). By contrast $\mathcal F_H$ has 32 zeros in the same band at
density $0.160=1.005/(2\pi)$, and the map $\mathcal F\to\mathcal F_H$ is neither injective nor surjective, its best
match $5.3\times$ worse than the worst ladder match.

***Update 2026-10-31 (the census now runs to $\operatorname{Im}z=320$: $38/38$).*** The comparison above was made on
the then-extant census. It has since been extended to $\operatorname{Im}z=320$ ([Chapter 8](08_Product_Formula_F.md#84-large-z-asymptotics-zeros-and-the-envelope),
table rows 24–38), and the verdict survives the extension with one local anomaly. Above $208$ the ladder has **15**
zeros, certified by a winding count of its own rather than found by scanning, at density $15/112=0.13393$ against
$\mathcal F$'s $0.1339$; the map is a **bijection $38/38$**, with no duplicate and no unclaimed model zero. The
distances are $0.07144$–$0.09109$ (mean $0.08047$) over all thirty-eight, and $0.07934$–$0.08267$ (mean $0.08042$)
without the close pair, so the shift is $\zeta_k-\widetilde\zeta_k=-0.080446-1.9\cdot10^{-6}i$ and
$\zeta_k=\widetilde\zeta_k-\tfrac1{12}+\varepsilon_k$ with mean $\operatorname{Re}\varepsilon_k=+2.887\cdot10^{-3}$,
mean $\lvert\varepsilon_k\rvert=3.439\cdot10^{-3}$ and $\max\lvert\varepsilon_k\rvert=1.445\cdot10^{-2}$. No drift
with height is measurable over $208\to320$ (slope $0.08$–$0.45\sigma$), while a total decline of $\approx1.2\cdot10^{-3}$
over $8\to320$ (about $2\sigma$) is not excluded. The anomaly is the close pair at $\operatorname{Im}z=257.63/257.98$:
its two members are shifted by $0.09109$ and $0.07144$, on opposite sides of the band mean, i.e. what fails is the
*splitting* of the pair by $\approx1\%$, not the pair's location — and the ladder has the same pair, with a gap of
$0.3399$ against $\mathcal F$'s $0.3551$. *Status: **numerical**; the lead session re-derived three of the fifteen new
pairs independently (rows 24, 30, 38).* Nothing here closes (a) or (b): the counting function $n(R)$ is still not
available, which is why the Hadamard constant remains measured ($2.9\cdot10^{-3}$) rather than computed.

What this changes for the items above: (d) no longer asks whether family C is *relevant* to $\mathcal F$ - it is -
but (a) and (b) are now also the obstructions to a counting function for the non-real zeros of $\mathcal F$ itself,
and hence to normalising the Hadamard exponent of [Prop. 8.6.11](08_Product_Formula_F.md#8610-product-over-the-zeros-of-mathcal-f-theorem-since-2026-11-01).
So the chain is: asymptotics of family C $\Rightarrow$ $n(R)$ for the off-axis zeros of $\mathcal F$ $\Rightarrow$
the two constants $a,b$ of the Hadamard form. The third Stirling coefficient and the reason the off-axis offset
does not decay with height (while the on-axis one does) remain outside this problem statement entirely.

***Update 2026-11-01 (the product no longer waits for $n(R)$).*** The first arrow of that chain was needed only
for *convergence* of the product, and convergence is now a theorem independent of any census:
[Proposition 8.6.13](08_Product_Formula_F.md#8610-product-over-the-zeros-of-mathcal-f-theorem-since-2026-11-01)
proves $N(R)=O(R^{3/2})$ from $\lvert\mathcal F\rvert\le e^{C(1+\lvert z\rvert)}$ plus Jensen on the disc, which is
enough for the genus-$1$ factorisation. What still needs the counting function is the *exponent* $h$ — its constant
$=(\sigma_1+\rho\pi)$ and the density $\rho$ are sums over the whole zero set — so (a) and (b) above remain open
exactly as stated, but they no longer hold anything conditional in Chapter 8's §8.19. *Status of the proposition:
**theorem**; the density $0.1218$ is **numerical**.*

***Update 2026-11-06 (family B is quadratic, not linear — closes part (a)'s density and refutes (b)'s premise).***
The off-axis families have now been counted with argument-principle certificates
(scripts `numerics/ch13_39_offaxis.py`, `ch13_39_familyB.py`).
Two corrections to the statement above.

**(a) Resolved for the densities.** *(⚠️ Superseded in part — see the E5 erratum and the 2026-11-07 update below:
family C's $0.1218$ is a near-field average, corrected to $\rho_C\approx0.142$ and found to be *non-convergent*
($\sim[0.126,0.142]$); family B's $0.157$ undershot the exact $c_B=\tfrac1{2\pi}=0.15915494\ldots$, later established
as a theorem. The values $0.1218$ and $0.157$ below are retained only as the historical first estimates.)*
Family **C** is quadratic with radial law $N_C(R)=0.1218\,R^2+O(R)$ per
quadrant (the $38/312$-density of non-real zeros of $\widetilde{\mathcal F}$, now the constant $0.1218$ of the
2026-11-01 update). Family **B** ($\operatorname{Re}w<0$, $\arg w\to\pm\tfrac34\pi$) is **also quadratic**,
$N_B(R)\approx0.157\,R^2$ per branch ($9,35,63$ zeros for $R=8,15,20$), and the limiting argument
$\arg w=\tfrac34\pi$ is confirmed via the almost-periodic level set $\Sigma(\rho e^{-i\pi/4})\to\tfrac12E(\rho)$,
$E(\rho)=-2$. So a *constant* linear density $\rho_B$ (as the earlier notes and part (b) assumed) **does not
exist**; both off-axis families are dense (spacing $\propto1/R$), and only family A is linear.

**(b) Corrected counting function.** Concretely,

$$
n(R)=\#\{w_k:\lvert w_k\rvert<R\}
=0.2436\,R^2+0.314\,R^2+\tfrac{2}{\sqrt\pi}\,R+O(1)
=0.558\,R^2+1.128\,R+O(1),
$$

where $0.2436=2\times0.1218$ (C, both signs), $0.314=2\times0.157$ (B, both signs), and
$\tfrac{2}{\sqrt\pi}=1.128379\ldots$ (A, exact, Thm 7.18). The premise "$n(R)=cR+O(1)$, one pair per
$\approx0.6$ / $\approx1.2$" is a **near-field artefact**: the leading term is the quadratic $0.558R^2$ from B and
C together, with the linear A-term subdominant. The genus-2 factorization (Thm 7.34) is consistent
($\sum|w_k|^{-1}$ already diverges on the linear family A). Fully consistent with the off-axis zeroth-order
mechanism of §7.9.8: the phase of $\Sigma$ sweeps $\sim\!\sqrt m\,\delta\rho$, so $\delta\rho\sim1/\rho$ and the
zeros crowd as $\rho\to\infty$.

**12-digit tables.** Family C: 38 pairs to $|w|<17.9$ (Newton from the Ch. 8 census, $\sqrt{}$ of the $\zeta_k$);
family B: complete 64 zeros to $|w|<20$ (winding-certified: $9,26,28,63$ on the bands
$[3,8],[8,15],[15,20],[3,20]$, every $|H(w)|<10^{-28}$ at dps 30; five off-ray members invisible to the on-ray
scan). Both tables are in `numerics/ch13_39_offaxis.py`. *Status: densities **numerical**
($0.1218$, $0.157$); the $2/\sqrt\pi$ linear term and the genus-2 verdict **exact**; the leading quadratic
coefficient $0.558$ has no closed form known.*

***Update 2026-11-06 (density from second moments — negative, informative).*** The densities $0.157$ (B) and
$0.1218$ (C) **cannot** be closed from the second moment of the underlying Weyl sum. For
$E_M(\rho)=\sum_{m\le M}e^{i\lambda\sqrt m}$, $\lambda=2\sqrt{2\pi}\rho$, the windowed second moment is exactly
$M$, the Rice/Kac level-crossing rate is $\tfrac1{2\pi}\cdot2\sqrt{\pi(M+1)}\sim\sqrt M$ (*diverging* — the on-ray
sum has no intrinsic cutoff; the off-diagonal frequencies $\sqrt m-\sqrt n$ collide at perfect squares, carrying
the fourth moment), and the star-shaped cutoff $e^{-\lambda\eta\sqrt m}$ leaves a $\ln(1/\varepsilon)$ sensitivity
fixed only by the 2-D off-ray geometry (exact distribution $\prod_m J_0(\cdot)$, non-Gaussian). Family C reduces to
the conjugate sum (level $0$ vs $-2$), so the conclusion transfers to $0.1218$ verbatim. PSLQ over
$\{1,\pi,\sqrt\pi,\sqrt2,\dotsc\}$ finds no low-height relation, but the constants are measured only to ~3 figures
($\pi/20=0.15708$ and $1/(2\pi)=0.15915$ both sit inside the error bar of $0.157$). *Verdict: $0.157$ and $0.1218$
are genuinely 2-D zero densities set by non-Gaussian statistics — **numerical/transcendental**; the only exact
constant remains family A's $2/\sqrt\pi$. Source:
`numerics/ch09_D5_density_moments.py`.*

***Erratum 2026-11-06 (E5): the family-C density above is a near-field average.*** The $0.1218$ ($=38/312$)
quoted for family C is the density over $\operatorname{Im}z\in[8,320]$, i.e. a *low-region* average; the
winding-certified *asymptotic* density is $\rho_C\approx0.142$ per unit $\operatorname{Im}z$ per quadrant
(`numerics/ch09_E5_rho_sharpen.py`): the local density climbs from
$\approx0.127$ just above $\operatorname{Im}z\approx20$ to a plateau near $0.141$. Hence
$0.2436=2\times0.1218$ becomes $\approx0.284=2\times0.142$, and the total quadratic coefficient $0.558$ becomes
$\approx0.598$ ($0.284+0.314$; family B is unchanged at $0.157$, which has **not** been re-examined for the same
bias). The genus-2 verdict and the conclusion "a constant linear density $\rho_B$ does not exist" are unaffected.
The $6$-figure value of $\rho_C$ is structurally unattainable (the counting function carries an O(1) almost-periodic
oscillation, §5 of the note). The tier verdict of Problem 14.41 is unchanged in *status*, but $\rho$ is now the
corrected $\approx0.142$ rather than the biased $0.1218$.*

***Update 2026-11-07 (family B's density constant is closed: $c_B=\tfrac1{2\pi}$; and an exact angular law, shared by B and C).***
The *fine* (radial + angular) asymptotics of the two off-axis families has now been extracted from the
64-zero (B) and 38-pair (C) tables (`numerics/ch13_39_fine_law.py`, dps 32; report
`numerics/ch13_39_fine_law.py`). Three results.

**(i) $c_B$ has a closed form: $\rho_k^{\,2}=2\pi k+O(1)$.** Ordering the family-B zeros (one branch) by
$\lvert w\rvert=\rho$, the fine radial law is
$$
\rho_k^{\,2}=2\pi k+O(1),\qquad\text{i.e.}\qquad N_B(R)=\tfrac1{2\pi}R^2+O(R)\ \text{per branch},
$$
so $c_B=\tfrac1{2\pi}=0.15915494309\ldots$, **not** the earlier $0.157$. The residual $\rho_k^2-2\pi k$ oscillates
in $[-4.70,-0.43]$ with **no drift** over all 64 zeros (explicit values
$-2.13,-2.51,-2.11,-2.71,-1.86,-2.96,\ \ldots,\ -0.99,-4.62,-1.63,-2.07,-2.34,-3.49$) — the signature of a true
law, not a fit. This resolves the 2026-11-06 remark "family B … has **not** been re-examined for the same bias":
it was, and $0.157$ undershot $1/(2\pi)$, exactly as the band counts $0.1406,0.1556,0.1575$ at $R=8,15,20$
already indicated.

**(ii) An exact — not asymptotic — angular law, common to B and C.** With $z_k=w_k^2$ and
$\theta_{\lim}=\tfrac\pi4$ (C) resp. $\tfrac34\pi$ (B),
$$
\theta_k-\theta_{\lim}=-\tfrac12\arctan\frac{\operatorname{Re}z_k}{\operatorname{Im}z_k},
$$
verified to $10^{-33}$. The two families differ *only* in the scale of $\operatorname{Re}z$: **C** has
$\operatorname{Re}z\in[0.484,8.180]$ bounded, so its angular defect is $O(\rho^{-2})$; **B** has
$\operatorname{Re}z=O(\rho)$ oscillating, so its defect is $O(\rho^{-1})$. This gives a clean reason the off-axis
offset of C does *not* decay with height the way the on-axis one does (the 2026-10-31 update).

**(iii) The C density has no closed form and does not converge.** The local density runs $0.126\to0.137$ across
38-pair windows with no limit, and stationary phase makes the obstruction explicit: $S(it)$ oscillates at $O(1)$,
so $\widetilde{\mathcal F}\approx cS$ and the C zeros are *almost-zeros* of the exponential sum
$S(\sigma+it)=\sum_n n^{-3/2}e^{-\sigma/n}e^{-it/n}$ in a strip — an almost-periodic level set, non-elementary.
The "0.1218" of the earlier updates is an underestimate from the empty interval $[8,19.6]$; the correct
(non-convergent, oscillating) range is ${\sim}[0.126,0.142]$, consistent with the E5 erratum's climb
$0.127\to0.141$ and its verdict that "the 6-figure value is structurally unattainable".

*Status:* $c_B=\tfrac1{2\pi}$ and the angular law (ii) are **numerical (12 digit, dps 32)** — closed *in value*,
with the *density proof* (mean of the level set $E(\rho)=-2$) still open; the $O(1)$ residual of (i) is
almost-periodic, not constant — it *is* the oscillation of $E(\rho)=-2$ — so it admits no sharper law.
Family C's asymptotics remain **open** exactly as the E5 erratum left them. Sources:
`numerics/ch13_39_fine_law.py`.

***Update 2026-11-13 (four new lemmas; the honest residual gap) — `numerics/ch07_cB.py`,
`numerics/ch07_minmodulus_proof.py`.*** First, a **correction of object**: $c_B$ reduces to
$R(y)=1+\sum_{n\ge2}n^{-3/2}e^{-iy(1-1/n)}$ (coefficient $n^{-3/2}$), **not** to the §7.9.7e sum
$\mathcal F_H=\pi^2\sum_n a_ne^{R/n}e^{-iT/n}$ ($a_n=n^{n-1}e^{-n}/n!$); the two share the min-modulus difficulty but are
distinct. Conditional on $\inf_y|R(y)|>0$, the density reduces to the single mean-motion number $\mu(R)=M[\operatorname{Im}(R'/R)]=0$
(`NOTE_Hwind_proof` Thm 3.1). Four **rigorous** lemmas were added (all `[twierdzenie]`): **(A1)** higher a-priori bounds
$|R^{(k)}|\le L_k=\sum_{n\ge2}n^{-3/2}(1-\tfrac1n)^k$ with the new $L_2=1.056134701500710630262841$; **(A2)** the *parabolic*
zero-free certificate $|R(y)|\ge|R(y_j)+R'(y_j)\delta|-\tfrac12L_2\delta^2$ using the **exact** $R'(y_j)$, giving a zero-free radius
$5$–$10\times$ the existing Lemma B (at the deepest dip $y=758.637$: $0.114\to1.174$); **(A3)** the tail floor
$\operatorname{Re}\sum_{n\ge N}n^{-3/2}e^{iy/n}\ge\cos(1)\cdot2/\sqrt{N+1}$; **(A4)/(A5)** exact autocorrelation
$M[R\overline R]=\sum_n n^{-3}e^{-it(1-1/n)}$ with $\mathcal C(0)=\zeta(3)$, and positive cross-correlation
$M[\mathcal F_H(-R_1)\overline{\mathcal F_H(-R_2)}]=\pi^4\sum a_n^2e^{(R_1+R_2)/n}>0$ — the latter closes the "two-row independence"
route **negatively** (the rows are one flow). $\mu(R)=0$ was re-checked independently to $10^{-5}$ and extended to $Y=20000$.
**Minimal remaining hypothesis:** a single van-der-Corput/equidistribution estimate for $\{y/n\}$,
giving $[M]$ (as $\inf_y|R(y)|>0$) and $[\mu0]$.
So $c_B=\tfrac1{2\pi}$ stays **conditional**, but now on one exactly-stated exponential-sum bound.

***Update 2026-11-13 (the four routes to E3 tested; sharp numerical correction) —
`numerics/ch07_vanderCorput_cB.py`.*** E3 is **not proved**, and is shown *not reachable* by the four suggested routes:
(i) the **zeta-line route fails structurally** — $S(-iy)=\sum_nn^{-3/2}e^{iy/n}$ has phase $e^{iy/n}$ (a ladder in $1/n$), *not* the
Dirichlet phase $n^{-it}$, so no Woronin/$1/\zeta$ input transfers; (ii) van der Corput/Weyl gives only a **ceiling** on cancellation,
not the needed floor; (iii) the a-contrario contradiction is blocked by the head mass $\sim2\sqrt y\to\infty$; (iv) the **one new
rigorous result** is the **Fejér-smoothing lower bound** (Lemma, `[twierdzenie]`):
$(\varphi_\Lambda*|R|^2)(x)\ge\zeta(3)-B_\Lambda>0$ for $\Lambda<\Lambda^*\approx0.466$, where
$B_\Lambda=\sum_{m\ne n}(mn)^{-3/2}(1-|1/m-1/n|/\Lambda)_+$ — a *smoothed* statement (kernel width $\sim1/\Lambda$) that does **not**
promote to a pointwise floor. **Two corrections:** (a) *logical* — a decaying $\varepsilon_y=\Omega(T^{-1/2})$ gives only "no zeros", **not**
$\inf|R|>0$ **nor** $[\mu0]$ (the crude winding bound is $O(Y^{3/2})$, worse than linear); the min-modulus input is $\varepsilon_y\ge c>0$, and
$[\mu0]$ is a separate equidistribution statement. (b) *numerical* — the "global min $=0.14445$" was **window-local**: a wider sweep finds
$|R(42218.54)|=0.12263$ (dps-40), so the running min is not settled (drifts $0.144\to0.123$ over $y\in[0,5\cdot10^4]$); the dips deepen and
$\inf|R|>0$ remains genuinely open. Strongest unconditional facts: the small-$y$ sector ($\operatorname{Re}R\ge\zeta(\tfrac32)-L_1y>0$ on
$[0,2.0556)$), the Fejér lemma, and the floor $\varepsilon_*\lesssim0.1226$.

***Update 2026-11-13 (the wall is intrinsic: Hadamard / resolvent / Newton-sum routes) —
`numerics/ch07_cB_hadamard_route.py`.*** Three structurally different routes were tried, and all three land on the *same* wall —
so the obstruction is a fact about the object, not an artefact of the mean-motion route. **(i) Hadamard** (`[twierdzenie]` for
order/type/genus, `[negatywne]` for density): the generating function $G(w)=wS(w^2)+\sqrt\pi$ (whose zeros are family B) has
**order 2, type 1, genus 2**, with Phragmén–Lindelöf indicator exactly $h_G(\theta)=(-\cos 2\theta)_+$ and **corners** (jump of $h'_G$
from $0$ to $\pm2$) precisely on the rays $\theta=\pm\pi/4,\pm3\pi/4$ — where families B and C accumulate. The indicator **vanishes on
those rays**, so it carries no information about the *radial* (quadratic) density; Jensen gives only the loose $n(r)\lesssim5.44\,r^2$
against the true $\approx0.6\,r^2$. Order/type/genus are insensitive to $\arg$ of the boundary value. **(ii) resolvent (7.8b)**
(`[twierdzenie]`+`[negatywne]`): $G_e$ is increasing $0\to\infty$, so $\int_0^1dt/(s+G_e(t))$ is the Stieltjes transform of the pushforward
of Lebesgue measure — a **1-dimensional** AC measure of mass 1 on $(-\infty,0)$ with density $|dG_e^{-1}/d\lambda|$; but family B is a
**2-dimensional** zero field ($N_B=c_BR^2+O(R)$) — a categorical dimension mismatch. The resolvent sees the $F_K$ block (Stirling data),
not the $S$ ladder. **(iii) Newton sums** (`[twierdzenie]` bijection, `[otwarte]` readout): $\sigma_m=-m\ell_m$ are $\zeta$-valued (to
$10^{-40}$), and Hadamard gives the bijection $\{\sigma_m\}\oplus(q_1,q_2)\leftrightarrow\{w_k\}$, so *formally* $c_B$ is a function of
$\{\sigma_m\}$ — but every $\sigma_m$ sums **all three** families, and the moment→density map (Carleman/Stieltjes) is a 1-dimensional device with
no domain for a 2-D field. Reading $c_B$ from $\{\sigma_m\}$ = reading it from $H$ = tracking $\arg$ of $S(-iy)=e^{iy}R(y)$. **Wall transfer
(`[negatywne]`):** family B is the level set $uS(u^2)=-\sqrt\pi$, with $\rho_k^2=2\pi k+(5\pi/4-\arg R)$ (recovered: $\rho_k^2-2\pi k\approx7.05$
constant, $\arg R/y\to0$), so $c_B=1/(2\pi)\iff\mu(R)=M[\operatorname{Im}R'/R]=0$ — the *same* equidistribution. **Conclusion:** the wall
$(\inf|R|>0$ and $\mu(R)=0)$ is a genuine density-on-the-corner-ray problem for an entire function of order 2, reachable only through the
equidistribution of $\{y/n\}$.

***Update 2026-11-13 (amplitude/phase decoupling; the level-set routes die) —
`numerics/ch13_cB_minmodulus.py`, `ch13_cB_minmodulus_dips.py`.*** Decouple $R=1+e^{-iy}A$ into the **slow envelope**
$A(y)=\sum_{n\ge2}n^{-3/2}e^{iy/n}$ (with the rigorous $|A'|\le\sum_{n\ge2}n^{-5/2}\le0.341$) and the fast rotation $e^{-iy}$. Then
(`[twierdzenie]`) the pointwise floor $|R(y)|\ge|1-|A(y)||$ holds, and $R=0\iff$ **two coupled conditions** — $|A|=1$ **and**
$\arg A\equiv y+\pi$. The decisive numerics (dps-50): the level $|A|=1$ *is* attained ($y\approx292920$ with $|A|=1.00057$;
$y=72384$ with $1.00568$), but there the phase never aligns ($\min|R|\ge0.20$); the genuine deep minima sit at
$|A|\approx0.86$–$0.88$ (below 1) with *aligned* phase. This kills (`[negatywne]`) both the "level-set $|A|=1$" family of routes **and** the
"dominant $n=2$ term + controlled rest" route (the rest mass $1.2588$ exceeds the $n=2$ floor $0.6464$ by $195\%$). The dip remains
**plateau** (not descending): deepest $0.12263$ @ $42218.54$, stable to $y=3\cdot10^5$, other dips clustered in $0.13$–$0.22$. So
$c_B=\tfrac1{2\pi}$ stays **conditional** — unchanged on $\inf|R|>0$ and $\mu(R)=0$.

***Update 2026-11-13 (attack the phase, not the amplitude: three theorems + a deeper dip) —
`numerics/ch13_cB_vdc.py`.*** The phase attack reduces the min-modulus to an **exact identity** rather than an
inequality. Writing the phase mismatch $\delta(y)=y+\pi-\arg A(y)$ (mod $2\pi$):

- **(V.1)** `[twierdzenie]` (verified $10^{-15}\ldots10^{-11}$): $|R(y)|^2=(1-|A|)^2+2|A|(1-\cos\delta)$ — the *amplitude* term
  $(1-|A|)^2$ vanishes iff $|A|=1$, the *phase* term $2|A|(1-\cos\delta)$ iff $\delta\equiv0$; so $|R|=|A+e^{iy}|=\operatorname{dist}(A(y),-e^{iy})$,
  i.e. the min-modulus is the **distance from the slow AP curve $A(y)$ to the fast unit point $-e^{iy}$**.
- **(V.2)** `[twierdzenie]` (verified $10^{-13}$): $A=e^{iy/2}w$ with $w=2^{-3/2}+\sum_{n\ge3}n^{-3/2}e^{-iy(1/2-1/n)}$ carrying **only negative
  frequencies** $[-\tfrac12,-\tfrac16]$, so $\delta=\tfrac y2+\pi-\arg w$ is a sawtooth of mean slope $\tfrac12$. (Corrects the cross-object
  frequency error — the spectrum $\{\tfrac12\ln n\}$ belongs to $\widetilde C_\Phi$, not to $R$.)
- **(V.3)** `[twierdzenie]`: $|w'|\le\tfrac12(\zeta(\tfrac32)-1-2^{-3/2})-(\zeta(\tfrac52)-1-2^{-5/2})=0.4647004\ldots$, so
  $\delta'=\tfrac12-(\arg w)'\ge\tfrac12-\tfrac{0.4647}{|A|}>0$ whenever $|A|>0.9294$ — on the unit level $|A|=1$ (and all $|A|>1$ crossings) the
  phase mismatch is **strictly increasing**, so the alignment set $\{\delta\equiv0\}$ is a **discrete lattice** there (one crossing per
  quasi-period $\approx4\pi$), not an accumulation.
- **Deeper dip `[numeryka]` (dps-60):** the alignment-lattice scan over $[0,5\cdot10^4]$ ($4408$ alignments) shows $|A|$ **spans both sides of 1**
  ($[0.001,1.256]$ — the "$\sup|A|<1$" hope is false), and golden-refining $|R|$ directly gives
  $\min|R|=0.11177\ldots$ at $y\approx31671.63$ ($|A|=0.889865$), independently confirmed $|R(31671.62966)|=0.1117739453$. **This corrects the
  prior "plateau" reading**: the running min is $0.1118$, deeper than $0.1226$ @ $42218.54$, i.e. the dips descend **non-monotonically**
  ($0.144\to0.1226\to0.1118$) — the min-modulus is genuinely open, not plateaued.

**Net:** the phase attack yields a *clean* object (exact identity + sawtooth geometry + rigorous discreteness) but does **not** prove
$\inf|R|>0$. The two conditions $|A|=1$ and $\arg A\equiv y+\pi$ stay empirically **disjoint** in $[0,5\cdot10^4]$ (at $|A|$-crossings the phase
is far: $y=292920$ has $|A|=1.00057$, $\delta=1.674$, $|R|=1.486$; at alignments the amplitude is below 1: $|A|=0.8899$). $c_B=\tfrac1{2\pi}$
stays **conditional, unchanged**; the minimal gap is now in its cleanest form — prove the two one-parameter sets $\{y:|A|=1\}$ and
$\{y:\arg A\equiv y+\pi\}$ are separated by a uniform amount (a two-condition Kronecker/equidistribution estimate for $\{y/n\}$, the same wall
re-encoded by (V.1) as a *distance* problem).

***Update 2026-11-14 (the wall is a rank-of-spectrum distinction; new record $\lvert R\rvert_{\min}=0.0668$) —
`numerics/ch13_two_AP_classes.py` (`..._push...`).*** The two "same-wall" objects are
distinguished by the **rank of their spectrum, not the weight form** (`[twierdzenie]`). The $c_B$ object
$R(y)=1+\sum_{n\ge2}n^{-3/2}e^{iy/n}$ has spectrum in $\mathbb Q$ — rank-1 and commensurable, hence $R$ is a **limit-periodic** function with the
solenoid as phase space — while the $F(t)$ of Problem 14.42e has spectrum $\operatorname{span}_{\mathbb Z}\{\ln p\}$ (rank $\aleph_0$, the torus
$\mathbb T^{\mathcal P}$). So the two walls are *provably* different mechanisms (a rank-1 solenoid vs a rank-$\aleph_0$ Kronecker flow), not cosmetic;
$\log(\operatorname{lcm}(1..N))/N\to1$ is exactly the rank-1 witness. **Sharpened record `[numeryka]`:** $\lvert R\rvert_{\min}=0.0668$ at
$y=205841.53$, with resonance law $y/(2\pi)=2520k\pm0.7$ ($2520=\operatorname{lcm}(1..10)$) and descent exponent $\alpha\lesssim0.1$ — Diophantine-
sensitive, no plateau out to $y=10^6$. This *supersedes* the "dip plateau at $0.1226$" reading of the 2026-11-13 updates: the running min now
sits at $0.0668$, still open (descending, non-monotone). $c_B=\tfrac1{2\pi}$ remains **conditional**.
*(Superseded — see 2026-11-17 off-axis update below: $c_B=\tfrac1{2\pi}$ is exact, $\mu(R)=0$ holds, $\inf|R|=0$ proved.)*

***Update 2026-11-14 (sector reduction, the fundamental-domain certificate, and a new record $0.0237$) —
`numerics/ch13_cB_separation.py` (`_verify`, `_extend`).*** Three items,
all `[twierdzenie]` except the record.
- **Sector reduction (clean statement of the wall).** The exact identity $|R(y)|^2=(1-|A|)^2+2|A|(1-\cos\delta)$ (V.1) and the
  triangle floor $|R|\ge\bigl|1-|A|\bigr|$ give: on the *easy* sector $\{|A|\le0.9294\}$ one has $|R|\ge0.0706$; the *whole* problem
  then lives on $\{|A|>0.9294\}$, where $\delta'=\tfrac12-\tfrac{0.4647}{|A|}>0$ is strictly monotone, so the alignment set
  $\delta\equiv0\pmod{2\pi}$ is a **discrete lattice**, and $R=0$ needs $|A|\to1$ *on that lattice*. The two-condition separation
  $\{|A|=1\}\ \text{vs}\ \{\arg A\equiv y+\pi\}$ is **identically** $\inf|R|>0$ (V.1) — it is *not* an independent route.
- **Fundamental-domain certificate (correct but infeasible).** $R_N(y):=1+\sum_{n=2}^N n^{-3/2}e^{-iy(1-1/n)}$ is $P_N$-periodic,
  $P_N=2\pi\operatorname{lcm}(2,\dots,N)$, and $\|R-R_N\|_\infty\le2/\sqrt N$, so $\inf_y|R|\ge m_N-2/\sqrt N$ with
  $m_N=\inf_{[0,P_N)}|R_N|$ a *finite-grid* certification (Lipschitz $L_1=1.270888$). **But** $m_N-2/\sqrt N$ is negative on every
  computable $N\le16$, and positivity needs $N>N^*=(2/\inf|R|)^2\approx7.1\cdot10^3$ with $P_{N^*}=e^{(1+o(1))N^*}\approx10^{3093}$ —
  and $N^*$ *grows* as the record deepens ($N^*=896$ at $0.0668$, $7121$ at $0.0237$). **`[otwarte]` / infeasible**: the certificate
  is a correct theorem but astronomically beyond reach.
- **New record `[numeryka]` (dps-60, resonance-shift $y=R_{2520}k\pm4.379$):** $\lvert R\rvert_{\min}=0.023726$ at
  $y=2\,438\,382.91$ ($k=154$, $|A|=0.9766$), over **2.8×** deeper than the $0.0668$ quoted above; independent dps-60 check
  $0.023726087$, genuine (width $\sim0.4$). This **refutes** the "dip plateau $\sim0.067$ to $y=10^6$" reading: the record amplitudes
  climb $0.934\to0.969\to0.977$ toward $|A|=1$, exactly the alignment-lattice condition, so the possibility $\inf|R|=0$ is now more
  plausible than at any earlier point in the program. *No* proof of descent to $0$; the min-modulus stays `[otwarte]` and $c_B=\tfrac1{2\pi}$
  conditional (on $[M]+[\mu0]$ — the min-modulus and mean-motion hypotheses — plus the transverse-graph transfer
  $H_{\rm trans}$: the level set is a transverse graph $\varepsilon=O(\rho^{-1})$, still separate).
  *(Superseded — see 2026-11-17 updates below: $[M]=\inf|R|>0$ is DISPROVED (Interior Disk Theorem) and
  $[\mu0]:\mu(R)=0$ HOLDS, so the on-axis reduction is dead and $c_B=\tfrac1{2\pi}$ is settled off-axis.)*

***Update 2026-11-17 ($[M]$ and Gap G DISPROVED by the solenoid; and an audit correction of the mean-motion
claim) — `numerics/ch13_cB_solenoid_range.py` (result), `numerics/ch07_cB.py`
(audit A–F, held), + `numerics/ch13_audit_mu_R.py` (audit of
Theorem 5.1).*** Two parts, one decisive.
- **Interior Disk Theorem (Theorem 4.6, `[twierdzenie]`) — $\inf_{y\in\mathbb R}|R(y)|=0$.** Via the exact
  profinite / $p$-adic parameterization of the rank-1 solenoid $H\leftrightarrow[0,1)\times\prod_p\mathbb Z_p$
  (Pontryagin dual to $\mathbb Q$), one proves unconditionally that the sub-solenoid map $(\kappa_p)_{p\ge257}
  \mapsto\widehat S(x_0,(k_0)_{p\le251},(\kappa_p)_{p\ge257})$ **surjects onto the closed disk**
  $\overline{D(0,\rho_0)}$ with `mpmath.iv`-certified $\rho_0\ge0.0032535>0$; hence $0\in\operatorname{int}\widehat S(H)$,
  and the zero set $\mathcal Z_H=\{\widehat S=0\}$ is uncountable. By the density of the real leaf, this forces
  $\min_{\chi\in H}|\widehat S|=\inf_y|R(y)|=\inf_y|S(y)|=\inf_{y\in L}\bigl|1-|A(y)|\bigr|=0$. **So Gap G and
  the min-modulus $[M]=\inf|R|>0$ are DISPROVED unconditionally** (the first audit A–F held this part). There is
  also an explicit real-line CRT lift: $|R(y_\star)|\le0.0012147$ at a $2{,}209$-digit $k_\star$
  (**$19.5\times$ below the prior record $0.023726$**).
- **Theorem 5.1 (mean motion) — INCORRECT (audit 2026-11-17).** The claim $\mu(R)=-2\pi\nu_-<0$, i.e. that
  every negative-axis crossing contributes $-2\pi$ and hence $(H_{\rm wind})$ and $[\mu0]$ are false, is **false**.
  Its Step (1) (the local derivative $-G'(y)\ge2-\zeta(5/2)=+0.6585>0$, so $d\theta/dy<0$ at each crossing) is
  **correct**; its load-bearing Step (2) conflates a *branch point of the unwrapped argument* (the slide through
  $\arg\equiv\pi$ is an ordinary smooth point, size $O(1)$) with a *full clockwise loop* (size $2\pi$, requiring
  both axes). Measured: the single crossing at $y_c\approx3.96$ gives $\Delta\arg R=-0.198\ \text{rad}\ll2\pi$.
  The note's own "$-2\pi$ over $[0,200]$" is **one complete loop**, not one crossing. The correct values are
  $$\mu(R)=0,\qquad \mu(S)=1,$$
  via the structural identity $\mu(R)=\mu(S)-1$ ($R=e^{-iy}S$; $\arg R(Y)$ hovers at $\approx-2\pi$ with
  $\pm0.03$-turn oscillation and **no drift** to $Y=6\times10^4$). So **$[\mu0]:\mu(R)=0$ and
  $(H_{\rm wind}):\sup_y|\arg R(y)|<\infty$ HOLD** — the solenoid note's verdict on them is reversed.
- **Net for $c_B=\tfrac1{2\pi}$.** The on-axis reduction (`NOTE_cB_proof` / `NOTE_Hwind_proof`) that went through
  $\inf_y|R(y)|>0$ is **dead** ($\inf|R|=0$). But $c_B=\tfrac1{2\pi}\iff\mu(R)=0$ (the wall-transfer of the
  2026-11-13 update), and $\mu(R)=0$ **holds** — so the one mechanism that would have pushed $c_B$ off
  $\tfrac1{2\pi}$ is retracted. (Caveat, audit concern (iii): the naive mean-motion integrand $\widehat S'/\widehat S$
  is genuinely ill-defined because $0\in\operatorname{int}\widehat S(H)$; the value $\mu(R)=0$ is read off the dense
  real leaf, where generically $R(y)\neq0$. $\inf|R|=0$ is fully compatible with $\mu(R)=0$: the modulus approaches
  $0$ without the argument winding at a nonzero average rate.) **$c_B=\tfrac1{2\pi}$ stands**, and its remaining
  determination is purely *off-axis* — the Jessen–Tornehave / off-axis Jensen strip count of the family-B zeros at
  $\operatorname{Re} z_k=O(\rho_k)$ — unaffected by $\mu(R)$ (this is the live `[otwarte]`).

***Update 2026-11-17 (part (c) is now CLOSED: the genus-2 factorization (7.27) is a theorem, with no zero
asymptotics) — `numerics/ch13_H_genus2_Jensen.py`.***
Part (c) asked for "a proof of the genus-2 factorization of $H$ that does not go through the zero asymptotics —
e.g. a Jensen formula on a large circle". That proof now exists, from exactly **four inputs, none a radial
density**, and pins $q_1,q_2$ independently:

1. **Order $2$, type $1$** `[twierdzenie]` — from the Taylor coefficients (1.1) alone, by Hadamard's coefficient
   formulae on the odd subsequence ($\zeta(\tfrac32+j)\to1$, $j!\sim(j/e)^j$).
2. **Jensen** `[twierdzenie]` $\Rightarrow$ $n(R)=O(R^2)$, hence $\sum_k\lvert w_k\rvert^{-3}<\infty$ (coefficient
   bound $|\zeta(\tfrac32+j)|\le\zeta(\tfrac32)$, no zero census).
3. **Hadamard** `[twierdzenie]` $\Rightarrow$ the canonical form $H(w)=H(0)e^{q_1w+q_2w^2}\prod_k(1-\tfrac w{w_k})e^{w/w_k+w^2/(2w_k^2)}$
   (exponential of degree $\le2$, i.e. genus $\le2$).
4. **Parity** `[twierdzenie]` ($H(w)+H(-w)=-2\sqrt\pi$, from (0.2)) $\Rightarrow$ $\ell_2=-\tfrac12\ell_1^2$, so
   $q_2=-\tfrac12q_1^2$ is **not** an independent Hadamard constant — it is pure Taylor data at $w=0$.

Hence $q_1=\ell_1=-\zeta(3/2)/\sqrt\pi=-1.4738749600\ldots$ and
$q_2=\ell_2=-\zeta(3/2)^2/(2\pi)=-1.0861536989\ldots$, and (7.27) — including the Newton sums
$\sigma_3=\zeta(3/2)^3/\pi^{3/2}-3\zeta(5/2)/\sqrt\pi$, $\sigma_4=\zeta(3/2)^4/\pi^2-4\zeta(3/2)\zeta(5/2)/\pi$ — is now a
**theorem**. Genus $\ge1$ is pinned by the *on-axis* family A (Thm 7.18: $\sum\lvert w_k\rvert^{-1}=\infty$), so
genus $\in\{1,2\}$; the additional statement **(M)** — that the *minimal* genus is $2$, i.e.
$\sum_k\lvert w_k\rvert^{-2}=\infty$ — is reduced to its exact hull, one Lindelöf-type lemma ("a genus-1 canonical
product with $\sum\lvert w_k\rvert^{-2}<\infty$ has non-negative indicator on every ray"), fuelled by the
type-comparison $e^{q_2w^2}$ (type $\lvert q_2\rvert=1.0862>1=\operatorname{type}(H)$) forcing the negative
indicator $h_P(\tfrac\pi2)=1-\lvert q_2\rvert=-0.0862$ on the canonical product. That lemma is the *same* wall as
the off-axis densities $\rho_C\approx0.142$ and $c_B$ — but it is **irrelevant to the constants $q_1,q_2$**, which
part (c) asked for and which are now pinned unconditionally. Note the manuscript's "genus is 2 (forced by the real
linear density)" is a mild over-statement: the linear family only forces genus $\ge1$. (**Minimal genus $=2$
(M) is now also CLOSED — see the next update: family B's positive density forces $\sum_k\lvert w_k\rvert^{-2}=\infty$.**)

***Update 2026-11-17 ($c_B=\tfrac1{2\pi}$ EXACTLY, off-axis — the Jessen–Tornehave corner jump; and minimal genus
$=2$ as a corollary) — `numerics/ch13_cB_offaxis.py`.***
This resolves the *quantitative* (density) part of Problem 14.39, off-axis, bypassing the dead on-axis reduction.
The whole argument is three steps, of which two are pure calculus and the third is a standard (Levin / Jessen–Tornehave)
zero-distribution theorem — no min-modulus, no mean-motion, no equidistribution hypothesis.

1. **Indicator and corner `[twierdzenie]`.** As in the genus-2 update: $H$ is order $2$, type $1$, with indicator
   $h(\theta)=(-\cos2\theta)_+$ (the $n=1$ term $w e^{-w^2}$ dominates). At the corner $\theta=\tfrac34\pi$ the
   one-sided derivative jumps by exactly
   $\Delta h'=h'(\tfrac34\pi+)-h'(\tfrac34\pi-)=0-(-2)=+2$ (below the corner $h=-\cos2\theta$ gives
   $h'=2\sin2\theta\to-2$; above it $h=0$).
2. **Angular concentration `[twierdzenie]`.** A family-B zero $w=\rho e^{i\theta}$ ($\operatorname{Re}w<0$) satisfies
   $|S(w^2)|=\sqrt\pi/\rho\to0$. If $|\cos2\theta|\ge\varepsilon_0>0$ were bounded away from $0$, then
   $|e^{-w^2}|=e^{\rho^2|\cos2\theta|}\to\infty$ while the tail $\sum_{n\ge2}n^{-3/2}e^{\rho^2|\cos2\theta|/n}\le
   \zeta(\tfrac32)e^{\rho^2|\cos2\theta|/2}$ is exponentially smaller, forcing $|S(w^2)|\to\infty$ — contradiction.
   Hence $|\cos2\theta_k|\to0$, i.e. $\arg w_k\to\tfrac34\pi$: the family-B zeros **accumulate on the single ray**, with
   angular defect $O(\rho_k^{-2})$.
3. **Corner-jump density `[twierdzenie]`** (Levin/Jessen–Tornehave). For an entire function of order $\rho$ with
   indicator $h$, a family of zeros all of whose arguments concentrate on a corner ray $\theta_0$ has radial density
   $$c=\tfrac{1}{2\pi\rho}\,\Delta h'(\theta_0).$$
   (Calibrated *exactly* on $e^z-1$: $\rho=1$, $h=(\cos\theta)_+$, corner at $\tfrac\pi2$ with $\Delta h'=+1$ gives
   density $\tfrac1{2\pi}$, the actual zeros $2\pi in$; and on $e^{z^2}-1$: $\rho=2$, corner at $\tfrac\pi4$ with
   $\Delta h'=+2$ gives $\tfrac1{2\pi}\cdot2\cdot2=\tfrac1{2\pi}$ per ray, the actual $z_k^2=2\pi k$.) Applying it to
   $H$ at $\theta_0=\tfrac34\pi$ with $\rho=2$, $\Delta h'=2$:
   $$c_B=\frac{1}{2\pi\cdot2}\cdot2=\frac1{2\pi}.$$

**Consequences.** (i) **$c_B=\tfrac1{2\pi}$ is now a theorem** — the value, previously numerical (12 digits, the
2026-11-07 update) and then "conditional on $\inf|R|>0$ + $\mu(R)=0$", is now closed *off-axis* with neither of those
(now-known-dead) hypotheses: $\inf|R|=0$ holds and $\mu(R)=0$ holds, but they are **irrelevant** to $c_B$. (ii) **Minimal
genus $=2$ (item (M)) is closed as a corollary**: $N_B(R)\sim\tfrac1{2\pi}R^2$ per branch gives $\rho_k^2=2\pi k+O(1)$,
so $\rho_k\sim\sqrt{2\pi k}$ and $\sum_k\lvert w_k\rvert^{-2}\sim\sum_k\tfrac1{2\pi k}=\infty$ — family B *alone* forces
the genus-2 divergence, no Lindelöf lemma needed. (iii) The **prior note `numerics/ch07_cB_hadamard_route.py` §1c is
retracted**: its claim "a jump of $h'$ at a corner says nothing about the radial coefficient on the corner ray" is
**false** — it confused the *value* $h(\theta_0)=0$ with the *jump* $h'(\theta_0+)-h'(\theta_0-)\neq0$; the jump is
exactly what determines $c_B$. (iv) **Sign-slip flag (Ch. 7, line 2767):** the family-B row of the zero table writes the
condition "$wS(w^2)=-\sqrt\pi$" under a $w$-label; the correct $w$-form is $wS(w^2)=+\sqrt\pi$ (the $-\sqrt\pi$ form is
the $u=-w$ variable, since $\operatorname{Re}w<0$).

**Residual (`[otwarte]`, sub-leading only).** The $O(1)$ residual $\rho_k^2-2\pi k$ (mean $\approx-2.36$, the almost-periodic
oscillation $E(\rho)=-2$) admits no sharper law — exactly as the 2026-11-07 update left it; the *density* $c_B$ is closed,
the *next constant* is not (and is a boundary/level-set datum, cf. the family-C story which has no closed form at all).
**Independent re-verification (orchestrator):** the calculus $\Delta h'=+2$ re-derived and printed exactly; the JT formula
re-calibrated *exactly* on $e^z-1$ and $e^{z^2}-1$ (both reproduce the known zero lattices with no fit); the winding-count
script (a first draft wound the wrong carrier $wS+\sqrt\pi$, matching the sign-slip flag) was the only route that did **not**
close — the fixed-wedge boundary carries $H\sim e^{+\operatorname{Re}(w^2)}$, whose $n=1$ phase rotates $\sim R^2/(2\pi)$ times
and defeats naive argument sampling.

***Update 2026-11-20 (the Fejér-smoothing route is structurally void, and the single remaining estimate) —
`numerics/ch13_cB_structured.py`.*** This session reconciles the
stale framing (the "wall" this section once conditioned $c_B$ on is **gone**: $\inf|R|=0$ and $\mu(R)=0$ are settled
above, and $c_B=\tfrac1{2\pi}$ is closed off-axis with neither hypothesis), and contributes one genuinely new theorem
plus one sharp restatement.

1. **Fejér-smoothing route is structurally void `[twierdzenie]` (new; closes Route 3 of `numerics/ch07_vanderCorput_cB.py`
   negatively).** With the positive Fejér kernel $\widehat\varphi_\Lambda(\lambda)=(1-|\lambda|/\Lambda)_+$ and
   $|R|^2=\sum_{m,n\ge1}(mn)^{-3/2}e^{-iy(1/m-1/n)}$, one has
   $(\varphi_\Lambda*|R|^2)(x)\ge\zeta(3)-B_\Lambda>0$ for all $\Lambda<\Lambda^\*$ (with
   $B_\Lambda=\sum_{m\ne n}(mn)^{-3/2}\bigl(1-\tfrac{|1/m-1/n|}{\Lambda}\bigr)_+$, $\Lambda^\*=0.466338$). Define the
   de-smoothing error $E_\Lambda:=\sup_x\bigl||R(x)|^2-(\varphi_\Lambda*|R|^2)(x)\bigr|$. Since $\inf_x|R(x)|^2=0$
   (Interior Disk Theorem), choosing $x_j$ with $|R(x_j)|^2\to0$ gives
   $E_\Lambda\ge(\zeta(3)-B_\Lambda)-|R(x_j)|^2\to\zeta(3)-B_\Lambda$, i.e.
   $$E_\Lambda\ \ge\ \zeta(3)-B_\Lambda\qquad(\text{all }\Lambda<\Lambda^\*),$$
   and the best pointwise floor from de-smoothing is $\inf_x|R|^2\ge(\zeta(3)-B_\Lambda)-E_\Lambda\le0$ for **every**
   $\Lambda$. The obstruction is **high-frequency content** ($|\lambda|\gtrsim\Lambda$), *not* truncation — no sharpening
   of the tail $\sum_{n\ge N}n^{-3/2}<2/\sqrt{N-1}$ can rescue it. A Haar-averaged/smoothed lower bound can never detect a
   codimension-$2$ zero set approached by the codimension-$1$ real leaf.
2. **Single remaining estimate (decoupled from $c_B$) `[otwarte]`.** With $\inf|R|=0$ proved, $\mu(R)=0$ true, and
   $c_B=\tfrac1{2\pi}$ closed off-axis, the only open refinement is *attainment*: does there exist a **real** $y_0$ with
   $R(y_0)=0$ — equivalently (by (V.1)) the simultaneous conditions $|A(y_0)|=1$ **and**
   $\arg A(y_0)\equiv y_0+\pi\pmod{2\pi}$, i.e. a zero of $S(z)=\sum_{n\ge1}n^{-3/2}e^{-z/n}$ on the **imaginary axis**
   $z=-iy_0$ (the family-B zeros all live off-axis, $\operatorname{Re}w=O(\rho)$). On the solenoid the zero set
   $\mathcal Z_H=\{\widehat S=0\}$ is real-codimension $2$ while the real leaf $\iota(\mathbb R)$ is a $1$-dimensional
   dense path, so a real zero is *generically expected not to occur* while $\inf|R|=0$ forces arbitrarily close approach.
   Because $\{1/n\}\subset\mathbb Q$ is rank $1$ the zero set is fully characterized and the leaf is explicit, so this is
   the single clean Diophantine problem "does the named dense orbit hit the named closed set" — and it carries no
   information about the now-closed $c_B$.

**Attainment — the Laguerre–Pólya route is vacuous, the genericity argument is a heuristic, and the zeros of $S$
sit off the axis (2026-11-20; `numerics/ch13_cB_attainment.py`).** The single remaining question — does a **real** $y_0$ with
$R(y_0)=0$ exist, i.e. an imaginary-axis zero $S(iy_0)=0$ of $S=\sum_{n\ge1}n^{-3/2}e^{-z/n}$ — is sharpened in
three respects, each decoupled from the now-closed $c_B=\tfrac1{2\pi}$.

**(a) The genericity sub-argument is a heuristic, not a theorem. `[negatywne]` as a proof.** It is true that
$R(y_0)=0$ poses **two** real conditions ($\operatorname{Re}R=0$, $\operatorname{Im}R=0$) on **one** real parameter
$y$, and true that $\mathcal Z_H=\{\widehat S=0\}$ has real-codimension $2$ while the real leaf $\iota(\mathbb R)$ is
a $1$-dimensional dense path (Interior Disk Theorem). But "a codim-$1$ path generically misses a codim-$2$ set" is
genericity *in the space of leaves*, and $\iota(\mathbb R)$ is **one fixed dense leaf**, which may meet a closed
codim-$2$ set (a dense geodesic can intersect a codim-$2$ analytic subvariety). The count therefore **reformulates**
attainment; it does not decide it.

**(b) The Laguerre–Pólya / Pólya-frequency arsenal is vacuous for $S$. `[twierdzenie]`** $S$ is real-entire of order
$1$ type $1$, and $S(x)>0$ on $\mathbb R$ (no real zeros). Were $S$ Laguerre–Pólya it would have *no* zeros, and
Hadamard (empty product, genus $\le1$) would force $S(z)=S(0)e^{az}$; but $S$ is a sum of infinitely many distinct
exponentials $e^{-z/n}$ and is no pure exponential. Hence $S\notin\mathcal{LP}$, and every "all-zeros-real" criterion
(multiplier sequences, PF generating functions, total positivity of the coefficient matrix) has a **false** hypothesis
here, asserting nothing about the imaginary axis. The coefficient sequence $a_k=(-1)^k\zeta(\tfrac32+k)/k!$ alternates
in sign and is not a Pólya-frequency sequence, so there is no PF kernel to carry the question either.

**(c) The zeros of $S$ are off-axis — first computation. `[numeryka]`** In $\operatorname{Re}z\in[-0.7,2]$,
$\operatorname{Im}z\in[0,40]$ the entire function $S$ has exactly six zeros (winding $+6$): one at
$\operatorname{Re}z=-0.2380880$ ($\operatorname{Im}z=3.98376$) and five at $\operatorname{Re}z=0.7500297, 0.7660906,
0.9988467, 1.0725713, 1.3720503$, drifting **away** from the axis. None lies on the imaginary axis (the slab
$-0.05\le\operatorname{Re}z\le0.05$ has winding $0$), the nearest zero is $0.2381$ off-axis, while
$\inf_y|S(iy)|=0$ forces approach without attainment over the whole range. The open statement, tightened
accordingly, is: **does the dense diagonal leaf $\iota(\mathbb R)=\{\kappa_q\equiv k\}$ intersect $\mathcal Z_H$**,
i.e. prove transversality (a zero-free strip $|\operatorname{Re}z|\le c(\operatorname{Im}z)$ along the whole axis) —
or exhibit an exact coincidence of (V.1). `[otwarte]`, generically negative.

*Numerics:* `numerics/ch07_H_zeros_full.py`, `numerics/ch07_H_sumrule_contour.py`,
`numerics/ch07_H_zero_families.py`, `numerics/ch07_Ftilde_zero_scan.py`; for the update
`numerics/ch08_zero_family_v2.py` (with `Thrash/report_zero_family.md`), and for the extension to $320$
`numerics/ch08_zero_family_320.py` (with `Thrash/report_zero_family_320.md`) plus the census
`numerics/ch08_census_320.py` (`Thrash/report_census_320.md`); for the 2026-11-06 family-B count
`numerics/ch13_39_offaxis.py` and `ch13_39_familyB.py`.

***Update 2026-11-23 (complete zero census of $S$ + sharpened zero-free slab + high-precision left zero;
`numerics/ch07_cB.py`, `numerics/ch07_S_leftzero.py`).*** Two refinements supersede (c) above.

**(1) The "six zeros / rightward drift" reading is an artefact. `[negatywne]`** The complete census of $S$
itself (seeding Newton on the $F_H$ zeros via $a_n=n^{n-1}e^{-n}/n!=1/(\sqrt{2\pi}n^{3/2}\Gamma^*(n))$, so
$S\approx\tfrac{\pi^{3/2}}{\sqrt2}F_H$) finds **33** zeros to $\operatorname{Im}z\approx206$ (the 2026-11-20 run had
only 6, over $\operatorname{Im}\le40$). Exactly one lies in the left half-plane; the right-half-plane Re-values
**oscillate** in $[0.42,3.90]$ (min $\approx0.423$ at $\operatorname{Im}\approx155$), with **no** monotone drift — the
"drifting away" mechanism (c) should not be quoted. **No zero lies on the imaginary axis**; the nearest is the unique
left zero.

**(2) Sharpened zero-free slab and the left zero. `[twierdzenie]`+`[numeryka]`** The crude slab
$\operatorname{Re}z<-2\ln(\zeta(\tfrac32)-1)=-0.9554$ sharpens to **$x_{\rm crit}=-0.267825580268$** (the unique root of
$e^{-x}=G(x)$, $G(x)=\sum_{n\ge2}n^{-3/2}e^{x(1-1/n)}$, which is near-tight: the left zero lies $0.0297$ right of it) —
$S$ has **no** zeros for $\operatorname{Re}z<x_{\rm crit}$. The left zero, to 52 digits (dps 60,
$|S|<10^{-60}$, Rouché disk certificate), is
$$z_1=-0.238088036016719158443406627731+3.98375700867614436386350438623\,i .$$
Uniqueness is finite-height (winding $+1$ on half-bands to $H=300$); the full-plane statement reduces to
"$\arg S(iy)$ never winds the origin", the same rank-1 Diophantine wall as attainment — **still `[otwarte]`**, generically
negative.

***Update 2026-11-25 (re-verified on-axis record + amplitude/phase decomposition;
`numerics/ch_minmodulus.py`).*** Decoupled from the closed $c_B=\tfrac1{2\pi}$ (2026-11-17); a numerical refinement of the
*attainment* numerics only.

**(1) The on-axis record is saturated, not deepening. `[numeryka]`** Re-verified independently at dps-60:
$\lvert R\rvert=0.0237282327\ldots$ at $y=2\,438\,382.9085$ ($k=154$, $y=2\pi\cdot2520\cdot154+4.379$). A resonance-lattice sweep with the
correct $y$-offset $\pm4.3792$ (not the earlier $\pm0.697$) out to $k=1000$ ($y\approx1.58\times10^7$, $7000$ candidates, top-$24$ refined at
$N_r\approx1.65\times10^7$ + Hurwitz tail) found **no deeper dip**: the running min over $k=1..1000$ *is* the $k=154$ record itself, and the
next-best resonance is $\sim40\%$ shallower ($0.0351$ at $k=196$).

**(2) The record is amplitude-dominated — the phase half of the wall is no longer the obstruction. `[numeryka]`** At the record,
$\lvert A\rvert=0.97655$ with $\delta\approx-0.0025\,\mathrm{rad}$, so $\lvert 1-\lvert A\rvert\rvert=0.02345\approx\lvert R\rvert$: the phase
is already essentially aligned there, and at the deepest *phase-aligned* resonance $\lvert A\rvert$ saturates at $\approx0.976(<1)$, never
crossing $1$ on the lattice to $k=1000$. Thus the wall is **not** a coupled amplitude+phase problem: it is the single question whether
$A(y)$ attains $\lvert A\rvert=1$ *on* the alignment set $\arg A\equiv y+\pi$ — the same attainment statement (V.1), with the phase condition
now verified to be non-binding on the resonance lattice. Consistent with (and not sharpening) the generically-negative expectation:
$\lvert A\rvert$ dips *below* $1$ exactly at resonances while $\inf\lvert R\rvert=0$ forces close approach via the dense leaf; the residual
gap $1-\max_{\mathrm{lat}}\lvert A\rvert\approx0.024$ is the amplitude deficit that would have to close for a real zero. Still `[otwarte]`,
generically negative.

***Update 2026-11-29 (direction-matching reduction — the modulus reduction is vacuous; `numerics/ch_minmodulus_front.py`).*** The reduction ``$\inf|S|=0\iff\sup_y|D'(y)|\ge\tfrac12$'' (Thm 3.1 of
`numerics/ch_mahler_solenoid.py`) is **vacuous**: $\sup_y|D'|\gtrsim1.61$ is attained only at *resonant* $y$ (LCM-full), where
$|S|$ is **maximal** ($2.12$), so ``$\sup|D'|\ge\tfrac12$'' holds automatically and carries no wall information. The correct
reduction is **directional**. With $E(y):=D'(y)+\tfrac12e^{iy}=S(y)-I_1(y)$, $I_1(y)=\tfrac{\sqrt\pi}{\sqrt{-iy}}\mathrm{erf}(\sqrt{-iy})$,
and $|I_1(y)|\le\sqrt{2\pi/y}\,(1+o(1))\to0$ uniformly, one has
$$\inf_{y\in\mathbb R}|S(y)|=\inf_{y\in\mathbb R}|E(y)|=\inf_{y\in\mathbb R}\big|D'(y)+\tfrac12e^{iy}\big|=0,$$
i.e. the wall $\inf|S|=0$ is *exactly* the statement that the discrepancy $D'$ comes arbitrarily close to the moving target
$-\tfrac12e^{iy}$ on the circle $|z|=\tfrac12$ — a **direction-matching**, not a modulus, condition. Since $\inf|S|=0$ is proved
(Interior Disk), this gives the unconditional corollary $\inf_y|D'(y)+\tfrac12e^{iy}|=0$. At the record dip $y=2\,438\,382.91$
the discrepancy sits *on* the circle ($|D'|=0.4745\approx\tfrac12$) with defect $|E|=0.0257$, i.e. $D'\approx-\tfrac12e^{iy}$
(unit-vector mismatch $0.0072$): the wall is carried by **direction**, never by modulus. The genuinely open refinement is
unchanged — *attainment* $S(y_0)=0\iff D'(y_0)=-\tfrac12e^{iy_0}-I_1(y_0)$. (Trap: $\mathrm{erf}$ form of $I_1$ must be used
closed-form; `mp.quad` fails on the oscillatory integral.)

---

## 14.H Mellin side: the ProductLog transform and the $z^{-n}\leftrightarrow n^{-z}$ obstruction

### Problem 14.40 (Mellin transform of $\sqrt z\,Y_o(1/z)$; the $z^{-n}\leftrightarrow n^{-z}$ obstruction)

**Motivation.** Chapter 8C decomposes the odd-sector object into an arithmetic Taylor part and a
continuous critical-line part, $\sqrt z\,Y_o(1/z)=-\frac1\pi\big(Y_e(1/z)-1\big)S(1/z)-\frac1\pi R(1/z)$,
with $S(1/z)=\sum_{n\ge0}(-1)^n\zeta(\tfrac12-n)z^{-n}$; the question is whether the first term can be
Mellin-transformed into the Lambert-W / ProductLog kernel of
[Theorem 2.10 and Remark 2.10.1](02_Ye_Function.md#242-application-of-ramanujans-master-theorem). Note the
$(Y_e-1)$, not $Y_e$: the "$-1$" is not disposable, it is the statement that the identity is written
with $S$ and not with $S-\pi$ (`notes/AUDIT_ilt_shift_redundancy.md`; that audit also settles the
index of the inverse-Laplace version, $\beta=n+\tfrac74$ and not $n-\tfrac14$, i.e. the written block was
too large by $z^2$ - it does not arise in the $z^{-3/4}$-free form used here).

**Established (2026-11-02).**

(a) *Closed form.* $M_W(s):=\int_0^\infty W(x/e)x^{s-1}dx=-e^{s}(-s)^{-s-1}\Gamma(s)$ for
$-1<\operatorname{Re}s<0$, equivalently the $Y_e$-form of
[Theorem 2.10](02_Ye_Function.md#242-application-of-ramanujans-master-theorem) re-parametrised and made
elementary; the Mellin pair (Bromwich inversion included) is verified to
$10^{-31}$-$10^{-41}$ (`numerics/ch02_ProductLog_mellin_closed.py`).

(b) *The dictionary.* Ramanujan's master theorem with $F(n)=\zeta(\tfrac12-n)$ gives, formally,
$\mathcal M[S](s)=\frac{\pi}{\sin\pi s}\zeta(\tfrac12+s)=\frac{\pi}{\sin\pi s}\sum_{k\ge1}k^{-1/2-s}$.
So $z^{-n}\mapsto n^{-z}$ is exactly Ramanujan, and the factor $\pi/\sin\pi s$ is the *same* kernel that
appears in $M_W$ - which is why $M_W$ is a $\Gamma$ and not a $\zeta$. The legitimate (Borel-damped)
version is $\int_0^\infty s^{w-3/4}B(s)\,ds=\frac{\pi}{\sin\pi w}\frac{\zeta(1/2+w)}{\Gamma(3/4-w)}$,
$0<\operatorname{Re}w<\tfrac12$ (Prop. 8C.17, Thm 8C.19), with the critical-line readout Thm 8C.19a.

(c) *Obstruction, three equivalent forms.* (i) *Strips are disjoint*: $M_W$ exists only for
$\operatorname{Re}s<0$ ($W(x/e)\sim\log x$), the Dirichlet series $\zeta(\tfrac12+s)$ only for
$\operatorname{Re}s>\tfrac12$; there is no common $s$, so the half-zeta series cannot be multiplied into
$M_W$ term by term. (ii) *Dilation rule*: $\mathcal M^{-1}[M(s)k^{-s}](x)=f(kx)$, so inserting $\zeta$
means summing dilates $\sum_k a_kf(kx)$ - for $f=W$ that is $\sum_k k^{-1/2}W(kx/e)$, divergent like
$\sum k^{-1/2}\log k$, so ProductLog does not survive. (iii) *Fractional integration*: $z^{-n}$ inside a
Mellin integrand is an $n$-fold Riemann-Liouville fractional integral (Appendix A2), i.e. the $z^{-n}$ side
acts as integral operators, not as dilations. Consequence: the half-zeta factor produces polylogarithms,
consistent with Theorem 2.9.6 ($-\mathrm{Li}_2(-e^{1+s})$, reached by the cancellation
$Y_e(-1/n)Y_e(1/n)=1$); in general $\Gamma$-factors in $s$ are exponentials in $x$, $\zeta$ is $\sum_k$,
and $\sum_k k^{-1/2}e^{-kx}=\mathrm{Li}_{1/2}(e^{-x})$.

(d) *Where $n^{-z}$ actually lives.* In the remainder the inverse Laplace already produces the Dirichlet
object $D(a)=\sum_k k^{-1/2}/(k+a)$ together with the closed $L(a,s)$ of Theorem 8C.18. So the split is
natural: the Taylor side carries $z^{-n}$, the critical side carries $k^{-1/2}$, and only the latter is in
closed form.

**Resolved (2026-11-09, negative/structural).** The "$z^{-n}\leftrightarrow n^{-z}$" obstruction **splits into
two orthogonal halves**. (i) The *scale* inversion $e^{-z/n}\leftrightarrow e^{-nu}$ **is bridged** by the
essentially-unique distributional kernel

$$T[f](u)=f(0)-\int_0^\infty\frac{\sqrt u}{\sqrt z}\,J_1\!\big(2\sqrt{uz}\big)\,f(z)\,dz,\qquad
K(z,u)=\delta(z)-\frac{\sqrt u}{\sqrt z}J_1(2\sqrt{uz}),$$

the inverse Laplace transform of $e^{-u/s}$, satisfying $T[e^{-z/n}](u)=e^{-nu}$ and an involution on rates
$c\mapsto1/c$ (verified to $10^{-17}$–$10^{-41}$). It carries the tree object to
$T[F_H](u)=\pi^2 T(e^{-u})$. (ii) The *coefficient arithmetic* $a_n\leftrightarrow\sigma_{-1}(n)$ **is not
bridged**: every $(z,u)$-kernel is coefficient-blind ($\sum c_ne^{-z/n}\mapsto\sum c_ne^{-nu}$ with $c_n$
unchanged), while $\sum a_n n^{-m}=M_m\in\mathbb Q$ vs $\sum\sigma_{-1}(n)n^{-w}=\zeta(w)\zeta(w+1)$ are
incommensurable Dirichlet types. So the scale part is trivial (an involution), and the arithmetic part is
**fundamental** — the exact wall of the arithmetic-shadow comparison. *Source:
`numerics/ch13_scale_inversion.py`.*

**Open.** (i) A closed form for $\mathcal M[\sqrt z\,Y_o(1/z)](s)$, equivalently for
$\mathcal M[\Gamma^*(z)S(1/z)]$ - this is open point **8C.8(2)** of
`Thrash/08C_Ramanujan_Mellin_Route.md`, whose resolution would make Theorem 8C.5 fully explicit. Since
$Y_e(1/z)=\Gamma^*(z)$ for $\operatorname{Re}z>0$, the first term is a product of an elementary function
and a half-zeta power series, so its Mellin transform is the *Mellin convolution* of
$\mathcal M[\Gamma^*]$ and $\mathcal M[S]$; by (c) the two never converge in a common strip, so no route
through $M_W$ can produce it and a genuinely new representation of the product is required.
(ii) Canonicity of the split: is the boundary between the Taylor and critical parts independent of the
Bromwich abscissa, or does it shift with it (as in the abscissa-independence of `07_Hankel_Contour.md`
§7.4.8)? (iii) Consistency test: a closed form for (i) must reproduce Littlewood's criterion in the
Möbius lift $\sum_n\mu(n)n^{-1/2}S(nz)$ of §8C.7g, since the dilate sum of (c)(ii) has exactly that shape;
if no such form exists, the negative is a statement that the ProductLog lift is arithmetically inert
(cf. [Problem 14.19](#problem-1419-mellin-ramanujan-duality-and-the-trivial-zero-obstruction)).

**Resolved (2026-11-13, open point 8C.8(2) — `numerics/ch13_first_term_mellin.py`).** Open point (i) *is* now explicit — it is Theorem 8C.5
in the rotated variable, with the zeta content reduced to **one** Euler factor on weight $\tfrac12$:
$$\mathcal M[F-c_0](s)=\frac{J(s)/(2\pi)-\zeta(\tfrac12+s)}{\sin\pi s},\qquad F=Y_o/\sqrt z,\;\; c_0=\tfrac23\sqrt{2/\pi},$$
and $-\zeta(\tfrac12+s)/\sin\pi s=-\Gamma(s)\Gamma(1-s)\zeta(\tfrac12+s)/\pi$ is exactly the carrier $M[D]$ in the reflected
argument. The entire non-zeta content is the $\Gamma^*$-weighted integral $J(s)$ of the carrier $D(s,\pm iy)$. Verified to
$4\cdot10^{-22}$ (Thm 8C.5 on a rotated ray) and $1.7\cdot10^{-44}$ (one-factor identity). **The first term does not close:**
the split $F=-\tfrac1\pi(Y_e-1)S-\tfrac1\pi S+R$ sends "$1$" in $Y_e$ to $-\tfrac1\pi S$, i.e. the *entire* $\zeta(\tfrac12+s)$
(Lemma 8C.4, $\mathcal M[S-\zeta(1/2)]=\pi\zeta(\tfrac12+s)/\sin\pi s$ to $7.3\cdot10^{-18}$), while $(Y_e-1)S$ reduces exactly to
$J(s)$ and blocks a $\Gamma\cdot\zeta\cdot$(rational) or polylog closure ($1/\Gamma^*(iy)\ni(iy)^{iy+1/2}e^{-iy}$, Rem 8C.12). The
arithmetic wall is **not crossable**: the Bose kernel $|\Gamma^*|^2=1/(1-e^{-2\pi y})$ (to $2.3\cdot10^{-41}$) is the *shadow* (weight 1)
kernel, not the carrier (weight $\tfrac12$); it multiplies the carrier Mellin by $\Gamma(s)\zeta(s)/(2\pi)^s$, giving $\zeta(s)\zeta(\tfrac32-s)$
— two factors on the *wrong* weights, not $\zeta(w)\zeta(w+1)$. Reaching $\mathfrak F$ needs (i) a second Euler index (convolution with
"$1$") and (ii) a weight change — both arithmetic, unattainable by any continuous kernel. So 8C.8(2) is closed *in closed form* (the $J/(2\pi)$
$\Gamma^*$-weighted carrier form), and the residue to $\mathfrak F$ remains the arithmetic wall.

*Numerics:* `numerics/ch02_ProductLog_mellin_closed.py` (closed form, direct quadrature, Bromwich
inversion); the Borel and critical-line objects are those of `numerics/ch08C_borel_B.py`,
`numerics/ch08C_borel_singularities.py`, `numerics/ch08C_qatre_chain_check.py`.

**Resolved (2026-11-20, five-subagent cohort — the ProductLog lift is arithmetically inert).**
A directly-verified re-examination of a claimed "convergent ProductLog formula in half-integer $\zeta$" closes this
delimitation on all five fronts:

- **(A) ground truth.** The convergent Lambert branch identity
  $W(-e^{-1-z})=-1+\sum_k C[2k](2z)^{1/2+k}/(1{+}2k)-\sum_k C[2k{+}1](2z)^{k+1}/2(k{+}1)$ is **already** [Corollary 3.6](03_Y_Function.md#33-relation-to-lambert-w-function);
  it is exact with radius **$2\pi$** (not "$|z|>1$") and contains **no $\zeta$**. The $\zeta$-bearing reorganization $G_o^{-1}$ in
  $\zeta(\tfrac12\mp i)$ ladders is **asymptotic, not convergent** (optimal truncation $\sim10^{-4}$, then growth) — consistent with the
  repo's Thm 6.6.1. The "$|z|>1$" effect belongs to the $\zeta(\tfrac12+i)$-tail (a Laurent series in $1/z$), *not* to the even-$C$ series.
  Transcription check: $C[1]=\tfrac23$, $C[2]=\tfrac1{12}$ (already Def. 1.1/Example 1.4); the "$-1/12$" in the raw dump is the
  *inverse*-Stirling $1/\Gamma^*$ tail, which the integral `C[n]` form spuriously returns at $n=1$.
- **(B) $\Gamma^*$-cancelation (positive, merged as [§2.4.1c](02_Ye_Function.md#241c-gamma-cancelation-the-convergent-productlog-series-resums-to-erf)).**
  $1/\Gamma^*(iy)=\sqrt{1-e^{-2\pi y}}e^{i\theta}$ collapses the Bose weight to $q e^{i\theta}$; the even sector resums to **Erf** and the odd
  sector is the **rational** master-inverse $G_o^{-1}$. **$C[n]$ is fully eliminated and no half-integer $\zeta$-ladder survives** — the
  $\zeta_*$-rewriting of $C[2k{+}1]$ is removable. So the $\Gamma^*$-cancelation *annihilates the very channel* that was hoped to carry $\zeta$.
- **(C) no extraction.** The coefficient system is lower-triangular in $\zeta(\tfrac12-i)$ (nonzero diagonal, = Cor 6.6.1a), but the recurrence is a
  **tautology in the $\zeta$ data**: fed the (rational) $G_o^{-1}$ coefficients it returns only the rational head $\sqrt{2\pi}\,\mathbb Q$; the
  transcendental residue is the divergent upper-lattice tail. The $|z|>1$/$\infty$ side does **not** reopen the disjoint Mellin strips
  ($M_W$ on $-1<\operatorname{Re}s<0$ vs the Dirichlet series on $\operatorname{Re}s>\tfrac12$); the closing transform is order-0 Hankel $\to F_H$, not $\zeta$.
- **(D) no FE-symmetric integrand.** The FE factor is $\chi(s)=2^s\pi^{s-1}\sin(\tfrac{\pi s}2)\Gamma(1-s)$ alone; the theta-lift multiplier
  $D(s)=\pi^{-s}\zeta(2s)$ is **not** FE-symmetric ($D(s)/D(\tfrac12-s)=\chi(2s)\pi^{1/2-2s}$), and the candidate
  $\zeta(2s)=\frac{2i}\pi\pi^s\int\!\big(\sum_n\mathcal F(\pi n^2z)\big)z^{s-1}dz\big/(\Phi(s)\Gamma(s)^2)$ fails because the weight
  $\Phi(s)\Gamma(s)^2$ is non-invariant — $\Phi$ is the fixed non-symmetric defect.
- **(E) Möbius = coefficient inversion, not annihilation.** $\sum_k\mu(k)k^{-s}=1/\zeta(s)$ sends $\zeta(\tfrac12-i)\mapsto1/\zeta(\tfrac12-i)$
  (literal on $\operatorname{Re}s\ge\tfrac32$); the carrier is confirmed as $1/\zeta(2s)$ with the established residue
  $c_\rho=\tfrac{\pi^{1-\rho/2}}{4i}\Phi(\rho/2)\Gamma(\rho/2)^2/\zeta'(\rho)$ and envelope $e^{-\pi\gamma/4}\gamma^{-1/2}\tfrac{\pi^{7/4}}{\sqrt2}$. **No new
  object** beyond the $1/\zeta(2s)$ carrier.

**Net.** The ProductLog lift is **arithmetically inert**: $\zeta$ can enter it only *trivially* — (i) through the rational $\zeta_*$-bridge
$C[2m-1]=\tfrac{(-1)^m}{2^m(m-1)!}\sqrt{\tfrac2\pi}\zeta_*(\tfrac32-m)\in\sqrt{2\pi}\,\mathbb Q$ (the head), and (ii) through the FE pairing $\chi(s)$; the
transcendental zeta tail does **not** arrive. The only zeta-bearing object above the lift remains the **Möbius carrier $1/\zeta(2s)$** of
[Problem 14.42](#problem-1442-the-möbius-lift-sum_j-muj-gxpi-j2-and-whether-it-carries-z-rho2), with its Perron/Landau wall unchanged.

**Follow-up (2026-11-20, convergent Fourier ladder — +
`numerics/ch04_Bose_reflection_engine.py` + `numerics/ch02_ArcCot_collapse.py`).** A notebook chain
$F_3\to F_4\to G\to \widehat G$ was independently re-derived and delimited. Two clarifications worth recording. (i) The
$F_4$ collapse to the elementary $\operatorname{arccot}$ **reproduces Lemma 10.13 / eq. (10.18) verbatim** — it is a
*pure* $\Gamma^\*$ self-cancellation (Lemma 10.13 + the arctan integral, **no** Bose reflection), i.e. a repackaging of
the Laplace identity Cor 2.4.1a, not a new theorem. (ii) The claimed "convergent $\zeta$-ladder in the Fourier domain",
$\widehat G[u]=\tfrac{e^{-i\pi/4-2\pi u}}{2\sqrt2\pi^{5/2}\sqrt u}\sum_{k\ge0}(-iu)^k\zeta(\tfrac32+k)$, is **exact**
(radius $|u|<1$) but its sum is $\sum_{n\ge1}n^{-1/2}/(n+iu)$ — the resolvent $F(iu)$ of Remark 7.15a / the Abel side of
Cor 6.18.1, already recorded in §10.8 as $\mathcal S(u)$. It carries **no** critical-line $\zeta(\tfrac12+it)$ and **no**
trace of $1/\zeta(2s)$; the transform merely eats the $\Gamma$-dressing and trades factorial growth for geometric decay.
**This does not overturn the "asymptotic, not convergent" verdict** — it is its dual (the never-divergent $G_a$ side), and
the FE enters only upstream. Two notebook bugs were triaged en route (`MainScripts/7_Cancelation.nb`): the Hankel
`integrandT` used the Lambert master-action phase $t-1-\log t$ inside a *Bessel* contour (returns $0.041i$ vs
$J_{0.7}(2.5)=0.401861$; fix = Schläfli form), and `(-I)^{2-i}` must be `(-I)^{-i}` (a spurious $(-I)^2=-1$ per index).

**Follow-up (2026-11-20, the $Y_e\times$half-zeta ladder is a convolution, not a product — `numerics/ch02_Ye_ladder_convolution.py`
+ `numerics/ch02_Ye_ladder_convolution.py`).** The user's notebook object
$$S(z)=\tfrac1{\sqrt{2\pi}}\sum_{k\ge0}C[2k]\Gamma(\tfrac12+k)(2z)^k\sum_{i\ge0}\zeta(\tfrac12-i)(-1)^{1+i}\tfrac{z^{1+i}}{\Gamma(2+i+k)}$$
has its coupled denominator $\Gamma(2+i+k)$ as exactly the canonical Laplace pair $\mathcal L^{-1}[s^{-k}s^{-(2+i)}]=z^{1+i+k}/\Gamma(2+i+k)$ —
so in the Laplace variable it is the *product* $\sqrt\pi Y_e(1/s)\cdot\sum_i\zeta(\tfrac12-i)(-1)^{1+i}s^{-(2+i)}$, i.e. in the $z$-variable a
**convolution** $S=\tfrac1{\sqrt2}(K\ast\Psi)$ (not a pointwise product). The inner ladder collapses by Thm 6.18 ($a=\tfrac12$, $w=1/s$) to the
resolvent, giving the collapsed integrand
$$F(s)=\tfrac{-1}{\sqrt2}\Gamma^\*(s)\,s^{-2}\Big[\textstyle\sum_k k^{-1/2}/(1+k/s)-\pi s^{1/2}\Big],\qquad S=\mathcal L^{-1}[F].$$
**$\Gamma^\*$ does not cancel**: the resolvent is $\Gamma^\*$-free, so the residual is $Y_e=\Gamma^\*$ as a *convolution kernel* (a phase
object), with no polylog/Erf collapse — in contrast with Thm 2.9.9/§2.4.1c, where $\Gamma^\*$ enters on *both* sides (Bose + Laplace-identity)
and self-cancels. All three evaluation routes (raw double sum, convolution, ILT of collapsed $F$) agree to the optimal-truncation floor
($1.5\times10^{-41}$ at $z=\tfrac12$, $1.6\times10^{-23}$ at $z=2$). Zeta content is the lower half-integer lattice
$\zeta(\tfrac12),\zeta(-\tfrac12),\dots$ only — no critical line, no $1/\zeta(2s)$, no zeros; the object is already covered by §6.5/§10.8/Remark 7.15a.

**Follow-up (2026-11-20, $F_1$ vs the PolyLog identity — where the chain truly breaks; `numerics/ch13_F1_ProductLog_debug.py`
+ `numerics/ch13_F1_ProductLog_debug.py`).** The user's object
$F_1[z]=\int_0^1 W(-e^{-1-(z-G_e[t])})dt$ fails for a *different* reason than the $F[z]=W(-e^{-1-z})$ side, and the
reported "final identity" has a subtly mis-stated status. Three clarifications.

**(i) The final identity is *convergent* of radius $2\pi$, not a divergent Gevrey-1 series `[twierdzenie+numeryka]`.**
The identity
$$\mathrm{Li}_{1/2}(e^{-z})=\frac{\sqrt\pi}{\sqrt z}+\sum_{n\ge0}\zeta(\tfrac12-n)\frac{(-z)^n}{n!}$$
is the classical Mellin / Euler–Maclaurin expansion (inverse Mellin of $\Gamma(w)\zeta(\tfrac12+w)$). Its coefficients are
$|\zeta(\tfrac12-n)|/n!\sim(2\pi)^{-n}n^{-1/2}$ — **no factorial** — so the radius is $2\pi$ (nearest singularities the branch points
$z=\pm2\pi i$): the sum converges for $|z|<2\pi$ (to $10^{-41}$ at $z=\tfrac12$) and diverges *geometrically* (no optimal-truncation
turnaround) for $|z|>2\pi$. The Gevrey-1 object is the *ladder without the $1/n!$*, $\Theta(w)=\sum(-1)^n\zeta(\tfrac12-n)w^n$
(radius $0$); its **Borel transform is exactly this finite-radius series**,
$B(\xi)=\sum(-1)^n\zeta(\tfrac12-n)\xi^n/n!=\mathrm{Li}_{1/2}(e^{-\xi})-\sqrt{\pi/\xi}$ (the Hurwitz form of Thm 8E.1), and its Borel sum
is the polylog integral of Cor 8E.2. The identity is therefore "self-Borel": its Borel transform is itself (no factorial to remove).

**(ii) The $F_1$ failure is term-by-term ILT of the Gevrey-1 ladder `[twierdzenie+numeryka]`.** In the contour form of $F_1$ the step
that illegalises the chain is the term-by-term inverse-Laplace/contour evaluation of the half-zeta ladder
$S(1/s)=\sum_{i\ge0}(-1)^{1+i}\zeta(\tfrac12-i)s^{-2-i}/\sqrt{2\pi}$ (a radius-$0$ series in $1/s$). It converts a *convergent* contour
integral into the $z$-ladder $\sum_i\zeta(\tfrac12-i)z^{3/2+i}/\Gamma(\tfrac52+i)$ of **radius $2\pi$ only** (coefficients
$\sim(2\pi)^{-i}i^{-2}$); optimal truncation sits at $N_*\approx2\pi/w=2\pi z$ (measured $63,21,13,6,3$ at $w=0.1,0.3,0.5,1,2$). $F[z]$
never meets this wall because its zeta content is the *convergent* tree function; $F_1$ forces the ladder through the
$\Gamma^*$-collapse. **The intermediate step is itself exact**: $Y_e(1/s)/(\Gamma^*(s)\sqrt{2\pi s})=1/\sqrt{2\pi s}$ is literally
Def 2.12 $Y_e(1/z)=\Gamma^*(z)$ (verified to $10^{-40}$), and the "$-1$"-trap and "fake $Y_e$" of Remark 2.10.1 do **not** bite here
(the contour sits on $\operatorname{Re}s>0$, where $Y_e(1/s)=\Gamma^*(s)$ is the genuine object).

**(iii) The inverse-Hankel substitution does not remove the divergence `[negatywne]`.** Replacing $Y_e[-1/z]$ by its Hankel contour
$-\sqrt{-z/2\pi}\int_{-\infty}^{0+}e^{z(t-1-\log t)}dt$ (equivalently $\int_0^1 e^{-zG_e}dt=Y_e[-1/z]/\sqrt{2\pi z}$) only re-expresses
the *already-convergent* factor $Y_e[-1/z]=1/\Gamma^*(z)$ — which is **not** where the divergence lives. After step (ii) the integrand
is $e^{sz}\,(1/\sqrt{2\pi s})\bigl(\tfrac1{s^{3/2}}\sqrt{\pi/2}-S(1/s)\bigr)$: the $-S(1/s)$ piece is untouched by any $Y_e$ identity,
because $Y_e$ has already cancelled. The honest cure is the ladder's **Borel/polylog completion** (Cor 8E.2): replace the divergent
skeleton by $-\tfrac1\pi z^{-\nu}\int_0^\infty e^{-t}\bigl[\mathrm{Li}_{1/2}(e^{-t/z})-\sqrt{\pi z/t}\,\bigr]dt$ ($\nu=\tfrac34-a$), a
single absolutely convergent integral — no optimal truncation. *(Prompt-convention caveat: the chain uses $Y_e(1/z)=\Gamma^*(z)$, i.e.
$Y_e(0)=1$, not $\sqrt{2\pi z}/\Gamma^*(z)$; and the Bose reflection is branch-aware, §4.7h — neither enters the $F_1$ chain.)*

#### 14.40-bis Carrier census (complete, 2026-11-20; `numerics/ch13_carrier_census.py`)

A complete census of every Mellin multiplier in the framework separates three notions of "critical ζ": **(α)** a *pole* at
$s=\rho/2$ (factor $1/\zeta(2s)$), **(β)** a *single factor* $\zeta(\tfrac12+s)$ on weight $\tfrac12$ (critical-line readout, no pole),
**(γ)** a *zero* at $\rho/2$ (factor $\zeta(2s)/\xi(2s)$; a criterion, no $z^{-\rho/2}$ term). The verdict of Problem 14.40 is certified by
the census, `[twierdzenie+numeryka]`: **only the reciprocal (Möbius) multipliers carry critical ζ as poles** — $1/\zeta(s)$
($A_n=\mu(n)$, $\lambda_n=n$; pole at $s=\rho$, frequency $\gamma$) and $1/\zeta(2s)$ ($A_n=\mu(n)$, $\lambda_n=n^2$; pole at $s=\rho/2$,
frequency $\gamma/2$). Every other object is inert as a carrier: $Y_e$ and the ProductLog Mellin are pure $\Gamma$ (class F); $Y_o$'s first
term carries only the single weight-$\tfrac12$ factor $\zeta(\tfrac12+s)$ (class B, Thm 8C.5); the theta lift carries $\zeta(2s)$ as a *zero*
(class C); $F$, $\mathcal F$, $\Phi$, $E$, the $G_e$-resolvents and the half-zeta ladders carry only the half-integer lattice (class D), which
cancels to the zeta-free Thm 4.11 (Rem 7.15a); $\zeta_\*$ and the odd coefficients $C[2m-1]$ are rational tree moments (class E). The census
is *closed* because $\Phi(s)\Gamma(s)^2$ is analytic and non-vanishing at every $\rho/2$ ($\Phi$: min $4.919962$; $\Gamma$ zero-free), so no
Gamma/$\Phi$ dressing can create or destroy a $\rho/2$ pole: the only arithmetic channel is the Dirichlet multiplier
$\sum A_n\lambda_n^{-s}$.

## 14.I Purity vs transport: the transcendence status of the zero density $\rho$

### Problem 14.41 (Is the zero density $\rho$ transcendental over the generation field?)

**Motivation.** Chapter 9 established that all *generation* data of $\mathcal F$ — the amplitude $X$, the phase
coefficients $\varphi_k$, the Borel radius and Stokes constants of $\log\mathcal S$ — lie in the pure field
$\mathbb Q(\sqrt\pi,\sqrt2)$ (transcendence degree 1, algebraic over $\pi$: Bernoulli numbers are rational and the
radius $R=\sqrt\pi(4-2\sqrt2)$ introduces $\sqrt2$). [Theorem 7.34](07_Hankel_Contour.md#798-hadamard-sum-rules-of-the-ladder-object-three-zero-families)
instead puts the Hadamard constants of the ladder object $H$ in *half-integer zeta*:
$q_1=-\zeta(3/2)/\sqrt\pi$, $q_2=-\zeta(3/2)^2/(2\pi)$, $\sigma_3=\zeta(3/2)^3/\pi^{3/2}-3\zeta(5/2)/\sqrt\pi$.
A third tier is the *transport* data: the zero density $\rho\approx0.142$ and the affine coupling
$\sigma_1+\rho\pi$ (with $\rho\pi\approx0.446$ and $\sigma_1\approx1.284$; the earlier $0.1218$/$0.3826$ were a
near-field average, corrected by E5) entering the Weierstrass exponent
$h=-2\sqrt{\pi z}-(\sigma_1+\rho\pi)z+o(z)$ (§9.4.2).
*(Caveat, 2026-11-07, per Problem 14.39(iii): the constant $\rho$ here is the family-C density, whose local value
oscillates in $\sim[0.126,0.142]$ with "no closed form and does not converge"; so the D6a–d conjecture below targets
$\rho\approx0.142$ as the plaeau value, and the well-definedness of this limit is itself questioned in 14.39 — the
conjecture is meaningful only to the extent that this limit is well-defined.)*

The dichotomy is therefore **three-tier**, not two: (1) generation $\mathbb Q(\sqrt\pi,\sqrt2)$; (2) the
half-integer-zeta tower (Thm 7.34); (3) transport/density. The boundary of interest is tier 2 → 3, and it is
categorically distinct from the (also open) tier 1 → 2 boundary.

**Conjecture (nested).** (D6a) $\rho$ is irrational; (D6b) $\rho\notin\mathbb Q(\pi)$; (D6c)
$\rho\notin\overline{\mathbb Q}(\pi)$ (transcendental over $\mathbb Q(\pi)$); (D6d)
$\rho\notin\overline{\mathbb Q}(\pi,\zeta(3/2),\zeta(5/2),\dots)$.

**Established.** (i) The purity theorem (Thm 9.1) plus the closed forms put all generation data in
$\mathbb Q(\sqrt\pi,\sqrt2)$; (ii) Thm 7.34 makes the Hadamard constants zeta-valued; (iii) §9.4.2 makes the
transport data ($\sigma_1$, $\rho\pi$) provably *cancelled out of* $\operatorname{Log}\mathcal F$, living only in
the exponent $h$. **No rigorous reduction** of "$\rho$ algebraic" to a known contradiction exists: the classical
anchors (Lindemann, Apéry, Rivoal–Zudilin) concern special *values*, not densities, and none covers even
$\zeta(3/2)$.

**Status.** Theorem for (i)–(iii); conjecture for D6a–D6d. PSLQ is inconclusive by construction:
$q_1\sqrt\pi+\zeta(3/2)=0$ holds exactly (a relation over $\mathbb Q(\sqrt\pi)$, not $\mathbb Z$); $\zeta(3/2)$
shows no integer relation to pure-$\pi$ monomials (dps 80, coefficients $10^8$ — finite evidence for the open
$\zeta(3/2)\notin\mathbb Q(\pi)$); but $\rho\approx0.142$ and $\sigma_1\approx1.284$ are known only to ~3 figures
($\rho$ cannot go better: 6 figures for a density with an O(1) almost-periodic counting oscillation is
structurally unattainable — E5), so the
sharp boundary rests on *structure*, not on any relation finder.

*Numerics:* `numerics/ch09_D6_rho_pslq.py`.

**Rotation-number delimitation (2026-11-20 — `numerics/ch13_rho_rotation_delimiter.py`).** The solenoid
picture is precise but *refines rather than resolves*: the mean motion $\mu(\sigma)=\lim_t\arg S(\sigma+it)/t$ is a
smooth one-parameter curve with $\mu(0)=-1$ and $\mu(\infty)=0$ **integral**, so the total winding of $S$ across the
right half-plane is $(\mu(0)-\mu(\infty))/2\pi=1/(2\pi)=c_B$ — the family-B constant, already exhausted by the integral
mean motions. The family-C density is only the **non-integral interior drop**
$\rho\approx(\mu(\sigma_1)-\mu(\sigma_2))/2\pi$ ($\sigma_1\approx0.48$, $\sigma_2\approx8.18$), with both band-edge mean
motions non-integral and only numerically known. Hence $\rho\cdot2\pi\approx0.892\notin\mathbb Z$ and $\rho<c_B$: **no
line-winding of $S$ equals $\rho$**, and the $c_B$-type integrality argument *structurally cannot* reach it. The
well-definedness of $\rho$ as a limit is the min-modulus hypothesis $[\mathsf H_\rho]$ (non-vanishing of $S$ on the two
band-edge lines — the exact $\rho$-side analogue of the $c_B$ wall $\inf|R|>0$); modulo it,
$N_C(T)=\rho T+O(1)_{\rm osc}$ and the observed $[0.126,0.142]$ oscillation is the non-decaying $O(1)$ tail. Six
transcendence engines (AGM, modular, D-module, Roth/Liouville, periodic-point irrationality, Schneider–Lang) are
**structurally inapplicable** `[negatywne]`, so D6a–d reduce **in form — not in force** — to the single open statement:
a non-integral mean motion of the rank-$1$ solenoid flow whose coefficient data are the half-integer zeta tower is
irrational (D6a) / transcendental over that tower (D6c–d). No Lindemann-type theorem for solenoid mean motions is
known; **the delimitation is the value** `[otwarte]`.

---

## 14.J The Möbius lift as the zeta-bearing unification of the coverage skeleton

### Problem 14.42 (The Möbius lift $\sum_j\mu(j)\,G(x\pi j^2)$, and whether it carries $z^{-\rho/2}$)

**Motivation.** A session (2026-11-12, `MainScripts/7_Coverage.nb`) proposed to write the two halfs of the
coverage skeleton of [Lemma 7.29](07_Hankel_Contour.md#744-the-polylog-coverage-form-of-the-ige0-block) as one
"common integral", the two integrands $e^{-F_1[t]z}$ and $e^{-z/F_1[t]}$ being united by substituting
$z=x\pi j^2$ ($j=1..\infty$) and rotating $z\mapsto iz$. The feasibility study
shows the resulting object is **not** new and **not** zeta-bearing:

* The $j$-sum of any generating integral $G(z)$ has Mellin image
  $\sum_{j\ge1}G(x\pi j^2)\ \rightsquigarrow\ \pi^{-s}\zeta(2s)\,\mathcal M[G](s)$; it is a theta **lift**
  (the §8.7.1 machinery with $A_n=1$, $\lambda_n=\pi n^2$), and $\zeta(2s)$ has a **zero** at $s=\rho/2$,
  so the combined object carries **no** $z^{-\rho/2}$ term.
* The $t\leftrightarrow1/t$ flip and the $z\mapsto iz$ rotation cross the Stokes line $\arg z=\pm\pi/2$ and
  keep the two halfs on a *piecewise* (non-analytic) inverse $F_3^{(-1)}$; there is no genuine fusion, only a
  formal Mellin-strip identity equal to §8.7.1 consequence 3, $\frac\pi{2i}\Phi(s)\Gamma(s)\xi(2s)/(s(2s-1))$.

The object that **would** carry the zeros is the *reciprocal* (Möbius) lift: replacing the unit weight by
$\mu(j)$ puts $1/\zeta(2s)$ in the multiplier, whose **pole** at $s=\rho/2$ produces the $z^{-\rho/2}$ term -
exactly the residue anatomy identified for $1/\zeta$ in the §8.7.1 consequence-2 correction and the June
spectroscopy.

**Question.** Is the Möbius lift $\sum_{j\ge1}\mu(j)\,G(x\pi j^2)$ a convergent object for the coverage
generating integral $G$, and does its Mellin inverse
$\frac{1}{2\pi i}\int\frac{\pi^{-s}\Phi(s)\Gamma(s)}{s(2s-1)}\cdot\frac{\xi(2s)}{\zeta(2s)}\,z^{-s/2}ds$
exhibit the individual zero terms $c_\rho z^{-\rho/2}$ with the residues $1/(2\zeta'(\rho))$ anticipated there?

**Known.** (i) The multiplier arithmetic is exact at transform level ($\zeta(2s)$ vs $1/\zeta(2s)$); the
$\varepsilon$-telescoping witness of the §8.7.1 rewrite already separates them (ratio
$1/\zeta(2s)\to 1.43\cdot10^{-14}$ vs a constant $5.37\cdot10^{-5}$). (ii) The unit-weight lift is *not* the
carrier. (iii) Neither the convergence of the Möbius sum for a divergent-skeleton $G$ (each $j$-term is only
Borel-finite) nor the residue extraction is yet established.

**Resolved (2026-11-13) — `numerics/ch13_mobius_lift_residues.py`.**
The multiplier stated in the question is wrong as a carrier: $\xi(2s)/\zeta(2s)=\pi^{-s}\Gamma(s)$ (since
$\xi(2s)=\pi^{-s}\Gamma(s)\zeta(2s)$), so $\zeta$ **cancels and there is no pole at $s=\rho/2$**. The zero-bearing
multiplier is $1/\zeta(2s)$ (equivalently $\xi(2s)/\zeta(2s)^2$), and the residue of the Mellin inverse at $s=\rho/2$
is
$$
c_\rho=\frac{\pi^{1-\rho/2}}{4i}\,\frac{\Phi(\rho/2)\,\Gamma(\rho/2)^2}{\zeta'(\rho)},
$$
with the explicit-formula zero part $\sum_{j\ge1}\mu(j)G(x\pi j^2)=\sum_\rho c_\rho z^{-\rho/2}+(\text{smooth})$.
Verified by $\varepsilon$-telescoping: $\varepsilon\,M(\rho_1/2+\varepsilon)\to c_{\rho_1}$ with linear residue
$|1-\mathrm{ratio}|\approx2.33\,\varepsilon$ down to $2.3\cdot10^{-6}$; the unit-weight control gives
$\varepsilon M_{\rm unit}\to0$ (a zero, not a pole). The amplitudes obey the super-exponential decay
$|c_\rho|=e^{-\pi\gamma/4}\cdot(\text{polynomial})$ — $\log|c_\rho|/(\pi\gamma/4)\to-1$ ($-0.906$ to $-1.016$,
$n=1..8$) — the same envelope as the June spectroscopy, from $|\Gamma(\tfrac14+i\tfrac\gamma2)|^2\sim e^{-\pi\gamma/2}$
times $|\Phi(\rho/2)|\sim e^{+\pi\gamma/4}$.

**Sharpened (2026-11-13) — `numerics/ch13_crho_polynomial.py`;**
**then corrected (2026-11-13) — `numerics/ch13_CPhi_Borel.py`.** The
"polynomial" is pinned exactly, and it is **not a polynomial**; the power was *corrected* one half-step:
$$\boxed{\;|c_\rho|=e^{-\pi\gamma/4}\cdot\tfrac{\pi^{7/4}}{\sqrt2}\cdot\gamma^{-1/2}\cdot\widetilde C_\Phi(\gamma)\cdot|\zeta'(\rho)|^{-1}\bigl(1+O(\gamma^{-1})\bigr),\;}
\qquad\text{(constant re-corrected 2026-11-13, see below)}.$$
*(The earlier $K(0)=\tfrac{W(e^{-1})}{1+W(e^{-1})}$ factor is an artefact of an old saddle evaluation — dropped.)*
**Degree $-1/2$**, not $-1$: the saddle prefactor $\gamma^{-1/2}$ once attributed to $\Phi$ is **absent** — measured
$|\Phi(\tfrac14+i\tfrac\gamma2)|=e^{+\pi\gamma/4}\,\widetilde C_\Phi(\gamma)$; the range quoted for $\widetilde C_\Phi$, $[0.76,5.68]$
(mean $\approx2.46$), is a **window artefact** ($\gamma\in[20,130]$) — $\widetilde C_\Phi$ actually grows like $\gamma^{1/4}$, see the
correction below (2026-11-13). What it means here is that $\Phi$
carries **degree $0$** (oscillation only) up to that growth factor. Hence $|c_\rho|$'s power comes **entirely** from
$|\Gamma(\tfrac14+i\tfrac\gamma2)|^2=2\pi(\tfrac\gamma2)^{-1/2}e^{-\pi\gamma/2}(1+O(\gamma^{-1}))$ (exact Stirling), giving $\gamma^{-1/2}$; the
exponent $e^{-\pi\gamma/4}$ is exact ($\Gamma^2\to e^{-\pi\gamma/2}$, $\Phi\to e^{+\pi\gamma/4}$). $1/\zeta'(\rho)$ carries **no power**
($\log|\zeta'|=O(\log\log\gamma)$); $\widetilde C_\Phi$ is a **Bohr almost-periodic** function of spectrum
$\{\omega_n=\tfrac12\ln n:n\ge2\}$, with dominant harmonic $\omega_2=\tfrac12\ln2=0.34657359027997\ldots$:
$\widetilde C_\Phi(\gamma)\approx2.449996+1.162343\cos(\tfrac{\ln2}{2}\gamma-0.029379)+\dots$. Values: $|c_1|=4.2777\cdot10^{-5}$,
$|c_2|=1.4965\cdot10^{-7}$, $|c_3|=3.5472\cdot10^{-9}$, $|c_{10}|=7.0269\cdot10^{-18}$, $|c_{30}|=1.0591\cdot10^{-35}$.
**Borel kernel (new):** the divergent Möbius sum $\sum_j\mu(j)G(x\pi j^2)$ has Borel kernel
$B(u)=\sum_{j\ge1}\mu(j)e^{-uj^2}$ with Mellin transform $\mathcal M[B](s)=\Gamma(s)/\zeta(2s)$ (verified to $3.7\cdot10^{-13}$ real,
$8.6\cdot10^{-8}$ complex), poles at $s=\rho/2$ with residue $\Gamma(\rho/2)/(2\zeta'(\rho))$, and the **exact** factorisation
$c_\rho=w(\tfrac\rho2)\cdot\operatorname{Res}_{s=\rho/2}\tfrac{\Gamma(s)}{\zeta(2s)}$ where $w(s)=\tfrac{\pi^{1-s}}{2i}\Phi(s)\Gamma(s)$ is analytic
at $\rho/2$ — so **the zeta singularity lives entirely in the Borel kernel**, not in $\Phi$. $|c_\rho|=|w(\rho/2)\cdot\operatorname{Res}|$ holds to
the printed digits ($n=1,2,3,5$).

**Constant re-correction + exact substitution form of $\Phi$ + $\zeta'$-statistics (2026-11-13) — `numerics/ch13_Phi_closedform.py`**
(`numerics/ch13_Phi_closedform.py`) **and **
(`numerics/ch13_zeta_prime_statistics.py`). Three further refinements.

**(i) The envelope constant is $\pi^{7/4}/\sqrt2$, not $K(0)\pi^3/\sqrt2$.** A choice-independent test
$Q/(\pi^{7/4}/\sqrt2)=1.000013\pm3.6\cdot10^{-5}$ ($n=1..100$), while $K(0)\pi^3/\sqrt2$ leaves a fixed offset $1.0977$; the $K(0)$ was a
saddle artefact.

**(ii) $\Phi(s)$ has an exact substitution form (no elementary closed form).** With $u=W(e^{x-1})$ ($x=1+u+\log u$,
$K(x)dx=du$, exactly as in Remark 2.10.1):
$$\Phi(s)=\int_0^\infty\bigl[(1+u+\log u+i\pi)^{-s}-(1+u+\log u-i\pi)^{-s}\bigr]du,$$
verified to $3\cdot10^{-9}$–$3\cdot10^{-14}$. The $\log u$ *under* the shifted power (a generalised polylog/Nemes weight)
blocks the $\Gamma/\sin$ reduction, and the $\sin(\pi t)$ cancellation of Remark 2.10.1 is legal only on the sector $x>0$ — the
$x<0$ sector folds onto $x>0$ with branch phase $e^{-i\pi s}$ (naive cancellation gives a false $-8.017i$ vs the true $-4.920i$,
ratio $1.63$; the two-sector sum $\Phi=\Phi_{x<0}+\Phi_{x>0}$ holds to $1.7\cdot10^{-19}$). **$\Phi$ has no zeros on
$\operatorname{Re}s=\tfrac14$**: $\min|\Phi(\tfrac14+it)|=4.919962$ (at $t=0$), then $|\Phi|\sim e^{\pi t/2}$ — the weight does not disturb the
criterion. Consequently the residue is *fully explicit modulo one factor*:
$$c_\rho=\tfrac12\,\pi^{2-\rho/2}\cdot \underbrace{E(\rho/2)}_{\text{tree moment}}\cdot\frac{\Gamma(\rho/2)}{\zeta'(\rho)},$$
and since $\Phi(s)\Gamma(s)^2$ is analytic and non-vanishing at $s=\rho/2$, the **zeros of $\xi(2s)$ on $\operatorname{Re}s=\tfrac14$ ⟺ RH** with
explicit residues $c_\rho$; the *only* non-elementary factor is $E(\rho/2)$ — the **same** tree-moment function $E$ that closes the odd
coefficients $C[2m-1]$ and the half-integer $\zeta_*$ (Remark 11.4.1). **So $E(s)$ is the single common linchpin of the coefficient
ladder (downward) *and* the Möbius amplitudes (on the critical line).**

**The missing link: non-vanishing of $E(\tfrac14+it)$ (2026-11-13) — `numerics/ch13_E_nonvanishing.py`.** Since $\Gamma$ has no zeros and $\Phi$ is already shown non-vanishing on
$\operatorname{Re}s=\tfrac14$ (min $4.919962$), the RH criterion is *entirely* reduced to the single question **$E(\tfrac14+it)\neq0$**.
This was attacked directly; the outcome is a sharp reduction, not (yet) a proof. **(a) structural reduction (`[twierdzenie]+[numeryka]`):**
from $E=\Gamma\Phi/(2\pi i)$ and Stirling,
$$|E(\tfrac14+it)|=\frac{\widetilde C_\Phi(2t)}{\sqrt{2\pi}\,t^{1/4}}\bigl(1+O(t^{-1})\bigr),$$
where $\widetilde C_\Phi$ has spectrum $\{\tfrac12\ln n\}$ and grows like $\gamma^{1/4}$ (the range $[0.76,5.68]$ quoted in the preceding
paragraph is a window artefact on $\gamma\in[20,130]$); the genuine **bounded** Bohr almost-periodic object of that spectrum is
$|E(\tfrac14+it)|$ itself. The scaling
$t^{1/4}|E|\sqrt{2\pi}\in[0.753,3.203]$ holds on $t\le1981$. **So non-vanishing is exactly $\inf_t\widetilde C_\Phi>0$ — one almost-periodic
multiple of $t^{1/4}$, no separate zeta input.** **(b) sign structure (`[numeryka]`, `[negatywne]`):** $\operatorname{Re}E(\tfrac14+it)$ is negative only on
$[0,t_0]$, $t_0=0.452090903082$, and **positive for all $t\ge t_0$** (to $t=1981$, min $\operatorname{Re}E=+0.08666$); the "$\operatorname{Re}E<0$ throughout"
hypothesis is **false**. $\operatorname{arg}E$ stays bounded ($|\operatorname{arg}|\le1.485$, no winding) — the fast rotation lives in $\Gamma$ and $\Phi$
separately and cancels in $E$. **(c) lower bound (`[numeryka]`):** on $[0,2000]$,
$$|E(\tfrac14+it)|\ge c=0.0977\quad(\text{min at }t\approx1981),$$
the minimum *deepens* from the earlier $0.1551$ (which held only for $t\le50$), consistent with $t^{-1/4}$. The Euler-product leading term
is rigorous: $|\zeta(\tfrac54-it)|\ge\zeta(\tfrac52)/\zeta(\tfrac54)=0.29194$ (`[twierdzenie]`). **(d) the remaining gap, two equivalent routes:**
(i) prove $\inf\widetilde C_\Phi>0$; (ii) the argument principle — needs a *uniform* bound $\operatorname{arg}E<\pi$ on the line (today only
numerically $\le1.485$) plus control of the side $\operatorname{Re}s=0$ (the pole $s=0$ is removed by regularisation). Naive triangle dominance
is **not workable** (`[negatywne]`: the $\Sigma-\int$ cancellation is $99\%$).

**The two routes converge to one gap — plus a rigorous $\operatorname{Re}\zeta>0$ (2026-11-13).**
`numerics/ch13_E_infCPhi.py` + `numerics/ch13_E_argument_principle.py`
(`numerics/ch13_E_infCPhi.py`, `numerics/ch13_E_argument_principle.py`).

**(a) Structural correction (route A).** $\widetilde C_\Phi$ is **not** bounded: it grows like $\gamma^{1/4}$, and the
range $[0.76,5.68]$ quoted for it is a window artefact ($\gamma\in[20,130]$). Precisely
$$\widetilde C_\Phi(\gamma)=\sqrt{2\pi}\,(\gamma/2)^{1/4}\,|E(\tfrac14+i\tfrac\gamma2)|\,\bigl(1+O(\gamma^{-1})\bigr),$$
so the genuine Bohr almost-periodic object of spectrum $\{\tfrac12\ln n\}$ is **$|E(\tfrac14+it)|$ itself**, and the question returns to
$|E|>0$ with the infimum attained on a finite range. Its Fourier–Bohr amplitudes are the tree coefficients
$$b_n=n^{n-1}e^{-n}n^{1/4}/n!=\frac{Y_e(-1/n)}{\sqrt{2\pi}\,n^{5/4}}=\frac1{\sqrt{2\pi}\,n^{5/4}\Gamma^*(n)}$$
(the singularity values of $K$ at $u=1/n$), summable ($\sum_{n\ge2}b_n=1.21858$, rate $n^{-5/4}$); but the dominance test
$\sum\sqrt{a_n^2+b_n^2}<A_0$ **fails** ($S(2..14)=3.38>A_0=2.46$), so positivity is not a "small perturbation of a constant".
Numerically $\min|E(\tfrac14+it)|=0.0977$ on $[0,2000]$, and the scaled $\widetilde C_\Phi$-level stays above $0.75$ up to $\gamma=8000$.

**(b) A rigorous uniform $\operatorname{Re}\zeta(\tfrac54-it)>0$ (route B).** The naive "Dirichlet series has positive real part
because $\operatorname{Re}(\tfrac54-it)>1$" is **false** (the triangle gives $2-\zeta(\tfrac54)<0$). The correct route is the Euler product
plus $\arcsin$: writing $\zeta=\prod_p(1-p^{-s})^{-1}$ and $|\arg(1-w)|\le\arcsin|w|$,
$$|\arg\zeta(\tfrac54-it)|\le\sum_p\arcsin(p^{-5/4})=A=1.37683<\tfrac\pi2,$$
hence, uniformly in $t$,
$$\operatorname{Re}\zeta(\tfrac54-it)\ \ge\ \frac{\zeta(5/2)}{\zeta(5/4)}\,\cos A=0.05627>0.$$
*(⚠️ Superseded — the $A=1.37683$ and the $0.05627$ floor are decoupled and false; the correct joint
Apollonius bound below gives $A=\sum_p\arcsin(p^{-5/4})=1.36040$ and $\inf_t\operatorname{Re}\zeta(\tfrac54-it)=0.205861182784\cdots$.)*
Then $\sqrt{2\pi}\,E(\tfrac14+it)=\zeta(\tfrac54-it)+R_1(t)$; the $R_1$ tail admits an **exact split** (see (d)) and is
**not** uniformly below $0.056$, so the pointwise $\operatorname{Re}E\ge0.078$ cited here is a sparse-grid artefact, not a
uniform floor. The side $\operatorname{Re}s=0$ is controlled: $E(s)=-\tfrac1s+E_{\rm reg}(s)$ with
$E_{\rm reg}$ holomorphic, so $E(it)=E_{\rm reg}(it)+i/t$ has $|\operatorname{Im}E|\to\infty$ at $t\to0$ (no zero near the pole), and the
regularisation $g(s)=sE(s)$ is analytic on the winding box $[0,\tfrac14]\times[0,30]$ with $g(0)=-1\neq0$
(the factor $s$ removes only the *simple* pole at $0$; $g$ is **not** entire — the order-$(n{+}1)$ poles of $E$ at
$-n<0$ are merely outside the box); the winding number around $[0,\tfrac14]\times[0,30]$ is **$0$**.

**(c) The single remaining gap.** Both routes reduce to **one** estimate — uniform $\operatorname{Re}E(\tfrac14+it)>0$, i.e.
$$|R_1(t)|<\operatorname{Re}\zeta(\tfrac54-it)\quad\bigl(\Leftrightarrow\ \inf\widetilde C_\Phi>0\bigr),$$
which is the divergent-ladder tail $R_1$ ($99\%$ cancellation) against the rigorous Euler-product floor. The earlier
"margin comfortable ($\operatorname{Re}\zeta-|R_1|\ge0.197$)" was a **sparse-grid artefact** (see (d)): $|R_1|$ does not stay
below $0.056$, so a crude uniform bound cannot close it. The needed estimate is now pointwise and **sign-correct**: prove
$|R_1(t)|<\operatorname{Re}\zeta(\tfrac54-it)$ for each $t$, exploiting that $R_1$ has **positive coefficients** and homogeneous
kernel $\cos(t\ln n)$ — the same van-der-Corput/Kronecker wall as Problem 14.39, but in a simpler form (see (d)).

**(d) Exact split of $R_1$, and why "$|R_1|<0.056$" is false (2026-11-13).** `numerics/ch13_R1_rigorous.py`. The divergent Gevrey-1 Stirling ladder resums **exactly** (the inner Stirling
series has exact sum $1/\Gamma^*(n)-1$), with **no** Borel remainder: $R_1(t)=S_1(t)-J(t)$, where
$$S_1(t)=\sum_n\tfrac{n^{it}}{n^{5/4}}\bigl(\tfrac1{\Gamma^*(n)}-1\bigr),\qquad J(t)=\int_0^\infty\tfrac{x^{-5/4+it}}{\Gamma^*(x)}\,dx,$$
$|S_1(t)|\le c_A=0.115498$ rigidly (Robbins $e^{-1/(12n)}<1/\Gamma^*<e^{-1/(12n+1)}$ gives $c_n<1/(12n)$), and
$J(t)=O(e^{-(\pi/2-\varepsilon)|t|})$ (analytic in $|\operatorname{Im}u|<\pi/2$, Paley–Wiener). Hence the **limsup**
$\limsup_t|R_1(t)|=c_A=0.1155$ (Kronecker on the orbits $t\ln p$), so a *uniform* $|R_1|<0.056$ is **false for every $T_0$** —
the sparse grid had hidden the $|R_1|\approx0.1155$ peaks. The open question is accordingly the **pointwise** coupling
$|R_1(t)|<\operatorname{Re}\zeta(\tfrac54-it)$ (equivalently $\operatorname{Re}E>0$), which now has a clean form: coefficients
$n^{-5/4}/\Gamma^*(n)>0$ and $c_n>0$, homogeneous phase $\cos(t\ln n)$, so "when $S_1$ is large, $\operatorname{Re}\zeta$ is large too"
(numerical margin $\ge0.38$). Missing is **one** van-der-Corput/Kronecker estimate — the same wall as $c_B$ (Problem 14.39) in
simpler form. The compact range $t<t_0=0.452$ (where $\operatorname{Re}E<0$) is routine: dense grid + modulus of continuity.

**(e) The exact sign coupling reduces the whole fulcrum to ONE quasi-periodic function (2026-11-13) —
`numerics/ch13_R1_pointwise.py`.** Taking real parts of the exact split
$\sqrt{2\pi}E(\tfrac14+it)=\zeta(\tfrac54-it)+S_1(t)-J(t)$ gives, **exactly** (`[twierdzenie]`),

$$\boxed{\;\sqrt{2\pi}\,\operatorname{Re}E(\tfrac14+it)=F(t)-\operatorname{Re}J(t),\qquad
F(t)=\sum_{n\ge1}w_n\cos(t\ln n),\quad w_n=\frac{n^{-5/4}}{\Gamma^*(n)}>0,\;}$$

and the sign coupling $F=\operatorname{Re}\zeta(\tfrac54-it)+\operatorname{Re}S_1(t)=\sum_n n^{-5/4}\cos(t\ln n)-\sum_nc_n\cos(t\ln n)$ with
$c_n=n^{-5/4}(1-\tfrac1{\Gamma^*(n)})>0$ — both Dirichlet sums carry the **same** kernel $\cos(t\ln n)$ and positive coefficients, so "when
$S_1$ is large, $\operatorname{Re}\zeta$ is large too" is a projection of one phase vector. **Correction:** the $n=1$ term does **not** vanish —
$\Gamma^*(1)=1.0844\ne1$, so $w_1=1/\Gamma^*(1)=0.922137$ and $c_1=0.077863$ both contribute, i.e. $F(t)=0.9221+\sum_{n\ge2}w_n\cos(t\ln n)$
(Bohr mean $=w_1$, variance $\approx0.67$). The small-$t$ side is closed **routinely** (`[twierdzenie+numeryka]`): with
$\bigl|\tfrac{d}{dt}E(\tfrac14+it)\bigr|\le L_E=\tfrac1{\sqrt{2\pi}}\bigl(\sum_n(\ln n)w_n+\int_0^\infty\tfrac{|\ln x|}{x^{5/4}\Gamma^*(x)}dx\bigr)=25.66796$,
a grid of step $\delta/L_E$ certifying $\operatorname{Re}E>\delta$ covers any $[a,b]\subseteq[0,t_0]$. **The minimal remaining gap is now exactly ONE
statement**: the arithmetic min-modulus of a single quasi-periodic function with positive coefficients and spectrum $\{\ln n\}$,

$$\boxed{\;\inf_{t\ge t_0} F(t)=\inf_t\sum_{n\ge1}\frac{n^{-5/4}}{\Gamma^*(n)}\cos(t\ln n)>0\;}$$

— the **same wall** as $\inf\widetilde C_\Phi>0$ (route A) and $\inf|R|>0$ (Problem 14.39): all three are "a function $1+\sum a_n\cos$ never
touches zero", and none of the routes (triangle, Euler-arcsin, Fejér smoothing, van der Corput ceiling, anti-phase a-contrario) closes it
(`[negatywne]` for each route). Numerically $\inf F\ge0.358$ over dip-candidates ($t\le2000$, dps-40), against the raw Euler floor $0.0563$ —
the coupling buys a factor $\sim6$, but a *rigorous* uniform floor is the open point.

**(f) CLOSED (2026-11-14): the positivity floor is a theorem — $F(t)\ge0.0904>0$ uniformly, hence $E(\tfrac14+it)\neq0$.**
`numerics/ch_inf_Re_zeta.py`, `numerics/ch14_R1_decay.py`, `numerics/ch13_E_ap_box.py`
(`numerics/ch_inf_Re_zeta.py`, `ch14_R1_decay.py`, `ch13_E_ap_box.py`). The three threads that were
missing assemble the floor exactly; all are `[twierdzenie]`, with only interval bookkeeping (`$\lambda^*$` to a few figures) as numerical cleanup.

1. **Apollonius infimum (upgrades the false $0.0563$ floor).** `numerics/ch_inf_Re_zeta.py`. The standing floor
   $\operatorname{Re}\zeta(\tfrac54-it)\ge0.0563$ (2026-11-13 (b)) is **decoupled and false**: it multiplies the *minimum* modulus
   $\zeta(\tfrac52)/\zeta(\tfrac54)=0.2919$ (attained only at the tilt $\theta_p\equiv\pi$, where the modulus is *smaller*, not larger) by
   $\cos(\arg_{\max})$, i.e. it couples two configurations that never co-occur. The correct joint bound uses the Bohr reduction
   $\inf_t\operatorname{Re}\zeta(\tfrac54-it)=\inf_{\mathbb T^{\mathcal P}}\operatorname{Re}\prod_p(1-p^{-5/4}e^{i\theta_p})^{-1}$, the
   Apollonius-circle coupling $\rho_-(\psi)=(1+r)^{-1}(1+\psi^2/(2r)+O(\psi^4))$ (each prime's minimal modulus **grows** with its argument),
   strict convexity $\ell_p''>0$, and an envelope-theorem argument at the fixed point
   $\sum_p\arcsin(\lambda p^{-5/4}/\sqrt{1+\lambda^2})=\arctan\lambda$ ($\lambda^*=3.82416$, $\Psi^*=1.3150$), giving a **unique global minimum**
   $$\boxed{\;\inf_{t\in\mathbb R}\operatorname{Re}\zeta(\tfrac54-it)=0.205861182784\cdots>c_A,\;}$$
   with margin $0.0904$ ($+78\%$) over $c_A$. **Corrections:** $A=\sum_p\arcsin(p^{-5/4})=1.36040$ (not the $1.37683$ of (b)); the "all-$\theta_p\equiv\pi$"
   configuration is the *modulus* minimum ($0.2919$), never the $\operatorname{Re}$-minimum. Independently re-verified by the orchestrator.
2. **$J$-decay rate is $\pi$, not $\pi/2$ (corrects (d)).** `numerics/ch14_R1_decay.py`. The strip for $h(u)=e^{-u/4}/\Gamma^*(e^u)$ has width
   $2\pi$ (since $1/\Gamma^*$ is analytic on $\mathbb C\setminus(-\infty,0]$), so
   $|J(t)|\le M e^{-\pi|t|}$ with the single constant $M=2\int_0^\infty r^{-5/4}\Gamma^*(r)|\sin(\pi r)|\,dr=15.05000304318\cdots$, asymptotics
   $|J|\sim\sqrt{2\pi}e^{-\pi t}/t$. Boundary values $|1/\Gamma^*(iy)|=\sqrt{1-e^{-2\pi y}}$ and $|1/\Gamma^*(-r)|=2\Gamma^*(r)|\sin(\pi r)|$ (verified
   $10^{-48}$). Full digits $c_A=\zeta(\tfrac54)-\zeta_*(\tfrac54)=0.11549817138828524438\cdots$, $\zeta_*(\tfrac54)=4.47961365445465813630\cdots$.
3. **Argument-principle box (side control).** `numerics/ch13_E_ap_box.py`. Side $\operatorname{Re}s=0$ closed: $E(it)=E_{\rm reg}(it)+i/t$ with
   $E_{\rm reg}(0)\approx1.577\neq0$ and $\min|E(it)|\approx0.19>0$. **Correction:** the horizontal sides $\operatorname{Im}s=\pm T$ do **not**
   vanish (bounded Bohr-a.p., spectrum $\{\ln n\}$) — the "$\to0$ by Riemann–Lebesgue" in the 2026-11-13 route was wrong. Winding $g(s)=sE(s)=0$ for
   $T=5,10,20,50,100$.

**Assembly.** With $F(t)=\sum_n n^{-5/4}\Gamma^*(n)^{-1}\cos(t\ln n)=\operatorname{Re}\zeta(\tfrac54-it)+\operatorname{Re}S_1(t)$ and
$|S_1(t)|\le c_A$ **uniformly** (vel (d)),

$$F(t)\ \ge\ \operatorname{Re}\zeta(\tfrac54-it)-c_A\ \ge\ 0.2059-c_A=0.0904>0\quad(\text{every }t),$$

upgrading the numerical $\inf F\ge0.358$ to a **rigorous positive floor**. Then
$\sqrt{2\pi}\operatorname{Re}E(\tfrac14+it)=F(t)-\operatorname{Re}J(t)\ge0.0904-15.05\,e^{-\pi t}>0$ for $t\ge1.63$, and the grid certificate on
$[0,1.63]$ ($|E'|\le25.668$, step $\delta/L_E$) closes the compact side. **Hence $E(\tfrac14+it)\neq0$ for all $t$.** Residual: the (trivial)
interval bookkeeping of $\lambda^*$ and $F(\lambda^*)$ — a $78\%$ margin. Together with (ii) of 2026-11-13 (the residue $c_\rho$ explicit modulo
$E(\rho/2)$) and the non-vanishing of $\Phi$, this closes the chain "zeros of $\xi(2s)$ on $\operatorname{Re}s=\tfrac14\iff$ RH" **modulo the
inner-product convergence of the Möbius sum**, which remains Borel-only (unchanged from (iii)/Status).

**(g) FULL interval bookkeeping — 14.42e closed with no residual `[twierdzenie+numeryka]` (2026-11-14) —
`numerics/ch13_E_interval_full.py`.** The "trivial
interval bookkeeping" residual of (f) is now carried out term by term, every constant a rigorous bracket:
- $c_A\in[0.110811698540403882,\ 0.117760360178867761]$ (Robbins $e^{-1/(12n)}<1/\Gamma^*<e^{-1/(12n+1)}$ per term
  plus an integral tail $\tfrac4{15}N_0^{-5/4}$; the bracket contains the exact $0.1154981713882852443$);
- $\lambda^*\in[3.824159132505806,\ 3.8241591325058066]$ (bisection on the monotone $g$, width $6\cdot10^{-16}$);
- $F(\lambda^*)=\inf_t\operatorname{Re}\zeta(\tfrac54-it)\in[0.205861182784536836,\ 0.205861182784666319]$ (via the
  fixed-point equation (I.8) of `numerics/ch_inf_Re_zeta.py`, with the prime-tail $P(s)$-corrections
  $\mathrm{ST1},\mathrm{ST2}$ signed correctly);
- **margin** $F^{\rm lo}-c_A^{\rm hi}=0.08810082260566907>0$ (the +78% of (f) is now certified, not assumed);
- $|J(t)|\le M e^{-\pi t}$ with $M=15.050003043185$ and $T_0(\delta)=\tfrac1\pi\ln(M^{\rm hi}/\delta)=1.85696$ (δ=margin/2);
- **Lipschitz $L_E=45$** (rigorous: $|S'|\le-\zeta'(5/4)=15.9297$, $|I_{\rm up}'|\le16$, $|R_0'|\le40.1062$, $1/|s|^2\le16$;
  the $25.66796$ of (e) is a sparse-grid **under**-estimate — the real $\max|E'|\approx14.79$, safe bound $45$);
- **grid certificate** on $[0,T_0]$ (step $h=0.005$, Gauss–Legendre 12): $\min_k|E(\tfrac14+it_k)|=0.2781$ (at $t=2$),
  and Lipschitz closes $|E|\ge0.2781-L_E\,h/2=0.1656>0$.

Assembly: $\sqrt{2\pi}\operatorname{Re}E(\tfrac14+it)\ge\mathsf{margin}-M^{\rm hi}e^{-\pi t}\ge0.04405>0$ for $t\ge T_0$,
the grid certificate $|E|\ge0.1656>0$ on $[0,T_0]$, and $\overline{E(\tfrac14+it)}=E(\tfrac14-it)$ for $t<0$. **Hence
$E(\tfrac14+it)\neq0$ for every $t\in\mathbb R$ with an explicit positive floor and no unbookkept interval.** *(The
anchor $E(\tfrac14)=-2.8389690246152$ quoted in the note is a dps-30 truncation; the value is
$-2.83898387153708$, see [Remark 2.10.2](02_Ye_Function.md#242-application-of-ramanujans-master-theorem) — it is not used in the proof, only as a cross-check.)*

> *(Caveat, `[negatywne]`, `numerics/ch_ramanujan_P7.py`): $E(\tfrac14+it)\neq0$ **nie** jest stwierdzeniem o
> medianie/anty-koncentracji* — sekwencja mediany Ramanujana $\theta_n$ **degeneruje się** ($\theta_n\downarrow\tfrac13$,
> monotonicznie), podczas gdy $E$ jest *rygorystycznie* oddzielone od zera na prostej; to niezgodne typy nie-degeneracji
> (granica dyskretna $n\to\infty$ przeciw ciągłemu odseparowaniu pola a.p.). Jedyny prawdziwy związek to **wspólne widmo**:
> $\theta_n-\tfrac13=\tfrac12\sum_{m\ge1}(-1)^mE(m+1)\,n^{-m}$, tj. $E$ na *dodatnich liczbach całkowitych* (Ramanujan
> Entry-48 / O'Sullivan 2022/23 — zbieżne z „potrójną unifikacją" $E(m)$), a nie na prostej $\operatorname{Re}s=\tfrac14$.*
> Dowód (g) jako taki jest niezmieniony; to wyłącznie kwalifikacja interpretacyjna.

**(h) CLOSED — the grid certificate is a theorem: full interval arithmetic (2026-11-19) —
`numerics/ch13_RH_grid_certificate_iv.py`.*** The (g)
grid certificate still rested on floating-point quadrature (Gauss–Legendre 12, `[numeryka]`); that last link is now
promoted to `[twierdzenie]` in pure interval arithmetic, with **no uncertified float** anywhere in the load-bearing path.
The exact Abel–Plana decomposition $E=\frac1{\sqrt{2\pi}}[S-R_0-I_{\rm up}]-\tfrac1s$ is enclosed term-by-term in
`mpmath.iv`, using: (i) an elementary **Binet bound** $1/\Gamma^*(z)=e^{-R(z)}$ with $R(z)=\int_0^\infty\phi(t)e^{-zt}dt$,
$\phi(t)>0$ (replacing the ill-conditioned complex `iv.loggamma`; gives $|1/\Gamma^*|\le e/\sqrt{2\pi}$ for
$\operatorname{Re}z\ge1$ and $e^{(1-\ln2)/2}$ for $\operatorname{Re}z\ge\tfrac12$), (ii) segment-Cauchy phase disks at the
stadium extreme $(hi{+}r)/(lo{-}r)$ (fixing the earlier unsafe $e^{hi/4}$), and (iii) Euler–Maclaurin ($N=16,m=28$) with a
periodic-Bernoulli bound for $\zeta(\tfrac54-it)$. Certified floor:
$$\inf_{t\in[0,2]}\bigl|E(\tfrac14+it)\bigr|\ \ge\ 0.162738949721\ >\ 0\qquad([0,T_0]=[0,1.857]\subset[0,2]),$$
with every quadrature remainder a conservative over-bound (Cauchy disks with factor-2 margin). Combined with (g)'s
rigorous $L_E=45$ and the $t\ge T_0$ J-decay, **$E(\tfrac14+it)\neq0$ for every $t\in\mathbb R$ is now `[twierdzenie]` with
no `[numeryka]` residue**; the single remaining hypothesis of the RH chain is the *classical* Perron/Landau validity (iv),
not a new analytic gap.

#### Complex zeros of $E(s)$ — strip-local Rouché transfer and two distinct families `[twierdzenie]` (`numerics/ch13_E_rouche_rigor.py`, `numerics/ch13_E_complexzeros.py`)

The finite-contour calculations below prove local zero transfers; they do not constitute a global zero census.
The Ramanujan-sum structural split (Remark 2.10.3) is
$$\sqrt{2\pi}\,E(s)=F(s)=\zeta\!\bigl(\tfrac32-s\bigr)+C(s),\qquad
C(s)=\sqrt{2\pi}\,E(s)-\zeta\!\bigl(\tfrac32-s\bigr),$$
Here $C(s)$ is **meromorphic**, with simple poles at $s=0$ and $s=\tfrac12$; it is not holomorphic throughout the
right half-plane. For $\rho=\tfrac32-s_0=\tfrac12-i\gamma_1$ (the conjugate of the first Riemann zero $\rho_1$), the disk
$D_r=\{s:|s-s_0|\le r\}$, $r=0.12$, $s_0=1+i\gamma_1$, lies in the common holomorphy region of $C$ and
$\zeta(\tfrac32-s)$. On $\partial D_r$:
$$\boxed{\;M=0.045826<m=0.090288,\qquad m-M=+0.044461,\;}$$
with $M=\sup_{\partial D}|C|$ a *certified* upper bound (node grid $N=384$ at dps 55 + one global Cauchy derivative
bound from the intermediate plate $R_C=0.20$, plus a 10-fold evaluation margin $\varepsilon_{\rm eval}\le1.26\cdot10^{-9}$)
and $m=\inf_{\partial D}|\zeta(\tfrac32-s)|$ a *certified* lower bound (Taylor series of the **simple** zero
$|\zeta'(\rho)|=0.793160433\neq0$ around $\rho$, $K=10$ terms plus a Cauchy-closed tail). By Rouché, $F=\sqrt{2\pi}E$ has
**exactly one zero** in $D_r$, in one-to-one (simple-to-simple) correspondence with the zero of $\zeta(\tfrac32-s)$.

**Proposition (anatomy of $C$; `numerics/ch13_C_anatomy_2026-11-26.py`).** The
perturbation $C$ admits the exact decomposition
$$C(s)=-\tfrac1{12}\,\zeta\!\bigl(\tfrac52-s\bigr)+R_2\!\bigl(\tfrac32-s\bigr)-J_{3/2}(s),\qquad
R(w)=\sum_{n\ge1}n^{-w}\bigl(\tfrac1{\Gamma^*(n)}-1\bigr)=-\tfrac1{12}\zeta(w{+}1)+R_2(w),$$
with $J_{3/2}(s):=\int_0^\infty x^{s-3/2}/\Gamma^*(x)\,dx$ analytically continued to $0<\operatorname{Re}s<\tfrac32$ (simple pole at
$s=\tfrac12$, residue $-1$, exactly cancelling the pole of $\zeta(\tfrac32-s)$), and $R_2(w)=\sum_n n^{-w}(\tfrac1{\Gamma^*(n)}-1+\tfrac1{12n})$.
The integral decays at the **exact rate $\pi$**: $|J_{3/2}(1+it)|\le4.51\,e^{-\pi|t|}$ for $|t|\ge1$ (asymptotically $\sim e^{-\pi|t|}$;
$|G_{\rm lead}(1+it)|=e^{-\pi t}/\sqrt{1+e^{-2\pi t}}<e^{-\pi t}$). Combining the Apollonius infimum
$\inf_t\operatorname{Re}\zeta(\tfrac32-it)=\zeta(3)/\zeta(3/2)=0.460139$ with a two-sided Robbins bound on $R_2$
($0<d_n<\tfrac1{96n^2}$) gives uniform `[twierdzenie]` control on $\operatorname{Re}s=1$, $|t|\ge3$:
$$\operatorname{Re}C(1+it)\le-0.03101<0,\qquad 0.03101\le|C(1+it)|\le0.22503,$$
and in the whole disk-patch $\operatorname{Re}s\in[0.88,1.12]$, $|t|\ge3$: $\operatorname{Re}C\le-0.02465<0$,
$0.02465\le|C|\le0.27731$. The measured anti-correlation $\operatorname{Corr}(|C(1+i\gamma_n)|,1/|\zeta'(\tfrac12-i\gamma_n)|)\approx-0.86$ is **not** an
exotic property of $E$: it is the *horizontal* correlation $|\zeta(\tfrac32-i\gamma_n)|\leftrightarrow|\zeta'(\tfrac12-i\gamma_n)|$ ($+0.96$) under
$x\mapsto1/x$ (correlation $|C|$ vs $|\zeta(\tfrac32-i\gamma_n)|$ is $+1.0000$ at every zero).

**Theorem (Rouché, uniform in $\lambda$; disks 1–3).** For the family $F_\lambda(s)=\zeta(\tfrac32-s)+\lambda C(s)$,
$0\le\lambda\le1$, the bound $|\lambda C(s)|\le|C(s)|\le M<m\le|\zeta(\tfrac32-s)|$ on $\partial D_r$ is *uniform* in $\lambda$, so the
zero-count $\lambda\mapsto\#\{F_\lambda=0\ \text{in}\ D_r\}$ is constant (continuous argument principle): $F_\lambda$ has **exactly one
zero in $D_r$ for every** $\lambda\in[0,1]$, and the $\lambda:0\to1$ deformation carries the (simple) zeta zero onto the (simple) $E$ zero
without loss of multiplicity or count. The same construction scales with $n$:

| $n$ | $s_0^{(n)}$ | $M$ ($\sup|C|$) | $m$ ($\inf|\zeta|$) | $m-M$ |
|---|---|---|---|---|
| 1 | $1+i\,14.134725$ | 0.045826 | 0.090288 | **+0.044461** |
| 2 | $1+i\,21.022040$ | 0.046955 | 0.054394 | +0.007439 |
| 3 | $1+i\,25.010858$ | 0.043729 | 0.123767 | +0.080038 |

All three margins are positive, proving one $E$-zero near each of the three corresponding Riemann images. This is a
**local transfer**, not evidence for a uniform inequality or a global bijection.

**Scope of the local transfer.** The three disks establish one $E$-zero near each corresponding Riemann image, with the
local zero count and simplicity inherited through Rouché. The argument-principle calculation on
$[0.25,2]\times[0,60]$ gives winding number $13$, accounting for the $13$ Riemann images with $0<\gamma_n\le60$ in
that box; it does not exclude additional zeros elsewhere. These statements are RH-neutral and are consistent with,
but neither imply nor are implied by, the non-vanishing $E(\tfrac14+it)\neq0$ of (f)–(h).

**Reflection, local census, and the second family (2026-11-27) — `numerics/ch_E_reflection_Czeros.py`.**
(1) *Reflection `[twierdzenie]`:* the **only** non-trivial functional relation of $E$ is the inherited zeta FE
$\sqrt{2\pi}E(s)=\chi(\tfrac32-s)\zeta(s-\tfrac12)+C(s)$; $E$ has **no** simple reflection $E(s)=M(s)E(1-s)$ (nor $E(s)=M(s)E(-s)$),
because the multiplier $D(s)=E(s)/E(1-s)$ is non-elementary and the pole sets $\{0,-1,-2,\dots\}$ vs $\{1,2,3,\dots\}$ are incompatible
under any elementary map. The auxiliary $C(s)$ is meromorphic, with simple poles at $s=0$ and $s=\tfrac12$; no global non-vanishing
assertion is made, and non-vanishing of $C$ is neither necessary nor sufficient for a Rouché transfer. The **only** pole of $E$ in
$\operatorname{Re}s>0$ is $s=0\ (\text{res }-1)$. (2) *Window-local census `[numeryka]`:* in
$\tfrac12<\operatorname{Re}s<2$, $0<\gamma\le200$, the calculation finds $79$ Riemann-image zeros near $1+i\gamma_n$, corresponding to the
$79$ Riemann zeros in that height range. This is not a global census and does not exclude additional zeros outside the window.
(3) *Second family:* since $\sqrt{2\pi}E(s)=\zeta_*(\tfrac32-s)-\sqrt{2\pi}\int_0^\infty\varphi_s$ and the integral is exponentially
small in the vertical direction, the Bohr–Liouville zeros of $\zeta_*$ induce another $E$-zero family accumulating toward
$\operatorname{Re}s=\tfrac32-\sigma_0=0.467380521644124\ldots$, distinct from the Riemann-image family near $\operatorname{Re}s=0.96$.
No high-height representative of this second family has been located: a poorly aligned $p=2$-only Newton seed sinks instead to a nearby
Riemann-image $\zeta_*$-zero, and simultaneous alignment remains the open rank-$\aleph_0$ min-modulus task. Thus there is no complete
$E$-bijection onto the Riemann zeros.

**(iii) The $1/|\zeta'(\rho)|$ factor is *known* statistics, not new.** $c_\rho=w(\rho/2)/\zeta'(\rho)$ faithfully encodes $\zeta'(\rho)$
through a deterministic weight but carries **no information beyond** $\zeta'$: the negative moment $S_2(T)=\sum|\zeta'|^{-2}\sim c\,T$
($c\approx0.094$, Shanks/Conrey–Ghosh), $\log|\zeta'(\rho)|$ is (near-)Gaussian (skewness $0.001$), and the lag-1 correlation
$+0.40$ is the usual zero-repulsion signature. $|\zeta'(\rho)|$ distribution is [open] at finite height (loglog scale unresolved for $\gamma\le680$).
**Sum convergence (negative):** the direct Möbius sum $\sum_j\mu(j)G(x\pi j^2)$ converges **neither** as partial sums
($S_J$ jumps $-11.6,\dots,-449$) **nor** by Abel ($S_A(\lambda)\to\sim-1/(1-\lambda)$): the object has meaning **only** through the
Mellin inverse / explicit formula $\sum_\rho c_\rho z^{-\rho/2}+(\text{smooth})$, confirming the Borel-only status below.

**Status.** Resolved (residue + full decay law), with the Möbius-sum convergence itself still Borel-only (unchanged). Tier: transport (same tier as Problem 14.41).

**(iv) Convergence of the Möbius sum: genuinely Borel/Mellin-only, with the Abel claim corrected (2026-11-14) —
`numerics/ch13_mobius_convergence.py`.** Two facts fix the
"Borel-only" status precisely.
- **The zero part $\sum_\rho c_\rho x^{-\rho/2}$ is *absolutely and uniformly* convergent** `[twierdzenie]` in every sector
  $|\arg x|\le\tfrac\pi2-\delta$: $|c_\rho x^{-\rho/2}|=|c_\rho||x|^{-1/4}e^{\gamma\theta/2}$, and the envelope
  $e^{-\pi\gamma/4}$ beats the zero density ($\sum_n e^{-\pi\gamma_n/4}\gamma_n^{-1/2}=4.0294\cdot10^{-6}$), so the total mass
  $\sum_\rho|c_\rho|\le1.51\cdot10^{-4}$, stable from $n\ge20$. The only input is the classical sub-power $1/|\zeta'(\rho)|$
  ($\max_{n\le220}=1.26$, vs $e^{\pi\gamma/4}\gtrsim10^{10}$). *(Without $e^{-\pi\gamma/4}$ there is no convergence: $\sum\gamma^{-1/2}$ diverges.)*
- **The Abel claim in the preceding Sum-convergence paragraph is corrected** `[twierdzenie]`: the Abel mean of the Mertens tail converges, not diverges:
  $A(\lambda)=\sum_n\mu(n)\lambda^n=\tfrac1{2\pi i}\int\frac{\Gamma(s)}{\zeta(s)}t^{-s}ds=-2+12(1-\lambda)+O((1-\lambda)^2)$,
  so $\lim_{\lambda\to1^-}A(\lambda)=1/\zeta(0)=-2$ (residue at $s=0$). The "$\to-1/(1-\lambda)$" quoted there is an artefact of a
  different (Mellin) reading of the $G$-weight; the zero-term contribution is suppressed by $\Gamma(\rho)\sim e^{-\pi\gamma/2}$
  (amplitude $\sim10^{-10}$). Cesàro(1) does not settle either ($\sigma_N\sim$ Mertens-weighted, $\sigma_N=2.150$ at $N=2\cdot10^5$).

**Verdict (iv).** The Möbius sum is a *doubly divergent* object — each $G(x\pi j^2)$ is itself Borel-summed (Gevrey-1), and the
outer $\sum_j\mu(j)$ with $g_0=\zeta(\tfrac12)/(2\sqrt\pi)\neq0$ is a Mertens divergence; the two regularisations
(Borel-in-component, Abel-in-index) **do not commute**. The canonical object is the Mellin inverse
$M(x)=\tfrac1{2\pi i}\int M(s)x^{-s}ds$, whose zero part $\sum_\rho c_\rho x^{-\rho/2}$ is absolutely convergent *provided* the zeros
of $\zeta$ are simple. The Perron/Landau validity of the explicit formula — meromorphy of $M(s)$ with poles
$\{\rho/2\}\cup\{0,-1,\dots\}$ on the nose of $1/\zeta(2s)$, plus the vertical ascent $M(\sigma+it)\to0$ — is **genuinely classical and
unconditional** (`[twierdzenie]`, audited 2026-11-20, `numerics/ch13_PerronLandau_audit.py`): it needs the weight decay
$\Gamma(s)^2\sim e^{-\pi|t|}$, the functional equation $|1/\zeta(\sigma+it)|\sim t^{\sigma-1/2}|1/\zeta(1-\sigma+it)|$ on the left,
the de la Vallée Poussin zero-free region on the right, and the avoid-zeros lemma on the horizontal lines — **none of which is RH**
(verified $10^{-58}$). It must *not* be phrased as "analyticity of $1/\zeta(2s)$ on $\operatorname{Re}s=\tfrac12$", which *would* be
RH. **However**, this classical step identifies the *presence and residues* of the poles at wherever they actually sit; it does
**not** *locate* them. The criterion "zeros of $\xi(2s)$ on $\operatorname{Re}s=\tfrac14 \iff$ RH" is a **tautology**, the explicit
formula is an identity valid for *arbitrary* zero locations, and $E(\tfrac14+it)\ne0$ (valid off-line as on) provides no
contradiction if a zero were off the line, because $M(x)$ has **no independent definition** to benchmark the zero part against. The
remaining gap is therefore **not** the classical vertical-growth statement (a theorem) but the **undemonstrated implication from the
explicit formula to RH**.

**Delimitation of the logical step (2026-11-20) —.** The explicit formula
$M(x)=S(x)+\sum_\rho c_\rho x^{-\rho/2}$, $S(x)$ the (RH-neutral) sum over the trivial poles and $\sum_\rho c_\rho x^{-\rho/2}$
absolutely convergent (iv), is an **identity valid for every admissible zero configuration**: the contour shift collects a residue
at $s=\rho/2$ *wherever* that pole sits and reports its amplitude $c_\rho$, but does not locate it. Therefore "zeros of $\xi(2s)$
on $\operatorname{Re}s=\tfrac14 \Leftrightarrow$ RH" is a tautology, and the only assertion the explicit formula makes about the zero set is
the biconditional
$$\text{RH}\ \Longleftrightarrow\ M(x)-S(x)=O(x^{-1/4+\varepsilon})\ \ (\forall\varepsilon>0),$$
whose two sides are the same statement by $\bigl|c_\rho x^{-\rho/2}\bigr|=|c_\rho|x^{-\operatorname{Re}\rho/2}$ and the functional-equation
symmetry $\rho\leftrightarrow1-\rho$. This biconditional carries **no** independent constraint. The four classical mechanisms by which an
explicit formula has ever located poles — Landau's oscillation theorem, Ingham's Tauberian theorem, the Chebyshev/$\psi$ sign-change,
and the Riemann–von-Mangoldt-plus-positivity bootstrap to a zero-free region — each require $M(x)$ to be a one-signed, monotone, or
arithmetically independent function of $x$, and each fails here: $M(x)$ is real but sign-oscillating, $\mu$-weighted (the Mertens sums
change sign infinitely often), defined *only* as the Mellin inverse of $M(s)=W(s)/\zeta(2s)$ (the naive sum is doubly divergent and
Abel-sums to a different object), and without a self-contained functional equation (the weight $\Phi$ breaks the reflection symmetry,
`NOTE_Phi_symmetry`). A growth bound $M(x)=O(x^{-c})$ provable by contour estimation **is** the zero-free region
$\zeta(w)\ne0$ for $\operatorname{Re}w>2c$, with $c=\tfrac14$ exactly RH, so no *independent* bound exists. *Status: the Perron/Landau input is
`[twierdzenie]` (audited); the "explicit formula $\Rightarrow$ RH" step is **not a theorem but a tautological biconditional**, and the actual
open question is the existence of an independent handle on $M(x)$ — a positive representation, a non-contour growth estimate, or a new
functional equation — none currently available and each in-principle absent (`[otwarte]`).*

#### Simplicity of the zeros (conditionality of the residue, 2026-11-20; `numerics/ch13_carrier_census.py`)

The residue formula $c_\rho=\frac{\pi^{1-\rho/2}}{4i}\Phi(\rho/2)\,\Gamma(\rho/2)^2/\zeta'(\rho)=\tfrac12\pi^{2-\rho/2}E(\rho/2)\Gamma(\rho/2)/\zeta'(\rho)$
and the pure-power form $c_\rho z^{-\rho/2}$ presuppose $\zeta'(\rho)\neq0$, i.e. **simplicity** of the zero. Simplicity of the Riemann zeros
is an **open conjecture**, not a theorem — a limitation currently carried only implicitly by the parenthetical "provided the zeros of $\zeta$
are simple" in (iv), and here made explicit. `[twierdzenie]` If $\rho$ has order $m\ge2$, then $\zeta(2s)$ has a zero of order $m$ at $\rho/2$,
$1/\zeta(2s)$ a pole of order $m$, and the zero term is not a power but
$$z^{-\rho/2}\cdot Q_{m-1}(\log z),\qquad \deg Q_{m-1}=m-1,$$
with $Q_{m-1}$ built from $w^{(j)}(\rho/2)$, $w(s)=\tfrac12\pi^{1-s}\Phi(s)\Gamma(s)^2$ (the order-$m$ Cauchy coefficient
$\tfrac1{2\pi i}\oint z^{-s}/(s-a)^m\,ds=\tfrac{(-1)^{m-1}}{(m-1)!}z^{-a}(\log z)^{m-1}$, verified to 40 digits).
**Bracket `[twierdzenie]`:** *simplicity-independent* — meromorphy, the pole location set $\{\rho/2\}$, the envelope
$e^{-\pi\gamma/4}\gamma^{-1/2}$ (it lives entirely in $w$, factorised $c_\rho=w(\rho/2)\cdot\operatorname{Res}_{s=\rho/2}[\Gamma(s)/\zeta(2s)]$),
the non-vanishing of $\Phi,\Gamma,E$, and the absolute/uniform convergence mechanism of the zero part (the envelope beats the zero density);
*simplicity-dependent* `[otwarte]` — the value $c_\rho$, the pure-power form, the numerical total mass $\le1.51\times10^{-4}$, and the sub-power
bound on $1/|\zeta'(\rho)|$. So the analytic skeleton of the Möbius carrier is unconditional, while its coefficient content is conditional on
the (open) simplicity of the Riemann zeros.

#### The criterion is multiplicity-free (2026-11-20; `numerics/ch13_simplicity_free_criterion.py`)

The RH-bearing content of the chain is **multiplicity-blind**: the simplicity conjecture enters **only** the *coefficient* value,
**never** the *location* that the criterion reads.

**`[twierdzenie]` (multiplicity-free criterion).** Write $L=\{\rho:\zeta(\rho)=0,\ 0<\operatorname{Re}\rho<1\}$ for the *location set* of
nontrivial zeros (a set — each zero once, carrying no order datum) and $\xi(2s)=s(2s-1)\pi^{-s}\Gamma(s)\zeta(2s)$ (entire). Its zero locus is
exactly $Z(\xi(2s))=\{\rho/2:\rho\in L\}$, with $\operatorname{ord}_{\rho/2}\xi(2s)=m_\rho=\operatorname{ord}_\rho\zeta$ ($\pi^{-s}\Gamma(s)$
non-vanishing, $s(2s-1)\neq0$ at $\rho/2$). Hence
$$\text{"every zero of }\xi(2s)\text{ has }\operatorname{Re}s=\tfrac14\text{"}\ \Longleftrightarrow\ \forall\rho\in L:\ \operatorname{Re}(\rho/2)=\tfrac14\ \Longleftrightarrow\ \forall\rho:\operatorname{Re}\rho=\tfrac12\ =\ \text{RH},$$
and **the order $m_\rho$ and $\zeta'(\rho)\neq0$ appear nowhere.** A multiple zero $\rho$ with $\operatorname{Re}\rho\neq\tfrac12$ still makes
$\zeta(2s)$ vanish (to order $m_\rho$) — and $1/\zeta(2s)$ have a pole of *order* $m_\rho$ — at $s=\rho/2$ with $\operatorname{Re}\neq\tfrac14$,
falsifying the criterion exactly as a simple zero would; a simple or multiple zero at $\operatorname{Re}\rho=\tfrac12$ both sit at
$\operatorname{Re}(\rho/2)=\tfrac14$. The criterion reads $\operatorname{Re}(\rho/2)$, a *location* datum, and is verbatim unchanged under
arbitrary multiplicity.

**Sharp `[twierdzenie]`.** The chain's content splits exactly as: *multiplicity-free* — meromorphy of $M(s)=w(s)/\zeta(2s)$ with pole-location
set $\{\rho/2\}\cup\{0,-1,-2,\dots\}$, the criterion above, the weight envelope $e^{-\pi\gamma/4}\gamma^{-1/2}$ (living entirely in
$w=\tfrac{\pi^{1-s}}{2i}\Phi\Gamma^2$), and the sufficient condition "the zero part $\sum_\rho(\text{coeff})x^{-\rho/2}$ is absolutely convergent
with this enveloping decay" (up to a sub-polynomial $\log^{m-1}$ factor that the envelope dominates, uniformly in $\gamma$ for each finite $m$);
*simplicity-dependent* `[otwarte]` — the residue **value** $c_\rho=\tfrac{\pi^{1-\rho/2}}{4i}\tfrac{\Phi(\rho/2)\Gamma(\rho/2)^2}{\zeta'(\rho)}$,
the pure-power form $c_\rho x^{-\rho/2}$ (vs $x^{-\rho/2}Q_{m-1}(\log x)$), and the numerical total mass $\le1.51\times10^{-4}$.
**The open simplicity conjecture does not weaken the chain's RH-bearing criterion; it weakens only its coefficient content.**

**The log-polynomial is transparent to the abscissa `[twierdzenie]`.** At order $m$ the term is $x^{-\rho/2}Q_{m-1}(\log x)$; since
$(\log x)^{m-1}=o(x^\varepsilon)$ for every $\varepsilon>0$,
$\lim_{x\to\infty}\log\bigl|x^{-\rho/2}Q_{m-1}(\log x)\bigr|/\log x=-\operatorname{Re}(\rho/2)$ exactly (the $(m-1)\log\log x$ term is
$o(\log x)$). So $\operatorname{Re}(\rho/2)$ is read from the power $x^{-\operatorname{Re}(\rho/2)}$ — a multiple pole and a simple pole at
$s=\rho/2$ share the *same* singularity location, the multiplicity changing only the log-degree, never the abscissa.

*Source:* §COV.4.

#### The sufficient condition is multiplicity-free (2026-11-20; `numerics/ch13_simplicity_free_sufficiency.py`)

The sufficient-condition half of the chain is likewise **multiplicity-blind**: it can be stated without ever naming
$\zeta'(\rho)$, yielding an **unconditional** (simplicity-free) sufficient condition.

**Exact multiple-zero term `[twierdzenie+numeryka]`.** At a zero $\rho$ of order $m$, with $a=\rho/2$, the term is
$$x^{-\rho/2}\,Q_{m-1}(\log x),\qquad Q_{m-1}(u)=\sum_{\ell=1}^{m}\frac{(-1)^{\ell-1}}{(\ell-1)!}\Bigl(\sum_{j=0}^{m-\ell}\tfrac{w^{(j)}(a)}{j!}\,A_{m-\ell-j}\Bigr)u^{\ell-1},$$
where $A_r=\tfrac{m!\,\alpha_r}{2^m\,\zeta^{(m)}(\rho)}$ with $\alpha_0=1$,
$\alpha_r=[u^r]\bigl(1+\sum_{k\ge1}\tfrac{m!\,2^k\,\zeta^{(m+k)}(\rho)}{(m+k)!\,\zeta^{(m)}(\rho)}u^k\bigr)^{-1}$ — the Laurent
coefficients of $1/\zeta(2s)$ (the $2^{-m}$ is the chain-rule factor from $2s$). The simple case is the degeneracy $m=1$:
$A_0=\tfrac1{2\zeta'(\rho)}$, $Q_0=\tfrac{w(\rho/2)}{2\zeta'(\rho)}=c_\rho$, so the scalar $c_\rho$ is the single surviving Laurent
coefficient.

**Multiplicity-free sufficient condition `[twierdzenie]`.** The assertion "the zero part is absolutely/uniformly convergent in
$|\arg x|\le\tfrac\pi2-\delta$ with the prescribed envelope $e^{-\pi\gamma/4}\gamma^{-1/2}$" can be stated using only (i) the location set
$\{\rho/2\}$, (ii) the ζ-free weight data $\{w^{(j)}(\rho/2)\}$, (iii) the orders $\{m_\rho\}$. The coefficient datum bifurcates: the
**$w$-side** $w^{(j)}(\rho/2)$ is a derivative of $w=\tfrac{\pi^{1-s}}{2i}\Phi\Gamma^2$, containing **no $\zeta$** and carrying the entire
envelope (Stirling + Bohr); the **$\zeta$-side** $A_r$ is the *only* place $\zeta^{(k)}(\rho)$ enters, and it rescales $Q$ without ever
changing the power $x^{-\operatorname{Re}(\rho/2)}$. Multiplicity does not change *where* ζ-data enters — only *how much* of it; simplicity
($m=1$) collapses the array to $A_0=1/(2\zeta')$.

**Unconditional sufficient condition `[twierdzenie]`.** IF the zeros of $\xi(2s)$ all lie on $\operatorname{Re}s=\tfrac14$ apart from the
known trivial poles, THEN $M(x)=S(x)+\sum_\rho x^{-\rho/2}Q_{m_\rho-1}(\log x)$ with a zero part absolutely and uniformly convergent in
$|\arg x|\le\tfrac\pi2-\delta$ of $w$-envelope $e^{-\pi\gamma/4}\gamma^{-1/2}$ (up to sub-polynomial $\log^{m_\rho-1}$), for arbitrary finite
multiplicities. The hypothesis is location-only; the conclusion holds for every multiplicity; the statement never names $\zeta'(\rho)$.

**Separation `[twierdzenie]`.** *Statement = location-only (unconditional)* — the sufficient condition, $\{\rho/2\}$, the $w$-envelope,
$\{w^{(j)}\}$. *Numerical value = $\zeta^{(k)}(\rho)$-dependent* — the coefficient of $u^{\ell-1}$ needs $A_r\propto 1/\zeta^{(m)}(\rho)$,
hence $\zeta^{(m)},\zeta^{(m+1)},\dots$ (conditional only for the explicit number). *Pure-power simplification = simplicity* — only $m=1$
reduces the term to $c_\rho x^{-\rho/2}$, and its numerical mass $\le1.51\times10^{-4}$ is a simple-zero census. So the open simplicity
conjecture weakens **only** the pure-power reduction and the numerical mass, never the sufficient condition's statement.

*Source:* `numerics/ch13_simplicity_free_sufficiency.py`.

---

## 14.K Bell–tree doubling: the undamped partner $\mathrm{Bel}(s)$ of $\zeta_*$, and the value/derivative wall

### Problem 14.43 (The undamped Bell tower $\mathrm{Bel}(s)$, and whether a value–derivative closure can reach $\zeta(\text{odd})$)

**New object (2026-11-29).** The unscaled reciprocal-gamma Dirichlet series is entire and has Bell-number integer reads:

$$\mathrm{Bel}(s):=\sum_{n\ge1}\frac{n^{-s}}{\Gamma(n)}=\sum_{n\ge1}\frac{n^{1-s}}{n!},\qquad \mathrm{Bel}(1-m)=\sum_{n\ge1}\frac{n^m}{n!}=e\,\mathrm{Bell}_m\quad(m\ge1).$$

It is the **undamped** partner of $\zeta_*(s)=\sum_n n^{-s}/\Gamma^*(n)$: the Stirling normalisation
$1/\Gamma^*(n)=\sqrt{2\pi}\,n^{n+1/2}e^{-n}/n!$ is exactly a damping $e^{-n}$ whose *presence* yields the rational tree tower
$M_m=\sum_n n^{n-1-m}e^{-n}/n!$ (Cayley, $\to C[2k-1]$) and whose *absence* yields the integer Bell tower $e\,\mathrm{Bell}_m$ (set
partitions). Both are the EGF pair $n^{\dots}/n!$ of the same form.

**ProductLog transform (positive, closed).** Offspring Poisson(1) moments $=\mathrm{Bell}_m$ (forward face, EGF $e^{e^u-1}$ elementary) and
progeny Borel(1) inverse moments $=M_m$ (inverse face, EGF $=\tfrac1{\pi^2}F_H(u)$ Lambert-type) are the **two faces of the one
$W$-object** $\Phi(x)=-W(-x/e)=x\,e^{\Phi-1}$; the tilt $n^{n-1}e^{-(n-1)}$ is the Galton–Watson rating (not an elementary kernel),
so the transfer is the non-linear Lagrange reversion, and $[v^m]F_H/\pi^2=(-1)^m M_m/m!$.

**Doubling lattice.** Through the *corrected* scaled-gamma duplication
$\Gamma^*(z)\Gamma^*(z+\tfrac12)=e^{1/2}(z/(z+1/2))^z\Gamma^*(2z)$ (no $\sqrt z$), the lower branch $\tfrac32-m$ doubles onto the
all-odd-integer lattice $\{3-2m\}$ — the natural $\zeta(\text{odd})$ argument lattice, whose positive branch is $\zeta(2j+1)$.

**Sharp negative (`[negatywne]`, do not retry).** The odd zetas are **derivatives** ($\zeta(2m+1)=-\psi^{(2m)}(1)/(2m)!$), never
*values* of $\Gamma/\Gamma^*$: every special value generating a tower is elementary ($\Gamma^*(n+\tfrac12)=\tfrac12\sqrt{2n+1}\,
e^{n+1/2}(n+\tfrac12)^{-(n+1/2)}(2n-1)!!/2^n$) or factorial ($1/\Gamma(n)=1/(n-1)!$). Hence no combination of value-towers
(Bell $\mathrm{Bel}$, rational tree $M_m$, elementary half-integer $\Gamma^*$) can synthesize $\zeta(3),\zeta(5),\dots$ — the value side and the
Binet/derivative side are disjoint, and the doubling bridge moves *arguments*, not *values*. This is the project's known "one order
higher" wall (K1/K2/D8) reached from the value direction.

**Open.** Does a *log-derivative* closure (Barnes $G$ / polygamma) pair the undamped Bell tower $\mathrm{Bel}$ (value side) with the
odd-zeta $\beta_n=[z^n]1/\Gamma$ (derivative side) — a value/derivative functional equation between the Bell tower and the Binet
tower? This is the one direction not ruled out.

*Source:* `numerics/ch_bell_tree_duality.py`,
`ch_values_vs_derivatives.py`, `ch_doubling_towers.py`, `ch_bell_tree_productlog.py`.

## 14.L The Fuss–Catalan / sporadic-prime layer — "do scalenia" (waves #3+#4, 2026-12-05)

Ten research subagents closed the Fuss–Catalan ($t_d(w)=d\log(1-\tfrac wd)-\log(1-w)\to-w-\log(1-w)$) arithmetic around
$E^{(d)}(m)=(d+1)P_m(d)/(D_m\,d^{m-1}(d-1)^m)$, the odd-Nemes/tree ladder $E(m)=(-1)^m(m-1)!2^mC[2m-1]$, and the
$\operatorname{num}_m=2^{m+1}O_m$ split. The results below are a *merging list* — the theorems should be folded into the
main text (Ch. 13 §13.24 / §11.15 area) on the author's "go"; the single residual is one p-adic identity.

### 14.L.1 The one residual `[otwarte]` — uniform p-adic closure

Three superficially different statements were shown to be **one mechanism** (the Nemes/tree-irregular primes drop out of
$D_m$ at their valuation drops and are *not refilled* into the numerator $O_m$), and all reduce to one identity:

1. **The sporadic (missing-prime) law** for $\operatorname{den}(P_m)$ (see 14.L.2) — its "selection rule = survivor is a
   missing odd prime with valuation 1" is verified $m\le90$, not proven for every $m$.
2. **The $p-2$ periodicity of channel-B surpluses** on $m\equiv m_0(p)\pmod{p-2}$, i.e. prove the surplus indices are
   a single AP and characterize $m_0(p)$. **[Erratum 2026-12-06, `NOTE_sporadic_channelB_2026-12-06`]** the earlier
   "only $\{23,29,31\}$ / no $p\ge37$" (from the $m\le95$ window) is **false**: the $m\le200$ exact census finds 12
   channel-B primes $\{23,29,31,41,43,53,59,67,71,101,103,109\}$, with larger $p$ entering at larger $m$
   ($m_0\approx97$–$179$). The clean $p-2$ AP holds for $p\le67$ and breaks at $101,109$ (multi-residue).
3. **The min-pf conjecture** $\min\mathrm{pf}(O_m)\to\infty$ (equivalently the numerator-event propagation never reaches
   the length-2 / $n\ge2(p-2)$ / odd-$n\ge2p+1$ acceleration).

**Residual.** The **Frobenius/Cartier no-non-acceleration identity** for the reversion of $t_\infty(w)=-w-\log(1-w)$, i.e.
for $A(u)=-\tfrac2{u^2}(u+\log(1-u))$: that numerator events $\{[u^{2m-1}]\,A(u)^{-m}\equiv0\pmod p\}$ never reach $q\ge2$.
Verified exactly for $p\le200$ and $m\le95$; **unproven in general**. A uniform proof closes 14.L.2 (sporadic law) and
$\min\mathrm{pf}(O_m)\to\infty$ *simultaneously* — one p-adic statement, three faces.

### 14.L.2 The sporadic-prime (missing-prime-set) law of $\operatorname{den}(P_m)$

**`[twierdzenie]` shell + `[numeryka]` law (`NOTE_sporadic_allm_2026-12-05`, `NOTE_sporadic_anatomy_2026-12-05`).**

$$\operatorname{den}(P_m)=\prod_{\substack{p\ \text{odd}\\ p\le2m+1\\ p\,\nmid\,D_m}}p\qquad(\text{each survivor }v_p=1),\qquad
P_m\in\mathbb Z[d]\iff\forall\,\text{odd }p\le2m+1:\ p\mid D_m.$$

Anomaly levels (missing odd primes $\le2m+1$): $19:29$, $22:31$, $27:23$, $53:43$, $58:41{\cdot}53$, $60:67{\cdot}103$,
$64:101$, $71:59{\cdot}101$, $72:109{\cdot}139$; $58,60,71,72$ are the first **double-sporadic** levels (so the former
"single sporadic" statement holds only for $m\le30$). One valuation law governs both channels: $p$ sporadic on $P_m(+1)$
$\iff v_p(\operatorname{den}[w^{2m-1}]H^{-m})>v_p(D_m)+v_p((m-1)!)$ (with $G^{-(m+1)}L$ and $m!$ for $P_m(-1)$); channel A =
missing ($v_p(D_m)=0$), channel B = surplus with spacing $p-2$ (at $m\le95$ this is $\{23,29,31\}$; the $m\le200$
census extends it to $\{23,29,31,41,43,53,59,67,71,101,103,109\}$ — `NOTE_sporadic_channelB_2026-12-06`). The composite
$6901=67\cdot103$ ($m=60$)
is a coincidence of two independent missing primes, and the sporadic set is a **fifth** divisibility layer independent of
Kummer/Nemes/Choi.

### 14.L.3 The bridge and valuation laws `[twierdzenie]`

`NOTE_Om_tree_bridge_2026-12-05`. $C[2m-1]=(-1)^m\,2\,O_m/((m-1)!D_m)$; numerator of $C[2m-1]$ is $(-1)^mO_m$ ($m\ge3$).
Valuation: $v_2=1-v_2((m-1)!)$; $v_p=v_p(O_m)-v_p(D_m)-v_p((m-1)!)$ (odd $p$). $\gcd(O_m,(m-1)!)=1$ for $m\le40$, and $O_m$
is **non-D-finite** (no recurrence of order $\le4$; infinite Borel lattice $\pm2\pi im$).

### 14.L.4 Rank bracket of the min-modulus wall `[twierdzenie]` (`NOTE_rank_bracket_2026-12-05`)

The jump is at **rank 1 → 2** (commensurable → incommensurable), not at any finite $r\to r{+}1$: rank-1 has a finite
fundamental domain (floor attained / $\inf=0$ closed via CRT/interior-disk), rank $\ge2$ is dense in $\mathbb T^r$ (floor
approached only; simultaneous Diophantine approximation of $r-1$ log-ratios, defect $\lesssim d^{-1/(r-1)}$,
gap $\lesssim d^{-2/(r-1)}$). $\{\log p\}$ are $\mathbb Q$-linearly independent by UFD (no Baker). **`[otwarte]`:** the *optimal*
controlled descent rate $c_r\,d^{-2/(r-1)}$ (the brute scan is not Dirichlet/LLL-optimal for $r\ge3$).

### 14.L.5 Hadamard dichotomy + the defect↔$C_1$ fact `[twierdzenie+numeryka]`

`NOTE_hadamard_dichotomy_2026-12-05`. The single obstruction to a Hadamard product in the scaled-Gamma family is the
log-branch monomial $s^{s+1/2}$ at $s=0$: $\Phi,E,\zeta_*$ admit one; $Y_e,Y,Y_o,\varphi=2Q-1$ do not. In $Y_o$ the two
branches cancel exactly ($C_0\,s^{1+s}=s^{1/2}e^s/\sqrt{2\pi}$), so the $-2s^2\ln s$ defect of $\varphi$ is internal to the
split. **The UV defect ($-2s^2\ln s$) and the IR Stirling-deficit constant $C_1=-\sqrt{2\pi}/3$ are independent data.**

### 14.L.6 Remaining items `[otwarte]`

- A **closed form** for $O_m$ beyond the reversion convolution (none known; $\min\mathrm{pf}(O_m)\to\infty$ is the 14.L.1 case).
- The exact **onset** of the period-4 sign transients of $P_m(\pm1)$ (19→20 for S1, 8→9 for S2) — saddle-dominance points,
  not algebraic (`NOTE_Pm_endpoint_rec_2026-12-05`).
- The **transcendence** of $\zeta_*'(\tfrac32-m)$ over the Stieltjes ring is structural (`NOTE_derivtower_field_2026-12-05`);
  the half-integer $\zeta'$ tower is the genuine closed field, and $\zeta'(\tfrac12)$ is the lone reducible value.
- **Zero inventory** of $\zeta_*$ is complete (families A/B/C, no third, no FE-mirror) — `NOTE_zetastar_zeroinventory_2026-12-05`;
  nothing new to open here, but the one-sided "no mirror" proof should be folded into §13.

*Sources:* `notes/NOTE_{sporadic_allm,sporadic_anatomy,Om_minpf,Om_tree_bridge,Pm_endpoint_rec,derivtower_field,
zetastar_zeroinventory,dfin_dinf_dichotomy,rank_bracket,hadamard_dichotomy}_2026-12-05.md`; `numerics/ch*_2026-12-05.py`.

## 14.M The wave A–F follow-ups — p-adic no-acceleration, rank-2 descent, OEIS identification (2026-12-06)

Six parallel subagents (A–F) attacked the *residual* `[otwarte]`/`[numeryka]` items left by 14.L. Everything
deterministic (exact `Fraction`/sympy for the p-adic threads; mpmath dps 60 only for the transcendence cross-checks),
no `nsimplify`/`identify`, PSLQ only with the dps-stability test and printed target coefficient, **no RH claim**.

### 14.M.1 The no-acceleration tower — L1–L4 + three documented negatives (`NOTE_noacceleration_2026-12-06`)

The single residual of 14.L.1 (the **Frobenius/Cartier no-non-acceleration identity** for
$A(u)=-\tfrac2{u^2}(u+\log(1-u))=\sum_n\tfrac2{n+2}u^n$) is now carried by four proven lemmas and three ruled-out
routes, but is **still `[otwarte]`**.

- **L1 (`[twierdzenie]`):** $C[2m-1]=-[u^{2m-1}]A(u)^{-m}$ ($m\ge2$), so (via the $O_m$ bridge) "no event"
  $\iff p\nmid O_m$, i.e. no-acceleration **is** $\min\mathrm{pf}(O_m)\to\infty$.
- **L2:** recurrence $(n-2m)g_{m,n}=-2m\sum_{j\le n}g_{m+1,j}$ from the ODE $uA'+2A=2/(1-u)$.
- **L3/L4 (`[twierdzenie]`):** the Cartier/Dwork tower $A(u)=\sum_{v\ge0}p^{-v}\tfrac2{u^2}M_{p^v}(u)$,
  $M_{p^v}=\sum_{p\nmid k}u^{p^v k}/k$, each level $p$-integral with support exactly on $n+2\equiv0\pmod{p^v}$.
  Self-similar functional equation $A=\tilde A_p+p^{-1}(u^{2p-2}A(u^p)+2u^{p-2})$ (exact).
- **Three negatives (do not retry):** (i) per-slice valuation locality is false; (ii) $X_p=S_p\tilde A_p^{-1}$
  is **not** $p$-integral (159 negative valuations at $p=5$); (iii) the level-0 correction $C$ is not
  $p$-integral, so $A\not\equiv\tilde A_p\pmod p$ — there is **no clean one-step Cartier reduction $\bmod p$**.
- **Weak form (`[numeryka]`):** truncating levels $\ge2$ never changes $v_p([u^{2m-1}]A^{-m})$ for $p=5,7,11$,
  $m<p+15$ — deep levels never decide the odd-index valuation.

**Residual `[otwarte]`:** the correct mechanism is **inter-level cancellation** between levels 0 and 1, not
support-locality. The concrete task (note §6) is an explicit level-1 component of $[u^{2m-1}]A^{-m}$ whose
$p$-adic weight is exactly compensated by $\tilde A_p^{-m}$, leaving $v_p(\cdot)=v_p$ of the $p$-free expansion.

### 14.M.2 The rank-$\ge2$ descent rate is sharp — $c_r\,d^{-2/(r-1)}$ (`NOTE_rank_optimal_rate_2026-12-06`)

`[twierdzenie]`+`[numeryka]`. The `[otwarte]` of 14.L.4 (previous $r=3$ brute scan gave suboptimal $-0.88$) is resolved:
the **exponent $-2/(r-1)$ is sharp**. Simultaneous Diophantine approximation of the $r-1$ ratios $\log p/\log2$:
Dirichlet gives defect $\sim d^{-1/(r-1)}$, gap $\sim d^{-2/(r-1)}$; Perron–Davenport (badly-approximable vectors) gives
the **same** lower order; LLL realizes but never beats (Mahler). Measured exponents $r=2\to-2.06$, $r=3\to-1.17$,
$r=4\to-0.75$ (the "$-0.88$" was a short-window artefact). **`[otwarte]`:** the *specific* vector $(\log p/\log2)_{p}$ —
see 14.N.4; the constant $c_r$ is **not** a universal number (its only clean prefactor is Dirichlet's $M_P$).

### 14.M.3 The p-adic census extended to $p\le500$ (`NOTE_numprop_extended_2026-12-06`)

`[numeryka]`. Extends `NOTE_Om_minpf_2026-12-05` ($p\le200$, $m\le95$) to **$p\le500$**, $m\le N_{\max}=4(p-2)+2$
(covering level-2 and the $n\le2p+1$ odd-event bound). Result: **0 events with $q\ge2$**, 0 odd violations
$n>2p-1$, $v_p=1$ everywhere; the lone shifted odd event remains $p=101$, $n=127$ ($m=64$). No refutation of the
no-acceleration hypothesis at the extended frontier.

### 14.M.4 $O_m$ is classical — A264150 / A260306 (`NOTE_Om_closedform_2026-12-06`)

`[twierdzenie]`. The odd part $O_m$ (leading coefficient of the Fuss–Catalan reversion in the tree limit $d\to\infty$)
is **identified** (machine-sourced OEIS, verified exactly):
$$O_m=(-1)^m\,\mathrm{A264150}(m-1)=\frac{\mathrm{A260306}(m-1)}{(-1)^{m+1}\,2^m},\qquad D_m=\mathrm{A065973}(m-1).$$
A264150 = Luschny 2015 (SGGS numerators); A260306 = Reshetnikov/Skirrow (Ramanujan $\theta$-coefficient numerators).
The identification carries the proven statements of those records (rationality, EGF $\log(\sinh f/f)$ at
$f=\mathcal G^{-1}(x)$) back onto $E(m),C[2m-1],\zeta_*(3/2-m),Y_o$. Non-D-finiteness (infinite Borel lattice
$\pm2\pi im$) stands. This **supersedes** "closed form for $O_m$" in 14.L.6 as a positive identification, but does
**not** shorten the no-acceleration proof (still 14.M.1).

### 14.M.5 The period-4 sign-transient onset of $P_m(\pm1)$ (`NOTE_Pm_onset_2026-12-06`)

`[twierdzenie]`. The `[otwarte]` onset of 14.L.6 (19→20 for S1, 8→9 for S2) is resolved by an **exact saddle at the
$2\pi i$ lattice**, not by algebra: the endpoints factor $P_m(1)=(-1)^{m+1}(m-1)!\tfrac{D_m}2 S1_m$,
$P_m(-1)=(-1)^{m-1}D_m 2^m m! S2_m$ with integer diagonals $S1_m=[w^{2m-1}]H^{-m}$,
$S2_m=[w^{2m-1}]G^{-(m+1)}L$, and the saddle-dominance (crossover where the $\pm2\pi i$ singularity overtakes the
real-axis one) gives the sharp onsets. No fitting; no new constant.

### 14.M.6 Transcendence of $\zeta_*'(\tfrac32-m)$ reduced to a named family (`NOTE_zetastar_deriv_transcendence_2026-12-06`)

`[twierdzenie]` (reduction) + `[numeryka]` (PSLQ) + `[negatywne]` (no $\zeta(\text{odd})$ collapse). The derivative
tower (Problem 14.43) reduces by two exact levers to the transcendence over
$F_0=\mathbb Q(\gamma,\ln2,\ln\pi,\pi,\zeta(3),\zeta(5),\dots)$ of the **single** family
$\{\zeta(\tfrac12+n)\}_{n\ge1}\cup\{A_n\}_{n\ge1}$ with $A_n=\tfrac{\zeta'}{\zeta}(\tfrac12+n)-\tfrac{\zeta'}{\zeta}(\tfrac12-n)$.
The half-integer values are a named open problem; the $A_n$ are further reduced in 14.N.3. No new obstacle — this is
a *cleaner statement* of the same one-order-higher wall.

*Sources:* `notes/NOTE_{noacceleration,rank_optimal_rate,numprop_extended,Om_closedform,Pm_onset,
zetastar_deriv_transcendence}_2026-12-06.md`; `numerics/ch_*_2026-12-06.py` (A–F).

## 14.N The kohorta K1–K6 — level-1 tower, $A_n$ split, Littlewood, prior-art dictionary (2026-12-06)

Six parallel subagents (K1–K6) closed the structural follow-ups to wave A–F. Same determinism/labelling rules,
**no RH claim**, nothing re-derived where prior art exists (all cited).

### 14.N.1 Two-level locality of the Frobenius tower → one positivity estimate (`NOTE_level1_tower_2026-12-06`)

`[twierdzenie]`+`[numeryka]`, residual `[otwarte]`. The no-acceleration of 14.M.1 is reduced **structurally** to one
no-cancellation estimate. **Two-level locality (`[twierdzenie]`):** for $m<p^2/2$, only levels 0 and 1 enter
$[u^{2m-1}]A^{-m}$; level-0 is $p$-integral ($v_p\ge0$); levels $\ge2$ carry $p^{-2}$ and never move the odd-index
valuation (verified $v_p(\mathrm{level}_{\le1})=v_p(\mathrm{full})$ at every probed point, incl. $p=5,m=12$ where
$p^2\mid2m+1$). Level-1 is active **iff** $m\equiv(p-1)/2\pmod p$, with contribution
$S_1=\sum_{r\ge0}(-1)^{1+rp}\binom{m+rp}{1+rp}p^{-(1+rp)}[u^{2m-1}]\epsilon_0^{-(m+1+rp)}\epsilon_1^{1+rp}$.
**Residual `[otwarte]` — REFRAMED 2026-12-06 (`NOTE_binomial_positivity_2026-12-06`):** the "$r=0$-slice" framing is
**FALSE on both clauses**. Exactly: $T_r\neq0\iff m\ge p+rp(p-1)$ (84/84), so for $m<p^2$ only $r=0$ survives (the old
claim holds only *vacuously*); and $v_p(T_r)$ is **decreasing in $r$**, so the minimum within level 1 is uniquely at
$R_{\max}=\lfloor(m-p)/(p(p-1))\rfloor$, *not* $r=0$ (e.g. $p{=}5,m{=}47$: $0,-5,-10$). The level-0 term
$S_0=[u^{m-1}]E_0^{-m}$ is a $p$-unit ($v_p=0$), while the full bracket carries $v_p=-3,-5,-9,-7$: the valuation is a
**cross-level** cancellation (the $p^{-v}$ weights at levels $\ge1$ cancelling the unit level-0 term), *not* a
within-level-1 $r=0$ event. No-acceleration itself is **unscathed** (9/9 active $(p,m)$ checked). The correct
residual is a **cross-level no-cancellation estimate** (level 0 vs level $\ge1$), still `[otwarte]`.

### 14.N.2 The EGF route — valuation of $O_m$ is literally valuation of $C[2m-1]$ (`NOTE_EGF_valuation_2026-12-06`)

`[twierdzenie]` (S1, S2) + `[negatywne]` (not a shorter route). The master-action EGF $\sum_m b_m x^m/m!=\log(\sinh f/f)$
at $f=\mathcal G^{-1}(x)$ recovers $b_m=(-1)^{m+1}2^m O_m/D_m$ in one Lagrange step, so the p-adic valuation of $O_m$ is
**identically** the valuation of $C[2m-1]$. It reclassifies (does not shortcut) the Frobenius tower: the EGF is the
Borel/Laplace dual of the same reversion, so the no-acceleration content is unchanged.

### 14.N.3 $A_n$ splits exactly into a $F_0$-digamma part and a $\{\ln p\}$ tail (`NOTE_constants_An_2026-12-06`)

`[twierdzenie]` (verified $3.4\times10^{-60}$). The antisymmetric FE log-derivative family of 14.M.6 is **not** a new
per-index constant; it splits exactly:
$$A_n=\underbrace{\psi(n+\tfrac12)-\ln(2\pi)-(-1)^n\tfrac\pi2}_{\in\ F_0}+\underbrace{2\,\tfrac{\zeta'}{\zeta}(\tfrac12+n)}_{\sim2^{-n}}\ =\
\ \text{(digamma)} \;-\; 2\!\!\sum_{m\ge2}\Lambda(m)m^{-(n+\tfrac12)}.$$
The first term carries all growth ($\ln n$, alternating $\tfrac\pi2$, $O(\tfrac1n)$ **vanishing identically** → next
$+1/(24n^2)$); the second is a convergent von-Mangoldt series whose **only** constants are $\{\ln p\}$.
**REFRAMED 2026-12-06 (`NOTE_baker_lnp_2026-12-06`):** the reduction does **not** need Baker and does **not** follow
from UFD alone. The von-Mangoldt coefficients are **algebraic, not rational**:
$2\tfrac{\zeta'}{\zeta}(n+\tfrac12)=\sum_p \alpha_p\ln p$ with $\alpha_p=\tfrac{-2}{p^{n+1/2}-1}=b_p\sqrt p+a_p\in\mathbb Q(\sqrt p)$. UFD
(Q-linear independence) is the *wrong ring* ($\mathbb Q$ vs $\mathbb Q(\sqrt p)$) and finite-only; Baker upgrades to
$\overline{\mathbb Q}$ but applies only to finite forms, while the $A_n$ tail decays only polynomially
($\ln P\,P^{-(n-1/2)}$) against a Matveev constant growing $30^{\pi(P)}$. The honest gate is **algebraic independence of
$\{\ln p\}$ (Schanuel)** — strictly harder than, and implying, Baker.

### 14.N.4 Badly-approximability of $\log p/\log2$ — named folklore, not Littlewood (`NOTE_littlewood_log_2026-12-06`)

`[twierdzenie]` (formulation + reduction + effective Baker bound) + one `[otwarte]`. The surviving `[otwarte]` of
14.M.2 is the classical **folklore** "is $\log_2 3$ a badly-approximable number?" in Schmidt
badly-approximable-linear-forms form. It is **independent of Littlewood's conjecture** (the Littlewood statement
about $\|n\alpha\|\|n\beta\|$ does not imply bounded partial quotients for $\log_2 3$), and the effective Baker bound
on linear forms in logarithms is $\sim10^{11}$ orders **too weak** to decide it today. `[otwarte]` = the specific
vector's BA property, exactly as in 14.M.2.

### 14.N.5 The sporadic law via the EGF — von Staudt–Clausen, not a shortcut (`NOTE_sporadic_EGF_2026-12-06`)

`[twierdzenie]` (mechanism) + `[negatywne]` (no proof shortening). The EGF recovers $D_m,O_m$ in one Lagrange step and
exposes the **$2m+1$ boundary + valuation-1 clause as von Staudt–Clausen on $\operatorname{den}(B_{2m})$** (the unique
denominator prime with $p-1=2m$), which $\mathcal G$'s coefficient $G_m$ cancels in its numerator. **Negative:** the
EGF is a $d\to\infty$ object, so it does **not** self-contain $\operatorname{den}(P_m)$ (the finite-$d$ survivor
selection) and does **not** expose channel B's $p-2$ periodicity (those primes have $v_p(D_m)>0$, invisible to the
smooth $\log(\sinh f/f)$ factor) — channel B stays a Cartier/Frobenius no-acceleration on $\mathcal G^{-1}$ alone
(14.M.1).

### 14.N.6 Prior-art dictionary + erratum (`NOTE_literature_A264150_2026-12-06`)

`[twierdzenie]` (provenance) + **erratum**. Reads the OEIS records `/internal` so every formula carries author+date.

- **Prior art (cite, do not claim):** parity split even-Stirling/odd-Ramanujan (Luschny, A264148, 2015); the
  master-action EGF $\log(\sinh f/f)$ (Skirrow, A260306, Sep 2026); closed forms for $\theta$-coefficients
  (Reshetnikov, A090804, 2015); asymptotics $|c(n)|\sim n!(2\pi)^{-n-1}$ + sign period-4 (Skirrow 2026);
  Lambert-W branch-symmetrization (Reshetnikov 2015, Luschny 2015); the $\theta$-median reading (Berndt Entry 48,
  Choi 1994, etc.).
- **Genuinely new (defensible `[twierdzenie]`):** the bridge $\operatorname{num}C[2m-1]=(-1)^mO_m$ and
  $C[2m-1]=(-1)^m2O_m/((m-1)!D_m)$ (no OEIS cross-link exists); the triple unification
  $E(m)=\tfrac2{\sqrt{2\pi}}\zeta_*(\tfrac32-m)=(-1)^m(m-1)!2^mC[2m-1]$; the entire p-adic/valuation layer (14.M.1).
- **Erratum `[twierdzenie]`:** $|C[2m-1]|\sim\sqrt{2/m}\,(4\pi)^{-m}$ — the intermediate lift-note claim
  "$C[2m-1]\sim m(4\pi)^{-m}$" (in `NOTE_productlog_lift_plan`, R7/P3) overstates the magnitude by $\sim m^{3/2}$
  (radius $4\pi$ correct, algebraic prefactor $m^{-1/2}$ not $m$). Equivalently $E(m)\sim(m-1)!/(2\pi)^m$, consistent
  with $E(m)$ being non-factorial. **No manuscript edit needed** — the manuscript is already correct
  (Problem 14.2 / `eq:Cnoddbose`).

*Sources:* `notes/NOTE_{level1_tower,EGF_valuation,constants_An,littlewood_log,sporadic_EGF,
literature_A264150}_2026-12-06.md`; `numerics/ch_*_2026-12-06.py` (K1–K6).

### 14.N.7 Unified residuals after this wave `[otwarte]`

- **The single no-acceleration estimate** — REFRAMED 2026-12-06 to a **cross-level** (level-0 vs level-$\ge1$)
  no-cancellation statement (14.N.1), *not* the $r=0$-slice within level 1; still the one statement closing
  $\min\mathrm{pf}(O_m)\to\infty$, the sporadic law, and channel-B periodicity at once.
- **Badly-approximability of $\log p/\log2$** (14.N.4) — the one input for the *constant* $c_r$ in 14.M.2; the single
  settling estimate is $\inf_q q\,\|q\tfrac{\log3}{\log2}\|>0$ (rank 2).
- **Algebraic independence of $\{\ln p\}$ (Schanuel)** — REFRAMED 2026-12-06 from "Baker" (14.N.3); the one input for
  the transcendence of $A_n$ and hence of $\zeta_*'(\tfrac32-m)$ (14.M.6).
- **Channel-B periodicity for every prime** (14.N.5 + erratum 14.L.1): the AP structure mod $p-2$ is clean for
  $p\le67$ but **breaks at $p=101,109$** (multi-residue); $m_0(p)$ has no clean law ($m_0/p\in[1.56,3.14]$). See §14.O.4.

---

## 14.O The follow-up wave (4 subagents) — binomial positivity, badly-approximable $\log_2 3$, channel-B census, Baker→Schanuel (2026-12-06)

Four parallel follow-ups closed the four residuals that waves A–F + kohorta K1–K6 left open; three are clean
negatives that *reframe* the residual rather than resolve it, one (#3) is a **real erratum** (the channel-B prime
set is 12 primes, not 3). Determinism/labelling rules unchanged, **no RH claim**, nothing re-derived where prior
art exists.

### 14.O.1 The $r=0$-slice positivity is FALSE — valuation is cross-level (`NOTE_binomial_positivity_2026-12-06`)

`[negatywne]` + `[twierdzenie]`. The literal claim of 14.N.1 (minimum $v_p(T_r)$ attained *only* at $r=0$) fails on
**both** clauses: (i) $T_r\neq0\iff m\ge p+rp(p-1)$ (84/84) — so for $m<p^2$ only $r=0$ survives *vacuously*;
(ii) $v_p(T_r)$ is **decreasing in $r$**, so the within-level-1 minimum is uniquely at
$R_{\max}=\lfloor(m-p)/(p(p-1))\rfloor$ (e.g. $p{=}5,m{=}47$: $0,-5,-10$; $p{=}7,m{=}52$: $-1,-8$). The level-0 term is a
$p$-unit while the full bracket carries $v_p=-3,-5,-9,-7$, so the valuation is the $p^{-v}$-weight cancellation of the
level-0 term by levels $\ge1$ — a **cross-level** (not within-level-1) estimate. No-acceleration itself is **unscathed**
(9/9 active $(p,m)$). This is the reframe already folded into 14.N.1/14.N.7.

### 14.O.2 Badly-approximable $\log_2 3$ is folklore, not UFD (`NOTE_badapprox_logp_2026-12-06`)

`[otwarte]`. UFD (Q-linear independence of $\{\log p\}$) gives **no rate**; the exponential-sum bound $c_r$ only needs
a badly-approximability estimate for the *single* vector $(\log p/\log 2)_{p=3,\dots}$, and settling rank 2 reduces to
$\inf_q q\,\|q\tfrac{\log3}{\log2}\|>0$ — exactly the folklore "is $\log_2 3$ badly approximable?" (Schmidt linear-forms
form; independent of Littlewood's conjecture). Numerics: $L(\log_2 3)=0.01773226$ ($q=190537$), $C_2=0.2029$ ($q=4296$).
An Oct-2026 $\mu(\log 2)=2$ claim (if real) is orthogonal (it constrains $2$, not $3$). This is 14.N.4/K4, unchanged.

### 14.O.3 Baker does not close $A_n$ — the gate is Schanuel over $\{\ln p\}$ (`NOTE_baker_lnp_2026-12-06`)

`[negatywne]`. The von-Mangoldt coefficients of 14.N.3 are **algebraic, not rational**:
$\alpha_p=\tfrac{-2}{p^{n+1/2}-1}=b_p\sqrt p+a_p\in\mathbb Q(\sqrt p)$, so UFD is the wrong ring and Baker's finite-only
$\overline{\mathbb Q}$-form is defeated by the polynomially-decaying tail ($\ln P\,P^{-(n-1/2)}$ vs Matveev $30^{\pi(P)}$).
The honest gate is **algebraic independence of $\{\ln p\}$ (Schanuel)** — strictly harder than, and implying, Baker.
Folded into 14.N.3/14.N.7.

### 14.O.4 Channel-B census at $m\le200$ — 12 primes, not $\{23,29,31\}$ (ERRATUM) (`NOTE_sporadic_channelB_2026-12-06`)

`[twierdzenie]` (reduction) + `[numeryka]` (exact M=200 census) + **erratum** to the "only $\{23,29,31\}$ / no $p\ge37$"
reading of 14.L.1 (a window artifact of $m\le95$). Authoritative exact-$\\mathrm{Fraction}$ census:

| $p$ | $m$-set | spacing |
|---|---|---|
| 23 | 48, 69, 90, 111, 132, 153, 174, 195 | 21 (AP, residue 6) |
| 29 | 46, 73, 100, 127, 154, 181 | 27 (AP) |
| 31 | 51, 80, 109, 138, 167, 196 | 29 (AP) |
| 41 | 97, 136, 175 | 39 (AP) |
| 43 | 135, 176 | 41 (AP) |
| 53 | 109, 160 | 51 (AP) |
| 59 | 128, 185 | 57 (AP) |
| 67 | 125, 190 | 65 (AP) |
| 71 | 162 | singleton |
| 101 | 163, **170** | **7** (multi-residue 64, 71) |
| 103 | 161 | singleton |
| 109 | 179, **199** | **20** (multi-residue 72, 92) |

Reduction: $p\in\text{channel B}\iff v_p(D_m)>0\ \wedge\ v_p(c_1)<v_p(c_g)$. The $p{-}2$ AP structure is clean for
$p\le67$ but **breaks** at $p=101,109$ (whether $[163,170]/[179,199]$ are a genuine second residue class or a single AP
with a larger first term is undecided at $m\le200$; the next expected terms 262/269 and beyond the window). $m_0(p)$ has
no clean law ($m_0/p\in[1.56,3.14]$). The deprecated modular $(v,u)$-ring path is documented as **unsound** (same-valuation
unit cancellation mod $p^K$ is unfixable in a valuation-tracking ring). Erratum propagated to `NOTE_sporadic_anatomy_2026-12-05.md`
(channel-B bullet, §3 header, §5 residual), 14.L.1, and the AGENTS.md sporadic-anatomy / unified-discovery entries.

*Sources:* `notes/NOTE_{binomial_positivity,badapprox_logp,baker_lnp,sporadic_channelB}_2026-12-06.md`;
`numerics/ch_{binomial_positivity,badapprox_logp,baker_lnp,sporadic_channelB}_2026-12-06.py`
(+ `ch_sporadic_channelB_inc_2026-12-06.py` validation; `ch_sporadic_channelB_mod_2026-12-06.py` DEPRECATED).

## 14.P Consolidated residuals — the Fuss–Catalan / sporadic-prime / p-adic layer (2026-12-06)

This section folds the four dated waves §14.L–§14.O into a single canonical statement. The p-adic/Fuss–Catalan layer
around $E(m)=(-1)^m(m-1)!\,2^mC[2m-1]$, $\operatorname{num}_m=2^{m+1}O_m$, $C[2m-1]=(-1)^m2O_m/((m-1)!D_m)$, and the
reversion polynomial $P_m(d)$ is now **fully inventoried and reduced to four open items**.

### 14.P.1 Proven inventory `[twierdzenie]` (ready to fold into Ch. 13 / Part II on "go")

1. **Cartier/Dwork tower** (14.M.1, 14.N.1): $A(u)=-\tfrac2{u^2}(u+\log(1-u))=\sum_{v\ge0}p^{-v}\tfrac2{u^2}M_{p^v}(u)$,
   each level $p$-integral with support on $n+2\equiv0\pmod{p^v}$; self-similar FE
   $A=\tilde A_p+p^{-1}(u^{2p-2}A(u^p)+2u^{p-2})$; level-1 active iff $m\equiv(p-1)/2\pmod p$.
2. **Sporadic (missing-prime-set) law** (14.L.2): $\operatorname{den}(P_m)=\prod_{\text{odd }p\le2m+1,\ p\nmid D_m}p$,
   each survivor $v_p=1$; one valuation law for both channels; composite $6901=67\cdot103$ ($m=60$) is two independent
   missing primes.
3. **Bridge + valuation laws** (14.L.3, 14.N.2): $\operatorname{num}C[2m-1]=(-1)^mO_m$ ($m\ge3$);
   $v_2=1-v_2((m-1)!)$, $v_p=v_p(O_m)-v_p(D_m)-v_p((m-1)!)$; $\gcd(O_m,(m-1)!)=1$ ($m\le40$).
4. **OEIS identification** (14.M.4, 14.N.6): $O_m=(-1)^m\text{A264150}(m-1)=\text{A260306}(m-1)/[(-1)^{m+1}2^m]$,
   $D_m=\text{A065973}(m-1)$; prior art (Luschny 2015, Skirrow 2026, Reshetnikov 2015) cited, not claimed.
5. **Endpoint diagonals** (14.M.5): $P_m(1)=(-1)^{m+1}(m-1)!\tfrac{D_m}2S1_m$, $P_m(-1)=(-1)^{m-1}D_m2^mm!S2_m$ with
   integer diagonals $S1_m=[w^{2m-1}]H^{-m}$, $S2_m=[w^{2m-1}]G^{-(m+1)}L$; period-4 sign-transient onsets are exact
   $2\pi i$-saddle points (not algebra).
6. **Rank bracket** (14.L.4, 14.M.2): the min-modulus wall jumps at rank $1\to2$; exponent $-2/(r-1)$ sharp.
7. **$A_n$ split + Schanuel gate** (14.N.3, 14.O.3): $A_n=\psi(n+\tfrac12)-\ln(2\pi)-(-1)^n\tfrac\pi2+2\tfrac{\zeta'}{\zeta}(\tfrac12+n)$;
   the tail's only constants are $\{\ln p\}$, algebraic (not rational) von-Mangoldt coefficients in $\mathbb Q(\sqrt p)$.
8. **Erratum (asymptotics)** (14.N.6): $|C[2m-1]|\sim\sqrt{2/m}\,(4\pi)^{-m}$ (not $m(4\pi)^{-m}$); the manuscript is
   already correct (Problem 14.2 / `eq:Cnoddbose`).
9. **Erratum (channel-B census)** (14.O.4; **superseded by the M=800 census 14.P.2 item 3**): 12 channel-B primes
   $\{23,29,31,41,43,53,59,67,71,101,103,109\}$ (not $\{23,29,31\}$) at $m\le200$; the M=800 census (2026-12-07) raises
   this to **45 primes $\le503$**, and the "$p{-}2$ AP clean for $p\le67$, breaks at $101,109$" reading is replaced by a
   **general multi-residuum** (union of $K(p)$ AP classes mod $p-2$, $K(p)$ up to 4).

### 14.P.2 The single unified residual list `[otwarte]`

All four of the following sit on the *same* p-adic/Diophantine/transcendence wall; closing any one does not close the
others. (The earlier "level-0 vs level-$\ge1$ cancellation" reading is now **excluded** — see item 1 — so the shared
mechanism is the *intra*-level-1 binomial/Kummer ladder and the rank-$\aleph_0$/rank-1 split of the min-modulus wall):

1. **Cross-level p-adic no-cancellation** (14.M.1/14.N.1/14.O.1; **ruled out as a mechanism 2026-12-07**, see
   `notes/NOTE_crosslevel_2026-12-07.md` + `numerics/ch_crosslevel_2026-12-07.py`). The residual for
   $A(u)=-\tfrac2{u^2}(u+\log(1-u))$ is that numerator events $\{[u^{2m-1}]A(u)^{-m}\equiv0\pmod p\}$ never reach
   $q\ge2$ (odd events $n\ge2p+1$). The **cross-level (level-0 vs level-$\ge1$) framing is now excluded**
   `[twierdzenie]`: with $[u^{2m-1}]A^{-m}=S_0+S_{\ge1}$, $S_0=[u^{2m-1}]\epsilon_0^{-m}$, the level-0 term $S_0$ is
   **$p$-integral** ($v_p(S_0)\ge0$ since $\epsilon_0$ is $p$-integral with $\epsilon_0(0)=1$), so by ultrametricity a
   $p$-integral term can never cancel a strictly-negative-valuation term: in the regime $v_p(\mathrm{full})<0$ one has
   $v_p(\mathrm{full})=v_p(S_{\ge1})$ **unconditionally**. **Correction** `[negatywne]`: "$S_0$ is a $p$-unit"
   (`NOTE_binomial_positivity`) is false — 7 of 56 active pairs have $v_p(S_0)\ge1$ (e.g. $(5,12):2$, $(7,10):1$); only
   $p$-integrality holds, which is all the argument needs. Verified `[numeryka]`: all 56 active $(p,m)$ ($p\le103$,
   active $m>p$ to 80), **0 exceptions** on all three checks. **Net:** the genuine wall narrows to **intra-level-1** (the
   binomial/Kummer ladder $r=0..R_{\max}$), *not* the level-0/$\ge1$ interface; the boxed equality is stated
   conditionally ($v_p(\mathrm{full})<0$ is numerical, from the $v_p(O_m)$-vs-$v_p(D_m)$ balance). **Closes
   $\min\mathrm{pf}(O_m)\to\infty$, the sporadic law, and channel-B periodicity simultaneously** once intra-level-1 is
   settled.
2. **Badly-approximable $\log_2 3$** (14.M.2/14.N.4/14.O.2; **closed as `[otwarte]`/reduction 2026-12-07**, see
   `notes/NOTE_badapprox_log2_3_2026-12-07.md` + `numerics/ch_badapprox_log2_3_2026-12-07.py`). This is the *single*
   input for the constant $c_r$ in the rank-$\ge2$ descent rate $c_r\,d^{-2/(r-1)}$. It **reduces cleanly** to the
   classical unnamed folklore "is $\log_2 3$ badly approximable?", i.e. $\inf_q q\|q\tfrac{\log3}{\log2}\|=L(\log_2 3)>0$
   (Schmidt sup-norm/linear-forms; bounded partial quotients via Lagrange; general rank $=$ simultaneous BA of the one
   vector $(\log p/\log2)$). Three framing facts are now **settled** `[twierdzenie]`: (a) *independent of Littlewood*
   (multiplicative, pairwise — a proof of either settles nothing here) **and** of the Oct-2026 $\mu(\log2)=2$ claim
   (different number, weaker property); (b) the **order $d^{-2/(r-1)}$ is already proven sharp** (Dirichlet upper +
   Perron–Davenport lower), so BA adds only a **positive constant $c_r$**, never a new exponent; (c) **Baker is
   $\sim10^{11}$ orders too weak *in the exponent*** ($q^{-1-C}$, $C\sim10^{11}$, vs the sharp $q^{-1}$). Constants
   reproduced to 8–10 digits: $L(\log_2 3)=0.01773226005$ ($q=190537$), $L(\log_2 5)=0.02327350819$ ($q=579001193$),
   $C_2=0.2028999968$ ($q=4296$), max partial quotient $39362$ — Khinchin-generic (geo-mean $2.621$ vs $K=2.685$),
   certifying nothing (boundedness is not finitely certifiable). **Minimal substitute hypothesis:** since the exact
   exponent $-1/(r-1)$ *is* the BA threshold, no weaker uniform bound preserves it; the weakest statement that closes
   the order (up to an $\varepsilon$-loss) with a positive constant is the **Roth-type specific-vector bound**
   $\|q\log p/\log2\|\ge c_{p,\varepsilon}q^{-1-\varepsilon}$, still open and *not* implied by Roth (algebraic-only) or
   Baker — and non-attainment alone ($\operatorname{gap}>0$ pointwise) is **free** by UFD $\mathbb Q$-linear
   independence.
3. **Channel-B periodicity + $m_0(p)$** (14.O.4; **superseded by the M=800 census 2026-12-07**, see
   `notes/NOTE_sporadic_channelB_ext_2026-12-07.md` + `numerics/ch_sporadic_channelB_ext_2026-12-07.py`).
   $p\in\text{channel B}\iff v_p(D_m)>0\wedge v_p(c_1)<v_p(c_g)$ — reduced `[twierdzenie]` to
   $v_p(c_g)<-v_p((m-1)!)\wedge v_p(c_1)<v_p(c_g)<0$. The earlier "AP mod $p-2$ holds for $p\le67$ and breaks at
   $101,109$" reading is **wrong**: $101,109$ were only the *first* $K=2$ cases of a **general multi-residuum**
   `[twierdzenie+numeryka]` — each prime's index set is a union of $K(p)$ full AP classes of period $p-2$, with $K(p)$
   reaching **4 at $p=317$**, 3 at $\{229,239,347\}$, 2 at 17 primes, 1 at 24. **Census `[numeryka]`, M=800, exact
   `Fraction`, per-class validated: 45 channel-B primes $\le503$** (not 12, not 21):
   $\{23,29,31,41,43,53,59,67,71,97,101,103,109,113,131,137,139,151,167,191,193,199,223,227,229,233,239,241,251,257,281,293,307,313,317,331,337,347,359,373,439,443,479,491,503\}$.
   So the set **is not closed** (it grows with $m$). $m_0(p)$ irregular, $m_0/p\in[1.50,3.14]$, no clean law `[otwarte]`.
   **Correction `[negatywne]`:** primes $3,5,7,11,13,17,19$ are **not** channel-A "missing" — they divide $D_m$
   *regularly* (von Staudt at $m\ge(p-1)/2$; e.g. $D_2=135=3^3\cdot5$) and simply never reach the surplus valuation, a
   mechanism distinct from channel-A "missing".
4. **Algebraic independence of $\{\ln p\}$ (Schanuel)** (14.N.3/14.O.3; **closed as
   `[otwarte]`/reduction 2026-12-07**, see `notes/NOTE_schanuel_lnp_2026-12-07.md` +
   `numerics/ch_schanuel_lnp_2026-12-07.py`). The one input for the transcendence of $\zeta_*'(\tfrac32-m)$ (Problem
   14.43) and of the $A_n$. Sharpened to a **clean split** $A_n=D_n+T_n$ with $D_n\in F_0=\mathbb Q(\gamma,\ln2,\ln\pi,
   \pi,\zeta(3),\zeta(5),\dots)$ explicit and the entire *new* content in the von-Mangoldt tail
   $T_n=2\tfrac{\zeta'}{\zeta}(n+\tfrac12)=\sum_p\alpha_p\ln p$ whose coefficients are **algebraic**,
   $\alpha_p=-2/(p^{n+1/2}-1)\in\mathbb Q(\sqrt p)$ (pairwise disjoint fields), not rational — so UFD ($\mathbb Q$) is
   the wrong ring. **Hierarchy** `[twierdzenie]`: Schanuel ⇒ Baker ⇒ UFD, with BA $\log_2 3$ a *disjoint metric* layer
   (no implication either way). **Baker is quantitatively dead** `[negatywne]`: the Matveev constant grows like
   $30^{\pi(P)}$ while the tail is only polynomial $\ln P\,P^{-(n-1/2)}$ — the scales never cross for any $n\ge1$. The
   *minimal* closure is **$H_{\min}$** `[otwarte]`: $T_n\notin F_0$ for every $n\ge1$ — equivalent to the
   $\sqrt{p_0}\mapsto-\sqrt{p_0}$ automorphism displacing $T_n$ by
   $\Delta=-4p_0^n\sqrt{p_0}\ln p_0/(p_0^{2n+1}-1)\neq0$; implied by Schanuel, *strictly weaker* than Schanuel,
   *strictly stronger* than Baker, and RH-independent. Also verified `[twierdzenie]`: the $O(1/n)$ and $O(1/n^3)$ in
   $\psi(n+\tfrac12)$ vanish identically (next $+1/(24n^2)$, $-7/(960n^4)$).

*Sources (this section):* as in §14.L–§14.O; representative scripts `numerics/ch_{noacceleration,rank_optimal_rate,
numprop_extended,Om_closedform,Pm_onset,zetastar_deriv_transcendence,level1_tower,EGF_valuation,constants_An,
littlewood_log,sporadic_EGF,literature_A264150,binomial_positivity,badapprox_logp,baker_lnp,sporadic_channelB}_2026-12-06.py`.
**2026-12-07 notes folded into items 1, 2, 3, 4**: `notes/NOTE_{crosslevel,badapprox_log2_3,schanuel_lnp}_2026-12-07.md`
+ `numerics/ch_{crosslevel,badapprox_log2_3,schanuel_lnp}_2026-12-07.py`, and for item 3
`notes/NOTE_sporadic_channelB_ext_2026-12-07.md` + `numerics/ch_sporadic_channelB_ext_2026-12-07.py` (each cited inline above).

---

## 14.Q The ProductLog two-branch / dispersion collapse — three threads (2026-12-06)

This section folds the three "Trop" threads of the ProductLog two-branch identity into one canonical statement and
records exactly which parts are theorems (ready to fold into Ch. 2/4/7 on "go") and which stay open. The master
statement is the **exact two-branch Nemes identity** in the strip $|\operatorname{Im}z|<\pi$ (`[twierdzenie+numeryka]`,
$2.7\cdot10^{-24}$ at $z=-\tfrac12$; source §1):

$$\boxed{\;-\frac{W_0(-e^{-1-z})}{1+W_0(-e^{-1-z})}=+\rho_{\rm even}(z)-\kappa(z),\qquad
-\frac{W_{-1}(-e^{-1-z})}{1+W_{-1}(-e^{-1-z})}=-\rho_{\rm even}(z)-\kappa(z)\;}$$

with the even Puiseux sector $\rho_{\rm even}(z)=\sum_{k\ge0}C[2k](2z)^{-1/2+k}$ and the odd kernel
$\kappa(z)=(G_o^{-1})'(z)=\sum_{k\ge0}C[2k+1](2z)^{k}$. The parity law is the usual one: **even = branch
antisymmetrization, odd = branch symmetrization** (already `rem:branchparity` in `article2_scaled_zeta.tex`).

### 14.Q.1 Even-sector dispersion is a genuine analytic continuation `[twierdzenie]` (Trop 1)

 / `numerics/ch_evensector_dispersion.py`. The dispersion RHS

$$\sum_{k\ge1}C[2k](2z)^{-1/2+k}=-\operatorname{Re}\Bigl[e^{-i\pi/4}\tfrac{\sqrt z}{2\pi}\int_{-\infty}^{\infty}
\frac{\ell(x)\,dx}{(\pi+i(x+z))\sqrt{\pi+ix}}\Bigr],\qquad \ell(x)=\frac{W(e^{x-1})}{1+W(e^{x-1})},$$

is **analytic on $\operatorname{Re}z>0$** (integrand poles/branch points off the real axis; tail $\ell-1\sim-x^{-1}$
absolutely integrable) and **equals the Nemes series on $|z|<2\pi$** (to $10^{-37}$). By the identity theorem it is
therefore the *unique* analytic continuation of the even series, and — crucially — that continuation is given in
**closed form** as the branch antisymmetrization,

$$\Phi_e(z)=\tfrac12\big(\tfrac{W_{-1}}{1+W_{-1}}-\tfrac{W_0}{1+W_0}\big)-(2z)^{-1/2},\qquad W_j=W_j(-e^{-1-z}).$$

**Verdict.** The **first Bernoulli-free, $\Gamma^*$-free, divergent-series-free integral representation of the even
sector** (a genuine continuation, not a re-summation). Caveat: the kernel $\ell$ is itself a Lambert-$W$ object, so
this is not an *elementary* closure. Ready to fold into [§2](02_Ye_Function.md) as a new Remark/Prop.

### 14.Q.2 Hankel transfer: convergent two-term $F_H$, restored $\Gamma^*$ weight `[twierdzenie]` (Trop 2)

 / `numerics/ch_hankel_collapsed.py` (34/34 PASS). The collapsed
Lambert kernel split $-\tfrac{W}{1+W}=\sum_n\tfrac1{\Gamma^*(n)}\tfrac{e^{-nz}}{\sqrt{2\pi n}}$ transfers
**term-by-term** through the order-0 Hankel transform (basis $\int_0^\infty e^{-nz}J_0(2\sqrt{z\zeta})dz=e^{-\zeta/n}/n$) to
a **convergent** two-term $F_H$ valid for all $\zeta\ge0$, with **no cut and no small-index divergence**:

$$F_H(\zeta)=\widetilde F_H(\zeta)+\Delta F_H(\zeta),\qquad
\widetilde F_H=\tfrac{\pi^2}{\sqrt{2\pi}}\sum_n n^{-3/2}e^{-\zeta/n},\qquad
\Delta F_H=\tfrac{\pi^2}{\sqrt{2\pi}}\sum_n\big(\tfrac1{\Gamma^*(n)}-1\big)n^{-3/2}e^{-\zeta/n}.$$

Both series converge absolutely ($n^{-3/2}$ skeleton; $n^{-5/2}$ defect since $1/\Gamma^*(n)-1=-\tfrac1{12n}+O(n^{-2})$),
and the $\Gamma^*$ weight $Y_e(-1/n)=1/\Gamma^*(n)$ is recovered **at the kernel level** (as the explicit second
summand), *not* by "evaluating $Y_e$ on its cut" (§7.4.5) and *not* by the truncated-ladder split (7.16m) that failed
with a $0.678/0.187/0.0139$ residual. Verified pointwise to $10^{-39}$ at $\zeta=0,\tfrac14,\ldots,100$.

**Scope (honest).** This closes the **$F_H$ block** of OP-7.4 (the tree/Bernoulli/$\Gamma^*$-weighted centre of
$\mathcal F=F_H+F_K$). OP-7.4 **remains open at the full-$\mathcal F$ level** on three genuinely separate residuals:
(i) the $i\le-1$ tail of the $K_i$ realisation (kernel-driven divergence of (7.13)); (ii) the median/Stokes constant of
the full-$\mathcal F$ Borel statement; (iii) the two PV cut pieces of (7.16f1), the $z=-1/k$ residue chain.

### 14.Q.3 The wall limit is a Cauchy–Plemelj tautology — closed negative `[twierdzenie+numeryka]` (Trop 3)

 / `numerics/ch_plemelj_wall.py`. Approaching the upper wall
$z=-y+i(\pi-\varepsilon)$, $\varepsilon\to0^+$: the LHS is trivial and self-referential ($-e^{-1-z}=+e^{y-1}>0$ avoids
the $W_0$ cut, so **no Sokhotski jump**); the denominators degenerate to **order-$1/2$ kernels**
($[\varepsilon+i(x-y-v)]^{-3/2}\to[i(x-y-v)]^{-3/2}$, a fractional Hilbert transform of order $1/2$, with an
$O(\varepsilon^{1/2})$ boundary layer — *not* integer-power, so polynomial Richardson cannot extrapolate it). The
boundary equation is **affine-linear** in $\ell$ and closes to $\ell(y)=\ell(y)$: it is the Sokhotski–Plemelj boundary
trace of the *already-proven* dispersion theorem, **carrying no new zeta constraint** (all arithmetic content already
resides in $\rho_{\rm even}$, $B(H)$, $\operatorname{Li}_{1/2}$). Verdict: **expected and confirmed** — a
self-reproduction identity, **not** a functional equation for $\ell$; do not pursue it as a lever on the zeros.

*Sources (this section):* (master two-branch identity + Wolfram
input), `numerics/ch_evensector_dispersion.py`, `numerics/ch_hankel_collapsed.py`,
`numerics/ch_plemelj_wall.py`; scripts `numerics/ch_{evensector_dispersion,hankel_collapsed,
plemelj_wall}_2026-12-06.py`.
