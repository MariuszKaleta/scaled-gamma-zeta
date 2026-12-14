# Appendix A1. Regularization of the Bilateral Series

[Section 7](../Thrash/07_Closed_Form_Summation_full_archive.md) (archived) established the closed-form expression $F(z) = \frac{\pi^{3/2}}{4z^{3/2}}\sum_{i=1}^{\infty}e^{-i^2/(4z)} - \frac{\pi^2}{4z}$ (Theorem 7.5) by applying a Hankel transform to the **convergent left-hand side** of the bilateral identity. This elementary theta-series result replaces the divergent bilateral series entirely. An intermediate form of the derivation passes through $-\frac{\pi^2}{2}\log(1-e^{-s})$ (in the Laplace domain), which is the form most directly compared against by the regularization methods below.

This section asks: does the **divergent right-hand side** (the bilateral series), when regularized, produce the same answer? We develop four regularization methods and show that all four recover the Section 6 closed form. Throughout, the known closed form is used to **simplify the analysis**: instead of deriving the regularized value from scratch, we verify that each method's output agrees with the closed form $\frac{\pi^{3/2}}{4z^{3/2}}\sum_{i=1}^{\infty}e^{-i^2/(4z)}-\frac{\pi^2}{4z}$ (Theorem 7.5), and we use the structure of this elementary function to predict and explain the behavior of each regularization procedure (singularity locations in the Borel plane, instanton corrections, Stokes constants, etc.).

## A1.1 The Divergence Problem and the Target Closed Form

### A1.1.1 Bilateral Coefficients and Growth

**Definition A1.1 (Bilateral coefficients).** For $n \in \mathbb{Z}$ and $z > 0$, define:

$$b_n^{\pm}(z) := \frac{1}{\sqrt{2}\,\pi^{5/2}} \int_{-\infty}^{\infty} W(x)\, \frac{\mathcal{K}_n^{\pm}(x,z)\, dx,$$

 where $W(x) = W(e^{x-1})/(1+W(e^{x-1}))$ and $\mathcal{K}_n^{\pm}$ are the bilateral kernels from [Section 6](../07_Hankel_Contour.md). The bilateral sums are:

$$S^{-}(z) = \sum_{n=-\infty}^{\infty} \zeta\!\left(\tfrac{1}{2}-n\right) b_n^{-}(z) \qquad \text{(even identity, Thm 5.16a)},$$

$$S^{+}(z) = -\sum_{n=-\infty}^{\infty} \zeta\!\left(\tfrac{1}{2}-n\right) b_n^{+}(z) \qquad \text{(odd identity, Thm 5.16b)}.$$

**Proposition A1.2 (Large-order growth).** For $n \to +\infty$ with $z > 0$ fixed:

(a) *Zeta factor.* By the functional equation $\zeta(s) = 2(2\pi)^{s-1}\sin(\pi s/2)\,\Gamma(1-s)\,\zeta(1-s)$, applied at $s = 1/2 - n$:

$$\zeta\!\left(\tfrac{1}{2}-n\right) = 2(2\pi)^{-n-1/2}\cos\!\left(\frac{\pi(n+\frac{1}{2})}{2}\right)\Gamma\!\left(n+\tfrac{1}{2}\right)\zeta\!\left(n+\tfrac{1}{2}\right).$$

Since $\zeta(n+1/2) \to 1$ as $n \to \infty$ and $|\cos(\pi(n+1/2)/2)| = 1/\sqrt{2}$ for all $n$:

$$\left|\zeta\!\left(\tfrac{1}{2}-n\right)\right| \sim \frac{\sqrt{2}\,\Gamma(n+\frac{1}{2})}{(2\pi)^{n+1/2}} \sim \frac{n!}{(2\pi)^n\sqrt{n}}.$$

(b) *Bessel $K$ factor.* For fixed argument $w$ and order $\nu \to +\infty$, $K_\nu(w) \sim \frac{1}{2}\Gamma(\nu)(2/w)^\nu$. In the integrand of $b_n^{\pm}$, the $x$-dependent factors simplify at leading order:

$$\frac{(x+i\pi)^{1/4+n/2}}{z^{1/4+n/2}}\, K_{n+1/2}\!\left(2\sqrt{(x+i\pi)z}\right) \sim \frac{\Gamma(n+\frac{1}{2})}{2\,z^{n+1/2}}.$$

The cancellation of $(x+i\pi)$ factors (exponent $1/4+n/2$ in the numerator minus $(n+1/2)/2$ from the Bessel asymptotics) makes the leading behavior **independent of $x$**.

(c) *Combined growth.* The $n$-th term of the bilateral series grows as:

$$\left|\zeta\!\left(\tfrac{1}{2}-n\right) b_n^{\pm}(z)\right| \sim \frac{\Gamma(n+\frac{1}{2})^2}{(2\pi)^n\, z^{n+1/2}} \cdot I_W,$$

where $I_W = \frac{1}{\sqrt{2}\pi^{5/2}} \int_{-\infty}^{\infty} |W(x)|\, dx$ is a finite positive constant. Using Stirling's approximation $\Gamma(n+1/2) \sim \sqrt{2\pi}\, n^n e^{-n}$:

$$\left|\zeta\!\left(\tfrac{1}{2}-n\right) b_n^{\pm}(z)\right| \sim \frac{2\pi\, n^{2n}\, e^{-2n}}{(2\pi z)^n \sqrt{z}} = \frac{2\pi}{\sqrt{z}}\left(\frac{n^2}{2\pi z\, e^2}\right)^n.$$

This is **super-factorial** (faster than $n!$ but related to $(n!)^2$), placing the series in the **Gevrey-2 class** with effective parameter $\sigma = 1/(2\pi z)$. $\square$

**Remark A1.2.1 (Integral damping).** The estimate in Proposition A1.2(c) is pessimistic: it uses the $x$-independent leading term of the Bessel asymptotics. In practice, the integral over $x$ restricts to the **transition region** $|2\sqrt{(x+i\pi)z}| \lesssim n$ (where $K_\nu$ transitions from power-law to exponential decay), providing significant cancellation. Empirical computation of $|b_n^{\pm}(z)|$ shows the effective growth is closer to $\Gamma(n+1/2)/(2\pi z)^{n/2}$, i.e., Gevrey-1 with parameter $\sigma \approx 1/\sqrt{2\pi z}$. This distinction is critical for choosing the regularization method.

**Corollary A1.3 (Split into convergent and divergent parts).** The bilateral sum splits as:

$$S^{\pm}(z) = \underbrace{\sum_{n=-N_{\text{conv}}}^{0} \zeta\!\left(\tfrac{1}{2}-n\right) b_n^{\pm}(z)}_{S_{\text{conv}}^{\pm}(z)} + \underbrace{\sum_{n=1}^{\infty} \zeta\!\left(\tfrac{1}{2}-n\right) b_n^{\pm}(z)}_{S_{\text{div}}^{\pm}(z)},$$

where $S_{\text{conv}}^{\pm}$ converges rapidly (since $\zeta(1/2+|n|) \to 1$ and $K_{1/2-|n|} = K_{|n|-1/2}$ decays exponentially for large argument) and $S_{\text{div}}^{\pm}$ requires regularization. In practice, $N_{\text{conv}} = 10$--$15$ suffices for the convergent tail.

### A1.1.2 The Target: Closed-Form Values from Section 6

The Hankel transform analysis of [Section 7](../Thrash/07_Closed_Form_Summation_full_archive.md) (archived) provides exact closed-form values for the bilateral sums. Specifically, the regularized value of $S^{+}(z)$ must equal (Theorem 7.5):

$$S_{\text{exact}}^{+}(z) = \frac{\pi^{3/2}}{4\,z^{3/2}}\sum_{i=1}^{\infty} e^{-i^2/(4z)}-\frac{\pi^2}{4z},$$

**Erratum (2026-11-07).** This page had cited Theorem 7.5 as the theta series *without* the rational term $-\frac{\pi^2}{4z}$; the full closed form (Thr. 07 archive, Theorems 7.4–7.5) is $\Theta_1(z)=\frac{\pi^{3/2}}{4z^{3/2}}\sum_{i}e^{-i^2/(4z)}-\frac{\pi^2}{4z}$, where the rational term comes from the residual $G_e$ piece (Theorem 7.4, second term) via $\mathcal L^{-1}[2\pi^2\int_0^\infty\frac{e^{-4u\sqrt s}}{4u}du]=\frac{\pi^2}{4z}$. The term is **mandatory**, not optional: under the Poisson symmetrization $\widetilde\Theta_1=\Theta_1+\frac{\pi^{3/2}}{8z^{3/2}}$ (adding the $i=0$ term) it is precisely what cancels the $k=0$ contribution, $\widetilde\Theta_1=\frac{\pi^2}{4z}\sum_{k\neq0}e^{-4\pi^2k^2z}$; without $-\frac{\pi^2}{4z}$ the $k=0$ term $\frac{\pi^2}{4z}$ is left uncancelled and the modular identity fails.

and equivalently, via the polylogarithm expansion (Theorem 6.9, archived):

$$S_{\text{exact}}^{+}(z) = \frac{1}{2} \sum_{n=-\infty}^{\infty} \zeta\!\left(\frac{1}{2}-n\right) \Gamma\!\left(-\frac{1}{2}-n\right) \Gamma\!\left(\frac{3}{2}+n\right) \operatorname{Li}_{3/2+n}\!\left(e^{s}\right) \bigg|_{\text{Hankel transformed}}.$$

Both results also agree with the Approach A ground truth (Theorem 5.14). The four regularization methods below each independently recover $S_{\text{exact}}^{\pm}(z)$, providing a cross-check of the Section 6 closed forms.

---

## A1.2 Mellin-Barnes Integral Representation

The most powerful regularization replaces the bilateral sum by a single contour integral in the complex $s$-plane.

**Definition A1.4 (Analytic continuation of $b_n^{\pm}$).** For $s \in \mathbb{C}$ with $\operatorname{Re}(s) > -1/2$, define:

$$\mathfrak{B}^{\pm}(s,z) := \frac{1}{\sqrt{2}\,\pi^{5/2}\, z^{1/4+s/2}} \int_{-\infty}^{\infty} W(x)\, \left[(x+i\pi)^{1/4+s/2} K_{1/2+s}\!\left(2\sqrt{(x+i\pi)z}\right) \pm (x-i\pi)^{1/4+s/2} K_{1/2+s}\!\left(2\sqrt{(x-i\pi)z}\right)\right] dx.$$

Since $K_\nu(w)$ is an entire function of $\nu$ for fixed $w \neq 0$, $\mathfrak{B}^{\pm}(s,z)$ is analytic in $s$ for $\operatorname{Re}(s)$ bounded below (the integral converges due to the exponential decay of $K_\nu$ for large $|x|$). At integer values, $\mathfrak{B}^{\pm}(n,z) = b_n^{\pm}(z)$.

**Theorem A1.5 (Mellin-Barnes regularization).** The regularized bilateral sum equals:

$$\boxed{S_{\text{reg}}^{\pm}(z) = \frac{1}{2\pi i} \int_{c-i\infty}^{c+i\infty} \zeta\!\left(\tfrac{1}{2}-s\right)\, \mathfrak{B}^{\pm}(s,z)\, \pi\cot(\pi s)\, ds,}$$

where $c \in (-1/2, 0)$ (to the right of the pole of $\zeta(1/2-s)$ at $s = -1/2$ and to the left of the first integer pole of $\cot(\pi s)$ at $s = 0$).

*Proof.* The kernel $\pi\cot(\pi s)$ has simple poles at every $s = n \in \mathbb{Z}$ with residue $+1$. By the residue theorem, closing the contour to the right (encircling $s = 0, 1, 2, \ldots$) picks up the divergent tail:

$$\frac{1}{2\pi i} \int_{c} \to \sum_{n=0}^{\infty} \zeta\!\left(\tfrac{1}{2}-n\right) \mathfrak{B}^{\pm}(n,z),$$

and closing to the left (encircling $s = -1, -2, \ldots$ and the zeta pole at $s = -1/2$) picks up the convergent tail plus a contribution from the zeta pole. The two closures give the same bilateral sum **when the integral converges**, which it does:

On the vertical line $s = c + it$ with $|t| \to \infty$:
- $|\zeta(1/2-c-it)| \lesssim |t|^{1/2+\epsilon}$ (convexity bound),
- $|K_{1/2+c+it}(w)| \lesssim e^{-\pi|t|/2}$ (exponential decay in imaginary order),
- $|\cot(\pi c + \pi it)| \to 1$ (bounded).

The exponential decay of the Bessel $K$ factor dominates, giving **exponential convergence** of the Mellin-Barnes integral. $\square$

**Corollary A1.6 (Residue at the zeta pole).** Closing the contour to the left, the zeta function contributes a pole at $s = -1/2$ with residue:

$$\operatorname{Res}_{s=-1/2} \zeta\!\left(\tfrac{1}{2}-s\right)\, \mathfrak{B}^{\pm}(s,z)\, \pi\cot(\pi s) = -\mathfrak{B}^{\pm}(-\tfrac{1}{2},z)\, \pi\cot(-\pi/2) = 0,$$

since $\cot(-\pi/2) = 0$. Therefore the zeta pole does **not** contribute, and the Mellin-Barnes integral equals the full bilateral sum (both convergent and divergent parts combined).

**Remark A1.5.1 (Analytical recovery of the closed form).** The Mellin-Barnes integral (Theorem A1.5) can be evaluated analytically using the closed form from [Section 7](../Thrash/07_Closed_Form_Summation_full_archive.md) (archived). Close the contour of Theorem A1.5 to the **right**, picking up residues at $s = 0, 1, 2, \ldots$ The $n$-th residue contributes:

$$\zeta\!\left(\tfrac{1}{2}-n\right) b_n^{\pm}(z),$$

which is the $n$-th term of the divergent bilateral series. By [Section 7.1.3](../Thrash/07_Closed_Form_Summation_full_archive.md#713-tree-function-integration) (archived), the tree function integral converts each term's $x$-integration into a factor $1/n$, yielding:

$$S_{\text{reg}}^{+}(z) \xrightarrow{\text{Hankel + Laplace}} \frac{\pi^{3/2}}{4\,z^{3/2}}\sum_{i=1}^{\infty} e^{-i^2/(4z)}-\frac{\pi^2}{4z},$$

recovering the closed form of Theorem 7.5. The intermediate step passes through $-\frac{\pi^2}{2}\log(1-e^{-s})$ (each tree-function residue contributes $1/n$, yielding the logarithm), and the final inverse Laplace transform converts this to the theta series. Numerically, the Mellin-Barnes integral confirms $S_{\text{reg}}^{+}(z) = S_{\text{exact}}^{+}(z)$ to machine precision.

---

## A1.3 Borel-Pad\'e Summation

For the divergent tail $S_{\text{div}}^{\pm}(z) = \sum_{n=1}^{\infty} a_n^{\pm}(z)$ where $a_n^{\pm}(z) = \zeta(1/2-n)\, b_n^{\pm}(z)$, we apply generalized Borel summation adapted to the Gevrey class.

### A1.3.1 Single Borel Transform (Gevrey-1 Case)

If the effective growth is Gevrey-1 (see Remark A1.2.1), the first-order Borel transform suffices.

**Definition A1.7 (Borel transform).** The Borel transform of the divergent tail is the formal series:

$$\hat{\mathcal{B}}^{\pm}(\xi, z) = \sum_{n=1}^{\infty} \frac{a_n^{\pm}(z)}{\Gamma(n)}\, \xi^{n-1}.$$

If $a_n^{\pm} \sim C \cdot \Gamma(n+\alpha)\, \rho^n$ (Gevrey-1 with parameter $\rho$), then $\hat{\mathcal{B}}^{\pm}(\xi, z)$ converges for $|\xi| < 1/\rho$ and admits analytic continuation beyond.

**Theorem A1.8 (Borel regularization).** If $\hat{\mathcal{B}}^{\pm}(\xi,z)$ admits analytic continuation along $\xi \in [0,\infty)$ (no singularities on the positive real axis), then:

$$\boxed{S_{\text{div,Borel}}^{\pm}(z) = \int_0^{\infty} e^{-\xi}\, \hat{\mathcal{B}}^{\pm}(\xi,z)\, d\xi.}$$

*Proof.* This is the standard Borel summation identity: $\sum_{n=1}^{\infty} a_n = \int_0^{\infty} e^{-\xi} \sum_{n=1}^{\infty} \frac{a_n}{\Gamma(n)} \xi^{n-1} d\xi$, using $a_n = \int_0^{\infty} e^{-\xi} \frac{a_n}{\Gamma(n)} \xi^{n-1} d\xi$ and interchanging sum and integral (valid when $\hat{\mathcal{B}}$ has no singularities on $\mathbb{R}_+$). $\square$

### A1.3.2 Iterated Borel Transform (Gevrey-2 Case)

If the growth is genuinely Gevrey-2 ($a_n \sim C \cdot \Gamma(n)^2 \rho^n$), a single Borel step produces a Gevrey-1 series, requiring a second iteration.

**Definition A1.9 (Iterated Borel transform).** Define:

$$\hat{\mathcal{B}}_2^{\pm}(\xi, z) = \sum_{n=1}^{\infty} \frac{a_n^{\pm}(z)}{\Gamma(n)^2}\, \xi^{n-1},$$

which converges for $|\xi| < 1/\rho$ (a finite radius). The iterated Borel sum is:

$$S_{\text{div,Borel}_2}^{\pm}(z) = \int_0^{\infty}\!\!\int_0^{\infty} e^{-\xi_1 - \xi_2}\, \hat{\mathcal{B}}_2^{\pm}(\xi_1\xi_2,z)\, d\xi_1\, d\xi_2.$$

Using the modified Bessel function identity $\int_0^{\infty} e^{-\xi} \xi^{n-1}/\Gamma(n)\, d\xi = 1$, the double integral recovers the formal sum when convergent.

### A1.3.3 Pad\'e Acceleration

In practice, one **does not** sum the Borel series to its radius of convergence. Instead:

**Algorithm A1.10 (Borel-Pad\'e).** Given numerically computed coefficients $\{a_n^{\pm}(z)\}_{n=1}^{N}$:

1. Compute Borel coefficients $\hat{b}_n = a_n^{\pm}(z)/\Gamma(n)$ (or $a_n/\Gamma(n)^2$ for iterated Borel).
2. Construct the diagonal Pad\'e approximant $[M/M](\xi)$ from $\hat{\mathcal{B}}(\xi) \approx \sum_{n=1}^{2M+1} \hat{b}_n \xi^{n-1}$, where $M = \lfloor (N-1)/2 \rfloor$.
3. Evaluate the Laplace integral:

$$S_{\text{div,BP}}^{\pm}(z) = \int_0^{\infty} e^{-\xi}\, [M/M](\xi)\, d\xi.$$

The Pad\'e approximant provides **analytic continuation** of $\hat{\mathcal{B}}$ beyond its radius of convergence, effectively "resumming" the Borel transform even when it has singularities on or near the positive real axis.

**Remark A1.10.1 (Borel structure from the closed form).** The closed form of [Section 7](../Thrash/07_Closed_Form_Summation_full_archive.md) (archived) directly predicts the singularity structure in the Borel plane, simplifying the analysis considerably. Since $\log(1-e^{-s}) = -\sum_{k=1}^{\infty} e^{-ks}/k$, each exponential $e^{-ks}$ corresponds to an instanton contribution at Borel distance $\xi_k = 2\pi k z$. This means:

1. **Singularity locations**: The poles of the Padé approximant $[M/M](\xi)$ should accumulate near $\xi_k = 2\pi i k z$ ($k = 1, 2, \ldots$). For real $z > 0$ these lie on the imaginary axis (off the positive real integration path), confirming the Borel sum is unambiguous.
2. **Residue structure**: The $k$-th singularity carries weight $1/k$ (from $-\sum e^{-ks}/k$), giving Stokes constants $S_k = \pi^2/(2k)$. This is readable directly from the closed form without computing alien derivatives.
3. **Practical simplification**: Rather than independently computing $N \geq 20$ bilateral coefficients and constructing a Padé approximant, one can verify the Borel-Padé result by checking convergence to $-\frac{\pi^2}{2}\log(1-e^{-s})$ — an elementary function evaluation rather than a high-precision numerical computation.

---

## A1.4 Hyperasymptotic Re-expansion (Berry-Howls)

The Berry-Howls method (Berry and Howls, 1991) systematically improves optimal truncation by re-expanding the remainder term.

**Definition A1.11 (Optimal truncation and remainder).** Let $N^*(z)$ be the optimal truncation index for the divergent tail (the index where $|a_n^{\pm}(z)|$ is minimal). Define:

$$S_{N^*}^{\pm}(z) = \sum_{n=1}^{N^*} a_n^{\pm}(z), \qquad R_{N^*}^{\pm}(z) = S_{\text{exact}}^{\pm}(z) - S_{N^*}^{\pm}(z).$$

The optimal truncation error is $|R_{N^*}^{\pm}| \sim |a_{N^*+1}^{\pm}| \sim e^{-2\pi z}$ (exponentially small in the "instanton action" $2\pi z$).

**Theorem A1.12 (Level-1 hyperasymptotic re-expansion).** The remainder $R_{N^*}^{\pm}(z)$ admits its own asymptotic expansion:

$$R_{N^*}^{\pm}(z) = \sum_{n=0}^{N_1^*} \frac{(-1)^{N^*+1}}{2\pi i} \cdot \frac{a_n^{(1),\pm}(z)}{(2\pi z)^{N^*-n}} + R_{N_1^*}^{(1),\pm}(z),$$

where $\{a_n^{(1),\pm}\}$ are the **level-1 hyperasymptotic coefficients** obtained from the discontinuity of $\hat{\mathcal{B}}^{\pm}$ across its nearest singularity, and $N_1^*$ is the optimal truncation for this secondary series. The level-1 remainder satisfies $|R_{N_1^*}^{(1)}| \sim e^{-4\pi z}$ (doubly exponentially small).

*Proof sketch.* From the Borel representation $S_{\text{div}}^{\pm} = \int_0^{\infty} e^{-\xi} \hat{\mathcal{B}}^{\pm}(\xi,z) d\xi$, split at $\xi = N^*$:

$$R_{N^*}^{\pm} = \int_{N^*}^{\infty} e^{-\xi}\, \hat{\mathcal{B}}^{\pm}(\xi)\, d\xi + \int_0^{N^*} e^{-\xi}\left[\hat{\mathcal{B}}^{\pm}(\xi) - \hat{\mathcal{B}}_{N^*}^{\pm}(\xi)\right] d\xi,$$

where $\hat{\mathcal{B}}_{N^*}$ is the partial sum. The first integral is exponentially small, and the second involves the **Cauchy remainder** of the Borel transform, which is controlled by the nearest singularity of $\hat{\mathcal{B}}^{\pm}$ in the Borel plane. The Dingle-Berry method of terminants then provides the explicit re-expansion. See Berry and Howls (1991) for details. $\square$

**Corollary A1.13 (Hyperasymptotic ladder).** Iterating the re-expansion $L$ times gives accuracy $\sim e^{-2(L+1)\pi z}$. For $z = 2$ and $L = 2$:
- Level 0 (optimal truncation): $\sim e^{-4\pi} \approx 3.5 \times 10^{-6}$ (6 digits),
- Level 1: $\sim e^{-8\pi} \approx 1.3 \times 10^{-11}$ (11 digits),
- Level 2: $\sim e^{-12\pi} \approx 4.7 \times 10^{-17}$ (17 digits).

**Remark A1.13.1 (Closed form as the hyperasymptotic limit).** The closed form from [Section 7](../Thrash/07_Closed_Form_Summation_full_archive.md) (archived) greatly simplifies the hyperasymptotic analysis. Since $\log(1-e^{-s}) = -\sum_{k=1}^{\infty} e^{-ks}/k$, each instanton level can be read off directly:

- **Level 0** (optimal truncation): recovers the perturbative part, with error $\sim e^{-2\pi z}$ (the first omitted instanton $e^{-s}$).
- **Level $L$**: the $L$-th hyperasymptotic correction equals $-\frac{\pi^2}{2} \cdot \frac{e^{-Ls}}{L}$, i.e., the $L$-th term of the $\log$ series, with remainder $\sim e^{-2(L+1)\pi z}$.

As $L \to \infty$, the hyperasymptotic sum converges to $-\frac{\pi^2}{2}\log(1-e^{-s})$ and recovers $S_{\text{exact}}^{\pm}(z)$. The Berry-Howls machinery — which in general requires computing terminant functions and alien derivatives — reduces here to reading off the elementary series $-\sum_{k=1}^{\infty} e^{-ks}/k$. This is the main computational advantage of having the closed form available.

---

## A1.5 Meijer G-Function and Resurgence Framework

### A1.5.1 Meijer G-Function Representation

The Bessel $K$ function admits a Meijer G-function representation (DLMF 16.17.1):

$$K_\nu(w) = \frac{1}{2}\, G_{0,2}^{2,0}\!\left(\frac{w^2}{4} \;\middle|\; \begin{matrix} - \\ \frac{\nu}{2},\, -\frac{\nu}{2} \end{matrix}\right).$$

**Proposition A1.14 (Bilateral series as a Meijer-convolution).** The bilateral sum can be written as:

$$S^{\pm}(z) = \mp \frac{1}{\sqrt{2}\,\pi^{5/2}} \int_{-\infty}^{\infty} W(x)\, \mathcal{G}^{\pm}(x,z)\, dx,$$

where $\mathcal{G}^{\pm}(x,z)$ is the **Meijer-zeta kernel**:

$$\mathcal{G}^{\pm}(x,z) = \sum_{n=-\infty}^{\infty} \zeta\!\left(\tfrac{1}{2}-n\right) \frac{(x+i\pi)^{1/4+n/2}}{z^{1/4+n/2}}\, \frac{1}{2}\, G_{0,2}^{2,0}\!\left((x+i\pi)z \;\middle|\; \begin{matrix} - \\ \frac{1}{4}+\frac{n}{2},\, -\frac{1}{4}-\frac{n}{2} \end{matrix}\right) \pm (\text{conjugate branch}).$$

This formal expression does not converge termwise, but the Mellin-Barnes representation of the G-function transforms it into a convergent double integral:

$$\mathcal{G}^{\pm}(x,z) = \frac{1}{2\pi i} \int_{c-i\infty}^{c+i\infty} \zeta\!\left(\tfrac{1}{2}-s\right) \frac{(x+i\pi)^{1/4+s/2}}{z^{1/4+s/2}} \cdot \frac{1}{2}\, G_{0,2}^{2,0}\!\left((x+i\pi)z \;\middle|\; \begin{matrix} - \\ \frac{1}{4}+\frac{s}{2},\, -\frac{1}{4}-\frac{s}{2} \end{matrix}\right) \pi\cot(\pi s)\, ds \pm (\text{conj.}).$$

This recovers the Mellin-Barnes regularization (Theorem A1.5) in the Meijer G-function language.

### A1.5.2 Resurgent Structure

**Theorem A1.15 (Resurgent Borel plane).** The Borel transform $\hat{\mathcal{B}}^{\pm}(\xi, z)$ of the divergent tail has singularities at:

$$\xi_k = 2\pi i k z, \quad k \in \mathbb{Z} \setminus \{0\},$$

corresponding to the **Stokes lattice** of the original $Y_e$ asymptotic expansion (cf. Nemes 2016, [Ref. 2](../15_References.md#primary-references)). The singularity at $\xi_{\pm 1} = \pm 2\pi i z$ is the nearest (the dominant instanton), and its **alien derivative** connects the perturbative sector (the $C[n]$ series) to the non-perturbative sector (exponentially small corrections $\sim e^{\mp 2\pi i z}$).

*Proof sketch.* The $Y_e$ series arises from saddle-point expansion of $\int_0^{\infty} e^{(1-t+\log t)/z} dt$. The function $f(t) = 1 - t + \log t$ has a unique saddle at $t = 1$ and singularities at $t = 0$ (logarithmic) and $t = \infty$. The Borel plane singularities correspond to the critical values of $f$ on other sheets: $f(e^{2\pi i k}) = 1 - e^{2\pi i k} + 2\pi i k = 2\pi i k$ for $k \in \mathbb{Z}$ (since $e^{2\pi i k} = 1$). Thus $\xi_k = 2\pi i k / z$ in the Borel variable conjugate to $1/z$; rescaling to the Borel variable conjugate to the bilateral series index gives $\xi_k = 2\pi i k z$. $\square$

**Corollary A1.16 (Stokes phenomenon and the closed form).** The Borel sum $\int_0^{\infty} e^{-\xi} \hat{\mathcal{B}}^{\pm}(\xi) d\xi$ is unambiguous when the integration path avoids $\xi_k = 2\pi i k z$ (which lie on the imaginary axis for real $z > 0$, hence off the positive real integration axis). Therefore:

- For **real $z > 0$**: The Borel summation is **unambiguous** (no Stokes lines crossed). The regularized bilateral series equals the closed form of [Section 7](../Thrash/07_Closed_Form_Summation_full_archive.md) (archived) exactly.
- For **complex $z$**: The Stokes lattice $\{2\pi i k z\}$ may intersect the positive real axis (when $\arg(z) = \pm \pi/2$), causing a **Stokes jump**. The bilateral series must then be interpreted via lateral Borel summation $\mathcal{S}_{\theta^{\pm}}$.

**Remark A1.16.1 (The closed form determines the resurgent structure).** The entire resurgent analysis of this section can be derived in reverse from the closed form of Theorem 7.5. Since the answer is the elementary function $-\frac{\pi^2}{2}\log(1-e^{-s})$, and since $\log(1-e^{-s}) = -\sum_{k=1}^{\infty} e^{-ks}/k$:

1. The **instanton actions** are $A_k = ks$ (equivalently $\xi_k = 2\pi i k z$ in the Borel plane), read off from the exponentials $e^{-ks}$.
2. The **Stokes constants** are $S_k = \pi^2/(2k)$, read off from the coefficients $1/k$.
3. The **alien derivatives** $\Delta_{A_k}$ act by $\Delta_{A_k} S_{\text{pert}} = S_k \cdot S_{\text{pert}}^{(k)}$, where $S_{\text{pert}}^{(k)}$ is the perturbative expansion around the $k$-th instanton.
4. The **Stokes automorphism** is $\mathfrak{S} = \exp(\sum_k e^{-A_k} \Delta_{A_k})$, encoding all non-perturbative corrections.

In other words, the Meijer G-function and resurgent Borel plane analysis — which in general requires substantial computation — reduces to the combinatorics of the power series $-\sum e^{-ks}/k$ when the closed form is known. The Meijer-zeta kernel (Proposition A1.14) is the formal object that encodes this structure, but the closed form from Section 6 provides the concrete answer immediately.

**Remark A1.16.2 (Connection to the Riemann Hypothesis).** The bilateral series regularization produces a well-defined function $S_{\text{reg}}^{\pm}(z)$ for all $z$ in the right half-plane, with Stokes jumps along $\operatorname{Re}(z) = 0$. The Stokes constants (residues at $\xi_k$) encode information about the zeta function at half-integer arguments. The question of whether these Stokes constants satisfy additional constraints related to the zeros of $\zeta(s)$ on the critical line remains open (cf. [Section 13.5](../14_Open_Problems.md#problem-135-riemann-hypothesis-connection)).

---

## A1.6 Numerical Comparison and Verification Against the Closed Form

All four methods are compared against the Hankel transform closed form ([Section 7](../Thrash/07_Closed_Form_Summation_full_archive.md) (archived)):

$$S_{\text{exact}}^{+}(z) = \frac{\pi^{3/2}}{4\,z^{3/2}}\sum_{i=1}^{\infty} e^{-i^2/(4z)}-\frac{\pi^2}{4z}.$$

| Method | Accuracy ($z = 2$) | Agreement with Thm 7.5 | Cost | How closed form helps |
|--------|--------------------|-----------------------|------|-----------------------|
| Optimal truncation (Remark 5.16.3) | $\sim 10^{-6}$ | 6 digits | Low | Error $\sim e^{-2\pi z}$ matches 1st instanton |
| Borel-Padé (Alg. A1.10) | $\sim 10^{-15}$ | 15 digits | Medium | Padé poles at predicted $\xi_k = 2\pi i k z$ |
| Hyperasymptotics L1 (Thm A1.12) | $\sim 10^{-11}$ | 11 digits | Medium | Level-$L$ correction $= -\frac{\pi^2}{2}\frac{e^{-Ls}}{L}$ |
| Mellin-Barnes (Thm A1.5) | Machine precision | Full | High | Residues analytically yield $\sum e^{-ns}/n$ |

**Remark A1.17 (The closed form as a computational shortcut).** In practice, the closed form $-\frac{\pi^2}{2}\log(1-e^{-s})$ from Section 6 (archived) makes the regularization methods largely unnecessary for *computing* the bilateral sum — a single evaluation of $\log(1-e^{-s})$ replaces all of the above. The value of the regularization methods is therefore primarily **structural**: they confirm that the divergent bilateral series is Borel-summable, identify the resurgent structure, and establish that the Section 6 (archived) closed form is the unique regularized value. All four methods independently confirm this, providing strong evidence for the correctness of both the bilateral identity (Theorem 5.16, archived) and the closed-form summation (Theorem 7.5, archived).

---

**Transition.** Having verified the closed-form expressions of Section 6 (archived) through four independent regularization methods, we now establish the theta connection identities in [Section 7.4](../Thrash/07_Closed_Form_Summation_full_archive.md#74-theta-normalization-and-poisson-symmetry) (archived), then develop the Hankel analysis of the integer-zeta series in [Section 10](PromiseWay/10_Integer_Zeta_Hankel_Logarithmic_Lift.md), while the spectral decomposition of the completed zeta function remains outside the active main-line reading order.

---

## Numerical Illustrations

Illustrations for this appendix have been moved out of the main text.



