# 2. The Even Extension Function $Y_e(z)$

In this section, we define the even extension function $Y_e(z)$, which is constructed from the even-indexed coefficients $C[2k]$ of the sequence introduced in [Section 1.2](01_Introduction.md#12-the-coefficient-sequence-cn). We establish its integral representations, functional relations, and its connection to the scaled inverse Gamma function.

> **Note on numbering (historical insertion).** Sections 2.4/2.5 carry non-sequential item numbering: several items numbered 2.9–2.14 appear *within* §2.4/§2.5 rather than in numeric order. Labels of the form 2.N.x are sub-items of Theorem 2.N (e.g. Definition 2.14.3, Propositions 2.14.4/2.14.5, Remarks 2.14.6/2.14.7 are sub-items of the 2.14 block), not new theorem numbers.

## 2.1 Definition and Basic Properties

### 2.1.1 The Coefficients $C[2k]$

The coefficients appearing in the expansion of $Y_e(z)$ are the even-indexed terms $C[2k]$ of the sequence $C[n]$ defined recursively in [Definition 1.1](01_Introduction.md#12-the-coefficient-sequence-cn), with the explicit formula given by [Theorem 1.2](01_Introduction.md#12-the-coefficient-sequence-cn) (the tree-function form). The Nemes 2013 transcription ([Ref. 1](15_References.md#primary-references)) is deferred — see [Remark 1.2a](01_Introduction.md#12-the-coefficient-sequence-cn).

**Proposition 2.1.1 (even–odd convolution for $C[2n]$).** The even coefficients are determined by the *odd* coefficients $C[2i+1]$ and the lower even coefficients through the closed convolution

$$\frac{C[2n]}{1+2n}=\left(\frac{3}{2}+n\right)\sum_{i=0}^{n}\frac{C[2i+1]\,C[2(n-i)]}{(1+i)\bigl(1+2(n-i)\bigr)},\qquad n\ge0.$$

The term $i=0$ is $C[1]\,C[2n]/(1{+}2n)$, so $C[2n]$ enters both sides; resolving it with $C[1]=\tfrac23$ ($1-\tfrac23(\tfrac32+n)=-\tfrac{2n}{3}$) gives the *closed* (non-circular) form

$$C[2n]=-\frac{3}{2}\cdot\frac{(1+2n)(\frac{3}{2}+n)}{n}\sum_{i=1}^{n}\frac{C[2i+1]\,C[2(n-i)]}{(1+i)\bigl(1+2(n-i)\bigr)},\qquad n\ge1,$$

i.e. $C[2n]$ is a bilinear form in the odd $\{C[3],C[5],\dots,C[2n{+}1]\}$ and the lower-even $\{C[2],C[4],\dots,C[2n{-}2]\}$. Equivalently (the "Important" cell in `Y.nb`), the factor satisfies $C[2i+1]=\sum_{j\ge0}\frac{C[2j]\Gamma(\frac12+j)(-2)^{j+1}(-1)^i}{\pi\,2^{3/2+i}\,\Gamma(i+1)}\zeta(\frac12+j-i)$, reconstructing the odd (tree-moment / $\zeta_*(\tfrac32-m)$) branch from the even (Stirling) branch and the half-zeta values — the parity coupling used throughout Ch. 11.

*Proof.* From the even/odd split of the Nemes recurrence ([Definition 1.1](01_Introduction.md#12-the-coefficient-sequence-cn)),

$$C[2n]=\frac{1+2n}{2+2n}\left(\frac{C[2n-1]}{2n}-C[n]^2/(n{+}1)-2(n{+}1)\sum_{k=1}^{n-1}\frac{C[n-k]\,C[n+k]}{(n-k+1)(n+k+1)}\right),$$

and the identity (`CNumbers.nb`, `[IN 1]`) $\tfrac{C[2k]}{1+2k}=\bigl(\tfrac32+k\bigr)\sum_{i=0}^{k}\frac{C[2i+1]C[2(k-i)]}{(1+i)(1+2(k-i))}$ combine; the latter is obtained by expanding $G_e^{-1}(z)=\sum_k\frac{C[2k](-1)^k(2z)^{1/2+k}}{(1+2k)\pi}$ ([Theorem 2.4](02_Ye_Function.md#22-integral-representations)) and matching against its odd-sector dual (the $G_e^{-1}\leftrightarrow G_o^{-1}$ reciprocity of [Remark 4.5a](04_Yo_Function.md)). Both forms are verified exactly for $n\le7$ (zero residual in exact rational arithmetic). $\square$

*Source: `Y.nb` `[IN 130/131]` (marked "Important") and `CNumbers.nb` `[IN 1/3/21]`; verified by `numerics/ch_C2k_convolution_2026-11-29.py`.*

### 2.1.2 Definition of $Y_e(z)$

**Definition 2.2.** The function $Y_e(z)$ is defined by the series:

$$Y_e(z) = \frac{1}{\sqrt{\pi}} \sum_{k=0}^{\infty} C[2k]\, \Gamma\!\left(\frac{1}{2}+k\right) (2z)^k.$$

**Theorem 2.3 (Asymptotic Character).** For large $|z|$ with $|\arg(z)| < \pi$:

$$Y_e\!\left(\frac{1}{z}\right) \sim \left(\frac{\Gamma(1+\operatorname{sgn}(\operatorname{Re}[z])\,z)\,e^{\operatorname{sgn}(\operatorname{Re}[z])\,z}}{\sqrt{2\pi}\,(\operatorname{sgn}(\operatorname{Re}[z])\,z)^{\frac{1}{2}+\operatorname{sgn}(\operatorname{Re}[z])\,z}}\right)^{\operatorname{sgn}(\operatorname{Re}[z])}.$$

More precisely, for $z > 0$:

$$Y_e\!\left(-\frac{1}{z}\right) = \frac{\sqrt{2\pi}\, z^{\frac{1}{2}+z}}{\Gamma(1+z)\,e^z} \cdot \frac{1}{1 - \Theta(-z)\,e^{2\pi i z}},$$

where $\Theta$ is the Heaviside step function, accounting for the branch structure.

*Proof Sketch.* The series $Y_e(1/z)$ is precisely the asymptotic expansion of the scaled Gamma function $\Gamma^*(z)$ (see [Definition 2.12](#261-the-scaled-gamma-function-gammaz)). This expansion originates from the saddle point method applied to the integral representation of $\Gamma(z)$, as developed systematically in Temme (1996), §3.6 ([Ref. 5](15_References.md#primary-references)). The saddle point analysis yields the function $G_e(t)$ (see [Theorem 2.4](#22-integral-representations)) and the coefficients $C[2k]$ arise from expanding the integrand around the saddle. See also Nemes (2016) ([Ref. 2](15_References.md#primary-references)) for the resurgence properties. $\square$

---

## 2.2 Integral Representations

The integral representations below originate from the saddle point method applied to the Gamma function integral. The primary reference is Temme (1996), §3.6 ([Ref. 5](15_References.md#primary-references)), where the function $G_e(t)$ and the associated asymptotic expansion are derived.

**Theorem 2.4 (Temme 1996).** For $z > 0$:

$$Y_e\!\left(-\frac{1}{z}\right) = \sqrt{2\pi z} \int_0^1 e^{-z\, G_e(t)}\, dt,$$

where $G_e(t)$ is defined by:

$$G_e(t) = 1 - \pi t \cot(\pi t) + \log(\pi t \csc(\pi t)) = \sum_{n=1}^{\infty} \frac{(1+2n)\,t^{2n}\,\zeta(2n)}{n}.$$

The function $G_e$ arises from the saddle point analysis of the Gamma function integral: the substitution $\tau = 1 + it$ transforms $\log\Gamma(z)$ into an integral whose exponent has a saddle at $t = 0$, and $G_e(t)$ is the deviation of the exponent from its saddle value. The coefficients $C[2k]$ then appear from expanding the amplitude around this saddle, yielding the asymptotic series $Y_e(z)$.

*Source.* Literature: Temme (1996), §3.6; see [Ref. 5](15_References.md#primary-references).

**Corollary 2.4.1 (Inverse series of $G_e$).** The inverse function $G_e^{-1}(z)$ (defined for $z \geq 0$ by $G_e(G_e^{-1}(z)) = z$) admits the expansion

$$G_e^{-1}(z) = \sum_{k=0}^{\infty} \frac{C[2k]\,(-1)^k\,(2z)^{\frac12+k}}{(1+2k)\,\pi}.$$

*Proof.* Substitute $x = G_e(t)$ in Theorem 2.4: $Y_e(-1/z) = \sqrt{2\pi z}\int_0^\infty e^{-zx}\,\frac{d}{dx}G_e^{-1}(x)\,dx$. Expand $G_e^{-1}(x) = \sum_{k=0}^\infty A[k]\,x^{1/2+k}$ and evaluate termwise via $\int_0^\infty e^{-zx}\,x^{\alpha}\,dx = \Gamma(1+\alpha)\,z^{-1-\alpha}$, obtaining $Y_e(-1/z) = \sqrt{2\pi}\sum_{k=0}^\infty A[k]\,\Gamma(3/2+k)\,z^{-k}$. Equate coefficients with the series $Y_e(-1/z) = \frac{1}{\sqrt{\pi}}\sum_{k=0}^\infty C[2k]\,\Gamma(1/2+k)\,(-2/z)^k$ from Definition 2.2 and solve for $A[k]$, giving $A[k] = C[2k](-1)^k 2^{1/2+k}/((1+2k)\pi)$. Collecting powers yields the stated formula. $\square$

**Corollary 2.4.1a (Spectral measure of $G_e^{-1}$ and its Laplace transform).** The increasing bijection $G_e:[0,1)\to[0,\infty)$ ([Theorem 2.4](#22-integral-representations)) endows $[0,\infty)$ with the probability measure $d\mu(x) = \tfrac{d}{dx}G_e^{-1}(x)\,dx$ (total mass $G_e^{-1}(\infty)-G_e^{-1}(0)=1$; density ~ $\tfrac1{\pi\sqrt2}x^{-1/2}$ as $x\to0^+$ and ~ $x^{-2}$ as $x\to\infty$). Its Laplace transform is closed:

$$\int_0^\infty e^{-zx}\,d\mu(x) = \int_0^1 e^{-z\,G_e(u)}\,du = \frac{1}{\sqrt{2\pi z}\,\Gamma^*(z)} = \frac{Y_e(-1/z)}{\sqrt{2\pi z}}.$$

*Proof.* The first equality is the substitution $x=G_e(u)$; the second is Theorem 2.4 divided by $\sqrt{2\pi z}$; the third uses $Y_e(-1/z)=1/\Gamma^*(z)$. Thus the derivative of the $G_e$-inverse is the spectral measure whose Laplace transform is $\sqrt{2\pi z}$-normalized $1/\Gamma^*$, i.e. $\;d\mu=\mathcal L^{-1}\big[\frac1{\sqrt{2\pi z}\,\Gamma^*(z)}\big]\,dx$; equivalently the measure is the spectral parameter of both $\Gamma^*$ and Lambert $W$ ([Corollary 2.3.1](#23-lambert-w-connections)). Since the $m$-th moment is $\int_0^\infty x^m d\mu = \infty$ for $m\ge1$ (the $x^{-2}$ fat tail), $d\mu$ has **no** power moments beyond $m=0$: this is the mechanism obstructing a plain $1/z$ series for the $K_0$-transform of $d\mu$ (see [§7.3/F2](07_Hankel_Contour.md)). $\square$

*Source: `numerics/ch02_Ge_inverse_FK_zeta.py` (mpmath, dps 40): the Laplace identity verified exactly at $z=0.5,1,2,3$.*

**Proposition 2.4.2 (Saddle-point integral for $Y_e(1/z)$).** For $z > 0$:

$$Y_e\!\left(\frac{1}{z}\right) = \sqrt{\frac{z}{2\pi}} \int_0^{\infty} e^{z(1 - t + \log t)}\, dt.$$

*Proof.* The integral is the saddle-point representation of $1/\Gamma(1+z)$ written in terms of $Y_e$. Starting from the Hankel integral for $1/\Gamma(z)$ (Whittaker and Watson 1927, §12.2), substitute $z \to 1+z$ and deform the contour to $[0,\infty)$. The substitution $t \mapsto t/z$ in the integrand produces the stated form after applying Definition 2.12 ($Y_e(1/z)=\Gamma^*(z)=\Gamma(1+z)e^z/(\sqrt{2\pi}z^{1/2+z})$). Equivalently, the integral emerges as the $t \mapsto 1/t$ dual of Theorem 2.4 under the change of variable $t \to 1/t$. $\square$

---

**Theorem 2.5 (Hankel Contour Integral).** For $z > 0$:

$$Y_e\!\left(-\frac{1}{z}\right) = -\sqrt{\frac{-z}{2\pi}} \int_{-\infty}^{0^+} e^{z(t-1-\log t)}\, dt,$$

where the integral is taken along a Hankel contour encircling the origin.

*Proof Sketch.* The Hankel integral representation of $1/\Gamma(z)$ (see Whittaker and Watson 1927, §12.22, [Ref. 9](15_References.md#additional-references)):

$$\frac{1}{\Gamma(z)} = \frac{1}{2\pi i}\int_{-\infty}^{0^+} (-t)^{-z}\, e^{-t}\, dt.$$

Applied to the saddle-point integral of Theorem 2.4, the deformation of the contour from $[0,1]$ to the Hankel contour $(-\infty, 0^+)$ is justified by the exponential decay of the integrand. The substitution $t \mapsto zt$ in the Gamma function integral and comparison with the $G_e$ representation yields the stated formula. $\square$

**Theorem 2.5a (Cauchy Integral for Coefficients).** The coefficients $C[2k]$ satisfy the Cauchy integral formula

$$C[2k] = \frac{2^k\, k!}{\Gamma(2k+1)\, 2\pi i} \oint_{|z|=1} \frac{Y_e(z)}{z^{k+1}}\, dz,$$

or equivalently, on the unit circle parametrized by $z = e^{i(x+\pi)}$:

$$C[2k] = \frac{2^k\, k!}{\Gamma(2k+1)\, 2\pi} \int_{-\pi}^{\pi} Y_e(e^{i(x+\pi)})\, e^{-i(k+1)(x+\pi)}\, e^{i(x+\pi)}\, dx
= \frac{2^k\, k!}{\Gamma(2k+1)\, 2\pi} \int_{-\pi}^{\pi} Y_e(e^{i(x+\pi)})\, e^{-ik(x+\pi)}\, dx.$$

In particular, the $n$-th derivative of $Y_e$ at the origin is

$$Y_e^{(n)}(0) = C[2n]\,\Gamma(2n+1)\,2^{-n}.$$

*Proof.* Apply Cauchy's differentiation formula $F^{(n)}(a) = \frac{n!}{2\pi i}\oint F(z)/(z-a)^{n+1}\,dz$ to $F = Y_e$ at $a = 0$. The series expansion $Y_e(z) = \frac{1}{\sqrt{\pi}}\sum_k C[2k]\Gamma(\tfrac12+k)(2z)^k$ (Definition 2.2) gives $Y_e^{(n)}(0) = C[2n]\Gamma(\tfrac12+n)2^n n!/\sqrt{\pi} = C[2n]\Gamma(2n+1)2^{-n}$, where the identity $\Gamma(\tfrac12+n) = \sqrt{\pi}\,(2n)!/(4^n n!)$ resolves the gamma factor. Solving for $C[2k]$ yields the stated formula. The contour parametrization $z = e^{i(x+\pi)}$ with $dz = ie^{i(x+\pi)}dx$ gives the integral over $[-\pi,\pi]$. $\square$

**Corollary 2.5a.1 (Integral representation of $Y_e$ via Cauchy kernel).** For $|z| < 1$:

$$Y_e(z) = \int_{-\pi}^{\pi} \frac{Y_e(e^{i(x+\pi)})\, e^{ix}}{2\pi\,(e^{ix}+z)}\, dx.$$

*Proof.* Follows from Theorem 2.5a by summing the geometric series $\sum_{k=0}^\infty C[2k]\,\Gamma(1/2+k)(2z)^k/\sqrt{\pi}$ under the Cauchy integral sign and interchanging sum and integral. $\square$

## 2.3 Lambert W Connections

These results depend only on the saddle function $G_e(t)$ from [Section 2.2](#22-integral-representations) and provide the Lambert-W kernel central to the Hankel transform chain of the archived closed-form summation route (`Thrash/07_Closed_Form_Summation_full_archive.md`).

**Corollary 2.3.1 (Kalugin--Jeffrey--Corless 2012).** The principal branch $W_0(x)$ of the Lambert W function admits the integral representation:

$$W_0(x) = \int_0^1 \log\!\left(1 + x\, e^{1-G_e(t)}\right) dt,$$

where $G_e(t)$ is the function of Theorem 2.4. Equivalently, via the substitution $u = \pi t$:

$$W_0(x) = \frac{1}{\pi}\int_0^{\pi} \ln\!\left(1 + x\,\frac{\sin u}{u}\, e^{u\cot u}\right) du.$$

*Proof.* The equivalence of the two forms follows from the identity $e^{1-G_e(t)} = \frac{\sin(\pi t)}{\pi t}\, e^{\pi t\cot(\pi t)}$, which is immediate from the definition $G_e(t) = 1 - \pi t\cot(\pi t) + \log(\pi t \csc(\pi t))$ (Theorem 2.4). The second form is Theorem 3.4, p. 821 of Kalugin, Jeffrey, and Corless (2012) ([Ref. 4](15_References.md#primary-references)). $\square$

*Source.* Literature: Kalugin--Jeffrey--Corless (2012), Theorem 3.4, "Bernstein, Pick, Poisson and related integral expressions for Lambert W"; see [Ref. 4](15_References.md#primary-references).

**Corollary 2.3.2 (Fermi--Dirac decomposition of the Lambert W kernel).** For $x \in \mathbb{R}$:

$$\frac{W(e^{x-1})}{1+W(e^{x-1})} = \int_0^1 \frac{1}{1+e^{G_e(t)-x}}\, dt.$$

That is, the Lambert W kernel decomposes as a superposition of **Fermi--Dirac distributions** parametrized by $G_e(t)$, $t \in [0,1]$.

*Proof.* Differentiate the Kalugin representation (Corollary 2.3.1) with respect to $x$:

$$W_0'(x) = \int_0^1 \frac{e^{1-G_e(t)}}{1 + x\, e^{1-G_e(t)}}\, dt.$$

Since $W_0'(x) = W_0(x)/(x(1+W_0(x)))$, we have $W_0(x)/(1+W_0(x)) = x\, W_0'(x)$. Substituting $x \to e^{x-1}$:

$$\frac{W(e^{x-1})}{1+W(e^{x-1})} = e^{x-1} \int_0^1 \frac{e^{1-G_e(t)}}{1 + e^{x-1}\, e^{1-G_e(t)}}\, dt = \int_0^1 \frac{e^{x-G_e(t)}}{1 + e^{x-G_e(t)}}\, dt = \int_0^1 \frac{1}{1+e^{G_e(t)-x}}\, dt. \quad \square$$

**Remark 2.3.3.** The Fermi--Dirac decomposition (Corollary 2.3.2) is the key identity enabling the closed-form summation of the bilateral zeta-Bessel series in the archived closed-form summation route (`Thrash/07_Closed_Form_Summation_full_archive.md`). Substituting this decomposition into the integral $F(z^2)$ (see §7.1.2 there) and interchanging the order of integration converts the $K_0$ bilateral identity into a Hankel transform pair involving $J_0$ and $K_0(\sqrt{G_e(t)})$.

**Proposition 2.3.4 (Formal polylogarithm expansion for powers of ProductLog).** For each integer $r \geq 1$, one has the formal identity

$$
\operatorname{ProductLog}(x)^r
= r(-1)^r \sum_{i=0}^{r} \operatorname{StirlingS1}(r,i)
\sum_{k=0}^{\infty}
\frac{C[2k]\\,\Gamma\!\left(\frac12+k\right)(-1)^k}
{\pi\\,2^{\frac12-k}}
\operatorname{Li}_{\frac32-i+k+r}(-ex).
$$

Equivalently, in Lambert-$W$ notation,

$$
W(x)^r
= r(-1)^r \sum_{i=0}^{r} \operatorname{StirlingS1}(r,i)
\sum_{k=0}^{\infty}
\frac{C[2k]\\,\Gamma\!\left(\frac12+k\right)(-1)^k}
{\pi\\,2^{\frac12-k}}
\operatorname{Li}_{\frac32-i+k+r}(-ex).
$$

*Proof Sketch.* Start from the classical coefficient formula for powers of Lambert $W$:

$$
W(x)^r
= r\sum_{n=r}^{\infty}
\frac{(-n)^{n-r-1}}{(n-r)!}x^n.
$$

Write

$$
\frac{n^{n-r-1}}{(n-r)!}
= \frac{1}{n^{r+1/2}\sqrt{2\pi}}\\,Y_e\!\left(-\frac{1}{n}\right)
\, n(n-1)\cdots(n-r+1),
$$

and expand the falling factorial via signed Stirling numbers of the first kind:

$$
n(n-1)\cdots(n-r+1)=\sum_{i=0}^{r} (-1)^{r-i}\operatorname{StirlingS1}(r,i)\\, n^i.
$$

This gives

$$
W(x)^r
= r(-1)^r\sum_{i=0}^{r}\operatorname{StirlingS1}(r,i)
\sum_{n=1}^{\infty}
\frac{(-ex)^n}{n^{r+3/2-i}\sqrt{2\pi}}\\,Y_e\!\left(-\frac{1}{n}\right).
$$

Now substitute the even-sector expansion

$$
Y_e\!\left(-\frac{1}{n}\right)
= \frac{1}{\sqrt{\pi}}\sum_{k=0}^{\infty} C[2k]\\,\Gamma\!\left(\frac12+k\right)
\left(-\frac{2}{n}\right)^k,
$$

and identify the resulting Dirichlet series as polylogarithms:

$$
\sum_{n=1}^{\infty}\frac{(-ex)^n}{n^{\frac32-i+k+r}}
=\operatorname{Li}_{\frac32-i+k+r}(-ex).
$$

This yields the stated formal expansion. $\square$

---

## 2.4 Mellin Transform Representation via Ramanujan's Master Theorem

The integral representation of $Y_e$ in terms of the Lambert W function follows from expressing the power series of $W$ through $Y_e$, and then applying the Ramanujan master theorem (or, equivalently, the Mellin inversion formula). Using the Lambert-W kernel established in Section 2.3, the Mellin transform can be evaluated explicitly via Ramanujan's Master Theorem.

### 2.4.1 Lambert W Series in Terms of $Y_e$

**Proposition 2.9.** The Lambert W function has the power series:

$$W\!\left(\frac{x}{e}\right) = -\sum_{n=1}^{\infty} \frac{(-x)^n}{n^{3/2}\,\sqrt{2\pi}}\, Y_e\!\left(-\frac{1}{n}\right).$$

*Proof.* The Lagrange inversion theorem applied to $We^W = x$ gives the classical expansion (see Corless et al. 1996):

$$W(x) = \sum_{n=1}^{\infty} \frac{(-n)^{n-1}}{n!}\, x^n.$$

Substituting $x \to x/e$: $W(x/e) = \sum_{n=1}^{\infty} (-n)^{n-1}\, x^n / (n!\, e^n)$. Now rewrite the coefficient using Stirling's formula. Since $n! = \Gamma(n+1)$ and $\Gamma^*(n) = \Gamma(n+1)\,e^n / (\sqrt{2\pi}\, n^{n+1/2})$ ([Definition 2.12](#261-the-scaled-gamma-function-gammaz)):

$$\frac{(-n)^{n-1}}{n!\,e^n} = \frac{(-1)^{n-1}\,n^{n-1}}{n!\,e^n} = \frac{(-1)^{n-1}\,n^{n-1}}{\sqrt{2\pi}\,n^{n+1/2}\,\Gamma^*(n)} = \frac{(-1)^{n-1}}{n^{3/2}\,\sqrt{2\pi}\,\Gamma^*(n)}.$$

Since $Y_e(-1/n) = 1/\Gamma^*(n)$ (by [Theorem 2.6](#25-functional-relations) and [Definition 2.12](#261-the-scaled-gamma-function-gammaz)), we obtain $(-n)^{n-1}/(n!\,e^n) = (-1)^{n-1}Y_e(-1/n)/(n^{3/2}\sqrt{2\pi}) = -(-1)^nY_e(-1/n)/(n^{3/2}\sqrt{2\pi})$, which gives the stated formula. $\square$

**Corollary 2.9.1 (Exact inverse of the ProductLog lift).** Let

$$
y:=W\!\left(\frac{x}{e}\right).
$$

Then the inverse map is exactly

$$
\boxed{x=e\,y\,e^y.}
$$

Equivalently, the inverse germ at the origin is

$$
x(y)=e\sum_{m=1}^{\infty}\frac{y^m}{(m-1)!}
=e y+e y^2+\frac{e}{2}y^3+\frac{e}{6}y^4+\cdots.
$$

*Proof.* If $y=W(x/e)$, then by definition of Lambert $W$ one has

$$
y e^y=\frac{x}{e}.
$$

Multiplying by $e$ gives $x=e y e^y$. Expanding $e^y$ at $y=0$ yields the series form. $\square$

**Remark 2.9.2 (Why the ProductLog inverse is exceptionally simple).** The even logarithmic lift is exactly $W(x/e)$, so its inverse is not merely a formal reversion but a closed elementary-Lambert expression. This is the model against which the odd and full logarithmic lifts should be compared: for them one still has local inverse series at $x=0$, but no single exact formula of the form $x=\text{elementary}(y,e^y)$ is presently available.

#### 2.4.1b YE cancelation: the Lambert W integral collapses to a polylog

**Lemma 2.9.4 (Laplace/Exponential form of the $Y_e$ saddle integral).** For $\operatorname{Re}(z) > 0$:

$$Y_e\!\left(\frac{1}{z}\right)=\sqrt{\frac{z}{2\pi}}\int_0^{\infty} e^{z(1-t+\log t)}\,dt, \qquad \int_0^{\infty} e^{z(1-t+\log t)}\,dt = \sqrt{\frac{2\pi}{z}}\,Y_e\!\left(\frac{1}{z}\right).$$

*Proof.* This is exactly [Proposition 2.4.2](#22-integral-representations) solved for the integral. $\square$

**Corollary 2.9.5 (ProductLog series through $Y_e$).** Substituting $x \mapsto e\,x$ in Proposition 2.9:

$$\operatorname{ProductLog}(x) = \sum_{n=1}^{\infty} Y_e\!\left(-\frac{1}{n}\right)\frac{-(-E\,x)^n}{n\,\sqrt{2\pi n}},$$

and with $x = e^s$:

$$\operatorname{ProductLog}(e^s) = \sum_{n=1}^{\infty} Y_e\!\left(-\frac{1}{n}\right)\frac{-E^{n s}\,(-E)^n}{n\,\sqrt{2\pi n}}.$$

*Proof.* Proposition 2.9 states $W(x/e) = -\sum_n (-x)^n/(n^{3/2}\sqrt{2\pi})\,Y_e(-1/n)$. Set $x \to e\,x$ on both sides and collect $\sqrt{2\pi n} = n^{1/2}\sqrt{2\pi}$. $\square$

**Theorem 2.9.6 (YE cancelation).** For $\operatorname{Re}(s) < 0$ (domain where the bilateral sum converges absolutely), one has the closed form

$$\int_0^{\infty} \operatorname{ProductLog}\!\left(e^{s+(1-t+\log t)}\right) dt = -\operatorname{PolyLog}[2,\, -E^{1+s}].$$

*Proof.* Expand the integrand with Corollary 2.9.5 using $x = e^{s+(1-t+\log t)} = E^s\,E^{1-t+\log t}$:

$$\operatorname{ProductLog}\!\left(e^{s+(1-t+\log t)}\right) = \sum_{n=1}^{\infty} Y_e\!\left(-\frac{1}{n}\right)\frac{-E^{n s}\,E^{n(1-t+\log t)}\,(-E)^n}{n\,\sqrt{2\pi n}}.$$

Integrating term by term over $t \in [0,\infty)$ and bringing $E^{ns}$ outside the integral, Lemma 2.9.4 gives $\int_0^{\infty} e^{n(1-t+\log t)}\,dt = \sqrt{2\pi/n}\,Y_e(1/n)$. Hence each term becomes

$$Y_e\!\left(-\frac{1}{n}\right)\,Y_e\!\left(\frac{1}{n}\right)\,\sqrt{\frac{2\pi}{n}}\;\frac{-E^{n s}\,(-E)^n}{n\,\sqrt{2\pi n}}.$$

Now the **cancelation** $Y_e(-1/n)\,Y_e(1/n) = 1$ is applied ([Theorem 2.6](#25-functional-relations)), so every $Y_e$ factor disappears:

$$\int_0^{\infty} \operatorname{ProductLog}\!\left(e^{s+(1-t+\log t)}\right) dt = \sum_{n=1}^{\infty} \sqrt{\frac{2\pi}{n}}\;\frac{-E^{n s}\,(-E)^n}{n\,\sqrt{2\pi n}} = \sum_{n=1}^{\infty} \frac{-E^{n s}\,(-E)^n}{n^2},$$

since $\sqrt{2\pi/n}\,\big/\,(n\sqrt{2\pi n}) = 1/n^2$. The result is $\;-\sum_{n=1}^{\infty}(-E^{1+s})^{n}/n^{2} = -\operatorname{PolyLog}[2,\,-E^{1+s}]. \quad \square$

**Remark 2.9.7 (Why this is called *YE cancelation*).** The $Y_e(-1/n)$ entering through the Lambert-W power series ([Proposition 2.9](#241-lambert-w-series-in-terms-of-y_e)) is exactly cancelled by the factor $Y_e(1/n)$ produced by the saddle-integral representation of $\int_0^{\infty}e^{n(1-t+\log t)}dt$ ([Lemma 2.9.4](#241b-ye-cancelation-the-lambert-w-integral-collapses-to-a-polylog)). The only residual input is the normalization $Y_e(z)Y_e(-z)=1$ ([Theorem 2.6](#25-functional-relations)), which is the defining reflective property of the even extension. Thus a non-trivial Lambert-W integral reduces to an elementary polylog with no reference to $Y_e$ in the final answer. This mirrors the way the kernel $Y_e$ disappears from the Mellin chain once the reflection identity is applied, and is the same mechanism underlying the bilateral ProductLog-to-polylog evaluation used elsewhere in the project.

### 2.4.1c $\Gamma^*$-cancelation: the convergent ProductLog series resums to Erf  (added 2026-11-20)

The convergent Lambert branch identity [Corollary 3.6](03_Y_Function.md#33-the-lambert-w-inversion),
$$W\!\left(-e^{-1-z}\right)=-1+\mathcal{E}(z)-G_o^{-1}(z),\qquad
\mathcal{E}(z)=\sum_{k\ge0}\frac{C[2k](2z)^{\frac12+k}}{1+2k},$$
is **not** the divergent Stirling series of [Remark 1.5a](01_Introduction.md#12-the-coefficient-sequence-cn): the divisor
$(1+2k)^{-1}$ (in place of $\Gamma(\tfrac12+k)$) and the super-exponentially decaying rational $C[2k+1]$
give the whole object a **finite radius $2\pi$** (nearest singularity of $W(-e^{-1-z})$ at $z=\pm2\pi i$),
verified pointwise to $10^{-61}$ across $z=0.5,1,1+0.5i,2,3$. Injecting the even Bose representation
$C[2k]=\frac{2^{-k}}{\sqrt\pi\,2\,\Gamma(\frac12+k)\,i}\int_0^\infty\frac{i^k y^{k-1}\Gamma^*(-iy)-(-i)^k y^{k-1}\Gamma^*(iy)}{e^{2\pi y}-1}\,dy$ ($k\ge1$) and commuting the sums collapses the whole even sector:

**Lemma 2.9.8 ($\Gamma^*$ collapse).** With $q=e^{-2\pi y}$ and the phase $\theta(y):=-\operatorname{Im}\log\Gamma^*(iy)$,
$$\frac{1}{\Gamma^*(iy)}=\sqrt{1-q}\,e^{i\theta(y)},\qquad \frac{1}{\Gamma^*(-iy)}=\sqrt{1-q}\,e^{-i\theta(y)},$$
so the Bose weight folds to a pure exponential times a pure phase,
$$\frac{\sqrt{1-q}}{e^{2\pi y}-1}\cdot\frac{1}{\Gamma^*(iy)}=q\,e^{i\theta(y)}.$$
*The amplitude $|1/\Gamma^*(iy)|=\sqrt{1-q}$ is exactly the reciprocal Bose factor* (this is the Bose reflection $\Gamma^*(iy)\Gamma^*(-iy)=1/(1-q)$ of §4.7h); only the phase $e^{i\theta}$ is non-elementary.

**Theorem 2.9.9 ($\Gamma^*$-canceled ProductLog, resummed to Erf).** Using
$\sum_k x^k/\Gamma(k+\tfrac32)=e^x\operatorname{erf}\sqrt x/\sqrt x$ and splitting out the $k=0$ term $\sqrt{2z}$,
$$W\!\left(-e^{-1-z}\right)=-1+\sqrt{2z}+E_{\rm reg}(z)-G_o^{-1}(z),\qquad
E_{\rm reg}(z)=\frac{\sqrt{2z}}{2\sqrt\pi}\int_0^\infty\frac{q}{\sqrt{1-q}\,y}
\Big[\operatorname{Im}\!\big(\Phi(izy)\,e^{-i\theta(y)}\big)+\tfrac{2}{\sqrt\pi}\sin\theta(y)\Big]dy,$$
with $\Phi(x)=e^x\operatorname{erf}\sqrt x/\sqrt x$ and $G_o^{-1}(z)=\sum_k C[2k+1](2z)^{k+1}/2(k+1)$ the **rational**
master-inverse of [§4.4c](04_Yo_Function.md#44c-saddle-parametrization-and-the-master-inverse). Verified against
`lambertw` at $z=2,3,4$ to $2.1{-}2.9\times10^{-30}$ (dps 60).

**Complex continuation (added 2026-11-20).** The $\operatorname{Im}\!\big(\Phi(izy)e^{-i\theta(y)}\big)$ form in
(2.9.9) is the **real-$z$** specialization. For complex $z$ the full antisymmetric combination is required:
$$E_{\rm reg}(z)=\frac{\sqrt{2z}}{2\sqrt\pi}\int_0^\infty\frac{q}{\sqrt{1-q}\,y}\cdot\tfrac1{2i}
\Big[\Phi(izy)\,e^{-i\theta(y)}-\Phi(-izy)\,e^{i\theta(y)}\Big]dy,$$
which is the analytic continuation of (2.9.9); the $\operatorname{Im}$-only form already fails by
$\approx0.049$ at $z=1+0.5i$. *Source: `numerics/ch02_GammaStar_inject_ProductLog_2026-11-20.py`.*

**Consequences.** (i) **$C[n]$ is completely eliminated** — both sectors are carried by elementary Erf plus the
single irreducible transcendent phase $\theta(y)$, and the rational tree residues $C[2k+1]$. (ii) **No half-integer
$\zeta$-ladder survives** in the strict sense: the $\zeta_*$-rewriting of $C[2k+1]=(-1)^k E(k+1)/(2^k k!)$
([Lemma 3.1 of the note](numerics/ch02_GammaStar_cancelation_ProductLog.py) ; the triple unification of
[Remark 5B.13.3](08_Product_Formula_F.md)) is a *removable* rewriting of a rational, not an independent zeta input —
the coverage identity (Thm 6.18) enters only if one voluntarily re-expands $G_o^{-1}$ as a $\zeta$-ladder. (iii) The
`$k=0$` term must be split out *before* interchanging (its Bose integrand is $\propto y^{-1}$). This is the same
mechanism — reflection removes the kernel from the final answer — as [Remark 2.9.7](#241b-ye-cancelation-the-lambert-w-integral-collapses-to-a-polylog), but here the residual is a *phase*, not a polylog.

*Source: `numerics/ch02_GammaStar_cancelation_ProductLog.py`.*

**Remark 2.9.10 (The tree identity is the exact exponentiation behind the cancellation; inversion vs. the Bose reflection — added 2026-11-22).** The collapse of Lemma 2.9.8–Thm 2.9.9 rests on an *exact* (not asymptotic) exponentiation. With $\Delta:=1+W_0(-e^{-1-z})$,

$$(1-\Delta)\,e^{\Delta}=e^{-z},$$

which is Theorem 1.2's Riccati ODE $(1-R)e^{R}=e^{-s^2/2}$ under $R=1+W_0(-e^{-1-s^2/2})$, $z=s^2/2$ — a **convergent** Lambert branch, in contrast to the divergent Stirling series of Remark 1.5a. Two distinct Lambert objects must be kept apart here:

- the **tree diffeomorphism** $\varphi^{-1}(z)=-W_0(-e^{-1-z})$ (so $\varphi^{-1}(1)=0.15859$), which localizes the square-root branch point of $W$ at $-e^{-1}$ (this is the map $\varphi^{-1}=-W$); and
- the **master-action** $G_e$ of [§4.4c](04_Yo_Function.md) (so $G_e^{-1}(1)=0.42565$), which localizes the $\Gamma^*$-saddle. These are *different* maps ($0.15859\neq0.42565$), and the $Y_e$-cancellation of this section sits on $G_e$, not on $\varphi$.

Correspondingly, two relations must not be conflated. The **inversion** $Y_e(1/z)\,Y_e(-1/z)=1$ is *exact* — it is the statement $Y_e(1/z)=\Gamma^*(z)$, $Y_e(-1/z)=1/\Gamma^*(z)$ of [Thm 2.6](#25-functional-relations), hence $1/Y_e[1/s]=Y_e[-1/s]=1/\Gamma^*[s]$ identically. The **Bose reflection** $\Gamma^*(z)\Gamma^*(-z)=1/(1-e^{-2\pi iz})$ (§4.7h) is the *pointwise* law of $\Gamma^*$, and it is **not** the same as the inversion: the Bose factor $1/(1-e^{-2\pi iz})$ is a genuine defect, so $\Gamma^*(z)\Gamma^*(-z)\neq1$ in general. The master chain M1a–M2 (`numerics/ch_verify_master_chain.py`) closes through the *inversion*, never through the reflection: only $Y_e$ is involutive, $\Gamma^*$ is not. *Sources: `numerics/VERIFY_master_chain_M1M4_2026-11-22.md`; `notes/NOTE_parity_duality.md`, §5.*

### 2.4.2 Application of Ramanujan's Master Theorem

**Recall (Ramanujan's Master Theorem).** If $f(x) = \sum_{n=0}^{\infty} F(n)\,(-x)^n$, then under appropriate convergence conditions:

$$\int_0^{\infty} f(x)\, x^{s-1}\, dx = \frac{\pi}{\sin(\pi s)}\, F(-s).$$

This is the Mellin transform of the alternating series evaluated via analytic continuation of $F$.

**Theorem 2.10 (Mellin Transform of Lambert W).** For $0 < s < 1$:

$$\int_0^{\infty} W\!\left(\frac{x}{e}\right) x^{s-1}\, dx = \frac{\pi}{\sin(\pi s)} \cdot \frac{Y_e\!\left(-\frac{1}{1-s}\right)}{(1-s)\,\sqrt{2\pi(1-s)}}.$$

*Proof.* Identify $F(n) = Y_e(-1/(n+1)) / ((n+1)\sqrt{2\pi(n+1)})$ from Proposition 2.9 (shifting the index $n \to n+1$). Apply Ramanujan's master theorem with the analytic continuation $F(-s) = Y_e(-1/(1-s)) / ((1-s)\sqrt{2\pi(1-s)})$. $\square$

*Equivalently, in closed form the right-hand side is $-e^{s-1}(1-s)^{-s}\Gamma(s-1)$: it contains no $Y_e$. See [Remark 2.10.1](#242-application-of-ramanujans-master-theorem).*

**Remark 2.10.1 (closed form of the Mellin transform; the $Y_e$ there is a $\Gamma$ in disguise — added 2026-11-02).**

**(i) Equivalent parametrisation.** Replace $s \mapsto s-1$ in [Theorem 2.10](#242-application-of-ramanujans-master-theorem). Using $\sqrt\pi\big/\big(\sqrt{-2s}\sqrt{2\pi}\big)=1/(2\sqrt{-s})$ and $\sin\pi(1+s)=-\sin\pi s$, the theorem reads, for $-1<s<0$ (so that $\operatorname{Re}(1/s)<0$):

$$\int_0^{\infty} W\!\left(\frac{x}{e}\right) x^{s-1}\, dx = \frac{\sqrt{\pi}\; Y_e(1/s)}{\sqrt{-2s}\;(-s)\;\sin\!\big(\pi(1+s)\big)}.$$

This is the shape returned by symbolic integrators ($\sqrt{-2s}$ and $(-s)$ are the signature of the strip $s<0$).

**(ii) The $Y_e$ is elementary.** In this strip $1/s<0$, so [Theorem 2.6](#25-functional-relations) together with [Definition 2.12](#261-the-scaled-gamma-function-gammaz) give $Y_e(1/s) = 1/\Gamma^*(-s)$, where $\Gamma^*(-s)=\Gamma(1-s)e^{-s}\big/\big(\sqrt{2\pi}\,(-s)^{1/2-s}\big)$ is a $\Gamma$-ratio. The reflection formula $\Gamma(s)\Gamma(1-s)=\pi/\sin\pi s$ then collapses (i) identically to

$$\boxed{\;\int_0^{\infty} W\!\left(\frac{x}{e}\right) x^{s-1}\, dx = -\,e^{s}\,(-s)^{-s-1}\,\Gamma(s),\qquad -1<\operatorname{Re}s<0\;}$$

In the variable of Theorem 2.10 itself the same statement is

$$\frac{\pi}{\sin\pi s}\cdot\frac{Y_e\!\left(-\frac{1}{1-s}\right)}{(1-s)\sqrt{2\pi(1-s)}} = -\,e^{s-1}\,(1-s)^{-s}\,\Gamma(s-1),\qquad 0<s<1,$$

i.e. the right-hand side of Theorem 2.10 contains no $Y_e$ at all: for $s\in(0,1)$ one has $Y_e(-1/(1-s))=1/\Gamma^*(1-s)$.

**(iii) Direct proof (two lines, no Ramanujan).** $y=W(x/e)\iff x=e\,y\,e^{y}$, $dx=e(1+y)e^{y}dy$, so

$$\int_0^{\infty} W(x/e)\,x^{s-1}dx = e^{s}\int_0^{\infty} y^{s}(1+y)\,e^{sy}\,dy .$$

With $\int_0^{\infty}y^{a}e^{sy}dy=(-s)^{-a-1}\Gamma(a+1)$ ($\operatorname{Re}s<0$, $\operatorname{Re}a>-1$) the bracket is $1+\frac{s+1}{-s}=-\frac1s$, and $\Gamma(s+1)/s=\Gamma(s)$. This also exhibits the domain: the substitution is a bijection $[0,\infty)\to[0,\infty)$ and the integral converges exactly for $-1<\operatorname{Re}s<0$, no larger strip being available because $W(x/e)\sim x/e$ at the origin (needs $\operatorname{Re}s>-1$) and $W(x/e)\sim\log x$ at infinity (needs $\operatorname{Re}s<0$).

**(iv) Inversion.** The Mellin pair is exact in both directions:

$$W\!\left(\frac{x}{e}\right)=\frac{1}{2\pi i}\int_{c-i\infty}^{c+i\infty}\Big[\!-e^{s}(-s)^{-s-1}\Gamma(s)\Big]x^{-s}\,ds,\qquad -1<c<0,$$

the integrand decaying like $e^{-\pi|y|/2}$ on $s=c+iy$. Verified to $10^{-31}$–$10^{-41}$ at $x=0.05,\,0.5,\,1,\,3,\,20,\,200$; see the *Source* line below.

**(v) Warning: the half-zeta series cannot be inserted here.** The $\zeta(1/2-n)$ series of Chapter 8C, $S(1/z)=\sum_{n\ge0}(-1)^{n}\zeta(\tfrac12-n)z^{-n}$, has Ramanujan transform $\frac{\pi}{\sin\pi s}\zeta(\tfrac12+s)$; the factor $\sin\pi s$ in (i)–(ii) is *that* kernel, which is why the $W$-transform comes out as $\Gamma$. But $M_W$ exists only for $\operatorname{Re}s<0$, while $\zeta(\tfrac12+s)=\sum_kk^{-1/2-s}$ converges only for $\operatorname{Re}s>\tfrac12$: the strips are disjoint, so the two series cannot be multiplied term by term. The legitimate bridge is the Borel-damped object of [Prop. 8C.17](Thrash/08C_Ramanujan_Mellin_Route.md) / [Thm 8C.19](Thrash/08C_Ramanujan_Mellin_Route.md). See [Problem 14.40](14_Open_Problems.md).

*Source: `numerics/ch02_ProductLog_mellin_closed.py` (mpmath, dps 30): closed form vs. the $Y_e$-formula $3.9\cdot10^{-31}$–$2.5\cdot10^{-28}$ at $s=-\tfrac12,-\tfrac14,-\tfrac34,-\tfrac{19}{20},-\tfrac1{20}$; closed form vs. direct quadrature $1.1\cdot10^{-15}$ at $s=-\tfrac12$ (limited by the marginal convergence at both strip ends); Bromwich inversion as in (iv).*

**Remark 2.10.2 ($E(s)=\sum-\int$ as an Abel–Plana discrepancy — added 2026-11-14).**

Let $\varphi_s(x)=x^{x-1+s}e^{-x}/\Gamma(x+1)=Y_e(x)\,x^{s-3/2}/\sqrt{2\pi}$ and define its Abel–Plana discrepancy

$$E(s):=\sum_{n\ge1}\varphi_s(n)-\int_0^\infty\varphi_s(x)\,dx.$$

The Abel–Plana formula rewrites this as a boundary integral,

$$E(s)=-\tfrac12\,\varphi_s(0)+i\int_0^\infty\frac{\varphi_s(iy)-\varphi_s(-iy)}{e^{2\pi y}-1}\,dy,$$

but the two terms carry *disjoint* convergence domains, because $\varphi_s$ has a branch point at $z=0$: near the origin $Y_e(z)=\sqrt{2\pi z}\,/\Gamma^*(z)\sim\sqrt{2\pi z}$ (so $Y_e(0)=0$), hence $\varphi_s(z)\sim z^{s-1}$.

**(i)** For $\operatorname{Re}s>1$ one has $\varphi_s(0)=0$ and the boundary integral converges at $y=0$, so the formula is literal; e.g.
$$E(2)=i\int_0^\infty\frac{\varphi_2(iy)-\varphi_2(-iy)}{e^{2\pi y}-1}\,dy=-\frac{8}{135}.$$

**(ii)** The plain series and integral converge for $0<\operatorname{Re}s<\tfrac12$ (there $E(s)$ is literally the difference: $\varphi_s(x)\sim x^{s-1}$ at $0$ and $\sim x^{s-3/2}/\sqrt{2\pi}$ at $\infty$), but in that strip *both* $\tfrac12\varphi_s(0)$ and the $y=0$ onset of the boundary integral diverge as $y^{s-2}$. The strips $(0,\tfrac12)$ and $(1,\infty)$ are disjoint, joined only by analytic continuation. One has $E(\tfrac14)=-2.83898387153708\ldots$.

The continuation valid on all of $\mathbb C$ is the master-action (Lambert-$W$) form already in the manuscript (cf. [Problem 14.42](14_Open_Problems.md)):

$$E(s)=\frac{\Gamma(s)}{2\pi i}\,\Phi(s),\qquad \Phi(s)=\int_0^\infty\Big[(1+u+\log u+i\pi)^{-s}-(1+u+\log u-i\pi)^{-s}\Big]du,$$

so the Abel–Plana discrepancy and the weight factor of §8.7.1 are the same spectral function read in two variables.

*Source: `numerics/ch02_abelplana_E.py` (mpmath, dps 50): $E(2)=-8/135$ via the boundary integral; $E(\tfrac14)=-2.83898387153708$ via $\sum-\int$ (partial sum + Hurwitz-zeta tail with the inverse-Stirling coefficients of $1/\Gamma^*$); near-origin asymptotics $\varphi_s\sim x^{s-1}$ and $Y_e\sim\sqrt{2\pi x}$ to $1.0\cdot10^{-5}$ at $x=10^{-6}$; $\Phi(s)=2\pi iE(s)/\Gamma(s)$ verified exactly at $s=2$ and to $5\cdot10^{-14}$ at $s=\tfrac14$ (the two routes agree to quadrature noise).*

**Remark 2.10.3 ($E(s)$ is a Ramanujan sum — the two strips rejoin; added 2026-11-26).**

The two disjoint strips of [Remark 2.10.2](#242-application-of-ramanujans-master-theorem) are an artefact of the abscissa $0$: raising the Abel–Plana contour from $0$ to $1$ — i.e. applying the Ramanujan summation $\mathfrak R$ of Candelpergher (*LNM* 2185),

$$\sum_{n\ge1}^{\mathfrak R}f(n)=\int_1^\infty f(x)\,dx+\tfrac12 f(1)+i\int_0^\infty\frac{f(1+it)-f(1-it)}{e^{2\pi t}-1}\,dt,$$

recovers a single representation, convergent for all $\operatorname{Re}s>0$:

$$\boxed{\;E(s)=\frac{e^{-1}}{2}+i\int_0^\infty\frac{\varphi_s(1+it)-\varphi_s(1-it)}{e^{2\pi t}-1}\,dt-\int_0^1\varphi_s(x)\,dx\;}$$

No term carries the branch singularity of $\varphi_s$ at $z=0$: $\varphi_s(1)\equiv e^{-1}$, the boundary term decays like $t^{\operatorname{Re}s-5/2}e^{-2\pi t}$ uniformly in $s$, and $\int_0^1\varphi_s\sim\int_0^1x^{s-1}dx$ converges for $\operatorname{Re}s>0$. The $\int_1^\infty$ pieces cancel between the Ramanujan sum and $-E(s)$, giving the companion identity

$$\sum_{n\ge1}^{\mathfrak R}\varphi_s(n)=E(s)+\int_0^1\varphi_s(x)\,dx.$$

The Ramanujan sum of the kernel is precisely the $\Gamma^*$-weighted zeta of [Chapter 12](12_Zeta_Star.md): since $\varphi_s(n)=n^{s-3/2}/(\sqrt{2\pi}\,\Gamma^*(n))$ termwise,

$$\sum_{n\ge1}^{\mathfrak R}\varphi_s(n)=\frac{1}{\sqrt{2\pi}}\,\zeta_*\bigl(\tfrac32-s\bigr),\qquad
E(s)=\frac{1}{\sqrt{2\pi}}\,\zeta_*\bigl(\tfrac32-s\bigr)-\int_0^\infty\varphi_s(x)\,dx\quad\bigl(0<\operatorname{Re}s<\tfrac12\bigr).$$

This recasts the triple-unification [Remark 5B.13.3](08_Product_Formula_F.md) $E(m)=\tfrac2{\sqrt{2\pi}}\zeta_*(\tfrac32-m)$ as a *convergent* (not ladder-resummed) statement on the integers, and yields the Laurent behaviour $E(s)=-\tfrac1s+E_{\rm reg}(s)$ (residue $-1$ at $s=0$, cf. [Problem 14.42](14_Open_Problems.md)).

*Source: `numerics/ch_ramanujan_sum_E_2026-11-26.py` (9/9 PASS): (II) verified $|$diff$|=7.2\cdot10^{-43}$ at $s=2$ and $3.3\cdot10^{-11}$ at $s=\tfrac14$; $\zeta_*(\tfrac54)=4.47961365445466$; $\sum^{\mathfrak R}\varphi_{1/4}(n)=\zeta_*(\tfrac54)/\sqrt{2\pi}$ to $2.8\cdot10^{-22}$. The critical-line form (II) is confirmed for complex $s$ but is numerically costly there (saddle of height $e^{u\pi/2}$), so it does not shorten the non-vanishing argument of [Problem 14.42](14_Open_Problems.md).*

**Remark 2.10.4 (the complex zeros of $E(s)$: a local Riemann-image certificate and a second infinite family).**

Because $\varphi_s(n)=a_n n^s$ *exactly*, with $a_n=n^{n-1}e^{-n}/n!=Y_e(-1/n)/(\sqrt{2\pi}n^{3/2})$ the tree coefficients, the Ramanujan sum of [Remark 2.10.3](#242-application-of-ramanujans-master-theorem) gives the structural split

$$\sqrt{2\pi}\,E(s)=\zeta\bigl(\tfrac32-s\bigr)+C(s),\qquad C(s)=\Delta(\tfrac32-s)-\sqrt{2\pi}\int_0^\infty\varphi_s(x)\,dx,$$

where $\Delta(w):=\zeta_*(w)-\zeta(w)=-\sum_{n\ge1}a_nn^{-w}$. Here $C(s)$ is **meromorphic**; on $0\le\operatorname{Re}s<\tfrac32$ its polar terms are the simple poles at $s=0$ and $s=\tfrac12$. It is not a globally holomorphic, non-vanishing, or uniformly small correction. The quoted magnitude $|C(s)|\approx0.04$–$0.05$ belongs only to the computed Riemann-image neighbourhood. A zero-by-zero Rouché comparison requires $|C(s)|<|\zeta(\tfrac32-s)|$ on a suitable contour, not non-vanishing of $C$.

On the finite box $[0.25,2]\times[0,60]$, the argument principle gives winding $+13$, and Newton refinement (dps 40) finds $13$ zeros with $|E|<10^{-33}$, coinciding with the images of the $13$ Riemann zeros with $0<\gamma_n\le60$ under $s\mapsto\tfrac32-s$. This is a **local** Riemann-image family near $\operatorname{Re}s\approx0.96$, not a global bijection or an exhaustive census. There is also a **second infinite family** of $E$-zeros, asymptotically accumulating near $\operatorname{Re}s=\tfrac32-\sigma_0\approx0.467$ with unbounded imaginary parts, inherited from the Bohr zeros of $\zeta_*$. These $E$-zeros are not generally the exact reflected points $\tfrac32-\rho$; the additional integral in $C(s)$ must be retained. The earlier "no complex zeros" reading (`notes/NOTE_E_complex_2026-11-15.md`) was window-limited to $t\le8<\gamma_1=14.1347\ldots$ and is withdrawn.

*Sources: `numerics/ch13_E_complexzeros.py` (+ refine/probe scripts), `numerics/ch_bohr_zetastar.py`; notes `NOTE_E_complexzeros.md`, `NOTE_C_rouche.md`, and `NOTE_bohr_zetastar.md`. Deterministic mpmath computations; no RH claim.*

**Remark 2.10.5 (exact Binet representation of $\log Y_e$; its inverse Laplace is the EM $q$ — added 2026-11-30).**

The Binet–Bernoulli series of [Thm 2.8](02_Ye_Function.md#251-exponential-formula-bernoulli-numbers) is *exact* (not asymptotic) in Laplace form. From the Bose identity $\tfrac1{e^t-1}=\tfrac{q(t/2)}t+\tfrac1t-\tfrac12$ (the Bose kernel **is** the EM $q$, [Thm 4.4a](04_Yo_Function.md#45-saddle-parametrization-and-g_o-1)):

$$\boxed{\,\log Y_e\!\bigl(\tfrac1z\bigr)=\log\Gamma^*(z)=\int_0^\infty e^{-zt}\,\frac{q(t/2)}{t^2}\,dt=\int_0^\infty \frac{e^{-zt}}t\Bigl(\frac12-\frac1t+\frac1{e^t-1}\Bigr)dt,}$$

so the inverse Laplace transform of $\log Y_e$ (in the $1/z$ variable, $=\log\Gamma^*$) is **again** $q$:

$$\boxed{\,\mathcal L^{-1}\bigl[\log Y_e(\tfrac1\cdot)\bigr](t)=\frac{q(t/2)}{t^2}=\frac1{12}-\frac{t^2}{720}+\frac{t^4}{30240}-\cdots.}$$

The removable singularity $q(t/2)/t^2\to\tfrac1{12}$ at $t=0$ is the inverse-Stirling bracket. The moral: the *even Bernoulli tower* and its Laplace preimage are the **same** object $q$, read as $t^{-2}\times$(its even series); the whole even sector is closed by this single kernel. (Numerics: Binet I with series handling at $t=0$ gives $2\times10^{-27}$; Binet II $2\int_0^\infty\frac{\arctan(t/z)}{e^{2\pi t}-1}dt$ clean to $10^{-62}$ — the $1/t$ singularity is why naive `mp.quad` on $[0,\infty]$ stalls at $10^{-4}$.) *Source: `numerics/ch_zeta_integral_logYe_invlaplace_2026-11-30.py`.*

**Remark 2.10.6 (Whittaker–Watson $B_k(h)$-gauge and the parity boundary $\{0,\tfrac12,1\}$ — added 2026-11-30).**

[Thm 2.8](02_Ye_Function.md#251-exponential-formula-bernoulli-numbers) and [Remark 2.10.5](#) are the $h=0$ case of the *shifted* Gamma-star $\Gamma^*_h(z)=\dfrac{\Gamma(z+h)e^z}{\sqrt{2\pi}\,z^{z+h-1/2}}$ ($\Gamma^*_1=\Gamma^*$), whose logarithm carries the full Bernoulli-*polynomial* (Whittaker–Watson 1927, §12.33) asymptotic series

$$\log\Gamma^*_h(z)=\sum_{k\ge2}\frac{(-1)^k B_k(h)}{k(k-1)\,z^{k-1}},\qquad z\to\infty.$$

Two structural facts (both verified dps 50, $10^{-29}$–$10^{-52}$; `numerics/ch_WW_bernoulli_h.py`):

1. **The shift $h$ is pure gauge.** $\Gamma^*_h(z)=\Gamma^*(z)\,(z)_h/z^h$ with $(z)_h=\Gamma(z+h)/\Gamma(z)$; equivalently $\Gamma^*_h\cdot z^{h+1}/(z)_h=z\,\Gamma^*(z)$ is $h$-independent. This is the same Pochhammer-ratio redundancy as the ILT-shift audit (`AUDIT_ilt_shift_redundancy.md`): a shift contributes only renormalised, exponentially-small corrections.

2. **The parity boundary is exactly $\{0,\tfrac12,1\}$.** Since $B_{2k+1}(\tfrac12)=0$ while $B_{2k+1}(h)\ne0$ for generic $h$ (e.g. $B_3(\tfrac13)=\tfrac1{27}$), the series has *only* odd powers $z^{1-2n}$ (the pure even sector) precisely for $h=0,\tfrac12,1$; any other $h$ turns on the even powers $z^{-2m}$. This is an independent (classical) confirmation of the split: "pure even" sits exactly at the reflection-symmetric three points, and the odd/tree content ($E(m)$, $\zeta_*$) is never reached by a Bernoulli shift.

**Remark 2.10.7 (the Bose reflection §4.7h, the Binet kernel, and the Bromwich contour are one object — added 2026-11-30).**

The three items of this section and [Remark 4.7h](04_Yo_Function.md#45-saddle-parametrization-and-g_o-1) are a single chain, not separate facts:

- **Binet kernel** $\mathcal L^{-1}[\log Y_e(1/\cdot)](t)=q(t/2)/t^2$ ([Remark 2.10.5](#)) is the *even Bernoulli tower*;
- **Bose reflection** $\Gamma^*(z)\Gamma^*(-z)=1/(1-e^{-2\pi iz})$ ([Remark 4.7h](04_Yo_Function.md#45-saddle-parametrization-and-g_o-1)) is the *imaginary-axis amplitude* of the same $\Gamma^*$, i.e. the trigonometric partner $G_e=-\mathcal G(i\pi t)$ of $q$;
- **Bromwich contour** reconstructing $Y_e(t)=\Gamma^*(1/t)$ from its inverse transform is the *inverse* of the Binet kernel (the contour whose residues/saddle recover $\tfrac1{e^t-1}=\tfrac{q(t/2)}t+\tfrac1t-\tfrac12$).

So the even sector is closed by one kernel $q$ read in three guises — its Laplace preimage (Binet), its argument reflection (Bose/$G_e$), and its Bromwich inversion ($Y_e=\Gamma^*$) — with the $h$-gauge of Remark 2.10.6 as the shift-redundancy freedom on top. None of the three produces a new zeta object; they are the same $q$. *Source: `numerics/ch_zeta_integral_logYe_invlaplace_2026-11-30.py`, `numerics/ch_WW_bernoulli_h.py`, `numerics/ch_logYe_laplace_injection_2026-11-30.py`.*

### 2.4.3 The Integral Formula

**Theorem 2.11 (Laplace-Type Integral for $Y_e$ Derived from Mellin/Ramanujan).** Rearranging Theorem 2.10, for $s > 0$:

$$Y_e\!\left(-\frac{1}{s}\right) = \frac{\sin(\pi(1-s))\,\sqrt{2\pi s}}{\pi} \int_{-\infty}^{\infty} \frac{W(e^{x-1})}{1+W(e^{x-1})}\, e^{-sx}\, dx.$$

*Proof.* Starting from the Mellin-transform identity of Theorem 2.10, one rearranges the coefficient factor and then converts the resulting Mellin variable to the exponential coordinate $x = e^{u}$. This yields the displayed bilateral exponential integral in the variable $u$ with kernel $W(e^{u-1})/(1+W(e^{u-1}))$. Thus the derivation is Mellin/Ramanujan in origin, but the final representation itself is of Laplace type in the exponential coordinate. $\square$

Equivalently, in the original variable before the Lambert W substitution:

$$Y_e\!\left(-\frac{1}{s}\right) = \sqrt{\frac{2s}{\pi}}\, s\, \sin(\pi s) \int_0^{\infty} e^{-s(1+x+\log x)}\,(1+x)\, dx.$$

**Remark 2.11.1.** The exponent $1+x+\log x$ in the last form is exactly the generating function of $G_e^{-1}$: it equals $-\log t + t$ when $x = t-1$, connecting this representation to the saddle point integral of [Theorem 2.4](#22-integral-representations). The $\sin(\pi s)$ factor arises from the Ramanujan master theorem (i.e., the reflection formula $\Gamma(s)\Gamma(1-s) = \pi/\sin(\pi s)$) and is essential for the analytic continuation.

---

## 2.5 Functional Relations

**Theorem 2.6 (Normalization).** 

$$Y_e(z)\,Y_e(-z) = 1.$$

*Proof.* From [Definition 2.2](#212-definition-of-y_ez), substitute $z \mapsto -z$ and multiply:
$$Y_e(z)\,Y_e(-z) = \frac{1}{\pi}\left(\sum_{k=0}^{\infty} C[2k]\,\Gamma\!\left(\frac{1}{2}+k\right)(2z)^k\right) \cdot \left(\sum_{k=0}^{\infty} C[2k]\,\Gamma\!\left(\frac{1}{2}+k\right)(-2z)^k\right).$$

Since $(-2z)^k = (-1)^k(2z)^k$, the Cauchy product of the two series has coefficient at $z^n$ equal to:
$$\frac{1}{\pi}\sum_{j=0}^{n} C[2j]\,\Gamma\!\left(\frac{1}{2}+j\right)\cdot C[2(n-j)]\,\Gamma\!\left(\frac{1}{2}+n-j\right)\cdot 2^n\,(-1)^{n-j}.$$

For $n=0$ this gives $C[0]^2\,\Gamma(1/2)^2/\pi = 1$ (since $C[0]=1$, $\Gamma(1/2)=\sqrt{\pi}$). For $n \geq 1$ the vanishing of these coefficients is equivalent to the identity of Proposition 2.7 below. This can also be seen from the $\Gamma^*$ representation ([Definition 2.12](#261-the-scaled-gamma-function-gammaz)): $Y_e(1/z) = \Gamma^*(z)$ and the reflection formula for $\Gamma^*$ gives $\Gamma^*(z)\,\Gamma^*(-z) = 1$ in the asymptotic sense. $\square$

**Remark 2.6.1 (domain of validity — added 2026-10-28).** The product law is used below only on the
positive real axis, where it is exact (equivalently $1/Y_e(z)=Y_e(-z)$ for $z>0$,
[Prop. 2.21](#29-reflection-lambert-and-polylogarithm-identities)). It must **not** be continued to the
imaginary axis: there the exact statement is the Bose identity of
[Prop. 2.22](#29-reflection-lambert-and-polylogarithm-identities),
$e^{-2\pi y}\Gamma^*(iy)\Gamma^*(-iy)=1/(e^{2\pi y}-1)$, i.e.
$\Gamma^*(iy)\Gamma^*(-iy)=1/(1-e^{-2\pi y})\ne1$. A naive continuation would therefore insert an
error of order $e^{-2\pi y}$ into any Abel–Plana sum; see
[Remark 11.2.1](11_Ye_Injection_AbelPlana.md#112-the-three-slots--where-gamma-can-live).


**Proposition 2.7 (quadratic consistency of the even coefficients).** Reading the product law $Y_e(z)\,Y_e(-z)=1$ of [Theorem 2.6](#25-functional-relations) at the coefficient level gives the quadratic identity

$$(C[2n])^2 = \frac{2(-1)^{n+1}}{(\Gamma(\frac{1}{2}+n))^2} \sum_{j=0}^{n-1} C[2j]\,\Gamma\!\left(\frac{1}{2}+j\right)\,C[4n-2j]\,\Gamma\!\left(2n-j+\frac{1}{2}\right)(-1)^j.$$

*Proof.* Expand the product $Y_e(z)\,Y_e(-z) = 1$ (Theorem 2.6) using the Cauchy product of the series from [Definition 2.2](#212-definition-of-y_ez). The coefficient of $z^{2n}$ on the left must vanish for $n \geq 1$, giving:
$$\sum_{j=0}^{2n} C[2j]\,\Gamma\!\left(\frac{1}{2}+j\right) C[2(2n-j)]\,\Gamma\!\left(\frac{1}{2}+2n-j\right) (-1)^{2n-j}\,2^{2n} = 0.$$

Separating the $j=n$ term (which contributes $(C[2n])^2\,(\Gamma(1/2+n))^2\,(-1)^n\,2^{2n}/\pi$) and using the symmetry $j \leftrightarrow 2n-j$ to pair the remaining terms, rearranging for $(C[2n])^2$ yields the stated formula. $\square$

**Remark 2.7 (two faces of one product law).** Proposition 2.7 and [Corollary 2.8.1](#251-exponential-formula-bernoulli-numbers) are the *same* functional relation $Y_e(z)\,Y_e(-z)=1$ ([Theorem 2.6](#25-functional-relations)) read in two ways. Prop. 2.7 is the raw Cauchy product — the quadratic (square) constraint on the even coefficients; Cor. 2.8.1 is the logarithmically differentiated form $\tfrac{Y_e'(x)}{Y_e(x)}=Y_e'(x)\,Y_e(-x)$, which is why it returns the Bernoulli numbers $B_{2n}$ directly. Consequently the two share the scope of [Remark 2.6.1](#25-functional-relations): both are exact on the positive real axis, and both must **not** be continued termwise past the imaginary axis, where $Y_e(z)\,Y_e(-z)=1$ is replaced by the Bose identity of [Prop. 2.22](#29-reflection-lambert-and-polylogarithm-identities). The square form is the object the Bose correction perturbs there to order $e^{-2\pi y}$.

### 2.5.1 Exponential Formula (Bernoulli Numbers)

**Theorem 2.8 (Exponential Bernoulli Formula, Temme 1996).** The logarithm of $Y_e$ admits the asymptotic expansion in Bernoulli numbers:

$$Y_e\!\left(\frac{1}{z}\right) = \exp\left(\sum_{n=1}^{\infty} \frac{B_{2n}}{2n(2n-1)}\, z^{1-2n}\right),$$

where $B_{2n}$ are the Bernoulli numbers.

*Proof.* The standard Stirling series for $\log\Gamma(z)$ (see Temme 1996, §3.4, [Ref. 5](15_References.md#primary-references)) gives:

$$\log\Gamma(z) = \left(z - \frac{1}{2}\right)\log z - z + \frac{1}{2}\log(2\pi) + \sum_{n=1}^{\infty} \frac{B_{2n}}{2n(2n-1)}\, z^{1-2n}.$$

Taking the exponential and dividing by $\sqrt{2\pi}\, z^{z-1/2}\, e^{-z}$:

$$\frac{\Gamma(z)\, e^z}{\sqrt{2\pi}\, z^{z-1/2}} = \exp\left(\sum_{n=1}^{\infty} \frac{B_{2n}}{2n(2n-1)}\, z^{1-2n}\right).$$

The left side is $\Gamma^*(z-1) = Y_e(1/(z-1))$ for large $z$, or more precisely $\Gamma^*(z) = Y_e(1/z)$ after shifting by 1 (the shift contributes only exponentially small corrections). $\square$

**Corollary 2.8.1 (Bernoulli Numbers from $C[2k]$).** Comparing the exponential Bernoulli formula (Theorem 2.8) with the series definition of $Y_e$ ([Definition 2.2](#212-definition-of-y_ez)):

$$B_{2n} = \frac{2^{2n}\, n}{\pi} \sum_{j=0}^{n-1} (2n-1-2j)\, C[2j]\, \Gamma\!\left(\frac{1}{2}+j\right)\, C[4n-2-2j]\, (-1)^j\, \Gamma\!\left(2n-\frac{1}{2}-j\right).$$

*Proof Sketch.* Take the logarithm of $Y_e(1/z) = \exp(\sum B_{2n}/(2n(2n-1))\, z^{1-2n})$, then differentiate:
$$\frac{Y_e'(x)}{Y_e(x)} = Y_e'(x)\, Y_e(-x) = \sum_{n=1}^{\infty} \frac{B_{2n}}{2n(2n-1)}\, (1-2n)\, x^{2n-2},$$

where we used $Y_e(-x) = 1/Y_e(x)$ (Theorem 2.6). Expanding the product $Y_e'(x)\, Y_e(-x)$ using the series [Definition 2.2](#212-definition-of-y_ez) and comparing coefficients of $x^{2n-2}$ gives the stated formula. $\square$

**Corollary 2.8.2 (the square of the even coefficients — the diagonal $j{=}n$ isolated alongside the Bernoulli sum).** The *same* Cauchy product that yields $B_{2n}$ in Corollary 2.8.1 carries one self-paired term — the diagonal $j=n$ — that does **not** enter $B_{2n}$; isolating it gives $(C[2n])^2$ directly (the content of [Prop. 2.7](#25-functional-relations), here restated as the single-term remainder of the Bernoulli computation):

$$(C[2n])^2 = \frac{2(-1)^{n+1}}{\bigl(\Gamma(\tfrac12+n)\bigr)^2}\sum_{j=0}^{n-1}C[2j]\,\Gamma\!\left(\tfrac12+j\right)C[4n-2j]\,\Gamma\!\left(2n-j+\tfrac12\right)(-1)^j.$$

Equivalently — squaring the Stirling bridge $C[2k]=\gamma_k/(2k-1)!!$ of [Remark 4.7i](04_Yo_Function.md#45-saddle-parametrization-and-g_o-1) — it is the square of the Bernoulli composite $\gamma_k=[w^k]\exp\sum_{m\ge1}\tfrac{B_{2m}}{2m(2m-1)}w^{2m-1}$:

$$(C[2k])^2=\frac{\gamma_k^{\,2}}{\bigl((2k-1)!!\bigr)^2},\qquad \gamma_k=[w^k]\exp\!\left(\sum_{m\ge1}\frac{B_{2m}}{2m(2m-1)}\,w^{2m-1}\right).$$

First values: $(C[2])^2=\tfrac1{144}$, $(C[4])^2=\tfrac1{746496}$, $(C[6])^2=\tfrac{19321}{604661760000}$, $(C[8])^2=\tfrac{326041}{68263894056960000}$. *Verified exactly (Fraction arithmetic, $k\le9$; both forms agree to zero residual, source: `numerics/ch_ye_even_squares.py`).*

**Remark 2.8.1 (sector decomposition of $\log\Gamma^*$, and where the half-integer sector is *not*).** Since $Y_e(1/z)=\Gamma^*(z)$ ([Definition 2.12](#261-the-scaled-gamma-function-gammaz)), the convergent small-$z$ expansion of $\log\Gamma^*$ splits exactly into two orthogonal layers:

$$\log\Gamma^*(z)=(1-\gamma)z-(z+\tfrac12)\log z-\tfrac12\log(2\pi)+\sum_{m\ge1}\frac{\zeta(2m)}{2m}z^{2m}-\sum_{m\ge1}\frac{\zeta(2m+1)}{2m+1}z^{2m+1}\qquad(|z|<1),$$

the **even layer** (Stirling/Bernoulli, signs $+$) carrying $\zeta(2m)=\tfrac{(-1)^{m+1}(2\pi)^{2m}B_{2m}}{2(2m)!}$, and the **odd layer** (Binet) carrying the linear term $(1-\gamma)z$ and $\zeta(2m+1)$ with signs $-$ (equivalently $\sum_{n\ge2}(-1)^n\tfrac{\zeta(n)}{n}z^n$; the Euler sum $\sum_{n\ge2}(-1)^n\tfrac{\zeta(n)}n=\gamma$ is the consistency check, valid only with Stieltjes acceleration). On the imaginary axis $z=it$ this dichotomy is sharp: $|\Gamma^*(it)|^2=\tfrac1{1-e^{-2\pi t}}$ is *pure even* (Bose/Stirling only), while the phase $\arg\Gamma^*(it)$ carries *all* of $\gamma$ and the odd zetas. **The half-integer sector $\{C[2m-1],\,E(m)\}$ — the objects $\zeta_*(\tfrac32-m)=\sqrt{2\pi}E(m)/2$ carried by $\hat Y_o$ ([Remark 4.4e](04_Yo_Function.md)) — is *not* a layer of $\log\Gamma^*$ at all:** it lives in $1/\Gamma^*$ (the inverse-Stirling tree weight $a_n=\tfrac{n^{n-1}e^{-n}}{n!}=\tfrac1{\sqrt{2\pi}\,n^{3/2}\Gamma^*(n)}$), orthogonal to the odd-zeta $\zeta(2n+1)$ layer. *Source: `numerics/ch_loggstar_sectors_2026-12-06.py`.*

### 2.5.2 Integral Representations of $\log Y_e$

**Theorem 2.8.2 (ArcTan Integral, Binet-type).** For $z > 0$:

$$Y_e\!\left(\frac{1}{z}\right) = \exp\left(2\int_0^{\infty} \frac{\arctan(t/z)}{e^{2\pi t}-1}\, dt\right).$$

*Proof.* The exponential Bernoulli formula (Theorem 2.8) gives $\log Y_e(1/z) = \sum_{n=1}^{\infty} B_{2n}\, z^{1-2n}/(2n(2n-1))$. Using the standard identity (Binet's second formula, see Whittaker and Watson 1927, §12.32, [Ref. 9](15_References.md#additional-references)):

$$\sum_{n=1}^{\infty} \frac{B_{2n}\, z^{1-2n}}{2n(2n-1)} = 2\int_0^{\infty} \frac{\arctan(t/z)}{e^{2\pi t}-1}\, dt,$$

which holds for $\operatorname{Re}(z) > 0$. $\square$

**Theorem 2.8.3 (Laplace Integral for $\log Y_e$, Binet's first formula).** For $\operatorname{Re}(z) > 0$:

$$\log Y_e\!\left(\frac{1}{z}\right) = \int_0^{\infty} \left(\frac{1}{e^t-1} - \frac{1}{t} + \frac{1}{2}\right)\frac{e^{-zt}}{t}\, dt.$$

*Proof.* This is Binet's first formula for $\log\Gamma(z)$ (see Whittaker and Watson 1927, §12.31, [Ref. 9](15_References.md#additional-references)):

$$\log\Gamma(z) = \left(z-\frac{1}{2}\right)\log z - z + \frac{1}{2}\log(2\pi) + \int_0^{\infty}\left(\frac{1}{e^t-1} - \frac{1}{t} + \frac{1}{2}\right)\frac{e^{-zt}}{t}\, dt.$$

Subtracting Stirling's approximation $\log(\sqrt{2\pi}\, z^{z-1/2}\, e^{-z})$, the remainder is exactly $\log\Gamma^*(z) = \log Y_e(1/z)$. $\square$

**Remark 2.8.4 (Malmsten–Binet $2\pi$-scaling, the Poisson cosine kernel, and the trigamma reading of the Bose reflection).** The two Binet integrals of Theorems 2.8.2–2.8.3 admit two further *real*-axis forms, both carrying only the Bose kernel — and neither has an odd-sector twin. First, the $2\pi$-rescaled Malmsten–Binet rearrangement of Theorem 2.8.3 (substitute $t\mapsto 2\pi t$; $dt/t$ is invariant):

$$\log Y_e\!\left(\frac{1}{z}\right)=\log\Gamma^*(z)=\int_0^{\infty}\left(\frac{1}{e^{2\pi t}-1}-\frac{1}{2\pi t}+\frac12\right)e^{-2\pi z t}\,\frac{dt}{t}.$$

Second, the Poisson cosine kernel (Binet's second formula in the $\log(1-e^{-2\pi t})$ gauge):

$$\log Y_e\!\left(\frac{1}{z}\right)=\log\Gamma^*(z)=-\frac{z}{\pi}\int_0^{\infty}\frac{\log(1-e^{-2\pi t})}{t^{2}+z^{2}}\,dt,$$

the expansion $\log(1-e^{-2\pi t})=-\sum_{n\ge1}\tfrac1n e^{-2\pi nt}$ exposing it as a $\log$-weighted sum of the same resolvent kernel $(t^{2}+z^{2})^{-1}$. Both hold for $\operatorname{Re}(z)>0$ and are verified to $10^{-38}$–$10^{-42}$ against $\log\Gamma^*(z)=\log\Gamma(1+z)+z-\tfrac12\log(2\pi)-(z+\tfrac12)\log z$ (*source: `numerics/ch_logYebose_verify_2026-12-06.py`, dps 40*).

The $2\pi$-rescaling is what closes the cycle: the second logarithmic derivative links $\log\Gamma^*$ to the trigamma,

$$\psi_1(1+z)=\frac{d^2}{dz^2}\log\Gamma^*(z)+\frac1z-\frac1{2z^2},$$

and the trigamma *reflection* $\psi_1(w)+\psi_1(1-w)=\pi^2\csc^2(\pi w)$ together with the recurrence $\psi_1(1+w)=\psi_1(w)-w^{-2}$ furnish, at $w=ix/2\pi$, the purely real identity

$$\frac{\psi_1\!\left(1+\tfrac{ix}{2\pi}\right)+\psi_1\!\left(1-\tfrac{ix}{2\pi}\right)}{4\pi^2}=\frac1{x^{2}}-\frac1{4\sinh^{2}(x/2)}=\frac1{x^{2}}+\frac1{2-2\cosh x}\qquad(x\in\mathbb R),$$

the last step being the elementary $2-2\cosh x=-4\sinh^2(x/2)$. In this gauge the trigamma reflection *is* the Bose reflection $\Gamma^*(iy)\Gamma^*(-iy)=\tfrac1{1-e^{-2\pi y}}$ of [§4.7h](04_Yo_Function.md#45-saddle-parametrization-and-g_o-1), read in polygamma clothing.

*Parity.* Every formula above lives in the **even** sector: the Bose kernel is $\tfrac1{e^t-1}=\tfrac{q(t/2)}t+\tfrac1t-\tfrac12$, where $q$ is the Binet kernel [Remark 2.10.5](#242-application-of-ramanujans-master-theorem) (read off directly from its identity $\tfrac{q(t/2)}{t^2}=\tfrac1t(\tfrac12-\tfrac1t+\tfrac1{e^t-1})$), so only $B_{2n}\in\mathbb Q[\pi^{2}]$ and the inverse-Stirling bracket $\tfrac1{12}$ enter, and the Poisson resolvent $(t^2+z^2)^{-1}$ and the trigamma $\psi_1$ are likewise reflection-even. There is **no odd brother**: the odd sector reaches $\Gamma^*$ only through the nonlinear master inversion $q\circ\mathcal G^{-1}$ ([Remark 4.4e](04_Yo_Function.md)), a step with no linear Binet/Malmsten analogue, so no $\zeta_*(\tfrac32-m)$ content arises from any of the three displays.

---

## 2.6 Relation to the Scaled Gamma Function

### 2.6.1 The Scaled Gamma Function $\Gamma^*(z)$

**Definition 2.12.** The *scaled Gamma function* is defined for $z > 0$ by:

$$\Gamma^*(z) = \frac{\Gamma(1+z)\,e^z}{\sqrt{2\pi}\, z^{\frac{1}{2}+z}}.$$

By Stirling's formula, $\Gamma^*(z) \to 1$ as $z \to +\infty$. For purely imaginary argument $z = it$ ($t > 0$), the definition gives:

$$\Gamma^*(it) = \frac{\Gamma(1+it)\,e^{it}}{\sqrt{2\pi}\,(it)^{\frac{1}{2}+it}}.$$

Note that $|\Gamma^*(it)| = |\Gamma(1+it)|\,e^{-\pi t/2}/\sqrt{2\pi t}$ (using $|(it)^{it}| = e^{-\pi t/2}$ from the principal branch), which decays exponentially as $t \to \infty$.

The function $\Gamma^*$ is related to $Y_e$ by $Y_e(1/z) = \Gamma^*(z)$ for $z > 0$, or equivalently:

$$Y_e\!\left(\frac{1}{z}\right) = \frac{\Gamma(1+z)\,e^z}{\sqrt{2\pi}\, z^{\frac{1}{2}+z}}, \qquad z > 0.$$

See Temme (1996) ([Ref. 5](15_References.md#primary-references)).

### 2.6.2 Argument Reflection

**Proposition 2.12a (Argument reflection).** For $\operatorname{Re}(z)>0$, taking the principal branch of $(2z)^k$:

$$Y_e(-z) = \frac{2}{\sqrt{\pi}}\sum_{k=0}^{\infty} C[4k]\,\Gamma\!\left(\tfrac12+2k\right)(2z)^{2k} - Y_e(z).$$

*Proof.* Substitute $-z$ into Definition 2.2. Since $(-2z)^k = (-1)^k(2z)^k$, splitting the sum into even and odd $k$ gives the parity direction

$$Y_e(-z)=\frac{1}{\sqrt{\pi}}\Bigl(2\sum_{k=0}^{\infty}C[4k]\,\Gamma\!\bigl(\tfrac12+2k\bigr)(2z)^{2k}-\sum_{k=0}^{\infty}C[2k]\,\Gamma\!\bigl(\tfrac12+k\bigr)(2z)^{k}\Bigr),$$

where $\sum_k C[2k]\Gamma(\tfrac12+k)(2z)^k/\sqrt{\pi}=Y_e(z)$ by definition, and the even-$k$ sub-series provides the $C[4k]$ term. The identity $(-2z)^k=(-1)^k(2z)^k$ holds on the principal branch; completing the relation is equivalent to Theorem 2.6 (normalization). $\square$

**Corollary 2.12b (GammaStar integral for the $C[4k]$ sum).** The even sub-sum admits the closed integral form

$$\frac{2}{\sqrt{\pi}}\sum_{k=0}^{\infty} C[4k]\,\Gamma\!\left(\tfrac12+2k\right)(2z)^{2k}
= 2 + \frac{1}{\pi}\int_0^{\infty}\frac{e^{-2\pi x}\, i x\, z^2\,\bigl(\Gamma^*(ix)-\Gamma^*(-ix)\bigr)}{1+(xz)^2}\,dx.$$

*Proof.* The $k=0$ term $2\,C[0]\,\Gamma(1/2)/\sqrt{\pi}=2$ is separated. For $k\ge1$, use the Nemes-type integral for $C[2i]$ (developed below in Theorem 2.12c) with $i=2k$, substitute into $\sum_k$, interchange sum and integral, and sum the geometric series. The geometric sum $\sum_{k=1}^{\infty}(-1)^k(ix)^{2k}/z$ collapses to the kernel $(xz)^2/(1+(xz)^2)$. Combining with the prefactor $i/(2\pi i)$ reproduces the stated integral. $\square$

**Theorem 2.12c (GammaStar integral for the coefficients $C[2i]$).** For $i\ge1$:

$$\frac{1}{\sqrt{\pi}}\,C[2i]\,\Gamma\!\left(\tfrac12+i\right)(2)^i
= \frac{1}{2\pi i}\int_0^{\infty} i\,e^{-2\pi x}\Bigl(\Gamma^*(-ix)(-ix)^{i-1}+\Gamma^*(ix)(ix)^{i-1}\Bigr)\,dx,$$

or equivalently

$$C[2i]=\frac{\sqrt{\pi}}{\Gamma(\tfrac12+i)(2)^i}\cdot\frac{1}{2\pi i}\int_0^{\infty}i\,e^{-2\pi x}\Bigl(\Gamma^*(-ix)(-ix)^{i-1}+\Gamma^*(ix)(ix)^{i-1}\Bigr)\,dx.$$

*Proof.* Expand the geometric series in the residue formula for $Y_e$ (Theorem 2.14) and match coefficients of $z^i$. The relation $Ye(z)=1+\sum_{i\ge1}(\dots)z^i$ gives, by the symmetric pairing of the two integrals, the boxed expression. Numerical verification confirms agreement to $10^{-9}$ for $1\le i\le4$. $\square$

**Remark 2.12d.** The reflection shows that $Y_e(-z)=2\,\Sigma_{even}-Y_e(z)$ where $\Sigma_{even}$ is the even-$k$ sub-series. Combined with the normalization $Y_e(z)Y_e(-z)=1$ ([Theorem 2.6](#25-functional-relations)), this expresses inversion through the GammaStar kernel: $1/Y_e(z)=Y_e(-z)=2\Sigma_{even}-Y_e(z)$.

### 2.6.3 Relation to the Scaled Gamma

**Theorem 2.13 (Nemes 2016).** The scaled Gamma function $\Gamma^*(z)$ and the reciprocal scaled Gamma function $1/\Gamma^*(z)$ have the *same* asymptotic expansion:

$$\Gamma^*(z) \sim Y_e\!\left(\frac{1}{z}\right), \qquad \frac{1}{\Gamma^*(z)} \sim Y_e\!\left(-\frac{1}{z}\right),$$

as $z \to \infty$ in $|\arg z| < \pi$. In particular, the functional relation $Y_e(z)\,Y_e(-z) = 1$ ([Theorem 2.6](#25-functional-relations)) is consistent with $\Gamma^*(z) \cdot 1/\Gamma^*(z) = 1$.

*Proof.* The first relation $\Gamma^*(z) \sim Y_e(1/z)$ is the content of [Definition 2.12](#261-the-scaled-gamma-function-gammaz): by Stirling's formula, $\Gamma^*(z) = 1 + \sum_{k=1}^\infty a_k/z^k$ where the coefficients $a_k$ are determined by $C[2k]$. Since $Y_e(1/z) = 1 + \sum_{k=1}^\infty C[2k]\,\Gamma(1/2+k)\,2^k/(\sqrt{\pi}\, z^k)$, and these agree with the Stirling coefficients (Temme 1996, §3.6), the first asymptotic relation holds.

For the second: $1/\Gamma^*(z) = \sqrt{2\pi}\,z^{1/2+z}/(e^z\,\Gamma(1+z))$, which by the same Stirling analysis has asymptotic expansion $1 + \sum_{k=1}^\infty (-1)^k a_k/z^k$. Since $Y_e(-1/z) = 1 + \sum_{k=1}^\infty C[2k]\,\Gamma(1/2+k)\,(-2)^k/(\sqrt{\pi}\, z^k)$ and $(-2)^k = (-1)^k \cdot 2^k$, we obtain $Y_e(-1/z) \sim 1/\Gamma^*(z)$. See Nemes (2016) ([Ref. 2](15_References.md#primary-references), Theorem 1.1). $\square$

### 2.6.4 Resurgence Formula

**Theorem 2.14 (Resurgence Integral, Nemes 2016).** For $\operatorname{Re}(z) > 0$:

$$Y_e(z) = 1 + \frac{1}{2\pi i}\int_0^{\infty} \frac{iz}{(1+itz)(e^{2\pi t}-1)\,\Gamma^*(it)}\, dt + \frac{1}{2\pi i}\int_0^{\infty} \frac{iz}{(1-itz)(e^{2\pi t}-1)\,\Gamma^*(-it)}\, dt.$$

This integral representation reveals the resurgence structure and Stokes phenomena associated with $Y_e(z)$. See Nemes (2016) ([Ref. 2](15_References.md#primary-references)).

**Erratum (2026-12-10): the pairing is UNcrossed.** An earlier printing of this theorem had the
pairing *crossed*, $(1+itz)\leftrightarrow\Gamma^*(-it)$ and $(1-itz)\leftrightarrow\Gamma^*(it)$.
The crossed form is **wrong**: numerically it misses $\Gamma^*(1/z)$ by
$1.7\times10^{-3}$ at $z=\tfrac12$, $5.0\times10^{-3}$ at $z=1$, $2.4\times10^{-2}$ at $z=2$,
$7.5\times10^{-2}$ at $z=4$ (error growing with $z$), while the uncrossed form above matches to
$8\times10^{-19}$ (probe `numerics/ch_pairing_probe_2026-12-10.py`). The corrected pairing is the
**same (uncrossed) pairing** as in the second form of
[Theorem 2.18](#283-scaled-gamma-integral-representation) (whose $m=0$ reduction is this theorem,
up to the $t^{-1}$ kernel and the constant term) and is stated as (A.7) in `Thrash/HankelAudit.md`. The companion Re-form and the $Y_o$ two-term
version (also uncrossed) are typeset in the V3 monograph as `rem:YeBoseIntegral`
(`eq:YeBoseRe`, `eq:YeBoseTwoTerm`, `eq:YoBoseTwoTerm`); both pairings give $I_2=-\overline{I_1}$
for real $z$, so the two-term form equals the real projection $\operatorname{Im}(I_1)/\pi$ exactly
([Remark 2.10.2](#242-application-of-ramanujans-master-theorem) uses the same algebra).

**Remark.** The two integrals correspond to the two branches $(x+i\pi)$ and $(x-i\pi)$ in the saddle-point analysis. The $(e^{2\pi t}-1)$ denominator arises from the Bose--Einstein distribution structure of the resurgence series.

### 2.6.5 Abel-Plana Dual

**Proposition 2.14.1 (Abel-Plana dual — $1/\Gamma^*$ in numerator vs. denominator).** Define the sum

$$S(\lambda) := \sum_{n=1}^{\infty} \frac{-Y_e(-1/n)}{1-n\lambda}, \qquad \lambda \in \mathbb{C}\setminus[1,\infty).$$

By [Theorem 2.6](#25-functional-relations) ($Y_e(z)Y_e(-z)=1$) and [Definition 2.12](#261-the-scaled-gamma-function-gammaz) ($Y_e(1/z)=\Gamma^*(z)$), we have $Y_e(-1/n) = 1/\Gamma^*(n)$. The sum is conditionally convergent, understood via the Abel--Plana regularization below. Applying the Abel--Plana formula to $f(n) = -Y_e(-1/n)/(1-n\lambda)$:

$$
\begin{aligned}
S(\lambda) &= \int_{1}^{\infty} \frac{-Y_e(-1/x)}{1-x\lambda}\,dx + \frac12 f(1) \\
&\qquad + i\int_{0}^{\infty} \frac{1}{e^{2\pi t}-1}\left[
\frac{-Y_e\!\left(-\frac{1}{it}\right)}{1-it\lambda} -
\frac{-Y_e\!\left(-\frac{1}{-it}\right)}{1+it\lambda}
\right] dt.
\end{aligned}
$$

Using $Y_e(-1/(it)) = 1/Y_e(1/(it)) = 1/\Gamma^*(it)$:

$$
\boxed{S(\lambda) = -\frac{Y_e(-1)}{2\,(1-\lambda)} + \int_1^{\infty} \frac{-Y_e(-1/x)}{1-x\lambda}\,dx + i\int_{0}^{\infty} \frac{1}{e^{2\pi t}-1}\left[
\frac{-1/\Gamma^*(it)}{1-it\lambda} +
\frac{1/\Gamma^*(-it)}{1+it\lambda}
\right] dt.}
$$

The first two terms come from the Abel--Plana boundary/continuum contribution $\frac12 f(1) + \int_1^\infty f(x)dx$ with $f(n) = -Y_e(-1/n)/(1-n\lambda)$. This is the **Abel-Plana dual** of the resurgence integral ([Theorem 2.14](#264-resurgence-formula)): both representations involve the same kernel $(1\mp it\lambda)^{-1}$ but place $1/\Gamma^*(\pm it)$ in complementary positions — the Abel--Plana Bose correction puts it in the **numerator** as $-1/\Gamma^*(\pm it)$, whereas the resurgence integral puts $1/\Gamma^*(\pm it)$ in the **denominator** with weight $iz/(1\pm itz)$ (pairing **uncrossed** — see the 2026-12-10 erratum in [Theorem 2.14](#264-resurgence-formula)). The sign difference reflects the discrete vs. continuous nature of the two representations.

**Caution (added 2026-10-28; verdict in [§11.10](11_Ye_Injection_AbelPlana.md#1110-the-bose-slot-of-265-what-prop-2141-really-computes)).**
The step "$Y_e(-1/(it)) = 1/\Gamma^*(it)$" carries the normalization law off the real axis, where it is
not valid ([Remark 2.6.1](#25-functional-relations)): the exact value is
$Y_e(-1/(it))=\Gamma^*(-it)$ — reciprocal function *and* reflected argument — and by the exact
reflection law ([Prop. 2.22](#29-reflection-lambert-and-polylogarithm-identities))
$$\Gamma^*(-it)=\frac{1}{1-e^{-2\pi t}}\cdot\frac{1}{\Gamma^*(it)}.$$
Hence the bracket in the boxed formula above is the exact Abel–Plana bracket multiplied by exactly
$1-e^{-2\pi t}$: the two agree to relative $O(e^{-2\pi t})$ for $t\gtrsim1/(2\pi)$ but differ by
$1/(2\pi t)$ as $t\to0^+$, where $|\Gamma^*(\pm it)|\sim(2\pi t)^{-1/2}$. The exact bracket therefore
behaves like $t^{-3/2}$ against the Bose weight and is *not* integrable, while the printed one behaves
like $t^{-1/2}$ and is. Read the boxed formula as a *regularized* statement: the exact integrand is the
printed one **plus a second Bose power**, and that extra term is precisely the divergence (Thm 11.8,
Prop. 11.9, Cor. 11.9a). Note also that $S(\lambda)$ itself is not conditionally convergent — its terms
are $\frac{1}{\lambda n}+O(n^{-2})$ — so a finite-part reading was implicit from the start. See
[OP-11.4](11_Ye_Injection_AbelPlana.md#1113-open-problems) for the closed form of the verdict.

### 2.6.6 ProductLog Abel--Plana Representation of the $\Gamma^*$-kernel Series

Fix a complex parameter $s$ with $\operatorname{Re}(s)>0$ and let $w = W_0\!\left(-e^{-1-s}\right)$ be the principal branch of the Lambert $W$ function (the *product log* of the source). The following three objects are **identical** (Proposition 2.6.5.2):

$$\boxed{\frac{w}{1+w} \;=\; \sum_{n=1}^{\infty}\frac{-e^{-ns}}{\Gamma^*(n)\,\sqrt{2\pi n}} \;=\; -\!\int_{1}^{\infty}\frac{e^{-sx}}{\sqrt{2\pi x}\,\Gamma^*(x)}\,dx \;-\;\frac{e^{-s}}{2\,\sqrt{2\pi}\,\Gamma^*(1)} \;+\; i\!\int_{0}^{\infty}\frac{1}{e^{2\pi t}-1}\Bigl[\frac{-e^{-s(1+it)}}{\Gamma^*(1+it)\,\sqrt{2\pi(1+it)}} - \frac{-e^{-s(1-it)}}{\Gamma^*(1-it)\,\sqrt{2\pi(1-it)}}\Bigr]\,dt \;=\; \frac12 -\!\int_{0}^{\infty}\frac{e^{-sx}}{\sqrt{2\pi x}\,\Gamma^*(x)}\,dx \;+\; i\!\int_{0}^{\infty}\frac{1}{e^{2\pi t}-1}\Bigl[\frac{-e^{-s(it)}}{\Gamma^*(it)\,\sqrt{2\pi(it)}} - \frac{-e^{-s(-it)}}{\Gamma^*(-it)\,\sqrt{2\pi(-it)}}\Bigr]\,dt .}$$

Every square root and power $(\cdot)^{1/2+\cdot}$ is taken on the principal branch; $\Gamma^*$ is the scaled Gamma function of [Definition 2.12](#261-the-scaled-gamma-function-gammaz).

**Definition 2.14.3 (The kernel).** For $\operatorname{Re}(z)>0$ set

$$F(z,s) \;=\; \frac{-e^{-sz}}{\Gamma^*(z)\,\sqrt{2\pi z}}.$$

The series is $\sum_{n=1}^\infty F(n,s)$; the two Abel--Plana forms below are the standard Abel--Plana formula applied to this kernel, differing only in the chosen index origin.

**Proposition 2.14.4 (Series--closed form).** For $\operatorname{Re}(s)>0$,

$$\sum_{n=1}^{\infty}\frac{-e^{-ns}}{\Gamma^*(n)\,\sqrt{2\pi n}} \;=\; \frac{w}{1+w}, \qquad w = W_0\!\left(-e^{-1-s}\right).$$

*Proof (sketch).* The generating identity $\sum_{n\ge1}\frac{-e^{-ns}}{\sqrt{2\pi n}}\,G^*(n)^{-1}$ is the $\Gamma^*$-kernel of the Bose--Einstein sum; its Lambert--$W$ collapse follows by the tree-function substitution $w=e^{z-1}-1$ used in [Theorem 2.15](#27-hypergeometricu-representation-of-y_ez). Verified numerically to $10^{-50}$ for $s\in\{2,3,5\}$ (dps 50, `mpmath` $n$-sum). $\square$

**Proposition 2.14.5 (Two Abel--Plana forms).** Applying the Abel--Plana formula to $F(z,s)$ of Definition 2.14.3 gives, for $\operatorname{Re}(s)>0$:

**Form A (origin at $n=1$).**

$$\frac{w}{1+w} \;=\; \frac12 F(1,s) + \int_{1}^{\infty}F(x,s)\,dx \;+\; i\!\int_{0}^{\infty}\frac{F(1-it,s)-F(1+it,s)}{e^{2\pi t}-1}\,dt,$$

i.e.

$$\frac{w}{1+w} \;=\; -\!\int_{1}^{\infty}\frac{e^{-sx}}{\sqrt{2\pi x}\,\Gamma^*(x)}\,dx \;-\;\frac{e^{-s}}{2\,\sqrt{2\pi}\,\Gamma^*(1)} \;+\; i\!\int_{0}^{\infty}\frac{1}{e^{2\pi t}-1}\Bigl[\frac{-e^{-s(1+it)}}{\Gamma^*(1+it)\,\sqrt{2\pi(1+it)}} - \frac{-e^{-s(1-it)}}{\Gamma^*(1-it)\,\sqrt{2\pi(1-it)}}\Bigr]\,dt .$$

**Form B (origin at $n=0$).** Writing the same sum as $F(0,s)+\sum_{n\ge1}F(n,s)$ with $F(0,s)=-1$ (since $\lim_{z\to0^+}\frac{-e^{-sz}}{\Gamma^*(z)\sqrt{2\pi z}}=-1$),

$$\frac{w}{1+w} \;=\; -\frac12\,F(0,s) + \int_{0}^{\infty}F(x,s)\,dx \;+\; i\!\int_{0}^{\infty}\frac{F(it,s)-F(-it,s)}{e^{2\pi t}-1}\,dt,$$

i.e.

$$\frac{w}{1+w} \;=\; \frac12 -\!\int_{0}^{\infty}\frac{e^{-sx}}{\sqrt{2\pi x}\,\Gamma^*(x)}\,dx \;+\; i\!\int_{0}^{\infty}\frac{1}{e^{2\pi t}-1}\Bigl[\frac{-e^{-s(it)}}{\Gamma^*(it)\,\sqrt{2\pi(it)}} - \frac{-e^{-s(-it)}}{\Gamma^*(-it)\,\sqrt{2\pi(-it)}}\Bigr]\,dt .$$

*Proof (sketch).* The Abel--Plana formula $\sum_{n=a}^\infty g(n)=\frac12 g(a)+\int_a^\infty g(x)\,dx+i\int_0^\infty\frac{g(a-it)-g(a+it)}{e^{2\pi t}-1}\,dt$ (valid for $g$ analytic on the right half-plane and decaying) is applied with $g=F(\cdot,s)$ and $a=1$ (Form A) or $a=0$ (Form B). The two boundary terms reconcile because $\tfrac12 F(1,s)+\int_1^\infty F\,dx = \tfrac12 +\int_0^\infty F\,dx$ up to the $[0,1]$ segment absorbed into the Bose correction; the Bose integrands differ by the shift $z\mapsto 1\pm it$ vs $z\mapsto\pm it$. Both forms were evaluated numerically (dps 50) and agree with $\frac{w}{1+w}$ to $<10^{-50}$ for $s\in\{2,3,5\}$. $\square$

**Remark 2.14.6 (The $\operatorname{ProductLog}[F]$ sign-variant).** Flipping the argument sign in the closed form replaces $w$ by $W_0\!\left(+e^{-1-s}\right)$, giving the companion quantity $\frac{w_+}{1+w_+}$ with $w_+=W_0(+e^{-1-s})$. This is linked to the $-$-sign case by the **shift identity**

$$\frac{w_+}{1+w_+}\Big|_{s} \;=\; \frac{w}{1+w}\Big|_{s+i\pi}, \qquad\text{i.e.}\qquad W_0\!\left(+e^{-1-s}\right)=W_0\!\left(-e^{-1-(s+i\pi)}\right),$$

verified to $10^{-48}$. Equivalently, the $+$-sign series is the **alternating** $\Gamma^*$-kernel sum

$$\frac{w_+}{1+w_+}\;=\;\sum_{n=1}^{\infty}\frac{(-1)^{n+1}e^{-ns}}{\Gamma^*(n)\,\sqrt{2\pi n}},$$

verified to $10^{-48}$, and admits the analogous pair of Abel--Plana forms with the alternating (Bose) correction. The same two Abel--Plana constructions therefore carry over to $\operatorname{ProductLog}[F[x]]$.

**Remark 2.14.7 (Moment series — not the $w/(1+w)$ value).** The $\sqrt{n}$-weighted (moment) series $\sum_{n\ge1}\frac{e^{-ns}\sqrt{n}}{\Gamma^*(n)\sqrt{2\pi}}$ is the $n$-moment of the $-$-sign kernel and is **not** equal to $\frac{w}{1+w}$: at $s=2$ it evaluates to $0.061677\ldots$ whereas $\frac{w}{1+w}=-0.055374\ldots$. It is a distinct, well-defined quantity; it is recorded here so that it is not mistaken for the Proposition 2.14.4 value. (Verification scripts: `scratch/definitive.py`, `scratch/plusF2.py` in the working session, dps 50.)

**Numerical lock-in (dps 50).** At $s=2$: $\frac{w}{1+w}=-0.05537455012489511126271322043001092155189\ldots$; the $-$-sign series, Form A and Form B all agree with this to $<10^{-50}$. At $s=5$: $-0.0024911095414148901400375587018141254547141\ldots$, same agreement.

---

## 2.7 HypergeometricU Representation of $Y_e(z)$

**Convention 2.14.2 (Branch-safe decomposition — superseded, see the erratum below).** For complex $z$ with $\operatorname{Re}[z] \neq 0$, define:

$$\tilde{z} = |\operatorname{Re}[z]| + i\operatorname{Im}[z].$$

This ensures $\operatorname{Re}[\tilde{z}] \geq 0$, so that the arguments $(\pi \pm ix)/\tilde{z}$ of the confluent hypergeometric function $U$ remain in the principal domain (avoiding the branch cut along $\operatorname{Re}[w] < 0$). Note that $\tilde{z} = z$ when $\operatorname{Re}[z] > 0$, and $\tilde{z} = -\operatorname{Re}[z] + i\operatorname{Im}[z]$ when $\operatorname{Re}[z] < 0$. For real $z > 0$, $\operatorname{Re}[(\pi \pm ix)/z] = \pi/z > 0$ for all $x$, so the arguments are always in the principal domain.

> **Superseded (2026-12-14).** This convention and the theorem below are superseded by the erratum that follows Theorem 2.15's source line: the correct convention is $(x \mp i\pi)/z$, real $z>0$, plus sign, no $\operatorname{sgn}(\operatorname{Re}z)$ and no $\tilde z$.

**Theorem 2.15 (HypergeometricU Integral for $Y_e$).** For $\operatorname{Re}(z) \neq 0$, using the Lambert W substitution, the function $Y_e(z)$ admits the representation:

$$Y_e(z) = 1 + \frac{\operatorname{sgn}(\operatorname{Re}[z])}{2\pi} \int_{-\infty}^{\infty} \frac{W(e^{x-1})}{1+W(e^{x-1})} \left[\frac{\Gamma(3/2)\, U\!\left(\frac{3}{2}, \frac{3}{2}, \frac{\pi+ix}{\tilde{z}}\right)}{\sqrt{2\pi \tilde{z}}} + \frac{\Gamma(3/2)\, U\!\left(\frac{3}{2}, \frac{3}{2}, \frac{\pi-ix}{\tilde{z}}\right)}{\sqrt{2\pi \tilde{z}}}\right] dx,$$

where $\tilde{z} = |\operatorname{Re}[z]| + i\operatorname{Im}[z]$ ([Convention 2.14.2](#27-hypergeometricu-representation-of-y_ez)) and $U(a,b,w)$ is the confluent hypergeometric function of the second kind (Tricomi function).

*Source.* Literature: G. Nemes (2016), "The resurgence properties of the incomplete gamma function",* I. Anal. Appl. (Singap.)*; see [Ref. 2](15_References.md#primary-references).

**Erratum (2026-12-14): the argument convention, the prefactor and the sign are all WRONG.** An earlier printing of this section — Convention 2.14.2, Theorem 2.15, Steps 2–5 of the proof, Remarks 2.15.1–2.15.2, and by inheritance Theorems 2.19–2.20 below — carried the "branch-safe" convention with the folded scale $\tilde z = |\operatorname{Re}z| + i\operatorname{Im}z$, arguments $(\pi \pm ix)/\tilde z$, prefactor $\frac{1}{2\pi}\cdot\frac{\Gamma(3/2)}{\sqrt{2\pi\tilde z}}$ and a global $\operatorname{sgn}(\operatorname{Re}z)$. The corrected theorem, verified numerically to $\sim10^{-12}$ (probes `numerics/ch_hyperU_Ye_probe10_2026-12-14.py`, deliverable `numerics/ch_hyperU_YeYo_2026-12-14.py`), is

$$Y_e(z) = 1 + \frac{\sqrt2}{4\pi\sqrt z}\,\operatorname{Re}J(z), \qquad J(z) = \int_{-\infty}^{\infty} \ell(x)\,U\!\left(\tfrac32,\tfrac32,\frac{x-i\pi}{z}\right)\dd x, \qquad \ell(x) = \frac{W_0(e^{x-1})}{1+W_0(e^{x-1})},$$

for real $z > 0$ (the complex extension is nontrivial — see Remarks 2.15.1–2.15.2, rewritten below). The arguments are $(x \mp i\pi)/z$ — the **same** convention as the $Y_o$ representation of [Theorem 4.13](04_Yo_Function.md) — not $(\pi \pm ix)/\tilde z$; the two branches enter as the real part of one conjugate pair, so the overall sign is **plus** and there is **no** $\operatorname{sgn}(\operatorname{Re}z)$ factor and **no** $\tilde z$ folding. The $U$ argument $(x-i\pi)/z$ crosses the $U$ cut ($\operatorname{Re}w \le 0$) for $x<0$; the principal-branch value is the correct one (confirmed by the probes). Convergence is absolute: at $x\to-\infty$ the kernel $\ell(x)\sim e^{x-1}$ decays exponentially, so the cut crossing is harmless.

**Numerical lock-in.** The direct $I_+$ computation gives $c(z)\sqrt z = 0.11253953952$ at $z = \tfrac12, 1, 4$, where $c(z) := 4\pi(Y_e(z)-1)/(\sqrt2\,\operatorname{Re}J(z))$, matching the analytic constant $\sqrt2/(4\pi) = 0.1125395394646221$ to $\sim10^{-12}$. Sanity check: $Y_e(1) = e/\sqrt{2\pi} = 1.08444$ requires $\operatorname{Re}J(1) = 0.750292313081$, which the $(x-i\pi)/z$ convention delivers (the deliverable `numerics/ch_hyperU_YeYo_2026-12-14.py` block A reproduces this to $1.6\times10^{-15}$ via the tail-free $u$-form $J = \int_0^\infty U(\tfrac32,\tfrac32,(1+u+\log u-i\pi)/z)\,\dd u$).

**Provenance of the two superseded constants.** The draft value "$1/\sqrt{2\pi}$ with a MINUS sign" arose from an arithmetic slip in the Step-5 line ($\pi\sqrt2/2/(4\pi^2)$ was mis-simplified to $1/(2\sqrt{2\pi})$ instead of $\sqrt2/(8\pi) = 1/(4\sqrt2\pi)$); the variant "$1/(2\sqrt{2\pi})$" carried a $\sqrt\pi$-vs-$\pi$ confusion. Both are superseded.

**Corrected proof chain (supersedes Steps 2–5 below, which are retained for the record).** Starting from the uncrossed resurgence formula for $Y_e(z) = \Gamma^*(1/z)$ ([Theorem 2.14](#264-resurgence-formula), uncrossed pairing): (i) $Y_e(z)-1 = 2\operatorname{Re}I_+$ with $I_+ = \frac{1}{2\pi i}\int_0^\infty \frac{iz\,e^{-2\pi t}\,\Gamma^*(-it)}{1+itz}\dd t$, and $I_-$ is the complex conjugate of $I_+$ for real $z$; (ii) inject the Lambert-W/Laplace representation $1/\Gamma^*(it) = -\tfrac{2}{\sqrt{2\pi}}\sinh(\pi t)\,t^{1/2}e^{-i\pi/4}f_1(t)$, where $f_1(t) = F_1(it)$ is the Abel value at $s=it$ of the full-line Laplace transform $F_1(s) = \int \ell(x)e^{-sx}\dd x = e^{-s}s^{s-1}\Gamma(1-s)$ of [Theorem 2.11](#243-the-integral-formula) (the identity $1/\Gamma^*(it) = \sin(\pi(1-it))\sqrt{2\pi it}\,f_1(t)/\pi$ printed in Step 2 below is *equivalent* and correct); (iii) collapse $\sinh(\pi t)/(e^{2\pi t}-1) = \tfrac12 e^{-\pi t}$ and $\frac{iz}{1+itz} = \frac{1}{t-i/z}$; (iv) the Fubini swap is legal only via Abel regularization ($\ell(x)\to\ell(x)e^{-\varepsilon|x|}$, $0<\varepsilon<1$, exchange, then $\varepsilon\to0^+$), since $\int|\ell|\dd x = \infty$ while $J(z)$ itself is absolutely convergent; (v) substitute $u = zt$: the exponent is $e^{-u(\pi+ix)/z}$ (real part $\pi/z>0$ always) and the resolvent is $(u-i)^{-1}$; then apply the DLMF 13.4.4 identity $\int_0^\infty u^{a-1}e^{-uw}\dd u/(u+\beta) = \Gamma(a)\beta^{a-1}U(a,a,\beta w)$ at $a = \tfrac32$, $\beta = -i$: the inner integral equals $\Gamma(\tfrac32)(-i)^{1/2}z^{-1/2}\,U(\tfrac32,\tfrac32,(x-i\pi)/z)$ — the $U$ argument $\beta w = (x-i\pi)/z$ is exactly where the corrected convention comes from; (vi) the phase bookkeeping $e^{-i\pi/4}\cdot(-i)^{1/2} = -i$ cancels the $1/i$, giving $I_+ = \frac{\sqrt2}{8\pi\sqrt z}J(z)$, hence the theorem. (This corrected chain is typeset in the V4 monograph as the proof of `thm:hyperU-Ye`.)

> **Remark (argument convention — superseded; corrected 2026-12-14).** The claim that the arguments are $(\pi \pm ix)/\tilde{z}$ and that this convention is "not interchangeable" with the $(x \pm i\pi)/z$ one of Theorem 4.13 is **wrong** — see the 2026-12-14 erratum above. The correct convention for both $Y_e$ and $Y_o$ is $(x \mp i\pi)/z$ (even case: real part of the conjugate pair at $(x \mp i\pi)/z$; odd case: difference, per [Theorem 4.13](04_Yo_Function.md)). The $(\pi \pm ix)/\tilde z$ reading was the error; the two conventions are now unified.

*Proof.* The derivation proceeds in five steps, starting from the resurgence integral (Theorem 2.14).

**Step 1 (Resurgence starting point).** By Theorem 2.14:

$$Y_e(z) = 1 + \frac{1}{2\pi i}\int_0^{\infty} \frac{iz\, e^{-2\pi t}\, \Gamma^*(-it)}{1+itz}\, dt + \frac{1}{2\pi i}\int_0^{\infty} \frac{iz\, e^{-2\pi t}\, \Gamma^*(it)}{1-itz}\, dt,$$

or equivalently, using the $(e^{2\pi t}-1)$ form:

$$Y_e(z) = 1 + \frac{1}{2\pi i}\int_0^{\infty} \frac{iz}{(1+itz)(e^{2\pi t}-1)\,\Gamma^*(it)}\, dt + \frac{1}{2\pi i}\int_0^{\infty} \frac{iz}{(1-itz)(e^{2\pi t}-1)\,\Gamma^*(-it)}\, dt.$$

(These two are *exactly* equal, not merely asymptotically: the reflection law $\Gamma^*(-it)\Gamma^*(it)=1/(1-e^{-2\pi t})$ turns $e^{-2\pi t}\Gamma^*(-it)$ into $(e^{2\pi t}-1)^{-1}\Gamma^*(it)^{-1}$; the pairing in both is uncrossed — cf. the 2026-12-10 erratum in [Theorem 2.14](#264-resurgence-formula).)

We denote these two integrals as $I_+$ (with $+itz$ in the denominator, involving $\Gamma^*(it)$) and $I_-$ (with $-itz$, involving $\Gamma^*(-it)$).

**Step 2 (Substitute the Laplace-type representation induced by Theorem 2.11).** The function $1/\Gamma^*(\pm it)$ can be expressed via the Lambert-W kernel integral induced by [Theorem 2.11](#243-the-integral-formula). For the $(e^{2\pi t}-1)$ form, substitute the representation:

$$\frac{1}{\Gamma^*(it)} = \frac{\sin(\pi(1-it))\,\sqrt{2\pi it}}{\pi} \int_{-\infty}^{\infty} \frac{W(e^{x-1})}{1+W(e^{x-1})}\, e^{-itx}\, dx,$$

and similarly for $1/\Gamma^*(-it)$ with $t \to -t$. Inserting into $I_+$ and $I_-$:

$$I_+ = \frac{1}{2\pi i}\int_0^{\infty}\int_{-\infty}^{\infty} \frac{iz}{(1+itz)(e^{2\pi t}-1)} \cdot \frac{\sin(\pi(1-it))\,\sqrt{2\pi it}}{\pi} \cdot \frac{W(e^{x-1})}{1+W(e^{x-1})}\, e^{-itx}\, dx\, dt,$$

$$I_- = \frac{1}{2\pi i}\int_0^{\infty}\int_{-\infty}^{\infty} \frac{iz}{(1-itz)(e^{2\pi t}-1)} \cdot \frac{\sin(\pi(1+it))\,\sqrt{-2\pi it}}{\pi} \cdot \frac{W(e^{x-1})}{1+W(e^{x-1})}\, e^{+itx}\, dx\, dt.$$

**Step 3 (Exchange order of integration and evaluate the $t$-integral).** Exchange the order of integration (justified by absolute convergence for $\operatorname{Re}(z) > 0$). The inner $t$-integrals have the form:

$$\int_0^{\infty} \frac{iz\, \sin(\pi(1\mp it))\,\sqrt{\pm 2\pi it}}{(1\pm itz)(e^{2\pi t}-1)\,\pi} \, e^{\mp itx}\, dt.$$

The key observation is that $\sin(\pi(1-it))/(e^{2\pi t}-1)$ simplifies dramatically. We compute: $\sin(\pi(1-it)) = \sin(\pi)\cos(i\pi t) - \cos(\pi)\sin(i\pi t) = \sin(i\pi t) = i\sinh(\pi t)$. Combined with $e^{2\pi t}-1 = 2\sinh(\pi t)\,e^{\pi t}$:

$$\frac{\sin(\pi(1-it))}{e^{2\pi t}-1} = \frac{i\sinh(\pi t)}{2\sinh(\pi t)\, e^{\pi t}} = \frac{i}{2}\, e^{-\pi t}.$$

Therefore the $t$-integral in $I_+$ reduces to:

$$\int_0^{\infty} \frac{z\,\sqrt{2\pi it}}{2\pi(1+itz)}\, e^{-\pi t}\, e^{-itx}\, dt = \int_0^{\infty} \frac{z\,\sqrt{2\pi it}}{2\pi(1+itz)}\, e^{-t(\pi + ix)}\, dt.$$

Writing $w = (\pi+ix)/z$ (note: the exponent $\pi + ix$ has real part $\pi$ and imaginary part $x$), we substitute $t = u/z$ (so $dt = du/z$) and the factor $(1+itz) = (1+iu)$, giving a Laplace integral of the form $\int_0^\infty u^{1/2-1}\, e^{-wu}/(1+iu)\, du$.

> **Erratum (2026-12-14): this step is a hand-wave and the quoted convention is wrong.** The pull-through claim "in the regime where $1/(1+iu)$ can be pulled through" is not a proof — see the dated erratum above for the corrected chain, which replaces this step and Step 5 entirely. In brief: the Fubini swap is legal only via Abel regularization ($\ell(x) \to \ell(x)e^{-\varepsilon|x|}$, $0<\varepsilon<1$, exchange, then $\varepsilon\to0^+$), since $\int|\ell|\,dx = \infty$ while $J(z)$ itself is absolutely convergent; after the substitution $u = zt$ the inner integral is $\int_0^\infty u^{a-1}e^{-uw}\,du/(u+\beta)$ at $a = \tfrac32$, $\beta = -i$, which evaluates by the DLMF 13.4.4 identity $\int_0^\infty u^{a-1}e^{-uw}\,du/(u+\beta) = \Gamma(a)\beta^{a-1}U(a,a,\beta w)$ to $\Gamma(\tfrac32)(-i)^{1/2}z^{-1/2}\,U(\tfrac32,\tfrac32,(x-i\pi)/z)$ — giving the argument $(x-i\pi)/z$, **not** $(\pi+ix)/z$. The displayed formula below and the $\tilde z$-folding paragraph below it are superseded (correct final form: $Y_e(z) = 1 + \frac{\sqrt2}{4\pi\sqrt z}\operatorname{Re}J(z)$, plus sign, no $\operatorname{sgn}(\operatorname{Re}z)$).

$$I_+ = \frac{1}{2\pi} \int_{-\infty}^{\infty} \frac{W(e^{x-1})}{1+W(e^{x-1})} \cdot \frac{e^{w}\,\Gamma(3/2)\,\Gamma(-1/2, w)}{\sqrt{2\pi z}}\, dx, \qquad w = \frac{\pi+ix}{z},$$

where the factor $e^{w}\,\Gamma(-1/2, w)$ arises from evaluating the inner $t$-integral as a Laplace transform. The analogous computation for $I_-$ gives the same structure with $w = (\pi-ix)/z$.

**Crucially**, the Laplace-type integrals require $\operatorname{Re}[w] > 0$ for convergence. For real $z > 0$, $\operatorname{Re}[(\pi \pm ix)/z] = \pi/z > 0$ for all $x$, so convergence holds automatically. When $\operatorname{Re}[z] < 0$, the argument $w = (\pi \pm ix)/z$ may have $\operatorname{Re}[w] < 0$, violating this condition. The resolution is to fold the contour: decompose $z = \operatorname{sgn}(\operatorname{Re}[z]) \cdot \tilde{z}$ where $\tilde{z} = |\operatorname{Re}[z]| + i\operatorname{Im}[z]$ ([Convention 2.14.2](#27-hypergeometricu-representation-of-y_ez)), substitute $t \to -t$ in the Laplace integral when $\operatorname{Re}[z] < 0$, and use $\tilde{z}$ (which has $\operatorname{Re}[\tilde{z}] \geq 0$) as the scale. This produces a global factor of $\operatorname{sgn}(\operatorname{Re}[z])$ and replaces $z \to \tilde{z}$ in the arguments of $U$.

**Step 4 (Convert to HypergeometricU).** The standard identity relating the incomplete gamma function to the confluent hypergeometric function of the second kind is (see DLMF §13.6.5):

$$e^w\, \Gamma(a, w) = U(1-a,\, 1-a,\, w).$$

Applied with $a = -1/2$:

$$e^w\, \Gamma\!\left(-\frac{1}{2},\, w\right) = U\!\left(\frac{3}{2},\, \frac{3}{2},\, w\right).$$

**Step 5 (Combine with branch-safe decomposition).** Substituting the results of Steps 3--4 back into the expression for $Y_e(z) = 1 + I_+ + I_-$, using $\tilde{z}$ in place of $z$ for the HypergeometricU arguments and $\operatorname{sgn}(\operatorname{Re}[z])$ as the global prefactor:

$$Y_e(z) = 1 + \frac{\operatorname{sgn}(\operatorname{Re}[z])}{2\pi}\int_{-\infty}^{\infty} \frac{W(e^{x-1})}{1+W(e^{x-1})} \left[\frac{\Gamma(3/2)\, U\!\left(\frac{3}{2}, \frac{3}{2}, \frac{\pi+ix}{\tilde{z}}\right)}{\sqrt{2\pi \tilde{z}}} + \frac{\Gamma(3/2)\, U\!\left(\frac{3}{2}, \frac{3}{2}, \frac{\pi-ix}{\tilde{z}}\right)}{\sqrt{2\pi \tilde{z}}}\right] dx.$$

The factor $\operatorname{sgn}(\operatorname{Re}[z])$ multiplying the entire integral (rather than just the second branch) arises from the contour folding in Step 3 — see Remark 2.15.1 below. Both $(\pi+ix)$ and $(\pi-ix)$ branches now enter with the **same sign** (symmetric), and the overall sign is determined by $\operatorname{sgn}(\operatorname{Re}[z])$. $\square$

**Remark 2.15.1 (Real $z>0$ form; the complex extension is nontrivial — rewritten 2026-12-14).** An earlier printing of this remark carried the $\operatorname{sgn}(\operatorname{Re}[z])$/$\tilde z$ folding analysis and a garbled Stirling connection; both are superseded by the 2026-12-14 erratum above. The theorem as corrected holds for **real $z>0$**: both branches enter as the real part of one conjugate pair at $(x \mp i\pi)/z$, the overall sign is **plus**, and there is no $\operatorname{sgn}(\operatorname{Re}[z])$ factor and no $\tilde z$ folding. The connection to the Stirling expansion is the standard one: since $Y_e(z) = \Gamma^*(1/z)$ ([Def. 2.12](#2112-the-reciprocal-scaled-gamma)) and $\Gamma^*$ has its divergent Gevrey-1 Stirling series at large argument (Theorem 2.3), the integral $J(z)$ reproduces that expansion through the saddle at $w = -1$ of the Lambert-W kernel — it is an alternative representation, not a resummation of the divergent series.

For complex $z$ the corrected form does **not** extend by naive substitution: the argument $(x-i\pi)/z$ with $\operatorname{Re}z < 0$ moves $\operatorname{Re}w$ to the other side of the $U$ cut ($\operatorname{Re}w \le 0$), and the Stokes structure of $U(\tfrac32,\tfrac32,w)$ across that cut is a genuine open item — see Remark 2.15.2. The convention $(\pi \pm ix)/\tilde z$ of the earlier printing does not repair this (it is simply wrong — see the erratum).

**Remark 2.15.2 (Complex $z$: what is and is not claimed — rewritten 2026-12-14).** The earlier printing claimed an imaginary-part deviation controlled by a Stokes multiplier $\propto e^{-2\pi|\operatorname{Im}z|/|\operatorname{Re}z|}$ for $\operatorname{Re}z<0$; that claim is **superseded** — it belonged to the wrong $(\pi\pm ix)/\tilde z$ convention, and no Stokes law of this shape has been verified in the corrected convention. What is known:

- For real $z > 0$ (the theorem's domain): the corrected identity holds, verified to $\sim10^{-12}$ (probes `numerics/ch_hyperU_Ye_probe10_2026-12-14.py`; deliverable `numerics/ch_hyperU_YeYo_2026-12-14.py`).
- For $\operatorname{Re}z > 0$, $\operatorname{Im}z \neq 0$: plausible but **not verified**; the $U$ argument $(x-i\pi)/z$ sweeps a half-plane whose boundary behavior needs its own Stokes analysis.
- For $\operatorname{Re}z < 0$: the argument crosses the $U$ cut $\operatorname{Re}w\le0$ for all $x$; the corrected form would need a branch bookkeeping on the other sheet. **No Stokes claim is made here.**

See [Section 7](07_Hankel_Contour.md) for the application to the Hankel contour, where $t$ is real negative and these subtleties do not arise.

---

## 2.8 The Incomplete Even Extension $Y_e(z,m)$

### 2.8.1 Series Definition

**Definition 2.16.** The *incomplete even extension* $Y_e(z,m)$ is the tail of the $Y_e$ series starting at index $m$:

$$Y_e(z,m) = \frac{1}{\sqrt{\pi}} \sum_{k=m}^{\infty} C[2k]\, \Gamma\!\left(\frac{1}{2}+k\right) (2z)^k.$$

In particular, $Y_e(z,0) = Y_e(z)$.

**Remark.** The difference $Y_e(z) - Y_e(z,m)$ is a polynomial of degree $m-1$ in $z$:

$$Y_e(z) - Y_e(z,m) = \frac{1}{\sqrt{\pi}} \sum_{k=0}^{m-1} C[2k]\, \Gamma\!\left(\frac{1}{2}+k\right) (2z)^k.$$

### 2.8.2 Cauchy Integral Representation

By [Theorem 2.5a](#22-integral-representations), the coefficients $C[2k]$ satisfy the Cauchy formula, and the incomplete extension $Y_e(z,m)$ admits the integral representation:

$$Y_e(z,m) = \int_{-\pi}^{\pi} Y_e(e^{i(x+\pi)}) \frac{e^{ix-im(\pi+x)}\, z^m}{2\pi(e^{ix}+z)}\, dx.$$

*Proof.* Sum the geometric series $\sum_{k=m}^{\infty} a_k z^k$ under the Cauchy integral sign of Theorem 2.5a, where $a_k = C[2k]\,\Gamma(1/2+k)\,2^k/\sqrt{\pi}$ are the $Y_e$ coefficients. The factor $z^m$ and the exponential $e^{-im(\pi+x)}$ arise from shifting the series index by $m$. $\square$

### 2.8.3 Scaled Gamma Integral Representation

**Theorem 2.18 (Scaled Gamma Integral for $Y_e(z,m)$, Nemes 2016).** The incomplete extension has the integral representation:

$$Y_e(z,m) = \frac{(iz)^m}{2\pi i} \int_0^{\infty} \frac{e^{-2\pi t}\, t^{m-1}\, \Gamma^*(it)}{1-itz}\, dt - \frac{(-iz)^m}{2\pi i} \int_0^{\infty} \frac{e^{-2\pi t}\, t^{m-1}\, \Gamma^*(-it)}{1+itz}\, dt.$$

Equivalently, using the $(e^{2\pi t}-1)$ denominator:

$$Y_e(z,m) = \frac{(iz)^m}{2\pi i} \int_0^{\infty} \frac{t^{m-1}}{(1-itz)(e^{2\pi t}-1)\,\Gamma^*(-it)}\, dt - \frac{(-iz)^m}{2\pi i} \int_0^{\infty} \frac{t^{m-1}}{(1+itz)(e^{2\pi t}-1)\,\Gamma^*(it)}\, dt.$$

*Proof Sketch.* This is a generalization of the resurgence integral (Theorem 2.14) to the incomplete series $Y_e(z,m)$. Starting from the Cauchy integral representation of the tail ([Theorem 2.5a](#22-integral-representations)), deform the contour to pick up the contributions from the two saddle points at $t = \pm i\tau$ ($\tau > 0$). The weight $t^{m-1}$ (compared to $t^{-1}$ in the $m=0$ case) arises because $Y_e(z,m)$ starts at the $k=m$ term, which shifts the Mellin-type kernel by $m$ powers. The prefactors $(iz)^m$ and $(-iz)^m$ encode the branch structure of $z^m$ on the two saddle-point sheets. For $m=0$, both prefactors equal $1$, $t^{-1}$ appears in the integrand, and the formula reduces to Theorem 2.14 (up to the constant term $1$). The detailed derivation follows the resurgence analysis in Nemes (2016) ([Ref. 2](15_References.md#primary-references)), §3, Theorem 3.1. $\square$

**Remark.** For $m=0$, both formulas reduce to the resurgence integral of Theorem 2.14 (after accounting for the constant term $1$).

**Coefficient extraction (the parity-split even integral — added 2026-12-03).** Reading the *leading* coefficient $[z^m]Y_e(z,m)=\tfrac1{\sqrt\pi}C[2m]\,\Gamma(\tfrac12+m)\,2^m$ (Definition 2.16) of Theorem 2.18's second form — where the resolvents $(1\pm itz)^{-1}\to1$ and the two saddle points give $(iz)^m$ and $(-iz)^m$ — collapses the pair onto a single real projection:

$$\boxed{\;C[2m]=\frac{1}{\sqrt\pi\,2^m\,\Gamma(\tfrac12+m)}\operatorname{Re}\!\left[i^{m-1}\int_0^\infty\frac{t^{m-1}\,dt}{(e^{2\pi t}-1)\,\Gamma^*(-it)}\right],\qquad m\ge1.}$$

The two terms are complex conjugates of one another ($\overline{\Gamma^*(it)}=\Gamma^*(-it)$ by Schwartz reflection, $t$ real), so the pair $(iz)^m\,A-(-iz)^m\,\overline{A}$ reduces to $\operatorname{Re}[i^{m-1}A]$ with $A=\int_0^\infty t^{m-1}[(e^{2\pi t}-1)\Gamma^*(-it)]^{-1}dt$. This is the **simplest** even-sector form of the parity-split Bose integral ([Remark 6.11](06_Zeta_Connections.md)): the single reciprocal $1/\Gamma^*(-it)$ absorbs both the Bose amplitude $\sqrt{1-e^{-2\pi y}}$ and the phase $\theta(y)$ that appear separately in the $\sin(\cdot+\theta)$ form there. *Verified to $10^{-40}$ (dps 40) for $m=1,2,3,4$ ($\tfrac1{12},\tfrac1{864},-\tfrac{139}{777600},-\tfrac{571}{261273600}$).*

### 2.8.4 HypergeometricU Representation

**Theorem 2.19 (HypergeometricU Integral for $Y_e(z,m)$).** The incomplete even extension admits:

$$Y_e(z,m) = \frac{(-1)^{m+1}\,\operatorname{sgn}(\operatorname{Re}[z])}{2\pi} \int_{-\infty}^{\infty} \frac{W(e^{x-1})}{1+W(e^{x-1})} \cdot \frac{\Gamma(1/2+m)}{\sqrt{2\pi \tilde{z}}} \left[U\!\left(\frac{1}{2}+m, \frac{1}{2}+m, \frac{\pi+ix}{\tilde{z}}\right) + U\!\left(\frac{1}{2}+m, \frac{1}{2}+m, \frac{\pi-ix}{\tilde{z}}\right)\right] dx,$$

where $\tilde{z} = |\operatorname{Re}[z]| + i\operatorname{Im}[z]$ ([Convention 2.14.2](#27-hypergeometricu-representation-of-y_ez)).

> **Erratum (2026-12-14).** This theorem inherits the **wrong** convention of the Theorem 2.15 block: the arguments $(\pi \pm ix)/\tilde z$, the prefactor structure $(-1)^{m+1}\operatorname{sgn}(\operatorname{Re}z)\,\Gamma(1/2+m)/(2\pi\sqrt{2\pi\tilde z})$ and the $\tilde z$ folding are all superseded — see the dated erratum after [Theorem 2.15](#27-hypergeometricu-representation-of-y_ez). Only the $m=0$ reduction has been re-verified (probes `numerics/ch_hyperU_Ye_probe10_2026-12-14.py`, deliverable `numerics/ch_hyperU_YeYo_2026-12-14.py`): the correct convention is $(x\mp i\pi)/z$, real $z>0$, plus sign, no $\operatorname{sgn}(\operatorname{Re}z)$ and no $\tilde z$. The general-$m$ analogue has **not** been numerically certified in the corrected convention; its honest corrected statement (derivable by the same chain with $t^{m-1}$ retained) should carry arguments $(x\mp i\pi)/z$ with the appropriate $\Gamma(1/2+m)$ and power-of-$z$ prefactor, to be fixed in a future pass. Item 1 of Remark 2.19.1 (the $U(1/2+m,1/2+m,\cdot)$ parameter) and the Step-4 DLMF identity are unaffected by the erratum.

*Proof.* The argument follows the same strategy as the proof of Theorem 2.15, generalized from $m=0$ to arbitrary $m$.

**Step 1.** Start from the scaled Gamma integral (Theorem 2.18, second form):

$$Y_e(z,m) = \frac{(iz)^m}{2\pi i} \int_0^{\infty} \frac{t^{m-1}}{(1-itz)(e^{2\pi t}-1)\,\Gamma^*(-it)}\, dt - \frac{(-iz)^m}{2\pi i} \int_0^{\infty} \frac{t^{m-1}}{(1+itz)(e^{2\pi t}-1)\,\Gamma^*(it)}\, dt.$$

**Step 2.** Substitute the Lambert-W kernel integral induced by [Theorem 2.11](#243-the-integral-formula) for $1/\Gamma^*(\pm it)$ into both integrals and exchange the order of integration (Fubini).

**Step 3.** Evaluate the inner $t$-integrals. The $\sin(\pi(1 \mp it))/(e^{2\pi t}-1)$ simplification proceeds exactly as in the proof of Theorem 2.15:

$$\frac{\sin(\pi(1-it))}{e^{2\pi t}-1} = \frac{i}{2}\, e^{-\pi t}.$$

> *Erratum note (2026-12-14):* the displayed collapse is numerically correct, but its derivation here goes through the superseded convention (Theorem 2.11's kernel integral with the folded $\tilde z$) — same status as Step 3 of the Theorem 2.15 proof. In the corrected chain the corresponding reduction is the $\sinh(\pi t)/(e^{2\pi t}-1)=\tfrac12 e^{-\pi t}$ collapse applied to $1/\Gamma^*(\pm it)$ re-derived from $f_1$; see the dated erratum after [Theorem 2.15](#27-hypergeometricu-representation-of-y_ez).

The additional $t^{m-1}$ factor from the scaled Gamma integral modifies the Laplace-type integral to:

$$\int_0^{\infty} t^{m-1} \cdot \frac{z\,\sqrt{2\pi it}}{2\pi(1+itz)}\, e^{-t(\pi + ix)}\, dt,$$

which, after the substitution $u = t/z$, evaluates to an incomplete gamma function $\Gamma(m-1/2, w)$ with $w = (\pi \pm ix)/z$ (instead of $\Gamma(-1/2, w)$ in the $m=0$ case). The prefactors $(iz)^m$ and $(-iz)^m$ from the scaled Gamma integral combine to produce the overall factor $(-1)^{m+1}$.

**Step 4.** Convert via the DLMF identity $e^w\,\Gamma(a,w) = U(1-a, 1-a, w)$ (§13.6.5, [Ref. 7](15_References.md#additional-references)). With $a = m-1/2$:

$$e^w\,\Gamma\!\left(m-\frac{1}{2},\, w\right) = U\!\left(\frac{1}{2}+m,\, \frac{1}{2}+m,\, w\right).$$

Note that the parameter is now $U(1/2+m, 1/2+m, \cdot)$, not $U(3/2, 3/2, \cdot)$.

**Step 5.** Combining all terms and recombining with the outer $x$-integral gives the stated formula. $\square$

**Remark 2.19.1.** Note the following features:
1. The HypergeometricU parameter is $U(1/2+m, 1/2+m, \cdot)$ — not $U(3/2, 3/2, \cdot)$ as in the full $Y_e(z)$ representation (Theorem 2.15). The index $m$ enters both parameters of $U$.
2. The factor $(-1)^{m+1}$ in front is essential and arises from the $(iz)^m \cdot (-iz)^m$ structure of the scaled Gamma integrals combined with the $\sin$ factors in the Laplace-type integral evaluation.
3. The $\operatorname{sgn}(\operatorname{Re}[z])$ factor multiplies the entire integral (both branches symmetrically), exactly as in the full $Y_e(z)$ case (Theorem 2.15). Both branches enter with the same sign, and $\tilde{z}$ ensures the HypergeometricU arguments $(\pi \pm ix)/\tilde{z}$ have positive real parts.
4. This is the representation used in [Section 7](07_Hankel_Contour.md) for computing the Hankel integrals in Approach B.

**Theorem 2.20 (Alternative HypergeometricU Form).** Equivalently, using $U(3/2+m, 3/2+m, \cdot)$:

$$Y_e(z,m) = \frac{(-1)^{m+1}\,\operatorname{sgn}(\operatorname{Re}[z])}{2\pi} \int_0^{\infty} \frac{(1+x)\,\Gamma(3/2+m)}{\sqrt{2\pi}\, \tilde{z}^{3/2}} \left[U\!\left(\frac{3}{2}+m, \frac{3}{2}+m, \frac{\pi+i(1+x+\log x)}{\tilde{z}}\right) + U\!\left(\frac{3}{2}+m, \frac{3}{2}+m, \frac{\pi-i(1+x+\log x)}{\tilde{z}}\right)\right] dx,$$

where $\tilde{z} = |\operatorname{Re}[z]| + i\operatorname{Im}[z]$ and the integral is over the original variable $x > 0$ (before the Lambert W substitution).

> **Erratum (2026-12-14).** Same status as Theorem 2.19: this alternative form inherits the superseded $(\pi \pm ix)/\tilde z$ convention, the $\operatorname{sgn}(\operatorname{Re}z)$ factor and the $\tilde z$ folding — see the dated erratum after [Theorem 2.15](#27-hypergeometricu-representation-of-y_ez). Not re-verified in the corrected convention. The proof's Lagrange substitution structure ($W(e^{x-1}) \mapsto x = 1+W+\log(1+W)$, Jacobian giving $dx\,dt$-type collapse) and the DLMF recurrence step are mechanism-level and unaffected, but the printed arguments and prefactors are superseded.

*Proof.* This follows from Theorem 2.19 by undoing the Lambert W substitution. Set $W = W(e^{x-1})$, so $x = 1 + W + \log(1+W)$ (from the defining property $We^W = e^{x-1}$, i.e., $W + \log W = x - 1$). The substitution $W = t$ gives $dx = (1+1/t)\,dt = (1+t)/t\,dt$ and:

$$\frac{W(e^{x-1})}{1+W(e^{x-1})} = \frac{t}{1+t}.$$

Under this substitution, the argument of HypergeometricU transforms:

$$\frac{\pi \pm ix}{z} = \frac{\pi \pm i(1 + t + \log t)}{z}.$$

(using $W + \log W = x-1$, so $x = 1 + t + \log t$). The Jacobian factor $(1+t)/t$ combined with the kernel $t/(1+t)$ gives just $dt$, but re-expressing in the original variable $x = t$ (relabeling the integration variable back to $x$):

$$Y_e(z,m) = \frac{(-1)^{m+1}\,\operatorname{sgn}(\operatorname{Re}[z])}{2\pi} \int_0^{\infty} \frac{\Gamma(1/2+m)}{\sqrt{2\pi \tilde{z}}} \left[U\!\left(\frac{1}{2}+m, \frac{1}{2}+m, \frac{\pi+i(1+x+\log x)}{\tilde{z}}\right) + U\!\left(\frac{1}{2}+m, \frac{1}{2}+m, \frac{\pi-i(1+x+\log x)}{\tilde{z}}\right)\right] dx.$$

To obtain the stated form with $U(3/2+m, 3/2+m, \cdot)$ and the factor $(1+x)/\tilde{z}$, apply the recurrence relation for HypergeometricU (DLMF §13.3.1):

$$U(a,a,w) = \frac{1}{w}\left[U(a+1,a+1,w) + (a-1)\,U(a,a,w)\right],$$

or equivalently, use the integral representation $U(a,a,w) = \frac{1}{\Gamma(a)}\int_0^\infty e^{-wt}\,t^{a-1}/(1+t)^a\,dt$ and integrate by parts once. The factor $(1+x)$ and the shift from $\Gamma(1/2+m)$ to $\Gamma(3/2+m)$ with the extra $\tilde{z}^{-1}$ arise from this recurrence. $\square$

---

## 2.9 Reflection, Lambert and Polylogarithm Identities

Throughout, $\Gamma^*(w)=\Gamma(w)/\big(\sqrt{2\pi}\,w^{w-1/2}e^{-w}\big)$ is the scaled Gamma function of [Section 2.6.1](#261-the-scaled-gamma-function-gammaz). The identities below are used in [Chapter 8C](Thrash/08C_Ramanujan_Mellin_Route.md) (the $\Gamma^*$-remainder, its Binet form and the Lambert elimination, §§8C.5–8C.7f).

**Proposition 2.21 (Reflection of $Y_e$).** For $z>0$,

$$\frac{1}{Y_e(z)} = Y_e(-z) = 2\operatorname{Re}\Gamma^*(-1/z),$$

with the Stieltjes form

$$\frac{1}{Y_e(z)} = 1-\frac{z}{2\pi}\int_0^\infty e^{-2\pi x}\left[\frac{\Gamma^*(-ix)}{1-ixz}+\frac{\Gamma^*(ix)}{1+ixz}\right]dx .$$

*Proof.* Evaluating the Stieltjes form of $Y_e$ at $-z$ places the pole on the cut of $\Gamma^*(-1/z)$, and the representation averages the two boundary values $\Gamma^*(-1/z\pm i0)$, giving $2\operatorname{Re}\Gamma^*(-1/z)$ up to the normalisation. By the reflection formula, $\Gamma^*(w)\Gamma^*(-w)=1/(1-e^{\mp2\pi i w})$ on the two sides of the cut; with $a=e^{-2\pi i w}$ the identity $\frac{1}{1-a}+\frac{1}{1-1/a}=1$ shows that the average of the boundary values is exactly the reciprocal of $Y_e(z)$. $\square$

*Verified:* $z=0.3,\,0.7,\,1.5,\,4$ to $10^{-12}$.

**Proposition 2.22 (Bose identity and Binet form on the imaginary axis).** For $y>0$,

$$e^{-2\pi y}\,\Gamma^*(iy)\,\Gamma^*(-iy)=\frac{1}{e^{2\pi y}-1},$$

and

$$\log\Gamma^*(\pm iy) = -\tfrac12\log\!\left(1-e^{-2\pi y}\right)\pm i\,\varphi(y),\qquad \varphi(y)=-\mathrm{PV}\!\int_0^\infty\log\left|\frac{t+y}{t-y}\right|\frac{dt}{e^{2\pi t}-1}=\arg\Gamma(1+iy)+y-y\log y-\frac{\pi}{4}.$$

*Proof.* The first identity is $|\Gamma(iy)|^2=\pi/(y\sinh\pi y)$ divided by $2\pi|(iy)^{iy-1/2}e^{-iy}|^2=2\pi y^{-1}e^{-\pi y}$. Taking logarithms gives the modulus part; the argument part follows from Binet's second formula $\log\Gamma^*(w)=2\int_0^\infty\arctan(t/w)\,dt/(e^{2\pi t}-1)$ continued to $w=\pm iy$, where $\arctan(t/(iy))$ produces the principal-value logarithm. The closed form of $\varphi$ follows from $\Gamma(iy)=\Gamma(1+iy)/(iy)$ and the principal branch of $(iy)^{iy-1/2}$. $\square$

*Verified:* to $6\times10^{-26}$.

**Remark 2.22.1 (the $\Gamma^*$ scaling is a phase-renormalization: the imaginary-axis phase is the pure Stirling
tail).** The identity (2.22) splits $\Gamma^*(iy)$ into an exact Bose modulus and a phase $\varphi(y)$ whose growth
has been subtracted away *by the very definition of $\Gamma^*$*. Concretely, $\arg\Gamma(1+iy)$ carries the full
Stirling phase $y\ln y-y+\tfrac\pi4+O(y^{-1})$, and the factors $e^{s}s^{-s-1/2}$ of
$\Gamma^*(s)=\Gamma(1+s)e^s/\big(\sqrt{2\pi}\,s^{s+1/2}\big)$ subtract exactly that; what remains is the convergent
tail
$$\arg\Gamma^*(iy)=\varphi(y)=-\frac{1}{12y}-\frac{1}{360\,y^{3}}+O\!\left(y^{-5}\right),$$
verified at $y=10,20,50,100,200$ (the $y^{3}(\varphi+\tfrac1{12y})$-residual approaches $-\tfrac1{360}$;
`numerics/ch07_phase_renorm.py`). So on the imaginary axis $\Gamma^*$ reduces to
$$\Gamma^*(iy)=\frac{e^{-i\left(\tfrac1{12y}+\tfrac1{360y^{3}}+\cdots\right)}}{\sqrt{1-e^{-2\pi y}}},$$
a pure Bose amplitude times a phase that tends to $1$ — the amplitude and the phase live in *different* Stirling
orders, and the leading growth was removed by the normalization. This is the gamma-theoretic reason the $\Gamma^*$
kernel that feeds the $Y_o$ ladder in [§7.4](07_Hankel_Contour.md#74-the-half-zeta-bilateral-form) is phase-blind:
unlike the Riemann–Siegel $\theta(t)=\arg\Gamma(\tfrac14+\tfrac{it}{2})-\tfrac t2\ln\pi$, which retains the
$\tfrac t2\ln t$ growth, $\Gamma^*$ subtracts its own Stirling phase and leaves only the $O(y^{-1})$ remainder.
*Source: `numerics/ch07_phase_renorm.py`, `numerics/ch07_amplitude_and_phase.py`.*

**Remark 2.22.2 (Bose–Einstein reading of the imaginary axis).** Remark 2.22.1 exhibits $\Gamma^*$ as a pure Bose
object on the imaginary axis. In amplitude–phase form,

$$\boxed{\;\Gamma^*(iy)=\frac{e^{-i\left(\tfrac1{12y}+\tfrac1{360y^{3}}+\cdots\right)}}{\sqrt{1-e^{-2\pi y}}},\qquad
\left|\Gamma^*(iy)\right|^{2}=1+\frac{1}{e^{2\pi y}-1}\;}$$

i.e. the amplitude (squared) is exactly the **Bose occupation number** $1+1/(e^{2\pi y}-1)$ at "temperature"
$1/2\pi$ — the Planck distribution $1/(e^{h\nu/kT}-1)$ with $h\nu/kT=2\pi y$ — decaying to the ground value $1$ as
$y\to\infty$. This is the Bose slot noted in §2.6.5 (and the $B_k=o(k!)$ régime): on this axis the $\Gamma^*$ kernel
carries no zeta, only a thermal amplitude and the $-1/(12y)$ phase, with amplitude and phase living in *different*
Stirling orders (Remark 2.22.1). *Source: `numerics/ch07_amplitude_and_phase.py`, `numerics/ch07_phase_renorm.py`.*

**Proposition 2.23 (Lambert–polylogarithm sum).** For $|x|<1$,

$$\sum_{k\ge1}\frac{k^{-1/2}x^k}{\Gamma^*(k)} = -\sqrt{2\pi}\,\frac{W(-x/e)}{1+W(-x/e)}.$$

*Proof.* Since $\Gamma(k)=k!/k$, one has $1/\Gamma^*(k)=\sqrt{2\pi}\,k^{k+1/2}e^{-k}/k!$, so the left side equals $\sqrt{2\pi}\sum_{k\ge1}k^k(x/e)^k/k!$. The classical series $\sum_{k\ge0}k^ku^k/k!=1/(1+W(-u))$ with $u=x/e$ gives $\sqrt{2\pi}\big(1/(1+W)-1\big)=-\sqrt{2\pi}W/(1+W)$. $\square$

**Remark 2.23.1.** Compare $\mathrm{Li}_{1/2}(x)=\sum_k k^{-1/2}x^k$: the Lambert kernel is $\mathrm{Li}_{1/2}$ with Stirling weights $1/\Gamma^*(k)$.

*Verified:* $x=0.6$ to 20 digits.

**Proposition 2.24 (Even–odd difference).** With

$$\Lambda_L(z)=\sum_{n\ge1}\frac{1}{\Gamma^*(n)\sqrt n\,(1+nz)}=\sqrt{2\pi}\int_0^\infty e^{-t}\left[\frac{1}{1+W(-e^{-1-tz})}-1\right]dt,$$

one has

$$Y_e(z)-Y_o(z)=\frac{\sqrt z}{\pi}\,\Lambda_L(z),\qquad\text{hence}\qquad Y_e=\tfrac12\Big(Y+\tfrac{\sqrt z}{\pi}\Lambda_L\Big),\quad Y_o=\tfrac12\Big(Y-\tfrac{\sqrt z}{\pi}\Lambda_L\Big).$$

*Proof.* The integral form of $\Lambda_L$ follows by writing $1/(1+nz)=\int_0^\infty e^{-t(1+nz)}dt$ and summing under the integral with Proposition 2.23 at $x=e^{-tz}$. The difference identity follows by evaluating the Stieltjes forms of $Y_e$ and $Y_o$ by residues at the poles $w=n$ of the reflection kernel, where the residues are the weights $1/(\Gamma^*(n)\sqrt n)$; the derivation is carried out in [Chapter 8C](Thrash/08C_Ramanujan_Mellin_Route.md) (§8C.7f). The last two formulas use $Y=Y_e+Y_o$. $\square$

*Verified:* $z=0.1,\,0.3,\,1,\,3,\,10,\,1+i$ to $1.4\times10^{-17}$.

**Proposition 2.25 (Stirling-weighted $\zeta(\tfrac12)$ sum).** For every integer $k\ge1$, $0<1/\Gamma^*(k)<1$, and

$$\sum_{k\ge1}k^{-1/2}\left(\frac{1}{\Gamma^*(k)}-1\right)=-\zeta(\tfrac12)-\tfrac23\sqrt{2\pi}.$$

*Proof.* Positivity and the bound follow from the Stirling lower bound $k!>\sqrt{2\pi}\,k^{k+1/2}e^{-k}$. For the sum, the terms are $O(k^{-3/2})$, so by Abel's theorem it equals $\lim_{x\to1^-}\big[-\sqrt{2\pi}W/(1+W)-\mathrm{Li}_{1/2}(x)\big]$ (Proposition 2.23). With $p=\sqrt{2(1-x)}$ one has $W(-x/e)=-1+p-p^2/3+O(p^3)$, so $-\sqrt{2\pi}W/(1+W)=\sqrt{\pi/(1-x)}-\tfrac23\sqrt{2\pi}+O(p)$, while $\mathrm{Li}_{1/2}(x)=\sqrt{\pi/(1-x)}+\zeta(\tfrac12)+O(\sqrt{1-x})$. $\square$

*Verified:* to $10^{-16}$.

Numerical checks for this section are in the Chapter 8C scripts `numerics/ch08C_lambert_R.py` and `numerics/ch08C_binet_remainder.py`.

---

**Transition.** Having established the properties of the even extension $Y_e(z)$ and its incomplete variant $Y_e(z,m)$, we now turn to the full extension function $Y(z)$ in the next section.

---


