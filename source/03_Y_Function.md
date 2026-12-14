# 3. The Full Extension Function $Y(z)$

Building on the even extension $Y_e(z)$ from [Section 2](02_Ye_Function.md), we now define the full extension function $Y(z)$, which includes all coefficients $C[k]$ (both even and odd indexed).

## 3.1 Definition

**Definition 3.1.** For $|\arg z| < \pi$, the function $Y(z)$ extends $Y_e(z)$ by including both even and odd index coefficients:

$$Y(z) = \frac{1}{\sqrt{\pi}} \sum_{k=0}^{\infty} C[k]\, (2z)^{k/2}\, \Gamma\!\left(\frac{1+k}{2}\right), \qquad |\arg z| < \pi.$$

---

## 3.2 Integral Representations

**Theorem 3.2.** For $z > 0$:

$$Y(z) = \sqrt{\frac{2}{\pi z}} \int_1^{\infty} e^{-\frac{t-1-\log t}{z}}\, dt.$$

*Proof Sketch.* The integral arises from saddle point analysis. The exponent $-(t-1-\log t)/z$ has a unique minimum at $t=1$. The substitution $t = 1+u$ with rescaling produces a Gaussian integral that recovers the series of Definition 3.1 term by term. $\square$

**Theorem 3.3 (Saddle Point Transformation).** Via the implicit substitution $t - 1 - \log t = u^2/2$:

$$Y(z) = \sqrt{\frac{2}{\pi z}} \int_0^{\infty} e^{-\frac{u^2}{2z}} \sum_{k=0}^{\infty} C[k]\, u^k\, du = \frac{1}{\sqrt{\pi}} \sum_{k=0}^{\infty} C[k]\, (2z)^{k/2}\, \Gamma\!\left(\frac{1+k}{2}\right).$$

**Theorem 3.4 (Exponential Integral Form).** For $z > 0$:

$$Y(z) = \sqrt{\frac{2}{\pi z}}\, e^{1/z}\, E_{-1/z}\!\left(\frac{1}{z}\right),$$

where $E_n(x)$ denotes the generalized exponential integral.

*Proof.* $E_n(x) = \int_1^{\infty} e^{-xt}\, t^{-n}\, dt$. Substituting into Theorem 3.2:

$$Y(z) = \sqrt{\frac{2}{\pi z}} \int_1^{\infty} e^{(1-t+\log t)/z}\, dt = \sqrt{\frac{2}{\pi z}}\, e^{1/z} \int_1^{\infty} e^{-t/z}\, t^{1/z}\, dt = \sqrt{\frac{2}{\pi z}}\, e^{1/z}\, E_{-1/z}(1/z). \quad \square$$

**Definition 3.4.1 (Negative-axis branch).** For real $z\ne0$, declare the signed form
(principal $A$-branch), which on the lower side of the cut $(-\infty,0]$ gives the negative-axis branch:

$$
\boxed{Y_-(z) := \operatorname{sgn}(z)\,A(z) - \big(\operatorname{sgn}(z)-1\big)\,Y_e(z), \qquad
A(z)=e^{1/z}\sqrt{\frac{2}{\pi z}}\,E_{-1/z}\!\left(\frac{1}{z}\right).}
$$

For $z>0$: $\operatorname{sgn}(z)=1$ and $Y_-(z)=A(z)=Y(z)$. For $z<0$ the cut identity
$\operatorname{Re}A(z+i0)=Y_e(z)$ (verified numerically, Section 4) makes
$Y_-(z)=-A(z)+2Y_e(z)=A(z-i0)$, i.e. the continuation below the cut. Used in [Section 4](04_Yo_Function.md)
for the odd-sector negative-axis continuation. $\square$

**Theorem 3.4a (Incomplete Gamma Representation).** For $z > 0$:

$$Y(z) = \left(\frac{1}{z}\right)^{-1/z} \sqrt{\frac{2}{\pi z}}\, e^{1/z}\, \Gamma\!\left(\frac{1}{z},\frac{1}{z}\right) + \sqrt{\frac{2z}{\pi}}.$$

*Proof.* Using $E_n(x) = x^{n-1}\,\Gamma(1-n,x)$ and $\Gamma(a+1,x) = a\Gamma(a,x) + x^a e^{-x}$. $\square$

**Remark 3.4b (Nemes Asymptotic Coefficients).** Nemes (2016) gives the asymptotic expansion of the upper incomplete gamma function at coinciding argument:

$$\Gamma(z,z) \sim \sqrt{\frac{\pi}{2}}\, z^{z-1/2}\, e^{-z} \sum_{n=0}^{\infty} \frac{a[n]}{z^{n/2}},$$

with $a[0] = 1$, $a[1] = -\sqrt{2/\pi}\,/3$, $a[2] = 1/12$. Combining with Theorem 3.4a:

$$Y(z) = \sum_{n=0}^{\infty} a[n]\, z^{n/2} + \sqrt{\frac{2z}{\pi}} = 1 + \frac{2}{3}\sqrt{\frac{2z}{\pi}} + \sum_{n=2}^{\infty} a[n]\, z^{n/2}.$$

The $a[n]$ relate to $C[k]$ via $a[n] = C[n]/\sqrt{\pi}\cdot 2^{n/2}\,\Gamma((1+n)/2)$ for $n \ge 2$.

*Source.* G. Nemes (2016), "The resurgence properties of the incomplete gamma function", *I. Anal. Appl. (Singap.)*; see [Ref. 2](15_References.md#primary-references).

---

## 3.3 Relation to Lambert W Function

The coefficients $C[k]$ defining $Y(z)$ (Definition 3.1) also appear in the expansion of Lambert $W$ at its branch point. This is the fundamental link between the full extension $Y$ and the Lambert $W$ function.

**Theorem 3.5 (Jeffrey--Murdoch Formula).** For $|z|$ sufficiently small:

$$W\!\left(-e^{-1-z}\right) = -1 + \sum_{k=1}^{\infty} \frac{(-1)^{k-1}\,C[k-1]}{k}\,(2z)^{k/2}.$$

*Source.* D.J. Jeffrey and N. Murdoch (2017), "Stirling Numbers, Lambert W and the Gamma Function", see [Ref. 3](15_References.md#primary-references).

*Proof.* Lagrange inversion applied to $We^W = x$. $\square$

**Corollary 3.6.** Splitting into even and odd parts, with the even part denoted

$$\mathcal{E}(z) := \sum_{k=0}^{\infty} \frac{C[2k]\,(2z)^{\frac{1}{2}+k}}{1+2k} \;\left(\;= P_{\mathrm{even}}(2z)\;\right),$$

the odd part being $G_o^{-1}(z)$ ([Definition 4.3](04_Yo_Function.md#45-saddle-parametrization-and-g_o-1)):

$$W\!\left(-e^{-1-z}\right) = -1 + \mathcal{E}(z) - G_o^{-1}(z) = -1 + \sum_{k=0}^{\infty} \frac{C[2k]\,(2z)^{\frac{1}{2}+k}}{1+2k} - \sum_{k=0}^{\infty} \frac{C[2k+1]\,(2z)^{k+1}}{2(k+1)}.$$

*Caution.* The even part $\mathcal{E}(z)$ is **not** the inverse $G_e^{-1}$ of $G_e$: the latter is given by [Corollary 2.4.1](02_Ye_Function.md#22-integral-representations) with the branch factor
$G_e^{-1}(z)=\sum_k C[2k]\,(-1)^k(2z)^{\frac12+k}/((1+2k)\pi)$, so that
$$G_e^{-1}(z) = -i\,\mathcal{E}(-z)/\pi .$$
The $(-1)^k$ and the $\pi$ are not disposable.

---

## 3.4 Integral Representation via Lambert W

**Theorem 3.3a (Two-Sheet Saddle Uniformizer).** Let $\phi(t) := t - 1 - \log t$. For $x > 0$, the equation $\phi(t) = x$ has two real solutions expressed via Lambert W:

$$t_-(x) = -W_0(-e^{-1-x}) \in (0,1),\qquad t_+(x) = -W_{-1}(-e^{-1-x}) > 1.$$

Define $p(x) := (t_+(x)-t_-(x))/2$ and $q(x) := (t_+(x)+t_-(x))/2-1$. Then

$$t_+(p) = \frac{p e^p}{\sinh p},\qquad t_-(p) = \frac{p e^{-p}}{\sinh p},$$

and the common saddle action is

$$\boxed{\mathcal{G}(p) := \phi(t_\pm(p)) = p\frac{\cosh p}{\sinh p} - 1 + \log\!\frac{\sinh p}{p}.}$$

*Proof.* From $\phi(t_+) = \phi(t_-)$ we have $t_+ - t_- = \log(t_+/t_-)$. Substituting $t_\pm = 1+q\pm p$ gives $2p = \log\frac{1+q+p}{1+q-p}$, whence $1+q = p\coth p$. Using $t_+ = 1+q+p = p e^p/\sinh p$ and computing $x = \phi(t_+)$ yields $\mathcal{G}(p)$. $\square$

**Remark 3.3b.** Under analytic continuation $p = i\pi t$,

$$\mathcal{G}(i\pi t) = -\Bigl(1 - \pi t\cot(\pi t) + \log(\pi t\csc(\pi t))\Bigr) = -G_e(t),$$

so $G_e$ from [Theorem 2.4](02_Ye_Function.md#22-integral-representations) is the imaginary-axis continuation of the same master saddle function.

**Theorem 3.7.** For $z > 0$:

$$Y(z) = \frac{1}{\sqrt{2\pi z}} \int_0^{\infty} e^{-x/z}\, \frac{2\, W_{-1}(-e^{-1-x})}{1+W_{-1}(-e^{-1-x})}\, dx.$$

*Proof.* Substitute $x = t - 1 - \log t$ in Theorem 3.2. The inverse $t = -W_{-1}(-e^{-1-x})$ (since $t>1$ gives $W_{-1}<-1$) yields Jacobian $dt = t/(t-1)\,dx$, giving the stated formula. $\square$

**Corollary 3.7a (Final Saddle-Point Integral for $Y$).** For $z>0$:

$$\boxed{Y(z)=\sqrt{\frac{2}{\pi z}}\int_0^\infty e^{-\mathcal{G}(p)/z}\left(1+\frac{\cosh p}{\sinh p}-\frac{p}{\sinh^2 p}\right)dp,}$$

where $\mathcal{G}(p)=p\coth p - 1 + \log(\sinh p/p)$.

*Proof.* Substitute $t = t_+(p) = p(\coth p+1)$ into Theorem 3.2. Then $\phi(t_+(p)) = \mathcal{G}(p)$ and $dt_+/dp = 1+\coth p - p\,\operatorname{csch}^2 p$. $\square$

**Remark 3.7c (Full-sector normalized observable).** After subtracting the ProductLog branch, the normalized full-sector observable $M_Y(u)$ coincides with the odd-sector $M_{\mathrm{main}}(u)$ from Chapter 11. Hence that chapter's analysis applies equally to the full function $Y$ after removing the even sector.

---

The connection to the Riemann zeta function via polylogarithm expansion of the Lambert W kernel is developed in [Section 6](06_Zeta_Connections.md). The complementary integer-power sector (odd extension $Y_o$) is isolated in [Section 4](04_Yo_Function.md), built from $C[2k+1]$, and connects to values of $\zeta(s)$ at half-integer arguments.
