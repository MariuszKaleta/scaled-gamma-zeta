# Appendix A3. Logarithmic lifts of the extended Gamma functions

This appendix collects the Lambert-$W$ and logarithmic lifts associated with $Y_e$, $Y_o$, and $Y$. It is a **synthesis**, not a second derivation of the canonical chapters. The even statements are proved in [Chapter 2](02_Ye_Function.md), the full-function and branch statements in [Chapter 3](03_Y_Function.md), and the odd statements in [Chapter 4](04_Yo_Function.md).

Throughout, $W=W_0$ on $\mathbb C\setminus(-\infty,-1/e]$, and logarithms of Gamma-type factors are continuous on the stated local branch. A square root on a negative axis is read through the upper half-plane,
$$\sqrt{-x}=i\sqrt{x},\qquad x>0.$$
For $w=W(z)$ on a real branch, we use
$$R(w):=\frac{w}{1+w}=-\partial_x w,\qquad x=w+\log w.$$
A crossed Bose pairing is generally invalid; the uncrossed pairings are the canonical ones (see [Theorem 2.14](02_Ye_Function.md) and its erratum).

## A3.1 Status conventions

The formulas below carry one of four labels.

- **[C] Convergent identity.** Both sides exist literally in the stated domain, and the displayed equality holds without resummation.
- **[AC] Analytic continuation.** A convergent identity on an initial domain determines a single-valued continuation on the stated joint domain. Boundary values require the named limiting or finite-part prescription.
- **[R] Regularized value.** The formula gives an Abel, Ramanujan--Candelpergher, Borel, Hadamard-finite-part, or explicitly regularized value; it is not a bare convergent sum or integral.
- **[F] Formal expansion.** The interchange, global kernel completion, or coefficient identity is formal unless a separate convergence and continuation theorem is supplied. Numerical agreement on a local domain does not change this label.

The central distinction is between the **convergent Ramanujan lifts** in A3.2–A3.4 and the **formal global completions** in A3.7.

---

## A3.2 The even lift and its exact inverse

**Proposition A3.1 [C].** For $|x|<1$,
$$\Lambda_e(x):=W\!\left(\frac{x}{e}\right)
=-\sum_{n=1}^{\infty}\frac{Y_e(-1/n)}{n\sqrt{2\pi n}}\,(-x)^n. \tag{A3.1}$$
Equivalently, the coefficient is the tree coefficient
$$\frac{Y_e(-1/n)}{n\sqrt{2\pi n}}=\frac{n^{n-1}e^{-n}}{n!}.$$

*Canonical proof.* [Proposition 2.9](02_Ye_Function.md#231-lambert-w-series-in-terms-of-y_e). Lagrange inversion of $We^W=z$ gives the left side as the classical tree series; the definition of $\Gamma^*$ converts its coefficients term by term. $\square$

**Inverse [C].** On the principal branch,
$$y=W(x/e)\quad\Longleftrightarrow\quad x=e\,y e^y. \tag{A3.2}$$
This is [Corollary 2.9.1](02_Ye_Function.md), not an additional asymptotic statement.

### A3.2.1 The even integral as a dilogarithm

Put
$$I(a):=\int_0^\infty W\!\left(e^{a+1-t+\log t}\right)dt. \tag{A3.3}$$

**Theorem A3.2 [C+AC].** The bilateral series proof of [Theorem 2.9.6](02_Ye_Function.md) is literal for $\operatorname{Re}a<0$. On the principal Wright-$\omega$ joint domain
$$\mathcal D=\mathbb C\setminus\bigcup_{k\in\mathbb Z}\{\sigma+(2k+1)\pi i:\sigma\ge-2\},$$
the two sides have a common single-valued continuation. With the polylogarithm continued by inversion, the same formula therefore holds throughout $\mathcal D$:
$$I(a)=-\operatorname{Li}_2(-e^{a+1}). \tag{A3.4}$$

The bilateral mechanism is the exact reflection
$$Y_e(-1/n)Y_e(1/n)=1,$$
which is [Proposition 2.9.4](02_Ye_Function.md). The direct series supplies the constant only up to a function periodic in $2\pi i$; matching the limiting value fixes $\pi^2/6$. The logarithmic branch in $\log(-e^{a+1})$ must follow the path; replacing it by independently chosen principal branches can shift the answer by a multiple of $2\pi i$.

**Corollary A3.3 [AC].** For real $a$, put $b=a+1$. Then
$$I(a)=
\begin{cases}
-\operatorname{Li}_2(-e^b), & b<0,\\[4pt]
\dfrac{\pi^2}{6}+\dfrac{b^2}{2}+\operatorname{Li}_2(-e^{-b}), & b\ge0.
\end{cases} \tag{A3.5}$$
In particular $I(-1)=\pi^2/12$.

*Proof.* Equation (A3.4) gives the first line. For $b\ge0$, apply the Jonquière inversion
$$\operatorname{Li}_2(-e^b)+\operatorname{Li}_2(-e^{-b})=-\frac{\pi^2}{6}-\frac12(b+\pi i)^2$$
with the imaginary parts cancelling on the real axis. $\square$

**Interpretation.** The even lift is completely reducible: its series is the tree series and its integral is a dilogarithm. The independent new contribution begins in the odd sector.

---

## A3.3 The odd lift: convergent series and closed kernel

The canonical definition of [Definition 4.7a](04_Yo_Function.md) is unnormalized:
$$\boxed{\Lambda_o(x):=-\sum_{n=1}^{\infty}\frac{Y_o(1/n)}{n\sqrt{2\pi n}}(-x)^n},\qquad |x|<1. \tag{A3.6}$$

**Proposition A3.4 [C].** The series converges absolutely for $|x|\le1$, and $\Lambda_o(0)=0$. Indeed,
$$\frac{Y_o(1/n)}{n\sqrt{2\pi n}}\sim\frac{2}{3\pi n^2}.$$
The continuation to $\mathbb C\setminus(-\infty,-1]$ is supplied by the following closed forms.

**Theorem A3.5 [C+AC].** With $G_o^{-1}(x)=-\frac12(W_0(-e^{-1-x})+W_{-1}(-e^{-1-x})+2)$ and $\mathcal G(z)=G_o^{-1}(z)$ for $z<0$,
$$\boxed{\Lambda_o(x)=\frac1\pi\int_0^\infty\log\!\left(1+x e^{-G_o(u)}\right)du}. \tag{A3.7}$$
Equivalently, in the saddle variable $p$ with $q(p)=p\coth p-1$,
$$\Lambda_o(x)=\frac1\pi\int_0^\infty\log\!\left(1+x e^{-\mathcal G(p)}\right)q'(p)\,dp,\qquad q'(p)=\coth p-\frac{p}{\sinh^2p}. \tag{A3.8}$$
Both identities are literal for $|x|<1$ and extend to the series boundary by absolute convergence; the integrals give the stated analytic continuation. These are [Definition 4.7a and Theorem 4.7b](04_Yo_Function.md). The finite-$t$ $F_{1,t}$ and exponential-series $F_{1,\mathrm E}$ representations of [Proposition 4.7b.3](04_Yo_Function.md) are alternate forms of this same lift, not independent normalizations.

### A3.3.1 The negative-side $F_2$ variant

Define, according to [Definition 4.7b.1](04_Yo_Function.md), for $|x|<1$,
$$F_2(x):=-\sum_{n=1}^{\infty}\frac{Y_o(-1/n)}{n\sqrt{2\pi n}}(-x)^n. \tag{A3.9}$$

**Proposition A3.6 [C for $|x|<1$].** Let $w(t)=W_0(-e^{t-1})$. Then
$$F_2(x)=\frac1{\pi i}\int_0^\infty \operatorname{Re}\!\left(\frac{w(t)}{1+w(t)}\right)\log(1+xe^{-t})\,dt. \tag{A3.10}$$
This is [Proposition 4.7b.2](04_Yo_Function.md). For real $|x|<1$, $F_2(x)$ is purely imaginary. The real part of $w/(1+w)$ is essential: dropping it produces a spurious real contribution. The raw global Mellin representations in [Proposition 4.7b.3](04_Yo_Function.md) are not needed for this identification. $F_2$ is an alternate negative-side representation of the odd contribution, not a new lift independent of $\Lambda_o$.

---

## A3.4 The full lift is a direct sum

The definition $Y=Y_e+Y_o$ gives the full lift by unnormalized addition:
$$\boxed{\Lambda_Y(x):=W\!\left(\frac{x}{e}\right)+\Lambda_o(x)}
=-\sum_{n=1}^{\infty}\frac{Y_e(-1/n)+Y_o(1/n)}{n\sqrt{2\pi n}}(-x)^n. \tag{A3.11}$$
On the negative side,
$$W\!\left(\frac{x}{e}\right)+F_2(x)
=-\sum_{n=1}^{\infty}\frac{Y(-1/n)}{n\sqrt{2\pi n}}(-x)^n. \tag{A3.12}$$
The two branch sectors remain distinct. The convergent Laplace and tree forms underlying these decompositions are [Theorem 3.7](03_Y_Function.md) and [Theorem 4.6](04_Yo_Function.md).

### A3.4.1 Convergent derivative Mellin transforms

**Theorem A3.7 [C].** For $0<s<1$,
$$\int_0^\infty x^{s-1}D_xW(x/e)\,dx
=\frac{\pi}{\sin(\pi s)}\frac{Y_e\!\left(-1/(1-s)\right)}{\sqrt{2\pi(1-s)}}, \tag{A3.13}$$
and
$$\int_0^\infty x^{s-1}D_x\Lambda_o(x)\,dx
=\frac{\pi}{\sin(\pi s)}\frac{Y_o\!\left(1/(1-s)\right)}{\sqrt{2\pi(1-s)}}. \tag{A3.14}$$
These are [Propositions 4.7b.4–4.7b.5](04_Yo_Function.md). Neither derivative formula has an extra factor $(1-s)^{-1}$ in its denominator; the additional factor belongs only to the separately regularized bare even formula below.

**Regularized companion [R+AC].** The bare even formula printed as [Theorem 2.10](02_Ye_Function.md),
$$\frac{\pi}{\sin(\pi s)}\frac{Y_e(-1/(1-s))}{(1-s)\sqrt{2\pi(1-s)}}
=-e^{s-1}(1-s)^{-s}\Gamma(s-1),$$
is a Ramanujan/continuation value, not the literal Mellin integral divergent at both ends. It must not be conflated with the convergent derivative pair above.

---

## A3.5 Convergent Kalugin closures of $W_0$

The following two forms are [Corollary 2.3.1](02_Ye_Function.md), equivalently Kalugin--Jeffrey--Corless (2012), Theorem 3.4, formulas (82)--(83).

**Theorem A3.8 [C].** For $|\arg x|<\pi$, and by continuity also for real $x\ge-1/e$,
$$W_0(x)=\int_0^1\log\!\left(1+x e^{1-G_e(t)}\right)dt, \tag{A3.15}$$
$$W_0(x)=\frac1\pi\int_0^\pi\log\!\left(1+x\frac{\sin u}{u}e^{u\cot u}\right)du. \tag{A3.16}$$
Here $G_e(t)=1-\pi t\cot(\pi t)-\log(\sin(\pi t)/(\pi t))$, with continuous endpoint values $G_e(0)=G_e(1)=0$, and
$$e^{1-G_e(t)}=\frac{\sin(\pi t)}{\pi t}e^{\pi t\cot(\pi t)}.$$
Differentiation gives the convergent Fermi--Dirac identity of [Corollary 2.3.2](02_Ye_Function.md), for every real $x$:
$$\boxed{\frac{W_0(e^{x-1})}{1+W_0(e^{x-1})}=\int_0^1\frac{dt}{1+e^{G_e(t)-x}}}. \tag{A3.17}$$

**Branch-cut warning.** At $x=-e^{-1-z}$ with real $z>0$, one has $x<-1/e$, so the principal value $W_0(x)$ is not real and the real $W_{-1}$ formula must not be substituted into (A3.15)--(A3.17) with principal-branch logarithms. Use $x+i0$ (or another explicitly declared side) and the corresponding continuous logarithms. The common $G_e$ phase only reorganizes the existing Lambert structure; it introduces neither a new independent object nor a new constant.

---

## A3.6 Other exact logarithmic closures

Two exact identities prevent the lift from being mistaken for a new source of independent constants.

1. **Gamma-to-ProductLog cancellation [C].** [Theorem 2.9.9](02_Ye_Function.md) rewrites $W(-e^{-1-z})$ using the square-root branch term, the regularized error-function term $E_{\rm reg}(z)$, and $-G_o^{-1}(z)$. The coefficients $C[n]$ are eliminated; no half-integer zeta ladder survives. The required input is $1/\Gamma^*(iy)=\sqrt{1-e^{-2\pi y}}e^{i\theta(y)}$ with $\theta(y)=-\operatorname{Im}\log\Gamma^*(iy)$, together with the uncrossed Bose reflection.
2. **Odd local branch law [C locally].** Write $x=-e^{-u}$ with $u>0$. The stable local analysis in [PromiseWay §§11.0–11.1](PromiseWay/10_Integer_Zeta_Hankel_Logarithmic_Lift.md) gives the branch factor
$$\Lambda_o(-e^{-u})=K_o+\frac{G_o^{-1}(-u)}{\pi}\log u+\text{analytic remainder}.$$
Since $G_o^{-1}(-u)=-\tfrac23u+O(u^2)$, the leading singularity is
$$-\frac{2}{3\pi}u\log u+O(u).$$
The master-inverse branch (anti)symmetrizations express the same odd coefficients through $W_0$ and $W_{-1}$; no divergent ascending half-zeta ladder is being resummed here.

---

## A3.7 The integer-zeta logarithmic Hankel lift: local analysis versus global formality

The object in [PromiseWay §11](PromiseWay/10_Integer_Zeta_Hankel_Logarithmic_Lift.md) is the local Hankel continuation of $\Lambda_o$ from A3.3. Its stable finite-$N$ branch and remainder analysis must be kept separate from the formal global completion.

- **Stable local part:** §§11.0–11.5, including the finite Hankel remainder, Binet stereo-gears, and local continuation, may be cited literally within their stated hypotheses.
- **Formal global part:** §11.6 and [Corollary 4.7c](04_Yo_Function.md), which complete the lift by a global raw Mellin--Barnes kernel and similar $\Gamma(z)^\sigma$ formulas, are **[F]**. In particular, the displayed identities at $z_{3,4}(t)=e^{-\varphi(t\mp i\pi)}$, the regularized forms $\widetilde K_N^{\pm,\rm reg}$ and $\widetilde{MB}$, and the coefficients $\mathcal J_*$ are not convergent global kernel theorems. They must retain the words **formal**, **candidate**, or **regularization-dependent**.

The $\sin(\pi s)/\Gamma(1-s)$ factor is characteristic of two-sided reflection formulations; it is not a general convergence proof for the global completion. Likewise, the ascending half-zeta resolvent of radius one and the descending Gevrey-1 ladder must not be interchanged with an integral without the hypotheses recorded in [Chapter 6](06_Zeta_Connections.md).

---

## A3.8 Canonical map and delimitations

| Object | Canonical location | Status used here |
|---|---|---|
| Even series, inverse, reflection | Chapter 2, Propositions 2.9, 2.9.4, Corollary 2.9.1 | [C] |
| Even integral and real evaluations | Chapter 2, Theorem 2.9.6; A3.2.1 | [C+AC] |
| Convergent even/odd derivative Mellin pair | Chapter 4, Propositions 4.7b.4–4.7b.5 | [C] |
| Bare even Ramanujan--Master companion | Chapter 2, Theorem 2.10 and Remark 2.10.1 | [R+AC] |
| Kalugin forms (82)--(83), Fermi--Dirac identity | Chapter 2, Corollaries 2.3.1–2.3.2 | [C] |
| Odd Ramanujan series and absolute boundary convergence | Chapter 4, Definition 4.7a | [C] |
| $\Lambda_o$ integral and alternate $F$ forms | Chapter 4, Theorem 4.7b and Proposition 4.7b.3 | [C+AC] |
| Negative-side $F_2$ | Chapter 4, Definition 4.7b.1 and Proposition 4.7b.2 | [C] in its stated domain |
| Raw global Mellin--Barnes and $\Gamma(z)^\sigma$ formulas | Chapter 4, Corollary 4.7c; PromiseWay §11.6 | [F] |
| Full lift | $Y=Y_e+Y_o$; Chapters 3–4 | direct sum |
| Local integer-zeta Hankel analysis | PromiseWay §§11.0–11.5 | stable local analysis |

**Delimitation.** The even lift reduces to a tree series and $\operatorname{Li}_2$; the odd lift supplies the genuinely independent term; the full lift is their direct sum; and $F_2$ is a negative-side alternate form. None of these statements licenses the formal global Mellin--Barnes completion, a bare Ramanujan value of a divergent Mellin integral, or a summation-integral interchange for the Gevrey-1 half-zeta ladder.

*Verification:* `numerics/ch_A3_logarithmic_lifts.py` checks the even series and integral, the boundary-convergent odd series, $F_1$, $F_2$, the full direct sum, the derivative Mellin pair, both Kalugin closures, and the Fermi–Dirac identity. It does not promote the formal global completions to numerical theorems.
