# 4. The Odd Extension Function $Y_o(z)$

The odd extension function $Y_o(z)$ captures the contribution of the odd-indexed coefficients $C[2k+1]$ to the full extension $Y(z)$ defined in [Section 3](03_Y_Function.md). Its logarithmic lift has a natural local inverse law near the branch point $x=-1$.

> **Numbering note (2026-11-25 editorial).** Section headings run §4.1–§4.11 in reading order, but the
> *result* labels are **not** in one-to-one step with the section that contains them: the **§4.4** family
> (Theorem 4.4a, Remarks 4.4b/4.4c/4.4e) sits in **§4.5** (Saddle Parametrization), **Theorem 4.6**
> (Lambert-$W$) sits in **§4.4**, **Theorem 4.11** in **§4.7**, and **Theorem 4.13** in **§4.8**. There are
> also intentional gaps in the label sequences (no Remark 4.4d, no Corollary 4.7c.4, no Theorem 4.12). These
> labels are stable and cross-referenced canonically; they are **not** renumbered here. Read the chapter by
> section (§4.1–§4.11); use the labels only to cross-reference the specific result.

## 4.1 Definition

**Definition 4.1.** The odd extension function is defined by $Y_o(z) = Y(z) - Y_e(z)$. Its asymptotic expansion as $z\to 0$ in $|\arg z|<\pi$ is

$$Y_o(z) \sim \frac{1}{\sqrt{\pi}} \sum_{k=0}^{\infty} C[2k+1]\, \Gamma(1+k)\, (2z)^{k+\frac{1}{2}}.$$

(The series is **asymptotic**, not convergent — the coefficients $C[2k+1]$ produce factorial growth in the numerators.)

---

## 4.2 Argument Reflection and GammaStar Decomposition

**Definition 4.1a (Scaled Gamma function).** Following [Definition 2.12](02_Ye_Function.md#261-the-scaled-gamma-function-gammaz), define

$$\boxed{\Gamma^*(s) := \frac{\Gamma(1+s)\,e^s}{\sqrt{2\pi}\;s^{\,s+1/2}}},\qquad s\notin(-\infty,0].$$

The standard reflection $\Gamma^*(s)\,\Gamma^*(-s)=1$ holds in the asymptotic sense, and $\Gamma^*(it)\,\Gamma^*(-it)=1/(1-e^{-2\pi t})$.

**Proposition 4.1b (Argument reflection).** For $\operatorname{Re}(z)>0$, taking the principal branch of $(2z)^{k+1/2}$:

$$Y_o(-z) = \frac{i}{\sqrt{\pi}}\sum_{k=0}^{\infty} C[2k+1]\,\Gamma(1+k)\,(-1)^k\,(2z)^{k+1/2}.$$

Equivalently, by parity splitting $(k\to 2k,2k+1)$:

$$Y_o(-z) = \frac{2i}{\sqrt{\pi}}\sum_{k=0}^{\infty} C[4k+1]\,\Gamma(1+2k)\,(2z)^{2k+1/2} - i\,Y_o(z).$$

For real $z$ with general sign, insert $\operatorname{sgn}(z)$ on the right:

$$\boxed{Y_o(-z) = \frac{2i\,\operatorname{sgn}(z)}{\sqrt{\pi}}\sum_{k=0}^{\infty} C[4k+1]\,\Gamma(1+2k)\,(2z)^{2k+1/2} - i\,\operatorname{sgn}(z)\,Y_o(z).}$$

*Proof.* Substitute $-z$ into Definition 4.1. For $z>0$, $(-2z)^{k+1/2}=i(-1)^k(2z)^{k+1/2}$. Splitting the sum into even and odd $k$ gives the second form, and analytic continuation to negative $z$ introduces the sign factor through the principal branch of $\sqrt{-2z\cdot\operatorname{sgn}(z)}$. $\square$

**Corollary 4.1c (GammaStar integral for the $C[4k+1]$ sum).** The even-indexed sub-sum admits the integral representation

$$\frac{2i}{\sqrt{\pi}}\sum_{k=0}^{\infty} C[4k+1]\,\Gamma(1+2k)\,(2z)^{2k+1/2}
= \frac{4i}{3}\sqrt{\frac{2z}{\pi}}
+ \frac{2i}{\sqrt{\pi}}\int_0^{\infty}
\frac{e^{-2\pi t}\,t^{3/2}\,z^{5/2}}
{2\sqrt{\pi}\,(1+t^2z^2)}
\bigl(e^{i\pi/4}\,\Gamma^*(-it)-e^{3i\pi/4}\,\Gamma^*(it)\bigr)\,dt.$$

*Proof.* The coefficient $C[4k+1]$ is recovered from the $a_o[2k]$ integral of Theorem 4.13 (Nemes 2016). For $k\ge1$, substitute the Nemes integral

$$C[4k+1] = \frac{\sqrt{\pi}}{\Gamma(1+2k)(2)^{2k+1/2}}
\frac{1}{2\pi i}\int_0^\infty e^{-2\pi t}\,t^{2k-1/2}
\bigl(e^{-3i(4k+1)\pi/4}\,\Gamma^*(it)-e^{3i(4k+1)\pi/4}\,\Gamma^*(-it)\bigr)\,dt,$$

and interchange sum and integral. The $k=0$ term $C[1]=2/3$ is separated as the leading constant $4i\sqrt{2z/\pi}/3$. The geometric sum over $k\ge1$ evaluates to the rational kernel $t^{3/2}z^{5/2}/(1+t^2z^2)$, giving the displayed integrand. Numerical verification confirms agreement to $10^{-9}$ for $k\ge1$. $\square$

**Remark 4.1d.** The reflection formula shows that $Y_o$ is not an odd function in the sense $Y_o(-z)=-Y_o(z)$ — the sign interaction with the branch cut produces the $i\operatorname{sgn}(z)$ factor and the $C[4k+1]$ sub-sum. This contrasts with $Y_e$ where $Y_e(-z)=1/Y_e(z)$ is a pure inversion.

---

## 4.3 Integral Representations

**Theorem 4.2.** For $z > 0$:

$$Y_o(z) = \sqrt{\frac{2}{\pi z}} \int_1^{\infty} e^{\frac{1-t+\log t}{z}}\, dt - \sqrt{\frac{1}{2\pi z}} \int_0^{\infty} e^{\frac{1-t+\log t}{z}}\, dt.$$

**Alternative form (Sign version).** For real $z\ne 0$:

$$Y_o(z) = \operatorname{sgn}(z)\,\sqrt{\frac{2}{\pi z}}\, e^{1/z} E_{-1/z}\!\left(\frac{1}{z}\right) - \operatorname{sgn}(z)\,Y_e(z).$$

For $z>0$ ($\operatorname{sgn}(z)=1$) this reduces to the unsigned form, whose second term coincides
with the previous expression $e^{1/z} z^{1/z}\Gamma(1/z)/\sqrt{2\pi z}$ on $z>0$, since
$\Gamma(1+1/z)=(1/z)\Gamma(1/z)$. The reciprocal-argument version, consistent with
[Theorem 4.11](#47-relation-to-gamma-function) (stated for $z>0$), is

$$Y_o\!\left(\frac{1}{z}\right) = e^{z}\sqrt{\frac{2z}{\pi}}\,
E_{-z}(z) - Y_e\!\left(\frac{1}{z}\right),\qquad
Y_e\!\left(\frac{1}{z}\right)=\Gamma^* (z),$$

where the second term is the unsigned evaluation of $\operatorname{sgn}(z)Y_e(1/z)$ at $z>0$. Both
forms continue to $z<0$ along the negative-axis branch of Definition 4.2a (equivalently
[Definition 3.4.1](03_Y_Function.md#34-integral-representation-via-lambert-w)).

*Proof.* $Y_o = Y - Y_e$ using [Theorem 3.2](03_Y_Function.md#32-integral-representations) and [Theorem 2.4](02_Ye_Function.md#22-integral-representations). The Gamma term follows from $\int_0^\infty e^{(1-t+\log t)/z}dt = e^{1/z}z^{1/z}\Gamma(1/z)$. $\square$

**Remark 4.2r (Correction of the $(\sqrt{z}+H)$ structural form, 2026-09-14).** The equivalent structural form
$$Y_o(z)=\sqrt{\frac{2}{\pi}}\Bigl(\sqrt{z}+H(z)\Bigr)-R_{\rm rem}(z),\qquad
H(z):=z^{\,1/z-1/2}\,e^{1/z}\,\Gamma\!\Bigl(\frac1z,\frac1z\Bigr),\quad
R_{\rm rem}(z):=\frac{e^{1/z}z^{1/z}\Gamma(1/z)}{\sqrt{2\pi z}},$$
is verified to rel $<10^{-60}$ for $z=0.5,1,2,5,10,50$ against the integral above. Two points matter. (1) The index of the upper incomplete gamma in $H$ is genuinely $1/z$, *not* $1+1/z$: by the recurrence $\Gamma(1+1/z,1/z)=\frac1z\Gamma(1/z,1/z)+z^{-1/z}e^{-1/z}$ one has $e^{1/z}z^{1/z+1/2}\Gamma(1+1/z,1/z)=H(z)+\sqrt{z}$, so both index conventions give the same $(\sqrt{z}+H)$ package — the index was **never** the error. (2) The residue $R_{\rm rem}$ from $\int_0^\infty$ involves the *full* $\Gamma(1/z)$, and after inversion $z\mapsto1/z$ it becomes $\Gamma(1+z)e^z/(\sqrt{2\pi}z^{z+1/2})=\Gamma^*(z)$. The (corrected, previously erroneous) M23 record used $\Gamma^*(z)$ directly as the subtractive term instead of $R_{\rm rem}(z)$ — see `review/REVIEW_M23_reciprocal_Yo.md` correction and `review/REVIEW_M25_yo_closed_form_fix_2026-09-14.md`. The correct asymmetric role: $H$ keeps the inverted (small-parameter) incomplete gamma of the [Theorem 3.4a](03_Y_Function.md#34-integral-representation-via-lambert-w) package, while the subtractive term is the non-inverted full-gamma remainder. The same warning does **not** apply to Theorem 3.4a, which uses its own (correct) prefactors.

**Definition 4.2a (Negative-axis branch of $Y_o$).** For $z<0$ (principal branches), the odd extension on the lower side of the cut is the Sign form

$$\boxed{Y_{o,-}(z)=Y_-(z)-Y_e(z)=\operatorname{sgn}(z)\,A(z)-\operatorname{sgn}(z)\,Y_e(z),\qquad
A(z):=e^{1/z}\sqrt{2/(\pi z)}E_{-1/z}(1/z).}$$

The right side is understood at the principal (upper) value $z+i0$: since
$\operatorname{sgn}(z)=-1$ and $\operatorname{Re}A(z+i0)=Y_e(z)$ on the cut, it equals
$-A(z+i0)+Y_e(z)=-i\,\operatorname{Im}A(z+i0)=\overline{A(z+i0)}-Y_e(z)=Y_o(z-i0)$ — the
lower-side value, purely imaginary. This is exactly the previous (signd) branch value; the
equivalence is verified numerically in `numerics/review_t_b6434e45_sign_yo(_p2).py`.

**Proposition 4.2b (Derivation from the full branch).** This follows from $Y_o=Y-Y_e$ continued to $z<0$ via Definition 3.4.1. $\square$

---

## 4.4 Relation to Lambert W

> **ProductLog sector — canonical home and index (added 2026-12-03).** *This §4.4 is the
> canonical home of the master two-branch Lambert-$W$ portrait.* The one-line dictum: the
> even sector is the branch **anti**-symmetrization $E=\tfrac12(W_0-W_{-1})$, the odd sector is
> the branch **symmetrization** $O=\tfrac12(W_0+W_{-1}+2)=-G_o^{-1}$ — so $W_0=E+O-1$,
> $W_{-1}=O-E-1$, and $Y_e\leftrightarrow E$, $Y_o\leftrightarrow O$ are **two halves of one Lambert-$W$**
> (Remark 4.4f, `rem:branchparity`). The function is transversal to the whole manuscript; the
> canonical/complete statements live **here** (Thm 4.6, Remark 4.6a, Remark 4.4c, Remark 4.4f), and the
> remaining occurrences are *consumers*. Index of the $W$-flavoured results:
>
> | Where | What |
> |---|---|
> | §1.2, Remark 1.3/1.6 | tree $T=-W$ generating function of $C[n]$, Riccati $(1-R)e^R=e^{-s^2/2}$, residue form |
> | §2.3 | Kalugin–Jeffrey–Corless integral rep of $W_0$ (Cor 2.3.1), Fermi–Dirac kernel (2.3.2), polylog powers (Prop 2.3.4) |
> | §2.4.1, §2.9 | $W$ series through $Y_e$ (Prop 2.9, Cor 2.9.5), inverse (Cor 2.9.1), Erf resummation (Thm 2.9.9), Mellin (Thm 2.10), Laplace (Thm 2.11), reflection/Li (Prop 2.23) |
> | §2.6.6, Thm 2.15 | Abel–Plana of the $\Gamma^*$-kernel series, HypergeometricU ($W$-substitution) |
> | §3.3, §3.4, Cor 3.6 | Jeffrey–Murdoch / Lambert inversion, two-sheet saddle, even $E$ / odd $O$ Puiseux split |
> | **§4.4 (here)** | Thm 4.6, Remark 4.6a (universal Re-form), Remark 4.4c ($\mathcal G^{-1}\equiv\mathcal X=E$), Remark 4.4f (all branches = level sets; $W_0=E+O-1$) |
> | §4.7 (4.7h/4.7i), §4.10 | Bose reflection, $C[2k]=\gamma_k/(2k-1)!!$, convergent $\rho_{\rm odd}$ series |
> | §7.3.1 (Prop 7.12d, Remark 7.12e) | inverse-Hankel image of $F_H$ = the ProductLog kernel $W/(1+W)$ |
> | §11 | Lambert-$W$ closed form inside Abel–Plana (Remark 11.15d), tree master Mellin |
> | Art. 2 (`rem:branchparity`, `rem:ratiotower`, `rem:Wpowers`, `rem:Wpowerladder`, `rem:rhoevenodd`) | the two-branch power ladder $W_0^n\pm W_{-1}^n$, the $\rho_{\rm even}\to\rho_{\rm odd}$ operator, the Bose branch tower |

**Theorem 4.6 (Lambert-W Integral Representation of $Y_o$).** For $z > 0$:

$$\boxed{Y_o(z) = \frac{1}{\sqrt{2\pi z}} \int_0^{\infty} e^{-x/z} \left(\frac{W(-e^{-1-x})}{1+W(-e^{-1-x})} + \frac{W_{-1}(-e^{-1-x})}{1+W_{-1}(-e^{-1-x})}\right) dx.}$$

*Proof.* Write the second integral in Theorem 4.2 as a sum over $t\in(0,1)$ and $t\in(1,\infty)$:

$$Y_o(z) = \sqrt{\frac{2}{\pi z}}\int_1^\infty - \sqrt{\frac{1}{2\pi z}}\left(\int_0^1+\int_1^\infty\right).$$

Substitute $x=t-1-\log t$ in each piece. For $t>1$, $x\!:\!0\!\to\!\infty$, $t=-W_{-1}(-e^{-1-x})$, $dt=\frac{t}{t-1}dx=\frac{W_{-1}}{1+W_{-1}}dx$. For $t<1$, $x\!:\!\infty\!\to\!0$, direction reverses: $\int_0^1 f(t)dt = \int_0^\infty f(t(x))(-dt/dx)dx$ with $-dt/dx = \frac{W_0}{1+W_0}$. Hence

$$Y_o(z)=\frac{2}{\sqrt{2\pi z}}\int_0^\infty e^{-x/z}\frac{W_{-1}}{1+W_{-1}}dx
-\frac{1}{\sqrt{2\pi z}}\int_0^\infty e^{-x/z}\left(\frac{W_0}{1+W_0}+\frac{W_{-1}}{1+W_{-1}}\right)dx.$$

The $W_{-1}$ terms cancel: $\frac{2}{\sqrt{2\pi z}}-\frac{1}{\sqrt{2\pi z}}=\frac{1}{\sqrt{2\pi z}}$, leaving

$$Y_o(z)=\frac{1}{\sqrt{2\pi z}}\int_0^\infty e^{-x/z}\left(\frac{W_0}{1+W_0}+\frac{W_{-1}}{1+W_{-1}}\right)dx.$$

$\square$

**Remark 4.6a (Universal $\operatorname{Re}$-form on the negative side; the branch-symmetrized kernel — added 2026-11-30).** On the negative side $Y_o(-1/s)$ is purely imaginary for $s>0$, and the two branches $W_0,W_{-1}$ are conjugate at the cut argument $-e^{x}\in(-\infty,-1/e]$, so $\operatorname{Re}\big[\tfrac{W_0}{1+W_0}\big]=\tfrac12\big(\tfrac{W_0}{1+W_0}+\tfrac{W_{-1}}{1+W_{-1}}\big)$ strips the branch information and leaves a single **universal** representation valid for *all* $s>0$ (integer and non-integer):

$$\boxed{Y_o\!\Big(-\frac1s\Big)=-\,\frac{i}{\pi}\sqrt{2\pi s}\int_0^\infty e^{-st}\operatorname{Re}\!\Big[\frac{W_0(-e^{t-1})}{1+W_0(-e^{t-1})}\Big]\,dt.}$$

This "branch-free" $\operatorname{Re}$-form is the genuinely odd-sector analogue of the *even*-sector branch **difference** $E=\tfrac{W_0-W_{-1}}{2}$ ([Remark 4.7h](#45-saddle-parametrization-and-g_o-1), [Theorem 2.11](02_Ye_Function.md#243-the-integral-formula)): the even sector closes through the anti-symmetrization $W_0-W_{-1}$ (a generator, the tree series), the odd sector through the symmetrization $\operatorname{Re}=\tfrac12(W_0+W_{-1})$ (a counter-term, no tree series). The naive branch form $-\tfrac{i}{\pi}\sqrt{2\pi s}\int e^{-st}\tfrac{W}{1+W}dt$ (no $\operatorname{Re}$) is correct only for $0<s<1$ *and* only together with the Mellin counter-term $-\sin\pi(1-s)\int_0^\infty t^{-s-1}\tfrac{W(t/e)}{1+W(t/e)}dt$, which vanishes at $s\in\mathbb Z$; the single $\operatorname{Re}$-form above is the only statement valid uniformly. *Verified to $10^{-46}$ at $s\in\{0.3,0.5,1,2,3\}$; source: `numerics/ch_yo_F1F2_verify.py`.*

---

## 4.5 Saddle Parametrization and $G_o^{-1}$

**Theorem 4.4a (Saddle-Point Parametrization of $G_o$).** Let $p > 0$ and define

$$q(p) := p\frac{\cosh p}{\sinh p} - 1,\qquad
\mathcal{G}(p) := p\frac{\cosh p}{\sinh p} - 1 + \log\!\frac{\sinh p}{p}.$$

Then

$$\boxed{G_o^{-1}(\mathcal{G}(p)) = q(p) = p\frac{\cosh p}{\sinh p} - 1,}\qquad
\boxed{G_o(q(p)) = \mathcal{G}(p).}$$

*Proof.* From the two-sheet saddle uniformizer of [Section 3](03_Y_Function.md), $q = (t_+ + t_-)/2 - 1$ and $p = (t_+ - t_-)/2$, with $1+q = p\coth p$ and $x = \phi(t_\pm) = \mathcal{G}(p)$. Expanding $q(p)$ and $\mathcal{G}(p)$ near $p=0$ and eliminating $p$ gives the defining series of $G_o^{-1}$ below. $\square$

**Remark 4.4b.** This identifies $G_o$ as a saddle-point object, not merely a reversion artifact. $G_e$ comes from the imaginary-axis continuation of $\mathcal{G}$; $G_o$ comes from the real two-sheet splitting via $q = (t_+ + t_-)/2 - 1$.

**Remark 4.4c (The master-inverse $\mathcal G^{-1}$ is the even part $\mathcal X$; Lagrange-Bürmann for $C[2k+1]$).** Since $\mathcal G(p)$ is *even* in $p$, its functional inverse $p=\mathcal G^{-1}(z)$ is a series in $\sqrt z$. With $p^2(z)=\sum_{n\ge1}c_n z^n$ (exact rationals),

$$p^2(z)=2z+\tfrac29 z^2+\tfrac4{405}z^3-\tfrac{26}{42525}z^4-\tfrac{68}{1148175}z^5+\tfrac{31964}{3978426375}z^6+\cdots$$

$$\mathcal G^{-1}(z)=\sqrt{2z}\Bigl(1+\tfrac{z}{18}+\tfrac{z^2}{1080}-\tfrac{139\,z^3}{680400}-\tfrac{571\,z^4}{146966400}+\tfrac{163879\,z^5}{67898476800}+\cdots\Bigr).$$

This master-inverse **is** the even part $\mathcal X(z)=\mathcal E(z)=\sum_k\frac{C[2k]}{1+2k}(2z)^{\frac12+k}$ of the Lambert-W decomposition ([Cor. 3.6](03_Y_Function.md)), i.e. $\boxed{\mathcal G^{-1}\equiv\mathcal X}$, with $G_e^{-1}(z)=-i\,\mathcal X(-z)/\pi$; equivalently $G_o^{-1}=q\circ\mathcal G^{-1}$ and $\mathcal X=\sqrt{q^{-1}(G_o^{-1})}$ (one change of Bernoulli variable $q$; $q^{-1}$: $p^2=3w+\tfrac35w^2+\tfrac{12}{175}w^3-\tfrac{432}{336875}w^5+\cdots$). Inverting $z=\mathcal G(p)=w\,f(w)$, $w=p^2$, $f(w)=\sum_{n\ge0}b_{n+1}w^n$, by Lagrange-Bürmann gives the *purely rational* bridge from Bernoulli to odd Nemes:

$$\boxed{\,[z^{k+1}]\,G_o^{-1}(z)=\frac1{k+1}\sum_{m=1}^{k+1}m\,a_m\,[u^{\,k+1-m}]\,F(u)^{\,k+1}\;=\;\frac{C[2k+1]}{2(k+1)}\,2^{k+1}\,},\qquad F(w)=1/f(w),$$

with $a_n=2^{2n}B_{2n}/(2n)!$ and $b_n=a_n(1+\tfrac1{2n})$ (rational). **No $\pi$ and no $\zeta$ appears**: the $\pi^{2n}$ factors of $\zeta(2n)=(-1)^{n+1}\tfrac{(2\pi)^{2n}}{2(2n)!}B_{2n}$ cancel. This is a cleaner, elementary proof of the lower branch of the triple unification ([Remark 11.4.1](11_Ye_Injection_AbelPlana.md), [Remark 8.7.4](08_Product_Formula_F.md)): $\zeta_*(\tfrac32-m)=\sqrt{2\pi}(-1)^m(m-1)!2^{m-1}C[2m-1]$ follows with no residue calculus, so the half-integer ladder is $\sqrt{2\pi}\cdot\mathbb Q$ on both branches. *Verified exactly ($k=0..11$, `MATCH=True`), and dps-40: $\mathcal X=1+W(-e^{-1-z})+G_o^{-1}(z)$ to $10^{-17}$. Source: `numerics/ch04_Go_Gp_duality_2026-11-13.py`, `numerics/ch04_invGp_master_2026-11-13.py`.*

**Priority note (2026-11-16).** The Lagrange–Bürmann bridge from Bernoulli to $C[2k+1]$ is **not new**: it is the mechanism of **Brassesco & Méndez (2011, [Ref. 23](15_References.md#supplementary-references))**, who obtain the Stirling coefficients of $n!$ explicitly by Lagrange inversion, and of Boyd (1994, [Ref. 15](15_References.md#supplementary-references); late coefficients in [Ref. 24](15_References.md#supplementary-references)). The manuscript's $\mathcal G^{-1}\equiv\mathcal X$ is a recognisably re-written version of that same inversion in the saddle variable $p$.

**Remark 4.4f (all branches of $W$ are level sets of the master action — added 2026-11-30).** [Remark 4.4c](#44-relation-to-lambert-w) and [Cor. 3.6](03_Y_Function.md) give the two *real* branches $W_0,W_{-1}$; the *higher* branches $W_k$ ($k\in\mathbb Z\setminus\{0,-1\}$) are carried by the **same** even object $\mathcal G$, read on its imaginary axis. Every branch of $W(-e^{-1-z})$ is the image of a solution of $\mathcal G(p)=z$ under the single map $p\mapsto-p(\coth p-1)$:

$$W_0=-X(\coth X-1),\qquad W_{-1}=-X(\coth X+1),\qquad \mathcal G(X)=z,\ X>0,$$

and, for $k\ge1$, with $0<y_1<y_2<\cdots$ the roots of $\mathcal G(iy)=z$ on the even periods $y\in(2m\pi,(2m{+}1)\pi)$ — equivalently $G_e(y_k/\pi)=-z$, since $\mathcal G(iy)=-G_e(y/\pi)$ ([Remark 4.4b](#44-relation-to-lambert-w)):

$$W_k(-e^{-1-z})=-y_k\cot y_k+i\,y_k,\qquad W_{-k-1}=\overline{W_k}=-y_k\cot y_k-i\,y_k.$$

The branch index $k$ is exactly the winding of $\log(\sinh p/p)$. Multiplying the two real branches and using $\log(\sinh X/X)=\mathcal G(X)-q(X)=z-G_o^{-1}(z)$ closes the pair product:

$$\boxed{\,W_0(-e^{-1-z})\,W_{-1}(-e^{-1-z})=\Bigl(\frac{X}{\sinh X}\Bigr)^2=e^{2(G_o^{-1}(z)-z)}.}$$

So the multivaluedness of $W$ is *entirely* the branch of $\log$ in $\mathcal G$; the two-branch difference/sum is the parity split of [eq. (11.9a–c) — the branch symmetrization](11_Ye_Injection_AbelPlana.md). *Verified to the last digit (mpmath dps 35, $z=0.7$: $y_1=7.37647596$, $y_2=13.83083169$, $y_3=20.19013890$ reproduce $W_1,W_2,W_3$; $W_k=\overline{W_{-k-1}}$ to $0$). Source: `numerics/ch_W_higher_branches.py`.*

The combined Puiseux decomposition of [Cor. 3.6](03_Y_Function.md) is convergent for $|z|<2\pi$. With $E=\mathcal G^{-1}$ and $O=-G_o^{-1}$ it is more economical to remember the two branch formulas
$$W_0=E+O-1,\qquad W_{-1}=O-E-1,$$
rather than repeat the two explicit series. The even sector carries the Bernoulli data $C[2k]=\gamma_k/(2k-1)!!$, while the odd sector carries the **lower** tree/$\zeta_*$ branch $\zeta_*(\tfrac32-m)=\sqrt{2\pi}(-1)^m(m-1)!\,2^{m-1}C[2m-1]$ ([eq. (11.9b–c)](11_Ye_Injection_AbelPlana.md)). This convergent branch statement is distinct from the bare ascending/descending half-zeta re-expansions $\zeta(\tfrac12\pm i)$, which are formal/Gevrey-1 and require their own resummation. *Verified independently by `numerics/ch_productlog_branchverify.py` (exact rational coefficients, dps 70).*

**Remark 4.4g (the higher-branch locus is the quadratrix of Hippias — added 2026-12-06).** Setting $p=i\eta$ in the uniformizer $p\mapsto-p(\coth p-1)$ and using $\coth(i\eta)=-i\cot\eta$ collapses every higher branch of [Remark 4.4f](#44-relation-to-lambert-w) onto the *single* parametric curve
$$w(\eta)=-i\eta\,\bigl(\coth(i\eta)-1\bigr)=-\eta\cot\eta+i\,\eta,\qquad \eta\in(2m\pi,\,(2m{+}1)\pi),\ m\ge1:$$
$\operatorname{Re}w=-\eta\cot\eta$, $\operatorname{Im}w=+\eta$, i.e. $x=-y\cot y$ — the **branch-separating arcs** $(4.5)$ of the **quadratrix of Hippias** (up to reflection and scale; the classical curve is $y=x\cot x$). The identification is classical and exact: Corless–Gonnet–Hare–Jeffrey–Knuth 1996, „On the Lambert W function" ([Ref. 6](15_References.md#additional-references), §4, eqs. (4.4)–(4.5) **and the Remark on p. 344**), and Wikipedia „Lambert W function" („the quadratrix of Hippias, the parametric curve $w=-t\cot t+it$"). Precisely: Corless's Remark states that the branch-separating curves $(4.4)$+$(4.5)$ form a **subset** of the quadratrix, the missing parts being the arcs $(2k-1)\pi<|\eta|<2k\pi$ (the odd periods); the *full* quadratrix is the union of the images of the real axis under all branches of $W$ (excluding $(-\infty,-1)$). Our arc ($\eta$ on the *even* periods only, $k\ge1$) is exactly $(4.5)$. Hence the $z$-dependence of the higher branches $W_k(-e^{-1-z})$ enters *only* through which $\eta=y_k$ solve $\mathcal G(i\eta)=z=-G_e(\eta/\pi)$ (the level sets of the even master action), while the *locus* carrying $\{W_k\}_{k\ge1}$ is one $z$-independent classical arc — the multivaluedness of $W$ is, concretely, the intersection of the quadratrix's branch-separating arcs with the master-action level sets. *Attribution only (trywialnie z $\coth(i\eta)=-i\cot\eta$); brak nowej treści matematycznej.*

**Remark 4.4e (The half-Bernoulli numbers $E(m)$ and the log of the odd sector $\hat Y_o$).** The even sector has the clean Bernoulli log ([Thm 2.8](02_Ye_Function.md#251-exponential-formula-bernoulli-numbers))
$$\log Y_e(z)=\sum_{m\ge0}\frac{B_{2m+2}}{(2m+2)(2m+1)}\,z^{2m+1}=\tfrac1{12}z-\tfrac1{360}z^3+\tfrac1{1260}z^5-\cdots,$$
the numerator $B_{2m+2}$ being the Bernoulli number (the $\zeta(2n)$ family). The odd sector has an exact analog, but it is carried by the **half-integer-power** part, not by an integer-odd $\zeta$-generator. Normalize $Y_o$ so its log has rational coefficients:
$$\boxed{Y_o(z)=\tfrac23\sqrt{\tfrac2\pi}\,z^{1/2}\,\hat Y_o(z),\qquad
\hat Y_o(z)=\tfrac32\sum_{k\ge0}C[2k+1]\,k!\,2^k\,z^k\ \ (\ \hat Y_o(0)=1\ ),}$$
$$\log Y_o(z)=\log\!\Bigl(\tfrac23\sqrt{\tfrac2\pi}\Bigr)+\tfrac12\log z+\log\hat Y_o(z).$$
The coefficients of $\hat Y_o-1$ are, up to an explicit $(3/4)(-1)^{k+1}$, the **tree moments** $E(m)$ — the "half-Bernoulli" sequence (Ramanujan Entry 48; cf. OEIS A260306):
$$\boxed{[z^k](\hat Y_o-1)=\tfrac34(-1)^{k+1}E(k+1),\qquad
E(m):=(-1)^m(m-1)!\,2^m\,C[2m-1].}$$
Consequently $\log\hat Y_o(z)=\sum_{m\ge1}\beta_m z^m$ has rational $\beta_m$ (formal-log / Newton sums of the $E$'s, the exact analog of [Cor. 2.8.1](02_Ye_Function.md#251-exponential-formula-bernoulli-numbers)):
$$\log\hat Y_o(z)=-\tfrac2{45}z+\tfrac{46}{14175}z^2+\tfrac{5704}{1913625}z^3-\tfrac{2086676}{2210236875}z^4-\tfrac{6929465824}{6464942859375}z^5+\cdots,$$
$$E(1)=-\tfrac13,\ E(2)=-\tfrac8{135},\ E(3)=-\tfrac{16}{2835},\ E(4)=\tfrac{32}{8505},\ E(5)=\tfrac{17984}{12629925},\ E(6)=-\tfrac{668288}{492567075},\ E(7)=-\tfrac{1397504}{1477701225},\ E(8)=\tfrac{46698024448}{39565450299375},\dots$$

Equivalently, the odd Nemes coefficients themselves ($C[2m-1]=(-1)^m E(m)\big/((m-1)!\,2^m)$ for $m\ge2$, with the lone exception $E(1)=-\tfrac13=1-2\,C[1]$ closing the arc at the branch point) run
$$C[1]=\tfrac23,\ C[3]=-\tfrac2{135},\ C[5]=\tfrac1{2835},\ C[7]=\tfrac1{25515},\ C[9]=-\tfrac{281}{151559100},\ C[11]=-\tfrac{5221}{29554024500},\dots$$
The table is exact: $E(5)=+\tfrac{17984}{12629925}$ and $C[11]=-\tfrac{5221}{29554024500}$ are the *corrected* values (the earlier Watson-coefficient reading $q_5=\tfrac{2016373}{1847577600}$ was the $q$-ladder of $Q=P\Gamma^*$, not the $p$-ladder of $P$; cf. [Prop. 11.15b](11_Ye_Injection_AbelPlana.md)).
By the triple unification ([Remark 11.4.1](11_Ye_Injection_AbelPlana.md)) $E(m)=\sqrt{\tfrac2\pi}\,\zeta_*(\tfrac32-m)$, so the same object reads as the lower half-integer ladder:
$$\hat Y_o(z)=1+\frac{3}{2\sqrt{2\pi}}\sum_{k\ge1}(-1)^{k+1}\zeta_*\bigl(\tfrac12-k\bigr)\,z^k.$$
**Dictionary.** Even: $Y_e$-coeffs $\leftrightarrow$ Stirling $g_k$ $\leftrightarrow$ $B_{2m+2}$ $\leftrightarrow$ $\zeta(2n)$; odd: $Y_o$-coeffs $\leftrightarrow$ tree moments $E(m)$ $\leftrightarrow$ $\zeta_*(\tfrac32-m)$. **Verdict.** The construction is genuine and exact (PROVEN symbolically, `Fraction`-exact; VERIFIED Bernoulli side to $m\le5$ with zero residual), and the sequence $E(m)$ is CLASSICAL; what is new is only the *logarithmic dictionary* (that $\log Y_o$ is the formal-log generating series of the tree moments exactly as $\log Y_e$ is of the Bernoulli numbers). **Disambiguation.** Here $\log Y_o$ denotes the log of the *odd part* $Y_o$ (the half-integer sector, with its bare $\tfrac12\log z$ singularity). This is distinct from the "odd part of $\log Y$" ($=\tfrac12[\log Y(z)-\log Y(-z)]$, the integer-**odd** $\zeta(3),\zeta(5),\dots$ generator $\Gamma_{\rm odd}=\Gamma(1+z)/\Gamma(1-z)$ ). *Source: `numerics/ch11_logYo_analog_2026-11-24.py`.*

**Remark 4.4e′ (Purity of $C[2m-1]$ and $E(m)$: no odd zetas, no Euler constant).** The two sequences above are *automatically* rational, and the set of constants they draw on is exactly $\{B_{2n},\mathbb Q\}$ (with a trivial external $\sqrt\pi$ normalization cancelled in $E(m)$). The chain is polynomial-rational at every step, so no transcendental enters:

$$\underbrace{B_{2n}\in\mathbb Q}_{\text{even, rational}}\ \longrightarrow\ \mathcal G(p)=p\coth p-1+\log\tfrac{\sinh p}{p}\ \xrightarrow{\,\text{Lagrange}\,}\ \mathcal G^{-1}\ \xrightarrow{\,q\,}\ q\circ\mathcal G^{-1}\ \longrightarrow\ C[2k+1]\in\mathbb Q\ \longrightarrow\ E(m)\in\mathbb Q,$$

where (i) $\mathcal G$ is even with $[p^{2n}]\mathcal G=\tfrac{2^{2n}B_{2n}}{(2n)!}(1+\tfrac1{2n})$ and $[p^{2n+1}]\mathcal G\equiv0$; (ii) $q(p)=p\coth p-1$ is likewise even and Bernoulli-only; (iii) Lagrange inversion of the bijective $\mathcal G$ (inverting the *even* $y=p^2$ series, never the non-injective $q$) preserves rationality; (iv) the saddle bridge $G_o^{-1}(\mathcal G(p))=q(p)$ ([Theorem 4.4a](#45-saddle-parametrization-and-g_o-1)) yields $C[2k+1]=(k+1)2^{-k}[z^{k+1}](q\circ\mathcal G^{-1})$; (v) $E(m)=(-1)^m(m-1)!\,2^m C[2m-1]$ multiplies by rationals. Consequently **no odd zeta $\zeta(2n+1)$ and no Euler constant $\gamma$ appear anywhere**: the zeta *ladder* that superficially generates $C[2j+1]$ ([Cor. 6.6.1a](06_Zeta_Connections.md)) is Gevrey-1 *divergent* and its only content is rationality-by-cancellation ([Remark 6.3.1](06_Zeta_Connections.md)) — the transcendent half-integer zetas $\zeta(\tfrac12\pm i)$ fold into the single *finite* combination $B_{2n}=\zeta(1-2n)\cdot(\text{rational})$ via the functional equation, and $\zeta(-2n)=0$. The integer-odd zetas $\zeta(3),\zeta(5),\dots$ live only in the *orthogonal* object $\Gamma_{\rm odd}=\Gamma(1+z)/\Gamma(1-z)$ (with $\log\Gamma_{\rm odd}=-2\gamma z-2\sum_{m\ge1}\tfrac{\zeta(2m+1)}{2m+1}z^{2m+1}$), never in $C[2m-1]$/$E(m)$. *Source: `numerics/ch_purity_Codd_nozetaodd_2026-12-06.py` (exact `Fraction`/`sp.bernoulli`).*

---

**Definition 4.3.** Define $G_o^{-1}(z)$ by the series:

$$G_o^{-1}(z) = \sum_{k=0}^{\infty} \frac{C[2k+1]}{2(k+1)}\,(2z)^{k+1}.$$

**Theorem 4.4.** $G_o^{-1}$ is the functional inverse of $G_o$: $G_o^{-1}(G_o(t)) = t$.

*Proof.* From [Corollary 3.6](03_Y_Function.md#33-relation-to-lambert-w-function), $W(-e^{-1-z}) = -1 + \mathcal{E}(z) - G_o^{-1}(z)$, where $\mathcal{E}(z)$ is the even part of that corollary (the $G_e$-inverse being $G_e^{-1}(z)=-i\,\mathcal{E}(-z)/\pi$). Since $W$ is defined by $W e^W = x$ via Lagrange inversion, $G_o^{-1}$ inverts $G_o$. $\square$

**Proposition 4.5.** The first few terms of $G_o(z)$ are:

$$G_o(z) = \frac{3z}{2} + \frac{z^2}{20} + \frac{z^3}{1050} - \frac{z^4}{1400} - \frac{47z^5}{673750} + \frac{701z^6}{37537500} + O(z^7).$$

*Proof.* Series reversion of $G_o^{-1}$ or inversion of the saddle parametrization of Theorem 4.4a. $\square$

**Remark 4.5a (Closed forms: $G_o$ by Lagrange inversion, and $\mathcal G$ as the Bernoulli master series for $C[2k-1]$).** The coefficients of $G_o$ admit a closed Lagrange–Bürmann form. Writing $G_o^{-1}(z)=z\,A(z)$ with
$$A(z)=\sum_{k\ge0}\frac{C[2k+1]\,2^k}{k+1}\,z^k,\qquad A(0)=\tfrac23,$$
one has
$$\boxed{[z^m]\,G_o(z)=\frac1m\,[u^{m-1}]\Bigl(\frac{u}{G_o^{-1}(u)}\Bigr)^{m}=\frac1m\,[u^{m-1}]\,A(u)^{-m},}$$
which reproduces Proposition 4.5 and continues it as
$$G_o(z)=\tfrac32 z+\tfrac{z^2}{20}+\tfrac{z^3}{1050}-\tfrac{z^4}{1400}-\tfrac{47z^5}{673750}+\tfrac{701z^6}{37537500}+\tfrac{6569z^7}{1532781250}+\cdots,$$
with $G_o^{-1}(G_o(z))=z$ identically (verified coefficient-exact to $z^{12}$).

The master action $\mathcal G$ of Theorem 4.4a is a *pure Bernoulli series*: since $[p^{2n}](p\coth p-1)=\tfrac{2^{2n}B_{2n}}{(2n)!}$ and $[p^{2n}]\log(\sinh p/p)=\tfrac{2^{2n}B_{2n}}{2n\,(2n)!}$,
$$\boxed{[p^{2n}]\,\mathcal G(p)=\frac{2^{2n}B_{2n}}{(2n)!}\Bigl(1+\tfrac1{2n}\Bigr)\qquad(n\ge1),}$$
i.e. $\mathcal G(p)=\tfrac12p^2-\tfrac1{36}p^4+\tfrac1{405}p^6-\tfrac1{4200}p^8+\cdots$ (this is the $b_n=a_n(1+\tfrac1{2n})$ of Remark 4.4c, made explicit). The odd Nemes coefficients are then exactly the *Lagrange image* of this Bernoulli series composed with $q(p)=p\coth p-1$:
$$\boxed{C[2k+1]=(k+1)\,2^{-k}\,[z^{k+1}]\bigl(q\circ\mathcal G^{-1}\bigr)(z),}$$
which is the content of the saddle relation $G_o^{-1}(\mathcal G(p))=q(p)$ (Theorem 4.4a) read coefficient-wise. **Relation to $C[2k-1]$.** The index set $\{C[2k+1]\}_{k\ge0}=\{C[2m-1]\}_{m\ge1}$ is precisely the family carried by $G_o^{-1}$, so $\mathcal G$ is the Bernoulli-generated object whose inversion (composed with the trivially-inverted quadratic $q$, $q'(0)=1/3$) produces the whole odd Nemes family — and through $E(m)=(-1)^m(m-1)!\,2^m C[2m-1]$ the "half-Bernoulli" tree moments of Remark 4.4e. **Verdict.** The even sector carries $B_{2m+2}$ *linearly* in $\log Y_e$ ([Thm 2.8](02_Ye_Function.md#251-exponential-formula-bernoulli-numbers)); the odd sector carries the *same* $B_{2n}$ only through the one nonlinear step of Lagrange inversion of $\mathcal G$ — which is why $C[2k+1]$ (hence $E(m)$) is rational but is not a *linear* Bernoulli combination. *Verified exactly (Fraction arithmetic, $k\le11$, zero residual); source: `numerics/ch11_Go_Gp_Codd_2026-11-24.py`.*

**Remark 4.5b (Explicit coefficients of $G_o$: multinomial closed form and Newton reversion; the $\zeta$–coth substitution is a re-derivation).** The Lagrange coefficient of Remark 4.5a unfolds into a *finite* multinomial form. With $a_k=\frac{C[2k+1]2^k}{k+1}$ and $a_0=\tfrac23$,

$$\boxed{[z^m]\,G_o(z)=\frac{a_0^{-m}}{m}\sum_{r=0}^{m-1}(-1)^r\binom{m+r-1}{r}\,[u^{m-1}]\Bigl(\sum_{k\ge1}\tfrac{a_k}{a_0}u^k\Bigr)^{r},}$$

where the inner bracket is a finite sum over compositions $k_1+\cdots+k_r=m-1$ ($k_i\ge1$). Equivalently, the Newton-reversion recurrence is the cleanest exact generator: with $G_o^{-1}(z)=\sum_{p\ge1}d_pz^p$, $d_{k+1}=\frac{C[2k+1]2^k}{k+1}$, $d_1=\tfrac23$,

$$\boxed{g_1=\tfrac1{d_1},\qquad g_n=-\tfrac1{d_1}\sum_{p=2}^{n}d_p\,[z^n]\Bigl(\sum_{q<n}g_qz^q\Bigr)^{p}.}$$

Continuing Proposition 4.5 one further term: $[z^8]G_o=-\tfrac{60701}{148898750000}$. Both forms agree with Lagrange inversion for $m\le8$ (zero residual).

**The $\zeta$–coth substitution is a re-derivation, not a new formula.** Substituting $z=\mathcal G(p)$ into the zeta-ladder form of $G_o^{-1}$ (the coefficient identity of Corollary 6.6.1a solved for $C[2k+1]$) and matching against $q(p)=p\coth p-1$ reproduces $[p^{2n}]=\tfrac{2^{2n}B_{2n}}{(2n)!}$ coefficient-exactly to $p^{26}$ — but this is precisely the saddle bridge $G_o^{-1}\circ\mathcal G=q$ of Theorem 4.4a read coefficient-wise, so it lands on Remark 4.5a. The reason it produces nothing new is that the zeta-ladder tail $\sum_i\zeta(\tfrac12+i)(\cdots)$ is **formal only** (the inner convolution grows factorially and is cancelled only as a *complete* alternating sum; cf. the correction after Corollary 6.6.1a): substituting it back and collecting the coth coefficients returns the $B_{2n}$ that *by definition* give $\zeta(2n)$ — the circle closes with no new number. This is the same rationality-by-cancellation of Remark 6.3.1. *Verified exactly (Fraction) for the coth match; the zeta tail is quoted as formal. Source: `numerics/ch11_Go_coeffs_and_zeta_substitution_2026-11-24.py`.*

---

**Theorem 4.6a (Geometric Saddle Representation of $Y_o$).** For $z > 0$:

$$\boxed{Y_o(z) = \sqrt{\frac{2}{\pi z}} \int_0^{\infty} e^{-\mathcal{G}(p)/z}\, q'(p)\, dp,}$$

where $\mathcal{G}(p) = p\coth p - 1 + \log(\sinh p/p)$ is the two-sheet saddle uniformizer (Theorem 4.4a), and $q'(p) = \frac{d}{dp}(p\coth p - 1)$.

*Proof.* Substitute $x = \mathcal{G}(p)$ in Theorem 4.6. By Theorem 4.4a the change of variables maps the Lambert kernel to $q'(p)$, giving the stated integral. (The explicit identity $\frac{t_-}{t_--1}+\frac{t_+}{t_+-1}= \frac{\sqrt{2}\,q'(p)}{\mathcal{G}'(p)}$ follows from $t_\pm = 1-q(p)\mp p$ and $dx = \mathcal{G}'(p)dp$.) $\square$

**Corollary 4.6c (Formal Laplace Form via $G_o$).** For $z>0$:

$$\boxed{Y_o(z) = \sqrt{\frac{2}{\pi z}} \int_0^{\infty} e^{-G_o(u)/z}\, du.}$$

*Proof.* Substitute $u = q(p)$ in Theorem 4.6a. Since $q(0^+)=0$, $q(\infty)=\infty$, and $\mathcal{G}(p)=G_o(q(p))$, this gives the one-variable Laplace form. $\square$

---

**Remark 4.7f (Relation between $G_e$, $G_o$, and $\mathcal{G}$).** All three descend from the same master action $\mathcal{G}(p)$. The even sector uses $G_e(t) = -\mathcal{G}(i\pi t)$, the odd sector uses $G_o(q(p)) = \mathcal{G}(p)$, and $Y$ uses $\mathcal{G}(p)$ directly.

**Remark 4.7g (Unified Real-Sheet Integral Package).**

$$\boxed{Y_e(z)=\sqrt{\frac{2}{\pi z}}\int_0^\infty e^{-\mathcal{G}(p)/z}\,dp,}\qquad
\boxed{Y_o(z)=\sqrt{\frac{2}{\pi z}}\int_0^\infty e^{-\mathcal{G}(p)/z}\,q'(p)\,dp,}\qquad
\boxed{Y(z)=\sqrt{\frac{2}{\pi z}}\int_0^\infty e^{-\mathcal{G}(p)/z}\,(1+q'(p))\,dp.}$$

**Remark 4.7h (Why the even saddle sits at argument $<0$ and the odd at $>0$; verified 2026-09-14).** Both Laplace forms $\int e^{-zG}$ converge for $z>0$ because $G_e\ge0$ on $[0,1]$ and $\mathcal{G}\ge0$ on $[0,\infty)$ (saddle at $0$ in each case). The *mapping of the saddle parameter to the argument* differs:
- **Odd sector:** the two-sheet uniformizer uses real $p\ge0$ with $q(p)\ge0$ and $G_o(q(p))=\mathcal{G}(p)$ ([Theorem 4.4a](#45-saddle-parametrization-and-g_o-1)); the argument of $e^{-(\cdot)/z}$ is therefore $+z$ (positive real).
- **Even sector:** $G_e$ comes from the imaginary continuation $G_e(t)=-\mathcal{G}(i\pi t)$ (verified to rel $\le 4\cdot10^{-41}$ on $0.1\le t\le0.99$), and the $\Gamma^*$-type Stirling factor turns that phase into argument $-1/z$: $Y_e(-1/z)=\sqrt{2\pi z}\int_0^1 e^{-zG_e(t)}dt$ ([Theorem 2.4](02_Ye_Function.md#22-integral-representations)).

This asymmetry is consistent with the reflection laws: $Y_e(-z)=1/Y_e(z)$ is a pure inversion — the even branch is **self-dual** under $z\mapsto1/z$ as a property of the *involutive* $Y_e$, and the underlying "pure inversion" of $\Gamma^*$ holds only up to the Bose factor, $\Gamma^*(z)\Gamma^*(-z)=\tfrac1{1-e^{-2\pi i z}}$ (verified to $10^{-41}$; the two are not equal pointwise, since $\Gamma^*(-z)$ has poles at $z=1/n$ whereas $1/Y_e(z)$ is smooth), whereas $Y_o(-z)\neq-Y_o(z)$ carries the branch factor $i\operatorname{sgn}(z)$ plus the $C[4k+1]$ sub-sum ([Prop. 4.1b](#42-argument-reflection-and-gammastar-decomposition)) — the odd branch has a cut, so it is evaluated on the positive axis. Numerics: `numerics/m25_z3.py`; *Source: `notes/NOTE_parity_duality.md`, §§5–6.*

**Branch precisation (added 2026-11-20, `numerics/ch04_Bose_reflection_engine.py`).** The Bose reflection
$\Gamma^*(z)\Gamma^*(-z)=1/(1-e^{\mp2\pi iz})$ is **branch-aware** and must be stated per half-plane:
$$\Gamma^*(z)\Gamma^*(-z)=
\begin{cases}\dfrac{1}{1-e^{+2\pi i z}}, & \operatorname{Im}z>0,\\[4pt]
\dfrac{1}{1-e^{-2\pi i z}}, & \operatorname{Im}z<0,\end{cases}$$
and on the imaginary axis both collapse to the single sign-definite real statement
$$\Gamma^*(iy)\Gamma^*(-iy)=\frac{1}{1-e^{-2\pi y}}>0,\qquad |1/\Gamma^*(iy)|=\sqrt{1-e^{-2\pi y}},$$
verified to $10^{-61}$. **Trap:** the literal lower-half form $\Gamma^*(-z)(1-e^{-2\pi iz})=1/\Gamma^*(z)$ evaluated
naively at $z=iy$ carries the **wrong sign** (measured error $\sim5\cdot10^{2}$ at $y=1$); the correct imaginary-axis
engine is $\Gamma^*(-iy)(1-e^{-2\pi y})=1/\Gamma^*(iy)$. The reflection is a statement of **amplitude only** (both
sides are positive-real on the axis), so it annihilates $|\Gamma^*|$ exactly but is silent about the phase
$\theta(y)=-\operatorname{Im}\log\Gamma^*(iy)$.

**Remark 4.7i (Parity duality $\zeta(2n)\leftrightarrow Y_e$, $\zeta(\tfrac12\pm n)\leftrightarrow Y_o$; verified 2026-11-13).** The even/odd split of the extended-Gamma extension is in exact correspondence with the trivial/critical split of zeta, on the level of *values* (not of meromorphic continuation):

- **(a) Even $C[2k]$ $\leftrightarrow$ $\zeta(2m)$.** Writing $1/\Gamma^*\big(\tfrac1w\big)=\exp\sum_{m\ge1}\tfrac{B_{2m}}{2m(2m-1)}w^{2m-1}$ with $B_{2m}=(-1)^{m+1}\tfrac{2(2m)!}{(2\pi)^{2m}}\zeta(2m)$, Lagrange inversion gives $C[2k]=\tfrac{\gamma_k}{(2k-1)!!}$, $\gamma_k=[w^k]\Gamma^*(1/w)$, so each even Nemes coefficient is a *rational polynomial* in $\zeta(2m)$. Exact to order 6: $C[2]=\tfrac1{12},\ C[4]=\tfrac1{864},\ C[6]=-\tfrac{139}{777600},\ C[8]=-\tfrac{571}{261273600}$. **Priority note:** this step is classical — the Bernoulli log-$\Gamma$ series is DLMF 5.11.1 / Whittaker--Watson §12.33 (cf. [Ref. 5](15_References.md#primary-references)), the $\Gamma^*$ Stirling coefficients are DLMF 5.11.3--5.11.6, and the explicit-$g_k$ / resurgence theory is Boyd (1994, [Ref. 15](15_References.md#supplementary-references)), Nemes (2015, [Ref. 20](15_References.md#supplementary-references)), with the $d_n$-recurrence from Paris (2014, [Ref. 17](15_References.md#supplementary-references)).

- **(b) Odd $C[2m-1]$ $\leftrightarrow$ $\zeta(\tfrac12\pm n)$.** $C[2m-1]=\tfrac{(-1)^m}{2^m(m-1)!}\sqrt{\tfrac2\pi}\,\zeta_*(\tfrac32-m)$ with $\zeta_*(s)=\sum_{j\le J}r_j\zeta(s+j)+R_J$; verified $m=1..6$ to $10^{-20}\ldots10^{-37}$ (the tail $R_J$ is mandatory — without it only $\sim10^{-4}$).

- **(c)** In the unified package ([Remark 4.7g](#45-saddle-parametrization-and-g_o-1)), $Y_e$ carries measure $1$ and $Y_o$ carries $q'=(p\coth p-1)'$; **all** half-integer zeta content lives in $q'$, whose coefficients are $\propto B_{2m}\propto\zeta(2n)$.

**Verdict: a reframe, not a roadmap.** The correspondence is exact ([twierdzenie+numeryka]) but it does **not** open a lever on $\zeta(\tfrac12+it)$: (i) the anchors $\zeta(\tfrac12\pm n)$ are discrete and carry no continuous symmetry — $\zeta_*$ has *no* functional equation (its pole lattice is one-sided), so there is no critical-line analogue; (ii) the RH hinges ($F(t)=\sum_n n^{-5/4}/\Gamma^*(n)\cos(t\ln n)$ and $c_B=\tfrac1{2\pi}$) have weights $1/\Gamma^*(n)=Y_e(-1/n)$, i.e. the *even* sector, so the parity split does not separate the "easy" part from the min-modulus wall (both enter through $\Gamma^*$); (iii) the pivotal gap (uniform $\inf F>0$) is unchanged. The one *sharp* new datum is that $G_e(t)=1-\pi t\cot\pi t-\log\tfrac{\sin\pi t}{\pi t}$ (purely trigonometric, $= -\mathcal G(i\pi t)$ exactly) pins "even = trigonometric/Bernoulli" at the master-action level, and $\Gamma^*(z)\Gamma^*(-z)=\tfrac1{1-e^{-2\pi iz}}$ shows $Y_e$ is self-dual only after absorbing the Bose factor. *Source: `numerics/ch_parity_duality.py`.*

---

## 4.6 Odd Logarithmic Lift

**Definition 4.7a.** Define the odd logarithmic lift by

$$\boxed{\Lambda_o(x):=\sum_{n=1}^{\infty} Y_o\!\left(\frac{1}{n}\right)\frac{-(-x)^n}{n\sqrt{2\pi n}},\qquad |x|<1.}$$

**Theorem 4.7b (Integral Form).** For $|x|<1$:

$$\boxed{\Lambda_o(x)=\frac{1}{\pi}\int_0^{\infty}\log\!\left(1+x e^{-G_o(u)}\right)du.}$$

Equivalently, in the saddle variable $p$,

$$\Lambda_o(x)=\frac{1}{\pi}\int_0^{\infty}\log\!\left(1+x e^{-\mathcal{G}(p)}\right)q'(p)\,dp,\qquad q'(p)=\frac{\cosh p}{\sinh p}-\frac{p}{\sinh^2 p}.$$

*Proof.* Insert Corollary 4.6c into the defining series and interchange sum/integral. $\square$

**Definition 4.7b.1 (The negative-side companion $F_2[x]$ — added 2026-11-30).** The sign-flipped companion of $\Lambda_o$ replaces $Y_o(\tfrac1n)$ by $Y_o(-\tfrac1n)$ (purely imaginary on the lower side):

$$F_2[x]:=\sum_{n\ge1}Y_o\!\Big(-\frac1n\Big)\frac{-(-x)^n}{n\sqrt{2\pi n}},\qquad |x|<1.$$

**Proposition 4.7b.2 (Closed form of $F_2$ through the symmetrized Lambert kernel).** For $|x|<1$,

$$\boxed{F_2[x]=\frac{1}{\pi i}\int_0^\infty\operatorname{Re}\!\Big[\frac{W_0(-e^{t-1})}{1+W_0(-e^{t-1})}\Big]\log\!\big(1+x\,e^{-t}\big)\,dt.}$$

Here $\operatorname{Re}[W_0/(1+W_0)]=\tfrac12(\tfrac{W_0}{1+W_0}+\tfrac{W_{-1}}{1+W_{-1}})$ (the two branches are conjugate on the cut $-e^{t-1}\le-1/e$), so the kernel is branch-symmetrized exactly as in [Remark 4.6a](#44-relation-to-lambert-w). The $\operatorname{Re}$ is **essential**, not cosmetic: the "bare" complex branch form $\tfrac1{\pi i}\int\frac{W}{1+W}\log(1+xe^{-t})dt$ injects a spurious real gain $\sim0.1$ (because $\int_0^\infty e^{-nt}\operatorname{Im}[W_0(-e^{t-1})/(1+W_0)]\,dt\neq0$), whereas $F_2[x]$ is purely imaginary. *Verified to $10^{-46}$ at $x=0.1,0.3,0.5$.*

**Proposition 4.7b.3 (Full-sector decomposition).** Adding the even anchor ([Corollary 2.9.5](02_Ye_Function.md#241-lambert-w-series-in-terms-of-y_e)) closes the full sector cleanly, with no mixed terms:

$$\boxed{W\!\Big(\frac{x}{e}\Big)+F_2[x]=\sum_{n\ge1}Y\!\Big(-\frac1n\Big)\frac{-(-x)^n}{n\sqrt{2\pi n}},\qquad Y(-\tfrac1n)=Y_e(-\tfrac1n)+Y_o(-\tfrac1n).}$$

*Verified to $10^{-46}$ at $x=0.1,0.3,0.5$.*

**Proposition 4.7b.4 (Odd-sector Ramanujan–Master Mellin; the exact counterpart of Theorem 2.10).** With $D_x:=\partial_x$ and $F_1=\Lambda_o$,

$$\boxed{\;M[D_x F_1](s)=\int_0^\infty \big(\partial_x\Lambda_o[x]\big)\,x^{s-1}\,dx=\frac{\pi}{\sin\pi s}\,\frac{Y_o\!\big(\tfrac1{1-s}\big)}{\sqrt{2\pi(1-s)}},\qquad 0<s<1.}$$

This is the structural odd-sector analogue of the even [Theorem 2.10](02_Ye_Function.md#242-application-of-ramanujans-master-theorem): the same $\tfrac{\pi}{\sin\pi s}$ Ramanujan–Master kernel, with $Y_e\mapsto Y_o$ and the derivative $D_x$ shifting the evaluation index to $\tfrac1{1-s}$. *Verified non-circularly (via the independent $\varphi(t)=t-1-\log t$ integral) to $10^{-46}$ at $s\in\{0.3,0.5,0.7\}$; source: `numerics/ch_yo_F1F2_verify.py`.*

**Proposition 4.7b.5 (Symmetric even/odd Ramanujan–Master pair; the *convergent* derivative form — added 2026-12-01).** The even sector has the exact mirror of [Prop. 4.7b.4](#46-odd-logarithmic-lift) *in the same $D_x$-convention*. With $W$ the principal Lambert branch (so $\partial_x W(x/e)=\tfrac{W(x/e)}{x\,(1+W(x/e))}$),

$$\boxed{\;M[D_x W(x/e)](s)=\int_0^\infty\big(\partial_x W(x/e)\big)\,x^{s-1}\,dx=\frac{\pi}{\sin\pi s}\,\frac{Y_e\!\left(-\tfrac1{1-s}\right)}{\sqrt{2\pi(1-s)}},\qquad 0<s<1.}$$

Together with [Prop. 4.7b.4] the two sectors close into a *single* symmetric identity — the same $\tfrac{\pi}{\sin\pi s}$ Ramanujan–Master kernel and the same $\tfrac1{\sqrt{2\pi(1-s)}}$ normalization, with only the pair $W(x/e)\leftrightarrow\Lambda_o$ and $Y_e(-\tfrac1{1-s})\leftrightarrow Y_o(+\tfrac1{1-s})$ exchanged:

$$\boxed{
M[D_x W(x/e)](s)=\frac{\pi}{\sin\pi s}\,\frac{Y_e\!\left(-\tfrac1{1-s}\right)}{\sqrt{2\pi(1-s)}}\,,\qquad
M[D_x\Lambda_o](s)=\frac{\pi}{\sin\pi s}\,\frac{Y_o\!\left(+\tfrac1{1-s}\right)}{\sqrt{2\pi(1-s)}}.
}$$

**Why the derivative is essential (not a convention).** Both lifts grow at infinity — $W(x/e)\sim\log x$ and $\Lambda_o(x)\sim(\log x)^{3/2}$ ($x\to\infty$, measured ratio to $(\log x)^{3/2}$ climbing $0.66\to0.90$ over $x\in[10^3,10^9]$) — so the *bare* Mellin transforms $M[W(x/e)](s)$ and $M[\Lambda_o](s)$ diverge at $x\to\infty$ for every $s>0$. One checks $D_x W(x/e)\sim\tfrac1x$ and $D_x\Lambda_o(x)\sim(\log x)^{1/2}/x$, which against $x^{s-1}$ converge precisely for $s<1$. The no-derivative [Theorem 2.10](02_Ye_Function.md#242-application-of-ramanujans-master-theorem) is therefore the Ramanujan–Master *regularized* (analytic-continuation) value of a divergent bare integral, while the $D_x$-pair above is a *genuinely convergent* integral identity. *Verified to $10^{-16}$ (even) and $10^{-13}$–$10^{-15}$ (odd, oscillatory $\varphi$-integral; $10^{-46}$ in mpmath dps 45) at $s\in\{0.3,0.5,0.7\}$; the growth orders via `numerics/test_Ramanujan_asymp2.wl`; source: `numerics/test_Ramanujan_symmetric_pair.wl`, `numerics/ch_yo_F1F2_verify.py`.*

**Corollary 4.7c (Formal Polylogarithm Expansion).** For $|x|<1$:

$$\boxed{\Lambda_o(x)=-\frac{1}{\pi}\sum_{k=0}^{\infty} C[2k+1]2^k\Gamma(k+1)\operatorname{Li}_{k+2}(-x).}$$

*Proof.* Expand the integral form using $(G_o^{-1})'(y) = \sum_k C[2k+1](2y)^k$ against $\log(1+x e^{-y})$. $\square$

**Corollary 4.7c.1 (Formal local branch law for $\Lambda_o$).** Let $u := \log(1/(-x))$, so $u\to 0^+$ as $x\to -1^+$. Then

$$\Lambda_o(x)=K_o+\frac{G_o^{-1}(-u)}{\pi}\log u + \sum_{n=1}^{\infty} a_n^{(o)}u^n,$$

with $K_o := -\frac{1}{\pi}\sum_{k=0}^{\infty} C[2k+1]2^k\Gamma(k+1)\zeta(k+2)$. In particular, the leading singular term is

$$\Lambda_o(x)=-\frac{2}{3\pi}u\log u+O(u)\qquad (x\to -1^+).$$

*Proof.* Expand $\operatorname{Li}_{k+2}(e^{-u}) = -\frac{u^{k+1}}{(k+1)!}\log u + R_{k+2}(u)$ in Corollary 4.7c. The coefficient of $\log u$ becomes $G_o^{-1}(-u)/\pi$ since the polylog expansion carries the factor $(-u)^{k+1}$ (see [Section 6](06_Zeta_Connections.md) for the detailed derivation). The constant term $K_o$ collects $\zeta(k+2)$ regular parts. $\square$

**Remark 4.7c.2 (Interpretation).** The singularity at $x=-1$ is governed by $G_o^{-1}(-u)$, not by a constant. The first term $-\frac{2}{3\pi}u\log u$ comes from $C[1]=2/3$ and $G_o^{-1}(-u)\sim -2u/3$. After subtracting the singular term, the remainder is regular at $u=0$.

**Proposition 4.7c.3 (Local Lambert-W inversion law for $\Lambda_o$).** Let

$$y:=\Lambda_o(-e^{-u}),\qquad \widehat y:=y-K_o,$$

and write $\widehat y = c\,u\log u + d\,u + e\,u^2 + f\,u^3 + O(u^4)$ with $c=-2/(3\pi)$, $d=a_1^{(o)}$, $e=a_2^{(o)}$, $f=a_3^{(o)}$. Define

$$w:=W_{-1}\!\left(\frac{\widehat y}{c}e^{d/c}\right),\qquad u_0:=\frac{\widehat y}{c\,w}.$$

Then

$$u = u_0 - \frac{e}{c}\frac{u_0^2}{w+1} + u_0^3\!\left(-\frac{f}{c(w+1)} + \frac{2e^2}{c^2(w+1)^2} - \frac{e^2}{2c^2(w+1)^3}\right) + O(u_0^4).$$

The leading Lambertian law is $u \sim \widehat y/(c\,W_{-1}((\widehat y/c)e^{d/c}))$ as $\widehat y\to 0^-$.

*Proof.* Group $\widehat y = c\,u\log(e^{d/c}u) + e\,u^2 + f\,u^3 + \cdots$. Inverting the model equation $\widehat y = c\,u\log(e^{d/c}u)$ gives $u_0$, then perturbing produces the correction terms. $\square$

**Corollary 4.7c.5 (Direct local inverse in $x$).** The local inverse in the original variable is

$$x(y) = -e^{-u(y)},$$

so the leading law is $x(y) \sim -\exp(-\widehat y/(c\,W_{-1}((\widehat y/c)e^{d/c})))$.

**Remark 4.7c.6 (Analogy with ProductLog).** The odd lift leads to a two-step mechanism: $y\rightsquigarrow u(y)$ via $W_{-1}$, then $x(y) = -e^{-u(y)}$. At $x=0$, the inverse is an ordinary analytic reversion (unlike the exact Lambert inverse of the even lift).

**Proposition 4.7d (Real-Axis Structure).** $\Lambda_o$ extends holomorphically to $\mathbb{C}\setminus(-\infty,-1]$. For $x>-1$,

$$\Lambda_o'(x)=\frac{1}{\pi}\int_0^{\infty}\frac{e^{-G_o(u)}}{1+x e^{-G_o(u)}}\,du > 0,\qquad \Lambda_o''(x) < 0,$$

so $\Lambda_o$ is strictly increasing and concave on $(-1,\infty)$.

**Remark 4.7e (Comparison with ProductLog).** $\Lambda_o$ shares the branch at $x=-1$ with $\operatorname{ProductLog}(x/e)$, but the singularity is $\varepsilon\log\varepsilon$ type rather than square-root.

---

## 4.7 Relation to Gamma Function

**Theorem 4.11.** For $z > 0$:

$$Y_o\!\left(\frac{1}{z}\right) = e^z \sqrt{\frac{2z}{\pi}}\, E_{-z}(z) - \frac{e^z\, \Gamma(z)}{\sqrt{2\pi/z}\, z^z}.$$

*Proof.* Substitute $z\to 1/z$ in Theorem 4.2. $\square$

### 4.7.1 The Binet bridge: $\log Y_e$ generates $Y_o$ via $G_e$ and Laplace (added 2026-11-30)

Since $Y_e(1/s)=\Gamma^*(s)$ ([Definition 4.1a](#42-argument-reflection-and-gammastar-decomposition)), the even-sector
object $\log Y_e=\log\Gamma^*$ and the odd-sector object $Y_o$ are not two independent faces: the odd sector is reached
from the **logarithm** of the even sector by a single bridge, the even master action $G_e$ ([Remark 4.7f](#45-saddle-parametrization-and-go-1)),
followed by a Laplace transform. The whole chain is

$$
\log\Gamma^* \;\xrightarrow{\,z\to z\pm G_e(x)\,i\,}\; \xrightarrow{\,\int_0^1 dx\,}\; \xrightarrow{\,\partial_z^2\,}\; \xrightarrow{\,\mathcal L[\cdot,\tfrac{\pm 1}{is}]\,\sqrt{\pm s}\,}\; \text{(the two $Y_o$ kernels).}
$$

Each link is verified to machine precision (see *Source* below). The ingredients:

**(i) Binet kernel.** $\log\Gamma^*$ has the Malmsten–Binet first integral

$$
\log\Gamma^*\!\left(\frac{z}{2\pi}\right)=\int_0^\infty K(t)\,\frac{e^{-zt}}{t}\,dt,
\qquad K(t)=\frac{1}{e^{2\pi t}-1}-\frac{1}{2\pi t}+\frac12 .
$$

By the Bose reflection $\Gamma^*(it)\Gamma^*(-it)=1/(1-e^{-2\pi t})$ the kernel is the squared modulus of $\Gamma^*$ on the
imaginary axis:

$$
K(t)=|\Gamma^*(it)|^2-\frac12-\frac{1}{2\pi t},\qquad |\Gamma^*(it)|^2-1=\frac{1}{e^{2\pi t}-1}.
$$

So $\log\Gamma^*$ is the Laplace transform of a **Bose occupation number** — the even (Stirling) sector reads only
$|\Gamma^*|^2$, i.e. the phase of $\Gamma^*(it)$ is invisible.

**(ii) Factor bridge at complex argument.** The identity
$1/(\Gamma^*(w)\sqrt{2\pi w})=\int_0^1 e^{-w\,G_e(x)}dx$ extends stably to $w=\pm i t$:

$$
\int_0^1 e^{\mp i\,t\,G_e(x)}dx=\frac{1}{\Gamma^*(\pm it)\sqrt{\pm 2\pi i t}} .
$$

**(iii) Composed Binet.** Substituting $z\to z+G_e(x)\,i$ and integrating in $x$ projects $|\Gamma^*|^2$ onto the
**reciprocal** $1/\Gamma^*(it)$ — the phase becomes visible — leaving a single integral in the Borel variable $t$:

$$
\int_0^1\log\Gamma^*\!\left(\frac{z+G_e(x)\,i}{2\pi}\right)dx
=\int_0^\infty K(t)\,\frac{e^{-zt}}{t}\,\frac{1}{\Gamma^*(it)\sqrt{2\pi i t}}\,dt .
$$

**(iv) Second derivative and Laplace split.** Two derivatives in $z$ put a factor $t$ in the numerator, and the Laplace
transform in $z$ at $\pm 1/(is)$ (times $\sqrt{\pm s}$) opens the pair of resolvent kernels carrying the
half-integer phases $(-1)^{1/4},(-1)^{3/4}$:

$$
\mathcal L_z\!\left[\int_0^1 \partial_z^2\log\Gamma^*\!\left(\tfrac{z+G_e(x)i}{2\pi}\right)dx\right]\!\left(\tfrac{1}{is}\right)\cdot\sqrt{s}
\;=\; \frac{1}{\sqrt{2\pi}}\int_0^\infty \frac{(-1)^{3/4}\,s^{3/2}\sqrt{t}}{(i-st)\,(e^{2\pi t}-1)\,\Gamma^*(it)}\,dt
\;+\; \int_0^\infty\Big(\tfrac12-\tfrac{1}{2\pi t}\Big)\frac{\sqrt{s}}{\tfrac1{is}+t}\,\frac{t}{\Gamma^*(it)\sqrt{2\pi it}}\,dt,
$$

$$
\mathcal L_z\!\left[\int_0^1 \partial_z^2\log\Gamma^*\!\left(\tfrac{z-G_e(x)i}{2\pi}\right)dx\right]\!\left(-\tfrac{1}{is}\right)\cdot\sqrt{-s}
\;=\; \frac{-i}{\sqrt{2\pi}}\int_0^\infty \frac{(-1)^{1/4}\,s^{3/2}\sqrt{t}}{(i+st)\,(e^{2\pi t}-1)\,\Gamma^*(-it)}\,dt
\;+\; \int_0^\infty\Big(\tfrac12-\tfrac{1}{2\pi t}\Big)\frac{\sqrt{-s}}{\tfrac{-1}{is}+t}\,\frac{t}{\Gamma^*(-it)\sqrt{-2\pi it}}\,dt.
$$

The split is an *identity* (no quadrature): by (iii) the composed second derivative equals
$\int_0^\infty K(t)\,t e^{-zt}/\big(\Gamma^*(it)\sqrt{2\pi it}\big)dt$ with $K=\tfrac1{e^{2\pi t}-1}-\tfrac1{2\pi t}+\tfrac12$, so
$\mathcal L_z[e^{-zt}](a)=1/(a+t)$ splits $K$ into its Bose part $\tfrac1{e^{2\pi t}-1}$ and its regularization part
$\tfrac12-\tfrac1{2\pi t}$; the former yields the first term, and the coefficient identity
$\tfrac1{\sqrt{2\pi i}}=-(-1)^{3/4}\tfrac1{\sqrt{2\pi}}$ ($\Leftrightarrow\tfrac1{\sqrt i}=-(-1)^{3/4}=\tfrac{1-i}{\sqrt2}$) closes it.
The first (Bose) term of each line is precisely one kernel of the resurgence integral of
[Theorem 4.13](#48-hypergeometricu-representation); read together at $s=z$ they give the canonical form

$$
Y_o(z)=\frac23\sqrt{\frac{2z}{\pi}}+\frac{1}{2\pi i}\int_0^\infty
\left[\frac{(-1)^{1/4}\sqrt{t}\,z^{3/2}}{(i+tz)(e^{2\pi t}-1)\,\Gamma^*(-it)}
-\frac{(-1)^{3/4}\sqrt{t}\,z^{3/2}}{(i-tz)(e^{2\pi t}-1)\,\Gamma^*(it)}\right]dt .
$$

So the explicit closed form of $Y_o$ in terms of $\log Y_e=\log\Gamma^*$ is: **the two second-$z$-derivative integrals**

$$
\mathcal J_\pm(z)=\int_0^1 \partial_z^2\log Y_e\!\left(\tfrac{1}{(z\pm G_e(x)i)/(2\pi)}\right)dx
=\int_0^1 \partial_z^2\log\Gamma^*\!\left(\tfrac{z\pm G_e(x)i}{2\pi}\right)dx ,
$$

whose Laplace images at $\pm 1/(is)$ (times $\sqrt{\pm s}$) are exactly the two $Y_o$ kernels of the box above, plus a
$\tfrac12-\tfrac1{2\pi t}$ border term in each. In one line, with the resonance dictionary,

$$
\boxed{\;Y_o(z)=\tfrac23\sqrt{\tfrac{2z}{\pi}}+\tfrac1{2\pi i}\int_0^\infty\left[\mathcal K_-(z,t)-\mathcal K_+(z,t)\right]dt ,\quad
\mathcal K_\pm=\text{Bose-part of }\ \mathcal L_z\!\left[\mathcal J_{\mp}\right]\!\left(\tfrac{\pm1}{is}\right)\sqrt{\pm s}\Big|_{s=z}\;}
$$

**The one-line dictionary.** The *even* sector ($\zeta(2n)$, Bernoulli, Stirling) is the **modulus** reading
$|\Gamma^*(it)|^2$; the *odd* sector ($C[2k+1]$, the tree, $\zeta_*$) is the **reciprocal** reading $1/\Gamma^*(\pm it)$
with the half-integer phases $(-1)^{\pm1/4}$ separating the two points of the imaginary axis. The bridge that converts
one into the other is precisely $G_e$ — the same even function that *defines* $Y_e=\sqrt{2\pi z}\int_0^1 e^{-zG_e}dx$ —
acting as the shift $z\to z\pm G_e(x)i$. This is a consolidation, not a new lever on the zeros: the output is $Y_o$ itself,
with its known zero set (the median fixed points, [§4.8.1](#481-asymptotics-of-the-zeros-of-yo-added-2026-11-30)).

**Simplified form (verified $10^{-26}$, 2026-11-30).** The canonical form above collapses twice. First, the two kernels
are complex conjugates pointwise ($\overline{\mathcal K_+}=\mathcal K_-$: Schwartz reflection $\overline{\Gamma^*(it)}=\Gamma^*(-it)$
plus $\overline{i+tz}=-(i-tz)$), so the pair is a **single real integral**; second, the Bose denominator cancels against
$\Gamma^*(\mp it)$ by the reflection $\Gamma^*(it)\Gamma^*(-it)=1/(1-e^{-2\pi t})$, moving $\Gamma^*$ to the numerator:
$1/[(e^{2\pi t}-1)\Gamma^*(-it)]=\Gamma^*(it)/e^{2\pi t}$. Writing
$\Gamma^*(it)=|\Gamma^*(it)|\,e^{i\theta(t)}$ with $\theta(t)=\arg\Gamma^*(it)$ and $|\Gamma^*(it)|^2=1/(1-e^{-2\pi t})$,
the minimal form is

$$
\boxed{\;Y_o(z)=\frac23\sqrt{\frac{2z}{\pi}}+\frac1\pi\int_0^\infty
\frac{\sqrt t\,z^{3/2}}{e^{\pi t}\sqrt{e^{2\pi t}-1}}\;
\operatorname{Im}\!\left[\frac{e^{i(\pi/4+\theta(t))}}{i+tz}\right]dt,\qquad \theta(t)=\arg\Gamma^*(it).\;}
$$

So the **only** transcendental input to $Y_o$ is the single real phase $\theta(t)=\operatorname{Im}\log\Gamma^*(it)$ of the
even-sector object on the imaginary axis: the even sector ($Y_e$) reads the modulus $|\Gamma^*(it)|^2=1/(1-e^{-2\pi t})$
(an elementary Bose occupation number), and the odd sector ($Y_o$) reads exactly what that modulus does *not* determine —
the phase. This is the sharp form of the one-line dictionary above. *Source: `numerics/ch_binet_bridge_verify.py`.*

**Dispersion closure (the "sum of $\log\Gamma^*$ logs" closes on a Hilbert transform; 2026-12-01).** Writing
$\log\Gamma^*(it)=m(t)+i\theta(t)$ with the Bose modulus $m(t)=-\tfrac12\log(1-e^{-2\pi t})$, the phase is the *Hilbert
transform* of $m$ with no boundary term (from $\log\Gamma^*$ analytic on $\operatorname{Re}z>0$ and $\log\Gamma^*(z)\to0$):

$$
\boxed{\;\theta(t)=\arg\Gamma^*(it)=\frac{2t}{\pi}\int_0^\infty\frac{m(\tau)-m(t)}{\tau^{2}-t^{2}}\,d\tau,\qquad
m(t)=-\tfrac12\log(1-e^{-2\pi t}).\;}
$$

Hence the entire $Y_o$ integral reads one real function of the Bose occupation log, and its phase enters only as
$e^{i(\pi/4+\theta(t))}$ with $\theta=\mathcal H m$. Two companions close the $q$-centric picture: the even sector is the
*Binet* pass $\log\Gamma^*(z)=\log Y_e(1/z)=\int_0^\infty e^{-zt} q(t/2)\,t^{-2}dt$ with the EM $q(p)=p\coth p-1$
([§4.7.1](#471-the-binet-bridge) / Remark 2.10.5), and the odd sector is the *second* (Borel–Laplace) pass of the master
inverse $Y_o(z)=\sqrt{2/\pi}\,z^{1/2}\int_0^\infty e^{-t}(G_o^{-1})'(zt)\,dt$ with $G_o^{-1}=q\circ\mathcal G^{-1}$. One
object $q$ generates both sectors; the residual phase $\theta$ is provably zero-free ($|\theta|\le\pi/4<\pi$), so it carries
no zero-counting content (the zero phase is the Riemann–Siegel $\theta_{RS}$ alone).

**Coefficient form (the parity-split odd integral — added 2026-12-03).** Expanding the resolvent $\frac1{i\pm tz}$ in the canonical form of $Y_o$ above and matching powers of $z$ against $Y_o(z)=\frac1{\sqrt\pi}\sum_{k\ge0}C[2k+1]\Gamma(1+k)(2z)^{k+1/2}$ collapses the two half-integer-phase kernels onto a single imaginary projection:

$$\boxed{\;C[2k+1]=\frac{1}{\sqrt\pi\,2^{k+1/2}\,\Gamma(k+1)}\operatorname{Im}\!\left[e^{-i\pi/4}\,i^{k-1}\int_0^\infty\frac{t^{k-1/2}\,dt}{(e^{2\pi t}-1)\,\Gamma^*(-it)}\right],\qquad k\ge1.}$$

The two kernels $\mathcal K_\pm$ are complex conjugates pointwise ($\overline{\mathcal K_+}=\mathcal K_-$), so their half-integer phases $e^{\mp i\pi/4}$ collapse to the single $\operatorname{Im}$ with $e^{-i\pi/4}$. This is the **simplest** odd-sector form of the parity-split Bose integral ([Remark 6.11](06_Zeta_Connections.md)): the single reciprocal $1/\Gamma^*(-it)$ absorbs both the Bose amplitude $\sqrt{1-e^{-2\pi y}}$ and the phase $\theta(y)$ that appear separately in the $\sin(\cdot+\theta)$ form there. The boundary value $C[1]=\tfrac23$ is the $k=0$ constant $\tfrac23\sqrt{2z/\pi}$ of the dispersion form, outside this $k\ge1$ extraction. *Verified to $10^{-40}$ (dps 40) for $k=1,2,3,4$ ($-\tfrac2{135},\tfrac1{2835},\tfrac1{25515},-\tfrac{281}{151559100}$).*

**Numerical verification.** (i) $\log\Gamma^*(z/2\pi)=\int K e^{-zt}dt/t$ to $10^{-20}$; the Bose factor
$|\Gamma^*(it)|^2-1=1/(e^{2\pi t}-1)$ exactly. (ii) the factor bridge at $w=\pm it$ to $10^{-16}$–$10^{-22}$.
(iii) the composed Binet to $10^{-10}$–$10^{-14}$; (iv) the second-derivative form to $10^{-7}$–$10^{-14}$, and the final
canonical form of $Y_o$ against the tree definition of [Theorem 4.2](#43-integral-representations) to $10^{-11}$–$10^{-14}$.

*Source: `numerics/test_binet_to_yo.wl` (links i–ii, the composed Binet), `numerics/test_binet_to_yo_C.wl`
(the second-derivative link), `numerics/test_Yo_bose_integral.wl` (the canonical form against Theorem 4.2);
`numerics/test_binet_laplace_split.wl` (the final Laplace split, shown to be the algebraic identity
$\frac1{\sqrt{2\pi i}}=-(-1)^{3/4}\frac1{\sqrt{2\pi}}$).*

---

## 4.8 HypergeometricU Representation

**Theorem 4.13 (HypergeometricU Representation of $Y_o$).** For $z > 0$:

$$\boxed{Y_o(z) = \sqrt{\frac{1}{2\pi}}\sqrt{z} + \frac{1}{2\pi i}\int_{-\infty}^{\infty} \frac{-1}{\sqrt{2\pi z}}\left(U\!\left(1,1,\frac{x+i\pi}{z}\right) - U\!\left(1,1,\frac{x-i\pi}{z}\right)\right) \frac{W(e^{x-1})}{1+W(e^{x-1})}\, dx.}$$

*Proof.* The proof follows the resurgence approach of Nemes (2016) and proceeds in four steps.

1. **Odd Nemes coefficients.** Let $a[n]$ be the Nemes coefficients for the full function $Y(z)$ (see [Ref. 2](15_References.md#primary-references)), and set $a_o[n]=a[2n+1]$ for the odd sector. They admit the integral representation

$$a_o[n]=\frac{1}{2\pi i}\int_0^\infty e^{-2\pi t}\,t^{\,n-1/2}
\bigl(e^{-3i(2n+1)\pi/4}\,\Gamma^*(it)-e^{3i(2n+1)\pi/4}\,\Gamma^*(-it)\bigr)\,dt,$$

where $\Gamma^*(s)=\sqrt{s/2\pi}\,e^{s}\,\Gamma(s)$ is the scaled Gamma function. The function $Y_o$ has the exact series expansion

$$Y_o(z)=\frac23\sqrt{\frac{2z}{\pi}}+\sum_{n=1}^\infty a_o[n]\,z^{\,n+1/2},\qquad z>0.$$

Inserting the integral and using the reflection $\Gamma^*(it)\Gamma^*(-it)=1/(1-e^{-2\pi t})$ together with the identity $Y_e(-1/s)=\frac{\sin\pi(1-s)\sqrt{2\pi s}}{\pi}\int_{-\infty}^\infty\frac{W(e^{x-1})}{1+W(e^{x-1})}e^{-sx}dx$ (derived from [Theorem 2.11](02_Ye_Function.md#243-the-integral-formula)), the coefficients $a_o[n]$ rewrite as

$$a_o[n]=\frac{1}{2\pi i}\int_{-\infty}^\infty
\frac{i}{\sqrt{2\pi}}\Bigl(e^{-3i n\pi/2}(\pi-ix)^{-1-n}-e^{3i n\pi/2}(\pi+ix)^{-1-n}\Bigr)
\Gamma(1+n)\,\frac{W(e^{x-1})}{1+W(e^{x-1})}\,dx.$$

2. **Geometric summation.** Substitute this into the series for $Y_o$ and rearrange the $n=0$ term into the constant:

$$Y_o(z)=A\sqrt{z}+\frac{1}{2\pi i}\int_{-\infty}^\infty\frac{i}{\sqrt{2\pi}}
\sum_{n=0}^\infty\Gamma(1+n)\Bigl(
\frac{e^{-3i n\pi/2}\,z^{n+1/2}}{(\pi-ix)^{1+n}}
-\frac{e^{3i n\pi/2}\,z^{n+1/2}}{(\pi+ix)^{1+n}}\Bigr)
\frac{W(e^{x-1})}{1+W(e^{x-1})}\,dx,$$

where $A=\frac23\sqrt{2/\pi}-a_o[0]$ combines the $n=0$ adjustment. Now write $\Gamma(1+n)=\int_0^\infty e^{-t}t^n dt$ and interchange sum and integral (Borel summation — legitimate for $z>0$ because the $t$-integral converges absolutely after the swap). The geometric series

$$\sum_{n=0}^\infty\bigl(e^{\mp3i\pi/2}tz/(\pi\mp ix)\bigr)^n
=\frac{1}{1-e^{\mp3i\pi/2}tz/(\pi\mp ix)}$$

produces the resolvent kernels

$$\frac{1}{\pi-ix-itz}+\frac{1}{\pi+ix+itz}.$$

3. **$t$-integration.** The $t$-integral becomes

$$\int_0^\infty e^{-t}\Bigl(\frac{\sqrt{z}}{\pi-ix-itz}
+\frac{\sqrt{z}}{\pi+ix+itz}\Bigr)dt.$$

Using $\int_0^\infty e^{-t}/(t+w)dt = e^w\Gamma(0,w)=U(1,1,w)$ together with the partial-fraction identities

$$\frac{\sqrt{z}}{\pi-ix-itz}= -\frac{i}{\sqrt{z}}\,\frac{1}{t+(x+i\pi)/z},\qquad
\frac{\sqrt{z}}{\pi+ix+itz}= \frac{i}{\sqrt{z}}\,\frac{1}{t+(x-i\pi)/z},$$

the $t$-integral evaluates to

$$-\frac{i}{\sqrt{z}}\Bigl(U\!\bigl(1,1,\tfrac{x+i\pi}{z}\bigr)
-U\!\bigl(1,1,\tfrac{x-i\pi}{z}\bigr)\Bigr).$$

4. **Collect constants.** The prefactors $1/(2\pi i)\times i/\sqrt{2\pi}$ combine with $-i/\sqrt{z}$ to give $1/(2\pi i)\times(-1)/\sqrt{2\pi z}$, matching the stated coefficient. The constant $A$ simplifies to $\sqrt{1/(2\pi)}$ after evaluating $a_o[0]$ via the same integral machinery. The Borel--Laplace interchange is valid for $z>0$ because the poles of the integrand, $w_\pm(x)=(x\pm i\pi)/z$, stay off the positive real axis. $\square$

**Remark 4.13.3 (Numerical stability).** For complex $z$, contour deformation is needed. Even for $z>0$, direct evaluation is less stable than the Lambert-W and saddle representations above, so this formula is primarily analytic.

*Source.* G. Nemes (2016), "The resurgence properties of the incomplete gamma function", see [Ref. 2](15_References.md#primary-references).

---

## 4.8.1 Asymptotics of the zeros of $Y_o$ (added 2026-11-30)

The zeros of $Y_o$ are the zeros of the factor $\varphi(s)=2Q(1{+}s,s)-1$ in
$Y_o(1/s)=\Gamma^*(s)\,\varphi(s)$, i.e. the fixed points of the Gamma-median map $s=\lambda(s)$, one conjugate
pair $s_n=-n-\delta_n+i\,\operatorname{Im}_n$ per gap $(-n{-}1,-n)$ (`papers` `rem:yozeroasy`). The zero condition
$Q(a,a-1)=\tfrac12$ ($a=1+s$) is the erfc/Stokes balance of DLMF 8.12.8, which pins the two limits numerically:

$$\boxed{\delta_\infty=\lim_n\delta_n=\tfrac14,\qquad \delta_n=\tfrac14-\tfrac{C}{\sqrt n}+o(n^{-1/2}),\ C\approx0.0847,}$$

$$\boxed{\operatorname{Im}_n=\tfrac1{4\pi}\ln n+q+o(1),\qquad q\approx0.1004676.}$$

The logarithmic law is the anti-Stokes-ray ($\arg a=\pm\pi/2$) signature of the Stokes factor in the remainder
$R_a$; $\delta_\infty=\tfrac14$ is where the erfc transition layer re-crosses $\tfrac12$ as the imaginary part is
turned on. $C$ and $q$ stay open (no PSLQ closure). *Source: `numerics/ch_yo_zerolimit.py`.*

---

## 4.8.2 Reciprocals $1/Y_o$, $1/Y$, $1/Y_e$: two-tail decomposition and complete monotonicity (added 2026-11-30)

The reciprocals admit a genuinely new structure through the two incomplete-gamma tails. Define the
mean-tail and bounded-tail integrals

$$I(s)=\int_0^\infty(1+u)^s e^{-su}\,du\qquad(\text{upper tail, } t\ge s),\qquad
K(s)=\int_0^1(1-u)^s e^{su}\,du\qquad(\text{lower tail, } 0\le t\le s).$$

Substituting $t=s(1\pm u)$ into the master and cancelling $\Gamma(1+s)$ gives the exact **tail split**
(verified to $10^{-51}$):

$$\boxed{Y(1/s)=\sqrt{\tfrac2\pi}\,s^{1/2}I(s),\qquad
Y_e(1/s)=\tfrac{s^{1/2}}{\sqrt{2\pi}}\,[I(s)+K(s)],\qquad
Y_o(1/s)=\tfrac{s^{1/2}}{\sqrt{2\pi}}\,[I(s)-K(s)].}$$

The even part is the tail *sum* $I+K$, the odd part the tail *difference* $I-K$, so the zeros of $Y_o$ are
exactly the median balance $I(s)=K(s)$. Inverting term-by-term yields single-integral reciprocal forms
(verified to $10^{-50}$; exact for integer $s$, where $I(2)=\tfrac54$, $I(4)=\tfrac{103}{128}$ are rational):

$$\boxed{\frac1{Y(1/s)}=\frac{\sqrt{\pi/2}}{s^{1/2}I(s)},\qquad
\frac1{Y_o(1/s)}=\frac{\sqrt{2\pi}}{s^{1/2}(I-K)},\qquad
\frac1{Y_e(1/s)}=\frac{\sqrt{2\pi}}{s^{1/2}(I+K)}.}$$

**Bose duality (real $s$).** The reflection $\Gamma^*(s)\Gamma^*(-s)=1/(1-e^{-2\pi i s})$ (verified $10^{-51}$
for all real $s$) gives $1/Y_e(1/s)=\Gamma^*(-s)(1-e^{-2\pi i s})$ and, dividing by the tail factor,
$1/Y(1/s)=\Gamma^*(-s)(1-e^{-2\pi i s})/(2Q(1{+}s,s))$ and $1/Y_o(1/s)=\Gamma^*(-s)(1-e^{-2\pi i s})/(2Q(1{+}s,s)-1)$.
At integers this is a removable $0\cdot\infty$ (accessible as $\lim_{\varepsilon\to0}$); off the real axis the naive
principal branch of $\Gamma^*(-s)$ breaks (branch cut), so the duality is a real-line statement.

**Complete monotonicity.** Both $1/Y_o(z)$ and $1/Y(z)$ are completely monotone on $z>0$
($(-1)^n f^{(n)}\ge0$ checked to $n=6$), hence by Bernstein

$$\frac1{Y_o(z)}=\int_0^\infty e^{-zt}\,d\mu_o(t),\qquad\frac1{Y(z)}=\int_0^\infty e^{-zt}\,d\mu(t)$$

for positive measures $\mu_o,\mu$ (no atom at $0$; density $\mu_o'(t)\sim\sqrt{2/t}$ near $t=0$). The
reciprocals are thus themselves Bernstein functions, not merely gamma-type. Their pole/residue structure
(poles at the median fixed points $s_n$, $\operatorname{Res}=1/(\Gamma^*(s_n)\varphi'(s_n))$) and the two-sided
$z^{1/2}$ asymptotics — $Y_o(z)\sim\tfrac4{3\sqrt{2\pi}}z^{1/2}$ ($z\to0$) versus
$Y_o(z)\sim\tfrac1{\sqrt{2\pi}}z^{1/2}$ ($z\to\infty$) — are in the companion note.
*Source: `numerics/ch_reciprocal_Yo_Y_2026-11-30.py`.*

**Saddle ↔ reciprocal unification.** The two-tail *difference* is twice the Laplace transform of the saddle
kernel of [Theorem 4.4a](#45-saddle-parametrization-and-g_o-1) ($\mathcal G(p)=p\coth p-1+\log\frac{\sinh p}{p}$,
$q(p)=p\coth p-1$), and the even tail closes exactly:

$$\boxed{I(s)-K(s)=2\int_0^\infty e^{-s\mathcal G(p)}\,q'(p)\,dp,\qquad
I(s)+K(s)=\Gamma(1+s)\,e^s\,s^{-(s+1)}}$$

(verified $10^{-46}$ and $0.0$ respectively). The substitution $u=q(p)$ is Corollary 4.6c itself, so the
reciprocal of $Y_o$ is a constant over the *same* $G_o$-Laplace integral that defines $Y_o$:

$$\boxed{\frac1{Y_o(z)}=\frac{\sqrt{\pi z/2}}{\displaystyle\int_0^\infty e^{-G_o(u)/z}du},\qquad
G_o(z)=z+\log\frac{\sinh(q^{-1}(z))}{q^{-1}(z)},\ p=q^{-1}(z):\ p\coth p-1=z.}$$

The closed form of $G_o$ (its $\mathcal G$ composed with $q^{-1}$, "$z$ plus a log-sinh correction") is the
genuine answer to "the saddle in the $Y_o$ integral": $G_o$ is $\mathcal G\circ q^{-1}$, and $1/Y_o$ reads it
off directly. At infinity $Y_o\sim Y_e\sim z^{1/2}/\sqrt{2\pi}$ (even and odd are asymptotically equal;
$Y_e-Y_o\sim\sqrt{2/\pi}\,z^{-1/2}$), with reciprocal corrections carrying a $(\log z)/z$ term of slope
$-\sqrt{2\pi}$: $1/Y_o=\sqrt{2\pi}z^{-1/2}\big[1+(1+\gamma-\log z)/z+O(\log^2 z/z^2)\big]$ and
$1/Y_e=\sqrt{2\pi}z^{-1/2}\big[1+(\gamma-1-\log z)/z+O(\log^2 z/z^2)\big]$.

**Single-prefactor factorization, the signed integral, and the Kummer split (added 2026-11-30).**
The whole family is one tetrahedron over a single incomplete-gamma datum. With
$C_0(s)=\frac{e^s}{\sqrt{2\pi}s^{s+1/2}}$ (so $\Gamma^*(s)=C_0\,\Gamma(1{+}s)$) and the regularized
incomplete gammas $Q=\Gamma(1{+}s,s)/\Gamma(1{+}s)$, $P=1-Q$:

$$Y_e=C_0\,\Gamma,\qquad Y=C_0\cdot 2\Gamma(1{+}s,s),\qquad Y_o=C_0\big(\Gamma(1{+}s,s)-\gamma(1{+}s,s)\big),\qquad Y_e-Y_o=C_0\cdot 2\gamma(1{+}s,s),$$

so **every** reciprocal factors as $\frac1{f}=\frac1{\Gamma^*}\times f(Q)$ with $f\in\{1,\tfrac1{2Q},\tfrac1{2Q-1},\tfrac1{2P}\}$: the clean object
is $1/Y_e=1/\Gamma^*$, and the $Y_o$-obstruction is only the vanishing factor $1/(2Q{-}1)$. Equivalently the odd sector is a
**signed** gamma integral

$$\boxed{Y_o(1/s)=\frac{e^s}{\sqrt{2\pi}s^{s+1/2}}\int_0^\infty t^se^{-t}\operatorname{sgn}(t-s)\,dt},$$

and the *sum/difference* $Y_e\pm Y_o$ have **single**-incomplete-gamma denominators (the "twin reciprocals"):

$$Y_e-Y_o=2\Gamma^*P,\qquad \frac1{Y_e\pm Y_o}=\frac{\sqrt{2\pi}s^{s+1/2}e^{-s}}{2\,(\text{lower/upper incomplete gamma})}.$$

For a **constant** $a$ the shift $a+Y_o$ is *not* in the family (the inserted term $a/C_0$ is a fresh elementary
function, not expressible through $Q/P$) — the correct "shift" is the even function $a=\pm Y_e$ above. Finally the two
Kummer solutions at $(1,2{+}s,s)$ split the parity sectors: with $U=U(1,2{+}s,s)=\Gamma(1{+}s,s)e^ss^{-(1+s)}$ and
$M={}_1F_1(1;2{+}s;s)$,

$$\Gamma^*=\sqrt{\tfrac s{2\pi}}\big(U+\tfrac{M}{1+s}\big),\qquad Y_o=\sqrt{\tfrac s{2\pi}}\big(U-\tfrac{M}{1+s}\big),\qquad
\frac1{Y_o}=\frac{\sqrt{2\pi/s}}{U-M/(1+s)},$$

so the reciprocals close in Kummer functions alone (integer $s=n$: $U$ is the truncated exponential
$e_n(n)=\sum_{k=0}^n n^k/k!$). *Source: `numerics/ch_yo_shift_reciprocal.py`.*

**Integer product = Poisson median (proved, classically identified).**
For **positive integers** $n=1,2,\ldots$, Poisson--gamma duality gives
$Q(1{+}n,n)=e^{-n}e_n(n)=\Pr(\operatorname{Pois}(n)\le n)$, hence the product identity above becomes
$$\boxed{\;Y_e(-1/n)\,Y_o(1/n)=2\Pr(\operatorname{Pois}(n)\le n)-1,\qquad n\ge1.\;}$$
The Poisson median is therefore the classical content already packaged by the incomplete-gamma ratio, not a
competing definition of the median; its real-parameter continuous analogue is the Choi--Adell--Jodra median
$\lambda(s)$ discussed in [Part II, §1](Parts/Part2_Probabilistic_Bridge.md).
*Sources: Choi (1994), Adell--Jodra (2008); numerical consistency check in `numerics/ch_YeYo_product_identity.py`.*

---

## 4.8.3 Pole residues of $Y_o(1/s)$ at the Gamma poles (added 2026-11-30)

$Y_o(1/s)=\Gamma^*(s)\varphi(s)$ with $\Gamma^*$ carrying simple poles at $s=-1,-2,\dots$ (from $\Gamma(1{+}s)$) and
$\varphi=2Q{-}1$ analytic there (its only branch point is $s=0$), so the residue factorizes. The one-line lemma is
$\varphi(-n)=-1$ (since $Q(1{-}n,-n)=0$: $\Gamma(a,z)=\Gamma(a)-\gamma(a,z)$ has residue $0$ at $a=-m$ because
$\gamma(a,z)$ and $\Gamma(a)$ carry the same residue $(-1)^m/m!$). Hence, with the tree coefficient
$a_n=\frac{n^{n-1}e^{-n}}{n!}$ (so $1/\Gamma^*(n)=\sqrt{2\pi}\,n^{3/2}a_n$):

$$\boxed{\operatorname{Res}_{s=-n}Y_o(1/s)=-\frac{i}{2\pi\,\Gamma^*(n)}\ \longrightarrow\ -\frac{i}{2\pi}\quad(n\to\infty),}$$

quoted on the principal/UHP sheet (the poles sit on the cut $(-\infty,0]$; the reflected sheet flips the sign).
All residues are purely imaginary (negative), monotone toward $-i/(2\pi)=-0.15915\ldots$ from below. Verified to
$1.96\times10^{-41}$ for $n=1..12$. Together with §4.8.1 this closes $Y_o(1/s)$ fully: a logarithmic branch point at
$s=0$, one conjugate pair of zeros per gap, and simple poles at the negative integers with the above residues — and
nothing else. *Source: `numerics/ch_yo_residues_2026-11-30.py`.*

**Remark 4.8.4 (The Binet-bridge border route; the Stirling-deficit constant $C_1=-\sqrt{2\pi}/3$).**
The identity
$$Y_e(s)-Y_o(s)=2\Gamma^*(1/s)\,P(1{+}1/s,1/s)$$
is independently confirmed by the Binet-bridge border integral of §4.7.1 (the imaginary-axis injection of $\Gamma^*$ through
$\mathcal J_\pm$). Individually the border integrals $B_\pm(s)$ diverge as $t^{-1/2}$, and the naive $Y_o$-combination does
**not** cancel the divergence. The raw Hadamard finite part carries an explicit defect:
$$\operatorname{FP}_{\mathrm H}\mathcal B_{\rm Yo}^{(1)}(s)
=\frac12\bigl(Y_o-Y_e\bigr)-\frac13\sqrt{\frac{2s}{\pi}}.$$
Only the canonical unsplit integration-by-parts regularization is defect-free. It closes onto the lower-incomplete-gamma twin
$$\mathcal L^{\rm IBP}_{\rm Yo}(s)=\frac12(Y_o-Y_e)
=-\Gamma^*(1/s)\,P(1{+}1/s,1/s),$$
so $Y_o=Y_e+2\mathcal L^{\rm IBP}_{\rm Yo}$ is an exact convergent split-free integral for $Y_o-Y_e$. Along the way, the keyhole
Stieltjes identity
$$\int_0^\infty\frac{dv}{(v+z)\Gamma^*(v)\sqrt{2\pi v}}=\sqrt{\frac{\pi}{2z}}\,Y(1/z)-\frac1z$$
fixes the Stirling-deficit constant
$$\boxed{C_1:=\int_0^\infty v^{-1/2}\left(\frac1{\Gamma^*(v)}-1\right)dv=-\frac{\sqrt{2\pi}}3.}$$
The border term injects $-\tfrac12Y(s)$, not $+\tfrac23\sqrt{2s/\pi}$. The value at $s=1$ is the one-point coincidence
$-\tfrac23\sqrt{2/\pi}$ because $Y(1)=2\sqrt{2/\pi}$. *Verified to $1.4\times10^{-39}$; canonical TeX source:
`papers/monograph/frag/p1_gamma_intro.tex`, Remark `rem:bordern`.*

---

## 4.9 The Product $P(z)=Y_o(z)\cdot Y_o(-z)$

**Definition 4.9.1 (Product on the main branch).** For $\operatorname{Re}z>0$, with the principal branch of $Y_o$,
define

$$\boxed{P(z):=Y_o(z)\cdot Y_o(-z),}\qquad Y_o(-z)=i\,B(z),\quad
B(z):=\sum_{k\ge0}(-1)^k a_k\,z^{k+1/2},$$

where $a_k=C[2k+1]\,\Gamma(1+k)\,2^{k+1/2}/\sqrt\pi$ (Def 4.1). The value $Y_o(-z)$ is taken on the
reflection branch [Prop 4.1b](04_Yo_Function.md#42-argument-reflection-and-gammastar-decomposition).

**Theorem 4.9.2 (Formal product / parity).** The series product satisfies

$$P(z)=i\,\sum_{m\ge0} s_m\,z^{m+1},\qquad
s_m=\sum_{k=0}^{m}(-1)^{m-k}a_k a_{m-k}
=\sum_{k=0}^{m}(-1)^{k}a_k a_{m-k},$$

with $s_m=0$ for every **odd** $m$ (identically, by parity of the convolution), and

$$s_0=a_0^2=\frac{8}{9\pi},\qquad s_2=2a_0a_2-a_1^2,
\quad s_4=2a_0a_4-2a_1a_3+a_2^2\dots$$

Hence $P$ has **only odd integer powers** $z^1,z^3,z^5,\dots$ in its small-$z$ expansion, and is
purely imaginary to leading order, $P(z)=i\,\frac{8}{9\pi}\,z+O(z^5)$.

*Proof.* Multiply the two series $Y_o(z)=\sum a_k z^{k+1/2}$ and $Y_o(-z)=i\sum(-1)^k a_k z^{k+1/2}$;
collect $z^{m+1}$ with $m=j+k$. Under $m\to m$ even/odd the sign $(-1)^{m-k}=(-1)^k$ makes every odd-$m$
coefficient identically zero. $s_0=a_0 a_0=(C[1])^2 2/\pi=(4/9)(2/\pi)=8/9\pi$. $\square$

**Remark 4.9.3 (Leading-law and pure-imaginary structure).** Numerically (dps 100–140),
$P(z)/(i z)\to 8/9\pi$ and $\operatorname{Re}P(z)\sim 10^{-73}$ (roundoff), i.e. $P$ is pure imaginary on
$\mathbb R^+$. *Source: numerics/m27_q1_final4.py.*

**Theorem 4.9.4 (Convergent factored integral form).** For $\operatorname{Re}z>0$,

$$P(z)=\Bigl[\sqrt{\tfrac{2}{\pi z}}\int_1^\infty e^{(1-t+\log t)/z}dt-\sqrt{\tfrac{1}{2\pi z}}\int_0^\infty e^{(1-t+\log t)/z}dt\Bigr]
\cdot\Bigl[\;\tfrac{4i}{3}\sqrt{\tfrac{2z}{\pi}}
+\tfrac{2i}{\sqrt\pi}\int_0^\infty \tfrac{e^{-2\pi u}u^{3/2}z^{5/2}}{2\sqrt\pi(1+u^2z^2)}
\bigl(e^{i\pi/4}\Gamma^*(-iu)-e^{3i\pi/4}\Gamma^*(iu)\bigr)du-i\,Y_o(z)\Bigr].$$

Both factors are absolutely convergent for $\operatorname{Re}z>0$ (the second by [Cor 4.1c](04_Yo_Function.md#42-argument-reflection-and-gammastar-decomposition), the first by Thm 4.2);
their product is the exact value of $P$. The naive double Laplace with both variables on the positive ray
**diverges** ($u\to\infty$ gives $e^{+u/z}$) — this is the Borel/lateral divergence discussed in M26; the
convergent form above uses the two *convergent* factors instead. *Source: numerics/m27_q3.py.*

**Corollary 4.9.5 (Sparsity of the TestM product).** Replacing $C[n]$ by $\operatorname{TestM}[n]=C[n]$ for
$n\equiv1\ (\mathrm{mod}\,8)$ and $0$ otherwise (an $8$-periodic test matrix that keeps exactly the
$C[8j+1]$ subsector) makes $a_k\ne0$ only for $k\equiv0\ (\mathrm{mod}\,4)$ and forces $s_m=0$ unless
$m\equiv0\ (\mathrm{mod}\,4)$; hence the product has powers $z^1,z^5,z^9, z^{13},\dots$ (every fourth
odd power). *Source: numerics/m27_q2.py, m27_q2b.py.* The dual residue $n\equiv5\ (\mathrm{mod}\,8)$
gives $z^5,z^9,\dots$ (no $z^1$) — which would contradict $s_0=8/9\pi$, so the user's Out[170] pins
$n\equiv1\ (\mathrm{mod}\,8)$.

---

## 4.10 Generating, Borel, Residue, and Combinatorial Representations of $Y_o$

The representations above (§4.2–§4.9: Lambert-$W$, saddle/Laplace, logarithmic lift, $\Gamma$, hypergeometric $U$, product) are complemented by ten further representations that come out of the Ramanujan/Entry-48 structure (Remark 4.4e). All are exact; none is a new transcendental constant — the content is relational. Remarks 4.10a–d record the generating, residue, combinatorial, and spectral forms; Remarks 4.10e–j add the convergent Borel–Laplace summation, the convergent $\rho_{\rm odd}$ series, the residue-free combinatorial rationality proof, the explicit Hadamard product, the domain RMT/Carlson canonicality, and the Poisson/Bernstein measure.

**Remark 4.10a (The EGF of $E(m)$ is closed in terms of $G_o^{-1}$; the odd sector is Borel-summable with $\sigma=2\pi$).** The exponential generating function of the tree moments $E(m)$ is exactly the derivative of $G_o^{-1}$:

$$B(w):=\sum_{m\ge1}E(m)\frac{w^{m-1}}{(m-1)!}=1-2\,(G_o^{-1})'(-w),\qquad
\widehat B(t):=\sum_{m\ge1}E(m)\frac{t^{m}}{m!}=t+2\,G_o^{-1}(-t).$$

*Proof.* Since $(G_o^{-1})'(z)=\sum_{k\ge0}C[2k+1]\,2^k z^k$ and
$E(k+1)=(-1)^{k+1}\,k!\,2^{k+1}C[2k+1]$ ($k\ge1$), the coefficient of $(-w)^k$ in $1-2(G_o^{-1})'(-w)$ is
$(-1)^{k+1}2^{k+1}C[2k+1]=\tfrac{E(k+1)}{k!}$, and the $k=0$ term $1-2C[1]=1-\tfrac43=-\tfrac13=E(1)$ gives the
$m=1$ arc; the $\widehat B$ form is the identical computation with $t$ in place of $w$. $\square$ Consequently the odd
kernel is $G_o^{-1}$ itself, and $\hat Y_o$ is a factorial-rescaled Borel-type series
$$\hat Y_o(z)=1+\tfrac34\sum_{m\ge2}(-1)^m E(m)\,z^{m-1},$$
of Gevrey-$1$ type with Borel radius $\sigma=2\pi$ and square-root branch singularities at **every point of the
lattice $2\pi i\,\mathbb Z$** (the nearest members $\pm2\pi i$ fix the radius).
Because these lie **on the imaginary axis**, the Borel–Laplace integral converges with no Stokes obstruction,
so the odd sector is a *genuinely summable* (not merely asymptotic) object once written through $B(w)$; the closed
convergent form is developed in the program as P10. *Source: `numerics/ch_ramanujan_P6.py`.*

**Remark 4.10b (Residue representation — the triple unification read on $Y_o$).** Each tree moment, hence each odd
Nemes coefficient through $C[2m-1]=\tfrac{(-1)^m}{2^m(m-1)!}E(m)$, is a residue of the master action:

$$\boxed{E(m)=-\Gamma(m)\operatorname*{Res}_{u=0}\bigl(u+\log(1-u)\bigr)^{-m}\qquad(m\ge2),\qquad
E(1)=-\tfrac13=1-2C[1].}$$

Thus all of $\hat Y_o$ (and $Y_o=\tfrac23\sqrt{2/\pi}\,z^{1/2}\hat Y_o$) is generated by the single function
$u+\log(1-u)$ and its negative powers; the lone exception $m=1$ closes the arc at the branch point $u=0$. This is the
shortest closed form for the full coefficient ladder. *Source:* [Remark 11.4.1](11_Ye_Injection_AbelPlana.md),
`numerics/ch_ramanujan_P1_2026-11-25.py`.

**Remark 4.10c (Combinatorial CYC/SEQ representation via Knuth's $Q(n)$).** The odd sector has a species
(combinatorial) reading parallel to that of the tree: with $Q(n)=\sum_{k=0}^{n-1}\tfrac{(n-1)!}{n^k(n-1-k)!}$,
$$\sum_{n\ge1}Q(n)\,n^{n-1}\tfrac{z^n}{n!}=\ln\tfrac1{1-T(z)},\qquad T=ze^{T}=-W(-z),$$
i.e. $\{n^{n-1}Q(n)\}$ is the CYC (unicyclic, weight $1/\mathrm{length}$) layer of the tree and
$\{n^n\}$ (Hansen $T/(1-T)=\sum_n n^n z^n/n!$) the SEQ/pointing layer, while the Bernstein atom is the Poisson
self-probability $n\,a_n=n^{n-1}e^{-n}/n!=\Pr(\mathrm{Pois}(n){=}n)$. Since $G_o^{-1}$ (hence $Y_o$ by
[Remark 4.10a](#410-generating-borel-residue-and-combinatorial-representations-of-yo)) is built from the same tree
coefficients, the whole odd sector is a cycle-structure generating function. *Source: `numerics/ch_ramanujan_P4_2026-11-25.py`.*

**Remark 4.10d (Spectral representation: the zeros of $\zeta_*$ encode the signs of $C[2m-1]$).** By the triple
unification $E(m)=\tfrac{2}{\sqrt{2\pi}}\zeta_*(\tfrac32-m)$ and the Hadamard form
$\zeta_*(s)=-\tfrac1{12}e^{Bs}\Gamma(s)(1-s)^{-1}\prod_n(1-s/z_n)e^{s/z_n}$ ($B=-12c_0-1+\gamma$), the *sign* of
each coefficient is fixed rigidly by the location of the zeros of $\zeta_*$ relative to the gap midpoints:
$$\operatorname{sgn}E(m)=(-1)^m\operatorname{sgn}d_{m-1}\iff\operatorname{sgn}C[2m-1]=\operatorname{sgn}d_{m-1}\qquad(m\ge2),$$
with $d_j$ the inverse-Stirling coefficients $(+,-,+,+,-,-,\dots)$. Equivalently $|C[2m-1]|$ (hence each $Y_o$
coefficient) is a Hadamard product over the zeros $\{z_n\}$ evaluated at $s=\tfrac32-m$. This is the "spectral"
counterpart of the closed forms above. *Source: `numerics/ch_ramanujan_P8_2026-11-25.py`, `numerics/ch11_zetastar_structure.py`.*

**Remark 4.10e (Convergent Borel–Laplace form of $Y_o$ — the series is Gevrey-$1$ with radius $0$, the integral is Stokes-free).** The factorial-rescaled series of [Remark 4.10a](#410-generating-borel-residue-and-combinatorial-representations-of-yo) has *radius of convergence $0$*: with
$a_k=[z^k]\hat Y_o=\tfrac32 C[2k+1]\,k!\,2^k$ one has the Gevrey-$1$ growth $a_k\sim\tfrac32(2\pi)^{-k}k!\,k^{-1/2}$, i.e. the
coefficient ratio tends to $\tfrac1{2\pi}$. Removing the $k!$ in the Borel variable closes $\hat\phi$ *exactly*,
$$\hat\phi(t):=\sum_{k\ge0}\frac{a_k}{k!}t^k=\tfrac32\sum_{k\ge0}C[2k+1]\,2^k t^k=\tfrac32\,(G_o^{-1})'(t)=\tfrac34\bigl(1-B(-t)\bigr),$$
with radius $2\pi$ and, as its singularities, the **full lattice** of square-root branch points at
$t=2\pi i\,k$ ($k\in\mathbb Z\setminus\{0\}$), the images of the critical points
$f_*^{(k)}=-\tfrac12\bigl(1+W_k(-\tfrac1e)\bigr)$ of the master action — $\mathcal G(f_*^{(k)})=2\pi i\,k$,
$\mathcal G''(f_*^{(k)})=4$, $q'(f_*^{(k)})=-1$; the nearest members $t=\pm2\pi i$ fix the radius. Since $\hat\phi$ is smooth and bounded on $\mathbb R_+$ ($\hat\phi\to\tfrac34$ as $t\to\infty$), the
Borel–Laplace integral is **absolutely convergent with no Stokes obstruction**:
$$\boxed{\;\hat Y_o(z)=\int_0^{\infty}e^{-t}\hat\phi(zt)\,dt=\tfrac32\int_0^{\infty}e^{-t}(G_o^{-1})'(zt)\,dt=\tfrac34\int_0^{\infty}e^{-t}\bigl(1-B(-zt)\bigr)\,dt,\qquad
Y_o(z)=\tfrac23\sqrt{\tfrac2\pi}\,z^{1/2}\hat Y_o(z).\;}$$
Substituting $zt=\mathcal G(f)$ one recovers identically the Laplace form of [Thm 4.6a](#45-saddle-parametrization-and-g_o-1)
($\hat Y_o=\tfrac{3}{2z}\int_0^\infty e^{-\mathcal G(f)/z}q'(f)df$): Borel summation and the saddle are the same integral in
two variables. Verified to $\sim10^{-35}$ ($z=0.3\dots1$), $10^{-25}$ ($z=2$). The pointwise hypothesis
$\hat Y_o\stackrel{?}{=}1-\tfrac12 zB(-z)$ is **false** (missing the $1/(m-1)!$: the correct form is integral, not pointwise).
*Source: `numerics/ch_yo_P10_2026-11-25.py`.*

**Remark 4.10f (Convergent series for the odd Lambert density $\rho_{\rm odd}$ — a defect-median reading).** The odd density
$\rho_{\rm odd}(x)=2\,(G_o^{-1})'(x)$ (Def 4.3, Cor 4.7c) admits the *convergent* (radius $2\pi$, **not** divergent like the median
asymptotics) closed series — the non-saddle, Riccati-free proof goes through the inverse function $G_o^{-1}$:
$$\rho_{\rm odd}(x)=1-B(-x)=1-\sum_{m\ge1}E(m)\frac{(-x)^{m-1}}{(m-1)!},\qquad |x|<2\pi,$$
with $B$ the EGF of [Remark 4.10a](#410-generating-borel-residue-and-combinatorial-representations-of-yo). Reading from
$G_o^{-1}$ (whose coefficients are the odd Nemes $C[2k+1]$) one gets the clean derivative ladder, valid for every $j\ge1$:
$$(-1)^j\,\rho_{\rm odd}^{(j)}(0)=-E(j+1),\qquad \rho_{\rm odd}(0)=\tfrac43=1-E(1)\ \ (\text{the lone }m=1\text{ arc}),$$
verifying $\rho_{\rm odd}'''(0)=E(4)=32/8505$ directly (the same constant that breaks complete monotonicity, §4). This is a *recombination*
of the inverse-function identity (Def 4.3 + Cor 4.7c + Remark 4.4e), not a new mechanism: the median-to-measure transfer acts only at the level
of the shared EGF/sequence $E(m)$, and there is no literal "tree−Binet difference" for $\rho_{\rm odd}$ (that two-phase split exists only at the
level of $Y_o$, Thm 4.11). *Source: `numerics/ch_yo_P11_2026-11-25.py`.*

**Remark 4.10g (Residue-free combinatorial proof of $E(m)\in\mathbb Q$: the residual object *is* $\mathrm{CYC}_{\ge2}$).** The residue of [Remark 4.10b](#410-generating-borel-residue-and-combinatorial-representations-of-yo) looks analytic only because $u+\log(1-u)$ has a *zero* (not a nonzero value) at $u=0$. That zero is a double zero, and it is precisely the rejection of the trivial $1$-cycle: with $h(u):=-u-\log(1-u)=\sum_{n\ge2}\tfrac{u^n}{n}=\mathrm{CYC}_{\ge2}(u)$ the residual object of the triple unification is, up to sign, the unicyclic species *with no cycle of length $1$*. Writing $u+\log(1-u)=-u^2\Phi(u)$ with the unit series $\Phi(u)=\sum_{n\ge0}\tfrac{u^n}{n+2}$, the "residue" $[u^{-1}]$ collapses to plain coefficient extraction of a *rational* series:
$$\boxed{\;E(m)=(-1)^{m+1}(m-1)!\,[u^{2m-1}]\Phi(u)^{-m}=\sum_{n\ge0}\tfrac{1}{n+2}u^n,\qquad(m\ge2),\qquad E(1)=-\tfrac13\;}$$
and since $\Phi(0)=\tfrac12\neq0$ and its coefficients $\tfrac1{n+2}\in\mathbb Q$ are rational, $\Phi^{-m}$ has rational coefficients (finite convolution/Newton), so $E(m)\in\mathbb Q$ and $C[2m-1]=\tfrac{(-1)^m}{2^m(m-1)!}E(m)\in\mathbb Q$ **without any residue or integral**. The master action is the same layer read in the Bernoulli substitution, $\mathcal G(p)=h\bigl(1-\tfrac{2p}{e^{2p}-1}\bigr)$ ($u=1-2p/(e^{2p}-1)$), which is *why* the $\mathcal G$-coefficients are rational (Bernoulli) with no $\pi$/$\zeta$. This proof is equivalent to (not independent of) the Lagrange–Bürmann argument of Remark 4.4c/4.5a; the contribution here is the CYC identification that turns the residue into literal combinatorial coefficient extraction. *Source: `numerics/ch_yo_P12_2026-11-25.py`; Sedgewick–Flajolet eq. (4.8)/(4.9), Knuth MathWorld eq. (15), Hansen identity.*

**Remark 4.10h (Explicit Hadamard-product form of $C[2m-1]$; the sign law as a zero count).** Substituting $s=\tfrac32-m$
into the genus-$1$ Hadamard factorisation of $\zeta_*$ and dividing through the triple unification
[C[2m-1]=\tfrac{(-1)^m}{2^m(m-1)!}E(m)=\tfrac{1}{\sqrt{2\pi}(-1)^m(m-1)!2^{m-1}}\zeta_*(\tfrac32-m)] gives the explicit product, with
the $\Gamma$-reflection $\Gamma(\tfrac32-m)=(-1)^{m-1}2^{m-1}\sqrt\pi/(2m-3)!!$ cancelling the $2^{m-1}$ and the $\sqrt\pi$:
$$\boxed{\;C[2m-1]=\frac{e^{B(\tfrac32-m)}}{12\sqrt2\,\bigl(m-\tfrac12\bigr)(2m-3)!!\,(m-1)!}
\prod_{n\ge1}\Bigl(1-\frac{\tfrac32-m}{z_n}\Bigr)e^{(\tfrac32-m)/z_n}\qquad(m\ge2),\;}$$
with $\zeta_*(s)=-\tfrac1{12}e^{Bs}\tfrac{\Gamma(s)}{1-s}\prod_n(1-s/z_n)e^{s/z_n}$, $B=-12c_0-1+\gamma$. The prefactor is *manifestly
positive*, so the sign of $C[2m-1]$ rests entirely on the product, and since $e^{(\cdot)/z_n}>0$ while $(1-\tfrac{m-3/2}{\eta_n})$
changes sign exactly for $\eta_n<m-\tfrac32$ (zeros written $z_n=-\eta_n$, $\eta_n>0$), the sign is a **finite, exact** zero count:
$$\operatorname{sgn}C[2m-1]=(-1)^{N_-(m)},\qquad N_-(m):=\#\{n:\eta_n<m-\tfrac32\}.$$
This is the *same* law as [Remark 4.10d](#410-generating-borel-residue-and-combinatorial-representations-of-yo) ($\operatorname{sgn}C[2m-1]=\operatorname{sgn}d_{m-1}$, the facts (A)/(B) of P8) read combinatorially: $N_-(m)$ counts the zeros of $\zeta_*$
below the sample point, and its parity reduces to the gap-zero counts ($2$ per odd gap, $1$ per even) plus the location of the
gap-$m-1$ zeros relative to the midpoint — it does **not** bypass the need to know zero positions, so it is a *re-derivation*, not a
shorter proof. Correspondingly $\hat Y_o=1+\tfrac{3}{2\sqrt{2\pi}}\sum_{k\ge1}(-1)^{k+1}\zeta_*(\tfrac12-k)z^k$ is the "spectral" series for $Y_o$,
each coefficient a Hadamard product over the zeros on the lower half-integer lattice. *Source: `numerics/ch_yo_P14_2026-11-25.py`.*

**Remark 4.10i (RMT in the domain: the tree master function $F$ as the common seed; Carlson-canonical odd sector).** The two faces of
$Y_o\leftrightarrow\zeta_*$ are closed in the domain by the Mellin transform of the *tree master function* $F(x)=-W_0(-e^{-1-x})=\sum_k
a_k e^{-kx}$ ($a_k=k^{k-1}e^{-k}/k!$):
$$\int_0^\infty x^{s-1}\bigl[-W_0(-e^{-1-x})\bigr]dx=\Gamma(s)\,S(s)=\frac{\Gamma(s)}{\sqrt{2\pi}}\zeta_*\!\bigl(\tfrac32+s\bigr)
\qquad(\operatorname{Re}s>0),\qquad
\zeta_*\!\bigl(\tfrac32-s\bigr)=\sqrt{2\pi}\,S(-s)=\sqrt{2\pi}\sum_{n\ge1}a_n n^{s}\qquad(\operatorname{Re}s<\tfrac12),$$
so the tree code $\{a_n\}$ is the common seed of the two half-lattices: the upper branch reads convergent moments $S(m)=M_m\in\mathbb Q$,
the lower branch reads the *regularised* moments $E(m)=2S(-m)|_{\rm reg}=\tfrac{\sqrt{2\pi}}2\zeta_*(\tfrac32-m)$ ($m\ge2$), hence $C[2m-1]$
and $\hat Y_o$. The closure of the second leg is **coefficient-level (RMT), not pointwise**: $F$ has a $\sqrt x$ branch at $x=0$ (tree
branch point $u=1/e$), so $G_o^{-1}$ (analytic EGF of the regularised moments) is *not* $F$. Finally, $E(s)=\Gamma(s)\Phi(s)/(2\pi i)$ has
**type $0$** (the weight $\Phi(s)\sim e^{-s\ln s}$ cancels the $\Gamma$ growth, $|E(x)|\sim e^{-x}$ on $\mathbb R_+$): by Carlson, $E$ (hence
$C_{\rm odd}$) is the *unique* continuation of $\{E(m)\}/\{{C[2m-1]}\}$ of exponential type $<\pi$ — strictly sharper than the even sector
(type exactly $\pi$, which *fails* Carlson). The candidate global identity $\zeta_*(s)\equiv\tfrac{\sqrt{2\pi}}2E(\tfrac32-s)$ holds **only**
on the lattice $\{s=\tfrac32-m\}$, since the pole sets are disjoint ($\zeta_*$ in $\{1,0,-1,\dots\}$ vs $E$ in $\{\tfrac32,\tfrac52,\dots\}$).
*Source: `numerics/ch_yo_P15_2026-11-25.py`.*

**Remark 4.10i′ (P9 — lattice Ramanujan theorem; intra-branch only).** Sekwencja Entry-48 $E(m)$ jest *zupełnym kodem*
$\zeta_*$ na ujemnej półcałkowitej kracie: dla każdego $m\ge2$,
$$\zeta_*\bigl(\tfrac32-m\bigr)=\tfrac{\sqrt{2\pi}}{2}E(m),\qquad E(m)=-\Gamma(m)\operatorname*{Res}_{u=0}\bigl(u+\log(1-u)\bigr)^{-m}.$$
Brak globalnego przedłużenia ze względu na DWIE niezależne blokady: (a) **mismatch biegunów** — $\zeta_*$ ma bieguny $s=1-j$
($j\ge1$), $E(\tfrac32-s)$ ma bieguny $s=\tfrac32,\tfrac52,\dots$; zbiory się nie pokrywają, więc tożsamość
$\zeta_*(s)\equiv\tfrac{\sqrt{2\pi}}2E(\tfrac32-s)$ NIE zachodzi globalnie, tylko na kracie (duality kraty, nie równanie
funkcyjne); (b) **brak mostu parzystego** — FE jest inwolucją $\bmod\tfrac12$, $E(m)$ żyje wyłącznie wewnątrz gałęzi
nieparzystej i nie sięga $\zeta(2n)$/Bernoulliego. Twierdzenie jest *wewnątrz-gałęziowe* i nie dostarcza żadnej wartości
$\zeta$ na prostej krytycznej. Rozłączność zbiorów biegunów (stwierdzenie „holds only on the lattice") to dokładnie podany
już w [Remark 4.10i](#410-generating-borel-residue-and-combinatorial-representations-of-yo) fakt; tutaj dochodzi jawne
sformułowanie P9 oraz druga blokada (brak mostu parzystego).


**Remark 4.10j (Full Poisson/Bernstein measure of $\rho_{\rm even}$; $\rho_{\rm odd}$ as a difference of two CM functions).** The entire piecewise measure sits in Poisson self-probabilities: the atoms are $n a_n=n^n e^{-n}/n!=\Pr(\mathrm{Pois}(n){=}n)$ (diff $=0$), and, in terms of the branch $t_2(x)>1$ solving $t_2-1-\log t_2=x$,
$$\rho_{\rm even}(x)=1+\sum_{n\ge1}\Pr(\mathrm{Pois}(n){=}n)e^{-nx}+\frac{1}{t_2(x)-1},\qquad
\rho_{\rm odd}(x)=\Bigl(1+\tfrac1{t_2-1}\Bigr)-\sum_{n\ge1}\Pr(\mathrm{Pois}(n){=}n)e^{-nx}=:f_+-f_-.$$
Both $f_\pm$ are completely monotone, so the even density is a *genuine positive* Bernstein measure
$d\mu_{\rm even}=\delta_0+\sum_n\Pr(\mathrm{Pois}(n){=}n)\delta_n+d\mu_c$ whose continuous part has the closed form
$\int_0^\infty e^{-zx}\tfrac{dx}{t_2(x)-1}=\int_1^\infty e^{-z\varphi(t)}\tfrac{dt}{t}=e^z z^{-z}\Gamma(z,z)$ (measure $dt/t$; verified to $10^{-41}$),
while the odd density is a **difference of two CM functions** of disjoint spectral supports (positive mass $\delta_0+\mu_c$ near $0$, negative mass $-\sum_n n a_n\delta_n$ on $\mathbb N$). Consequently $\rho_{\rm odd}>0$ pointwise but has infinite mass ($\int_0^{100}\approx103.7$), so it is a **positive $\sigma$-finite measure, not a probability distribution nor an unnormalised mixture of exponentials** (not a Laplace transform of any $\ge0$ measure). The general characterisation is: for CM $f_1,f_2$ with Bernstein measures $\mu_1,\mu_2$, one has $h=f_1-f_2$ is CM $\iff\mu_1\ge\mu_2$, whereas pointwise $h\ge0\iff\mathcal L[\mu_1-\mu_2]\ge0$ is *strictly weaker* (toy model $2-e^{-ax}=\mathcal L[2\delta_0-\delta_a]>0$ with $h'>0$ breaking CM). For $\rho_{\rm odd}$ the negative atoms are *far* ($\sim e^{-xt}$ suppresses them, so positivity survives), but the weight $t^3$ exposes them: $\rho_{\rm odd}'''(0)=+\tfrac{32}{8505}=E(4)>0$ breaks CM at order $3$ (and $4$), the same constant that broke CM in §4. This is the P5 fact $\det H_1=-\tfrac{208}{127575}<0$ read on the spectral measure. *Source: `numerics/ch_yo_P13_2026-11-25.py`.*

**Remark 4.10k (the general complete-monotonicity criterion and the exact order of the $\rho_{\rm odd}$ break).**
To jest „asymetria Bernsteina": ogólne kryterium CM po stronie atomów oraz dokładny rząd złamania $\rho_{\rm odd}$.

1. **Ogólne kryterium CM `[twierdzenie]`.** Niech $B(x)=\frac{W_{-1}}{1+W_{-1}}=1+\frac1{t_2(x)-1}$ i
   $P(x)=\frac{-W_0}{1+W_0}=\sum_{n\ge1}n a_n e^{-nx}$ ($a_n=\frac{n^{n-1}e^{-n}}{n!}$ drzewo, $t_2(x)>1$ rozwiązuje
   $t_2-1-\log t_2=x$); $\rho_{\rm even}=B+P$, $\rho_{\rm odd}=B-P$. Dla $\rho(x)=\beta B(x)+\sum_{n\ge1}c_n e^{-nx}$
   (z $\sum|c_n|e^{-nx}<\infty$) zachodzi: $\rho$ jest całkowicie monotoniczna **wtedy i tylko wtedy, gdy** $\beta\ge0$ **i**
   $c_n\ge0$ dla każdego $n$. (Dowód: tw. Bernsteina + injektywność transformaty Laplace’a–Stieltjesa; jest to kryterium
   ZNAKÓW atomów, ostrzejsze niż jakiekolwiek kryterium momentowe.)

2. **Próg kombinacji wypukłej `[twierdzenie]`.** $\rho_\theta=\theta\rho_{\rm even}+(1-\theta)\rho_{\rm odd}=B+(2\theta-1)P$
   jest CM $\iff\theta\ge\tfrac12$ (przejście ostre, $\rho_{1/2}=B$).

3. **Dokładny rząd złamania `[twierdzenie]`.** $\rho_{\rm odd}(x)=\sum_{j\ge0}\rho^{\rm odd}_j x^j$ z
   $\rho^{\rm odd}_j=2^{j+1}C[2j+1]=\frac{(-1)^{j+1}}{j!}E(j+1)$ ($j\ge1$), $\rho^{\rm odd}_0=\tfrac43$ (to współczynniki Maclaurina;
   *nie* mylić z medianowymi $\rho_r=\tfrac{(-1)^r}2E(r{+}1)$ z §4.11). $\rho_{\rm odd}$ jest CM $\iff E(k)\le0$
   dla wszystkich $k\ge2$. Ponieważ $E(1),E(2),E(3)<0$ ale $E(4)=+\tfrac{32}{8505}>0$, pierwsze złamanie jest rzędu 3:
   $$\rho_{\rm odd}'''(0)=6\rho^{\rm odd}_3=\tfrac{32}{8505}=E(4)>0.$$
   Znak $E(k)$: $E(k)>0\iff k\equiv0,1\pmod4$ ($k\ge4$; okres 4). Złamanie skończonego rzędu jest zjawiskiem wyłącznie $m=1$
   (hierarchia $\rho^{(m)}_{\rm odd}=B-P^{(m)}$, $P^{(m)}=\sum n a_n^m e^{-nx}$: dla $m\ge2$ $P^{(m)}$ jest regularna, więc
   $\rho^{(m)}_{\rm odd}$ łamie CM „na atomach", bez szeregu Maclaurina).

4. **Rozdział parzysty/nieparzysty `[twierdzenie]`.** Stała złamania to WYŁĄCZNIE $E(k)$ (sektor nieparzysty/drzewo), nie
   $d_n$ (odwrotne Stirlinga, sektor parzysty/Bernoulli); $C[2m-1]=\frac{(-1)^m}{2^m(m-1)!}E(m)$ oraz
   $C[2n]=\gamma_n/(2n-1)!!$ (z $\gamma_n=(-1)^n r_n$). Reziduum hierarchii $\zeta_*^{(m)}(s)=\sum n^{-s}/\Gamma^*(n)^m$
   w $s=0$ to $-m/12=m\,d_1$.

*Source: `numerics/ch_CM_hierarchy_2026-11-16.py`.*

---

## 4.11 The Ramanujan sequence $\theta_n$ and $Y_o$ as its generating series

> **Part II pointer (2026-11-25).** The probabilistic-bridge reading of this material — the median identity, the three
> rational lattices, the $Y_o/Y_e$ closure, the exponential-family contrast, and the $E(m)$-denominator arithmetic — now has a
> dedicated standalone chapter **[Parts/Part2_Probabilistic_Bridge.md](Parts/Part2_Probabilistic_Bridge.md)**. The points tagged
> **↳ PII** below (the *extended* probabilistic treatment) have been physically migrated (**cut**) to Part II — reduced here
> to a one-line pointer, with their full text living only in Part II (where each carries a `*Provenance*` marker back to this
> §4.11). This §4.11 remains, as its single source, the *representation dictionary of $Y_o$* — the coefficient/form identities
> (points (1), (9)–(15)). Fields are not deleted; this file still closes the bridge's coefficient identities.

The *Ramanujan sequence* $\theta_n$ (Ramanujan 1911, OEIS A260306/A065973) is the decreasing median-defect sequence $\theta_n\downarrow\tfrac13$ with divergent asymptotics

$$\theta_n\;\sim\;\sum_{r\ge0}\rho_r\,n^{-r}\;=\;\frac13+\frac{4}{135\,n}-\frac{8}{2835\,n^2}-\frac{16}{8505\,n^3}+\frac{8992}{12629925\,n^4}+\cdots.$$

Its coefficients $\rho_r$ are, up to the elementary factors $\tfrac{(-1)^r}{2}$ and $(m-1)!\,2^m$, **the odd Nemes coefficients $C[2m-1]$ of $Y_o$**, through the tree moments ([Remark 4.4e](#45-saddle-parametrization-and-g_o-1) and the triple unification)

$$E(m)=\tfrac{2}{\sqrt{2\pi}}\,\zeta_*\bigl(\tfrac32-m\bigr)=(-1)^m(m-1)!\,2^m\,C[2m-1]=-\Gamma(m)\operatorname*{Res}_{u=0}\bigl(u+\log(1-u)\bigr)^{-m}\qquad(m\ge2),\quad E(1)=-\tfrac13.$$

---

### The direct bridge $\theta_n\leftrightarrow Y_o$

***(a) Coefficient level — exact.*** The coefficients $\rho_r$ of $\theta_n$'s divergent series *are* the odd Nemes coefficients of $Y_o$:

$$\rho_0=\tfrac13,\qquad \rho_r=-r!\,2^r\,C[2r+1]\quad(r\ge1),$$

equivalently, in terms of the tree moments, $\rho_0=-E(1)$ and $\rho_r=\tfrac{(-1)^r}{2}E(r{+}1)$ for $r\ge1$. The sign of $\rho_r$ has period $4$ ($+\,+\,\,-\,-\,$). The factor $r!\,2^r$ is exactly what "re-grows" the super-exponentially small $C[2r+1]$ into the Gevrey-1 $\rho_r$ ([Remark 4.10e](#410-generating-borel-residue-and-combinatorial-representations-of-yo), P6).

***(b) Pointwise level — Borel/Laplace, the single cleanest link.*** Both objects are the **same** Laplace transform $\int_0^\infty e^{-t}(\cdot)\,\mathrm dt$ applied to the one function $(G_o^{-1})'$:

$$\boxed{\;\varphi(x):=\int_0^\infty e^{-t}\,(G_o^{-1})'(x\,t)\,\mathrm dt,\qquad \varphi(1/n)=1-\theta_n,\qquad Y_o(z)=\sqrt{\tfrac{2}{\pi}}\,z^{1/2}\,\varphi(z).\;}$$

Equivalently, in the continuous variable, with the Borel sum $\Theta(z)=\sum_{r\ge0}\rho_r z^r$ (so that $\Theta(1/n)\sim\theta_n$): $Y_o(z)=\sqrt{\frac2\pi}\,z^{1/2}\bigl(1-\Theta(z)\bigr)$.

Here $G_o^{-1}=q\circ\mathcal G^{-1}$ with $q(p)=p\coth p-1$ and the master action $\mathcal G(p)=p\coth p-1+\log\frac{\sinh p}{p}$ — literally eq. (12) of the Ramanujan article ($x=\mathcal G(f)$). The $\theta_n$ kernel follows from the exact identity $\widetilde B_{\rm full}(x)=\frac{\mathrm d}{\mathrm dx}\log\frac{\sinh\mathcal X(x)}{\mathcal X(x)}=1-(G_o^{-1})'(x)$, $\mathcal X=\mathcal G^{-1}$; both stated forms are verified to machine precision (P6; the coefficient identity exactly, the Borel form to $\sim10^{-15}$–$10^{-41}$).

---

### $Y_o$ as the (Borel-)generating series of the Ramanujan sequence

Turning the bridge around, from $Y_o=\sqrt{\frac2\pi}\,z^{1/2}\sum_{k\ge0} C[2k+1]\,k!\,(2z)^k$ and $C[2k+1]=\frac{(-1)^{k+1}E(k+1)}{2\,k!\,2^k}$ ($k\ge1$), with the lone $k=0$ term $C[1]=\tfrac23=1-\tfrac12E(1)$:

$$\boxed{\;Y_o(z)=\frac{z^{1/2}}{\sqrt{2\pi}}\Big[1+\sum_{m\ge1}(-1)^m E(m)\,z^{m-1}\Big]=\frac{z^{1/2}}{\sqrt{2\pi}}\Big[1+\tfrac13-\tfrac{8}{135}z+\tfrac{16}{2835}z^2+\tfrac{32}{8505}z^3-\tfrac{17984}{12629925}z^4+\cdots\Big]\;}$$

or, directly in the Ramanujan asymptotic coefficients $\rho_r$ themselves (note $r\ge1$ only; the $r=0$ value $\rho_0=\tfrac13$ enters through the *exceptional* $m=1$ term, and $(-1)^mE(m)=-2\rho_{m-1}$ for $m\ge2$):

$$Y_o(z)=\frac{z^{1/2}}{\sqrt{2\pi}}\Big[\frac43-2\sum_{r\ge1}\rho_r\,z^r\Big].$$

The series is Gevrey-1 with Borel radius $\sigma=2\pi$ ([Remark 4.10e](#410-generating-borel-residue-and-combinatorial-representations-of-yo), P6): divergent yet Borel-summable, and its exponentiation is the *convergent* odd Lambert density $\rho_{\rm odd}=1-B(-x)$ of [Remark 4.10f](#410-generating-borel-residue-and-combinatorial-representations-of-yo). Each classical representation below is this one spectral sequence $E(m)$ in a different disguise, with its $Y_o$/$G_o$ reading.

---

### The representation dictionary

- **(1) Definition (recursion, $\theta_0=\tfrac12$).** The normalizing unit $n^n/n!$ is $e^n$ times the tree atom $n\,a_n$ with $a_n=n^{n-1}e^{-n}/n!$: the tree $T=\sum_n n^{n-1}z^n/n!$ (hence $W$) is present already at the definitional level.

- **(2) Poisson reading ↳ PII.** $\theta_n=\dfrac{\Pr(X_n\ge n)-1/2}{\Pr(X_n=n)}$; the atom $\Pr(\mathrm{Pois}(n){=}n)=n^n e^{-n}/n!=n\,a_n$ seeds $\rho_{\rm even}$/$\rho_{\rm odd}$ ([Remark 4.10j](#410-generating-borel-residue-and-combinatorial-representations-of-yo)). *Full treatment: [Part II](Parts/Part2_Probabilistic_Bridge.md) §1.*

- **(3) Choi's median identity ↳ PII (median $\lambda_n$ of $\mathrm{Gamma}(n{+}1,1)$; Choi 1994, p. 249).** $1-\theta_n=\int_n^{\lambda_n}\bigl(\tfrac tn\bigr)^n e^{n-t}\,dt=\sqrt n\int_1^{\lambda_n/n}e^{-n\varphi(u)}\,du$ with the odd Lambert phase $\varphi(u)=u-1-\log u$; full median asymptotics $\lambda_n=n+\tfrac23+\tfrac{8}{405\,n}-\tfrac{64}{5103\,n^2}+\tfrac{2944}{492075\,n^3}+\cdots$ and the erratum $\tfrac{2944}{492075}$ (**not** $\tfrac{2944}{15309}$). *Full treatment: [Part II](Parts/Part2_Probabilistic_Bridge.md) §2.*

- **(4)–(8) The values and the limit ↳ PII.** $\theta_0=\tfrac12,\ \theta_1=\tfrac e2-1,\ \theta_2=\tfrac{e^2}4-\tfrac32,\ \dots$; $\theta_n\downarrow\tfrac13$ (Adell–Jodrá 2008, Bakan et al. 2016). The limit $\tfrac13=|E(1)|=1-2C[1]$ is the *distinguished* value — the lone exception to the residue form of $E(m)$, closing the arc at the tree branch point — and **not** a limit of the sequence $E(m)$, which grows super-exponentially ($\min\approx9.46\times10^{-4}$ at $m=7$). *Full treatment: [Part II](Parts/Part2_Probabilistic_Bridge.md) §2.*

- **(9) Divergent asymptotic expansion.** $\theta_n\sim\sum_{r\ge0}\rho_r n^{-r}$ with $\rho_0=-E(1)=\tfrac13$, $\rho_r=\tfrac{(-1)^r}{2}E(r{+}1)$ ($r\ge1$); hence $\rho_r$ is, up to the elementary factor $(-1)^r/2$, precisely $(-1)^{r+1}r!\,2^{r+1}C[2r+1]$ — the **odd Nemes coefficients** read diagonally from $Y_o$. Gevrey-1, Borel radius $\sigma=2\pi$ ([Remark 4.10e](#410-generating-borel-residue-and-combinatorial-representations-of-yo), P6).

- **(10) Coefficient formula $[z^k]f(z)$ (O'Sullivan).** This is the residue-free CYC coefficient extraction of [Remark 4.10g](#410-generating-borel-residue-and-combinatorial-representations-of-yo): $u+\log(1-u)=-u^2\Phi(u)=-\mathrm{CYC}_{\ge2}(u)$, $\Phi(u)=\sum_{n\ge0}\tfrac{u^n}{n+2}$, so $E(m)=(-1)^{m+1}(m-1)!\,[u^{2m-1}]\Phi(u)^{-m}$ — a literal rational coefficient, with no residue or integral.

- **(11)–(12) Implicit representation, $f\sim\sqrt{2x}$.** Integrating the EGF $B(w)=1-2(G_o^{-1})'(-w)$ ([Remark 4.10a](#410-generating-borel-residue-and-combinatorial-representations-of-yo)) gives $\widehat B(t)=t+2G_o^{-1}(-t)$; the inversion with leading term $f\sim\sqrt{2x}$ is the **master inverse** $\mathcal G^{-1}=\mathcal X(z)=\sqrt{2z}\bigl(1+\tfrac{z}{18}+\cdots\bigr)$ of the action $\mathcal G(p)=p\coth p-1+\log(\sinh p/p)$, with $G_o^{-1}=q\circ\mathcal G^{-1}$ and $q(p)=p\coth p-1$. The $\sqrt{2x}$ leading term is the two-sheet tree branch point at $t=1/e$.

- **(13) Numerators/denominators (A260306/A065973).** The numerators $\rho_r=(1,4,-8,-16,\dots)$ are the signed-halves $(-1)^rE(r{+}1)$ ($r\ge1$); the denominators $(3,135,2835,8505,\dots)$ are the denominators of $E(m)$. So the OEIS pair is precisely the tree-moment sequence $E(m)$, i.e. the $Y_o$ odd coefficients rescaled — the two sequences share the *same* denominator lattice.

- **(14) Knuth's $Q$-function.** It reads $Q(n)=\tfrac{n!}2\big(\tfrac en\big)^n-\theta_n=\tfrac1{2\,n\,a_n}-\theta_n$, so $Q(n)$ is the Ramanujan defect read against $Y_e$ (since $n!e^n/n^n=1/(n a_n)=\sqrt{2\pi n}\,\Gamma^*(n)/n$) plus the odd correction; and

  $$\sum_{n}Q(n)\,n^{n-1}\frac{z^n}{n!}=\ln\frac{1}{1-T(z)},\qquad T=-W_0(-z),$$

  by [Remark 4.10c](#410-generating-borel-residue-and-combinatorial-representations-of-yo). The $Q(n)$ weights are the CYC decorations turning $T$ into $\mathrm{CYC}_{\ge2}$, the combinatorial generator of $E(m)\in\mathbb Q$.

- **(15) The tree $y(z)=ze^{y(z)}$.** $y=-W_0(-z)$; the tree coefficients $a_n=n^{n-1}e^{-n}/n!$ are the atoms of the master function $F(x)=-W_0(-e^{-1-x})=\sum_k a_k e^{-kx}$ of [Remark 4.10i](#410-generating-borel-residue-and-combinatorial-representations-of-yo), whose Mellin transform is $\dfrac{\Gamma(s)}{\sqrt{2\pi}}\zeta_*(\tfrac32+s)$ — the single seed of the entire $Y_o\leftrightarrow\zeta_*$ circle.

- **(16) Quantile deformation $Y_\alpha=Y-2\alpha Y_e$ ↳ PII — the median is the unique distinguished point.** For $0<\alpha<1$, $Y_\alpha=(1-2\alpha)Y_e+Y_o$ (with $Y_{1/2}=Y_o$) is the natural lifting, master-action form $Y_\alpha=\sqrt{\tfrac2{\pi z}}\int_0^\infty e^{-\mathcal G(p)/z}\bigl[q'(p)+(1-2\alpha)\bigr]\,dp$; $\alpha=\tfrac12$ is **the unique** point where (i) the even part vanishes, (ii) the Borel lattice is *pure*, (iii) the coefficients $E_\alpha(m)$ are rational. *Full treatment: [Part II](Parts/Part2_Probabilistic_Bridge.md) §4.*

- **(17) Cumulants and Lévy measure ↳ PII (gamma / tree / log-generator).** The log-generators $\sum_n Q(n)n^{n-1}\tfrac{z^n}{n!}=-\ln(1-T)$ and $\sum_n\tfrac1{2na_n}\tfrac{n^{n-1}z^n}{n!}=-\tfrac12\ln(1-ez)$ are CGFs **only** in the labelled-species (Flajolet–Sedgewick) sense; the tree density $\rho=\tfrac{T}{1-T}$ has total mass $1$ but is *not* a gamma-type Lévy measure — the honest contrast is **log (gamma) vs resolvent (tree)**, $\psi(\lambda)=\lambda\sum_n\tfrac{a_n}{n+\lambda}$ a Stieltjes function. *Full treatment: [Part II](Parts/Part2_Probabilistic_Bridge.md) §6.*

- **(18) $E(m)/\rho_r$ are EDGEWORTH coefficients, not Cornish–Fisher ↳ PII.** $\theta_n=\Gamma^*(n)\sum_r\beta_r n^{-r}$, i.e. $\rho=\Gamma^*\circledast\beta$; the three *distinct* rational lattices $\underbrace{\beta_1=\tfrac1{540}}_{\text{Edgeworth}}\xrightarrow{\circledast\Gamma^*}\underbrace{\rho_1=\tfrac4{135}}_{\text{Ramanujan }=\;E(m)}\xrightarrow{\text{saddle}}\underbrace{d_1=\tfrac8{405}}_{\text{CF median}}$ carry $\zeta_*$-structure only in $\rho$/$\beta$ (the CF median has none). *Full treatment: [Part II](Parts/Part2_Probabilistic_Bridge.md) §5.*

- **(19) The three lattices are one Gevrey-1 object in three bases ↳ PII.** Both transitions are now *proved*: **(a)** $\beta\to\rho$ is an invertible Binet-(gap-)coefficient convolution $\rho=\Gamma^*\circledast\beta$ ($\beta=\rho/C$ with the inverse-Stirling coefficients $c'_j$ recovers $\beta_r$ exactly); **(b)** $\rho\to d$ is a *nonlinear* saddle inversion (the Choi/reversion $\lambda_n$ of $F(x)=\tfrac12$, $d_1=\tfrac4{81}-\rho_1$). All three lattices are **Borel branches of one Gevrey-1 function on $2\pi i\mathbb Z$**; the naive Gram–Charlier/Edgeworth defect reproduces $\beta_r$ only for $r\le4$ — the true $\beta_r$ is the Borel-resummed (inverse-Stirling-deconvolved) sequence. *Full treatment: [Part II](Parts/Part2_Probabilistic_Bridge.md) §5.*

- **(20) The small-$\nu$ end of the Gamma median ↳ PII.** At $\nu\to0^+$ the median $\lambda(\nu)$ ($P(\nu,\lambda)=\tfrac12$) is super-exponentially small, $\log\lambda\sim-\tfrac{\log2}\nu$, with
  $$\lambda(\nu)=2^{-1/\nu}e^{-\gamma}\Bigl[1+\tfrac{\pi^2}{12}\nu+\Bigl(\tfrac{\pi^4}{288}-\tfrac{\zeta(3)}3\Bigr)\nu^2+\Bigl(\tfrac{\pi^4}{360}-\tfrac{\pi^2\zeta(3)}{36}+\tfrac{\pi^6}{10368}\Bigr)\nu^3+O(\nu^4)\Bigr].$$
  **Euler's $\gamma$ enters only through the prefactor $e^{-\gamma}$; every correction is a pure zeta value.** The two ends of the one object $1-Y_o/Y_e=2P(1{+}s,s)$ are *different regimes* (large = Choi saddle, constants $E(m)$; small = endpoint/log, constants $\zeta(m)$) — no uniform power series, no $W$ form for $\lambda(\nu)$. *Full treatment: [Part II](Parts/Part2_Probabilistic_Bridge.md) §8.*

- **(21) Is the rational median/Edgeworth ladder unique to Gamma? No — but the tree/$\zeta_*$/$W$ closure is ↳ PII.** **Inverse Gaussian** ($c_1=-\tfrac12,c_3=\tfrac7{24}$, quadratic inversion) and **negative binomial** (median rational **iff $p$ a square** — $p{=}\tfrac14$ gives $c_1=-\tfrac5{12}$, $p{=}\tfrac49$ gives $c_1=-\tfrac{13}{36}$; at $p{=}\tfrac12$ it carries $\sqrt2$) both have *rational* medians, so rationality is not Gamma-specific. What **is** specific to Gamma is the *tree-atom/$\zeta_*$/Lambert-$W$ closure*: only Gamma has the factorial normalizer $\Gamma(n)$ (hence $1/\Gamma^*(n)$ and the atom $n^{n-1}e^{-n}/n!$) and only its master action $-n\log(1-t)$ inverts to the tree; the *rationality* separates at the probabilistic level, but the *arithmetic ($\zeta_*$)* does not. *Full treatment: [Part II](Parts/Part2_Probabilistic_Bridge.md) §9.*

- **(22) $\theta_n$ is completely monotone ↳ PII.** Hausdorff/Bernstein: $(-1)^k\Delta^k\theta_n\ge0$ for all $k\ge0$ (verified $k\le5$, $n\le30$), hence $\theta_n=\int_0^1 t^n\,\mathrm d\mu_\theta(t)$ is a Hausdorff moment sequence. This is the *discrete-index* counterpart of the continuous CM of $\rho_{\rm even}$ — CM structure on **both** the weight side ($\rho_{\rm even}$, positive Bernstein measure) and the *sequence* side ($\theta_n$) — while the *odd density* $\rho_{\rm odd}$ is **not** CM ($\rho_{\rm odd}'''(0)=E(4)=\tfrac{32}{8505}>0$). *Caveat: plausibly in Adell–Jodrá 2008 / Bakan et al. 2016; recorded as verified structural fact, novelty not claimed. Full treatment: [Part II](Parts/Part2_Probabilistic_Bridge.md) §1.*

*Source: `notes/SYNTHESIS_ramanujan_E_m_2026-11-25.md` (P1–P8), `numerics/ch11_Go_coeffs_and_zeta_substitution_2026-11-24.py`. Attribution: $E(m)$ = Ramanujan Entry 48 / O'Sullivan 2022-23; $\theta_n$/median $\lambda_n$ = Ramanujan 1911 / Choi 1994 (eq. 3) / Alm 2003 / Adell–Jodrá 2008 / Bakan et al. 2016; $Q(n)$ = Knuth 1985 / Flajolet et al. 1995.*

**The $Y_o$-side of the dictionary — the same three representations as formulas for the function.** Each entry above states a fact about the *sequence* $\theta_n$; the direct bridge (b) [$Y_o(z)=\sqrt{\frac2\pi}\,z^{1/2}\varphi(z)$, $\varphi(1/n)=1-\theta_n$] re-reads each of the three structural representations (1)–(3) at the reciprocal integer $z=1/n$ ($n\ge1$) as an exact formula for the value $Y_o(1/n)$ itself:

- **$Y_o$ (1) — definition.** $\displaystyle Y_o\!\Bigl(\tfrac1n\Bigr)=\sqrt{\tfrac{2}{\pi n}}\bigl(1-\theta_n\bigr)$ — the defining values/recursion of $\theta_n$ drive the samples; since $\theta_n\downarrow\tfrac13$, one gets $Y_o(1/n)\sim\sqrt{\tfrac2\pi}\,n^{-1/2}\cdot\tfrac23$, recovering the leading term $\tfrac23\sqrt{2/\pi}\,z^{1/2}$ of $Y_o$ ($C[1]=\tfrac23$).

- **$Y_o$ (2) — Poisson.** With $X_n\sim\mathrm{Pois}(n)$ and $\Pr(X_n{=}n)=n^n e^{-n}/n!$:
  $$Y_o\!\Bigl(\tfrac1n\Bigr)=\sqrt{\tfrac{2}{\pi n}}\Bigl(1-\frac{\Pr(X_n\ge n)-\tfrac12}{\Pr(X_n{=}n)}\Bigr)=\sqrt{\tfrac{2}{\pi n}}\;\frac{\tfrac12+\Pr(X_n{=}n)-\Pr(X_n\ge n)}{\Pr(X_n{=}n)}.$$

- **$Y_o$ (3) — statistical median (Choi 1994, p. 249).** With $\lambda_n$ the median of $\mathrm{Gamma}(n{+}1,1)$ (i.e. $P(n{+}1,\lambda_n)=\tfrac12$) and the odd Lambert phase $\varphi(u)=u-1-\log u$:
  $$Y_o\!\Bigl(\tfrac1n\Bigr)=\sqrt{\tfrac{2}{\pi n}}\int_n^{\lambda_n}\Bigl(\tfrac tn\Bigr)^{n}e^{\,n-t}\,\mathrm dt=\sqrt{\tfrac2\pi}\,\sqrt n\int_1^{\lambda_n/n}e^{-n\varphi(u)}\,\mathrm du .$$

  This is the *median representation of $Y_o$*: at a reciprocal integer, $Y_o(1/n)$ is the square-root weight $\sqrt{2/(\pi n)}$ times the Choi integral from the Poisson mean $n$ up to the gamma median $\lambda_n$ (the even/Binet endpoint).

The three right-hand sides are the *same* numbers produced by three procedures; verified mutually to $\sim10^{-16}$ for $n\le10$ (`numerics/ch04_Yo_median_form_2026-11-25.py`). Numerically $Y_o(1)=0.5113315701865$, $Y_o(\tfrac12)=0.3682668380527$, $Y_o(\tfrac13)=0.3027277615264$, $Y_o(\tfrac1{10})=0.1674688150512$. The median identity is exact **only for integer $n$** — it is the Poisson–Gamma duality $\Pr(\mathrm{Pois}(n)\ge n)=\Pr(\mathrm{Gamma}(n,1)\le n)$ composed with the median definition — so the *continuous* function $z\mapsto Y_o(z)$ is **not** a median integral for general $z$; its continuous extension is the bridge (b) itself (Borel–Laplace over $(G_o^{-1})'$). The full-dictionary entries (9)–(15) are coefficient/value facts whose *$Y_o$-reading* sits inside each item (e.g. (9) $\rho_r\propto C[2r+1]$, (13) the OEIS denominator lattice, (15) the tree seed of $\zeta_*$); the points tagged **↳ PII** — (2)–(8) and (16)–(22) — carry that reading in their Part II treatment.

---

The arithmetic structure connecting $Y_o$ to $\zeta(s)$ at half-integer arguments is developed in [Section 6](06_Zeta_Connections.md). The resolvent lift of the even sector and its relation to the odd extension are developed in [Section 5](05_Resolvent_Lift.md).
