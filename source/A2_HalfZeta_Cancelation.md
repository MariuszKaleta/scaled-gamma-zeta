# Appendix A2. Half-Zeta Cancellation: the $a$-Deformed Fractional-Integral Chain

> **Status (2026-10-18, card `t_4d5cbf79`).** This chapter is the prose completion of
> `MainScripts/7_Cancelation.nb` (commit `ae11bca`, "Najpiekszniejszy plik cancelacji"),
> which contains the derivation as 34 Mathematica cells with **no `TextData` cells**: no
> prose, no hypotheses, no statement of what is being proved. The chain is reproduced here
> in the manuscript's notation and closed in four places where the notebook stops:
>
> - §A2.2 states once, globally, the hypotheses the notebook uses 2000 lines before stating
>   them (its own `ConditionalExpression` at line 4232).
> - §A2.5 proves the **Gamma cancellation** the file is named after. The notebook asserts
>   it and supports it with one numerical cell; the proof below is monomial-wise, needs no
>   summation of the divergent ladders at all, and is agreement with the notebook's compact
>   form to $8.6\times10^{-10}$ (§A2.7, V6).
> - §A2.6 closes the $a=-\tfrac14$ step. The notebook's comment there ("*for this $a$ we
>   have requrention … the same structure*", lines 3401–3416) is correct as a statement
>   about **structure** and false as a statement about a **fixed point**; the corollary
>   below says exactly which is which.
> - §A2.7–§A2.9 add the numerical-verification table, the known-value checks and the
>   open-questions paragraph that the notebook does not have.
> - §A2.3 now **writes out the inverse Laplace transform (A2.5) explicitly** (it was a
>   placeholder until 2026-11-10) and proves the $\Gamma$ cancellation in the $z$-domain in one
>   line (Remark A2.5.0); the notebook's *second* form of $F_2$ (the two half-zeta ladders) is
>   shown to be a resummation statement, **not** an identity (Remark A2.5.1, V15), and is
>   therefore not quoted as one.
>
> **What is proved, what is verified, what is open.** The $\beta/\Gamma$ machinery of the
> chain (Lemmas A2.1–A2.3, Theorem A2.4) is proved and independently verified. The two
> $\zeta$-ladders are **Gevrey-1 divergent series written as ordinary sums**; every
> statement involving them is to be read under Hypothesis H1 (Abel/Borel resummation) and
> is *not* an ordinary equality. This defect is inherited from the notebook, is quantified
> in §A2.9, and is the main open item — nothing in this chapter removes it.
>
> Sources: notebook `MainScripts/7_Cancelation.nb` @ `ae11bca`; audit of the 14 chain steps
> (card `t_42f63fce`, `AUDIT_7_Cancelation_chain.md`); operator analysis of the
> $a=-\tfrac14$ point (card `t_5781e67c`);
> extraction of the formulas (card `t_86e250a9`). Numerics quoted with provenance: `[A]` =
> that audit's scripts, `[O]` = the operator note's `verify_a_quarter.py`, `[T]` = this
> card's `numerics/verify_known_values.py` and `numerics/a1_beta.py`.

---

## A2.1 Notation

Throughout, $\Gamma^*$ is the Stirling remainder

$$
\Gamma^*(z)=\frac{\Gamma(1+z)\,e^{z}}{\sqrt{2\pi}\;z^{\,z+1/2}},\qquad \Gamma^*(z)\to1
\quad (|z|\to\infty,\ |\arg z|<\pi),
\tag{A2.1}
$$

$Y_e,Y_o$ are the even and odd extension functions of Chapters 2 and 4, $\zeta$ is the
Riemann zeta function, and the $a$-deformed chain uses the branches
$(-1)^{1/4}=e^{i\pi/4}$, $(-1)^{3/4}=e^{3i\pi/4}$, $\operatorname{Log}(\pm i)=\pm i\pi/2$
(the notebook's conventions, mutually consistent: $i^{-i}=-i\,i^{1-i}$ and
$(-i)^{2-i}=-i\,(-i)^{1-i}$ exactly).

The parameter $a$ enters in three places, always with matched exponents
(Table A2.1).

**Table A2.1 — where $a$ enters.**

| object | dependence on $a$ |
|---|---|
| $F_1(z,a)$ | $z^{a-3/4}$ (and $z^{a-7/4}$ inside the $\Gamma^*$ integral) |
| $F_2(s,a)$ | $s^{-1/4-a}/\Gamma\!\left(\tfrac34-a\right)$ |
| $F_3(u,a)$ | kernel $(u-s)^{a-3/4}$ |

The exponents are chosen so that the Beta parameters sum to one,
$\left(\tfrac34-a\right)+\left(\tfrac14+a\right)=1$; that is the whole point of the
deformation (§A2.5).

---

## A2.2 Standing hypotheses

The notebook states these never or late; here they are stated once, before any use. Every
statement below is conditional on them.

**(H1) Summation prescription for the ladders.** The series
$\sum_{n\ge0}(-1)^n\zeta\!\left(\tfrac12-n\right)z^{n}$ has radius of convergence exactly
$2\pi$ and is Gevrey-1 beyond it: the ratios
$\bigl|\zeta(1/2-n)\bigr|/\bigl(n!\,(2\pi)^{-n}\bigr)$ equal $1.460$, $0.503$, $0.252$,
$0.161$, $0.125$, $0.106$ at $n=0,2,5,12,20,28$ `[T]`. The $i$-ladder converges pointwise
only for $y<1$, because $|\Gamma^*(iy)|\to1$ does not decay: $|\Gamma^*(iy)|$ takes the
values $4.05$, $1.022$, $1.001$, $1.000$ at $y=0.01,0.5,1,5$, while
$|\zeta(\tfrac12+i)|\,y^{i-2}$ takes $2.25$, $8.20$, $64.2$, $1024$, $2.6\times10^{5}$ at
$y=2$, $i=3,5,8,12,20$ `[T]`. Accordingly the symbol
$\displaystyle\sum$ in this chapter means the **Abel sum** $\lim_{\sigma\to0^+}\sum(\cdot)
e^{-\sigma n}$, equivalently the Borel–Laplace sum of the corresponding Gevrey-1 series;
where it is written as an ordinary sum this is an abbreviation for the asymptotic expansion
in the annulus $1/(2\pi)<|z|<2\pi$. Compare Chapter [7B](Thrash/X_Hankel_Summation_by_Parts.md),
which carries the same qualifier.

**(H2) Admissibility strip.** $\;-\tfrac14<\operatorname{Re}a<\tfrac34$, which is exactly
$0<\operatorname{Re}\alpha<1$ for $\alpha:=a+\tfrac14$ (§A2.6). This is the notebook's own
`ConditionalExpression` (line 4232) but it is used from line 2285 onward; it is a standing
hypothesis here.

**(H3) Domains.** $\operatorname{Re}u>0$, $\operatorname{Im}u=0$; $\operatorname{Re}s>0$
for the "Coverage" identity (C2); $\operatorname{Re}z>0$ and Bromwich abscissa $c>0$ for the
inverse Laplace transform, because the first form of $F_1$ has simple poles at $z=\pm it$
for every $t>0$, accumulating on the whole imaginary axis.

**(H4) Branches.** Principal branches throughout, cuts along $\arg z=\pm\pi$ for
$z^{a-3/4}$, $z^{a-7/4}$ and the conventions of §A2.1 for $(\pm i)^{\cdot}$.

**(H5) Beta-integral hypotheses.** $a\notin\mathbb{Z}$ and $\operatorname{Re}a<1$ for
Lemmas A2.1–A2.2; $\operatorname{Re}a>-\tfrac14$ for Lemma A2.2. These are what make the
$\csc(\pi a)$ and the $\Gamma(1/4+a)$ factors meaningful; the latter is also the origin of
the pole at $a=-\tfrac14$ (the remark following Lemma A2.3).

**(H6) No boundary condition at $u=0$.** $F_3$ has a jump at $u=0$: the pure-power model
$\int_0^u s^{-1/4-a}(u-s)^{a-3/4}ds$ equals $B(\tfrac34-a,\tfrac14+a)$ for **every** $u>0$
(measured $4.44288276$ at $u=10^{-6},10^{-3},10^{-1},1$ `[A]`) while $F_3(0,a)=0$ by
definition. Hence $F_3(0,a)=0$ is not a legitimate check of the closed form.

---

## A2.3 The chain as written in the notebook

**(C1) Master identity** (cell 1, lines 21–293). With $Y_o/\sqrt z$ on the left,

$$
\frac{Y_o(z)}{\sqrt z}
=-\frac{Y_e(z)}{\pi}\sum_{n\ge0}(-1)^n\zeta\!\left(\tfrac12-n\right)z^{n}
+\frac{(-1)^{1}}{2\pi i}\sum_{i\ge1}\frac{\zeta\!\left(\tfrac12+i\right)}{\pi}
\int_0^\infty\!\left[
\frac{e^{-2\pi y}(i/y)^{1-i}}{y\,(i/y+z)}\,\Gamma^*(iy)
-\frac{e^{-2\pi y}(-i/y)^{1-i}}{y\,(-i/y+z)}\,\Gamma^*(-iy)
\right]\mathrm{d}y,
\tag{A2.2}
$$

and the same with $z\to1/z$ ($Y_e$ replacing $Y_o$ on the left), both series understood in
the sense of H1. *Status: asserted, not proved here; the two ladders are the input data of
everything that follows.*

**(C2) Coverage identity** (lines 295–354) — the only exact statement in the file about the
real half-zeta ladder:

$$
\sum_{i\ge0}\zeta\!\left(\tfrac12-i\right)(-s)^{i}+\frac{\pi}{\sqrt s}
=\int_0^\infty e^{-t}\,\mathrm{Li}_{1/2}\!\left(e^{-ts}\right)\mathrm{d}t
=\sum_{i\ge1}\frac{1}{\sqrt i\,(1+is)},\qquad \operatorname{Re}s>0 .
\tag{A2.3}
$$

*Status: verified at $s=0.02$ to $8.6\times10^{-18}$ `[T]` (and to $8\times10^{-23}$ in
`t_86e250a9`); the left-hand sum is Gevrey-1 and the equality is a resummation statement —
it fails for $s\gtrsim0.1$ under naive summation ($1.5\times10^{506}$ at $s=0.2$) and from
$s\approx0.2$ under term-by-term Borel-1. It is never used again in the notebook; it is the
natural place to hang H1.*

**(C3) The $a$-deformation** (lines 356–458, 542–723):

$$
F_1(z,a)=\frac{z^{a}}{z^{1/4}}\,Y_o\!\left(\frac1z\right)
=\frac23\sqrt{\frac{2}{\pi}}\,z^{a-3/4}
+\frac{1}{2\pi i}\int_0^\infty e^{-2\pi t}\left[
\frac{(-1)^{1/4}\sqrt t\;z^{a-7/4}}{i+t/z}\,\Gamma^*(it)
-\frac{(-1)^{3/4}\sqrt t\;z^{a-7/4}}{i-t/z}\,\Gamma^*(-it)
\right]\mathrm{d}t .
\tag{A2.4}
$$

*Status: exact algebraic rescaling — substituting $w=1/z$ into the $Y_o$ representation maps
all three factors of (A2.4) identically `[A]`. The re-expansion of (A2.4) into the two
ladders in the same cell carries the H1 defect.*

**(C4) Inverse Laplace transform** (lines 1229–1583), term by term,
$\mathcal{L}^{-1}_{z\to s}$ of $z^{a-3/4-n}$ giving $s^{-1/4-a+n}/\Gamma(\tfrac34-a+n)$:

$$
\begin{aligned}
F_2(s,a)=\;&\frac23\sqrt{\frac{2}{\pi}}\;\frac{s^{-1/4-a}}{\Gamma\!\left(\tfrac34-a\right)}
+\frac{1}{2\pi i}\int_0^\infty e^{-2\pi t}\Bigg[
\frac{(-1)^{1/4}\sqrt t\;\Gamma^*(it)}{i}\,
\frac{e^{ist}\,\gamma\!\left(\nu,ist\right)}{\Gamma(\nu)\,(it)^{\nu}}\\[1mm]
&-\frac{(-1)^{3/4}\sqrt t\;\Gamma^*(-it)}{i}\,
\frac{e^{-ist}\,\gamma\!\left(\nu,-ist\right)}{\Gamma(\nu)\,(-it)^{\nu}}\Bigg]\mathrm{d}t ,
\qquad \nu:=\frac34-a ,
\end{aligned}
\tag{A2.5}
$$

where $\gamma(\nu,w)=\Gamma(\nu)-\Gamma(\nu,w)$ is the lower incomplete gamma function
(principal branch, H4).

*Derivation (no summation).* Substituting $w=1/z$ in the two Cauchy kernels of (A2.4),

$$
\frac{z^{a-7/4}}{i+t/z}=\frac{z^{a-3/4}}{iz+t}=\frac1i\,\frac{z^{-\nu}}{z-it},
\qquad
\frac{z^{a-7/4}}{i-t/z}=\frac{z^{a-3/4}}{iz-t}=\frac1i\,\frac{z^{-\nu}}{z+it},
\tag{A2.5a}
$$

so both are of the form $z^{-\nu}/(z-\alpha)$ with $\alpha=\pm it$. The pair

$$
\mathcal{L}^{-1}_{z\to s}\!\left[\frac{z^{-\nu}}{z-\alpha}\right](s)
=\frac{s^{\nu-1}}{\Gamma(\nu)}\ast e^{\alpha s}
=e^{\alpha s}\,\frac{\gamma(\nu,\alpha s)}{\Gamma(\nu)\,\alpha^{\nu}},
\qquad \operatorname{Re}\nu>0,
\tag{A2.5b}
$$

is a one-line convolution (and $\operatorname{Re}\nu>0$ is *exactly* H2, $\nu=\tfrac34-a>0$).
Applying it under the $t$-integral — legitimate because $|\Gamma^*(\pm it)|$ is bounded,
the bracket is $O(\sqrt t)$ and the weight is $e^{-2\pi t}$ — gives (A2.5). The integral is
absolutely convergent, so **(A2.5) is not a resummation statement**: it sums no ladder.

*Status: exact as a transform identity under H2. The ladders re-enter only when the Cauchy
kernels $(iz\pm t)^{-1}$ are expanded again into $\zeta(\tfrac12-n)$ / $\zeta(\tfrac12+i)$
(that is the H1 step of (C2)/(A2.8), not of (A2.5)). The Bromwich data of H3/H4 are still what
turns (A2.5) into a statement about $F_1$ itself.*

**Remark A2.5.0 (what the explicit $F_2$ buys — the cancellation in the $z$-domain).** Equation
(A2.4) carries one redundant parameter:

$$
F_1(z,a)\,z^{-1/4-a}=z^{a-1/4}Y_o(1/z)\,z^{-1/4-a}=z^{-1/4}Y_o(1/z),
\tag{A2.5c}
$$

**independent of $a$.** By the fractional-integral rule
$\mathcal{L}\bigl[\int_0^u f(s)(u-s)^{\beta-1}\mathrm{d}s\bigr](z)=\Gamma(\beta)z^{-\beta}F(z)$
with $\beta=\tfrac14+a$, (A2.6) therefore gives

$$
\mathcal{L}\bigl[F_3(\cdot,a)\bigr](z)=\Gamma\!\left(\tfrac14+a\right)z^{-(1/4+a)}F_1(z,a)
=\Gamma\!\left(\tfrac14+a\right)z^{-1/4}Y_o(1/z),
\tag{A2.5d}
$$

i.e. $F_3(u,a)/\Gamma(\tfrac14+a)=\mathcal{L}^{-1}[z^{-1/4}Y_o(1/z)](u)=G(u)$. This is (A2.7),
with the $a$-independence manifest and $G$ *identified* (rather than found after the fact); it
is the transform-domain counterpart of the monomial proof of Theorem A2.5 and, like it, sums no
ladder. §A2.6 then reads the same identity at $a=-\tfrac14$, where $\Gamma(\tfrac14+a)=\Gamma(0)$
and the operator degenerates.

**Remark A2.5.1 (the two-ladder rendering is not an identity).** Cell 8 states the same $F_2$ a
second time, as `T1 = T21 + T22`, in which the single Cauchy kernel is re-expanded into the two
half-zeta ladders ($\zeta(\tfrac12-n)$, $n\ge0$, and $\zeta(\tfrac12+i)$, $i\ge1$; each rung of
the first is a pure power plus a $\Gamma^*$ correction). Under naive summation the two sides do
**not** agree. At the notebook's own point $a=-\tfrac14$, with $n\le4,8,12$ rungs of the first
ladder and $i\le2,4,6$ of the second ($T_1-T_{21}-T_{22}$, relative in brackets):

| rungs | $s=1$ | $s=2$ | $s=3$ |
|---|---|---|---|
| $4/2$ | $-2.54\times10^{-3}$ $(5.0\times10^{-3})$ | $-7.89\times10^{-3}$ $(1.6\times10^{-2})$ | $-1.89\times10^{-2}$ $(4.0\times10^{-2})$ |
| $8/4$ | $-1.40\times10^{-3}$ $(2.7\times10^{-3})$ | $-5.81\times10^{-3}$ $(1.2\times10^{-2})$ | $-1.25\times10^{-2}$ $(2.6\times10^{-2})$ |
| $12/6$ | $-1.72\times10^{-3}$ $(3.4\times10^{-3})$ | $-5.98\times10^{-3}$ $(1.2\times10^{-2})$ | $-1.22\times10^{-2}$ $(2.6\times10^{-2})$ |

The residual moves between 4 and 8 rungs and then **stops**, and not monotonically (at $s=1$ it
grows again from $1.40$ to $1.72\times10^{-3}$ at $12/6$). It is not truncation: the $n$-ladder's
own rungs already decay like $|s|/(2\pi)$ (measured $1.6\times10^{-5}$ at $n=12$, $s=3$; ratio
$0.445$–$0.455$ against $|s|/2\pi=0.477$), so its truncation error at $n\le12$ is $\lesssim10^{-4}$
— two orders of magnitude below the gap. The expansion of $(iz\pm t)^{-1}$ into the $z$-ladder is
the Gevrey-1 step, and it does not reproduce (A2.5). **The two-ladder form must not be quoted as an
identity**; the closed form (A2.5) is the correct statement of the inverse transform, and the
ladder form is what (A2.8) is for (after the cancellation, where the ladders are the object of
interest). This is the same defect as H1 and is registered in §A2.9, item 1.

**Remark A2.5.2 (the ladder has radius $2\pi$ in the $s$ variable).** The $n$-th rung carries
$c_n s^{-1/4-a+n}/\Gamma(\tfrac34-a+n)$ with $c_n=-\tfrac1\pi(-1)^n\zeta(\tfrac12-n)$. By the
functional equation $|\zeta(\tfrac12-n)|\sim2(2\pi)^{-n}\pi^{-1/2}\Gamma(n+\tfrac12)$, so

$$
\left|\frac{c_{n+1}/\Gamma(\tfrac34-a+n+1)}{c_n/\Gamma(\tfrac34-a+n)}\right|
\longrightarrow\frac1{2\pi}=0.15915\ldots
\qquad(\text{measured }0.1565\text{ at }n=15),
\tag{A2.5e}
$$

because $1/\Gamma(\tfrac34-a+n)$ cancels the $n!$ growth of $\zeta(\tfrac12-n)$. Hence the
$s$-variable ladder converges for $|s|<2\pi$ — a genuine radius, not an asymptotic expansion.
Term-by-term inversion is therefore legitimate on that disk, and H1 is needed only to continue
(A2.5) outside $|s|<2\pi$. This qualifies §A2.9, item 1, for $F_2$: the $2\pi$ is the same
constant as in the $z$-variable, but it enters here as a convergence radius.

**(C5) The fractional integral** (two renderings, lines 2285–2808 and 3081–3353):

$$
F_3(u,a)=\int_0^u\frac{F_2(s,a)}{(u-s)^{3/4-a}}\,\mathrm{d}s ,
\tag{A2.6}
$$

which — this is the content of §A2.5 — collapses to

$$
F_3(u,a)=\Gamma\!\left(\tfrac14+a\right)G(u),
\tag{A2.7}
$$

with $G$ **independent of $a$**. Written out (notebook lines 3081–3353), $G$ is

$$
\begin{aligned}
G(u)=\;&-\frac{1}{\pi}\sum_{n\ge0}(-1)^n\zeta\!\left(\tfrac12-n\right)\Bigg[
\frac{u^{n}}{\Gamma(1+n)}
+\frac{u^{1+n}}{\Gamma(2+n)}\cdot\underbrace{\frac{1}{2\pi i}\int_0^\infty e^{-2\pi x}
\bigl(i\Gamma^*(-ix)+i\Gamma^*(ix)\bigr)\mathrm{d}x}_{=\,1/12} \\[1mm]
&+\frac{1}{2\pi i}\int_0^\infty e^{-2\pi x}\Bigl(
\frac{i\,e^{-iux}(-ix)^{-1-n}\bigl(\Gamma(2+n)-\Gamma(2+n,-iux)\bigr)}{\Gamma(2+n)}\Gamma^*(-ix)
+\frac{i\,e^{iux}(ix)^{-1-n}\bigl(\Gamma(2+n)-\Gamma(2+n,iux)\bigr)}{\Gamma(2+n)}\Gamma^*(ix)
\Bigr)\mathrm{d}x\Bigg]\\[1mm]
&+\frac{1}{2\pi i}\sum_{i\ge1}\frac{\zeta\!\left(\tfrac12+i\right)}{\pi}\int_0^\infty
e^{-2\pi y}\Bigl(i^{-i}e^{iuy}y^{\,i-1}\Gamma^*(iy)+(-i)^{2-i}e^{-iuy}y^{\,i-1}
\Gamma^*(-iy)\Bigr)\mathrm{d}y .
\end{aligned}
\tag{A2.8}
$$

The two renderings (A2.6) and (A2.8) are the same object; the first is the definition, the
second the post-cancellation form and the one to be used. Equation (A2.8) is the
half-zeta formula in the only sense the chain delivers: **the two families
$\zeta(\tfrac12-n)$ and $\zeta(\tfrac12+i)$ appear as coefficients of two integral ladders,
and $F_3$ is their common generating object.** It is not inverted for
$\zeta(\tfrac12+i)$; see §A2.9.

---

## A2.4 The $\beta$-integrals ("Gamma annihilation")

**Lemma A2.1.** For $\operatorname{Re}a<1$ and $a\notin\mathbb{Z}$,

$$
\int_0^s\frac{e^{iuy}\bigl(\Gamma(a)-\Gamma(a,iuy)\bigr)}{(s-u)^{a}}\,\mathrm{d}u
=\frac{\bigl(e^{isy}-1\bigr)\,\pi\,(iy)^{a-1}}{\sin(a\pi)} .
\tag{A2.9}
$$

**Lemma A2.2.** For $-\tfrac14<\operatorname{Re}a<1$,

$$
\int_0^s\frac{u^{-1/4-a}}{(s-u)^{a}}\,\mathrm{d}u
=s^{3/4-2a}\,\frac{\Gamma\!\left(\tfrac34-a\right)\Gamma(1-a)}
{\Gamma\!\left(\tfrac74-2a\right)} .
\tag{A2.10}
$$

**Lemma A2.3 (the cancellation identity).**

$$
\int_0^u s^{-1/4-a}\,(u-s)^{a-3/4}\,\mathrm{d}s
=B\!\left(\tfrac34-a,\ \tfrac14+a\right)
=\Gamma\!\left(\tfrac34-a\right)\Gamma\!\left(\tfrac14+a\right)
=\frac{\pi}{\sin\!\bigl(\pi(\tfrac14+a)\bigr)},
\qquad -\tfrac14<\operatorname{Re}a<\tfrac34 .
\tag{A2.11}
$$

*Proof.* In (A2.11) substitute $s=ut$: the integral is
$u^{0}\int_0^1t^{-1/4-a}(1-t)^{a-3/4}\mathrm{d}t$, the Beta function with parameters
$\left(\tfrac34-a,\tfrac14+a\right)$, whose sum is $1$; Euler's reflection formula gives the
last form. $\square$

All three are verified numerically: (A2.9) to $1.6\times10^{-18}$, $9.4\times10^{-11}$,
$1.5\times10^{-18}$ at the three test points of Table A2.2 (V3), (A2.10) to
$1.6\times10^{-14}$, $4.7\times10^{-7}$, $1.2\times10^{-21}$ (V4), (A2.11) to the accuracy of
the quadrature at the endpoint (V5).

**Remark (where the $a=-\tfrac14$ pole comes from).** The $\csc\bigl(\pi(\tfrac14+a)
-n\pi\bigr)$ produced by the third of these integrals *is* the $\Gamma(0)$ at
$a=-\tfrac14$; $\pi/\sin\pi(\tfrac14+a)$ has simple poles with residues $+1$ and $-1$ at
$a=-\tfrac14$ and $a=\tfrac34$ respectively, i.e. exactly at the two ends of the strip H2.
The notebook never connects the two facts; §A2.6 does.

**Remark (why $a=-\tfrac12$ is not a check).** At $a=-\tfrac12$ one has
$\operatorname{Re}(\tfrac14+a)=-\tfrac14<0$, the integrand of (A2.11) behaves as
$(u-s)^{-5/4}$, and the integral **diverges**: truncated at $u-\varepsilon$ it equals
$8.217,\ 35.557,\ 122.05,\ 395.56$ for $\varepsilon=10^{-2},10^{-4},10^{-6},10^{-8}$ `[T]`,
while $\pi/\sin\pi(\tfrac14+a)$ returns the finite continuation $-4.442882938$. The
notebook's final numerical cell (lines 3520–4200) is at $a=-\tfrac12$: it therefore tests a
**continuation identity**, not the integral. This is the single most misleading point of the
source file and is the reason §A2.8 insists on interior test values.

---

## A2.5 The Gamma cancellation

**Theorem A2.5.** Let $-\tfrac14<\operatorname{Re}a<\tfrac34$, $\operatorname{Re}u>0$, and let
$F_2$ be the ladder (rung-by-rung) reading of (A2.5) discussed in Remark A2.5.1, i.e. the term
$c_n\,s^{-1/4-a+n}/\Gamma\!\left(\tfrac34-a+n\right)$ for each ladder coefficient $c_n$
(the $c_n$ being $-\frac1\pi(-1)^n\zeta(\tfrac12-n)$ for the $n$-ladder). Then the
fractional integral (A2.6) maps each rung to

$$
\int_0^u\frac{s^{-1/4-a+n}}{(u-s)^{3/4-a}}\,\mathrm{d}s
=\Gamma\!\left(\tfrac34-a+n\right)\Gamma\!\left(\tfrac14+a\right)\frac{u^{n}}{\Gamma(1+n)} ,
\tag{A2.12}
$$

whose prefactor $\Gamma\!\left(\tfrac34-a+n\right)$ is exactly the one carried by the $n$-th
term of $F_2$; it is therefore annihilated, and all $a$-dependence of $F_3$ sits in the single
prefactor $\Gamma\!\left(\tfrac14+a\right)$:

$$
F_3(u,a)=\Gamma\!\left(\tfrac14+a\right)G(u),\qquad \partial_aG\equiv0 .
\tag{A2.13}
$$

*Proof.* By the Beta integral underlying Lemma A2.3, with $p=-\tfrac14-a+n$,
$q=a-\tfrac34$ (so $p+q+1=n$ and $q+1=\tfrac14+a$),

$$
\int_0^u s^{p}(u-s)^{q}\,\mathrm{d}s=u^{n}B\!\left(\tfrac34-a+n,\ \tfrac14+a\right)
=u^{n}\frac{\Gamma\!\left(\tfrac34-a+n\right)\Gamma\!\left(\tfrac14+a\right)}{\Gamma(1+n)} .
\tag{A2.14}
$$

Dividing by the $\Gamma\!\left(\tfrac34-a+n\right)$ carried by the $n$-th term of $F_2$
leaves $u^{n}\Gamma\!\left(\tfrac14+a\right)/\Gamma(1+n)$, independent of $a$ except for the
common prefactor. The same computation with the exponents $a-1$ and $a-7/4$ of the
$\Gamma^*$-ladder terms gives the remaining, also $a$-free, entries of (A2.8). $\square$

Three remarks.

1. **The proof needs no summation.** (A2.14) is monomial-wise and exact, so the cancellation
   is *not* affected by the Gevrey-1 divergence of the ladders: the coefficients $c_n$ are
   carried through unchanged. This is why the cancellation can be asserted while H1 remains
   unresolved.
2. **The mechanism is an exponent shift that cancels.** The $a$ in the power
   $s^{-1/4-a+n}$ and the $a$ in the kernel exponent $a-\tfrac34$ add to a constant; that is
   the same fact as $\left(\tfrac34-a\right)+\left(\tfrac14+a\right)=1$.
3. **Numerically.** Direct double quadrature of (A2.6) with $F_2$ as written gives
   $F_3(1,a)/\Gamma(\tfrac14+a)=0.509626222139$ at $a=0$ and $0.509630372714$ at $a=0.3$,
   against the compact form (A2.8) evaluated at $u=1$, $0.509630373151$: agreement
   $8.6\times10^{-10}$ `[A]`. The variant with weight $\sqrt t$ instead of $1/\sqrt t$ in the
   compact form gives $0.528267093453$, i.e. $3.6\%$ off — the notebook's $1/\sqrt t$ is the
   correct one. (The audit's double quadrature takes ~40 min; see §A2.10.)
   With the *explicit* $F_2$ of (A2.5) the same quantity is $a$-independent to twelve digits:
   $0.50963037315079$ at $a=0,\ 0.1,\ 0.3$, and $0.50963036364$ at $a=0.5$ (endpoint-limited
   by $m=2$ in the substitution below) — V14. The quadrature detail that matters is the
   substitution $u-s=ux^{m}$ with $m\ge1/(\tfrac14+a)$, which removes the endpoint algebraically;
   panel Gauss–Legendre directly in $s$ stalls at $6\%$ at $a=0$ and *looks* stable.

---

## A2.6 Corollary: $a=-\tfrac14$ is the order-zero degeneration

The notebook's only explicit "unfinished" marker is at lines 3401–3416:
`-1/4 = a -> (* For this a we have requrention … it have the same structure *)`. The
following corollary is the exact content of that remark.

**Definition A2.6 (the operator).** Put $\alpha:=a+\tfrac14$, so that $a-\tfrac34=\alpha-1$,
and define

$$
T_a f(u):=\int_0^u (u-s)^{\alpha-1}f(s)\,\mathrm{d}s
=\Gamma(\alpha)\,\bigl(I^{\alpha}f\bigr)(u),
\qquad
\bigl(I^{\alpha}f\bigr)(u)=\frac{1}{\Gamma(\alpha)}\int_0^u(u-s)^{\alpha-1}f(s)\,\mathrm{d}s ,
\tag{A2.15}
$$

the Riemann–Liouville fractional integral of order $\alpha$. $T_a$ differs from the textbook
operator by the constant $\Gamma(\alpha)$ only — and $\Gamma(\alpha)$ is precisely the
prefactor of Theorem A2.5. The strip H2 is exactly $0<\operatorname{Re}\alpha<1$, the natural
order range of one Abel–Liouville operator; $a=-\tfrac14$ is its left end, where the order
reaches $0$.

**Corollary A2.7 (the "same structure", correctly stated).** Under H2,
$F_3(u,a)=\Gamma(\alpha)G(u)$ with $G$ independent of $a$ (Theorem A2.5). Hence:

(i) everything except the prefactor — the coefficients $(-1)^n\zeta(\tfrac12-n)$, the
monomials $u^n/\Gamma(1+n)$, $u^{1+n}/(12\,\Gamma(2+n))$, the constant $\tfrac1{12}$ and the
$i$-ladder — is the same before and after the integration; equivalently, on the
*normalised* object the operator is the identity:
$T_a/\Gamma(\alpha)=\mathrm{Id}$ acting on the ladder core;

(ii) $F_3$ has a simple pole at $a=-\tfrac14$ with $u$-dependent residue $G(u)$, i.e. the
divergence there is $\Gamma(0)$ and nothing else. (This is the same pole seen in the remark
following Lemma A2.3, and in the log-divergent kernel of Proposition A2.8.)

*Proof.* (i) is Theorem A2.5. (ii) follows from $\Gamma(\alpha)=\Gamma(a+\tfrac14)$ having a
simple pole at $\alpha=0$; the residue of $F_3$ at $a=-\tfrac14$ is
$\operatorname{Res}_{\alpha=0}\Gamma(\alpha)\cdot G(u)=G(u)$. $\square$

**Proposition A2.8 (the literal fixed point is false).** Let $f$ be bounded and continuous
at $u>0$. Then

$$
\lim_{\alpha\to0^+}\bigl(I^{\alpha}f\bigr)(u)=f(u),
\tag{A2.16}
$$

so $I^{0}=\mathrm{Id}$ in the exact limit; but the equation actually suggested by the
notebook's comment,

$$
f(u)\ \overset{?}{=}\ \int_0^u\frac{f(s)}{u-s}\,\mathrm{d}s ,
\tag{A2.17}
$$

is **false** under both standard regularisations of the $1/(u-s)$ kernel. For $f\equiv1$:
a sharp cutoff $s<u(1-\delta)$ gives exactly $-\log\delta$ for every $u$, whose finite part
is $0$ (error $1$); dimensional regularisation, $(u-s)^{\varepsilon-1}$, gives
$u^{\varepsilon}/\varepsilon\to1/\varepsilon+\log u$, whose finite part is $\log u$ (errors
$0.69,0,0.69$ at $u=\tfrac12,1,2$). Only division by $\Gamma(\varepsilon)$ — i.e. the
operator $I^{\varepsilon}$ itself — returns $f$ (deviation $1.2\times10^{-13}$ at
$\varepsilon=10^{-12}$) `[O]`.

*Proof of (A2.16).* With $s=u(1-t)$,
$\bigl(I^{\alpha}f\bigr)(u)=\dfrac{u^{\alpha}}{\Gamma(\alpha)}\displaystyle\int_0^1
t^{\alpha-1}f\bigl(u(1-t)\bigr)\mathrm{d}t$. The weight
$w_\alpha(t)=u^{\alpha}t^{\alpha-1}/\Gamma(\alpha)$ has total mass
$u^{\alpha}/\Gamma(\alpha+1)\to1$, and for every fixed $\delta>0$ its mass outside
$[0,\delta]$ is $u^{\alpha}(1-\delta^{\alpha})/\Gamma(\alpha+1)\to0$; hence $w_\alpha$ is an
approximate identity concentrated at $t=0$, i.e. at $s=u$. $\square$

Thus: **a genuine identity in the limit $\alpha\to0^+$, not a self-similarity of the
integral.** The scale-invariance the author noticed is the scale-invariance of the kernel
$1/(u-s)$ — which is why the integral "looks like its own argument" — and $I^{0}=\mathrm{Id}$
is the trivial member of the semigroup $I^{\alpha}I^{\beta}=I^{\alpha+\beta}$.

**Proposition A2.9 (the Neumann series collapses to a trivial one).** Formally
$(1-\lambda T_a)^{-1}=\sum_{k\ge0}\lambda^{k}T_a^{k}$ with $T_a^{k}=\Gamma(\alpha)^{k}
I^{k\alpha}$ (semigroup), and on a monomial $u^{\beta}$

$$
\sum_{k\ge0}\lambda^{k}T_a^{k}u^{\beta}
=\Gamma(\beta+1)u^{\beta}\sum_{k\ge0}\frac{\bigl(\lambda\Gamma(\alpha)u^{\alpha}\bigr)^{k}}
{\Gamma(\beta+1+k\alpha)}
=\Gamma(\beta+1)u^{\beta}E_{1/\alpha,\beta+1}\bigl(\lambda\Gamma(\alpha)u^{\alpha}\bigr),
\tag{A2.18}
$$

the Mittag-Leffler series. As $\alpha\to0$ the ratio $\Gamma(\beta+1)/\Gamma(\beta+1+k\alpha)\to1$
for **every** $k$, so (A2.18) degenerates to the scalar geometric series
$\sum_{k\ge0}\lambda^{k}=1/(1-\lambda)$, independent of the function and of $n$; its pole at
$\lambda=1$ is the $\Gamma(0)$ of $a=-\tfrac14$ (numerically $1/(1-e^{-\sigma})=100.5008,\,
10000.500,\,1000000.5$ for $\sigma=10^{-2},10^{-4},10^{-6}$ `[O]`). No new formula for
$\zeta(\tfrac12+i)$ follows: the ladder coefficients are carried through as *data*, not
produced as output.

**Summary of §A2.6.** The $a=-\tfrac14$ step is the order-zero degeneration of one
fractional integral. The author's observation is correct as a statement about structure
($F_3$ factorises, $T_a/\Gamma(\alpha)=\mathrm{Id}$ on the core) and empty as a source of new
zeta information; the divergence at that point is $\Gamma(0)$ = the $\lambda=1$ resolvent pole
= the log-divergent $1/(u-s)$ kernel, one fact in three guises. Any genuine recursion must be
written for the normalised quantity (trivially $a$-free) or for the derivative
$\partial_aF_3=\psi(\tfrac14+a)\Gamma(\tfrac14+a)G(u)$, which *defines* $G$ rather than
constraining it.

---

## A2.7 Numerical verification

All entries are reported with the script that produced them; `dps` 20–50. Test points are
deliberately **interior** ($a=0,\ 0.3,\ \tfrac14$) or, where marked, analytic continuations —
the notebook's own checks sit at $a=-\tfrac14$ (excluded endpoint) and $a=-\tfrac12$ (outside
the strip) and are not reproduced here (§A2.4, remark after Lemma A2.3).

**Table A2.2 — test-point table.**

| id | statement | test points | measured | source |
|---|---|---|---|---|
| V1 | operator law $T_a[s^{p}](u)=u^{p+\alpha}\Gamma(p+1)\Gamma(\alpha)/\Gamma(p+1+\alpha)$ | $p\in\{0,1,\tfrac12,2,-\tfrac12\}$, $\alpha\in\{0.3,0.1,0.01\}$, $u\in\{0.5,1,2\}$ (45 cases) | worst rel. err. $3.1\times10^{-18}$ | `[T]` K4 |
| V2 | semigroup $I^{\alpha}I^{\beta}=I^{\alpha+\beta}$ | $(\alpha,\beta)=(0.3,0.2),(0.05,0.45)$, $p\in\{0,\tfrac12,2\}$ | $\le9.9\times10^{-32}$ | `[T]` K4 |
| V3 | Lemma A2.1 | $(a,y,s)=(0.3,1,1)$, $(0.6,2,0.7)$, $(0.3,1,1+0.2i)$ | $1.6\times10^{-18}$, $9.4\times10^{-11}$, $1.5\times10^{-18}$ | `[T]`/`[A]` |
| V4 | Lemma A2.2 | $(a,s)=(0.2,1)$, $(0.5,0.6)$, $(-0.1,1.3)$ | $1.6\times10^{-14}$, $4.7\times10^{-7}$, $1.2\times10^{-21}$ | `[T]`/`[A]` |
| V5 | Lemma A2.3 vs quadrature | $a=0,\ 0.3,\ 0.5,\ 0.6$, $u=1$ | $5.0\times10^{-7}$, $4.7\times10^{-12}$, $5.6\times10^{-7}$, $1.8\times10^{-4}$ (quadrature-limited at $s=u$) | `[T]`/`[A]` |
| V6 | Theorem A2.5: $F_3(1,a)/\Gamma(\tfrac14+a)$ vs compact form (A2.8) | $a=0$; $a=0.3$ | $0.509626222$; $0.509630373$ vs written $0.509630373$ $\Rightarrow 8.6\times10^{-10}$ (the $\sqrt t$ variant is $3.6\%$ off) | `[A]` E10 |
| V7 | constant $\tfrac1{12}$ (the underbraced integral of (A2.8)) | $x\in[0,30]$, $\Gamma^*$ on the imaginary axis | $0.0833333333333333328$ vs $\tfrac1{12}$: $5.7\times10^{-19}$ | `[T]` K2, `[A]` E1 |
| V8 | Coverage (A2.3) | $s=0.02$ | $8.6\times10^{-18}$; the notebook value $20.7582076449858861$ is reproduced to $1.9\times10^{-17}$ | `[T]` K6 |
| V9 | fixed-point mechanism $\Gamma(p+1)/\Gamma(p+1+\alpha)-1$ | $\alpha=10^{-12}$, $p=0..6$, $c_p=(-1)^p\zeta(\tfrac12-p)$ | $5.8\times10^{-13}$ … $-1.9\times10^{-12}$ | `[T]` K5 |
| V10 | $I^{\alpha}\to\mathrm{Id}$ by quadrature, incl. the real ladder function (A2.3) | $\alpha=10^{-12}$, $x=0.5,1,2$; three test functions and $g(s)=\pi/\sqrt s+\sum_n\zeta(\tfrac12-n)(-s)^n$ | $\max|I^{\alpha}f-f|=1.56\times10^{-12}$ (toys), $5.71\times10^{-12}$ (ladder); log–log slope $1.000$ | `[O]` S2, S2b |
| V11 | ladder coefficients agree with $\zeta(\tfrac12-n)$ | $n=0..6$ | exact by construction; values in Table A2.4 | `[T]` K3 |
| V12 | growth constants of H1 | $n\le28$; $z=5$; $y=2$ | radius $2\pi$; naive 60-term partial sum $1.4\times10^{73}$, smallest term at $n=2$; $|\zeta(\tfrac12+i)|y^{i-2}$ up to $2.6\times10^{5}$ | `[T]` K7 |
| V13 | explicit $F_2$ (A2.5) [$\gamma$-form, derived] vs the notebook's closed form, cell 8 | $a=-\tfrac14,\ 0,\ \tfrac14,\ 0.3$; $s=\tfrac12,\ 1,\ 2,\ 3$ (16 points) | $\max|$diff$|=1.3\times10^{-26}$ (absolute; values $0.117$–$0.520$) | `[T]` `ch16_F2_ILT_typeset.py` |
| V14 | the same $F_2$ pushed through the chain (A2.6): $F_3(1,a)/\Gamma(\tfrac14+a)$ | $a=0,\ 0.1,\ 0.3$; $a=0.5$ | $0.50963037315079$ (all three; $a$-independent to 12 digits, $=$ V6 anchor); $0.50963036365$ at $a=0.5$ ($-9.5\times10^{-9}$, endpoint-limited) | `[T]` `ch16_F2_ILT_chain2.py` |
| V15 | two-ladder rendering $T_1=T_{21}+T_{22}$ (Remark A2.5.1) | $a=-\tfrac14$; $s=1,2,3$; $n\le4,8,12$ and $i\le2,4,6$ rungs | $T_1-T_{21}-T_{22}=-2.54/-7.89/-18.9\times10^{-3}$ at $4/2$, $-1.40/-5.81/-12.5\times10^{-3}$ at $8/4$, $-1.72/-5.98/-12.2\times10^{-3}$ at $12/6$; plateau, while the ladder's own truncation is $\lesssim10^{-4}$ $\Rightarrow$ **not** an identity | `[T]` `ch16_F2_ILT_split.py` |
| V16 | (A2.5e) radius of the $s$-ladder | $n\le15$, $a=-\tfrac14$ | successive-coefficient ratio $0.1565$ vs $1/(2\pi)=0.15915$ | `[T]` same |

Three numerical traps, recorded so that they are not re-entered: `mp.nsum` returns **wrong**
values on $\sum_k k^{-1/2}/(1+sk)$ ($20.10$ and $20.24$ instead of $20.7582$ at $s=0.02$) —
use the $\mathrm{Li}_{1/2}$ quadrature (V8), or a long head sum with an Euler–Maclaurin tail;
a raw $y$-substitution quadrature of $I^{\alpha}$ needs the range
$y\lesssim1/\alpha$ and is unusable as $\alpha\to0$ — use the monomial law (V1) or the weight
form of Proposition A2.8; and the chain integral (A2.6) **must** be quadrated in the variable
$u-s=ux^{m}$, $m\ge1/(\tfrac14+a)$ — panel Gauss–Legendre in $s$ with clustering at $s=u$
returns $0.478$ at $a=0$ (V14 anchor $0.5096$) with the same value at 28 nodes as at 18, i.e. it
converges to the *wrong* number. Control: with $F_2=s^{-1/4-a}/\Gamma(\tfrac34-a)$ the same
routine must return exactly $1$ at $a=0$ and $0.3$ (it does, to the last digit).


---

## A2.8 Known-value checks

The chain was built to cancel $\Gamma\!\left(\tfrac34-a\right)$, not to reach particular zeta
values. The checks that *do* apply are these.

**(i) The $\beta$-factor at special $a$ (Lemma A2.3, V5).**

**Table A2.3 — special values of $\Gamma(\tfrac34-a)\Gamma(\tfrac14+a)$.**

| $a$ | $\Gamma(\tfrac34-a)\Gamma(\tfrac14+a)$ | classical constant | rel. diff. `[T]` |
|---|---|---|---|
| $0$ | $4.442882938158366247$ | $\pi\sqrt2$ | $1.8\times10^{-31}$ |
| $\tfrac14$ | $3.141592653589793239$ | $\pi$ | $0$ |
| $\tfrac12$ | $4.442882938158366247$ | $\pi\sqrt2$ | $1.8\times10^{-31}$ |
| $-\tfrac14$ | $\Gamma(1)\Gamma(0)$ | simple pole, residue $+1$ | — |
| $\tfrac34$ | $\Gamma(0)\Gamma(1)$ | simple pole, residue $-1$ | — |
| $-\tfrac12$ (outside H2) | continuation $-4.442882938$ | $-\pi\sqrt2$; the integral diverges | — |

So the two ends of the admissibility strip are simple poles, $a=\tfrac14$ is the maximum
$\pi$ of $\pi/\sin\pi(\tfrac14+a)$, and $a=0,\tfrac12$ are the symmetric points $\pi\sqrt2$.
The prefactor $\Gamma(\tfrac14+a)$ of Theorem A2.5 is $1$ at $a=\tfrac34$, $\sqrt\pi$ at
$a=\tfrac14$, $\Gamma(\tfrac14)=3.6256\ldots$ at $a=0$.

**(ii) $1/12=-\zeta(-1)$.** The isolated constant of (A2.8) is

$$
\frac{1}{2\pi i}\int_0^\infty e^{-2\pi x}\bigl(i\Gamma^*(-ix)+i\Gamma^*(ix)\bigr)\mathrm{d}x
=\frac{1}{\pi}\int_0^\infty e^{-2\pi x}\operatorname{Re}\Gamma^*(ix)\,\mathrm{d}x
=\frac{1}{12}=-\zeta(-1),
\tag{A2.19}
$$

verified to $5.7\times10^{-19}$ (V7); the notebook's own output is
$0.08333333328245009-2.8\times10^{-15}i$. This is the **only** classical zeta value that
appears exactly anywhere in the chain.

**(iii) The ladder coefficients are zeta values — as input, not output.**

**Table A2.4 — $c_n=(-1)^n\zeta(\tfrac12-n)$** `[T]`:

| $n$ | $0$ | $1$ | $2$ | $3$ |
|---|---|---|---|---|
| $c_n$ | $-1.4603545088095868129$ | $+0.2078862249773545660$ | $-0.0254852018898330359$ | $-0.0085169287778503305$ |

and $c_4=+0.0044410113354794320$, $c_5=+0.0030916692472158338$,
$c_6=-0.0026714580198992246$; the $i$-ladder starts at
$\zeta(\tfrac32)=2.61237534868548834$, $\zeta(\tfrac52)=1.34148725725091718$,
$\zeta(\tfrac72)=1.12673386731705665$. These agree with $\zeta$ trivially — they *are*
$\zeta$ — so they check the bookkeeping of the two ladders, not the derivation.

**(iv) What cannot be recovered.** $\zeta(2)=\pi^2/6$ **is not obtainable from the final closed
form**: (A2.11) is a $\beta/\Gamma$ identity and no argument in it can be specialised to
$2$. Equally, no value of $a$ turns (A2.8) into an isolated $\zeta$-value: the ladders stay
ladders. A genuine known-value check on the ladder side must be done where resummation
actually happens, i.e. at $s\to0$ / $z\to1$ in (A2.2)–(A2.3) — this is exactly what V8 does
(the identity reproduces the finite number $20.7582\ldots$ only after resumming).

---

## A2.9 Open questions and next steps

The gap audit (`t_42f63fce`) lists nine numbered gaps; the ones that matter for the next card
are these.

1. **The summation prescription is the real problem (gaps 1, 2, 3).** Both ladders are
   Gevrey-1: $\sum_n\zeta(\tfrac12-n)z^n$ has radius exactly $2\pi$, and the $i$-ladder
   converges pointwise only for $y<1$ while the integral runs to infinity (H1, V12). Every
   `=` in the notebook that touches them, and therefore (A2.2), (A2.4), (A2.5) and (A2.8)
   here, is a resummation statement whose prescription is not written down. The fix is
   bookkeeping but not cosmetic: state one global Abel/Borel operator (Chapter
   [7B](Thrash/X_Hankel_Summation_by_Parts.md) already carries the $\sigma\to0^+$ qualifier on
   the same ladder), and specify the **continued** Borel transform — plain term-by-term
   Borel-1 is not enough: the Coverage identity already fails under it from $s\approx0.2$
   (V8 note). Until this is done, (A2.8) is an asymptotic generating object, not an identity.
   *One qualification, added with (A2.5): the inverse transform itself does not need the
   prescription in closed form.* Equation (A2.5) is a single absolutely convergent integral
   (Remark A2.5.0), and its ladder reading converges as an ordinary power series for
   $|s|<2\pi$ (Remark A2.5.2, V16) — the $2\pi$ is a radius in $s$, not an asymptotic edge.
   What fails is the equality of the *ladder* rendering with (A2.5) under naive summation
   (Remark A2.5.1, V15). So the offending `=` are (A2.2) and (A2.8), plus the two-ladder form of
   $F_2$; (A2.5) as now written is not one of them.

2. **Nothing here produces $\zeta(\tfrac12+i)$ (gap 8).** The file stops one step short of its
   stated goal: the $\beta$-integral is isolated at the end but never substituted back, and no
   inversion is attempted. The structural reason is visible in (A2.8) — the zeta values are
   *coefficients* of the integral ladders, and a deformation $a$ that only rescales the
   kernel cannot turn coefficients into output. §A2.6 shows the endpoint $a=-\tfrac14$ is
   where this bookkeeping degenerates, not where it pays off. A route onward therefore has to
   act on the ladders themselves (Borel plane or Mellin–Barnes; see item 1), not on $a$.
3. **Contour and branch data for $F_2$ (gap 3).** Since $F_1^{(1)}$ has poles at $z=\pm it$
   for every $t>0$, the Laplace inversion lives in $\operatorname{Re}z>0$ with Bromwich
   $c>0$, and closing to the left is possible only *through* the ladder resummation. The
   branches used are mutually consistent (§A2.1) but nowhere stated. Both belong in the
   hypothesis block (H3, H4) — done here — and in the notebook, not done there.
4. **Editorial: two renderings of $F_3$ (gap 9).** Lines 2285–2808 and 3081–3353 give two
   full formulas for the same object with neither marked superseded; (A2.6)–(A2.8) here
   label them as definition and post-cancellation form. The notebook also has no `TextData`
   cells at all, which is why this chapter exists.
5. **The numerical checks must move inside the strip (gap 6).** Both values at which the file
   tests itself violate its own hypotheses: $a=-\tfrac14$ is the excluded endpoint (where the
   $\csc$ factor never appears, so those two plots do not touch the singularity) and
   $a=-\tfrac12$ is outside the strip, where the $\beta$-integral diverges and
   $\pi\csc$ silently supplies the continuation (§A2.4). Recommended replacement:
   $a=0$ or $a=\tfrac14$ (interior, with the exact value $B=\pi$), truncation $n\le8$,
   $i\le8$, and a printed $|T_1-(T_{21}+T_{22})|$ instead of an uncommented plot.
6. **Status of the $a=-\tfrac14$ "recursion" (gap 7).** Closed by §A2.6 as a
   structural statement, *not* as a recursion: the object has a $\Gamma(0)$ pole there, and
   the honest statements are the factorisation (A2.13) and the derivative
   $\partial_aF_3=\psi(\tfrac14+a)\Gamma(\tfrac14+a)G(u)$.

None of these affects Lemmas A2.1–A2.3 or Theorem A2.5, which are proved above and verified
independently. The analytic core of the notebook — $F_1\to F_2\to F_3$ with the
$\beta/\Gamma$ cancellation — is sound; the defect is entirely in how the two $\zeta$-ladders
are summed, and in that respect the chain has not yet been closed.

---

## A2.10 Reproduction

```text
numerics/verify_known_values.py   # [T] K1-K7 : beta special values, 1/12, ladder
                                  # coefficients, operator law, semigroup, fixed-point
                                  # multipliers, Coverage at s=0.02, ladder growth
                                  # runtime ~9 s, mpmath only, dps 30
numerics/a1_beta.py               # [T]/[A] beta integrals of Lemmas A2.1-A2.3, the
                                  # a=-1/2 divergence, the 1/12 constant (dps 20, ~1 s)
```

Two further scripts are card artifacts, not part of this repository: `verify_a_quarter.py`
(`[O]`, the operator analysis of §A2.6, dps 50, ~12 min) and `a3_f3.py` (`[A]`, the $F_3$
double quadrature behind V6, ~40 min). They are archived with tasks `t_5781e67c` and
`t_42f63fce` respectively; the outputs quoted above are from those delivered runs.

Cross-references: definition of $Y_o,Y_e$ in [Chapter 4](04_Yo_Function.md) and
[Chapter 2](02_Ye_Function.md); the half-zeta Hankel identity (A2.2) in
[Chapter 7](07_Hankel_Contour.md); the Abel qualifier on the same ladder in
[Chapter 7B](Thrash/X_Hankel_Summation_by_Parts.md); open problems in
[Chapter 13](14_Open_Problems.md).

*Source: `MainScripts/7_Cancelation.nb` @ `ae11bca`; audit, operator note and numerics as
cited in the Status block.*
