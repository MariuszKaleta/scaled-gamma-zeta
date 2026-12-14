# 11. Ye Injection: $\Gamma^*$ Back Into the Abel–Plana Formula

*Status: new chapter (2026-10-28). Verification scripts:
[`numerics/ch08A_Ye_injection_AbelPlana.wl`](numerics/ch08A_Ye_injection_AbelPlana.wl) — tests T1–T12,
all passing (§11.12) — plus Python companions `numerics/ch11_nfold_injection_check.py` (§11.14),
`numerics/ch11_Bk_verify.py` and `numerics/ch11_Bk_closedform.py` (Binet moments),
`numerics/ch11_shift_identity_check.py` (shift identity), and
`numerics/ch11_zeta_from_series_check.py` (zeta from series).*

**What this chapter is about.** [Chapter 10](10_Ye_Cancelation.md) runs the *cancellation* direction:
the scaled Gamma function $\Gamma^*$ (equivalently $Y_e$) appears twice inside an integral, the two
copies annihilate, and what survives is $\Gamma^*$-free — in the notebook route exactly the
Abel–Plana / Hermite formula for $\zeta$ (§10.9, Prop. 10.14). This chapter runs the *inverse*
direction: we refuse to cancel and ask what the Abel–Plana formula looks like when $\Gamma^*$ is
kept in **every** slot. The result is a small, closed dictionary (§11.9): the three surviving
objects are a Lambert–$W$ closed form, an exact critical-point value, and the Binet-moment ladder
that identifies $\Gamma^*$ with the $s^1$-coefficient of the zeta Abel–Plana integral.

---

## Contents

* **11.1** The classical anchor: Abel–Plana, Hermite, and what Chapter 8 proved
* **11.2** The three slots — where $\Gamma^*$ can live
* **11.3** The Ye-lifted zeta $\zeta_*$
* **11.4** Theorem 11.1 (Ye-injected Abel–Plana) and Cor. 11.2 (sub-critical form)
* **11.5** Theorem 11.3 (Lambert–$W$ closed form) and Cor. 11.3a (the $W$ cancels out)
* **11.6** Corollary 11.4 (critical point: $\zeta_*(\tfrac12)=-\tfrac23\sqrt{2\pi}$)
* **11.7** Proposition 11.5 (Binet moments: $Y_e$ = the $s^1$-coefficient of the zeta integral)
* **11.8** Proposition 11.6 (the theta lift: modularity dies logarithmically)
* **11.9** Proposition 11.7 (the Ye-lifted $F_6$ chain) and what the injection buys
* **11.10** Theorem 11.8 and Prop. 11.9: the Bose slot of §2.6.5 — the exact bracket is the printed
  one times $1-e^{-2\pi t}$ (closes OP-11.4)
* **11.11** Theorem 11.10: the Binet moments at large $k$ — $B_k=o(k!)$ superexponentially, no Nemes
  resurgence (closes OP-11.2)
* **11.12** Verification · **11.13** Open problems · **11.14** The $\mathbb{Z}$-graded injection/cancellation hierarchy
* **11.15** The reciprocal sector: signed measure of $1/\Gamma^*$, the $Y_o/Y_e$ closure, the reverse route,
  the convergent tree form of $\zeta$, and the analytic structure of $\zeta_*$

---

## 11.1 The classical anchor

**Theorem 11.0 (Abel–Plana).** *Let $f$ be analytic in $\operatorname{Re}z\ge0$, real on
$\mathbb R_{>0}$, and $f(z)=O(|z|^{-1-\delta})$ uniformly there. Then*

$$\sum_{n\ge0}f(n)=\int_0^\infty f(x)\,dx+\tfrac12f(0)+i\int_0^\infty\bigl[f(it)-f(-it)\bigr]\mathfrak B(t)\,dt,
\qquad \mathfrak B(t):=\frac{1}{e^{2\pi t}-1}. \tag{11.1}$$

With $f(x)=(1+x)^{-s}$ ($\operatorname{Re}s>1$) this is Hermite's formula for the zeta function,

$$\boxed{\;\zeta(s)=\frac{1}{s-1}+\frac12+2\int_0^\infty
\frac{(1+t^2)^{-s/2}\sin\!\bigl(s\arctan t\bigr)}{e^{2\pi t}-1}\,dt\;}\tag{11.2}$$

(equivalently $\zeta(s)=\frac1{s-1}+\frac12+i\int_0^\infty[(1+it)^{-s}-(1-it)^{-s}]\mathfrak B(t)dt$), and
with $f(x)=x^{-1/2}/(x+iu)$ it is exactly the $F_6$ identity of the notebook route — this is
Prop. 10.14 of [§10.9](10_Ye_Cancelation.md#109-analysis-of-the-f_6-chain), where the cancellation of
$\Gamma^*$ was carried out and the conclusion was recorded: *"the end formula contains no $Y_e$ at
all … (10.30) contains nothing beyond the Dirichlet-type sum $\sum n^{-1/2}/(n+iu)$."*

**The question of this chapter.** (11.2) is a formula about $\zeta$ with $\Gamma^*$ erased. What is
the formula one obtains if $\Gamma^*$ is *left in place*, i.e. what is the Abel–Plana formula for the
$\Gamma^*$-weighted zeta? And is the information that the cancellation destroys worth keeping?

---

## 11.2 The three slots — where $\Gamma^*$ can live

Formula (11.2) has exactly three places where a Ye-type weight can be inserted:

| slot | classical entry | Ye insertion | result |
|---|---|---|---|
| **B** Bose | $\mathfrak B(t)=\dfrac1{e^{2\pi t}-1}$ | $\mathfrak B(t)=e^{-2\pi t}\Gamma^*(it)\Gamma^*(-it)$ | *already* Ye — level (i) |
| **S** summand | $n^{-s}$ | $n^{-s}Y_e(-1/n)=n^{-s}/\Gamma^*(n)$ | level (ii): $\zeta_*$ |
| **K** kernel | $(1+x)^{-s}$ | $(1+x)^{-s}Y_e(-1/(1+x))$ | level (iii): Theorems 11.1/11.3 |

**Level (i) — the Bose slot is a Ye bilinear (Prop. [2.22](02_Ye_Function.md#29-reflection-lambert-and-polylogarithm-identities)).**
For $y>0$,

$$\mathfrak B(y)=e^{-2\pi y}\Gamma^*(iy)\Gamma^*(-iy)
=e^{-2\pi y}\,Y_e\!\Bigl(\frac{1}{iy}\Bigr)Y_e\!\Bigl(-\frac{1}{iy}\Bigr),\qquad y>0, \tag{11.3}$$

*using the dictionary $\Gamma^*(w)=Y_e(1/w)$ of [Definition 2.12](02_Ye_Function.md#261-the-scaled-gamma-function-gammaz).*

**Remark 11.2.1 (where the normalization law may and may not be used).** The two factors in (11.3)
are $Y_e(w)$ and $Y_e(-w)$ at $w=1/(iy)=-i/y$, so a *literal* application of the normalization law
$Y_e(z)Y_e(-z)=1$ of [Thm 2.6](02_Ye_Function.md#25-functional-relations) would give
$\mathfrak B(y)=e^{-2\pi y}$ — which is *false*, by the factor $1/(1-e^{-2\pi y})$. The exact
statement is Prop. 2.22 (verified there to $6\cdot10^{-26}$):

$$e^{-2\pi y}\Gamma^*(iy)\Gamma^*(-iy)=\frac{1}{e^{2\pi y}-1},\qquad\text{i.e.}\qquad
\Gamma^*(iy)\Gamma^*(-iy)=\frac{1}{1-e^{-2\pi y}}\ne1 .$$

So Thm 2.6 is a statement about the *real* ray (it is quoted in the form $1/Y_e(z)=Y_e(-z)$ in
[Prop. 2.21](02_Ye_Function.md#29-reflection-lambert-and-polylogarithm-identities), for $z>0$; its own
proof manipulates the asymptotic series, cf. [Remark 1.5a](01_Introduction.md#12-the-coefficient-sequence-cn)),
and it must **not** be continued to the imaginary axis. Two consequences matter below. First, the Bose
slot is precisely the place where a naive use of the normalization law would inject an error of order
$e^{-2\pi y}$, so the cancellation of [Chapter 10](10_Ye_Cancelation.md) has to use the exact Bose
identity — and it does. Second, every statement in this chapter is formulated with the exact values
$1/\Gamma^*(n)=\sqrt{2\pi}n^{n+1/2}e^{-n}/n!$ (as in (11.5)); nothing here relies on a formal series.

So $\Gamma^*$ does not have to be "injected" into (11.2) at all — it is *already there*, in the Bose
factor, and the cancellation of Chapter 8 is precisely the use of $e^{-2\pi y}\Gamma^*(iy)\Gamma^*(-iy)=1/(e^{2\pi y}-1)$
to trade the Ye pair for an elementary exponential. Written with the Ye pair kept:

$$\zeta(s)=\frac1{s-1}+\frac12-2\int_0^\infty\operatorname{Im}\bigl[(1+it)^{-s}\bigr]\,
e^{-2\pi t}\Gamma^*(it)\Gamma^*(-it)\,dt . \tag{11.4}$$

This is the literal answer to *"where does $Y_e$ sit inside the Abel–Plana formula for $\zeta$?"* —
in the Bose weight, nowhere else. Everything below is what happens if one also twists the summand
and the kernel.

---

## 11.3 The Ye-lifted zeta

**Definition (the Ye-lifted zeta $\zeta_*$).** For $\operatorname{Re}s>1$,

$$\zeta_*(s):=\sum_{n\ge1}n^{-s}\,Y_e\!\Bigl(-\frac1n\Bigr)=\sum_{n\ge1}\frac{n^{-s}}{\Gamma^*(n)}
=\zeta(s)+R(s),\qquad R(s):=\sum_{n\ge1}n^{-s}\Bigl(\frac{1}{\Gamma^*(n)}-1\Bigr). \tag{11.5}$$

> The canonical full treatment (tree form ZS.1, master-action form ZS.2, Hadamard/zero law) is
> [**Chapter 12 (§1)**](12_Zeta_Star.md#1-definition-and-equivalent-forms).

$R$ is the **$\Gamma^*$-remainder** of [Chapter 8C](Thrash/08C_Ramanujan_Mellin_Route.md)
(§§8C.5–8C.7f): since $1/\Gamma^*(n)=1-\frac{1}{12n}+\frac{1}{288n^2}+O(n^{-3})$, $R(s)$ converges
absolutely for $\operatorname{Re}s>0$. Splitting off the two leading Stirling terms,

$$R(s)=-\frac{1}{12}\zeta(s+1)+\frac{1}{288}\zeta(s+2)
+\sum_{n\ge1}n^{-s}\Bigl(\frac1{\Gamma^*(n)}-1+\frac{1}{12n}-\frac{1}{288n^2}\Bigr), \tag{11.5'}$$

where the last sum is absolutely convergent for $\operatorname{Re}s>-1$. Hence

> $\zeta_*$ is meromorphic in $\operatorname{Re}s>-1$, with the pole $s=1$ (residue $1$, inherited from
> $\zeta$) and a **new simple pole at $s=0$** with residue $-\frac{1}{12}$, produced by the term
> $\zeta(s+1)$ in (11.5'). Explicitly
> $$\zeta_*(s)=-\frac{1}{12s}-\Bigl(\frac12+c_\psi+\frac{\gamma}{24}\Bigr)+O(s),\qquad s\to0,
> \tag{11.5''}$$
> with $c_\psi=0.0158421629\ldots$ the theta defect of (11.17).

The lift therefore *keeps* the pole at $s=1$ (it must: $1/\Gamma^*(n)\to1$) and *creates* a pole at
$s=0$, where the first Stirling coefficient $b_1=-\frac1{12}$ appears as a **residue**. That single
fact is the whole content of §11.8: fed through $\Gamma(\tfrac s2)\sim2/s$ it produces the double pole
of $F_*$, the logarithm in $\vartheta_*$, and the absence of a functional equation.

---

## 11.4 The Ye-injected Abel–Plana formula

**Theorem 11.1 (Ye-injected Abel–Plana).** *For $\operatorname{Re}s>1$,*

$$\boxed{\;\zeta_*(s)=\int_0^\infty\frac{Y_e\!\bigl(-\tfrac{1}{1+x}\bigr)}{(1+x)^{s}}\,dx
+\frac12\,Y_e(-1)
+i\int_0^\infty\frac{(1+it)^{-s}Y_e\!\bigl(-\tfrac{1}{1+it}\bigr)
-(1-it)^{-s}Y_e\!\bigl(-\tfrac{1}{1-it}\bigr)}{e^{2\pi t}-1}\,dt\;}\tag{11.6}$$

*with $Y_e(-1)=1/\Gamma^*(1)=\sqrt{2\pi}/e$. Every factor in the integrands is an explicit Ye
object; setting $\Gamma^*\equiv1$ (i.e. $Y_e(-1/z)\to1$) collapses (11.6) term by term to Hermite's
formula (11.2).*

*Proof.* Apply (11.1) to $f(x)=(1+x)^{-s}Y_e(-1/(1+x))=(1+x)^{-s}/\Gamma^*(1+x)$. Since $1/\Gamma^*$
is entire, $f$ is analytic in $\operatorname{Re}x\ge0$ and real on $\mathbb R_{>0}$, with
$|f(x)|=O(|x|^{-\operatorname{Re}s})=O(|x|^{-1-\delta})$. Moreover $f(n)=n^{-s}/\Gamma^*(n)$ for
$n\ge1$, so $\sum_{n\ge0}f(n)=\zeta_*(s)$, and (11.1) gives (11.6). $\square$

**Corollary 11.2 (sub-critical form).** *For $\operatorname{Re}s>0$, $s\ne1$,*

$$R(s)=\int_0^\infty\frac{\tfrac{1}{\Gamma^*(1+x)}-1}{(1+x)^{s}}\,dx
+\frac12\Bigl(\tfrac1{\Gamma^*(1)}-1\Bigr)
+i\int_0^\infty\frac{(1+it)^{-s}\bigl(\tfrac1{\Gamma^*(1+it)}-1\bigr)
-(1-it)^{-s}\bigl(\tfrac1{\Gamma^*(1-it)}-1\bigr)}{e^{2\pi t}-1}\,dt , \tag{11.7}$$

*and $\zeta(s)=\zeta_*(s)-R(s)$.*

*Proof.* Same with $f(x)=(1+x)^{-s}\bigl(1/\Gamma^*(1+x)-1\bigr)$, now
$f(x)=O(|x|^{-\operatorname{Re}s-1})$, so the Abel–Plana hypotheses hold for $\operatorname{Re}s>0$. $\square$

The point of (11.7) is quantitative: the *un-twisted* formula (11.6) needs
$\operatorname{Re}s>1$ (the integral $\int^\infty$ of $(1+x)^{-\sigma}$ must converge), while the
*twisted remainder* (11.7) is valid one full unit lower, $\operatorname{Re}s>0$. The Ye twist buys
exactly the strip $0<\operatorname{Re}s\le1$ that the Abel–Plana kernel of $\zeta$ itself cannot
reach — the same strip whose failure was recorded for the untwisted route in
[Prop. 10.14b](10_Ye_Cancelation.md#109-analysis-of-the-f_6-chain).

---

## 11.5 The Lambert–$W$ closed form

**Theorem 11.3.** *For $\operatorname{Re}s>1$,*

$$\boxed{\;\zeta_*(s)=\frac{\sqrt{2\pi}}{\Gamma\bigl(s-\tfrac12\bigr)}
\int_0^\infty t^{\,s-\frac32}\Bigl[\frac{1}{1+W(-e^{-1-t})}-1\Bigr]dt
=-\frac{\sqrt{2\pi}}{\Gamma\bigl(s-\tfrac12\bigr)}
\int_0^\infty t^{\,s-\frac32}\frac{W(-e^{-1-t})}{1+W(-e^{-1-t})}\,dt\;}\tag{11.8}$$

*with the principal branch of $W=W_0$, so that $W(-e^{-1-t})\in(-1,0)$ for $t>0$.*

*Proof.* By $1/\Gamma^*(n)=\sqrt{2\pi}\,n^{n+1/2}e^{-n}/n!$ and
$n^{-(s-1/2)}=\Gamma(s-\tfrac12)^{-1}\int_0^\infty t^{s-3/2}e^{-nt}dt$,

$$\zeta_*(s)=\sqrt{2\pi}\sum_{n\ge1}\frac{n^{\,n+\frac12-s}e^{-n}}{n!}
=\frac{\sqrt{2\pi}}{\Gamma(s-\frac12)}\int_0^\infty t^{s-\frac32}\sum_{n\ge1}\frac{n^n}{n!}\bigl(e^{-1-t}\bigr)^n\,dt .$$

For $t>0$ one has $e^{-1-t}<e^{-1}$, so the tree-function identity
$\sum_{n\ge1}\frac{n^n}{n!}u^n=\frac{1}{1+W(-u)}-1$ (valid for $|u|<1/e$, $T=-W(-u)$ solving
$T=ue^{T}$) applies under the integral, and the dominated-convergence justification is
$\sum_n\frac{n^n}{n!}e^{-n(1+\epsilon)}<\infty$. $\square$

**Corollary 11.3a (the Lambert function cancels out).** *For $\operatorname{Re}s>1$,*

$$\boxed{\;\zeta_*(s)=\frac{\sqrt{2\pi}}{\Gamma\bigl(s-\tfrac12\bigr)}
\int_0^1\Bigl[-w-\log(1-w)\Bigr]^{\,s-\frac32}\,dw
=\frac{\sqrt{2\pi}}{\Gamma\bigl(s-\tfrac12\bigr)}
\int_0^\infty\bigl[x-1+e^{-x}\bigr]^{\,s-\frac32}e^{-x}\,dx\;}\tag{11.8'}$$

*The first integrand is elementary: $-w-\log(1-w)=\sum_{k\ge2}\frac{w^k}{k}$, so*

$$\zeta_*(s)=\frac{\sqrt{2\pi}}{\Gamma\bigl(s-\tfrac12\bigr)}
\int_0^1\Bigl(\sum_{k\ge2}\frac{w^k}{k}\Bigr)^{s-\frac32}dw . \tag{11.8''}$$

*Proof.* Put $u=T e^{-T}$ in (11.8), i.e. $T=-W(-e^{-1-t})$, $T\in(0,1)$ for $t>0$ (and $T\to1$ as
$t\to0^+$, $T\to0$ as $t\to\infty$). Then $u=e^{-1-t}$, so $t=-1-\log u=T-1-\log T$,
$dt=\frac{T-1}{T}dT$, $\frac{1}{1+W(-u)}-1=\frac{1}{1-T}-1=\frac{T}{1-T}$, and the two elementary
factors cancel:

$$\int_0^\infty t^{s-\frac32}\Bigl[\tfrac{1}{1+W(-e^{-1-t})}-1\Bigr]dt
=\int_{T=1}^{0}t^{s-\frac32}\,\frac{T}{1-T}\cdot\frac{T-1}{T}\,dT
=\int_0^1\bigl(T-1-\log T\bigr)^{s-\frac32}dT .$$

Finally $w=1-T$ gives $-w-\log(1-w)$, and $1-w=e^{-x}$ gives $x-1+e^{-x}$. $\square$

**Remark 11.3.1 (relation to Prop. [2.23](02_Ye_Function.md#29-reflection-lambert-and-polylogarithm-identities)).**
Prop. 2.23 is the *discrete* Lambert collapse
$\sum_k k^{-1/2}x^k/\Gamma^*(k)=-\sqrt{2\pi}\,W(-x/e)/(1+W(-x/e))$, where the variable enters as
$x^k$. Theorem 11.3 is the *Mellin* version: the $x^n$ weight is replaced by $n^{-s}$, and the
Mellin integral $\int_0^\infty t^{s-3/2}e^{-nt}dt$ turns the discrete collapse into a single
$W$-integral. Both are the same combinatorial identity $\sum n^n u^n/n!=1/(1-T)-1$.

**Remark 11.3.2 (domain).** (11.8) and (11.8') need $\operatorname{Re}s>1$ — exactly the convergence
half-plane of the Dirichlet series, because $t^{\,s-2}$ must be integrable at $t=0$ (the bracket is
$\sim(2t)^{-1/2}$ there, resp. $[-w-\log(1-w)]^{s-3/2}\sim(w^2/2)^{s-3/2}$). The continuation below
$\operatorname{Re}s=1$ is provided by the twisted Abel–Plana form (11.7), not by (11.8): the Lambert
form does *not* by itself cross the pole.

**Remark 11.3.3 (why (11.8') is the numerically stable form).** Near $t=0$ one has
$\frac{1}{1+W(-e^{-1-t})}-1\sim\sqrt{2t}$, but $1+W$ is a difference of two numbers both
$\approx1$ there ($W(-1/e)=-1$), so the $W$-form loses digits precisely where the integrand is
largest. In (11.8') nothing cancels: the weight is evaluated as $-w-\log(1-w)$ directly. Both forms
are verified in T1; it is (11.8') that reaches $10^{-13}$ in machine-assisted arithmetic.

---

## 11.6 The critical point: the injection annihilates $\zeta(\tfrac12)$

**Corollary 11.4.** *In the Abel sense (equivalently: for the analytic continuation of $\zeta_*$ to
$\operatorname{Re}s>0$),*

$$\boxed{\;\zeta_*\bigl(\tfrac12\bigr)=\sum_{n\ge1}{}^{*}\,\frac{n^{-1/2}}{\Gamma^*(n)}
=\zeta\bigl(\tfrac12\bigr)+R\bigl(\tfrac12\bigr)=-\frac{2}{3}\sqrt{2\pi}=-1.671085516\ldots\;}\tag{11.9}$$

*Proof.* Prop. [2.25](02_Ye_Function.md#29-reflection-lambert-and-polylogarithm-identities) states
$\sum_{k\ge1}k^{-1/2}\bigl(1/\Gamma^*(k)-1\bigr)=-\zeta(\tfrac12)-\tfrac23\sqrt{2\pi}$, i.e.
$R(\tfrac12)=-\zeta(\tfrac12)-\tfrac23\sqrt{2\pi}$; add $\zeta(\tfrac12)$. $\square$

This is the cleanest single statement of the chapter: **at the centre of the critical strip the
$\Gamma^*$ weight absorbs $\zeta(\tfrac12)$ exactly.** No zeta value is left over; the value is the
pure constant $-\tfrac23\sqrt{2\pi}$.

Equivalently, (11.9) is the $x\to1^-$ boundary value of Prop. 2.23 with the divergence
$\sqrt{\pi/(1-x)}$ subtracted (finite part), which is precisely why (11.8) diverges at $s=\tfrac12$
(the $t^{\,s-2}$ singularity becomes $t^{-3/2}$): the Lambert form has to be regularised at the
critical point, and its finite part is $-\tfrac23\sqrt{2\pi}$.

**Remark 11.4.1 (the full half-integer lattice — the triple unification $E\leftrightarrow\zeta_*\leftrightarrow C[\text{odd}]$).**
Corollary 11.4 is the single point $m=1$ of a lattice that runs in *both* directions, and whose two
branches are the two faces of one tree object $T=-\!W(-x)$. Along the convergent (`upper`) branch the
values are the rational tree moments $M_m$ of [Prop. 8.6.4](08_Product_Formula_F.md#86-product-representations); along the
analytically-continued (`lower`) branch they are the **odd Nemes coefficients** $C[2m-1]$:

$$
\zeta_*(3/2+m)=\sqrt{2\pi}\,M_m,\qquad M_m=\sum_{n\ge1}\frac{n^{n-1-m}e^{-n}}{n!}\in\mathbb Q ,
\tag{11.9a}
$$

$$
\boxed{\;\zeta_*(3/2-m)=\sqrt{2\pi}\,(-1)^m\,(m-1)!\,2^{m-1}\,C[2m-1]\;}\qquad (m\ge1),
\tag{11.9b}
$$

($m=1$ is exactly (11.9), since $2^{0}\cdot0!\cdot C[1]=C[1]=\tfrac23$). The two branches meet through the
spectral function $E(s)$ of [Remark 8.7.3](08_Product_Formula_F.md#87-mellin-transform-and-the-möbius-lift): by the (convergent)
Lambert form (11.8) with $t\mapsto 1/u$, the lower branch is equivalently

$$
E(m)=\tfrac{2}{\sqrt{2\pi}}\,\zeta_*\bigl(\tfrac32-m\bigr)=(-1)^m\,(m-1)!\,2^m\,C[2m-1]
=-\Gamma(m)\,\operatorname*{Res}_{u=0}\bigl(u+\log(1-u)\bigr)^{-m}\qquad (m\ge2),
\tag{11.9c}
$$

with the single exception $m=1$ (arc at infinity: $E(1)=-\tfrac13=1-2C[1]$). Equation (11.9c) is the
stated **triple unification**: the *same* number is (i) the $\Gamma^*$-weighted zeta value
$\tfrac{2}{\sqrt{2\pi}}\zeta_*(\tfrac32-m)$, (ii) the rational moment $E(m)$, and (iii) the odd Nemes
coefficient $C[2m-1]$ — and all three are a residue at the parabolic branch point $u=0$ of
$u+\log(1-u)$. It is the convergent completion of the divergent Key Identity
[Theorem 6.3](06_Zeta_Connections.md): summing (11.9c) over $m$ with the Stirling subtractions of
(11.5') returns $\zeta(\tfrac32-m)$ and $\zeta(\tfrac32+m)$ as finite objects, with the
transcendental zeta value carried entirely by the $\Gamma^*$-remainder $R$ and the two endpoints
$\sqrt{2\pi}M_m$, $C[2m-1]$.

**Transposition (the descending half-zeta ladder).** Solving (11.9b) for $C[2m-1]$ and substituting the
half-zeta ladder $\zeta_*(s)=\sum_{k\ge0}(-1)^k\gamma_k\,\zeta(s+k)$ — weights
$\gamma_k=C[2k](2k-1)!!$, the *even* Stirling coefficients of $\Gamma^*$ — on the left returns,
*verbatim*, the formal Gevrey-$1$ descending ladder
$$
C[2m-1]=\frac{(-1)^m}{\sqrt{2\pi}\,2^{m-1}(m-1)!}\sum_{k\ge0}(-1)^k\,\gamma_k\,\zeta\bigl(\tfrac32+k-m\bigr)
\qquad(m\ge2),
$$
the object of Remark `rem:halfzeta` (monograph Part I, `eq:halfzetaC`). The convergent triple (11.9c) is
thereby **inverted** into a divergent ladder read through the *even* coefficients, sign $(-1)^{k+m}$,
optimal truncation at $k\approx2\pi$.

**Priority note (2026-11-15; updated 2026-11-16).** The residue identity $[u^{-1}](u+\log(1-u))^{-m}=-2^mC[2m-1]$ is
Nemes's odd-sector coefficient formula restated: since $u+\log(1-u)=-h(-u)$ with $h(t)=e^t-t-1$
(the Boyd kernel), it is the $n=2m-1$ case of the coefficient-as-residue representation underlying
Boyd (1994, [Ref. 15](15_References.md#supplementary-references)) and Nemes (2016, [Ref. 2](15_References.md#primary-references));
the equivalence $E(m)\leftrightarrow C[2m-1]$ is therefore a repackaging of a known identity, not a new
one — see also the parallel note in [Remark 8.7.4](08_Product_Formula_F.md#87-mellin-transform-and-the-möbius-lift). Moreover the **integer sequence
$E(m)$ itself is classical**: $E(1)=-\tfrac13=\psi_0$ and $E(m)=-2\psi_{m-1}$ for $m\ge2$ are the Ramanujan
Entry-48 coefficients $\psi_r=(-1)^{r+1}\rho_r$ (O'Sullivan [Ref. 21](15_References.md#supplementary-references),
Thm 1.1, and [Ref. 22](15_References.md#supplementary-references); numerators OEIS A260306, denominators A065973;
Berndt, *Notebooks II*, Entry 48, p. 181). So the *triple* $E(m)\leftrightarrow\zeta_*\leftrightarrow C[2m-1]$
binds **two** known sequences (Ramanujan's and Nemes's), and the only transport not yet cross-checked is the
$\zeta_*$-lattice side (11.9b)--(11.9c) against the incomplete-Gamma/$\zeta$ literature
([Ref. 18](15_References.md#supplementary-references), [Ref. 19](15_References.md#supplementary-references)).

*Source: `numerics/ch11_zeta_star_lattice.py` (upper branch to $10^{-39}\ldots10^{-56}$, lower to
$10^{-30}\ldots10^{-41}$), `numerics/ch13_Codd_continuation_2026-11-13.py`, and the residue identity
$[u^{-1}](u+\log(1-u))^{-m}=-2^m C[2m-1]$ (exact, sympy).*

**Erratum (2026-11-18/19; order/type of $\Phi$).** The earlier qualifications of $\Phi$ as an *entire*
function of order $1$ and *type* $\pi/2$ (cf. `numerics/ch13_E_complex_2026-11-15.py` §6,
 §0), and as *entire of order $1$ and maximal type*
(`numerics/ch13_E_residues_2026-11-15.py` §3), are **withdrawn**. Correctly, $\Phi(s)=2\pi i\,E(s)/\Gamma(s)$ is
**meromorphic** (not entire), holomorphic on $\operatorname{Re}s>0$, with a pole of **order $n$** at $s=-n$
($n\ge1$, leading coefficient $-2\pi i\, n!$) and $\Phi(0)=-2\pi i$; it is of order $2$ / genus $2$, with
constants $q_1=\Phi'(0)/\Phi(0)=-1$ and $q_2=0.202896441205802488\ldots$. Consequently $E=\Gamma\Phi/(2\pi i)$
is meromorphic with poles of order $n{+}1$ at $s=-n$ (not simple poles); the growth read earlier as
"maximal type" is now stated as meromorphicity of order $2$ rather than a radial type.

*Source: `numerics/ch13_E_Laurent_tower_2026-11-18.py`, `numerics/ch13_Laurent_tower_closedform_2026-11-19.py` (see also
Remark ZS.3 of `12_Zeta_Star.md`, the "Laurent tower" home).*

**Remark 11.4.2 (the first-derivative level: $E'(m)$ and $\zeta_*'(\tfrac32\pm m)$, and the tree-log constants $J_m$).**
The next (`first-derivative`) level of the triple unification is the natural Stieltjes/Glaisher analogue. Writing
$w(t)=W_0(e^{t-1})/(1+W_0(e^{t-1}))$ for the Lambert tree weight (so $t=1+u+\log u$, $w\,dt=du$), differentiating the
all-master form $E(s)=\tfrac{\Gamma(s)}{2\pi i}\Phi(s)$ at $s=m$ gives

$$
E'(m)=\bigl(H_{m-1}-\gamma\bigr)E(m)\;-\;\frac{(m-1)!}{\pi}\,J_m ,
\qquad
J_m=\int_{-\infty}^{\infty}\operatorname{Im}\!\Big[\frac{\log(t+i\pi)}{(t+i\pi)^m}\Big]w(t)\,dt ,
\tag{11.9d}
$$

with $H_{m-1}$ the harmonic number and $\psi(m)=H_{m-1}-\gamma$. (Equivalently $\Phi'(m)=-2iJ_m$.) Cross-checks: the
no-log integral $J_m^{(0)}=\int\operatorname{Im}[(t+i\pi)^{-m}]w\,dt$ satisfies $J_m^{(0)}=\pi E(m)/(m-1)!$ to
$10^{-59}\ldots10^{-63}$, and (11.9d) reproduces the central difference of the master form itself to
$10^{-11}\ldots10^{-14}$ ($m=1..6$).

**Values.** $E'(1)=+0.64321154726958652037$, $E'(2)=+0.10301596479990343820$, $E'(3)=+0.02256492838504032463$,
$E'(4)=+0.00073955973366891905$ (with $J_1=-1.4162498408090558777$, $J_2=-0.40234330406662299019$,
$J_3=-0.04362554150836421796$, $J_4=+0.00208736514117902439$); exact rationals used $E(5)=17984/12629925$,
$E(6)=-668288/492567075$, $E(7)=-1397504/1477701225$.

**The Glaisher anchor is displaced (`[negatywne]`, decisive).** The natural "Glaisher-analogue anchor" question —
does $E'(1)$ introduce $\log(2\pi)$ the way $\zeta'(0)=-\tfrac12\log(2\pi)$ and $\zeta'(-1)=\tfrac1{12}-\log A$ do for
the zeta side — has answer **no**: $E'(1)-\tfrac\gamma3=-\tfrac{J_1}{\pi}=0.450806325635742\ldots$ returns *no* PSLQ
relation against $\{\log2,\log\pi,\log(2\pi),\log A\}$ (positive controls $\zeta'(0),\zeta'(-1),\gamma+3\log2$ all
resolved correctly). $E'(1)$ is the boundary of a **tree-log** genus, $J_1$, playing the role $\zeta'(0)$ plays for
zeta but with the tree weight $w$ in place of the Bose weight $\mathfrak B$. The classical Glaisher content
($\log A$, $\tfrac12\log(2\pi)$, $\gamma$, $\zeta(2k+1)$) *does* enter $\zeta_*'(\tfrac32-m)$ for $m\ge2$, but through
the **negative** half-integer $\zeta'(-\tfrac12),\zeta'(-\tfrac32),\dots$ of the finite-$J$ recombination
$\zeta_*'(s)=\sum_{j=0}^J r_j\zeta'(s+j)-\sum_n n^{-s}\log n\,(\Gamma^*(n)^{-1}-\sum_{j=0}^J r_jn^{-j})$ — not through
$E'(m)$ itself.

**Bridge to $\zeta_*'$.** Since $E(s)$ and $\tfrac{2}{\sqrt{2\pi}}\zeta_*(\tfrac32-s)$ agree only at the integers
(their pole sets are disjoint: $E$ has $\Gamma(s)$-poles at $0,-1,-2,\dots$; $\zeta_*(\tfrac32-s)$ has poles at
$s=\tfrac12,\tfrac32,\dots$), the naive proportionality $E'(m)\leftrightarrow-\tfrac{2}{\sqrt{2\pi}}\zeta_*'(\tfrac32-m)$
is **false** by $O(1)$: the correct bridge is
$\zeta_*'(\tfrac32-m)=-\sqrt{2\pi}\bigl(E'(m)+I'(m)\bigr)$ with
$I'(m)=[\mathrm{reg}]\int_0^\infty x^{m-1}\log x/\Gamma^*(x)\,dx$ (the regularised $\sum-\int$ discrepancy); note the bare
$\int_0^\infty x^{m-1}\log x/\Gamma^*(x)\,dx$ diverges for every $m\ge1$ ($\varphi_m\sim x^{m-3/2}/\sqrt{2\pi}$), so $E'(m)$
is never evaluated as a raw $\sum-\int$.

**Classification (`[negatywne]`).** PSLQ (stability sweep $30$–$60$ dps, `maxcoeff`$=10^{10}$, positive controls
validated) returns **no relation at all** for $E'(m)$ and $J_m$ ($m\ge2$) against
$\mathbb Q[\gamma,\log2,\log\pi,\log(2\pi),\log A,\{\zeta(2k+1)\},\{\zeta'(\pm n/2)\},\{\Xi_k\}]$: the $J_m$ are
Lambert-**tree-log** constants — the first-derivative twins of the Bose constants $\Xi_k$ (which are log/arctan moments
of $\mathfrak B=1/(e^{2\pi t}-1)$, while $J_m$ are log-moments of $w=W_0/(1+W_0)$), the *same* substitution
$u=W(e^{x-1})$ that separates the even/odd sectors. The transcendence degree of $\{J_m\}$ and any closed form in
elementary/$\zeta'$ objects remain `[otwarte]`.

*Source: `numerics/ch13_Eprime_2026-11-17.py`,
`numerics/ch13_Eprime_classify_2026-11-17.py`.*

**Remark 11.4.3 (the Hurwitz–Bernstein two-parameter deformation $\zeta_*(s,a)=\sum_{n\ge0}(n+a)^{-s}/\Gamma^*(n+a)$).**
The two-parameter object $\zeta_*(s,a)$ ($a>0$; $\zeta_*(s,1)=\zeta_*(s)$) was attacked with five claims, of which two
are genuine theorems and three are clean negatives (`numerics/ch13_Hurwitz_zst_2026-11-17.py`).

- **(B1) Difference equation `[twierdzenie]`.** Telescoping exactly as for the classical
  $\zeta(s,a)-\zeta(s,a+1)=a^{-s}$ (the $\Gamma^*$ factor sits on the $n=0$ term only):
  $$\zeta_*(s,a)-\zeta_*(s,a+1)=\frac{a^{-s}}{\Gamma^*(a)}=\frac1{\sqrt{2\pi}}\,a^{\frac12-s}Y_e(a).$$
  Certified to $10^{-28}$–$10^{-35}$.
- **(B2) The zero-mode is the spectral function $E$ `[twierdzenie]` (index/factor right, averaging endpoint corrected).**
  Writing $\varphi_{3/2-s}(x)=x^{-s}/(\sqrt{2\pi}\,\Gamma^*(x))$, and using
  $\int_0^1\zeta_*(s,a)\,da=\sum_{n\ge0}\int_n^{n+1}x^{-s}/\Gamma^*(x)\,dx=\int_0^\infty x^{-s}/\Gamma^*(x)\,dx$
  (full period, **not** $\int_1^\infty$):
  $$\sqrt{2\pi}\,E\bigl(\tfrac32-s\bigr)=\zeta_*(s)-\int_0^\infty\frac{x^{-s}}{\Gamma^*(x)}\,dx
  =\zeta_*(s,1)-\int_0^1\zeta_*(s,a)\,da,$$
  literal and convergent for $1<\operatorname{Re}s<\tfrac32$ (certified $10^{-19}$–$10^{-22}$).
- **(B3) The "Fourier modes $=J(t)$" claim `[negatywne]`, but the coefficient structure is `[twierdzenie]`.** The $k$-th
  Fourier coefficient of $a\mapsto\zeta_*(s,a)$ is $c_k(s)=\int_0^\infty x^{-s}\Gamma^*(x)^{-1}e^{-2\pi ikx}\,dx$ —
  a Fourier transform **in $x$** (the $\Gamma^*$-weighted Hurwitz functional-equation analogue, no longer a pure power
  in $k$). The $J(t)$-wall object is a Fourier transform **in $\log r$** ($J(t)=\int_0^\infty r^{-5/4}\Gamma^*(r)^{-1}e^{it\log r}dr
  =\mathcal M[1/\Gamma^*](\tfrac14+it)$); the two cannot coincide (linear vs logarithmic phase).
- **(B4) The $s{=}\tfrac12$ "Bose/Lerch collapse" `[negatywne]` as stated; the true collapse is Lambert.** Writing
  $Y_e=\sqrt{2\pi x}/\Gamma^*$ as a *Laplace* transform of $\rho_{\rm even}$ is a category error ($\rho_{\rm even}$ **is** the
  Laplace transform of the Bernstein measure; $\sqrt{2\pi/x}\,\Gamma^*$ is its *Stieltjes* transform; $Y_e$ is neither).
  The genuine $s{=}\tfrac12$ collapse is the Lambert/tree identity $\sum_k k^{-1/2}x^k/\Gamma^*(k)=-\sqrt{2\pi}\,W(-x/e)/(1+W(-x/e))$,
  giving $\zeta_*(\tfrac12)=-\tfrac23\sqrt{2\pi}$ (Thm 11.3 / Prop. 2.23) — never a Bose/Lerch geometric series.
- **(B5) No functional equation `[negatywne]` (clean).** From $1/\Gamma^*(x)=\sum_{k\ge0}c_kx^{-k}$
  ($c=(1,-\tfrac1{12},\tfrac1{288},\tfrac{139}{51840},\dots)$),
  $\zeta_*(s,a)=\sum_k c_k\,\zeta(s+k,a)$ is meromorphic with **simple poles at $s=1-k$ of residue $c_k$**, the pole
  lattice $\{1,0,-1,-2,\dots\}$ **one-sided and independent of $a$**; under $s\mapsto1-s$ it maps to $\{0,1,2,\dots\}$,
  disagreeing except at $s=1$. No reflection symmetry — the same $\mathbb Z$-grading obstruction as $\zeta_*$ itself.

**Remark 11.4.4 (the Dirichlet-character twist $L_*(s,\chi)=\sum_n\chi(n)n^{-s}/\Gamma^*(n)$).**
The character-twisted zeta-star is a bridge to $L$-functions; all four of its structural claims close as theorems
(`numerics/ch13_Lstar_chi_2026-11-17.py`, dps 50).

- **(A1) Entireness `[twierdzenie]`.** For non-principal $\chi$, $L_*(s,\chi)$ is entire: the finite-$J$ twist
  $L_*(s,\chi)=\sum_{j\le J}r_jL(s+j,\chi)+\sum_n\chi(n)n^{-s}e_J(n)$ has entire Dirichlet factors (the $\zeta$ pole of
  $s{=}1$ cancels in $\sum_r\chi(r)\zeta(s,r/q)$ since $\sum_r\chi(r)=0$) and an absolutely-convergent tail for
  $\operatorname{Re}s>-J$; the pole lattice $\{1-j\}$ of $\zeta_*$ is annihilated by $\zeta\mapsto L(\cdot,\chi)$.
- **(A2) The branch point is lifted `[twierdzenie]`.** $G_\chi(z)=\sum_n\chi(n)a_nz^n$ extends holomorphically across
  $z=1$: by the Gauss sum, $G_\chi(z)=\tfrac1{\tau(\bar\chi)}\sum_r\bar\chi(r)T(ze^{2\pi ir/q}/e)$, and the unique singular
  rotation $r\equiv0\pmod q$ (where the argument equals $1/e$) carries coefficient $\bar\chi(q)=0$.
- **(A3) Lattice closed forms `[twierdzenie]`.** With $T_r=T(e^{2\pi ir/q}/e)$ and ($P_m$ the tree-moment polynomials,
  $Q_m(T)=(\tfrac{T}{1-T}\tfrac d{dT})^mT$),
  $$L_*\bigl(\tfrac32+m,\chi\bigr)=\frac{\sqrt{2\pi}}{\tau(\bar\chi)}\sum_{r=1}^q\bar\chi(r)\,P_m(T_r),\qquad
  L_*\bigl(\tfrac32-m,\chi\bigr)=\frac{\sqrt{2\pi}}{\tau(\bar\chi)}\sum_{r=1}^q\bar\chi(r)\,Q_m(T_r),$$
  finite sums of finite terms (each surviving $T_r\ne1$), no residue calculus. Verified $10^{-41}$–$10^{-51}$.
- **(A4) Degenerate limit `[twierdzenie]`.** (a) The principal character restores the $\zeta_*$ poles with residues
  $\operatorname{Res}_{s=1-j}L_*(s,\chi_0)=r_j\,\phi(q)/q$ (recovered in the $q\to1$ limit). (b) The singular
  $(1-T_r)$ denominators of the lower lattice are actual singularities **only** for the trivial character ($q=1$,
  $T_1=1$), the source of the odd-Nemes / rational-moment ($E(m)$) unification of Remark 11.4.1 — lifted for every
  $q>1$.

---

## 11.7 Binet moments: $Y_e$ is the $s^1$-coefficient of the zeta Abel–Plana integral

Write $\mathfrak B(t)=1/(e^{2\pi t}-1)$ and $L(t):=\log(1+it)=\tfrac12\log(1+t^2)+i\arctan t$.

**Proposition 11.5.** *For $|s|<1$,*

$$\Phi(s):=\zeta(s)-\frac{1}{s-1}-\frac12=-2\int_0^\infty\operatorname{Im}\bigl[e^{-sL(t)}\bigr]\mathfrak B(t)\,dt
=\sum_{k\ge1}(-1)^{k+1}B_k\,\frac{s^k}{k!}, \tag{11.10}$$

$$B_k:=2\int_0^\infty\frac{\operatorname{Im}\bigl[L(t)^k\bigr]}{e^{2\pi t}-1}\,dt,
\qquad\text{so that}\qquad \zeta^{(k)}(0)=(-1)^{k+1}B_k-k! . \tag{11.11}$$

*In particular*

$$B_1=2\int_0^\infty\frac{\arctan t}{e^{2\pi t}-1}\,dt=\log\Gamma^*(1)=1-\tfrac12\log(2\pi)
\quad\Longrightarrow\quad \zeta'(0)=-\tfrac12\log(2\pi), \tag{11.12}$$

$$B_2=2\int_0^\infty\frac{\log(1+t^2)\,\arctan t}{e^{2\pi t}-1}\,dt=-\zeta''(0)-2
=0.00635645590859\ldots \tag{11.13}$$

$$B_3=2\int_0^\infty\frac{3\bigl(\tfrac12\log(1+t^2)\bigr)^2\arctan t-\arctan^3 t}{e^{2\pi t}-1}\,dt
=\zeta'''(0)+6=-0.00471116686\ldots \tag{11.14}$$

*Proof.* Insert $e^{-sL}=(1+it)^{-s}$ into (11.2)–(11.4); expand in $s$ and use
$\operatorname{Im}[L^k]$ as computed. (11.12) is Binet's second formula
$\log\Gamma^*(z)=2\int_0^\infty\arctan(t/z)\,\mathfrak B(t)\,dt$ at $z=1$
(Prop. [2.22](02_Ye_Function.md#29-reflection-lambert-and-polylogarithm-identities)); combining it with
the expansion of $1/(s-1)=-\sum_{m\ge0}s^m$ gives $\zeta'(0)=-1+B_1$. The $k\ge2$ statements are the
same comparison read off (11.10). $\square$

**The dictionary.** Binet's formula and Hermite's formula are the *same* integral with the same Bose
weight; they differ only in what replaces the additive character $\arctan(t/z)$:

$$\underbrace{\log\Gamma^*(z)=2\int_0^\infty\frac{\arctan(t/z)}{\mathfrak B(t)^{-1}}\,dt}_{\text{Binet: }Y_e}
\qquad\rightsquigarrow\qquad
\underbrace{\Phi(s)=-2\int_0^\infty\frac{\operatorname{Im}\bigl[e^{-s\log(1+it)}\bigr]}{\mathfrak B(t)^{-1}}\,dt}_{\text{Hermite: }\zeta} \tag{11.15}$$

So $Y_e$ is not merely "inside" the zeta Abel–Plana integral: it is its **first Taylor coefficient at
$s=0$**, i.e. $\Gamma^*$ is the exponential of the generator whose $s^1$-moment the Hermite integrand
carries. The higher $B_k$ are the "higher Binet moments"; no closed form for $k\ge2$ is known to us
(§11.13), though their large-order behaviour is now settled in §11.11: $B_k=o(k!)$ superexponentially.

---

## 11.8 The theta side: modularity dies logarithmically

The second formula of the question,
$\pi^{-s/2}\Gamma(\tfrac s2)\zeta(s)=\frac{1}{s(s-1)}+\sum_n\int_1^\infty e^{-n^2\pi t}
\bigl(t^{s/2-1}+t^{-(s+1)/2}\bigr)dt$ (and its $t\mapsto e^u$ form), rests entirely on Jacobi
modularity $\vartheta(1/t)=\sqrt t\,\vartheta(t)$ for $\vartheta(t)=\sum_{n\in\mathbb Z}e^{-\pi n^2t}$.
The Ye lift of that statement is:

**Proposition 11.6.** *Define*
$\vartheta_*(t):=\sum_{n\ge1}e^{-\pi n^2t}Y_e(-1/n)=\sum_{n\ge1}e^{-\pi n^2t}/\Gamma^*(n)$.
*Then*

$$\pi^{-s/2}\Gamma\bigl(\tfrac s2\bigr)\zeta_*(s)=\int_0^\infty t^{\frac s2-1}\vartheta_*(t)\,dt,
\qquad \operatorname{Re}s>1, \tag{11.16}$$

*and, with $\vartheta_{>0}(t):=\sum_{n\ge1}e^{-\pi n^2t}=\tfrac12(\vartheta(t)-1)$ and
$\psi:=\vartheta_{>0}-\vartheta_*=\sum_{n\ge1}\bigl(1-1/\Gamma^*(n)\bigr)e^{-\pi n^2t}\ge0$,*

$$\psi(t)=-\frac{1}{24}\log(\pi t)+c_\psi+o(1),\qquad c_\psi=0.0158421629\ldots\quad (t\to0^+),
\tag{11.17}$$

$$\vartheta_*(t)=\frac{1}{2\sqrt t}-\frac12+\frac{1}{24}\log(\pi t)+O(1), \tag{11.18}$$

$$F_*(s):=\pi^{-s/2}\Gamma(\tfrac s2)\zeta_*(s)=-\frac{1}{6s^2}-\frac{\kappa}{s}+O(1),
\qquad \kappa:=1+2c_\psi-\frac{\log\pi}{12}=0.93629\ldots\quad (s\to0). \tag{11.19}$$

*Consequently $\xi_*(s):=\tfrac12s(s-1)F_*(s)$ has a **simple pole at $s=0$** (residue
$\tfrac1{12}$), while $\xi_*(1-s)$ is regular there; hence no functional equation $\xi_*(s)=\xi_*(1-s)$
can hold.*

**Mechanism: (11.19) is a product of two simple poles.** By (11.5'') $\zeta_*$ has residue
$-\frac1{12}$ at $s=0$; by Euler $\Gamma(\tfrac s2)$ has residue $2$ there; and $\pi^{-s/2}\to1$. Hence
$-1/(6s^2)=2\cdot(-\tfrac1{12})\cdot s^{-2}$, and the $s^{-1}$ coefficient
$\kappa=-2c_0-\frac{\gamma+\log\pi}{12}$ reproduces $c_0=-\frac12-c_\psi-\frac{\gamma}{24}$ of
(11.5''). So the obstruction is *exactly* the first Stirling
coefficient, amplified by the pole of $\Gamma$: $\zeta$ itself contributes nothing singular at $0$. In
particular the functional equation dies for **any** weight with $1/\Gamma^*(n)-1\notin O(n^{-2})$ —
the size of $b_1$ is irrelevant, only its non-vanishing matters.

*Proof.* (11.16) is termwise Mellin. For (11.17): $1-1/\Gamma^*(n)=\frac1{12n}+O(n^{-2})$, whose
$O(n^{-2})$ part is absolutely summable, and
$\sum_{n\ge1}e^{-\pi n^2t}/n=-\tfrac12\log(\pi t)+\tfrac{\gamma}{2}+O(\sqrt t)$ as $t\to0^+$
(Mellin transform of the $\zeta(s+1)$-type summand: the double pole at $s=0$ of
$\Gamma(s)\zeta(2s+1)(\pi t)^{-s}$ gives $-\tfrac12\log(\pi t)+\tfrac\gamma2$), so
$c_\psi=\frac{\gamma}{24}+\sum_{k\ge2}b_k\zeta(k)$ with $1-1/\Gamma^*(n)=\sum_kb_kn^{-k}$; the
numerical value $c_\psi=0.0158421629$ is confirmed in §11.12 (T6). (11.18) follows from
$\vartheta_{>0}=\tfrac12t^{-1/2}-\tfrac12+O(\sqrt t)$.

For (11.19) use $\zeta_*=\zeta-R_\psi$ with
$R_\psi(s):=\sum_n n^{-s}\bigl(1-1/\Gamma^*(n)\bigr)=-\int_0^\infty t^{s/2-1}\psi(t)\,dt/
\bigl(\pi^{-s/2}\Gamma(\tfrac s2)\bigr)$, so that

$$F_*(s)=\pi^{-s/2}\Gamma(\tfrac s2)\zeta(s)-\int_0^\infty t^{\frac s2-1}\psi(t)\,dt
=-\frac1s+O(1)-\int_0^\infty t^{\frac s2-1}\psi(t)\,dt .$$

Inserting (11.17) on $t\in(0,1)$ and $\int_0^1t^{a-1}\log(\pi t)\,dt=\frac{\log\pi}{a}-\frac1{a^2}$
at $a=s/2$,

$$\int_0^\infty t^{\frac s2-1}\psi(t)\,dt=\frac{1}{6s^2}-\frac{\log\pi}{12s}+\frac{2c_\psi}{s}+O(1),$$

and (11.19) follows. (The numerical check in §11.12, T8, is of the *form* rather than of the constant:
with $\kappa$ inserted, $F_*+\frac{1}{6s^2}+\frac{\kappa}{s}$ stays $O(1)$ and drifts to $-1.0$ as
$s\downarrow0$; a wrong $\kappa$ would instead make that residual blow up like $\delta/s$.) For the last claim: $\zeta_*$ has its only pole at $s=1$, which $\tfrac12s(s-1)$ removes,
while the $s^{-2}$ term of $F_*$ leaves the simple pole at $0$; a functional equation would put a
pole of $\xi_*(1-s)$ at $s=1$, where none exists. $\square$

**Reading.** The Ye lift of the completed zeta function exists, is meromorphic, and is *not* entire:
the $\Gamma^*$ correction $1/(12n)$ — the first Stirling coefficient — produces a logarithm in
$t$, hence a double pole at $s=0$. The obstruction has a clean name:

> **The zeta functional equation has no Ye analogue.** Cancellation (Chapter 8) is compatible with
> Abel–Plana (an *additive/Bose* device, living on the imaginary axis, where $\Gamma^*$ has its
> reflection law $\Gamma^*(iy)\Gamma^*(-iy)=1/(1-e^{-2\pi y})$), but *injecting* $Y_e$ is
> incompatible with Jacobi modularity (a *multiplicative* device $t\mapsto1/t$), because
> $1/\Gamma^*(n)-1$ is not a modular form.

The defect is, once more, exactly the $\Gamma^*$-remainder: $\pi^{-s/2}\Gamma(\tfrac s2)R(s)=\int_0^\infty t^{s/2-1}\psi(t)\,dt$.

---

## 11.9 The Ye-lifted $F_6$ chain, and what the injection buys

The notebook chain of [§10.8](10_Ye_Cancelation.md#108-fourier-transform-the-formula-f_6) ends in
$\mathcal S(u)=\sum_{n\ge1}n^{-1/2}/(n+iu)=\sum_{k\ge0}(-iu)^k\zeta(\tfrac32+k)$ — a Dirichlet-type
sum, i.e. *not* a closed form. Injecting Ye into that very object removes the zeta and produces a
Lambert–$W$ closed form:

**Proposition 11.7.** *For $u>0$ set*
$S_*(u):=\sum_{n\ge1}\dfrac{1}{\Gamma^*(n)\sqrt n\,(n+iu)}$ *(the Ye-lift of $\mathcal S(u)$). Then*

$$\boxed{\;S_*(u)=\sqrt{2\pi}\int_0^\infty e^{-ius}\frac{-W\bigl(-e^{-1-s}\bigr)}{1+W\bigl(-e^{-1-s}\bigr)}\,ds
=\sqrt{2\pi}\,e^{iu}\int_0^1w^{iu}e^{-iuw}\,dw
=\sqrt{2\pi}\,e^{iu}\,(iu)^{-1-iu}\gamma(1+iu,iu)\;}\tag{11.20}$$

*($\gamma$ the lower incomplete gamma function), and for $0<\operatorname{Re}q<\tfrac12$,*

$$\int_0^\infty u^{q-1}S_*(u)\,du=\frac{\pi\,i^{-q}}{\sin\pi q}\,\zeta_*\bigl(\tfrac32-q\bigr),
\qquad\operatorname{Re}\bigl(\tfrac32-q\bigr)>1 . \tag{11.21}$$

*Proof.* For (11.20) write $\frac{1}{n+iu}=\int_0^\infty e^{-(n+iu)s}ds$ and sum. With
$\Lambda_L(x)=\sum_k k^{-1/2}x^k/\Gamma^*(k)=\sqrt{2\pi}\,T/(1-T)$, $T=-W(-x/e)$
(Prop. [2.23](02_Ye_Function.md#29-reflection-lambert-and-polylogarithm-identities)),

$$S_*(u)=\int_0^\infty e^{-ius}\Lambda_L(e^{-s})\,ds
=\sqrt{2\pi}\int_0^1x^{iu-1}\frac{-W(-x/e)}{1+W(-x/e)}\,dx .$$

Now put $x=e\,w\,e^{-w}$, $w\in(0,1)$; this is exactly the inverse of $w=W(-x/e)$, so that
$-W(-x/e)/(1+W(-x/e))=w/(1-w)$ and $dx/x=\frac{1-w}{w}dw$. Then
$x^{iu-1}\frac{w}{1-w}dx=e^{iu}w^{iu}e^{-iuw}dw$, which is the middle form of (11.20); the last form
is $\int_0^1w^{a}e^{-bw}dw=b^{-a-1}\gamma(a+1,b)$ at $a=iu$, $b=iu$.

For (11.21), the kernel identity $\int_0^\infty v^{q-1}/(1+iv)\,dv=\pi i^{-q}/\sin(\pi q)$
($0<q<1$; rotate the contour of $\int_0^\infty v^{q-1}/(1+v)dv=\pi/\sin\pi q$) gives, termwise for
$0<\operatorname{Re}q<1/2$,

$$\int_0^\infty u^{q-1}S_*(u)du=\frac{\pi i^{-q}}{\sin\pi q}\sum_{n\ge1}\frac{n^{q-3/2}}{\Gamma^*(n)}
=\frac{\pi i^{-q}}{\sin\pi q}\,\zeta_*\bigl(\tfrac32-q\bigr).$$

Equivalently — and this is the sharper statement — (11.21) is *Corollary 11.3a again*: inserting
$S_*=\sqrt{2\pi}e^{iu}\int_0^1w^{iu}e^{-iuw}dw$ and using
$\int_0^\infty u^{q-1}e^{-itu}du=\Gamma(q)e^{-i\pi q/2}t^{-q}$ with $t=w-1-\log w\ge0$,

$$\int_0^\infty u^{q-1}S_*(u)du=\sqrt{2\pi}\,\Gamma(q)e^{-i\pi q/2}
\int_0^1\bigl[-v-\log(1-v)\bigr]^{-q}dv
=\frac{\pi i^{-q}}{\sin\pi q}\,\zeta_*\bigl(\tfrac32-q\bigr),$$

which is (11.8') at $s=\tfrac32-q$. $\square$

**Remark 11.7.1 (the $W$ cancels again).** The naive guess — that the Ye-lift of
$\mathcal S(u)$ is $\Lambda_L(1/(iu))/(iu)$ — is *false*: $\Lambda_L$ sums powers of $1/(iu)$, not
$1/(1+n/(iu))$, and the two sums differ by $O(1)$ (numerically at $u=1$:
$\sum_n1/(\Gamma^*(n)\sqrt n(n+i))=1.94299-0.74891i$ — T9 — while
$\Lambda_L(-i)/i=-0.60089+0.40591i$). What the Ye-lift gives is not a Lambert-$W$ *value* but a
Lambert-$W$ *integral* — and, exactly as in Cor. 11.3a, the substitution $x=ewe^{-w}$ makes $W$
disappear, leaving the elementary weight $w^{iu}e^{-iuw}$.

So the "inject Ye → get zeta" direction of §10.8 has an exact mirror image: **inject Ye → get the tree
function**, which then collapses to an elementary integral, with zeta moved into the remainder $R$ of
(11.5). The chain is now

$$\underbrace{\zeta_*=\zeta+R}_{\S\text{11.3}}\;\xrightarrow{\ \S\text{11.4}\ }\;
\underbrace{\text{twisted Abel–Plana}}_{\text{reaches }\operatorname{Re}s>0}\;
\xrightarrow{\ \text{Thm 11.3}\ }\;\underbrace{\text{tree }W\to\int_0^1w^{iu}e^{-iuw}dw}_{\operatorname{Re}s>1}\;
\xrightarrow{\ \text{Cor. 11.4}\ }\;-\tfrac23\sqrt{2\pi}\;\xrightarrow{\ \S\text{11.7}\ }\;
\underbrace{B_k\leftrightarrow\zeta^{(k)}(0)}_{\text{Binet ladder}}$$

### Status at a glance

| statement | status | evidence |
|---|---|---|
| (11.4) $\Gamma^*$ sits in the Bose slot | **proved** (Prop. 2.22) | — |
| Thm 11.1 (Ye-injected Abel–Plana) | **proved** (Abel–Plana with stated hypotheses) | rel. $\le2.1\cdot10^{-12}$ (T2) |
| Cor. 11.2 (sub-critical twisted form) | **proved** | rel. $\le1.9\cdot10^{-9}$ (T3) |
| Thm 11.3 (Lambert–$W$ closed form) | **proved** (tree function) | rel. $\le3\cdot10^{-15}$ (T1) |
| Cor. 11.3a ($W$-free form (11.8')) | **proved** (change of variable $u=Te^{-T}$) | rel. $\le4.7\cdot10^{-13}$ (T1) |
| Cor. 11.4 ($\zeta_*(\tfrac12)=-\tfrac23\sqrt{2\pi}$) | **proved** (Prop. 2.25) | rel. $1.2\cdot10^{-13}$ (T4) |
| Prop. 11.5 (Binet moments, $k\le3$) | **proved / classical recast** | $k=2,3$ exact to the quadrature precision (T5) |
| Prop. 11.6 (log defect, no functional equation) | **proved** | T6, T8, T10 |
| Prop. 11.7 (Ye-lift of $\mathcal S(u)$; $W$-free form (11.20)) | **proved** (tree function $+$ (11.8')) | T9 |
| Thm 11.8 (cut of $Y_e(-1/x)$; exact $\Gamma^*(\mp it)$ on the imaginary axis) | **proved** (Borel sum $+$ dictionary) | T11 |
| Prop. 11.9 ((11.23)–(11.25): printed bracket $=$ exact $\times(1-e^{-2\pi t})$) | **proved** | T11: ratio reproduced to $20$ digits; slopes $-1.500$, $-0.501$ |
| Thm 11.10 ($B_k=o(k!)$, $\zeta^{(k)}(0)/k!=-1+O(\rho^{-k})$) | **proved** (Cauchy estimates) | T12: $\lvert B_{50}\rvert/50!=1.6\cdot10^{-62}$ |

### What is genuinely new here

1. **The lift $\zeta_*$ and its Lambert–$W$ form (11.8)**, or better its $W$-free form (11.8')
   — a closed form for the Stirling-weighted zeta as a single elementary integral
   $\frac{\sqrt{2\pi}}{\Gamma(s-1/2)}\int_0^1[-\log(1-w)-w]^{s-3/2}dw$; to our knowledge not
   recorded in this form.
2. **Cor. 11.4**: the $\Gamma^*$ weight annihilates $\zeta(\tfrac12)$ exactly.
3. **Prop. 11.5**: the statement that $\Gamma^*$ *is* the $s^1$-coefficient of the zeta Abel–Plana
   integral, with the explicit ladder $B_k=(-1)^{k+1}(\zeta^{(k)}(0)+k!)$. The individual pieces are
   classical (Binet, Hermite), the moment identification (11.11) is the useful form.
4. **Prop. 11.6**: the negative result — no Ye analogue of the functional equation, with the
   obstruction localised in the first Stirling coefficient $1/12$ (a double pole at $s=0$).
5. **The answer to §10.9's complaint.** §10.9 concluded that the cancellation route "contains no
   information beyond the sum $\sum n^{-1/2}/(n+iu)$". That is right, and the present chapter says
   what the erased information *is*: it is $R(s)$, the $\Gamma^*$-remainder of Chapter 8C. Keeping
   it costs the pole structure at $s=0$ (11.19) and buys the Lambert-$W$ closed form (11.8), the
   critical value (11.9) and the Binet ladder (11.11). Neither direction is stronger; they are duals.
6. **Thm 11.8 + Prop. 11.9: the §2.6.5 defect is a factor, not an error term.** The cut of
   $x\mapsto Y_e(-1/x)$ is the positive axis (so Abel–Plana is formally inapplicable there), and the
   printed Bose bracket is the exact one multiplied by $1-e^{-2\pi t}$ — i.e. the printed formula
   counts the Bose weight once, the exact one twice, and the difference is the non-integrable term
   $P\mathfrak B^2\sim t^{-3/2}$ (Cor. 11.9a). This is the first place in the programme where the
   $1/(e^{2\pi t}-1)$ of Chapter 8 has been *localized* as an algebraic factor.
7. **Thm 11.10: the "resurgence of $\zeta^{(k)}(0)$" is empty.** $B_k=o(k!)$ superexponentially, so
   the injection ladder is a Borel *duality* (resurgent series $\leftrightarrow$ entire Taylor
   series), and $\zeta^{(k)}(0)/k!=-1+O(\rho^{-k})$ — the Taylor expansion of $\zeta$ at $0$ is
   $-1/(1-s)$ to superexponential accuracy. This closes the natural hope behind OP-11.2 and explains
   *why* it had to fail.

---

## 11.10 The Bose slot of §2.6.5: what Prop. 2.14.1 really computes

Proposition [2.14.1](02_Ye_Function.md#265-abel-plana-dual) is the "Abel–Plana dual" of the
resurgence integral: Abel–Plana is applied to $f(x)=-Y_e(-1/x)/(1-x\lambda)$, and then the values
$Y_e(-1/(\pm it))$ on the imaginary axis are read off from the normalization law $Y_e(z)Y_e(-z)=1$
as $1/\Gamma^*(\pm it)$. [Remark 2.6.1](02_Ye_Function.md#25-functional-relations) records that the
normalization law is a statement about the **real** ray. This section says exactly what the
difference is, and closes [OP-11.4](#1113-open-problems).

**Theorem 11.8 (the cut of $x\mapsto Y_e(-1/x)$; exact values on the imaginary axis).** *Let $Y_e$
be the Borel sum of the even series, analytic in $|\arg w|<\pi$, with the dictionary
$\Gamma^*(w')=Y_e(1/w')$ of [Definition 2.12](02_Ye_Function.md#261-the-scaled-gamma-function-gammaz).
Then*

*(i) $x\mapsto Y_e(-1/x)$ is analytic in $\mathbb C\setminus[0,\infty)$: its cut lies on the
**positive** real axis;*

*(ii) for $x\notin[0,\infty)$,*
$$Y_e\Bigl(-\frac{1}{x}\Bigr)=\Gamma^*(-x); \tag{11.22a}$$

*(iii) in particular, for $t>0$,*
$$Y_e\Bigl(-\frac{1}{it}\Bigr)=\Gamma^*(-it),\qquad Y_e\Bigl(-\frac{1}{-it}\Bigr)=\Gamma^*(it),
\qquad\text{so that}\qquad
\boxed{\;Y_e\Bigl(-\frac{1}{it}\Bigr)=\frac{1}{1-e^{-2\pi t}}\,\frac{1}{\Gamma^*(it)}\;}\tag{11.22}$$

*Proof.* The dictionary needs $w=-1/x$ in the sector $|\arg w|<\pi$, i.e. $x\notin[0,\infty)$; the
Möbius map $x\mapsto w=-1/x$ sends $(0,\infty)$ onto $(-\infty,0)$, which is where the Borel sum of
$Y_e$ is cut (the Borel transform of the Stirling series has its singularity at radius $2\pi$,
[Remark 1.5a](01_Introduction.md#12-the-coefficient-sequence-cn), and $\operatorname{Re}(1/w)>0$ is
$|\arg w|<\pi$). This gives (i) and, with
$1/w=-x$, also (ii). For (iii) take $x=it$: then $w=i/t$ and $1/w=-it$; multiply $\Gamma^*(-it)$ by
$\Gamma^*(it)$ and use the exact reflection law of
[Prop. 2.22](02_Ye_Function.md#29-reflection-lambert-and-polylogarithm-identities),
$\Gamma^*(it)\Gamma^*(-it)=1/(1-e^{-2\pi t})$. $\square$

**Remark 11.10.1 (why Abel–Plana does not apply to §2.6.5).** [Thm 11.0](#111-the-classical-anchor)
needs $f$ analytic in a half-plane $\operatorname{Re}x\ge a$ and decaying there. By Thm 11.8 the
continuation of $Y_e(-1/x)$ is cut exactly along $(0,\infty)$ — the same ray on which Abel–Plana's
continuum integral $\int_1^\infty$ runs. So $f(x)=-Y_e(-1/x)/(1-x\lambda)$ is analytic in each of
$\operatorname{Re}x<0$, $\operatorname{Im}x>0$, $\operatorname{Im}x<0$, but not across the positive
axis, and there is no *single* analytic $f$ whose values at $x=n\ge1$ and at $x=\pm it$ are both the
ones used in §2.6.5: the summands are boundary values on the cut (given by the normalization law,
$1/\Gamma^*(n)$), the Bose-argument values are the interior ones of Thm 11.8(iii). The boxed formula
of §2.6.5 is therefore not an Abel–Plana identity but a formal hybrid.

**Proposition 11.9 (the printed bracket is the exact one times $1-e^{-2\pi t}$).** *For $t>0$ and
$\lambda\in\mathbb C$ put*
$$E(t;\lambda):=-\frac{\Gamma^*(-it)}{1-it\lambda}+\frac{\Gamma^*(it)}{1+it\lambda},
\qquad
P(t;\lambda):=-\frac{1/\Gamma^*(it)}{1-it\lambda}+\frac{1/\Gamma^*(-it)}{1+it\lambda}$$
*($E$ = the exact bracket of Thm 11.8, $P$ = the bracket printed in §2.6.5). Then*
$$\boxed{\;E(t;\lambda)=\frac{P(t;\lambda)}{1-e^{-2\pi t}}
=\Bigl(1+\frac{1}{e^{2\pi t}-1}\Bigr)P(t;\lambda)\;}\tag{11.23}$$
*and, as $t\to0^+$ with $\lambda$ fixed,*
$$E(t;\lambda)=-\frac{i}{\sqrt{\pi t}}\bigl(1+\lambda t\bigr)+O(t^{3/2}),
\qquad
P(t;\lambda)=-2i\sqrt{\pi t}\bigl(1+\lambda t\bigr)+O(t^{3/2}).\tag{11.24}$$
*Consequently*
$$\frac{E(t;\lambda)}{e^{2\pi t}-1}\sim-\frac{i}{2\pi\sqrt\pi}\,t^{-3/2},
\qquad
\frac{P(t;\lambda)}{e^{2\pi t}-1}\sim-\frac{i}{\sqrt\pi}\,t^{-1/2}\tag{11.25}$$
*at $t=0^+$: the exact Bose integrand is **not** integrable, the printed one is.*

*Proof.* Multiply each term of $E$ by $1=(1-e^{-2\pi t})\Gamma^*(it)\Gamma^*(-it)$
(Prop. 2.22), which turns $\Gamma^*(\mp it)$ into $1/\Gamma^*(\pm it)$ and gives (11.23). For (11.24)
use the small-$z$ form of the dictionary,
$\Gamma^*(z)=\Gamma(1+z)e^z/(\sqrt{2\pi}z^{z+1/2})\sim\frac{1}{\sqrt{2\pi}z^{1/2}}$ as $z\to0$,
i.e. $\Gamma^*(it)\sim e^{-i\pi/4}/\sqrt{2\pi t}$ and
$\Gamma^*(-it)\sim e^{i\pi/4}/\sqrt{2\pi t}$; insert and expand to first order in $\lambda t$.
(11.25) is (11.24) combined with $e^{2\pi t}-1\sim2\pi t$. $\square$

**Corollary 11.9a (the exact formula is the printed one plus a second Bose power).** By (11.23),
$$E\,\mathfrak B=P\,\mathfrak B+P\,\mathfrak B^2,\qquad \mathfrak B(t)=\frac{1}{e^{2\pi t}-1},$$
so the exact Bose integral of Prop. 2.14.1 equals the printed one **plus** the term
$\int_0^\infty P\mathfrak B^2dt$, and that extra term is precisely the divergent piece:
$P\mathfrak B^2\sim-\frac{i}{2\pi^{3/2}}t^{-3/2}$, i.e.
$\int_\epsilon^{1/2}P\mathfrak B^2dt\sim-\frac{i}{\pi^{3/2}}\,\epsilon^{-1/2}$ (T11: the partial
integral is $17.26$, $178.9$, $1795.2$ at $\epsilon=10^{-4},10^{-6},10^{-8}$, against the prediction
$0.17959\,(\epsilon^{-1/2}-\sqrt2)$).

**The three verdicts on OP-11.4.**

1. **The step is wrong, and the error is *exactly* the Bose factor.** The replacement
   $\Gamma^*(\mp it)\to1/\Gamma^*(\pm it)$ multiplies the Bose bracket by $1-e^{-2\pi t}$, the same
   factor that already carries the weight $\mathfrak B$. In the exact formula the Bose distribution
   is counted **twice** ($\mathfrak B+\mathfrak B^2$), in the printed one only once. That is the
   cleanest statement of the defect — and the reason it is invisible at large $t$.
2. **It is a $t\to\infty$ truncation.** Since $1-e^{-2\pi t}\to1$ exponentially, (11.23) says that
   the printed and the exact bracket agree to relative $O(e^{-2\pi t})$ for $t\gtrsim1/(2\pi)$; the
   whole discrepancy sits at $t\lesssim1/(2\pi)$, where it diverges like $1/(2\pi t)$ and changes the
   integrable power $t^{-1/2}$ into the non-integrable $t^{-3/2}$.
3. **The boxed formula of §2.6.5 is a regularized statement, not an identity.** Three independent
   reasons: (a) the continuation is cut on the integration ray (Thm 11.8); (b) with the exact
   continuation the Bose integral diverges like $\epsilon^{-1/2}$ (Cor. 11.9a), while the printed one
   converges; (c) the sum itself, $S(\lambda)=\sum_n-Y_e(-1/n)/(1-n\lambda)$, is not conditionally
   convergent: its terms are $\frac{1}{\lambda n}+O(n^{-2})$, so it diverges logarithmically for
   $\lambda\ne0$ (linearly at $\lambda=0$), and §2.6.5 was a statement about finite parts from the
   outset.

**Recommendation.** Keep §2.6.5 for the *qualitative* contrast it draws with
[Thm 2.14](02_Ye_Function.md#264-resurgence-formula) (numerator vs. denominator $1/\Gamma^*$,
discrete vs. continuous), but state it as a regularized identity with the substitution rule (11.22)
and the cut warning of Remark 11.10.1; do not use Prop. 2.14.1 as an identity for $S(\lambda)$. The
exact bracket is $E$ of Prop. 11.9, and its Bose integral must be Hadamard-regularized, with (11.25)
the explicit divergent term.

*Source: `numerics/ch08A_Ye_injection_AbelPlana.wl`, T11.*

---

## 11.11 Large-order Binet moments: no factorial growth, no Nemes resurgence

[OP-11.2](#1113-open-problems) guessed $B_k=O(k!)$ "with the $2\pi$ spacing of the Stirling
coefficients". The guess is false, and the reason is structural rather than technical.

**Theorem 11.10 (the $B_k$ are the Taylor coefficients of an entire function).** *$\Phi(s):=\zeta(s)
-\frac{1}{s-1}-\frac12$ is entire, and the $B_k$ of (11.11) are its Taylor coefficients:*
$$\Phi(s)=\sum_{k\ge1}(-1)^{k+1}B_k\,\frac{s^k}{k!},\qquad\text{so}\qquad
\frac{|B_k|}{k!}=O\bigl(\rho^{-k}\bigr)\quad(k\to\infty)\ \ \text{for every }\rho>0. \tag{11.26}$$
*In particular $B_k=o(k!)$ superexponentially, and equivalently
$\zeta^{(k)}(0)/k!=-1+O(\rho^{-k})$: **every Taylor coefficient of $\zeta$ at $s=0$ is $-1$ up to a
superexponentially small correction**.*

*Proof.* $\zeta$ has a single pole, at $s=1$, of residue $1$; hence $\Phi$ is entire. (11.10) is an
identity of Taylor coefficients — the integral representation is used only to identify them for
$|s|<1$, after which they are the Taylor coefficients of the entire $\Phi$, hence valid everywhere.
Cauchy's estimate on $|s|=R$ gives $|B_k|/k!\le\max_{|s|=R}|\Phi(s)|\,R^{-k}$, and $R$ is arbitrary.
The last statement is (11.11) divided by $k!$. $\square$

**Remark 11.11.1 (the $2\pi$ of the Bose kernel is not a Borel radius).** The intuition behind
OP-11.2 was that $B_k$ and the Nemes coefficients $C[n]$ "see the same $2\pi$" — both integrands
carry $\mathfrak B=1/(e^{2\pi t}-1)$. But the poles of $\mathfrak B$ in the complex $t$-plane are
spaced by $1$, and the degeneracy $L(i)=\log0$ of $L(t)=\log(1+it)$ sits at distance $1$ from the
real axis: these are features of the $t$-integral, and they produce at most an exponential factor
$e^{-2\pi t}$ in the weight. Factorial growth is a property of *divergent asymptotic expansions*,
and $\zeta$'s expansion at $s=0$ is not one — it is convergent. The dictionary (11.11) is therefore a
**Borel duality**, not a resurgence identity: it maps the resurgent, Gevrey-$1$ series of $Y_e$
(Borel plane with singularities at $2\pi i\mathbb Z$) to an entire Taylor series, on which no
Stokes phenomenon survives. This is also why $\zeta^{(k)}(0)$ needs no resummation while $C[n]$
does.

**Remark 11.11.2 (saddle envelope, and the turn-up at $k\approx36$).** Laplace's method on (11.11),
$$\log|B_k|\simeq\max_{t>0}\bigl\{k\log|L(t)|-2\pi t\bigr\},
\qquad |L(t)|^2=\tfrac14\log^2(1+t^2)+\arctan^2t, \tag{11.27}$$
the maximum sitting at $k=2\pi/\frac{d}{dt}\log|L(t)|$, i.e. $t_*\approx k/(2\pi\log t_*)$ for large
$k$. The envelope (11.27) vanishes at $t_*=2.8289$, $k_c=35.49$: below $k_c$ the moments decrease,
above it they grow — but only like $|L(t_*)|^k\ll k!$. For $k=100$ the envelope gives
$|B_{100}|\sim10^{19}$ against $100!\approx9.3\cdot10^{157}$, so (11.26) is never in danger. The
numerics confirm the decay, the turn-up, and the saddle value (which tracks $\log|B_k|$ to within a
factor $10$–$10^2$, from above for $k\ge2$ and below at $k=1$):

| $k$ | $B_k$ | $\log_{10}\lvert B_k\rvert$ | $\lvert B_k\rvert(2\pi)^k/(k-1)!$ | saddle $\log_{10}$ |
|---|---|---|---|---|
| 1 | $8.106\cdot10^{-2}$ | $-1.091$ | $5.09\cdot10^{-1}$ | $-1.235$ |
| 5 | $-2.329\cdot10^{-4}$ | $-3.633$ | $9.50\cdot10^{-2}$ | $-2.870$ |
| 12 | $1.960\cdot10^{-5}$ | $-4.708$ | $1.86\cdot10^{-3}$ | $-3.341$ |
| 20 | $-1.929\cdot10^{-5}$ | $-4.715$ | $1.46\cdot10^{-6}$ | $-2.720$ |
| 26 | $-8.603\cdot10^{-3}$ | $-2.065$ | $3.14\cdot10^{-7}$ | $-1.843$ |
| 30 | $2.647\cdot10^{-2}$ | $-1.577$ | $2.64\cdot10^{-9}$ | $-1.124$ |
| 34 | $-2.639\cdot10^{-2}$ | $-1.579$ | $4.18\cdot10^{-12}$ | $-0.320$ |
| 38 | $-0.7868$ | $-0.104$ | $1.22\cdot10^{-13}$ | $+0.559$ |
| 44 | $-1.2007$ | $+0.079$ | $2.62\cdot10^{-18}$ | $+1.994$ |
| 50 | $484.41$ | $+2.685$ | $6.46\cdot10^{-21}$ | $+3.549$ |

At $k=50$, $|B_{50}|/50!=1.59\cdot10^{-62}$, i.e. $\zeta^{(50)}(0)/50!=-1+O(10^{-62})$: the
"resurgence content" of $\zeta^{(k)}(0)$ at $k=50$ is already $62$ digits below the leading term.
Note also that the fourth column, $|B_k|(2\pi)^k/(k-1)!$ — the quantity that would have to be
bounded for a $2\pi$-spaced factorial law — falls from $0.51$ to $6.5\cdot10^{-21}$ over
$1\le k\le50$.

**Answer to OP-11.2 (negative).** $B_k$ and the Nemes coefficients are **not** two faces of one
trans-series: $B_k=o(k!)$ superexponentially (Thm 11.10), while
$C[2k]\Gamma(\frac12+k)2^k/\sqrt\pi$ grows factorially. The two sides of (11.11) are the two ends of
the Borel transform. [Problem 14.37](14_Open_Problems.md#problem-1437-resurgence-of-the-binet-moments-vs-the-nemes-coefficients--closed-2026-10-28)
asked for a comparison that cannot exist; what does exist is the duality of Remark 11.11.1, and the
sharp statement that the Taylor expansion of $\zeta$ at $0$ is $-1/(1-s)$ to superexponential
accuracy.

*Source: `numerics/ch08A_Ye_injection_AbelPlana.wl`, T12.*

---

## 11.12 Verification

Script: [`numerics/ch08A_Ye_injection_AbelPlana.wl`](numerics/ch08A_Ye_injection_AbelPlana.wl)
(T1–T12). Sums run at 20-digit working precision with a three-term asymptotic tail of
$1/\Gamma^*(n)-1=-\tfrac1{12n}+\tfrac1{288n^2}+\tfrac{139}{51840n^3}-\ldots$; the values
$1/\Gamma^*(n)$ for $n\le20000$ are tabulated once (asymptotic branch above $n=30$) and the sums are
vectorised; the $x$-integrals use $1+x=e^u$ plus the same asymptotic tail, the $t$-integrals use the
split points $\{10^{-12},10^{-8},10^{-5},10^{-3},\tfrac1{10},\tfrac12,1,2,4,8,12\}$; T12 uses a finer
mesh up to $t=26$ and working precision $30$, and its $B_k$ agree with a $60$-digit rerun to $12$
digits.

| test | quantity | result |
|---|---|---|
| T1 | $\zeta_*$ sum vs (11.8) and (11.8') at $s=2,\tfrac75,3-i,\tfrac32+2i$ | (11.8): rel. $\le3\cdot10^{-15}$; (11.8'): rel. $\le4.7\cdot10^{-13}$ |
| T2 | $\zeta_*$ sum vs Thm 11.1 at $s=2,3-i,\tfrac32+2i$ | rel. $4.0\cdot10^{-13}$, $8.8\cdot10^{-13}$, $2.1\cdot10^{-12}$ |
| T3 | $R$ sum vs Cor. 11.2 at $s=\tfrac12,\tfrac7{10}+\tfrac i2,\tfrac35-\tfrac{13i}{10}$ | rel. $1.6\cdot10^{-9}$, $6.8\cdot10^{-10}$, $1.9\cdot10^{-9}$ |
| T4 | $\zeta_*(\tfrac12)$ vs $-\tfrac23\sqrt{2\pi}$ | $-1.671085516420861$ vs $-1.671085516420667$ (rel. $1.2\cdot10^{-13}$) |
| T5 | $B_1,B_2,B_3$ vs (11.11) $=\pm(\zeta^{(k)}(0)+k!)$ | $k=1$: rel. $3.9\cdot10^{-12}$; $k=2,3$: agreement to the full $12$ digits of the quadrature |
| T6 | $\psi(t)+\tfrac1{24}\log(\pi t)\to c_\psi$ | $0.01728$, $0.01623$, $0.01596$, $0.01588$ at $t=10^{-2},\ldots,10^{-5}$; $c_\psi=0.0158421629$ |
| T7 | tree function $\sum n^nu^n/n!=1/(1+W(-u))-1$ | rel. $1.0\cdot10^{-21}$ at $x=\tfrac14$ (exact to the working precision at $x=\tfrac1{10},\tfrac15$) |
| T8 | $F_*(s)+\tfrac1{6s^2}+\tfrac{\kappa}{s}$ vs the $O(1)$ constant, $\kappa=0.93629\ldots$ | $-1.268$, $-1.132$, $-1.044$ at $s=\tfrac15,\tfrac1{10},\tfrac1{50}$ — consistent with $-1$, but slow |
| T9 | $S_*(u)$ sum vs (11.20) at $u=1,2,\tfrac12$ | rel. $3.4\cdot10^{-12}$, $1.7\cdot10^{-11}$, $7.5\cdot10^{-13}$ |
| T10 | $s\,\zeta_*(s)\to-\tfrac1{12}$ and $\zeta_*(s)+\tfrac1{12s}\to c_0$ at $s=\tfrac1{10},\tfrac1{20},\tfrac1{50},\tfrac1{100}$ | $s\zeta_*=-0.1477,-0.1128,-0.0945,-0.0888$; $\zeta_*+\tfrac1{12s}=-0.6439,-0.5890,-0.5589,-0.5493$, extrapolating to $c_0=-0.5398928$ |
| T11 | $\lvert\Gamma^*(it)\rvert^2(1-e^{-2\pi t})$ and $E/P$ vs $1/(1-e^{-2\pi t})$, $t=10^{-3},\ldots,4$ | $1$ and $1/(1-e^{-2\pi t})$ to $20$ digits (e.g. $159.6554667$ at $t=10^{-3}$); log–log slopes $-1.5004$ (exact) and $-0.5005$ (printed) |
| T11b | small-$t$ forms (11.24) and the divergence (11.25) | coefficients $\to1$ ($0.9992$, $0.9989$ at $t=10^{-4}$); $\int_\epsilon^{1/2}E\mathfrak B\,dt=17.26,178.9,1795.2$ at $\epsilon=10^{-4},10^{-6},10^{-8}$ vs $0.17959(\epsilon^{-1/2}-\sqrt2)$ |
| T12 | $B_k$, $k\le50$: superexponential decay, saddle estimate, turn-up | $B_{50}=484.41$, $|B_{50}|/50!=1.59\cdot10^{-62}$; ratio $|B_k|(2\pi)^k/(k-1)!$ from $0.509$ to $6.5\cdot10^{-21}$; saddle value vanishes at $k_c=35.49$ ($t_*=2.8289$) |

Key numerical values: $\zeta_*(2)=1.5506084903772544$, $\zeta_*(\tfrac75)=2.9963648781197684$,
$\zeta_*(3-i)=1.0250132260103112+0.1435693278250654i$,
$\zeta_*(\tfrac32+2i)=0.6795550280463542-0.3172354005216858i$,
$\zeta_*(\tfrac12)=-\tfrac23\sqrt{2\pi}=-1.6710855164206670$,
$B_1=0.0810614667950089$ (T5; the finer mesh of T12 gives $0.081061466795327258219670263594384$, i.e. the
exact $\log\Gamma^*(1)=0.081061466795327258219670263594382$, to $30$ digits — the $3.2\cdot10^{-13}$
gap in T5 is pure quadrature), $B_2=0.00635645590858485$ (exact to the last digit printed),
$B_3=-0.00471116686225445$, $c_\psi=0.0158421629$, $\kappa=0.9362901688$,
$S_*(1)=1.9429923099-0.7489107252i$ — and, as a by-product of T9's cross-check,
$\Lambda_L(-i)/i=-0.6008947316+0.4059131006i\neq S_*(1)$ (Remark 11.7.1).

*Two traps are worth recording, since both bit during this session.*

1. **Sign of the $1/(288n^2)$ tail term.** The expansion is
   $1/\Gamma^*(z)=1-\tfrac1{12z}+\tfrac1{288z^2}+\tfrac{139}{51840z^3}-\tfrac{571}{2488320z^4}-\ldots$ —
   note the *plus* signs on $\tfrac1{288z^2}$ and $\tfrac{139}{51840z^3}$: only the leading correction
   alternates. Using $-\tfrac1{288n^2}$ (the naive alternation) shifts
   $\zeta_*(\tfrac32+2i)$ by $1.4\cdot10^{-10}$, i.e. it silently destroys T1/T2 at the $10^{-10}$
   level while leaving real $s$ almost unaffected.
2. **Tail start of the $x$-integral.** $\int_X^\infty(1+x)^{-s}dx=\frac{(1+X)^{1-s}}{s-1}$, not
   $X^{1-s}/(s-1)$; the difference is a $6\cdot10^{-6}$ error in T2 at $X=400$.

Both are quadrature artefacts, not statement-level errors, but they are the same size as the effects
this chapter is trying to resolve, so they are listed here rather than left in the script's history.

---

## 11.13 Open problems

**OP-11.1 (closed form of the Binet moments $B_k$, $k\ge2$).** $B_1=\log\Gamma^*(1)$ is a Gamma
value; $B_2,B_3$ are not (11.13)–(11.14). Are all $B_k$ expressible through $\Gamma^*$ and its
$z$-derivatives at $z=1$ (which would turn (11.11) into a *new* representation of the Stieltjes
constants), or do $k\ge2$ genuinely need the iterated logarithms?

**Refined (2026-11-13) — `numerics/ch07_Bose_Xi_table_2026-11-13.py`.**
Splitting (11.11) monomial-by-monomial through $\log(1+t^2)$ and $\arctan t$ — the family
$I_{a,b}=2\int_0^\infty\log^a(1+t^2)\arctan^b t/(e^{2\pi t}-1)\,dt$ with $a+b=k$ — pins the answer *structurally*.
Only the odd-$\arctan$ sector (dimension $\lceil k/2\rceil$) is reachable by $\operatorname{Im}[L^k]$, and it carries **exactly
one** rational combination, the diagonal $B_k$ (=Hermite, $\operatorname{Im}\mathcal H(\alpha,2\alpha)=\Phi(2\alpha)$, and the $(CF)$
closed form $(-1)^{k+1}[\zeta^{(k)}(0)+k!]$): joint PSLQ returns one relation per level, residual
$10^{-57..60}$ (rank $\lceil k/2\rceil-1$). The off-diagonal generators — the **new Bose constants**
$\Xi_3=I_{0,3}$, $\Xi_4=I_{1,3}$, $\{\Xi_{5a},\Xi_{5b}\}=\{I_{0,5},I_{2,3}\}$, $\{\Xi_{6a},\Xi_{6b}\}=\{I_{1,5},I_{3,3}\}$ — are
$1,1,2,2$ per level, and **do not close** in $\mathbb Q[\gamma,\pi,\log2\pi,\gamma_1,\dots,\zeta(3),\zeta(5),\dots]$ nor in
$\{\operatorname{Cl}_n,\operatorname{Li}_n\}$ (every PSLQ hit is an artefact: the vector drifts and the residual plateaus at
$10^{-42..52}\ll10^{-60}$). The $\Xi_k$ are **Abel/incomplete-Gamma-type constants**, transcendental relative to the
odd-zeta/Stieltjes ring; algebraic independence stays [open] (as for the Stieltjes constants themselves). So the answer
to OP-11.1 is: **$B_k$ are closed via $(CF)$ and Hermite (diagonal); the genuinely new iterated-log content is carried
by the $\Xi_k$, and is not $\zeta^{(j)}(0)$/Stieltjes/Clausen.**

**Explicit incomplete-Gamma form (2026-11-13) — `numerics/ch07_Xi_algebra_deep_2026-11-13.py`.**
The generating object $C(s)=2\int_0^\infty(1+it)^{-s}\mathfrak B\,dt$ (with $\operatorname{Im}C(s)=-\Phi(s)$) closes **exactly** through
incomplete-Gamma: $\int_0^\infty e^{-\mu t}(1+it)^pdt=-i^{\,p+2}e^{-i\mu}\mu^{-p-1}\Gamma(1+p,-i\mu)$, hence
$$
C(s)=2\sum_{n\ge1}i^{-s}(2\pi n)^{s-1}\Gamma(1-s,-2\pi in) .
$$
*(This corrects a sign error in `numerics/ch11_Bose_ab_split_2026-11-13.py`, which had the $+2\pi in$ argument, producing a false $+\Phi$.)* The
off-diagonal $\Xi_k$ need the two-parameter seed $\mathcal H(\alpha,\beta)$ whose terms are **two-point incomplete-Gamma** with no collapse to a
polylog; pure $\arctan^b$ moments are iterated sine/cosine-integrals ($\operatorname{Ci},\operatorname{Si}$), e.g.
$I_{0,1}=1-\tfrac12\log(2\pi)$. No cross-level relation $\Xi_{k+2}=Q(\Xi_k)$ (deg $\le3$) exists (PSLQ dps 100, drifting vector), and the hierarchy is
**not** MZV-like: $du/dv=2\tan v$ is trig-exponential, not rational, so the $u\leftrightarrow v$ duality (shuffle) is absent; only the
$(\partial_\alpha,\partial_\beta)$ and IBP recursions survive. Algebraic independence remains [open], exactly as for the Stieltjes constants.

**Structural framing of $\Xi_k$ true independence (2026-11-20) — `numerics/ch13_Stokes_Xi.py`.** The two letters are the exact
differentials $\omega=dv$, $\xi=du$ of the one logarithm $L=\log(1+it)=u+iv$, with Cauchy–Riemann coupling $u=-\log\cos v$, $du/dv=\tan v$.
This makes the $\Xi_k$ **differential (exponential) periods** of the extension
$\mathbb Q(t)\hookrightarrow\mathbb Q(t)[\log(1\pm it)]\hookrightarrow\mathbb Q(t)[\log(1\pm it),e^{\pm2\pi t}]$ over the lattice $2\pi\mathbb Z$ — a
logarithmic $\mathbb G_m$-cover (deck $v\mapsto v+\pi$, non-algebraic) dressed by an irregular exponential layer (the two-point confluent
incomplete Gamma $\mathcal G(r,q;\mu)$ in the off-diagonal sector). This *proves* the two recorded negatives — no MZV/shuffle/stuffle duality
(the cover is transcendental) and no odd-zeta/Stieltjes/Clausen reduction (the singularity is irregular) — and delimits the standard routes:
Baker (logs of algebraic points), Schneider–Lang, Nesterenko (no $\mathrm{SL}_2(\mathbb Z)$ symmetry), Siegel–Shidlovskii (nonlinear coupling
$\tan v$ precludes a rational-coefficient linear ODE) are all structurally inapplicable. A lower bound $\operatorname{tr.deg}\ge1$ is equivalent
to the transcendence of one incomplete-Gamma/$\mathrm{Ci}$ value at a real argument (open, harder than $e^\pi,\Gamma(\tfrac14)$); all six
generators $\Xi_3,\dots,\Xi_6$ are positive (`[twierdzenie]`), so the generated field is nontrivial and no sign-cancellation can mask a relation.
The conjecture $\operatorname{tr.deg}=\lceil k/2\rceil-1$ per level stands as `[otwarte]`, now with the correct mechanism in place of the PSLQ
witness.

**Exact functional equation of the even sector (2026-11-26) — `numerics/ch_Xi_recurrence_2026-11-26.py`.** The *even* (arctan-even) sector acquires one **new exact law** that the odd generators $\Xi_k$ do not share. Write the two-parameter master object
$$\mathcal F(s,\beta)=2\sum_{n\ge1}\int_0^\infty e^{-2\pi n t}(1+t^2)^{-s/2}\,e^{\,i\beta\arctan t}\,dt ,$$
so that $I_{a,b}=(-2)^a(-i)^b\,\partial_s^a\partial_\beta^b\mathcal F(0,0)$ recovers the monomial family of (11.11). Applying the *bare* identity $(1+it)+(1-it)=2$ to the two-point incomplete-Gamma term $\mathcal G(r,q;\mu)=\int_0^\infty e^{-\mu t}(1+it)^r(1-it)^q\,dt$ gives two exact shift relations,
$$\mathcal G(r{+}1,q;\mu)+\mathcal G(r,q{+}1;\mu)=2\,\mathcal G(r,q;\mu),\qquad
\mathcal G(r{+}1,q;\mu)-\mathcal G(r,q{+}1;\mu)=-2i\,\partial_\mu\mathcal G(r,q;\mu),$$
and summing the first over $\mu=2\pi n$ yields the **discrete averaging functional equation** (`[twierdzenie]`, one line, verified to $10^{-18}$ on $\operatorname{Im}\mathcal F$)
$$\boxed{\;\cosh(\partial_\beta)\,\mathcal F=e^{\partial_s}\mathcal F,\qquad\text{i.e.}\qquad \mathcal F(s{+}1,\beta)=\tfrac12\big[\mathcal F(s,\beta{+}1)+\mathcal F(s,\beta{-}1)\big]\;}.$$
Expanding in Taylor coefficients produces, for each $p,q$, the **infinite cross-level** relation
$$\frac1{p!}\sum_{\substack{b\ge q\\ b\equiv q\;(\mathrm{mod}\,2)}}\frac{\binom bq}{b!}\,\mathcal F_{pb}\;=\;\frac1{q!}\sum_{a\ge p}\frac{\binom ap}{a!}\,\mathcal F_{aq}\qquad\text{(the }a{=}p,\ b{=}q\text{ term cancels identically)},$$
which shifts by two in $\beta$ per one in $s$ and is never finite within a single level. Because $\cosh(\partial_\beta)$ contains only even $\partial_\beta$-powers, this law lives entirely in the **even** sector $\Psi=\operatorname{Re}\mathcal F$ and never reaches the odd-$\arctan$ $\Xi_k$; the only parity-changing step is the second (shift) relation, which produces the $t$-moment $t=\sqrt{e^{2u}-1}\notin\mathbb Q[\log(1+t^2),\arctan t]$. So the recursion reorganises the even sector across levels and feeds the odd sector nothing — making the parity split of OP-11.1 exact (even: a propagating average; odd: irreducible). *Source: `numerics/ch_Xi_recurrence_2026-11-26.py`.*

**OP-11.2 (resurgence of $B_k$ vs. the Nemes coefficients) — resolved, negatively (2026-10-28).**
The original formulation guessed $B_k=O(k!)$ "with the $2\pi$ spacing of the Stirling coefficients".
That is false: $\Phi(s)=\zeta(s)-1/(s-1)-1/2$ is entire, so $B_k/k!$ are its Taylor coefficients and
$B_k=o(k!)$ superexponentially (Thm 11.10, §11.11); the ratio $|B_k|(2\pi)^k/(k-1)!$ falls from $0.51$
to $6.5\cdot10^{-21}$ over $1\le k\le50$ (T12). There is therefore **no** Nemes-type trans-series on
the $\zeta$-side: the dictionary (11.11) is a Borel duality (resurgent series $\leftrightarrow$ entire
Taylor series), not an identity of resurgence structures. A $2\pi$-spaced factorial law would be a
statement about a *divergent* expansion, and $\zeta$'s expansion at $s=0$ is convergent. See
[Problem 14.37](14_Open_Problems.md#problem-1437-resurgence-of-the-binet-moments-vs-the-nemes-coefficients--closed-2026-10-28)
(now closed) and Remarks 11.11.1–11.11.2.

**OP-11.3 (a lift that survives modularity).** Prop. 11.6 kills the naive lift because
$1/\Gamma^*(n)-1\sim1/(12n)$ is not modular. Does *any* Ye-type weight $w(n)\to1$ with a theta-type
series $\sum w(n)e^{-\pi n^2t}$ admit a functional equation (e.g. $w(n^2)$ or a Möbius-twisted
weight)? Equivalently: is there a completed object built from $Y_e$ that is entire and symmetric
under $s\mapsto1-s$?

**Resolved, negatively (2026-11-13) — `numerics/ch07_zeta_star_continuum_2026-11-13.py`.** No such
functional equation exists *for $\zeta_*$ itself*, by a structural argument that does not depend on
the modular-defect detail. The finite-$J$ representation (11.5′), completed by its tail,

$$\zeta_*(s)=\sum_{j=0}^{J}r_j\,\zeta(s+j)+\sum_{n\ge1}n^{-s}e_J(n),\qquad e_J(n)=O(n^{-J-1}),
\tag{11.26a}$$

is exact for $\operatorname{Re}s>-J$, so it extends $\zeta_*$ to all of $\mathbb C$ apart from the poles, and the pole set
is read off directly: **simple poles at $s=1-j$ ($j=0,1,2,\dots$) with residues $r_j$**
($r_0=1$, $r_1=-\tfrac1{12}$, $r_2=\tfrac1{288}$, $r_3=\tfrac{139}{51840}$, …), i.e. the **one-sided integer lattice**
$\{1,0,-1,-2,\dots\}$. Such a pole set is **not invariant under any reflection $s\mapsto c-s$**
(the left tail $\{-1,-2,\dots\}$ would have to map to a right tail of poles, which does not exist), hence
**no continuous functional equation $\zeta_*(s)=\gamma(s)\zeta_*(c-s)$ can hold for any $c$**. The zeros of
$\zeta_*$ are consequently **all real** — one in each gap $(-n,-n{+}1)$ between consecutive poles
($-0.9202367870$, $-1.6058061462$, $-2.2852178449$, …), none complex in $0<\operatorname{Re}s<2,\ 0<\operatorname{Im}s<15$ —
so there is **no** critical-line analogue. What the half-integer lattice of Remark 11.4.1 really is: two
*different* truncations (tree moments $M_m$ upward, Nemes coefficients $C[2m-1]$ downward) of one generator
$\int_0^1\bigl(-w-\log(1-w)\bigr)^{s-3/2}dw$ (Thm 11.3). **Correction (2026-11-13):** the earlier claim that *both*
truncations decay to $0$ is wrong — correctly $M_m\to1/e$ (the $n=1$ tree term $e^{-1}$), so
$\zeta_*(3/2+m)\to\sqrt{2\pi}/e\approx0.92214$; only the **lower** branch $C[2m-1]$ decays super-exponentially. Values on the
continuum: $\zeta_*(\tfrac14)=-1.18874456051002$, $\zeta_*(\tfrac34)=-3.59818918880668$,
$\zeta_*(\tfrac54)=4.47961365445466$. `numerics/ch07_zeta_star_continuum_2026-11-13.py`.

**The residual symmetry, exactly (2026-11-13) — `numerics/ch07_zeta_star_residual_symmetry.py`.** The strongest correct statement is a **góra/dół duality of one
density**, not a functional equation. With $G(s)=\int_0^1 h(w)^{s-3/2}dw$, $h(w)=-w-\log(1-w)$, the substitution
$x=h(w)$, $\varphi=h^{-1}$, $\rho=\varphi'$ gives $G=\mathcal M[\rho](s-\tfrac12)$ with $\rho(x)=\tfrac{1-\varphi(x)}{\varphi(x)}\sim e^{-x-1}$,
and
$$\zeta_*(s)=\tfrac{\sqrt{2\pi}}{\Gamma(s-\tfrac12)}\,G(s)\qquad\text{meromorphically on all of }\mathbb C,$$
(the half-integer poles of $G$ cancel the zeros of $1/\Gamma$; the integer ones survive as the poles of $\zeta_*$ at $s=1-j$).
The lattice $3/2\pm m$ is two regimes of the index $\mu=s-\tfrac32$ of the *same* $\rho$: upward
$\zeta_*(3/2+m)=\sqrt{2\pi}M_m$ ($M_m=m_m/m!\in\mathbb Q$), downward the exact identity
$c_{2m-1}=\tfrac12[w^{-1}]h^{-m}=-2^{m-1}C[2m-1]$ (exact in sympy). The map $s\mapsto3-s$ is $\mu\mapsto-\mu$ — exact at the
level of $\rho$, asymmetric at the level of values. **Uniqueness:** Carleman holds
($\sum m_{2m}^{-1/(2m)}\sim\tfrac e2 H_N\to\infty$, $m_m\sim m!/e$), so $\rho$ is moment-determined and **there is no second
invariant** — the correspondence $s\leftrightarrow c-s$ reduces entirely to the one object $G$. **Maximality:** translation
$s\mapsto s+1$ and inversion $s\mapsto c-s$ do not act; the only full symmetry is the $\mathbb Z$-grading of §11.14 plus the
carrier $\rho$.

**OP-11.4 (the Bose slot of Prop. 2.14.1) — settled (2026-10-28), see §11.10.** The verdict, in
three parts. (i) The step $Y_e(-1/(\pm it))=1/\Gamma^*(\pm it)$ is invalid: the exact value is
$\Gamma^*(\mp it)$ (Thm 11.8), and the ratio of the exact bracket to the printed one is *exactly*
$1/(1-e^{-2\pi t})=1+\mathfrak B(t)$ (Prop. 11.9) — the printed formula counts the Bose factor once
where the exact one counts it twice. (ii) Consequently the printed integrand is $\sim t^{-1/2}$ and
integrable at $t=0$, the exact one $\sim t^{-3/2}$ and not; the exact Bose integral diverges like
$-\frac{i}{\pi^{3/2}}\epsilon^{-1/2}$ (Cor. 11.9a, T11). (iii) Independently, $S(\lambda)$ itself is
not conditionally convergent (terms $\frac{1}{\lambda n}+O(n^{-2})$), so Prop. 2.14.1 was a
finite-part statement in any case. **Recommendation** (adopted as a caution in §2.6.5): keep the
boxed formula as a *regularized* identity with the substitution rule (11.22) and the cut warning of
Remark 11.10.1; do not use it as an identity for $S(\lambda)$. The $1/\Gamma^*$-kernel series of
§2.6.6 is written directly in terms of $1/\Gamma^*(1\pm it)$ and is unaffected.

**OP-11.5 (branch convention in Thm 2.14, new).** The resurgence integral of
[Thm 2.14](02_Ye_Function.md#264-resurgence-formula) contains $\Gamma^*(\mp it)$ in the integrand. We
could not reproduce $Y_e(z)=\Gamma^*(1/z)$ from it with the principal branch of $\Gamma^*$: at $z=1$
the two integrals give $1.077863$ against $1.084438$ ($0.6\%$), and the gap grows with $z$ ($2.0\%$
at $z=2$, $3.8\%$ at $3$, $7.6\%$ at $5$, $16\%$ at $10$, $46\%$ at $50$), i.e. it behaves like a
truncation, not like a quadrature error (stable at $10$ digits under refinement and under
$T=12\to20\to32$). The remark under Thm 2.14 speaks of the two branches $x\pm i\pi$; the likely
explanation is that the $\Gamma^*$ values in the integrand are to be taken on those branches (which
changes them by an $e^{-\pi t}$-type factor of modulus), but this needs to be settled against
Nemes (2016) before Thm 2.14 is used quantitatively. Nothing in Chapter 11 depends on it.

---

## 11.14 The $\mathbb{Z}$-graded injection/cancellation hierarchy

**The $n$-fold injection (and negative $n$ = cancellation).** Chapter 10 runs the cancellation
direction and this chapter the injection ($m=1$). Both are the two ends of a single integer-graded
family, obtained by raising the $\Gamma^*$ weight to an integer power:

$$
\zeta_*^{(m)}(s):=\sum_{n\ge1}\frac{n^{-s}}{\Gamma^*(n)^{m}},\qquad m\in\mathbb Z .
\tag{11.28}
$$

$m=0$ is $\zeta$; $m>0$ is the $m$-fold *injection* (weight $1/\Gamma^*(n)^m$); $m<0$ is the
$|m|$-fold *cancellation* (weight $\Gamma^*(n)^{|m|}$). The weights multiply, $\Gamma^*(n)^{-m_1}\Gamma^*(n)^{-m_2}=\Gamma^*(n)^{-(m_1+m_2)}$,
so the family is graded by $m$, and the results of §11.3–§11.8 specialise to $m=1$. Three facts are
*linear in $m$* — the fingerprint of a grading, not of a one-off coincidence.

**Proposition 11.11 (the pole datum is linear in $m$).** *For every $m\neq0$ the series $\zeta_*^{(m)}$
is meromorphic in $\operatorname{Re}s>-1$ with the pole of $\zeta$ at $s=1$ (residue $1$, unchanged)
and a **new simple pole at $s=0$ of residue $-m/12$**. Equivalently
$\zeta_*^{(m)}(s)=-\frac{m}{12s}+c_m+O(s)$ as $s\to0$.* 

*Proof.* From $\Gamma^*(n)=1+\frac1{12n}+O(n^{-2})$
(Watson/Stirling, cf. §11.3) one has $1/\Gamma^*(n)^m=1-\frac{m}{12n}+O(n^{-2})$; hence
$\zeta_*^{(m)}=\zeta-\frac{m}{12}\zeta(s+1)+\text{(regular term)}$, and $\zeta(s+1)\sim\frac1s$. For
$m<0$, $\Gamma^*(n)^{|m|}=1+\frac{|m|}{12n}+O(n^{-2})$ flips the sign, preserving the linear law.
$\square$

*Numerically, $n(1/\Gamma^*(n)^m-1)\to-m/12$ for $m=-2,-1,1,2,3,4$ to 5 figures
(`numerics/ch11_nfold_injection_check.py`); the residue itself is isolated by
$s\,\zeta_*^{(m)}(s)\to-m/12$, confirmed by the tail-carrying test $s[R^{(m)}(s)+\tfrac{m}{12}\zeta(s+1)]\to\tfrac m{12}$
(the constant is exactly the truncated harmonic tail, i.e. the pole lives entirely in $\zeta(s+1)$).*

The critical strip is equally rigid: at $s=\tfrac12$ only $m=1$ collapses. For $m=1$ the
tree-function identity $\sum_n n^n u^n/n!=1/(1+W(-u))-1$ (Thm 11.3) turns $\zeta_*(\tfrac12)$ into the
elementary $-\tfrac23\sqrt{2\pi}$ (Cor. 11.4). For $|m|\neq1$ the Mellin summand is
$n^{mn}/(n!)^{|m|}$, a *generalised hypergeometric* $_{1}F_{|m|}$-type (Nörlund) object, with no
elementary collapse; the critical values $\zeta_*^{(m)}(\tfrac12)=\sum n^{-1/2}/\Gamma^*(n)^{m}$
($m=2,3,4$: $-1.869\ldots,\,-2.062\ldots,\,-2.247\ldots$ as Abel-values) are new transcendental
constants. Finally the modular defect of §11.8 scales linearly: for
$\vartheta_*^{(m)}(t)=\sum_ke^{-\pi n^2t}/\Gamma^*(n)^m$ one has
$\psi^{(m)}(t):=\sum_n(1-\Gamma^*(n)^{-m})e^{-\pi n^2t}=-\tfrac{m}{24}\log(\pi t)+c_m+o(1)$
($m=1$ gives exactly the $c_\psi=0.0158421629$ of (11.17); the log-coefficient $-\tfrac{m}{24}$ is the
$m$-fold of the $m=1$ value, since $1-\Gamma^{*-m}\sim\frac m{12n}$), so $F_*^{(m)}(s)$ has its double
pole at $s=0$ amplified by $m$ — the "how far from modular" defect is graded by $m$.

**Reading.** *Nothing* new of the $m$ appears past $m=1$: the closed Lambert-$W$ form, the exact
annihilation of $\zeta(\tfrac12)$, and the value $-\tfrac23\sqrt{2\pi}$ are all **$m=1$-only**, because
the tree function $\sum n^nu^n/n!$ is the unique member of the family $\sum n^{mn}u^n/(n!)^m$ that is
elementary. What the grading *does* deliver is a clean bookkeeping: the pole at $s=0$ (residue
$-m/12$), the logarithmic modular defect ($-m/24$), and the vanishing-critical-value mechanism are all
rigid functions of the integer $m$, with cancellation ($m<0$) the exact mirror (sign flip) of
injection ($m>0$). This is worth recording because it says the injection/cancellation duality of
Chapters 10–11 is not an isolated pair but a $\mathbb{Z}$-indexed family whose *only* privileged
member is $m=1$.

*Source: `numerics/ch11_nfold_injection_check.py` (added 2026-11-07).*

---

**Transition.** The cancellation/injection pair closes the $\Gamma^*$ programme of Chapter 8: the
cancellation is the classical Abel–Plana formula, the injection is its Lambert-$W$ mirror. Neither
produces a new route to the critical line; both sharpen the dictionary between $Y_e$ and $\zeta$.
Next: [Chapter 14](13_Ladder_Critical_Line.md) (the half-integer ladder) and
[Chapter 14](14_Open_Problems.md).

---

## 11.15 The reciprocal sector, the $Y_o/Y_e$ closure, and the reverse route

> **Part II pointer (2026-11-25).** §11.15.1 (the $Y_o/Y_e$ closure) and §11.15.3 (the reverse route and the Borel sum) are the
> bridge's *analytical* core and now also appear, assembled, as **[Parts/Part2_Probabilistic_Bridge.md](Parts/Part2_Probabilistic_Bridge.md)**
> (§3 and §11). They remain here unchanged (this file is the single source for the chapter's numbered lemmas). §11.15.2/4/5/6
> stay in Część III. The beta-prime `Remark 11.15f` is likewise duplicated there as `Remark 7.1 (=Remark 11.15f)` (§7).

This closing section records the *reciprocal* half of the injection/cancellation duality — the objects
that survive when $1/\Gamma^*$ (rather than $\Gamma^*$) is kept in every slot — together with the two
structural **negative** results that delimit how far any of it reaches toward $\zeta$. The one genuinely
new lemma is the signed measure of $1/\Gamma^*$ (Prop. 11.13); the rest is an honest accounting of where
each route collapses to a classical formula or to a tautology. *Sources of this section:
`notes/FORMULA_zeta_from_YoYe_2026-11-23.md`; `notes/NOTE_recsig_signed_measure_2026-11-23.md`;
`numerics/REPORT_borel_mirror_ladder.md`; script
[`numerics/ch_recsig_signed_measure.py`](numerics/ch_recsig_signed_measure.py).*

> **Label disambiguation (2026-11-25 editorial).** The letters in **Remark 11.15a**–**Remark 11.15f** are a
> flat series of six remarks on §11.15; they do **not** continue the `a`/`b` sub-labels of `Prop. 11.13b`,
> `Cor. 11.14a`, `Cor. 11.16a`, `Lemma 11.17a` or `Cor. 11.17b`. (The session notes and `AGENTS.md` refer to
> these results under a different, provisional lettering — e.g. `Cor 11.15a`, `Prop 11.15`, `Prop 11.15b`,
> `Prop 11.15c`, `Cor 11.15d` — which does not align with the `a`–`f` labels used here.) The labels in this
> section are the authoritative ones.

### 11.15.1 The $Y_o/Y_e$ closure is a lower incomplete gamma ratio

The two Binet/Schwarz representations of $Y_e$ and $Y_o$ meet the inverse-Laplace route of Chapter 10
through a single elementary simplification.

**Lemma 11.12 (the $Y_o/Y_e$ ratio collapses).** *For $\operatorname{Re}s>0$, with $Y_e(1/s)=\Gamma^*(s)$
(Def. [2.12](02_Ye_Function.md)) and $Y(1/s)=\sqrt{2s/\pi}\,e^s s^{-s-1}\Gamma(1+s,s)$ (Thm. [3.4](03_Y_Function.md)),*

$$\boxed{\;\frac{1}{2s}\Bigl(1-\frac{Y_o(1/s)}{Y_e(1/s)}\Bigr)
=\frac{\gamma(1+s,s)}{s\,\Gamma(1+s)}=\frac{P(1+s,s)}{s}\;}\tag{11.29}$$

*i.e. $1-Y_o/Y_e=2\,\gamma(1+s,s)/\Gamma(1+s)=2P(1+s,s)$, where $\gamma(\cdot,\cdot)$ is the lower
incomplete gamma and $P$ its regularised form. Verified to $2.9\times10^{-41}$ (real and complex $s$).*

*Proof.* With $Y_o=Y-Y_e$, it suffices to compute $Y(1/s)/Y_e(1/s)$. From $Y_e(1/s)=\Gamma^*(s)$
and $Y(1/s)=\sqrt{2s/\pi}e^s s^{-s-1}\Gamma(1+s,s)$,

$$\frac{Y(1/s)}{Y_e(1/s)}
=\frac{\sqrt{2s/\pi}\,e^s s^{-s-1}\Gamma(1+s,s)}{\Gamma(1+s)e^s/(\sqrt{2\pi}\,s^{s+1/2})}
=2\,\frac{\Gamma(1+s,s)}{\Gamma(1+s)} .$$

Hence $\frac{Y_o}{Y_e}=\frac{Y}{Y_e}-1=2\frac{\Gamma(1+s,s)}{\Gamma(1+s)}-1$, and since
$\Gamma(1+s,s)=\Gamma(1+s)-\gamma(1+s,s)$ this is $1-2\frac{\gamma(1+s,s)}{\Gamma(1+s)}$; therefore
$1-\frac{Y_o}{Y_e}=2\frac{\gamma(1+s,s)}{\Gamma(1+s)}$, and (11.29) follows on dividing by $2s$. $\square$

The only **new** content of the author's base inverse-Laplace identity
$\mathcal L^{-1}[\tfrac1{2s}(1-Y_o/Y_e)]=T_1+\tfrac12+T_3+T_4$ is therefore this realisation: the
four-term ladder is, on the left, nothing but $P(1+s,s)/s$ — the *elementary* regularised incomplete
gamma. The ladder itself is the coverage identity of [Thm. 6.18](06_Zeta_Connections.md) at $a=\tfrac12$;
it is **asymptotic, not exact pointwise** (see 11.15.3 below).

**Remark 11.12a (the product $Y_o(z)\,Y_e(-z)$ is one signed incomplete-gamma tail, with its saddle at
the Choi phase).** Because $Y_e$ is involutive — $Y_e(-z)=1/Y_e(z)$ (Thm. [2.6](02_Ye_Function.md#25-functional-relations))
— multiplication by $Y_e(-z)$ reduces the odd function to the *ratio* $Y_o/Y_e$, and Lemma 11.12
collapses that ratio to a single difference of regularised incomplete gammas ($s=1/z$):

$$\boxed{\;Y_o(z)\,Y_e(-z)=\frac{Y_o(z)}{Y_e(z)}=Q(1+s,s)-P(1+s,s)=\frac{\Gamma(1+s,s)-\gamma(1+s,s)}{\Gamma(1+s)}=1-2P(1+s,s)\;}\tag{11.29a}$$

i.e. the *signed* tail $\tfrac{1}{\Gamma(1+s)}\int_0^\infty\operatorname{sgn}(t-s)\,t^s e^{-t}\,dt$ (upper
tail minus lower). Two comments.

(1) **The saddle.** The master action $O(v)=-v-\log(1-v)$ (the odd phase) carries the saddle
$O(0)=0$, $O'(0)=0$, $O''(0)=1$ — exactly the Choi phase $\varphi(u)=u-1-\log u$ with
$\varphi(1)=0$, $\varphi'(1)=0$, $\varphi''(1)=1$ (Remark [4.4e](04_Yo_Function.md)) read at $u=v+1$. Hence

$$\boxed{\;Y_o(1/s)\,Y_e(-1/s)=1-\sqrt{\tfrac{2}{\pi}}\,\frac{s^{1/2}}{\Gamma^\*(s)}\int_0^1 e^{-s\,O(v)}\,dv\;}\tag{11.29b}$$

with the saddle at the endpoint $v=0$ ($\leftrightarrow u=1$). Verified to $10^{-41}$ over
$s\in[0.3,5]$ both against $P(1+s,s)=\gamma(1+s,s)/\Gamma(1+s)$ and against the signed tail.

(2) **The zero set is the self-referential median.** $Y_o(z)Y_e(-z)=0\iff P(1+s,s)=\tfrac12$, i.e. $s$
equals Choi's median $\lambda_{1+s}$ of $\Gamma(1+s,1)$. This closes the two *archived* threads
`Thrash/05_Zeta_From_Product.md` and `Thrash/12_Hankel_Contour_FuncEq.md`, whose bilateral zeta-ladder
$\sum_n\tfrac{(-1)^{n+1}}{\pi}\zeta(\tfrac12-n)z^{n+1/2}$ is the *formal (Gevrey-1, asymptotic)* expansion of
this one signed tail — not an exact pointwise identity (cf. the caveat above). *Source:
`numerics/ch_YoYe_neg_saddle_2026-11-26.py`.*

### 11.15.2 The signed measure of $1/\Gamma^*$ (the one new lemma)

Direction E of the notes resolves the *third* slot of the $Y_e$-injection: the discrete remainder
$R(s)=\sum_{n\ge1}n^{-s}(1/\Gamma^*(n)-1)$ of (11.5) admits an explicit single-integral form via a
signed Stieltjes measure.

**Proposition 11.13 (signed measure of the reciprocal defect).** *Let $f(z)=1-\frac1{\Gamma^*(z)}$,*
*analytic on $\mathbb C\setminus(-\infty,0]$, real on $\mathbb R^+$, and $f(z)=O(z^{-1})$ as
$z\to\infty$. Its Stieltjes inversion is purely continuous, with explicit density*

$$\boxed{\;1-\frac{1}{\Gamma^*(z)}=\int_0^\infty\frac{d\nu(t)}{z+t},\qquad
\nu'(t)=\frac{\Gamma^*(t)}{\pi}\,\sin(2\pi t)\;,}\qquad \operatorname{Re}z>0 .\tag{11.30}$$

*Proof.* By Stieltjes inversion $\nu'(t)=-\tfrac1\pi\operatorname{Im}f(-t+i0)$. At $z=-t+i0$ one has
$\log z=\ln t+i\pi$, so $z^{z+1/2}=t^{1/2-t}(\sin\pi t+i\cos\pi t)$ and $e^{-z}=e^t$; hence
$\operatorname{Im}\frac1{\Gamma^*(-t+i0)}=\sqrt{2\pi}\,t^{1/2-t}e^t\,\frac{\cos\pi t}{\Gamma(1-t)}$.
Euler reflection $\frac1{\Gamma(1-t)}=\frac{\Gamma(t)\sin\pi t}{\pi}$ and
$t^{1/2-t}e^t\Gamma(t)=\sqrt{2\pi}\,\Gamma^*(t)$ give $\nu'(t)=\frac1\pi\Gamma^*(t)\sin(2\pi t)$. $\square$

Two structural facts distinguish this from the even side. (i) **No atoms:** $\Gamma(1+z)$ sits in the
*numerator* of $\Gamma^*$, so $\tfrac1{\Gamma^*}(-n)=0$ at every negative integer and $f$ is regular
there — in contrast to the even CM decomposition (2.5 of the note), which carried
$\delta_0+\sum_n na_n\delta_n$. (ii) **Infinite total variation:** $\Gamma^*(t)\to1$, so
$\nu'(t)\sim\tfrac1\pi\sin(2\pi t)$ does not decay and the Stieltjes transform is only conditionally
convergent — the sign is carried by the same Fourier sine factor that is the "reciprocal defect".

Substituting the measure into the Dirichlet series closes $R$:

$$\boxed{\;R(s)=-\frac1\pi\int_0^\infty\Gamma^*(t)\,\sin(2\pi t)\,K_s(t)\,dt\;,\qquad
K_s(t)=\sum_{n\ge1}\frac{n^{-s}}{n+t}=\int_0^\infty e^{-tu}\,\operatorname{Li}_s(e^{-u})\,du\;,}\tag{11.31}$$

valid for $\operatorname{Re}s>0$ (dominated convergence; $K_s(t)\sim\zeta(s)/t$ at $\infty$ matches the
Robbins bound $0<1-\frac1{\Gamma^*(n)}<\frac1{12n}$). Anchors re-derived from (11.31):
$R(\tfrac12)=-0.2107310076110795$, $R(\tfrac32)=-0.105747074054488$, $R(2)=-0.094325576470972$.
Assembling (11.30)–(11.31) with the Lambert form (11.8) of $\zeta_*$ and the $E$-relation of
Remark 2.10.2 closes the third slot:

**Corollary 11.13a (pure-integral form).** *For $1<\operatorname{Re}s<\tfrac32$, $\zeta(s)$ is a sum of
three explicit integrals,*

$$\zeta(s)=\sqrt{2\pi}\,E\bigl(\tfrac32-s\bigr)+\int_0^\infty\frac{x^{-s}}{\Gamma^*(x)}\,dx
+\frac1\pi\int_0^\infty\Gamma^*(t)\sin(2\pi t)\,K_s(t)\,dt , \tag{11.32}$$

*with each term meromorphic in $\operatorname{Re}s>0$ (the continuation of the $E$-term given by
$\sqrt{2\pi}E(\tfrac32-s)=\zeta_*(s)-\int_0^\infty x^{-s}/\Gamma^*(x)dx$). In particular it reaches the
critical line, $\operatorname{Re}s=\tfrac12$.* The collapse of (11.32) to a *single* Lambert integral
remains **OPEN**; but by §11.15.3 any such single integral is forced to be Hermite's, so this is an
open packing problem, not a new identity about $\zeta$.

**Caution (two distinct signed measures).** The reciprocal measure $\nu$ of (11.30) carries the
*inverse-Stirling* coefficients $\{+\tfrac1{12},+\tfrac1{288},-\tfrac{139}{51840},\dots\}$ (ascending,
$z\to\infty$). The odd Bernstein measure $\mu_{\rm odd}=\delta_0+\mu_c-\sum_n(na_n)\delta_n$ of
$\rho_{\rm odd}$ (Remark [4.7h](04_Yo_Function.md)) carries instead the rational moments
$-E(m)$: $B_{m-1}=-E(m)$ for $m\ge2$, with the lone exception $m=1$. They must not be identified —
they are the two faces of $\Gamma^*$ under two different Mellin windows (cf. [Remark 8.7.4](08_Product_Formula_F.md#87-mellin-transform-and-the-möbius-lift)).

### 11.15.3 The reverse route and the Borel sum: two structural negatives

**Negative 1 (reverse $\zeta\to W$ is a tautology).** The mirror of §11.4–§11.5 — recovering the Lambert
weight from $\zeta$ — gives, exactly,

$$\frac{2\pi i}{\Gamma(\tfrac32-s)\sqrt{2\pi}}\Bigl[\zeta(s)+R(s)-M(s)\Bigr]
=\Phi(\tfrac32-s),\qquad M(s):=\int_0^\infty\frac{x^{-s}}{\Gamma^*(x)}\,dx ,\tag{11.33}$$

$=$ the master-action weight factor of [§8.7.5](08_Product_Formula_F.md#87-mellin-transform-and-the-möbius-lift). This is **true and exact**
(verified $5\times10^{-12}$), but the inversion does *not* pass through $\zeta$: replacing $x=1+u+\log u$,
$u=W(e^{x-1})$, recovers the Lambert weight $W/(1+W)$ **tautologically** (that substitution *is* its
definition), and all non-trivial $W$-content is carried by the explicit $\Gamma^*$ corrections $R(s)$ and
$M(s)$ — never by the diagonal $\zeta$. A naive Mellin bridge fails for the same reason the
"ProductLog-Mellin is fake" ([Remark 2.10.1](02_Ye_Function.md)) does: the two-sided Laplace transform of
the weight $g(x)=W(e^{x-1})/(1+W(e^{x-1}))$ is $\hat g(t)=e^{-t}t^{t-1}\Gamma(1-t)$, a **pure** $\Gamma$
factor with **zero** $\zeta$. This is a *different* reverse bridge from the self-reciprocal Hankel one of
[§7.3.1](07_Hankel_Contour.md) (there: discrete ladder $F_H$, weight $n^{n-1}e^{-n}/n!$; here: continuous
$\Phi$, Stieltjes/Perron–Mellin); they share only the tree coefficient. **Verdict: CLASSICAL mechanism,
new only as a mirror framing.**

**Negative 2 (Borel sum of $T_3+T_4$ does not close).** The divergent mirror ladder $T_3+T_4$ of the base
identity (§11.15.1) is Gevrey-1; its Borel transform is **unambiguous** (singularities at $\xi=\pm z\pm2\pi i$,
off the real Laplace axis) and sums cleanly to $\sim10^{-13}$, but the sum reproduces optimal truncation,
**not** the exact residual $R(z)$:

| $z$ | Borel$[T_3+T_4]$ | exact $R(z)$ | gap |
|---|---|---|---|
| $0.5$ | $-0.065857348811309$ | $-0.02646703741354$ | $+0.03939$ |
| $1$ | $-0.068255819486303$ | $-0.03686464089407$ | $+0.03139$ |
| $2$ | $-0.071979577897948$ | $-0.04996002837108$ | $+0.02202$ |
| $3$ | $-0.074190097682228$ | $-0.05781210409482$ | $+0.01638$ |

The gap is $10^2$–$10^4\times$ the resummation error bar and is unchanged by Borel summation. The identity
$\mathcal L^{-1}[P(1+s,s)/s]=T_1+T_2+T_3+T_4$ therefore holds **asymptotically only**; $R(z)$ is a separate,
smooth function. Its pointwise form is now resolved — *Source:*
[`numerics/ch11_Rz_closed_2026-11-23.py`](numerics/ch11_Rz_closed_2026-11-23.py).* Write
$R(z)=f(z)-T_1(z)-\tfrac12$ where $f(z)=\mathcal L^{-1}[P(1+s,s)/s]$. Then:

**Proposition 11.13b (pointwise form of $R$).** *The piece $f(z)$ admits the single-integral closed form*

$$f(z)=\frac1\pi\int_0^\infty e^{-tz}\,\bigl(-\rho(t)\bigr)\,dt,\qquad
\rho(t)=\operatorname{Im}\bigl[s^{s}e^{-s}\gamma^*(1+s,s)\bigr]_{s=-t+i0},\qquad \rho(n)=0\ \ \forall n\in\mathbb Z_{\ge0},\tag{11.38}$$

*(a Stieltjes transform: the only singularity of $s^{s}e^{-s}\gamma^*(1+s,s)$ is the branch point $s=0$; verified against
independent Talbot inversion to $10^{-12}$–$10^{-14}$). The coefficient ladder of $P$ is sharper than the 2026-11-23 pre-erratum
reading: the saddle representation splits as $P(1+s,s)=\tfrac{s^{1/2}}{\sqrt{2\pi}\Gamma^*(s)}\int_0^1 e^{-s\\,O(v)}\\,dv$ with
$O(v)=-v-\log(1-v)$, so the parity split is carried by the **$Q$-ladder** $Q(s)=P(1+s,s)\Gamma^*(s)=\tfrac12+\sum_j q_j s^{-j/2}$,
i.e. $q_{2m}=(-1)^m c_m/2$ (inverse-Stirling, even sector) and $q_1=2E(1)$, $q_{2m-1}=(-1)^{m-1}E(m)/2$ for $m\ge2$ (tree moments, odd
sector). The **$P$-ladder itself has a vanishing even part**, $P(1+s,s)=\tfrac12+\sum_{n\ge1}a_{2n-1}s^{-(2n-1)/2}$ with
$a_{2n}=0$, *proven* by the Bose reflection $\Gamma^*(z)\Gamma^*(-z)=1/(1-e^{-2\pi iz})$ (which forces $C(s)C(-s)=1-e^{-2\pi is}$, no
negative powers); the odd coefficients read $a_{2n-1}=p_n/\sqrt{2\pi}$ with
$p=(-\tfrac23,\tfrac{23}{270},-\tfrac{23}{3024},-\tfrac{259}{77760},\tfrac{17984}{12629925},\dots)$. Thus **the incomplete-gamma ratio is the
pure-odd object, and $\Gamma^*$ is what injects the even (Stirling) content** — the parity split, resolved exactly. *Source:
[`numerics/ch11_watson_ladder.py`](numerics/ch11_watson_ladder.py) (erratum to `NOTE_Rz_closed`).**

The residual is a genuine nonzero function, and each side is *separately* closed: $f$ is a Stieltjes transform, while the series for
$T_1+T_2=T_1+\tfrac12$ is convergent with radius $2\pi$ (its $\Gamma(\tfrac32+i)$ denominators cancel the factorial growth) and
$T_3+T_4$ is the divergent Gevrey-1 part — they do not collapse to a single elementary object (**NEGATIVE**: no simpler closed form
for $R(z)$ itself exists beyond (11.38)). Asymptotics (derived, not fitted): $R(z)\sim-0.0378445752\,\sqrt z$ as $z\to0$;
minimum $-0.0657302$ at $z\approx6.5$ (correcting the earlier "near $z=6$", whose $z\gtrsim7$ values were a truncated-series
artefact); and $R(z)\sim-\tfrac{\zeta(3/2)}{2\pi\sqrt\pi}\,z^{-1/2}=-0.2345744854\,z^{-1/2}$ as $z\to\infty$ (with $f\sim1/z^2$
subdominant).

**Remark 11.15a (the structural negative, summed).** Across four independent routes — (i) forward
$Y_o/Y_e\to\zeta$, (ii) the "single Lambert integral for $\zeta$", (iii) the Borel sum of $T_3+T_4$, and
(iv) the reverse $\zeta\to W$ — the same pattern is now *certain*: in this master-action circle (the two
sheets of $\Gamma^*$) the Lambert content is always carried by an elementary $\Gamma$ factor (a "fake"
hazard), and the diagonal $\zeta$ always collapses to the Bose/Hermite kernel. $W$ and $\zeta$ never enter
a non-trivial identity; they are coupled only through the explicit $\Gamma^*$ corrections. This does not
yield a new representation of $\zeta$ — it *explains why none exists* along these routes, and isolates the
arithmetic in the non-diagonal objects ($R$, $\mu_{\rm odd}$, the mirror ladder).

### 11.15.4 The Lambert–$W$ tree form of $\zeta$, convergent and cancellation-free

The single **positive** outcome of the reciprocal-sector investigation is the observation that $\zeta_*$
carries its Lambert content through the *tree* function (not through the branch values $W_k(-1)$, which lie
at the singularity of their own generating function — see Remark 11.15c). This gives a convergent,
cancellation-free representation of $\zeta$ by $W$, in sharp contrast to the divergent poly-Bernoulli series
of Komatsu–Liptai–Mező.

**Proposition 11.14 ($\zeta(s)$ via the Lambert–$W$ tree function).** *Let $T(x)=-W_0(-x)=\sum_{n\ge1}n^{n-1}x^n/n!$
be the Cayley tree function and $a_n=n^{n-1}e^{-n}/n!$ its coefficient at $x=e^{-1}$. Then*

$$\boxed{\;a_n=\frac{n^{n-1}e^{-n}}{n!}=\frac{1}{\sqrt{2\pi}\,n^{3/2}\,\Gamma^*(n)}=\frac{Y_e(-1/n)}{\sqrt{2\pi}\,n^{3/2}}\;}\qquad (\max_n\,\text{diff}=2\times10^{-53}),\tag{11.34}$$

*and, for $\operatorname{Re}s>1$,*

$$\boxed{\;\zeta(s)=\zeta_*(s)-R(s)=\sqrt{2\pi}\sum_{n\ge1}a_n\,n^{\,3/2-s}-R(s)\;},\qquad
\zeta_*(s)=\sum_{n\ge1}\frac{n^{-s}}{\Gamma^*(n)},\quad R(s)=\sum_{n\ge1}n^{-s}\Bigl(\tfrac1{\Gamma^*(n)}-1\Bigr),\tag{11.35}$$

*with the first sum convergent for $\operatorname{Re}s>0$ and $R(s)$ for $\operatorname{Re}s>0$ — no cancellation,
$\zeta_*$ dominating and $R$ a small correction. The tree form of $\zeta_*$ is*

$$\zeta_*(s)=\frac{\sqrt{2\pi}}{\Gamma(s-\tfrac12)}\int_0^1\bigl[-w-\log(1-w)\bigr]^{s-\tfrac32}\,dw ,\tag{11.36}$$

*(the master-action form of Thm. 11.3, written in the inverse-tree variable $w=-W(-e^{-1-t})$).*

**Corollary 11.14a (rational tree moments).** *For $m\ge0$,
$\zeta_*\bigl(\tfrac32+m\bigr)=\sqrt{2\pi}\,M_m$ with $M_m=\sum_{n\ge1}n^{n-1-m}e^{-n}/n!\in\mathbb Q$, and*

$$M_0=1,\quad M_1=\tfrac12,\quad M_2=\tfrac5{12},\quad M_3=\tfrac7{18},\quad M_4=\tfrac{1631}{4320},\quad M_5=\tfrac{96547}{259200},$$

*computed by the substitution $x=e\,Te^{-T}$, $dx/x=(1-T)dT/T$, which turns the $m$-fold iterate of
$\int_0^x(\cdot)dt/t$ on $T(-x/e)$ into the rational recurrence $P_0(T)=T$, $P_m(T)=\int_0^T P_{m-1}(\tau)(1-\tau)d\tau/\tau$,
$M_m=P_m(1)$; hence $M_m\to e^{-1}$ from above. Verified with the Hurwitz tail (see below) to
$10^{-42}$–$10^{-51}$.*

**Remark 11.14b (the undamped partner $\mathrm{Bel}(s)$ of $\zeta_\*$, and the Bell–tree doubling).** Removing the Stirling
damping $e^{-n}$ from $\zeta_\*$ gives the *undamped* partner (entire, integer reads = Bell numbers),
$\mathrm{Bel}(s):=\sum_{n\ge1}n^{-s}/\Gamma(n)=\sum_{n\ge1}n^{1-s}/n!$ with $\mathrm{Bel}(1-m)=e\,\mathrm{Bell}_m$ (Dobinski; $\mathrm{Bell}=(1,1,2,5,15,52,\dots)$).
The damping $1/\Gamma^\*(n)=\sqrt{2\pi}n^{n+1/2}e^{-n}/n!$ is thus the operator that turns the (divergent) tree series into the
rational tower $M_m$, and its removal gives the integer Bell tower. The two faces are carried by the one Lambert object
$\Phi(x)=-W(-x/e)=x\,e^{\Phi-1}$: offspring Poisson(1) moments are $\mathrm{Bell}_m$ (forward), progeny Borel(1) inverse moments are $M_m$
(inverse), with tilt $n^{n-1}e^{-(n-1)}$ the Galton–Watson rating and $[v^m]F_H/\pi^2=(-1)^m M_m/m!$. Through the scaled-gamma
duplication $\Gamma^\*(z)\Gamma^\*(z+\tfrac12)=e^{1/2}(z/(z+1/2))^z\Gamma^\*(2z)$, the branch $\tfrac32-m$ doubles onto the odd-integer
lattice $\{3-2m\}$ — but the odd zetas $\zeta(2m+1)$ are *derivatives* ($-\psi^{(2m)}(1)/(2m)!$), never values of
$\Gamma/\Gamma^\*$, so this doubling moves arguments only and cannot synthesize $\zeta(\text{odd})$. *Source:
see [Problem 14.43](14_Open_Problems.md).*

> **Notation note (2026-11-29).** This object is written $\mathrm{Bel}(s)$ (Bell–Dirichlet series) to avoid a collision with the
> existing Bose–Binet constants $\Xi_k$ (§11.15.6) and with the Bernoulli numbers $B_{2m}$; the Bell numbers are $\mathrm{Bell}_m$,
> never a bare $B_m$.

**Caution (the divergent resummation trap).** The tail of $\zeta_*$ must be carried by the asymptotic
Hurwitz ladder $\sum_k c_k\,\zeta(s+k,N{+}1)$ with the inverse-Stirling $c=(1,-\tfrac1{12},\tfrac1{288},\tfrac{139}{51840},\dots)$,
valid *as a tail* (large $N$) only. Writing $1/\Gamma^*(n)=\sum_k c_k n^{-k}$ and summing from $n=1$ gives the
**divergent** Gevrey-1 Stirling series, off by a constant $\approx4.9\times10^{-4}$ independent of $s$ — the
same "asymptotic, never quote it as an identity" distinction the manuscript records for the ladder (8.6a).
Anchors re-derived with the tail: $R(2)=-0.09432557647097$, $R(3)=-0.08455307857045$ (new),
$R(\tfrac32)=-0.105747074054488$ (correcting the two spurious final digits of the earlier
$-0.105747074054512=\sqrt{2\pi}-\zeta(\tfrac32)$), each recovering $\zeta(s)$ to $10^{-42}$–$10^{-47}$.

### 11.15.5 The analytic structure of $\zeta_*$: order 1, Hadamard product, and the corrected zero law

The lifted zeta $\zeta_*$ is a genuinely new meromorphic object; its growth and factorization were recorded
this session. *Source: [`numerics/ch11_zetastar_structure.py`](numerics/ch11_zetastar_structure.py).*

**Proposition 11.16 (order and Hadamard factorization of $\zeta_*$).** *$\zeta_*$ is meromorphic of order 1
with infinite type, and*

$$\boxed{\;\zeta_*(s)=-\frac1{12}\,e^{(-12c_0-1+\gamma)s}\,\frac{\Gamma(s)}{1-s}\;\Pi_{\rm real}(s)\,\Pi_{\rm complex}(s)\;},\qquad
c_0=\gamma_0^*=-0.5398928156574\dots,\tag{11.37}$$

*with $\Pi_{\rm real}(s)=\prod_{z\in\mathbb R\,:\,\zeta_*(z)=0}(1-s/z)e^{s/z}$ and
$\Pi_{\rm complex}(s)=\prod_{\operatorname{Im}\rho^*>0}(1-s/\rho^*)(1-s/\overline{\rho^*})e^{2s\operatorname{Re}(1/\rho^*)}$ the
conjugate-pair product over the **complex** zeros $\rho_n^*=\rho_n+\delta_n$ (real **and** complex, see Cor. 11.16a and
Remark 11.16b). Equivalently $C=f(0)=-\tfrac1{12}$ (exact) and
$B=f'(0)/f(0)=-12c_0-1+\gamma=6.0559294527903859165\dots$, for the genus-1 entire reduction
$f(s)=\zeta_*(s)(1-s)/\Gamma(s)=C\,e^{Bs}\,\Pi_{\rm real}(s)\,\Pi_{\rm complex}(s)$.*

**Corollary 11.16a (corrected zero law — two zeros per odd gap).** *The residue sequence $r_j$ at the poles
$s=1-j$ has the sign pattern $(+,-,+,+,-,-,+,\dots)$, i.e. signed pairs. Therefore in each gap $(-n,-n+1)$:*

> **two zeros for odd $n$, one zero for even $n$**, and $N(T)\sim\tfrac32\,T$ (verified: $N=3,6,9,12,15$ at $T=2,4,6,8,10$).

*This corrects the "one zero per gap" claim of the 2026-11-13 notes, which missed the second root of each odd
gap ($-0.2233351$ in $(-1,0)$, $-2.9608870$ in $(-3,-2)$, $\dots$). The first 21 zeros run from $-0.2233351$
through $-13.6587921$; every **negative-axis** zero is real (two per odd gap, one per even gap) **and** — since
2026-11-25 — there is a *second* family of **complex** zeros $\rho_n^*=\rho_n+\delta_n$,
$\operatorname{Re}\rho^*\in(0.527,0.555)$, the $R$-perturbations of the Riemann zeros (Remark 11.16b below). The Hadamard product
(11.37) is verified at value level (real and complex, $O(1/N)$ tail from $\sum 1/z_n^2\sim\tfrac32/N$); the
log form $\log\zeta_*=a+bs+\log\Gamma(s)-\log(1-s)+\sum_n[\log(1-s/z_n)+s/z_n]$ is clean on the real axis, and
branch-caveated in the complex plane (the per-term logs are not mutually principal-branch aligned).*

**Remark 11.16b (two-factor Hadamard; $f\notin\mathcal{LP}$ — erratum 2026-12-02).** Because $1/\Gamma(s)$ vanishes
exactly at the non-positive integers (the $\zeta_*$ poles it cancels), the entire reduction
$f=\zeta_*(1-s)/\Gamma$ inherits **every** zero of $\zeta_*$ — real and complex. Since $\zeta_*$ has complex zeros
$\rho_n^*$ (right of the line), $f$ has complex zeros, hence **$f\notin\mathcal{LP}$**; the Laguerre–Pólya claim of
Remark 11.15b(ii) is withdrawn. The correct genus-1 factorisation is

$$f(s)=C\,e^{Bs}\;\Pi_{\rm real}(s)\;\Pi_{\rm complex}(s),\qquad C=-\tfrac1{12},\quad B=-12c_0-1+\gamma,$$

with $\Pi_{\rm real}(s)=\prod_{z\in\mathbb R}(1-s/z)e^{s/z}$ and
$\Pi_{\rm complex}(s)=\prod_{\operatorname{Im}\rho^*>0}(1-s/\rho^*)(1-s/\overline{\rho^*})e^{2s\operatorname{Re}(1/\rho^*)}$;
$B$ is unchanged by the insertion (both factors are canonically normalised — value $1$, log-derivative $0$ at $s=0$).
*Source: `numerics/ch_laguerre_polya_fix_2026-12-02.py`.*

**Remark 11.16c (delimitation of the complex zero families of $E$; mirror of [Remark 2.10.4](02_Ye_Function.md)).** The split
$$\sqrt{2\pi}\,E(s)=\zeta(\tfrac32-s)+C(s),\qquad
C(s)=\Delta(\tfrac32-s)-\sqrt{2\pi}\int_0^\infty\varphi_s(x)\,dx,\qquad \Delta(w)=\zeta_*(w)-\zeta(w),$$
has a **meromorphic** correction $C(s)$; on $0\le\operatorname{Re}s<\tfrac32$ its polar terms are the simple poles at $s=0$ and $s=\tfrac12$. It supplies neither a global non-vanishing statement nor a uniform smallness bound. A Rouché comparison therefore requires $|C(s)|<|\zeta(\tfrac32-s)|$ on the chosen contour. The argument-principle and Newton computation on $[0.25,2]\times[0,60]$ certifies $13$ Riemann-image zeros of $E$ near $\operatorname{Re}s\approx0.96$ **only in that box**, not a global bijection. Independently, the Bohr zeros of $\zeta_*$ induce a second infinite family of $E$-zeros asymptotically accumulating near $\operatorname{Re}s=\tfrac32-\sigma_0\approx0.467$; these are asymptotic accumulations, not generally the exact reflected points $\tfrac32-\rho$, because the integral term remains in $C(s)$.

**Remark (no Euler product).** Because $1/\Gamma^*(n)$ is **not** multiplicative, $\zeta_*$ has **no Euler
product**, and its entire "arithmetic" is carried by the **full** zero spectrum — the real zeros $\{z_n\}$ **and**
the complex zeros $\{\rho_n^*\}$ (Remark 11.16b) — in contrast to
$\zeta$, whose content is *dual* (primes $\leftrightarrow$ nontrivial zeros). This is the structural reason
Proof of "no functional equation" (OP-11.3, one-sided pole lattice) and "no Euler product" reduce to the same
fact: $\zeta_*$ is asymmetric in a way $\zeta$ is not.

**Proposition 11.17 (reflection reduction of $\zeta_*$ — the zeros are those of a $\sin$-modulated Mellin
transform).** *From the full form $\zeta_*(s)=\tfrac{\sqrt{2\pi}}{\Gamma(s-\tfrac12)}G(s)$ and Euler reflection
$\Gamma(s-\tfrac12)\Gamma(\tfrac32-s)=\pi/\sin\pi(s-\tfrac12)$, one has exactly*

$$\boxed{\;\zeta_*(s)=-\sqrt{\tfrac2\pi}\,\Gamma(\tfrac32-s)\,\cos(\pi s)\,G(s)\;}\qquad
G(s)=\int_0^1[-w-\log(1-w)]^{s-3/2}\,dw ,\tag{11.37a}$$

*so on the negative axis ($\Gamma(\tfrac32-x)>0$ for $x<0$) the zeros of $\zeta_*$ coincide with those of
$H(s)=\cos(\pi s)G(s)=-\sin(\pi a)M_\rho(a)$, $a=s-\tfrac12$ — the Mellin transform of the **completely monotone**
tree density $\rho=(1-w)/w$, $w=1+W_0(-e^{-1-t})$, modulated by $\sin$. Pole bookkeeping: $G$ has poles on the whole
half-integer lattice $\{1,\tfrac12,0,-\tfrac12,\dots\}$ ($\rho$ expands in half-integer powers, since $w\sim\sqrt{2t}$), and
$\cos(\pi s)$ cancels exactly the strict half-integer poles, leaving $H$ with simple poles only at the integers — matching
$\zeta_*$; $\operatorname{Res}_{s=1-j}H=-\sqrt{\pi/2}\,r_j/\Gamma(j+\tfrac12)$. Verified to $10^{-52}$ on the negative axis.
This is the correct zero-regularity setting (a real Mellin transform, no zeta, no RH), and it carries the two sign lemmas
below.* *Source: [`numerics/ch11_zetastar_monotone.py`](numerics/ch11_zetastar_monotone.py).*

**Lemma 11.17a (sign lemmas — asymmetric resolution; the odd/unimodal half survives, the even/monotone half is refuted).** On a gap
$(-n,-n+1)$ with endpoint residues $r_n$ (right) and $r_{n+1}$ (left), the *exact* Laurent boundary signs are
$\zeta_*'\to\operatorname{sign}(r_n),\operatorname{sign}(r_{n+1})$ and $\zeta_*''\to-\operatorname{sign}(r_n),+\operatorname{sign}(r_{n+1})$
(`NOTE_signregular_d2_2026-12-02`). Hence an **odd** gap (opposite signs) has $\zeta_*''$ of the **same sign at both ends**
$\Rightarrow$ $\zeta_*'$ monotone $\Rightarrow$ unimodal $\Rightarrow$ at most **two** zeros (exactly two by the even-parity
of the residue pairs); an **even** gap (same signs) has $\zeta_*'$ of the **same sign at both ends**, which *would* give
monotonicity *if* the endpoint sign propagated to the interior. **It does not.** The exact branch-cut census
(`NOTE_Hbridge_synthesis_2026-12-02`; the finite-$J$ recombination diverges already at $x\simeq15.4$) counts turning points
directly for $n=17..30$: every *odd* gap has exactly $1$ turning point (**Lemma B holds** to $n=29$), but every *even* gap
$n=18..30$ has $2$ — a shallow interior wiggle (dps-50: $\zeta_*'\colon +0.80\to-0.15\to+0.44$, amplitude $\simeq6.8\cdot10^{-3}$)
— while still holding exactly **one** zero by the independent parity/spacing law (Thm ZS.6; the wiggle never adds a zero).
So the **even-gap monotonicity mechanism (Lemma A) is FALSE from $n=18$**, but its *conclusion* (one zero per even gap)
survives via the parity law, not via monotonicity; the **odd-gap unimodality (Lemma B) remains the single OPEN** global
sign-regularity statement (verified to $n=29$), now reduced to propagating the exact odd-gap boundary sign of $\zeta_*''$
across the open gap — a sign-regularity theorem for $M_\rho$ (Mellin transform of a completely monotone density) that no
ready-made Pólya-frequency/Bernstein–Widder theorem covers for the half-integer pole lattice. **Status: boundary signs
exact; Lemma B verified/open, Lemma A refuted; "≤2 zeros per gap" (the zero *count*) independently PROVEN** (Thm ZS.6).

**Corollary 11.17b (the one-object collapse: $\zeta_*$ as a completely-monotone Dirichlet series).** *The tree density
$\rho(t)=(1-w)/w$, $w=1+W_0(-e^{-1-t})$, has an **exact discrete Bernstein measure** — via the tree identity $T/(1-T)=\sum_n n^n x^n/n!$ —*

$$\rho(t)=\sum_{n\ge1} n\,a_n\,e^{-nt},\qquad a_n=\tfrac{n^{n-1}e^{-n}}{n!},\tag{11.37b}$$

*so its Mellin transform factorises as $M_\rho(a)=\Gamma(a+1)\,S(a)$ with*

$$S(a)=\sum_{n\ge1} a_n\,n^{-a},\qquad \zeta_*(s)=\sqrt{2\pi}\,S(s-\tfrac32),\tag{11.37c}$$

*a positive-coefficient Dirichlet series, completely monotone in $a=s-\tfrac32$ above the abscissa $a=-\tfrac12$; the
tree-moment values are $S(m)=M_m$ ($\tfrac12,\tfrac5{12},\tfrac7{18},\dots$, Cor. 11.14a). Equivalently $S(a)=\tfrac1{\Gamma(a+1)}\int_0^1[-w-\log(1-w)]^a\\,dw$,
and the density satisfies the **Riccati equation** $\rho'=-\rho(1+\rho)^2$, which carries the entire arithmetic of the tree. The
sharp negative: **total positivity** of the Mellin kernel $n^{-s}=e^{-s\ln n}$ (Schoenberg–Karlin variation-diminishing,
`arXiv:2307.11822`, `2408.01755`) gives only $S^-(\zeta_*)\le0$ **in $\operatorname{Re}s>1$** — a tautology that does not transport
across the abscissa to the negative axis where the sign lemmas live; and **complete monotonicity alone is provably insufficient**
(atomic CM densities have Mellin transforms with arbitrarily many real zeros between poles). The obstruction to a global proof
of "≤2 zeros per gap" is therefore *not* generic CM or kernel total positivity — it lives entirely in the analytic continuation
past the abscissa. **That obstruction was tested from the ODE side and is now a clean negative:** the flagged Sturm/second-order
route closes *nothing* — by the pole-count theorem, none of $S$, $G$, $H$ is D-finite ($S$ has poles at every negative
half-integer, an unbounded set, whereas a solution of a polynomial-coefficient linear ODE has finitely many poles), so **no
finite linear ODE exists**; the Riccati seed $\rho'=-\rho(1+\rho)^2$ Mellin-transforms to a *nonlinear* convolution
$(a+1)M_\rho(a)=M_\rho(a+1)+2I_2+I_3$ and does not linearize (the cubic term blocks $\rho=-w'/w$); and the always-present Sturm
normal form $H''+qH=0$ has $q=\pi^2\sec^2(\pi s)-(H'/H)^2-(\log M_\rho)''$ with a **simple pole at every zero of $H$** and a
non-sign-definite ($\log M_\rho)''$ on the continuation, so no constant/sign-definite comparison applies. The one positive datum:
the minimum consecutive-zero spacing of $H$ is **$\to\tfrac23$** (verified $0.697\to0.667$, gaps $n\le16$), comfortably $>\tfrac12$,
the exact threshold — so "≤2 zeros per gap" is *equivalent to* that single global spacing bound, now pinned as the target.
*Source: [`numerics/ch11_signregular.py`](numerics/ch11_signregular.py),
[`numerics/ch11_sturm_zeta.py`](numerics/ch11_sturm_zeta.py).**

**Remark 11.15b (two-sided Laplace / log-concavity, and the Laguerre–Pólya classification — two further
routes to the separation statement, both negative).** Two additional attacks on the OPEN separation
"no gap $(-n,-n+1)$ holds $>2$ zeros" were carried out (`numerics/ch11_bm_laguerre.py`), each closing at a clean reformulation plus a rigorous negative.

*(i) Two-sided Laplace / Beurling–Malliavin.* The change $p=\ln t$ turns the Mellin measure exactly:
$t^{s-3/2}\rho(t)dt=e^{-p/2}\rho(e^p)\cdot e^{sp}\,dp$, so with the **log-concave** density
$\phi(p)=e^{-p/2}\rho(e^p)$ (positive, strictly decreasing, $\phi\sim e^{-p}/\sqrt2$ at $-\infty$,
$(\log\phi)''=e^p(1+\rho)^2\,[2e^p\rho(1+\rho)-1]<0$ — PF$_2$), one has

$$G(s)=\int_{-\infty}^{\infty}\phi(p)\,e^{sp}\,dp,\qquad \text{and}\qquad
\phi'=-\tfrac12\phi-e^p\phi\,(1+e^{p/2}\phi)^2 .$$

So $G$ (equivalently the zero-set of $\zeta_*$ on $x<0$) is the analytic continuation of the Laplace transform
of a strictly log-concave density. **But the route cannot yield a separation bound, for one clean reason:**
$\zeta_*$ has **infinite type** (Prop 11.16), and the Landau/Beurling–Malliavin upper-uniform-density bound
($\le$ type$/\pi$) is vacuous for infinite type; also $\phi$ is not a normalized PF$_\infty$ density (it is
non-integrable and $G$ converges only on $s>1$, not in a strip through $0$), so Schoenberg–Edrei does not
produce the reciprocal-LP spacing structure. Density (average $\tfrac32$) is known; separation is strictly
stronger.

*(ii) Laguerre–Pólya class — WITHDRAWN (erratum 2026-12-02).* The earlier claim here that
$f=(1-s)\zeta_*/\Gamma$ "has all zeros real and lies in the Laguerre–Pólya class" is **false**: $f$ inherits the
**complex** zeros $\rho_n^*$ of $\zeta_*$ (Remark 11.16b), so $f\notin\mathcal{LP}$. The correct statement is the
**two-factor** Hadamard product of Remark 11.16b. The underlying *separation* question ("$\le2$ real zeros per negative
gap", spacing $>\tfrac12$) is unaffected and still open (Lemma 11.17a); the LP/Turán route itself is vacuous for a
different reason than recorded before — its *premise* (all-real zeros) no longer holds, not merely its conclusion.

**Status: the separation "$\le2$ zeros/gap" remains OPEN**, now pinned as the single statement — the minimum
consecutive-zero spacing of $H$ stays $>\tfrac12$ — reachable, if at all, only by a *quantitative* (not
existence) sign-regularity / Turán statement of one order beyond the exhausted TP/CM/Sturm/LP machinery.

### 11.15.6 Two classifications (the divergent series, and the θ-route)

**Remark 11.15c (Komatsu–Liptai–Mező is evaluated at its own branch point — CLASSICAL).** The
poly-Bernoulli representation $\zeta(s)=\sum_{n\ge0}B^{(s)}_{n,\ge2}\,\frac{(W_k(-1))^n}{n!}$ ($k\in\{0,-1\}$,
[KLM 2016]) is *true* but term-by-term **divergent**: its generating function
$G(t)={\rm Li}_s(1-t-e^{-t})/(1-t-e^{-t})$ has its polylog branch point exactly at $t=W_k(-1)$ (where
$1-t-e^{-t}=1$), i.e. **on** the circle of convergence $|t|=|W_0(-1)|=1.3746$. Inside the disk the series
converges to ${\rm Li}_s(1-t-e^{-t})/(1-t-e^{-t})\ne\zeta(s)$; at $t=W_k(-1)$ it diverges. The elegance is the
evaluation of a function at its own singularity — the value is $\zeta(s)={\rm Li}_s(1)$ by definition, so the
series is *circular* (the $\zeta$ sits inside the definition of $B^{(s)}_{n,\ge2}$). It is quoted here only as
classical context; the convergent tree form (Prop. 11.14) is the analogous $W$-statement without the
singularity conflict.

**Remark 11.15d (threading Bose/$\theta$ through $\xi$ does not meet $\Phi/E$ — NEGATIVE/CLASSICAL).**
Attempting to substitute the Bose reflection $\Gamma^*(it)\Gamma^*(-it)-1=\tfrac1{e^{2\pi t}-1}$ into the
$\theta$-integral of $\xi$ gives no route to the weight factor, for three decisive reasons:
(i) $\Phi/E=2\pi i/\Gamma(s)$ is a definitional tautology (zero zeta content); (ii) the two Mellin windows
close on *different* arguments — $\int(\sum e^{-n^2\pi t})t^{s-1}dt=\pi^{-s}\Gamma(s)\zeta(2s)$ (even, quadratic)
vs $\int(\Gamma^*\Gamma^*-1)t^{s-1}dt=(2\pi)^{-s}\Gamma(s)\zeta(s)$ (Bose, linear) — so neither yields $\Phi$ or
$E$; (iii) $\theta$ lives on the even sector ($\zeta(2n)$, Bernoulli/Stirling/$\Gamma^*$/tree) while $E$ lives
on the odd branch ($\zeta_*$, half-integer, $C[2m-1]$) — the parity wall. The $\theta$-sum reproduces $\xi(s)$
directly (Riemann 1859, the $\zeta(2s)$ ladder), and "zeros of $\xi(2s)$ on $\operatorname{Re}s=\tfrac14\iff$RH"
is the standard "zeros of $\xi$ on $\operatorname{Re}s=\tfrac12$" under $s\mapsto2s$ — a change of variable, not
a reduction. The genuine $\Phi\Gamma^2$-nonvanishing reduction belongs to the lift (§8.7.5), where $\theta$
enters only as the multiplier $\xi(2s)$.

**Remark 11.15e (the França–LeClair $W$ is the *even-sector* $W$ — the parity split realized as one closed formula).**
The inversion of the Riemann–von Mangoldt count $N(T)=\tfrac{T}{2\pi}\ln\tfrac{T}{2\pi e}+\tfrac78+O(T^{-1})$ produces the
França–LeClair approximation $t_n\approx 2\pi(n-\tfrac{11}{8})\big/W\!\big(\tfrac{n-11/8}{e}\big)$ for the height of the
$n$-th nontrivial zero. By the argument principle on $\xi(s)$ this splits exactly as
$$N(T)=\tfrac1\pi\,\theta(T)+1+S(T),\qquad
\theta(T)=\operatorname{Im}\ln\Gamma(\tfrac14+\tfrac{iT}2)-\tfrac T2\ln\pi,\qquad S(T)=\tfrac1\pi\arg\zeta(\tfrac12+iT),$$
so the Lambert $W$ enters **only** through the inversion of the $\theta$ (Gamma–Stirling, **even**) part: solving
$x\ln x=c$ is $x=c/W(c/e)$, and the constants $\tfrac78,\tfrac{11}{8}$ together with the Stirling corrections
$\tfrac1{48t},\tfrac7{5760t^3},\dots$ of $\theta$ are precisely the inverse-Stirling/Bernoulli (even-sector) coefficients of this
manuscript. The Gram point $g_n=\theta^{-1}(n\pi)$ is the "zero" of the pure even sector, and Gram's law (that $\rho_n$
"usually" lies between $g_{n-1}$ and $g_n$) states exactly that **the even sector supplies the skeleton and the odd
(arithmetic) sector the jitter**. Numerics (dps 25): the F–L residual at $t_n$ ($+0.39,-0.37,+0.48,\dots$) and $S(t_n)$
($+0.55,-0.57,-0.39,\dots$) are the *same* $O(1)$ scale, both oscillating with no systematic decay — the residual **is**
$S(T)$, not the Stirling part. In the language of this chapter this is Remark 11.15d realized as an explicit $W$-formula:
the zeros of $\xi$ are "Stirling–Gram candidates (inverted by $W$) perturbed by the arithmetic $S(T)$", and $\zeta_*$ is the
object *without* the perturbation — $N(T)\sim\tfrac32T$ is linear, the zeros lie on the integer lattice, and there is **no $W$
in its inversion**, because the $\Gamma$-factor $1/\Gamma(s-\tfrac12)$ there contributes a $\cos(\pi s)$ modulation (Prop. 11.17),
not a $T\ln T$ growth. **Verdict: CLASSICAL (França–LeClair 2011); the $W$ lives on the even side and does not yield a new
representation of $\zeta$.**

**Remark 11.15f (the half-zeta ladder's Mellin kernel is the beta-prime$(\tfrac12,\tfrac12)$ statistic — structural
reframing, not a new $\zeta$ identity).** The cold denominator $1/\cos(\pi W)$ of the half-zeta ladder's Mellin
transform (direction B, [§11.15.1](#11151-the-y_oy_e-closure-is-a-lower-incomplete-gamma-ratio),

$$M[T_1](W)=\frac{\zeta(1+W)}{2\cos(\pi W)\,\Gamma(1-W)},\qquad -\tfrac12<\operatorname{Re}W<0,$$

is, by the centered Euler reflection $B(\tfrac12+W,\tfrac12-W)=\Gamma(\tfrac12+W)\Gamma(\tfrac12-W)=\pi/\cos(\pi W)$,
the **moment Mellin** $\widetilde{\mathcal M}[f_{1/2,1/2}](W)=\int_0^\infty x^W f(x)\,dx$ of the beta-prime density of
shapes $(a_1,a_2)=(\tfrac12,\tfrac12)$, i.e.

$$M[T_1](W)=\frac{\zeta(1+W)}{2\,\Gamma(1-W)}\,\widetilde{\mathcal M}\bigl[f_{1/2,1/2}\bigr](W),\qquad
f_{1/2,1/2}(x)=\frac{x^{-1/2}}{\pi(1+x)}.$$

That density is exactly the **Snedecor $F_{1,1}$** distribution — the ratio of two independent $\chi^2_1$, i.e. the
**square of a standard Cauchy** (three realisations verified to $10^{-62}$). The significance is purely structural,
three exact layers. (1) *The "sin/cos denominator" of RMT is not ad hoc:* it is the Euler reflection of $\Gamma$, the
Mellin transform of the gamma-ratio (beta-prime) statistic; $1/\cos$ is its centered (half-integer) instance. (2) *The
shape $\tfrac12$ is forced — and unique:* the front factor $z^{1/2}$ of $T_1$ shifts the RMT variable $s\mapsto W=s-\tfrac12$,
turning the cold $\sin$ kernel (reflection point $s=\tfrac12$) into the $\cos$ kernel centered at $W=0$; symmetry
$W\leftrightarrow-W$ forces $a_1=a_2$, and only $a=\tfrac12$ reproduces $\pi/\cos(\pi W)$ exactly (at $s=0.2$ the ratio
$B(a+s,a-s)/B(a,a)$ over $1/\cos(\pi s)$ is $2.36,1.12,\mathbf{1.00},0.90,0.86$ for $a=\tfrac14,\tfrac25,\tfrac12,\tfrac34,1$).
(3) *Self-reciprocity is the functional equation:* $F_{1,1}$ satisfies $X\stackrel d=1/X$, the probabilistic shadow of
$s\leftrightarrow1-s$ after centering. The $\zeta(1+W)$ factor stays **separate** and unmixed (the same verdict as the
"ProductLog Mellin is fake" [Remark 2.10.1](02_Ye_Function.md)): the statistic realises only the $\Gamma$-reflection scaffold,
so this identifies the *denominator's provenance* and is **not** a route to RH. *Source:
[`numerics/ch_betaprime_mellin_2026-11-25.py`](numerics/ch_betaprime_mellin_2026-11-25.py).*

**Remark 11.15g (the ProductLog ↔ PolyLog(1/2) ↔ half-zeta ↔ $Y_e-Y_o$ master kernel, and why the median adds no
new $\zeta$).** The author's tree identity — $z\mapsto\operatorname{ProductLog}[-e^{-1-z}]$ on one side, the
half-zeta ladder and $\operatorname{Li}_{1/2}$ on the other — meets the $Y_o/Y_e$ closure of §11.15.1 through a
single **master kernel**. With $Y_e(1/s)=\Gamma^*(s)$ and $Y_o(1/s)=\sqrt{2/\pi}\,s^{-1/2}(1-\theta_s)$, define

$$K(s)=\frac{\sqrt{\pi/2s}}{Y_e(1/s)\sqrt{2\pi s}}\,\bigl(Y_e(1/s)-Y_o(1/s)\bigr) .$$

Since $1-Y_o/Y_e=2P(1{+}s,s)$ (Lemma 11.12), the numerator factor $Y_e(1/s)$ **cancels the denominator exactly**:

$$\boxed{\;K(s)=\frac{P(1{+}s,s)}{s}=\frac{\gamma(1{+}s,s)}{s\,\Gamma(1{+}s)}\;}\qquad(\text{verified }1.4\times10^{-42}) .\tag{11.39}$$

This is the *elementary object* $\mathcal L^{-1}[\tfrac1{2s}(1-Y_o/Y_e)]$ of direction B, but reached through the
**tree** (the Lambert series $\operatorname{ProductLog}(x)=\sum_n Y_e(-\tfrac1n)\tfrac{-(ex)^n}{n\sqrt{2\pi n}}$,
Cor. 2.9.5), so it records the tree↔PolyLog link *explicitly*. Its ILT decomposes as $\tfrac12$ (the $T_2$ constant,
visible as the "$+1/2$" of the author's final form) $+\,T_1$ (half-zeta ladder) $+\operatorname{Li}_{1/2}$-convolution.

**The median enters only as the defect from $\tfrac12$.** Substituting the Choi integral (a median integration
by parts) gives the exact split

$$K(s)=\frac{1}{2s}\;-\;\frac{1}{\sqrt{2\pi}\,s^{3/2}\,\Gamma^*(s)}\int_0^{\lambda(s)-s}e^{-v}\bigl(1+\tfrac vs\bigr)^{s}\,dv ,\tag{11.40}$$

and the median's implicit function $\lambda(s)$ absorbs into the median condition itself: since
$P(1{+}s,\lambda(s))=\tfrac12$,

$$\int_s^{\lambda(s)}t^s e^{-t}\,dt=\Gamma(1{+}s)\bigl[\tfrac12-P(1{+}s,s)\bigr]\;\Longrightarrow\;
1-\theta_s=\sqrt{2\pi}\,s^{1/2}\,\Gamma^*(s)\,\bigl[\tfrac12-P(1{+}s,s)\bigr],\qquad(\text{verified }0\text{--}9\times10^{-41}).$$

Hence $\lambda(s)$ **cancels** — the ILT of the Choi integral is the ILT of a closed form carrying the $\Gamma^*$
ladder $1/(\sqrt{2\pi}s^{1/2}\Gamma^*(s))$, which is delta-type (only $s^{-k}$ powers, no poles), so a *clean* ILT
exists **only after the $Y_e$ division** — i.e. on the $\Gamma^*$-free ratio $P/s$. **What survives is the
coefficient lattice, not a new function:** the PolyLog ladder
$\operatorname{Li}_{1/2}(e^{-z})=\sqrt\pi/\sqrt z+\sum_{k\ge0}\zeta(\tfrac12-k)(-z)^k/k!$ has coefficients
$\zeta(\tfrac12-k)=2^{1/2-k}\pi^{-1/2-k}\cos\tfrac{\pi(1/2+k)}2\,\Gamma(\tfrac12+k)\,\zeta(\tfrac12+k)$ (verified $10^{-42}$)
— i.e. the **upper** half-integers $\zeta(\tfrac12+k)$, the same $\zeta_*$ lattice as the tree moments $E(m)$
(triple unification) and the median asymptotics $\rho_r=\tfrac{(-1)^r}{2}E(r{+}1)$. One lattice, four objects; and
the "summable limits" idea is a clean negative (the defect $1-\theta_n\to\tfrac23=C[1]$ does not vanish, so no
tiling into $\int_0^\infty$). **Verdict: repackaging — $\zeta$ enters only through the $T_1$/RMT ladder, never
through the median.** *Source:
[`numerics/ch_median_master_kernel_2026-11-26.py`](numerics/ch_median_master_kernel_2026-11-26.py),
[`numerics/ch_choi_ilt_2026-11-26.py`](numerics/ch_choi_ilt_2026-11-26.py),
[`numerics/ch_productlog_median_lattice_2026-11-26.py`](numerics/ch_productlog_median_lattice_2026-11-26.py).*

