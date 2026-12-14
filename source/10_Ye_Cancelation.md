# 10. The $Y_e$-Cancellation Programme

*Source: `MainScripts/7_Cancelation.nb` (primary, cells 1–248), together with the former sections
§8.18 (`08B18_Ye_Cancellation_Fourier.tex`), §7H (`08H_Hankel_Ye_Cancellation.md`),
§7I (`08I_Ye_Cancellation_Synthesis.md`), §7J (`08J_Continuous_Index.md`) and the draft
`09_Ye_Cancellation.md`. Those files were merged into this chapter on 2026-10-27 and moved to
`Thrash/ye_cancellation_sources/`. Verification script for the new material:
`numerics/ch08_F6_cancellation_check.wl`.*

**Label concordance.** Old labels remain valid through this table.

| old | new | old | new |
|---|---|---|---|
| Box 7I.1 (= Formal Prop. 6.10, `thm:yec`) | Box 10.1 | Thm 7I.8 (= Thm 7H.1) | Thm 10.6 |
| Lemma 7I.2 (`lem:diagonal`) | Lemma 10.2 | Thm 7I.9 (= Lemma 7H.4) | Thm 10.7 |
| Lemma 7I.4 (`lem:kernel`) | Lemma 10.3 | Cor 7I.10 (= Cor 7H.5) | Cor 10.8 |
| Thm 7I.5 (`thm:fourier`) | Thm 10.4 | Thm 7I.11 (= Thm 7H.8) | Thm 10.9 |
| Lemma 7.1, 7.3 (draft 09) | Lemma 10.12, 10.13 | Thm 7J.3, Prop 7J.5, 7J.8, Thm 7J.10 | §10.11 |
| OP-1 … OP-12 (§7I.9) | OP-1 … OP-12 (§10.12) | new | OP-13, OP-14 |

---

## Contents

* **10.0** What "Ye cancellation" means — overview and status
* **Part I — The partial-fraction identity and its two derivations** (former §8.18, §7H, §7I)
  * 10.1 Main identity · 10.2 Route A: residues and the Mellin kernel · 10.3 Route B: Hankel contour
* **Part II — The mirror route of `7_Cancelation.nb`** (former draft 09 + the notebook)
  * 10.4 Starting point · 10.5 Mirror, inverse Laplace and the $\Gamma(2,\cdot)$ cancellation ·
    10.6 Abel–Plana / ProductLog form · 10.7 $G_e$-averaging: the $\Gamma^*$ cancellation and the arccot ·
    10.8 Fourier transform: the formula $F_6$ · 10.9 Analysis of the $F_6$ chain · 10.10 The Möbius test
* **Part III — Continuous index** (former §7J) — 10.11
* **10.12** Open problems · **10.13** Summary · **10.14** Provenance

---

## 10.0 What "Ye cancellation" means

In every form below the same thing happens: an object built from $Y_e$ (equivalently from the scaled
Gamma function $\Gamma^*$, since $Y_e(1/z)=\Gamma^*(z)$ and $Y_e(-1/n)=1/\Gamma^*(n)$) appears twice,
once directly and once through its inverse, and the two copies annihilate. What survives is a
$Y_e$-free expression built from half-integer zeta values.

There are three realisations of this mechanism in the manuscript:

1. **Partial-fraction form (Part I).** In
   $\sum_n\bigl[1-Y_e(z)Y_e(-1/n)\bigr]/\bigl(\sqrt n(1-nz)\bigr)$ every diagonal pole $z=1/n$ is
   removed because $Y_e(1/n)Y_e(-1/n)=1$. Route B shows that this "1" is the residue at $t=0$ of a
   Hankel contour.
2. **Kernel form (Part II, the notebook).** The inverse-Gamma kernel
   $G_e(u)=1-\pi u\cot\pi u+\log(\pi u\csc\pi u)$ is averaged against a function containing
   $\Gamma^*(\pm it)$. Lemma 10.13 makes the average equal to $1/\Gamma^*$, so $\Gamma^*$ drops out and
   only elementary functions plus $\zeta(\tfrac12\pm k)$ remain. The chain ends in the formula $F_6$
   (§10.8).
3. **Continuous index (Part III).** The cancellation is valid for every $\operatorname{Re}\nu>0$,
   not only on the lattice. The summation over the index is not, and the summation is what carries
   $\zeta$.

### Status at a glance

| statement | status | evidence | § |
|---|---|---|---|
| Box 10.1 (partial-fraction form of $S_-$) | **verified, not proved** (OP-1) | rel. dev. $4.9\cdot10^{-9}$ … $4.7\cdot10^{-8}$ | 10.1 |
| Lemma 10.2 diagonal cancellation | **proved** | bracket $\to0$ at truncation rate | 10.1 |
| Lemma 10.3 Mellin kernel | **proved** | $\le1.5\cdot10^{-14}$ | 10.2 |
| Thm 10.4 Fourier–Mellin form, Cor 10.5 critical line | **conditional** (H1–H3); numerically confirmed 2026-10-27 (OP-5/OP-6) | $10^{-15}$ (real $s$), $1.2\cdot10^{-11}$ ($t=1$) | 10.2 |
| Thm 10.6–10.9 (keyhole, pairing, residue, reflection) | **proved** | $\le5\cdot10^{-26}$ | 10.3 |
| $F_3$ reduction ($\Gamma(2,\cdot)$ cancellation, $a=-\tfrac14$) | **verified** (notebook) | plots/point values | 10.5 |
| $F_4(z)=\sqrt{2/\pi}\,\tfrac34-\operatorname{arccot}(2\pi/z)/(\sqrt2\pi^{3/2})$ | **verified** | $10^{-16}$ at $z=1$ | 10.7 |
| $F_6$, integral form (eq. 10.30) | **proved** once corrected (E1); it is the Abel–Plana formula | rel. err. $<10^{-23}$ | 10.8–10.9 |
| $F_6$, closed form with ArcCot and $\sum\zeta(\tfrac12-i)$ (eq. 10.33) | **false as an identity**: approximate only (E2) | residual $2\cdot10^{-2}$ at $u=1$, $10^{-4}$ at $u=20$ | 10.9 |
| Möbius test | the left side is **exact and trivial**, $=-i/(u-i)$; agreement with the right side is only 1–4 % | §10.10 | 10.10 |
| Continuous index: cancellation off-lattice | **proved** | $\le4\cdot10^{-31}$ | 10.11 |
| Continuous index: removal of the index | **impossible** (proved) | — | 10.11 |

*In one sentence:* everything combinatorial is proved, everything analytic is conditional, and the
end formula of the notebook route is, once corrected, the Abel–Plana formula for
$\sum_n n^{-1/2}/(n+iu)$. It is exact, but it contains no information beyond that sum.

---

## Part I — The partial-fraction identity and its two derivations

## 10.1 The main identity

**Conventions.** $Y_e(z)=\pi^{-1/2}\sum_k C[2k]\Gamma(\tfrac12+k)(2z)^k$ is Gevrey-1 divergent. Every
statement about it is read at optimal truncation, or equivalently in the Borel sense. The scaled
Gamma function is $\Gamma^*(z)=\Gamma(1+z)e^z/(\sqrt{2\pi}z^{z+1/2})$, principal branch, with
$Y_e(1/z)=\Gamma^*(z)$ for $z>0$ and $Y_e(-1/n)=1/\Gamma^*(n)=\sqrt{2\pi}n^{n+1/2}e^{-n}/n!$. We write
$\varphi(t)=\log t-t+1$, which is $\le0$ on $(0,\infty)$, has a double zero at $t=1$ and a branch cut
$(-\infty,0]$. Further, $\mathcal A=[0,\infty)$, $\mathcal H$ is the Hankel keyhole around
$(-\infty,0]$, and $S_-(z)=\sum_{m\ge0}\zeta(\tfrac12-m)z^m$. Poles on $(0,\infty)$ need a
prescription: **PV**, **lateral** ($z(1\mp i0)$) or **Abel** ($e^{-\epsilon z}$).
*Editorial:* $E=e$ in quoted Mathematica formulas, the odd extension is $Y_o$ (letter o), and
$\varphi$, $1+x+\log x$ and $-(t-1-\log t)$ are the same exponent.

> **Box 10.1 (Ye cancellation, pointwise form).** For $|z|<1$, $z\notin\{1/n\}$,
> $$
> \boxed{\;S_-(z)=\sum_{n=1}^\infty\frac{1-Y_e(z)\,Y_e(-\tfrac1n)}{\sqrt n\,(1-nz)}-\frac{\pi\,Y_o(-z)\,Y_e(z)}{(-z)^{1/2}}\;}
> \tag{10.1}
> $$
> principal $(-z)^{1/2}$, both sides read at optimal truncation (or with Abel damping).

**Lemma 10.2 (diagonal cancellation).** With
$f_n(z)=[1-Y_e(z)Y_e(-1/n)]/[\sqrt n(1-nz)]$,
$\operatorname{Res}_{z=1/n}f_n=-n^{-3/2}[1-Y_e(1/n)Y_e(-1/n)]=0$.

*Proof.* $\operatorname{Res}_{z=1/n}(1-nz)^{-1}=-1/n$, and the bracket is
$1-\Gamma^*(n)\Gamma^*(n)^{-1}=0$. $\square$

Numerically the bracket is $3.1\cdot10^{-4},-3.9\cdot10^{-7},5.9\cdot10^{-10},1.6\cdot10^{-15},3.4\cdot10^{-41}$
at $n=1,2,3,5,20$. This is exactly the truncation error of the $Y_e$ series.

**Remark (what does not cancel).** Only diagonal residues vanish. Term $n$ keeps poles at $z=1/m$,
$m\ne n$, with residues $[1-Y_e(1/m)Y_e(-1/n)]/(-n^{3/2})$, so any integral of (10.1) along
$(0,\infty)$ needs a prescription (OP-3).

**Verification of Box 10.1** (Richardson in $1/\sqrt N$, $N=3\cdot10^4,10^5$):

| $z$ | $S_-(z)$ | right side | rel. dev. |
|---|---|---|---|
| 0.07 | −1.47502839959816 | −1.47502840681 | $4.9\cdot10^{-9}$ |
| 0.11 | −1.48351843219002 | −1.48351843937 | $4.8\cdot10^{-9}$ |
| 0.23 | −1.50940273019625 | −1.50940280138 | $4.7\cdot10^{-8}$ |

The truncation law is $\text{rel}\cdot\sqrt N\approx0.113$, constant in $N$. The floor at $z=0.23$
equals the optimal-truncation error of $Y_e(0.23)$, so the identity is confirmed to the accuracy of
its own input.

---

## 10.2 Route A: residues, Mellin kernel, transform

**Lemma 10.3 (Mellin kernel).** For $0<\operatorname{Re}s<1$,
$\operatorname{PV}\!\int_0^\infty x^{s-1}(1-nx)^{-1}dx=\pi n^{-s}\cot(\pi s)$.

*Proof.* Substitute $x=t/n$ and split at $t=1$, using $t\mapsto1/t$ on the outer part. This gives
$\int_0^1(t^{s-1}-t^{-s})/(1-t)\,dt=\psi(1-s)-\psi(s)=\pi\cot\pi s$. $\square$
(Errors $1.3\cdot10^{-15}$ … $1.5\cdot10^{-14}$ at four points.)

**Theorem 10.4 (Fourier–Mellin form; conditional).** Let $L$ be the right side of (10.1). Assume
(H1) Box 10.1, (H2) the Ramanujan expansion $L(-x)=\sum_m[m!\zeta(\tfrac12-m)](-x)^m/m!$, and
(H3) that the Mellin transform may be taken block by block. Then for $0<\operatorname{Re}s<1$
$$
\int_0^\infty z^{s-1}L(-z)\,dz=\frac{\pi\,\zeta(\tfrac12+s)}{\sin\pi s}.
\tag{10.2}
$$

*Proof.* Apply Ramanujan's master theorem with $\varphi(-s)=\Gamma(1-s)\zeta(\tfrac12+s)$ and then
$\Gamma(s)\Gamma(1-s)=\pi/\sin\pi s$. $\square$

**Corollary 10.5 (critical line; conditional).**
$\zeta(\tfrac12+it)=\dfrac{i\sinh\pi t}{\pi}\lim_{\sigma\to0^+}\int_0^\infty z^{\sigma-1+it}L(-z)\,dz$.
The limit is linear in $\sigma$ and uniform on compacts in $t$ (OP-5, confirmed 2026-10-27:
$C(t,\sigma)=\zeta(\tfrac12+it)[1+\sigma(\zeta'/\zeta-i\pi\coth\pi t)+O(\sigma^2)]$, a boundary
value with no Abel damping needed), and the transform together with the critical-line value is
numerically confirmed to $\sim10^{-11}$ at $t=1,2,5$ (OP-6). At the interior point $s=\tfrac12+it$, (10.2) gives
$\pi\zeta(1+it)/\cosh\pi t$, a statement about $\zeta(1+it)$ and not about the critical line.

**The printed kernel of the old Theorem 5.8.**
$\zeta(\tfrac12+it)\overset?=\frac{i(1+e^{-2\pi t})}{2\pi}\int_0^\infty z^{-1/2+it}L(z)\,dz$.
Two facts are exact:

* (i) $1+e^{-2\pi t}=1-e^{2\pi i(1/2+it)}$, which is the lip multiplier of Thm 10.9 at
  $z=\tfrac12+it$.
* (ii) The reading with $L(-z)$ is excluded. It would be equivalent to
  $\zeta(\tfrac12+it)=ie^{-\pi t}\zeta(1+it)$, but the ratio is $0.064$, $2.4\cdot10^{-3}$,
  $1.6\cdot10^{-7}$ at $t=1,2,5$.

OP-4 is **closed negatively** (2026-10-27): $L$ is analytic on $(0,\infty)$ since
$1-Y_e(\tfrac1n)Y_e(-\tfrac1n)=0$ exactly (Thm 2.6, measured $\le1.3\cdot10^{-40}$), term $m$ has a
pole only at $z=1/m$; hence there are **no half-residues**, $\mathrm{PV}=$ lateral $=$ the ordinary
integral, and the ip multiplier $\tfrac{i}{2\pi}(1+e^{-2\pi t})$ **must be inserted**, not "emergent"
(Remark 7I.3 retracted).

---

## 10.3 Route B: the Hankel contour of $Y_e(-z)$

**Theorem 10.6 (keyhole representation).** For $\operatorname{Re}z>0$,
$$
Y_e(-\tfrac1z)=\frac{1}{\Gamma^*(z)}=-i\sqrt{\frac{z}{2\pi}}\oint_{\mathcal H}e^{-z\varphi(t)}\,dt .
\tag{10.3}
$$

*Proof.* On the lips, $e^{-z\varphi}=e^{-z}t^{-z}e^{zt}$ gives
$2i\sin(\pi z)e^{-z}z^{z-1}\Gamma(1-z)=2\pi i\,e^{-z}z^{z-1}/\Gamma(z)$. $\square$
(Verified to $5\cdot10^{-26}$ at 9 points.)

**Theorem 10.7 (pairing).** Let $\mathcal A(z)=\int_0^\infty e^{z\varphi}dt=\sqrt{2\pi/z}\,\Gamma^*(z)$
and $\mathcal B(z)=\oint_{\mathcal H}e^{-z\varphi}dt=i\sqrt{2\pi/z}/\Gamma^*(z)$. Then
$$
\boxed{\mathcal A(z)\mathcal B(z)=\frac{2\pi i}{z}}\quad\text{on }\mathbb C\setminus(-\infty,0].
$$

**Corollary 10.8 (the cancellation is the residue at $t=0$).**
$Y_e(1/z)Y_e(-1/z)=-i\mathcal A\mathcal B/(2\pi/z)=1$. Hence the normalisation of Theorem 2.6 is a
consequence of the contour pairing, not an independent axiom. (Verified to $2.6\cdot10^{-26}$ for
$n=1,2,3,5,11,40$. Fed into Cor. 2.9.5 it reproduces Thm 2.9.6 by quadrature alone, at
$8\cdot10^{-26}$.)

**Theorem 10.9 (reflection).** $\Gamma^*(z)\Gamma^*(-z)=1/(1-e^{\mp2\pi iz})$, with the sign chosen
so that $|e^{\mp2\pi iz}|<1$. Theorem 2.6 therefore concerns the *reflected* object
$\Gamma^*(1/|z|)^{\operatorname{sgn}z}$. On the lattice $z=1/n$ the analytic continuation is
$0\cdot\infty$, and the cancellation uses its finite part. **The lattice $\{1/n\}$ is exactly the
singular locus of the naive reflection.** The same multiplier $1-e^{\mp2\pi iz}$ appears as
$\pi/\sin\pi s$ in Thm 10.4, as $\Theta(-z)$ in Thm 2.3, and as the discontinuity of $e^{-z\varphi}$
across the cut. In Part II it reappears as the Bose factor $(e^{2\pi t}-1)^{-1}$ (Lemma 10.12).

**Division of labour.** Route A is primary: only it produces the ladder identity and the transform
to $\zeta$. Route B computes the cancellation instead of assuming it, and identifies the multiplier.
The two routes share the $Y_e$ series and the Gevrey-1 ladder, hence OP-1. "Two independent proofs"
must not be claimed.

| | Route A | Route B |
|---|---|---|
| object | the $n$-sum and its transform | the two $Y_e$ factors |
| cancellation | assumed normalisation | contour residue |
| gives ladder / $\zeta$ on a line | yes / yes (conditional) | no / no |
| gaps | OP-1…OP-7 | OP-1, OP-8…OP-11 |

---

## Part II — The mirror route of `7_Cancelation.nb`

This part documents the notebook chain step by step and then audits its endpoint. Mathematica cell
numbers refer to the plain-text export of the notebook. The input cells appear as pairs, so
"cell $2k$" is the $k$-th input.

## 10.4 Starting point

**The starting formula of the chapter** (notebook, cells 1–2) is
$$
\boxed{\;Y_o(t)=Y_e(t)\sum_{i\ge0}\frac{(-1)^{1+i}\,t^{1/2+i}\,\zeta(\tfrac12-i)}{\pi}
-\sum_{i\ge1}\frac{(-1)^{i}\,t^{1/2-i}\,\zeta(\tfrac12+i)}{\pi}\,Y_e(t,i)\;}
\tag{10.9}
$$
where $Y_e(t,i)$ is the **incomplete even extension**
([Definition 2.16](02_Ye_Function.md#28-the-incomplete-even-extension-y_ezm)), i.e. the tail of the
$Y_e$ series from index $i$ onwards, with the integral form of Theorem 2.18:
$$
Y_e(t,m)=\frac{(it)^m}{2\pi i}\int_0^\infty\frac{e^{-2\pi x}x^{m-1}\Gamma^*(ix)}{1-ixt}dx-\frac{(-it)^m}{2\pi i}\int_0^\infty\frac{e^{-2\pi x}x^{m-1}\Gamma^*(-ix)}{1+ixt}dx .
$$
Both sums are asymptotic (the first is Gevrey-1). Numerically, against the integral form (10.11) of
$Y_o$:

| $t$ | $Y_o(t)$ | (10.9), $K=4$ | $K=8$ |
|---|---|---|---|
| 0.05 | 0.1186786 | 0.1186440 | 0.1186567 |
| 0.1 | 0.1674688 | 0.1674184 | 0.1674355 |
| 0.2 | 0.2358139 | 0.2357393 | 0.2357619 |

At $K=12$ the sums move away again. The agreement is at the level of optimal truncation
($\sim10^{-5}$), as expected for a divergent expansion.

The $Y_o(z)/\sqrt z$ form used below (cell 2) is (10.9) with $Y_e(t,i)\,t^{-i}$ written through
$J_i$. The two integral representations used throughout (cell 8) are
$$
Y_e(z)=1+\frac{1}{2\pi i}\int_0^\infty e^{-2\pi x}\Bigl[\frac{iz\,\Gamma^*(-ix)}{1+ixz}+\frac{iz\,\Gamma^*(ix)}{1-ixz}\Bigr]dx,
\tag{10.10}
$$
$$
Y_o(z)=\frac23\sqrt{\frac{2z}{\pi}}+\frac{1}{2\pi i}\int_0^\infty e^{-2\pi t}\Bigl[\frac{(-1)^{1/4}\sqrt t\,z^{3/2}}{i+tz}\Gamma^*(it)-\frac{(-1)^{3/4}\sqrt t\,z^{3/2}}{i-tz}\Gamma^*(-it)\Bigr]dt,
\tag{10.11}
$$
and the half-zeta form of $Y_o$ (cell 2) is
$$
\frac{Y_o(z)}{\sqrt z}=-\frac{Y_e(z)}{\pi}\sum_{n\ge0}(-1)^n\zeta(\tfrac12-n)z^n-\frac{1}{2\pi i}\sum_{i\ge1}\frac{\zeta(\tfrac12+i)}{\pi}J_i(z),
\tag{10.12}
$$
$$
J_i(z)=\int_0^\infty e^{-2\pi y}\Bigl[\frac{(i/y)^{1-i}\Gamma^*(iy)}{i+yz}-\frac{(-i/y)^{1-i}\Gamma^*(-iy)}{-i+yz}\Bigr]dy .
$$
The $n$-series is asymptotic. It is used only after resummation by the **coverage identity**
(cells 4, 192):
$$
\sum_{i\ge0}\zeta(\tfrac12-i)(-s)^i+\frac{\pi}{\sqrt s}=\int_0^\infty e^{-t}\operatorname{Li}_{1/2}(e^{-ts})\,dt=\sum_{n\ge1}\frac{1}{\sqrt n(1+ns)},
\qquad
\sum_{i\ge0}\frac{\zeta(\tfrac12-i)(-z)^i}{i!}+\sqrt{\frac{\pi}{z}}=\operatorname{Li}_{1/2}(e^{-z}).
\tag{10.13}
$$

> **Coverage made explicit (2026-10-28).** The first identity of (10.13) is a *Borel* statement: the raw partial
> sums of $\sum_i\zeta(\tfrac12-i)(-s)^i$ converge to nothing, and the $\pi/\sqrt s$ is not a term of the series
> but the subtraction $\int_0^\infty e^{-x}\sqrt{\pi/(sx)}\,dx$ (verified to $10^{-9}$–$10^{-5}$ at optimal
> truncation). The derivation, the Bessel lemma $\frac1{2\pi i}\int t^{-1}e^{t-a/t}dt=J_0(2\sqrt a)$, and the
> Hankel images the substitution produces in Chapter 7 are in
> [§7.4.4](07_Hankel_Contour.md#744-the-polylog-coverage-form-of-the-ige0-block).
>
> **What the loop does with it (corrected same day).** Substituting the coverage form *inside the Hankel loop* is
> not neutral: the poles of $\sum_n n^{-1/2}(1+nt)^{-1}$ sit at $t=-1/n$, i.e. **on** the cut of the keyhole, so
> the loop winds around them and collects their full residues. The loop image of the block is therefore
> $\mathcal H[B]=\frac1{\sqrt{\pi z}}-\frac1\pi\sum_n e^{-z/n}n^{-3/2}=-\widetilde{\mathcal F}/(\pi c)$ — the
> $Y_e$-*cancelled* object of §7.5, not $1/\sqrt{\pi z}$. In other words the substitution performs the $Y_e$
> cancellation automatically; the $\Gamma^*(n)$ weights of (7.8) come back only by evaluating
> $Y_e(-1/n)=1/\Gamma^*(n)$ on the cut. Verified to $2\cdot10^{-19}$
> ([§7.4.5](07_Hankel_Contour.md#745-left-and-right-of-the-cut-what-the-loop-can-and-cannot-see),
> checks (K5)–(K7) of `numerics/ch06_coverage_checks.py`).

## 10.5 Mirror, inverse Laplace, and the $\Gamma(2,\cdot)$ cancellation

**Step 1 (mirror, cells 5–12).** Replace $z\mapsto1/z$ and multiply by $z^{a-1/4}$. The left side
becomes $F_1(z,a)=z^{a-1/4}Y_o(1/z)$. Numerically (cell 12, $a=-\tfrac14$) the left side agrees with
the $\operatorname{Li}_{1/2}$-resummed right side.

**Step 2 (inverse Laplace, cells 15–18).** $F_2(s,a)=\mathcal L^{-1}_{z\to s}F_1$. Every power
$z^{a-3/4-n}$ becomes $s^{n-a-1/4}/\Gamma(n-a+3/4)$, and every Cauchy kernel becomes an incomplete
Gamma function $\Gamma(\tfrac74-a+n,\pm isx)$. The transform is carried out explicitly in
[Appendix A2](A2_HalfZeta_Cancelation.md#a23-the-chain-as-written-in-the-notebook), eq. (A2.5):
a single absolutely convergent integral, $F_2=$ base $+\;(2\pi i)^{-1}\int_0^\infty e^{-2\pi t}
[\dots\gamma(\tfrac34-a,\pm ist)\dots]\mathrm dt$.

**Step 3 ($a=-\tfrac14$, cells 19–36).** With $\Gamma(2,b)=be^{-b}+\Gamma(1,b)$ and
$e^{b}\Gamma(1,b)=1$, all $\Gamma(2,\cdot)$ terms cancel and the reduced function is
$$
F_3(s)=\frac34\sqrt{\frac2\pi}-\frac{1}{2\pi i}\int_0^\infty e^{-2\pi t}\Bigl[\frac{(-1)^{1/4}e^{ist}}{\sqrt t}\Gamma^*(it)+\frac{(-1)^{3/4}e^{-ist}}{\sqrt t}\Gamma^*(-it)\Bigr]dt .
\tag{10.14}
$$
(The constant changes from $\tfrac23$ to $\tfrac34$ in the reduction; this was checked numerically in
cell 28, `T1` vs `T12`.)

**Step 4 (the $\zeta(\tfrac12-n)$ side, cells 39–72).** With
$\int_0^1a^su^{s-1}e^{-au}du=\Gamma(s)-\Gamma(s,a)$ and (10.13), the $n$-sum becomes
$\pi^{-1}\bigl[\sqrt{\pi/s}-\operatorname{Li}_{1/2}(e^{-s})+\dots\bigr]$. The Abel–Plana formula
(cell 62)
$$
\sum_{n\ge1}\frac{e^{-nsu}}{\sqrt n}=\int_1^\infty\frac{e^{-stu}}{\sqrt t}dt+\frac{e^{-su}}2+ie^{-su}\int_0^\infty\frac{1}{e^{2\pi t}-1}\Bigl[\frac{e^{-istu}}{\sqrt{1+it}}-\frac{e^{istu}}{\sqrt{1-it}}\Bigr]dt
\tag{10.15}
$$
turns it into elementary integrals plus Bose-weighted integrals. The kernels of $Y_e(-1/(1\pm it))$
appear through
$2\pi(1-Y_e(-1/z))=\int_0^\infty e^{-2\pi x}\bigl[\Gamma^*(-ix)/(z-ix)+\Gamma^*(ix)/(z+ix)\bigr]dx$
(cell 68).

## 10.6 The ProductLog form

**Lemma 10.12 (reflection on the imaginary axis).** $\Gamma^*(iy)\Gamma^*(-iy)=1/(1-e^{-2\pi y})$ for
$y>0$. This is Thm 10.9 at $z=iy$. Numerically, $\Gamma^*(0.5i)\Gamma^*(-0.5i)=1.0451657053636841=1/(1-e^{-\pi})$.

*Warning (cells 91–92, the `T3` test).* Replacing $\Gamma^*(\pm iy)$ by $\sqrt{2\pi/(\mp iy)}$, i.e.
dropping the factor $(1-e^{-2\pi y})^{-1}$, produces $-6.86\cdot10^{37}i$ instead of $-0.532384i$.
The reflection factor is essential: it is what cancels the Bose factor $(e^{2\pi t}-1)^{-1}$.

**ProductLog identity (cells 80–90).** For $s>0$,
$$
\frac{W(-e^{-1-s})}{1+W(-e^{-1-s})}=-\sum_{n\ge1}\frac{e^{-ns}}{\Gamma^*(n)\sqrt{2\pi n}},
\qquad
\frac{\sqrt{2\pi}\,W(-e^{-1-s})}{1+W(-e^{-1-s})}+\int_0^\infty\frac{e^{-sx}dx}{\sqrt x\,\Gamma^*(x)}
=\frac{\sqrt{2\pi}}2-i\int_0^\infty\frac{\sqrt{2\pi}}{e^{2\pi t}-1}\Bigl[\frac{e^{-ist}}{\Gamma^*(it)\sqrt{2\pi it}}-\frac{e^{ist}}{\Gamma^*(-it)\sqrt{-2\pi it}}\Bigr]dt .
\tag{10.16}
$$
The second identity is checked numerically in cell 90 (`T1[1.5]` = `T2[1.5]`). Substituting it into
(10.14) gives $F_3$ as $\pi^{-1}\bigl[\sqrt{2\pi}/2-i\int(\dots)\bigr]$ plus the $\Gamma^*(\pm ix)$
double integrals plus $-\frac{1}{2\pi i}\sum_i\frac{\zeta(1/2+i)}{\pi}\int y^{i-1}(\dots)$ (cell 88).

## 10.7 $G_e$-averaging: the $\Gamma^*$ cancellation and the arccot

**Lemma 10.13 ($G_e$ representation).** Let $G_e(u)=1-\pi u\cot\pi u+\log(\pi u\csc\pi u)$ on
$(0,1)$. Then $G_e\ge0$, $G_e(0^+)=0$, $G_e(u)=2+\log\frac1{1-u}+o(1)$ as $u\to1^-$, and for
$\operatorname{Re}z>0$
$$
\frac{1}{\Gamma^*(z)\sqrt{2\pi z}}=\int_0^1e^{-zG_e(u)}du,\qquad
\frac{1}{\Gamma^*(-z)\sqrt{-2\pi z}}=\int_0^1e^{zG_e(u)}du .
\tag{10.17}
$$

**The cancellation (cells 95–112).** Define $F_4(z)=\int_0^1F_3(z-G_e(u))\,du$. Inside (10.14) the
$u$-average acts only on $e^{\pm it(z-G_e(u))}$. By (10.17) it produces exactly
$1/(\Gamma^*(\pm it)\sqrt{\pm2\pi it})$, which multiplies the $\Gamma^*(\pm it)$ already present.
**$\Gamma^*$ cancels identically.** What is left is elementary:
$$
\boxed{F_4(z)=\frac34\sqrt{\frac2\pi}-\frac{\operatorname{arccot}(2\pi/z)}{\sqrt2\,\pi^{3/2}}
=\frac{1}{\sqrt{2\pi}}\Bigl(\frac32-\frac1\pi\operatorname{arccot}\frac{2\pi}{z}\Bigr)},\qquad 0<z<2\pi .
\tag{10.18}
$$
At $z=1$: $0.5783708683317006$, against $0.5783708683317005$ from the uncancelled representation.
On the right-hand side the Bose-weighted part becomes elementary — the collapse to (10.18) itself is **pure
$\Gamma^*$ self-cancellation** (Lemma 10.13 + the arctan integral, *no reflection needed*:
`numerics/ch02_ArcCot_collapse.py` re-derives (10.18) from the *uncancelled* $F_3$ using Lemma 10.13 and
the arctan integral alone, verified to $10^{-52}$); Lemma 10.12 (the Bose reflection) enters only in the
Bose-weighted residuals $R_\pm$ of (10.20), not in (10.18). The
$\zeta(\tfrac12+i)$ part becomes, through
$\int_0^\infty y^{i-3/2}e^{-2\pi y\mp iyz}dy=\Gamma(i-\tfrac12)(2\pi\pm iz)^{1/2-i}$,
$$
\frac{1}{2\pi}\sum_{i\ge1}\frac{\zeta(\tfrac12+i)}{\pi\sqrt{2\pi}}\Gamma(i-\tfrac12)\bigl[(z+2\pi i)^{1/2-i}+(z-2\pi i)^{1/2-i}\bigr].
\tag{10.19}
$$
Collecting terms (cell 150) defines
$$
G(z):=F_4(z)-\frac1\pi\Bigl[\frac{\sqrt{2\pi}}2-\sqrt{\frac2\pi}\int_0^\infty\frac{\sin tz}{te^{2\pi t}}dt+R_+(z)+R_-(z)\Bigr]=(10.19),
\tag{10.20}
$$
where $R_\pm$ are the two remaining double integrals (the $\int_0^1dt\int dx$, the boundary term
and the Bose term in $x$, with $\Gamma^*$ already replaced by $1/\sqrt{\pm2\pi ix}$). The
derivative form (cells 114–116) uses the functional equation
$\zeta(\tfrac12+i)\Gamma(\tfrac12+i)(2\pi)^{-1/2-i}\sin\tfrac\pi2(\tfrac12-i)=\tfrac12\,\zeta(\tfrac12-i)$
(the $\cos$-counterpart equals $\tfrac12\tan\tfrac\pi4(1{+}2i)\,\zeta(\tfrac12-i)$) — the **exact**
unilateralization identity, equivalently
$\zeta(s)\Gamma(s)(2\pi)^{-s}e^{-i\pi s/2}=\tfrac12\bigl(1-i\tan\tfrac{\pi s}{2}\bigr)\zeta(1-s)$ at
$s=\tfrac12+i$ (`numerics/ch06_FE_pairing.py`);
to rewrite the sum with $\zeta(\tfrac12-i)\bigl(1-i\tan\tfrac\pi2(\tfrac12+i)\bigr)$.

## 10.8 Fourier transform: the formula $F_6$

Let $\hat G(u)=\frac1{2\pi}\int_{\mathbb R}e^{-iuz}G(z)\,dz$. For $u>0$ only the branch point
$z=-2\pi i$ contributes (close the contour in the lower half-plane). Term by term, (10.19) gives
(cell 160)
$$
\hat G(u)=F_6(u):=\frac{e^{-i\pi/4-2\pi u}}{2\sqrt2\,\pi^{5/2}\sqrt u}\sum_{k\ge0}(-iu)^k\zeta(\tfrac32+k).
\tag{10.21}
$$
The sum converges for $|u|<1$ only. Its continuation to all $u>0$ is
$$
\mathcal S(u):=\sum_{k\ge0}(-iu)^k\zeta(\tfrac32+k)=\sum_{n\ge1}\frac{1}{\sqrt n\,(n+iu)} .
\tag{10.22}
$$
Transforming the left side of (10.20) term by term (cells 162–166) gives the notebook formula
$$
F_6(u)=\frac1{2\pi}\Bigl(\frac{ie^{-2\pi u}}{\sqrt{2\pi}\,u}-\frac1\pi\Bigl[\sqrt{\tfrac2\pi}\frac{i\pi(e^{-2\pi u}+\boxed{e^{2\pi u}})}{u}+\frac{1}{2\pi}\Bigl(-\!\int_0^1\!\frac{(-1)^{1/4}e^{-2\pi u}\sqrt{2\pi}}{\sqrt t\sqrt u(u-it)}dt+\frac{(-1)^{1/4}e^{-2\pi u}\sqrt{\pi/2}}{\sqrt u(u-i)}-i\!\int_0^\infty\!\frac{(-1-i)e^{-2\pi u}\sqrt\pi}{e^{2\pi t}-1}\Bigl[\tfrac{1}{(i+t-u)\sqrt{u-itu}}+\tfrac{1}{(-i+t+u)\sqrt{u+itu}}\Bigr]dt\Bigr)\Bigr]\Bigr).
\tag{10.23}
$$
Simplified (cell 168), and with the **corrected** middle term (§10.9, E1):
$$
F_6(u)=\frac{ie^{-2\pi u}}{2\sqrt2\pi^{3/2}u}-\frac{ie^{-2\pi u}}{\sqrt2\pi^{3/2}u}
+\int_0^1\frac{(-1)^{1/4}e^{-2\pi u}\,dt}{2\sqrt2\pi^{5/2}\sqrt t\sqrt u(u-it)}
-\frac{(-1)^{1/4}e^{-2\pi u}}{4\sqrt2\pi^{5/2}\sqrt u(u-i)}
+\frac{(1-i)e^{-2\pi u}}{4\pi^{5/2}\sqrt u}\,\mathcal J(u),
\tag{10.30}
$$
$$
\mathcal J(u):=\int_0^\infty\frac{1}{e^{2\pi t}-1}\Bigl[\frac{1}{(i+t-u)\sqrt{1-it}}+\frac{1}{(-i+t+u)\sqrt{1+it}}\Bigr]dt .
\tag{10.31}
$$
The notebook then evaluates $\mathcal J$ in closed form (cell 198):
$$
\mathcal J(u)\overset{?}{=}-\frac{2i\operatorname{arccot}\sqrt{u-1-i}}{\sqrt{u-1-i}}+\frac{i}{2(u-i)}-i\sum_{j\ge0}\zeta(\tfrac12-j)(-1)^j(u-1-i)^{-1-j},
\tag{10.32}
$$
and evaluates the $\int_0^1$ term as $\arctan$. This yields the final form (cells 204–206):
$$
\frac{e^{-2\pi u}}{\pi^{5/2}\sqrt u}\Bigl[\tfrac{1-i}{4}\mathcal S(u)+\tfrac{1+i}4\sum_{j\ge0}\zeta(\tfrac12-j)(-1)^j(u-1-i)^{-1-j}\Bigr]
=\frac{ie^{-2\pi u}}{2\sqrt2\pi^{3/2}u}-\frac{i(e^{-2\pi u}+\boxed{e^{2\pi u}})}{\sqrt2\pi^{3/2}u}
+\frac{(1+i)e^{-2\pi u}}{8\pi^{5/2}\sqrt u(u-i)}-\frac{(-1)^{1/4}e^{-2\pi u}}{4\sqrt2\pi^{5/2}\sqrt u(u-i)}
-\frac{(1+i)e^{-2\pi u}\operatorname{arccot}\sqrt{u-1-i}}{2\pi^{5/2}\sqrt{u-1-i}\sqrt u}
-\frac{(1-i)e^{-2\pi u}\sqrt{-i/u}\arctan\sqrt{-i/u}}{2\pi^{5/2}\sqrt u}.
\tag{10.33}
$$
Note that $e^{-i\pi/4}/(2\sqrt2)=(1-i)/4$ (cell 208).

---

## 10.9 Analysis of the $F_6$ chain

**Proposition 10.14 (what $F_6$ is).** The corrected integral form (10.30) is, after division by
$e^{-2\pi u}(1-i)/(4\pi^{5/2}\sqrt u)$, exactly the **Abel–Plana formula** for
$f(x)=x^{-1/2}/(x+iu)$:
$$
\mathcal S(u)=\underbrace{\frac{\pi e^{-i\pi/4}}{\sqrt u}}_{\int_0^\infty f}-\underbrace{\int_0^1\frac{dt}{\sqrt t(t+iu)}}_{\arctan\text{ term}}+\underbrace{\frac{1}{2(1+iu)}}_{f(1)/2}+\underbrace{\mathcal J(u)}_{i\int\frac{f(1+it)-f(1-it)}{e^{2\pi t}-1}dt}.
\tag{10.34}
$$

*Proof.* We have $\int_0^\infty x^{-1/2}(x+iu)^{-1}dx=\pi(iu)^{-1/2}$ and
$\int_1^\infty=\int_0^\infty-\int_0^1$. Writing $1+it+iu=i(t+u-i)$ and $1-it+iu=-i(t-u+i)$ gives
$i[f(1+it)-f(1-it)]=\frac{1}{(t+u-i)\sqrt{1+it}}+\frac{1}{(t-u+i)\sqrt{1-it}}$, which is the kernel
of (10.31). Finally $\tfrac{1-i}4\cdot\pi e^{-i\pi/4}/\sqrt u=-i\pi/(2\sqrt2\sqrt u)$, which is the sum
of the first two terms of (10.30) after multiplication by $e^{2\pi u}\pi^{5/2}\sqrt u$. $\square$

Numerical check (`CHK1`, `CHK2`): $|\mathcal S-(10.34)|<10^{-23}$ and $|F_6-(10.30)|/|F_6|<10^{-23}$ at
$u=\tfrac12,1,2,5,20$.

**So the $Y_e$/$\Gamma^*$ cancellation works exactly as claimed: the end formula contains no $Y_e$ at
all.** The price is that what remains is a classical summation formula for (10.22). (10.30) contains
nothing beyond the Dirichlet-type sum $\sum n^{-1/2}/(n+iu)$.

> **The inverse operation.** Refusing to cancel — keeping $\Gamma^*$ in the summand *and* in the
> kernel of the Abel–Plana formula — is carried out in
> [Chapter 11](11_Ye_Injection_AbelPlana.md). There the lift
> $\zeta_*(s)=\sum_n n^{-s}Y_e(-1/n)$ is shown to satisfy a twisted Abel–Plana identity valid down to
> $\operatorname{Re}s>0$ (Thm 11.1 / Cor 11.2), a Lambert-$W$ closed form for
> $\operatorname{Re}s>1$ (Thm 11.3), the exact critical value
> $\zeta_*(\tfrac12)=-\tfrac23\sqrt{2\pi}$ (Cor 11.4) and the Binet-moment identification
> $B_k=(-1)^{k+1}(\zeta^{(k)}(0)+k!)$ (Prop 11.5). What the cancellation erases is exactly the
> $\Gamma^*$-remainder $R$ of [Chapter 8C](Thrash/08C_Ramanujan_Mellin_Route.md); keeping it buys the
> Lambert-$W$ form and costs the functional equation (Prop 11.6).

**Error E1 (the $e^{2\pi u}$ term).** The boxed $e^{2\pi u}$ in (10.23) and (10.33) is spurious. It
comes from the Fourier transform of $\sqrt{2/\pi}\int_0^\infty\sin(tz)e^{-2\pi t}t^{-1}dt$ (cell 162).
That transform produces $\delta(t-u)$ and $\delta(t+u)$, and for $u>0$, $t>0$ the second one
vanishes; it must not be evaluated as $e^{+2\pi u}$. With the term present the identity fails by a
factor $10^3$ ($u=\tfrac12$) to $10^{27}$ ($u=5$) (`CHK2`, $c=1$). Without it the identity is exact.
The term is purely imaginary for $u>0$, which is why plots of $\operatorname{Re}$ (cells 216, 232)
did not reveal it.

**Error E2 (the closed form (10.32) is not an identity).** The series
$\sum_j\zeta(\tfrac12-j)(-1)^j(u-1-i)^{-1-j}$ is divergent, since $|\zeta(\tfrac12-j)|$ grows like
$\Gamma(j+\tfrac12)/(2\pi)^{j}$. It is at best an asymptotic expansion in $1/u$. Moreover, even its
optimally truncated value does not converge to $\mathcal J(u)$ (`CHK3`):

| $u$ | $\mathcal J(u)$ (quadrature) | (10.32), $M=8$ |
|---|---|---|
| 1 | $0.02221-0.05899i$ | $0.05946-0.01525i$ |
| 2 | $-0.00135-0.02912i$ | $0.02033-0.02550i$ |
| 5 | $-0.00134-0.00885i$ | $0.00270-0.01047i$ |
| 20 | $-1.02\cdot10^{-4}-1.998\cdot10^{-3}i$ | $1.19\cdot10^{-4}-2.178\cdot10^{-3}i$ |

The relative error stays around 10 % at large $u$, so this is a missing term, not truncation noise.
Consequently the residual of the final identity (10.33), with E1 removed and multiplied by
$e^{2\pi u}\pi^{5/2}\sqrt u$, is (`CHK4`)

| $u$ | 0.5 | 1 | 2 | 5 | 10 | 20 |
|---|---|---|---|---|---|---|
| residual | $-0.024-0.012i$ | $-0.020-0.002i$ | $-0.006+0.005i$ | $(-6+14i)\cdot10^{-4}$ | $(-0.8+3.9i)\cdot10^{-4}$ | $(-0.1+1.0i)\cdot10^{-4}$ |

The imaginary part behaves like $\approx0.04\,i/u^2$ (OP-13). **(10.33) is an approximation, not an
identity. The exact statement is (10.30) ≡ (10.34).**

**Proposition 10.14a (the correct half-zeta expansion of $\mathcal J$; closes OP-13).** Write
$\mathcal S(u)=\int_0^\infty e^{-iux}\operatorname{Li}_{1/2}(e^{-x})\,dx$ and insert
$\operatorname{Li}_{1/2}(e^{-x})=\sqrt{\pi/x}+\sum_k\zeta(\tfrac12-k)(-x)^k/k!$. Together with (10.34)
this gives, as $u\to\infty$,
$$
\mathcal J(u)\sim\sum_{k\ge0}(-1)^k(iu)^{-1-k}\Bigl[\zeta(\tfrac12-k)+\frac{1}{k+\tfrac12}-\frac12\Bigr],
\tag{10.36}
$$
where the bracket is $\zeta(s)-\tfrac1{s-1}-\tfrac12$ at $s=\tfrac12-k$. The series is Gevrey-1,
asymptotic and not convergent. Numerically the errors at optimal truncation are $1.2\cdot10^{-8}$
($u=3$), $1.3\cdot10^{-26}$ ($u=10$) and $<10^{-32}$ ($u=20$). The correct expansion variable is
$1/(iu)$, not $u-1-i$ as in (10.32). That shift is the origin of E2.

**Proposition 10.14b (Mellin transform of $\mathcal J$).** For $0<\operatorname{Re}q<1$, with
$s=\tfrac32-q$,
$$
\int_0^\infty u^{q-1}\mathcal J(u)\,du=\frac{\pi\,i^{-q}}{\sin\pi q}\Bigl[\zeta(s)-\frac1{s-1}-\frac12\Bigr].
\tag{10.37}
$$
Checked at $q=\tfrac12$ (value $\pi i^{-1/2}(\gamma-\tfrac12)$) and at $q=0.3+2i$, to 12 digits.
The strip covers $\tfrac12<\operatorname{Re}s<\tfrac32$. The critical line $\operatorname{Re}s=\tfrac12$
is exactly its edge ($q\to1$), where the first term of (10.36) produces a pole. Subtracting that term
moves the strip to $-\tfrac12<\operatorname{Re}s<\tfrac12$, so the line again lies on the boundary.
Since $\mathcal J$ is the Abel–Plana remainder of $\sum n^{-s}$, (10.37) is **Hermite's formula**
$\zeta(s)=\tfrac12+\tfrac1{s-1}+2\int_0^\infty\frac{\sin(s\arctan t)}{(1+t^2)^{s/2}(e^{2\pi t}-1)}dt$
after a Stieltjes transform in $u$. Hermite's formula is valid on the critical line directly, so this
route gives no new information about $\zeta(\tfrac12+it)$.

**Mellin side (cells 273–291).** From (10.22),
$\int_0^\infty u^{q-1}\mathcal S(u)\,du=\pi\,i^{-q}\zeta(\tfrac32-q)/\sin\pi q$ for
$0<\operatorname{Re}q<\tfrac12$. This is the notebook's
$\pi\zeta(3/2-q)/(e^{i\pi q/2}\sin\pi q)$ for $\int e^{i\pi/4+2\pi u}u^{q-1/2}\hat G\,du$. In the
strip of validity $\operatorname{Re}(\tfrac32-q)>1$, so this route reaches $\zeta$ only in the half
plane of absolute convergence. The critical line, $q=1-it$, lies outside the strip, and reaching it
is the same continuation problem as OP-7 of Route A (the $\sigma\to0^+$ boundary value, OP-5, is
now closed positively).

---

## 10.10 The Möbius test

In the notebook (cell 232) both sides of (10.33) are rescaled $u\mapsto u/j$, weighted by
$\mu(j)j^{-3/2}$ and summed. This is meant to remove the half-integer zeta values.

**Proposition 10.15 (the left side is trivial and exact).** For $u>0$,
$$
\sum_{j\ge1}\frac{\mu(j)}{j^{3/2}}\mathcal S\!\left(\frac uj\right)=\frac{1}{1+iu}=\frac{-i}{u-i}.
\tag{10.35}
$$

*Proof.* $j^{-3/2}\mathcal S(u/j)=\sum_n j^{-1/2}n^{-1/2}/(nj+iu)$. The double sum converges
absolutely (its terms are $O(m^{-3/2}d(m))$ with $m=nj$). Grouping by $m=nj$ gives
$\sum_m m^{-1/2}(m+iu)^{-1}\sum_{j\mid m}\mu(j)=1/(1+iu)$. $\square$

This is the first term `(1/4 - I/4)(-(I/(-I+u)))` of `T11`/`T12`. Expanding the second block,
$\sum_j\mu(j)j^{-3/2}(u/j-1-i)^{-1-i}=\sum_n\binom{i+n}{n}(-1)^{-1-i}(1+i)^{-1-i-n}u^n/\zeta(\tfrac32+n)$
(cells 232, 244), is a Taylor expansion with radius $|1+i|=\sqrt2$.

**What the plot shows.** In the user's `DiscretePlot` of $\operatorname{Re}T12$ against
$\operatorname{Re}T2$:

* $u=2$: $-0.2928$ vs $-0.2983$ (1.9 %); $u=3$: $-0.2461$ vs $-0.2530$ (2.8 %); $u=5$: $-0.1096$ vs
  $-0.1137$ (3.7 %).
* For $u<0$ the curves separate, because the square roots in `T2` change branch.

These numbers match E2 (an $O(10^{-2})$ residual per term). They are **not** an exact agreement, and
the E1 term is invisible because only $\operatorname{Re}$ was plotted ($\operatorname{Im}T2$ contains
$\sum_j\mu(j)j^{-3/2}\cdot e^{4\pi u/j}$-sized terms).

**Interpretation.** Möbius inversion removes $\zeta(\tfrac32+k)$ *because* $\mathcal S$ is a
Dirichlet convolution with $n^{-1/2}$. Applied to the exact identity (10.34), it produces a
tautology:

* the polar term gives $\pi e^{-i\pi/4}u^{-1/2}\sum_j\mu(j)/j=0$ (by the prime number theorem;
  conditionally convergent);
* the remaining terms reorganise into $1/(1+iu)$.

No information about zeros of $\zeta$ enters, so the Möbius test is a **consistency check** of the
chain, not a new identity (OP-14).

---

## Part III — Continuous index (former §7J)

## 10.11 What survives when $n\to\nu$

**Theorem 10.16 (= 7J.3, off-lattice cancellation).** For every $\operatorname{Re}\nu>0$,
$\mathcal A(\nu)\mathcal B(\nu)=2\pi i/\nu$, hence $Y_e(1/\nu)Y_e(-1/\nu)=1$. The proof is two lines
from Euler's reflection formula. Quadrature-only check: $\le4\cdot10^{-31}$. Read as a statement
about the *$Y_e$ series* off $\mathbb N$, it holds only at optimal truncation (gap
$7\cdot10^{-4}$…$6\cdot10^{-12}$).

**Proposition 10.17 (= 7J.5, term identity).** $c(\nu)K(\nu)=(-e)^\nu/\nu^2$ for continuous $\nu$
(error $\le3.3\cdot10^{-31}$). As $\nu\to n$ it reproduces Cor. 2.9.5 termwise.

**Proposition 10.18 (= 7J.8).** $c(\nu)=1/\nu+\log\nu+i\pi+\gamma+O(\nu\log^2\nu)$. The continuous
"ProductLog" diverges logarithmically at $\nu=0$, so **no continuous analogue of Cor. 2.9.5 exists
as a series.**

**Theorem 10.19 (= 7J.10, the index carries $\zeta$).** The lattice–continuum defect (Lerch's
expansion of $\Phi(z,s,a)$ as $z\to1$) has constant term exactly $\zeta(s)$ (errors
$6\cdot10^{-31}$ … $6\cdot10^{-28}$).

**The continuum substitute.** Define
$L_\nu(-z)=\int_0^\infty\frac{1-Y_e(-z)Y_e(-1/\nu)}{\sqrt\nu(1+\nu z)}d\nu-\frac{\pi Y_o(z)Y_e(-z)}{z^{1/2}}$.
It is bounded at $0$, where the $\nu$-integral tends to
$J=2\int_0^\infty[1-1/\Gamma^*(y^2)]dy=0.8355425915\ldots$, and $O(z^{-1/2})$ at $\infty$. It is
therefore transformable on $0<\sigma<\tfrac12$; only its *value* is wrong:
$$
\zeta(\tfrac12+it)=\frac{i\sinh\pi t}{\pi}\lim_{\sigma\to0^+}\int_0^\infty z^{\sigma-1+it}L_\nu(-z)\,dz+\Delta(t),
$$
where the constant part of $\Delta$ is $\zeta$ itself (OP-12).

*In one sentence:* the cancellation is off-lattice, the summation is not, and what the summation
carries is $\zeta$. Part II leads to the same conclusion from the other side: after the cancellation,
the only arithmetic left is the Dirichlet sum (10.22), and Möbius inversion removes exactly that.

---

## 10.12 Open problems

| # | problem | route to close | difficulty |
|---|---|---|---|
| OP-1 | Interchange for the Gevrey-1 ladder (Box 10.1, Thm 2.9.6) | dominated convergence on the Borel plane, $\lvert B(t)\rvert\le C(1+\lvert t\rvert)^{-1/2}e^{\lvert t\rvert}$ | hard |
| OP-2 | Mellin–Barnes contour for the correction block (removes H3) | shift the Laplace contour of Thm 2.11 past $\operatorname{Re}s=\tfrac12$ | hard |
| OP-3 | Poles on the integration path | lateral prescription from Route B: half-residues plus PV | standard |
| OP-4 | Reconcile the printed kernel $\frac{i(1+e^{-2\pi t})}{2\pi}$ | **closed negatively** (2026-10-27): $L$ analytic on $(0,\infty)$, no half-residues, factor inserted not emergent (Remark 7I.3 retracted) | — |
| OP-5 | Limit $\sigma\to0^+$ in Cor 10.5, uniform in $t$ | **closed positively** (2026-10-27): boundary value, linear in $\sigma$, uniform on compacts in $t$, no Abel damping | — |
| OP-6 | Numerical confirmation of Thm 10.4 / Cor 10.5 | **closed positively** (2026-10-27): rel. dev $10^{-15}$ (real $s$) … $1.2\cdot10^{-11}$ ($t{=}1$), zero test $1.94\cdot10^{-10}$ at $t=14.1347$ | — |
| OP-7 | Ramanujan hypotheses in Thm 10.4 | Stirling + convexity bound, or via OP-2 | standard |
| OP-8 | Full-integrand deformation of $W(e^{1+s}te^{-t})$ | residues at $t=-W_k(-e^{-2-s})$ | research |
| OP-9 | Continuous index | **answered** (§10.11) | — |
| OP-10 | Regularisation at $\operatorname{Re}z\ge1$ for the lips | write the $\rho$-circle indentation | mechanical |
| OP-11 | Chapter-2 edits: prefactor $-i\sqrt{z/2\pi}$ in Thm 2.5; Thm 2.6 for the reflected object | editorial | mechanical |
| OP-12 | Explicit, $t$-uniform lattice–continuum defect $\Delta(t)$ | Euler–Maclaurin at fixed $z$, then Mellin | standard |
| **OP-13** | Closed form of $\mathcal J(u)$ | **closed** by Prop. 10.14a/10.14b: an asymptotic series in $1/(iu)$ with coefficients $\zeta(\tfrac12-k)+\tfrac1{k+1/2}-\tfrac12$; its Mellin transform is Hermite's formula | — |
| **OP-14** | **Use of the Möbius test.** Prop. 10.15 makes it tautological. Find a variant (e.g. weights $\mu(j)j^{-s}$ with $s\ne\tfrac32$, or Möbius in the $\zeta(\tfrac12-j)$ block only) that leaves a non-trivial arithmetic remainder | — | research |

Closed during consolidation: [GAP-1] of §8.18 ("two inequivalent definitions of $Y_e$") is settled
by Thm 10.9 together with Cor 10.8. Also closed: errors E1 and E2 of the notebook route (§10.9).

---

## 10.13 Summary

1. **The cancellation is real and exact.** In Part I it is a diagonal residue and, via the Hankel
   pairing $\mathcal A\mathcal B=2\pi i/z$, a contour identity. In Part II it is the identity
   $\int_0^1e^{-zG_e}du=1/(\Gamma^*(z)\sqrt{2\pi z})$ (§10.7), which removes $\Gamma^*$ from every Bose
   integral and yields the arccot $F_4$; the Fourier step of §10.8 then carries it to $F_6$. In Part III it holds off the lattice.
2. **The notebook chain is correct up to the integral form of $F_6$** once the spurious
   $e^{2\pi u}$ term (E1) is removed. That form is the Abel–Plana formula for
   $\sum_n n^{-1/2}/(n+iu)=\sum_k\zeta(\tfrac32+k)(-iu)^k$, verified to $10^{-23}$.
3. **The final closed form with ArcCot and $\sum\zeta(\tfrac12-j)$ is only approximate (E2).** The
   residual is $\sim10^{-2}$ for $u\sim1$ and decays like $u^{-2}$. The 1–4 % agreement seen in the
   Möbius plot is exactly this residual.
4. **The Möbius sum removes $\zeta(\tfrac32+k)$ exactly but trivially** (Prop. 10.15). The left side is
   $1/(1+iu)$. On the exact identity it yields a tautology, and on the approximate one it yields the
   E2 residual.
5. **Where $\zeta$ lives.** Every route converges on the same diagnosis: after the $Y_e$ cancellation,
   the value of $\zeta$ is carried by the discrete summation (lattice $\{1/n\}$ in Part I, the
   Dirichlet sum (10.22) in Part II, the Lerch defect in Part III). The $\sigma\to0^+$ boundary value
   reaching the critical line is now confirmed (OP-5, OP-6, 2026-10-27); what the routes still do not
   supply is the rigorous discharge of H1–H3 (OP-1, OP-7) and the Mellin-side continuation of §10.9.

---

## 10.14 Provenance

* `MainScripts/7_Cancelation.nb`. Part II follows cells 1–248 of the plain-text export: $F_1,F_2$
  (cells 9–18), $F_3$ (19–36), Abel–Plana and ProductLog (61–92), $G_e$ and $F_4$ (95–112), $G$ and
  the $\zeta(\tfrac12+i)$ sum (113–150), $\hat G$ and $F_6$ (157–206), Möbius (231–244), Mellin
  (273–291). The later cells (293–435: Bessel-$K$/Meijer-$G$ representations, a list of zeros)
  are exploratory and not used here.
* `numerics/ch08_F6_cancellation_check.wl` (new): CHK1–CHK4 of §10.9.
* Former companion numerics: `numerics/hankel_ye_cancellation.py` (Part I, Route B),
  `numerics/check_7I_ec0848ca.py` (Box 10.1 table), `numerics/check_7J_continuous_index.py` (Part III).
* The merged source files (`08B18_Ye_Cancellation_Fourier.tex`, `08H_Hankel_Ye_Cancellation.md`,
  `08I_Ye_Cancellation_Synthesis.md`, `08J_Continuous_Index.md`, `09_Ye_Cancellation.md`, and the
  earlier concatenated `10_Ye_Cancelation.md`) are kept in `Thrash/ye_cancellation_sources/`.
  The full proofs of §7H.4 (deformation argument), §7J.1–7J.7 and the LaTeX Steps 1–3 can be found
  there.
