# 13. The Half-Integer $\zeta$-Ladder and the Critical Line

> **Provenance.** This chapter was `§8.17` of `08_Product_Formula_F.md` until 2026-10-27. It is a study of `MainScripts/7_Cancelation.nb` (commit `652272d`, cells 148-150/296) and shares no object, notation or result with the $\mathcal F(z)$ chapter: it contains no occurrence of $\mathcal{F}$, of the Hadamard product, or of the zeros $z_n$. Labels were renumbered `8.17.n` → `13.n`, `Theorem 8.17.k` → `Theorem 13.k`, `(8.17.E13)` → `(13.E13)`; everything else is verbatim.
>
> **Status.** Verified with `mpmath` against 12 independent check groups (CHK1-CHK12, `numerics/ladder_cl.py`), plus CHK-E1.1–E1.6 (`numerics/e1_ladder_rmt.py`, §13.13) and the E1 rescue/shift checks (`numerics/ch07K_e1_rescue.py`, `numerics/ch07K_shift_checks.py`, §13.14). Every statement carries a status: theorem, theorem (sketch), numerical, or conjecture.

---


**Revision note (2026-10-20, task `t_3bf2d55a`).** This section collects, orders and *corrects* the
material that the two previous audits (`t_6b7caa03`, `t_794295d7`) and the standalone block
`ramanujan_ladder` (`t_1778c020`) produced for the half-integer ladder of
`MainScripts/7_Cancelation.nb` at commit `652272d` (cells 148–150, 163, 176, 177 and the ladder
restatement that defines $T(x)$). Everything asserted below is re-derived here and verified
independently with `mpmath` (`numerics/ladder_cl.py`, log
`numerics/ladder_cl.log`, 12 check groups CHK1–CHK12). One result of the earlier block is
**withdrawn** and one is **re-instated in corrected form**:

| item | status |
|---|---|
| cell 149's per-term closed form $(-1)^{1/4}\big[(-I)^{1+i}(2\pi-Ix)^{1/2-i}-I^{i}(2\pi+Ix)^{1/2-i}\big]$ | **correct** (§13.2) |
| the closed form of $T(x)$ with weights $e^{-\frac{(4n\pm1)\pi}{2}}$ | **withdrawn as a formula for this ladder**: it belongs to the *constant reading* of $I^{-i}$, which is a different function (§13.7) |
| closed form of $T(x)$ for the notebook's actual (index) reading | **new**: Theorem 13.10 |
| Ramanujan's master theorem for the ladder (Mellin pair, Gevrey-1, Borel sum) | **correct**, kept (§13.3–13.5) |
| the $\Gamma^\star\to(2\pi Jy)^{-1/2}$ error of cells 148→149 | **confirmed**, now characterised exactly (§13.9) |
| a convergent formula for $\zeta(\tfrac12+it)$ | **new here, in ladder form** (§13.8, Theorems 13.14–13.15) |

**Source discipline.** The notebook is quoted in this section *only as the object under study* — never
as a source of truth. No identity below is accepted because Mathematica printed it. Each one is
re-derived on paper and then checked numerically from an independent direction (quadrature of the
defining integral, optimal truncation of the divergent series, or comparison with `mpmath`'s own
$\zeta$). Where a check cannot discriminate, this is said explicitly (§13.2).

## 13.1 The object

**Definition (the ladder of cells 148/149).** With $I=\sqrt{-1}$, independent $x\in\mathbb C$,

$$
T(x)\;=\;\sum_{i=1}^{\infty}\frac{\zeta\!\left(\tfrac12+i\right)}{\pi}\int_0^{\infty}
e^{-2\pi t}t^{\,i-1}\left[\frac{I^{-i}\,e^{Ixt}}{\sqrt{2\pi}\,\sqrt{I t}}
+\frac{(-I)^{2-i}\,e^{-Ixt}}{\sqrt{2\pi}\,\sqrt{-I t}}\right]dt .
\tag{13.E1}
$$

This is the positive half-integer ladder of $Y_o$ written in the $\Gamma^\star$-free normalisation;
in the notebook the same ladder appears with the weights $\Gamma^\star(\pm I t)$ (cells 1, 96, 103,
112), and cells 148/149 are exactly the passage in which those weights are replaced by
$(2\pi It)^{-1/2}$ — the step that §13.9 shows to be wrong.

**Lemma 13.1 (term integral).** For $i\ge1$ and $\lvert\Im x\rvert<2\pi$,

$$
\int_0^{\infty}e^{-2\pi t}t^{\,i-1}e^{\pm Ixt}(\pm It)^{-1/2}dt
= e^{\mp I\pi/4}\,\Gamma\!\left(i-\tfrac12\right)(2\pi\mp Ix)^{-(i-1/2)} .
\tag{13.E2}
$$

*Proof.* $\int_0^\infty e^{-wt}t^{a-1}dt=\Gamma(a)w^{-a}$ with $a=i-\tfrac12$, $w=2\pi\mp Ix$,
$\Re w=2\pi>0$; and $(\pm It)^{-1/2}=e^{\mp I\pi/4}t^{-1/2}$ for $t>0$ with principal branches.
$\square$

*Verification (CHK1).* Quadrature vs (13.E2) for $i=1,2,3$ and both signs at $x=0.7$:
relative deviation $3.5\times10^{-18}$, $1.1\times10^{-17}$, $1.8\times10^{-17}$.

## 13.2 The one genuine ambiguity: $I^{-i}$

In (13.E1) the symbol $i$ is *both* the summation index and, inside the exponents, a symbol. Two
readings are possible, and they are not the same function:

| reading | $I^{-i}$ | $(-I)^{2-i}$ | what realises it |
|---|---|---|---|
| **index** (R1) | $I^{-n}=(-i)^{n}=e^{-In\pi/2}$ | $-I^{n}=-e^{In\pi/2}$ | Mathematica, whenever $i$ is a bound iterator and the expression is evaluated numerically; also every numeric plot in the notebook |
| **constant** (R2) | $I^{-I}=e^{\pi/2}$ | $(-I)^{2-I}=-e^{-\pi/2}$ | the reading in which $i$ inside an exponent means $\sqrt{-1}$ |

**Theorem 13.2 (cell 149 is blind to the ambiguity).** Let
$C_i:=\frac{\zeta(\frac12+i)}{\pi}\frac{\Gamma(i-\frac12)}{\sqrt{2\pi}}$ and

$$
W_i(x):=e^{-I\pi/4}I^{-i}(2\pi-Ix)^{-(i-1/2)}+e^{I\pi/4}(-I)^{2-i}(2\pi+Ix)^{-(i-1/2)} ,
\qquad
V_i(x):=(-1)^{1/4}\Big[(-I)^{1+i}(2\pi-Ix)^{1/2-i}-I^{i}(2\pi+Ix)^{1/2-i}\Big].
$$

Then $W_i(x)=V_i(x)$ **both** for integer $i=n$ (R1) **and** for symbolic $i$ (R2).

*Proof.* (R1) $(-I)^{1+n}=(-I)(-I)^n=(-I)e^{-In\pi/2}=-I\,I^{-n}$, hence
$(-1)^{1/4}(-I)^{1+n}=e^{I\pi/4}(-I)I^{-n}=e^{-I\pi/4}I^{-n}$, and
$(-I)^{2-n}=-(-I)^{-n}=-I^{n}$; with $(2\pi-Ix)^{1/2-n}=(2\pi-Ix)^{-(n-1/2)}$ this is $W_n$.
(R2) $(-I)^{1+I}=(-I)e^{I\log(-I)}=(-I)e^{I(-I\pi/2)}=-Ie^{\pi/2}$ and $I^{I}=e^{I\log I}=e^{-\pi/2}$,
so $(-1)^{1/4}(-I)^{1+I}=e^{I\pi/4}(-I)e^{\pi/2}=e^{\pi/2-I\pi/4}=e^{-I\pi/4}I^{-I}$ and
$(-I)^{2-I}=(-I)^{2}(-I)^{-I}=-e^{-\pi/2}=-I^{I}$, which is $W_i$ again. $\square$

**Remark 13.3 (why every earlier check passed).** Because of Theorem 13.2, the check "cell 149's
closed form equals the $t$-integral to 14 digits at $i=1,2$" (audit `t_6b7caa03`, S14) is *consistent
with both readings*: the closed form and the integral transform together. In CHK6a the same statement
is verified for the notebook's $x$-dependent version to $10^{-41}$ (per-term, $i=1,2,3$, $x=1,2$) —
again for both readings. **No check of cells 148–150 can decide the reading.** The decision must come
from outside, and it comes from three places:

1. `Mathematica` evaluates `I^(-i)` inside `Sum[..., {i,1,Infinity}]` by substituting $i=1,2,3,\dots$,
   i.e. as $I^{-1},I^{-2},\dots$ — reading R1. Every *numeric* object in the notebook (the
   `NIntegrate`/`DiscretePlot` cells) is therefore R1.
2. Structurally, the ladder is assembled from factors $(I y)^{1-i}$, $y^{\,i-1}$ (cells 1, 96):
   exponents are *index* exponents by construction. R2 would require replacing a symbol that is
   bound by $\Sigma$.
3. R1 makes $T$ purely imaginary for real $x$ (Theorem 13.10) — confirmed numerically to $10^{-33}$
   per term in CHK6a.

Consequently: **the notebook's ladder is the index reading R1**, and the closed form derived in
`t_1778c020` — which is R2 — is a formula for a different series. Both are legitimate mathematics;
only one of them is (13.E1).

## 13.3 Normal form and the Gevrey-1 divergence

Put $a_k:=\zeta\!\left(\tfrac32+k\right)\Gamma\!\left(k+\tfrac12\right)$, $k=i-1$, and

$$
S(w)\;:=\;\sum_{i=1}^{\infty}\zeta\!\left(\tfrac12+i\right)\Gamma\!\left(i-\tfrac12\right)
w^{-(i-1/2)}\;=\;w^{-1/2}\sum_{k\ge0}a_k w^{-k}.
\tag{13.E3}
$$

**Proposition 13.4.** $\Gamma(k+\tfrac12)/k!=B(k+\tfrac12,\tfrac12)/\sqrt\pi\sim k^{-1/2}$, hence
$a_k/k!\sim k^{-1/2}\ne0$: $\{a_k\}$ is of Gevrey order $1$ and (13.E3) diverges for every $w\ne0$.
For real $w>0$ the moduli decrease up to $i_*\simeq w+\tfrac12$ and then grow without bound, with
$\min_i\lvert\text{term}\rvert\simeq\sqrt{2\pi/w}\,e^{-w}$; at $w=2\pi$ the minimum sits at $i_*=7$
and equals $1.8775\times10^{-3}$ (CHK5), against $\sqrt{2\pi/w}e^{-w}=1.8674\times10^{-3}$.

So the best a partial sum of (13.E3) can do is $O(e^{-w})$; (13.E3) is an asymptotic (Borel)
representation and needs a summation prescription. This is the technical content of the "cancellation"
the notebook aims at: the cancellation of $\Gamma^\star$ is exact algebraically, but it produces a
factorially divergent ladder.

## 13.4 Ramanujan's master theorem: the convergent instance

**Theorem 13.5 (RMT for the half-integer ladder).** Let
$\varphi(s):=\Gamma(\tfrac12+s)\zeta(\tfrac32+s)$ (analytic for $\Re s>-\tfrac12$, simple pole at
$s=-\tfrac12$, Hardy–Edwards growth $A=\pi/2<\pi$) and
$F(x):=\sum_k\varphi(k)(-x)^k/k!$. Then $F$ is analytic in $\mathbb C\setminus(-\infty,-1]$,

$$
F(x)\;=\;\sqrt{\pi}\sum_{n=1}^{\infty}\frac{1}{n\sqrt{n+x}},
\tag{13.E4}
$$

and for $0<\Re s<\tfrac12$

$$
\boxed{\;\int_0^{\infty}x^{s-1}F(x)\,dx\;=\;\Gamma(s)\varphi(-s)
=\;\Gamma(s)\Gamma\!\left(\tfrac12-s\right)\zeta\!\left(\tfrac32-s\right)\;}
\tag{13.E5}
$$

*Proof.* $\sum_k\Gamma(k+\tfrac12)t^k/k!=\sqrt{\pi}(1-t)^{-1/2}$ gives (13.E4) after summing over
$n$; $F(x)\to\sqrt\pi\,\zeta(\tfrac32)$ as $x\to0^+$ and $F(x)=O(x^{-1/2}\log x)$ at infinity, so the
Mellin integral converges absolutely on the strip and may be integrated termwise using
$\int_0^\infty x^{s-1}(1+x/n)^{-1/2}dx/n=\sqrt\pi\,n^{\,s-1/2}B(s,\tfrac12-s)$. $\square$

*Verification (CHK2, CHK3).* (13.E4) against a 4000-term direct sum: $5\times10^{-10}$ relative
(the tail of $\sum_n$ is done exactly by
$\int_N^\infty dn/(n\sqrt{n+x})=x^{-1/2}\log\frac{\sqrt{N+x}+\sqrt x}{\sqrt{N+x}-\sqrt x}$ plus
Euler–Maclaurin); $F(0^+)=4.63031474711$ vs $\sqrt\pi\zeta(\tfrac32)=4.63031474679$. The Mellin pair
(13.E5): at $s=0.2$ quadrature gives $54.0007050223$ against
$\Gamma(s)\Gamma(\tfrac12-s)\zeta(\tfrac32-s)=54.0007050424$ ($2\times10^{-8}$); at $s=0.4$,
$223.283$ vs $223.358$ ($3\times10^{-4}$ relative, quadrature-limited at the slow $x^{-1.1}\log x$
tail). The alternative $\pi\zeta(\tfrac32-s)/\cos\pi s$ would give $15.27$ and $107.61$ — excluded by
factors $3.5$ and $2.1$.

**Remark 13.6 (no Euler reflection; the constant $\zeta(\tfrac32)$ is residue data).** Euler's
reflection pairs $s$ with $1-s$; (13.E5) pairs $s$ with $\tfrac12-s$. The Mellin transform has a
simple pole at $s=0$ of residue $\Gamma(\tfrac12)\zeta(\tfrac32)=\sqrt\pi\zeta(\tfrac32)$, i.e.
$F(0^+)=\sqrt\pi\zeta(\tfrac32)$ and
$S(w)=\sqrt{\pi/w}\,\zeta(\tfrac32)(1+O(1/w))$ for real $w\to+\infty$ (measured
$S(w)/[\sqrt{\pi/w}\zeta(\tfrac32)]-1=6.6\times10^{-3}$ at $w=40$). The half-integer shift is exactly
what prevents the ladder from collapsing to a single zeta value.

## 13.5 The Borel sum of the ladder

**Proposition 13.7 (Borel transform).** $B(t):=\sum_k a_kt^k/k!=F(-t)=\sqrt\pi\sum_{n\ge1}\frac{1}{n\sqrt{n-t}}$,
convergent for $\lvert t\rvert<1$, continued to $\mathbb C\setminus[1,\infty)$ with a square-root
branch point at every $t=n\in\mathbb N$; $B(t)=\sqrt\pi/\sqrt{1-t}+O(1)$ near $t=1$.

*Verification (CHK4).* 300-term Borel series vs the closed form at $t=0.3,0.6,0.9$: relative
$1.6\times10^{-10}$, $1.4\times10^{-10}$, $9\times10^{-11}$.

Because the singularities lie *on* the Laplace ray, the Laplace integral has two boundary values; we
take their average (median summation).

**Theorem 13.8 (closed form of the ladder).** For $\Re W>0$, $\lvert\arg W\rvert<3\pi/4$,

$$
\boxed{\;S(W)\;=\;\pi\sum_{n=1}^{\infty}\frac{e^{-nW}}{n}\operatorname{erfi}\!\left(\sqrt{nW}\right)\;}
\tag{13.E6}
$$

is the median Borel sum of (13.E3); the two lateral sums differ by
$2\pi I\log\frac{1}{1-e^{-W}}$, so for real $W>0$ the ambiguity is $O(e^{-W})$.

*Proof.* $\int_0^\infty e^{-Wt}B(t)dt=\sum_k a_kW^{-(k+1)}$, so $S=\sqrt{\pi W}\int_0^\infty e^{-Wt}B(t)dt$.
Terms with $n<t$ contribute $\pm I(t-n)^{-1/2}$, a purely imaginary amount that the median drops;
Tonelli then gives $\int_0^n e^{-Wt}(n-t)^{-1/2}dt=e^{-nW}\sqrt{\pi/W}\operatorname{erfi}(\sqrt{nW})$. $\square$

**Remark 13.9 (the tail is the practical difficulty).** (13.E6) converges only like $n^{-3/2}$:
for large $n$, $e^{-nW}\operatorname{erfi}(\sqrt{nW})=\frac{1}{\sqrt\pi\sqrt{nW}}\big(1+\frac{1}{2nW}+\frac{3}{4(nW)^2}+\cdots\big)$,
so $\text{term}_n=\sqrt{\pi/W}\,n^{-3/2}\big(1+\frac{1}{2nW}+\cdots\big)$ and a naive truncation at
$n=N$ loses $\sqrt{\pi/W}\cdot2/\sqrt N$. Every number below is computed with the exact tail

$$
S(W)=\pi\sum_{n\le N}\frac{e^{-nW}}{n}\operatorname{erfi}(\sqrt{nW})
+\sqrt{\frac{\pi}{W}}\sum_{k\ge0}c_kW^{-k}\Bigl(\zeta(\tfrac32+k)-\sum_{n\le N}n^{-(3/2+k)}\Bigr),
\qquad c_k=\frac{(2k-1)!!}{2^k},\;N=300 .
\tag{13.E7}
$$

Dropping (13.E7) is what produced the wrong value $0.6974$ instead of $0.7370$ for $S(40)$ in a
first pass — a $5\%$ error caused entirely by the tail, not by the sum.

*Verification (CHK5).* $S(2\pi)=1.9495676810354$ vs optimal truncation ($N=7$)
$1.9505746835649$ — difference $1.007\times10^{-3}$, i.e. the minimal term; $S(10)=1.5084578117816$
vs $1.5084518525703$ ($6\times10^{-6}$); $S(40)=0.7369739413212$ vs $0.7369739413212$
($2.8\times10^{-19}$).

## 13.6 The closed form of the notebook's ladder (index reading)

**Theorem 13.10 (main result for (13.E1)).** In the index reading R1, for $\Re x>0$,

$$
\boxed{\;T(x)\;=\;-\frac{I}{\pi\sqrt{2\pi}}\Bigl[S(x+2\pi I)+S(x-2\pi I)\Bigr]
\;=\;-\frac{2I}{\sqrt{2\pi}}\sum_{n=1}^{\infty}\frac{e^{-nx}}{n}\,
\Re\operatorname{erfi}\!\left(\sqrt{n(x+2\pi I)}\right)\;}
\tag{13.E8}
$$

with $S$ from (13.E6). In particular $T$ is *purely imaginary* for real $x>0$, and the series in
(13.E8) converges geometrically ($e^{-nx}$), i.e. the summation ambiguity of (13.E3) has
disappeared.

*Proof.* Insert (13.E2) into (13.E1) and use the index reading $I^{-n}=e^{-In\pi/2}$,
$(-I)^{2-n}=-e^{In\pi/2}$. With $W_\pm:=x\pm2\pi I$ one has $2\pi-Ix=-IW_+$ and $2\pi+Ix=IW_-$, hence

$$
e^{-In\pi/2}(2\pi-Ix)^{-(n-1/2)}=e^{-In\pi/2}e^{In\pi/2}e^{-I\pi/4}W_+^{-(n-1/2)}
=e^{-I\pi/4}W_+^{-(n-1/2)},
$$
$$
(-I)^{2-n}(2\pi+Ix)^{-(n-1/2)}=-e^{In\pi/2}e^{-In\pi/2}e^{I\pi/4}W_-^{-(n-1/2)}
=-e^{I\pi/4}W_-^{-(n-1/2)},
$$

and the outer factors $e^{\mp I\pi/4}$ turn these into $e^{-I\pi/2}W_+^{-(n-1/2)}=-I\,W_+^{-(n-1/2)}$ and
$-e^{I\pi/2}W_-^{-(n-1/2)}=-I\,W_-^{-(n-1/2)}$. Weighting by
$C_n=\frac{\zeta(\frac12+n)}{\pi}\frac{\Gamma(n-\frac12)}{\sqrt{2\pi}}$ and summing gives
$T(x)=-\frac{I}{\pi\sqrt{2\pi}}\bigl[S(W_+)+S(W_-)\bigr]$. The second form follows from
$\overline{S(W_+)}=S(W_-)$ for real $x$ ($\overline{W_+}=W_-$ and the coefficients of $S$ are real), so
$S(W_+)+S(W_-)=2\Re S(W_+)=\frac{2}{\pi}\cdot\pi\Re S(W_+)$ and
$\Re S(W_+)=\pi\sum_n e^{-nx}\Re\operatorname{erfi}(\sqrt{nW_+})/n$, since $e^{-nW_+}=e^{-nx}e^{-2\pi In}=e^{-nx}$. $\square$

*Verification (CHK6b).* (13.E8) against the optimal truncation of the raw ladder (terms computed by
quadrature of the defining $t$-integral, so the check never uses a closed form):

| $x$ | closed form (13.E8) | optimal truncation | $\lvert\text{diff}\rvert$ | minimal term |
|---|---|---|---|---|
| 1 | $-0.342183934065\,I$ | $-0.340611675132\,I$ ($N=12$) | $1.6\times10^{-3}$ | $1.7\times10^{-3}$ |
| 2 | $-0.360852090310\,I$ | $-0.358228599863\,I$ ($N=14$) | $2.6\times10^{-3}$ | $1.4\times10^{-3}$ |
| 4 | $-0.376101774469\,I$ | $-0.375874230550\,I$ ($N=5$) | $2.3\times10^{-4}$ | $3\times10^{-4}$ |

The agreement is at the level of the minimal term, which is the best a Gevrey-1 series admits; and
the $t$-integral itself is reproduced per term to $10^{-41}$ (CHK6a), so no summation convention is
involved in the per-term step.

**Remark 13.11 (structure).** $T$ being purely imaginary is not an accident: for integer $n$,
$(-I)^{2-n}=-\overline{(I^{-n})}$, so each ladder term is $2I\,\Im(\cdot)$. Any closed form of
(13.E1) must have this property — a useful filter, and one that the R2 formula of §13.7 fails.

## 13.7 The constant-reading variant (what the previous block computed)

If in (13.E1) the exponents $i$ are read as $\sqrt{-1}$ (reading R2), the term integral gives
$I^{-I}=e^{\pi/2}$, $(-I)^{2-I}=-e^{-\pi/2}$ and

$$
T_{\text{c}}(x)=\frac{1}{\pi\sqrt{2\pi}}\Bigl[e^{\pi/2-I\pi/4}S(2\pi-Ix)-e^{-\pi/2+I\pi/4}S(2\pi+Ix)\Bigr]
=\frac{1}{\sqrt{2\pi}}\sum_{n\ge1}\frac1n\Bigl[e^{-\frac{(4n-1)\pi}{2}}e^{I(nx-\pi/4)}
\operatorname{erfi}\bigl(\sqrt{n(2\pi-Ix)}\bigr)-e^{-\frac{(4n+1)\pi}{2}}e^{-I(nx-\pi/4)}
\operatorname{erfi}\bigl(\sqrt{n(2\pi+Ix)}\bigr)\Bigr].
\tag{13.E9}
$$

*Verification (CHK6c).* (13.E9) against the optimal truncation of the R2 ladder:
$T_{\text c}(0)=0.805724441321-0.878506666763I$ vs $0.794626048752-0.866405740736I$; the difference
($1.6\times10^{-2}$) is the minimal-term scale of this variant and shrinks as $N$ is optimised
($6.2\times10^{-4}$ at $N=7$, see `ramanujan_ladder`). So (13.E9) is a correct resummation *of the
R2 series*.

**It is not a formula for (13.E1).** The two functions differ qualitatively, not by a small amount:

| $x$ | $T(x)$ (R1, Theorem 13.10) | $T_{\text c}(x)$ (R2) |
|---|---|---|
| 0 | $-0.316618934751\,I$ | $0.805724441321-0.878506666763\,I$ |
| 1 | $-0.342183934065\,I$ | $0.867649722993-0.789431945762\,I$ |
| 2 | $-0.360852090310\,I$ | $0.904001508653-0.690153090011\,I$ |
| 4 | $-0.376101774469\,I$ | $0.907592760388-0.507597604237\,I$ |

Decision: the notebook's numerics are R1 (§13.2), so **(13.E8) is the formula for the notebook's
ladder** and (13.E9) should be quoted only with the explicit label "R2 variant". The $e^{\pm\pi/2}$
factors in (13.E9) are also what made the ladder look *harder* than it is: R1's ladder has the same
$O(n^{-3/2})$ term structure but its assembled series (13.E8) converges without any resummation
ambiguity.

## 13.8 The critical line

The user's question — "a formula for $\zeta$ on the critical line from this ladder" — has a sharp
answer, and it is a *two-step* one: the ladder alone cannot reach $\Re w=\tfrac12$, and the reflection
identity is exactly the missing step.

**Proposition 13.12 (the critical line is the boundary of the ladder's RMT strip).**
(a) (13.E5) is an identity in $0<\Re s<\tfrac12$ and the integral diverges for $\Re s\ge\tfrac12$:
$\int_0^Xx^{-1/2}F(x)dx=21.75,\,43.90,\,75.41,\,116.31,\,166.62$ for
$X=10,10^2,10^3,10^4,10^5$ — it grows without bound (like $\tfrac12\log^2X$ up to constants), because
$F(x)\simeq\sqrt\pi\,(\log x+O(1))/\sqrt x$ at infinity.
(b) The Mellin transform has a **double** pole at $s=\tfrac12$ with
$M(s)=\Gamma(s)\Gamma(\tfrac12-s)\zeta(\tfrac32-s)\sim\sqrt\pi\,(s-\tfrac12)^{-2}$; measured:
$\varepsilon^2M(\tfrac12+\varepsilon)=1.7690,\,1.772419,\,1.7724535$ for
$\varepsilon=10^{-3},10^{-5},10^{-7}$ ($\sqrt\pi=1.77245385091$).
(c) Through Euler reflection, (13.E5) maps the ladder's zeta content to $\zeta(s-\tfrac12)$, i.e. to
$\Re w<\tfrac12$, and again $\Re w=\tfrac12$ is the boundary. Hence the ladder reaches $\zeta(w)$ for
$\Re w>1$ directly and for $\tfrac12<\Re w<1$ via the functional equation, but **never**
$\Re w=\tfrac12$ by itself.

**Theorem 13.13 (critical-line formula; M12 form).** For real $t$,

$$
\boxed{\;\zeta\!\left(\tfrac12+It\right)=\frac{1}{\Gamma(It)}
\Biggl[\underbrace{\sum_{k\ge1}\frac{c_k}{It+k}}_{\text{Abel/reflected part}}
+\underbrace{\sum_{n\ge1}n^{-1/2-It}\,\Gamma(It,n)}_{\text{upper incomplete }\Gamma\text{ part}}
+\frac{\sqrt\pi}{It-\tfrac12}+\frac{\zeta(\tfrac12)}{It}\Biggr],\qquad
c_k:=\frac{(-1)^k\zeta(\tfrac12-k)}{k!}\;}
\tag{13.E10}
$$

$\Gamma(s,n)=\int_n^\infty u^{s-1}e^{-u}du$; both series converge (the first geometrically, see below),
and the identity is the analytic continuation of the Mellin pair
$\int_0^\infty x^{s-1}\operatorname{Li}_{1/2}(e^{-x})dx=\Gamma(s)\zeta(\tfrac12+s)$ to $s=It$.

*Proof.* $\operatorname{Li}_{1/2}(e^{-x})=\sqrt{\pi/x}+\zeta(\tfrac12)+\sum_{k\ge1}c_kx^k$ (Lerch),
so splitting $\int_0^\infty=\int_0^1+\int_1^\infty$ and subtracting the two singular terms gives
$\sqrt\pi/(s-\tfrac12)+\zeta(\tfrac12)/s$, the Taylor series gives $\sum_kc_k/(s+k)$ on $(0,1)$, and
$\int_1^\infty x^{s-1}e^{-nx}dx=n^{-s}\Gamma(s,n)$ gives the second sum. At $s=It$ each piece is
absolutely convergent ($\lvert c_k\rvert\sim(2\pi)^{-k}k^{-1/2}$; $\lvert\Gamma(It,n)\rvert$ decays
like $n^{-1}e^{-n}$ for $n\gg t$), so the continuation is legitimate and
$(1/\Gamma(It))\Gamma(It)\zeta(\tfrac12+It)=\zeta(\tfrac12+It)$. $\square$

**Theorem 13.14 (the ladder inside (13.E10)).** The coefficients $c_k$ are the *reflected*
half-integer ladder:

$$
c_k=\frac{(-1)^k}{k!}2^{1/2-k}\pi^{-1/2-k}\sin\!\left(\frac\pi4-\frac{\pi k}{2}\right)
\Gamma\!\left(k+\tfrac12\right)\zeta\!\left(\tfrac12+k\right)
=:\;\frac{d_k\,\Gamma(k+\tfrac12)\,\zeta(\tfrac12+k)}{k!},
\tag{13.E11}
$$

so $\zeta(\tfrac12+It)$ is given by (13.E10) with the first sum written entirely in terms of the
**positive** half-integer ladder $\zeta(\tfrac12+k)$, $k\ge1$ — the ladder of the notebook, but with
the reflection weight $d_k$ and the factorial damping $1/k!$.

*Verification.* (13.E11) matches $c_k$ to all printed digits for $k\le20$ (CHK9), and the resulting
ladder form of (13.E10) reproduces $\zeta(\tfrac12+It)$ to $1.8\times10^{-41}$ ($t=1$),
$1.8\times10^{-50}$ ($t=10$), $4.0\times10^{-54}$ ($t=20$), $7.4\times10^{-55}$ ($t=50$) — CHK12.

**Remark 13.15 (why the reflection is what makes the critical line converge).** $\lvert c_k\rvert$
decreases like $(2\pi)^{-k}$: measured ratios $\lvert c_k/c_{k-1}\rvert=0.0613,\,0.1114,\,0.1304,\dots,
0.1538$ for $k=2,\dots,15$, tending to $1/(2\pi)=0.15915$ (CHK9). The bare ladder has
$a_k/k!\sim k^{-1/2}$, i.e. Gevrey-1; the reflected ladder has $(2\pi)^{-k}$, i.e. **geometric**. The
functional equation, in other words, does not merely rewrite the ladder: it *converges* it. This is
the precise sense in which the notebook's "reflection to positive half-integer $\zeta$" is the crux of
the whole construction.

**Verification of (13.E10) (CHK8).** With $\mathrm{dps}\ge40+0.7t$ (the factor $1/\Gamma(It)$
amplifies by $e^{\pi t/2}$):

| $t$ | formula | `mpmath` $\zeta(\tfrac12+It)$ | $\lvert\text{diff}\rvert$ |
|---|---|---|---|
| 1 | $0.143936427077-0.722099743532I$ | same | $9.8\times10^{-39}$ |
| 10 | $1.5448952203-0.115336465271I$ | same | $4.5\times10^{-36}$ |
| 20 | $0.429913860438-1.06429144308I$ | same | $1.6\times10^{-33}$ |
| 50 | $-0.081712108321+0.330792194039I$ | same | $4.5\times10^{-26}$ |
| $14.1347251417347$ | $9.86\times10^{-17}-6.19\times10^{-16}I$ | $0$ | $6.0\times10^{-35}$ |
| $21.0220396387716$ | $-2.47\times10^{-16}-1.10\times10^{-15}I$ | $0$ | $3.0\times10^{-33}$ |
| $32.9350615877392$ | $5.18\times10^{-16}-8.02\times10^{-16}I$ | $0$ | $7.1\times10^{-30}$ |

The three zeta zeros are located by the formula to $10^{-16}$ in absolute value (the value of
$\lvert\zeta\rvert$ elsewhere on the line is $O(1)$), which is the strongest numerical statement made
in this section.

**Remark 13.16 (relation to M12).** (13.E10) is the identity recorded as M12 in
`review/REVIEW_critical_line_formula.md` (verified there to $10^{-26}$–$10^{-52}$ for
$t\le150$), obtained there from the subtractive-Mellin polylog route. Theorem 13.13 re-derives it
**from the notebook's own reflection data** (cells 105/106/112) and Theorem 13.14 identifies the
ladder inside it. Nothing in the present programme contradicts the standing conclusion that M12 is the
*only* convergent route to $\zeta(\tfrac12+It)$; §13.8 makes precise *why* the ladder alone cannot
supply another one: the critical line is the boundary of its Mellin strip.

**The reflection identity itself (re-verified).** Cells 105/106/112 assert

$$
\sum_{n\ge0}(-1)^n\zeta(\tfrac12-n)\frac{u^{n+1}}{(n+1)!}=\zeta(\tfrac32)-2\sqrt{\pi u}
-\operatorname{Li}_{3/2}(e^{-u}),\qquad \lvert u\rvert<\pi/2 .
\tag{13.E12}
$$

It is the integral over $u$ of the Lerch expansion of $\operatorname{Li}_{1/2}$, and it is **correct**:
CHK7a gives deviations $3.4\times10^{-41}$ ($u=\tfrac12$), $2.3\times10^{-41}$ ($u=1$),
$2.3\times10^{-41}$ ($u=1.4$) with the raw negative ladder; CHK7b gives the same with every
$\zeta(\tfrac12-n)$ rewritten by the functional equation in terms of $\zeta(\tfrac12+n)$, and extends
to $u=2$ ($4.2\times10^{-33}$) and $u=3$ ($2.3\times10^{-22}$). So the step the user calls "the
reflection" is sound; what it does *not* do is license the $\Gamma^\star$ replacement of the next
section.

## 13.9 The $\Gamma^\star$ weight, re-verified and characterised

Cells 148→149 replace $\Gamma^\star(\pm It)$ by $(2\pi It)^{-1/2}$ in the positive half-integer ladder.
The second factor is wrong. Exactly:

$$
\Gamma^\star(z)\sqrt{2\pi z}=\Gamma(1+z)e^{z}z^{-z},\qquad
\frac{1}{\Gamma^\star(z)\sqrt{2\pi z}}=\int_0^1e^{-zG_e(t)}dt ,
\tag{13.E13}
$$

so replacing $\Gamma^\star(\pm It)$ by $(\pm 2\pi It)^{-1/2}$ amounts to setting that $G_e$-integral to
$1$ — true only as $t\to0^+$. Measured: (13.E13) holds to $1.3\times10^{-26}$ ($z=0.5$),
$1.8\times10^{-26}$ ($z=1$), $1.8\times10^{-26}$ ($z=5$), $7.8\times10^{-26}$ ($z=10$), and
$\Gamma^\star(z)\sqrt{2\pi z}=2.718,\,5.699,\,7.993,\,25.09$ at $z=1,5,10,100$ (asymptotically
$\sqrt{2\pi z}$, not $\sqrt{2\pi}$). Per-term effect on the ladder (CHK11):

| $i$ | $\Gamma^\star$-free term | $\Gamma^\star$-weighted term | relative change |
|---|---|---|---|
| 1 | $-0.42647538\,I$ | $-0.53695526\,I$ | $26\%$ |
| 2 | $+0.022980131\,I$ | $+0.0050572994\,I$ | $78\%$ |
| 4 | $-0.00094248442\,I$ | $+0.0031121306\,I$ | sign flip |

This reproduces the audit `t_6b7caa03` S15 numbers term by term, and it is the structural reason why
cells 149/150/163/176/177 have no elementary closed form: the true ladder keeps $A_i(x):=\int_0^\infty
e^{-2\pi t}t^{\,i-1}\{\cdots\}\Gamma^\star(\pm It)dt$, for which RMT still applies with
$\varphi(s)=\zeta(\tfrac32+s)A_{s+1}(x)$, but $A_{s+1}$ is not elementary, so neither $F$ nor the Borel
transform of Proposition 13.7 has the closed form used above.

## 13.10 Hypotheses

* **H1** Principal branches throughout: $\log(\pm I)=\pm I\pi/2$, $(\pm It)^{-1/2}=e^{\mp I\pi/4}t^{-1/2}$.
* **H2** $\lvert\Im x\rvert<2\pi$ for (13.E1)–(13.E2) (the notebook's own `ConditionalExpression`).
* **H3 (reading)** $I^{-i}$ is the *index* power (R1). Without H3, (13.E8) is false and (13.E9) is
  the corresponding closed form; see §13.2 and §13.7.
* **H4** $\Re x>0$ for the convergent form (13.E8) — the domain in which $e^{-nx}$ damps.
* **H5** $\Gamma^\star$-free weights, i.e. (13.E1) is *not* the physical $Y_o$ ladder; §13.9.
* **H6** $0<\Re s<\tfrac12$ in (13.E5); $\lvert u\rvert<\pi/2$ in (13.E12).
* **H7** Hardy–Edwards growth for $\varphi$, $A=\pi/2<\pi$, so RMT applies with $\delta=\tfrac12$.
* **H8** Median Borel summation for (13.E6); lateral ambiguity $2\pi I\log\frac{1}{1-e^{-W}}$.
* **H9** $W\notin(-\infty,0]$ in (13.E6); the tail (13.E7) is the numerical realisation.
* **H10** No claim about the zeros of $\zeta$ beyond the numerical evaluation of (13.E10) *at* three
  known zeros; no claim about RH; no claim about $T_1$, $F_3$, $F_4$.

## 13.11 What is established, and what is not

*Established.* (i) The per-term evaluation of cells 148/149 (Lemma 13.1, Theorem 13.2).
(ii) Ramanujan's master theorem for the ladder, with the Mellin pair (13.E5), the Gevrey-1
divergence, the Borel transform and the closed-form Borel sum (13.E6). (iii) The **correct closed
form of the notebook's ladder**, (13.E8), with the reading hypothesis H3 stated. (iv) A convergent
critical-line formula (13.E10), obtained from the notebook's reflection data, with the ladder
identified inside it (13.E11) and the convergence mechanism explained (Remark 13.15). (v) An
exact characterisation of the $\Gamma^\star$ error (13.E13).

*Not established.* (vi) Any repair of cells 149/150/163/176/177 — impossible in closed form, §13.9.
(vii) Any new route to $\zeta(\tfrac12+It)$ besides (13.E10)/M12 — §13.8 shows the ladder's
Mellin strip has the critical line as its boundary. (viii) The general-$a$ branch of cells 108/185
(still off by $0.097$ at $z=2$, audit S22) and the two single-point plots (audit S20) — untouched
here. (ix) The $\Gamma^\star$-weighted analogue of (13.E8): conjecturally
$T_{\Gamma^\star}(x)=-I\bigl[\mathcal S(W_+)+\mathcal S(W_-)\bigr]$ with $\mathcal S$ the Borel sum of
the $\Gamma^\star$-weighted ladder, but its Borel transform is not known in closed form, so this is
open.

## 13.12 Verification and reproduction

`python3 numerics/ladder_cl.py` (mpmath, no Mathematica; $\approx4$ min, log in
`numerics/ladder_cl.log`).

| group | check | worst deviation |
|---|---|---|
| CHK1 | Lemma 13.1 by quadrature, $i=1,2,3$ | $3.5\times10^{-18}$ (rel) |
| CHK2 | (13.E4) sum vs exact-tail form; $F(0^+)$ vs $\sqrt\pi\zeta(\tfrac32)$ | $5\times10^{-10}$ |
| CHK3 | (13.E5), $s=0.2$ / $s=0.4$ | $2\times10^{-8}$ / $3\times10^{-4}$ |
| CHK4 | Borel transform (Prop. 13.7), $t=0.3,0.6,0.9$ | $1.6\times10^{-10}$ |
| CHK5 | (13.E6) vs optimal truncation, $W=2\pi,10,40$ | $1.0\times10^{-3}$ (= min. term) / $6\times10^{-6}$ / $2.8\times10^{-19}$ |
| CHK6a | cell 149 closed form vs $t$-quadrature (both readings) | $10^{-41}$ |
| CHK6b | (13.E8) vs optimal truncation, $x=1,2,4$ | $1.6\times10^{-3}$ (= min. term) |
| CHK6c | (13.E9) vs optimal truncation (R2) | $6\times10^{-4}$ ($N=7$) |
| CHK7 | reflection (13.E12), $u=0.5,1,1.4,2,3$ | $3.4\times10^{-41}$ |
| CHK8 | (13.E10), $t=1,10,20,50$ and zeros $14.13,21.02,32.94$ | $4.5\times10^{-26}$; zeros to $10^{-16}$ abs. |
| CHK9 | (13.E11); ratio $\to1/(2\pi)$ | exact to printed digits |
| CHK10 | strip boundary: divergence at $\Re s=\tfrac12$; $\varepsilon^2M\to\sqrt\pi$ | $2.0\times10^{-7}$ |
| CHK11 | (13.E13) and the per-term $\Gamma^\star$ effect | $1.8\times10^{-26}$ |
| CHK12 | (13.E10) in the positive-ladder form (13.E11) | $1.8\times10^{-41}$ |

---

## 13.13 The $\Gamma$-free ladder of the $e^{-I\pi/4}$ template (`t_f50911d2`): what Ramanujan's theorem can and cannot do with it

**Revision note (2026-10-27, task `t_f50911d2`).** This subsection takes the template reconstructed
verbatim in `t_57b5cf65` — the user's $e^{-I\pi/4}$ identity — and answers one question: *is it a
legitimate instance of Ramanujan's master theorem, and if so does it reach $\zeta(\tfrac12+It)$?*
Nothing is re-derived from the notebook: the reconstruction is the parent's, and its verdict (the
identity is false) is re-checked here only as CHK-E1.1, independently, so that the present section
does not rest on a single earlier run. The positive content is new: the template's **first ladder is
$\Gamma$-free**, and that changes the *Borel* picture qualitatively while leaving the *strip* untouched.
Numerics: `numerics/e1_ladder_rmt.py` (parts A–E) with the quadrature module
`numerics/e1_ladder_quad.py`, logs `numerics/e1_A.log` … `numerics/e1_E.log`.

### 13.13.1 The template

With $P(u)=e^{-I\pi/4-2\pi u}/(2\sqrt2\,\pi^{5/2}\sqrt u)$, $S_1(u)=\sum_{k\ge0}(-Iu)^k\zeta(\tfrac32+k)$
and the printed fraction $(1{+}I)I^k e^{-2\pi u}u^{-3/2-k}/(4\pi^{5/2})$ in the second ladder, the
template is

$$
P(u)\,S_1(u)\;+\;\frac{1+I}{4\pi^{5/2}}\sum_{k\ge0}\zeta\!\left(\tfrac12-k\right)\frac{I^k e^{-2\pi u}}{u^{3/2+k}}
\;=\;-\,\frac{I\left(e^{2\pi u}+\tfrac12e^{-2\pi u}\right)}{\sqrt2\,\pi^{3/2}u} ,
\tag{13.E14}
$$

the right-hand side being what the four printed terms collapse to in `t_57b5cf65` (the third and
fourth cancel identically: $(-1)^{1/4}/(4\sqrt2)=(1+I)/8$).

**Proposition 13.17 (the template is not an identity, and not phase-repairable).** For every
$u\in\mathbb C$ with $\Re u\neq0$,

$$
\left|\frac{\mathrm{RHS}(u)}{\mathrm{LHS}(u)}\right|\;=\;2\,e^{4\pi\Re u}\,\bigl(1+o(1)\bigr),
\qquad |u|\to\infty ,
\tag{13.E15}
$$

*Verification (CHK-E1.1).* $S_1$ by its series for $|u|<1$ and by the convergent Dirichlet form
$\sum_n n^{-1/2}/(n+Iu)$ otherwise, $S_2$ at optimal truncation $k^*=2\pi|u|$:

| $u$ | $\lvert\mathrm{LHS}\rvert$ | $\lvert\mathrm{RHS}\rvert$ | rel. error | $\lvert\mathrm{RHS}/\mathrm{LHS}\rvert/e^{4\pi\Re u}$ |
|---|---|---|---|---|
| $0.5$ | $5.673\times10^{-3}$ | $5.883$ | $9.99\times10^{-1}$ | $1.937$ |
| $1$ | $1.187\times10^{-4}$ | $68.00$ | $1.00$ | $1.998$ |
| $2$ | $1.106\times10^{-7}$ | $1.821\times10^{4}$ | $1.00$ | $2.003$ |
| $0.5+0.3I$ | $4.556\times10^{-3}$ | $5.036$ | $1.00$ | $2.064$ |
| $1+0.5I$ | $1.056\times10^{-4}$ | $60.82$ | $1.00$ | $2.008$ |

The defect is therefore *exponential in $\Re u$, not algebraic in any normalisation* — which is the
statement $\mathrm{RHS}=O(e^{+2\pi\Re u})$ against $\mathrm{LHS}=O(e^{-2\pi\Re u})$. Together with the
parent's domain analysis (the printed $S_2$ is Gevrey-1 divergent for every finite $u$, the completed
one converges only for $|u|>1/(2\pi)$, while $S_1$ converges only for $|u|<1$) this leaves an empty
common domain. **Consequence for the card's question: no Ramanujan instance exists for (13.E14)**,
because RMT needs a function, and a false identity defines none; conversely, no change of summation
prescription can help, since the two sides differ by a factor that grows without bound.

### 13.13.2 The ladder that does survive, and its Ramanujan pair

The template's first ladder carries no $\Gamma$ factor:

$$
S_1(u)=\sum_{k\ge0}(-Iu)^k\zeta(\tfrac32+k)=\sum_{n\ge1}\frac{n^{-1/2}}{n+Iu},
\qquad |u|<1 ,
\tag{13.E16}
$$

the Dirichlet form being the analytic continuation (parent, (3a); re-checked to $2.3\times10^{-9}$ there
and to $10^{-34}$ here in the form below). This is a *different* object from the ladder of §13.3,
whose coefficients are $a_k=\zeta(\tfrac32+k)\Gamma(k+\tfrac12)$.

**Theorem 13.18 (RMT pair for the $\Gamma$-free ladder).** Put
$\varphi(s):=\Gamma(1+s)\zeta(\tfrac32+s)$ and

$$
F(x):=\sum_{k\ge0}\varphi(k)\frac{(-x)^k}{k!}=\sum_{k\ge0}\zeta(\tfrac32+k)(-x)^k
=\sum_{n\ge1}\frac{n^{-1/2}}{n+x},\qquad |x|<1 .
\tag{13.E17}
$$

Then $F$ is analytic in $\mathbb C\setminus(-\infty,-1]$ and, for $0<\Re s<\tfrac12$,

$$
\boxed{\;\int_0^{\infty}x^{s-1}F(x)\,dx\;=\;\Gamma(s)\varphi(-s)
=\Gamma(s)\Gamma(1-s)\zeta(\tfrac32-s)=\frac{\pi\,\zeta(\tfrac32-s)}{\sin\pi s}\;}
\tag{13.E18}
$$

*Proof.* $F$ is a sum of simple poles at $x=-n$, hence analytic off $(-\infty,-1]$ and of radius $1$
at the origin, so (13.E17) converges there and the two expressions agree by (13.E16) at $u=Ix$.
Termwise integration with $\int_0^\infty x^{s-1}/(n+x)dx=\pi n^{s-1}/\sin\pi s$ gives
$\pi\zeta(\tfrac32-s)/\sin\pi s$; that step is legitimate on the strip because
$\sum_n n^{-3/2}$ converges and $\int x^{s-1}/(n+x)$ is bounded by $\pi n^{\Re s-1}$. Euler's reflection
turns $\Gamma(s)\Gamma(1-s)$ into $\pi/\sin\pi s$. $\square$

*Verification (CHK-E1.2).* Split quadrature of the integral ($x=e^{-w}$ on $(0,1)$, $x=e^{v}$ on $(1,120)$,
the asymptotic series below subtracted and integrated exactly; $8$-point Gauss–Legendre, $384$-node
composite rule):

| $s$ | quadrature | $\pi\zeta(\tfrac32-s)/\sin\pi s$ | rel. |
|---|---|---|---|
| $0.15$ | $23.9377573278335528$ | $23.9377573278335528$ | $2.3\times10^{-35}$ |
| $0.30$ | $21.7133563834684256$ | $21.7133563834684256$ | $6.3\times10^{-35}$ |
| $0.45$ | $65.4625822807582711$ | $65.4625822807582711$ | $5.2\times10^{-35}$ |

and (13.E17) itself against the Dirichlet form at $x=0.3,\,0.7,\,0.5+0.2I$:
$2.3\times10^{-34}$, $3.0\times10^{-35}$, $3.7\times10^{-34}$.

**Remark 13.19 (which RMT hypothesis is actually used).** Not H7. $\Gamma(1+s)$ is of infinite
exponential type, so the Hardy–Edwards bound $|\varphi(s)|\le Ce^{A|s|+B|\Re s|}$ that H7 assumes *fails*
for this $\varphi$. What is used instead is the elementary form of the theorem — analyticity plus a
positive radius of convergence of $\sum\varphi(k)(-x)^k/k!$ — which is all (13.E18) needs, and which
CHK-E1.2 tests from an independent direction. This is a real difference from §13.4: the
$\Gamma$-weighted ladder's RMT is a *summation* statement for a divergent series, this one is an
*identity* for a convergent one.

### 13.13.3 The strip does not move; the pole changes order

**Proposition 13.20 (same strip, simple pole).** (a) The integral (13.E18) converges exactly on
$0<\Re s<\tfrac12$: at $x\to0^+$, $F(0)=\zeta(\tfrac32)\neq0$ forces $\Re s>0$; at $x\to\infty$,

$$
F(x)=\pi x^{-1/2}+\sum_{j\ge0}(-1)^j\zeta(\tfrac12-j)\,x^{-(j+1)},\qquad x\to+\infty ,
\tag{13.E19}
$$

forces $\Re s<\tfrac12$. (b) $s=\tfrac12$ is a **simple** pole with residue $-\pi$, whereas for the
$\Gamma$-weighted ladder it is a *double* pole (Prop. 13.12(b): $\varepsilon^2M\to\sqrt\pi$).

*Proof of (a).* The $x^{-1/2}$ term is not the naive termwise one — $\sum_n n^{-1/2}$ diverges — but the
result of splitting $\sum_n$ at $n\asymp x$: $\int_0^\infty t^{-1/2}/(t+x)\,dt=\pi x^{-1/2}$, and
Euler–Maclaurin on the remainder produces the $\zeta(\tfrac12-j)$. At $x=100$ (13.E19) gives
$0.314159-0.014604-0.0000208=0.2995765$ against the measured $F(100)=0.29957648332$. $\square$

*Verification (CHK-E1.3).* (i) $F(0^+)=\zeta(\tfrac32)=2.6123740$ measured $2.612374007$. (ii) Residual:
$(s-\tfrac12)M(s)=-3.12502,\,-3.139795,\,-3.141411$ for $\varepsilon=10^{-2},10^{-3},10^{-4}$
($-\pi=-3.1415927$). (iii) Divergence at the boundary, termwise exact
$\int_0^Xx^{-1/2}/(n+x)dx=2n^{-1/2}\arctan\sqrt{X/n}$:
$\int_0^XF(x)x^{-1/2}dx=9.87698,\,16.2902,\,22.7176,\,28.0837$ for $X=10,10^2,10^3,10^4$ — logarithmic
growth, i.e. divergence.

The consequence is the one that decides the card: **the critical line is again the boundary of the
RMT strip**, for exactly the reason given in §13.8. The $e^{-I\pi/4}$ template buys no new route to
$\zeta(\tfrac12+It)$ — it cannot, because the strip of a Mellin transform is fixed by the behaviour of
$F$ at $0$ and at $\infty$, and (13.E19) still has the $x^{-1/2}$ term. What it does change is the
*order* of the pole through which the line must be crossed, and that is not a small thing numerically
(§13.13.5), though it does not remove the crossing.

### 13.13.4 The Borel images: this is where the $\Gamma$-free ladder is genuinely better

**Theorem 13.21 (entire Borel image).** The Borel transform of (13.E17),

$$
B(t):=\sum_{k\ge0}\zeta(\tfrac32+k)\frac{t^k}{k!}=\sum_{n\ge1}n^{-3/2}e^{t/n},
\tag{13.E20}
$$

is entire of exponential type $1$, with indicator $h(\theta)=\lim_{r\to\infty}r^{-1}\log|B(re^{I\theta})|=\cos\theta$
for $|\theta|<\pi/2$ and $h(\theta)=0$ otherwise. In particular it has **no singularity on any ray**,
and $\int_0^\infty e^{-t}B(xt)\,dt=F(-x)$ converges for $|x|<1$ with no summation prescription.

*Verification (CHK-E1.4).* (13.E20) at $t=1,3,8$ (the last is far outside the radius of the $t$-series'
origin, which is the point): rel. $1.9\times10^{-41}$, $3.1\times10^{-41}$, $4.7\times10^{-41}$.
Indicator at $r=60$:

| $\theta$ | $0$ | $\pi/8$ | $\pi/4$ | $3\pi/8$ | $\pi/2$ | $3\pi/4$ | $\pi$ |
|---|---|---|---|---|---|---|---|
| $\log\lvert B\rvert/r$ | $1.000000$ | $0.923880$ | $0.707107$ | $0.382683$ | $-0.0043$ | $-0.0246$ | $-0.0246$ |
| $\cos\theta$ | $1$ | $0.923880$ | $0.707107$ | $0.382683$ | $0$ | $-0.382683$ | $-1$ |

Borel–Laplace, termwise and with no resummation ($\sum_{k\le K}\zeta(\tfrac32+k)x^k\gamma(k{+}1,T)/k!\to F(-x)$):
rel. $1.0\times10^{-2},1.6\times10^{-7},4.7\times10^{-19},4.3\times10^{-25}$ at $x=0.5$ for
$(K,T)=(20,8),(40,30),(60,90),(80,250)$.

Contrast §13.7, where $B_{\text{old}}(t)=\sqrt\pi\sum_n 1/(n\sqrt{n-t})$ has a square-root branch point
at **every** $t=n$, in particular one sitting on the Laplace ray, with

$$
\sqrt\varepsilon\,\bigl|B_{\text{old}}(1-\varepsilon)\bigr|
=2.10147,\;1.876687,\;1.805421,\;1.782879\qquad(\varepsilon=10^{-2},\dots,10^{-5}),
$$

tending to $\sqrt\pi=1.772454$. That branch point is the origin of the $-2\sqrt{\pi u}$ growth of the
Borel image reported in `t_7cdd6d00`, and of the need for median summation in §13.5. The
$\Gamma$-free ladder has
neither: $B$ is entire, the Laplace integral is unambiguous, and the lateral/Stokes discussion of
Remark 13.9 does not arise.

**Answer to the card's question 2.** Yes, strictly better: the image is entire of type $1$ instead of
having a $\sqrt{}$ cut on the ray, and the $O(\sqrt u)$ growth is absent because its source (the branch
point) is absent. But the gain is confined to *summation*, not to *reach*: the strip is unchanged
(§13.13.3), so the improvement does not translate into a competitive critical-line algorithm.

### 13.13.5 What $e^{-I\pi/4}$ changes: nothing

**Proposition 13.22 (the phase is inert).** (a) $|e^{-I\pi/4}|=1$ exactly. (b) Multiplying a ladder by
$e^{-I\pi/4}$ multiplies every partial sum, the sum, the optimal-truncation residual and the minimal term
by the same constant, so no accuracy statement changes. (c) The term moduli $|a_kW^{-k-1/2}|$ depend on
$|W|$ only, hence $N_{\text{opt}}$ and $\min_k|\text{term}|$ are $\theta$-invariant *identically*; rotating
the summation ray maps the cut of $B_{\text{old}}$ onto $e^{-I\theta}[1,\infty)$, at distance $1$ for every
$\theta$, with the same strength ($\sqrt\varepsilon|B_{\text{old}}(1-\varepsilon e^{I\phi})|\to\sqrt\pi$,
$\phi$-independent: $2.0996,2.0788,2.0180,1.8026$ at $\varepsilon=10^{-2}$ for
$\phi=0,\pi/4,\pi/2,\pi$).

*Verification (CHK-E1.5).* (a) $|e^{-I\pi/4}|-1=0$ at dps $40$. (b) The median Borel sum of the
$\Gamma$-weighted ladder at $W=2\pi$ is $1.94956768103536$ (against $1.9495676810354$ in CHK5); the
difference $|e^{-I\pi/4}(S-S_N)|/|S-S_N|-1$ is $\le10^{-39}$ for $N=1\dots15$, minimum at $N=6$
($8.7\times10^{-4}$, the minimal term).

The template's failure is phase-blind in the same sense. Writing $R(u):=|\mathrm{RHS}|/|P(u)S_1(u)|$,

| $\lvert u\rvert$ | $R$, $\theta=0$ | $R$, $\theta=\pi/8$ | $R$, $\theta=\pi/4$ | $e^{4\pi\Re u}$ |
|---|---|---|---|---|
| $2$ | $2.108\times10^{11}$ | $2.903\times10^{10}$ | $1.154\times10^{8}$ | $8.223\times10^{10}$ |
| $4$ | $1.605\times10^{22}$ | $3.342\times10^{20}$ | $5.887\times10^{15}$ | $6.761\times10^{21}$ |
| $8$ | $1.032\times10^{44}$ | $4.754\times10^{40}$ | $1.578\times10^{31}$ | $4.571\times10^{43}$ |

i.e. $R\asymp(2.1\text{–}2.6)\,e^{4\pi\Re u}$ at every phase (arguments $u$, $e^{I\pi/8}u$, $e^{I\pi/4}u$).
A phase rotation of $u$ rescales the *rate* by $\cos\theta$ — it changes the argument, not the formula —
and at every fixed $u$ the mismatch remains $e^{4\pi\Re u}$. No global phase can repair (13.E14), and
none can remove the Gevrey-1 barrier of the $\Gamma$-weighted ladder either: the barrier sits at distance
$1$ in every direction of the Borel plane.

### 13.13.6 The critical line on this ladder: exact, but the $e^{\pi t}$ cancellation is numerical

Since the strip ends at $s=\tfrac12$, the critical line is reached by continuation through the simple pole:

$$
\zeta\!\left(\tfrac12+It\right)=\frac{\sin\pi s}{\pi}\,M(s)\Big|_{s=1-It},\qquad
|M(1-It)|=\frac{\pi|\zeta(\tfrac12+It)|}{\sinh\pi t}\asymp e^{-\pi t}.
\tag{13.E21}
$$

The quadrature pieces of $M(1-It)$ are $O(1)$ (the kernel is $x^{-It}$, modulus $1$), so they must cancel
down to $e^{-\pi t}$: the working precision has to satisfy

$$
\mathrm{dps}\;\ge\;\log_{10}\frac{1}{\varepsilon}+\log_{10}\sinh\pi t
=\log_{10}\frac{1}{\varepsilon}+1.3641\,t .
\tag{13.E22}
$$

**Verification (CHK-E1.6).** (13.E21) by the split quadrature of `numerics/e1_ladder_quad.py`
($48$-node composite Gauss–Legendre panels of phase width $8\pi$, $(X,X_{\max})=(40,200)$, optimal
truncation of the subtracted power series), against `mpmath.zeta` and against
`numerics/zeta_rmt_tail.py`:

| $t$ | rel. (this ladder) | $\log_{10}$ rel. | dps used | time | rel. (`zeta_rmt_tail`) | time |
|---|---|---|---|---|---|---|
| $0.5$ | $1.25\times10^{-32}$ | $-31.9$ | $69$ | $1.5$ s | $7.3\times10^{-36}$ | $1.2$ s |
| $1$ | $1.13\times10^{-31}$ | $-31.0$ | $70$ | $1.8$ s | $6.8\times10^{-35}$ | $1.3$ s |
| $2$ | $8.48\times10^{-30}$ | $-29.1$ | $71$ | $1.8$ s | $3.0\times10^{-33}$ | $1.2$ s |
| $5$ | $2.23\times10^{-40}$ | $-39.7$ | $75$ | $1.9$ s | $4.6\times10^{-29}$ | $1.2$ s |
| $10$ | $1.19\times10^{-36}$ | $-35.9$ | $82$ | $2.6$ s | $4.6\times10^{-33}$ | $1.8$ s |
| $15$ | $1.13\times10^{-29}$ | $-29.0$ | $89$ | $3.1$ s | $6.5\times10^{-39}$ | $2.1$ s |
| $20$ | $3.54\times10^{-23}$ | $-22.5$ | $96$ | $4.4$ s | $2.4\times10^{-42}$ | $3.0$ s |
| $25$ | $1.45\times10^{-14}$ | $-13.8$ | $103$ | $4.8$ s | $5.7\times10^{-37}$ | $3.2$ s |
| $30$ | $2.00\times10^{-9}$ | $-8.7$ | $109$ | $5.3$ s | $5.0\times10^{-36}$ | $4.0$ s |
| $40$ | $3.01\times10^{4}$ | $+4.5$ | $123$ | $7.3$ s | $1.1\times10^{-33}$ | $5.5$ s |
| $50$ | $4.07\times10^{18}$ | $+18.6$ | $137$ | $9.7$ s | $5.4\times10^{-35}$ | $7.5$ s |

The dps column *is* (13.E22) with a $45$-digit margin, and yet the relative error grows geometrically
from $t\simeq10$ on. A least-squares fit over $t=15\dots50$ gives

$$
\log_{10}\mathrm{rel}=1.347\,t-48.9\qquad(\text{theory: slope }1.3641),
\tag{13.E23}
$$

with residuals $\le1.4$ decades, i.e. the slope is the $\log_{10}\sinh\pi t$ of (13.E22) to $1\%$ and
the intercept is the accuracy floor of the panel rule ($\approx10^{-49}$ *absolute*). **The failure at
large $t$ is therefore not a precision failure**: raising dps does not help, because the limit is the
absolute accuracy of the quadrature against a result that is exponentially small. Equation (13.E23)
puts $\mathrm{rel}=10^{-24}$ at $t\simeq18$, which is exactly where the table turns over.

Refining the panels ($2\pi$ instead of $8\pi$ phase width) improves the floor at small $t$ — e.g.
$t=2$ goes from $8.5\times10^{-30}$ to $1.9\times10^{-46}$ — but leaves $t=25,30$ unchanged to four
digits, which is the same statement from the other side.

So the answer to the card's third question is: **the RMT is convergent and the quadrature meets
$\mathrm{rel}\le10^{-24}$ only on $t\lesssim18$**, after which it degrades like $10^{1.36t}$; and even on
that range it is not competitive with `zeta_rmt_tail`, which reaches $10^{-29}$–$10^{-42}$ over the whole
requested interval $[0.5,50]$ in one to eight seconds because it performs the $e^{\pi t}$ cancellation
*analytically* (via $1/\Gamma(It)$ and an analytic power tail) instead of numerically. At $t=50$ the two
routes differ by $7.5\times10^{52}$ in accuracy.

### 13.13.7 Verdict

$$
\boxed{\;\text{The }e^{-I\pi/4}\text{ template: NIE. The }\Gamma\text{-free ladder alone: TAK, but numerically dominated.}\;}
$$

* **NIE** for the template as an RMT source. (13.E14) is false by a factor $2e^{4\pi\Re u}$
  (Prop. 13.17); its second ladder is Gevrey-1 divergent as printed, and the $\Gamma$-completion that
  makes it converge leaves no common domain with the first. There is no function here for Ramanujan's
  theorem to act on.
* **TAK** for the first ladder by itself: a genuine, *convergent* RMT instance
  (Thm 13.18), with an entire Borel image of type $1$ (Thm 13.21) — strictly better than the
  $-\!2\sqrt{\pi u}$ / $\sqrt{}$-cut picture of the $\Gamma$-weighted ladder, and free of median
  summation.
* **But** the strip is the same $0<\Re s<\tfrac12$ (Prop. 13.20), the pole only changes order
  (simple instead of double), and reaching the critical line costs $1.3641t$ digits
  (13.E22) — twice M12's $0.683t$ — while the quadrature floor $10^{-49}$ caps the usable range at
  $t\lesssim18$ (13.E23). The phase $e^{-I\pi/4}$ is inert in every respect (Prop. 13.22).

*What is established.* (i) The template's failure, quantitatively (CHK-E1.1). (ii) The RMT pair for the
$\Gamma$-free ladder, to $10^{-35}$ (CHK-E1.2). (iii) The strip and the simple pole with residue $-\pi$
(CHK-E1.3). (iv) The entire Borel image with its indicator, and the Borel–Laplace reconstruction without
resummation (CHK-E1.4). (v) The phase-invariance statements (CHK-E1.5). (vi) The digit law (13.E22)
and its measurement (CHK-E1.6).

*Not established.* (vii) Any new route to $\zeta(\tfrac12+It)$ — §13.13.3 shows there is none from
this object, by the same argument as §13.8. (viii) A closed form for the completed second ladder's
Borel sum: not attempted, since the template it belongs to is false. (ix) Any claim about the $\Gamma$-weighted
ladder's critical-line formula beyond §13.8.

*Reproduction.* `cd numerics && python3 e1_ladder_rmt.py A` (33 s), `B` (47 s), `C` (14 s),
`D` (90 s), `E` ($\approx60$ s for the whole table, log `numerics/e1_E.log`). mpmath 1.4.1, no
Mathematica. The quadrature module `e1_ladder_quad.py` carries the rule parameters (`DEG`, `PHASE_PI`);
`e1_borel_phase.py` is the standalone phase/indicator check behind CHK-E1.5.

---

## 13.14 Rescue of E1: the Two-Ladder Equation as a Mellin–Barnes Identity

*Reading note.* The equation called **E1** (task `t_d696e826`, transcribed verbatim in §13.14.1) is
**false as an identity**: five independent test points give relative deviations
$0.853,\,0.9995,\,1.000,\,1.000,\,1.0006$ (§13.14.8, part B of the log). This section states what E1 was
reaching for, proves it, and answers the question that E1 was asked: does it give a formula for
$\zeta$ on the critical line?

The answer has three parts, none of them a formula for $\zeta(\tfrac12+it)$:

1. **What E1 is.** Its two sums are the **two families of residues of one Mellin–Barnes integrand**,
   taken from opposite sides of the same contour: the left family is exactly E1's first sum
   $\sum_k(-iu)^k\zeta(\tfrac32+k)$, the right family is E1's second sum up to the factors
   $\mathrm{KAP}(u)\cdot(-iu^{-1/2})$ (Proposition 13.27). The two families are the two *readings* of a
   single object $G(u)=\sum_n n^{-1/2}/(n+iu)$; E1 **adds** them and drops the contour integral
   between them (Theorem 13.25).
2. **What replaces it.** A theorem, not a closed form: $G$ equals the contour integral
   (Box 13.25), whose left-residue reading is E1's first sum *and nothing else*. That is the corrected
   identity, and it passes the five test points (§13.14.8). Its operative form — E1 with the second sum
   replaced by the *convergent* contour of which it is the residue series, and the mirror deleted — is
   Box 13.35 / (13.E38), proved in §13.14.7 and verified $5/5$ to $1.7\cdot10^{-25}$.
3. **Why the closed form E1 invented is the wrong one.** E1's RHS is, algebraically, the *leading*
   term of the Watson expansion of $P(u)G(u)$ **plus a mirror image that is larger by a factor
   $2e^{4\pi u}$** (Lemma 13.24, Proposition 13.28). At $u=2$ the mirror exceeds the leading term by
   $1.6\cdot10^{11}$ — this is the whole failure.

Statements are numbered `13.23`–`13.40` (formerly `7K.k`); equations `13.E24`–`13.E39`. The
pre-renumbering `8.17.x` labels of this chapter are now `13.x`. Cross-references `7H.k`,
`7I.k`, `7J.k` refer to the pre-merge §7H/§7I/§7J, now consolidated in [§10 (Ye)](10_Ye_Cancelation.md):
see its §10.1 label-concordance table (Box 10.1, Lemma 10.2, Thm 10.4, Cor 10.5, Thm 10.16, §10.11).
Every number below is produced by `numerics/ch07K_e1_rescue.py` (log `numerics/ch07K_e1_rescue.log`,
mpmath, dps 40, 3.5 min).

---

### 13.14.1 The object and the equation

Throughout, $\operatorname{Re}u>0$, $\operatorname{Log}$ is principal, and

$$
G(u):=\sum_{n\ge1}\frac{n^{-1/2}}{n+iu},
\qquad
P(u):=\frac{e^{-i\pi/4-2\pi u}}{2\sqrt2\,\pi^{5/2}\sqrt u}=\frac{e^{-i\pi/4}K_{1/2}(2\pi u)}{\sqrt2\,\pi^{5/2}},
\qquad
\mathrm{KAP}(u):=\frac{(\tfrac14+\tfrac i4)\,e^{-2\pi u}}{\pi^{5/2}}.
\tag{13.E24}
$$

$G$ is absolutely convergent for **every** $u$ with $u\notin-i[1,\infty)$
($|n+iu|^{-1}\sim n^{-1}$, so the terms are $O(n^{-3/2})$). E1, verbatim from `t_d696e826`, is the
assertion

$$
P(u)\sum_{k\ge0}(-iu)^k\zeta\!\left(\tfrac32+k\right)
\;+\;\mathrm{KAP}(u)\sum_{k\ge0}\zeta\!\left(\tfrac12-k\right)i^ku^{-3/2-k}
\;\overset{?}{=}\;T_1+T_2+T_3+T_4,
\tag{13.E25}
$$

with

$$
T_1=\frac{i\,e^{-2\pi u}}{2\sqrt2\,\pi^{3/2}u},\quad
T_2=-\frac{i\,(e^{-2\pi u}+e^{2\pi u})}{\sqrt2\,\pi^{3/2}u},\quad
T_3=-\frac{(-1)^{1/4}e^{-2\pi u}}{4\sqrt2\,\pi^{5/2}\sqrt u\,(u-i)},\quad
T_4=\frac{(\tfrac18+\tfrac i8)e^{-2\pi u}}{\pi^{5/2}\sqrt u\,(u-i)}.
$$

*Transcription caveat.* $T_3+T_4\equiv0$ identically (Lemma 13.24), so the last two terms carry no
information and any transcription error in them is invisible. The two sums and $T_1,T_2$ determine the
statement.

---

### 13.14.2 Two elementary lemmas

**Lemma 13.23 (identification of the first sum).** For $|u|<1$,

$$
S_1(u):=\sum_{k\ge0}(-iu)^k\zeta\!\left(\tfrac32+k\right)=G(u)=\int_0^\infty e^{-iut}\,\mathrm{Li}_{1/2}(e^{-t})\,dt .
\tag{13.E26}
$$

*Proof.* $\frac{1}{n+iu}=\frac1n\sum_{k\ge0}(-iu/n)^k$ converges absolutely for $|u|<n$ and the double
sum is absolutely convergent for $|u|<1$ (terms $|u|^k\zeta(\tfrac32+k)$, and $\zeta(\tfrac32+k)\to1$);
summing over $n$ first gives $\sum_k(-iu)^k\zeta(\tfrac32+k)$. The integral is
$\sum_n n^{-1/2}\int_0^\infty e^{-(n+iu)t}dt$. $\square$

(The second equality is the observation of `t_d696e826`; note that (13.E26) holds **only** for $|u|<1$ —
the series has radius $1$ because $\zeta(\tfrac32+k)\to1$.)

**Lemma 13.24 (the RHS of E1 collapses).** $\;(-1)^{1/4}/(4\sqrt2)=(1+i)/8$, hence $T_3+T_4\equiv0$ and

$$
\mathrm{RHS}(u)=T_1+T_2=-iB(u)-2iC(u)=\frac{-i}{2\sqrt2\,\pi^{3/2}u}\left(e^{-2\pi u}+2e^{2\pi u}\right),
\qquad
B(u):=\frac{e^{-2\pi u}}{2\sqrt2\,\pi^{3/2}u},\quad C(u):=\frac{e^{2\pi u}}{2\sqrt2\,\pi^{3/2}u}.
\tag{13.E27}
$$

*Verification.* $\bigl|\mathrm{RHS}-(13.E27)\bigr|/\lvert\mathrm{RHS}\rvert\le2.1\cdot10^{-41}$ at all five
test points (log, part F); $\lvert\mathrm{RHS}\rvert/\lvert iB\rvert-1=1+2e^{4\pi u}$ (measured
$7.03,\,1.07\cdot10^3,\,5.7\cdot10^5,\,1.64\cdot10^{11},\,1.07\cdot10^3$). $\square$

So the RHS of E1 is a **single term plus a mirror image**, and the mirror is exponentially larger.
This is the reason no prefactor repair can work: $P(u)$, $\mathrm{KAP}(u)$ are smaller than $e^{-2\pi u}$,
the mirror is $e^{+2\pi u}$.

---

### 13.14.3 The corrected identity

> **Box 13.25 (Theorem 13.25 — Mellin–Barnes form of the half-zeta ladder).** For $\operatorname{Re}u>0$
> and $0<c<\tfrac12$,
> $$
> \boxed{\;
> G(u)=\sum_{n\ge1}\frac{n^{-1/2}}{n+iu}
> =\frac{1}{2\pi i}\int_{(c)}\Gamma(s)\Gamma(1-s)\,\zeta\!\left(\tfrac32-s\right)(iu)^{-s}\,ds\;},
> \qquad (iu)^{-s}:=e^{-s\operatorname{Log}(iu)} .
> \tag{13.E28}
> $$
> The integral converges absolutely, uniformly on compact sets of the half-plane $\operatorname{Re}u>0$.

*Proof.* Start from Euler's beta kernel, valid for $0<c<1$ and $|\arg w|<\pi$:

$$
\frac{1}{1+w}=\frac{1}{2\pi i}\int_{(c)}\Gamma(s)\Gamma(1-s)\,w^{-s}ds .
\tag{13.E29}
$$

(Standard: for $|w|<1$ close the contour to the left, $\Gamma(s)\Gamma(1-s)=\pi/\sin\pi s$ has residues
$(-1)^k$ at $s=-k$, giving $\sum_k(-w)^k$; for $|w|>1$ close to the right.) Put $w=iu/n$, so that
$n^{-1/2}/(n+iu)=n^{-3/2}(1+iu/n)^{-1}$ and $|\arg(iu)|<\pi$ because $\operatorname{Re}u>0$. Then

$$
G(u)=\frac{1}{2\pi i}\int_{(c)}\Gamma(s)\Gamma(1-s)(iu)^{-s}\Bigl[\sum_{n\ge1}n^{\,s-3/2}\Bigr]ds
=\frac{1}{2\pi i}\int_{(c)}\Gamma(s)\Gamma(1-s)\zeta\!\left(\tfrac32-s\right)(iu)^{-s}ds,
$$

the bracket being $\zeta(\tfrac32-s)$ for $\operatorname{Re}s<\tfrac12$. The interchange is justified by
absolute convergence: on $s=c+it$,

$$
\bigl|\Gamma(s)\Gamma(1-s)\bigr|=\frac{\pi}{|\sin\pi s|}\le\frac{2\pi}{e^{\pi|t|}-1},\qquad
\Bigl|\zeta\!\left(\tfrac32-c-it\right)\Bigr|\le\zeta\!\left(\tfrac32-c\right)<\infty
\quad(\text{since } \tfrac32-c>1),
$$

and $|(iu)^{-s}|=|u|^{-c}$, while $\sum_n n^{c-3/2}<\infty$. The product is integrable over $t\in\mathbb R$
and summable over $n$, so Fubini applies. $\square$

**Corollary 13.26 (closing left recovers E1's first sum — and only that).** For $|u|<1$ the contour in
(13.E28) may be closed to the left, and the residues at $s=0,-1,-2,\dots$ reproduce (13.E26) term by term:

$$
\operatorname*{Res}_{s=-k}\Bigl[\Gamma(s)\Gamma(1-s)\zeta(\tfrac32-s)(iu)^{-s}\Bigr]
=(-1)^k\zeta\!\left(\tfrac32+k\right)(iu)^{k}=(-iu)^k\zeta\!\left(\tfrac32+k\right),\qquad k\ge0 .
$$

*Proof.* $\Gamma(s)\Gamma(1-s)=\pi/\sin\pi s$ has residue $(-1)^k$ at $s=-k$ (from
$\sin\pi s\sim(-1)^k\pi(s+k)$), and $\zeta(\tfrac32-s)(iu)^{-s}$ is analytic there. The arcs vanish for
$|u|<1$: on $\operatorname{Re}s=-K$, $|\Gamma\Gamma|\le2\pi e^{-\pi|\operatorname{Im}s|}$,
$|\zeta(\tfrac32+K-iT)|\le\zeta(\tfrac32+K)$, and
$|(iu)^{K-iT}|=|u|^{K}e^{T\arg(iu)}$, so the horizontal segments decay like
$|u|^{K}e^{-(\pi-|\arg(iu)|)T}$ and the vertical one like $|u|^{K}$. $\square$

**Numerics.** $\lvert S_1(u)/G(u)-1\rvert=1.96\cdot10^{-17}$ ($u=0.1$), $2.08\cdot10^{-17}$ ($u=0.5$)
— the two sides of (13.E26) agree at the accuracy of the ground truth.

> **Proposition 13.27 (the second sum of E1 is the *other* residue family).** The remaining poles of the
> integrand of (13.E28) lie to the right of the contour. They are $s=\tfrac12$ (pole of
> $\zeta(\tfrac32-s)$) and $s=1+k$, $k\ge0$ (poles of $\Gamma(1-s)$), with residues
> $$
> \operatorname*{Res}_{s=1/2}=-\pi(iu)^{-1/2},\qquad
> \operatorname*{Res}_{s=1+k}=(-1)^{k+1}\zeta(\tfrac12-k)(iu)^{-1-k}=i^{\,k+1}\zeta(\tfrac12-k)u^{-1-k}.
> \tag{13.E30}
> $$
> Consequently the second sum of E1 satisfies the **term-by-term** identity
> $$
> \mathrm{KAP}(u)\,\zeta(\tfrac12-k)\,i^ku^{-3/2-k}
> =\mathrm{KAP}(u)\,(-iu^{-1/2})\cdot\operatorname*{Res}_{s=1+k},
> \qquad\text{for every } k\ge0 ,
> \tag{13.E31}
> $$
> and $\mathrm{KAP}(u)\sum_k\zeta(\tfrac12-k)i^ku^{-3/2-k}=u^{-3/2}\mathrm{KAP}(u)\,S_-\!\left(\tfrac{i}{u}\right)$,
> where $S_-(z)=\sum_{m\ge0}\zeta(\tfrac12-m)z^m$ is the half-zeta ladder of §10.1.

*Proof.* At $s=1+k$: $\Gamma(1-s)$ has residue $(-1)^{k+1}/k!$; $\Gamma(1+k)=k!$ cancels it; and
$(-1)^{k+1}i^{-1-k}=i^{2k+2-k-1}=i^{k+1}$. At $s=\tfrac12$: $\zeta(1+\varepsilon)=-1/\varepsilon+O(1)$
with $\varepsilon=\tfrac12-s$, and $\Gamma(\tfrac12)^2=\pi$. For (13.E31) divide (13.E30) into the E1 term:
$i^k u^{-3/2-k}=(-iu^{-1/2})\,i^{k+1}u^{-1-k}$. $\square$

*Numerics* (log, part D): at $u=\tfrac12$ the ratio E1-term/right-residue equals
$\mathrm{KAP}(u)(-iu^{-1/2})$ to all nine printed digits for $k=0,\dots,5$, i.e. the term identity
(13.E31) holds term by term and not merely in sum.

**The diagnosis, in one sentence.** The two sums of E1 are the residues of one integrand taken from the
two sides of the contour, and E1 adds them while deleting the integral that separates them. Only the
left reading is a convergent series for $|u|<1$ (Lemma 13.23); the right one has **zero radius of
convergence for every $u$**, since by the functional equation
$|\zeta(\tfrac12-k)|\sim\Gamma(k+\tfrac12)(2\pi)^{-k}$ and

$$
\left|\frac{\text{term}_{k+1}}{\text{term}_k}\right|=\frac{k+O(1)}{2\pi|u|}\longrightarrow\infty .
\tag{13.E32}
$$

So (13.E30) can never be *added* to (13.E26): it is an asymptotic series, and (13.E32) is the precise sense in
which E1's second sum is not an identity term. This reproduces and completes the term-by-term map of
`t_d696e826`.

---

### 13.14.4 The closed form that E1 mistook for the integral

E1's RHS is not random: its first term is exactly the leading term of the correct asymptotic expansion.

> **Proposition 13.28 (Watson expansion of $P\,G$).** As $u\to+\infty$ along $\mathbb R_+$,
> $$
> P(u)\,G(u)=-iB(u)\left[1+\frac{c_1}{u^{1/2}}+\frac{c_3}{u^{3/2}}+O(u^{-2})\right],
> \qquad
> c_1=\frac{e^{-i\pi/4}\zeta(\tfrac12)}{\pi},\quad
> c_3=\frac{i\,e^{-i\pi/4}\zeta(-\tfrac12)}{\pi}.
> \tag{13.E33}
> $$
> *Proof.* By the Lambert–Lerch expansion $\mathrm{Li}_{1/2}(e^{-t})=\sqrt{\pi}\,t^{-1/2}+\sum_{k\ge0}\zeta(\tfrac12-k)\frac{(-t)^k}{k!}$
> (valid for $|t|<2\pi$), and $\int_0^\infty e^{-iut}t^{\alpha-1}dt=\Gamma(\alpha)(iu)^{-\alpha}$ for
> $0<\alpha<1$:
> $$
> G(u)=\pi(iu)^{-1/2}+\frac{\zeta(\tfrac12)}{iu}-\zeta(-\tfrac12)(iu)^{-2}+O(u^{-5/2}),
> $$
> and multiplying by $P(u)$ term by term, using $P(u)\pi(iu)^{-1/2}=-iB(u)$ and
> $P(u)/(-iB(u))=ie^{-i\pi/4}u^{1/2}/\pi$, gives (13.E33). The passage from the series to the asymptotic
> statement is Watson's lemma for the endpoint $t=0$ (split $\int_0^\delta+\int_\delta^\infty$; the
> second piece is $O(u^{-N})$ for every $N$ by repeated integration by parts since
> $\mathrm{Li}_{1/2}(e^{-t})$ is smooth off $t=0$). $\square$

*Numerics* (log, part E): $(P G/(-iB)-1)u^{1/2}$ equals
$-0.3508+0.3035i$, $-0.32963+0.32776i$, $-0.328742+0.328648i$ at $u=2,50,1000$, against the predicted
$c_1=-0.32869525+0.32869525i$; and $u\bigl[(PG/(-iB)-1)u^{1/2}-c_1\bigr]$ equals
$-0.046785-0.046797i$ at $u=1000$ against the predicted $c_3=-0.04679084-0.04679084i$. Two independent
constants of the expansion are confirmed.

**Remark 13.29 (what E1 got right and what it replaced).** Comparing (13.E33) with (13.E27): E1's $-iB(u)$
**is** the leading term of $P\,G$; E1 then replaces the whole subleading series
$1+c_1u^{-1/2}+\dots$ by the *mirror* $-2iB^{-1}C=-2e^{4\pi u}$, i.e. by a term of size
$e^{4\pi u}$ instead of $O(u^{-1/2})$. Read as a two-lip object, $e^{-2\pi u}+2e^{2\pi u}$ uses the
**sum** of the two lips, whereas every correct statement in §10 uses their **difference**
$1-e^{\mp2\pi iz}$ (the lip multiplier of Thm 10.9; cf. §10.2(i), where the printed kernel
$1+e^{-2\pi t}$ is identified as the same multiplier at $z=\tfrac12+it$). E1 keeps the even part of a
structure whose content sits in the odd part.

---

### 13.14.5 Numerical certificate at the five test points

Test set $\mathcal T=\{0.1,\,0.5,\,1.0,\,2.0,\,0.5+0.3i\}$. Ground truth: $G$ by Euler–Maclaurin
($N=2000$, three corrections, tail by the exact integral
$\int_N^\infty x^{-1/2}(x+c)^{-1}dx=2c^{-1/2}\arctan\sqrt{c/N}$); stability $<5\cdot10^{-17}$ against
$N=4000$ and against dropping the last correction term.

**E1 as written — fails 5/5.**

| $u$ | LHS (generous reading) | RHS | $\lvert$LHS$-$RHS$\rvert$ | rel |
|---|---|---|---|---|
| $0.1$ | $-0.29258-0.41801i$ | $-2.71905i$ | $2.32$ | $0.853$ |
| $0.5$ | $0.00171-0.00269i$ | $-5.88263i$ | $5.88$ | $0.9995$ |
| $1.0$ | $3.2\cdot10^{-5}-7.5\cdot10^{-5}i$ | $-68.0007i$ | $68.0$ | $1.000$ |
| $2.0$ | $2.4\cdot10^{-8}-8.3\cdot10^{-8}i$ | $-18206.9i$ | $18207$ | $1.000$ |
| $0.5+0.3i$ | $-0.00319+0.00045i$ | $4.90807-1.12701i$ | $5.04$ | $1.0006$ |

"Generous" means: the first sum is replaced by its analytic continuation $G$ (for $|u|\ge1$ the series
itself diverges, so E1 is not even *defined* on two of the five points), and the second sum is read at
minimal-term truncation (its only sensible reading, §13.14.3). The literal reading agrees: rel
$0.853,\,1.000,\,1.0006$ at the three points where the first series converges. The figure
$\max\lvert\mathrm{RHS}\rvert=18207$ of `t_d696e826` is reproduced exactly.

**Theorem 13.25 (Box 13.25) — passes 5/5.** Relative deviation of the contour integral (13.E28) from $G$,
for three contour positions:

| $u$ | $c=0.20$ | $c=0.30$ | $c=0.45$ |
|---|---|---|---|
| $0.1$ | $4.4\cdot10^{-15}$ | $5.5\cdot10^{-15}$ | $7.7\cdot10^{-15}$ |
| $0.5$ | $5.0\cdot10^{-15}$ | $5.3\cdot10^{-15}$ | $5.6\cdot10^{-15}$ |
| $1.0$ | $5.0\cdot10^{-15}$ | $4.8\cdot10^{-15}$ | $4.5\cdot10^{-15}$ |
| $2.0$ | $4.4\cdot10^{-15}$ | $3.9\cdot10^{-15}$ | $3.3\cdot10^{-15}$ |
| $0.5+0.3i$ | $3.1\cdot10^{-10}$ | $3.2\cdot10^{-10}$ | $3.4\cdot10^{-10}$ |

Worst case $3.4\cdot10^{-10}$, against the required $10^{-6}$. (The complex point is quadrature-limited;
the integrand is analytic in $t$ with poles at $t=\pm i c,\pm i(1-c)$ and the tanh–sinh panels straddle
them.) The contour position is immaterial to $10^{-14}$, as it must be.

---

### 13.14.6 The critical line: what the corrected identity does and does not give

**Corollary 13.30 (the $u$-Mellin strip — the gap).** For $0<\operatorname{Re}s<\tfrac12$,

$$
\int_0^\infty u^{s-1}G(u)\,du=\frac{\pi e^{-i\pi s/2}}{\sin\pi s}\,\zeta\!\left(\tfrac32-s\right).
\tag{13.E34}
$$

*Proof.* $\int_0^\infty u^{s-1}(n+iu)^{-1}du=n^{s-1}\int_0^\infty v^{s-1}(1+iv)^{-1}dv$ and the last
integral is $\pi e^{-i\pi s/2}/\sin\pi s$ (keyhole around the pole $v=i$; residue $-i$). Summation is
legitimate exactly when $\sum_n n^{s-3/2}$ converges, i.e. $\operatorname{Re}s<\tfrac12$, and the
$u\to0$ end requires $\operatorname{Re}s>0$ since $G(0)=\zeta(\tfrac32)\ne0$. $\square$

So the $u$-reading of E1's ladder sees $\zeta(w)$ **only** for $w=\tfrac32-s\in(1,\tfrac32)$, and after
the reflection $\zeta(w)=\chi(w)\zeta(1-w)$ only for $w\in(-\tfrac12,0)$. The whole critical strip
$0<w<1$, and with it the line $\operatorname{Re}w=\tfrac12$, is **a gap, not a boundary**: no point of
$\mathcal T$ and no convergent reading of E1 reaches it. (Numerically (13.E34) is confirmed at
$s=0.15,\,0.35$ to $1.1\cdot10^{-8}$ by direct quadrature, log part G; `t_d696e826` reports
$1.7\cdot10^{-18}$ with a refined quadrature.)

*Scope of the word "gap" (added in this revision).* (13.E34) is a statement about the $u$-*integral*. The
$s$-*contour* of the same object converges on every line $-\tfrac12<\operatorname{Re}s<2$, hence does
sample $\zeta$ inside the critical strip — as a superposition, never as a value; see §13.14.7
(Theorem 13.32, Remark 13.39), where the precise difference between the two statements is proved.
The gap is in the transform, not in the representation.

**Proposition 13.31 (the E1 slot cannot carry the critical line).** No convergent reading of E1's ladder —
irrespective of the prefactors $P(u)$, $\mathrm{KAP}(u)$, of the powers $u^{-3/2-k}$, or of the signs of
$\pm2\pi u$ — produces a formula for $\zeta(\tfrac12+it)$ with $t$ a continuous parameter. The
obstruction is structural: every term of E1 is indexed by the half-integers $\tfrac32+k$ and
$\tfrac12-k$, and the only way the critical line can enter is through a **continuous** exponent.

*Proof.* By Lemma 13.23, Corollary 13.26 and Proposition 13.27, E1 is built from $\zeta$ at
$\tfrac32+k$ and $\tfrac12-k$ only, and from $u$-powers; the $u$-dependence of the closed forms is
$e^{\pm2\pi u}$, $u^{-1}$, $u^{-1/2}$. Any convergent reading of the ladder is a function of $u$ whose
$\zeta$-content is (13.E34), i.e. $\zeta$ at $\tfrac32-s$ for $0<\operatorname{Re}s<\tfrac12$; by
Corollary 13.30 the line $\operatorname{Re}w=\tfrac12$ corresponds to $s=1-it$, which lies *outside* the
domain of absolute convergence, and reaching it requires extending $\zeta(\tfrac32-s)$ across
$\operatorname{Re}w=1$ and then applying the reflection — i.e. exactly the two analytic steps that
produce the triple-subtracted Mellin statement of Theorem 13.13 (M12). Those steps are performed in
`t_d696e826` and give (13.E10), not a new formula. $\square$

*Scope.* The proposition is a statement about the **slot**: it forbids the critical line to appear in
E1's summations and closed forms. It does not forbid a critical-line formula elsewhere in the
manuscript, and it does not forbid one obtained by replacing E1's *kernel* — that replacement is
precisely M12 (§13.14.6 below).

**Where Ye cancellation enters (§10, §10.11).** By Proposition 13.27 the second sum of E1 is
$u^{-3/2}\mathrm{KAP}(u)S_-(i/u)$ with $S_-(z)=\sum_{m\ge0}\zeta(\tfrac12-m)z^m$ — literally the
half-zeta ladder of §10.1, not a look-alike. What §10 knows about $S_-$ is Box 10.1: the same ladder,
**dressed term by term by the factor** $\bigl[1-Y_e(z)Y_e(-1/n)\bigr]$, equals a partial-fraction sum
minus the boundary term $\pi Y_o(-z)Y_e(z)/(-z)^{1/2}$. The dressing is not cosmetic: by Theorem 10.16
($\mathcal A(\nu)\mathcal B(\nu)=2\pi i/\nu$, hence $Y_e(1/\nu)Y_e(-1/\nu)=1$ for every
$\operatorname{Re}\nu>0$) the bracket vanishes **identically on the lattice**, so every diagonal residue
is zero (Lemma 10.2), and that is what allows the ladder to be transformed rather than merely summed.
The algebraic bridge between the two variables is one line:

$$
\frac{1}{1-nz}\Big|_{z=i/u}=\frac{iu}{n+iu},
\qquad\text{hence}\qquad
G(u)=\frac{1}{iu}\sum_{n\ge1}\frac{n^{-1/2}}{1-nz}\Big|_{z=i/u},
\tag{13.E35}
$$

so E1's ladder is the **undressed** ladder of Box 10.1 at $z=i/u$. E1 has neither the dressing (so its
residues do not vanish and its second sum is asymptotic, (13.E32)) nor a transform with a continuous
exponent (so it never reaches $\operatorname{Re}s=\tfrac12$). Those are precisely the two ingredients of
the conditional critical-line statement of §10 (Theorem 10.4 / Corollary 10.5), whose numerical status
is still OP-6, and of the unconditional one, M12.

**Answer to the question posed with E1.** *Does the corrected identity give a formula for $\zeta$ on the
critical line?* **No** — and this section says why in the strongest form available. The rescued identity
itself is (13.E38) of §13.14.7 (Box 13.35): $P G+iB=PJ_c$, verified at all five test points to
$1.7\cdot10^{-25}$; it is exact and it is not a critical-line formula, because E1's two ladders are
the two residue families of one Mellin–Barnes integrand whose $\zeta$-argument moves in
$\operatorname{Re}w\in(1,\tfrac32)\cup(-\tfrac12,0)$, so the critical strip is unreachable from the E1
slot by any rewriting of its terms (Proposition 13.31). A formula on $\operatorname{Re}s=\tfrac12$ needs a
change of *kernel*, not of prefactor: either $x^{It-1}$ in place of $e^{-iut}$ (M12, Theorem 13.13,
exact and verified to $10^{-25}$) or the dressed ladder plus the Mellin transform of §10 (conditional).
E1 is not a third route; it is the first of the three steps of the first one, read in the variable in
which the answer is a phase.

---

### 13.14.7 The residue families are contour shifts: the subtraction terms of M12, and what converges the ladder

§13.14.3 used Box 13.25 in one direction only: the left family is E1's first sum (§13.14.3 Corollary 13.26)
and the right family is E1's second sum, asymptotic (§13.14.3 Proposition 13.27). This section moves the
*same* contour the other way. Every step picks exactly one residue, every picked residue is exactly one
term of M12, and what is left behind is a **convergent** contour integral standing where E1's divergent
series stood. This is the operative form of the rescue: not a repaired prefactor, but the object that
E1's second sum was an asymptotic shadow of.

Throughout $c_0\in(0,\tfrac12)$, $\Phi(s):=\Gamma(s)\Gamma(1-s)\zeta(\tfrac32-s)(iu)^{-s}$ and
$J_c(u):=\frac{1}{2\pi i}\int_{(c)}\Phi(s)\,ds$, so that Box 13.25 reads $G(u)=J_{c_0}(u)$.

> **Theorem 13.32 (first shift; the $\zeta$ pole at $s=\tfrac12$).** For $\operatorname{Re}u>0$ and every
> $c$ with $\tfrac12<c<1$,
> $$
> G(u)=\pi(iu)^{-1/2}+J_c(u). \tag{13.E36}
> $$

*Proof.* $\Phi$ is meromorphic in $-\tfrac12<\operatorname{Re}s<2$, where its poles are $s=0$ and $s=1$
(of $\Gamma(s)\Gamma(1-s)=\pi/\sin\pi s$) and $s=\tfrac12$ (of $\zeta(\tfrac32-s)$); the deformation from
$c_0\in(0,\tfrac12)$ to $c\in(\tfrac12,1)$ crosses **only** $s=\tfrac12$, because $c_0>0$ leaves $s=0$ on
the far side. That pole is simple, with residue $-\pi(iu)^{-1/2}$: writing $\varepsilon=\tfrac12-s$ one has
$\zeta(\tfrac32-s)=\zeta(1+\varepsilon)=\varepsilon^{-1}+O(1)$, so $\operatorname{Res}_{s=1/2}
\zeta(\tfrac32-s)=-1$, and $\Gamma(\tfrac12)^2=\pi$. On the rectangle $[c_0,c]\times[-T,T]$, with the
vertical sides oriented as in Green's theorem, the horizontal segments vanish as $T\to\infty$ because
on them
$$
|\Gamma(s)\Gamma(1-s)|=\frac{\pi}{|\sin\pi s|}\le 2\pi e^{-\pi|\operatorname{Im}s|},\qquad
|(iu)^{-s}|=|u|^{-\operatorname{Re}s}e^{\operatorname{Im}s\,\arg(iu)},\qquad
\Bigl|\zeta\bigl(\tfrac32-s\bigr)\Bigr|\le C\,(1+|\operatorname{Im}s|)^{1/2},
$$
the last uniformly for $\tfrac32-\operatorname{Re}s\in[-\tfrac12,2]$ (convexity bound
$\zeta(\sigma+it)=O(t^{(1-\sigma)/2+\varepsilon_0})$ in the strip). Since $0<\arg(iu)<\pi$ for
$\operatorname{Re}u>0$, the product is $O(e^{-\delta|\operatorname{Im}s|})$ with
$\delta=\min(\arg(iu),\pi-\arg(iu))>0$. Hence $J_c-J_{c_0}=\operatorname{Res}_{s=1/2}\Phi
=-\pi(iu)^{-1/2}$, and with $G=J_{c_0}$ this is (13.E36). $\square$

*Verification* (S1 and S2 of `numerics/ch07K_shift_checks.py`): at $c=\tfrac34$ the worst relative
deviation over the five test points is $1.7\cdot10^{-25}$; in Box 13.25's own range $c=0.20,0.30,0.45$
the integral reproduces $G$ to $1.3\cdot10^{-25}$ (S1). S1 also shows that the hypothesis
$\tfrac12<c<1$ is **sharp**: at $c=0.60$ and $c=0.90$ the same integral differs from $G$ by rel
$1.3$–$3.8$, and (13.E36) says exactly how much — $J_c=G-\pi(iu)^{-1/2}$, which is the content of S2.

> **Theorem 13.33 (second shift; the $\Gamma$ pole at $s=1$).** For $\operatorname{Re}u>0$ and every $c$
> with $1<c<2$,
> $$
> G(u)=\pi(iu)^{-1/2}+\frac{\zeta(\tfrac12)}{iu}+J_c(u). \tag{13.E37}
> $$

*Proof.* Repeat the deformation of Theorem 13.32 across $s=1$, where $\Gamma(1-s)$ has a simple pole;
$\operatorname{Res}_{s=1}\Phi=(-1)^{1}\zeta(\tfrac12)(iu)^{-1}=-\zeta(\tfrac12)/(iu)$, which is
(13.E30) at $k=0$. $\square$

*Verification* (S3): worst relative deviation $9.5\cdot10^{-25}$.

**Remark 13.34 (the two constants are M12's two subtraction terms).** In the mirror normalisation
$s\mapsto1-\sigma$ of Box 13.25 the two residues of Theorems 13.32–13.33 sit at $\sigma=\tfrac12$ (the
$\zeta$ pole) and $\sigma=0$ (the $\Gamma$ pole) — precisely the two singularities whose subtraction in
Theorem 13.13 produces $\sqrt\pi/(s-\tfrac12)$ and $\zeta(\tfrac12)/s$. The transport is the
$u$-Mellin dictionary of Corollary 13.30: $\int_0^\infty u^{\sigma-1}\pi(iu)^{-1/2}du\propto\pi/(\sigma-
\tfrac12)$ and $\int_0^\infty u^{\sigma-1}\zeta(\tfrac12)/(iu)\,du\propto\zeta(\tfrac12)/\sigma$.
So (13.E10)'s "two subtractions" and the present "two residues" are one bookkeeping, and §13.14.7 gives
the contour proof of what §13 obtains by splitting $\int_0^\infty=\int_0^1+\int_1^\infty$: the
subtractions are residues, and residues may be taken one at a time.

> **Corollary 13.35 (Box 13.35 — the rescued identity $E1'$).** For $\operatorname{Re}u>0$ and every $c$
> with $\tfrac12<c<1$,
> $$
> \boxed{\;P(u)\,G(u)+iB(u)=P(u)\,J_c(u)\;}
> \qquad\Longleftrightarrow\qquad
> \boxed{\;P(u)\,G(u)=-iB(u)+P(u)\,J_c(u)\;}
> \tag{13.E38}
> $$
> where $J_c=\frac{1}{2\pi i}\int_{(c)}\Gamma(s)\Gamma(1-s)\zeta(\tfrac32-s)(iu)^{-s}ds$ converges
> absolutely. Identity (13.E38) is E1 with exactly two changes: the second sum is replaced by the contour
> $J_c$ of which it is the residue series, and the mirror term $-2iC$ is deleted.

*Proof.* Multiply (13.E36) by $P(u)$ and use $P(u)\pi(iu)^{-1/2}=-iB(u)$, which is one line of algebra:
$P(u)\pi(iu)^{-1/2}=e^{-i\pi/4}\pi u^{-1/2}e^{-i\pi/4}/(2\sqrt2\pi^{5/2}\sqrt u)
=-i\,e^{-2\pi u}/(2\sqrt2\pi^{3/2}u)=-iB(u)$. $\square$

*Verification* (S4, the certificate required for this card): five test points, $c=\tfrac34$,

| $u$ | $P G+iB$ | $PJ_c$ | rel |
|---|---|---|---|
| $0.1$ | $0.059505+0.272807i$ | $0.059505+0.272807i$ | $3.9\cdot10^{-31}$ |
| $0.5$ | $0.00158773+0.00291425i$ | same | $1.2\cdot10^{-30}$ |
| $1.0$ | $3.22833\cdot10^{-5}+4.37744\cdot10^{-5}i$ | same | $1.2\cdot10^{-30}$ |
| $2.0$ | $2.37611\cdot10^{-8}+2.74659\cdot10^{-8}i$ | same | $1.1\cdot10^{-30}$ |
| $0.5+0.3i$ | $-5.79880\cdot10^{-5}-0.00316139i$ | same | $1.7\cdot10^{-25}$ |

worst case $1.7\cdot10^{-25}$, against the required $10^{-6}$: **PASS 5/5**. Compare §13.14.5: E1 itself
scores rel $0.853$–$1.0006$ on the same points.

**Remark 13.36 (E1 is right to leading order, and wrong by exactly the mirror).** Combining (13.E38) with
Proposition 13.27: E1's second sum is the residue family of $J_c$, i.e. the beginning of the asymptotic
expansion of $PJ_c$ — a quantity that is $o(1)$ compared with $iB$. Hence E1's LHS is
$-iB\,(1+o(1))$, while E1's RHS is $-iB-2iC$ with $|2iC|/|iB|=2e^{4\pi u}$ (Lemma 13.24). E1 is therefore
not a mis-derived identity but a correct leading asymptotic **plus** a mirror image that overruns it by
$2e^{4\pi u}$ — which is why ten different prefactor repairs in `t_d696e826` all stalled at rel
$\ge0.915$.

> **Proposition 13.37 (the reflection weight is what converges the residue family).** Insert the Lerch
> weight $1/k!$ into the right-hand family of (13.E30). Then for $|u|>1/(2\pi)$
> $$
> \sum_{k\ge0}(-1)^k\zeta(\tfrac12-k)\,\frac{(iu)^{-1-k}}{k!}
> =\frac{1}{iu}\Bigl[\operatorname{Li}_{1/2}\bigl(e^{i/u}\bigr)-\sqrt\pi\,e^{i\pi/4}u^{1/2}\Bigr],
> \tag{13.E39}
> $$
> and the series is **geometric**: $|\text{term}_{k}/\text{term}_{k-1}|\to1/(2\pi|u|)$.

*Proof.* $\frac{1}{iu}\sum_k\zeta(\tfrac12-k)\frac{(i/u)^k}{k!}$ is the Lambert–Lerch series
$\operatorname{Li}_{1/2}(z)=\Gamma(\tfrac12)(-\ln z)^{-1/2}+\sum_k\zeta(\tfrac12-k)(\ln z)^k/k!$ at
$z=e^{i/u}$, $|\ln z|=1/|u|<2\pi$, with $(-i/u)^{-1/2}=e^{i\pi/4}u^{1/2}$ and $-1/(iu)=i/u$. The ratio is
$\frac{|c_k|}{|c_{k-1}|}\cdot\frac1{|u|}\to\frac{1}{2\pi|u|}$ by Remark 13.15 (Theorem 13.14: $|c_k|$
decays like $(2\pi)^{-k}$). $\square$

*Verification* (S5): (13.E39) holds to $9.2\cdot10^{-22}$, $1.6\cdot10^{-31}$, $4.5\cdot10^{-31}$,
$1.4\cdot10^{-24}$ at $u=0.5,\,1,\,2,\,0.5+0.3i$; the unweighted ratios at $u=0.5$ are
$0.25,0.67,1.04,\dots,3.02$ against $k/(2\pi|u|)=0.64,\dots,3.18$, i.e. (13.E32).

**Remark 13.38 (where Ye cancellation enters, quantitatively).** The residue generator of
Theorems 13.32–13.33 is Euler's reflection $\Gamma(s)\Gamma(1-s)=\pi/\sin\pi s$ — the *same* identity
that converts the keyhole of Theorem 10.16 into
$\mathcal B(\nu)=2\pi ie^{-\nu}\nu^{\nu}/\Gamma(1+\nu)$ and yields $\mathcal A(\nu)\mathcal B(\nu)=2\pi i/\nu$.
§10.11 is the multiplicative version of the pairing, §13.14 the additive (residue) one; both say that two
readings of one object differ by exactly the $\Gamma$-reflection factor. The quantitative link is in the
*rate*: the unweighted family grows like $k/(2\pi|u|)$ — Gevrey-1, zero radius, (§13.14.8) — while the
reflection-weighted family of Proposition 13.37 is geometric with ratio $1/(2\pi|u|)$, and
$1/(2\pi)=1/|\mathcal A(1)\mathcal B(1)|$ is the reciprocal of the cancellation constant at $\nu=1$.
This is the same statement as Remark 13.15 ("the functional equation does not merely rewrite the
ladder: it *converges* it") and as the dressing of Box 10.1: the $1/k!$ and the $Y_e$-dressing are two
faces of the reflection. E1 has neither, which is why both of its sums are formal.

**Remark 13.39 (the strip is a gap of the $u$-transform only, not of the contour).** Corollary 13.30
bounds the $u$-*integral*: its strip is $0<\operatorname{Re}\sigma<\tfrac12$. The $s$-*contour* of the
same $G$ converges absolutely on **every** line $-\tfrac12<c<2$ (the bound of Theorem 13.32), and its
value differs from $G$ only by the residues at $s=0,\tfrac12,1$ collected on the way — (13.E36) and
(13.E37) are the first two steps of that ladder, and the third shifts across $s=0$. Already at
$c\in(\tfrac12,1)$ the contour reads $\zeta(\tfrac32-s)$ on vertical lines with
$\operatorname{Re}w=\tfrac32-c\in(\tfrac12,1)$ — that is, inside the critical strip — and after the second
shift on lines with $\operatorname{Re}w\in(-\tfrac12,\tfrac12)$, strictly left of the critical line and
straddling it. (Equivalently: the critical line $\operatorname{Re}w=\tfrac12$ is $c=1$, which is exactly
the pole of $\Gamma(1-s)$ — the contour can approach the line but cannot be *placed* on it.) The two
statements are compatible because they concern different integrals. What is
genuinely missing on the line is not convergence but a **$\delta$-function in $s$**: converting a
superposition over $\operatorname{Re}s$ into the value at one point requires integrating in $u$, and that
is precisely the integral whose strip stops at $\operatorname{Re}\sigma=\tfrac12$. This is the precise
form of the "gap" of `t_d696e826`: a gap of the transform, not of the representation, and it is why the
contour rescues E1's *series* but not E1's *slot* (Proposition 13.31).

**Remark 13.40 (negative control: Borel–Laplace does not rescue the second sum either).** The natural
remaining hope is that the divergent family of (13.E30), being Gevrey-1 with no singularity on
$\mathbb R_+$, is Borel-summable to the contour value. It is not. Computing the Borel–Laplace integral
from the closed-form Borel transform
$\frac{1}{iu}\bigl[\operatorname{Li}_{1/2}(e^{it/u})-\sqrt\pi e^{i\pi/4}(t/u)^{1/2}\bigr]$ (with
$\operatorname{Li}_{1/2}$ on $|z|=1$ evaluated through the Hurwitz-zeta representation, checked against
$\operatorname{Li}_{1/2}(-1)=(\sqrt2-1)\zeta(\tfrac12)$) gives relative deviations
$7.6,\,0.149,\,1.08,\,2.29,\,0.89$ from $G-\pi(iu)^{-1/2}$ at $u=0.1,\,0.5,\,1,\,2,\,0.5+0.3i$ (S6).
So of the three readings of E1's second sum — residue sum (diverges), Borel–Laplace (converges to the
wrong function), contour $J_c$ (exact, Theorems 13.32–13.33) — only the contour is the identity, and
the only exact *series* is the reflection-weighted one of Proposition 13.37.

---

### 13.14.8 What is proved, what is verified, what is open

| statement | status |
|---|---|
| Lemma 13.23, Lemma 13.24 | proved (elementary); the algebra of (13.E27) verified to $10^{-41}$ |
| Theorem 13.25 (Box 13.25) | **proved** (Euler kernel + Fubini, hypotheses checked in the proof); verified 5/5 to $3.4\cdot10^{-10}$ (dps 40) and 5/5 to $1.3\cdot10^{-25}$ (dps 30, `numerics/ch07K_shift_checks.py`) |
| Corollary 13.26 | **proved** (arc estimates given); verified to $2\cdot10^{-17}$ |
| Proposition 13.27 | **proved** (residue computation, one line); (13.E31) verified term by term for $k=0,\dots,5$ |
| Proposition 13.28 | proved modulo Watson's lemma (standard, constants explicit); both $c_1$ and $c_3$ confirmed to $10^{-3}$ relative at $u=1000$ |
| Corollary 13.30 | **proved** (keyhole); quadrature-limited confirmation $1.1\cdot10^{-8}$ |
| Proposition 13.31 | **proved** as a statement about the E1 slot (the reduction to (13.E34) is exact) |
| Theorem 13.32 (first shift) | **proved** (rectangle deformation, bounds given); 5/5 to $1.7\cdot10^{-25}$, contour position immaterial |
| Theorem 13.33 (second shift) | **proved** (same deformation across $s=1$); 5/5 to $9.5\cdot10^{-25}$ |
| Remark 13.34 (residues = M12 subtractions) | bookkeeping, exact; the $u$-Mellin transport computed |
| Corollary 13.35 (Box 13.35, $E1'$) | **proved** (one line from 13.32); **5/5 PASS** at threshold $10^{-6}$, worst $1.7\cdot10^{-25}$ |
| Proposition 13.37 ($1/k!$ repair) | **proved** (Lambert–Lerch at $z=e^{i/u}$); verified to $1.4\cdot10^{-24}$ |
| Remark 13.38 (Ye link) | identification of the mechanisms (Euler reflection), plus the rate $1/(2\pi)=1/\lvert\mathcal A(1)\mathcal B(1)\rvert$ |
| Remark 13.39 (gap revisited) | **proved** (comparison of the two convergent domains) |
| Remark 13.40 (Borel negative) | **numerically refuted** at five points (rel $0.149$–$7.6$), no proof claimed |

**Open.** (i) The dressed form (13.E35)/Box 10.1 inherits OP-1: the interchange for the Gevrey-1 ladder
is still unproved. Nothing in §13.14.3–§13.14.4 depends on it — those sections never use $Y_e$ — but the Ye
connection of Remark 13.38 does. (ii) OP-6 (the numerical status of Corollary 10.5) is untouched: this
section neither confirms nor refutes it. (iii) We do **not** claim that no formula for
$\zeta(\tfrac12+it)$ exists without the functional equation; we claim that none exists inside the E1
slot, and §13.14.7 (Remark 13.39) states exactly which integral is responsible. (iv) The Borel question of
Remark 13.40 is settled negatively only in the plain Borel–Laplace normalisation tested; no claim is
made about other resummations (e.g. median summation of the reflection-weighted series, which converges
anyway).

---

### 13.14.9 Provenance and reproduction

* **E1** is transcribed verbatim from task `t_d696e826`; the transcription caveat of §13.14.1 is recorded
  because $T_3+T_4\equiv0$ makes those two terms unverifiable.
* `numerics/ch07K_e1_rescue.py` — parts A–G as cited above; `numerics/ch07K_e1_rescue.log`; mpmath
  1.4.1, dps 40, runtime $\approx2.3$ min (re-run and reproduced for this revision). No Mathematica.
* `numerics/ch07K_shift_checks.py` — parts S1–S6, the certificate for §13.14.7 (Box 13.25 at dps 30,
  the two shifts, Box 13.35/E1$'$ at the five test points, the $1/k!$ repair, the Borel control);
  `numerics/ch07K_shift_checks.log`; mpmath, dps 30, runtime $\approx1$ min.
  It is an *independent* implementation: separate summation for $G$ (Dirichlet sum + $\zeta$-tail),
  separate quadrature for $J_c$, and the identities are tested as they are printed, not through the
  derivations that produced them.
* Numbers borrowed rather than recomputed: the refined quadrature of (13.E34) ($1.7\cdot10^{-18}$) and
  the M12 residual table are from `t_d696e826` / `review/REVIEW_t_d696e826_E1_critical_line.md`.
* Cross-references used: Box 10.1, Lemma 10.2, Theorem 10.4, Corollary 10.5, §10.2, Theorem 10.16,
  Thm 10.9, Theorem 13.13, Remark 13.15.
