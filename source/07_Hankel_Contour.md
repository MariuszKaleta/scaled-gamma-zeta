# 7. Half-Zeta Hankel Contour and the Base Object $\mathcal F(z)$

*Revised 2026-10-27. The previous version is in `Thrash/07_Hankel_Contour_pre_2026-10-27.md`. All numbers
quoted below were recomputed for this revision with WolframScript (`numerics/ch06_hankel_checks.wl`) unless
another script is named.*

**What this chapter does.**
1. The Hankel loop integral of $Y_o$ is evaluated in closed form. This gives the base object $\mathcal F(z)$
   (§7.1–7.2).
2. $\mathcal F$ is written in five equivalent convergent forms (§7.3).
3. The half-zeta (bilateral) form of $\mathcal F$ is analysed term by term. Every single term is an exact
   identity, but the sum over terms diverges on **both** sides (§7.4). §7.4.4 then replaces the negative-half-integer
   block by its PolyLog/coverage form: the block becomes convergent, its Hankel image collapses to a closed-form
   residue chain, and that chain turns out to be $\widetilde{\mathcal F}$ — the $Y_e$-cancelled object — so the
   substitution itself performs the $Y_e$ cancellation and gives no new information about $\mathcal F$ (§7.4.5).
4. The $Y_e$ cancellation is applied to $\mathcal F$. Removing $\Gamma^*$ turns $\mathcal F$ into a classical
   function whose Mellin transform is $\Gamma(s)\zeta(\tfrac32-s)$. The critical line then lies *inside* the
   strip of validity. The zeros $z_n$ of $\mathcal F$ are explained exactly, including the shift
   $c=-\tfrac1{12}$ (§7.5).
5. A Gaussian modification of the contour produces $\Gamma(s/2)$ next to $\zeta(s)$, i.e. the factor of the
   functional equation (§7.6).
6. The zero problem (OP-7.2, Conjecture 8.4a) is decoupled: the far field is a *single-dominant-saddle*
   statement with an elementary proof for $\widetilde{\mathcal F}$, and the compact region is settled
   numerically by the argument principle (§7.9).

| result | status |
|---|---|
| Thm 7.5: $\mathcal H[Y_o]=-\mathcal F/(\pi^2\sqrt{2\pi})$ | theorem |
| Forms F1–F5 of $\mathcal F$ (§7.3) | theorems; verified to $10^{-22}$–$10^{-27}$ |
| Per-term half-zeta identities (7.12), (7.13) | **new, verified** to $10^{-13}$ |
| Bilateral half-zeta sum $=\mathcal F$ | **formal only**; both tails diverge factorially (§7.4.3) |
| PolyLog (coverage) form of the $i\ge0$ block (§7.4.4) | **new, verified** to $10^{-9}$ (coverage), $10^{-26}$ (pole residues) and $\le10^{-19}$ (closed form of $\mathcal H[B]$) |
| Loop image of the coverage block: $\mathcal H[B]=-\widetilde{\mathcal F}/(\pi c)=\frac1{\sqrt{\pi z}}-\frac1\pi\sum_n e^{-z/n}n^{-3/2}$ | **new, verified** to $2\cdot10^{-19}$; supersedes $(*2.1*)=1/\sqrt{\pi z}$ (first pass, wrong avatar) |
| Left/right of the cut: on-axis poles give the full residue, half on each ray; off-axis poles nothing (§7.4.5) | **new, verified** to $10^{-26}$ |
| The convergent block equals (7.8) | **theorem** (Lem. 7.29, 7.30.1, Cor. 7.31–7.33); no new information about $\mathcal F$ |
| Both tails in closed form, $\mathcal F=-(\mathcal Z_-+\mathcal Z_+)$, §7.4.6 | **disputed** — reported to $10^{-10}$ by its author, **not reproduced** here: with both pieces checked to $15$ digits the sum misses $\mathcal F$ by $0.678,\ 0.187,\ 0.0139$ at $z=1,\frac32,2$, and the residual is not a small term ($\lvert R/\mathcal F\rvert=0.56$–$12$ on $1\le z\le6$, sign change at $z\approx2.2$). The two domain lemmas *are* theorems: both integrals converge on the closed sector $\lvert\arg z\rvert\le\pi/4$ and diverge outside it. **Update 2026-11-01:** the variant that is actually run uses a Bromwich $\mathcal Z_+$ in place of the ladder — (7.16n) — and on it the same cell reproduces $\mathcal F$ to $10^{-10}$ ($2.7\cdot10^{-10},2.0\cdot10^{-11},4.0\cdot10^{-12}$ at $z=1,\tfrac32,2$), so the discrepancy is located in the ladder truncation $i\le3$, not in the pair as computed. **§7.4.8** re-confirms the same identity to $\le1.3\cdot10^{-12}$ at $z=1,\tfrac32,2$ on a quadrature-free route (exact subtraction of the constant tail plus the log-power Bromwich image) |
| Internal structure of $\mathcal Z_-$ (§7.4.7): $\mathcal Z_-=2\operatorname{Re}\mathcal Z_-^{(b)}$; jump across the pole ray (7.16q); split (7.16r) | **new theorems + verified**: conjugation exact ($\lvert \mathcal Z_-^{(a)}-\overline{\mathcal Z_-^{(b)}}\rvert=0$); crossing to $9\cdot10^{-7}$ relative; split to $10^{-18}$–$10^{-13}$; the split is residue-free (genuinely two-term) only for $c\ge1/(2\sqrt\pi)=0.2821$ |
| Abscissa of the Bromwich $\mathcal Z_+$ (§7.4.8): $2$ is arbitrary, any $c>0$ gives the same value; truncation error $-\pi e^{cz}\sin(Yz)/z$ | **new theorems + verified**: $c$-independence of the value to $4.5\cdot10^{-12}$ (no trend in $c$, Lemma 7.33.13); the naive line does **not** converge in $Y$ (measured against Prop. 7.33.14); exact log-power scheme (7.16v)-(7.16w) reproduces $-\mathcal F-\mathcal Z_-$ to $\le1.3\cdot10^{-12}$ at $z=1,\tfrac32,2$ - better than the notebook's own quadrature, and quadrature-free |
| $\widetilde{\mathcal F}$ ($\Gamma^*$ removed): Poisson form and Mellin $=c\,\Gamma(s)\zeta(\tfrac32-s)$ | **new**; verified to $10^{-15}$ and $10^{-9}$ |
| Zero law $z_n=\frac\pi4(n+\frac12)^2-\frac1{12}+o(1)$ | **new**: the constant comes from Stirling; it agrees with the 12 computed zeros |
| Gaussian (theta) lift with $\Gamma(s)\zeta(2s)$ | **new**; verified to $10^{-8}$ |
| Zeros of $\mathcal F$: none off $\mathbb R$ in the far field; none with $\lvert z\rvert\le60$ | **the far-field half is false (numerically); the near-field part remains open** — falsified 2026-10-29: a complete census (winding numbers, two independent grids; the zero table is in [Chapter 8](08_Product_Formula_F.md), product subsection of §8.6) gives non-real zeros at $\operatorname{Im}z=19.62,\ 31.98,\ 43.57,\ 54.56,\ 60.82,\ 70.17,\ 80.78,\ 89.98,\ 96.63$ and above, all with $\arg z/\pi\approx0.46$–$0.50$. What survives: $\operatorname{Re}z\le-0.7017$ (Cor. 7.26), Prop. 7.21 for $\widetilde{\mathcal F}$, Thm 8.4.1 in $\lvert\arg z\rvert<\pi/4$. Numerical Result 7.23 does not cover $\operatorname{Re}z>0$, $8\le\operatorname{Im}z\le60$ |

---

## 7.1 The Hankel integral of $Y_o$

**Definition 7.1.** $\displaystyle\mathcal H[Y_o](z)=\frac1{2\pi i}\int_{-\infty}^{(0+)}Y_o(t)\,e^{tz}\,t^{-1/2}\,dt$.
The contour comes from $-\infty$, encircles $0$ counterclockwise and returns to $-\infty$.

**Tools.**
- **Lemma 7.11.** $U(a,a,w)=\frac1{\Gamma(a)}\int_0^\infty e^{-wv}v^{a-1}(1+v)^{-1}dv$ for $\operatorname{Re}w>0$.
- **Lemma 7.12.** $\displaystyle\frac1{2\pi i}\int_{-\infty}^{(0+)}t^{\nu}e^{t-a/t}dt
  =\sum_{n\ge0}\frac{(-a)^n}{n!\,\Gamma(n-\nu)}=a^{\frac{\nu+1}{2}}J_{-\nu-1}(2\sqrt a)$
  (absolutely convergent series for every $a$; $\nu=-1$ is $J_0$, the case used in Theorem 7.5).
  *Corrected 2026-10-28: the previous reading $a^{\nu/2}J_{-\nu}$ was off by one — it fails already at
  $\nu=-1$, where it would give $a^{-1/2}J_1$ instead of $J_0$. Verified against the series to
  $10^{-24}$ for $\nu=-\tfrac32,\,-1,\,\tfrac12$.*
- **Weber.** $\int_0^\infty J_0(2\sqrt{va})(1+v)^{-1}dv=2K_0(2\sqrt a)$.

**Theorem 7.5 (Hankel integral of $Y_o$).** Insert the HypergeometricU form of $Y_o$
([Theorem 4.13](04_Yo_Function.md#48-hypergeometricu-representation)):
$$Y_o(z)=\sqrt{\tfrac{z}{2\pi}}+\frac1{2\pi i}\int_{\mathbb R}\frac{-1}{\sqrt{2\pi z}}\Big[U\big(1,1,\tfrac{x+i\pi}{z}\big)-U\big(1,1,\tfrac{x-i\pi}{z}\big)\Big]g(x)\,dx .$$
Then
$$
\boxed{\mathcal H[Y_o](z)=\frac{2}{\sqrt{2\pi}}\cdot\frac1{2\pi i}\int_{-\infty}^{\infty}\Big[K_0\big(2\sqrt{(x-i\pi)z}\big)-K_0\big(2\sqrt{(x+i\pi)z}\big)\Big]g(x)\,dx},
\qquad g(x)=\frac{W(e^{x-1})}{1+W(e^{x-1})}.
$$

*Proof.*
- The leading term $\sqrt{t/2\pi}$ gives $1/\Gamma(0)=0$.
- In each $U$-branch, use Lemma 7.11 and then Lemma 7.12 with $\nu=-1$, which gives $J_0(2\sqrt{vz(x\pm i\pi)})$.
- The $v$-integral is Weber's identity. $\square$

---

## 7.2 The base object

**Definition 7.2.**
$$
\boxed{\mathcal F(z):=\frac{\pi}{i}\int_{-\infty}^{\infty}\Big[K_0\big(2\sqrt{(x+i\pi)z}\big)-K_0\big(2\sqrt{(x-i\pi)z}\big)\Big]g(x)\,dx}
\qquad\Longrightarrow\qquad \mathcal H[Y_o](z)=-\frac{\mathcal F(z)}{\pi^2\sqrt{2\pi}} .
$$

Reference values:

| $z$ | $\mathcal F(z)$ |
|---|---|
| 0.5 | $-1.3644265583$ |
| 1.5 | $-0.0150375235$ |
| 3 | $+0.0147300698$ |
| 3.5 | $+0.0076820044$ |
| 5 | $-0.0002562046$ |

$\mathcal F$ is holomorphic on $\mathbb C\setminus(-\infty,0]$. Its zeros, asymptotics and Hadamard structure are
treated in [Chapter 7 / §8](08_Product_Formula_F.md).

**Notation.**
- $\Gamma^*(w)=\Gamma(1+w)e^w/(\sqrt{2\pi}w^{w+1/2})$, so that $Y_e(-1/n)=1/\Gamma^*(n)$.
- $G_e(t)=1-\pi t\cot\pi t+\log(\pi t\csc\pi t)$.
- $k(u)=W(-e^{-1-u})/(1+W(-e^{-1-u}))$, with principal $W$; note $k<0$.
- $c=\pi^{3/2}/\sqrt2$ (a local constant for this chapter; distinct from the zero-shift $c=-\frac1{12}$ used in §7.5/§7.9 and ch. 08).
- $f_z(t)=e^{-z/t}/(\Gamma^*(t)\,t^{3/2})$.

**Numbering note (2026-11-25 editorial).** The result labels in this chapter are intentionally **not monotone**
in reading order: §7.4 (results 7.29–7.33.x) precedes §7.5–§7.9 (results 7.16–7.26, 7.34); `Theorem 7.5`
precedes `Definition 7.2`; and `Remark 7.15d` precedes `Remark 7.15a/b/c`. These are stable, cross-referenced
labels and are **not** renumbered here; read the chapter by section (§7.1–§7.9), not by result number.

---

## 7.3 Five convergent forms of $\mathcal F$

All forms below are identities for $z>0$.

**(F1) Backbone.** Definition 7.2.

**(F2) Two-cut form ($J_0$ + $K_0(G_e)$).**
$$
\mathcal F(z)=-\frac{\pi^2}{2}\int_0^\infty k\!\left(\tfrac{x^2}{4}\right)J_0\big(x\sqrt z\big)\,x\,dx\;-\;2\pi^2\int_0^1K_0\big(2\sqrt{z\,G_e(t)}\big)\,dt .
\tag{7.5}
$$
*Proof.* Use the strip deformation of the backbone. The Fermi–Dirac form $g(x)=\int_0^1(1+e^{G_e(t)-x})^{-1}dt$
makes the weight $2\pi i$-periodic. The pole at $w=G_e(t)-i\pi$ gives the $K_0(G_e)$ term. The cut of $K_0$ on
$\operatorname{Im}w=-\pi$ (jump $-i\pi J_0$) gives the $J_0$ term, with weight $k$. An equivalent proof is the
two-cut collapse of [Theorem 8.2.1](08_Product_Formula_F.md#82-exact-structure-mathcal-ff_hf_k). $\square$
The first block is $F_H(z)>0$ and the second is $F_K(z)<0$. Both behave like $\pm\pi^2/\sqrt{2z}$, and
$\mathcal F$ is their small difference: at $z=1.5$ the blocks are $+5.5356$ and $-5.5506$.

**(F3) Tree series minus integral (the Euler–Maclaurin defect).**
$$
\mathcal F(z)=c\Big[\sum_{n\ge1}f_z(n)-\int_0^\infty f_z(t)\,dt\Big],
\qquad c\,f_z(n)=\pi^2\,\frac{n^{n-1}e^{-n}}{n!}\,e^{-z/n}.
\tag{7.6}
$$
The sum equals $F_H$ (Lagrange inversion of $k$ and $\int_0^\infty e^{-nu}J_0(2\sqrt{uz})du=e^{-z/n}/n$). The
integral equals $-F_K$ (substitute $Y_e(-t)=\sqrt{2\pi/t}\int_0^1e^{-G_e(u)/t}du$). **This is where the $Y_e$
cancellation sits.** The $G_e$ kernel inverts $\Gamma^*$, and as a result $\int_0^\infty f_z$ collapses to
$2\pi^2\int_0^1K_0(2\sqrt{zG_e})$.

**(F4) Abel–Plana form.**
$$
\mathcal F(z)=-c\!\int_0^1\!\frac{e^{-z/t}dt}{\Gamma^*(t)t^{3/2}}+\frac c2\,\frac{e^{-z}}{\Gamma^*(1)}
+c\,i\!\int_0^\infty\!\frac{1}{e^{2\pi t}-1}\Big[\frac{e^{-z/(1+it)}}{\Gamma^*(1+it)(1+it)^{3/2}}-\frac{e^{-z/(1-it)}}{\Gamma^*(1-it)(1-it)^{3/2}}\Big]dt .
\tag{7.7}
$$
This follows from Abel–Plana applied to (7.6); the part $\int_1^\infty f_z$ cancels. Verified to $4\times10^{-27}$
($z=1.5$), $8\times10^{-26}$ ($z=0.5$) and $4\times10^{-28}$ ($z=3$). The first two terms are $O(e^{-z})$, so all
oscillation of $\mathcal F$ sits in the Bose integral.

**(F5) Stieltjes form of $Y_e-Y_o$ (Laplace image).**
$$
Y_e(s)-Y_o(s)=\frac{\sqrt s}{\pi}\sum_{n\ge1}\frac{1}{\Gamma^*(n)\sqrt n\,(1+ns)},\qquad s\in\mathbb C\setminus(-\infty,0],
\tag{7.8}
$$
verified to $2\times10^{-18}$. The $J$-ladder identity
$$(-1)^i\pi\int_0^\infty k(u)(u/z)^{\frac14+\frac i2}J_{-\frac12-i}(2\sqrt{uz})\,du=c\,\mathcal L^{-1}\big[(-1)^i(Y_o-Y_e)s^i\big](z)$$
(Bromwich integral on a Talbot contour) holds for every $i\ge0$, verified to $2\times10^{-9}$ for $i=0,1,2$.

**Small and large $z$.**
- $\mathcal F(z)=\pi^2\log z+21.26338\ldots+O(z\log^2z)$ as $z\to0^+$.
- $\mathcal F(z)\sim\sqrt2\,\pi^2z^{-1/2}e^{-2\sqrt{\pi z}}\cos(2\sqrt{\pi z})$ as $z\to+\infty$.

See [Theorem 8.4.1](08_Product_Formula_F.md#84-large-z-asymptotics-zeros-and-the-envelope); this asymptotic
law is derived exactly in §7.5.

### 7.3.1 Inverse-Hankel image of the $K_0$ block, and the ProductLog ↔ ladder duality

The two blocks $F_H$ and $F_K$ ride on the **self-reciprocal** order-0 Hankel pair

$$
H_0[f](z)=\int_0^\infty f(s)\,J_0\big(2\sqrt{sz}\big)\,ds ,
\qquad H_0^{-1}=H_0 \text{ (same kernel in }z\text{)} ,
$$

whose inverse closure is $\int_0^\infty J_0(2\sqrt{su})J_0(2\sqrt{uz'})\,du=\delta(s-z')$. Applying $H_0^{-1}$
*frees* both blocks from their Bessel integrals: the $K_0$ block becomes a rational resolvent, and the
$J_0$ block becomes the ProductLog kernel itself.

**Lemma 7.12b (the order-0 Hankel image of $K_0$ is rational).** For $a,z>0$,

$$
\int_0^\infty K_0\big(2\sqrt{a s}\big)\,J_0\big(2\sqrt{z s}\big)\,ds=\frac{1}{2(z+a)} .
\tag{7.8a}
$$

*Proof.* Substitute $x=2\sqrt s$ in the standard integral $\int_0^\infty J_0(px)K_0(qx)\,x\,dx=\frac1{p^2+q^2}$
(the zero-order case of the Weber identity, [§7.1](#71-the-hankel-integral-of-y_o)) and take $p=\sqrt z$,
$q=\sqrt a$. $\square$

**Proposition 7.12c (inverse-Hankel image of the $K_0$ block is the $G_e$-resolvent).** With
$F_K(z)=-2\pi^2\int_0^1 K_0(2\sqrt{zG_e(t)})\,dt$ ([Def. 7.2](#72-the-base-object) / (F2)) and
$G_e(t)>0$ on $(0,1)$,

$$
\boxed{\;H_0^{-1}[F_K](s)=-\pi^2\int_0^1\frac{dt}{s+G_e(t)}\;}
\tag{7.8b}
$$

*Proof.* Apply (7.8a) with $a=G_e(t)$ and integrate $t\in(0,1)$ under $H_0^{-1}$ (Fubini; $G_e$ is bounded
away from $0$ on compact sub-intervals and only *grows* as $t\to1^-$, so the exchange is legitimate). Thus the
$K_0$ block of $\mathcal F$ has, as its inverse-Hankel image, the Stieltjes/generating kernel
$(s+G_e)^{-1}$ — the same resolvent object that underlies [§7.3(F5)](#73-five-convergent-forms-of-mathcal-f)
and [Chapter 5](05_Resolvent_Lift.md). $\square$

**Proposition 7.12d (the ProductLog kernel is the inverse-Hankel image of the half-zeta ladder).** With
$k(s)=W(-e^{-1-s})/(1+W(-e^{-1-s}))$,

$$
F_H(z)=-\frac{\pi^2}{2}\int_0^\infty k\!\Big(\tfrac{x^2}{4}\Big)J_0\big(x\sqrt z\big)x\,dx
=\pi^2\sum_{n\ge1}\frac{n^{n-1}e^{-n}}{n!}\,e^{-z/n},
\tag{7.8c}
$$

and, by self-reciprocity, the **inverse** statement

$$
\boxed{\;k(s)=-\frac1{\pi^2}\int_0^\infty F_H(z)\,J_0\big(2\sqrt{sz}\big)\,dz\;}.
\tag{7.8d}
$$

*Proof.* The Hansen/tree identity $\dfrac{T(x)}{1-T(x)}=\sum_{n\ge1}\dfrac{n^n x^n}{n!}$ with
$T(x)=-W(-x)$ (Lagrange inversion of $T=xe^T$) gives, at $x=e^{-1-s}$,

$$
k(s)=-\sum_{n\ge1}\frac{n^n e^{-n}}{n!}e^{-ns}.
$$

Termwise integration against the basis
$\displaystyle\int_0^\infty e^{-ns}J_0(2\sqrt{sz})\,ds=\frac{e^{-z/n}}{n}$ yields (7.8c), and the inverse basis
$\displaystyle\int_0^\infty e^{-z/n}J_0(2\sqrt{sz})\,dz=n e^{-ns}$ yields (7.8d). The half-zeta reading is
$\dfrac{n^{n-1}e^{-n}}{n!}=\dfrac{Y_e(-1/n)}{\sqrt{2\pi}\,n^{3/2}}=\dfrac{1}{\sqrt{2\pi}\,n^{3/2}\,\Gamma^*(n)}$.
$\square$

**Remark 7.15d (where the half-zeta enters: the slow tail is a Hurwitz ladder).** The ladder (7.8c) converges
only like $N^{-1/2}$: its terms $a_n=n^{n-1}e^{-n}e^{-z/n}/n!$ satisfy
$a_n=\dfrac{1}{\sqrt{2\pi}\,n^{3/2}}\sum_{j\ge0}\dfrac{c_j}{n^j}\,e^{-z/n}$ with the *inverse*-Stirling coefficients
$c=(1,-\tfrac1{12},\tfrac1{288},\tfrac{139}{51840},-\tfrac{571}{2488320},\dots)$ (these are the reciprocal series of
$\Gamma^*$, so $c_1=-\tfrac1{12}$, sign opposite to $\Gamma^*$). Expanding $e^{-z/n}=\sum_k\frac{(-z)^k}{k!n^k}$
and shifting the sums to $n>N$,

$$
\sum_{n>N} a_n=\frac{1}{\sqrt{2\pi}}\sum_{j,k}c_j\,\frac{(-z)^k}{k!}\,\zeta\!\Big(\tfrac32+j+k,\,N+1\Big).
$$

This is the "zeta series" hook: the ProductLog kernel $k(s)$ (exponentially convergent in $e^{-ns}$) and the
$F_H$ ladder (polynomially convergent in $n^{-3/2}$) are joined by the *self-reciprocal* Hankel pair (7.8c)/(7.8d),
and the divergent tail that separates them is exactly a **half-integer Hurwitz-zeta ladder**. Contrast the failed
Kontorovich–Lebedev closure ([Problem 14.35](14_Open_Problems.md#problem-1435-kontorovichlebedev-closure-failure-for-the-borel-kernel)):
there $K_{i\tau}$ has no elementary inverse image, so KL cannot free the block; here the order-0 Hankel image of
$K_0$ is the *rational* resolvent (7.8a), which is precisely why this route closes.

*Source: `numerics/ch07_inverse_hankel.py` (mpmath, dps 20): (7.8a) $\le5.6\times10^{-17}$ at $(a,z)=(0.5,1),
(1,1.5),(2,3),(0.7,0.3)$; (7.8b) via $a=G_e(t)$ at $t=0.25,0.5,0.75$ $\le1.3\times10^{-21}$; the Hansen identity
$\le2.7\times10^{-12}$ at $x=e^{-1.5}$ and $\le1.1\times10^{-21}$ at $x=e^{-2}$; (7.8c) $8.8\times10^{-14}$,
$1.0\times10^{-13}$, $1.1\times10^{-13}$ at $z=1,\tfrac32,2$ (the tree series needs the Hurwitz tail — raw partial
sums at $z=\tfrac32$ are $3.84$ ($N=20$), $4.98$ ($N=200$), $5.36$ ($N=2000$) against $F_H=5.5356$); (7.8d)'s
basis $8.8\times10^{-14}$-exact.*

**Remark 7.12e (the ProductLog is the *closed* even-sector generator; the odd sector has none — added 2026-11-13).** Provision 7.12d
identifies $k(s)$ with the tree function $T=-W(-x)$, and this is not an isolated appearance: the ProductLog is the **generator of the
entire even ($Y_e$) side of the project, and precisely at the points where the odd ($Y_o$) side fails to have an analogue.** The closed
chain runs

$$
W\;\xrightarrow{\;T=-W(-x),\,W(e^{x-1})\;}\;\text{tree}\;\xrightarrow{\;\text{$\tfrac12$-zeta ladder}\;}E(s)\;\xrightarrow{\;\text{Rem.\ 8.13.3}\;}
\zeta_*\big(\tfrac32\pm m\big),\ C[2m{-}1]\;\xrightarrow{\;\text{Rem.\ 11.4.1}\;}\;
c_\rho=\tfrac12\pi^{2-\rho/2}E\big(\tfrac\rho2\big)\Gamma\big(\tfrac\rho2\big)/\zeta'(\rho)\;\xrightarrow{\;}\;\zeta'(\rho),
$$

each link closed: the tree identity (7.12d proof) binds $W$ to the half-zeta ladder; the substitution $u=W(e^{x-1})$,
$x=1+u+\log u$, makes the Lambert weight $K(x)dx=du$ the *definitional* change of variables for the spectral weight
$\Phi(s)$ ([§7.1](07_Hankel_Contour.md#71-the-hankel-integral-of-y_o) and the "fake $Y_e$" of
[Remark 2.10.1](02_Ye_Function.md#242-application-of-ramanujans-master-theorem)); and the rational tree moments
$E(m)=-\Gamma(m)\operatorname{Res}_{u=0}(u+\log(1-u))^{-m}$ are the same number as the $\Gamma^*$-weighted zeta value and the odd Nemes
coefficient ([Remark 11.4.1](11_Ye_Injection_AbelPlana.md#114-the-ye-injected-abelplana-formula),
[Remark 8.7.4](08_Product_Formula_F.md)), which feeds $c_\rho$ ([Problem 14.42](14_Open_Problems.md#problem-1442-the-möbius-lift-sum_jmujgxpi-j2-and-whether-it-carries-z-rho2)).

**The asymmetry is the point.** The "ProductLog for $Y_o$" that [Section 5](05_Resolvent_Lift.md) sets out to build — the resolvent
lift $Y_{\mathrm{Res}}(t)$ — turns out **not** to carry any intrinsic $Y_o$: its saddle $G_m=u-1-\log u$ is the *even*-type exponent
$G_e$ ([Remark 5.5.1](05_Resolvent_Lift.md)), its leading asymptotics is the constant $-2\pi$, and in the object
$\mathcal F_M(u)=-Y_{\mathrm{Res}}(u)-\dfrac{\pi\,Y_o(-u)}{\sqrt{-u}}$ the odd function enters **only as the counter-term**
([Claim 5.6](05_Resolvent_Lift.md)) that cancels the resolvent poles — never as the generator of its own tree series. The genuine odd
analogue of ProductLog is therefore the kernel $\Psi_{\mathrm{odd}}(s)$ of the odd-sector dual, built on
$\kappa(x)=d(G_o^{-1})/dx$, which is **open**: it has no closed form (series for $x<2$, asymptotics at $\infty$), $\Psi_{\mathrm{odd}}/\Phi\approx0.85$,
and — unlike $\Phi<0$ for $s>0$, which has no zeros — it carries a real zero at $s_0=2.950313676477$
([Problem 14.32](14_Open_Problems.md#problem-1432-psi_textodds-and-the-odd-sector-spectral-function)). So the precise statement is:
**the generator $W$ closes the even sector; the odd sector contributes only a counter-term to $\mathcal F$, and its would-be generator
$\Psi_{\mathrm{odd}}$ remains the one open kernel in the $W$-shadow.**

---

## 7.4 The half-zeta (bilateral) form

### 7.4.1 The formal identity

Insert the half-zeta form of $Y_o$ ([§10.4](10_Ye_Cancelation.md#104-starting-point)),
$$Y_o(t)=Y_e(t)\sum_{i\ge0}\frac{(-1)^{1+i}t^{\frac12+i}\zeta(\frac12-i)}{\pi}-\sum_{i\ge1}\frac{(-1)^it^{\frac12-i}\zeta(\frac12+i)}{\pi}Y_e(t,i),$$
into Definition 7.1. Evaluate each term with the HypergeometricU forms of $Y_e(t)$ and $Y_e(t,i)$ (Theorems
2.18–2.19) and with Lemma 7.12. This gives the **bilateral form**
$$
\mathcal F(z)\;\overset{\text{formal}}{=}\;\sum_{i=-\infty}^{\infty}\zeta\!\left(\tfrac12-i\right)\mathcal K_i(z),
\qquad
\mathcal K_i(z):=\int_{-\infty}^{\infty}\Big[\frac{(x+i\pi)^{\alpha_i}K_{\nu_i}\big(2\sqrt{(x+i\pi)z}\big)}{z^{\alpha_i}}+\frac{(x-i\pi)^{\alpha_i}K_{\nu_i}\big(2\sqrt{(x-i\pi)z}\big)}{z^{\alpha_i}}\Big]g(x)\,dx,
\tag{7.11}
$$
where $\alpha_i=\tfrac14+\tfrac i2$ and $\nu_i=\tfrac12+i$. The arguments of $\zeta$ sweep all of $\tfrac12+\mathbb Z$.

### 7.4.2 Each term is exact: two closed forms of $\mathcal K_i$

Collapsing the contour of $\mathcal K_i$ onto the two cuts, exactly as in (F2), gives:

**Proposition 7.13 ($i\ge0$).**
$$
\mathcal K_i(z)=(-1)^i\pi\int_0^\infty k(u)\Big(\frac uz\Big)^{\frac14+\frac i2}J_{-\frac12-i}\big(2\sqrt{uz}\big)\,du
+\int_0^\infty 2\Big(\frac xz\Big)^{\frac14+\frac i2}K_{\frac12+i}\big(2\sqrt{xz}\big)\,
\operatorname{Re}\frac{W(-e^{x-1})}{1+W(-e^{x-1})}\,dx .
\tag{7.12}
$$
- The first term is the left cut, where $K_\nu$ jumps into $J_{-\nu}$, with weight $k$.
- The second term is the right cut of the Lambert weight.
- For $i=0$ this is (F2) in different variables.

**Proposition 7.14 ($i\le-1$).** With $\gamma_\pm=\sqrt{\pm2\pi i}$,
$$
\mathcal K_i(z)=\frac1{\sqrt{2\pi}}\int_0^\infty i\pi\Big[\frac{e^{-zt\gamma_+}}{e^{\gamma_+/t}-1}\,\frac{\gamma_+^{\,1+i}}{\Gamma^*\!\big(1/(t\gamma_+)\big)}-\frac{e^{-zt\gamma_-}}{e^{\gamma_-/t}-1}\,\frac{\gamma_-^{\,1+i}}{\Gamma^*\!\big(1/(t\gamma_-)\big)}\Big]t^{\,i}\,dt .
\tag{7.13}
$$

*Verification at $z=\tfrac32$ (20-digit quadrature).*

| $i$ | $\mathcal K_i$ from (7.11) | from (7.12) or (7.13) |
|---|---|---|
| 2 | $-0.0264005115084$ | $-0.0264005115084$ |
| 1 | $-0.0659943492205$ | $-0.0659943492205$ |
| 0 | $-0.0499073375048$ | $-0.0499073375048$ |
| $-1$ | $-0.0261997620809$ | $-0.0261997620809$ |
| $-2$ | $-0.0074001714666$ | $-0.0074001714666$ |
| $-3$ | $+0.0032292608739$ | $+0.0032292608739$ |

### 7.4.3 The sum diverges on both sides

$\zeta(\tfrac12-i)$ grows like $\Gamma(i+\tfrac12)/(2\pi)^i$ as $i\to+\infty$, so the right tail is asymptotic.
**The left tail ($i\to-\infty$) is also divergent**, contrary to the old Remark 7.5.3. In (7.13) the factor
$t^{-|i|}$ meets $e^{-\gamma_\pm/t}$, which gives a growth of order $\Gamma(|i|)/\pi^{|i|/2}$.

The terms $\zeta(\tfrac12-i)\mathcal K_i(\tfrac32)$ are

| $i$ | $-25$ | $-20$ | $-15$ | $-10$ | $-8$ | $-5$ | $-1$ | $0$ | $2$ | $5$ | $8$ |
|---|---|---|---|---|---|---|---|---|---|---|---|
| term | $1887$ | $-9.25$ | $-0.070$ | $0.0021$ | $1.5\cdot10^{-5}$ | $0.0027$ | $-0.068$ | $0.073$ | $0.0007$ | $-0.027$ | $4.96$ |

With optimal truncation on both sides ($-8\le i\le2$) the sum is $+0.016$, while $\mathcal F(\tfrac32)=-0.015$. At
$z=8$ the smallest terms are of order $10^{-4}$, larger than $|\mathcal F(8)|=1.6\cdot10^{-4}$. **The bilateral
form cannot determine $\mathcal F$.** It is an asymptotic object in both directions, with an error of the size of
$\mathcal F$ itself. This replaces Theorem 7.8 and Corollary 7.6.2.1 of the previous version (both were marked
"not reproduced"); those are archived together with the failed $K$-ladder Conjectures 7.9.5–7.9.6.

**Remark 7.15 (the convergent avatar).** Both tails resum. On the left,
$\sum_{m\ge1}\zeta(\tfrac12+m)(\gamma t)^{-m}=\sum_{n\ge1}n^{-1/2}/(n\gamma t-1)$. On the right, the coverage
identity gives $\sum\zeta(\tfrac12-i)(-s)^i=\sum_n n^{-1/2}(1+ns)^{-1}-\pi/\sqrt s$. After both resummations the
bilateral form becomes (F5)/(F3). The convergent content of the half-zeta expansion is therefore exactly the
Stieltjes sum (7.8). The half-integer $\zeta$-values carry nothing beyond it.

**Remark 7.15a (the reflection is an involution at the self-dual point, and the $\zeta$-ladder cancels to
Theorem 4.11).** The two resummations of Remark 7.15 are the *two halves of one object*, and their pairing is the
argument reflection $s\mapsto1-s$, which fixes $s$ iff $s=\tfrac12$. Let
$$F(a):=\sum_{k\ge1}\frac{k^{-1/2}}{k+a},\qquad
G(x):=\sum_{n\ge0}\zeta(\tfrac12+n)\,x^n=\sum_{k\ge1}\frac{k^{1/2}}{k-x},\qquad
L(w):=\sum_{n\ge0}(-1)^n\zeta(\tfrac12-n)\,w^n .$$
Then both halves are carried by $F$:
$$G(x)=\zeta(\tfrac12)+x\,F(-x),\qquad L(w)\;\overset{\text{Borel}}{=}\;\tfrac1w\,F(\tfrac1w)-\tfrac{\pi}{\sqrt w},$$
the second being exactly the $\sum_n n^{-1/2}(1+ns)^{-1}-\pi/\sqrt s$ of Remark 7.15 in another variable
(also Cor. 8E.2). Eliminating $F$ gives the closed **duality**
$$\boxed{\;L(w)+\frac{\pi}{\sqrt w}+G\!\big({-1/w}\big)=\zeta(\tfrac12),\qquad |w|>1\;}$$
so the divergent lower ladder at $w$ is a finite combination of the convergent upper ladder at the reflected
argument $1/w$. Both statements are verified to $10^{-25}$ (`numerics/ch07_ladder_reflection.py`), and the
duality is the termwise functional equation
$\zeta(\tfrac12-n)=\chi(n)\,\zeta(\tfrac12+n)$, $\chi(n)=2(2\pi)^{-1/2-n}\cos(\tfrac\pi4+\tfrac{\pi n}{2})\Gamma(n+\tfrac12)$,
wrapped in the Borel kernel $\Gamma(n+\tfrac12)=\int_0^\infty t^{n-1/2}e^{-t}dt$. Because $s\mapsto1-s$ is the
identity only at $s=\tfrac12$, the map (functional equation $+$ Borel) is an **involution** there, and $L$ and $G$
are the same $F$ at conjugated arguments — this is *why* the half-integer ladder closes on itself and *why* no
two-term recurrence in $w$ exists ($F$ has the full set of simple poles at $a=-k$, residues $i k^{-1/2}$).

**Consequence (zeta-cancellation, verified $10^{-21}$).** Substituting the duality into the $Y_o$ form of §7.4
turns the divergent ladder into $\zeta(\tfrac12)-\pi\sqrt z-G(-z)$, and the whole object collapses to the
zeta-free Theorem 4.11:
$$\Gamma^*(z)+\frac{\Gamma^*}{\pi}z^{-1/2}G(-z)+z^{1/4}I_y(z)
=e^z\sqrt{\tfrac{2z}{\pi}}\,E_{-z}(z)-\frac{e^z\Gamma(z)}{\sqrt{2\pi/z}\,z^z}
\qquad(z=0.3,0.5,0.7,0.9).$$
The left side carries all the $\zeta$ ($G$ and the $\Gamma^*$-residual $I_y$), the right side none. So the
$\zeta$-content of the Hankel ladder is **cancellable**, and the reflection $L=-\pi\sqrt z-G(-z)$ is the exact
mechanism — the constructive form of Remark 7.15's "carry nothing", and the half-integer analogue of the
"fake $Y_e$" of [Remark 2.10.1](02_Ye_Function.md#242-application-of-ramanujans-master-theorem). *Source:
`numerics/ch07_reciprocity_yo.py`.*

**Remark 7.15b (why $a=\tfrac12$, and the general $a$).** The same mechanism does not need $a=\tfrac12$. For
$0<a<1$ put $L_a(w)=\sum_{n\ge0}(-1)^n\zeta(a-n)w^n$, $G_a(x)=\sum_{n\ge0}\zeta(a+n)x^n=\sum_k k^{1-a}/(k-x)$,
$F_a(x)=\sum_k k^{-a}/(k+x)$. Then $G_a(x)=\zeta(a)+xF_a(-x)$ and
$L_a(w)\overset{\text{Borel}}{=}\tfrac1wF_a(\tfrac1w)-\frac{\pi}{\sin\pi a}\,w^{a-1}$, whence the **generalized
duality**
$$\boxed{\;L_a(w)+G_a\!\big({-1/w}\big)+\frac{\pi}{\sin\pi a}\,w^{\,a-1}=\zeta(a),\qquad |w|>1\;}$$
verified to $10^{-25}$ for $a=0.3,0.5,0.7$ (`numerics/ch07_reflection_general_a.py`). The termwise functional
equation is $\zeta(a-n)=2(2\pi)^{a-n-1}\cos\!\big(\tfrac{\pi(1-a+n)}2\big)\Gamma(1-a+n)\,\zeta(1-a+n)$. The
reflection $s\mapsto1-s$ therefore pairs the ladder $L_a$ (rungs $a-n$) with the ladder $G_{1-a}$ (rungs
$1-a+n$), through the Borel kernel; it closes on a *single* ladder if and only if $a=1-a$, i.e. $a=\tfrac12$.
Thus $a=\tfrac12$ is the unique **self-dual** point of the ladder reflection — the one place where the two tails
of the bilateral form of §7.4.3 are mirror images, which is exactly why the half-integer case closes as an
involution (Remark 7.15a) and the generic case only pairs two distinct ladders.

**Remark 7.15c (the continuous bridge to $\zeta(\tfrac12+it)$ does not carry through the half-integer data).**
Remarks 7.15a–b concern the *discrete* ladder $\{\zeta(\tfrac12-n)\}$. A natural next question is whether the
same functional equation reaches the *continuous* critical line $\zeta(\tfrac12+it)$. The phase bookkeeping says
no, and the obstruction is exactly where the Riemann–Siegel angle lives. Write the full multiplier as
$\chi(s)=2^s\pi^{s-1}\sin(\tfrac{\pi s}{2})\Gamma(1-s)$, $\zeta(s)=\chi(s)\zeta(1-s)$.

(i) **Discrete:** at the rung $s=\tfrac12-n$ the multiplier collapses to a real number (the $\sin$ is real at
half-integer $\tfrac12-n$),
$$\chi(n):=2\,(2\pi)^{-\tfrac12-n}\cos\!\big(\tfrac\pi4+\tfrac{\pi n}{2}\big)\Gamma(n+\tfrac12),$$
so $\zeta(\tfrac12-n)=\chi(n)\zeta(\tfrac12+n)$, $\operatorname{Im}\chi(n)=0$ exactly (verified to $10^{-26}$),
and the rung's entire phase is a **sign**. Its magnitude is pure log-Gamma:
$\ln|\chi(n)|=\tfrac12\ln2-(n+\tfrac12)\ln(2\pi)+\ln\Gamma(n+\tfrac12)$ (Stirling; verified digit-for-digit,
`numerics/ch07_continuous_bridge.py`, check B), which turns up only past $n\approx 2\pi e\approx 17$ — this, not
$\zeta$, is the entire source of the ladder's growth.

(ii) **Continuous:** on the line $|\chi(\tfrac12+it)|=1$ exactly and
$\chi(\tfrac12+it)=e^{-2i\theta(t)}$ with $\theta(t)=\arg\Gamma(\tfrac14+\tfrac{it}{2})-\tfrac t2\ln\pi$, so the
line phase is carried **entirely** by $\theta$, and $\arg\zeta(\tfrac12+it)=-\theta(t)\pmod\pi$ (verified;
the $\pi$'s are the zeros of the Hardy function $Z$). The carrier is $\Gamma$ at $\tfrac14+\tfrac{it}{2}$.

(iii) **The gap.** Chapter 7 evaluates $\Gamma^*$ only at $\pm iy$. There the amplitude is the Bose factor
$|\Gamma^*(iy)|^2=1/(1-e^{-2\pi y})$ (exact) but the phase is *vanishing*, $\arg\Gamma^*(iy)=-\tfrac1{12y}+O(y^{-3})$
(measured $y\,\arg\Gamma^*(iy)\to-\tfrac1{12}$), while $\theta(t)$ grows like $\tfrac t2\ln t$. The angle
$\tfrac14+\tfrac{it}{2}$ is **not among the arguments $\Gamma^*(\pm iy)$ that the ladder (or its residual $I_y$)
ever produces**; the discrete $\chi(n)$ is real, the axis $\Gamma^*(iy)$ is phase-blind, so neither encodes
$\theta$. This is the *continuous* companion of Remark 7.15's "the half-integer $\zeta$-values carry nothing":
the carry-nothing verdict extends to the phase of the critical line, and is consistent with the independent
negative of [§7.5.1](#751-mellin-of-the-coverage-object-and-what-the-functional-equation-cannot-transfer)
(the Mellin readout of $\zeta(\tfrac12+it)$ dies at $t\approx25$ on conditioning, not for lack of the phase).
*Source: `numerics/ch07_continuous_bridge.py`, `numerics/ch07_cont_bridge_phase.py`.*

### 7.4.4 The PolyLog (coverage) form of the $i\ge0$ block

Remark 7.15 is a statement about the *sum*. This subsection does the replacement explicitly, decides exactly
which pieces become convergent, and evaluates the Hankel images that the substitution produces.

**Two passes (2026-10-28).** The first pass took the poles of the coverage sum to be off the cut and concluded
that the $S$-term is annihilated by the loop. That is wrong: the poles of the coverage form lie *on* the cut of
the keyhole, so the loop winds around them and collects their full residues. The corrected loop values are
(7.16d) and (7.16f1); the mechanism is isolated in Lemma 7.30.1 and analysed in §7.4.5. What survives from the
first pass is the convergence statement, and it survives in a stronger form: after the substitution the block is
a closed-form residue chain plus one two-sided cut integral, with no residual $\zeta$-ladder and no truncation
ambiguity.

**Notation.** $n$ is the summation index of the coverage sum; $i=\sqrt{-1}$ is never used as an index here. (The
first pass wrote both as $i$; that collision is exactly what hid the poles at $t=-1/n$.)

The proposal is to replace the negative-half-integer zeta block of (10.9) by its Polylogarithm avatar. Write
$$
S(t):=\sum_{n\ge1}\frac{n^{-1/2}}{1+nt},\qquad
B(t):=1-\frac{\sqrt t}{\pi}\,S(t),\qquad \Phi(t):=Y_e(t)-1 .
\tag{7.16a}
$$
Then the $i\ge0$ block of (10.9) is $Y_e(t)B(t)$, because
$\sum_{i\ge0}(-1)^{1+i}t^{1/2+i}\zeta(\tfrac12-i)/\pi=-\frac{\sqrt t}{\pi}\sum_i\zeta(\tfrac12-i)(-t)^i$.
Two facts about (7.16a) drive everything below: $S$ is holomorphic on $\mathbb{C}\setminus(-\infty,0]$ but has
**simple poles at $t=-1/n$, i.e. on the branch cut itself**, and $B(-r\pm i0)$ is unbounded as $r$ approaches
any $1/n$.

**Lemma 7.29 (coverage identity, convergent form).** *For $\operatorname{Re}s>0$,*
$$
\boxed{\;\sum_{i\ge0}\zeta\!\left(\tfrac12-i\right)(-s)^i
=\int_0^\infty e^{-x}\operatorname{Li}_{1/2}\!\left(e^{-sx}\right)dx-\frac{\pi}{\sqrt s}
=\sum_{n\ge1}\frac{n^{-1/2}}{1+ns}-\frac{\pi}{\sqrt s}\;}
\tag{7.16b}
$$
*where the left side is the Borel sum of the (Gevrey-1) series; the two expressions on the right are ordinary
absolutely convergent objects.*

*Proof.* (i) Jonquière: $\operatorname{Li}_{1/2}(e^{-z})=\sqrt{\pi/z}+\sum_{n\ge0}\zeta(\tfrac12-n)(-z)^n/n!$
for $|z|<2\pi$. (ii) Hence the Borel transform of the left side is
$\sum_i\zeta(\tfrac12-i)(-su)^i/i!=\operatorname{Li}_{1/2}(e^{-su})-\sqrt{\pi/(su)}$. (iii) Laplace–Borel,
$\sum_i\zeta(\tfrac12-i)(-s)^i=\int_0^\infty e^{-u}\big[\operatorname{Li}_{1/2}(e^{-su})-\sqrt{\pi/(su)}\big]du$;
the subtracted term integrates to $\sqrt{\pi/s}\,\Gamma(\tfrac12)=\pi/\sqrt s$, and
$\operatorname{Li}_{1/2}(e^{-su})=\sum_k k^{-1/2}e^{-ksu}$ gives $\sum_k k^{-1/2}/(1+ks)$. $\square$

This is (10.13) of [Chapter 10](10_Ye_Cancelation.md#104-starting-point) with the Borel clause made explicit and
with the $\sqrt{\pi/(su)}$ subtraction displayed. It is *not* an identity between convergent series: the raw
partial sums of the left side converge to nothing, only optimal truncation tracks the value (see the table in
§7.4.3).

*Verification* (`numerics/ch06_coverage_checks.py`, 25 dps). Jonquière: relative $4.6\times10^{-41}$ for
$z=0.1,\dots,3$ (at $z=6$, outside $|z|<2\pi$, $9.3\times10^{-8}$). Coverage (7.16b) against optimal
truncation of $\sum_i\zeta(\tfrac12-i)(-t)^i$:

| $t$ | $0.5$ | $1$ | $2$ | $3$ |
|---|---|---|---|---|
| error | $1.4\cdot10^{-9}$ | $1.3\cdot10^{-5}$ | $3.5\cdot10^{-3}$ | $3.3\cdot10^{-3}$ |

The growth with $t$ is the closing of the Gevrey-1 window, $e^{-2\pi/t}$: at $t=0.5$ that is $3.5\cdot10^{-6}$,
at $t=3$ it is $0.12$.

**Lemma 7.30 (the correction is invisible to the loop).** *If $g$ is analytic on a neighbourhood of
$(-\infty,0]$ and $e^{tz}g(t)\to0$ as $t\to-\infty$ along the two rays, then*
$$
\frac1{2\pi i}\int_{-\infty}^{(0+)}g(t)\,e^{tz}\,dt=0 .
\tag{7.16c}
$$
*Indeed the keyhole then contracts onto a small circle about the origin, on which $g e^{tz}\to0$, and the two
rays cancel because $g$ is single-valued there.* (A branch point instead of a pole would break the cancellation;
that is exactly the difference between the two terms of $B$.)
Verified to $1.0\cdot10^{-25}$ for $g(t)=1/(1+it)$, $z=\tfrac12,1,2$.

The hypothesis is **sharp**, and this is the whole story of §7.4.5: it excludes precisely the coverage sum
(7.16a), whose poles sit at $t=-1/n$ *on* $(-\infty,0]$.

**Lemma 7.30.1 (the coverage poles are on the cut and the loop sees them).** *For $n\ge1$, $z>0$,*
$$
\boxed{\;\frac1{2\pi i}\int_{-\infty}^{(0+)}\frac{e^{tz}}{1+nt}\,dt=\frac{e^{-z/n}}{n}\;}
\tag{7.16c1}
$$
*the full residue, not half of it. Moreover each of the two rays of the contour carries exactly one half of it,
and the small circle carries nothing.*

*Proof.* The pole $t=-1/n$ lies on the negative axis, hence strictly inside the wedge swept by the keyhole for
every $0<\delta<\pi$ (the Pac-Man region of §7.4.5), so the limit $\delta\downarrow0$ never loses it; the pole is
simple with residue $e^{-z/n}/n$. For the splitting, write $1+nt=0$ on the cut as $x+i0$ with
$x=1+nt$ real: by Sokhotski–Plemelj $1/(x\pm i0)=\mathrm{PV}(1/x)\mp i\pi\delta(x)$, and the two rays are
traversed in opposite directions, so the two $\mp i\pi$ half-residues add to the full $2\pi i\,\mathrm{res}$.
$\square$

*Verification* (`numerics/ch06_coverage_checks.py`, check (K5), $\delta=0.2$): ratio to $e^{-z/n}/n$ is
$1+2.6\cdot10^{-26}$, $1.0$, $1+1.3\cdot10^{-26}$ for $n=1,2,3$ at $z=1$. The half-splitting, $z=1$, pole
$t=-1$:

| $\delta$ | $0.2$ | $0.1$ | $0.05$ | $0.02$ |
|---|---|---|---|---|
| side A $/(2\pi i)$ | $0.1839397174$ | $0.1839397190$ | $0.1839397198$ | $0.1839397203$ |
| side B $/(2\pi i)$ | $0.1839397174$ | $0.1839397190$ | $0.1839397198$ | $0.1839397203$ |
| small circle | $6.3\cdot10^{-9}$ | $3.2\cdot10^{-9}$ | $1.6\cdot10^{-9}$ | $6.4\cdot10^{-10}$ |

with $e^{-1}/2=0.1839397206$: each ray is short of the half-residue by $O(\delta)$, and the two-sided *sum* is
$\delta$-independent to $10^{-25}$. The same contour gives $|{\rm loop}|\le2\cdot10^{-25}$ for the off-axis pole
$t=i$ — Lemma 7.30. **The two rays do not cancel against each other here; they add.**

**Corollary 7.31 (the integral (*2.1*)).** *With the Definition 7.1 contour and $z>0$,*
$$
\boxed{\;\frac1{2\pi i}\int_{-\infty}^{(0+)}B(t)\,e^{tz}\,t^{-1/2}\,dt
=\frac{1}{\sqrt{\pi z}}-\frac1\pi\sum_{n\ge1}\frac{e^{-z/n}}{n^{3/2}}
=-\frac{1}{\pi c}\,\widetilde{\mathcal F}(z)\;}
\tag{7.16d}
$$
*where $\widetilde{\mathcal F}$ is the $Y_e$-cancelled base object (7.14) (defined below in §7.5) and $c=\pi^{3/2}/\sqrt2$.*

*Proof.* $B=1-(\sqrt t/\pi)S$. The first term is Hankel's $1/\Gamma(\tfrac12)$. In the second the $\sqrt t$ of
$S$ cancels the outer $t^{-1/2}$ *exactly*, leaving the elementary kernel $1/(1+nt)$, and Lemma 7.30.1 gives
$-\frac1\pi\sum_n n^{-1/2}\,e^{-z/n}/n$. Since $\frac1{\sqrt{\pi z}}=\frac1\pi\sqrt{\pi/z}$, the two terms are
$-\frac1\pi\big[\sum_n e^{-z/n}n^{-3/2}-\sqrt{\pi/z}\big]=-\widetilde{\mathcal F}/(\pi c)$. $\square$

*Corrected 2026-10-28.* The first pass printed $(*2.1*)=1/\sqrt{\pi z}$ with the proof "the only singularity of
$(1+it)^{-1}$ is $t=i$, outside the loop". That proof read the summation index as the imaginary unit; the
singularities are at $t=-1/n$, on the cut, and Lemma 7.30 does not apply to them. The two values are far
apart — the residue chain is not a small correction:

| $z$ | $0.5$ | $1$ | $2$ | $3$ | $5$ |
|---|---|---|---|---|---|
| $1/\sqrt{\pi z}$ (first pass) | $0.797885$ | $0.564190$ | $0.398942$ | $0.325735$ | $0.252313$ |
| (*2.1*) from (7.16d) | $0.141235$ | $0.0249808$ | $-0.00191025$ | $-0.00130562$ | $1.16146\cdot10^{-5}$ |

At $z=1$ the first-pass value overshoots by a factor $23$; the correct $(*2.1*)$ even changes sign at
$z=1.66828$ (a zero of $\widetilde{\mathcal F}$, cf. §7.5) and is *not* elementary — it is $\widetilde{\mathcal F}$
in disguise. This does not contradict (7.16b): the coverage identity is a statement about the Borel sum of the
series, and $(*2.1*)$ integrates that sum against a kernel that is singular on the cut, where the series' own
singularity structure is what matters.

*Verification* (checks (K6), (K7)). (i) Truncated chain
$B^{(N)}=1-\frac{\sqrt t}{\pi}\sum_{n\le N}n^{-1/2}(1+nt)^{-1}$, where the prediction is exact and no limit is
taken: relative error $7.0\cdot10^{-14},4.8\cdot10^{-14},4.1\cdot10^{-14}$ at $z=\frac12$ and
$\le7.8\cdot10^{-26}$ at $z=1,2$ for $N=1,2,3$, unchanged between $\delta=0.3,0.2,0.1$. (ii) Full chain against
$-\frac{\sqrt2}{\pi^{5/2}}\widetilde{\mathcal F}$ with $\widetilde{\mathcal F}$ taken from the exponentially
convergent Poisson form (7.15) (defined below in §7.5): $1.8\cdot10^{-20}$, $3.1\cdot10^{-25}$, $3.7\cdot10^{-23}$,
$2.6\cdot10^{-22}$, $2.2\cdot10^{-19}$ at $z=0.5,1,2,3,5$. So (7.16d) is verified to better than $10^{-19}$
everywhere, and the $i$-sum does **not** die: it becomes the pole chain, and the pole chain *is* the
$Y_e$-cancellation.

**Theorem 7.32 (the whole $i\ge0$ block).** *For $z>0$, with $\Phi=Y_e-1$,*
$$
\frac1{2\pi i}\int_{-\infty}^{(0+)}Y_e(t)\,B(t)\,e^{tz}t^{-1/2}dt
=-\frac{1}{\pi c}\widetilde{\mathcal F}(z)
+\frac1{2\pi i}\int_{-\infty}^{(0+)}\Phi(t)\,B(t)\,e^{tz}t^{-1/2}dt .
\tag{7.16e}
$$
*The residue chain of the second integral is explicit. Writing $B=1-\frac{\sqrt t}{\pi}S$ and using the exact
cancellation $\sqrt t\,t^{-1/2}=1$ in the $S$-piece,*
$$
\frac1{2\pi i}\int_{-\infty}^{(0+)}\Phi B\,e^{tz}t^{-1/2}dt
=\mathcal H[\Phi](z)-\frac1\pi\sum_{n\ge1}\frac{1}{\sqrt n}\,\mathcal J_n[\Phi](z),
\qquad
\mathcal J_n[\Phi]=\frac1{2\pi i}\int_{-\infty}^{(0+)}\frac{\Phi(t)}{1+nt}\,e^{tz}dt ,
\tag{7.16f}
$$
*and $\mathcal J_n$ has the residue of Lemma 7.30.1 plus a principal-value cut integral:*
$$
\mathcal J_n[\Phi]=\frac{\Phi(-1/n)\,e^{-z/n}}{n}
+\frac1{2\pi i}\int_0^\infty\Big[\frac{\Phi(-r{+}i0)}{1-nr{+}i0}-\frac{\Phi(-r{-}i0)}{1-nr{-}i0}\Big]e^{-rz}dr .
\tag{7.16f1}
$$
*Collecting the chain at the cut value $Y_e(-1/n)=1+\Phi(-1/n)=1/\Gamma^*(n)$ — bookkeeping, since $Y_e$ jumps
there, see §7.4.5 — turns (7.16d)$+$(7.16f1) into*
$$
\frac1{2\pi i}\int_{-\infty}^{(0+)}Y_e B\,e^{tz}t^{-1/2}dt
=\frac{1}{\sqrt{\pi z}}-\frac1\pi\sum_{n\ge1}\frac{e^{-z/n}}{\Gamma^*(n)\,n^{3/2}}
+\text{(the two cut pieces)} ,
\tag{7.16f2}
$$
*i.e. the $\Gamma^*$ weights of (7.16j) are produced by the pole chain, with $Y_e$ evaluated on its cut.*

*Convergence.* The cut pieces of (7.16f) converge as improper integrals and (7.16f2) as an improper integral
with $\mathrm{PV}$ kernels: near $r=0$, $\Phi(-r\pm i0)=O(r)$ because $Y_e(0)=1$; near $r=\infty$,
$B(-r\pm i0)\to1$ while $\Phi(-r)=O(1/r)$ (resurgence integral (2.14): the kernel $iz/(1\mp i\tau z)$ with
$z=-r$ tends to $\mp1/\tau$, the $1/r$ being the next term), so away from $r=1/n$ the integrand is
$O(r^{-3/2})$. At $r=1/n$ the coverage form has its pole: the peak is $O(n^{-1/2}/\delta)$ high and
$O(\delta/n)$ wide, hence contributes $O(n^{-3/2})$ — summable, but **not absolutely convergent uniformly in
$\delta$**, and this is why the residue chain has to be separated out before any $\delta\downarrow0$ limit is
taken (§7.4.5).

**Bessel lemma.**
$$
\frac1{2\pi i}\int_{-\infty}^{(0+)}t^{-1}e^{t-av/t}dt=\sum_{n\ge0}\frac{(-av)^n}{(n!)^2}=J_0(2\sqrt{av})
\tag{7.16g}
$$
*The series converges absolutely for every $a$ ($u^{-n-1}e^u$ has residue $1/n!$ at $0$); this is Lemma 7.12
with $\nu=-1$, checked against $J_0$ to $5\cdot10^{-26}$ —
`numerics/ch06_coverage_checks.py`, checks (K3) and (K4).*

*What (*2.2*) and (*2.3*) are.* (7.16f) is the notebook split (*2.2*)$+$(*2.3*): the $\mathcal H[\Phi]$ term
and the $S$-term. Nothing in it is fitted — it is the definition of $B$ plus the cancellation
$\sqrt t\cdot t^{-1/2}=1$. Two corrections with respect to the first pass, which printed
$-\pi\mathcal H[\Phi]-\frac1\pi\sum_i i^{-1/2}\frac{1}{2\pi i}\int\frac{\Phi}{1+it}e^{tz}dt$:
(i) the factor $-\pi$ is spurious — the cancellation leaves no $\pi$, so the first term is
$+\mathcal H[\Phi]$; (ii) the individual terms $\mathcal J_n$ are **not zero**, they carry the residue
$\Phi(-1/n)e^{-z/n}/n$ of (7.16f1). Note that (7.16i)/(7.16j) is *not* affected by either error: it is
derived pointwise in $t$ by algebra (Lemma 7.29 applied at $s=t$), never through the loop, which is why it was
verified independently to $2\cdot10^{-18}$.

*The Bessel reduction — and why the coverage form does not need it.* Evaluating $\Phi$ through the $U$-kernel of
[Theorem 2.15](02_Ye_Function.md#27-hypergeometricu-representation-of-y_ez) turns each $t$-integral of the
*$(1+it)$-avatar* (the notebook form of (*2.2*)/(*2.3*), with a $\sqrt{-1}$ in the kernel) into one type.
Lemma 7.11 with $a=\tfrac32$ gives
$U\big(\tfrac32,\tfrac32,\tfrac{A}{t}\big)=\frac{2}{\sqrt\pi}\int_0^\infty\frac{v^{1/2}}{1+v}e^{-Av/t}dv$; the
two factors $t^{-1/2}$ — one from the $\Phi$-kernel, one from Definition 7.1 — combine into $t^{-1}$, and
(7.16g) with $a=Av$, $A=x\pm i\pi$ produces $J_0$. Collecting $\Gamma(\tfrac32)=\tfrac{\sqrt\pi}{2}$ and the
$\frac{1}{4\pi\sqrt2}$ of Theorem 2.15,
$$
\mathcal H[\Phi](z)=\frac{1}{2\pi\sqrt{2\pi}}\int_0^\infty\frac{v^{1/2}}{1+v}\,dv
\int_{\mathbb R}g(x)\,J_0\big(2\sqrt{zv(x+i\pi)}\big)\,dx\;+\;\text{(the second branch)},
$$
so the $\mathcal H[\Phi]$ term of (7.16f) is exactly the double integral displayed, prefactor $\frac{1}{2\pi\sqrt{2\pi}}$
included, while the $S$-piece of the *same* avatar is that object with an extra $(1+it)^{-1}$ under the
$t$-integral (hence one more integration). These double integrals converge, but only **conditionally**: $J_0$
makes both the $v$- and the $x$-integration oscillatory ($\int_0^\infty J_0(2u\sqrt w)du=1/(2\sqrt w)$ after
$v=u^2$; the rest is absolutely convergent). Consequently the interchange of the $t$- and $x$-integrations in the
notebook evaluation of (*2.2*)/(*2.3*) is legitimate only as an iterated (improper) integral, not by Fubini.

For the **coverage** avatar none of this is needed: the kernel is $1/(1+nt)$ with $n$ an *integer*, not a Bessel
argument, so (7.16f1) evaluates it by a residue plus a PV cut integral. That is the trade-off of §7.4.5:
residues instead of Bessel double integrals, at the price of the $Y_e$-cancellation (7.16d).

Two warnings. (i) *Normalisation.* The constant in the display above is what the substitution gives, not a fitted
number — but it was **not** checked numerically, because Theorem 2.15 uses the arguments $(\pi\pm ix)/\tilde z$
with a *global* $\operatorname{sgn}(\operatorname{Re}z)$, while the notebook form of (*2.2*)/(*2.3*) uses
$(x\pm i\pi)/t$ with a per-branch sign; the shift $x\mapsto x+i\pi$ relating the two crosses the poles of $g$ at
$x=\mp i\pi$ (§2.7, *argument convention*). The verified statements of this subsection are (7.16c1), (7.16d) and
(7.16j); (7.16f1) is bookkeeping, its residue part being the algebraically verified (7.16j).
(ii) *Signs.* $Y_e$ has a cut on the negative axis — that is why Theorem 2.15 carries
$\operatorname{sgn}(\operatorname{Re}z)$ at all. On the loop, (*2.2*) and (*2.3*) are the two sides of that cut,
so their signs must not be collapsed: replacing $\operatorname{sgn}$ by a constant silently replaces $Y_e$ by a
function continuous across the cut.

**Corollary 7.33 (the whole bilateral term is convergent, and it is (7.8)).** *Pointwise in $t$ (the left side as
a Borel sum, i.e. (7.16b) with $s=t$),*
$$
\sum_{i\ge0}\frac{(-1)^{1+i}t^{1/2+i}\zeta(\tfrac12-i)}{\pi}=1-\frac{\sqrt t}{\pi}\sum_{n\ge1}\frac{1}{\sqrt n\,(1+nt)} ,
\tag{7.16i}
$$
*so the $i\ge0$ block of (10.9) equals $Y_e(t)\big[1-\frac{\sqrt t}{\pi}\sum_n n^{-1/2}(1+nt)^{-1}\big]$. Adding
the $i\ge1$ block in its resummed (left-tail) form, which by Remark 7.15 is the $\Gamma^*$-defect,
$\frac{\sqrt t}{\pi}\sum_n\big(1-1/\Gamma^*(n)\big)/\big(\sqrt n(1+nt)\big)$, gives*
$$
Y_o(t)=Y_e(t)-\frac{\sqrt t}{\pi}\sum_{n\ge1}\frac{1}{\Gamma^*(n)\,\sqrt n\,(1+nt)} ,
\tag{7.16j}
$$
*which is exactly (7.8).*

Bookkeeping check at 25 dps ($N=20000$): with $T=\sum_n n^{-1/2}(1+nt)^{-1}$,
$D=\sum_n(1-1/\Gamma^*(n))/(\sqrt n(1+nt))$ and $\mathrm{full}=\sum_n1/(\Gamma^*(n)\sqrt n(1+nt))$, the
identity $T-D=\mathrm{full}$ holds to the truncation error $2/(\sqrt N\,t)$ (e.g. $0.028$ at $t=0.5$,
$0.0014$ at $t=10$); the $\Gamma^*$-defect is $2.8\%$–$3.9\%$ of the kernel weight for
$0.5\le t\le10$.

**Verdict.** The whole term is convergent after the replacement — but not in the sense the first pass claimed. The
loop image of the coverage block is $\widetilde{\mathcal F}$, the $Y_e$-cancelled base object; the $\Gamma^*$-weighted
(7.8) is recovered only by evaluating $Y_e$ on the cut (7.16f2), which is why (7.16i)/(7.16j) remains the
algebraic statement of record.

- **What is gained.** A closed form for the part of the block that §7.4.3 had to truncate:
  $\mathcal H[B]$ is elementary plus a residue chain, (7.16d), verified to $10^{-19}$; the $i$-ladder is gone
  (replaced by an ordinary convergent $n$-sum), the optimal-truncation ambiguity is gone, and the
  Bessel double integrals of (*2.2*)/(*2.3*) are replaced by residues (7.16f1).
- **What is not gained.** No new information about $\mathcal F$ — and now we can say precisely *why*:
  $\mathcal H[B]=-\widetilde{\mathcal F}/(\pi c)$ is the $Y_e$-cancellation of $\mathcal F$ (7.14). Substituting
  the coverage form inside the loop *performs* the $Y_e$ cancellation for free and leaves the genuinely
  two-sided part $\mathcal H[\Phi B]$ untouched. The critical line still enters the Mellin strip only through the
  "sum minus integral" step of Theorem 7.17, which *is* the $-\pi/\sqrt s$ subtraction of (7.16b).
- **Caveats.** (i) Lemma 7.29 is a Borel statement; it must never be used as an identity between partial sums.
  (ii) The coverage poles are **on** the cut, so Lemma 7.30 does not apply to them: each on-axis pole contributes
  its *full* residue to the loop, half of it on each ray (Lemma 7.30.1, §7.4.5). (iii) The $\sqrt t$ inside $B$ is
  not cosmetic: it cancels the outer $t^{-1/2}$ in the $S$-term, which is what reduces the $S$-piece to the
  elementary kernel $1/(1+nt)$ — without it the pole chain would not be a residue chain of a rational function
  and the whole evaluation would be non-elementary. (iv) The two branches of (*2.2*)/(*2.3*) are the two sides of
  the cut of $Y_e$; keeping both signs is what makes the reduction consistent (see the bookkeeping warnings
  above).

### 7.4.5 Left and right of the cut: what the loop can and cannot see

The previous subsection reduced the question to one geometric fact. It deserves its own statement, because it is
what decides whether a substitution "inside the loop" is legitimate at all, and because it is exactly the
left/right dichotomy of the inverse-Hankel readings (`MainScripts/X_Zeta_Couchy.nb`, the Talbot/Pac-Man code in
`MainScripts/6_ZetaCoverageTheta2.nb`).

**Geometry.** The keyhole of Definition 7.1 is not a Laplace transform. Its interior ("Pac-Man" region) is the
disk $|t|<\varepsilon$ together with the wedge $\pi-\delta<|\arg t|\le\pi$ that hugs the negative axis.
Consequently

- a singularity in the *right* half plane, at distance $\ge1$ from the origin, is **outside**: a pole at $t=i$
  contributes nothing (Lemma 7.30, check (K2): $\le2\cdot10^{-25}$);
- a singularity **on** the negative axis is inside for every $\delta>0$, however small: the pole at $t=-1/n$
  contributes its **full** residue (Lemma 7.30.1, check (K5): ratio $1$ to $10^{-26}$).

So "the same sum, resummed differently" is *not* the same function of the loop variable. The Borel/Laplace route
(Lemma 7.29, along $u\in\mathbb{R}_+$) and the loop route (around $t\in(-\infty,0]$) agree on the series but
disagree on the kernel: one integrates where the coverage form is analytic, the other where its poles live. This
is the precise sense in which "left" and "right" see different objects — and it is not removable by taking
$\delta$ smaller, since the residues are $\delta$-independent.

**Two different left/right splits — do not conflate them.** In the notebook (`X_Zeta_Couchy.nb`,
`6_ZetaCoverageTheta2.nb`) the "left/right" pair `calkaUjemna` + `calkaDodatnia` is the $J$/$K$ split of (7.12):
the left cut of the *Borel plane* $u\in(-\infty,0]$, where $K_\nu$ jumps to $J_{-\nu}$ with weight $k(u)$, and the
right cut of the Lambert weight $W(-e^{u-1})$. That split lives on the $u$-side and is untouched by the
substitution. What the substitution changes is the $t$-side — the loop that *produced* those pieces — and there it
introduces the asymmetry of Lemma 7.30.1. So the convergence statement of §7.4.4 is a statement about the $t$-loop
only; the $J$/$K$ integrals of (7.12) keep their own (verified, §7.4.2) values.

**What the two sides carry.** Each ray carries exactly one half of every on-axis residue (Sokhotski–Plemelj,
table in Lemma 7.30.1), with the *same* sign — the opposite traversal of the two rays is compensated by the
opposite sign of the $\mp i0$ prescription. Hence, in the language of the loop split:

- each of the two cut pieces of the coverage avatar is individually $\delta$-dependent and approaches
  $-\frac{1}{2\pi}\sum_{n\ge1}e^{-z/n}n^{-3/2}$, i.e. exactly **half** of the chain in (7.16d), while
- only their *sum* is $\delta$-independent and equals the closed form (7.16d).

Practical rule for the numerics: with the coverage avatar, either integrate the chain analytically, or supply the
breakpoints $r=1/n$ to the quadrature on both rays and sum first — subtracting the two sides term by term
amplifies the $O(1/\delta)$ peak mismatch. Check (K6) does the latter (direct quadrature with breakpoints at
$r=1/n$), check (K7) the former; both are stable to $10^{-19}$ with $\delta$ anywhere in $0.1$–$0.3$.

**The punchline: coverage = $Y_e$ cancellation.** Corollary 7.31 says that the coverage substitution maps the
block to $\widetilde{\mathcal F}$, i.e. to $\mathcal F$ with $Y_e(-1/n)$ replaced by $1$ — the $Y_e$ cancellation
of §7.5, exactly. Restoring the weights means putting back the factor $Y_e(-1/n)=1/\Gamma^*(n)$ (7.16f2), and this is the one thing the loop cannot supply by itself. (Keeping the $n$-sum exact inside the loop is the route tried in §7.4.6; what that attempt actually delivers is a pair of integrals on $|\arg z|\le\pi/4$ whose sum is *claimed* to be $\mathcal F$, but which fails the numerical test there — so the $n$-sum route is not yet a way of restoring the weights either.) The reason the loop cannot do it by residues is structural, not numerical: the pole
$t=-1/n$ sits *on* the cut of $Y_e$, so $Y_e$ jumps there, and "${\rm Res}_{t=-1/n}$" is not a residue-theorem
object at all — the two one-sided limits $Y_e(-1/n\pm i0)$ differ, so a residue at that point is not defined by
the Residue Theorem alone. What
(7.16f) does is to keep this honest: the chain is the cut-value bookkeeping and "the two cut pieces" carry the
difference, the whole adding up to the verified (7.16j). It must not be read backwards — the chain is *not* a
numerical recipe for $Y_e(-1/n)$; that value comes from $\Gamma^*$, i.e. from Stirling, which is also why
(7.8)/(F5) is proved algebraically rather than by Hankel integration. So:

$$
\text{coverage inside the loop}\;\Longleftrightarrow\;Y_e\to1\;\Longleftrightarrow\;\mathcal F\mapsto
\widetilde{\mathcal F},\qquad \mathcal H[B]=-\frac{\sqrt2}{\pi^{5/2}}\widetilde{\mathcal F},
\tag{7.16k}
$$
and, using Definition 7.2 with the same constants, the coverage block's loop image is a fixed multiple of the loop
image of $Y_o$ itself:
$$
\mathcal H[B]=2\,\frac{\widetilde{\mathcal F}(z)}{\mathcal F(z)}\,\mathcal H[Y_o](z) .
\tag{7.16l}
$$
This is an algebraic consequence of (7.16d) and Definition 7.2, not a new identity: it says that the PolyLog
avatar resums the block into the *same* object as $\mathcal H[Y_o]$ up to the $Y_e$-cancellation factor. That
factor is a genuine function, not a constant: numerically
$\widetilde{\mathcal F}/\mathcal F=1.28041$ at $z=\frac12$ and $1.09641$ at $z=3$ (from
$\widetilde{\mathcal F}(0.5)=-1.74703$, $\widetilde{\mathcal F}(3)=+0.0161502$ via (7.14) and the tabulated
$\mathcal F(0.5)=-1.36443$, $\mathcal F(3)=+0.0147301$). The two zero sets are genuinely different as well: the
l.h.s. of (7.16d) vanishes at $z=1.66828$, while $\mathcal F$ vanishes in $(1.5,1.6)$ — from (7.5),
$\mathcal F(1.5)=-0.0150366$ and $\mathcal F(1.6)=+1.6237\cdot10^{-4}$. So the coverage substitution cannot
recover the zeros of $\mathcal F$.

**Added 2026-11-01: the closure, and what it is worth.** (7.16k)/(7.16l) say that the coverage
substitution is *closed*: the loop image of the block is $\widetilde{\mathcal F}$ up to a constant, and
$\widetilde{\mathcal F}$ is in turn closed under the Mellin transform (Theorem 7.17), the functional
equation surviving inside it as the Poisson/Lipschitz identity (7.15). Two negative consequences are now
checked and recorded in §7.5.1–7.5.2, so that neither is tried again: the Mellin readout
$\zeta(\frac12+it)=[c\Gamma(1-it)]^{-1}\int_0^\infty z^{-it}\widetilde{\mathcal F}\,dz$ is Theorem 7.17 in
another notation and fails above $t\approx25$ on conditioning alone
($|c\Gamma(1-it)|\sim\sqrt{2\pi t}\,e^{-\pi t/2}$: $8.45\cdot10^{-9}$ at $t=14.1347$, $1.9\cdot10^{-19}$ at
$t=30$), and the functional equation is diagonal in $i$, so it cannot couple the two tails of the ladder.
What the substitution does **not** close is the objective itself: the weights it discards are Stirling data
(7.16j), and §7.5.2 shows that on the zero set those weights act as a rigid translation of the zeros, not as
a change of density.

### 7.4.6 Both tails at once: a proposed closed form, and the test it fails

OP-7.4 asks for the Borel/median resummation of **both** tails of (7.11). §7.4.4–7.4.5 do the $i\ge0$ one and
report a negative answer at the level of $\mathcal F$: the coverage avatar alone performs the $Y_e$ cancellation
silently and produces $\widetilde{\mathcal F}$ (Cor. 7.31). A session of 2026-10-29 proposed a closed form for the
**pair**. This subsection states it verbatim, reports the test it passes at its author's end and fails at mine, and
then proves the part that survives any reading: exactly how far the two integrals reach in $z$.

**The statement as produced (transcribed).** Put $b=\sqrt{2i\pi}$, $\bar b=\sqrt{-2i\pi}$, let
$\Gamma^*(w)=\Gamma(1+w)e^w/(\sqrt{2\pi}\,w^{1/2+w})$ be the Stirling ratio of §7.5, and let
$S(s)=\sum_{n\ge1}n^{-1/2}(1+ns)^{-1}$ be the function of (7.16a) (the originating session writes $L$ for it). Then,
as claimed in the notebook,
$$
\begin{aligned}
\mathcal Z_-(z)&=\frac{1}{\sqrt{2\pi}}\int_0^\infty i\pi\Bigg[\frac{e^{-ztb}}{e^{b/t}-1}\,\frac{(-b)S(-bt)}{\Gamma^*(1/(tb))}
-\frac{e^{-zt\bar b}}{e^{\bar b/t}-1}\,\frac{(-\bar b)S(-\bar bt)}{\Gamma^*(1/(t\bar b))}\Bigg]dt,\\
\mathcal Z_+(z)&=\frac{1}{\sqrt{2\pi}}\sum_{i=1}^{3}\zeta(\tfrac12+i)\int_0^\infty i\pi\,t^{i-2}\Bigg[\frac{e^{-zb/t}}{e^{tb}-1}\,\frac{b^{(1-i)/2}}{\Gamma^*(t/b)}
-\frac{e^{-z\bar b/t}}{e^{t\bar b}-1}\,\frac{\bar b^{(1-i)/2}}{\Gamma^*(t/\bar b)}\Bigg]dt,
\end{aligned}
\tag{7.16m}
$$
and, as claimed in the notebook, $\mathcal F(z)=-\big(\mathcal Z_-(z)+\mathcal Z_+(z)\big)$. **That last line is the claim under
test in Prop. 7.33.1, and it does not survive the test**; the two integrals and their domains are what this
subsection can actually vouch for.

**How to read the two pieces.** $\mathcal Z_+$ is what survives of the $i\ge0$ block after the coverage subtraction of
Lemma 7.29 — a three-term ladder, the coefficients $\zeta(\tfrac12+i)$, $i=1,2,3$, being what the subtraction
leaves behind. $\mathcal Z_-$ is the complementary block with the $n$-sum done in closed form, which is why its content is
the single function $S$ and no ladder. Note the reciprocal roles of $t$ and $1/t$ in the two pieces ($\mathcal Z_-$ pairs
$e^{-ztb}$ with $1/(e^{b/t}-1)$, $\mathcal Z_+$ pairs $e^{-zb/t}$ with $1/(e^{tb}-1)$), and that $1/\Gamma^*$, the weight
$Y_e(-1/n)=1/\Gamma^*(n)$ of (7.16f2), appears in both. The author's reading — the positive counterpart of
Cor. 7.31, and the part of OP-7.4 that this closed form is meant to settle — is that coverage plus the exact $n$-sum
restores $Y_e$, so that the pair equals $\mathcal F$ and not $\widetilde{\mathcal F}$. *That reading is an
interpretation, and the identity behind it is the statement under test below; it is not reproduced there, so the
reading is recorded rather than adopted.*

**Proposition 7.33.1 (the proposed identity: reported, and not reproduced).** The author reports that on
$\mathbb R_{>0}$ the identity (7.16m) holds numerically, with residuals $2.7\cdot10^{-10}$ at $z=1$,
$2.0\cdot10^{-11}$ at $z=\tfrac32$, $4.0\cdot10^{-12}$ at $z=2$ against $30$-digit values of $\mathcal F$
(relative $1.1\cdot10^{-9}$, $1.3\cdot10^{-9}$, $1.6\cdot10^{-10}$). **An independent transcription of the same
cell does not reproduce this.** With $\mathcal Z_-$ and $\mathcal Z_+$ taken literally from
`MainScripts/X_ZetaCouchy.nb`:

| $z$ | $\mathcal Z_-$ | $\mathcal Z_+$ | $-\bigl(\mathcal Z_-+\mathcal Z_+\bigr)$ | $\mathcal F(z)$ | discrepancy |
|---|---|---|---|---|---|
| $1$ | $-0.186813388766789$ | $-0.253646568010779$ | $+0.440459956777567$ | $-0.237973407207352$ | $0.678$ |
| $\tfrac32$ | $-0.069164537969674$ | $-0.102919887966652$ | $+0.172084425936326$ | $-0.015037523463920$ | $0.187$ |
| $2$ | $-0.014611146447143$ | $-0.024223356010303$ | $+0.038834502457446$ | $+0.024948495413697$ | $0.0139$ |

Both pieces are under numerical control, so the failure is not a quadrature artefact of the check:

- $\mathcal Z_-$ agrees with the author's own value to $11$ digits (their $-0.1868133887667889$, mine
  $-0.1868133887814$), so the transcription of that piece is certainly right.
- $\mathcal Z_+$ was computed twice, by two methods that share only the formula. (i) *Truncation*: cutting the $t$-integral
  at $t=\varepsilon$ leaves a tail bounded by $\sim e^{-\operatorname{Re}(zb)/\varepsilon}$, and the values
  $-0.245480013690$, $-0.253571962315$, $-0.253646574506$, $-0.253646568010780$ at
  $\varepsilon=\tfrac12,\tfrac15,\tfrac1{10},\tfrac1{50}$ converge to $-0.253646568010779$ with differences in
  exactly the predicted ratio $e^{-\operatorname{Re}(zb)/\varepsilon}$. (ii) *Substitution*: $t=1/u$ removes the
  essential singularity at $t=0$ and turns the integral into the absolutely convergent
  $\int_0^\infty i\pi u^{-i}e^{-zbu}(e^{b/u}-1)^{-1}b^{(1-i)/2}/\Gamma^*(1/(ub))\,du$, whose phase oscillates at the
  fixed rate $\operatorname{Im}(zb)$; it gives $-0.25364656801077854$, stable in $18$ digits between
  `PrecisionGoal` $10$ and $18$.
- The same identity is not repairable by a sign: $\mathcal F=\mathcal Z_-+\mathcal Z_+$ would give $-0.4405$ at $z=1$, off by
  $0.2025$. It is not a missing block either: the notebook's third piece $T_1$ (the BesselK realisation of the
  $i\le-1$ ladder, which is what $\mathcal Z_-$ is supposed to resum) is $-0.196073935617$ at $z=1$, and adding it moves
  the sum to $-0.6365$, further from $\mathcal F$, not closer.

*What is probably going on, stated as a diagnosis and not as a result.* The literal cell does not evaluate its own
$\mathcal Z_+$ reliably at machine precision: default `NIntegrate` on the same integrand returns $-0.1960740096$, i.e.
$0.058$ away from the converged value — and, by coincidence or not, within $7$ digits of the $T_1$ above. An
integral with an essential singularity $e^{-zb/t}$ at $t=0$ and a $1/(e^{tb}-1)$ decay at $\infty$ has no business
being trusted without a stated quadrature and a stated tail bound, and a $10^{-10}$ residual claim is therefore
only as good as the quadrature behind it. No combination of the notebook's own blocks repairs the statement either:
$\mathcal Z_-+\mathcal Z_+$, its negative, and $T_1+\mathcal Z_-+\mathcal Z_+$ miss $\mathcal F$ by $0.2025$, $0.6784$ and $0.3986$ at $z=1$
respectively, so the author's $10^{-10}$ is not a slip of a sign or a missing block.

*And it is not a small remainder either.* Three points could be read as an exponentially small term — the
discrepancy does fall by a factor $50$ from $z=1$ to $z=2$ — so I scanned further. With the identity written
$R(z)=\mathcal F+\mathcal Z_-+\mathcal Z_+$,
$$
R(1),R(\tfrac32),R(2),R(\tfrac52),R(3),R(4),R(6)
=-0.6784,\ -0.1871,\ -0.01389,\ +0.03380,\ +0.03661,\ +0.01615,\ -0.001198,
$$
so $R$ changes sign between $z=2$ and $z=\tfrac52$, peaks around $z\approx3$ and only then decays; and
$$
\lvert R/\mathcal F\rvert=2.85,\ 12.4,\ 0.56,\ 1.45,\ 2.49,\ 4.98,\ 1.77
\qquad(z=1,\ \tfrac32,\ 2,\ \tfrac52,\ 3,\ 4,\ 6).
$$
A remainder that is never smaller than half the function it corrects is not a truncation ambiguity, so (7.16m)
fails **as an asymptotic statement too**, at least on $1\le z\le6$: the discrepancy has the size and the oscillation
of a genuine missing term, not of an optimal-truncation error. Where that term comes from is exactly the question
the notebook does not answer, since no derivation of the identity is written down. *Source of the scan:
`numerics/ch06_T3_residual_scan.wl`.*

*Status: **refuted as stated in this chapter's reading** — not reproduced here, and the residual is not a truncation
artefact either (scan above). The identity is **not** available to this chapter and nothing below uses it.* What
follows — the two domain lemmas and the corollary — is proved, and holds for the two integrals as written whatever
the truth about their sum.

**Lemma 7.33.2 (domain of $\mathcal Z_-$: $|\arg z|\le\pi/4$).** *For $t\to\infty$ the two summands of $\mathcal Z_-$ satisfy*
$$
|g_\pm(z,t)|\sim\frac{\pi\zeta(\tfrac32)\sqrt{2\pi}}{|b|^{3/2}}\,t^{-1/2}\,\bigl|e^{-ztb_\pm}\bigr|,
\qquad b_+=b,\ b_-=\bar b .
$$
*Hence $\mathcal Z_-$ converges absolutely iff $\operatorname{Re}(zb)>0$ and $\operatorname{Re}(z\bar b)>0$, i.e. iff
$|\arg z|<\pi/4$; on the two boundary rays the amplitude $t^{-1/2}$ decreases monotonically, so Dirichlet gives
conditional convergence.*

*Proof.* Use $1/(e^{b/t}-1)=t/b+O(1)$ and $S(-bt)=-\zeta(\tfrac32)/(bt)+O(t^{-2})$ (the absolutely convergent
expansion $S(s)=\sum_{k\ge0}(-1)^k\zeta(\tfrac32+k)s^{-k-1}$ for $|s|>1$). The third factor needs care: here
$w=1/(tb)\to0$, and at the *small* end $\Gamma^*(w)\sim1/\sqrt{2\pi w}$, so
$1/\Gamma^*(1/(tb))\sim\sqrt{2\pi/(tb)}$ — not $1$. Multiplying, $(t/b)\cdot\sqrt{2\pi/(tb)}\cdot b\cdot
\zeta(\tfrac32)/(bt)=\zeta(\tfrac32)\sqrt{2\pi}/(b\sqrt{tb})$, i.e. $|g_+|\sim\pi\zeta(\tfrac32)\sqrt{2\pi}\,
t^{-1/2}/|b|^{3/2}$ times the exponential. Since $\operatorname{Re}(zb)=|z||b|\cos(\arg z+\tfrac\pi4)$ and
$\operatorname{Re}(z\bar b)=|z||b|\cos(\arg z-\tfrac\pi4)$, both are positive exactly on $|\arg z|<\pi/4$; with
them negative the exponential dominates $t^{-1/2}$ and the integral diverges. $\square$

*Correction.* The first version of this subsection had the exponent $-1$ replaced by $0$ here, i.e. used
$\Gamma^*\to1$ — the large-argument limit, which is the $t\to0$ end. The conclusion on the sector is unchanged; the
amplitude is not.

*Check.* At $z=1+2i$ ($\arg z/\pi=0.3524$) and $z=2+3i$ ($0.3128$) one has $\operatorname{Re}(zb)=-1.7725<0$ and the
quadrature diverges, as the lemma predicts.

**Lemma 7.33.3 (domain of $\mathcal Z_+$: the same sector, from the other end).** *The $t$-integrals of $\mathcal Z_+$ converge
absolutely at $t=\infty$ for every $z$, and at $t=0$ exactly when $\operatorname{Re}(zb)\ge0$ and
$\operatorname{Re}(z\bar b)\ge0$ — that is, again on the closed sector $|\arg z|\le\pi/4$. On its boundary they are
still absolutely convergent.*

*Proof.* At $t\to\infty$, $e^{-zb/t}\to1$ and $1/\lvert e^{tb}-1\rvert\sim e^{-t\operatorname{Re}b}=e^{-\sqrt\pi\,t}$,
while $1/\lvert\Gamma^*(t/b)\rvert\to1$ (here $\lvert t/b\rvert\to\infty$, the *large* end), so the bracket is
$O(t^{i-2}e^{-\sqrt\pi t})$ and the integral converges. At $t\to0$, $1/(e^{tb}-1)\sim1/(tb)$ and, at the small end
again, $1/\Gamma^*(t/b)\sim\sqrt{2\pi t/|b|}$, so with $t^{i-2}$ in front
$$
\bigl|t^{i-2}\,\cdot(\text{bracket})\bigr|\le C\,t^{i-5/2}\,e^{-\operatorname{Re}(zb)/t},
$$
which is $e^{+|\operatorname{Re}(zb)|/t}$-divergent at $t=0$ when $\operatorname{Re}(zb)<0$, and is
$t^{-3/2},t^{-1/2},t^{1/2}$ (integrable, the exponential beating the algebraic growth) for $i=1,2,3$ when
$\operatorname{Re}(zb)\ge0$. $\square$

*Correction.* The bound first printed here was $t^{i-3/2}$ with the list $t^{-1/2},t^{1/2},t^{3/2}$: the factor
$1/\Gamma^*(t/b)\sim\sqrt{2\pi t/|b|}$ was counted as $O(1)$, which is the large-argument limit — the same slip, from
the other end, as the one corrected in Lem. 7.33.2.

*Withdrawal.* The first version of this subsection displayed a different $\mathcal Z_+$ — a Bromwich-line integral over
$s=2+iy$ of $(S(s)-\pi/\sqrt s)\Gamma^*(1/s)$ — and concluded from it that $\mathcal Z_+$ diverges for every
$\operatorname{Im}z\ne0$. **That was a transcription error and is withdrawn**; the notebook's $\mathcal Z_+$ is the ladder sum
above, and its domain is the sector, not the real axis. The misleading part of the old argument was once more
$\Gamma^*\to1$: at $|s|\to\infty$ one has $\Gamma^*(1/s)\sim\sqrt{|s|/2\pi}$, so the old integrand does not decay on
the line at all.

**The variant that is actually run: the Bromwich $\mathcal Z_+$.** The cell from which the numbers of Prop. 7.33.1 are quoted,
and the script cited below (`numerics/X_ZetaCouchy_discrete_plot.wl`, lines 30–56), do **not** use the ladder $\mathcal Z_+$ of
(7.16m). They use precisely the Bromwich form the withdrawal above dismisses, with the subtraction and the Laplace
kernel written out. With $a=\bar b=\sqrt{-2i\pi}$, $b=\sqrt{2i\pi}$, $S$ as in (7.16a) (the notebook writes $L$ for it)
and $\Gamma^*(w)=\Gamma(1+w)e^w/(\sqrt{2\pi}\,w^{1/2+w})$:
$$
\begin{aligned}
\mathcal Z_-(z)&=\frac{1}{\sqrt{2\pi}}\int_0^\infty i\pi\Bigg[\frac{a\,e^{-zta}\,S(-at)}{e^{a/t}-1}\,\frac{1}{\Gamma^*(1/(ta))}
-\frac{b\,e^{-ztb}\,S(-bt)}{e^{b/t}-1}\,\frac{1}{\Gamma^*(1/(tb))}\Bigg]dt,\\
\mathcal Z_+(z)&=-\sqrt{\frac{\pi}{2}}\int_{-\infty}^{\infty}e^{(2+iy)z}\Big(S(2+iy)-\frac{\pi}{\sqrt{2+iy}}\Big)\,
\Gamma^*\!\Big(\frac{1}{2+iy}\Big)\,dy .
\end{aligned}
\tag{7.16n}
$$
$\mathcal Z_-$ of (7.16n) is term by term the same object as the $\mathcal Z_-$ of (7.16m). $\mathcal Z_+$ of (7.16n) is **not** the
three-term ladder: it is the Bromwich resummation of the whole $i\ge0$ block after the coverage subtraction of
Lemma 7.29 — the exact object of which the ladder of (7.16m) keeps only $i=1,2,3$. The pair (7.16n) therefore *does*
reproduce $\mathcal F$: $-\bigl(\mathcal Z_-+\mathcal Z_+\bigr)/\mathcal F=\;1.0000000011,\ 1.0000000013,\ 1.0000000002$ and
$-\bigl(\mathcal Z_-+\mathcal Z_+\bigr)-\mathcal F=\;-2.7\cdot10^{-10},\ -2.0\cdot10^{-11},\ +4.0\cdot10^{-12}$ at
$z=1,\tfrac32,2$ (cell `In[17]`, `wp`$\,=22$, $N=200$).

*Diagnosis, offered as such.* What fails in Prop. 7.33.1 is then the **ladder truncation** $i\le3$, not the identity:
the residuals $0.678,\ 0.187,\ 0.0139$ at $z=1,\tfrac32,2$ are of the size the neglected $i\ge4$ terms of the
$\zeta(\tfrac12+i)$ ladder would give, and the Bromwich form resums them. A decisive test is cheap: keep $i\le15$ in
the ladder of (7.16m); if the discrepancy falls accordingly, the two readings agree and (7.16m) is only a
truncated form of (7.16n). The alternative reading offered in Prop. 7.33.1 (an untrustworthy quadrature) is excluded
for the ladder itself, whose two independent evaluations agree to $15$ digits.

*Caveat, and what it does and does not kill.* The $\mathcal Z_+$ integrand of (7.16n) has no absolute decay: $S(s)=O(1/s)$ and
$\Gamma^*(1/s)\sim\sqrt{s/2\pi}$, so the bracket (with the $\pi/\sqrt s$ subtracted) tends to $-\sqrt{\pi/2}$ and the
integrand to $\frac{\pi}{2}e^{(2+iy)z}$, of constant amplitude. The line integral is thus an Abel/oscillatory limit;
the constant tail integrates to a distribution supported at $z=0$ ($\pi^2e^{2z}\delta(z)$), which contributes nothing
on $\mathbb R_{>0}$, and the $10^{-10}$ above is the $O(1/Y)$ residual of the oscillatory quadrature, not absolute
convergence. So the withdrawal is right that the integrand does not decay, and wrong that this makes the piece
unusable at $z>0$. **§7.4.8 makes this quantitative** and shows that the abscissa $2$ is arbitrary — any $c>0$ gives
the same value, no singularity lying in $0<\operatorname{Re}s<c$ — while the truncation error is exactly
$-\pi e^{cz}\sin(Yz)/z$, so $2$ is the *worst* usable choice rather than the best. Removing the constant exactly and
using the log-power Bromwich image reproduces the $\mathcal Z_+$ of (7.16n) without any truncated line, and on that route the
identity of (7.16n) holds to $\le1.3\cdot10^{-12}$ at $z=1,\tfrac32,2$.

**Corollary 7.33.4 (what the two integrals cannot reach).** Both pieces of (7.16m) are integrals on the closed sector
$|\arg z|\le\pi/4$, and neither survives its edge: beyond it $\mathcal Z_-$ diverges like $e^{|\operatorname{Re}(zb)|t}$
and $\mathcal Z_+$ like $e^{|\operatorname{Re}(zb)|/t}$. Since **all** non-real zeros of $\mathcal F$ sit at
$\arg z/\pi=0.456$–$0.499$ — where $\operatorname{Re}(zb)=|z||b|\cos(\arg z+\tfrac\pi4)<0$ — so neither piece can
be *evaluated* there by its integral (zero table in [Chapter 8](08_Product_Formula_F.md)). An identity proved on the
sector would of course continue to the zeros; what the corollary rules out is reading them off the integrals. To
reach that region one must continue the two pieces through the sector edge
— sum the divergent tails in the median sense — which is the original problem of (7.11), now isolated to a single
sector boundary rather than to two ladders. That continuation is **open**.

**What the pair would settle, and what stands without it.** *If* (7.16m) were an identity, it would be the first
representation in this chapter in which neither tail of (7.11) is a bare $\zeta$-ladder and in which the
exponentially small part is carried by a convergent integral rather than by optimal truncation — which is what
OP-7.4 asks for, on the half-line. As it stands it is **not** an identity (Prop. 7.33.1), so OP-7.4 is not settled,
and no product over zeros and no bound of the type $(H_\sigma)$ follows either way. What does stand is the
geometric part, and it does not depend on the disputed sum: both integrals live on the closed sector
$|\arg z|\le\pi/4$ and die on its edge (Lem. 7.33.2–7.33.3, Cor. 7.33.4), so *any* resummation of this shape must
solve the sector-edge problem before it can be compared with $\mathcal F$ off the real axis. The one reading under
which (7.16m) could still have been true — an asymptotic statement with a truncation-sized remainder — is now
excluded on $1\le z\le6$ by the scan of Prop. 7.33.1, so the identity is a **closed negative result** unless its
author restates it in a different form (a different $\mathcal Z_+$, a different normalisation, or an explicit remainder
term). Nothing in this chapter depends on it. *(It is restated in such a form in (7.16n): a different $\mathcal Z_+$, the
Bromwich resummation in place of the ladder — see the diagnosis there. That reading of (7.16m) is therefore no
longer closed; what remains open is only the ladder test it asks for. The internal structure of that restatement —
that $\mathcal Z_-$ is one integral and not two, what its contour may and may not be deformed into, and the price of doing
so — is settled in §7.4.7.)*

*Source: `MainScripts/X_ZetaCouchy.nb`, cell In[254] (`TGammaStar`, `T1`, `T2`, `T3`) and `T21`;
`numerics/X_ZetaCouchy_discrete_plot.wl`. The transcription of the two pieces and the author's residual claim are
his (2026-10-29); the test of Prop. 7.33.1 (both quadratures, the two-block comparison, and the $z$-scan of the
residual), the two corrections, Lemmas 7.33.2–7.33.3 and Cor. 7.33.4 are the lead session's, 2026-10-29/30.
The Bromwich variant (7.16n), its residuals and its convergence caveat are from the author's cell `In[17]` of
2026-11-01, transcribed verbatim; the ladder test it calls for is not yet run.*
Scripts: `numerics/ch06_T3_two_quadratures.wl` (the two evaluations of $\mathcal Z_+$ at $z=1,\tfrac32,2$) and
`numerics/ch06_T3_residual_scan.wl` (the scan of $R$).*

### 7.4.7 The internal structure of $\mathcal Z_-$: one integral, not two

The two summands of $\mathcal Z_-$ in (7.16m)–(7.16n) are written as two independent pieces — a $b$-term and a
$\bar b$-term, each with its own exponential, its own pole rays and its own $S$ and $\Gamma^*$. They are not two
pieces: one is the complex conjugate of the other. That is the first of three facts collected here, and it decides
by itself the question this subsection answers — whether the "two terms" of $\mathcal Z_-$ can be *split* (Cauchy,
arc deformation) into separately computable pieces, or whether they are two terms of a different kind. The second
fact is where $\mathcal Z_-$'s singularities lie (Lem. 7.33.6–7.33.7); the third is what a split of a *single* term
produces (Prop. 7.33.8, Cor. 7.33.9).

Throughout, $z>0$ and the two half-integrals are
$$
g_b(z,t):=i\pi(-b)\,\frac{e^{-ztb}}{e^{b/t}-1}\,\frac{S(-bt)}{\Gamma^*(1/(tb))},
\qquad
g_a(z,t):=i\pi(+\bar b)\,\frac{e^{-zt\bar b}}{e^{\bar b/t}-1}\,\frac{S(-\bar bt)}{\Gamma^*(1/(t\bar b))},
$$
so that $\mathcal Z_-=\mathcal Z_-^{(b)}+\mathcal Z_-^{(a)}$ and $\mathcal Z_-^{(b,a)}(z;\theta)=\frac1{\sqrt{2\pi}}\int_0^{\infty e^{i\theta}}g_{b,a}(z,t)\,dt$,
in the notation of (7.16m) with $a=\bar b$.

**Lemma 7.33.5 (pointwise conjugation: $\mathcal Z_-=2\operatorname{Re}\mathcal Z_-^{(b)}$).** *For $z\in\mathbb R$ and $t>0$,*
$$
\overline{g_b(z,t)}=g_a(z,t).
$$
*Consequently*
$$
\boxed{\;\mathcal Z_-^{(a)}(z;\theta)=\overline{\mathcal Z_-^{(b)}(z;-\theta)}\;},\qquad\text{and hence, on }|\theta|<\tfrac\pi4,\quad
\boxed{\;\mathcal Z_-(z)=\mathcal Z_-^{(b)}(z;\theta)+\mathcal Z_-^{(a)}(z;\theta)=2\operatorname{Re}\mathcal Z_-^{(b)}(z;\theta)\in\mathbb R.\;}
\tag{7.16o}
$$

*Proof.* Term by term. (i) $\overline{i\pi(-b)}=(-i\pi)(-\bar b)=i\pi\bar b$; (ii) $\overline{e^{-ztb}}=e^{-zt\bar b}$
for real $z,t$; (iii) $S(\bar s)=\overline{S(s)}$, because $S$ has real coefficients and is absolutely convergent off
$s\in\{-1/n\}$ (so Schwarz reflection holds wherever it is defined); (iv)
$\overline{(e^{b/t}-1)^{-1}}=(e^{\bar b/t}-1)^{-1}$; (v) $\Gamma^*(\bar w)=\overline{\Gamma^*(w)}$ on the principal
branch — $\Gamma(1+\cdot)$ is Schwarz-reflecting and $w^{1/2+w}$ is too, its cut being placed on $w<0$. Multiplying
gives $\overline{g_b}=g_a$ pointwise; integrating along the conjugated path ($t=\bar u$) gives
$\mathcal Z_-^{(a)}(z;\theta)=\overline{\mathcal Z_-^{(b)}(z;-\theta)}$. For $|\theta|<\pi/4$ both $\pm\theta$ lie in the *same* sub-sector
$(-\pi/4,\pi/4)$ of Lem. 7.33.6, which contains no singularity, so $\mathcal Z_-^{(b)}$ is constant there, $\mathcal Z_-^{(b)}(-\theta)=\mathcal Z_-^{(b)}(\theta)$,
and the boxed form follows. $\square$

*What this says, and what it does not.* $\mathcal Z_-$ is **one** real number carried by **one** integral. Any contour
deformation of $\int g_b$ has a mirror image in $\int g_a=\overline{\int g_b}$, and the two must be applied
*conjugately*, never independently. A "split of $\mathcal Z_-$ into two terms" can therefore only mean a split of
$\int g_b$, with the conjugate supplying the other half — which is what Cor. 7.33.9 does. In particular the number
of terms produced by a split has nothing to do with the number of summands in (7.16m).

*Check* (30-digit mpmath; `numerics/ch06_T21_verify.py`, test A/B):
$2\operatorname{Re}\mathcal Z_-^{(b)}(z;\theta)=-0.1868133887814245$ for $\theta=0,\ \pm0.3,\ -\pi/4+0.1,\ -\pi/4+0.3$, with a
spread of $3\cdot10^{-16}$; $\mathcal Z_-^{(b)}(0)+\mathcal Z_-^{(a)}(0)=-0.18681338878142446278+0\cdot i$ (imaginary part zero in all digits);
$|\mathcal Z_-^{(a)}(0)-\overline{\mathcal Z_-^{(b)}(0)}|=0$. The author's `In[17]` value for the unsplit $\mathcal Z_-$ is
$-0.186813388766789$, i.e. $1.5\cdot10^{-11}$ away — their quadrature error, not a discrepancy.

**Lemma 7.33.6 (the sector, and why only one vertical arm exists).** *For $z>0$,*
$$
\bigl|e^{-ztb}\bigr|=e^{-z|t||b|\cos(\arg t+\pi/4)},\qquad |b|=\sqrt{2\pi},
$$
*so $\int_0^{\infty e^{i\theta}}g_b\,dt$ converges absolutely for $\theta\in(-3\pi/4,\pi/4)$ and diverges for
$\theta\in(\pi/4,5\pi/4)$. Inside the open sector $g_b$ is analytic away from the two boundary rays
$\arg t=-\pi/4$ and $\arg t=3\pi/4$, which carry three **distinct** families of singularities:*

- *poles of $\bigl(e^{b/t}-1\bigr)^{-1}$ at $t=b/(2\pi ik)$, $k\in\mathbb Z\setminus\{0\}$ — on **both** rays
  ($k>0$: $\arg t=-\pi/4$; $k<0$: $\arg t=3\pi/4$);*
- *poles of $S(-bt)$ at $t=1/(nb)$, $n\ge1$ — on $\arg t=-\pi/4$ **only**;*
- *the branch cut of $\Gamma^*(1/(tb))$, i.e. the set $tb<0$ — on $\arg t=3\pi/4$ **only**.*

*So the ray $\arg t=-\pi/4$ carries poles but no cut, and the ray $\arg t=3\pi/4$ carries the cut and the $k<0$
Bose poles but no $S$ poles. Consequently $\mathcal Z_-^{(b)}(z;\theta)$ is constant on each of the two sub-sectors
$(-\pi/4,\pi/4)$ and $(-3\pi/4,-\pi/4)$, and it jumps across the ray $\arg t=-\pi/4$ — which is the content of
Prop. 7.33.8.*

*Proof.* The families are read off directly: $|b/t|=|b|/|t|$, $\arg(b/t)=\pi/4-\arg t$, and
$e^{b/t}=1$ iff $b/t\in2\pi i\mathbb Z$, i.e. $t=b/(2\pi ik)$; $-bt=-1/n$ iff $t=1/(nb)$; and
$tb<0$ iff $\arg t+\pi/4\equiv\pi\pmod{2\pi}$, i.e. $\arg t=3\pi/4$ — on $\arg t=-\pi/4$ one has
$tb=|t||b|>0$, so no cut is crossed there. Since $b^2=2\pi i$ one has
$\arg(1/(nb))=\pi/4-\pi/2=-\pi/4$, and
$\arg(b/(2\pi ik))=\pi/4-\pi/2=-\pi/4$ for $k>0$, $=3\pi/4$ for $k<0$. For the convergence: on the ray at angle
$\theta$, $|e^{-ztb}|=e^{-z|t||b|\cos(\theta+\pi/4)}$, while $|(e^{b/t}-1)^{-1}|\to1$,
$|S(-bt)|=O(1/|t|)$ and $1/|\Gamma^*(1/(tb))|=O(|t|^{-1/2})$ as $|t|\to\infty$; the exponential decides, and
$\cos(\theta+\pi/4)>0$ exactly on $(-3\pi/4,\pi/4)$. Rotation invariance inside one sub-sector follows from Cauchy
in the sector swept between two rays $\theta_1<\theta_2$ of that interval: the arc at infinity is
$O(R^{3/2}e^{-cz|b|R})\to0$, and no singularity is crossed. $\square$

*The two arms of $t=c\pm i\infty$ are not interchangeable.* On the **upward** vertical, $\arg t\to\pi/2$ and
$\cos(3\pi/4)=-1/\sqrt2$, so
$$
\bigl|e^{-ztb}\bigr|\sim e^{+z|t||b|/\sqrt2}=e^{+\sqrt\pi\,y},\qquad t=c+iy
$$
— exponential **growth**, since $|b|/\sqrt2=\sqrt{2\pi}/\sqrt2=\sqrt\pi$. On the **downward** vertical the same
factor is $e^{-\sqrt\pi y}$. Measured at $z=1$ (`numerics/ch06_T21_lib.py`, integrand $g_b$):
$\log_{10}|g_b(1+iy)|=0.024,\ 3.34,\ 7.10,\ 14.68,\ 29.93$ at $y=1,5,10,20,40$, whose increments per unit $y$ are
$0.83,\ 0.75,\ 0.76,\ 0.76$ against the predicted $\sqrt\pi/\ln10=0.770$. So the upper arm of a $t=c\pm i\infty$
split *diverges*, and only $\int_c^{c-i\infty}$ is available.

**Lemma 7.33.7 (double poles on $\arg t=-\pi/4$, and their residues).** *For $n\ge1$, $t_n=1/(nb)$ is a **double**
pole of $g_b$: because $b^2=2\pi i$,*
$$
\frac{b}{2\pi i n}=\frac{1}{nb},
$$
*so the $n$-th Bose pole and the $n$-th $S$ pole coincide there. With*
$S^{\rm reg}_n=\sum_{m\ne n}\dfrac{n\,m^{-1/2}}{n-m}$ *and* $h_1(n)=-n\ln n-\dfrac12+n\psi(1+n)$ *(the
logarithmic derivative $x\frac{d}{dx}\ln\frac1{\Gamma^*(x)}\big|_{x=n}$),*
$$
\boxed{\;\operatorname*{Res}_{t=t_n}g_b
=-\frac{e^{-z/n}}{2n^{3/2}\,\Gamma^*(n)}\left[\frac{1-\frac zn-\sqrt n\,S^{\rm reg}_n+h_1(n)}{n}+i\pi\right]\;}
\tag{7.16p}
$$
*and in particular*
$$
\operatorname{Im}\operatorname*{Res}_{t=t_n}g_b=-\frac{\pi}{2}\cdot\frac{e^{-z/n}}{n^{3/2}\,\Gamma^*(n)}
=-\frac{\pi}{2}\,n^{-3/2}e^{-z/n}Y_e(-1/n),
$$
*which is $-\tfrac\pi2$ times the $n$-th term of the coverage chain of Lemma 7.30.1, evaluated with the cut value
$Y_e(-1/n)=1/\Gamma^*(n)$ of (7.16f2).*

*Proof.* Put $t=t_n(1+w)$, $w\to0$. Then $bt=(1+w)/n$, $b/t=2\pi in/(1+w)$, and with $u=b/t-2\pi in$,
$$
\frac{1}{e^{b/t}-1}=\frac1u-\frac12+O(u)=-\frac{1}{2\pi i n\,w}-\frac12+\frac{i}{2\pi n}+O(w),
$$
(the $O(1)$ term is $B_B=-1/2+i/(2\pi n)$, since $\frac{1}{e^{x}-1}=-\frac1x-\frac12+O(x)$ along $x\to0$),
$$
S(-bt)=S\Bigl(-\frac{1+w}{n}\Bigr)=-\frac{n^{-1/2}}{w}+S^{\rm reg}_n+O(w),\qquad
e^{-ztb}=e^{-z/n}\Bigl(1-\frac znw+O(w^2)\Bigr),
$$
$$
\frac{1}{\Gamma^*(1/(tb))}=\frac{1}{\Gamma^*(n)}\bigl(1+h_1(n)w+O(w^2)\bigr).
$$
With $A_S=-n^{-1/2}$, $A_B=i/(2\pi n)$ and $t_n\,i\pi(-b)=-i\pi/n$, the coefficient of $w^{-1}$ in $g_b$ gives
$$
\operatorname*{Res}_{t=t_n}g_b=t_n\cdot\Bigl[-\frac{i\pi}{n}\Bigr]e^{-z/n}Y_e(-1/n)\,A_SA_B
\Bigl[-\sqrt n\,S^{\rm reg}_n+1+i\pi n-\frac zn+h_1\Bigr],
$$
and $(-i\pi/n)A_SA_B=(-i\pi/n)\cdot(-i n^{-3/2}/(2\pi))=-1/(2n^{5/2})$, which is (7.16p). $\square$

*A remark on the two terms of (7.16p).* The imaginary part is the pure coverage chain — half of Lemma 7.30.1 with
the $Y_e$ weight, as it must be, since it comes from the $1/u$ part of the Bose factor, i.e. from the double pole
itself. The real part is carried by $S^{\rm reg}_n$, i.e. by the regular part of $S$ at its own pole ray, and it
decays faster: $h_1(n)=-1/(12n)+O(n^{-2})$ and $S^{\rm reg}_n\to\zeta(\tfrac12)$ give
$\operatorname{Re}\operatorname{Res}_{t=t_n}g_b=-\frac{1}{2n^{2}}\bigl(\frac12-\zeta(\tfrac12)\bigr)+O(n^{-5/2})$,
so
$$
\bigl|\operatorname{Res}_{t=t_n}g_b\bigr|\cdot n^{3/2}\longrightarrow\frac\pi2
\qquad(n\to\infty),
$$
i.e. the residue chain is absolutely convergent like $n^{-3/2}$ with a completely explicit constant. Measured
($z=1$): $0.642,\ 1.025,\ 1.319,\ 1.436,\ 1.541,\ 1.563,\ 1.569,\ 1.570$ at $n=1,2,5,10,50,200,1000,5000$ against
$\pi/2=1.5708$.

*Check* (test C). The residue was computed three ways at $n=1,2,3$: (i) a small circle of radius
$\frac{1}{2n^2|b|}$ with the $1/(t-t_n)^2$ part subtracted analytically, (ii) central differences in the complex
direction $w=ih$, (iii) the formula (7.16p). Agreement with (7.16p): circle $9.5\cdot10^{-15}$, $1.5\cdot10^{-14}$,
$1.9\cdot10^{-14}$ relative; differences $10^{-11}$. *Two implementation traps, recorded because both cost a run:*
the circle integral needs the factor $i$ from $dt=i\rho e^{i\varphi}d\varphi$ (without it the residue comes out
multiplied by $-i$), and the subtraction of $A_n/(t-t_n)^2$ removes a term that integrates to exactly zero but whose
quadrature residue is $O(|A_n|/\rho^2)$; differencing in a *real* direction, finally, runs along the pole ray
itself and is meaningless.

**Proposition 7.33.8 (crossing the pole ray).** *For $z>0$ and $0<\delta<\pi/4$,*
$$
\boxed{\;\mathcal Z_-^{(b)}\bigl(z;-\tfrac\pi4+\delta\bigr)-\mathcal Z_-^{(b)}\bigl(z;-\tfrac\pi4-\delta\bigr)
=-\frac{2\pi i}{\sqrt{2\pi}}\sum_{n\ge1}\operatorname*{Res}_{t=t_n}g_b,\;}
\tag{7.16q}
$$
*an absolutely convergent series, $|\operatorname{Res}_{t=t_n}g_b|\sim\frac\pi2n^{-3/2}$.*

*Proof.* The two rays and the arc at infinity bound a sector that contains every pole $t_n$ in its interior, and
it is traversed clockwise (out along $\arg=-\pi/4+\delta$, in along $\arg=-\pi/4-\delta$). The arc contributes
$O(R^{3/2}e^{-cz|b|R})$ by the estimates of Lem. 7.33.6; the small arc $|t|=\varepsilon$ contributes
$O(\varepsilon^{1/2})\to0$, because there $|S(-bt)|=O(\varepsilon^{-1/2})$ (its nearest pole is at
$|t|=|t_1|=0.399$) while $1/\Gamma^*=O(1)$, $|(e^{b/t}-1)^{-1}|=O(1)$ and $|e^{-ztb}|=O(1)$; and
$\sum|\operatorname{Res}|<\infty$ by (7.16p), so the residue sum converges absolutely. $\square$

*Check* (test D, $z=1$; both rays evaluated by the substitution $u=b/t$ described below — the only quadrature
that resolves them):

| $\delta$ | $\mathcal Z_-^{(b)}(-\frac\pi4+\delta)-\mathcal Z_-^{(b)}(-\frac\pi4-\delta)$ | $-\frac{2\pi i}{\sqrt{2\pi}}\sum_n\operatorname{Res}$ | relative |
|---|---|---|---|
| $0.3$ | $-6.480329533+2.113843287\,i$ | $-6.480335086+2.113840539\,i$ | $9.1\cdot10^{-7}$ |
| $0.1$ | $-6.480329533+2.113843287\,i$ | $-6.480335086+2.113840539\,i$ | $9.1\cdot10^{-7}$ |

The two rows now agree to $10^{-15}$, as they must: $\mathcal Z_-^{(b)}$ is exactly constant on each sub-sector (Lem. 7.33.6), so
the jump cannot depend on $\delta$ at all. The remaining $9\cdot10^{-7}$ is the truncation of the two tails of
$\sum_n\operatorname{Res}$ at $n=6400$ ($\operatorname{Re}\Sigma$ tail $\frac{\zeta(1/2)}{2}\sum_{n>N}n^{-2}$,
$\operatorname{Im}\Sigma$ tail $-\frac\pi2\sum_{n>N}n^{-3/2}$), not an error of (7.16q). Note also that the jump is
*large* — $|{\rm jump}|=6.82$ — while each side is $O(0.1)$ on the upper ray and $O(6.8)$ on the lower: this is the
quantitative content of "$\mathcal Z_-^{(b)}$ is constant on the sub-sector but jumps across its edge".

*A quadrature trap worth recording* (it cost this session two runs and produced a spurious $1.2\cdot10^{-2}$
disagreement that looked stable in $\delta$). The two rays cannot be evaluated the same way, because the Bose
factor behaves oppositely on them. On the **upper** ray $\arg(b/t)=\pi/2-\delta$, so
$\operatorname{Re}(b/t)=|b|\sin\delta/|t|>0$ and
$|(e^{b/t}-1)^{-1}|\sim e^{-|b|\sin\delta/|t|}$: the neighbourhood of $t=0$ — precisely where the poles $t_n$
accumulate — is exponentially suppressed, and a plain $t$-quadrature is accurate to $10^{-15}$. On the **lower** ray
$\arg(b/t)=\pi/2+\delta$, so $\operatorname{Re}(b/t)<0$, $e^{b/t}\to0$ and $(e^{b/t}-1)^{-1}\to-1$: the whole pole
wall of $S(-bt)$ at $t=0$ is exposed to the quadrature, with spacing
$|t_{n+1}|-|t_n|\sim|b|\,|t|^2$ — an unbounded frequency as $t\to0$ — against a summed amplitude that grows only
like $|t|^{-1/2}$. The integral still converges absolutely, but a fixed $t$-quadrature samples the wall at random
phase: it returns $6.3745-2.1375\,i$ for $\mathcal Z_-^{(b)}(-\pi/4-0.1)$ against the true $6.38692-2.13810\,i$, and the error is
stable under $\delta\mapsto\delta/3$ (it moves by $1.3\cdot10^{-4}$), i.e. it masquerades as convergence. The cure is
the substitution $u=b/t$:
$$
\int_0^{\infty e^{i\theta}}g_b\,dt=\int_0^{\infty e^{i(\pi/4-\theta)}}\frac{b}{u^2}\,g_b\!\left(\frac bu\right)du,
$$
which sends $t\to0$ to $u\to\infty$; there $e^{-ztb}=e^{-2\pi iz/u}\to1$, $S(-bt)=S(-2\pi i/u)$, and the integrand is
$O(u^{-2})$ — the obstruction has become decay.

**Corollary 7.33.9 (the split that closes, and when it has two terms).** *For $z>0$ and $c>0$,*
$$
\boxed{\;\mathcal Z_-^{(b)}(z;0)=\frac{1}{\sqrt{2\pi}}\int_0^{c}g_b\,dt
+\frac{1}{\sqrt{2\pi}}\int_{c}^{c-i\infty}g_b\,dt
-\frac{2\pi i}{\sqrt{2\pi}}\!\!\sum_{\operatorname{Re}t_n>c}\!\!\operatorname*{Res}_{t=t_n}g_b,\;}
\tag{7.16r}
$$
*where $\operatorname{Re}t_n=1/(2n\sqrt\pi)$. The vertical leg converges absolutely. The residue sum contains the
positive integers $n<1/(2c\sqrt\pi)$, i.e. exactly $\bigl\lceil1/(2c\sqrt\pi)\bigr\rceil-1$ terms (which equals
$\bigl\lfloor1/(2c\sqrt\pi)\bigr\rfloor$ unless the ratio is an integer, the boundary case $\operatorname{Re}t_n=c$
being excluded by the strict inequality); in particular it is **empty** for every
$c\ge\frac{1}{2\sqrt\pi}=0.2820947918\ldots$, and then (7.16r) is a genuine two-term split — segment plus lower
vertical — with no residue term at all.*

*Proof.* Close the real ray $[c,\infty)$ by the clockwise arc through the fourth quadrant to $\infty e^{-i\pi/2}$
and the vertical leg back to $c$. The closed contour bounds $\{\operatorname{Re}t>c,\ \operatorname{Im}t<0\}$ and is
traversed clockwise, so its integral is $-2\pi i\sum_{\rm inside}\operatorname{Res}$; the arc contributes nothing —
on it $\arg t\in[-\pi/2,0]$, so $\arg t+\pi/4\in[-\pi/4,\pi/4]$ and
$|e^{-ztb}|\le e^{-R|b|/\sqrt2}=e^{-\sqrt\pi R}$, giving $O(R^{3/2}e^{-\sqrt\pi R})\to0$ — the real ray gives
$\int_c^\infty$, and the vertical leg gives $-\int_c^{c-i\infty}$. Hence
$\int_c^\infty=-\frac{1}{\sqrt{2\pi}}\int_c^{c-i\infty}+\dots$ — i.e. (7.16r) after adding $\int_0^c$. All poles have
$\operatorname{Im}t_n<0$ and $\operatorname{Re}t_n=1/(2n\sqrt\pi)$, so "$\operatorname{Re}t_n>c$" selects exactly the
positive integers $n<1/(2c\sqrt\pi)$, i.e. $\lceil1/(2c\sqrt\pi)\rceil-1$ terms. $\square$

*Check* (test E, $z=1$, 25-digit mpmath; the two pieces of (7.16r) computed independently of the residues):

| $c$ | segment | lower vertical | residue terms | $\lvert$sum $-$ $\mathcal Z_-^{(b)}(0)\rvert$ |
|---|---|---|---|---|
| $2$ | $-0.08975632-0.03166127\,i$ | $-0.00365037+0.00740331\,i$ | $0$ | $5.6\cdot10^{-18}$ |
| $1$ | $-0.04726443-0.01487814\,i$ | $-0.04614227-0.00937981\,i$ | $0$ | $6.7\cdot10^{-18}$ |
| $0.3$ | $0.00052619-0.00002846\,i$ | $-0.09393289-0.02422950\,i$ | $0$ | $3.3\cdot10^{-15}$ |
| $0.1$ | $0.00000000+0.00000000\,i$ | $2.05244548-1.32987043\,i$ | $2$ | $2.8\cdot10^{-14}$ |
| $0.01$ | $0$ | $4.93036888-2.06700671\,i$ | $28$ | $1.3\cdot10^{-13}$ |

*Check of the arc itself* (`numerics/ch06_T21_arc.py`, $z=1$, $\delta=0.1$): the fourth-quadrant closing arc of
radius $R$, taken with the $1/\sqrt{2\pi}$ normalisation, gives
$|{\rm Arc}|=1.1\cdot10^{-3},\ 3.7\cdot10^{-5},\ 3.2\cdot10^{-9},\ 1.9\cdot10^{-17},\ 1.1\cdot10^{-32}$ at
$R=3,5,10,20,40$ — a clean $e^{-\sqrt\pi R}$ with a power prefactor, so the arc really contributes nothing to
(7.16r). (The rate is $\sqrt\pi=|b|\cos(\pi/4)$, not $|b|$: the arc's contribution is dominated by the end at
$\arg t=0$, i.e. by the real-axis direction, where the decay is weakest.) The *same* arc continued past $\pi/2$ is
another matter: $|{\rm Arc}|=8.2\cdot10^{2},\ 1.9\cdot10^{6},\ 1.1\cdot10^{13}$ at $R=5,10,20$ — the divergence of
the upper vertical, seen along an arc. That is why (7.16r) needs $c\to c-i\infty$ and not $c+i\infty$.

**Remark 7.33.10 (the question this subsection was written to answer).** *Can $\mathcal Z_-$ be split by Cauchy's theorem
into a segment $0\to c$ plus vertical arms $c\pm i\infty$, giving two terms?* Precisely:

1. **Not as stated.** The pair $c\pm i\infty$ does not exist: the upper arm diverges like $e^{\sqrt\pi y}$
   (Lem. 7.33.6). Only the lower arm $\int_c^{c-i\infty}$ converges, and it does so like $e^{-\sqrt\pi y}$.
2. **$\mathcal Z_-$ is not two integrals.** Its two summands are conjugate (Lem. 7.33.5); the split applies to
   $\int g_b$, and the conjugate halves supply the rest. The count of terms in (7.16m) is not the count of terms a
   split produces.
3. **The split of $\int g_b$ does close**, and (7.16r) is it — but it is *residue-free only for
   $c\ge\frac{1}{2\sqrt\pi}$*. Because the double poles accumulate at $t=0$ ($\operatorname{Re}t_n\to0$), every
   $c>0$ still leaves finitely many of them to its right, and each has to be counted. For $c$ below
   $1/(2\sqrt\pi)$ the split has a third term, and that term is the coverage chain again — the very object the split
   was meant to avoid.
4. **So the answer is: two terms, or three, but "two" only for $c\ge0.2821$.** In that range — which includes
   $c=1$, the natural choice for the $\mathcal F$-comparison of §7.4.6 — the split is exactly two convergent pieces
   and no ladder. That is the strongest form the idea takes, and it is a statement about $\mathcal Z_-$'s *contour*, not
   about its *value*: it does not by itself evaluate $\mathcal Z_-$, and it says nothing about the disputed sum
   $\mathcal F=-(\mathcal Z_-+\mathcal Z_+)$ of Prop. 7.33.1.

*Relation to §7.4.5.* Nothing in this subsection restores the $Y_e$ weights by contour motion: the weights are in
the integrand of $\mathcal Z_-$ from the start, in the factor $1/\Gamma^*(1/(tb))$, and (7.16p) shows them re-emerging
from a residue exactly as §7.4.5 requires. What the crossing and split formulas add is the *price* of moving the
contour: the region swept contains a half-line of double poles, and the toll is the coverage chain.

*Source: this subsection, its lemmas, the residue lemma and the split corollary are the lead session's, 2026-11-01,
written to answer a question about the author's cell `In[17]` (the same cell as (7.16n)). Derivation checked
against three independent quadratures; three implementation errors of the check itself are recorded above because
they are the kind that produce spurious agreement on one side and spurious disagreement on the other: the Bose
factor $-e^x/(1-e^x)=e^x/(e^x-1)\neq1/(e^x-1)$, which differs from the correct value by $e^x$ and fires exactly for
$\arg t<-\pi/4$; the missing $i$ in the circle residue; and the direct $t$-ray quadrature of the lower leg, which
stalls at $2\cdot10^{-3}$ relative on the pole wall of $S(-bt)$ at $t\to0$ (see the check of Prop. 7.33.8).*
Scripts: `numerics/ch06_T21_lib.py` (single source of truth for $g_b$, $S$, $S^{\rm reg}_n$, (7.16p)),
`numerics/ch06_T21_verify.py` (tests A–E; run as `ABC` to skip the split, whose pieces cost the most) and
`numerics/ch06_T21_final.py` (the $u=b/t$ evaluation of both rays, the corrected residue tails and the numbers of
the Prop. 7.33.8 table).*

### 7.4.8 The abscissa of the Bromwich line in (7.16n): $2$ is arbitrary, and how to read the line

The second line of (7.16n) is a Bromwich integral read at a fixed abscissa, and the cell `In[17]` uses $c=2$
without recording why. Write it as a family,
$$
\mathcal Z_+(z;c)=-\sqrt{\frac{\pi}{2}}\int_{(c)}e^{sz}\,\kappa(s)\,\frac{ds}{i},
\qquad
\kappa(s)=\Bigl(S(s)-\frac{\pi}{\sqrt s}\Bigr)\Gamma^*\!\Bigl(\frac1s\Bigr),
\tag{7.16s}
$$
where $\int_{(c)}$ means $\int_{c-i\infty}^{c+i\infty}$ and $dy=ds/i$, so that (7.16n) is the case $c=2$. The
question is whether $2$ may be replaced by any $c$. **It may, for every $c>0$** — and the three qualifications that
make this true also price the $10^{-10}$ of §7.4.6 and give an exact evaluation of the line.

**Lemma 7.33.11 (no singularity in $\operatorname{Re}s>0$; the two pole sets coincide).** *$S(s)$ has simple poles
at $s=-1/n$, $n\ge1$. $\Gamma^*(1/s)$ has simple poles at the same points and no others, and a square-root branch
point at $s=0$; away from $\{0\}\cup\{-1/n\}_{n\ge1}$ both are analytic. Hence $\kappa$ is analytic on the closed
half-plane $\operatorname{Re}s\ge c$ for every $c>0$, and the line of (7.16s) may be moved freely within
$\operatorname{Re}s>0$.*

*Proof.* $S$ is a sum of $n^{-1/2}(1+ns)^{-1}$. In $\Gamma^*(1/s)=\Gamma(1+1/s)e^{1/s}(\sqrt{2\pi}\,(1/s)^{1/2+1/s})^{-1}$
the gamma factor is singular iff $1+1/s\in\{0,-1,-2,\dots\}$, i.e. $s=-1/(k+1)$, $k\ge0$ — the same set; $e^{1/s}$ is
entire away from $0$, and at $s=0$ the power $(1/s)^{1/2+1/s}$ begins with $(1/s)^{1/2}$, a half-power branch.
$\square$

*Remark (why $c>0$ is the natural range, not merely a convenient one).* The coincidence of the two pole sets is the
reason the two halves of the $Y_e$ story live in one function: at $s=-1/n$ the sum $S$ and the Stirling ratio
$\Gamma^*$ diverge together, so $\kappa$ has a *double* pole there — at exactly the point where $Y_e$'s cut sits
(§7.4.5). Pushing the line to $\operatorname{Re}s<0$ therefore buys nothing: it exchanges a convergent integral for
the cut-value bookkeeping that §7.4.5 shows cannot be done by residues.

**Lemma 7.33.12 (the tail, and where the constant goes).** *As $|s|\to\infty$ with $|\arg s|<\pi$,*
$$
\kappa(s)=-\sqrt{\frac{\pi}{2}}+O\bigl(|s|^{-1/2}\bigr),
\tag{7.16t}
$$
*and for $z\in\mathbb R$ the constant term of (7.16s) contributes $\pi^2e^{cz}\delta(z)=\pi^2\delta(z)$: nothing on
$\mathbb R_{>0}$, and independent of $c$.*

*Proof.* $S(s)=\zeta(\tfrac32)s^{-1}+O(s^{-2})$ while $\Gamma^*(1/s)=\frac{s^{1/2}}{\sqrt{2\pi}}(1+O(s^{-1}\ln s))$,
so the $S\,\Gamma^*$ product is $O(|s|^{-1/2})$; the constant comes entirely from the $-\pi s^{-1/2}$ in the bracket,
and $-\pi s^{-1/2}\cdot s^{1/2}/\sqrt{2\pi}=-\sqrt{\pi/2}$. Multiplying by the outer $-\sqrt{\pi/2}$ gives
$\frac{\pi}{2}e^{sz}$, and $\int_{(c)}e^{sz}ds/i=2\pi\delta(z)$ is the Bromwich representation of the delta at $z=0$
for $c>0$. $\square$

So the line integral in (7.16s) is **not absolutely convergent**: with the $\delta$ removed the integrand is
$O(e^{cz}|y|^{-1/2})$, and convergence is Dirichlet's, carried by the phase $e^{izy}$. That is exactly what the
$10^{-10}$ of §7.4.6 is made of, and the two propositions below price it and remove it.

**Lemma 7.33.13 (the value does not depend on $c$).** *For $z>0$, $\mathcal Z_+(z;c)$ is independent of the abscissa
$c\in(0,\infty)$. At finite truncation the difference between two abscissae is*
$$
\mathcal Z_+^{(Y)}(z;c')-\mathcal Z_+^{(Y)}(z;c)
=-\frac{\pi\sin(Yz)}{z}\bigl(e^{c'z}-e^{cz}\bigr)
+O\bigl((c'-c)\,e^{c'z}Y^{-1/2}\bigr),
$$
*which is (7.16u) written twice and vanishes only in the Abel limit.*

*Proof.* The rectangle with vertical sides at $c,c'$ and horizontal sides at $\pm iY$ contains no singularity
(Lemma 7.33.11), so its contour integral vanishes; hence the two truncated lines differ by minus the two horizontal
legs. For the constant part the legs give $-\frac{\pi}{2}\cdot2\cos(Yz)\int_c^{c'}e^{\sigma z}d\sigma$, i.e. the
displayed sine term via (7.16u); for the $\kappa_1$ part, $\kappa_1\to0$ uniformly in $|\arg s|<\pi$ and
$|\kappa_1|=O(c^{-1/2})$, so dominated convergence sends both legs to $0$ as $Y\to\infty$, leaving the difference of
the two delta terms — and $\int_{(c)}e^{sz}ds/i=2\pi\delta(z)$ is the same for every $c>0$. $\square$

**Proposition 7.33.14 (what a truncated line computes).** *Let
$\mathcal Z_+^{(Y)}(z;c)=-\sqrt{\pi/2}\int_{c-iY}^{c+iY}e^{sz}\kappa(s)\,ds/i$. Then for $z\ne0$*
$$
\mathcal Z_+(z;c)-\mathcal Z_+^{(Y)}(z;c)=-\frac{\pi\,e^{cz}\sin(Yz)}{z}+O\bigl(e^{cz}Y^{-1/2}\bigr),
\tag{7.16u}
$$
*so the truncation error does not decay in $Y$, and it is amplified by $e^{cz}$: among the admissible abscissae,
$c=2$ is the worst, not the best.*

*Proof.* The constant part of the truncated integral is $-\sqrt{\pi/2}\cdot(-\sqrt{\pi/2})\int_{-Y}^{Y}e^{(c+iy)z}dy
=\frac{\pi e^{cz}\sin(Yz)}{z}$, which the true value does not contain (Lemma 7.33.12); the
$O(Y^{-1/2})$ correction is the Dirichlet remainder of $\int_{-Y}^{Y}e^{izy}\kappa_1(c+iy)\,dy$, whose leading term
$C_{1/2,0}s^{-1/2}$ is the worst case. $\square$

Measured ($z=1$, $\mathcal Z_+=0.4247867959902$, `numerics/ch06_T12_naive.py`):

| $c$ | $\pi e^{cz}/z$ | $\mathcal Z_+^{(25)}$ | err. | $-\pi e^{c z}\sin(Y z)/z$ | $\mathcal Z_+^{(100)}$ | err. | $\mathcal Z_+^{(400)}$ | err. |
|---|---|---|---|---|---|---|---|---|
| $2$ | $23.21$ | $-2.81790$ | $+3.243$ | $+3.072$ | $-10.6073$ | $+11.03$ | $-18.9971$ | $+19.42$ |
| $1$ | $8.540$ | $-0.766436$ | $+1.191$ | $+1.130$ | $-3.63238$ | $+4.057$ | $-6.72029$ | $+7.145$ |

The error tracks the predicted sine law ($+3.243$ vs $+3.072$, $+11.03$ vs $+11.75$, $+19.42$ vs $+19.75$) and does
**not** shrink with $Y$; the excess over the prediction is the $O(e^{cz}Y^{-1/2})$ Dirichlet term, of order one at
$Y=400$. Halving $c$ divides the whole error by $e^{z}\approx2.7$. Nothing in the *value* depends on $c$; only the
error of a truncated line does, and in the wrong direction. In particular $O(e^{cz}Y^{-1/2})=10^{-10}$ at $c=2$ would
need $Y\sim10^{22}$, so the author's $10^{-10}$ cannot be a truncation effect at any moderate $Y$: it is evidence
that their rule *summed* the oscillation — an Abel/Cesàro average, which does converge — and not that the line
converges. Presumably that is also why the abscissa looked harmless.

**Proposition 7.33.15 (exact evaluation: push the constant into the delta, then use the log-power Bromwich image).**
*Split $\kappa_1:=\kappa+\sqrt{\pi/2}$, which has no constant term by (7.16t), expand it in the convergent (for
$|s|>1$) double series in $s^{-p}(\ln s)^j$ with $p\in\frac12\mathbb Z_{\ge0}$, $j\ge0$, and integrate each monomial
exactly: for $z>0$, $p>0$, $0<c$,*
$$
\frac{1}{2\pi i}\int_{(c)}s^{-p}(\ln s)^{j}e^{sz}\,ds=(-1)^{j}\frac{d^{j}}{dp^{j}}\left[\frac{z^{p-1}}{\Gamma(p)}\right],
\tag{7.16v}
$$
*and then*
$$
\begin{aligned}
\kappa_1(s)&=\frac{\zeta(\frac32)}{\sqrt{2\pi}}\,s^{-1/2}-\sqrt{\frac{\pi}{2}}\,\frac{\ln s}{s}
-\sqrt{\frac{\pi}{2}}\,\frac{1-\gamma}{s}+O\bigl(s^{-3/2}\ln s\bigr),\\
\mathcal Z_+(z;c)&=-\sqrt{\frac{\pi}{2}}\left[2\pi\!\!\sum_{p+j\le D}\!\!C_{p,j}\,G_{p,j}(z)
+\frac1i\int_{(c)}e^{sz}R_D(s)\,ds\right],\qquad
G_{p,j}(z):=(-1)^{j}\frac{d^{j}}{dp^{j}}\left[\frac{z^{p-1}}{\Gamma(p)}\right],
\end{aligned}
\tag{7.16w}
$$
*where $R_D=\kappa_1-\sum_{p+j\le D}C_{p,j}s^{-p}(\ln s)^{j}=O\bigl(|s|^{-D-1/2}\ln^{D}|s|\bigr)$ is absolutely
integrable on the line, so the last term is an ordinary integral over a short segment $[c-iY_0,c+iY_0]$.*

*Proof of (7.16v).* The standard Bromwich image $\frac{1}{2\pi i}\int_{(c)}e^{sz}s^{-\nu}ds=z^{\nu-1}/\Gamma(\nu)$,
valid for $z>0$, $\nu>0$ (conditionally convergent for $\nu<1$), differentiated $j$ times in $\nu$; at $\nu=0$ both
sides vanish, $1/\Gamma(0)=0$, which is the statement that a constant is a pure delta. *Proof of the expansion.* From
$\Gamma^*(1/s)=s^{1/2}e^{(\ln s)/s}\Gamma(1+1/s)e^{1/s}/\sqrt{2\pi}$ and
$e^{(\ln s)/s}\Gamma(1+1/s)e^{1/s}=1+(\ln s)/s+(1-\gamma)/s+O(s^{-2}\ln s)$, the $-\pi s^{-1/2}$ part gives
$-\sqrt{\pi/2}\,[1+(\ln s)/s+(1-\gamma)/s]+O(s^{-3/2}\ln s)$; adding $\sqrt{\pi/2}$ kills the constant, and
$S\,\Gamma^*=\zeta(\tfrac32)s^{-1}\cdot s^{1/2}/\sqrt{2\pi}$ supplies the $s^{-1/2}$ term. All coefficients
$C_{p,j}$ are generated from these closed forms — none is fitted. $\square$

Checks. The series reproduces $\kappa_1$ to $1.6\cdot10^{-10}$ at $|s|=200$ and to $1.6\cdot10^{-9}$ at $Y_0=8$;
$C_{0,0}=0$ to $10^{-27}$, $C_{1/2,0}=1.0421870=\zeta(\tfrac32)/\sqrt{2\pi}$, $C_{1,1}=-1.2533141=-\sqrt{\pi/2}$,
$C_{1,0}=-0.5298816=-\sqrt{\pi/2}(1-\gamma)$, all matching (7.16w); at $s=1000$ the three-term form gives
$0.02376938$ against $\kappa_1=0.02396005$, a difference of $1.9\cdot10^{-4}$ where the next order
$|s|^{-3/2}\ln|s|$ is $2\cdot10^{-4}$. With $D=16$ the remainder is $1.6\cdot10^{-9}$ at $Y_0=8$ and
$\approx3\cdot10^{-10}$ at $Y_0=12$, so the short segment carries $<10^{-9}$.

**Remark 7.33.16 (which truncation to use, and what the cheap shortcut is worth).** *The double series of
(7.16w) always has $j\le p+\tfrac12$: the logarithms enter only through
$e^{(\ln s)/s}=\sum_k(\ln s)^k/(k!\,s^k)$, and $S$, $\Gamma(1+1/s)$, $e^{1/s}$ bring none. The cut $p+j\le D$
used above therefore stops the $1/s$ power at $p\approx D/2$, and $R_D$ decays like a power of $D/2$ rather than
of $D$: measured at $c=2$ (`ch06_T12_diag.py`, `ch06_T12_pcut.py`),*

| $y$ | $2$ | $3$ | $5$ | $10$ | $20$ | $40$ |
|---|---|---|---|---|---|---|
| $\lvert R_8\rvert$, $p+j\le8$ (40 terms) | $2.6\cdot10^{-3}$ | $1.8\cdot10^{-3}$ | $8.7\cdot10^{-4}$ | $2.1\cdot10^{-4}$ | $3.5\cdot10^{-5}$ | $4.7\cdot10^{-6}$ |
| $\lvert R_8\rvert$, $p\le8$ (72 terms) | $5.9\cdot10^{-5}$ | $8.3\cdot10^{-6}$ | $4.7\cdot10^{-7}$ | $1.0\cdot10^{-8}$ | $1.5\cdot10^{-10}$ | $1.8\cdot10^{-12}$ |
| $\lvert R_{14}\rvert$, $p+j\le14$ | — | $7.4\cdot10^{-7}$ | $2.2\cdot10^{-7}$ | $1.8\cdot10^{-8}$ | $7.5\cdot10^{-10}$ | — |

*Cutting by the power alone is what a plain `Series` in $t=1/s$ returns, costs no more terms, and restores the
bound of (7.16w). With $D=10$ (120 monomials, $j\le10$) and $Y_0=40$ the same recipe gives*
$$
\mathcal Z_+(1;3)=0.424786795987958,\qquad \mathcal Z_+(1;2)=0.424786795988126,\qquad \mathcal Z_+(1;1)=0.424786795987872,
$$
*i.e. $\le2.1\cdot10^{-12}$ from the table below, and the three abscissae agree to $2.5\cdot10^{-13}$ — the
$c$-independence of Lemma 7.33.13 at the level of the truncation itself, not of the quadrature. With $D=8$ and
$Y_0=30$ the same recipe gives $0.4247867959768$, $1.3\cdot10^{-11}$ below the table: that, and nothing else, is
what the short segment costs at that $D$. At $z=\tfrac32$ and $z=2$ ($c=2$, $D=10$, $Y_0=40$) it gives
$0.084202061432616$ and $-0.010337348970255$, within $6.6\cdot10^{-13}$ and $2.1\cdot10^{-12}$ of the table.*

*Below $c=1$ this particular implementation loses digits — $4.6\cdot10^{-10}$ at $c=\tfrac12$ and
$6.1\cdot10^{-8}$ at $c=0.3$ — because $S$ is then evaluated by Euler–Maclaurin ($\sim10^{-12}$ in $S$, so
$\sim10^{-12}$ in $R_D$) and the truncated model is far from $\kappa_1$ on the stretch $|s|<1$, where the
numerical and the exact parts cancel. That is a property of the implementation, not of (7.16w), whose identity
holds for every $c>0$ (Lemma 7.33.11); the abscissae worth quoting are $c\ge1$.*

*The cheap shortcut is worth much less than it looks: keeping only the two leading subtracted terms — the
constant (a delta, (7.16t)) and $C_{1/2,0}s^{-1/2}$, whose full-line image is $-\sqrt{\pi}\,\zeta(\tfrac32)z^{-1/2}$
— and truncating the integral of the remainder at $Y$, converges like $Y^{-1/2}\ln Y$, **not** like $Y^{-1}$: the
$s^{-3/2}\ln s$ term of (7.16w), not the $s^{-1}$ one, dominates that tail. Measured at $z=1$
(`ch06_T12_simple_check.py`, and the same numbers from Mathematica's `"DoubleExponential"`): $0.4448$ at $Y=10^4$
for $c=2$ and $0.4321$ for $c=1$, i.e. two correct digits — against the three a $Y^{-1}$ rate would give at that
$Y$. The bookkeeping of (7.16w) is what buys the other ten.*

*Scripts: `numerics/ch06_T12_snippet.wl` — a self-contained Wolfram implementation of (7.16v)–(7.16w)
(`Sfun`, `kap1`, `img`, `modelRules`, `T3[z,c,D,Y0]`), in which the images are
$N\bigl[d^j/dp^j\bigl(z^{p-1}/\Gamma(p)\bigr)\bigr]$; that route agrees with `InverseLaplaceTransform` to
$10^{-16}$ for $j\le5$ (`ch06_T12_img.wl`). `ch06_T12_pcut.py` is the same scheme with the $p\le D$ cut in the
algebraic realisation and agrees with it to $4\cdot10^{-11}$ at $D=8$; the two differ there only because the
Python enumeration stops at $p=\tfrac{15}{2}$. `ch06_T12_diag.py` produces the remainder columns above and
`ch06_T12_simple_check.py` the $Y$-truncated shortcut.*

**The value, and the identity re-checked without the notebook's quadrature** ($D=16$; the fourth column is the
value $\mathcal Z_+$ must have if (7.16n) holds):

| $z$ | $\mathcal Z_+(z;2)$ | $\mathcal Z_+(z;1)$ | $\varphi(z):=-\mathcal F(z)-\mathcal Z_-(z)$ | $\varphi-\mathcal Z_+(z;1)$ |
|---|---|---|---|---|
| $1$ | $0.42478679599018$ | $0.42478679598905$ | $0.42478679598875$ | $-3.0\cdot10^{-13}$ |
| $\tfrac32$ | $0.084202061433278$ | $0.084202061433125$ | $0.084202061433594$ | $+4.7\cdot10^{-13}$ |
| $2$ | $-0.010337348972368$ | $-0.010337348967847$ | $-0.010337348966554$ | $+1.3\cdot10^{-12}$ |

All six entries use the same $Y_0=12$ and $D=16$. Three things are settled by this table. (i) **The abscissa is
free**: the two columns agree to $1.1\cdot10^{-12}$, $1.5\cdot10^{-13}$, $4.5\cdot10^{-12}$ at $z=1,\tfrac32,2$ —
that is, to the quadrature error, with no systematic trend in $c$ (Lemma 7.33.13). The $c$-dependence that *does*
grow like $e^{cz}$ is the one of a *truncated* line, (7.16u); the exact scheme has already removed it, which is why
nothing of it survives here. (ii) **The identity of (7.16n) is confirmed independently of the notebook's
`NIntegrate`**, with the constant tail subtracted exactly: the residual is $3.0\cdot10^{-13}$, $4.7\cdot10^{-13}$,
$1.3\cdot10^{-12}$ on the $c=1$ column ($\le5.8\cdot10^{-12}$ on the $c=2$ one), i.e. at the level of the scheme's
own remaining quadrature. The notebook reports $2.7\cdot10^{-10}$, $2.0\cdot10^{-11}$, $4.0\cdot10^{-12}$ at the same
three points, so this is a genuine improvement, and it no longer rests on any stated quadrature. The one caveat is
the input, not the scheme: the author's $\mathcal Z_-=-0.1868133887667889$ and this chapter's $-0.1868133887814$ differ by
$1.5\cdot10^{-11}$, so $\varphi$ inherits that if the author's value is used. (iii) **The caveat of §7.4.6 is right
about the mechanism and wrong about the size**: the non-decay is real, the constant is a delta and harmless on
$\mathbb R_{>0}$, but the $O(1/Y)$ it leaves behind is not
"the $10^{-10}$ of the oscillatory quadrature" in the abstract — it is $-\pi e^{cz}\sin(Yz)/z$ with amplitude
$23.2$ at $c=2$ versus $8.54$ at $c=1$. A working abscissa should be as small as conditioning allows.

*What this does not settle.* Nothing here distinguishes (7.16m) from (7.16n), and nothing here evaluates $\mathcal Z_-$;
the deferred ladder test $i\le15$ is still the decisive one (§7.4.6, diagnosis). What it does supply is a
transcription-free route to $\mathcal Z_+$: the recipe (7.16v)–(7.16w) needs neither $Y\to\infty$ nor a stated
`NIntegrate`, only a finite segment, and it therefore replaces the numbers of (7.16n) by ones that can be re-derived
from the formula alone.

*Source: this subsection is the lead session's, 2026-11-01, written to answer a question about the abscissa $2$ in
the author's cell `In[17]` (the same cell as (7.16n)). New numbering; no earlier equation is displaced.
Scripts: `numerics/ch06_T12_abscissa.py` (the log-series algebra, `build_series`/`eval_series`/`kappa1`, the
Bromwich image `Gbr`, and `T3`/`T3_naive`; $D$ is set by `TDMAX`), `numerics/ch06_T12_table.py` (the $\mathcal Z_+(c,z)$
table, `TDMAX`/`TZS`/`TCS`/`TY0`), `numerics/ch06_T12_naive.py` (Prop. 7.33.14's table),
`numerics/ch06_T12_tail.py` (the measured tail of Lemma 7.33.12: $|g|\to\sqrt{\pi/2}\,e^{cz}$ at $y=10^6$). The
mid-segment of $\int_{(c)}$ is integrated with a geometric subdivision at $y\sim c$ (the phase $p\,y/c$ of
$s^{-p}$ turns fastest there); quadrature without it stalls at $10^{-6}$.*
*Independent check of the $\mathcal F$ column above: Definition 8.1 evaluated by panel Gauss–Legendre and by
trapezoid to $x_{\max}=200$–$400$ gives $\mathcal F(1)=-0.237973407207$, $\mathcal F(\tfrac32)=-0.015037523464$,
$\mathcal F(2)=0.024948495414$, stable to $10^{-12}$ (`numerics/ch06_T12_Fcheck.py`). The stale "T21ref" anchors in
`numerics/m20_t3_data.json` / `m20_consolidate.py` carry $F(1)=-0.237952827542$, off by $2.06\cdot10^{-5}$; they
must not be quoted, and the values used above are the Definition 8.1 ones.*

### 7.4.9 Two convergent rewrites of the coverage skeleton: the Hankel $1/\Gamma$ keyhole, and the inverse-function read

This subsection records two *new* representations of the $i\ge0$ coverage skeleton of Lemma 7.29, both
produced and numerically verified in the session of 2026-11-12 (notebook `MainScripts/7_Coverage.nb`,
cells 3-4, 20-26, 42-44, 47-49, 54-57). They add no new value to the ladder - Lemma 7.29 (7.16b) already
fixes that - but they replace the two *divergent* ingredients of the formal identity (7.11) by *convergent*
ones: the $1/\Gamma$ factor by its Hankel keyhole, and the $\zeta$-series by an inverse-function (generating)
integral. Both are verified to machine precision; neither changes the resummed value $\pi-\sqrt z\,S(z)$.

**Lemma 7.33.17 (Hankel keyhole for the ladder monomial $z^s/\Gamma(s)$).** *For every $s\in\mathbb C$ and
$z>0$,*
$$
\boxed{\;\frac{z^{s}}{\Gamma(s)}
=\frac{z\,\sin(\pi s)}{\pi}\int_1^\infty e^{-zt}t^{-s}\,dt
+\frac{z}{\pi}\int_0^\pi e^{z\cos\phi}\cos\!\big((1-s)\phi+z\sin\phi\big)\,d\phi\;,}
\tag{7.16x}
$$
*where the first term is the two lips of the Hankel loop along $(-\infty,-1]$ (net discontinuity
$2i\sin\pi s$) and the second the closing unit circle. For the quarter-integer points $s=\tfrac14-\tfrac k2$
($k\in\mathbb Z$) the phase is $\sin(\pi s)=(-1)^{\lfloor k/2\rfloor+k}/\sqrt2$.*

*Proof.* Hankel's loop (DLMF 5.9.2), $\Gamma(s)^{-1}=\tfrac1{2\pi i}\int_{-\infty}^{(0+)}e^t t^{-s}dt$ with
the cut on $\mathbb R_{\le0}$, scaled $t\to zt$. Deform into the two rays $(-\infty,-1]$ (upper lip
$t^{-s}=r^{-s}e^{-i\pi s}$, lower lip $r^{-s}e^{+i\pi s}$, $dt=-dr$, $e^{zt}=e^{-zr}$; net discontinuity
$2i\sin(\pi s)$) plus the unit circle $t=e^{i\phi}$ closing through $t=1$
($t^{-s}dt=i\,e^{i(1-s)\phi}d\phi$, twice the real part over $[0,\pi]$). $\square$

Unlike the single-reflection integral $\frac{z\sin(\pi s)}{\pi}\int_0^\infty e^{-zt}t^{-s}dt$ (valid for
$\operatorname{Re}s<1$), the two-term form (7.16x) converges for **every** complex $s$ - in particular for the
$5/4+k/2$ family with $\operatorname{Re}s>1$. For $\operatorname{Re}s<1$ the circle term equals
$\frac{z\sin(\pi s)}{\pi}\int_0^1 e^{-zt}t^{-s}dt$, collapsing (7.16x) onto the reflection formula.

*Verification.* $s=1/4-k/2$, $5/4-k/2$, $5/4+k/2$ for $k=0..5$, $z=1,2,3$: the two members of (7.16x)
reproduce $z^s/\Gamma(s)$ to $<2.5\cdot10^{-14}$ relative (to $<5\cdot10^{-24}$ at WorkingPrecision 30).
The notebook's printed phase $(-1)^{\lfloor k/2\rfloor}$ (cell 23) is **short a factor $(-1)^k$** and fails at
order 1 for odd $k$; the cell-42 Gaussian–Fresnel form (prefactor $e^z z/\pi$, *not* $2e^z z/\pi$) is already
correct. *Source: scripts `numerics/ch07_keyhole_odd_k_{test,verify,table}.wl`.*

This is the same keyhole geometry as §7.4.5 (Lem. 7.30/7.30.1), now acting on the *monomial*
$z^s/\Gamma(s)$ rather than on $s^i\Gamma^*(1/s)$. The cut term $\int_1^\infty e^{-zt}t^{-s}dt$ and, after the
$t\mapsto1/t$ flip $\int_1^\infty e^{-tz}t^{-s}dt=\int_0^1 e^{-z/t}t^{s-2}dt$, are the two convergent halves
whose $e^{-zt}$ / $e^{-z/t}$ pair is the formal (and, per WP4, non-fused) skeleton behind (7.11).

**Proposition 7.33.18 (generating-integral / inverse-function read of Lemma 7.29).** *Let
$F_1(t)=\sum_{i\ge0}\frac{\zeta(\frac12-i)(-1)^{1+i}}{\Gamma(\frac32+i)}\,t^{\frac12+i}$ and let
$F_1^{(-1)}$ be its (formal) compositional inverse. Then the Borel sum of the $i\ge0$ block of (7.11) is*
$$
\boxed{\;\sum_{i\ge0}\zeta\!\left(\tfrac12-i\right)z^{\tfrac12+i}(-1)^{1+i}\;\Big|_{\text{Borel}}
\;=\;\int_0^\pi e^{-F_1^{(-1)}[t]/z}\,dt
\;=\;\pi-\sqrt z\,S(z)
\;=\;-\sqrt z\Big(S(z)-\tfrac{\pi}{\sqrt z}\Big)\;,}
\tag{7.16y}
$$
*where the first equal sign is the substitution $t=F_1(u)$ followed by integration by parts, and the ceiling
$\pi$ (not $\infty$) is forced by $F_1[\infty]=\pi$.* The Lagrange inverse is explicit and exact:
$$
F_1^{(-1)}[t]=\frac{\pi}{4\zeta(\tfrac12)^2}t^2+\frac{\pi^2\zeta(-\tfrac12)}{12\,\zeta(\tfrac12)^5}t^4
+\frac{\left(35\pi^3\zeta(-\tfrac12)^2-6\pi^3\zeta(-\tfrac32)\zeta(\tfrac12)\right)}{720\,\zeta(\tfrac12)^8}t^6+O(t^8),
\tag{7.16z}
$$
with the coefficient identification $A_i=\zeta(\tfrac12-i)(-1)^{1+i}/\Gamma(\tfrac32+i)$.

*Sketch of proof.* $F_1$ has radius $2\pi$ and its Borel sum is bounded above by $\pi$ (monotone,
$F_1[\infty]=\pi$), so $F_1^{(-1)}$ has a simple pole at $t=\pi$ and the formal $\int_0^\infty$ of the
notebook must be read as $\int_0^\pi$; then
$\int_0^\pi e^{-F_1^{(-1)}[t]/z}dt=\int_0^\infty e^{-u/z}F_1'(u)\,du$, and term-by-term the Mellin identity
$\int_0^\infty e^{-u/z}u^{\frac12+i}du=z^{\frac12+i}\Gamma(\tfrac32+i)$ recovers the series; the value
$\pi-\sqrt z\,S(z)$ is Lemma 7.29 (7.16b) multiplied by $-\sqrt z$ (which is exactly the
$\sum_i\zeta(\tfrac12-i)(-z)^i=S(z)-\pi/\sqrt z$ of (7.16b)). $\square$

*Verification.* Three independent resummations of the left side (polylog integral (8E.3), Hurwitz–Borel
(8E.2), $k$-sum + Hurwitz tail) agree to $10^{-12}$–$10^{-15}$; the substitution route gives
$\int_0^\pi e^{-F_1^{(-1)}[t]/z}dt$ equal to $\pi-\sqrt z\,S(z)$ to $3\cdot10^{-15}$ at $z=1$ (Lagrange
order-12 converges to it as the order grows). *Source: scripts
`numerics/chCOV_generating_integral*.py`.*

**Remark 7.33.19 (the quarter-power ladder; the notebook's cell 6/7/8 are mis-printed).** The same mechanism
with $\alpha=-\frac14$, i.e. the $t\leftrightarrow1/t$ flip of the cut term, gives the *negative-power* twin of
(7.16y). The fixed rule is $\beta=\alpha$: if $F(t)=\sum_i C_i t^{\alpha+i/2}$ then
$\int_0^\infty e^{-F^{-1}(t)/z}dt=\sum_i C_i\Gamma(\alpha+\tfrac i2+1)z^{\alpha+i/2}$. For
$F_2(t)=\sum_{i\ge1}\frac{\zeta(\frac12-i)(-1)^{1+i}}{\Gamma(\frac34+\frac i2)}t^{-\frac14+\frac i2}$ (index from
$i=1$, since the $i=0$ term $t^{-1/4}$ is singular at the origin) this gives
$$
\sum_{i\ge1}\zeta\!\left(\tfrac12-i\right)(-1)^{1+i}z^{-\frac14+\frac i2}
=\int_0^\infty e^{-F_2^{(-1)}[t]/z}dt,
\tag{7.16aa}
$$
in the *monotone* normalisation $T=-F_2$, whose Lagrange inverse is
$T^{-1}(y)=\frac{\Gamma(\frac54)^4}{\zeta(-\frac12)^4}y^4+\frac{4\zeta(-\frac32)\Gamma(\frac54)^7}{\Gamma(\frac74)\zeta(-\frac12)^7}y^6+\cdots$. The
notebook's cells 6/7 mis-print the exponent as $z^{3/4+i/2}$ (one unit off, since $\tfrac34=\tfrac14+1$) and
cell 8's `TInv` is the inverse of a *half-power* series (leading $y^2$), not of the quarter-power $T$ (leading
$y^4$); verified $T[T_{\rm inv8}(0.5)]=0.2755\neq0.5$. The convergent realization of (7.16aa) is
*not* a single $\int_0^\infty$ but the keyhole (7.16x): the cut on $[1,\infty)$ (or $[0,1]$ after the flip)
**plus** the small-circle term $\frac z\pi\int_0^\pi e^{z\cos\phi}\cos[(\tfrac34+\tfrac k2)\phi+z\sin\phi]d\phi$.
*Source: script `numerics/cov_f2_recon.wl` (parts A–D to
$10^{-16}$).*

The attempt to *fuse* the two sides of (7.16x) into one integral by summing over $z=x\pi j^2$ and rotating
$z\mapsto iz$ is a theta **lift**, not a new object: it inserts the multiplier $\zeta(2s)$ (a zero at
$s=\rho/2$, hence no $z^{-\rho/2}$ term), and the $t\leftrightarrow1/t$ flip plus the Stokes line at
$\arg z=\pm\pi/2$ keep the halves on a piecewise, non-analytic inverse. The genuinely zeta-bearing twin would be
the Möbius lift $\sum_j\mu(j)\,G(x\pi j^2)$ with $1/\zeta(2s)$; see
[§14.J](14_Open_Problems.md#14j-the-möbius-lift-as-the-zeta-bearing-unification-of-the-coverage-skeleton).


---

## 7.5 $Y_e$ cancellation in $\mathcal F$: the function $\widetilde{\mathcal F}$ and the zeros

In (7.6) the only non-classical ingredient is the factor $1/\Gamma^*(n)=Y_e(-1/n)$. Removing it (the
**$Y_e$ cancellation**, $Y_e(-1/n)\to1$) defines
$$
\boxed{\widetilde{\mathcal F}(z):=c\Big[\sum_{n\ge1}\frac{e^{-z/n}}{n^{3/2}}-\int_0^\infty\frac{e^{-z/t}}{t^{3/2}}dt\Big]
=c\Big[\sum_{n\ge1}\frac{e^{-z/n}}{n^{3/2}}-\sqrt{\frac\pi z}\Big].}
\tag{7.14}
$$

**Theorem 7.16 (Poisson form of $\widetilde{\mathcal F}$).** For $z>0$,
$$
\boxed{\widetilde{\mathcal F}(z)=2c\sqrt{\frac\pi z}\sum_{m\ge1}e^{-2\sqrt{\pi mz}}\cos\big(2\sqrt{\pi mz}\big).}
\tag{7.15}
$$

*Proof.* Apply Poisson summation to $h(x)=x^{-3/2}e^{-z/x}$ on $x>0$, using $h(0^+)=0$ and
$$\int_0^\infty x^{-3/2}e^{-z/x}e^{2\pi imx}dx=\sqrt{\pi/z}\;e^{-2\sqrt{-2\pi imz}},\qquad \sqrt{-2\pi imz}=\sqrt{\pi mz}\,(1-i).\qquad\square$$

Check:

| $z$ | (7.14) | (7.15), $m\le200$ |
|---|---|---|
| 0.5 | $-1.747030478657345$ | $-1.747030478657355$ |
| 1.5 | $-0.029471855546148$ | $-0.029471855546148$ |
| 3 | $0.0161501944089950$ | $0.0161501944089950$ |
| 5 | $-1.436690170166\cdot10^{-4}$ | $-1.436690170166\cdot10^{-4}$ |

**Theorem 7.17 (Mellin transform — the critical line is inside the strip).** For $\tfrac12<\operatorname{Re}s<\tfrac32$,
$$
\boxed{\int_0^\infty z^{s-1}\,\widetilde{\mathcal F}(z)\,dz=c\,\Gamma(s)\,\zeta\!\left(\tfrac32-s\right).}
\tag{7.16}
$$
In particular, at $s=1-it$,
$$\zeta\!\left(\tfrac12+it\right)=\frac{1}{c\,\Gamma(1-it)}\int_0^\infty z^{-it}\,\widetilde{\mathcal F}(z)\,dz .$$

*Proof.* The integral converges because $\widetilde{\mathcal F}=O(z^{-1/2})$ at $0$ and $O(e^{-2\sqrt{\pi z}})$ at
$\infty$. For $\operatorname{Re}s<\tfrac12$ the sum alone has transform $\Gamma(s)\zeta(\tfrac32-s)$. Subtracting
$\sqrt{\pi/z}$ continues it across the pole at $s=\tfrac12$ (the standard "sum minus integral" continuation).
$\square$

Check (machine precision, $\widetilde{\mathcal F}$ from (7.14) for $z<3$ and (7.15) for $z\ge3$):

| $s$ | $\int z^{s-1}\widetilde{\mathcal F}$ | $c\Gamma(s)\zeta(\frac32-s)$ |
|---|---|---|
| 1 | $-5.750003471$ | $-5.750003474$ |
| 0.8 | $-12.73624646$ | $-12.73624646$ |
| $1-5i$ | $-0.0059325441+0.0022078537i$ | $-0.0059325441+0.0022078537i$ |
| $1-14.134725i$ | $\approx4\cdot10^{-16}$ | $0$ |

**Remark (what this is).** (7.15) and (7.16) together are a Lipschitz/Poisson form of the functional equation.
The Mellin transform of (7.15) gives $\Gamma(2s-1)\zeta(s-\tfrac12)$ up to elementary factors, and its equality
with (7.16) is $\zeta(\tfrac32-s)\leftrightarrow\zeta(s-\tfrac12)$. So $\widetilde{\mathcal F}$ is a classical
object, and its Mellin moments vanish exactly at the zeros of $\zeta$. This is a reformulation, not a new
criterion.

**Theorem 7.18 (zeros of $\mathcal F$: the constant is $-\frac1{12}$).** Expand
$1/\Gamma^*(n)=1-\frac1{12n}+O(n^{-2})$ in (7.6). Write
$\widetilde{\mathcal F}_a(z):=c[\sum n^{-a}e^{-z/n}-\int_0^\infty t^{-a}e^{-z/t}dt]$. Then
$$\mathcal F=\widetilde{\mathcal F}_{3/2}-\tfrac1{12}\widetilde{\mathcal F}_{5/2}+\dots$$
Poisson summation with $\int_0^\infty x^{-a}e^{-z/x-bx}dx=2(b/z)^{(a-1)/2}K_{a-1}(2\sqrt{bz})$ gives
$$
\mathcal F(z)=2c\sqrt{\frac\pi z}\,\operatorname{Re}\Big[e^{-2\sqrt{\pi z}(1-i)}\Big(1-\frac{\sqrt{2\pi}\,e^{-i\pi/4}}{12\sqrt z}+O(z^{-1})\Big)\Big]+O\big(e^{-2\sqrt{2\pi z}}\big).
$$
Put $\theta=2\sqrt{\pi z}$ and $\varepsilon=\sqrt{2\pi}e^{-i\pi/4}/(12\sqrt z)$. The zero condition
$\operatorname{Re}[e^{i\theta}(1-\varepsilon)]=0$ near $\theta_n=(n+\tfrac12)\pi$ gives
$\delta\theta=-|\varepsilon|/\sqrt2=-\sqrt\pi/(12\sqrt z)$. Since $\delta\theta=\sqrt\pi\,\delta z/\sqrt z$, this
means $\delta z=-\tfrac1{12}$:
$$
\boxed{z_n=\frac\pi4\Big(n+\frac12\Big)^2-\frac1{12}+O\!\left(\frac1n\right).}
$$

*Check.* The zeros of $\widetilde{\mathcal F}$ (without $\Gamma^*$) are
$1.6683, 4.9160, 9.6388, 15.9070, 23.7567, 33.1825, 44.1787, 56.7451$. These are the model values
$\frac\pi4(n+\frac12)^2$ up to the $m\ge2$ Poisson terms. The zeros of $\mathcal F$ differ from them by
$$-0.0695,\ -0.0780,\ -0.0806,\ -0.0817,\ -0.0823,\ -0.0826,\ -0.0828,\ -0.0829\ \to\ -\tfrac1{12}=-0.08333 .$$
This explains the numerically fitted constant $c=-0.0831$ of
[Corollary 8.4.2](08_Product_Formula_F.md#84-large-z-asymptotics-zeros-and-the-envelope): it is the first
Stirling coefficient of $\Gamma^*$, i.e. $-C[2]=-\frac1{12}$.

**Interpretation.**
- The zeros of $\mathcal F$ in $z$ are the zeros of the $m=1$ Poisson wave $e^{-2\sqrt{\pi z}}\cos2\sqrt{\pi z}$.
  Each Stirling coefficient of $\Gamma^*$ adds a computable phase correction.
- They are not related to the zeros of $\zeta$. Those appear only on the Mellin side (7.16), as zeros of the
  moments $\int z^{-it}\widetilde{\mathcal F}$.
- For $\mathcal F$ itself the Mellin transform is
  $\pi^2\Gamma(s)E(s)\sim\frac{\pi^2}{\sqrt{2\pi}}\Gamma(s)\sum_k\gamma_k\,\zeta(\tfrac32+k-s)$, where
  $\gamma_k$ are the Stirling coefficients of $1/\Gamma^*$ (rational, e.g. $\gamma_1=-\tfrac1{12}$, $\gamma_2=\tfrac1{288}$; **not** the Stieltjes constants that appear as $\gamma_n$ in Chapter 6). This is a Gevrey ladder of shifted zetas, and
  only $k=0$ touches the critical line ([Prop. 8.7.1](08_Product_Formula_F.md#87-mellin-transform-and-the-möbius-lift)).

### 7.5.1 Mellin of the coverage object, and what the functional equation cannot transfer

Theorem 7.17 already *is* the Mellin statement, so the only thing worth recording is the pair of questions
that were asked of it in a session of 2026-11-01 and the answers, which are of the "do not try again" kind.
Both are structural, not numerical.

*Question 1: can $\zeta(\frac12+it)$ be read off $\widetilde{\mathcal F}$ well enough to locate zeros?*
Numerically yes, structurally no. Implementing
$$
\zeta\big(\tfrac12+it\big)=\frac{1}{c\,\Gamma(1-it)}\int_0^\infty z^{-it}\,\widetilde{\mathcal F}(z)\,dz
\tag{7.17a}
$$
with $z=e^u$, a uniform $u$-grid on $[-100,6]$, the trapezoid rule at $\Delta u=\min\{\pi/(2t),1/8\}$, and
$\widetilde{\mathcal F}$ from (7.14) below $z=1$ and (7.15) above $z=1$
(`numerics/ch06_coverage_mellin_zeta.wl`), the integral reproduces $c\Gamma(1-it)\zeta(\frac12+it)$ to
$<10^{-20}$ at $t=1$ and $t=5$, and to $1.3\cdot10^{-15}$ at $t=10.5$; at the first zero
$t=14.134725$ it returns $(-5+9i)\cdot10^{-23}$, which after multiplication by the same factor
$|c\Gamma(1-it)|=8.45\cdot10^{-9}$ is $10^{-14}$ — exactly the size of the noise in $\zeta$ itself. That
looks like a zero-finder, and it is not one, because the conditioning is set by that factor: to resolve
$\zeta$ to absolute accuracy $10^{-14}$ the integral must be known to absolute accuracy
$|c\Gamma(1-it)|\cdot10^{-14}=8.5\cdot10^{-23}$ at $t=14$ and $1.9\cdot10^{-33}$ at $t=30$, against an
integrand whose natural size is $O(1)$. At $t=21.022$ the integral still comes out $6.6\cdot10^{-23}$, but it
is $10^{-24}$ that would be needed, and no quadrature of an oscillatory integral known only numerically
supplies that. So the method dies at $t\approx25$ for a reason that has nothing to do with tuning.

Three traps met on the way, recorded so they are not rediscovered: $\Delta u=\frac14$ still gives
$8\cdot10^{-13}$ at $t=5$ (push to $\le\frac18$); $\Delta u=\pi/t$ aliases and gives $1\cdot10^{-4}$ at $t=30$;
and the Poisson truncation $M_p=300$ is *bad below* $z=1$ ($6.4\cdot10^{-7}$ at $z=0.1$), so the evaluator
must switch branches at $z=1$ — (7.14) below, (7.15) above — rather than trust one form everywhere.

*Question 2: can the functional equation be used term by term on the ladder?* No. In ladder form it reads
$$
\zeta\big(\tfrac12-i\big)=\pi^{-i}\,\frac{\Gamma(\frac14+\frac i2)}{\Gamma(\frac14-\frac i2)}\,
\zeta\big(\tfrac12+i\big),
$$
the **same** index $i$ on both sides — §7.6 calls this a relabelling, and that is the whole point: it is a
relation between the values at one ladder step, never between two different steps. Hence it cannot resum a
tail, cannot relate the $i\ge0$ block to the $i\le-1$ block, and cannot manufacture the weights of (7.16j).
The only identity that does merge the two tails is the Poisson/Mellin step (7.15)/(7.17a), and what it
merges them into is the $\Gamma^*$-defect: (7.16j) says the $i\ge1$ block *is*
$\frac{\sqrt t}{\pi}\sum_n\big(1-1/\Gamma^*(n)\big)/(\sqrt n(1+nt))$, i.e. Stirling data.

*Verdict, stated as an asymmetry of information.* The Mellin direction ($\widetilde{\mathcal F}\to\zeta$) is
exact and information-preserving but ill-conditioned; the functional-equation direction ($\zeta\to\zeta$) is
exact and transfers nothing; and what separates $\mathcal F$ from $\widetilde{\mathcal F}$ is the series
$1/\Gamma^*(w)=1-\frac{1}{12w}+\frac{1}{288w^2}-\dots$, to which $\zeta$ has no access. That is also why the
numerically fitted constant $c=-0.0831$ of [Corollary 8.4.2](08_Product_Formula_F.md#84-large-z-asymptotics-zeros-and-the-envelope)
could be *explained* by Theorem 7.18 and not by any $\zeta$-identity.

### 7.5.2 The $\Gamma^*$-defect on the zero set: a translation, not a density

Theorem 7.18 shifts the *first* zero by $-\frac1{12}$. The question left open there — and it is the sensible
one, since a shift of every zero is the same statement as a change of density only if the shift is
$n$-dependent — is whether the Stirling ladder also changes the *counting* of zeros, i.e. whether
$N_{\mathcal F}(T)=\#\{n:z_n(\mathcal F)\le T\}$ carries information about $\Gamma^*$ beyond its first
coefficient. **It does not.** The defect acts on the zero set as a rigid translation; the counting function of
$\mathcal F$ equals that of $\widetilde{\mathcal F}$ for every $T$ outside a union of intervals whose relative
measure tends to $0$, and the local spacing differs only at one extra power of $z^{-1}$.

**Proposition 7.18.1 (the defect is a phase modulation of relative size $z^{-1/2}$).** *For $z\to+\infty$,*
$$
\mathcal F(z)=2c\sqrt{\frac\pi z}\,e^{-2\sqrt{\pi z}}
\Big[\cos2\sqrt{\pi z}-\frac{1}{12}\sqrt{\frac{2\pi}{z}}\,
\cos\Big(2\sqrt{\pi z}-\frac\pi4\Big)\Big]+O\big(z^{-1}e^{-2\sqrt{\pi z}}\big).
\tag{7.18a}
$$
*Equivalently: $\mathcal F$ is $\widetilde{\mathcal F}$ with the single Poisson wave multiplied by
$A(z)=1-\frac{1}{12}\sqrt{2\pi/z}\,e^{-i\pi/4}$ up to a relative $O(z^{-1})$, so that*
$$
|\arg A(z)|=\frac{\sqrt\pi}{12\sqrt z}+O(z^{-1}),\qquad |A(z)|-1=O(z^{-1/2}).
\tag{7.18b}
$$

*Proof.* Theorem 7.16 for the $\gamma_0=1$ term. For the $\gamma_1=-\frac1{12}$ term, Poisson summation with
$\int_0^\infty x^{-5/2}e^{-z/x}e^{2\pi imx}dx=2\big(z/(-2\pi im)\big)^{-3/4}K_{3/2}(W_m)$,
$W_m=2\sqrt{\pi mz}\,(1-i)$, and $K_{3/2}(w)=\sqrt{\pi/2w}\,(1+1/w)e^{-w}$. The factor
$\big(z/(-2\pi im)\big)^{-3/4}=(2\pi m/z)^{3/4}e^{-3i\pi/8}$ supplies the phase $-i\pi/4$ once the
$e^{+i\pi/8}$ of $K_{3/2}$ is included, and the $1/w$ part of $K_{3/2}$ — being rotated by $e^{i\pi/4}$ —
contributes nothing to the phase at order $z^{-1/2}$, since
$\operatorname{Re}\big[e^{i\pi/4}(1+i)\big]=0$. What survives is the bracket displayed. $\square$

*The zero condition, read off (7.18a).* Put $\theta=2\sqrt{\pi z}$ and
$\varepsilon=\frac{1}{12}\sqrt{2\pi/z}\,e^{-i\pi/4}$, so that
$\mathcal F\propto\operatorname{Re}[e^{i\theta}(1-\varepsilon)]$. At $\theta_n=(n+\frac12)\pi$ one has
$e^{i\theta_n}=i(-1)^n$, and the shift $\delta$ defined by
$\operatorname{Re}[e^{i(\theta_n+\delta)}(1-\varepsilon)]=0$ is
$$
\delta\theta=-\operatorname{Re}\big[i\varepsilon\big]
=-\frac{1}{12}\sqrt{\frac{2\pi}{z}}\cdot\frac{1}{\sqrt2}=-\frac{\sqrt\pi}{12\sqrt z},
$$
which is Theorem 7.18's $\delta\theta=-|\varepsilon|/\sqrt2$, and since $\delta\theta=\sqrt{\pi/z}\,\delta z$,
$$
z_n(\mathcal F)=\frac\pi4\Big(n+\frac12\Big)^2-\frac1{12}+O\big(z_n^{-1/2}\big).
\tag{7.18c}
$$

**Numerical Result 7.18.2 (the shift saturates at $-\frac1{12}$, and at rate $z^{-1}$).** Zeros of $\mathcal F$
computed from (F3) for $z\le20$ and from (F4) above (two independent evaluators; they agree to
$5\cdot10^{-17}$ relative at $z=1.5$ and $1.3\cdot10^{-9}$ at $z=40$), zeros of $\widetilde{\mathcal F}$ from
(7.14)/(7.15) (`numerics/ch06_F_zero_density.wl`):

| $n$ | $z_n(\widetilde{\mathcal F})$ | $z_n(\mathcal F)$ | shift | shift $+\frac1{12}$ | $\times z_n$ |
|---|---|---|---|---|---|
| 1 | 1.66827861 | 1.59873597 | $-0.0695426$ | $0.01379$ | 0.0230 |
| 2 | 4.91603791 | 4.83807285 | $-0.0779651$ | $0.005368$ | 0.0264 |
| 4 | 15.9070278 | 15.8253060 | $-0.0817218$ | $0.001612$ | 0.0256 |
| 8 | 56.7450839 | 56.6621376 | $-0.0829463$ | $4.60\cdot10^{-4}$ | 0.0261 |
| 12 | 122.718463 | 122.635296 | $-0.0831668$ | $1.67\cdot10^{-4}$ | 0.0205 |
| 16 | 213.824650 | 213.741409 | $-0.0832414$ | $9.19\cdot10^{-5}$ | 0.0197 |
| 32 | 829.57681 | 829.49350 | $-0.0833110$ | $2.23\cdot10^{-5}$ | 0.0185 |
| 64 | 3267.4527 | 3267.3694 | $-0.0833278$ | $5.5\cdot10^{-6}$ | 0.0180 |

The last column is bounded and converges to $0.0180$ — so the residual is $O(z_n^{-1})$, **one power of
$\sqrt z$ better** than the $O(z_n^{-1/2})=O(1/n)$ that (7.18a)–(7.18c) actually deliver. In particular the
$O(z^{-1/2})$ term that a naive reading of the $\gamma_2=\frac1{288}$ coefficient would add is *absent* from
the data: the shift is universal, one number for all $n$. (For $n\ge17$ the zeros of $\mathcal F$ are
generated from the amplitude model behind (7.18a), truncated at the sixth Stirling coefficient; it reproduces
the exact zeros to $2.5\cdot10^{-8}$ at $n=16$, the error decreasing like $z^{-1}$, and to $1.7\cdot10^{-6}$
already at $n=8$.)

*Counting.* Since the shift is $-0.0833\ldots$ while the spacing satisfies
$s_n=z_{n+1}-z_n\ge3.24$ for all $n$, the two zero sequences **interlace**:
$$
z_n(\mathcal F)<z_n(\widetilde{\mathcal F})<z_{n+1}(\mathcal F)\qquad(n\ge1),
\tag{7.18d}
$$
verified for $n\le16$ exactly and for $n\le64$ with the model. Hence no zero is created or destroyed, and
$$
N_{\mathcal F}(T)-N_{\widetilde{\mathcal F}}(T)=
\begin{cases}1,&T\in\big(z_n(\mathcal F),z_n(\widetilde{\mathcal F})\big)\ \text{for some }n,\\
0,&\text{otherwise},\end{cases}
\tag{7.18e}
$$
so that the difference is $0$ for $T=50,200,800,1500,3000$ ($N=7,15,31,43,61$ in both cases) and $1$ exactly
in between. The relative measure of the exceptional set below $z_N$ is
$\frac1{z_N}\sum_{n\le N}|{\rm shift}_n|\approx\frac{1}{12}\frac{N}{z_N}\sim\frac{1}{6\sqrt{\pi z_N}}\to0$;
it is $1.6\cdot10^{-3}$ at $z_N=3267$. In this sense the defect is *invisible to counting*.

*Spacing.* If the defect changed the density, $s_n(\mathcal F)-s_n(\widetilde{\mathcal F})$ would be of the
order of the shift. It is not: the translation cancels in the difference,

| $n$ | $z_n$ | $s_n(\widetilde{\mathcal F})$ | $s_n(\mathcal F)-s_n(\widetilde{\mathcal F})$ | shift | ratio |
|---|---|---|---|---|---|
| 1 | 1.67 | 3.24776 | $-8.42\cdot10^{-3}$ | $-0.0695$ | 0.121 |
| 2 | 4.92 | 4.72273 | $-2.61\cdot10^{-3}$ | $-0.0780$ | 0.0335 |
| 4 | 15.91 | 7.84962 | $-5.84\cdot10^{-4}$ | $-0.0817$ | 0.0071 |
| 8 | 56.75 | 14.1371 | $-8.4\cdot10^{-5}$ | $-0.0829$ | $1.0\cdot10^{-3}$ |
| 16 | 213.82 | 26.7035 | $-1.1\cdot10^{-5}$ | $-0.0832$ | $1.3\cdot10^{-4}$ |
| 60 | 2875 | 95.8186 | $-2.1\cdot10^{-7}$ | $-0.0833$ | $2.5\cdot10^{-6}$ |

so $\Delta s=O(z^{-1})$ and $\Delta s/s=O(z^{-3/2})$: the local density is unchanged, not merely
approximately unchanged.

**What the answer is.** The Stirling ladder of $1/\Gamma^*$ leaves exactly **one** trace on the zero set of
$\mathcal F$ — the constant $-\frac1{12}$ of (7.18c), i.e. its first coefficient — and that trace is the same
for every zero. There is therefore no counting law to extract from $\Gamma^*$: (7.18e) says the counting
function is that of $\widetilde{\mathcal F}$, and (7.18c)–(7.18d) say why, without any reference to the size of
the coefficients, only to their *size in $z$* ($O(z^{-1/2})$ in the amplitude). The reason is visible in
(7.18a): the zeros of $\mathcal F$ are the zeros of a cosine in the variable $\theta=2\sqrt{\pi z}$, and
$\Gamma^*$ enters as a multiplicative amplitude, never as a term of the phase that grows with $\theta$. This
closes the question raised after Theorem 7.18 in the negative — and it is a stronger closing than "no
density statement was found", because it says that the only *possible* trace, a translation, is already fully
accounted for.

Two consequences worth stating.
- *For §7.9 and Chapter 8.* Any attempt to read $\zeta$'s zeros off the density of zeros of $\mathcal F$
  (rather than off its Mellin moments) is now excluded twice over: the density is $\Gamma^*$-independent, and
  the Mellin moments are $\zeta$ itself (Theorem 7.17). The two facts are consistent, and neither is usable.
- *For the lifts.* (7.18a)–(7.18c) do give a *predictive* formula, of the same shape, for any other choice of
  weights $1/\Gamma^*(n)\to w(n)$ that is smooth in $n$: the zeros shift by $-\arg A_w$ where $A_w$ is the
  amplitude obtained from the Mellin/Poisson transform of $w$. The weights of the Möbius and spectral lifts of
  Chapters 13 and 16 are *not* $1/\Gamma^*$, so for those the amplitude is not of size $z^{-1/2}$ and the
  rigidity above does not follow from anything proved here; whether it persists is a question about the lift,
  not about $\zeta$, and that is where the machinery of this subsection should be pointed next.

---

## 7.6 Gaussian modification of the contour: $\Gamma(s/2)$ next to $\zeta$

The kernels in §7.3–7.5 are Laplace/Bessel-$K$ kernels: $e^{-ns}$, or $e^{-z/n}$. Their Mellin transform is
$\Gamma(s)n^{\pm s}$, linear in $n$. A factor $\Gamma(\tfrac14-\tfrac i2)$ next to $\zeta(\tfrac12-i)$, as in the
functional equation and in $\xi$, requires a Gaussian $e^{-\pi n^2x}$. No substitution inside the current
kernels produces it.

The functional equation can of course be applied term by term,
$\zeta(\tfrac12-i)=\pi^{-i}\frac{\Gamma(\frac14+\frac i2)}{\Gamma(\frac14-\frac i2)}\zeta(\tfrac12+i)$
(`7_Cancelation.nb`, cell 44), so that (7.11) reads $\sum_i\Lambda(\tfrac12+i)\widetilde{\mathcal K}_i$ with
$\Lambda(s)=\pi^{-s/2}\Gamma(s/2)\zeta(s)$. This is only a relabelling. It changes neither the convergence nor
the value.

The Gaussian is obtained instead by **moving the $s$-contour of the tree weight to the imaginary axis and
averaging with a Gaussian** (Weierstrass transform):

**Theorem 7.19 ($\Gamma^*$-deformed theta function).** For $x>0$,
$$
\boxed{T(x):=\frac{1}{\sqrt{4\pi x}}\int_{-\infty}^{\infty}e^{-y^2/(4x)}\,k(-iy)\,dy
=-\sum_{n\ge1}\frac{n^ne^{-n}}{n!}\,e^{-n^2x}
=-\frac{1}{\sqrt{2\pi}}\sum_{n\ge1}\frac{Y_e(-1/n)}{\sqrt n}\,e^{-n^2x}.}
\tag{7.17}
$$
*Proof.* Put $k(s)=-\sum_n\frac{n^ne^{-n}}{n!}e^{-ns}$ (Lagrange) at $s=-iy$; the series converges on the circle
$|{-e^{-1+iy}}|=e^{-1}$ (terms are $\sim n^{-1/2}e^{iny}$). Then use
$\frac1{\sqrt{4\pi x}}\int e^{-y^2/4x}e^{iny}dy=e^{-n^2x}$. $\square$

Numerically, $T(0.1)=-0.665019430736$ (both sides) and $T(2)=-0.0498778871$ vs. $-0.0498778716$ (quadrature
error near the branch point $y=0$).

**Corollary 7.20 (Mellin transform).**
$$\int_0^\infty x^{s-1}T(x)\,dx=-\frac{\Gamma(s)}{\sqrt{2\pi}}\sum_n\frac{Y_e(-1/n)}{n^{2s+1/2}} .$$
- After the $Y_e$ cancellation, $Y_e(-1/n)\to1$, this becomes $-\Gamma(s)\zeta(2s+\tfrac12)/\sqrt{2\pi}$.
- The weight $n^{-1/2}$ shifts the Gamma factor by $\tfrac14$.
- The fractional derivative $(-\partial_x)^{1/4}$, which multiplies the $n$-th term by $n^{1/2}$, together with
  $x\to\pi x$, gives exactly
$$\pi^{-s}\Gamma(s)\Big[\zeta(2s)+\sum_n\big(Y_e(-\tfrac1n)-1\big)n^{-2s}\Big]
=\Lambda(2s)+\pi^{-s}\Gamma(s)R(s).$$
Here $\Lambda(2s)$ is the completed zeta of the functional equation. The correction
$R(s)=\sum_n(Y_e(-1/n)-1)n^{-2s}$ converges absolutely for $\operatorname{Re}s>0$, because
$Y_e(-1/n)-1\sim-1/(12n)$, and it carries no zeros of $\zeta$.

**Assessment.**
- **This is the answer to "can the contour be changed so that $\Gamma(\frac14-\frac i2)$ stands next to
  $\zeta$".** Yes, but only through a Gaussian average over the imaginary direction of the Lambert variable,
  not through a substitution in the Bessel kernels.
- The resulting object is Jacobi's $\theta$ plus a $\Gamma^*$-perturbation.
- After the $Y_e$ cancellation it is exactly $\theta$. That is Riemann's original route, so on its own it gives
  nothing new.
- The only new ingredient would be the perturbation $R(s)$, and $\Gamma^*$ destroys the modular symmetry
  $x\to1/x$. Whether $\Lambda(2s)+\pi^{-s}\Gamma(s)R(s)$ has a usable symmetry is open (OP-7.3).

---

## 7.7 What did not work (kept as warnings)

- **$G_o$-kernel route** (old Remark 7.5.5). The formal interchange
  $\mathcal H[Y_o]=\sqrt{2/\pi}\int_0^\infty J_0(2\sqrt{zG_o(u)})du$ is false. The Laplace form of $Y_o$ does not
  continue into the Hankel sector without a Stokes term
  ([Problem 14.17a](14_Open_Problems.md#problem-1417a-odd-sector-g_o-kernel-route-and-stokes-correction)).
- **Theorem 7.8 / Corollary 7.6.2.1 (bilateral identities) and Conjectures 7.9.5–7.9.6 ($K$-ladders).** These
  were not reproducible, and §7.4.3 explains why: both tails diverge. They are archived in
  `Thrash/07_Hankel_Contour_pre_2026-10-27.md`.
- **Asymptotic $C[2k]$ expansion of the $K_0(G_e)$ block** (old V8).
  $-2\pi^2\int_0^1K_0(2\sqrt{zG_e})\sim-\pi\sum_kC[2k](-1)^k2^{k-1/2}\Gamma(k+\frac12)^2z^{-k-1/2}$ is
  Gevrey-divergent. Its leading term $-\pi^2/\sqrt{2z}$ cancels against $F_H$ exactly, so it is useless for
  $\mathcal F$, which is beyond all orders.
- **Positivity of $\operatorname{Im}\widetilde{\mathcal F}$ in the upper half-plane** (2026-10-28). The cut
  value $\operatorname{Im}\widetilde{\mathcal F}(-x+i0)=c\sqrt{\pi/x}$ is exact, but $\operatorname{Im}\widetilde{\mathcal F}(-1+i)=-5.50$,
  so the maximum-principle/Nevanlinna route to zero-freeness is dead. Numbers: §7.9.7(d).
- **Van der Corput (summation by parts in $1/n$) for the strip $-2<\operatorname{Re}z<0$** (2026-10-28).
  Refuted as a route: the triangle inequality already stops at $R_*=0.6948$, and partial summation makes it
  worse, not better — the block that carries the mass ($n\lesssim\sqrt T$) has weight variation $\approx0.15$
  but exponential sum of size $T^{1/4}$, so the estimate is unbounded. §7.9.6 (end), §7.9.7(c).
- **Mellin readout of $\zeta(\frac12+it)$ from $\widetilde{\mathcal F}$ as a zero-finder** (2026-11-01).
  Exact and accurate to $10^{-15}$ up to $t\approx10$, but the readout divides by
  $|c\Gamma(1-it)|\sim\sqrt{2\pi t}\,e^{-\pi t/2}$ ($8.45\cdot10^{-9}$ at $t=14.1347$), so the integral would
  have to be known to $8.5\cdot10^{-23}$ there and to $1.9\cdot10^{-33}$ at $t=30$ against an $O(1)$
  integrand. Dead above $t\approx25$, for reasons of conditioning, not of quadrature. §7.5.1.
- **Functional equation applied term by term to the ladder** (2026-11-01). It is diagonal in $i$ — the same
  index on both sides — so it resums nothing and transfers nothing; the only identity that merges the two
  tails is Poisson/Mellin, and its output is the $\Gamma^*$-defect (7.16j), i.e. Stirling data. §7.5.1, §7.6.
- **Reading $\zeta$'s zeros off the *density* of zeros of $\mathcal F$** (2026-11-01). The $\Gamma^*$-defect
  translates every zero by the same $-\frac1{12}$ and leaves the counting function of $\mathcal F$ equal to
  that of $\widetilde{\mathcal F}$ except on intervals of relative measure $\to0$, so the density carries no
  $\Gamma^*$ information beyond the first Stirling coefficient — hence none about $\zeta$. §7.5.2,
  Prop. 7.18.1.

---

## 7.8 Open problems

| # | problem |
|---|---|
| OP-7.1 | ~~Next Stirling order in Theorem 7.18: the $O(1/n)$ term of $z_n$, from $\gamma_2=\frac1{288}$ and the $O(z^{-1})$ term of $K_{3/2}$.~~ **CLOSED (2026-11-13).** The on-axis zero law is now carried to $z^{-9/2}$, with all coefficients $c_1,\dots,c_{9/2}$ exact in $\sqrt\pi\,\mathbb Q[\pi]$; see [Remark 9.3.2c](09_LogF_Analytic_Structure.md) (erratum 9.25c′). `numerics/brief_E_frontiers_verify_2026-11-13.py`. |
| OP-7.2 | Prove the absence of non-real zeros of $\mathcal F$ (Conjecture 8.4a). **Reduced in §7.9** to one far-field estimate (E1, the same uniform-saddle lemma that Thm 8.4.1 already needs), one Rouché step in the thin wedge around $\mathbb R_{>0}$ (E2), and the strip $-0.7017<\operatorname{Re}z<0$ (E3). (E3) is now known *not* to be a size/dominance statement: any phases-free estimate dies at $R_*=0.6948$ (Cor. 7.26), and what remains is the single modulus inequality (7.24a), $\lvert\mathcal F_H(-R+iT)\rvert>c\sqrt{\pi/T}$ for $0<R\le0.70$, $T\ge60$ — a min-modulus problem for the almost-periodic sum $\pi^2\sum_na_ne^{R/n}e^{-iT/n}$ (§7.9.7), numerically satisfied with margin $1.29$-$7.61$ on $0<R\le0.70$, *certified on the whole continuum* $60\le T\le8000$ at $R=0,\,0.25,\,0.70$ by the Lipschitz bound (7.24b) on the graded mesh $0.02/0.05$, with margin $\ge1.15$ (tightest at $R=0$, $T=758.64$; beyond $T=758$ the margin is $\ge2.3$, and the drifting minimum of $\lvert\mathcal F_H\rvert$ falls more slowly than $T^{-1/2}$). No counterexample; $\lvert z\rvert\le60$ and the strip $10\le\lvert\operatorname{Im}z\rvert\le60$ are decided numerically. |
| OP-7.3 | Does $\Lambda(2s)+\pi^{-s}\Gamma(s)R(s)$ (Cor. 7.20) satisfy any functional equation? Does the Gaussian lift of the full $\mathcal F$ (not only $F_H$) have a Poisson dual? |
| OP-7.4 | Borel/median resummation of both tails of (7.11), and check whether the resummed bilateral form equals $\mathcal F$ including exponentially small terms. **Partly closed by §7.4.4–7.4.5:** the $i\ge0$ tail is resummed exactly (Lem. 7.29), and its Hankel image is now known in closed form (Cor. 7.31: $\mathcal H[B]=\frac1{\sqrt{\pi z}}-\frac1\pi\sum_n e^{-z/n}n^{-3/2}=-\widetilde{\mathcal F}/(\pi c)$). The answer is therefore *negative* for the coverage avatar: it produces $\widetilde{\mathcal F}$, i.e. it silently performs the $Y_e$ cancellation, and the $\Gamma^*$ weights must come from evaluating $Y_e$ on its cut (§7.4.5). What remains open is the $i\le-1$ tail in the $K_i$ realisation (the kernel-driven divergence of (7.13)), the median/Stokes constant of the $\mathcal F$-level statement, and the two PV cut pieces of (7.16f1). **Advanced, then contested, in §7.4.6 (2026-10-29/30):** a session proposed a closed form for the pair, (7.16m), claiming it equals $\mathcal F$ on $\mathbb R_{>0}$ to $10^{-10}$. **An independent transcription does not reproduce that** (Prop. 7.33.1): with $\mathcal Z_-$ confirmed to $11$ digits and $\mathcal Z_+$ converged to $15$ digits by two quadratures, the sum misses $\mathcal F$ by $0.678$, $0.187$, $0.0139$ at $z=1,\tfrac32,2$ - and the residual is *not* a remainder: on the scan $z=1,\dots,6$ it is $|-0.678,\,-0.187,\,-0.0139,\,0.0338,\,0.0366,\,0.0161,\,-0.0012|$, changes sign at $z\approx2.2$ and satisfies $\lvert R/\mathcal F\rvert=0.56$–$12$, so (7.16m) is neither an identity nor an asymptotic approximation on that range. What *is* proved and independent of the dispute: both pieces converge on the closed sector $\lvert\arg z\rvert\le\pi/4$ and diverge outside it (Lem. 7.33.2-7.33.3), so any resummation of this shape must first solve the sector edge - the residue chain at $s=-1/k$ of the rotated contour, i.e. the $Y_e$ cancellation once more (Cor. 7.33.4). OP-7.4 therefore **remains open**. **Contour anatomy of the same cell, settled in §7.4.7 (2026-11-01):** $\mathcal Z_-$ is one integral, not two — its summands are conjugate, so $\mathcal Z_-=2\operatorname{Re}\mathcal Z_-^{(b)}$ (Lem. 7.33.5); $\mathcal Z_-^{(b)}$ is constant on each side of the double-pole ray $\arg t=-\pi/4$ and jumps across it by exactly $-\frac{2\pi i}{\sqrt{2\pi}}\sum_n\operatorname{Res}_{t_n}g_b$ (Prop. 7.33.8, verified to $9\cdot10^{-7}$ relative); and $\int g_b$ splits into segment $0\to c$ plus the *lower* vertical only (the upper one diverges like $e^{\sqrt\pi y}$), residue-free precisely for $c\ge1/(2\sqrt\pi)=0.2821$ (Cor. 7.33.9, verified to $10^{-18}$–$10^{-13}$). This fixes the shape of the contour, not its value: it neither evaluates $\mathcal F$ nor decides the disputed sum of Prop. 7.33.1. **Abscissa of the Bromwich $\mathcal Z_+$, settled in §7.4.8 (2026-11-01):** the $2$ in $2+iy$ is arbitrary — every $c>0$ gives the same value, since $0<\operatorname{Re}s<c$ contains no singularity ($S$ and $\Gamma^*(1/s)$ are singular only at the common set $s=-1/n$, and $s=0$ is a $\sqrt s\,$ branch point) — while a truncated line does not converge at all: $\mathcal Z_+-\mathcal Z_+^{(Y)}=-\pi e^{cz}\sin(Yz)/z+O(e^{cz}Y^{-1/2})$, so $c=2$ is the *worst* admissible choice (error amplitude $23.2$ against $8.54$ at $c=1$; measured error follows the sine law to a few percent). Subtracting the constant tail exactly and integrating the log-power expansion of $\kappa_1$ by the Bromwich image (7.16v) evaluates the line without truncation, and on that route $\mathcal Z_-+\mathcal Z_+=-\mathcal F$ to $\le1.3\cdot10^{-12}$ at $z=1,\tfrac32,2$: the identity of (7.16n) no longer rests on the notebook's `NIntegrate`. None of this reaches the $i\le-1$ tail, the median/Stokes constant or the PV pieces, so OP-7.4 remains open. |

---

## 7.9 Zeros of $\mathcal F$: the state of OP-7.2

| statement | status |
|---|---|
| $\mathcal F(z)\ne0$ for $\operatorname{Re}z\le-2$ | **theorem** (Thm 8.9.5) |
| the same for $\operatorname{Re}z\le-0.7017$ | **theorem** (Cor. 7.26): the exact $g(R)$ replaces the crude bound, and $0.6948$ is the sharp limit of *any* phases-free estimate |
| $\widetilde{\mathcal F}(z)\ne0$ for $\delta\le\lvert\arg z\rvert\le\frac\pi2-\delta$, $r\ge R(\delta)$ | **theorem** (Prop. 7.21): the Poisson series has one dominant term |
| the same for $\mathcal F$ in place of $\widetilde{\mathcal F}$ | **theorem-sketch** (7.22); two standard saddle estimates missing |
| no non-real zero with $\lvert z\rvert\le60$, $\operatorname{Re}z\ge-20$ | **numerical** (Res. 7.23): the eight compact rectangles, winding $=$ number of real zeros |
| no non-real zero in $-2<\operatorname{Re}z<-0.05$, $10\le\lvert\operatorname{Im}z\rvert\le60$ | **numerical** (Res. 7.23, last two rows: winding $0$, conjugate pair agrees exactly) |
| $\mathcal F_H(z)=\pi^2\sum_k(-z)^kS_k/k!$ with $S_k\in\mathbb Q$ | **theorem** (Lemma 7.24, Prop. 7.25) |
| $\sum_kw_k^{-m}=-m\,\ell_m$ ($m\ge3$) for $H(w)=wS(w^2)-\sqrt\pi$; genus 2, $q_2=-\zeta(3/2)^2/(2\pi)$ | **theorem** (Thm 7.34); the right sides are explicit in $\zeta(3/2),\zeta(5/2),\dots$ |
| $\widetilde{\mathcal F}$ has non-real zeros: $z=2.80009+19.61760i$, $1.61784+31.98159i$ ($r\approx20,\,32$) | **numerical** (Num. Res. 7.35): near field, below Prop. 7.21's threshold $R(\delta)\approx89$ at $\arg z=0.455\pi$; far field stays real |
| $H$ also has zeros with $wS(w^2)=-\sqrt\pi$ ($\operatorname{Re}w<0$, $\arg w\to\pm\frac34\pi$); they are **not** zeros of $\widetilde{\mathcal F}$ and carry $+0.302$ of $\sigma_3$ | **numerical** (Num. Res. 7.35): the real zeros alone give $0.6335$ of $0.9312$; the whole list in $\lvert w\rvert<6.2$ is certified by the contour identity (7.28) |
| $\lvert\mathcal F\rvert$ does not tend to $0$ along any line $\operatorname{Re}z=-R$ in the strip; mean square $\pi^4\sum a_n^2e^{2R/n}$ | **theorem** (Prop. 7.28, with (7.24)) |
| $\mathcal F_K(z)=-c\sqrt{\pi/z}\,\bigl(1-\frac1{24z}+O(z^{-2})\bigr)$, $\lvert\mathcal F_K\rvert\sqrt T\to c\sqrt\pi$ | **theorem** for the expansion (7.23); the sign was printed as $+$ until 2026-10-30, and the positive axis measures the minus while reproducing the bracket $1-\frac1{24x}$ to $4\cdot10^{-5}$ at $x=9$ (*Correction* and *Addendum* under (7.23), `numerics/ch06_sign_FK_check.py`); it corrects the reading of (7.20) |
| $\lvert\mathcal F_H(-R+iT)\rvert>c\sqrt{\pi/T}$ on $10\le T\le300$, $0\le R\le1.9$ | **numerical**: the sufficient condition (7.24a) for $\mathcal F\ne0$ in the strip, with margin $1.29$-$7.61$ on the needed range $0<R\le0.70$ ($1.29$-$40$ if $R\le1.9$ is allowed); this, and only this, is what (E3) still needs |
| (7.24a) on the *continuum* $60\le T\le8000$, $R=0,\,0.25,\,0.70$ | **numerical, certified**: the Lipschitz bound (7.24b), $\lvert\partial_T\mathcal F_H\rvert\le\pi^2S_1(R)$, with mesh $0.02$ on $60\le T\le2000$ and $0.05$ on $2000\le T\le8000$ gives margin $\ge1.15$ (minimum at $R=0$, $T=758.64$); a coarse grid understates the dips by $29\%$ and $h=0.1$ fails to certify the last window (both in §7.9.7a); the evaluator agrees with the $22$-digit form to $10^{-12}$ |
| the minima of $\lvert\mathcal F_H\rvert$ and their margins do not shrink as $T\to\infty$ | **numerical** to $T=8000$ (§7.9.7a): the drifting minimum falls $1.84\times$ over $29\times$ in $T$ ($0.5926\to0.3218$), while the threshold falls as $T^{-1/2}$ ($5.4\times$), so the margin grows from $1.29$ to $3.5$-$4.6$ |
| $\inf_T\lvert\mathcal F_H(-R+iT)\rvert>0$ | **not claimed, and not needed**: whether the range closure of the almost-periodic sum contains $0$ is undecided here; (7.24a) needs only the rate $\min_{T\le T_{\max}}\lvert\mathcal F_H\rvert\gtrsim T_{\max}^{-1/2}$ (§7.9.7a) |
| $\operatorname{Im}\widetilde{\mathcal F}>0$ in $\mathbb H$ (a putative maximum-principle route) | **refuted** (7.9.7d): $-5.50$ at $-1+i$ |
| Conjecture 8.4a (no non-real zeros at all) | **survives**; reduced to (E1)–(E3) of §7.9.5, with (E3) now the modulus inequality (7.24a) for an almost-periodic sum |

### 7.9.1 An evaluator fast enough for a plane scan

The five forms F1–F5 of §7.3 are exact, but none of them is usable for scanning the $z$-plane. F1 and F2
need two oscillatory Bessel quadratures per point, and off the positive axis `NIntegrate` either fails
(`ncvb`) or returns a value wrong by $O(1)$:
at $z=3i$ F1 returns $-0.290-0.585i$, while F2 gives $-2.110-0.771i$ (the correct value, confirmed below);
at $z=-1+i$ F1 returns $-2.226-2.785i$ against $10.355-4.663i$. F4 is a formula for $z>0$ only.

What does work is (F3) with the contour rotated. In (7.6) put $t=e^{i\varphi}/u^2$, $\varphi=\arg z$. Then
$e^{-z/t}=e^{-ru^2}$ with $r=|z|$ and $dt/t^{3/2}=-2e^{-i\varphi/2}du$, so for every $z=re^{i\varphi}\in\Omega$
$$c\int_0^\infty\frac{e^{-z/t}}{\Gamma^*(t)\,t^{3/2}}\,dt
=2c\,e^{-i\varphi/2}\int_0^\infty e^{-ru^2}\,\frac{du}{\Gamma^*\bigl(e^{i\varphi}/u^2\bigr)},
\tag{7.18}$$
the deformation being legitimate because $e^{-z/t}\to0$ super-exponentially as $t\to0$ inside the sector
$\arg t\in[\min(0,\varphi),\max(0,\varphi)]$ and $t^{-3/2}/\Gamma^*(t)=O(t^{-3/2})$ at $t=\infty$. Note that the
Gaussian weight here is produced by the substitution; this is **not** the Gaussian contour of §7.6.
Thus
$$\boxed{\;\mathcal F(z)=\pi^2\sum_{n\ge1}a_ne^{-z/n}-2c\,e^{-i\varphi/2}\int_0^\infty e^{-ru^2}\frac{du}{\Gamma^*\bigl(e^{i\varphi}/u^2\bigr)}.\;}$$

Numerically, $F_H$ is summed to $N(z)=\max\{600,\lceil4|z|\rceil\}$ terms plus the Euler–Maclaurin/Stirling
tail of $a_n$ $\bigl(a_n=(2\pi)^{-1/2}n^{-3/2}\sum_k\gamma_kn^{-k}\bigr)$ built from the 17 exact Stirling
coefficients $\gamma_k$ of $1/\Gamma^*$; $1/\Gamma^*$ is evaluated from the exact definition for $|w|\le12$ and
from the Stirling series (error $1.4\times10^{-14}$ at $|w|=6$) for $|w|>12$. The cost is $0.02$ s
($z=3$) to $0.35$ s ($z$ close to the cut) per point at 22 digits.

**The $N$ must depend on $|z|$** (§7.9.6a): the tail is a Taylor expansion in $-z/n$ and is valid only for
$|z|\ll N$. A fixed $N=600$ is safe up to $|z|\approx60$ and produces garbage beyond; the first draft of the
scan was wrong by two orders of magnitude at $|z|=8000$.

*Validation (a) — the reference values of §7.2.*

| $z$ | evaluator | §7.2 |
|---|---|---|
| 0.5 | $-1.364426558260$ | $-1.3644265583$ |
| 1.5 | $-0.0150375234639$ | $-0.0150375235$ |
| 3 | $0.0147300698325$ | $0.0147300698$ |
| 3.5 | $0.00768200435031$ | $0.0076820044$ |
| 5 | $-2.56204582699\cdot10^{-4}$ | $-2.562046\cdot10^{-4}$ |

*Validation (b) — independent check against F2 on the complex plane.* Here $F_K=-2\pi^2\int_0^1K_0(2\sqrt{zG_e(t)})dt$
is integrated directly (the branch of $\sqrt z$ is the principal one, which is the correct continuation on
$\lvert\arg z\rvert<\pi$); the relative difference with (7.18) is

| $z$ | 1.5 | 3 | $2+i$ | $3i$ | $-1+i$ |
|---|---|---|---|---|---|
| rel. diff. | $4.2\cdot10^{-18}$ | $2.2\cdot10^{-18}$ | $2.5\cdot10^{-17}$ | $6.5\cdot10^{-17}$ | $3.0\cdot10^{-15}$ |

All numbers in §7.9 come from `numerics/ch06_zero_scan.wl`.

### 7.9.2 Why the zeros must sit on the positive axis: the dominant saddle

**Proposition 7.21 (the Poisson series has a single dominant term).** Let $z=re^{i\varphi}$ with
$0<\varphi<\frac\pi2$ and put $c_\pm=\cos\bigl(\frac\varphi2\pm\frac\pi4\bigr)$, so that $0<c_+<c_-$.
Then
$$
\widetilde{\mathcal F}(z)=c\sqrt{\frac\pi z}\;e^{-2\sqrt{2\pi iz}}\bigl(1+\varepsilon(z)\bigr),\qquad
\lvert\varepsilon(z)\rvert\le 2e^{-2\sqrt{2\pi r}\,(\sqrt2-1)c_+}+2e^{-4\sqrt{\pi r}\sin(\varphi/2)} .
\tag{7.19}
$$
Consequently, for every $\delta\in(0,\frac\pi4)$ and every
$$r\ \ge\ R(\delta):=\Bigl(\frac{\log 4}{2\sqrt{2\pi}\,(\sqrt2-1)\sin(\delta/2)}\Bigr)^{2},$$
$\widetilde{\mathcal F}$ has **no zeros** in $\delta\le\lvert\arg z\rvert\le\frac\pi2-\delta$. For $\varphi<0$ the
statement is the complex conjugate, with $e^{-2\sqrt{2\pi iz}}$ replaced by $e^{-2\sqrt{-2\pi iz}}$.

*Proof.* By Theorem 7.16, $\widetilde{\mathcal F}=c\sum_{m\ne0}\hat h(m)$ with
$\hat h(m)=\sqrt{\pi/z}\,e^{-2\sqrt{-2\pi imz}}$, the series converging absolutely for $\operatorname{Re}z>0$.
For $z=re^{i\varphi}$,
$$\lvert\hat h(m)\rvert=\sqrt{\frac\pi r}\,e^{-2\sqrt{2\pi r\lvert m\rvert}\,c_-}\quad(m>0),
\qquad
\lvert\hat h(m)\rvert=\sqrt{\frac\pi r}\,e^{-2\sqrt{2\pi r\lvert m\rvert}\,c_+}\quad(m<0).$$
Since $\varphi>0$ implies $c_->c_+$, the term $m=-1$ has the largest modulus. For $m\ge1$
$$\frac{\lvert\hat h(m)\rvert}{\lvert\hat h(-1)\rvert}\le e^{-2\sqrt{2\pi r}(c_--c_+)}=e^{-4\sqrt{\pi r}\sin(\varphi/2)},$$
and for $m\le-2$
$$\frac{\lvert\hat h(m)\rvert}{\lvert\hat h(-1)\rvert}=e^{-2\sqrt{2\pi r}(\sqrt{\lvert m\rvert}-1)c_+}\le e^{-2\sqrt{2\pi r}(\sqrt2-1)c_+}.$$
Each of the two sums is dominated by its first term once $r\ge4$ (the successive ratios are
$e^{-c\sqrt r}$), which gives (7.19) with the factor $2$. Finally,
$\lvert A\rvert>\lvert B\rvert$ implies $A+B\ne0$; here the "second term" is the whole rest of the series,
so $\lvert\varepsilon\rvert<1$ excludes zeros. On $\delta\le\varphi\le\frac\pi2-\delta$ we have
$c_+\ge\sin(\delta/2)$ and $\sin(\varphi/2)\ge\sin(\delta/2)$, hence
$\lvert\varepsilon\rvert\le4e^{-2\sqrt{2\pi r}(\sqrt2-1)\sin(\delta/2)}<1$ for $r\ge R(\delta)$. $\square$

**This is not a Rouché argument.** No comparison function is needed: the whole content is that one exponential
dominates all the others, and a sum of terms of *unequal modulus* cannot vanish. The two moduli are equal
exactly when $\varphi=0$, i.e. on the positive real axis — which is precisely where the zeros are.

*Numerical check of (7.19)* ($\widetilde{\mathcal F}$ from (7.14) with 20000 terms and a five-term
Euler–Maclaurin tail):

| $z$ | $\lvert\arg z\rvert$ | $r$ | $\bigl\lvert\widetilde{\mathcal F}/(c\,\hat h(-1))-1\bigr\rvert$ | bound (7.19) |
|---|---|---|---|---|
| $5+5i$ | 0.785 | 7.07 | $1.07\cdot10^{-1}$ | 0.24 |
| $10+3i$ | 0.291 | 10.44 | $1.90\cdot10^{-2}$ | 0.11 |
| $10+10i$ | 0.785 | 14.14 | $5.37\cdot10^{-2}$ | 0.10 |
| $20+10i$ | 0.464 | 22.36 | $5.39\cdot10^{-3}$ | 0.012 |
| $20+20i$ | 0.785 | 28.28 | $1.46\cdot10^{-2}$ | 0.029 |
| $40+10i$ | 0.245 | 41.23 | $4.02\cdot10^{-3}$ | $8.2\cdot10^{-3}$ |
| $60+20i$ | 0.322 | 63.25 | $1.83\cdot10^{-4}$ | $3.7\cdot10^{-4}$ |

The observed error follows the $m=-2$ term when $\varphi$ is small and the $m=+1$ term when $\varphi$ is
large, exactly as the two exponentials in (7.19) predict.

### 7.9.3 From $\widetilde{\mathcal F}$ to $\mathcal F$

**Theorem-sketch 7.22 (no zeros off the positive axis in the far field).** For every
$\delta\in(0,\frac\pi4)$ there is $R_1(\delta)$ such that $\mathcal F$ has no zeros in the sector
$\delta\le\lvert\arg z\rvert\le\frac\pi2-\delta$ with $\lvert z\rvert\ge R_1(\delta)$ (and none at all for
$\operatorname{Re}z\le-2$, by Theorem 8.9.5), and in that sector
$$
\mathcal F(z)=c\sqrt{\frac\pi z}\Bigl[e^{-2\sqrt{2\pi iz}}\bigl(1+O(r^{-1/2})\bigr)
+e^{-2\sqrt{-2\pi iz}}\bigl(1+O(r^{-1/2})\bigr)\Bigr],
\tag{7.20}
$$
the second bracket being smaller than the first by $\exp\{-4\sqrt{\pi r}\sin(\lvert\varphi\rvert/2)\}$ when
$\varphi>0$ (and conversely). On $\varphi=0$ the two exponentials merge, and (7.20) reduces to Theorem 7.18.

*Check of the normalisation.* At $z=60+20i$, $40+10i$, $20+20i$, $30+5i$ the measured
$\mathcal F/\bigl(c\sqrt{\pi/z}[e^{-2\sqrt{2\pi iz}}+e^{-2\sqrt{-2\pi iz}}]\bigr)$ is
$0.978-0.015i$, $0.973-0.019i$, $0.954-0.003i$, $0.968-0.023i$; the deviation is $0.21$–$0.24$ times
$r^{-1/2}$, i.e. exactly the $O(r^{-1/2})$ of (7.20) (its coefficient is the $\gamma_1=-\frac1{12}$ term of
Theorem 7.18, whose ratio to the leading one is $\sqrt{2\pi/z}/12$). Note the factor: $c$, not $2c$ — the
factor $2$ belongs to the combined $\cos$ / $\operatorname{Re}$ forms (7.15) and of Theorem 7.18.

*Proof sketch.* (i) Split $1/\Gamma^*(t)=\sum_{k<K}\gamma_kt^{-k}+\rho_K(t)$ with
$\lvert\rho_K(t)\rvert\le C_Kt^{-K}$ for $t\ge1$; on $0<t<1$ the factor $e^{-z/t}$ is $O(e^{-c\lvert z\rvert})$.
Hence $\mathcal F=\sum_{k<K}\gamma_k\widetilde{\mathcal F}_{3/2+k}+R_K$ with
$\lvert R_K\rvert\le C'_K\lvert\widetilde{\mathcal F}_{3/2+K}\rvert$ (the weights $t^{-3/2-k}$ give
$\hat h_{3/2+k}(m)=z^{-k/2}\hat h_{3/2}(m)(C_k+o(1))$, because the saddle is at $t_*=\sqrt{z/(2\pi im)}$
and the amplitude carries $t_*^{-a+3/2}z^{-1/2}$). (ii) Each $\widetilde{\mathcal F}_a$ is a Poisson sum with
the same exponential hierarchy as in Prop. 7.21, so its dominant term is unique off $\mathbb R$. (iii) The
$z^{-k/2}$ factors are algebraically smaller than the competitor exponentials for $r\ge R_1(\delta)$. $\square$

The gap is the uniformity in (ii): a Laplace estimate at the non-degenerate saddle $t_*=\sqrt{z/(2\pi im)}$,
uniform for $\delta\le\lvert\arg z\rvert\le\frac\pi2-\delta$, for the weight $t^{-3/2}/\Gamma^*(t)$ — which is
not analytic at infinity, only asymptotically equal to its Stirling series — together with the $t\to0$
singularity of $t^{-3/2}$. This is the same analytic input as Lemma B / $(H_\sigma)$ of
[§8.8–8.9](08_Product_Formula_F.md#88-status-of-theorem-841-the-leading-term-is-beyond-all-orders); it is standard in principle but
not written out anywhere in the literature for this particular weight.

What (7.20) does **not** cover, and why:

- $\lvert\arg z\rvert$ close to $\frac\pi2$: the saddle $t_*$ degenerates onto the imaginary axis and the
  estimate is not uniform. At $\varphi=\frac\pi2$ one has $c_+=0$, so *all* the terms $m<0$ have the same
  modulus $\sqrt{\pi/r}$ and only stationary-phase phases; they sum to $O(1)$, not to $O(r^{-1/2})$. This is
  exactly what the numerics show: $\lvert\mathcal F(ir)\rvert$ oscillates between $2.2$ and $11.6$ for
  $0.1\le r\le60$ (§7.9.4), while the naive reading of (7.20) would give $c\sqrt{\pi/r}=7.0/\sqrt r$, i.e.
  $0.90$ at $r=60$ — a factor $4$ too small, and a factor $\sqrt r$ in general. **Correction (2026-10-28):**
  $c\sqrt{\pi/r}$ is the exact asymptotic of $\mathcal F_K$ alone, *not* of $\mathcal F$ — on the imaginary
  axis $\lvert\mathcal F_H\rvert$ is $O(1)$ and it is $\mathcal F_H$ that survives. See (7.23)–(7.24) and
  §7.9.7(a); the failure of the two-term model at $\arg z=\pm\frac\pi2$ is the failure of $\mathcal F_H$ to have
  an asymptotic expansion, not a defect of the saddle estimate for the integral.
- $\operatorname{Re}z\le-2$: this is Theorem 8.9.5, unconditionally, and it is exactly the region where the
  series $\sum_na_ne^{-z/n}$ has terms of growing modulus.
- $-2<\operatorname{Re}z<0$: neither argument applies (see (E3)).

### 7.9.4 Numerical Result 7.23 (argument principle)

The contour never crosses the cut $(-\infty,0]$, the winding number is computed on $4n$ equally spaced
points, and every rectangle is refined until $\max\lvert\Delta\arg\rvert<\pi/2$ (no aliasing). The number of
real zeros in the rectangle is known from §7.5.

| rectangle | $n$ | winding | $\#$ real zeros | $\max\lvert\Delta\arg\rvert$ | $\min\lvert\mathcal F\rvert$ on $\partial R$ |
|---|---|---|---|---|---|
| $[0.05,8]\times[0.05,6]$ | 96 | 0 | 0 | 1.32 | $9.5\cdot10^{-5}$ |
| $[0.05,8]\times[-0.3,0.3]$ | 48 | 2 | 2 | 0.53 | $1.6\cdot10^{-4}$ |
| $[0.05,20]\times[-0.5,0.5]$ | 64 | 4 | 4 | 0.62 | $3.9\cdot10^{-7}$ |
| $[0.05,20]\times[0.5,6]$ | 48 | 0 | 0 | 0.81 | $3.9\cdot10^{-7}$ |
| $[0.05,60]\times[-0.4,0.4]$ | 200 | 8 | 8 | 0.72 | $4.4\cdot10^{-13}$ |
| $[0.05,60]\times[0.4,8]$ | 100 | 0 | 0 | 1.29 | $5.3\cdot10^{-13}$ |
| $[-20,-0.05]\times[0.05,10]$ | 80 | 0 | 0 | 0.88 | $2.37$ |
| $[0.05,1]\times[-1,1]$ | 60 | 0 | 0 | 0.34 | $0.238$ |
| $[-2,-0.05]\times[10,60]$ | 80 | 0 | 0 | 0.93 | $1.98$ |
| $[-2,-0.05]\times[-60,-10]$ | 80 | 0 | 0 | 0.93 | $1.98$ |

Every winding number equals the number of real zeros inside, i.e. **no non-real zero is detected anywhere**,
including the strips $0.4<\lvert\operatorname{Im}z\rvert<8$ up to $\operatorname{Re}z=60$, the left region
$-20<\operatorname{Re}z<-0.05$, and now the whole strip $-2<\operatorname{Re}z<-0.05$ for
$10\le\lvert\operatorname{Im}z\rvert\le60$. The last two rows are conjugates of each other and return
identical winding numbers, $\max\lvert\Delta\arg\rvert$ and $\min\lvert\mathcal F\rvert$ — the internal check
$\mathcal F(\bar z)=\overline{\mathcal F(z)}$ passes at full precision.

The small values of $\min\lvert\mathcal F\rvert$ are not a near-miss. On the edges $y=\pm0.4$ the closest
approach to zero is at the known real zeros, where $\lvert\mathcal F(z_n\pm0.4i)\rvert\approx0.4\lvert\mathcal F'(z_n)\rvert$;
for $z_8=56.662$ with $\mathcal F'(z_8)=-1.10\cdot10^{-12}$ this gives $4.4\cdot10^{-13}$, which is exactly
the observed minimum. The contour is therefore passing near zeros we already know, not near new ones.

Two further portraits, both from the same evaluator:

| $ir$ | 0.1 | 0.3 | 1 | 2 | 3 | 5 | 8 | 12 | 20 | 30 | 45 | 60 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| $\lvert\mathcal F(ir)\rvert$ | 11.56 | 6.11 | 2.87 | 2.25 | 2.25 | 2.67 | 3.60 | 4.42 | 2.68 | 3.06 | 2.66 | 3.58 |

| $z$ | $-2$ | $-2+i$ | $-2+3i$ | $-3+5i$ | $-5+10i$ | $-8$ | $-8+i$ | $-8+4i$ | $-15+20i$ | $-20+10i$ |
|---|---|---|---|---|---|---|---|---|---|---|
| $\lvert\mathcal F(z)\rvert$ | 37.4 | 30.9 | 23.7 | 66.7 | 546 | $1.09\cdot10^{4}$ | $1.09\cdot10^{4}$ | $1.08\cdot10^{4}$ | $1.19\cdot10^{7}$ | $1.76\cdot10^{9}$ |
| $\lvert\mathcal F\rvert e^{-\lvert\operatorname{Re}z\rvert}$ | 5.06 | 4.19 | 3.20 | 3.32 | 3.68 | 3.66 | 3.66 | 3.61 | 3.630 | 3.631 |

The last row tends to $\pi^2/e=3.63082$ — i.e. to $\pi^2a_1$, the $n=1$ term of $F_H$ alone. This is the
sharp form of Theorem 8.9.5 and it confirms that on the left the whole function is one exponential.
Just above the cut the growth is the same: $\lvert\mathcal F(-1+0.001i)\rvert=19.28$,
$\lvert\mathcal F(-4+0.01i)\rvert=217.3$.

### 7.9.5 What remains of OP-7.2

The problem is now the conjunction of three statements.

- **(E1) Uniform saddle estimate in $\lvert\arg z\rvert\le\frac\pi2-\delta$.** Theorem-sketch 7.22, step (ii).
  This is the same lemma that Theorem 8.4.1 and hypothesis $(H_\sigma)$ of §8.9.3 already need; proving it
  once closes all three. **Update 2026-10-28:** in the $\mathcal F$ setting the lemma is now
  [Lemma B of §8.8.7](08_Product_Formula_F.md#887-lemma-b-closed-the-contour-the-cot-and-the-constant),
  reduced to a *fixed*-saddle estimate by $x=s\sqrt{z/(2\pi)}$, with its hypotheses proved there — the contour
  stays in $\operatorname{Re}x>0$ for $z>0$ (Lemma B3; scanned on a $0.05$ grid for $\lvert\arg z\rvert\le\pi/4$),
  the truncation is exponentially negligible (Lemma B4), and the amplitude is the exact identity
  $A_m=\pi^2/\sqrt{2z}$ (Proposition B5). Two caveats, both measured: the Laplace estimate itself is quoted
  (Olver Ch. 4 §7) with a non-explicit constant, and $T_1$ carries an endpoint term $\alpha f_z(1)$,
  $\alpha\approx0.027+0.020i$, which in the sector dominates the saddle once
  $2(\operatorname{Re}\sqrt{\pi z}+\operatorname{Im}\sqrt{\pi z})>\operatorname{Re}z$; so (E1) must be
  stated in two-term form, not as a single saddle.
- **(E2) The thin wedge $\lvert\arg z\rvert<\delta$.** Here both exponentials in (7.20) are comparable and the
  zeros live; what is needed is a Rouché comparison of $\mathcal F$ with the explicit model of Theorem 7.18,
  $$\mathcal F(z)\approx2c\sqrt{\frac\pi z}\,\operatorname{Re}\Bigl[e^{-2\sqrt{\pi z}(1-i)}
  \Bigl(1-\frac{\sqrt{2\pi}\,e^{-i\pi/4}}{12\sqrt z}\Bigr)\Bigr],$$
  whose zeros solve a *real* equation in $2\sqrt{\pi z}$ (a cosine with a phase shift) and hence lie on
  $\mathbb R_{>0}$; the correction moves them by $-1/12$ but cannot create a non-real pair as long as its
  relative size stays below $1$. That reading is now exact rather than heuristic: Prop. 7.18.1 with
  (7.18a)–(7.18b) identifies the correction as a *multiplicative amplitude* of relative size
  $\sqrt\pi/(12\sqrt z)$, below $1$ for $z>\pi/144$, and (7.18c)–(7.18e) show that it translates every zero by
  the same $-1/12$ and leaves the counting function untouched (§7.5.2). Numerically this is the region
  $0<\lvert\operatorname{Im}z\rvert<0.4$, $\operatorname{Re}z<60$, covered by rows 2, 3 and 5 of the table.
- **(E3) The region $-2<\operatorname{Re}z<0$.** This is now the only part of OP-7.2 that is neither proved
  nor scanned (§7.9.6–7.9.7). Three things are established there. (i) Replacing the crude
  $\sum_{n\ge2}a_n\le1-e^{-1}$ by the exact $\sum_{n\ge2}a_ne^{R/n}$ moves the threshold of
  Theorem 8.9.5 from $R>1.0827$ to $R>0.7017$ (Cor. 7.26), so the strip that a proof must cover is
  $0.70$ wide instead of $2$ — and $0.6948$ is where the triangle inequality stops *for good*, not just
  where the crude bound stops. (ii) On the line $\operatorname{Re}z=-R$ the function is
  $\mathcal F=\mathcal F_H-c\sqrt{\pi/z}\,(1+O(|z|^{-1}))$, and $\mathcal F_H(-R+iT)=\pi^2\sum_na_ne^{R/n}e^{-iT/n}$
  is a Bohr almost-periodic exponential sum with **no dominant term**: its mean square is
  $\pi^4\sum_na_n^2e^{2R/n}$ (Prop. 7.28), a positive constant, so $|\mathcal F|$ cannot tend to $0$ along
  $\operatorname{Re}z=-R$. (iii) Numerically the
  strip minimum of $|\mathcal F|$ is only a factor $1.3$–$2.7$ below that rms, an $O(1)$ margin — but the two
  pieces fail to cancel in a *structured* way: at $T\approx4$ the dip of $|\mathcal F_H|$ (down to $0.28$) is
  covered by $|\mathcal F_K|=3.49$, and at $T\approx231$ the $K$-piece adds amplitude rather than cancelling
  it ($\approx118^\circ$ between the terms). What a proof needs is
  therefore only the modulus inequality (7.24a) $|\mathcal F_H|>c\sqrt{\pi/T}$ for $0<R\le0.70$, which the
  numerics satisfies with margin $1.29$-$7.61$ on that range (and $1.29$-$40$ if $R$ is allowed up to $1.9$).
  Hence (E3) is
  not a missing technical lemma of the same kind as (E1): **it is a min-modulus problem for an explicit
  almost-periodic sum**, and the summation-by-parts (van der Corput) proposal of the previous revision is
  recorded as refuted in §7.9.7(c).

**Verdict.** OP-7.2 is not closed, and this revision does not claim it is. What has changed: the far-field
part is decoupled from the compact part; it is *proved* for $\widetilde{\mathcal F}$ (Prop. 7.21, with an
explicit sector and radius); the statement for $\mathcal F$ is reduced to one standard Laplace estimate plus
algebra; the compact region up to $\lvert z\rvert=60$ and the whole strip $10\le\lvert\operatorname{Im}z\rvert\le60$
are decided by the argument principle on ten rectangles, all of which return exactly the number of real zeros;
the left threshold improved from $\operatorname{Re}z\le-2$ to $\operatorname{Re}z\le-0.7017$ (Cor. 7.26); and
the remaining region is now known to be *structurally* different from the rest — an almost-periodic
min-modulus problem (§7.9.7), not a missing saddle estimate. No numerical counterexample to Conjecture 8.4a
exists in this material.

**Update 2026-11-14 (limit-periodicity made exact, and the certificate is "exact but empty") —
`numerics/ch_FH_minmodulus_rigor_2026-11-14.py`.** The min-modulus object is
put on a rigorous footing. On the line $\operatorname{Re}z=-R$ put $\Phi_R(T)=\mathcal F_H(-R+iT)/\pi^2=\sum_na_ne^{R/n}e^{-iT/n}$
(the $R=0$ case is tightest), and $\Phi^{[N]}(T)=\sum_{n\le N}a_ne^{-iT/n}$.
- **Limit-periodicity `[twierdzenie]`.** $\Phi^{[N]}$ is *exactly* $Q_N$-periodic with $Q_N=2\pi\operatorname{lcm}(1,\dots,N)=2\pi e^{\psi(N)}$
  (Chebyshev $\psi$), and $\|\Phi-\Phi^{[N]}\|_\infty\le\tau_0(N)=\sum_{n>N}a_n\le\sqrt{2/(\pi N)}$; hence $\Phi$ is the **uniform limit of
  periodic functions** — a Bohr limit-periodic function of spectrum $\subset\mathbb Q$ (rank 1), in contrast to the $E$/$F$ linchpin
  (rank $\aleph_0$, spectrum $\{\ln n\}$).
- **Two-sided certificate `[twierdzenie]`.** With $d_N^*=\inf_{[0,Q_N)}|\Phi^{[N]}|$ and Lipschitz $|\partial_T\Phi|\le S_1=\tfrac12$:
  $$d_N^*-\tau_0(N)\ \le\ \inf_T|\Phi(T)|\ \le\ d_N^*+\tau_0(N),$$ and a finite mesh certifies $d_N^*\ge m_{\rm mesh}-h/4$. This is *exact*
  — no equidistribution, no van der Corput: **$\inf_T|\Phi|>0$ is exactly the question "does $d_N^*$ fail to vanish?", i.e.
  $\liminf_N d_N^*>0$** (since $d_N^*\to\inf|\Phi|$ by the 1-Lipschitz dependence on the uniform limit).
- **But the naive certificate is empty `[twierdzenie+numeryka]`.** For every computable $N\le14$, $d_N^*<\tau_0(N)$ (the tail dominates
  the head floor), so the lower branch $d_N^*-\tau_0(N)$ is negative ($-0.174$ to $-0.264$); $d_N^*\asymp N^{-\gamma}$ with $\gamma\approx0.99$,
  so $d_N^*\ll\tau_0(N)\sim N^{-1/2}$ and the lower branch retreats to $0^-$.
- **The exact gap (unchanged wall).** The sandwich's lower branch uses the *sup*-norm tail $\tau_0(N)$ — i.e. the triangle — but the
  true tail $R_N=\sum_{n>N}a_ne^{-iT/n}$ *oscillates and correlates* with the head (the three-block cancellation at $T^*=758.64$, §7.9.7a); replacing
  phase by modulus is exactly what Cor. 7.26 already diagnosed. What remains is the **single Diophantine estimate (4)** — a uniform
  lower bound on the phase-aligning neighborhoods $\{T(1-1/n)/2\pi\}$ — equivalently $\liminf_N d_N^*>0$. The growth law is honest: to
  beat the threshold $c_0T^{-1/2}$ one needs $N\gtrsim1.27\,T$, so $Q_N\approx e^{1.27T}$ — astronomically beyond any scan. **(The rate
  needed by OP-7.2 is only $\min_{T\le Y}|\Phi|\gtrsim Y^{-1/2}$, weaker than $\inf>0$; the left strip $R=0$ is therefore the *safest* case
  to carry.)**

**Update 2026-11-25 (the certificate stays empty on the extended period;
`numerics/ch_minmodulus.py`).** The two-sided sandwich is extended to $N=16$ (the first genuinely new period past $N=14$):
$d_{16}^*=0.02745552$. The descent continues ($\gamma_{\mathrm{global}}\approx1.22\gtrsim1$, real and not a transient), so
$d_N^*-\tau_0(N)\to-\infty$: the sandwich remains **empty on the triangle route**, and the remaining lever is unchanged — the same rank-1
Diophantine (phase-alignment neighborhoods) estimate as the $c_B$ attainment wall, now confirmed to $N=16$.

### 7.9.6 The zeta ladder, the moments of $a_n$, and the sharp left threshold

**(a) The evaluator needed $N\gg\lvert z\rvert$, not $N=600$.** The Euler–Maclaurin/Stirling tail of §7.9.1
expands $e^{-z/n}$ in powers of $-z/n$ and is therefore valid only while $\lvert z\rvert/(N+1)\ll1$. The
first version of `numerics/ch06_zero_scan.wl` used a fixed $N=600$, which is safe for $\lvert z\rvert\lesssim60$
and silently wrong beyond. At $z=-1+8000i$ it returned $\lvert\mathcal F\rvert=473$; the truth is
$\lvert\mathcal F_H\rvert=9.47$, $\lvert\mathcal F_K\rvert=0.078$, hence $\lvert\mathcal F\rvert=9.4$. The
two "independent" forms F2 and (7.18) agreed to $20$ digits at that point **because they share
$\mathcal F_H$** — agreement of two forms is not a check when the shared part is the wrong one. The evaluator
now uses $N(z)=\max\{600,\lceil4\lvert z\rvert\rceil\}$; all numbers in §7.9 with $\lvert z\rvert\le60$ are
unchanged, the strip values of §7.9.4 and below were recomputed, and the $\lvert\mathcal F\rvert$ values
quoted in earlier drafts for $\lvert z\rvert\gtrsim100$ are withdrawn.

**Lemma 7.24 (zeta ladder).** For every $z\in\mathbb C$,
$$
\sum_{n\ge1}\frac{e^{-z/n}}{n^{3/2}}=\sum_{k\ge0}\frac{(-z)^k}{k!}\,\zeta\bigl(\tfrac32+k\bigr),
\qquad
\mathcal F_H(z)=\pi^2\sum_{k\ge0}\frac{(-z)^k}{k!}\,S_k,
\quad S_k:=\sum_{n\ge1}\frac{a_n}{n^k}.
\tag{7.21}
$$

*Proof.* For $n\ge1$, $\lvert e^{-z/n}\rvert\le e^{\lvert z\rvert}$, and $\zeta(\frac32+k)\le\zeta(\frac32)$;
hence $\sum_n\sum_k\lvert z\rvert^k\lvert e^{-z/n}\rvert n^{-3/2}/k!\le\zeta(\frac32)e^{\lvert z\rvert}\zeta(\frac32)<\infty$
and Fubini applies to $\sum_ne^{-z/n}n^{-3/2}\sum_k(-z/n)^k/k!$. $\square$

There is no analytic continuation, no boundary term and no hypothesis on $z$: (7.21) is an identity between
two entire functions. The $a_n$ version follows from $a_n=n^{-3/2}(2\pi)^{-1/2}(1+O(1/n))$ and
Theorem 8.9.5's tail estimate, or directly from the same double sum.

*Warning on truncation.* Summing the left side of (7.21) to $n\le N$ and comparing with the $k$-series
leaves a residual of exactly $\sum_{n>N}n^{-3/2}e^{-z/n}\approx2/\sqrt N$; at $N=20000$ that is
$0.01414$, and an earlier check mistook it for a failure of the identity. With the tail included the two
sides agree to $10^{-20}$: at $z=1,\,2,\,-1,\,2+i,\,-1+i$ the direct and ladder (K=60) values of
$\mathcal F_H$ are $6.4803295329911503526$, $4.8619607482547564476$, $17.692063019004771509$,
$4.5329701325602938487-1.0533243072247149526i$, $12.788813494872329611-10.157816752172405209i$.

**Proposition 7.25 (the moments are rational).** $S_0=-W(-1/e)=1$ and, for $k\ge1$,
$$
\boxed{\;S_k=\frac{1}{(k-1)!}\int_0^1(1-t)\bigl(t-1-\log t\bigr)^{k-1}\,dt\;}
\tag{7.22}
$$
In particular
$$
S_0=1,\quad S_1=\tfrac12,\quad S_2=\tfrac5{12},\quad S_3=\tfrac7{18},\quad S_4=\tfrac{1631}{4320},\quad
S_5=\tfrac{96547}{259200},\quad S_6=\tfrac{40291823}{108864000},\quad S_7=\tfrac{16870575007}{45722880000},
$$
and $S_k\downarrow a_1=e^{-1}$, with $S_k=\frac1e+a_2 2^{-k}\bigl(1+O(3^{-k})\bigr)$ and $a_2=e^{-2}$.

*Proof.* With the tree function $T(x)=\sum_{n\ge1}n^{n-1}x^n/n!=-W(-x)$, $0\le x\le1/e$, and
$\int_0^\infty u^{k-1}e^{-nu}du=(k-1)!/n^k$,
$$S_k=\frac{1}{(k-1)!}\int_0^\infty u^{k-1}\sum_{n\ge1}\frac{n^{n-1}}{n!}e^{-(1+u)n}\,du
=\frac{1}{(k-1)!}\int_0^\infty u^{k-1}\,T\bigl(e^{-1-u}\bigr)\,du ,$$
the interchange being justified by absolute convergence for every $k$ (the integrand is
$O(u^{k-1}e^{-1-u})$ at infinity). Substitute $x=e^{-1-u}=te^{-t}$, $t\in[0,1]$, i.e. $T(x)=t$ and
$u=t-1-\log t$, $du=-dx/x=-(1-t)dt/t$. As $u:0\to\infty$ corresponds to $t:1\to0$,
$$S_k=\frac{1}{(k-1)!}\int_0^1\bigl(t-1-\log t\bigr)^{k-1}t\cdot\frac{1-t}{t}\,dt
=\frac{1}{(k-1)!}\int_0^1(1-t)\bigl(t-1-\log t\bigr)^{k-1}dt .$$
The squared bracket is a polynomial in $t$ and $\log t$, and $\int_0^1t^a\log^bt\,dt=(-1)^bb!/(a+1)^{b+1}$,
so $S_k\in\mathbb Q$. The case $k=1$ gives $\int_0^1(1-t)dt=\frac12$; $k=2$ gives
$\int_0^1(t-1-\log t)(1-t)dt=\frac12-\frac1{12}=\frac5{12}$. Finally
$S_k=a_1+\sum_{n\ge2}a_nn^{-k}$ with $a_n>0$. $\square$

(7.22) was checked against the direct sum for $k\le7$: differences $4\cdot10^{-17},\dots,9\cdot10^{-22}$, and
against the Lambert-W form $S_k=\frac{1}{(k-1)!}\int_0^\infty u^{k-1}\bigl(-W(-e^{-1-u})\bigr)du$ to 18
digits. The rational identification at $k=6$ is *not* what `Rationalize` returns at tolerance $10^{-14}$
(it proposes $609902/1647887$, a near-miss); the correct denominator is $108864000=2^7 3^5 5^3 7$, which is
why a low-tolerance reconstruction fails.

**Corollary 7.26 (sharp left threshold).** Write $R=-\operatorname{Re}z\ge0$ and
$g(R)=\sum_{n\ge2}a_ne^{R/n}$. Then $\lvert\mathcal F_H(z)\rvert\ge\pi^2\bigl(e^{R-1}-g(R)\bigr)$, and

| $R$ | 0.60 | 0.65 | 0.68 | **0.6948** | 0.70 | 0.72 | 0.75 | 0.80 | 1.00 | 1.0827 | 2.00 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| $g(R)$ | $0.720986$ | $0.729343$ | $0.734435$ | $=$ | $0.737862$ | $0.741316$ | $0.746547$ | $0.755400$ | $0.792581$ | $0.808803$ | $1.029850$ |
| $e^{R-1}-g(R)$ | $-0.050666$ | $-0.024655$ | $-0.008286$ | $0$ | $0.002956$ | $0.014468$ | $0.032254$ | $0.063331$ | $0.207419$ | $0.277305$ | $1.688431$ |

The crossing is at $R_*=0.6947872944$, and $g(R)<e^{R-1}$ for $R>R_*$. With the rigorous tail bound
$\sum_{n>40}a_ne^{R/n}\le e^{R/41}(2\pi)^{-1/2}(2/\sqrt{40}+40^{-3/2})$ the same computation gives
$R_*=0.7017012668$ (40 terms), $0.6965379623$ (100 terms), $0.6950062157$ (400 terms) — monotonically down
to $0.69479$. Since $e^{R-1}-g(R)$ is increasing for $R>R_*$ (its derivative is at least $e^{R-1}-\frac12g>0$),
the statement is: for every $R_0>0.7017$ there is $Z_0(R_0)$ such that $\mathcal F(z)\ne0$ whenever
$\operatorname{Re}z\le-R_0$ and $\lvert z\rvert\ge Z_0(R_0)$ — the threshold itself cannot be made uniform in
$\lvert z\rvert$, because the bracket vanishes at $R_0=R_*$ (Theorem 8.9.5's remaining step is unchanged) —
and in the sector $\lvert\arg z-\pi\rvert\ge\delta$ for all $\lvert z\rvert\ge Z_0(\delta)$.

*Why this is the end of the road for the triangle inequality.* At $R=0.72$ the old crude bound is
$(1-e^{-1})e^{R/2}=0.90604>e^{R-1}=0.75578$, i.e. it fails exactly where the exact $g$ still works
($0.74132$). But $g(0)=1-e^{-1}=0.632>e^{-1}=0.368$: the two curves cross at $R_*$ and never meet again.
Since $\lvert\sum_{n\ge2}a_ne^{-z/n}\rvert\le\sum_{n\ge2}a_ne^{R/n}=g(R)$ is attained term by term and
uses nothing but the modulus of each term, **no estimate of that sum which discards the phases can ever give
a positive lower bound for $R<R_*=0.6948$** — not with a better tail, not with an optimal truncation, not
with the ladder (7.21), whose term-by-term bound is $g(\lvert z\rvert)\ge g(R)$, i.e. worse. Below $R_*$ the
phases $e^{-i\operatorname{Im}z/n}$ must be used. That is the content of §7.9.7.

### 7.9.7 The strip $-2<\operatorname{Re}z<0$ is not an asymptotic problem

**(a) The two pieces, separately.** The rotated form (7.18) gives $\mathcal F_K$ on the nose: expanding
$1/\Gamma^*(t)=\sum_k\gamma_kt^{-k}$ inside the integral and using $\int_0^\infty u^{2j}e^{-ru^2}du=\Gamma(j+\frac12)/(2r^{j+1/2})$
one obtains, uniformly for $\lvert\arg z\rvert\le\pi-\delta$ and $\lvert z\rvert\ge Z(\delta)$ (on the strip this
holds for $\lvert\operatorname{Im}z\rvert\ge\delta\lvert\operatorname{Re}z\rvert$, i.e. above the diagonal; the
complement $T<R$ is inside the compact region already decided in §7.9.4),
$$
\mathcal F_K(z)=-c\sqrt{\frac\pi z}\Bigl(1-\frac{1}{24z}+O(z^{-2})\Bigr),
\qquad\text{so}\qquad
\lvert\mathcal F_K(z)\rvert=c\sqrt{\frac{\pi}{\lvert z\rvert}}\bigl(1+O(\lvert z\rvert^{-1})\bigr).
\tag{7.23}
$$
*Correction 2026-10-30 (sign).* The printed version had $+c\sqrt{\pi/z}$. It cannot be right: (7.24) three
lines below has $\mathcal F=\mathcal F_H-c\sqrt{\pi/z}(1+O(1/\lvert z\rvert))$, Cor. 8.2.5 has
$\mathcal F_K<0$ on $(0,\infty)$, and the positive axis measures it - $\mathcal F_K(1),\mathcal F_K(2),
\mathcal F_K(4)=-6.7183,-4.8370,-3.4539$ against $c\sqrt{\pi/x}=6.9789,4.9348,3.4894$, i.e.
$\mathcal F_K/(-c\sqrt{\pi/x})=0.9627,0.9802,0.9898$ (status: **numerical**, $50$ digits; $\mathcal F$ from the
Abel–Plana evaluator, $\mathcal F_H$ from Prop. 8.2.2 closed by its Hurwitz tail — see the *Addendum* below and
`numerics/ch06_sign_FK_check.py`). The printed sign came from a *signed* ratio that the modulus check below
cannot distinguish, and that ratio is **not reproduced here** in the printed normalisation: with the minus sign
it reads $(\mathcal F_K/(-c\sqrt{\pi/z})-1)z=-1/24$, the second term of (7.23), whereas dividing by the printed
$+c\sqrt{\pi/z}$ would give $-2z+1/24$.
The bracket $1-1/(24z)$ is untouched by the sign question; only the overall sign changes. It is, however,
independently confirmed by the same run: the ratio above approaches $1-\frac1{24x}$ as $x$ grows,
$$
\frac{\mathcal F_K(x)}{-c\sqrt{\pi/x}}-\Bigl(1-\frac1{24x}\Bigr)=4.3\cdot10^{-3},\ 1.1\cdot10^{-3},\
2.3\cdot10^{-4},\ 4.1\cdot10^{-5},\ 1.2\cdot10^{-5},\ 4.5\cdot10^{-6}
\quad\text{at }x=1,2,4,9,16,25,
$$
i.e. $O(x^{-2})$ with a small coefficient. The modulus law $\lvert\mathcal F_K\rvert\sqrt T\to c\sqrt\pi$ is
unchanged and stands on its own.

***Addendum 2026-10-30 (a 4% artefact removed).*** The first version of this correction quoted
$0.925,\,0.927,\,0.915$ for the ratio. Those numbers were wrong, and the reason is worth recording: $\mathcal F_H$
had been summed to $900$ terms, but $a_n\sim1/(\sqrt{2\pi}\,n^{3/2})$ makes the truncation error
$2/(\sqrt N\sqrt{2\pi})$, i.e. $0.0266$ in $\sum a_n$ and $0.26$ in $\mathcal F_H$ at $N=900$. Closing the tail with
$\sum_{n>N}a_ne^{-z/n}=\frac1{\sqrt{2\pi}}\sum_kc_k\sum_j\frac{(-z)^j}{j!}\zeta(\tfrac32+k+j,N+1)$,
$c_0=1,c_1=-\frac1{12},c_2=\frac1{288}$, gives $\mathcal F_H(0)/\pi^2=\sum_na_n=1$ to $10^{-16}$ and an
$\mathcal F_H$ stable between $N=2000$ and $N=4000$ to $10^{-14}$. The corrected ratios are the ones quoted
above; the sign verdict is unaffected, since $\mathcal F_K<0$ already follows from $\mathcal F<0<\mathcal F_H$
at $x=1$ alone.

*Not re-verified here.* The original run's $\lvert\mathcal F_K\rvert\sqrt T=6.92,\dots,6.979$ at
$T=5,\dots,1280$ on $\operatorname{Re}z=-1$, and the $7$–$9$ digit version of $-1/24$ at
$z=-1+300i,\,-1+1000i,\,-1+4000i$, are inherited from the author's run. They are not reproduced with the
present evaluator, which returns values of size $10^{26}$–$10^{862}$ at those points because the $R_1$
quadrature is not adapted to the oscillation $e^{iT/x}$; only the modulus on the *positive* axis and the sign
are independent here.

This **corrects the reading** of (7.20) in §7.9.3. The "naive" estimate $c\sqrt{\pi/|z|}$ is not the asymptotic
of $\mathcal F$: it is the asymptotic of $\mathcal F_K$ alone. On the strip one has the exact decomposition
$$
\mathcal F(-R+iT)=\mathcal F_H(-R+iT)-c\sqrt{\frac\pi z}\bigl(1+O(\lvert z\rvert^{-1})\bigr),
\qquad
\lvert\mathcal F_K\rvert=c\sqrt{\frac{\pi}{T}}\bigl(1+O(T^{-1})\bigr),
\tag{7.24}
$$
so $\mathcal F=\mathcal F_H\bigl(1+O(c\sqrt{\pi/T}/\lvert\mathcal F_H\rvert)\bigr)$: the $K$-piece is a
*relative* correction of size $c\sqrt{\pi/T}/\lvert\mathcal F_H\rvert$, i.e. $O(T^{-1/2})$ only where
$\lvert\mathcal F_H\rvert$ stays bounded away from $c\sqrt{\pi/T}$ — and where the two are comparable it is
not a correction at all. An earlier draft of this section asserted the relative form with
"$\lvert\mathcal F_H\rvert\in[4.4,17.4]$" on the imaginary axis; that range is wrong. Measured on
$0\le T\le300$ with the full evaluator ($N(z)=\max\{600,\lceil4\lvert z\rvert\rceil\}$ plus the Stirling tail):

| $R=-\operatorname{Re}z$ | 0 | 0.1 | 0.25 | 0.5 | 0.7 | 1.0 | 1.9 |
|---|---|---|---|---|---|---|---|
| $\min_{10\le T\le300}\lvert\mathcal F_H\rvert$ | 0.595 | 0.879 | 1.373 | 2.416 | 3.495 | 5.64 | 18.44 |
| argmin $T$ | 231.1 | 231.2 | 231.2 | 231.2 | 231.2 | 231.2 | 231.3 |
| ratio to $c\sqrt{\pi/T}$ ($=0.459$) | 1.30 | 1.91 | 2.99 | 5.26 | 7.61 | 12.3 | 40.2 |
| $\min_{60\le T\le300}\lvert\mathcal F\rvert$ (argmin $T\approx231.3$) | 0.837 | 1.118 | 1.608 | 2.643 | 3.715 | 5.85 | 18.61 |

Two structures are visible, and they are *different* from what the rms of (7.25) suggests.

- **Near the real axis** ($T\approx4$) $\lvert\mathcal F_H\rvert$ dips to $0.280$ ($R=0.25$) and $0.831$
  ($R=0.5$), but there $\lvert\mathcal F_K\rvert=3.49\gg\lvert\mathcal F_H\rvert$, so $\mathcal F\approx
  -\mathcal F_K$ and $\lvert\mathcal F\rvert=3.23$, $4.31$ — the dip is *covered* by the $K$-piece and is
  not a threat. (For $R=1$ and $1.9$ the $T\approx4$ point still minimises $\lvert\mathcal F_H\rvert$, but
  there $\lvert\mathcal F_H\rvert=4.19$, $17.35$ exceeds $\lvert\mathcal F_K\rvert=3.44$, $3.28$.)
- **At $T\approx231$** — the genuine almost-periodic near-cancellation, and the global minimum for
  $T\ge10$ — $\lvert\mathcal F_H\rvert$ falls to $0.59$–$18.4$, while $\lvert\mathcal F_K\rvert=0.459$.
  Here the phases are *favourable*: with $\mathcal F=\mathcal F_H-\mathcal F_K$ the angle between the two
  terms at $R=0.25$, $T=231.2$ is $\approx118^\circ$, so $\lvert\mathcal F\rvert=1.65$ lies between
  $\lvert\mathcal F_H\rvert-\lvert\mathcal F_K\rvert=0.93$ and $\lvert\mathcal F_H\rvert+\lvert\mathcal
  F_K\rvert=1.84$ — the $K$-piece *adds* amplitude. The observed $\min_{60\le T\le300}\lvert\mathcal F\rvert$
  exceeds $\min\lvert\mathcal F_H\rvert$ in every column, the two minima being taken at slightly different
  points ($T\approx231.1$ for $\mathcal F_H$, $T\approx231.3$–$231.4$ for $\mathcal F$); the differences are
  small ($0.84$ vs $0.59$, $1.12$ vs $0.88$, $1.61$ vs $1.37$), which is precisely the information a proof of
  (7.24a) would have to supply *without* a computer.

Consequently a zero of $\mathcal F$ on the strip would require the *equality of moduli*
$\lvert\mathcal F_H\rvert=\lvert\mathcal F_K\rvert=c\sqrt{\pi/T}$, and the sufficient condition

$$
\lvert\mathcal F_H(-R+iT)\rvert>c\sqrt{\frac{\pi}{T}}\qquad(0<R\le0.70,\ T\ge60)
\tag{7.24a}
$$

is all that (E3) needs. Numerically (7.24a) holds with margin $1.29$-$40$ on $10\le T\le300$,
$0\le R\le1.9$, the tightest point being $R=0$, $T=231.1$; on the $R$-range actually needed,
$0<R\le0.70$, the margin is $1.29$-$7.61$ (the upper value at $R=0.7$), and at $R=0.1$ it is $1.91$.
Extending the window to $60\le T\le600$ (grid $0.02$) never lowers the sampled ratio below $1.29$, again at
$R=0$, $T=231.12$; at $R=0.25$ the minimum there is $2.38$, at $T=80.26$. This is the quantitative target of
§7.9.7(e): at the tightest point $T\approx231.2$, where $c\sqrt{\pi/T}=0.4590$, the bound sits below the rms
of (7.25) by the factor $8.75,\,9.57,\,10.97,\,13.81,\,16.69$ at $R=0,\,0.1,\,0.25,\,0.5,\,0.7$ - i.e. a
factor $9$-$17$ on the range needed, not a factor $2$, and the factor grows like $\sqrt T$ since the rms is
$T$-independent while $c\sqrt{\pi/T}\to0$. (Two paragraphs below, the sampled ratios are replaced by
*certified* lower bounds, and the window is extended to $T=8000$.)

**From sampled to certified: (7.24a) on the whole window.** A grid only samples; a statement in $T$ needs a
modulus of continuity, and Prop. 7.25 supplies it. Since
$\mathcal F_H(-R+iT)=\pi^2\sum_na_ne^{R/n}e^{-iT/n}$,
$$
\Bigl\lvert\partial_T\mathcal F_H(-R+iT)\Bigr\rvert\le\pi^2\sum_{n\ge1}\frac{a_ne^{R/n}}{n}=:\pi^2S_1(R),
\qquad S_1(0)=S_1=\tfrac12 ,
\tag{7.24b}
$$
the value at $R=0$ being exact (Prop. 7.25; $S_1(R):=\sum_na_ne^{R/n}/n$ is the $R$-deformed moment), so on a
cell $\lvert T-T_j\rvert\le h/2$
$$
\bigl\lvert\mathcal F_H(-R+iT)\bigr\rvert\ \ge\ \bigl\lvert\mathcal F_H(-R+iT_j)\bigr\rvert-\frac h2\,\pi^2S_1(R),
$$
while the threshold is largest at the left end $T_j-h/2$. With $h=0.02$ and $60\le T\le600$:

| $R$ | 0 | 0.1 | 0.25 | 0.5 | 0.7 |
|---|---|---|---|---|---|
| $\pi^2S_1(R)$ | 4.935 | 5.366 | 6.093 | 7.559 | 9.009 |
| $\min_{T}\bigl(\lvert\mathcal F_H\rvert-\frac h2\pi^2S_1\bigr)/c\sqrt{\pi/(T-\frac h2)}$ | 1.183 | 1.653 | 2.305 | 3.673 | 5.077 |
| argmin $T$ | 231.12 | 80.26 | 80.26 | 80.28 | 80.30 |

The tight point on this window is $R=0$, $T=231.12$, where the certificate reads
$\lvert\mathcal F_H\rvert\ge0.5433>0.4591=c\sqrt{\pi/(T-\frac h2)}$. So (7.24a) holds on the *continuum*
$60\le T\le600$ for $0\le R\le0.70$, not merely at the sampled points, the only residue being the
truncation error of the evaluator: the machine-precision form with $N=\lceil4\lvert z\rvert\rceil$ agrees
with the $22$-digit form to better than $10^{-12}$ relative at $T=231.1,\,758.6,\,2000,\,4000,\,8000$, for
both $R=0$ and $R=0.25$, and the Euler-Maclaurin remainder at $N=\lceil4\lvert z\rvert\rceil$ has
expansion parameter $\le\frac14$.

**The far field to $T=8000$, certified.** Beyond $T=600$ the mesh must be graded, because the dips of
$\lvert\mathcal F_H\rvert$ keep falling *between* grid points. With $h=0.02$ on $60\le T\le2000$ and
$h=0.05$ on $2000\le T\le8000$ (block (o) of `numerics/ch06_zero_scan.wl`), at $R=0$:

| window | $[60,231.2)$ | $[231.2,600)$ | $[600,1000)$ | $[1000,2000)$ |
|---|---|---|---|---|
| certified ratio | 1.183 | 1.240 | **1.155** | 3.247 |
| argmin $T$ | 231.12 | 231.20 | 758.64 | 1512.6 |
| sampled $\min\lvert\mathcal F_H\rvert$ | 0.5926 | 0.6183 | 0.3420 | 0.6320 |

| window | $[2000,4000)$ | $[4000,6000)$ | $[6000,8000]$ |
|---|---|---|---|
| certified ratio | 2.645 | 3.287 | 2.343 |
| argmin $T$ | 3624.05 | 5282.5 | 6790.4 |
| sampled $\min\lvert\mathcal F_H\rvert$ | 0.4300 | 0.4390 | 0.3218 |

The global minimum of the certificate over $60\le T\le8000$ is $1.15486$, at $T=758.64$: there
$\lvert\mathcal F_H\rvert=0.34197\ge0.29262>0.25338=c\sqrt{\pi/(758.64-\frac h2)}$. At $R=0.25$ and
$R=0.7$ the same scan gives overall ratios $2.305$ (at $T=80.26$) and $5.077$ (at $T=80.30$), so $R=0$ is
the tight case on the whole range, and (7.24a) is certified on the continuum $60\le T\le8000$ for
$R=0,\,0.25,\,0.7$ with margin at least $1.15$. (Coverage of the right end: the cells tile
$[59.99,\,8000.025]$, and the terminal cell, centred at $T=8000$ with $h=0.05$, carries ratio $45.2$, $57.0$,
$87.7$ at $R=0,\,0.25,\,0.7$; a separate run at $h=0.005$ over $[7999.95,8000]$ gives minimum
$46.1$, $58.2$, $89.6$ there. So the endpoint cannot be the minimum either.)

**Two warnings the numbers force.** (a) *A coarse grid understates the dips.* The first scan of this window
used $h=0.5$ and reported $\min\lvert\mathcal F_H\rvert=0.4795$ on $[600,1000]$, attained at $T=758.5$; the
same dip is $0.34197$ at $T=758.64$, i.e. $29\%$ lower, and its margin drops from $1.89$ to $1.35$. Since
$\lvert\mathcal F_H\rvert$ has Lipschitz constant $\pi^2S_1(R)$, a grid value at a narrow dip is an *upper*
bound on the minimum near it and can be off by any amount; two coarse scans therefore agreeing is not
evidence - the same silent-failure pattern as in (a) of §7.9.6. (b) *Even a correct mesh can be too coarse to
certify.* With $h=0.1$ on $[6000,8000]$ the certificate gives ratio $0.886<1$ at $T=6790.4$: there
$\lvert\mathcal F_H\rvert=0.32180$ exceeds the threshold $0.08469$ by $0.2371$, while the Lipschitz slack
$\frac h2\pi^2S_1(0)$ is $0.2467$ - larger. Halving the mesh to $h=0.05$ restores the ratio $2.343$. The
certificate requires
$h<2\bigl(\lvert\mathcal F_H\rvert-c\sqrt{\pi/T}\bigr)\big/\bigl(\pi^2S_1(R)\bigr)$ pointwise, which near
the dips reads $h<0.036$ at $T=758.64$ and $h<0.096$ at $T=6790.4$ - the graded mesh above satisfies it with
room to spare (the narrowest surplus-to-slack ratio in the two tables is $0.0886/0.0493=1.80$, at
$T=758.64$).

**The tight point moves once: (7.24a) gets *easier* in the far field.** The window minimum is not the global
one, and because the frequencies $1/n$ are incommensurable the minimum of $\lvert\mathcal F_H\rvert$ keeps
probing new configurations. On $[60,600]$ the tight point is $T=231.12$ (ratio $1.183$); on $[60,8000]$ it
is $T=758.64$ (ratio $1.155$), only $2.4\%$ tighter, and beyond $T=758$ every certified ratio in the two
tables of the preceding paragraph is $\ge2.34$. The sampled margins
$\lvert\mathcal F_H\rvert\sqrt T/(c\sqrt\pi)$ at the dip locations are $1.29$ ($T=231.12$), $1.35$
($758.64$), then $3.52,\,3.71,\,4.57,\,3.80$ at $T=1512.6,\,3624,\,5282.5,\,6790.4$ (the coarse grid of
§7.9.7c sampled $0.5949$ at $T=231.1$, hence $1.30$ there; the refined dip is $0.59265$ at $231.12$).

The drift is slow: from $0.5926$ at $T=231.12$ to $0.3218$ at $T=6790.4$, a factor $1.84$ over a factor
$29.4$ in $T$, whereas $T^{-1/2}$ would give $5.42$ - the competitor $c\sqrt{\pi/T}$ loses ground by a
factor $2.9$. Two consequences, both structural. (i) For $T\ge2000$ inequality (7.24a) only asks for
$\lvert\mathcal F_H\rvert>0.1159$ at $T=2000$, falling to $0.0780$ at $T=8000$, and the sampled minima
exceed it by a factor $3.5$-$4.6$; the certified surplus is still $\ge2.3$ times the threshold. (ii) A proof
of (7.24a) therefore splits into a *finite* window $T\le T_0$ with $T_0\approx1000$, where the margins are
$1.15$-$1.25$ and a Kronecker-type effective almost periodicity is the natural tool, and a statement about
$T>T_0$, where the margins are already $\ge2.3$. The latter must **not** be posed as
"$\inf\lvert\mathcal F_H\rvert>0$": nothing in this section
decides whether the range closure of the almost-periodic sum contains $0$ (if it does, the infimum is $0$,
attained only at Kronecker-large $T$), and that question is irrelevant anyway. What (7.24a) needs is a
*rate*: $\min_{T\le T_{\max}}\lvert\mathcal F_H\rvert\gtrsim T_{\max}^{-1/2}$, i.e. the value set cannot
descend toward $0$ faster than the threshold descends in the time available. That is a Diophantine statement
about the frequencies $1/n$ - precisely where effective almost periodicity enters - and the observed drift
(one factor in $1.84$ over $29$ in $T$, against $5.4$ for $T^{-1/2}$) is almost three times slower than the
borderline rate.

**(b) Proposition 7.28 (the mean square is explicit).** Fix $R>0$. The function
$T\mapsto\mathcal F_H(-R+iT)=\pi^2\sum_{n\ge1}c_ne^{iT/n}$, $c_n=a_ne^{R/n}>0$, is Bohr almost periodic,
and
$$
M_R:=\lim_{s\to\infty}\frac{1}{2s}\int_{-s}^{s}\bigl\lvert\mathcal F_H(-R+iT)\bigr\rvert^2dT
=\pi^4\sum_{n\ge1}a_n^2e^{2R/n}.
\tag{7.25}
$$

*Proof.* $\sum_na_ne^{R/n}<\infty$, so the series converges uniformly in $T$; for a finite sum with distinct
frequencies $1/n$ every cross term is a bounded oscillatory integral divided by $s$, and uniform convergence
transfers the identity to the limit. $\square$

In particular $\mathcal F_H$, and hence $\mathcal F$, does **not** tend to $0$ on any line
$\operatorname{Re}z=-R$: the mean of $\lvert\mathcal F_H\rvert^2$ is a positive constant. Checking (7.25)
numerically over $T\in[0,600]$ (step $0.1$):

| $R$ | 0.25 | 0.5 | 1.0 | 1.5 | 1.9 |
|---|---|---|---|---|---|
| $\pi^4\sum a_n^2e^{2R/n}$ | 25.328 | 40.261 | 104.197 | 275.328 | 604.402 |
| empirical mean of $\lvert\mathcal F_H\rvert^2$ | 25.484 | 40.382 | 104.201 | 275.096 | 603.815 |
| rms $\bigl(\pi^4\sum a_n^2e^{2R/n}\bigr)^{1/2}$ | 5.03 | 6.35 | 10.21 | 16.59 | 24.58 |
| $\min_{3\le T\le200}\lvert\mathcal F(-R+iT)\rvert$ | 1.864 | 2.908 | 6.134 | 11.718 | 18.924 |
| (argmin $T$) | 145.6 | 145.6 | 145.55 | 145.55 | 145.5 |
| ratio min/rms | 0.37 | 0.46 | 0.60 | 0.71 | 0.77 |

The empirical mean reproduces the prediction to $0.6\%$, the residual being the slow cross-terms
$e^{iT(1/n-1/m)}$ with $1/n-1/m\lesssim1/s$. The last three rows are the point: in the window
$3\le T\le200$ the strip minimum is a factor $1.3$–$2.7$ below the rms, an $O(1)$ margin, and it is reached
at the *same* $T\approx145.6$ for all five $R$ — a cancellation among the phases $e^{-iT/n}$, independent of
the weights $e^{R/n}$, exactly as an almost-periodic sum behaves. (Extending the window to $T\le300$ moves
the minimum only to $1.61$ at $R=0.25$, $T=231.3$: there are two comparable near-cancellations, at $T\approx146$
and $T\approx231$, and neither comes close to zero.) At $T=145.6$, $R=0.25$, one has
$\lvert\mathcal F_H\rvert=2.25$ against $c\sqrt{\pi/T}=0.578$, and $\lvert\mathcal F\rvert=1.86$ is close to
the *difference* $1.67$ of the two moduli: here they nearly cancel, which is what produces this row. At the
deeper dip $T\approx231$ the $K$-piece adds amplitude instead (§7.9.7a), so the minimum of $\lvert\mathcal F\rvert$
there is larger than the minimum of $\lvert\mathcal F_H\rvert$. Compare the far field, where the margin is
$\exp\{-c\sqrt r\}$ (Prop. 7.21).

**(c) Why summation by parts cannot supply the missing lower bound.** The only way such an estimate could enter
is the scheme "keep one term, bound the rest", i.e. one would need
$$
\Bigl\lvert\sum_{n\ge2}a_ne^{R/n}e^{-iT/n}\Bigr\rvert<a_1e^{R},
$$
and van der Corput's task is to bound the left side. Two facts block it.

- *The mass is wrong already.* The remainder has mass $g(R)=\sum_{n\ge2}a_ne^{R/n}$, and
  $g(0)=0.632>e^{-1}=0.368$: no phases-free bound on it can be small enough, which is Cor. 7.26.
- *The phases do not help where the mass is.* Split at $N=\lfloor\sqrt T\rfloor$, where the phase increment
  $T/n^2$ between consecutive terms falls through $1$: below $N$ the phases turn fast, above $N$ they turn
  slowly. At $T=231.2$ the masses are $0.463$ for $n\le15$ and $0.203$ for $n>15$, so almost all the mass is
  on the *lower* block — precisely the block whose exponential sum is *not* small: measured
  $\bigl\lvert\sum_{n\le\sqrt T}e^{-iT/n}\bigr\rvert=1.80,\,2.19,\,3.41,\,4.78$ at $T=60,\,146,\,231,\,600$,
  against the second-derivative bound $T^{1/4}=2.78,\,3.48,\,3.90,\,4.95$ (the increments fall to $1$ rad at
  the top of the block, so the oscillation never completes there). With the total variation of the weights on
  that block, $\approx a_2e^{R/2}=0.15$, partial summation gives $0.15\,T^{1/4}+0.8\,T^{-1/4}$ for the
  remainder — unbounded, and larger than the trivial mass bound $g(R)$ from $T\approx400$ on. **Summation by
  parts is not merely insufficient here, it is weaker than the triangle inequality.**

Numerically the cancellation is neither between the two blocks nor inside the lower one. At $T=231.2$,
$R=0.25$: $\pi^2\sum_{2\le n\le15}=3.06$ (67% of that block's mass), $\pi^2\sum_{n\ge16}=0.53$ (26% of its
mass), $\pi^2\sum_{n\ge2}=3.28$, while the single term is $\pi^2a_1e^{R}=4.66$ and $\lvert\mathcal
F_H\rvert=1.38$. The remainder keeps half of its mass and the near-cancellation is with the first term
alone — a mechanism that a *block* estimate cannot see.

**(d) Refuted route: positivity of $\operatorname{Im}\widetilde{\mathcal F}$ in $\mathbb H$.** The
$Y_e$-cancellation gives the exact cut-value $\operatorname{Im}\widetilde{\mathcal F}(-x+i0)=c\sqrt{\pi/x}>0$
(verified: $13.9577277$ against $c\sqrt\pi=13.9577284$ at $x=1$, $6.9789$ at $x=4$), and $\widetilde{\mathcal F}$
is real on the axis. Had $\operatorname{Im}\widetilde{\mathcal F}>0$ held in the upper half-plane, the
argument principle (or a Nevanlinna/maximum-modulus argument) would have killed every non-real zero at once.
It fails: $\operatorname{Im}\widetilde{\mathcal F}=-5.50$ at $-1+i$, $-4.17$ at $-1.5+0.5i$, $-0.86$ at $3i$,
$-22.0$ at $-1.9+20i$. The boundary identity is exact and worth keeping; the positivity is false, and with it
the whole maximum-principle route.

**(e) Conclusion for (E3).** What a proof now needs is a single statement, (7.24a), about the exponential sum
$\pi^2\sum_na_ne^{R/n}e^{-iT/n}$: $\lvert\mathcal F_H(-R+iT)\rvert>c\sqrt{\pi/T}$ for $0<R\le0.70$ and
$T\ge60$ — that is $\lvert\mathcal F_H\rvert>0.90$, since the window $T\le60$ is already closed numerically
by the rectangles $[-2,-0.05]\times[10,60]$ and $[-20,-0.05]\times[0.05,10]$ of §7.9.4. Three of the four
natural tools are spent — the triangle inequality stops at $R_*=0.6948$ (§7.9.6), summation by parts gives
only $O(T^{1/4})$ on the block that carries the mass (§7.9.7c), and positivity dies at $-1+i$ (§7.9.7d).
What remains is min-modulus theory for almost-periodic
functions, where the coefficients $a_n=n^{n-1}e^{-n}/n!$ are special enough (Prop. 7.25: the moments are
rational) that a Kronecker-type effective almost periodicity might be sharp enough to certify the strip on a
finite window. This is recorded as open. The target is now quantitatively mild and explicit, and
(7.24a) is no longer merely sampled: (7.24b) makes it a *continuum* statement on $60\le T\le8000$ for
$R=0,\,0.25,\,0.70$ (margin $\ge1.15$, certified at $R=0$, $T=758.64$; the tight point moves once, from
$T=231.12$ with margin $1.18$ to $T=758.64$ with margin $1.15$, and beyond $T=758$ the certified margins are
$\ge2.3$; §7.9.7a). At $T\approx231.2$ the required inequality asks
for $\lvert\mathcal F_H\rvert>0.4590$ where the rms of (7.25) is $4.01$-$7.66$ on $0\le R\le0.70$ (measured
margin $1.29$-$7.61$), i.e. the bound is a factor $9$-$17$ *below* the rms - not the factor $\sim2$ that a
"no near-cancellation" statement would demand - and the factor improves like $\sqrt T$ while the threshold
itself decays as $T^{-1/2}$. So the open core is a *rate*, not an infimum: $\min_{T\le T_{\max}}\lvert\mathcal
F_H(-R+iT)\rvert\gtrsim T_{\max}^{-1/2}$ - a Diophantine statement about the frequencies $1/n$, plus the
finite window $60\le T\le1000$ with margins $1.15$-$1.25$. (Asserting $\inf_{T}\lvert\mathcal F_H\rvert>0$
instead would be both unproved and unnecessary; §7.9.7a explains why.)

### 7.9.8 Hadamard sum rules of the ladder object: three zero families

Lemma 7.24 makes $S(z)=\sum_n n^{-3/2}e^{-z/n}$ entire, so
$$
H(w):=wS(w^2)-\sqrt\pi,\qquad
\frac{H(w)}{H(0)}=1-\frac{w}{\sqrt\pi}\sum_{j\ge0}\frac{(-1)^jw^{2j}}{j!}\zeta\bigl(\tfrac32+j\bigr),
\qquad H(0)=-\sqrt\pi,
\tag{7.26}
$$
is **entire in $w$**, with real coefficients ($H(\bar w)=\overline{H(w)}$) and, by (7.15), equal to
$2\sqrt\pi\sum_m e^{-2\sqrt{\pi m}w}\cos(2\sqrt{\pi m}w)$ in the sector $\lvert\arg w\rvert<\frac\pi4$.
Its growth is directional: exponentially small in that sector ($wS(w^2)\to\sqrt\pi$ cancels to all orders,
Theorem 8.8.1) but $\lvert H(iT)\rvert\sim Te^{T^2}$, since $S(-T^2)\sim e^{T^2}$; hence $H$ has **order 2**.

*Zeros.* For $\operatorname{Re}w>0$ the branch $\sqrt{w^2}=w$ gives $H(w)=\frac wc\widetilde{\mathcal F}(w^2)$, so
these zeros correspond bijectively to the zeros of $\widetilde{\mathcal F}$; numerically they split into the real
family A (the list of Theorem 7.18, $w_k=\sqrt{z_k}$) and the off-axis family C, i.e. **$\widetilde{\mathcal F}$
does have non-real zeros**, at $z=2.80009+19.61760i$ and $z=1.61784+31.98159i$ (with the conjugates; near field,
$r\approx19.8$ and $32$). Prop. 7.21 is not contradicted: at $\arg z\approx0.455\pi$ its threshold is
$R(\delta)\approx89>32$. For $\operatorname{Re}w<0$, writing
$w=-u$ with $\operatorname{Re}u>0$, the condition is $uS(u^2)=-\sqrt\pi$, i.e.
$H(-u)=-2\sqrt\pi\bigl[\Sigma(u)+1\bigr]$ with $\Sigma(u)=\sum_m e^{-2\sqrt{\pi m}u}\cos(2\sqrt{\pi m}u)$:
**these are not zeros of $\widetilde{\mathcal F}$**, and Prop. 7.21 (a statement about $\widetilde{\mathcal F}$)
says nothing about them.

**Theorem 7.34 (Hadamard/Newton sum rules).** The real zeros alone have linear density
($w_n\sim\frac{\sqrt\pi}{2}(n+\frac12)$, Theorem 7.18), so $\sum_k\lvert w_k\rvert^{-1}=\infty$ and the genus is
forced to be $2$; with $\sigma_m:=\sum_kw_k^{-m}$ and $\ell_m:=[v^m]\log\bigl(H(v)/H(0)\bigr)$,
$$
\log\frac{H(w)}{H(0)}=q_1w+q_2w^2-\sum_{m\ge3}\frac{\sigma_m}{m}w^m
\qquad\Longrightarrow\qquad
\boxed{\;\sigma_m=-m\,\ell_m\quad(m\ge3),\qquad q_1=\ell_1=-\frac{\zeta(3/2)}{\sqrt\pi},\quad
q_2=\ell_2=-\frac{\zeta(3/2)^2}{2\pi}\;}
\tag{7.27}
$$
($\sigma_1,\sigma_2$ are *not* determined: the divergence and the genus-2 constant absorb them). Explicitly
$$
\sigma_3=\frac{\zeta(3/2)^3}{\pi^{3/2}}-\frac{3\zeta(5/2)}{\sqrt\pi}=0.9311500682\ldots,\qquad
\sigma_4=\frac{\zeta(3/2)^4}{\pi^2}-\frac{4\zeta(3/2)\zeta(5/2)}{\pi}=0.2568918825\ldots
$$

**Numerical Result 7.35 (the zeros of $H$ do not respect $\widetilde{\mathcal F}$).** The real zeros alone
give $\sigma_3^{\rm real}=0.6334617$ — exactly $0.61887550$ from the six zeros with $\lvert w\rvert<7.2$ plus
$0.0145862$ from the density tail model $(2/\sqrt\pi)^3\zeta(3,7.5)$ — which is short of (7.27) by $0.2977$,
an order of magnitude more than the entire remainder $+0.02972674$ carried by *all* zeros with
$\lvert w\rvert>7.2$. Newton's
method on the entire $H$ (35 digits, polar seed grid; `numerics/ch07_H_zeros_full.py`) finds in
$\lvert w\rvert<7.2$ exactly 22 zeros, in three families:

| family | $\arg w/\pi$ | first members |
|---|---|---|
| A: real, $=\sqrt{z_k}$ (Thm 7.18) | $0$ | $1.29161860$, $2.21721400$, $3.10463602$, $3.98836154$, $4.87407952$, $5.76042570$ |
| B: $wS(w^2)=+\sqrt\pi$ ($\operatorname{Re}w<0$) | $0.718\to0.753$ | $-1.29019026\pm1.57746236i$, $-2.24509464\pm2.24063198i$, $-2.89996312\pm2.88606866i$, $-3.37205584\pm3.32487330i$, $-3.86854127\pm3.81921377i$, $-4.20640021\pm4.12918967i$ |
| C: $\operatorname{Re}w>0$, $z=w^2$ off $\mathbb R_{>0}$ | $0.227\to0.242$ | $3.36277495\pm2.91687656i$, $4.10123872\pm3.89901544i$ |

| family | $\#$ | $\sum w_k^{-3}$ | $\sum w_k^{-4}$ |
|---|---|---|---|
| A | 6 | $0.61887550$ | $0.41807836$ |
| B | 12 | $+0.30202532$ | $-0.14165134$ |
| C | 4 | $-0.01947749$ | $-0.00683012$ |
| A+B+C | 22 | $0.90142332$ | $0.26959690$ |
| remainder $\lvert w\rvert>7.2$ (by (7.27)) | — | $+0.02972674$ | $-0.01270502$ |
| total | | $0.93115007=-3\ell_3$ ✓ | $0.25689188=-4\ell_4$ ✓ |

**Check with no zeros at all.** The contour identity
$$
\frac{1}{2\pi i}\oint_{\lvert w\rvert=R}\frac{H'(w)}{H(w)}w^{-m}\,dw=\sum_{\lvert w_k\rvert<R}w_k^{-m}+m\ell_m,
\qquad
H'(w)=\sum_{j\ge0}\frac{(-1)^j}{j!}(2j+1)\zeta\bigl(\tfrac32+j\bigr)w^{2j},
\tag{7.28}
$$
evaluated at $R=5$ with 1920 trapezoid points gives $-0.043110604736729$ for $m=3$, against
$\sum_{\lvert w_k\rvert<5}w_k^{-3}+3\ell_3=-0.043110604736729$ computed from the 15 listed zeros: agreement
$1.3\cdot10^{-21}$ ($4\cdot10^{-22}$ for $m=4$; the same at $R=4.6,\,5.2,\,6.2$). The argument principle gives
winding numbers $4,8,15,22$ at $R=3,4,5,6$, matching the list, so the list is complete in $\lvert w\rvert<6.2$.

**Geometric reading.** Family B appears to accumulate on $\arg w=\pm\frac34\pi$, family C on
$\arg w=\pm\frac14\pi$ (the drift $0.718\to0.753$ and $0.227\to0.242$ is consistent with those limits but two
members of C are not a proof; see [Problem 14.39](14_Open_Problems.md#problem-1439-the-three-zero-families-of-the-ladder-object-h-asymptotics-and-the-constant-q_2)) —
the two rays on which one of the exponentials $e^{-2\sqrt{\pi m}w(1\mp i)}$ stops decaying, so that the pair
hidden in $wS(w^2)\pm\sqrt\pi$ can balance. In the $z=w^2$ plane these are $\arg z=\pm\frac\pi2$, i.e. the
boundary of the sector covered by Prop. 7.21.

**Consequence: zeros do not generate zeta relations.** Since $q_1,q_2$ are *precisely* $\ell_1,\ell_2$ and
(7.27) is an identity between Taylor coefficients of one entire function, substituting zeros of
$\widetilde{\mathcal F}$ (or of $H$) into the ladder returns the ladder; and Result 7.35 shows it is not even a
statement about the zeros of $\widetilde{\mathcal F}$ alone. Hadamard's theorem is a bijection between
(zero set $+$ two constants) and the coefficient sequence $\{\zeta(\frac32+j)\}_{j\ge0}$, so
$\sigma_3=\zeta(3/2)^3/\pi^{3/2}-3\zeta(5/2)/\sqrt\pi$ restates the Taylor series of $\widetilde{\mathcal F}$
rather than constraining it. The substantive input stays where [Appendix A2](A2_HalfZeta_Cancelation.md) put it:
half-integer zeta values enter as *coefficients by construction* (Lemma 7.24), not as output.

*Numerics:* `numerics/ch07_H_zeros_full.py` (Newton, three families), `numerics/ch07_H_sumrule_contour.py`
(7.28) and the winding numbers, `numerics/ch07_H_zero_families.py` (the decomposition table),
`numerics/ch07_sumrule_closed_forms.py` (the closed forms of $\ell_1,\dots,\ell_4$, $q_1$, $q_2$, $\sigma_3$,
$\sigma_4$ to 40 digits against the series),
`numerics/ch07_Ftilde_zero_scan.py` (no zero of $\widetilde{\mathcal F}$ off the axis in the box
$\lvert\operatorname{Re}z\rvert<16$, $0<\operatorname{Im}z<8$ — family C sits at
$\operatorname{Im}z\approx20$ and $32$, outside that box, which is why that scan could not see it).

---

*Numerics:* `numerics/ch06_hankel_checks.wl` covers (7.12)–(7.13), the tail table, (7.15)–(7.16), the zeros of
$\widetilde{\mathcal F}$ and (7.17); `numerics/ch06_zero_scan.wl` covers §7.9: the evaluator (7.18) with
$N(z)=\max\{600,\lceil4\lvert z\rvert\rceil\}$, its validation, the magnitude portraits, the ten
argument-principle rectangles, the check of (7.19) behind Proposition 7.21, the normalisation of (7.20), the
ladder (7.21) and the moments (7.22) behind Lemma 7.24 / Prop. 7.25, the threshold table of Cor. 7.26, the
$\mathcal F_K$ law (7.23), the mean square (7.25) and the strip scan of §7.9.7, including the block-split check
of §7.9.7c, the Lipschitz certificate (7.24b) with mesh $0.02$ (block m) and the certified windowed minima to
$T=8000$ on the graded mesh $0.02/0.05$ (blocks n, o). Older scripts are still valid
for F2–F5: `numerics/ch07_bessel_ladder_*.py` and `numerics/ch07_structure_check.wl`.
