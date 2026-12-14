# 6. Connections to the Riemann Zeta Function

*Status: condensed main-line chapter. Declared formulas that still require re-verification are marked explicitly below; withdrawn proofs are retained only in the archive.*

This chapter isolates four structural connections: the formal half-integer ladder, the global identity $\zeta=\zeta_*-R$, the triple unification of $E(m)$, and convergent Borel/coverage representations. The cancellation narrative for $\mathcal F$ belongs to Chapters 7–10 and is not reproduced here.

*The pre-edit text, including numerical tables, proof drafts, and secondary variants, is archived in [Thrash/X_06_Zeta_Connections_supplement.md](Thrash/X_06_Zeta_Connections_supplement.md).*

---

## 6.1 Key Identity and the Global $\zeta_*$ Bridge

**Theorem 6.3 (formal key identity).** For every integer $m\geq1$,

$$\sum_{k=0}^{\infty}\frac{C[2k]\,\Gamma(\frac12+k)(-1)^{k+m}}
{\pi\,2^{\frac12+m-k}\Gamma(m+1)}\,
\zeta\!\left(\frac32+k-m\right)=\frac{C[2m-1]}{2m}.$$

*Proof sketch.* Compare integer-power coefficients in two formal expansions of $W(-e^{-1-z})$ at $z=0$. The polylogarithm form gives

$$
\begin{aligned}
W(-e^{-1-z})={}&\sum_{k=0}^{\infty}
\frac{2C[2k]}{(1+2k)2^{1/2-k}}z^{k+1/2}\\
&+\sum_{n=0}^{\infty}\frac{(-z)^n}{n!}
\sum_{k=0}^{\infty}
\frac{C[2k]\Gamma(\frac12+k)(-1)^{k+1}}
{\pi2^{1/2-k}}\zeta\!\left(\frac32+k-n\right),
\end{aligned}
$$

whereas the Jeffrey–Murdoch/Nemes Puiseux expansion gives

$$W(-e^{-1-z})=-1-\sum_{i=1}^{\infty}\frac{C[2i-1]}{2i}(2z)^i
+\sum_{i=0}^{\infty}\frac{C[2i]}{2i+1}(2z)^{i+1/2}.$$

Equating integer-power coefficients proves the formal identity. $\square$

**Warning.** The $k$-sum is not an ordinarily convergent series: $\zeta(3/2+k-m)\to1$, while its coefficient does not supply convergence. It is a formal coefficient identity, not a numerical summation prescription.

**Remark 6.3.1 (completed interpretation).** With inverse-Stirling coefficients $r_j$, the completed object is

$$\zeta_*(s)=\sum_{n\ge1}\frac{n^{-s}}{\Gamma^*(n)}
=\sum_{j\le J}r_j\zeta(s+j)+\sum_{n\ge1}n^{-s}e_J(n),$$

where the finite-$J$ remainder is defined by the second equality. The associated Jonquière formula

$$\operatorname{Li}_{1/2}(e^{-z})=\sqrt\pi z^{-1/2}
+\sum_{n\ge0}(-1)^n\zeta\!\left(\frac12-n\right)\frac{z^n}{n!}$$

locates the same half-integer lattice in the polylogarithm coefficients.

**Remark 6.3.2 (verification of the corrected chain; script `ch_pasted_chain2`).** The chain obtained from the corrected first identity (with $\Gamma(i)$, not $\Gamma(i+1)$, in the denominator), the $Y_o$ series, and the polylog/Jonquière replacement was verified end-to-end (`numerics/ch_pasted_chain2_2026-12-14.py`, mpmath dps 40–60, exact `Fraction` coefficients):

1. **Algebraic exactness.** With the corrected $\Gamma(i)$ version, the $Y_o$ series cancels $\Gamma(i)$ and reproduces the middle form coefficient-for-coefficient; the polylog replacement expands (Jonquière) to exactly the inner $2^{-j}$-weighted ladder, absorbed by the $2^k$ of the Bose integral. The chain is algebraically exact and self-consistent end-to-end.
2. **The polylog step is exact, not merely convergent.** For $k=0..6$ and $z=\tfrac12,1$ the inner $j$-ladder and the polylog form agree to $\le3.4\cdot10^{-41}$.
3. **The LHS closed form is exact and convergent.** $\sum_{i\ge1}\tfrac{C[2i-1]}{2}z^i=\tfrac z2\,\kappa(\tfrac z2)=\tfrac z4\bigl[1-B(-\tfrac z2)\bigr]$ with $B(w)=\sum_{m\ge1}E(m)w^{m-1}/(m-1)!$, verified to $\le1.15\cdot10^{-41}$ at $z=\tfrac12,1,2$; radius $4\pi$ in $z$, since $E(m)\sim(m-1)!/(2\pi)^m$ (non-factorial) gives $B$ radius $2\pi$.
4. **The corrected first identity remains formal/Gevrey-1.** The correction fixes the *algebra* (the $Y_o$-series cancellation), not convergence: the outer $k$-ladder has term ratios $|t_{k+1}/t_k|\to(k+\tfrac12)/(2\pi)$, optimal truncation $K^\ast=6\approx2\pi$ with errors $3$–$4\times$ the smallest term (alternating) — same status as the Warning above. A naive $\mathbb R_+$ Borel test evaluated by the transform's own Taylor series is ill-posed beyond the radius $2\pi$; $B_i(u)=\frac{2^{-\frac12-i}(-1)^i}{\sqrt\pi\Gamma(i)}\sum_n n^{i-\frac32}\Phi(-u/n)$ (with $\Phi(w)=\sum_k\gamma_k w^k/k!$) is analytic on $\mathbb R_+$ and grows like $\log u$, so the $\mathbb R_+$ Borel–Laplace integral converges, but whether its value equals $C[2i-1]/2$ (median vs lateral prescription) stays open. The completion devices of Remark 6.3.1 and Corollary 8E.2 remain the correct tools.
5. **The $\zeta_*-\zeta$ use is confirmed with one qualification.** Theorem 1, Corollary 3 of `NOTE_D_proof_2026-12-13.md` realizes $(\zeta_*(s)-\zeta(s))/\sqrt{2\pi}=R(s)/\sqrt{2\pi}$ as a convergent double integral with coefficients $c_k=k^{-s}$, which satisfy $\sum|c_k|/k<\infty$. The block-3 Bose moments $2^kC[2k]\Gamma(\tfrac12+k)\sim k!/(2\pi)^k$ (the duplication identity $\Gamma(k+\tfrac12)2^kC[2k]=\sqrt\pi\,\gamma_k$ weights the ladder by $\gamma_k$, the even/Stirling sector) fail that condition — the convergent reading needs the Borel completion.

*Source: `numerics/ch_pasted_chain2_2026-12-14.py`, `ch_pasted_borel2_2026-12-14.py` (Blocks A–D, E2); verdict note `notes/NOTE_pasted_sums_verdict_2026-12-14.md`.*

**Proposition 6.4 (supporting Bose fold).** For $\operatorname{Re}s>1$,

$$\zeta(s)=\frac1{\Gamma(s)}\int_0^\infty\frac{t^{s-1}}{e^t-1}\,dt
=\frac1{\Gamma(s)}\int_0^\infty t^{s-2}
\left[1+q\!\left(\frac t2\right)-\frac t2\right]dt,$$

and Möbius inversion gives

$$e^{-t}=\sum_{n\ge1}\mu(n)\frac1{e^{nt}-1}.$$

Denominator inversion (Type A) annihilates the Bose ladder; argument scaling (Type B) instead produces the zero-bearing Mellin multiplier $1/\zeta(s)$. These are different operations.

**Theorem 6.7 (global tree bridge).** The tree coefficients satisfy

$$a_n=\frac{n^{n-1}e^{-n}}{n!}
=\frac1{\sqrt{2\pi}\,n^{3/2}\Gamma^*(n)}
=\frac{Y_e(-1/n)}{\sqrt{2\pi}\,n^{3/2}},$$

and hence $\sqrt{2\pi}\sum_n a_nn^{3/2-s}=\zeta_*(s)$. Subtracting the Dirichlet series term by term gives

$$\boxed{\quad
\zeta(s)=\zeta_*(s)-R(s),\qquad
R(s):=\sum_{n\ge1}n^{-s}\left(\frac1{\Gamma^*(n)}-1\right). \quad}$$

Since $1/\Gamma^*(n)-1\sim-1/(12n)$, $R(s)$ converges absolutely for $\operatorname{Re}s>0$. Equivalently $\zeta_*=\zeta+R$: $\zeta_*$ is a convergent-correction perturbation of $\zeta$.

**Theorem 6.7a (triple unification, rational lower branch).** For every $m\ge2$,

$$\boxed{\quad
E(m)=\frac2{\sqrt{2\pi}}\zeta_*\!\left(\frac32-m\right)
=(-1)^m(m-1)!\,2^mC[2m-1]
=-\Gamma(m)\operatorname*{Res}_{u=0}(u+\log(1-u))^{-m}. \quad}$$

Consequently $E(m)\in\mathbb Q$ for all $m\ge1$. The case $m=1$ is the lone branch-arc exception,

$$E(1)=-\frac13=\frac{\zeta_*(1/2)}{\sqrt{2\pi}}.$$

The upper half-integer branch instead consists of the rational tree moments $\zeta_*(3/2+m)=\sqrt{2\pi}M_m$. See [Remark 11.4.1](11_Ye_Injection_AbelPlana.md) for the derivation.

---

## 6.2 Expansion of $Y_o$ in Zeta Values

**Theorem 6.6 (formal zeta expansion).** Let

$$P_e(t,m)=\frac1{\sqrt\pi}\sum_{k=0}^{m-1}C[2k]\Gamma\!\left(\frac12+k\right)(2t)^k,
\qquad P_e(t,0)=0.$$

Then, as a formal asymptotic identity,

$$Y_o(t)=Y_e(t)\sum_{m=0}^{\infty}\frac{(-1)^{m+1}t^{m+1/2}}\pi
\zeta\!\left(\frac12-m\right)
-\sum_{m=1}^{\infty}\frac{(-1)^mt^{1/2-m}}\pi
\zeta\!\left(\frac12+m\right)P_e(t,m).$$

The starting point is Nemes' product identity

$$\boxed{\quad Y_e(-1/z)Y_o(1/z)=\frac{2\Gamma(1+z,z)}{\Gamma(1+z)}-1, \quad}$$

and the asymptotic expansion of the incomplete-gamma ratio. This also leads to the formal bilateral ratio

$$\frac{Y_o(z)}{Y_e(z)}=
\sum_{n=-\infty}^{\infty}\frac{(-1)^{n+1}}\pi
\zeta\!\left(\frac12-n\right)z^{n+1/2}.$$

**Proof-status caveat.** The algebraic rearrangement from Nemes' expansion to the bilateral ratio is not fully written out here and remains to be re-verified. The rigorous form of the $n\ge0$ half is the Mellin/coverage identity

$$\sum_k\frac{k^{-1/2}}{1+kz}=\pi z^{-1/2}
+\sum_{n\ge0}(-1)^n\zeta\!\left(\frac12-n\right)z^n,$$

interpreted asymptotically for the zeta series.

**Theorem 6.6.1 (formal bilateral representation).** Algebraically rearranging Theorem 6.6 gives

$$Y_o(z)=Y_e(z)\sum_{n=-\infty}^{\infty}\frac{(-1)^{n+1}}\pi
\zeta\!\left(\frac12-n\right)z^{n+1/2}
+\sum_{i=1}^{\infty}\frac{(-1)^i\zeta(\frac12+i)}\pi
(Y_e(z)-P_e(z,i))z^{1/2-i}.$$

The negative powers are cancelled by the $P_e$ heads. Both bilateral forms are formal, not absolutely convergent bilateral series.

**Corollary 6.6.1a (formal coefficient formula).** For each $j\ge0$, formally,

$$
\boxed{
\begin{aligned}
\zeta\!\left(\frac12-j\right)
={}&\sum_{i=0}^{j}2^{j+1/2}C[2i]\Gamma\!\left(\frac12+i\right)
\Gamma(j-i+1)(-1)^{i-j+1}C[2j-2i+1]\\
&+\sum_{i=1}^{\infty}\zeta\!\left(\frac12+i\right)
\sum_{k=0}^{i-1}\frac{(-1)^kC[2k]C[2(i+j-k)]2^{i+j}
\Gamma(\frac12+k)\Gamma(\frac12+i+j-k)}{\pi}.
\end{aligned}}
$$

*Proof sketch.* Equate coefficients of $(2/z)^{n+1/2}$ in Nemes' product identity, using the series for $Y_o$ and the polylogarithm expansion. $\square$

**Convergence caveat.** The first sum is finite; convergence of the $i\ge1$ tail has not been proved. This corollary must not be cited as a convergent closed formula for $\zeta(1/2-j)$.

---

## 6.3 Partial-Fraction and Gevrey-1 Companion Identities

### 6.3.1 Partial-Fraction Half-Zeta Core

**Formal Proposition 6.10.** With the Abel/lateral prescription dictated by the poles,

$$S_-(z):=\sum_{m=0}^{\infty}\zeta\!\left(\frac12-m\right)z^m
=\sum_{n=1}^{\infty}\frac{1-Y_e(z)Y_e(-1/n)}{\sqrt n(1-nz)}
-\frac{\pi Y_o(-z)Y_e(z)}{(-z)^{1/2}}.$$

*Proof sketch.* Formally,

$$\sum_{n\ge1}\frac1{\sqrt n(1-nz)}=\sum_{m\ge0}\zeta\!\left(\frac12-m\right)z^m.$$

Expanding $Y_e(-1/n)$ identifies the correction with the positive-half-zeta tail of Theorem 6.6.1. $\square$

This is a summation-by-parts realization, not an identity of unconditionally convergent series. The base-kernel rewriting obtained by inserting this amplitude is likewise formal and is archived with the pre-edit chapter.

### 6.3.2 The $Y_o$ Compress

**Lemma 6.11.** As $z\to0$, in the Gevrey-1/asymptotic sense,

$$Y_o(z)\sim\frac1{\sqrt\pi}\sum_{k=0}^{\infty}C[2k+1]k!(2z)^{k+1/2}.$$

This follows by formally convolving the bilateral ratio with the $Y_e$ series and applying Theorem 6.3.

### 6.3.3 Withdrawn Cancellation Drafts

The former Lemma 6.13, Theorem 6.14, and Corollary 6.14a are **withdrawn**. Their attempted closed-form kernel compression used an invalid nonuniform geometric expansion and inserted, rather than derived, a Bose denominator. Their proofs and statements are retained only in the archival supplement. No result in this chapter depends on them.

---

## 6.4 Borel–Mellin Representations

### 6.4.1 Functional-Equation Linchpin

**Lemma 6.15.** For $i\ge1$,

$$\zeta\!\left(\frac12-i\right)=C_i\zeta\!\left(i+\frac12\right),
\qquad
C_i:=\left(\frac12\right)_i(2\pi)^{-i}
\left[\cos\!\left(\frac{\pi i}{2}\right)-\sin\!\left(\frac{\pi i}{2}\right)\right].$$

In particular $C_1=-1/(4\pi)$. This is the functional equation combined with the Gamma reflection formula.

**Lemma 6.16.** For $|u|<2\pi$, the Borel image is elementary:

$$B_+(u):=\sum_{i\ge0}\frac{C_i}{i!}u^i
=\sqrt2\left(1+\left(\frac u{2\pi}\right)^2\right)^{-1/4}
\cos\!\left(\frac12\arctan\frac u{2\pi}+\frac\pi4\right),$$

with $C_0=1$ and $B_+(0)=1$. Define its Laplace–Borel representative

$$G_B(y):=\int_0^\infty e^{-t}(B_+(yt)-1)\,dt.$$

Then $G_B(0)=0$ and $G_B'(0)=C_1$.

### 6.4.2 Provisional Single-Integral Form

**Representation 6.17 (provisional; replacement proof required).** Define

$$T_B(x):=\sum_{k\ge1}k^{-1/2}G_B\!\left(\frac xk\right),\qquad x>0.$$

The proposed Borel-regularized representation of
$T(x)=\sum_{i\ge1}\zeta(1/2-i)x^i$ is

$$\boxed{\quad
T_B(x)=\int_0^\infty e^{-t}
\left(\operatorname{Re}\operatorname{Li}_{1/2}(e^{xt})-
\zeta\!\left(\frac12\right)\right)dt, \quad}$$

where the polylogarithm is analytically continued across its cut rather than evaluated by its divergent Dirichlet series. For $u>0$, one may use the inversion formula

$$\operatorname{Li}_{1/2}(e^u)=(1+i)\zeta\!\left(\frac12,1+\frac u{2\pi i}\right)
-i\operatorname{Li}_{1/2}(e^{-u}),$$

so that $\operatorname{Re}\operatorname{Li}_{1/2}(e^u)$ has a convergent Hurwitz-zeta evaluation.

**Proof status.** Numerical comparisons support this representation, but the former long proof contains invalid domination and interchange estimates (including a divergent harmonic majorant). It is archived as a **superseded proof draft**, not a valid legalization proof. The formula is therefore retained as provisional until the sum–integral interchange and Borel identification are proved rigorously. The shorter Jonquière/coverage argument of Theorem 6.18 is the appropriate starting point for that repair.

### 6.4.3 Scope

The Kontorovich–Lebedev and Stieltjes–Lerch variants do not simplify this representation; their detailed negative results and numerical records are in the archive and [Problems 14.34–14.35](14_Open_Problems.md).

*Sources retained in the archive: `numerics/m29_verify.py`, `numerics/m29_full_precision.py`, `numerics/m29_tail_sufficiency.py`.*

---

## 6.5 Coverage and Bilateral Duality

**Theorem 6.18 (coverage identity).** For $0<a<1$ and $\operatorname{Re}s>0$,

$$\boxed{\quad
\sum_{n\ge0}\zeta(a-n)(-s)^n
=\sum_{k\ge1}\frac{k^{-a}}{1+sk}
-\frac\pi{\sin\pi a}s^{a-1}, \quad}\tag{6.18}$$

where the left side is the Borel sum of its Gevrey-1 series and the right side is absolutely convergent.

*Proof.* For $\operatorname{Re}u>0$, with the principal branch of $u^{a-1}$, put

$$\mathcal B_a(u):=\operatorname{Li}_a(e^{-u})-\Gamma(1-a)u^{a-1}$$

and define

$$I_a(s):=\int_0^\infty e^{-x}\mathcal B_a(sx)\,dx .$$

The integral converges absolutely: $\mathcal B_a(sx)$ is bounded as $x\to0$, while
$\mathcal B_a(sx)=-\Gamma(1-a)(sx)^{a-1}+O(e^{-\operatorname{Re}(sx)})$ as $x\to\infty$, and $a<1$.
The Dirichlet series of $\operatorname{Li}_a$ can therefore be integrated term by term, giving

$$\begin{aligned}
I_a(s)
&=\sum_{k\ge1}\frac{k^{-a}}{1+sk}
-\Gamma(1-a)s^{a-1}\int_0^\infty e^{-x}x^{a-1}\,dx\\
&=\sum_{k\ge1}\frac{k^{-a}}{1+sk}
-\frac\pi{\sin\pi a}s^{a-1}.
\end{aligned}$$

On the other hand, Jonquière's expansion is the *local* identity

$$\mathcal B_a(u)=\sum_{n\ge0}\zeta(a-n)\frac{(-u)^n}{n!},
\qquad |u|<2\pi .$$

Thus $I_a(s)$ is precisely the Laplace–Borel representative of the formal series on the left of (6.18): its local coefficients integrate to $\zeta(a-n)(-s)^n$. This is the definition of the left side as a Borel sum. The local expansion is not integrated term by term over the unbounded $x$-interval. $\square$

**Corollary 6.18.1 (bilateral duality).** For $0<a<1$, define the convergent Stieltjes sum

$$F_a(x):=\sum_{k\ge1}\frac{k^{-a}}{k+x},
\qquad x\in\mathbb C\setminus\{-1,-2,\ldots\},$$

and the analytic continuation of the ascending ladder by

$$G_a(x):=\zeta(a)+xF_a(-x).$$

For $|x|<1$ this reproduces the ordinary Taylor series

$$G_a(x)=\sum_{n\ge0}\zeta(a+n)x^n .$$

Equivalently, the regularized partial-fraction notation

$$G_a(x)\overset{\mathrm{reg}}=\sum_{k\ge1}\frac{k^{1-a}}{k-x}$$

means the identity obtained from
$k^{1-a}/(k-x)=k^{-a}+xk^{-a}/(k-x)$ by assigning $\sum_{k\ge1}^{\rm reg}k^{-a}=\zeta(a)$ and summing the second, convergent part ordinarily. The raw $k$-sum itself diverges for $0<a<1$.

If $L_a(w)$ denotes the Borel sum in Theorem 6.18, then

$$L_a(w)=\frac1wF_a\!\left(\frac1w\right)-\frac\pi{\sin\pi a}w^{a-1},$$

and consequently

$$\boxed{\quad
L_a(w)+G_a\!\left(-\frac1w\right)+\frac\pi{\sin\pi a}w^{a-1}=\zeta(a),
\qquad \operatorname{Re}w>0,\quad |w|>1. \quad}\tag{6.19}$$

*Proof.* Since $|w|>1$, the Taylor series for $G_a(-1/w)$ is ordinarily convergent and equals $\zeta(a)-w^{-1}F_a(1/w)$. The condition $\operatorname{Re}w>0$ licenses Theorem 6.18. Substitution of the displayed formula for $L_a(w)$ cancels the two $F_a$-terms and leaves exactly (6.19). No summation of the raw divergent $k$-sum is used. $\square$

**Convention note.** Equation (6.19) uses $n\ge0$ in both ladders. Summing from $n\ge1$ instead moves $\zeta(a)$ to the other side. Character-twisted coverage, the Fourier–Bessel-$K$ variant, and other secondary extensions are preserved in the archival supplement.

---

## 6.6 Limitations

These results concern the half-integer lattice and Borel–Mellin representations; they do not provide a new closed form for $\zeta(s)$, a zero-free-region argument, or a route to RH. Formal Gevrey-1 identities are valid only with the summation prescriptions stated above. Zeros of $\mathcal F$ studied in Chapters 7–8 are a different zero family from the Riemann zeros and from the zeros of $\zeta_*$.
