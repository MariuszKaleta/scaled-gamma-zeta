# 8. Product Formula for the Base Object $\mathcal{F}(z)$

*Note: this chapter and the preceding one carry inline multi-date correction chains (Lemma B1(ii), the "$c=2$ worst-choice" abscissa of ch. 07 §7.4.8, and others) — current statements are dated; see each erratum marked in the text.*

This chapter uses §8.x numbering throughout (the sections were formerly labelled §5B.x). It ends at §8.11; two blocks that used to sit at its end have been moved out — the M26 note on $G[w]$ (former §5B.16.8) now lives in `review/REVIEW_M26_master_wpos_besselk_2026-09-14.md`, and the half-integer $\zeta$-ladder (former §5B.17) is now [Chapter 14](13_Ladder_Critical_Line.md).

**Notation caution ($F$ is overloaded).** In and around this chapter the bare letter $F$ carries several distinct meanings: (i) the base object $F(z)=\mathcal F(z)$ of Definition 8.1 (older material writes $F(z)$); (ii) the two-cut split $F_H$, $F_K$ of §8.2; (iii) the carrier $F(a)=\sum_k k^{-1/2}/(k+a)$ of Remark 7.15a in [Chapter 7](07_Hankel_Contour.md); (iv) the bilateral $F_2[s,a]$ of Appendix A2 and the Ramanujan argument $F(n)$ of [§2.10](02_Ye_Function.md). Read each occurrence against its defining location.

> **Revision note (2026-11-04, latest findings folded in).** Three results from the completed 20-route synthesis are now in the main line. (1) **§8.4.8** — the complete $m$-harmonic trans-series of $\mathcal F$ and of $\operatorname{Log}\mathcal F$, with the new $\tan\to\tan^2$ cancellation at order $z^{-1}$; all coefficients Bernoulli/Stirling, no $\gamma$/Stieltjes. (2) **Remark 8.7.3** — $E(s)$ is rational for every tested $s=1,\dots,18$ (denominator = odd primorial of $2s+1$, the von Staudt–Clausen set); the earlier "$s\le4$" boundary is withdrawn as a $q\le10^6$ continued-fraction artefact. (3) **Prop 8.6.4** — $M_m$ rational for *all* $m$, exact (never asymptotic) by the tree substitution, computed through $M_{25}$. Sources: `notes/SYNTHESIS_2026-11-04_Full_Routes.md`.

> **Revision note (2026-10-27, analytic rewrite).** §§8.1–8.9 and 8.3.3 have been rewritten. Every statement now carries an explicit status: *Theorem* (proof given), *Theorem (sketch)* (the argument is complete, but one estimate is only outlined), *Numerical* or *Conjecture*. The previous text is archived in `Thrash/08_Product_Formula_F_pre_2026-10-27.md`. Main corrections:
> 1. $Y_e(-1/x)=1/\Gamma^*(x)$, not $\Gamma^*(x)$. This changes the Gamma form of $M_2$ (§8.3.1).
> 2. In the old §8.16.2 the $G_e$-reduction used $e^{-tG_e}$; the correct kernel is $e^{-G_e/t}$. With it $M_3=2\pi^2\mathcal K$, so the old Theorem 8.3.2 counted the $K_0$ block twice. The correct identity is $\mathcal F=R_0+R_1+M_2$ (Theorem 8.3.2).
> 3. The envelope of $\mathcal F$ is $e^{-2\sqrt{\pi z}}$, not $e^{-\sqrt{\pi z}}$ or $e^{-1.10\sqrt z}$ (Theorem 8.4.1).
> 4. $J(0)=\pi^2$ (not $\pi^{3/2}\zeta(3/2)/\sqrt2$), $J(z)\sim\pi^2/\sqrt{2z}$ (not $\pi^2e^{-1-z}$), and the singularity at $0$ is $\pi^2\log z$ (not $z^{-1/2}\log z$).
> 5. The "zeta zeros via contour shift" corollary (old 8.16.4b) is withdrawn. It used the false relation $\Gamma(\tfrac12+i\tau)\propto|\zeta(\tfrac12+i\tau)|^{-1}$.
> 6. The tabulated $z_{11},z_{12}$ were inaccurate; zeros $z_1,\dots,z_{12}$ are re-computed to 12 digits.
> 7. A Hadamard product is proved for the entire part $F_H$ (Theorem 8.6.2). For $\mathcal F$ itself only a conditional product exists (§8.6.10), because $\mathcal F$ is not entire. *(2026-11-01: the condition is now discharged — Proposition 8.6.13 proves $\sum|\zeta_k|^{-2}<\infty$, so §8.6.10 is a theorem.)*
> 8. §§8.8–8.9 are new (the two open problems of the first rewrite). §8.8 proves that $\mathcal F$ is *flat* at infinity (all power coefficients vanish), isolates the one remaining quoted estimate, and records the envelope-relative error table. **§8.8.7 closes it as far as it can be closed**: it proves the three things §8.8.4 had left open — the contour stays in $\operatorname{Re}x>0$ (Lemma B3 for $z>0$, Lemma B4 for truncation and connector), the $\cot$-versus-Fourier problem is *dissolved* rather than solved (Lemma B1: the $m$-series lives on the fixed half-line $\operatorname{Im}x>0$ and each $T_m$ is deformed separately, so no $\cot\pi x$ reaches a deformed contour), and the amplitude is an exact identity, $A_m=\pi^2/\sqrt{2z}$ for every $m$ (Proposition B5), with a Wolfram check reproducing it to 25 digits. Two errors in the old Lemma B are corrected: its remainder was one power too strong ($z^{-3/2}$ for the relative error; the truth is $Cz^{-1}=O(z^{-1/2})$ *relative* to the saddle term) and its constant was real $C_1=\pi^2/\sqrt2$ instead of $-i\pi^2(2z)^{-1/2}$ (a spurious real constant turns $\cos$ into $\sin$). Numerically the remainder is $1.5\,z^{-1}e^{-2\sqrt{\pi z}}$ on the real axis (Numerical Result B6). The numerics then forced a third correction: $T_1$ also carries the **endpoint term** $\alpha f_z(1)$, $\alpha\approx0.027+0.020i$, of the same order as $R_0$; on the real axis it is negligible exactly when $z>4\pi$ (hence the endpoint criterion; the printed threshold $8\pi$ is set by Stirling at the saddle, corrected 2026-10-31), but in the sector it dominates the saddle — at $|z|=25$, $\arg z=\pi/4$, the saddle term alone is wrong by five orders of magnitude. This is why Lemma B is stated in two-term form. §8.9 reduces the zero problem to the single hypothesis $(H_\sigma)$, **proves unconditionally that there are no zeros with $\operatorname{Re}z\le-2$**, and gives a scale-free scan. The left-half-plane bound rests on $a_1=e^{-1}$: it reads $\pi^2e^{R/2-1}(e^{R/2}-e+1)$, hence $\pi^2$ at $R=2$ and $0$ at $R=2\log(e-1)=1.0826$, and it is asymptotically sharp (Numerical Result 8.9.7). Note the reading order: these two sections come after §8.7 but carry higher labels, because the `8.*` numbers are legacy anchors.
>
> Numerics: `numerics/ch08_hadamard_FH_FK_check.wl`, `numerics/ch07_FH_hadamard.wl`, `numerics/ch07_structure_check.wl`, `numerics/ch07_structure_check_D.wl`, `numerics/ch07_uniform_check.wl`, `numerics/ch07_rho_scan.wl`, `numerics/ch07_lefthalf_bound.wl`, `numerics/ch07_lemmaB_amplitude.wl`, `numerics/ch07_T1_robust.wl`, `numerics/ch07_M2_check.wl`, `numerics/ch07_balance_check.wl`.

> **Revision note (2026-11-01, the product becomes unconditional).** §8.6.10 is no longer conditional. Lemma 8.6.12 gives the growth $|\mathcal F(z)|\le e^{C(1+|z|)}$ on $\Omega$ (from $|F_H|\le\pi^2e^{|z|}$, $\sum a_n=1$, and $|K_0(u)|\le C(1+|\log|u||)$ on $\operatorname{Re}u>0$), and Proposition 8.6.13 transfers it to the disc by $\xi\mapsto a((1+\xi)/(1-\xi))^2$, applies Jensen, and reads the result back as $N(R)=O(R^{3/2})$ — hence $\sum_k|\zeta_k|^{-2}<\infty$, which is exactly the hypothesis Proposition 8.6.11 had been quoting since 2026-10-29. What remains open about the product is only the exponent $h$ (its constants need the counting function $n(R)$, §8.11 items 11–12); the factorisation itself is now a theorem. The geometric step is checked on all $111$ tabulated zeros (`numerics/ch07_product_convergence_2026-10-31.py`, smallest ratio $1.41$). In §8.4.7 the Cauchy representation of $\operatorname{Log}\mathcal F$ gains an independent Wolfram-Language verification (`numerics/ch07_logF_cauchy_84f1.wl`), which reproduces Numerical Result 8.4.7.2, passes a synthetic control with both branch and winding live, and shows the residual decaying geometrically in $N$ to $4.0\cdot10^{-23}$ ($N=96$) and $8.7\cdot10^{-30}$ ($N=128$, adaptive $\mathcal F$) — so the $10^{-15}$–$10^{-16}$ plateau of the earlier row was the evaluator, not the identity.

> **Revision note (2026-10-31, the $\operatorname{Log}\mathcal F$ defect closed).** §8.4.7 gains its last two pieces and loses its last two gaps.
> 1. **Lemma B3′** (§8.8.7) proves the sector geometry that had been a $0.05$-grid scan: in $s=x\sqrt{2\pi/z}$ the level curve of $\operatorname{Im}p_1$ is $z$-independent, $\xi+\eta/(\xi^2+\eta^2)=\sqrt2$, and $\operatorname{Re}x\ge\varkappa_1\lvert x\rvert$ with $\varkappa_1=\cos(\varphi_{\max}+\pi/8)=0.0444610\ldots$ uniformly for $\lvert\arg z\rvert\le\frac\pi4$ (the Greek letter is deliberate here: $c_1$ denotes the Stirling coefficient of Theorem 8.4.7.7). Gap **(G2)** closed. It also shows the old Lemma B4 truncation $\operatorname{Im}x\le2\sqrt{z/\pi}$ to be *marginally unsafe* in the sector ($\Lambda_{\rm B4}=1.5343>\Lambda_{\max}=1.3512$), which explains the $-1.6\cdot10^{-4}$ excursion of the old scan.
> 2. **Theorem 8.4.7.7** derives the defect law instead of fitting it: $T_1/T_1^{\rm asy}=1+c_1z^{-1/2}+c_2z^{-1}+O(z^{-3/2})$ with $c_1=(\sqrt\pi/12)(-1+i)$, $c_2=-1/24-i\pi/144$. The key structural fact is that $\int_0^\infty t^{-3/2}e^{-\lambda(t+1/t-2)}dt=\sqrt{\pi/\lambda}$ **exactly**, so every curvature term cancels and the whole $1/\sqrt z$ structure comes from Stirling. Hence $a=b=-\sqrt\pi/12$ — the fitted pair $(-0.14382,-0.15336)$ of (8.4.7.10) is a least-squares *projection* artefact — and the asymptotic constant is $\lvert c_1\rvert=\sqrt{2\pi}/12=0.2088857$ explicitly (the *bound* constant of (8.4.7.6) is $C_1\approx0.23$ for $\lvert z\rvert\ge8\pi$, because it must also absorb the $z^{-1/2}$ term). Gap **(G1)** closed in value.
> 3. **Rate verdict.** The $F_H+F_K$ evaluator is a *dead end* above $z\approx60$: an absolute, rule- and $dps$-independent floor of $2.2\cdot10^{-18}$ in $\mathcal F_K$. The Abel–Plana route $R_0+R_1+M_2$ reaches $z=2000$ ($\lvert\mathcal F(2000)\rvert=4.9992473\cdot10^{-71}$ at $dps=96$, two node sets agreeing to 24 digits). Result: $\max\lvert\rho\rvert\sqrt z=0.20925$ over $20\le z\le2000$, sector plateaus $0.21022,\,0.20998,\,0.20977,\,0.20953$ — $z^{-1/2}$ survives, $z^{-1/4}$ excluded by $24\times$ (real axis) and $78\times$ (sector).
> 4. **Corrections to the record.** $\lvert\rho\rvert\sqrt z$ at $z=100$ is $0.20840$, not $0.316$ (that was the floor); the floor starts at $z\approx60$, not $200$; and the threshold of Theorem 8.4.1 / Lemma B is $8\pi=25.13$, not $16$ — Stirling at the saddle needs $\lvert x_1\rvert=\sqrt{\lvert z\rvert/(2\pi)}\ge2$.
> 5. **Lead check (2026-10-31), independent of the reports.** The lead session recomputed every number of items 1–3 with its own code (`numerics/ch08_defect_leadcheck_2026-10-31.py`): the geometry from the closed forms alone ($\lvert\operatorname{Im}p_1-\sqrt2\rvert=5\cdot10^{-40}$ at $dps=40$, $\Lambda_{\max}=1.351153302357084494655$, $\varphi_{\max}=64.9517321959462^\circ$, $\varkappa_1=0.044461002082376916738$, $\Lambda_{\rm B4}=1.5342613154$ at $\arg s=68.6136^\circ$, and $dw/d\varphi$ of one sign on each retained branch, $40/40$ points); $c_1,c_2$ by a **Gauss–Legendre** quadrature of $T_1$ at $z=100,200,400$ with two truncation heights, the residual being $c_3/z$ with $\lvert c_3\rvert=0.047$; the $n=8$ Blaschke table to all printed digits; and (8.4.7.13) against the census evaluator at $z=200,500,1000,2000$ (residuals $-1.2\cdot10^{-4},-2.5\cdot10^{-5},-4.5\cdot10^{-5},+1.9\cdot10^{-5}$; $\lvert\mathcal F(2000)\rvert=4.9992473\cdot10^{-71}$; $\max\lvert\rho\rvert\sqrt z=0.209245$). One arithmetic slip of the draft was found and is corrected in the proof of Theorem 8.4.7.4: the absorption step advertised $r\ge22$, but $\operatorname{Re}z-\operatorname{Re}w\ge\frac12\log r$ **fails** by $0.2593$ at $\lvert z\rvert=8\pi$, $\arg z=\pi/4$ (it holds only for $r\ge25.85$); the correct statement is $\operatorname{Re}z-\operatorname{Re}w\ge\frac12\log r-0.2593$ for $r\ge8\pi$, i.e. $e^{-\operatorname{Re}z}\le1.30\,r^{-1/2}e^{-\operatorname{Re}w}$, which is absorbed into $C_1$ as claimed.
>
> Numerics: `numerics/lemmaB3_sector_2026-10-31.py`, `numerics/verify_lemmaB3_geometry_2026-10-31.py`, `numerics/defect_law_second_order_2026-10-31.py`, `numerics/verify_defect_law_second_order_2026-10-31.py`, `numerics/route_F_highz_2026-10-31.py`, `numerics/ch08_defect_leadcheck_2026-10-31.py`. Reports: `Thrash/report_lemmaB3_sector_2026-10-31.md`, `Thrash/report_defect_law_second_order_2026-10-31.md`, `Thrash/report_F_highz_2026-10-31.md`, `Thrash/report_defect_leadcheck_2026-10-31.md`.

> **Split note (2026-10-27).** The former §5B.18-style tail of this file has been split off: the half-integer $\zeta$-ladder (817 lines, no occurrence of $\mathcal F$, Hadamard or $z_n$) is now [Chapter 14](13_Ladder_Critical_Line.md), and the M26/$G[w]$ note is an appendix of `review/REVIEW_M26_master_wpos_besselk_2026-09-14.md`. Cross-references `5B.17.n` were renumbered `13.n`; the one citation inside this chapter, former `(5B.17.E13)`, is now `(13.E13)`.

---

## 8.1 Definition and notation

**Definition 8.1.** For $z>0$,
$$
\mathcal{F}(z) = \frac{\pi}{i}\int_{-\infty}^{\infty} \Bigl(K_0\bigl(2\sqrt{(x+i\pi)z}\bigr) - K_0\bigl(2\sqrt{(x-i\pi)z}\bigr)\Bigr)\, g(x)\, dx,
\qquad g(x)=\frac{W(e^{x-1})}{1+W(e^{x-1})}.
$$
Equivalently $\mathcal F(z)=2\pi\int_{\mathbb R}\operatorname{Im}K_0(2\sqrt{(x+i\pi)z})\,g(x)\,dx$. Older material writes $F(z)$.

**Remark 8.1a (how to read this integral off the real axis).** For $z\notin(0,\infty)$ the integral of Definition 8.1 must be read as the analytic continuation of Lemma 8.1b, **not** pointwise with principal branches. For $x<x^*=-\pi/\operatorname{tg}(\arg z)$ the argument of $(x+i\pi)z$ exceeds $\pi$, the principal square root jumps from $i\sqrt\rho$ to $-i\sqrt\rho$, and the integrand is *discontinuous* at the finite point $x^*$ — $x^*=-0.436$ at $\arg z=0.456\pi$, tending to $0^-$ as $\arg z\to\pi/2$. Evaluated literally at the first non-real zero the integral returns $0.0184+0.0846i$ instead of $0$; continuing the branch by hand, $\arg\sqrt w\in(\arg z,\pi+\arg z)$, restores $9\cdot10^{-23}$ (checked at the first two pairs). On $\mathbb R_{>0}$ the two readings agree to $4\cdot10^{-15}$. The Abel–Plana form $R_0+R_1+M_2$ of Theorem 8.3.2 carries no such ambiguity, is analytic in $z$ on $\Omega$, and is what the numerics uses; note that its $M_2$ integral must start at $y=0$ — a lower cut at $10^{-8}$ biases $\mathcal F$ by $O(10^{-8})$ and moves every root by $\sim10^{-7}$.

*Status: numerical* (identity on $\mathbb R_{>0}$ to $4\cdot10^{-15}$; branch check at $z=2.72+19.62i$ and $1.54+31.98i$). *Source: `numerics/ch08_F_zeros_complex.wl`.*

**Notation used throughout.**

| symbol | definition |
|---|---|
| $G_e(t)$ | $1-\pi t\cot\pi t+\log(\pi t\csc\pi t)$, $0\le t<1$ |
| $k(s)$ | $\dfrac{W(-e^{-s-1})}{1+W(-e^{-s-1})}<0$, $s>0$ |
| $a_n$ | $\dfrac{n^{n-1}e^{-n}}{n!}=\dfrac{Y_e(-1/n)}{\sqrt{2\pi}\,n^{3/2}}\sim\dfrac{n^{-3/2}}{\sqrt{2\pi}}$ |
| $f_z(x)$ | $\pi^2\,\dfrac{x^{x-1}e^{-x}}{\Gamma(x+1)}\,e^{-z/x}=\dfrac{\pi^{3/2}}{\sqrt2}\,\dfrac{Y_e(-1/x)}{x^{3/2}}\,e^{-z/x}$, $x>0$ |
| $\mathcal K(z)$ | $\int_0^1K_0\bigl(2\sqrt{zG_e(t)}\bigr)\,dt$ |

The second form of $f_z$ uses $Y_e(-1/x)=1/\Gamma^*(x)=\sqrt{2\pi}\,x^{x-1/2}e^{-x}/\Gamma(x)$ ([Theorem 2.13](02_Ye_Function.md#263-relation-to-the-scaled-gamma)). Two facts about $G_e$ are used repeatedly:
$$
G_e(t)=\tfrac{(\pi t)^2}{2}+\tfrac{(\pi t)^4}{36}+\tfrac{(\pi t)^6}{405}+O(t^8)\ (t\to0),
\qquad
G_e(t)=\frac1{1-t}-\log(1-t)+O(1)\ (t\to1^-).
$$

**Lemma 8.1b (analyticity).** $\mathcal F$ extends holomorphically to $\Omega=\mathbb C\setminus(-\infty,0]$.

*Proof.* Continue $w=(x\pm i\pi)z$ from $z>0$.
- As $x\to+\infty$, $\arg\sqrt w\to\tfrac12\arg z\in(-\tfrac\pi2,\tfrac\pi2)$, so $K_0(2\sqrt w)=O(e^{-c\sqrt x})$ locally uniformly in $z$, while $g\to1$.
- As $x\to-\infty$, $|\arg\sqrt w|<\pi$ and $|K_0(2\sqrt w)|\le Ce^{2\sqrt{|xz|}}$, while $g(x)\sim e^{x-1}$.

Locally uniform convergence and Morera's theorem give holomorphy. $\square$

---

## 8.2 Exact structure: $\mathcal F=F_H+F_K$

**Theorem 8.2.1 (two-cut decomposition).** For $z>0$, $\mathcal F=F_H+F_K$ with
$$
F_H(z)=-\pi^2\int_0^\infty k(s)\,J_0\bigl(2\sqrt{sz}\bigr)\,ds,
\qquad
F_K(z)=-2\pi^2\,\mathcal K(z).
$$
In the variable $x=2\sqrt s$: $F_H(z)=-\tfrac{\pi^2}{2}\int_0^\infty k(x^2/4)\,J_0(x\sqrt z)\,x\,dx$, a Hankel transform of order $0$. The older form "$J_0(xz)$, $K_0(2z\sqrt{G_e})$" is the same identity in the variable $z^2$.

*Proof.* Put $h(w)=W(-e^{w-1})/(1+W(-e^{w-1}))$, with principal $W$, on the strip $S=\{|\operatorname{Im}w|<\pi\}$. Since $-e^{(x\pm i\pi)-1}=e^{x-1}$, we have $h(x\pm i\pi)=g(x)$. Therefore
$$\mathcal F(z)=\frac\pi i\Bigl(\int_{\operatorname{Im}w=\pi}-\int_{\operatorname{Im}w=-\pi}\Bigr)K_0\bigl(2\sqrt{wz}\bigr)h(w)\,dw,$$
both lines oriented left to right.

1. **Cuts.** The map $w\mapsto-e^{w-1}$ sends $S$ bijectively onto $\mathbb C\setminus[0,\infty)$. So $h$ is analytic in $S$ except on the cut $w\in[0,\infty)$, the preimage of the cut $(-\infty,-1/e]$ of $W$. The function $K_0(2\sqrt{wz})$ is analytic except on $w\in(-\infty,0]$.
2. **Collapse.** The vertical segments at $\operatorname{Re}w=\pm R$ vanish as $R\to\infty$: $K_0$ decays on the right and $h=O(e^{\operatorname{Re}w})$ on the left. Near $w=0$, $h=O(|w|^{-1/2})$ and $K_0=O(\log|w|)$, so a small circle contributes $o(1)$. The contour therefore collapses onto the two cuts.
3. **Left cut $w=-s<0$.** $K_0(2i\sqrt{sz})-K_0(-2i\sqrt{sz})=-i\pi J_0(2\sqrt{sz})$, while $h(-s)=k(s)$ is continuous there. This gives $F_H$.
4. **Right cut $w=s>0$.** Parametrise the two boundary values by $W_\pm=-\beta\cot\beta\pm i\beta$, $\beta=\pi t\in(0,\pi)$. Then $W_\pm e^{W_\pm}=-\frac{\beta}{\sin\beta}e^{-\beta\cot\beta}$, so $-e^{s-1}=W_\pm e^{W_\pm}$ gives exactly
$$s=1-\beta\cot\beta+\log\frac{\beta}{\sin\beta}=G_e(t).$$
Moreover $h=\dfrac{d}{ds}W(-e^{s-1})$, because $yW'(y)=W/(1+W)$. Hence
$$\int K_0(2\sqrt{sz})\,(h_+-h_-)\,ds=\int K_0\,d(W_+-W_-)=2\pi i\int_0^1K_0\bigl(2\sqrt{zG_e(t)}\bigr)\,dt.$$
This gives $F_K$.

The overall signs come from the orientation of the strip boundary; the numerical check below confirms them. $\square$

*Check.* $\mathcal F-F_H-F_K=3.4\times10^{-9}$ at $z=1,2,5,10$, a constant offset set by the quadrature of the series tail (`ch08_hadamard_FH_FK_check.wl`). The independent identity of Theorem 8.3.2 holds to $4\times10^{-22}$.

**Proposition 8.2.2 (tree series of $F_H$).** For all $z\in\mathbb C$,
$$
\boxed{F_H(z)=\pi^2\sum_{n=1}^\infty a_n\,e^{-z/n}=\sum_{n=1}^\infty f_z(n).}
$$
The series converges absolutely and locally uniformly, so $F_H$ is **entire**. Moreover $F_H(0)=\pi^2$, $F_H'(0)=-\pi^2/2$, $F_H(x)>0$ for all real $x$, and $F_H(z)\sim\pi^2/\sqrt{2z}$ as $z\to+\infty$.

*Proof.* By Lagrange inversion, $W/(1+W)=yW'(y)=\sum_{n\ge1}(-1)^{n-1}n^ny^n/n!$ for $|y|<1/e$. With $y=-e^{-s-1}$ this gives $k(s)=-\sum_n n^ne^{-n}e^{-ns}/n!$ for $s>0$.

Termwise integration is justified by Tonelli, since $|J_0(2\sqrt{sz})|\le e^{2\sqrt{s|z|}}$. It uses
$$\int_0^\infty e^{-ns}J_0(2\sqrt{sz})\,ds=\frac{e^{-z/n}}{n}.$$

The bound $|a_ne^{-z/n}|\le a_ne^{|z|}$ gives convergence on $\mathbb C$. With the tree function $T(x)=\sum n^{n-1}x^n/n!=-W(-x)$ one has $T(1/e)=1$ and $\sum n^{n-2}x^n/n!=T-T^2/2$. Hence $\sum a_n=1$ and $\sum a_n/n=\tfrac12$. Positivity on $\mathbb R$ is termwise. The asymptotics follow from $\sum a_ne^{-z/n}\sim(2\pi)^{-1/2}\int_0^\infty n^{-3/2}e^{-z/n}dn=(2z)^{-1/2}$. $\square$

**Remark 8.2.3 (residue bridge to the reflection form, added 2026-11-07).** The reflection-folded integrand of (9.24) carries the poles of $\Gamma^*(-x)$ at $x=n\in\mathbb Z_{\ge0}$, with $\operatorname{Res}_{x=n}\Gamma^*(-x)=i/(2\pi\Gamma^*(n))$; since $n^{-3/2}/\Gamma^*(n)=\sqrt{2\pi}\,a_n$, the pole contribution on the ray sheet is exactly the tree mass $-2F_H$ (the factor $-2$ fixed by approaching the axis from below). The full bridge — including the **branch-cut monodromy** (the ray and the lower axis lie on opposite sheets of $\Gamma^*(-x)$, so the deformation is *not* univalent) — is Lemma 9.3.1a (`09_LogF_Analytic_Structure.md`), whose closed form is $A_k(z)=2\pi^2\int_0^1K_0(2\sqrt{z(G_e(u)+2\pi ik)})du$ with $A_0=2\pi^2\mathcal K(z)=-F_K$. The older claim "the lower real-axis block is $F_K+3F_H$" is **wrong**; the correct identity is $2\operatorname{Re}\int_{\text{below}}g_z=2\operatorname{Re}A_1+F_H-F_K$. *Verified to $10^{-30}$ (`numerics/ch07_monodromy_A1.py`).*

**Theorem 8.2.4 (sum minus integral).** For $\operatorname{Re}z>0$,
$$
\boxed{\;\mathcal F(z)=\sum_{n=1}^\infty f_z(n)-\int_0^\infty f_z(x)\,dx,
\qquad \int_0^\infty f_z(x)\,dx=2\pi^2\mathcal K(z)=-F_K(z).\;}
$$

*Proof.* The sum is $F_H$ (Proposition 8.2.2). For the integral, substitute $x=1/t$:
$$\int_0^\infty f_z=\frac{\pi^2}{\sqrt{2\pi}}\int_0^\infty Y_e(-t)\,t^{-1/2}e^{-zt}\,dt.$$
By (13.E13) with argument $1/t$, $Y_e(-t)=1/\Gamma^*(1/t)=\sqrt{2\pi/t}\int_0^1e^{-G_e(u)/t}\,du$. Fubini and $\int_0^\infty e^{-zt-G/t}\,dt/t=2K_0(2\sqrt{zG})$ give $2\pi^2\mathcal K(z)$. Theorem 8.2.1 completes the proof. $\square$

**Corollary 8.2.5 (signs and zero equation).** $F_H>0>F_K$ on $(0,\infty)$, and both behave like $\pm\pi^2/\sqrt{2z}$. The positive zeros of $\mathcal F$ are exactly the solutions of
$$F_H(z)=2\pi^2\mathcal K(z),\qquad\text{equivalently}\qquad \sum_{n\ge1}f_z(n)=\int_0^\infty f_z(x)\,dx .$$
So $\mathcal F$ is the Euler–Maclaurin defect of the smooth function $f_z$. This explains why the two blocks agree to many digits (old table: $F_H/|F_K|-1\approx10^{-10}$ at $z=50$).

**Proposition 8.2.6 (super-polynomial decay).** For every $N$, $\mathcal F(z)=O(z^{-N})$ as $z\to+\infty$.

*Proof.* Apply Euler–Maclaurin on $[1,\infty)$, together with $-\int_0^1f_z=O(e^{-z})$. All boundary terms $f_z^{(j)}(1)$ are $O(z^je^{-z})$. Writing $x=zy$ gives $\int_1^\infty|f_z^{(k)}|\,dx=O(z^{-k-1/2})$, because $x^{x-1}e^{-x}/\Gamma(x+1)$ has an asymptotic expansion in $x^{-1/2-j}$ with differentiable remainders. $\square$

The true decay is exponential in $\sqrt z$; see Theorem 8.4.1.

---

## 8.3 Abel–Plana form and the oscillatory part $M_2$

### 8.3.1 Spectral decomposition

**Theorem 8.3.2 (Abel–Plana decomposition).** For $z>0$,
$$
\boxed{\;\mathcal F(z)=R_0(z)+R_1(z)+M_2(z),\;}
$$
$$
R_0=\tfrac12f_z(1)=\frac{\pi^2}{2e}e^{-z},\qquad
R_1=-\int_0^1f_z(x)\,dx,\qquad
M_2=i\int_0^\infty\frac{f_z(1+iy)-f_z(1-iy)}{e^{2\pi y}-1}\,dy=-2\int_0^\infty\frac{\operatorname{Im}f_z(1+iy)}{e^{2\pi y}-1}\,dy .
$$

*Proof.* $f_z$ is analytic in $\operatorname{Re}x\ge1$, because $1/\Gamma(x+1)$ is entire and $x^{x-1}$, $e^{-z/x}$ are analytic there. It is real on $\mathbb R_{>0}$. Since $|(1+iy)^{iy}|\sim e^{-\pi|y|/2}$ and $|1/\Gamma(2+iy)|\sim e^{\pi|y|/2}|y|^{-3/2}/\sqrt{2\pi}$, the growth $|f_z(1+iy)|=O(|y|^{-3/2})$ satisfies the Abel–Plana hypotheses. Abel–Plana gives $\sum_{n\ge1}f_z(n)=\tfrac12f_z(1)+\int_1^\infty f_z+M_2$. Subtracting $\int_0^\infty f_z$ (Theorem 8.2.4) leaves $R_1=-\int_0^1f_z$. $\square$

**The representation family (pointer).** This is one of three representations of the *same* base object
$\mathcal F$: Definition 8.1 (BesselK/ProductLog) — Abel–Plana here (start $x=1$) — and the *flat* Poisson
form of [Theorem 9.3.6](09_LogF_Analytic_Structure.md#936-the-exact-convergent-cosine-form) (start $x=0$).
The $x=1$ terminal is precisely where the $e^{-z}$ endpoint tower
$E(z)=\tfrac{i}{z}+\tfrac{2\pi-i\gamma}{z^2}+\cdots$ (carrying $\gamma$) is born; the flat form folds it into
its first harmonic and is the device behind the purity theorem of Chapter 9 (see its §9.3.6 and
[§9.4](09_LogF_Analytic_Structure.md#94-domain-of-purity)).

**Gamma form.** Since $f_z(x)=\pi^2x^{x-1}e^{-x}e^{-z/x}/\Gamma(x+1)$,
$$
M_2(z)=-2\pi^2\int_0^\infty\operatorname{Im}\!\left[\frac{(1+iy)^{iy}\,e^{-1-iy}\,e^{-z/(1+iy)}}{\Gamma(2+iy)}\right]\frac{dy}{e^{2\pi y}-1}.
$$
The earlier version with $\Gamma(1+iy)$ in the numerator came from the inverted identity $Y_e(-1/x)=\Gamma^*(x)$ and is wrong.

**Size of the pieces.** On $(0,1]$, $x^{x-1}e^{-x}/\Gamma(x+1)\le1.2\,x^{-1}$ and $e^{-z/x}\le e^{-z}$. Hence $R_0,R_1=O(e^{-z})$. All oscillation of $\mathcal F$, and hence its zeros for large $z$, sits in $M_2$.

| $z$ | $\mathcal F$ | $R_0$ | $R_1$ | $M_2$ | $\mathcal F-(R_0{+}R_1{+}M_2)$ |
|---|---|---|---|---|---|
| 1 | $-0.237973407207$ | $0.66785285$ | $-0.95764543$ | $0.0518191732$ | $3.9\times10^{-22}$ |
| 2 | $+0.024948495414$ | $0.24568933$ | $-0.20065485$ | $-0.0200859918$ | $3.9\times10^{-22}$ |
| 3.5 | $+0.007682004350$ | $0.05482070$ | $-0.02750415$ | $-0.0196345439$ | $3.9\times10^{-22}$ |
| 5 | $-0.000256204583$ | $0.01223215$ | $-0.00444294$ | $-0.0080454166$ | $3.9\times10^{-22}$ |
| 10 | $+0.000014055299$ | $0.00008242$ | $-0.00001565$ | $-0.0000527187$ | $3.9\times10^{-22}$ |

*Source: `numerics/ch07_structure_check.wl`.* The old table, with $M_2(3.5)=7.35$ and $K_{\rm block}$ added on top, was the double-counting error.

**Residue (Laplace) expansion.** Since $(e^{2\pi y}-1)^{-1}=\sum_{m\ge1}e^{-2\pi my}$ for $y>0$, and $x=1+iy$,
$$
M_2=-2\operatorname{Im}\sum_{m\ge1}T_m,\qquad
T_m=\int_0^\infty f_z(1+iy)\,e^{-2\pi my}\,dy=-i\int_1^{1+i\infty}f_z(x)\,e^{2\pi imx}\,dx .
$$
*Corrected 2026-10-29.* The sentence that stood here — "the divergent parts at $y=0$ are real to leading order and drop out of $\operatorname{Im}$, so the $m$-series converges" — is true **for real $z$ only**, and even then only for the imaginary part: $T_m=f_z(1)/(2\pi m)+O(m^{-2})$ with $f_z(1)=\pi^2e^{-1-z}$ real, so $\sum_m\operatorname{Im}T_m$ converges while $\sum_mT_m$ itself diverges harmonically. Off the real axis the printed form above is **false as written** — at $z=20e^{i\pi/4}$ it returns a real value $70$ times too small — and must be replaced by the paired identity of Lemma B1(iii) in §8.8.7, $M_2=i\sum_m[T_m(z)-\overline{T_m(\bar z)}]$, which is a theorem on the whole cut plane.

### 8.3.3 Note on $G_e$ and Gevrey structure

The moments $\int_0^1G_e^k$ diverge for $k\ge1$, because $G_e\sim(1-t)^{-1}$. Consequently:
- expansions of $\mathcal K(z)$ in powers of $z$ do not exist;
- the large-$z$ expansion of $\mathcal K$ is generated by the small-$t$ behaviour $G_e=\frac{(\pi t)^2}2+\frac{(\pi t)^4}{36}+\frac{(\pi t)^6}{405}+\cdots$. It is Gevrey-1 and has the same origin as the $C[n]$ coefficients (saddle expansion of $\Gamma$).

The old expansion $M_3\sim\pi^2/\sqrt{2z}$ for $\pi^2\int_0^1du/(z+G_e)$ was wrong: that integral is $\le\pi^2/z$. With the correct kernel, $M_3=2\pi^2\mathcal K\sim\pi^2/\sqrt{2z}$.

---

## 8.4 Large-$z$ asymptotics, zeros, and the envelope

**Theorem 8.4.1 (saddle-point asymptotics; theorem modulo the standard Lemma B of §8.8.7).** For real $z\to+\infty$,
$$
\boxed{\;\mathcal F(z)=\frac{\sqrt2\,\pi^2}{\sqrt z}\,e^{-2\sqrt{\pi z}}\Bigl[\cos\bigl(2\sqrt{\pi z}\bigr)+O\bigl(z^{-1/2}\bigr)\Bigr].\;}
$$
It holds for $z\ge8\pi$ ($=25.13$), where the remainder is $\le1.5\,z^{-1}e^{-2\sqrt{\pi z}}$ (Numerical Result B6). *Corrected 2026-10-31:* the threshold was printed as $16$, but the proof uses Lemma A at the saddle, where $|x_1|=\sqrt{z/(2\pi)}$, so $|x_1|\ge2$ requires $z\ge8\pi$; the numerics show the asymptotic is already good at $z=14$–$16$, which is why the weaker number was not detected earlier. The endpoint criterion $z>4\pi$ is implied. The same saddle expansion holds for complex $z$ with $|\arg z|\le\frac\pi4$, but there the **endpoint term** of $T_1$ (of the same order as $R_0$, i.e. $e^{-\operatorname{Re}z}$) must be carried alongside: it dominates the saddle once $2(\operatorname{Re}\sqrt{\pi z}+\operatorname{Im}\sqrt{\pi z})>\operatorname{Re}z$, e.g. for $|z|<50$ at $\arg z=\frac\pi4$. See Lemma B in §8.8.7.

*Proof.* In $T_m$ the phase is $\varphi_m(x)=-z/x+2\pi imx$. Its saddle is $x_m=\sqrt{z/(2\pi m)}\,e^{i\pi/4}$ in the first quadrant, with
$$\varphi_m(x_m)=2\sqrt{\pi mz}\,(-1+i),\qquad \varphi_m''(x_m)=-2z/x_m^3 .$$
Deform $[1,1+i\infty)$ through $x_1$ along the steepest-descent branch of $\operatorname{Im}\varphi_1$ — which stays in the open first quadrant and terminates on $\operatorname{Re}x=\sqrt{z/\pi}$ (Lemma B3), after truncation at height $2\sqrt{z/\pi}$ (Lemma B4). The connector from $x=1$ to the foot of the path contributes $O(e^{-z})$, i.e. the endpoint term $\alpha f_z(1)$ of Lemma B — negligible for $z>4\pi$ against $e^{-2\sqrt{\pi z}}$, which is the real reason for the threshold in the statement. Use Stirling, $x^{x-1}e^{-x}/\Gamma(x+1)=(2\pi)^{-1/2}x^{-3/2}(1+O(x^{-1}))$. The Gaussian integral then gives
$$T_1=-\frac{i\pi^2}{\sqrt{2z}}\,e^{2\sqrt{\pi z}(-1+i)}\bigl(1+O(|z|^{-1/2})\bigr),$$
with the amplitude $\pi^2/\sqrt{2z}$ **exact** and independent of $m$: the phases $e^{3i\pi/8}$ (descent direction) and $x_1^{-3/2}\propto e^{-3i\pi/8}$ cancel identically, not merely to leading order (Proposition B5). The factor $-i$ is the Jacobian of $dx=i\,dy$, not part of the amplitude. Hence $-2\operatorname{Im}T_1$ gives the boxed term with relative error $O(|z|^{-1/2})$. Moreover $\sum_{m\ge2}|T_m|\le2|T_2|=O(|z|^{-1/2}e^{-2\sqrt{2\pi z}})$ and $R_0+R_1=O(e^{-z})$. The only input not derived here is the fixed-saddle Laplace estimate itself, quoted as Lemma B; its hypotheses are Lemmas B1, B3, B4 and Proposition B5, all proved in §8.8.7. $\square$

*Remark on the older formulation.* The pre-2026-10-27 text called this a sketch, gave the oscillatory factor $e^{3i\pi/8}$ as cancelling "to leading order", and stated the remainder as $O(z^{-1/2})$ in the *bracket* without saying that this is $O(z^{-1})$ after multiplication by the prefactor. Both misstatements are corrected in §8.8.7, where it is also shown that the old Lemma B remainder $Cz^{-3/2}$ and constant $\pi^2/\sqrt2$ were wrong by one power of $z$ and by a factor $-i$ respectively.

*Numerical check.*
- Point values: model $1.27\times10^{-5}$ against $\mathcal F(10)=1.41\times10^{-5}$.
- Envelope: between consecutive zeros $\max|\mathcal F|\big/\bigl[\sqrt2\pi^2z^{-1/2}e^{-2\sqrt{\pi z}}/\sqrt2\bigr]=0.943,\ 0.971$ at $z\approx26,\ 108$. The $1/\sqrt2$ appears because, with equal decay and phase rates, the local maxima sit where $|\cos|=1/\sqrt2$. The defect behaves like $0.3/\sqrt z$.
- Decay slope: consecutive maxima give a local slope of $\log|\mathcal F|$ against $\sqrt z$, corrected by $-\tfrac12\log z$, equal to $-3.5418$ between $\sqrt z=9.52$ and $10.41$. The prediction is $-2\sqrt\pi=-3.5449$.

**Corollary 8.4.2 (infinitely many zeros, asymptotic law).** Given Theorem 8.4.1, $\mathcal F$ has infinitely many positive zeros, and for large $n$ they are simple and satisfy
$$
2\sqrt{\pi z_n}=\bigl(n+\tfrac12\bigr)\pi+O(n^{-1}),\qquad
\boxed{z_n=\frac\pi4\Bigl(n+\frac12\Bigr)^2+c+O(n^{-1}),}\qquad
\Delta^2z_n=\frac\pi2+O(n^{-3}).
$$
In particular:
- $d=\tfrac12$ exactly in $\sqrt{z_n}\approx\tfrac{\sqrt\pi}2(n+d)$;
- $N(R)=\#\{z_n\le R\}=2\sqrt{R/\pi}+O(1)$;
- the exponent of convergence is $\tfrac12$;
- $\mathcal F'(z_{n+1})/\mathcal F'(z_n)\to-e^{-\pi}$.

The zero of $\cos$ at $2\sqrt{\pi z}=\pi/2$ (that is, $n=0$) lies outside the asymptotic range; there $\mathcal F\to-\infty$ (§8.5). Numerically $c=-0.0831$.

*Status.* Conditional on Lemma B (§8.8.7), which supplies the remainder on the real axis and, in the sector, together with the endpoint term $\alpha f_z(1)$; everything else in the reduction is proved. The earlier "proof" via phase accumulation and the intermediate value theorem used the numerically fitted saddle $x_s\approx-0.44\sqrt z$ and is superseded. §8.8.7 proves the hypotheses of Lemma B, §8.9 reduces the corollary to one explicit hypothesis $(H_\sigma)$ and proves the left half-plane part unconditionally.

**Numerical Result 8.4.3 (zeros).** The zeros $z_1,\dots,z_{12}$, re-computed 2026-10-29 at $40$ digits with the Abel–Plana form $R_0+R_1+M_2$ and the analytic derivative (`numerics/ch08_zero_table_recheck.py`), the printed value being the seed of three Newton steps; residuals $\lvert\mathcal F(z_n)\rvert\le1.4\times10^{-52}$ throughout. All are simple, and the signs alternate, $(-1)^n\mathcal F'(z_n)>0$.

| $n$ | $z_n$ | $z_n-\frac\pi4(n+\frac12)^2$ | $\Delta^2z_n-\frac\pi2$ | $\mathcal F'(z_n)$ |
|---|---|---|---|---|
| 1 | 1.598735966667 | $-0.16841$ | — | $+1.27\times10^{-1}$ |
| 2 | 4.838072854254 | $-0.07067$ | $-9.0\times10^{-2}$ | $-1.84\times10^{-3}$ |
| 3 | 9.558187381205 | $-0.06294$ | $-2.4\times10^{-2}$ | $+4.26\times10^{-5}$ |
| 4 | 15.825305996210 | $-0.07901$ | $+1.1\times10^{-2}$ | $-1.13\times10^{-6}$ |
| 5 | 23.674345714953 | $-0.08395$ | $+5.7\times10^{-3}$ | $+3.26\times10^{-8}$ |
| 6 | 33.099875797505 | $-0.08320$ | $-3.1\times10^{-4}$ | $-1.01\times10^{-9}$ |
| 7 | 44.095895970467 | $-0.08275$ | $-5.7\times10^{-4}$ | $+3.28\times10^{-11}$ |
| 8 | 56.662137646400 | $-0.08288$ | $-1.8\times10^{-5}$ | $-1.10\times10^{-12}$ |
| 9 | 70.799157784724 | $-0.08303$ | $+7.8\times10^{-5}$ | $+3.81\times10^{-14}$ |
| 10 | 86.507051851931 | $-0.08310$ | $+3.0\times10^{-5}$ | $-1.35\times10^{-15}$ |
| 11 | 103.785771966466 | $-0.08314$ | $+8.1\times10^{-6}$ | $+4.86\times10^{-17}$ |
| 12 | 122.635296480747 | $-0.08317$ | — | $-1.78\times10^{-18}$ |

*Erratum 2026-10-29, and the law behind it.* The print of 2026-10-27 carried twelve digits in every row, and for $n\ge9$ the
evaluator could not support them: the entries were wrong by $9.9\times10^{-9}$ ($n=9$), $2.8\times10^{-7}$ ($n=10$),
$7.7\times10^{-6}$ ($n=11$) and $2.1\times10^{-4}$ ($n=12$). This is not a misprint but a conditioning fact, and it should be
kept in view wherever these zeros are used. Since $\mathcal F'(z_n)$ decays like $e^{-\pi n}$ — down to $1.8\times10^{-18}$ at
$n=12$ — an evaluator with a residual floor $\varepsilon$ locates the zero only to
$$
\delta z_n\ \approx\ \frac{\varepsilon}{\lvert\mathcal F'(z_n)\rvert},\qquad
\varepsilon=10^{-21}\ \Longrightarrow\ \delta z_{12}\approx5\times10^{-4},
$$
which is what was observed. The floor $10^{-21}$ was that of the older evaluator, which switched $1/\Gamma^*$ at
$\lvert w\rvert=12$; with the switch at $\lvert w\rvert=200$ and $40$ digits the same law gives $\delta z_{12}\approx10^{-35}$,
so the table is now limited by the digits printed, not by the method. Two columns were affected in different degrees: the
drift approaches $-0.08317$ at $n=12$ and is still moving towards the $-1/12=-0.08333$ of Theorem 7.18 at a rate consistent with the
$O(1/n)$ term that §8.11 item 3 leaves open, so it was never in doubt; the second difference
$\Delta^2z_n-\frac\pi2$ *amplifies* the error, so its $n=10,11$ entries changed by an order of magnitude when the zeros were
corrected (this is why the correction matters beyond the table).

The ratios $|\mathcal F'(z_{n+1})/\mathcal F'(z_n)|$ decrease to $1/27.3$ at $n=11$, approaching $e^{-\pi}=1/23.14$. Zeros listed in earlier versions for $n=13,\dots,20$ ($143.0556$, $165.0467$, $188.6087$, $213.7414$, $240.4449$, $268.7193$, $298.5644$, $329.9803$) were not re-verified. They agree with $\frac\pi4(n+\frac12)^2-0.083$ to about $10^{-3}$. For $n>12$, use that formula as the seed for `FindRoot`.

---

### 8.4.4 The value $1$: zeros of $\operatorname{Log}\mathcal F$, and why $\lvert\mathcal F\rvert=1$ is not a closed curve

Once the zeros of $\mathcal F$ are no longer confined to the real axis (§8.4), the logarithmic lift has **two**
distinct special sets, and only one of them consists of zeros of the lift:

- zeros of $\mathcal F$ are **branch points** of $\operatorname{Log}\mathcal F$ (a simple zero gives monodromy $2\pi i$);
- zeros of $\operatorname{Log}\mathcal F$ are the **solutions of $\mathcal F(z)=1$**.

*Terminology.* The name *log-lift* in this manuscript already denotes $W_0$ as the logarithmic lift of $Y_e$
(Remark 2.9.2, `Thrash/06_LogLift_AbelPlana_Consequences.md`). The lift studied here is therefore written
$\mathcal L(z)=\operatorname{Log}\mathcal F(z)$.

**Numerical Result 8.4.4.1 ($\mathcal F=1$ has solutions; seven conjugate pairs).** $\mathcal L$ has the zeros

| pair | $\lvert\mathcal F-1\rvert$ | $\lvert\mathcal F'\rvert$ |
|---|---|---|
| $0.531393506329\pm1.149066702212\,i$ | $1.2\cdot10^{-61}$ | $1.97$ |
| $1.03413415\pm5.95329583\,i$ | — | — |
| $1.65185993\pm12.59007091\,i$ | — | — |
| $0.809438165105\pm18.976996024314\,i$ | $3.4\cdot10^{-61}$ | $1.28$ |
| $1.89010328\pm24.8834\,i$ | — | — |
| $0.485863006044\pm31.616944432245\,i$ | $3.0\cdot10^{-61}$ | $1.63$ |
| $2.29302486\pm37.6123\,i$ | — | — |

Every root is simple ($\lvert\mathcal F'\rvert\approx1$–$2$). The three rows with residuals were re-computed
independently by the lead with the Abel–Plana form $R_0+R_1+M_2$ and the analytic derivative at $60$ digits, starting
from the $8$-digit seeds above and iterating Newton on $\mathcal F-1$; the other four are at the precision of the
scan (form $\mathcal F_H+\mathcal F_K$). No proof of completeness is offered: the list is what a search gives in
$\lvert\operatorname{Im}z\rvert\le40$, and the spacing in $\operatorname{Im}z$ ($4.8,\,6.6,\,6.4,\,5.9,\,6.7,\,6.0$)
suggests one root per $2\pi$ of height rather than a finite set. **Status: numerical.**

**Correction 1: $\{\lvert\mathcal F\rvert=1\}$ is not a bounded closed curve.** The argument "$\lvert\mathcal F\rvert\to\infty$
at $0$ and $\to0$ at $\infty$, hence the level set is one loop around the origin" holds only inside the sector of
Theorem 8.4.1. On the line $\operatorname{Re}z=1$,

| $y$ | $5$ | $10$ | $15$ | $20$ | $30$ | $40$ | $60$ |
|---|---|---|---|---|---|---|---|
| $\lvert\mathcal F(1+iy)\rvert$ | $0.892$ | $1.625$ | $1.604$ | $0.771$ | $1.163$ | $2.085$ | $1.278$ |

— no decay at all, because at $\arg z\to\pi/2$ the saddle degenerates onto the imaginary axis and the flatness of
Theorem 8.8.1 is lost (the same phenomenon as $\lvert\mathcal F(ir)\rvert=O(1)$, §8.11 item 2). Since
$\lvert\mathcal F\rvert\to0$ along the positive axis, the level set meets every line $\operatorname{Re}z=1$,
$\operatorname{Im}z=y$, and is **unbounded**. Consequently the count of solutions of $\mathcal F=1$ is a genuine
two-dimensional problem, not the winding of one loop. On the positive axis the level set crosses once, at
$z=0.5884980915\ldots$, where $\mathcal F=-1$ (verified to $10$ digits) — the *nearest* point to the origin, and the
reason a search on $\mathbb R_+$ finds nothing.

**Correction 2: the jump across the cut is not $2\pi^3i$.** From $\mathcal F=\pi^2\log z+O(z\log z)$ one expects a
jump $2\pi^3i=62.013i$ on $(-\infty,0)$, and this is what an earlier draft of this section asserted. The correct
statement is
$$
\mathcal F(-s+i0)-\mathcal F(-s-i0)=2\pi^3 i\,I(s),\qquad
I(s)=\int_0^1J_0\bigl(2\sqrt{s\,G_e(t)}\bigr)\,dt ,
$$
because the discontinuity comes from $K_0$ crossing its own cut, not from $\log z$. Since $I(0^+)=1$, the value
$2\pi^3i$ is the **limit $z\to0^-$ only**; at $s=1$ the lead's quadrature gives $I(1)=0.2419$ and a jump
$15.001i$ (route F measures $15.02i$). **Status of the formula: theorem (sketch)** (Bessel discontinuity);
**numerical** for the values $I(1)$, and for $\lvert\mathcal F\rvert\ge16.7$ on the cut, which is why
$\mathcal F=1$ has no solution there.

**What this does and does not give.** Does: $\mathcal L$ is *not* zero-free, so a "$\operatorname{Log}\mathcal F$ has no
zeros" reading of the manuscript is closed negatively; and $\mathcal L$ is **not single-valued on the right
half-plane**, since the cuts from the non-real zeros of $\mathcal F$ are unavoidable. Does not: any product or sum
rule in closed form. $\mathcal F$ is not entire, so there is no Hadamard product for it (the product of Theorem 8.6.2 is for
$F_H$), and $\sum_k1/(z_k-1)^2$ has no canonical normalization to compare with. What §8.4.5 now adds is the **conditional**
sum rule (8.4.5.1): it holds exactly for entire $F$ and its deficit for $\mathcal F$ is measured, not known to vanish — so
it is a diagnostic, not a closed form. The residue rule with
$\mathcal F'/\mathcal F$ only counts: $\#\{\lvert z\rvert<R\}=5,7,10,12$ for $R=25,50,100,130$, against
$2\sqrt{R/\pi}=5.6,8.0,11.3,12.9$ — consistent with the real-zero density and nothing more. Evidence:
`Thrash/report_logF.md`, `numerics/route_logF.py`. What *is* exact and local is now §8.4.7: the complex Cauchy
representation (8.4.7.1) computes $\mathcal L$ on any disc in $\operatorname{Re}z>0$ from boundary data and a local
winding number — but, the integrand containing $\mathcal L$ itself, it is a functional equation rather than a closed
form.

**Reading order.** The continuations of this section do not all sit in it: the value $1$ (8.4.4) does, above;
the Hadamard sum rules (8.4.5), the order and type (8.4.6), the Cauchy representation of the log-lift (8.4.7)
and the complete trans-series (8.4.8) follow the product section §8.6.10, because all four are about the product
over the zeros (and its trans-series) rather than about the asymptotics of $\mathcal F$. The numbers, not the
positions, say where they belong.

---

## 8.5 Behaviour at the origin

**Proposition 8.5.1 (logarithmic singularity).** As $z\to0^+$,
$$
\mathcal F(z)=\pi^2\log z+c_0+O\bigl(z\log^2z\bigr),\qquad
c_0=\pi^2\Bigl(1+2\gamma+\int_0^1\log G_e(t)\,dt\Bigr)=\pi^2(1+2\gamma)=21.263384934469\ldots
$$

*Proof.* $F_H(z)=\pi^2+O(z)$ by Proposition 8.2.2. In $F_K$ use $K_0(2\sqrt w)=-\tfrac12\log w-\gamma+O(w\log w)$ where $zG_e\le1$. The complementary set $\{zG_e>1\}$ is $\{1-t\lesssim z\}$, because $G_e\sim(1-t)^{-1}$. On that set the substitution $w=z/(1-t)$ shows the contribution is $O(z\log^2z)$. $\log G_e$ is integrable, since it behaves like $2\log t$ at $0$ and like $-\log(1-t)$ at $1$. $\square$

*Check.* $\mathcal F-\pi^2\log z=19.6305,\ 20.9514,\ 21.2120,\ 21.2557$ at $z=10^{-2},\dots,10^{-5}$. The old reading "between $z^{-1/2}$ and $z^{-1}$" was a misfit of this logarithm.

*Remark 2026-10-30 (the integral vanishes, so $c_0$ is closed).* The integrand of the correction is elementary but not
integrable in closed form, and the value is
$$
\int_0^1\log G_e(t)\,dt=1.1\cdot10^{-23}
$$
at $dps=30$ with three different subdivisions (substituting $t=1-e^{-y}$ and splitting at $10^{-25},\dots,60$), i.e.
**zero to working precision**. Hence the boxed equality $c_0=\pi^2(1+2\gamma)$; the twelve printed digits are
$21.2633849344$, and the exact value $21.263384934469136913\ldots$ follows from $\gamma=0.5772156649015328606\ldots$.
*Status: as written here, $c_0$ rests on the integral identity $\int_0^1\log G_e=0$; the $s$-side remark of
2026-11-01 below establishes the same value without it, so the formula is no longer conditional.* *Independent re-verification
2026-11-09 (`numerics/ch13_H_identity_consequences_2026-11-09.py`): the cancellation-free route
$F=\pi^2S-2\pi^2K$ (with $I=2\int_0^1K_0(2\sqrt{zG_e})dt$ closed) reproduces the anchors to $\ge15$ digits and gives
$\int_0^1\log G_e\,dt=0$ to $\sim10^{-39}$ (vs the $1.1\cdot10^{-23}$ above), so
$c_0=\pi^2(1+2\gamma)=21.26338493446913691338126022665661033899\ldots$ carries only $\pi$ and $\gamma$ — **no** zeta content.* It was a small, well-posed
problem: likely routes are $t\mapsto1-t$ together with the branch algebra of $W_\pm$ (since $G_e$ is built from
$W$ on the two sides of $t=\tfrac12$), or Jensen's formula for a function whose modulus reproduces $G_e$; the
$s$-side route turned out to be the Mellin transform instead.
*Evidence: `numerics/route_F_cauchy_mellin.py` (part `const`), `Thrash/report_F_cauchy_mellin_2026-10-30.md`.*

*Lead check 2026-10-31.* An independent quadrature — endpoint-safe substitutions $t=e^{-y}$ on $(0,\tfrac12)$ and
$t=1-e^{-y}$ on $(\tfrac12,1)$, a series pinning of $G_e$ for $\pi t<0.01$ (where $1-\pi t\cot\pi t$ cancels to
nothing), and a sweep of that threshold over $0.005,\,0.01,\,0.02$ — gives
$\lvert\int_0^1\log G_e\rvert<2\cdot10^{-20}$, with the halves coming out as $-0.8697467866668245$ and
$+0.8697467866668245$ and the residual scaling like the series truncation at the seam rather than like a value. So
the identity is confirmed as *zero at working precision*, while the printed $1.1\cdot10^{-23}$ is better read as an
upper bound than as twenty-three correct digits: a first attempt of this same check quoted $2.1\cdot10^{-12}$, which
was its own seam artefact and not the integral.

*Remark 2026-11-01 ($c_0$ measured on the $s$-side; the status is no longer conditional).* The value of $c_0$ can be
read off the Mellin transform without touching $\int_0^1\log G_e$ at all. By Proposition 8.7.1,
$\int_0^\infty\mathcal F(z)z^{s-1}dz=\pi^2\Gamma(s)E(s)$; if $\Gamma(s)E(s)=-\tfrac1{s^2}+\tfrac{c_1}{s}+O(1)$ then,
using $\mathcal L^{-1}[s^{-2}](t)=t$ and $\mathcal L^{-1}[s^{-1}](t)=1$,
$$
\frac1{2\pi i}\int_{(c)}\pi^2\Gamma(s)E(s)z^{-s}ds=\pi^2\log z+\pi^2c_1+O(z),\qquad\text{so } c_0=\pi^2c_1 .
$$
With $E(s)=-\tfrac1s+e_0+O(s)$ and $\Gamma(s)=\tfrac1s-\gamma+O(s)$ one gets $c_1=e_0+\gamma$, hence
$$
c_0=\pi^2(e_0+\gamma)\qquad\text{and}\qquad c_0=\pi^2(1+2\gamma)\iff e_0=1+\gamma .
$$
$e_0$ is a *smooth* limit, not an asymptotic tail: Richardson extrapolation of $E(s)+1/s$ on the ladder
$s=0.4/2^i$ ($\mathrm{dps}=50$, $N=120$, Stirling/Hurwitz order $J=30$) gives

| level | 0 | 1 | 2 | 3 | 4 | 5 | 6 |
|---|---|---|---|---|---|---|---|
| $e_0-(1+\gamma)$ | $-0.5723$ | $-0.1316$ | $-1.598\cdot10^{-2}$ | $-9.652\cdot10^{-4}$ | $-2.865\cdot10^{-5}$ | $-4.172\cdot10^{-7}$ | $-2.984\cdot10^{-9}$ |

so $e_0=1+\gamma$ to $3\cdot10^{-9}$, i.e. $c_0=\pi^2(e_0+\gamma)=21.2633849050$, against
$\pi^2(1+2\gamma)=21.2633849345$. The residue check $sE(s)\to-1$ holds termwise ($sE(s)+1=1.5772\ldots\times s$ at
$s=10^{-7}$). Thus:
- **$c_0=\pi^2(1+2\gamma)$ is now supported by two disjoint computations** — the $t$-integral above and this
  $s$-side limit — agreeing to $3\cdot10^{-9}$ (the precision of the Richardson tail, not of either method).
- Consequently $\int_0^1\log G_e\,dt=0$ is a **corollary** of Proposition 8.5.1 plus either computation, rather than an
  independent hypothesis. No route to the integral is offered, but nothing downstream depends on one.
- The coefficient $\pi^2$ of $\log z$ has no freedom either: it is $\Gamma$'s simple pole times $E$'s simple pole, so
  it is forced by the residues, independently of $c_0$.

*Evidence: `numerics/ch08_c0_from_E_2026-11-01.py`.*

**Proposition 8.5.2 (the expansion at the origin, with the leading coefficient).** On $\Omega$,
$$
\boxed{\;\mathcal F(z)=\pi^2\log z+c_0+\sum_{n\ge1}z^nP_n\Bigl(\log\frac1z\Bigr),\qquad \deg P_n=n+1,\;}
\tag{8.5a}
$$
and the leading coefficient is explicit:
$$
P_n(L)=-\frac{\pi^2}{n!\,(n+1)!}\,L^{n+1}+O(L^n),\qquad\text{in particular}\quad
P_1(L)=-\frac{\pi^2}{2}L^2+O(L).
\tag{8.5b}
$$
The coefficients are the principal parts of $\pi^2\Gamma(s)E(s)$ at $s=-n$; the pole there has order $n+2$.

*Proof.* By Proposition 8.7.1, $\int_0^\infty\mathcal F(z)z^{s-1}dz=\pi^2\Gamma(s)E(s)$ on $0<\operatorname{Re}s<\tfrac12$, so the $z\to0$ expansion is the sum of the residues picked up on shifting the inverse Mellin contour left, a pole of order $p$ at $s=-n$ contributing $z^n$ times a polynomial in $L=\log\tfrac1z$ of degree $p-1$ (since $\frac1{2\pi i}\oint_{s=-n}u^{-p}z^{-s}ds=z^nL^{p-1}/(p-1)!$, $u=s+n$). Now $E=\text{(ladder)}-\int_0^1\phi_s$; the ladder has poles only at $s=\tfrac12+k$, so it is regular at $s=-n$. Near $x=0$,
$$
\phi_s(x)=x^{-1+s}\,e^{-x}\,x^{x}\,\frac1{\Gamma(x+1)}=x^{-1+s}\sum_{m\ge0}x^mR_m(\log x),\qquad R_m(\log x)=\frac{(\log x)^m}{m!}+O\bigl((\log x)^{m-1}\bigr),
$$
because $x^x=\sum_mx^m(\log x)^m/m!$ and $e^{-x}/\Gamma(x+1)$ is analytic at $0$. Since
$$
\int_0^1x^{m+s-1}(\log x)^jdx=\frac{(-1)^jj!}{(m+s)^{j+1}},
$$
the $m=n$ term of $-\int_0^1\phi_s$ carries a pole of order $n+1$ at $s=-n$ with leading coefficient $-\frac{(-1)^nn!}{n!}=(-1)^{n+1}$, so
$$
E(s)=\frac{(-1)^{n+1}}{(s+n)^{n+1}}+O\Bigl(\frac1{(s+n)^{n}}\Bigr).
$$
$\Gamma$ has a simple pole at $s=-n$ with residue $(-1)^n/n!$, whence
$$
\pi^2\Gamma(s)E(s)=\pi^2\cdot\frac{(-1)^n}{n!}\cdot\frac{(-1)^{n+1}}{(s+n)^{n+2}}+\ldots=-\frac{\pi^2}{n!}\frac1{(s+n)^{n+2}}+\ldots,
$$
and the residue formula with $p=n+2$ gives $P_n$'s leading coefficient $-\frac{\pi^2}{n!(n+1)!}$. $\square$

*Check of (8.5b) at $n=1$.* The prediction is $\mathcal F=\pi^2\log z+c_0-\frac{\pi^2}{2}z\log^2\frac1z+\ldots$, i.e. the fitted coefficient of $z\log^2\frac1z$ must be $-\pi^2/2=-4.934802200544679$. The fit below returns $-4.9348022011$ at the widest window and $-4.93480220110$ at the smallest — agreement to $1.1\cdot10^{-10}$ relative, which is the truncation of the $z^2$ block, not a free parameter. Three further signatures:

- The local exponent of $D(z)=\mathcal F-\pi^2\log z-c_0$ is $1-2/L$ if the leading term is $azL^2$; over $z=2^{-11}\ldots2^{-26}$ it measures $0.795,\,0.807,\,0.820,\,0.830,\,0.839,\,0.848,\,0.855,\,0.862$ against the prediction $0.778,\,0.791,\,0.807,\,0.822,\,0.834,\,0.845,\,0.853,\,0.862$. The drift *is* the logarithm; a fixed power fits the window and nothing else.
- A fit of $\mathcal F-\pi^2\log z$ to $c_0+z(aL^2+bL+c)$ **plus** the $z^2$ block $\log^3,\log^2,\log,1$ at $\mathrm{dps}=50$ over $k=3,\dots,26$, with the window shortened from $k\ge3$ to $k\ge18$, gives

| window | $c_0-\pi^2(1+2\gamma)$ | $a$ |
|---|---|---|
| $k\ge3$ (24 points) | $2.65\cdot10^{-9}$ | $-4.9345671$ |
| $k\ge9$ (18) | $1.68\cdot10^{-13}$ | $-4.93480218$ |
| $k\ge12$ (15) | $1.53\cdot10^{-14}$ | $-4.93480229$ |
| $k\ge15$ (12) | $3.60\cdot10^{-16}$ | $-4.93480221$ |
| $k\ge18$ (9) | $7.56\cdot10^{-18}$ | $-4.93480220$ |

  So the $z$-side alone determines $c_0=\pi^2(1+2\gamma)$ to $7.6\cdot10^{-18}$ and $a=-\pi^2/2$ to $10^{-10}$; both are independent of the $s$-side computation of §8.5.
- Two independent evaluations of $\mathcal F$ at $z=2^{-3}\ldots2^{-11}$ (the Abel–Plana scheme here and the $u=z-\log q$ / $q=e^{-2\pi y}$ parametrisation of `ch08_phi_0525_2026-11-01.py`) agree to the working precision, so these small-$z$ values are certified rather than an artefact of one quadrature.

*Consequence used in §8.6.7.* (8.5a) is exactly what makes a lift $\sum_nA_n\mathcal F(\lambda_nz)$ analysable: with $D(s)=\sum_nA_n\lambda_n^{-s}$ the $z^n$ block of the lift is $z^n$ times a polynomial in $L$ whose degree is $n+1$ minus the order of vanishing of $D$ at $s=-n$. By (8.5b) the coefficient of $L^{n+1}$ there is $-\frac{\pi^2}{n!(n+1)!}D(-n)$, so the criterion is read off from the power sums $D(-n)=\sum_nA_n\lambda_n^n$ with known constants.

*Evidence: `numerics/ch08_lift_smallz_fit_2026-11-01.py`, `ch08_lift_exponent_extended_2026-11-01.py`, `ch08_F_smallz_crosscheck_2026-11-01.py`.*

---

## 8.6 Product representations

### 8.6.1 Hadamard product of the entire part $F_H$ (theorem)

**Theorem 8.6.2.** $F_H$ is entire of order $1$ and type $1$. It has infinitely many zeros, all non-real, in conjugate pairs $\zeta,\bar\zeta$, and
$$
\boxed{\;F_H(z)=\pi^2\,e^{-z/2}\prod_{\zeta}\Bigl(1-\frac z\zeta\Bigr)e^{z/\zeta},\qquad\sum_\zeta|\zeta|^{-2}<\infty .\;}
$$

*Proof.*
- **Order and type.** $|F_H(z)|\le\pi^2e^{|z|}\sum a_n=\pi^2e^{|z|}$, and $F_H(-r)\ge\pi^2a_1e^r=\pi^2e^{r-1}$.
- **Zeros.** There are none on $\mathbb R$ (Proposition 8.2.2). Real coefficients give conjugate pairs. With finitely many zeros, $F_H=Pe^{Bz}$ with $P$ a polynomial, which is incompatible with $F_H(x)\sim\pi^2(2x)^{-1/2}$.
- **Constants.** Hadamard's theorem for order $1$ gives $F_H=e^{A+Bz}\prod(1-z/\zeta)e^{z/\zeta}$. Then $e^A=F_H(0)=\pi^2$, and $B=F_H'(0)/F_H(0)=-\tfrac12$. $\square$

The indicator diagram of $\sum a_ne^{-z/n}$ is the segment $[-1,0]$, so the zeros cluster near the imaginary axis with density $1/(2\pi)$ per unit length in each direction. The zeros found in $|z|<45$ (upper half-plane) are
$$-0.3188+3.9834i,\ 0.6688+9.9777i,\ 0.6851+16.8156i,\ 0.9177+22.2699i,\ 0.9916+29.7689i,\ 1.2908+34.4489i,\ 0.6932+42.4401i .$$
With these 7 pairs the truncated product matches $F_H$ to $9\times10^{-4}$ at $z=\tfrac12$ and $1.4\times10^{-2}$ at $z=2$, which is the size of the truncation error.

The zeros $\zeta$ are **not** the zeros $z_n$ of $\mathcal F$. Theorem 8.6.2 is a theorem about the entire block $F_H$ only.

#### 8.6.3 Newton sums of the zeros of $F_H$ are rational, and are half-integer zeta values (2026-11-01)

Write $F_H(z)/\pi^2=\sum_{m\ge0}(-z)^mM_m/m!$ with the moments
$$
M_m:=\sum_{n\ge1}a_n\,n^{-m},\qquad a_n=\frac{n^{n-1}e^{-n}}{n!}.
$$
By Stirling, $a_n=(2\pi)^{-1/2}\sum_{j\ge0}s_jn^{-3/2-j}$ with $s=(1,-\tfrac1{12},\tfrac1{288},\tfrac{139}{51840},-\tfrac{571}{2488320},\dots)$, so formally
$$
M_m=\frac{1}{\sqrt{2\pi}}\sum_{j\ge0}s_j\,\zeta\!\Big(\frac32+j+m\Big)\qquad\text{(asymptotic; the exact value is the sum over }n).
\tag{8.6a}
$$

**The truncation error of (8.6a) is $m$-independent.** With eight coefficients ($j\le7$) every $M_m$, $m=0,\dots,4$, is reproduced with the *same* absolute error $7.65\ldots7.66\times10^{-5}$ — although the eight-term partial sum of $\sum_j s_j$ alone is nowhere near $1$. The reason is that for $j\ge8$ the factors $\zeta(\tfrac32+j+m)=1+2^{-3/2-j-m}+\dots$ are $1$ to $O(10^{-4})$, so the omitted tail is $\sum_{j\ge8}s_j$ and carries no $m$-dependence; subtracting that one constant (equivalently: Borel-resumming the tail) is what makes (8.6a) usable. This is the same Gevrey-1 phenomenon as the ladder of §7.4, and it is why (8.6a) may not be quoted as an identity.


**Proposition 8.6.4 (rational moments).** $M_0=1$, $M_1=\tfrac12$, $M_2=\tfrac5{12}$, $M_3=\tfrac7{18}$, $M_4=\tfrac{1631}{4320}$, $M_5=\tfrac{96547}{259200}$.

*Reason (sketch).* $\sum_na_nx^n=T(x)$ is the tree function, $T=xe^{T}$, $T(1/e)=1$. Then $\sum_na_nn^{-m}x^n$ is the $m$-fold iterate of $\int_0^x(\cdot)\,dt/t$ applied to $T$, and the substitution $t=Te^{-T}$, $dt/t=(1-T)\,dT/T$ turns each step into a polynomial integral in $T$ on $[0,1]$. All values are therefore rational. $M_0=1$ and $M_1=\tfrac12$ are $T(1/e)$ and $\int_0^1(1-T)dT$. $\square$

**Extension (2026-11-04): rationality holds for *every* $m$, by the same exact tree substitution — never asymptotic.** The polynomial recurrence $P_0(T)=T$, $P_m(T)=\int_0^T P_{m-1}(\tau)(1-\tau)\,d\tau/\tau$, $M_m=P_m(1)$ is exact and constructive, so $M_m\in\mathbb Q$ for **all** $m$, computed through $M_{25}$: $M_6=\tfrac{40291823}{108864000}$, $M_7=\tfrac{16870575007}{45722880000}$, $M_8=\tfrac{7075000252463}{19203609600000}$, $M_9=\tfrac{2969301738826267}{8065516032000000}$, $M_{10}=\tfrac{13713149169712887583}{37262684067840000000}$, $M_{11}=\tfrac{10557203537780702505907}{28692266732236800000000}$, $M_{12}=\tfrac{22824295420097019403287543949}{62037271437773119488000000000}$, $\dots$ (the decimals approach $e^{-1}$ from above). *Source: `numerics/ch08_moments_extended.py` (`fractions.Fraction` arithmetic).*

*Numerics.* With $n\le20000$ plus the Hurwitz tail of (8.6a), $12M_2=5.000\ldots$ and $18M_3=7.000\ldots$ to 20 digits; $M_4$, $M_5$ agree with the fractions to $6\times10^{-17}$, $3\times10^{-15}$. *Source: `numerics/ch08_FH_explicit_formula_2026-11-01.py`.*

**Corollary 8.6.5 (explicit formula for the zeros of $F_H$).** Taking the logarithm of Theorem 8.6.2,
$$
\log\frac{F_H(z)}{\pi^2}+\frac z2=-\sum_{m\ge2}\frac{N_m}{m}z^m,\qquad N_m:=\sum_\zeta\zeta^{-m},
$$
so the Newton sums are polynomials in the moments: $N_2=M_1^2-M_2$, $N_3=M_3/2-\tfrac32M_1M_2+M_1^3$, and so on. Hence
$$
\boxed{\;\sum_\zeta\frac1\zeta=0\ (\text{in the Hadamard sense}),\quad N_2=-\frac16,\quad N_3=\frac1{144},\quad N_4=\frac{199}{25920},\quad N_5=-\frac{4703}{6220800}.\;}
$$
$N_1=0$ is the statement $B=-\tfrac12=-M_1$ of Theorem 8.6.2. By (8.6a), each $N_m$ is also a finite polynomial in the half-integer values $\zeta(\tfrac32+k)$, so the Newton sums of the zeros of $F_H$ **are** combinations of the half-integer zeta ladder, with rational total.

*Numerical check (zeros vs exact).* A multi-start Newton scan ($|F_H|<10^{-12}\pi^2$, $\operatorname{Im}z\le220$) found 16 pairs, whose first seven reproduce the seven anchors of Theorem 8.6.2 to $1.5\times10^{-4}$ ($-0.31876+3.98336i$ vs $-0.3188+3.9834i$; $0.69354+42.43997i$ vs $0.6932+42.4401i$). Newton sums of the list:

| $m$ | from the 16 pairs | exact | rel. difference |
|---|---|---|---|
| 2 | $-0.16279$ | $-\tfrac16$ | $2.3\times10^{-2}$ |
| 3 | $0.0069453$ | $\tfrac1{144}$ | $1.3\times10^{-4}$ |
| 4 | $0.00767734$ | $\tfrac{199}{25920}$ | $1.7\times10^{-5}$ |

The agreement improves with $m$ by exactly the factor expected when a *fixed* set of far zeros is missing, since $|\zeta|^{-m}$ suppresses them increasingly: the scan below $220$ leaves a deficit of $-3.9\times10^{-3}$ in $N_2$ but only $+9\times10^{-7}$ in $N_3$. So the exact values above are the content, and the zero list serves as a consistency check at the $10^{-4}$–$10^{-5}$ level for $m\ge3$; $N_2$ is the one that needs the far tail, which is why it is stated exact rather than measured.

*Status.* Proposition: proved in sketch, values exact (moments measured to 20 digits with zero residual). Corollary: theorem (given 8.6.2). Open: a closed form for $M_m$; the denominators $12,18,4320,259200,6220800$ are not yet identified.

**Remark 8.6.6 (the tree unification — one branch point generates both $C[n]$ and the $F_H$ moments, 2026-11-05).** The Cayley tree $T=xe^{T}$, $T=-W_0(-x)$, $T(e^{-1})=1$, is a *single* source of both the coefficient object and the spectral moment ladder. Put $u(T):=-\log(ex)=T-1-\log T=\int_1^T\frac{\tau-1}{\tau}d\tau$ (double zero at $T=1$, $du=\frac{1-T}{T}dT$ rational) and define the single coefficient object
$$
R(s)=1-T\!\left(e^{-1-s^{2}/2}\right),\qquad (1-R)e^{R}=e^{-s^{2}/2},\qquad R\,R'=s(1-R).
$$
Then the two read-outs are **the same function $R$** at **the same branch point**, read by two mutually inverse functionals:

* **coefficients:** $C[n]=(-1)^{n}(n+1)[s^{n+1}]R(s)$ — the local Taylor functional at $s=0$;
* **moments (exact bridge identity, a theorem):**
$$
M_m=\frac{1}{\Gamma(m)}\int_0^\infty t^{m-1}\bigl[1-R(\sqrt{2t})\bigr]dt=\frac{1}{\Gamma(m)}\int_0^\infty t^{m-1}T(e^{-1-t})\,dt,
$$
since $1-R(\sqrt{2t})=T(e^{-1-t})=\sum_n a_ne^{-nt}$ and $\int_0^\infty t^{m-1}e^{-nt}dt=\Gamma(m)n^{-m}$.

The same parabolic tangency supplies both structural features: it forces the Gaussian $e^{-s^{2}/2}$ (the degree-2 tangency, hence the $(+,+,-,-)$ sign pattern of $C[2n]$ via the four preimages $s^4=-16\pi^2$ of the branch point), and it makes $du$ rational (hence $M_m=P_m(1)\in\mathbb Q$ with $P_0=T$, $P_m=\int_0^T P_{m-1}\frac{1-\tau}{\tau}d\tau$). Equivalently, $xT'=\frac{T}{1-T}$ generates $Y_e$ (hence $C[n]$, via the bilateral Laplace transform of $\frac{W(e^{x-1})}{1+W(e^{x-1})}$, Thm 2.11) while the moments are generated by its *inverse* operator $\int\frac{dx}{x}$ — a Mellin duality. The Newton sums extend accordingly: with $N_m:=\sum_\zeta\zeta^{-m}$,
$$
N_6=-\frac{5719103}{13063680000},\quad N_7=\frac{2142714097}{32920473600000},\quad N_8=\frac{2391435203497}{96786192384000000},
$$
all rational, consistent with Cor. 8.6.5. *Honest scope:* the unification is exact at the level of the generating object ($R$ reproduced to $4\times10^{-51}$, the bridge to $0$ residual at 52 digits, $C[n]$ to $n=259$), but there is **no** closed bijection $C[n]\leftrightarrow N_m$ beyond "both read $T$"; the two read-outs are genuinely different — a local Taylor vs a global Mellin — functional of the one object. The Stirling ladder (8.6a) remains the *only* route from rational $M_m$ to the half-integer zeta content, and it is asymptotic, not exact. *Source: `numerics/ch09_tree_unification.py`.*


*Wolfram code (`numerics/ch07_FH_hadamard.wl`):*
```mathematica
nN = 2000; jmax = 60; prec = 40;
av = N[Table[n^(n - 1) Exp[-n]/n!, {n, 1, nN}], prec];
st = {1, -1/12, 1/288, 139/51840, -571/2488320};          (* Stirling for n^n e^-n/n! *)
tj = Table[N[(2 Pi)^(-1/2) Sum[st[[k + 1]] HurwitzZeta[3/2 + j + k, nN + 1], {k, 0, 4}], prec], {j, 0, jmax}];
FH[z_?NumericQ] := Pi^2 (av . Exp[-z/Range[nN]] + tj[[1]] + Sum[(-z)^j/j! tj[[j + 1]], {j, 1, jmax}]);
zeta = z /. FindRoot[FH[z] == 0, {z, -1 + 10 I}, WorkingPrecision -> 30];   (* one zero *)
had[z_, zl_] := Pi^2 Exp[-z/2] Product[(1 - z/r) (1 - z/Conjugate[r]) Exp[z (1/r + 1/Conjugate[r])], {r, zl}];
```

### 8.6.7 When is a lift better than $\mathcal F$? $D(0)=0$, and what it really buys (2026-11-01)

Write $\mathcal G(z)=\sum_{n}A_n\mathcal F(\lambda_nz)$ with $\lambda_n>0$ and the Dirichlet polynomial
$$
D(s)=\sum_nA_n\lambda_n^{-s},
$$
so $D(0)=\sum_nA_n$ and $D(-k)=\sum_nA_n\lambda_n^{k}$. The question of §8.7.1 — *is some $\mathcal G$ strictly better than $\mathcal F$?* — has a sharp answer at $z=0$, and it is not the answer one expects from the power sums alone.

**Proposition 8.6.8 (structure of a lift at the origin).** With (8.5a),
$$
\boxed{\;\mathcal G(z)=\pi^2D(0)\log z+\pi^2\sum_nA_n\log\lambda_n+z\,W(L)+O\bigl(z^2\log^3z\bigr),\qquad L=\log\frac1z,\;}
\tag{8.6b}
$$
where $W$ is a polynomial in $L$ of degree $2-\nu_{-1}$, $\nu_{-1}$ being the order of vanishing of $D$ at $s=-1$. More generally the $z^m$ block of $\mathcal G$ has degree $m+1-\nu_{-m}$ in $L$, with $\nu_{-m}=\operatorname{ord}_{s=-m}D$ (and degree $0$, i.e. no logarithm, when $\nu_{-m}=m+1$).

*Proof.* Insert (8.5a) into the sum. The $m$-th block of $\mathcal F(\lambda_nz)$ is $(\lambda_nz)^mP_m(L-\log\lambda_n)$, a polynomial of degree $m+1$ in $L$ whose coefficients are polynomials in $\log\lambda_n$; summing with weights $A_n$ replaces each coefficient by $\sum_nA_n\lambda_n^m$ times a power of $\log\lambda_n$, i.e. by $(\pm1)^jD^{(j)}(-m)$. The coefficient of $L^{m+1}$ is $D(-m)$ times the leading coefficient of $P_m$, so the degree drops exactly by the order of vanishing of $D$ at $s=-m$. $\square$

**Corollary 8.6.9 (the criterion, and its limit).**
1. $\mathcal G$ is bounded at $0$ $\iff$ $D(0)=0$. Then $\mathcal G(0)=\pi^2\sum_nA_n\log\lambda_n=\pi^2\log\prod_n\lambda_n^{A_n}$.
2. Hence the Weierstrass exponent $h_{\mathcal G}$ of Proposition 8.6.11 applied to $\mathcal G$ has a finite limit at $z=0$ $\iff$ $D(0)=0$ **and** $\prod_n\lambda_n^{A_n}\neq1$, with $h_{\mathcal G}(0)=\log\bigl(\pi^2\log\prod_n\lambda_n^{A_n}\bigr)$ modulo the product factor. Without $D(0)=0$, $h_{\mathcal G}(z)=\pi^2D(0)\log z+O(1)$ diverges logarithmically — this is exactly the divergence of $h$ for $\mathcal F$ itself, so the lift *removes the obstruction* in the precise sense of making $h$ finite. *Caveat:* that $h_{\mathcal G}$ exists at all presupposes a genus-$1$ Weierstrass product for $\mathcal G$. Proposition 8.6.13 proves the sparsity only for the zeros of $\mathcal F$; for a general lift it remains a hypothesis. What is unconditional here is the statement about $\log\mathcal G$, i.e. the limit of the quotient.
3. No lift of this family is analytic at $z=0$, and not merely because of the log: analyticity would need $\nu_{-m}\ge m+1$ at every $m\ge1$, but a Dirichlet polynomial has finitely many zeros, so $\nu_{-m}=0$ for all large $m$. The best a lift can do is push the first non-analytic term to $z^M$ for arbitrarily large $M$.

**What this does *not* say — a claim of mine, refuted by the measurement.** It is tempting to read "$\nu_{-1}\ge1$" as "one power of $z$ faster", i.e. $O(z^2\log^3z)$ for the second difference. That is wrong: killing $D(-1)$ removes the $L^2$ coefficient $aD(-1)$ of the $z$-block, but the $L^1$ coefficient is $-2a\sum_nA_n\lambda_n\log\lambda_n=2aD'(-1)$, a *different* condition. One power of the logarithm is bought per order of vanishing, not one power of $z$. The data distinguish the two sharply, since $zL^2$ and $zL$ have local exponents $1-2/L$ and $1-1/L$:

| lift | $D(0)$ | $D(-1)$ | $D'(-1)$ | flat quotient at $z=4.8\cdot10^{-7}$ | predicted | degree |
|---|---|---|---|---|---|---|
| $\mathcal F(z)-\mathcal F(2z)$ | $0$ | $-1$ | $-1.386$ | $R/(zL^2)=4.622$ | $\pi^2/2=4.9348$ | $2$ |
| $\mathcal F(z)-2\mathcal F(2z)+\mathcal F(3z)$ | $0$ | $0$ | $-0.5232$ | $R/(zL)=4.888$ | $5.164$ | $1$ |
| $\mathcal F-3\mathcal F(2z)+3\mathcal F(3z)-\mathcal F(4z)$ | $0$ | $0$ | $-0.1835$ | $R/(zL)=\mathbf{1.8166}$ | $\mathbf{1.8111}$ | $1$ |
| $\mathcal F(z)-2\mathcal F(4z)+\mathcal F(9z)$ (control) | $0$ | $2$ | $-8.685$ | $R/(zL^2)=-5.613$ | $-9.8696$ | $2$ |

Here $R:=\mathcal G-\pi^2\sum A_n\log\lambda_n$ is the residual from the **predicted** limit of (8.6b) (nothing fitted); the predictions use only $a=-\pi^2/2$ from (8.5b), $D(-1)$ and $D'(-1)$, which are elementary sums of the given $A_n,\lambda_n$. Four readings:
- row 1: $D(-1)\neq0$ gives degree $2$, and the quotient $4.622$ is climbing toward $-a=\pi^2/2=4.9348$ — not flat yet because at $z=5\cdot10^{-7}$ the $O(zL)$ admixture is still $6\%$;
- rows 2–3: $D(-1)=0$ drops the degree to $1$. Row 3 is the sharp test, because there $D(-2)=\sum A_n\lambda_n^2=1-12+27-16=0$ kills the $L^3$ coefficient of the $z^2$ block as well, so the remainder is genuinely smaller: the measured $1.8166$ sits on the prediction $2aD'(-1)=1.8111$ to $0.3\%$, and the quotient is flat in the fifth digit across five decades ($1.700,1.756,1.807,1.818,1.818,1.817,1.8166$);
- row 4 is the control that makes the test meaningful: same weights $(1,-2,1)$ but $\lambda_n=n^2$, so $D(-1)=2\neq0$, the degree stays $2$, and the quotient drifts toward $-2a=9.8696$ in magnitude with the right sign ($-0.104,-1.698,-3.107,-4.190,-4.999,-5.613$). The speed-up is therefore a property of $D$, not of second differences as such.

Notice what row 3 buys: with $a=-\pi^2/2$ known exactly, the coefficient $1.8111$ is *predicted*, not fitted, so the agreement tests the coefficient formula of Proposition 8.6.8, the log-degree rule, and the closed form (8.5b) simultaneously.

**Verdict on "is the lift better?"** In one respect, yes, and it is a qualitative change that is measured rather than argued: $h$ passes from $h(z)=\pi^2\log z+O(1)$, which has no finite limit, to a function holomorphic at $0$. That is precisely the obstruction of §8.4.6 removed, and it happens as soon as $D(0)=0$ — the simplest lift $\mathcal F(z)-\mathcal F(2z)$ already suffices. In every other respect, no:
- the lift is never analytic at $0$ (Corollary 8.6.9.3), so the gain is a finite jet, not a class change;
- it costs the canonical object: no choice of $(A_n,\lambda_n)$ is distinguished, and by Proposition 8.7.6 none of them changes $\Phi$;
- the zeros do not improve. The lift's zero count keeps the $\sqrt R$ law ($19$ zeros to $R=300$ against $38.9$ for the $\zeta$ law, Möbius census), so it does not reproduce $R\log R$, and the zeros of $\mathcal G$ are not the zeros of $\mathcal F$ nor of $\zeta$.

So the honest summary for §8.7.1 is: **the family can regularise the Weierstrass exponent at $z=0$, and cannot do anything else.** The $\zeta$ content sits in the multiplier, and the multiplier is fixed.

*Evidence: `numerics/ch08_lift_analytic_criterion_2026-11-01.py` (four lifts, predicted limits, flat quotients), `ch08_lift_smallz_fit_2026-11-01.py` ($a$ and $c_0$), `ch08_lift_log_criterion_2026-11-01.py` (the gate on $\mathcal F(0.5),\mathcal F(1),\mathcal F(2),\mathcal F(3)$, 11 digits).*

### 8.6.10 Product over the zeros of $\mathcal F$ (theorem since 2026-11-01)

$\mathcal F$ is not entire (Proposition 8.5.1), so Hadamard's theorem does not apply to it. What holds is a Weierstrass product on the slit plane — and, since 2026-10-29, it must be of genus $1$. Since 2026-11-01 the convergence hypothesis is no longer an assumption: it is Proposition 8.6.13 below, so the section's title is now a statement about a theorem rather than about a conditional.

**Proposition 8.6.11 (Weierstrass form on the slit plane, genus $1$).** Let $\{\zeta_k\}$ be **all** zeros of $\mathcal F$ in $\Omega$ and suppose $\sum|\zeta_k|^{-2}<\infty$ — which is the case, by Proposition 8.6.13. Then
$$
\mathcal F(z)=e^{h(z)}\prod_k\Bigl(1-\frac z{\zeta_k}\Bigr)e^{z/\zeta_k},\qquad h\text{ holomorphic on }\Omega .
$$

*Proof.* With $\sum|\zeta_k|^{-2}<\infty$ the product converges locally uniformly on $\mathbb C$, is entire, and has exactly the zeros $\zeta_k$ with multiplicity. The quotient is holomorphic and zero-free on the simply connected $\Omega$, so it has a logarithm there. The product contributes no singularity at $z=0$, so the logarithmic singularity of Proposition 8.5.1 is carried by $h$. $\square$

**Lemma 8.6.12 (growth on the slit plane).** There is $C<\infty$ such that $|\mathcal F(z)|\le e^{C(1+|z|)}$ for every $z\in\Omega$. More precisely $|F_K(z)|\le C(1+\log(2+|z|))$.

*Proof.* $|F_H(z)|\le\pi^2e^{|z|}\sum_na_n=\pi^2e^{|z|}$, by Proposition 8.2.2, where $\sum a_n=1$ is proved. For $z\in\Omega$ the principal square root has $\operatorname{Re}\sqrt z>0$, and $G_e\ge0$ on $[0,1]$, so $u=2\sqrt{zG_e(t)}$ has $\operatorname{Re}u>0$ for $0<t<1$ and the representation $K_0(u)=\int_0^\infty e^{-u\cosh\tau}d\tau$ applies. On $\operatorname{Re}u>0$ the standard estimates give $|K_0(u)|\le C(1+|\log|u||)$ — the expansion $K_0(u)=-\log(u/2)-\gamma+O(u^2\log u)$ at $0$ and decay $O(e^{-\operatorname{Re}u}(\operatorname{Re}u)^{-1/2})$ at $\infty$. Hence
$$
|F_K(z)|\le2\pi^2C\int_0^1\Bigl(1+\bigl|\log\bigl(2\sqrt{zG_e(t)}\bigr)\bigr|\Bigr)dt\le C'\bigl(1+\log(2+|z|)\bigr),
$$
because $\int_0^1|\log G_e|\,dt<\infty$: $G_e=\tfrac12(\pi t)^2(1+O(t^2))$ at $0$ and $G_e=\frac1{1-t}-\log(1-t)+O(1)$ at $1$. $\square$

**Proposition 8.6.13 (the zero set is sparse enough for genus $1$).** Let $\zeta_k$ be the zeros of $\mathcal F$ in $\Omega$, with multiplicity, and $N(R)=\#\{k:|\zeta_k|\le R\}$. Then
$$
N(R)=O(R^{3/2}),\qquad\text{hence}\qquad\sum_k|\zeta_k|^{-2}<\infty .
\tag{8.6c}
$$
In particular **the hypothesis of Proposition 8.6.11 is not a hypothesis but a theorem**, so the Weierstrass factorisation there is unconditional. *Status: **theorem** (added 2026-11-01).*

*Proof.* Choose $a\in(0,10^{-3}]$ with $\mathcal F(a)\ne0$. This is possible for *every* sufficiently small $a>0$: by Proposition 8.5.1, $\mathcal F(z)=\pi^2\operatorname{Log}z+O(1)$ as $z\to0$ in $\Omega$, so $|\mathcal F|\to\infty$ along $(0,\varepsilon)$ and $\mathcal F$ does not vanish there. The map
$$
\varphi(\xi)=a\Bigl(\frac{1+\xi}{1-\xi}\Bigr)^2
$$
is a biholomorphism $\mathbb D\to\Omega$: the Cayley map $\xi\mapsto\omega=(1+\xi)/(1-\xi)$ takes $\mathbb D$ onto $\operatorname{Re}\omega>0$, and $\omega\mapsto a\omega^2$ takes that half-plane onto $\mathbb C\setminus(-\infty,0]$ because $\arg\omega^2\in(-\pi,\pi)$. Put $f=\mathcal F\circ\varphi$. Then $f$ is holomorphic on $\mathbb D$, $f(0)=\mathcal F(a)\ne0$, and by Lemma 8.6.12 together with $|\varphi(\xi)|\le4a(1-|\xi|)^{-2}$,
$$
|f(\xi)|\le\exp\bigl(C_1(1-|\xi|)^{-2}\bigr),\qquad C_1=C(1+4a).
$$
Jensen's formula on $\mathbb D$ gives, for $0<r<R<1$, with $n(r)$ the number of zeros of $f$ in $|\xi|\le r$,
$$
n(r)\log\frac Rr\le\log\max_{|\xi|=R}|f|-\log|f(0)|\le C_1(1-R)^{-2}+C_2 .
$$
With $R=\tfrac12(1+r)$ and $\log\frac Rr=\log\bigl(1+\frac{1-r}{2r}\bigr)\ge\frac{1-r}{4}$ for $r\ge\tfrac12$, this reads
$$
n(r)\le C_3(1-r)^{-3},\qquad\tfrac12\le r<1 .
\tag{8.6d}
$$
It remains to read (8.6d) back in the $z$-plane. For a zero $\zeta=\varphi(\xi)$ write $u=1-\xi$. Then $|\zeta|=a|2-u|^2/|u|^2$, and $|u|\le2.1\sqrt{a/|\zeta|}$ follows from $|2-u|\le2+|u|$ as soon as $|\zeta|\ge441a$; in that regime $|u|\le2.1\sqrt a\le0.1$. Also $|2-u|\ge1.9$, hence $|u|\ge1.9\sqrt{a/|\zeta|}$, and
$$
1-|\xi|=\frac{1-|1-u|^2}{1+|1-u|}=\frac{2\operatorname{Re}u-|u|^2}{1+|1-u|}\ \ge\ \tfrac12\bigl(2\operatorname{Re}u-|u|^2\bigr)\ \ge\ 0.59\,|u| ,
$$
the last step because $\operatorname{Re}u=|u|\cos\psi\ge0.64|u|$ with $\psi=\arg u$, and $|u|\le0.1$. Here $\psi=-\tfrac12\arg\zeta+O(|u|)$, since $\zeta/a=((2-u)/u)^2$ and $\arg(2-u)=O(|u|)$; and every zero has $\operatorname{Re}\zeta\ge-0.7017$ (Corollary 7.26), so for $|\zeta|\ge4$ one has $\cos(\arg\zeta)\ge-0.176$ and $\cos\frac12\arg\zeta\ge0.70$, hence $\cos\psi\ge0.64$ once $|u|\le0.1$ is taken into account. Therefore
$$
1-|\xi|\ \ge\ 0.59\cdot1.9\sqrt{a/|\zeta|}\ =\ 1.12\sqrt{a/|\zeta|}\ \ge\ \sqrt{a/R}\qquad(4\le|\zeta|\le R),
$$
so every zero with $4\le|\zeta|\le R$ lies in $|\xi|\le1-\sqrt{a/R}$, and (8.6d) gives
$$
N(R)\le N(4)+n\bigl(1-\sqrt{a/R}\bigr)\le N(4)+C_3\bigl(a/R\bigr)^{-3/2}=O(R^{3/2}).
$$
Finally $\sum_k|\zeta_k|^{-2}=\int_0^\infty R^{-2}\,dN(R)=2\int_0^\infty N(R)R^{-3}\,dR<\infty$, by integration by parts, the boundary terms vanishing at both ends. $\square$

*Remark.* The exponent $\tfrac32$ is an artefact of the map $\varphi$ (the growth class $\exp(C(1-|\xi|)^{-2})$ costs two powers of $(1-|\xi|)^{-1}$): the truth is $N(R)=0.1218\,R+O(1)$, measured. Nothing in the factorisation needs the sharper rate — genus $1$ needs only $\sum|\zeta_k|^{-2}<\infty$ — and no soft argument can supply it: a function of order $1$ has $N(R)=O(R^{1+\varepsilon})$, and the conformal map from $\Omega$ to the disc turns $|z|\sim R$ into $1-|\xi|\sim R^{-1/2}$ precisely because the zeros sit against the boundary of the square-root coordinate. What the sharper rate *does* need is the counting function of the off-axis family, i.e. [Problem 14.39](14_Open_Problems.md#problem-1439-the-three-zero-families-of-the-ladder-object-h-asymptotics-and-the-constant-q_2) and §8.11 item 12. The geometric step "$1-|\xi|\ge\sqrt{a/|\zeta|}$ for $|\zeta|\ge4$" is checked in `numerics/ch07_product_convergence_2026-10-31.py` on all $111$ tabulated zeros (the smallest ratio is $1.41$, at $|\zeta|=231.34$; the largest $|1-\xi|$ is $0.0488$).

*Correction 2026-10-29.* The printed version used genus $0$, $\prod_k(1-z/\zeta_k)$, under the hypothesis $\sum|\zeta_k|^{-1}<\infty$. **That hypothesis cannot hold**: the non-real zeros of $\mathcal F$ sit at $\arg z/\pi=0.456$–$0.499$, i.e. against the imaginary axis at height $\operatorname{Im}z\approx\lvert z\rvert$, and by the census of §8.4 below they number thirty-eight in $1\le\operatorname{Im}z\le320$ — a density of $0.1218$ per unit of height, so $\sum|\zeta_k|^{-1}$ diverges like $\sum_k1/k$. Genus $1$ is the correct form, and $\sum|\zeta_k|^{-2}$ is exactly the convergence that a positive density gives. (The figure $1/(2\pi)$ quoted here in the printed version is the density of the zeros of $F_H$, Theorem 8.6.2 — measured spacing $6.4$ against $2\pi=6.28$ on the seven zeros of $\lvert z\rvert<45$ — not the density of the zeros of $\mathcal F$; the lower measured value $\approx0.12$ changes the constant, not the divergence.) Two things this does **not** provide: an explicit product (the zero set is known only through the census of §8.4 — complete for $0.02\le\operatorname{Re}z\le32$, $1\le\operatorname{Im}z\le320$, individual certificates for every root), and any normalisation of $h$ (which is why the sum rule $\sum1/(z_k-1)^2$ has no canonical form here, §8.4.4).


**Conjecture 8.4a — falsified 2026-10-29.** The statement was: *the zeros of $\mathcal F$ in $\Omega$ are exactly the real $z_n$*, hence
$$
\mathcal F(z)=A(z)\prod_{n\ge1}\Bigl(1-\frac z{z_n}\Bigr),\qquad A<0\text{ on }(0,\infty).
$$
**It is false: $\mathcal F$ has non-real zeros.** Thirty-eight conjugate pairs are certified by the argument
principle (winding number $1$ on a $0.4\times0.4$ box around each root, and $0$ on the shifted box) and by Newton:

| conjugate pair | $\lvert\mathcal F\rvert$ at the root | $\lvert\mathcal F'\rvert$ | $\arg z/\pi$ |
|---|---|---|---|
| $2.72074604342630351270\pm19.61788928193700573180\,i$ | $1.4\cdot10^{-31}$ | $0.11357$ | $0.45613$ |
| $1.53826585888229994009\pm31.98173507970060542272\,i$ | $1.1\cdot10^{-40}$ | $0.41228$ | $0.48470$ |
| $1.26522227655187782901\pm43.56544359781116242387\,i$ | $4.4\cdot10^{-40}$ | $0.56663$ | $0.49076$ |
| $2.65222523146657561000\pm54.55767365795963471318\,i$ | $4.4\cdot10^{-41}$ | $0.15457$ | $0.48454$ |
| $3.87299001545365240630\pm60.81812171698836337670\,i$ | $2.9\cdot10^{-41}$ | $0.07330$ | $0.47976$ |
| $1.02730329085352351913\pm70.17139742042010800840\,i$ | $5.6\cdot10^{-40}$ | $0.76111$ | $0.49534$ |
| $0.83355741915789596182\pm80.77568224297019680010\,i$ | $9.4\cdot10^{-40}$ | $0.94655$ | $0.49671$ |
| $2.81400172180184844045\pm89.97630068588425003840\,i$ | $1.4\cdot10^{-40}$ | $0.19672$ | $0.49005$ |
| $2.00667676769597710225\pm96.62560194639615288780\,i$ | $2.5\cdot10^{-48}$ | $0.33120$ | $0.49339$ |
| $1.10975224396843520505\pm106.84426177916087904300\,i$ | $7.8\cdot10^{-38}$ | $0.69253$ | $0.49669$ |
| $6.16642264069121451632\pm115.37841922682446211600\,i$ | $4.7\cdot10^{-40}$ | $0.02772$ | $0.48300$ |
| $1.66663991808669646572\pm119.64497315734659231100\,i$ | $1.1\cdot10^{-38}$ | $0.35715$ | $0.49557$ |
| $1.56932924604286024325\pm130.15934588757633906300\,i$ | $6.5\cdot10^{-41}$ | $0.50188$ | $0.49616$ |
| $2.47937621834492164718\pm137.21697532883869794900\,i$ | $8.6\cdot10^{-39}$ | $0.30063$ | $0.49425$ |
| $0.56455092478085513930\pm145.62845302223912681600\,i$ | $8.9\cdot10^{-41}$ | $1.30754$ | $0.49877$ |
| $0.83369316348825587838\pm155.64069346275415394700\,i$ | $3.9\cdot10^{-39}$ | $0.98893$ | $0.49829$ |
| $3.41854015340096594844\pm163.20384461795372933200\,i$ | $5.1\cdot10^{-51}$ | $0.14956$ | $0.49333$ |
| $1.97052452254512071189\pm170.41419151124412920600\,i$ | $1.4\cdot10^{-39}$ | $0.30743$ | $0.49632$ |
| $5.71140609975567357142\pm178.07011144867033521800\,i$ | $1.6\cdot10^{-39}$ | $0.03831$ | $0.48979$ |
| $1.44899778456119483683\pm183.24527683161399558700\,i$ | $2.8\cdot10^{-38}$ | $0.47460$ | $0.49748$ |
| $1.14573561738380414098\pm193.86223286747624005700\,i$ | $5.2\cdot10^{-38}$ | $0.68345$ | $0.49812$ |
| $4.91503609368791806281\pm200.93810016742771264900\,i$ | $5.9\cdot10^{-39}$ | $0.06033$ | $0.49222$ |
| $2.05112134588327762804\pm207.15930889772309107\,i$ | $6.8\cdot10^{-52}$ | $0.28203$ | $0.49685$ |
| $3.454786297036609431474\pm214.7177536597635383631\,i$ | $3.7\cdot10^{-42}$ | $0.155790$ | $0.49488$ |
| $0.8598136200694648509938\pm221.5648076118735947575\,i$ | $6.7\cdot10^{-41}$ | $0.982492$ | $0.49876$ |
| $0.4038270879585624661551\pm231.3378366458446283032\,i$ | $6.0\cdot10^{-41}$ | $1.583$ | $0.49944$ |
| $2.111628784521134796742\pm239.4213244597121041353\,i$ | $5.8\cdot10^{-41}$ | $0.443529$ | $0.49719$ |
| $1.314632737057437499677\pm246.5430871539892369317\,i$ | $2.4\cdot10^{-39}$ | $0.660928$ | $0.49830$ |
| $3.586246356155988040085\pm257.6285039711452214076\,i$ | $8.4\cdot10^{-40}$ | $0.013753$ | $0.49557$ |
| $3.159223938642453475475\pm257.9836096824140172277\,i$ | $1.5\cdot10^{-39}$ | $0.017288$ | $0.49610$ |
| $1.155116463255187483815\pm269.740397247729153089\,i$ | $2.9\cdot10^{-38}$ | $0.656315$ | $0.49864$ |
| $8.097415063077738635603\pm276.589218095190792592\,i$ | $2.1\cdot10^{-39}$ | $0.015673$ | $0.49068$ |
| $2.250311065250654265786\pm281.3087767750775091516\,i$ | $8.1\cdot10^{-38}$ | $0.227384$ | $0.49745$ |
| $3.029397557864639136843\pm288.3208541793469930963\,i$ | $3.6\cdot10^{-37}$ | $0.190720$ | $0.49666$ |
| $0.6078456676076058118305\pm296.4533614866334554116\,i$ | $3.3\cdot10^{-36}$ | $1.25930$ | $0.49935$ |
| $0.9497858069920268713354\pm306.3617564982637568496\,i$ | $3.1\cdot10^{-36}$ | $0.882214$ | $0.49901$ |
| $3.874449771738447348794\pm312.802469656061314599\,i$ | $5.2\cdot10^{-37}$ | $0.124383$ | $0.49606$ |
| $2.282343627361916220778\pm319.9500246777640117448\,i$ | $9.2\cdot10^{-36}$ | $0.241115$ | $0.49773$ |

Every row carries two certificates. The winding number is $1$ on a $0.4\times0.4$ box around the root and $0$ on
the shifted box, at $50$–$87$ digits for the roots polished in 2026-10-29 and $40$–$59$ digits for the seven older
ones, and at $77$–$95$ digits for rows $24$–$38$ (re-evaluated one decade higher) — independent of Newton — and
every listed root is therefore simple and isolated at that scale. The coordinates are the Newton limits of the
Abel–Plana evaluator ($R_0+R_1+M_2$, with $M_2$ from $y=0$, analytic derivative); the residuals in the table are
$\lvert\mathcal F\rvert$ there, and at $\lvert\mathcal F'\rvert=0.014$–$1.58$ they locate the root to
$\lvert\mathcal F\rvert/\lvert\mathcal F'\rvert$. Rows $1$–$4$, $9$, $11$, $12$ are the zeros of the
2026-10-28 table (for rows $11$–$12$ the last two digits are refined here, their earlier positions being good to
$10^{-17}$); the other sixteen of rows $1$–$23$ are new, and rows $24$–$38$ come from the 2026-10-30 extension.

*Two caveats on the residual column, both measured.* (i) The $\lvert\mathcal F\rvert$ figures are the census's
**internal full-precision polish**, not the value at the printed coordinate: a rounded $21$-digit coordinate carries
$\lvert dz\rvert\le10^{-19}$, so re-evaluating it gives $\lvert\mathcal F\rvert\approx\lvert\mathcal F'\rvert\cdot10^{-19}
=10^{-20}$–$10^{-19}$, five to thirty decades above the column. The column is a statement about the polish, the
coordinate itself is a statement about nine to ten digits of $\lvert\mathcal F'\rvert^{-1}\lvert\mathcal F\rvert$
agreement, and neither is $\lvert\mathcal F\rvert\le10^{-14}$ at the printed digits. (ii) The last zero is only
$0.0500$ below the ceiling $\operatorname{Im}z=320$: the census is exact *inside* $[0.02,32]\times[1,320]$, but
nothing above $320$ is bounded by it except by that zero's own box, which crosses $320$. A zero at
$\operatorname{Im}z=320.06$ would not contradict the count.

*Re-checked 2026-10-29, two numerical corrections.* (i) The $M_2$ integral of the evaluator must start at $y=0$; an
earlier version started at $10^{-8}$, which biases $\mathcal F$ by $O(10^{-8})$ and moves every root by $\sim10^{-7}$.
With $y$ from $0$ the evaluator reproduces the literal integral of Definition 8.1 on the real axis to $4\cdot10^{-15}$
and vanishes at the real zeros to $10^{-15}$. (ii) The literal integral with principal branches is **not** the
continuation off the real axis — for $x<x^*=-\pi/\operatorname{tg}(\arg z)$ the square root jumps (Remark 8.1a), and
at the first three pairs it returns $0.0184+0.0846i$, $-0.0211+0.0473i$, $0.0130-0.0544i$ instead of $0$, while the
hand-continued branch gives $9\cdot10^{-23}$ and $5\cdot10^{-22}$ at the first two. Non-vanishing of the naive
principal-branch integral is therefore a branch artefact, not evidence against the zeros.

**Census (2026-10-30): the table is the complete zero set of $0.02\le\operatorname{Re}z\le32$,
$1\le\operatorname{Im}z\le320$.** The band $8\le\operatorname{Im}z\le208$ is covered by ten rectangles
$[0.02,32]\times[a,b]$ with $b-a=20$, whose winding numbers are $1,2,2,2,3,2,3,3,2,3$ — sum $23$, equal to the
number of roots — each counted twice on independent grids ($|w-n|<10^{-9}$, $695$ s and $446$ s), and by the outer
strip $[32,240]\times[8,208]$ with winding $0$ at $70$ digits ($\min\lvert\mathcal F\rvert=1.3\cdot10^{-24}$ on that
boundary, at the decay corner). Five more bands of height $24$ cover $208<\operatorname{Im}z\le320$ — $[208,232]$,
$[230,254]$, $[252,276]$, $[274,298]$, $[296,320]$ — with winding numbers $3,3,3,4,4$, two double counts, and the
global rectangle $[0.02,32]\times[208,320]$ returning $15$ on both grids: $3+3+3+4+4-2=15$, which is exactly
rows $24$–$38$. The band $4<\operatorname{Im}z<8$ and the previously unexamined $1\le\operatorname{Im}z<4$ both have
winding $0$ (three grids each), so the apparent gap $54.6\to96.6$ of the printed table does not exist — it contained
four zeros ($60.82$, $70.17$, $80.78$, $89.98$), all with gaps below the global maximum $12.4$ (between the first
two), i.e. it was a truncation of the table and nothing else. The thin strip
$0<\operatorname{Re}z<0.02$, which the earlier census listed as *not covered*, is settled by winding $0$ on
$[\varepsilon,0.02]\times[4,320]$ at $\varepsilon=10^{-3}$ and $10^{-6}$ plus a modulus certificate
$\lvert\mathcal F\rvert\ge0.107$ on the sliver $0<\operatorname{Re}z\le10^{-6}$. So the thirty-eight pairs above
*are* the complete zero set of $0.02\le\operatorname{Re}z\le32$, $1\le\operatorname{Im}z\le320$: density
$38/312=0.1218$ per unit of height on $8\le\operatorname{Im}z\le320$, and $0.123$ on $19.62\le\operatorname{Im}z\le320$.
[*Correction 2026-11-06:* $0.1218$ is the near-field average; the asymptotic density is $\approx0.142$ per unit
height (E5). The genus-1 conclusion is unaffected (density $>0$).]

*Status: **numerical**.* What the census does **not** cover, and the list above therefore does not claim:
$\operatorname{Re}z>32$ for $\operatorname{Im}z>208$ (the strip $32<\operatorname{Re}z<240$ was certified empty only
for $8\le\operatorname{Im}z\le208$), $\operatorname{Im}z>320$, $\operatorname{Im}z<1$, and any second zero within
$0.2$ of a listed one. The scripts are `numerics/ch08_band_census.py` (evaluator and the $23$-zero census),
`numerics/ch08_census_320.py` (extension to $320$, per-band windings, certificates, strip), `numerics/ch08_F_zeros_complex.wl`
(the seven older rows); evidence `Thrash/report_band_census.md` and `Thrash/report_census_320.md`.

*Evaluator caveat, and why it did not bite below $208$.* The reference `bc.F_val` hard-codes the tanh-sinh degree at
$\texttt{maxdegree}=6$, and that degree stops converging above $\operatorname{Im}z\approx215$: at
$\operatorname{Im}z=320$ it returns $\lvert\mathcal F\rvert$ wrong by factors $6.5\cdot10^{4}$, $2.4\cdot10^{27}$,
$8.5\cdot10^{53}$ at rows $24$, $30$, $38$, while degrees $8$ and $9$ agree to $10^{-34}$. Everything in the extension
was therefore computed at degree $8$ (validated by a degree sweep at the top of every band) and at
$\mathrm{dps}=24+0.17T$; at $T=320$ that is $78$ digits of counting precision and $95$ of polish. The $23$-zero census
below $208$ is unaffected — the defect is a property of the fixed degree, not of those numbers.

**Where they sit.** All thirty-eight lie at $\arg z/\pi=0.4561$–$0.4994$, i.e. **pinned against the imaginary
axis**, exactly where the envelope $e^{-2\sqrt{\pi z}}$ stops decaying. More precisely, $\arg z/\pi$ climbs
$0.4561\to0.4847\to0.4908$ over the first three and then saturates: for the thirty-five with
$\operatorname{Im}z\ge45$ it stays in $[0.4798,0.4994]$ with mean $0.4949$ and no systematic drift while $\lvert z\rvert$
grows by a factor $7$ — the fifteen rows above $208$ alone lie in $[0.4907,0.4994]$ with mean $0.4971$, i.e. the
saturation *tightens* with height. The smallest values after saturation belong to the roots with the largest
$\operatorname{Re}z$ (row $32$, $8.10$; row $11$, $6.17$; row $1$, $2.72$), so the deviation from $\pi/2$ tracks
$\operatorname{Re}z$, not $\lvert z\rvert$ — the zeros
approach the imaginary axis, at the linear rate $\operatorname{Re}z=\operatorname{Re}\zeta_k$. That is why no
sector estimate ever contradicted the conjecture, and why $(H_\sigma)$ cannot hold as $\sigma\to\pi/2$.

**Consistency, not surprise — but the constant is not exactly $-1/12$.** The first two pairs are the zeros of the
model $\widetilde{\mathcal F}$ (Numerical Result 7.35: $2.800086515813274+19.617598849644\,i$,
$1.617837643653+31.981586207660\,i$) shifted by $-0.07934$ and $-0.07957$ in $\operatorname{Re}z$, at almost
constant $\operatorname{Im}z$ — the known *family C* of the ladder object $H$
([Problem 14.39](14_Open_Problems.md#problem-1439-the-three-zero-families-of-the-ladder-object-h-asymptotics-and-the-constant-q_2)),
which therefore does **not** disappear in the passage $\widetilde{\mathcal F}\to\mathcal F$. The pairing is a
**bijection for the whole census, now $38/38$**: every zero of $\mathcal F$ in the tabulated region matches a distinct
model zero, no model zero is left over, and there is no duplicate. Above $\operatorname{Im}z=208$ the model has
**15** zeros, at density $15/112=0.13393$ against $\mathcal F$'s $0.1339$, certified by a winding count of its own
rather than found by scanning; the full comparison is $38$ against $38$ in $8\le\operatorname{Im}z\le320$. The distances
are $0.0714$–$0.0911$ (mean $0.0805$) over all thirty-eight and $0.0793$–$0.0827$ (mean $0.0804$) once the close pair
of §8.4 is removed — that pair supplies both extremes, $0.0714$ and $0.0911$. So the total shift is
$\zeta_k-\widetilde\zeta_k=-0.080446-1.9\cdot10^{-6}\,i$ and the measured law is
$$
\zeta_k=\widetilde\zeta_k-\tfrac1{12}+\varepsilon_k,\qquad
\operatorname{mean}\lvert\varepsilon_k\rvert=3.44\cdot10^{-3},\quad
\max\lvert\varepsilon_k\rvert=1.45\cdot10^{-2}\ (\text{close pair}),\ 4.00\cdot10^{-3}\ \text{otherwise},
$$
with $\varepsilon_k$ nearly real and positive ($\operatorname{mean}\operatorname{Re}\varepsilon_k=+2.89\cdot10^{-3}$,
$\lvert\operatorname{mean}\operatorname{Im}\varepsilon_k\rvert=1.9\cdot10^{-6}$) and **no measurable drift with
height**: over the $112$ units $208\to320$ the slope of $\operatorname{Re}\varepsilon$ is $0.08$–$0.45\sigma$, and a
constant model and a linear-in-$\log\lvert z\rvert$ model fit equally well (residuals within $0.5\%$); over the whole
range $8\to320$ a total decline of $\approx1.2\cdot10^{-3}$ (about $2\sigma$) is *not* excluded. So the shift is
$-1/12$ only to $2\%$–$3\%$ of $1/12$ and the exact-matching claim
$\{\zeta_k\}=\{\widetilde\zeta_k-\tfrac1{12}\}$ is **withdrawn**. The residual is of the order of the $k=2$ Stirling
coefficient $\gamma_2=1/288=3.47\cdot10^{-3}$ of $1/\Gamma^*$ (the series whose $k=1$ term $\gamma_1=-1/12$ is the
shift of Theorem 7.18), but $17\%$ below it and with no closed form known: the identification is suggestive, not
established. What *is* established numerically is that the correction is a **constant**, not a
$1/\lvert\zeta\rvert$ effect — which is why a constant model fits and a decaying one does not, and why the one place
where the description fails (the close pair) fails in the *splitting* of the pair, by $\approx1\%$, while the pair's
midpoint still obeys the law. *Status: **numerical** (thirty-eight paired zeros against thirty-eight model zeros; the
fifteen new pairs from `Thrash/report_zero_family_320.md` and `numerics/ch08_zero_family_320.py`, of which the lead
session re-derived three independently — rows $24$, $30$, $38$ give $d_T=0.08127,\ 0.07144,\ 0.08028$ and
$\varepsilon=+0.00206,\ +0.01229,\ +0.00306$; the earlier twenty-three from `Thrash/report_familyC.md` and
`Thrash/report_zero_family.md`, scripts `numerics/ch08_familyC_compare.py` and `numerics/ch08_zero_family_v2.py`,
plus the census zero list above).*

**Why the ladder and not $\mathcal F_H$.** *Status: **numerical**.* Both candidate blocks were censused in the same
band, $8\le\operatorname{Im}z\le208$, and only the ladder was then extended to $320$. In that shared band the
almost-periodic block $\mathcal F_H$ has **32** zeros, at density $0.160=1.005/(2\pi)$ — its own asymptotic density
(Theorem 8.6.2), against $0.115$ for $\mathcal F$ there and $0.1218$ over the extended range — and the nearest-zero
map $\mathcal F\to\mathcal F_H$ hits only $22$ of them, with one duplicate (the root $1.43965060+117.89756\,i$ claimed
by the zeros at $115.38$ and $119.64$) and ten unclaimed; its distances are $0.44$–$5.36$ (mean $1.86$), so even its
*best* match is $5.3\times$ the *worst* ladder distance. Above $\operatorname{Im}z=208$ the exclusion is not repeated:
$\mathcal F_H$ was not censused there, the verdict rests on the band where both were. So the block that carries the
non-real zeros of $\mathcal F$ is the $Y_e$-cancelled
ladder (7.14), i.e. **family C** of [Problem 14.39](14_Open_Problems.md#problem-1439-the-three-zero-families-of-the-ladder-object-h-asymptotics-and-the-constant-q_2):
that family is not an artefact of the model but the zero family of $\mathcal F$ itself, displaced by $-1/12$ plus a
constant Stirling offset. This makes part (ii) of Conjecture 8.4a′ concrete in *identification* — not yet in
*asymptotics*, since the asymptotics of family C is itself open (Problem 14.39(a)).

*Contrast with the real zeros, left unexplained.* On the positive axis the deviation from $-1/12$ **does** decay
with $n$ — the successive differences of Theorem 7.18 are $-0.0695,-0.0780,-0.0806,\dots,-0.0829$ at $n=1,\dots,8$
and $-0.08317$ at $n=12$ — while here it does not decay at all. So $-1/12$ is the exact leading shift in both
families and the $k=2$ Stirling term is a correction in one and a constant offset in the other. Why the off-axis
family is the degenerate case is an open question, not a computation.

**What survives, and what replaces the conjecture.** Untouched: the zero-free left half-plane (Theorem 8.9.5,
Corollary 7.26), Proposition 7.21 — a *far-field* statement for $\widetilde{\mathcal F}$ in
$\delta\le\lvert\arg z\rvert\le\frac\pi2-\delta$ with threshold $R(\delta)\approx89$ at $\arg z=0.455\pi$, hence
not contradicted by roots at $r\approx20$–$32$ — and Theorem 8.4.1 (proved in $\lvert\arg z\rvert<\pi/4$).
Replacing 8.4a is the two-part

**Conjecture 8.4a′.** (i) There is a $\theta_0\in(0,\pi/2)$ such that $\mathcal F$ has no zeros in
$\lvert\arg z\rvert<\theta_0$; (ii) outside that sector the zeros accumulate on $\lvert\arg z\rvert=\pi/2$ with the
asymptotics of family C of $H$.

*Status.* (i) **conjecture** — nothing beyond fragments is proved: Theorem 8.9.3 gives the parabolic neighbourhood
$\lvert\operatorname{Im}\sqrt{\pi z}\rvert\le\pi/8$ of the positive axis, Corollary 7.26 the half-plane
$\operatorname{Re}z\le-0.7017$, and neither is a sector. (ii) **numerical identification as family C** — the
bijection $\mathcal F\leftrightarrow\widetilde{\mathcal F}$ of the preceding paragraph (38/38, density $0.1218$ each
over $8\le\operatorname{Im}z\le320$, shift $-1/12$ plus a constant $2.9\cdot10^{-3}$) settles *which* family, but the
asymptotics of family C is itself
open ([Problem 14.39(a)](14_Open_Problems.md#problem-1439-the-three-zero-families-of-the-ladder-object-h-asymptotics-and-the-constant-q_2)),
so no counting function $n(R)$ is available here either.
Note that (i) is *not* a weakening for convenience: it is the form in which the saddle estimate can be true.

*Status (2026-10-27, extended 2026-10-28).* Still a conjecture, but no longer a single monolithic statement.
[§7.9](07_Hankel_Contour.md#79-zeros-of-mathcal-f-the-state-of-op-72) splits it into five parts:
(i) **Proposition 7.21 (theorem)** — the Poisson series of $\widetilde{\mathcal F}$ has one dominant term off
the positive axis, so the zeros of $\widetilde{\mathcal F}$ are confined to $\lvert\arg z\rvert\lesssim
r^{-1/2}$ and there are none for $\delta\le\lvert\arg z\rvert\le\frac\pi2-\delta$ once $r\ge R(\delta)$;
(ii) the same statement for $\mathcal F$, which needs only the uniform saddle estimate for the weight
$t^{-3/2}/\Gamma^*(t)$ — the same lemma as $(H_\sigma)$ below; (iii) a Rouché comparison with the model of
Theorem 7.18 inside the thin wedge $\lvert\arg z\rvert<\delta$, where the zeros actually live;
(iv) the strip $-2<\operatorname{Re}z<0$, where Theorem 8.9.5's triangle-inequality bound does not apply.
Part (iv) is now understood and *not* a size problem: the exact $g(R)=\sum_{n\ge2}a_ne^{R/n}$ moves the left
threshold from $\operatorname{Re}z\le-1.0827$ to $\operatorname{Re}z\le-0.7017$ (Cor. 7.26), and $0.6948$ is
where **every** phases-free estimate must stop, since $g(0)=1-e^{-1}>e^{-1}$. What is left is the modulus
inequality (7.24a), $\lvert\mathcal F_H(-R+iT)\rvert>c\sqrt{\pi/T}$, for the almost-periodic sum
$\mathcal F_H(-R+iT)=\pi^2\sum_na_ne^{R/n}e^{-iT/n}$, whose mean square is explicit
($\pi^4\sum_na_n^2e^{2R/n}$, Prop. 7.28); the strip minimum of $\lvert\mathcal F\rvert$ sits only a factor
$1.3$–$2.7$ below that rms, while the bound (7.24a) asks for only $c\sqrt{\pi/T}$, i.e. a factor $9$–$17$
below it. (7.24a) is now certified on the *continuum* $60\le T\le8000$ at $R=0,\,0.25,\,0.70$, by the Lipschitz bound
$\lvert\partial_T\mathcal F_H\rvert\le\pi^2S_1(R)$ on the graded mesh $0.02/0.05$ (§7.9.7a): the margin is
$\ge1.15$, minimal at $R=0$, $T=758.64$ - the tight point moves once, from $T=231.12$ (certified margin
$1.18$) - and beyond $T=758$ the margins are $\ge2.3$ and do not decay with $T$. What remains to prove is a *rate*:
$\min_{T\le T_{\max}}\lvert\mathcal F_H\rvert\gtrsim T_{\max}^{-1/2}$ (not an infimum: $\inf_T\lvert\mathcal
F_H\rvert>0$ is neither proved nor needed). Part (v) was numerical and *claimed* closed: on ten rectangles covering $\lvert z\rvert\le60$,
$\operatorname{Re}z\ge-20$ and the strip $10\le\lvert\operatorname{Im}z\rvert\le60$, the argument principle
returns exactly the number of real zeros (Numerical Result 7.23). **Corrected 2026-10-29:** those ten rectangles do
**not** cover $\operatorname{Re}z>0$, $8\le\lvert\operatorname{Im}z\rvert\le60$. Completing the cover there gives
winding $4$ on $[0.05,60]\times[8,60]$, and with the other pairs the thirty-eight conjugate pairs of the table above — so
part (v) is the part that was wrong, and it is the only one that was purely numerical.

**Gamma skeleton (exact identity).** For the model zeros $\frac\pi4(n+\delta)^2$, with $u=2\sqrt z/\sqrt\pi$,
$$
\prod_{n\ge1}\Bigl(1-\frac{u^2}{(n+\delta)^2}\Bigr)=\frac{\Gamma(1+\delta)^2}{\Gamma(1+\delta+u)\Gamma(1+\delta-u)},
\qquad
\delta=\tfrac12:\ \ \frac{\cos(\pi u)}{1-4u^2}=\frac{\cos 2\sqrt{\pi z}}{1-16z/\pi}.
$$
Define the correction $R(u)=\prod_n\frac{1-z/z_n}{1-u^2/(n+\frac12)^2}$. It converges because $z_n-\frac\pi4(n+\frac12)^2=O(1)$. Then
$$
\mathcal F(z)=A(z)\,\frac{\cos2\sqrt{\pi z}}{1-16z/\pi}\,R(u).
$$

**Corollary 8.4b (asymptotic prefactor; given Theorem 8.4.1 and Conjecture 8.4a) — *void*.** The hypothesis
8.4a is false (2026-10-29), so the product over the real zeros alone is not $\mathcal F$ and the boxed identity
below has no proved content. It is kept only because the *asymptotic* right-hand side is still correct (Theorem 8.4.1);
what fails is the factorisation that was used to identify $A(z)R(u)$ with it.
$$
\boxed{A(z)\,R(u)=\frac{\sqrt2\pi^2}{\sqrt z}\Bigl(1-\frac{16z}{\pi}\Bigr)e^{-2\sqrt{\pi z}}\bigl(1+O(z^{-1/2})\bigr)\sim-16\sqrt2\,\pi\,\sqrt z\,e^{-2\sqrt{\pi z}} .}
$$
On compact ranges $\log|A|$ is smooth in $\sqrt z$. The older fits ($-z^{-1/4}e^{P(\sqrt z)}$ with polynomial or Padé $P$ on $z\lesssim30$; $c_1\approx-2.157$; $R_{\rm mid}(u)\approx0.9707+0.1334/u+0.1660/u^2$) are numerical interpolations on the first zeros. They are **not** asymptotic; the asymptotic exponent is $-2\sqrt\pi\sqrt z$ with $+\tfrac12\log z$.

**Reciprocal zero sums.** $S_m=\sum_nz_n^{-m}$ converges for $m\ge1$. From the 12 verified zeros plus the model tail, $S_1\approx1.25$. The pure model gives $(4/\pi)^m\zeta(2m,\tfrac32)$, so $S_1^{\rm model}=1.190$. The earlier formula subtracted the $n=1$ term twice and gave $0.27$, which is impossible since $1/z_1=0.625$. Near $0$, $\log\prod(1-z/z_n)=-\sum_mS_mz^m/m$ only for $|z|<z_1$.

### 8.4.5 Hadamard sum rules: what they measure, and why they do not price the census

If $\mathcal F$ were entire of genus $1$ with $\mathcal F=P\,e^{h}$, $P(z)=\prod_k(1-z/\zeta_k)e^{z/\zeta_k}$ and $h$
constant, then $P'/P=\sum_k\bigl(\tfrac1{z-\zeta_k}+\tfrac1{\zeta_k}\bigr)$ and, for $m\ge2$, the counterterms and the
constant drop out of the Taylor expansion at $a$:
$$
\sigma_m(a):=\sum_k\frac1{(\zeta_k-a)^m}=-\frac1{(m-1)!}\Bigl(\frac{d}{dz}\Bigr)^{m-1}\Bigl[\frac{\mathcal F'}{\mathcal F}\Bigr]_{z=a},
\qquad m\ge2 .
\tag{8.4.5.1}
$$
That is a theorem for entire $\mathcal F$ and a **hypothesis** for this one: $\mathcal F$ is analytic only on the slit
plane, so $h$ exists (Proposition 8.6.11) but is not constant, and only $h'$ spoils (8.4.5.1). Convergence is *not*
the issue: by Proposition 8.6.13 the series $\sum_k\lvert\zeta_k-a\rvert^{-m}$ converges absolutely for every
$m\ge2$ (and hence so does $\sigma_m(a)$), so what fails in (8.4.5.1) is exactly the $h$-term, and (8.4.5.2) is an
identity between convergent quantities rather than a formal one. The exact statement is
$$
\underbrace{\sigma_m(a)-\sum_{\text{known}}\frac1{(\zeta-a)^m}}_{\delta_m(a)\ (\text{deficit})}
=-\frac{h^{(m)}(a)}{(m-1)!}+\sum_{\text{unknown zeros}}\frac1{(\zeta-a)^m},
\tag{8.4.5.2}
$$
so the deficit measures *jointly* the non-entire correction and any missed zeros, and nothing below assumes which.

*The test, and its answer.* $\sigma_m(a)$ was computed from $\mathcal F$ alone (Taylor coefficients of $\mathcal F$ on a
circle $\lvert z-a\rvert=r$ kept in $\operatorname{Re}z>0$, away from the cut, then formal division of $\mathcal F'/\mathcal F$),
independently of any zero list; $\delta_m$ is then (8.4.5.2) with the thirty-eight tabulated pairs and the $35$ computed
real zeros inserted:

| $a$ | $\sigma_2$ | $\sigma_3$ | $\sigma_4$ | $\sigma_5$ |
|---|---|---|---|---|
| $2$ | $6.1500821433426571$ | $-15.338936972607166$ | $38.544984657866896$ | $-96.101670294994675$ |
| $3$ | $0.73314022635857808$ | $-0.16893875731827094$ | $0.33832878002327826$ | $-0.1344000219473497$ |
| $6$ | $0.85046053732621218$ | $-0.62152156391620162$ | $0.55702926794543879$ | $-0.47091516761804591$ |

| $a$ | $\delta_2$ | $\delta_3$ | $\delta_4$ | $\delta_5$ |
|---|---|---|---|---|
| $2$ | $-0.2004715669$ | $+0.09229370066$ | $-0.04339861659$ | $+0.02061726938$ |
| $3$ | $-0.09477492038$ | $+0.029254536$ | $-0.009251827109$ | $+0.002948181776$ |
| $6$ | $-0.02639055383$ | $+0.004005771639$ | $-0.0006432635328$ | $+0.0001037044005$ |

The deficit is $3.3\%$, $12.9\%$, $3.1\%$ of $\sigma_2$ at the three points — too large to be quadrature
(the $\sigma$ values are stable to $6\cdot10^{-46}$ over six configurations of radius, node count and precision; an
independent re-run with $N=32$ and $48$ nodes at $r=0.30$ and $0.35$ reproduces
$\sigma_2(2)=6.150082143342657109$ and $\sigma_3(2)=-15.338936972607166185$ to all digits shown, and the same run at
$N=16$ differs in the eleventh digit — a node-count artefact, identified and not present at $N\ge32$).
*Status: **numerical**.*

**A missing shell of zeros cannot produce it.** If the deficit came from $n$ further pairs at $\lvert\zeta\rvert\approx R$,
then $\delta_m\approx n(Re^{i\varphi}-a)^{-m}$, so (i) at $a=2$ the $m=2$ deficit needs $n\gtrsim4.3\cdot10^3$ pairs above
$\operatorname{Im}z=208$ and the $m=3$ deficit needs $\gtrsim4.0\cdot10^5$ — a factor $90$ apart, whereas one shell gives
the same $n$; (ii) the radii implied by the two moments at fixed $a$ differ by $2.17$ vs $2.13$ at $a=2$ but $3.24$ vs
$3.16$ at $a=3$, and a shell has one $\lvert\zeta\rvert$, so the circles would have to intersect and do not
($\lvert3.24-2.17\rvert=1.07>0$); (iii) the $a=2$ fit predicts $\delta_4=+0.0024$ against $-0.0434$ measured. At the
measured density a deficit of that size would need $\gtrsim3.6\cdot10^4$ units of height, i.e. a census to
$\operatorname{Im}z\approx3.6\cdot10^4$ — the extension above $208$ contributes only $5\cdot10^{-4}$ to
$\sigma_2(2)$ and changes nothing here.

**What it does look like.** The measured shape is $\delta_m\approx(-1)^mc\,a^{-m}$ with
$\lvert\delta_m\rvert a^m=0.66$–$0.95$ (mean $0.78$) *independent of $a$* and the sign alternating
$-,+,-,+$. That is precisely $\int(t-a)^{-m}d\mu(t)$ for a signed measure concentrated near $t=0$: a **cut term**. A
shell of zeros would instead carry the $a$-dependence of $(Re^{i\varphi}-a)^{-m}$, which is not $a^{-m}$. Since
$\mathcal F$ is not meromorphic — it has the logarithmic singularity and the cut $(-\infty,0]$ — the contour form of
(8.4.5.1) picks up $\int_{(-\infty,0]}$ in addition to the zeros, and the observed pattern is its signature. *Status:
**conjecture*** (the pattern is measured, the attribution to the cut is not proved; the effective amplitude $0.78$ is
*not* the $\pi^2$ of Proposition 8.5.1, and no relation between the two is established).

**Consequence.** The sum rules are a diagnostic, not a licence: they do **not** price the census, and "the product is
only as explicit as the zero list" stays true for a sharper reason than incompleteness — the obstruction is that
$\mathcal F$ has a cut, so no zero list can ever close a Hadamard identity for it. What would: the same computation for
an entire comparison function, e.g. $\mathcal F_H$, where (8.4.5.1) *is* a theorem (Theorem 8.6.2).

*Numerics:* `numerics/ch08_F_sumrules.py` (stages `--zeros`, `--sigma`, `--lowim`; caches
`numerics/ch08_F_realzeros.json`, `numerics/ch08_F_sigma.json`), evidence `Thrash/report_F_sumrules.md`; the independent
re-run of $\sigma_m$ by the lead session is not committed (it lives outside the repository).

### 8.4.6 The order and type of $\mathcal F$, and why the exponent $h$ is not affine

**Theorem 8.4.6.1 (order $1$, type $1$, indicator $\max(0,-\cos\theta)$).** *Status: **theorem (sketch)*** — the two
bounds are complete, one standard $K_0$ estimate is quoted. On $\Omega=\mathbb C\setminus(-\infty,0]$,
$$
\operatorname{ord}\mathcal F=1,\qquad \operatorname{type}\mathcal F=1,\qquad
h_{\mathcal F}(\theta)=\limsup_{r\to\infty}\frac{\log\lvert\mathcal F(re^{i\theta})\rvert}{r}=\max(0,-\cos\theta),
$$
so the indicator diagram is the segment $[-1,0]$, and the type is *attained only* in the direction $\arg z=\pi$:
$$
\mathcal F(-R)=\pi^2e^{R-1}\bigl(1+O(e^{-R/2})\bigr),\qquad R\to+\infty .
$$

*Proof sketch.* Upper bound: $\lvert\mathcal F\rvert\le\lvert\mathcal F_H\rvert+\lvert\mathcal F_K\rvert$ with
$\lvert\mathcal F_H\rvert\le\pi^2e^{\lvert z\rvert}\sum_na_n$ and $\sum_na_n=1$ — an identity, not a numerical
coincidence: $-\sum_{n\ge1}n^{n-1}x^n/n!=W(-x)$ for $\lvert x\rvert\le1/e$, and $W(-1/e)=-1$ — while
$\lvert\mathcal F_K\rvert\le C_K(1+\log(1+\lvert z\rvert))$ follows from $K_0(2\sqrt{zG_e})$ with $\operatorname{Re}z>0$
and $G_e>0$ on $(0,1)$ — *corrected 2026-10-31*: the printed $G_e\in[\,1,\infty)$ is false at the left end, since
$G_e\sim(\pi t)^2/2\to0$ as $t\to0$ ($4.9\cdot10^{-6}$ at $t=10^{-3}$, and $G_e=1$ only at $t=0.4256553$), and what the
bound needs is $G_e\ge0$, with $\log(1/\sqrt{G_e})\sim\log(1/t)$ at $t=0$ integrable — the logarithm is the only
growth, so it contributes neither order nor type.
Lower bound: the $n=1$ term of $\mathcal F_H$, $a_1=e^{-1}$, dominates on the negative axis,
$\mathcal F(-R)=\pi^2e^{-1}e^{R}(1+o(1))$. Order $1$ is then $\log\log M(R)/\log R\to1$, and type $1$ is
$\limsup\log M(R)/R=1$; the indicator follows from $\max_\theta(-r\cos\theta)=r$ at $\theta=\pi$ and $\le0$ elsewhere.
$\square$

*Numerics (independent of the draft that produced it, re-run by the lead session).*
$\lvert\mathcal F(-R)\rvert/(\pi^2e^{R-1})=1.050834,\ 1.0029531,\ 1.00001709,\ 1.000000113$ at
$R=5,10,20,30$, and $\log\lvert\mathcal F(-R)\rvert/R=1.2678,\ 1.1292,\ 1.0645,\ 1.0430$. On $\lvert z\rvert=40$ the
sixteen-direction scan gives, at $\arg z/\pi=0,\ \tfrac14,\ \tfrac12,\ \tfrac34,\ 1$, the values
$-0.5440,\ -0.3015,\ +0.0384,\ +0.7393,\ +1.0322$ of $\log\lvert\mathcal F\rvert/40$. The maximum is exactly
$1+\log(\pi^2/e)/40$ at $\arg z=\pi$, and at $3\pi/4$ the value is $-\cos(3\pi/4)+\log(\pi^2/e)/40$, so the excess
$\log(\pi^2/e)/40$ is visible wherever $\mathcal F_H$ dominates — i.e. in the closed left half-plane away from the
boundary directions, where the $K_0$ block takes over. The constant $\pi^2$ of the bound
$\lvert\mathcal F_H\rvert\le\pi^2e^{\lvert z\rvert}$ is never attained: the gap is the factor $a_1=e^{-1}$, and *that*
is why $\log\lvert\mathcal F\rvert/40$ exceeds $1$ by only $\log(\pi^2/e)/40$ and not by $\log\pi^2/40$.

**Negative result: $h$ in Proposition 8.6.11 is not affine.** *Status: **theorem** for the obstruction, **negative
result** for the claim.* Three independent reasons, any one of which kills the form
$\mathcal F=z^{1/2}e^{az+b}\prod_k(1-z/\zeta_k)e^{z/\zeta_k}$:

1. **$z^{1/2}\mathcal F$ is not entire.** Prop. 8.5.1 gives $\mathcal F=\pi^2\operatorname{Log}z+c_0+O(z\log^2z)$, so
   $z^{1/2}\mathcal F\to0$ but is not differentiable at $0$; no power $z^\alpha$ removes a logarithm. Measured: all four
   one-sided limits of $z^{1/2}\mathcal F$ (arguments $\pm\pi/2$, $\pm3\pi/4$) exist and all equal $0$, with
   $\lvert z^{1/2}\mathcal F\rvert=2.867,\ 0.7135,\ 0.1161,\ 0.01613$ at $r=10^{-2},\dots,10^{-8}$ — i.e. they agree,
   but on $0$, matching $\sqrt z(\pi^2\log z+c_0)$ to six or seven digits.
2. **The constant that *does* appear belongs to the other end of the plane.** The value
   $-c\sqrt\pi=-\pi^2/\sqrt2=-6.9788642\ldots$ is $\lim_{z\to+\infty}z^{1/2}\mathcal F_K(z)$, the asymptotic of the
   $K_0$ block at $+\infty$, not a value at $0$. It cannot be a residue at the origin.
3. **Consistency with the entire block.** The affine exponent is legitimate for $\mathcal F_H$ *only*, and there it is
   determined: $\mathcal F_H(z)=\pi^2e^{-z/2}\prod_\zeta(1-z/\zeta)e^{z/\zeta}$ with $a=-\tfrac12$, $b=\log\pi^2$
   (Theorem 8.6.2, restated). Since $\mathcal F=\mathcal F_H-2\pi^2\int_0^1K_0(2\sqrt{zG_e(t)})\,dt$ exactly, the
   whole logarithm sits in the integral block, and no choice of $a,b$ can move it into the product.

What is true instead is the sharpened form of Proposition 8.6.11: on $\Omega$,
$$
\mathcal F(z)=e^{h(z)}\prod_k\Bigl(1-\frac z{\zeta_k}\Bigr)e^{z/\zeta_k},\qquad
h\ \text{holomorphic on }\Omega\ \bigl(\text{a branch of }\operatorname{Log}(\mathcal F/P)\bigr),\quad
\operatorname{Re}h\le C\lvert z\rvert+C',
$$
and the whole non-product content at the origin is **one explicit term** — but it is a statement about
$e^{h}=\mathcal F/P$, not about $h$:
$$
e^{h(z)}=\frac{\mathcal F(z)}{P(z)}=\pi^2\operatorname{Log}z+c_0+O(z\log^2z),\qquad c_0=21.2633849\ldots,
$$
equivalently
$$
h(z)=\log\log z+\log\pi^2+\frac{c_0}{\pi^2\operatorname{Log}z}+O\Bigl(\frac1{(\operatorname{Log}z)^2}\Bigr),
\qquad z\to0 .
$$

*Correction 2026-10-31.* The first printed form read $h=\pi^2\operatorname{Log}z+c_0+\dots$, which is the expansion of
$\mathcal F$ itself: since $P(0)=1$ and $P'(0)=0$, $h=\operatorname{Log}\mathcal F-\operatorname{Log}P$ is the
*logarithm* of that expansion. The slip is not cosmetic — $e^{\pi^2\operatorname{Log}z}=z^{\pi^2}=2.46\cdot10^{-30}$
at $z=10^{-3}$ against $\mathcal F(10^{-3})\approx-46.92$ — and "zero-free" belongs to $e^{h}=\mathcal F/P$, not to
$h$, which vanishes wherever $\mathcal F=P$. At the other end $h$ is not logarithmic at all:
$h=-2\sqrt{\pi z}-(\sigma_1+\rho\pi)z+o(z)$ as $z\to\infty$, with $\sigma_1=1.279\ldots$ and $\rho\pi=0.3826\ldots$ the
off-axis density times $\pi$ (§8.11, item 11; **numerical** for the values, and the older $-\sigma_1$ alone is refuted).
Order and type above are unaffected: they are properties of $\mathcal F$, not of the split.
So the honest answer to "can the unknown $h$ be replaced by two constants?" is: **no for $\mathcal F$, yes for
$\mathcal F_H$**; for $\mathcal F$ the replacement of $e^{h}$ is one explicit logarithm plus one constant plus a
remainder that vanishes to first order, and $h$ itself is $\log\log z$ at the origin and $-2\sqrt{\pi z}-(\sigma_1+\rho\pi)z$ at
infinity. Equivalently, the product in Proposition 8.6.11 is explicit up to a *holomorphic zero-free* factor $e^{h}$ —
zero-free because the zeros are all in $P$ — whose behaviour at both ends is known, which is weaker than "up to
$e^{az+b}$", and that weakening is forced, not chosen.

*Numerics:* `numerics/ch08_F_order_type.py` (draft run), `numerics/ch06_sign_FK_check.py` (the sign and the bracket of
(7.23) on the positive axis), and the sixteen-direction scan quoted above; evidence
`Thrash/draft_hadamard_order1.md` (draft only, not itself part of the chapter).

### 8.4.7 The Cauchy representation of the log-lift, and the defect of the model

*Added 2026-10-30.*

**Theorem 8.4.7.1 (complex Cauchy representation of $\mathcal L=\operatorname{Log}\mathcal F$).** Let
$D(a,R)\Subset\{\operatorname{Re}z>0\}$ be a closed disc on which $\mathcal F$ has no zero on $\partial D$, and let
$z_1,\dots,z_m$ be the zeros of $\mathcal F$ in $D^\circ$, all simple. Cut $D$ along slits $\sigma_k$ from $z_k$ to
$\partial D$ and write $D^\circ=D\setminus\bigcup_k\sigma_k$. On $D^\circ$ let $\mathcal L=\operatorname{Log}\mathcal F$
and let $\log_k(z-z_k)$ be the branch carrying the *same* monodromy $2\pi i$. Then, for $z\in D^\circ$,
$$
\boxed{\;\mathcal L(z)=\sum_{k=1}^m\log(z-z_k)+\frac1{2\pi}\int_0^{2\pi}
\Bigl[\mathcal L(\zeta)-\sum_{k=1}^m\log(\zeta-z_k)\Bigr]\frac{Re^{i\theta}}{Re^{i\theta}-(z-a)}\,d\theta,
\qquad \zeta=a+Re^{i\theta},\;}
\tag{8.4.7.1}
$$
the integral being taken once counterclockwise over $\partial D$.

*Proof.* $\mathcal L$ jumps by $2\pi i$ across each $\sigma_k$; so does $\log_k(z-z_k)$, by construction. Hence
$H:=\mathcal L-\sum_k\log_k(z-z_k)$ is continuous across every slit and has trivial monodromy around each $z_k$; by
Morera it is holomorphic on a neighbourhood of $\bar D$, the points $z_k$ being removable (each term has a logarithm
there and the difference is bounded). Cauchy's formula for $H$ with kernel $1/(\zeta-z)$, followed by
$\zeta=a+Re^{i\theta}$, $d\zeta=iRe^{i\theta}d\theta$, gives (8.4.7.1). $\square$

Two remarks, both needed in applications.

(i) **The kernel is complex, not Poisson.** Because (8.4.7.1) is Cauchy's formula for $H$ and not Jensen's formula for
$\log|H|$, it requires **no zero-free hypothesis** on $H$. The zeros of $\mathcal L$ — the solutions of $\mathcal F=1$
tabulated in Numerical Result 8.4.4.1 — are harmless. A Blaschke/Jensen form for $\log|H|$ would instead need $H$
zero-free, which is false.

(ii) **The kernel $(\zeta+w)/(\zeta-w)$, $w=z-a$, is not (8.4.7.1).** That variant reproduces $2H(z)-H(a)$ instead of
$H(z)$ (checked to $4.8\cdot10^{-32}$ at the single point $z=a$); the correct numerator is $\zeta-a$ over $\zeta-z$.

**Numerical Result 8.4.7.2 (verification of (8.4.7.1)).** *Status: **numerical**, $dps=30$.* Boundary data from
$\mathcal F_H+\mathcal F_K$, trapezoid rule with $N=64$ nodes; the residual is reported as
$\lvert(\mathcal L_{\rm direct}-\mathcal L_{\rm rep})/2\pi i-n\rvert$ with the integer $n$ left free, since the branch
constant of $\mathcal L$ is not fixed by the identity.

| disc | $m$ | test points $z$ | residual |
|---|---|---|---|
| $D(5,3.5)$ | $2$ | $5,\ 5+\tfrac i2,\ 5.5+\tfrac i2,\ 4,\ 4+i$ | $9.1\cdot10^{-11}$–$1.3\cdot10^{-10}$ |
| $D(4,1.5)$ | $1$ | $4,\ 4.5,\ 4+\tfrac i2,\ 3.5$ | $1.0\cdot10^{-15}$–$3.3\cdot10^{-15}$ |

The zeros used are $z_1=1.5987359667$ and $z_2=4.8380728543$ (Numerical Result 8.4.3). The $10^{-10}$ against the
$10^{-15}$ of the smaller disc is the trapezoid alias factor ($0.768^N$ and $0.625^N$), not a defect of the identity:
$\mathcal L(4)$ computed on the two discs, which carry *different* zero sets, agrees to all digits. Independently, the
**winding of $\mathcal F$ on $\partial D$** was measured as $2.000000000$ and $1.000000000$, so the census $m$ is
recovered from the boundary data, not assumed. *Evidence: `numerics/route_logF_cauchy.py` (`disc`),
`Thrash/report_logF_cauchy_2026-10-30.md`.*

An independent Wolfram-Language implementation, `numerics/ch07_logF_cauchy_84f1.wl`, reproduces the first row
of the table ($N=64$ gives $9.1\cdot10^{-11}$–$1.3\cdot10^{-10}$ on $D(5,\tfrac72)$, with the winding recovered
from the boundary as $1.99999999999999999999999999999999999999$) and gives $1.7$–$2.6\cdot10^{-16}$ on
$D(4,\tfrac32)$, an order of magnitude below the $1.0$–$3.3\cdot10^{-15}$ of the Python reference at
$\mathrm{dps}=30$; the difference is in the evaluation of $\mathcal F$, not in the identity, since both keep
improving with $N$. It passes a synthetic control as well: on $\mathcal F_{\rm test}=(z-\tfrac32)(z-\tfrac{24}5)e^{z/3}$
with $D(4,3)$, $m=2$, so that both the branch and the winding questions are live, the residual is $0$ to $38$
digits at $N=64$ and $3.0\cdot10^{-26}$ at $N=32$. Convergence is geometric in $N$ down to the working precision:
on $D(4,\tfrac32)$ at $z=4$ the residuals are $5.3\cdot10^{-6},\,1.4\cdot10^{-9},\,5.2\cdot10^{-13},\,
2.1\cdot10^{-16},\,4.0\cdot10^{-23}$ at $N=16,32,48,64,96$ and $0$ at working precision for $N=128$; with the same
$\mathcal F$ evaluated by an adaptive quadrature instead of the fixed tanh-sinh rule, the $N=128$ residual is
$8.7\cdot10^{-30}$. The $N=64$ value agrees between the two evaluators to fourteen digits although the evaluators
themselves differ by $1.9\cdot10^{-15}$ relatively at $z=4$: the error of $\mathcal F$ is common to the boundary
data and to the test point, so the residual measures the trapezoid rule and (8.4.7.1), not the quadrature of
$\mathcal F$. *Evidence: `numerics/ch07_logF_cauchy_84f1.wl` (sections 1 and 3 of its output).*

**What (8.4.7.1) does and does not give.** It gives a *local, certified* value of $\mathcal L$ — hence of
$\log\lvert\mathcal F\rvert$ and of $\arg\mathcal F$ — on any disc in $\operatorname{Re}z>0$, from boundary values plus
a local winding number, with no global zero census. It does **not** give a closed form: the integrand contains
$\mathcal L$ itself, so the identity is an exact *functional equation* for $\mathcal L$, not an evaluation. It is the
only exact representation of $\operatorname{Log}\mathcal F$ currently available that is not a restatement of
$\mathcal F=F_H+F_K$.

**Numerical Result 8.4.7.3 (the model is asymptotically exact in logarithmic form).** *Status: **numerical**,
$dps=40$.* Put
$$
w=2\sqrt{\pi z},\qquad A(w)=\frac{2\sqrt2\,\pi^{5/2}e^{-w}}{w},\qquad
\mathcal L(z)=\log A(w)+\log\cos w+D(z).
\tag{8.4.7.2}
$$
With the thirty-eight non-real pairs of §8.4, the thirty-five computed real zeros, and the exact cosine product for the
real ladder, the defect is

| $z$ | $D$ | $S(z)$ (genus-$1$ zero sum) | $D-S$ | $-\operatorname{Log}F_H+\log A+\log\cos w$ |
|---|---|---|---|---|
| $2$ | $+0.2491$ | $-0.2751-\pi i$ | $0.5242+\pi i$ | $-5.52$ |
| $5$ | $+0.4485$ | $1.3243$ | $-0.8758$ | $-9.85+\pi i$ |
| $10$ | $+0.1003$ | $7.9855-\pi i$ | $-7.8852+\pi i$ | $-12.06$ |
| $20$ | $-0.0394$ | $22.8660$ | $-22.9054$ | $-15.17+\pi i$ |
| $10+5i$ | $-0.0330-0.0201i$ | $11.1526+10.5446i$ | $-11.1856-10.5646i$ | $-8.81-1.70i$ |

Thus $\lvert D\rvert=0.249,\ 0.448,\ 0.100,\ 0.0394,\ 0.0386$ is **flat**, whereas both $S$ and the
"$\mathcal F_H$-corrected" combination grow like $O(z)$ and $O(\sqrt z)$ respectively and are therefore *not* the
defect: indeed $D\neq S+\text{const}$ and $D\neq-\operatorname{Log}F_H+\log A+\log\cos w$. Note that $D$ is defined only
up to an additive $2\pi i$: both $\mathcal L$ and $\log\cos w$ carry branch choices, and at real $z$ with
$\cos w<0$ (e.g. $z=5$) their $i\pi$'s cancel only if the same convention is used for both. The table uses the branch
that makes $D$ real on $\mathbb R_+$; the invariant statement is about $\lvert D\rvert$ and about $e^{D}$.
Using $\log A(w)=-w-\log w+\log(2\sqrt2\,\pi^{5/2})$ and $w=2\sqrt{\pi z}$, (8.4.7.2) reads explicitly
$$
\mathcal L(z)=-2\sqrt{\pi z}-\tfrac12\log z+\log\bigl(\sqrt2\,\pi^2\bigr)+\log\cos\bigl(2\sqrt{\pi z}\bigr)+D(z).
\tag{8.4.7.3}
$$

The split itself, $\mathcal L=\operatorname{Log}F_H+\log(1+F_K/F_H)$, is exact to
$1.8\cdot10^{-40}$–$5.9\cdot10^{-39}$, but it is **not** a small-correction statement:
$\operatorname{Re}\log(1+F_K/F_H)$ is the leading term,
$$
\frac{\operatorname{Re}\log(1+F_K/F_H)}{-2\sqrt{\pi z}}=1.052,\ 1.186,\ 1.067,\ 0.959,\ 0.767
\qquad(z=2,5,10,20,10+5i),
$$
while $\operatorname{Log}F_H=O(\log z)$ ($1.58$ at $z=2$, $0.44$ at $z=20$). So $\mathcal F_H$ is the flat prefactor
and the whole exponential sits in the ratio. *Evidence: `numerics/route_logF_hadamard_2026-10-30.py`,
`Thrash/report_logF_hadamard_2026-10-30.md`.*

**What Binet/Mittag-Leffler covers exactly.** For $\operatorname{Im}w>0$,
$$
\log\cos w=\sum_{n\ge1}\log\Bigl(1-\frac{z}{c_n}\Bigr)=-iw-\log2+\log\bigl(1+e^{2iw}\bigr),
\qquad c_n=\frac\pi4(2n-1)^2,
\tag{8.4.7.4}
$$
exactly (verified to $4\cdot10^{-41}$; the middle form is the real ladder of Corollary 8.4.2). It covers *precisely*
the real ladder, i.e. the model, and leaves three things: $\log A$ (the whole $e^{-2\sqrt{\pi z}}$), the displacement
$-0.083$ (an $O(1)$, non-decaying defect), and $D$.

**Theorem 8.4.7.4 (defect bound; theorem (sketch) since 2026-10-31).** With $w=2\sqrt{\pi z}$, $A$ as above, put
$$
\rho:=\frac{\mathcal F}{A}-\cos w,\qquad Q:=\frac{\mathcal F}{A\cos w},\qquad D=\log Q\ (\text{principal}),
\tag{8.4.7.5}
$$
so that $Q-1=\rho/\cos w$ and $D$ is fixed by $e^{D}=Q$ up to $2\pi i$ (the statements below concern $Q-1$, $\lvert D\rvert$
and $e^{D}$). There is an absolute constant $C_1$ such that, for $\lvert\arg z\rvert\le\pi/4$ and $\lvert z\rvert\ge8\pi$,
$$
\lvert\rho(z)\rvert\le C_1\lvert z\rvert^{-1/2},\qquad
\lvert Q(z)-1\rvert\le\frac{C_1\lvert z\rvert^{-1/2}}{\lvert\cos w\rvert},\qquad
\lvert D(z)\rvert\le\log\Bigl(1+\frac{C_1\lvert z\rvert^{-1/2}}{\lvert\cos w\rvert}\Bigr).
\tag{8.4.7.6}
$$
The constants are explicit up to the endpoint parameter: Theorem 8.4.7.7 below gives the asymptotic constant $\lvert c_1\rvert=\sqrt{2\pi}/12=0.2088857\ldots$, and the safe bound constant for $\lvert z\rvert\ge8\pi$ is $C_1\approx0.23$ (the $e^{-\operatorname{Re}z}$ terms of the proof only inflate it).
Consequently, for every fixed $\delta>0$,
$$
D(z)=O_\delta\bigl(z^{-1/2}\bigr)\qquad\text{uniformly on }\ \{\lvert\arg z\rvert\le\pi/4,\ \lvert z\rvert\ge8\pi,\ \lvert\cos w\rvert\ge\delta\}.
\tag{8.4.7.7}
$$

*Proof.* The reduction is exact. From Theorem 8.2.4 with the fixed-saddle value $T_1^{\rm asy}$,
$$
\mathcal F(z)-A(w)\cos w=i\sum_{m\ge1}\bigl[\widetilde T_m(z)-\overline{\widetilde T_m(\bar z)}\bigr]+R_0+R_1,
\qquad \widetilde T_m:=T_m-T_1^{\rm asy}\delta_{m1},
\tag{8.4.7.8}
$$
so the defect is a sum of $m$-series *remainders*, not a sum over zeros. By Lemma B,
$\lvert\widetilde T_1\rvert\le C(\lvert z\rvert^{-1/2}\lvert T_1^{\rm asy}\rvert+e^{-\operatorname{Re}z})$ and
$\lvert T_1^{\rm asy}\rvert=\tfrac12\lvert A\rvert e^{-\operatorname{Im}w}\le\tfrac12\lvert A\rvert$. For $m\ge2$,
$T_m=f_z(1)/(2\pi m)+O(m^{-2})$ with $f_z(1)=\pi^2e^{-1-z}$ and $f_z(1)=\overline{f_{\bar z}(1)}$, so the harmonic parts
cancel identically in the pairing and $\lvert\sum_{m\ge2}[\cdot]\rvert\le C'e^{-\operatorname{Re}z}$ (measured
$0.745\,e^{-z}$ at $z=20$). Finally $\lvert R_0+R_1\rvert\le Ce^{-\operatorname{Re}z}$ (Lemma B4). Since
$\operatorname{Re}z-\operatorname{Re}w=r\cos\theta-2\sqrt{\pi r}\cos(\theta/2)\ge\tfrac12\log r-0.2593$ for $r\ge8\pi$,
$\theta=\pi/4$ being the worst direction (the inequality $\ge\frac12\log r$ alone would need $r\ge25.85$; this is the
arithmetic slip corrected on 2026-10-31), the $e^{-\operatorname{Re}z}$ terms are within a factor $e^{0.2593}=1.30$ of
$r^{-1/2}e^{-\operatorname{Re}w}$ and are absorbed by increasing $C_1$. The threshold is $\lvert z\rvert\ge8\pi=25.13$,
which also certifies Stirling's requirement $\lvert x_1\rvert=\sqrt{\lvert z\rvert/(2\pi)}\ge2$ at the saddle. The three
inequalities are then the triangle inequality, division by $\lvert\cos w\rvert$, and
$\lvert\log(1+t)\rvert\le\log(1+\lvert t\rvert)$. $\square$

*Status, and what the gaps were.* **No analytic gap remains in the qualitative statement**; the label is *theorem
(sketch)* only because the constant of Lemma B is not explicit and Theorem 8.4.7.7 is itself a sketch. **(G2)** — the
deformation staying in $\operatorname{Re}x>0$ — was the only one, and it is closed: Lemma B3′ (§8.8.7, added 2026-10-31)
proves $\operatorname{Re}x\ge\varkappa_1\lvert x\rvert$, $\varkappa_1=0.0444610\ldots$, uniformly for
$\lvert\arg z\rvert\le\frac\pi4$, upgrading what had been a $0.05$-grid scan ($\operatorname{Re}x\ge-2\cdot10^{-4}$).
**(G1)** — the explicit constant of Lemma B — is closed in value by Theorem 8.4.7.7: the asymptotic constant is
$\lvert c_1\rvert=\sqrt{2\pi}/12=0.2088857\ldots$, and the $1.5\,z^{-1}$ of Numerical Result B6, divided by the saddle
amplitude $\pi^2/\sqrt{2z}$, is $1.5\sqrt2/\pi^2=0.2149$ in units of $z^{-1/2}$ — the same constant to $3\%$, the gap
being the $O(z^{-1/2})$ term. What is *not* proved is quantitative only: the sharp uniform constant
($c_3$ is now derived, $|c_3|=0.044203$, 2026-11-04), the endpoint coefficient $\alpha\approx0.027+0.020i$ (G4, which does not enter
(8.4.7.6)), and the uniformity of the $O(m^{-2})$ tail (G3). And **family C is not used at all** — the defect route sums
$T_m$ remainders and never groups zeros, so
[Problem 14.39](14_Open_Problems.md#problem-1439-the-three-zero-families-of-the-ladder-object-h-asymptotics-and-the-constant-q_2)
is irrelevant here (it is needed only for the Hadamard route, §8.4.5). *Evidence:
`numerics/route_explicit_formula.py`, `numerics/lemmaB3_sector_2026-10-31.py`,
`numerics/verify_defect_law_second_order_2026-10-31.py`, `numerics/ch08_defect_leadcheck_2026-10-31.py`,
`Thrash/report_explicit_formula_2026-10-30.md`, `Thrash/report_lemmaB3_sector_2026-10-31.md`.*

**Theorem 8.4.7.5 (Blaschke form of the defect near the ladder; theorem (sketch)).** Assume the first inequality of
(8.4.7.6) and let $n$ be such that $c_n\ge8\pi$, where throughout this theorem and the next $c_n=\frac\pi4(n+\frac12)^2$ is
the model zero in the *census* indexing of §8.2 and Theorem 7.18 (so that $c_8=56.7450$; in the indexing of (8.4.7.4),
where $c_n=\frac\pi4(2n-1)^2$, the same zero is $c_{n+1}$). Then $\mathcal F$ has exactly one zero $z_n$ in the disc
$\lvert z-c_n\rvert\le R_n:=4C_1\lvert c_n\rvert^{-1/2}/\lvert w'(c_n)\rvert=O(1)$ — consistent with
$z_n-c_n\to-\tfrac1{12}$ (Theorem 7.18) — it is simple, and with $B_n(z):=\log\frac{z-z_n}{z-c_n}$ (any branch),
$$
D(z)-B_n(z)=O\bigl(\lvert z\rvert^{-1/2}\bigr)+O\bigl(\lvert\cos w(z)\rvert\,\lvert z\rvert^{1/2}\bigr),
\qquad \lvert z-c_n\rvert\le\tfrac12\lvert c_n\rvert .
\tag{8.4.7.9}
$$
*Proof.* On $\lvert z-c_n\rvert=\varrho$ with $2\lvert z_n-c_n\rvert<\varrho<R_n$ one has
$\lvert\cos w\rvert\ge\lvert w'(c_n)\rvert\varrho/2$, since $\cos w=w'(z)(z-c_n)(1+O(z-c_n))$; hence
$\lvert\rho\rvert/\lvert\cos w\rvert<\tfrac12$ by the choice of $R_n$, and Rouché for $\cos w+\rho$ against $\cos w$
gives exactly one zero. For (8.4.7.9) write $\mathcal F/A=w'(z)(z-z_n)(1+O(z-c_n))$ and
$\cos w=w'(z)(z-c_n)(1+O(z-c_n))$; then $Q$ is a Blaschke factor times $1+O(\lvert z-c_n\rvert)+O(\lvert\rho\rvert/\lvert\cos w\rvert)$,
and $\log Q-B_n$ is bounded by the two error terms. $\square$

**Consequence — a correction to the formulation.** The literal statement "$D=O(z^{-1/2})$ on the whole sector" is
**false**: by (8.4.7.9), $\lvert D\rvert\to\infty$ at every model zero $c_n$ (and at $z_n$), because $\log\cos w$ has a
branch point there while $\mathcal L$ has a zero. Measured at $n=8$ ($c_8=56.7450$, $z_8=56.66214$,
$\lvert w'(c_8)\rvert=0.2353$):

| $z-c_8$ | $2$ | $0.5$ | $0.2$ | $0.05$ | $0.01$ | $0.002$ |
|---|---|---|---|---|---|---|
| $\lvert\cos w\rvert$ | $0.450$ | $0.117$ | $0.0470$ | $0.0118$ | $2.4\cdot10^{-3}$ | $4.7\cdot10^{-4}$ |
| $\lvert D\rvert$ | $0.0171$ | $0.132$ | $0.326$ | $0.957$ | $2.208$ | $3.727$ |
| $\lvert D-B_8\rvert$ | $0.0235$ | $0.0215$ | $0.0211$ | $0.0209$ | $0.0209$ | $0.0209$ |

$\lvert D-B_n\rvert$ is constant while $\lvert D\rvert$ runs over two decades, and its limits $0.292,\,0.126,\,0.0328,\,0.0209$
at $n=1,2,5,8$ are themselves $O(c_n^{-1/2})$: the Blaschke statement (8.4.7.9) is what holds, and $\lvert D\rvert$ alone
is unbounded. So the explicit formula must be read as (8.4.7.7) *plus* (8.4.7.9) near the ladder.

**Numerical Result 8.4.7.6 (the defect oscillates; the two-term law as a fit).** *Status: **numerical**, $dps=35$–$40$.* On the
real axis the second-order saddle term carries the phase $e^{iw}$, so $\rho\sqrt z$ is a *fixed* linear combination of
$\sin w$ and $\cos w$. A fit over $20\le z\le90$ gives
$$
\boxed{\;\rho(z)\sqrt z=a\sin w+b\cos w+O\bigl(z^{-1/2}\bigr),\qquad a=-0.14382,\quad b=-0.15336,\quad
\sqrt{a^2+b^2}=0.2103\;}
\tag{8.4.7.10}
$$
with max residual $2.5\cdot10^{-3}$ and rms $1.4\cdot10^{-3}$ against amplitudes $\le0.21$ — a $1.4\%$ fit to what
otherwise looks like noise. *Correction (2026-10-31).* Both numbers are **projections**, not constants of the expansion:
the true law is Theorem 8.4.7.7 below, which gives $a=b=-\sqrt\pi/12$ and an explicit $z^{-1/2}$ correction. A refit on
exact data ($R_0+R_1+M_2$, $dps=40$, 15 points) gives $(-0.144062,-0.153581)$, and the least-squares projection of the
*analytic* series onto $\{\sin w,\cos w\}$ over the same window gives $(-0.144698,-0.153916)$; the two agree to
$6.4\cdot10^{-4}$ and $3.4\cdot10^{-4}$, which is the size of the neglected $O(1/z)$ term. The fitted pair is therefore
an artefact of fitting a basis that is not closed under multiplication by $z^{-1/2}$, and the value of $|c|$ moves from
$0.2106$ (fit) to $0.20889$ (theory). Read (8.4.7.10) as a *description of the data*, and Theorem 8.4.7.7 as the
explanation. The law is falsifiable and it predicts the zeros of $\rho$ at $w\equiv2.324\ (\mathrm{mod}\ \pi)$,
i.e. $z=2.38,\,5.90,\,11.0,\,17.6,\,25.9,\,35.7,\,47.0,\,60.0,\,74.5,\,90.6,\dots$; all four dips in the table sit at
the predicted places.

| $z$ | $20$ | $25$ | $30$ | $35$ | $40$ | $50$ | $60$ | $70$ | $75$ | $80$ |
|---|---|---|---|---|---|---|---|---|---|---|
| $\rho\sqrt z$ | $+0.171$ | $+0.063$ | $-0.209$ | $-0.040$ | $+0.201$ | $-0.144$ | $+0.0002$ | $+0.170$ | $-0.020$ | $-0.186$ |
| $a\sin w+b\cos w$ | $+0.173$ | $+0.064$ | $-0.207$ | $-0.042$ | $+0.199$ | $-0.143$ | $+0.0004$ | $+0.170$ | $-0.021$ | $-0.188$ |
| (8.4.7.13), theory only | $+0.1761$ | $+0.0621$ | $-0.2082$ | $-0.0416$ | $+0.2003$ | $-0.1437$ | $-0.0006$ | $+0.1709$ | $-0.0197$ | $-0.1876$ |

Hence $D=\rho/\cos w+O(\rho^2/\cos^2w)=z^{-1/2}\bigl[(a\tan w+b)+z^{-1/2}(a_2\tan w+b_2)\bigr]+O(z^{-1})$: the log-defect is
a $\tan w$ term plus a constant, both $O(z^{-1/2})$, which is why $\lvert D\rvert\sqrt z$ is *not* a decay indicator
($0.35,\,1.00,\,0.32,\,0.18,\,0.15$ at $z=2,5,10,20,50$, then $0.33$ at $z=100$): the scatter is $\lvert\cos w\rvert$, not
the rate. *Correction 2026-10-31:* the value printed here for $z=100$ was $0.52$, computed with the floor-limited
$F_H+F_K$ evaluator; the correct $\lvert\rho\rvert\sqrt z$ is $0.20840$ and $\lvert D\rvert\sqrt z=0.33$. The sharp
*asymptotic* constant on $\mathbb R_+$ is $\lvert c_1\rvert=\sqrt{2\pi}/12=0.20889$ exactly (Theorem 8.4.7.7) — this is
what the "$\approx0.21$" written here always was — while the constant of the bound (8.4.7.6) for $\lvert z\rvert\ge8\pi$ is
$C_1\approx0.23$ for $\lvert z\rvert\ge8\pi$. In the sector interior the discriminating quantity is $\lvert Q-1\rvert\sqrt{\lvert z\rvert}$:

| $\lvert z\rvert$ | $10$ | $20$ | $50$ | $100$ | $200$ | $500$ |
|---|---|---|---|---|---|---|
| $\arg z=\pm\pi/6$ | $0.105$ | $0.241$ | $0.208$ | $0.210$ | $0.21022$ | $0.20977$ |
| $\arg z=\pm\pi/4$ | $0.028$ | $0.336$ | $0.207$ | $0.208$ | $0.20998$ | $0.20953$ |

flat at $0.209$ from $\lvert z\rvert=50$ on, which is consistent with $O(z^{-1/2})$ and inconsistent both with $O(1)$
(which would grow like $\sqrt z$) and with $O(z^{-1/4})$ (which would grow like $z^{1/4}$: it demands $+25.7\%$ between
$r=200$ and $r=500$ and $+78\%$ between $50$ and $500$, against a measured $+0.3\%$ and $+0.7\%$). The excess at
$\lvert z\rvert=20$, $\arg z=\pi/4$ is the crossover of the fixed-saddle expansion, not the endpoint term (the closed form
$\rho_{\rm ep}=\frac{\alpha}{\sqrt2}\sqrt z\,e^{-1-z+2\sqrt{\pi z}}$ contributes $3\cdot10^{-4}$ of $\lvert Q-1\rvert$ there).

*How far the table can be pushed, and with which evaluator (2026-10-31).* The $F_H+F_K$ route is **floor-limited**, not
precision-limited: its $\mathcal F_K$ quadrature carries an absolute error of $2.2\cdot10^{-18}$ that is independent of the
rule ($h=\tfrac1{16},\tfrac1{24},\tfrac1{32}$ differ by factors $\le2$, no exponential convergence), independent of $dps$,
and independent of $z$ (measured $2.8\cdot10^{-18}$, $2.8\cdot10^{-18}$, $2.8\cdot10^{-18}$ at $z=20,100,200$). Since
$\lvert\mathcal F\rvert\sim e^{-2\sqrt{\pi z}}$, that route is good to $10^{-2}$ only for $z\lesssim60$ and to $10^{-4}$ for
$z\lesssim40$ — **it is a dead end at $z\ge100$**, and raising $dps$ cannot repair it. (A second, independent defect of the
old recipe: with the tail summed at $N=\lceil2.5z\rceil$ the $\mathcal F_H$ tail leaves $1.2\cdot10^{-17}$ at $z=100$;
$N=6z+200$ removes it.) The Abel–Plana route $\mathcal F=R_0+R_1+M_2$ *is* rule-convergent and reaches $z=2000$: with two
independent node sets at $dps=96$ they agree to all $24$ printed digits, $\mathcal F(2000)=4.9992473\ldots\cdot10^{-71}$.
It is not free either — the $M_2$ integrand peaks $e^{0.5\sqrt r}$ above the answer, so it still loses $\approx0.5\,\ell$
of the $\ell=(2\sqrt{\pi r}+\tfrac12\log r)/\ln10$ digits — but the loss is now *reducible by precision*. Independent
values on the real axis, from that route:

| $z$ | $20$ | $50$ | $100$ | $200$ | $500$ | $1000$ | $2000$ |
|---|---|---|---|---|---|---|---|
| $\lvert\mathcal F\rvert$ | $3.8689\cdot10^{-7}$ | $2.5076\cdot10^{-11}$ | $3.4113\cdot10^{-16}$ | $1.6372\cdot10^{-22}$ | $1.7312\cdot10^{-35}$ | $4.9645\cdot10^{-50}$ | $4.9992\cdot10^{-71}$ |
| $\lvert\rho\rvert\sqrt z$ | $0.1709$ | $0.1442$ | $0.20840$ | $0.13008$ | $0.20925$ | $0.04264$ | $0.16359$ |

$\max\lvert\rho\rvert\sqrt z=0.20925$ over the whole range $20\le z\le2000$ (at $z=500$), against the asymptotic constant
$\lvert c_1\rvert=0.20889$ — the measured value exceeds it by $3.6\cdot10^{-4}$, the size of the $z^{-1/2}$ term at
$z=500$, and stays below the safe constant $C_1\approx0.23$ of (8.4.7.6) — so nothing grows over two decades. A $z^{-1/4}$
amplitude anchored at $z=200$ would
miss $\rho\sqrt z$ at $z=2000$ by $0.123$, i.e. $24\times$ the observed residual of the blind prediction from the
$20$–$90$ window, and the misfit grows systematically in $z$ — the signature of the wrong power. **$z^{-1/2}$ survives;
$z^{-1/4}$ is excluded.**

*Independently reproduced by the lead session with the Abel–Plana evaluator $R_0+R_1+M_2$: the five $\lvert D\rvert$
values at $z=2,5,10,20$ to all digits, and the four sector entries at $\lvert z\rvert\ge50$; and the whole table above,
plus (8.4.7.13) to $1.5\cdot10^{-4}$ at $z=200$–$2000$, in the lead's own run of the second-order check.* *Evidence:
`numerics/route_explicit_formula.py` (`--dtable`, `--rhofit`, `--sector`, `--zeros`),
`numerics/verify_defect_law_2026-10-30.py`, `numerics/route_F_highz_2026-10-31.py`,
`Thrash/report_explicit_formula_2026-10-30.md`, `Thrash/report_F_highz_2026-10-31.md`.*

**Theorem 8.4.7.7 (fixed-saddle expansion to third order; the constants of the defect law; theorem (sketch), added 2026-10-31, extended 2026-11-04).** For $\lvert\arg z\rvert\le\frac\pi4$,
$$
\frac{T_1(z)}{T_1^{\rm asy}(z)}=1+\frac{c_1}{\sqrt z}+\frac{c_2}{z}+\frac{c_3}{z^{3/2}}+\frac{c_4}{z^2}+O\bigl(z^{-5/2}\bigr),
$$
$$
c_1=\frac{\sqrt\pi}{12}\,(-1+i),\qquad c_2=-\frac1{24}-\frac{i\pi}{144},
$$
$$
c_3=\Bigl(\frac{\sqrt\pi}{192}-\frac{139\pi^{3/2}}{25920}\Bigr)-i\Bigl(\frac{\sqrt\pi}{192}+\frac{139\pi^{3/2}}{25920}\Bigr),\qquad
c_4=\frac1{384}+\frac{571\pi^2}{622080}-i\,\frac{139\pi}{8640},
\tag{8.4.7.11}
$$
so that $\lvert c_1\rvert=\sqrt{2\pi}/12$ — see (8.4.7.14) below for the two different constants that this number generates. With $\rho=\mathcal F/A-\cos w$ and $X:=T_1/T_1^{\rm asy}-1$,
$$
\rho=\frac12\Bigl[e^{iw}X(z)+e^{-iw}\,\overline{X(\bar z)}\Bigr]+O\bigl(e^{-\operatorname{Re}z}\bigr),
\tag{8.4.7.12}
$$
and on $\mathbb R_+$ this is
$$
\boxed{\;\rho(z)\sqrt z=-\frac{\sqrt\pi}{12}\bigl(\sin w+\cos w\bigr)
+\frac{1}{\sqrt z}\Bigl[\frac{\pi}{144}\sin w-\frac1{24}\cos w\Bigr]+O\bigl(z^{-1}\bigr)\;}
\tag{8.4.7.13}
$$
In the notation of (8.4.7.10) this reads $a=b=-\frac{\sqrt\pi}{12}=-0.1477045\ldots$: the two constants are **equal**. The *asymptotic* (sharp) constant is
$$
\lvert c_1\rvert=\frac{\sqrt{2\pi}}{12}=0.2088856896\ldots,
\tag{8.4.7.14}
$$
but the constant that enters the **bound** (8.4.7.6) must also absorb the higher orders: with $a_2=-\operatorname{Im}c_2=\frac{\pi}{144}$, $b_2=\operatorname{Re}c_2=-\frac1{24}$ ($\sqrt{a_2^2+b_2^2}=0.047033$) and the derived $\lvert c_3\rvert=0.044203$, one has
$$
\lvert\rho(z)\rvert\sqrt{\lvert z\rvert}\le\lvert c_1\rvert+\frac{0.095}{\sqrt{\lvert z\rvert}}\le0.228\ \ \text{for}\ \lvert z\rvert\ge8\pi .
$$
What is *proved* is $C_1=\lvert c_1\rvert+O(\lvert z\rvert^{-1/2})$; the explicit number $0.23$ uses the derived $\lvert c_3\rvert$, and the measured maximum of $\lvert\rho\rvert\sqrt z$ over $20\le z\le2000$ is $0.20925$, i.e. only $0.2\%$ above $\lvert c_1\rvert$. So the two constants must not be conflated: $\lvert c_1\rvert$ is the sharp asymptotic one, $C_1\approx0.23$ the safe one at $\lvert z\rvert=8\pi$.

*Proof.* Put $x=s\sqrt{z/(2\pi)}$, $s=St$, $S=e^{i\pi/4}$, $u=\sqrt{2\pi z}$. Then $\varphi_1=u\,p(s)$ with $p(s)=-1/s+is$ and $p(St)=S^3(t+1/t)$; hence, on the level curve through the saddle,
$$
\varphi_1-\varphi_1(x_1)=uS^3\,\psi(t),\qquad \psi(t)=t+\frac1t-2 .
$$
Stirling (Lemma A), with $\epsilon=(2\pi/z)^{1/2}=2\pi/u$ and $1/x=\epsilon t^{-1}S^{-1}$,
$$
\frac{x^{x-1}e^{-x}}{\Gamma(x+1)}\,dx=S^{-1/2}G(t)\,dt,\qquad
G(t)=t^{-3/2}\Bigl(1-\frac{\epsilon}{12S}\,t^{-1}+\frac{\epsilon^2}{288S^2}\,t^{-2}\Bigr)+O(\epsilon^3).
$$
The leading amplitude is reproduced *exactly*, not merely to leading order: with $\psi=\tau^2$ straightened and $\lambda=-uS^3$ (so $1/\lambda=S/u$), the substitution $t=e^y$ gives
$\int_{\mathbb R}e^{-y/2}e^{-2\lambda\cosh y}dy=2K_{1/2}(2\lambda)=\sqrt{\pi/\lambda}$, i.e.
$$
\int_0^\infty t^{-3/2}e^{-\lambda\psi(t)}\,dt=\sqrt{\frac{\pi}{\lambda}}
\qquad(\text{exactly}),
\tag{8.4.7.15}
$$
so **all curvature terms cancel identically** — the $\psi'''$, $\psi''''$, path-curvature and amplitude-derivative contributions of the textbook second-order steepest-descent formula are zero here. The whole $1/\sqrt z$ structure of (8.4.7.11) is Stirling's. Each further Stirling power contributes a Bessel factor,
$$
\int_0^\infty t^{-3/2-k}e^{-\lambda\psi}\,dt=\sqrt{\frac{\pi}{\lambda}}\,J_k,\qquad
J_0=1,\quad J_1=1+\frac{1}{2\lambda},\quad J_2=1+\frac{3}{2\lambda}+\frac{3}{4\lambda^2}
$$
(from $K_{3/2}$ and $K_{5/2}$); in general the half-integer Bessel polynomial is
$$
J_n=\sum_{j=0}^{n}\frac{(n+j)!}{j!(n-j)!}\,(4\lambda)^{-j}\qquad\Bigl(K_{n+1/2}(2\lambda)=\sqrt{\pi/(4\lambda)}\,e^{-2\lambda}J_n\Bigr),
\tag{8.4.7.15b}
$$
so $J_3=1+\frac6{2\lambda}+\frac{15}{4\lambda^2}+\frac{15}{8\lambda^3}$. Inserting the series with $\epsilon=2\pi/u$, retaining the $\epsilon^3$ term where $c_3,c_4$ first appear,
$$
\frac{T_1}{T_1^{\rm asy}}=1+\epsilon\Bigl(-\frac{1}{12S}\Bigr)J_1+\epsilon^2\frac{1}{288S^2}J_2+\epsilon^3\Bigl(\frac{139}{51840S^3}\Bigr)J_3+O(u^{-4})
=1+\frac{A_1}{u}+\frac{A_2}{u^2}+\frac{A_3}{u^3}+O(u^{-4}),
$$
$$
A_1=-\frac{\pi}{6S}=-\frac{\sqrt2\,\pi}{12}(1-i),\qquad
A_2=-\frac{\pi}{12}-\frac{i\pi^2}{72},
$$
where $-\pi/12$ is the $1/(12x)$ coefficient times the Bessel factor $1/(2\lambda)$ of $J_1$, and $-i\pi^2/72$ is the $1/(288x^2)$ coefficient at $J_2$'s leading $1$; in particular the $1/288$ term cannot reach $A_1$. Since $u=\sqrt{2\pi z}$, this is (8.4.7.11) with $c_k=A_k/(2\pi)^{k/2}$; carrying the $\epsilon^3$ term to $A_3$ (equivalently to $c_3$, and $c_4$ from the $\epsilon^4$ line) gives exactly the $c_3,c_4$ of (8.4.7.11), whose $z^{-3/2}$ value is $|c_3|=0.044203$, resolving the former "measured $0.047$" (next display).

The $z^{-3/2}$ coefficient is now *derived*, not fitted: with $c_3=c_3^{\rm Stirling}+\tfrac{\sqrt\pi}{576}(1-i)$, where
$c_3^{\rm Stirling}$ is the Bernoulli value $\bigl(\tfrac{\sqrt\pi}{288}-\tfrac{139\pi^{3/2}}{25920}\bigr)-i\bigl(\tfrac{\sqrt\pi}{288}+\tfrac{139\pi^{3/2}}{25920}\bigr)$ of §9.3.4, the extra $\tfrac{\sqrt\pi}{576}(1-i)$ is the $1/(2\lambda)$ term of $J_2$ (the $K_{5/2}$ curvature) reaching the $z^{-3/2}$ slot. *Source: `numerics/ch09_bessel_amplitude.py` (symbolic $c_3,c_4$), `ch09_bessel_verify.py` (direct check to $7.3\cdot10^{-8}$ at $z=60$, dps 60).*

Equation (8.4.7.12) is bookkeeping in the exact reduction (8.4.7.8): $\widetilde T_1=T_1^{\rm asy}X$, $iT_1^{\rm asy}(z)/A=\frac12e^{iw}$, and the $m\ge2$ tail together with $R_0+R_1$ is $O(e^{-\operatorname{Re}z})$ (Lemma B1(iii), B4), which is $o(z^{-1})$ in the stated range. On $\mathbb R_+$ one has $\overline{X(\bar z)}=\overline{X(z)}$, so $\rho=\operatorname{Re}[e^{iw}X]$; with $\operatorname{Re}c_1=-\frac{\sqrt\pi}{12}=-\operatorname{Im}c_1$ and $\operatorname{Re}c_2=-\frac1{24}$, $\operatorname{Im}c_2=\frac{\pi}{144}$, this is (8.4.7.13). $\square$

*Numerical verification (lead session, independent quadrature of $T_1$).* `numerics/verify_defect_law_second_order_2026-10-31.py`, `mp.dps=40`, $T_1=\int_0^\infty f_z(1+iy)e^{-2\pi y}dy$ split at the peak $y\approx\sqrt{z/2\pi}$:

| $z$ | $\sqrt z\,(T_1/T_1^{\rm asy}-1)$, measured | $c_1+c_2/\sqrt z$ | $\lvert$difference$\rvert$ | $\lvert$difference$\rvert\cdot z$ |
|---|---|---|---|---|
| $20$ | $-0.150519+0.137120i$ | $-0.157021+0.142826i$ | $8.7\cdot10^{-3}$ | $0.17$ |
| $50$ | $-0.153928+0.143679i$ | $-0.153597+0.144619i$ | $1.0\cdot10^{-3}$ | $0.050$ |
| $100$ | $-0.152055+0.145077i$ | $-0.151871+0.145523i$ | $4.8\cdot10^{-4}$ | $0.048$ |
| $200$ | $-0.150747+0.145947i$ | $-0.150651+0.146162i$ | $2.4\cdot10^{-4}$ | $0.047$ |
| $400$ | $-0.149837+0.146509i$ | $-0.149788+0.146614i$ | $1.2\cdot10^{-4}$ | $0.046$ |

The difference is $c_3/z+\cdots$: the last column $\lvert\mathrm{diff}\rvert\cdot z$ approaches the *derived*
$|c_3|=0.0442$ from above ($0.050\to0.046$ over $z=50\to400$, the residual being $c_4/\sqrt z$), i.e. the expansion
is confirmed to third order (the $z=20$ row is inflated by the $c_4/z^2$ term). The law then predicts the *defect itself* far outside the fitting window, with no parameter adjusted:

| $z$ | $200$ | $500$ | $1000$ | $2000$ |
|---|---|---|---|---|
| $\rho\sqrt z$, scheme (b) at $dps=70$–$96$ | $-0.130080$ | $+0.209250$ | $+0.042640$ | $-0.163590$ |
| (8.4.7.13) | $-0.129952$ | $+0.209271$ | $+0.042682$ | $-0.163605$ |
| residual | $-1.3\cdot10^{-4}$ | $-2\cdot10^{-5}$ | $-4\cdot10^{-5}$ | $+1\cdot10^{-5}$ |

*Status.* **Theorem (sketch).** Every constant in it is explicit and derived, and (8.4.7.15) is an exact identity; the only quoted input is the uniform Laplace remainder already carried by Lemma B, whose sector geometry is now Lemma B3′. The projection reading of (8.4.7.10) — that a two-parameter fit must return window-averaged constants — is **numerical** ($6.4\cdot10^{-4}$, $3.4\cdot10^{-4}$; zero phase drifting $2.309\to2.334$ where the leading law alone gives $3\pi/4=2.3562$). The value $c_3$ (and $c_4$) is now **derived** (Bessel polynomial $J_3$/$J_4$, 2026-11-04), $|c_3|=0.044203$, matching the independent quadrature to $7\cdot10^{-8}$; the *uniform sharp* constant is not proved. *Evidence: `numerics/defect_law_second_order_2026-10-31.py`, `numerics/verify_defect_law_second_order_2026-10-31.py`, `numerics/route_F_highz_2026-10-31.py`, `numerics/ch09_bessel_amplitude.py`, `numerics/ch09_bessel_verify.py`, `Thrash/report_defect_law_second_order_2026-10-31.md`, `Thrash/report_F_highz_2026-10-31.md`.*

**What is now proved, and what is not.** The *qualitative* statement has no analytic gap left. **(G2)** — the only one —
was closed on 2026-10-31 by Lemma B3′ (§8.8.7): the descent branch through $x_1$ satisfies
$\operatorname{Re}x\ge\varkappa_1\lvert x\rvert$ with $\varkappa_1=\cos(\varphi_{\max}+\pi/8)=0.0444610\ldots>0$
uniformly for $\lvert\arg z\rvert\le\frac\pi4$, so the deformation of
$[1,1+i\infty)$ never reaches the branch point $x=0$. Hence $\lvert\rho\rvert\le C_1\lvert z\rvert^{-1/2}$ and
$D=O_\delta(z^{-1/2})$ off the ladder, together with the Blaschke form (8.4.7.9) near it. **(G1)** is now closed too, in
value: Theorem 8.4.7.7 gives the asymptotic constant $\lvert c_1\rvert=\sqrt{2\pi}/12=0.2088857$ and the safe bound
constant $C_1\approx0.23$ at $\lvert z\rvert=8\pi$, explicitly, and shows that the fitted $0.2103$ was the
projection of the true law onto $\{\sin w,\cos w\}$ over a finite window. The explicit formula for the log-lift is therefore
$$
\mathcal L(z)=-2\sqrt{\pi z}-\tfrac12\log z+\log(\sqrt2\,\pi^2)+\log\cos\bigl(2\sqrt{\pi z}\bigr)+D(z),
\qquad
D=O_\delta\bigl(z^{-1/2}\bigr)\ \text{off the ladder},
\tag{8.4.7.16}
$$
with $D$ given near $c_n$ by $B_n+O(z^{-1/2})$, and off the ladder by $D=\rho/\cos w+O(\rho^2/\cos^2w)$ with the
*closed-form* $\rho$ of (8.4.7.13) — a $\tan w$ term plus a constant, both $O(z^{-1/2})$. The exponential
$e^{-2\sqrt{\pi z}}$ and the real ladder are exact (Binet, (8.4.7.4)). What remains is quantitative, not structural:
(G3) the uniformity of the $O(m^{-2})$ tail, (G4, **closed** 2026-11-05 as [Problem 9.3](09_LogF_Analytic_Structure.md): the endpoint "coefficient" is the $z$-dependent $E(z)=\frac{i}{z}+\frac{2\pi-i\gamma}{z^2}+\cdots$, not a constant — "$\alpha\approx0.027+0.020i$" is just $E(z)$ at $|z|=25$), the *sharp*
uniform constant (the $c_k$ themselves are now derived to $c_4$; only the uniform bound constant is not), and the proof that $\int_0^1\log G_e=0$ (item 8 of
§8.11, which makes $c_0$ unconditional). This is item 7 of §8.11.

### 8.4.8 The complete trans-series of $\mathcal F$ and of $\operatorname{Log}\mathcal F$ (2026-11-04)

**Theorem 8.4.8.1 (complete $m$-harmonic trans-series of $\mathcal F$; the amplitude is $m$-independent).**
*Writing $\mathcal F=R_0+R_1+M_2$ (Abel–Plana, Thm 8.3.2) with $M_2=-2\operatorname{Im}\sum_{m\ge1}T_m$ and
$T_m=-i\int_1^{1+i\infty}f_z(x)\,e^{2\pi imx}dx$, the fixed-saddle asymptotics of each $T_m$
(saddle $x_m=\sqrt{z/2\pi m}\,e^{i\pi/4}$) gives the complete trans-series*

$$
\mathcal F(z)=\sqrt2\,\pi^2 z^{-1/2}\sum_{m\ge1}e^{-2\sqrt{\pi m z}}\cos\bigl(2\sqrt{\pi m z}\bigr)\,C_m(z)+O(e^{-z}),
\tag{8.4.8.1}
$$

*with the $m$-dependent Stirling dressing
$C_m(z)=1+c_1^{(m)}z^{-1/2}+c_2^{(m)}z^{-1}+\dots$,
$c_k^{(m)}=\sum_{j+2r=k}s_j(2\pi m)^{j/2}e^{-ij\pi/4}(-1)^r/(24^r r!)$ — the **leading** amplitude
$A_m=\pi^2/\sqrt{2z}$ only is exact and $m$-independent (Prop B5), while the dressing scales as $m^{j/2}$
(so $c_1^{(2)}=\sqrt2\,c_1^{(1)}$, though $\operatorname{Re}c_2^{(m)}=-\tfrac1{24}$ stays $m$-independent) — with
closed-form leading coefficients for $m=1$ (Thm 8.4.7.7)*

$$
c_1=\tfrac{\sqrt\pi}{12}(-1+i),\qquad c_2=-\tfrac1{24}-i\tfrac{\pi}{144}.
\tag{8.4.8.2}
$$

*(the $m=1$ coefficients; $c_k^{(m)}$ above gives every harmonic.)* The $m$-th harmonic is exponentially smaller
than $m=1$ by $e^{-2(\sqrt m-1)\sqrt{\pi z}}$, and the $R_0+R_1$ endpoint is
$O(e^{-z})$. Status: **(8.4.8.1) is a theorem** (fixed-saddle + Prop B5), with the $m=2$ harmonic amplitude pinned to
$10^{-7}$ ($c_0^{(2)}=1$, $c_1^{(2)}=\tfrac{\sqrt{2\pi}}{12}(-1+i)$, $c_2^{(2)}=-\tfrac1{24}-i\tfrac{\pi}{72}$, via the exact
harmonic $-2\operatorname{Im}T_2$; supersedes the $0.984\pm0.02$ joint least-squares).*

**Theorem 8.4.8.2 (refined trans-series of $\operatorname{Log}\mathcal F$; the $\tan\to\tan^2$ cancellation).**
*Taking logs of the two-term Stirling part of (8.4.8.1) gives, off the real ladder and for $z\gtrsim 8\pi$,*

$$
\operatorname{Log}\mathcal F(z)=-2\sqrt{\pi z}-\tfrac12\log z+\log(\sqrt2\,\pi^2)+\log\cos\bigl(2\sqrt{\pi z}\bigr)
-\tfrac{\sqrt\pi}{12}z^{-1/2}\Bigl(1+\tan 2\sqrt{\pi z}\Bigr)
-z^{-1}\Bigl[\bigl(\tfrac1{24}+\tfrac{\pi}{288}\bigr)+\tfrac{\pi}{288}\tan^2 2\sqrt{\pi z}\Bigr]+O(z^{-3/2}).
\tag{8.4.8.3}
$$

*Two structural facts.* (i) $\tan w$ enters at order $z^{-1/2}$ but its $z^{-1}$ feedthrough cancels **identically**
(the $(c_1z^{-1/2})^2$ term $-\tfrac{\sqrt\pi}{144}z^{-1}\tan w$ cancels the $c_2$ term $+\tfrac{\pi}{144}z^{-1}\tan w$), so at
order $z^{-1}$ only $\tan^2 w$ survives. (ii) Every coefficient is **Bernoulli/Stirling** ($\tfrac1{12}=\tfrac{B_2}{2}$,
$\tfrac1{24},\tfrac1{288},\tfrac{\pi}{144}$); **no $\gamma$ and no Stieltjes constant appears** — a direct corollary of
flatness (Thm 8.8.1), which forces the power-series of $\operatorname{Log}\mathcal F-\log\cos$ to carry no free
constants. Verified: the residual of (8.4.8.3) is $O(z^{-3/2})$ with measured coefficient $\approx0.05$ (matching the
derived $|c_3|=0.044203$ of §8.4.7, 2026-11-04), away from the zeros $z_n$. *Source: `numerics/ch08_logF_routes.py` (dps 55),
 (§1, Route 3).*

**What (8.4.8.3) buys — four items.**

1. **The zero-free factor $e^h$ (Prop 8.6.11) is now explicit to $z^{-1}$.** With $\mathcal F=e^h\prod_k(1-z/\zeta_k)e^{z/\zeta_k}$,
   (8.4.8.3) supplies the complete non-affine asymptotics of $h$ — exactly the piece the real-zero Hadamard route of
   §8.4.5 / cannot produce (there $h\approx-2\sqrt{\pi z}$ was the dominant missing term).
2. **The $-\tfrac1{12}$ zero shift and its vanishing $z^{-1/2}$ correction.** $\cos(2\sqrt{\pi z})=0$ gives
   $2\sqrt{\pi z}=(n+\tfrac12)\pi$; the $z^{-1/2}$ term $a=-\sqrt\pi/12$ shifts each zero by $-\tfrac1{12}$
   ([Prop 7.18.1](07_Hankel_Contour.md)), and the $z^{-1/2}$ correction vanishes identically because $-a^2+b_1=0$ with
   $b_1=\pi/144$ — reproduced here from (8.4.8.2)–(8.4.8.3).
3. **Flatness made explicit.** $\operatorname{Log}\mathcal F$ is a *pure* trans-series: the content is the exponential
   $-2\sqrt{\pi z}$, the logarithmic $-\tfrac12\log z$, the phase ($\cos/\tan$), and Stirling ($B_{2m}$) coefficients — nothing else.
4. **Closure of the Mellin–Bromwich negative as a consequence, not a dead end.** The Mellin image of one harmonic
   $z^{-1/2}e^{-2\sqrt{\pi m z}}\cos(2\sqrt{\pi m z})$ is $\Gamma$-entire on $\operatorname{Re}s>0$ with poles only at
   $s=-(k+1)/2$; no pole sits to the right, so nothing can resum the exponential tail — flatness *forces* the trans-series
   to be beyond all orders (sharpens §8.11 item 7 and Remark 8.8.3).

*Convergent object underneath.* The single Hankel-type integral $T_1=-i\int_1^{1+i\infty}f_z(x)e^{2\pi ix}dx$ is already
convergent (no resummation), and $\operatorname{Log}\mathcal F=\operatorname{Log}(-2\operatorname{Im}T_1)+O(e^{-2(\sqrt2-1)\sqrt{\pi z}},e^{-z})$
— the $m=1$ saddle integral is the object whose logarithm *is* $\operatorname{Log}\mathcal F$ to exponential accuracy.
*Caveat.* (8.4.8.3) is asymptotic in $1/\sqrt z$, valid for $z\gtrsim 8\pi$ off the ladder, and breaks down locally at each
zero $z_n$ (log branch point). The $\mathcal F_K$ ($K_0$) evaluator floor $\sim10^{-13}$ limits clean extraction to
$z\lesssim44$; the $m=3$ tone and $c_3$ lie below that wall.

---

## 8.7 Mellin transform and the Möbius lift

**Proposition 8.7.1 (Mellin transform).** For $0<\operatorname{Re}s<\tfrac12$,
$$
\int_0^\infty\mathcal F(z)z^{s-1}dz=\pi^2\Gamma(s)\,E(s),\qquad
E(s)=\sum_{n\ge1}\phi_s(n)-\int_0^\infty\phi_s(x)\,dx,\quad \phi_s(x)=\frac{x^{x-1+s}e^{-x}}{\Gamma(x+1)} .
$$
Since $\mathcal F$ decays faster than any power (Proposition 8.2.6) and is $O(\log z)$ at $0$, the left side is analytic for $\operatorname{Re}s>0$. $E$ continues meromorphically to $\operatorname{Re}s>-1$ with a single simple pole at $s=0$, coming from $\phi_s(x)\sim x^{s-1}$ at $x\to0$. Then $\pi^2\Gamma(s)E(s)$ has the double pole $-\pi^2/s^2$ that matches $\pi^2\log z$.

*Proof.* Use Fubini with $\int_0^\infty e^{-z/x}z^{s-1}dz=\Gamma(s)x^s$, separately for the sum and the integral of Theorem 8.2.1. Both converge on the strip because $\phi_s(x)\sim x^{s-3/2}/\sqrt{2\pi}$. For the continuation, the Stirling expansion of $\phi_s$ turns $\sum-\int$ into combinations $\zeta(\tfrac32+k-s)-\frac1{\frac12+k-s}$, which are entire. $\square$

For the individual blocks, $\int_0^\infty F_Hz^{s-1}dz=\pi^2\Gamma(s)\sum_na_nn^s$, which behaves like $\zeta(\tfrac32-s)$, **not** $\zeta(s+\tfrac32)$ as written before.

**Möbius lift.** Since $\mathcal F(nz)$ decays super-polynomially, $\mathcal F_\mu(z):=\sum_{n\ge1}\mu(n)\mathcal F(nz)$ converges absolutely for $z>0$, and
$$
\int_0^\infty\mathcal F_\mu(z)z^{s-1}dz=\frac{\pi^2\Gamma(s)E(s)}{\zeta(s)},\qquad\operatorname{Re}s>1 .
$$

**Remark 8.7.2 (the integral form is the bridge across $s=\tfrac12$, and what $E$ is there).** The two forms of $\pi^2\Gamma(s)E(s)$ live in *disjoint* strips: the defining $\sum_n\phi_s(n)-\int\phi_s$ needs $\operatorname{Re}s<\tfrac12$, the Möbius form needs $\operatorname{Re}s>1$. Neither can be continued into the other's strip by itself. The integral form $I(s)=\int_0^\infty\mathcal F(z)z^{s-1}dz$ is the bridge: $\mathcal F=O(\log z)$ at $0$ and super-polynomially small at $\infty$, so $I$ converges uniformly on compacta of $\operatorname{Re}s>0$ and is holomorphic there; $\Gamma$ has neither pole nor zero on that half-plane; hence
$$
E(s)=\frac{1}{\pi^2\Gamma(s)}\int_0^\infty\mathcal F(z)z^{s-1}dz,\qquad\operatorname{Re}s>0 ,
$$
is the *only* form of the paper valid across $s=\tfrac12$. It is certified numerically to $\operatorname{Re}s=5$ (spread $\le7.7\cdot10^{-14}$ over four node sets) and for complex $s$ to $2+5i$ ($1.3\cdot10^{-13}$); the agreement with the Stirling ladder is $7.2\cdot10^{-18}$, $5.0\cdot10^{-20}$, $2.1\cdot10^{-22}$ at $s=0.1,0.25,0.4$.

*$s=\tfrac12$ is not a singularity.* $E(\tfrac12)=-1.0764065579321961$ (spread $1.2\cdot10^{-14}$), verified independently from the theta lift: the small-$z$ coefficient of $\sum_n\mathcal F(\pi n^2z)$ is $\mathcal F\sim c z^{-1/2}$ with $c=-5.31171456$ measured, against $\pi^2E(\tfrac12)/2=-5.31185345$, ratio $0.99997385$. The `ZeroDivisionError` that the ladder evaluator raises at $s=\tfrac12+j$, $j=0,1,2,\dots$ is therefore an artefact of the rearrangement (the subtracted Hurwitz tail carries $1/(j+\tfrac12-s)$), not a pole of $E$.

*The Möbius form buys nothing but the poles.* It replaces $\pi^2\Gamma E$ by $\pi^2\Gamma E/\zeta(s)$ and shrinks the strip from $\operatorname{Re}s>0$ to $\operatorname{Re}s>1$; its only content is the pole at each $\rho$ in the continued inverse transform (frequency $\gamma$; $\lambda_n=n^2$ gives $\rho/2$, frequency $\gamma/2$ — §8.7.1 consequence 2). The identity closes numerically to $7.4\cdot10^{-6}$, $2.2\cdot10^{-8}$, $6.9\cdot10^{-10}$ at $s=1.5,2,3$, decreasing like $z_a^{\sigma-1}$ in the truncation, i.e. the residual is truncation, not error. Details: `Thrash/report_mobius_mellin.md`.

**Remark 8.7.3 (integer values: numerically rational for every tested $s=1,\dots,18$).** For the continuation above,
$$
E(1)=-\tfrac13,\quad E(2)=-\tfrac{8}{135},\quad E(3)=-\tfrac{16}{2835},\quad E(4)=+\tfrac{32}{8505},
$$
with denominators $3,\;3^3\cdot5,\;3^4\cdot5\cdot7,\;3^5\cdot5\cdot7$. The measured values agree with these fractions to relative $1.2\cdot10^{-11}$ ($s=1$, two routes), $5.4\cdot10^{-14}$, $4.1\cdot10^{-16}$, $7.4\cdot10^{-17}$.

**The "$s\le4$" boundary is an artefact, and the earlier form of this statement is withdrawn.** The scan that produced it (`ch08_E_integer_rationality_2026-11-03.py`) searched for rationals with denominator $q\le10^6$. At $s=5$ the true denominator jumps past that cut, so $s=5,6$ "failed" purely by threshold, not by irrationality:

| $s$ | $E(s)$ | denominator factorisation |
|---|---|---|
| 5 | $+\tfrac{17984}{12629925}$ | $3^8\cdot5^2\cdot7\cdot11$ |
| 6 | $-\tfrac{668288}{492567075}$ | $3^9\cdot5^2\cdot7\cdot11\cdot13$ |
| 7 | $-\tfrac{1397504}{1477701225}$ | $3^{10}\cdot5^2\cdot7\cdot11\cdot13$ |
| 8 | $+\tfrac{46698024448}{39565450299375}$ | $3^{12}\cdot5^4\cdot7^2\cdot11\cdot13\cdot17$ |

**Denominator law (checked algorithmically for $s=1,\dots,18$).** The denominator is a product of the **odd primes
$p\le 2s+1$** — every such odd prime occurs, and none is exceeded. This is exactly the von Staudt–Clausen prime set of
$B_{2s}$ (the primes with $p-1\mid 2s$ are all $\le 2s+1$), i.e. the denominator structure of the $\zeta(2k)/\pi^{2k}$
family; it grows like the **odd primorial of $2s+1$** (exponentially in $s$). Numerator structure (for $s\ge2$):
$\mathrm{num}=\pm 2^{s+1}\cdot(\text{odd})$ with sign $(-1)^{\lfloor s/2\rfloor}$. The values are verified to $10^{-62}$
($s\le4$) by the closed Abel–Plana form of `ch08_moments_extended.py`, and for $s\le18$ by threshold-free continued-fraction
runs at $q\le10^{60}$.

*Erratum.* `Thrash/report_mobius_mellin.md` (table, line 38) prints $E(4)=32/14175$, while its own factorisation two lines later says $2^5/(3^5\cdot5\cdot7)$; $3^5\cdot5\cdot7=8505$. The decimal in that table ($+0.00376249265\ldots$) is correct and the fraction label was the slip.

*What is excluded.* Both earlier readings are false: the conjecture was *not* right ("at integer $s$ the right-hand side collapses to rationals" is in fact true for $s=1,\dots,18$), and there is *no* mechanism that cuts off at $s=5$. *What is open.* A proof of rationality for *all* $s$. The mechanism (established numerically through $s=18$) is the **branch-point reversion** of $v=(1+W)e^{-W}-1$ at $W=0$ — a reversion of a rational series, hence rational coefficients, whose denominators carry the Bernoulli (odd-primorial) prime set. The tree-function substitution of §8.6.3 is the rationality mechanism for $M_m$ **only**, *not* for $E(s)$.

**Remark 8.7.4 (integer rationality is now a theorem: $E$ and the odd Nemes coefficients are one lattice — added 2026-11-13).**
The "proof for all $s$" gap is closed *at the integers*, by a residue identity that identifies $E(m)$ with the odd
Nemes coefficient $C[2m-1]$:

$$
\boxed{\;E(m)=(-1)^m\,(m-1)!\,2^m\,C[2m-1]=-\Gamma(m)\,\operatorname*{Res}_{u=0}\bigl(u+\log(1-u)\bigr)^{-m}\;}
\qquad(m\ge2),
\tag{8.7a}
$$

with the single exception $m=1$ (the arc at the branch point $T=1\leftrightarrow n=\infty$: $E(1)=-\tfrac13=1-2C[1]$).
Since $C[2m-1]\in\mathbb Q$ (Nemes, §1.2) and the residue of the rational-logarithmic function
$(u+\log(1-u))^{-m}$ is rational (its Laurent tail is generated by the elementary reversion of
$u+\log(1-u)=\tfrac12u^2+\tfrac13u^3+\cdots$), (8.7a) is a **five-line proof that $E(m)\in\mathbb Q$ for all
$m\ge1$**, with the same generating function as the $M_m$ tree substitution of §8.6.3 — the odd and even
halves of the coefficient lattice are the *same* tree object $T=-\!W(-x)$ seen through two Mellin windows
(the positive-power window $E(s)$ and the inverse window $M(s)$). This also settles the denominator law
(von Staudt–Clausen, odd primorial of $2s+1$) as a statement about the parity of $C[2m-1]$.

**Priority note (2026-11-15; updated 2026-11-16).** The right-hand equality of (8.7a), $E(m)=-\Gamma(m)\operatorname{Res}_{u=0}(u+\log(1-u))^{-m}$
with $u+\log(1-u)=-h(-u)$ and $h(t)=e^t-t-1$, is $C[2m-1]$ rewritten as a residue of a power of the Boyd kernel —
i.e. the odd-sector coefficient formula of Boyd (1994, [Ref. 15](15_References.md#supplementary-references)) / Nemes (2016,
[Ref. 2](15_References.md#primary-references)) in residue form. The *five-line* proof of rationality therefore rests on the
**known** parity of the Nemes coefficients, not on new input (see the parallel note in
[Remark 11.4.1](11_Ye_Injection_AbelPlana.md)). Moreover the values $E(m)$ themselves are classical — the Ramanujan
Entry-48 coefficients $E(1)=-\tfrac13=\psi_0$, $E(m)=-2\psi_{m-1}$ ($m\ge2$) of O'Sullivan ([Ref. 21](15_References.md#supplementary-references),
[Ref. 22](15_References.md#supplementary-references); numerators OEIS A260306, denominators A065973) — so the identification with the
"spectral moment" $E(m)$ is a *recognition*, not a new number.

The same identity, transported through the Lambert form (11.8), is the convergent completion of the Key Identity
[Theorem 6.3](06_Zeta_Connections.md) and the full half-integer lattice of
[Remark 11.4.1](11_Ye_Injection_AbelPlana.md): $\tfrac{2}{\sqrt{2\pi}}\zeta_*(\tfrac32-m)=E(m)=(-1)^m(m-1)!\,2^mC[2m-1]$.

**Transposition.** Solving (8.7a) for $C[2m-1]$ and substituting the half-zeta ladder
$\zeta_*(s)=\sum_{k\ge0}(-1)^k\gamma_k\,\zeta(s+k)$ (weights $\gamma_k=C[2k](2k-1)!!$, the even Stirling
coefficients) on the left gives the *formal* Gevrey-$1$ descending ladder
$$C[2m-1]=\frac{(-1)^m}{\sqrt{2\pi}\,2^{m-1}(m-1)!}\sum_{k\ge0}(-1)^k\,\gamma_k\,\zeta\bigl(\tfrac32+k-m\bigr),$$
i.e. `eq:halfzetaC` of Remark `rem:halfzeta` (monograph Part I): the convergent triple (8.7a) is inverted
into a divergent half-integer ladder read through the even coefficients, sign $(-1)^{k+m}$.

*Source: `numerics/ch13_Codd_continuation_2026-11-13.py` (exact $m=2,\dots,18$), `numerics/ch11_zeta_star_lattice.py`
(down-branch to $10^{-30}\ldots10^{-41}$), and the exact residue identity $[u^{-1}](u+\log(1-u))^{-m}=-2^mC[2m-1]$
(sympy).*

*Method (reusable).* The moments must be taken in the phase variable $w=2\sqrt{\pi z}$, $z=w^2/4\pi$, $dz=(w/2\pi)\,dw$: there the leading oscillation $\cos(2\sqrt{\pi z})$ becomes $\cos w$ of unit frequency. In $u=\log z$ the frequency is $\sqrt{\pi z}\,z=\pi e^{3u/2}$ — unbounded, so any fixed rule aliases (the same failure as the Chebyshev rule for $\mathcal F(e^u)$, §8.7.1). *Source: `numerics/ch08_moments_extended.py` (primary), `ch08_E_scan_high.py`, `ch08_E_decisive.py`, `ch08_E_highprecision.py`; supersedes `ch08_E_integer_rationality_2026-11-03.py` (whose $q\le10^6$ threshold produced the spurious $s\le4$ boundary).*

The block-wise version $\sum\mu(n)F_H(nz)$ has **no** common strip, since $F_H$ only allows $0<\operatorname{Re}s<\frac12$. The earlier identity "$\mathcal M[J_\mu]\sim\Gamma(s)/\zeta(s+\frac32)$" is withdrawn.

### 8.7.5 The general lifted family $\sum_n A_n\,\mathcal F_{B_n}(\lambda_nz)$: what it can and cannot do (2026-11-01)

Let $\mathcal F_\nu(z):=\frac\pi i\int_{\mathbb R}\bigl[K_\nu(2\sqrt{(x+i\pi)z})-K_\nu(2\sqrt{(x-i\pi)z})\bigr]g(x)\,dx$, so $\mathcal F_0=\mathcal F$, and consider
$$
\mathcal G(z)=\sum_{n\ge1}A_n\,\mathcal F_{B_n}(\lambda_nz)
$$
(weights $A_n$, Bessel orders $B_n$, rescalings $C(z,n)=\lambda_nz$).

**Proposition 8.7.6 (factorisation).** From $\int_0^\infty z^{s-1}K_\nu(2\sqrt{wz})\,dz=\tfrac12w^{-s}\Gamma(s+\tfrac\nu2)\Gamma(s-\tfrac\nu2)$ (DLMF 10.43.19) and Fubini, on any common strip of absolute convergence
$$
\boxed{\;\int_0^\infty\mathcal G(z)z^{s-1}dz=\frac{\pi}{2i}\,\Phi(s)\sum_{n\ge1}A_n\,\lambda_n^{-s}\,\Gamma\!\Big(s+\frac{B_n}2\Big)\Gamma\!\Big(s-\frac{B_n}2\Big),\qquad
\Phi(s)=\int_{\mathbb R}\bigl[(x+i\pi)^{-s}-(x-i\pi)^{-s}\bigr]g(x)\,dx .\;}
$$
For $B_n\equiv0$ this is Proposition 8.7.1 ($\pi^2\Gamma(s)E(s)=\frac\pi{2i}\Gamma(s)^2\Phi(s)$) times the Dirichlet series $\sum A_n\lambda_n^{-s}$. A Weyl derivative of order $\alpha$ multiplies by $\Gamma(s)/\Gamma(s-\alpha)$ and shifts $s\mapsto s-\alpha$; a factor $z^\beta$ shifts $s\mapsto s+\beta$.

**Consequences.**
1. **The weight factor $\Phi(s)$ is invariant.** No choice of $A,B,C$, derivatives (integer or fractional) or powers of $z$ removes or changes it, up to a shift of $s$. All the arithmetic one can add sits in the multiplier: Dirichlet series from $(A_n,\lambda_n)$, Gamma ratios from $B_n$ and derivatives. The half-integer zeta ladder lives in $\Phi$ (through $E$, whose Stirling continuation is built from $\zeta(\tfrac32+k-s)$).
2. **The zeros of $\zeta$ appear only on the Mellin side, and only as poles of a *reciprocal* multiplier.** $A_n=\mu(n)$, $\lambda_n=n$ gives $1/\zeta(s)$, whose poles are at $s=\rho$ (residue $1/\zeta'(\rho)$), i.e. angular frequency $\gamma$ in $u=\ln z$. $A_n=\mu(n)$, $\lambda_n=n^2$ gives $1/\zeta(2s)$, with poles at $s=\rho/2$ (residue $1/(2\zeta'(\rho))$), i.e. frequency $\gamma/2$ — this, not the theta lift, is the object of the June spectroscopy. **The theta choice $A_n=1$, $\lambda_n=n^2$ has multiplier $\zeta(2s)$, which has a *zero* at $s=\rho/2$: its transform is analytic there and the lift carries no $z^{-\rho/2}$ term at all** ($\varepsilon$-telescoping at $\rho_1/2$: $\varepsilon\mathcal M\to1.43\cdot10^{-14}$ for $\zeta(2s)$ against a constant $5.37\cdot10^{-5}$ for $1/\zeta(2s)$; `Thrash/report_lambda_pairing.md` §3). The constant $\pi^2\Gamma(\rho/2)E(\rho/2)\pi^{-\rho/2}/(2\zeta'(\rho))$ that an earlier note attached to the theta lift is the residue of $1/\zeta(2s)$, i.e. of the reciprocal. The factor $372$ of `Thrash/report_residues.md` §3 is the ratio of the two $\Gamma$ envelopes, $\Gamma(\rho)\sim e^{-\pi\gamma/2}$ against $\Gamma(\rho/2)\sim e^{-\pi\gamma/4}$: recomputed $371.6$, against $347.0$ from the envelope alone. On the positive $z$-axis the zeros of such sums keep the $\sqrt R$ counting law (Möbius census: $19$ zeros up to $R=300$ against $38.9$ for the $\zeta$ law; Bessel order: $a=\sqrt\pi/2$ independent of $\nu$, $b(\nu)-b(0)\approx-0.0121\nu^2$). Heuristically this is expected: each term $\mathcal F(\lambda_nz)$ oscillates with phase $2\sqrt{\pi\lambda_nz}$, so the sum is a superposition of cosines in $\sqrt z$ and its zero count grows like $\sqrt R$, not $R\log R$ (not proved in general).
3. **The theta choice gives a completed zeta exactly.** With $A_n=1$, $\lambda_n=\pi n^2$, $B_n=0$:
$$
\int_0^\infty\Big(\sum_{n\ge1}\mathcal F(\pi n^2z)\Big)z^{s-1}dz=\frac{\pi}{2i}\,\Phi(s)\,\Gamma(s)\,\frac{\xi(2s)}{s(2s-1)},\qquad\operatorname{Re}s>\tfrac12,
$$
using $\xi(2s)=s(2s-1)\pi^{-s}\Gamma(s)\zeta(2s)$. The zeros of $\xi(2s)$ lie on $\operatorname{Re}s=\tfrac14$ iff RH.

**Where the potential is, stated as a problem.** Because of 1–3, a lifted family can only be interesting through $\Phi$: the useful question is whether $\Phi(s)\Gamma(s)$ (or a Gamma-modified version obtainable from $B_n$ and derivatives) satisfies a reflection $s\leftrightarrow\tfrac12-s$, or has zeros of its own on a line. If it did, the theta lift above would be a self-reciprocal function of $z$ whose Mellin transform is $\xi(2s)$ times a symmetric factor, i.e. a new theta-type object. If not, every lift is $\xi$ (or $1/\zeta$) times a fixed non-symmetric factor and gives no information on $\rho$ beyond the multiplier one put in. *Status:* Proposition 8.7.6 — theorem (standard Mellin calculus, same branch caveat as Remark 8.1a off the real axis); consequence 2 — proved for the multiplier mechanism, numerical for the census.

**Answer (2026-11-01): the $\Phi$ question is closed, negatively, and no lift of this family is symmetric.** Two independent computations, neither assuming the other.

- *Reflection (direct).* $\Phi(\bar s)=-\overline{\Phi(s)}$ is a theorem (conjugate the defining integral and use $g$ real), verified to $2\cdot10^{-41}$. Hence for $s=\tfrac14+it$ one has $\tfrac12-s=\bar s$, so $|Q|=1$ and $\arg Q=\pi-2\arg\Phi$ hold *identically* on $\operatorname{Re}s=\tfrac14$ — the reflection degenerates into conjugation there and carries no information. Off that line the modulus moves: $\log|Q|=-0.2464$ at $t=0.5$, $-1.2233$ at $t=25$, $-1.1423$ at $t=30$ (at $\operatorname{Re}s=0.1$, negated at $0.4$), a factor $3.40$, and not monotone in $\log t$. The best of five candidate multipliers is off by $192\%$; the worst ($\Gamma(\tfrac12-s)/\Gamma(s)$) by $949\%$. Structurally decisive: $|\arg Q|\le3.0034<\pi$ on the whole grid, i.e. the phase never completes a turn, whereas $\operatorname{Im}\log\Gamma(s)\approx(\tfrac\pi2+\log t)t\sim10^2$ rad already at $t=30$ — no ratio of Gamma functions can supply a rotation that is not there.
- *Reflection (ladder side).* The Stirling ladder of $E$ has $t_k=c_k$, the reciprocal Stirling coefficients, **independent of $s$** (the premise "polynomial in $s$" is false). Under $s\mapsto\tfrac12-s$ the zeta arguments $3/2+k-s$ map to the mirror lattice $1+k+s$; the three lattices $3/2-s+\mathbb Z$, $1+s+\mathbb Z$, $s-\tfrac12+\mathbb Z$ coincide mod $1$ only at $s=\tfrac14+\tfrac12\mathbb Z$, so there is no term-by-term identification and no functional equation. The obstruction is the $k=0$ term, i.e. the offset $\tfrac12$ between $3/2$ and $1$. Measured $E(\tfrac12-s)/E(s)=0.173,0.591,1.000,1.693,5.766$ at $s=0.1,\dots,0.4$; a $(2,2)$ rational fit misses held-out points by $2\cdot10^{-4}$–$7\cdot10^{-4}$, so the ratio is not elementary.

Together with the invariance of $\Phi$ (consequence 1), this says: **every** lift in this family is $\xi(2s)$ (or $1/\zeta$) times the same fixed non-symmetric factor. Consequence 3 already showed the zeros of $\xi(2s)$ sit entirely in that multiplier; the computation below shows $\Phi$ contributes none of its own, so there is nothing for the reflection to act on.

- *No zeros of $\Phi$, hence of $E$* (they coincide on $\operatorname{Re}s>0$, where both are holomorphic and $\Gamma$ is nonzero) in $\Omega'=\{0.02\le\operatorname{Re}s\le0.4,\ 0\le\operatorname{Im}s\le60\}$: winding numbers $0.000000$ on all six rectangles, maximum argument step $1.267<\pi$, and $\min|E|\ge0.1286$ (deepest point $E(0.4+14.111874i)=0.12805853-0.01144383i$). On the line $\operatorname{Re}s=\tfrac14$, $0\le t\le50$: $\min|E|=0.155055$ at $t=14.100$, all eleven local minima $>0.247$ except that one, so $|E(\tfrac14+it)|\ge0.1551$ — the line is not a critical line for $\Phi$. At the ten zeta zeros, $|E(\rho_k/2)|\in[0.227,0.571]$ while $|\Phi(\rho_k/2)|$ runs from $1.07\cdot10^5$ to $1.21\cdot10^{17}$; $\Phi(\rho/2)\neq0$.

*On the dip near $\gamma_1$ — an observation, and why it is not a relation.* On **every** scanned line the smallest value of $|E|$ sits near $t\approx14.1$, which is within $0.04$ of $\gamma_1=14.134725$. It is not a zero and not a near-zero of a shifted object: the refined location is $t=14.08313,\,14.08984,\,14.09624,\,14.10155,\,14.10656,\,14.11187$ at $\operatorname{Re}s=0.02,\dots,0.4$ respectively, i.e. it *migrates with $\sigma$* and at $\operatorname{Re}s=\tfrac14$ lies $0.0332$ from $\gamma_1$ — about $10^{7}$ times the refinement resolution, so measurably not at $\gamma_1$. That is the behaviour of a saddle of $|E|$, not of a zero, and the winding certificate confirms there is none nearby. Recorded because the coincidence invites a reading that the numbers do not support.

*Caveat, stated as such.* This is a finite computation on a finite rectangle, not an analytic zero-free region: it excludes zeros only in the region scanned, with $|E|\ge0.13$ there. The nonexistence of a reflection is not a finite check at all — that part rests on the theorem $\Phi(\bar s)=-\overline{\Phi(s)}$ and on the lattice argument, with the numbers as confirmation.

*Evidence: `Thrash/report_phi_symmetry.md` (`numerics/ch08_phi_0525_2026-11-01.py`), `Thrash/report_phi_zeros.md` (`ch08_phi_zeros_2026-11-01.py`), `Thrash/report_phi_ladder.md` (`ch08_phi_ladder_2026-11-01.py`).*

***Addendum 2026-11-13 (independent re-derivation, sharper; the same negative) — `numerics/ch07_Phi_symmetry.py`,
`numerics/ch13_Phi_symmetry_2026-11-13.py`.*** An independent pass re-confirms the negative and pins the obstruction.
**(i) Sharp factorization** (`[twierdzenie]`): $Q(s)=\Phi(s)/\Phi(\tfrac12-s)=\tfrac{\Gamma(\tfrac12-s)}{\Gamma(s)}\cdot D(s)$ with
$D(s)=E(s)/E(\tfrac12-s)$ — the **meromorphic** non-elementary content lives in $D(s)$; this is the cleanest statement of "$\Phi$ is
$\Gamma$-weighted only". **(ii) PSLQ negative** (`[numeryka]`, dps 40→45, basis $\{1,\sigma,\log2,\log\pi\}$, $\sigma$ irrational):
$0/4$ authentic relations — all returned vectors have coefficients $\sim10^8$ that change under the precision lift (the classical
garbage signature). **(iii) Why $\log u$ blocks it** (`[twierdzenie]`): in $\Phi=\int_0^\infty F(x(u),s)\,du$ with
$x(u)=1+u+\log u$, the substitution $u\mapsto1/u$ is vacuous ($v=1/u$ merely renames $T(s)=\Phi(s)$, and $x(u)\pm x(1/u)$ are
non-constant), and $x$ is **non-homogeneous** ($x(\lambda u)-x(u)=(\lambda-1)u+\log\lambda$ depends on $u$): the three terms
$1,u,\log u$ scale inconsistently ($1\to1$, $u\to\lambda u$, $\log u\to\log u+\log\lambda$), so **no** change of variable realizes
$s\leftrightarrow\tfrac12-s$. This is *the same* blocker as the closed form (the $\log$ under a shifted power). The one residual
`[otwarte]` is an elementary multiplier with $\log\sigma$ under $\Gamma$ (e.g. $\Gamma(c\sigma+d)$, $c\ne\pm1$) — ruled out only
numerically here.

---

## 8.8 Status of Theorem 8.4.1: the leading term is beyond all orders

Theorem 8.4.1 bundles three statements of very different strength:

1. an **identity**: $\mathcal F$ equals the $m=1$ Laplace-type integral plus an explicit remainder;
2. a **local computation**: the saddle value of that integral;
3. a **uniform estimate**: the remainder is $o(1)$ relative to the saddle term, uniformly in a sector.

(1) is elementary (§8.8.2), (2) is calculus once (1) is granted, and (3) is the only gap — now reduced to the cited Lemma B and its verified hypotheses (§8.8.4, §8.8.7). The structural fact below explains why no purely algebraic route can produce the leading term at all.

**Theorem 8.8.1 (flatness: the two blocks cancel to all orders).** For $|\arg z|\le\frac\pi2-\varepsilon$,
$$
F_H(z)=\frac{\pi^2}{\sqrt{2z}}\bigl(1+O(z^{-1})\bigr),
\qquad
\int_0^\infty f_z(x)\,dx=\frac{\pi^2}{\sqrt{2z}}\bigl(1+O(z^{-1})\bigr).
$$
Consequently $\mathcal F=\mathcal F_H-\int_0^\infty f_z$ has a **vanishing** power asymptotic: $\mathcal F(z)=O(z^{-N})$ for every $N$ (Proposition 8.2.6), i.e. every coefficient $c_k$ in an expansion $\mathcal F\sim\sum_kc_kz^{-k}$ is zero.

*Proof.* Rotate the contour of $\int_1^\infty$ (resp. $\int_0^\infty$) onto the ray $\arg x=\arg z$, which lies in $\operatorname{Re}x>0$ because $|\arg z|\le\frac\pi2-\varepsilon$; on the closing arc $|f_z|\lesssim|x|^{-3/2}$. Put $x=zy$ and use Stirling's formula in the uniform form
$$
\frac{x^{x-1}e^{-x}}{\Gamma(x+1)}=(2\pi)^{-1/2}x^{-3/2}\bigl(1+O(x^{-1})\bigr),
\qquad |\arg x|\le\tfrac\pi2+\delta,\ |x|\ge2 .
$$
Then
$$
\int_1^\infty f_z=\pi^2(2\pi)^{-1/2}z^{-1/2}\Bigl(\int_0^\infty y^{-3/2}e^{-1/y}dy\Bigr)(1+O(z^{-1}))
=\frac{\pi^2}{\sqrt{2z}}\bigl(1+O(z^{-1})\bigr),
$$
since $\int_0^\infty y^{-3/2}e^{-1/y}dy=\Gamma(\tfrac12)=\sqrt\pi$ and $(2\pi)^{-1/2}\sqrt\pi=2^{-1/2}$. The sum differs from this integral by the Euler–Maclaurin defect, which is $O(z^{-N})$ by Proposition 8.2.6. The second identity is the same computation on $(0,\infty)$, and $\mathcal F=F_H-\int_0^\infty f_z$ by Theorem 8.2.1. $\square$

Note the sector: for $|\arg z|\to\pi$ the sum is instead dominated by $n=1$, $F_H\sim\pi^2e^{-z-1}$, so the two power laws above hold only in $|\arg z|<\frac\pi2$ (where both integrals converge).

**Corollary 8.8.2 (what cannot work).** Any derivation of the large-$z$ behaviour of $\mathcal F$ from (a) finitely many Stirling terms, (b) residues of the Mellin transform $\pi^2\Gamma(s)E(s)$ at its poles (Proposition 8.7.1), or (c) term-by-term asymptotics of the $m$-series in powers of $1/z$, must return $0$ as its leading term. In particular the residue expansion $M_2=-2\operatorname{Im}\sum_mT_m$ is **not** usable termwise: the answer is not a residue at all.

**Remark 8.8.3 (why the Mellin continuation is structurally blind).** The Mellin transform of one exponential branch $e^{-a\sqrt z}$ is $2a^{-2s}\Gamma(2s)$, which is *entire*; its poles lie at $s=-k/2$ and produce the Taylor series at $0$, not the behaviour at $\infty$. Reading off $\mathcal F\sim\sqrt2\pi^2z^{-1/2}e^{-2\sqrt{\pi z}}\cos2\sqrt{\pi z}$ from $\pi^2\Gamma(s)E(s)$ therefore requires bounding the **growth** of the continued $E(s)$ as $|\operatorname{Im}s|\to\infty$ (a $\Gamma(2s)$-type rate), which is the saddle point in disguise. Continuing $E(s)$ is necessary for the double pole at $s=0$ (that is, for $\pi^2\log z$), but it can never produce the leading term. This is the precise sense in which the exponential term is a trans-series, not an asymptotic-series, object.

### 8.8.4 The obstruction, isolated

Two lemmas, both standard, close the proof. The second is the only one still quoted rather than proved; §8.8.7 restates it in its final form, verifies its hypotheses, and fixes two errors in the version printed here before 2026-10-27.

**Lemma A (uniform Stirling).** For $|\arg x|\le\frac\pi2+\delta$, $|x|\ge2$,
$$\Bigl|\frac{x^{x-1}e^{-x}}{\Gamma(x+1)}-(2\pi)^{-1/2}x^{-3/2}\Bigl(1-\frac1{12x}\Bigr)\Bigr|\le C_\delta|x|^{-7/2}.$$

**Lemma B (fixed saddle plus endpoint term, uniform in a sector).** There is an absolute constant $C$ such that, for $|\arg z|\le\frac\pi4$ and $|z|\ge8\pi$, with $T_1^{\rm asy}=-\dfrac{i\pi^2}{\sqrt{2z}}e^{2\sqrt{\pi z}(-1+i)}$,
$$
\bigl|\,T_1(z)-T_1^{\rm asy}\bigr|\le C\Bigl(|z|^{-1/2}\bigl|T_1^{\rm asy}\bigr|+e^{-\operatorname{Re}z}\Bigr),
\qquad
|T_m(z)|\le C|z|^{-1/2}e^{-2\operatorname{Re}\sqrt{\pi m z}}\quad(m\ge2).
$$
This is Olver, *Asymptotics and Special Functions*, Ch. 4 §7; Wong, *Asymptotic Approximations of Integrals*, Ch. II §4; Bleistein–Handelsman, Ch. 6, plus the standard estimate for a finite endpoint of the path. After the substitution $x=s\sqrt{z/(2\pi)}$ the saddle is at the $z$-independent point $s_1=e^{i\pi/4}$, so no moving-saddle theory is involved. Lemma B is *not* a formality in this problem, and §8.8.7 discharges the three points that were left open here:

- **The contour.** The deformation must stay in $\operatorname{Re}x>0$, where $x^{x-1}$ is single-valued, and must avoid the branch point at $x=0$. For $z>0$ this is proved: the descent branch of $\operatorname{Im}\varphi_m$ through $x_m$ lies entirely in the open first quadrant, in the strip $0<\operatorname{Re}x<\sqrt{mz/\pi}$, and both ends are exponentially negligible after truncation (Lemmas B3, B4). For complex $z$ it is **also proved** (Lemma B3′, added 2026-10-31): the rescaled level curve is $z$-independent and gives $\operatorname{Re}x\ge c_1\lvert x\rvert$, $c_1=0.0444610\ldots$, uniformly for $|\arg z|\le\frac\pi4$; the $0.05$-grid scan that stood here is superseded, and it was in fact *marginally unsafe* in the version of Lemma B4 printed before that date (see the correction after Lemma B3′).
- **The cot.** The old worry — that on the *lower* branch of the level curve $\operatorname{Im}x<0$, where $\sum_me^{2\pi imx}$ diverges and one must keep $\cot\pi x$ — does not arise in the $T_m$ route: the $m$-series is used only on the fixed half-line $\operatorname{Im}x>0$, and each $T_m$ is then deformed separately, so only $f_ze^{2\pi imx}$ appears on a deformed contour (Lemma B1). Where the $\cot$ form is used instead, Lemma B2 supplies the bound $|\cot\pi x+i\operatorname{sgn}\eta|\le2.6e^{-2\pi|\eta|}$.
- **The constant.** It is an algebraic identity, not bookkeeping: $A_m=\pi^2/\sqrt{2z}$ *exactly*, for every $m\ge1$ and every $z$ with $|\arg z|<\pi$ (Proposition B5), because the phase of $x_m^{-3/2}$ and the phase of the descent direction cancel identically. In particular the two branches of the level curve do not "sum to a cosine" through an unknown constant: the $m=1$ integral is a single complex number whose imaginary part is already the cosine.

**Status of Theorem 8.4.1.** The exponential rate $-2\sqrt{\pi z}$, the phase $2\sqrt{\pi z}$ and the amplitude $\sqrt2\pi^2$ are now proved, the last symbolically (Proposition B5) and confirmed to $25$ digits in the Wolfram check of §8.8.7. What remains quoted is Lemma B itself — a textbook fixed-saddle estimate with verified hypotheses — together with the $x{=}1$ terminal term $f_z(1)E(z)$, $E(z)=\tfrac{i}{z}+\tfrac{2\pi-i\gamma}{z^{2}}+\cdots$ (a *function* of $z$, not a constant; the earlier "$\alpha\approx0.027+0.020i$" is just $E(z)$ at $|z|=25$, $\arg z=\pi/4$ — closed as [Problem 9.3](09_LogF_Analytic_Structure.md), which also notes the term is an artefact of the $x{=}1$ split and is absorbed by the flat-at-zero form of §9.3.6). On the real axis with $z>4\pi$ the endpoint is smaller than the saddle and the boxed statement is uniform; in the sector it is not, and the *two-term* form is the correct one. The *quantitative* use — the bound $\eta\le0.03$ at moderate $z$ in $(H_\sigma)$ — stays numerical (Table 8.8.5).

**Numerical Result 8.8.5 (uniform check, envelope-relative).** With $L(z)=\sqrt2\pi^2z^{-1/2}e^{-2\sqrt{\pi z}}\cos2\sqrt{\pi z}$ and $\mathrm{env}(z)=\sqrt2\pi^2|z|^{-1/2}e^{-2\operatorname{Re}\sqrt{\pi z}}$, the quantity $r=|F-L|/\mathrm{env}$ (computed at 30 digits, `numerics/ch07_uniform_check.wl`) is

| $z$ | $|z|$ | $\arg z/\pi$ | $r$ | $r\sqrt{|z|}$ |
|---|---|---|---|---|
| $10$ | $10$ | $0$ | $0.0224$ | $0.071$ |
| $25$ | $25$ | $0$ | $0.0126$ | $0.063$ |
| $50$ | $50$ | $0$ | $0.0204$ | $0.144$ |
| $10+5i$ | $11.2$ | $0.148$ | $0.0189$ | $0.063$ |
| $10+10i$ | $14.1$ | $0.250$ | $0.0299$ | $0.112$ |
| $25+25i$ | $35.4$ | $0.250$ | $0.0147$ | $0.088$ |
| $5+15i$ | $15.8$ | $0.416$ | $0.181$ | $0.720$ |
| $10-5i$ | $11.2$ | $-0.148$ | $0.0189$ | $0.063$ |

So $r=O(|z|^{-1/2})$ with a constant of order $0.1$ for $|\arg z|\le\frac\pi4$, i.e. the remainder in Theorem 8.4.1 is $O(z^{-1}e^{-2\sqrt{\pi z}})$, one power better than the boxed $O(z^{-1/2})$ would require.

**Remark 8.8.6 (Stokes lines are $\arg z=\pm\frac\pi2$).** The envelope $\mathrm{env}$ decays **iff** $\operatorname{Re}\sqrt{\pi z}>|\operatorname{Im}\sqrt{\pi z}|$, i.e. iff $\operatorname{Re}z>0$. So the two-term approximation is a statement about the right half-plane only, and the imaginary axis is a Stokes line:

- on the axis, $|F(iy)|=2.67,\ 4.14,\ 2.68$ at $y=5,10,20$, against $\mathrm{env}=6.24,\ 4.41,\ 3.12$ — same scale, but the factor $\cos w$ of the model is absent (it would give $|A\cos w|\approx5.6\times10^3$ at $y=10$);
- for $\operatorname{Re}z<0$, $|F|=558,\ 7.99\times10^4,\ 1.76\times10^9$ at $-5+i,\ -10+5i,\ -20+10i$, i.e. growth $\approx e^{0.95|z|}$, consistent with $F_H\sim\pi^2e^{-z-1}$ dominating there.

### 8.8.7 Lemma B, closed: the contour, the cot, and the constant

§8.8.4 listed three things to verify. Two of them are not gaps at all once $M_2$ is written through the $T_m$: the $m$-series is used only on the fixed half-line $\operatorname{Im}x>0$, and each $T_m$ is then deformed separately, so $\cot\pi x$ never appears on a deformed contour (B1). The third — the constant — is an algebraic identity, not an estimate (B5). What survives is one textbook fixed-saddle Laplace estimate plus the standard endpoint contribution (Lemma B at the end), whose *hypotheses* are B3 and B4 and whose *constant* is B5. The old Lemma B contained two errors: its remainder was one power too strong, and its constant was real where it must be $-i\pi^2/\sqrt2$; the numerics adds a third, structural one — the endpoint term $\alpha f_z(1)$ that B4 produces and the old statement dropped. A fourth was found on 2026-10-29 and is the most damaging: Lemma B1 claimed *absolute* convergence of the $m$-series, which fails logarithmically, and with it the estimate $\sum_{m\ge2}|T_m|=O(e^{-2\sqrt{2\pi z}})$. The harmonic tails cancel only in $\operatorname{Im}$, i.e. after pairing (Lemma B1(iii)); the tail $m\ge2$ is then the endpoint term spread over the harmonic scale, of size $e^{-\operatorname{Re}z}$, not $e^{-2\sqrt{\pi z}}$.

Throughout, $z\ne0$, $\varphi_m(x)=-z/x+2\pi imx$, its saddle $x_m=\sqrt{z/(2\pi m)}\,e^{i\pi/4}$, and
$$
a(x)=\frac{\pi^2}{\sqrt{2\pi}}x^{-3/2},\qquad
\alpha_m=\frac{\pi-\arg\varphi_m''(x_m)}{2},\qquad
A_m=a(x_m)\,e^{i\alpha_m}\sqrt{\frac{2\pi}{|\varphi_m''(x_m)|}} .
$$
Recall $\varphi_m(x_m)=2\sqrt{\pi mz}(-1+i)$ and $\varphi_m''(x_m)=-2z/x_m^3$. Also $T_m(z)=\int_0^\infty f_z(1+iy)e^{-2\pi my}dy$ and $T_m=-i\int_1^{1+i\infty}f_ze^{2\pi imx}dx$ (§8.3.1).

**Lemma B1 (the $m$-series is never continued off $\operatorname{Im}x>0$; theorem, convergence statement corrected 2026-10-29).** For $y>0$ one has $(e^{2\pi y}-1)^{-1}=\sum_{m\ge1}e^{-2\pi my}$. The identity
$$
M_2(z)=-2\operatorname{Im}\sum_{m\ge1}T_m(z)
$$
is an identity between integrals *on the half-line* $\{x=1+iy,\ y>0\}$. Each $T_m$ may then be deformed on its own; on the deformed contour only $f_z e^{2\pi imx}$ is integrated. In particular the worry recorded in §8.8.4 — that on the lower branch of the level curve one must replace $\sum_me^{2\pi imx}$ by the bound for $|(e^{2\pi ix}-1)^{-1}|$ — cannot arise in this route: it is an artefact of deforming the $\cot$-form integral of Theorem 8.3.2 instead of the $T_m$.

*Three statements have to be separated, and the pre-2026-10-29 text conflated them.*

**(i) Endpoint term of $T_m$ (theorem).** Integration by parts in $T_m=-i\int_1^{1+i\infty}f_ze^{2\pi imx}dx$ gives
$$
T_m(z)=\frac{f_z(1)}{2\pi m}+O\bigl(m^{-2}\bigr),\qquad f_z(1)=\pi^2e^{-1-z},
\qquad\text{so}\quad m\,T_m\to\frac{f_z(1)}{2\pi}.
$$
Measured at $z=20$ ($25$ digits, substitution $y=u/(2\pi m)$): $mT_m-f_z(1)/2\pi=(-2.3\cdot10^{-13}+1.76\cdot10^{-11}i)$ at $m=200$, i.e.
$=3.5\cdot10^{-9}i\,m^{-1}$, so the $m^{-1}$ term is **real** and the $m^{-2}$ correction carries the imaginary part.

**(ii) The absolute-convergence claim is false (errata E1, confirmed).** By Tonelli,
$\sum_{m}\int_0^\infty|f_z(1+iy)|e^{-2\pi my}dy=\int_0^\infty|f_z(1+iy)|(e^{2\pi y}-1)^{-1}dy$, and since $f_z(1)\ne0$ the integrand is $\sim|f_z(1)|/(2\pi y)$ at $y=0$: the integral diverges logarithmically, and by (i) $|T_m|\asymp|f_z(1)|/(2\pi m)$, so $\sum_m|T_m|$ diverges harmonically. The previous proof ("$\sum_me^{-2\pi my}$ is dominated by the $m=1$ term") was therefore invalid, and every later use of $\sum_{m\ge2}|T_m|$ had to be replaced.

**(iii) What does converge, and the form valid for all $z$ (theorem).** The harmonic tails cancel *identically*, because
$f_z(1-iy)=\overline{f_{\bar z}(1+iy)}$ — the reality of $f$ on the real axis combined with the conjugation symmetry
$f_z(\bar x)=\overline{f_{\bar z}(x)}$. Hence
$$
\boxed{\;M_2(z)=i\sum_{m\ge1}\bigl[T_m(z)-\overline{T_m(\bar z)}\bigr]\;}
$$
for every $z$ in the cut plane, and this series converges **absolutely** ($O(m^{-2})$: the $1/m$ terms cancel exactly since $f_z(1)=\overline{f_{\bar z}(1)}$). For real $z$ it collapses to the printed form $-2\operatorname{Im}\sum_mT_m$, whose convergence is then *conditional* in the real part and absolute in the imaginary part ($\operatorname{Im}T_m=O(m^{-2})$ by (i)). The printed form must not be used off the real axis: at $z=20e^{i\pi/4}$ it returns a **real** value $70$ times too small, while (iii) agrees with the Bose sum to $9\cdot10^{-8}$ (route T6, `numerics/route_m2_sector.py`).

*Proof of* (iii). The first identity is Theorem 8.3.2's $M_2$ in the form $i\int_0^\infty[f_z(1+iy)-f_z(1-iy)](e^{2\pi y}-1)^{-1}dy$, extended to the cut plane from $z>0$ by analytic continuation (both sides are locally bounded there, the only singularity being the cut itself). For the interchange, the $M$-th partial sum is $\int_0^\infty[f_z(1+iy)-f_z(1-iy)]\sum_{m\le M}e^{-2\pi my}dy$, and
$\bigl|f_z(1+iy)-f_z(1-iy)\bigr|\sum_{m\le M}e^{-2\pi my}\le C\min(y,1)\cdot(2\pi y)^{-1}\cdot 2=O(1)$ near $y=0$ (the bracket vanishes linearly), integrable at $\infty$ by Lemma A; dominated convergence applies. $\square$

**Lemma B2 (cot versus Fourier; theorem, recorded because the literature route uses it).** For $x=\xi+i\eta$ with $\eta\ne0$,
$$
\cot\pi x+i\operatorname{sgn}\eta=\frac{2i}{1-e^{-2\pi i x\operatorname{sgn}\eta}},\qquad
\bigl|\cot\pi x+i\operatorname{sgn}\eta\bigr|\le\frac{2}{1-e^{-2\pi|\eta|}}\le 2.6\,e^{-2\pi|\eta|}\quad(|\eta|\ge\tfrac14).
$$

*Proof.* $\cot\pi x+i=i\frac{e^{i\pi x}+e^{-i\pi x}+e^{i\pi x}-e^{-i\pi x}}{e^{i\pi x}-e^{-i\pi x}}=\frac{2ie^{i\pi x}}{e^{i\pi x}-e^{-i\pi x}}$; multiply by $e^{-i\pi x}$ and replace $x$ by $-x$ for $\eta<0$. $\square$

Numerically (script Part 2, 30 digits) the ratio $\bigl|\cot\pi x+i\operatorname{sgn}\eta\bigr|/e^{-2\pi|\eta|}$ equals $2.52,\ 2.09,\ 2.0037,\ 2.0000070$ at $|\eta|=\tfrac14,\tfrac12,1,2$, uniformly for $\xi\in[0.1,4]$ — so the constant $2.6$ is attained only near $|\eta|=\tfrac14$ and the bound is essentially $2e^{-2\pi|\eta|}$.

**Lemma B3 (the descent branch stays in the open first quadrant; theorem for $z>0$).** Let $z>0$, $m\ge1$, and let $\mathcal C_m$ be the level curve $\operatorname{Im}\varphi_m=\operatorname{Im}\varphi_m(x_m)=2\sqrt{\pi mz}$. Then every $x\in\mathcal C_m$ with $\operatorname{Re}x\le0$ or $\operatorname{Im}x\le0$ satisfies
$$
\operatorname{Re}\varphi_m(x)\ \ge\ -\sqrt{\pi mz}\ >\ -2\sqrt{\pi mz}=\operatorname{Re}\varphi_m(x_m).
$$
Consequently the descent branch through $x_m$ (the branch on which $\operatorname{Re}\varphi_m$ decreases) lies in the open first quadrant, in fact in the strip $0<\operatorname{Re}x<\sqrt{mz/\pi}$, and on it $\operatorname{Re}x\to\sqrt{mz/\pi}$, $\operatorname{Re}\varphi_m\sim-2\pi\operatorname{Im}x$ as $\operatorname{Im}x\to+\infty$.

*Proof.* Put $\rho^2=\xi^2+\eta^2$ and $c_m=2\sqrt{\pi mz}$. The two equations are
$$
\operatorname{Im}\varphi_m=\frac{z\eta}{\rho^2}+2\pi\xi=c_m,
\qquad
\operatorname{Re}\varphi_m=-\frac{z\xi}{\rho^2}-2\pi\eta .
$$
(a) If $\eta<0$, then $2\pi\xi=c_m-\frac{z\eta}{\rho^2}>c_m$, i.e. $\xi>c_m/(2\pi)=\sqrt{mz/\pi}$, and $\operatorname{Re}\varphi_m\ge-\frac{z}{\xi}>-\sqrt{\pi mz}$.
(b) If $\xi<0$, write $A:=c_m+2\pi|\xi|\ge c_m$; then $\frac{z\eta}{\xi^2+\eta^2}=A$, so $\eta$ solves $A\eta^2-z\eta+A\xi^2=0$ and in either root $\eta\le z/A\le z/c_m=\frac12\sqrt{mz/\pi}\le\frac12\sqrt{z/\pi}$. Hence $\operatorname{Re}\varphi_m\ge-2\pi\eta\ge-2\pi z/c_m=-\sqrt{\pi mz}$ (the term $\frac{z|\xi|}{\rho^2}$ is positive).
(c) For $\operatorname{Im}x\to+\infty$ on $\mathcal C_m$ one has $\frac{z\eta}{\rho^2}\to0$, hence $2\pi\xi\to c_m$. By (b), $\xi>0$ on $\mathcal C_m$. $\square$

So for $z>0$ the *whole* descent path is safe: $x^{x-1}$ is single-valued there (no branch point, no cut), and the exponential $e^{2\pi imx}$ decays along it. The *other* branch of $\mathcal C_m$ (the one through the crossing point $i\sqrt{mz/\pi}$ of the imaginary axis) is the ascent branch, and it is precisely the piece where $\operatorname{Re}\varphi_m>-\sqrt{\pi mz}$ — that is the branch on which the $\cot$-form route would need the lower half-plane.

For complex $z$ the geometry of the *level curve* is the same: in the variable $s=x\sqrt{2\pi/z}$ the phase is $\varphi_m=u\,p_m(s)$ with $u=\sqrt{2\pi z}$, $p_m(s)=-\frac{1}{ms}+is$, and the level curve of $\operatorname{Im}p_m$ through the saddle is independent of $z$; only the half-plane condition $\operatorname{Re}x>0$ depends on $z$, through $e^{i\arg z/2}$. What was a $0.05$ grid scan (Numerical Result B6, third table: $\operatorname{Re}x\ge-2\times10^{-4}$) is now a theorem.

**Lemma B3′ (sector form of the descent branch; theorem, added 2026-10-31).** Let $|\arg z|\le\frac\pi4$ and $m=1$; the case $m\ge2$ reduces to it by the identity $\sqrt m\,p_m(s/\sqrt m)=p_1(s)$. Let $\mathcal C=\{\operatorname{Im}p_1=\sqrt2\}$ be the level curve through $s_1=e^{i\pi/4}$. Then $\mathcal C$ is the $z$-independent curve
$$
\xi+\frac{\eta}{\xi^{2}+\eta^{2}}=\sqrt2,
\qquad\text{polar form:}\quad
r_\pm(\varphi)=\frac{1\pm\lvert\cos\varphi-\sin\varphi\rvert}{\sqrt2\,\cos\varphi},
$$
the descent branch being $r_-$ on $(0,\frac\pi4]$ and $r_+$ on $[\frac\pi4,\frac\pi2)$. Since $x=\rho s$ with $\rho=\sqrt{z/(2\pi)}$ and $\arg\rho=\frac12\arg z\in[-\frac\pi8,\frac\pi8]$, the requirement $\operatorname{Re}x>0$ reads $\arg s<\frac\pi2-\arg\rho$, worst at $\arg z=\frac\pi4$, i.e. $\arg s<\frac{3\pi}{8}$. Put $w:=-\operatorname{Re}p_1=\frac{\cos\varphi}{r}+r\sin\varphi$ and let $\Lambda$ be the truncation level, $\operatorname{Re}p_1\ge-\sqrt2-\Lambda$. Then $w$ is monotone on each branch (and $p_1'\neq0$ on $\mathcal C$), so the retained arc is the single interval $\{w\le\sqrt2+\Lambda\}$, and
$$
\operatorname{Re}x>0\ \text{on the truncated branch}\iff
\Lambda<\Lambda_{\max}:=w_+\!\left(\tfrac{3\pi}{8}\right)-\sqrt2
=2+2\sin\tfrac\pi8-\sqrt2=1.3511533023570844946\ldots
$$
For $\Lambda\le1$ — note $\sqrt2+1=\tan\frac{3\pi}{8}$ — the stronger bound
$$
\operatorname{Re}x\ \ge\ \varkappa_1\lvert x\rvert,\qquad
\varkappa_1=\cos\bigl(\varphi_{\max}+\tfrac\pi8\bigr)=0.044461002082376917\ldots,\qquad
\varphi_{\max}=64.9517321959\ldots^\circ
$$
holds uniformly for $\lvert\arg z\rvert\le\frac\pi4$, where $w_+(\varphi_{\max})=\sqrt2+1$. Off the arc, $\operatorname{Re}\varphi_1\le-\Lambda\operatorname{Re}u$, so the tails keep their exponential decay. *Numerical certificate:* $\lvert\operatorname{Im}p_1-\sqrt2\rvert\le2\cdot10^{-31}$ on the polar form; $w_+(3\pi/8)$ equals $2+2\sin(\pi/8)$ to $8\cdot10^{-31}$; the interval-arithmetic margin at $\Lambda=1$ is $0.3511533023570844946\ldots>0$; and the deformed path reproduces $T_1$ to $2.0\cdot10^{-22}$ relative ($2.1\cdot10^{-29}$ absolute) at $z=20e^{i\pi/4}$, $50e^{i\pi/4}$, $100e^{i\pi/6}$, $25e^{-i\pi/4}$ and $100$. *Evidence: `numerics/lemmaB3_sector_2026-10-31.py`, `numerics/verify_lemmaB3_geometry_2026-10-31.py`, `Thrash/report_lemmaB3_sector_2026-10-31.md`.*

*Correction to Lemma B4 in the sector.* The truncation printed there, $\operatorname{Im}x\le Y_0=2\sqrt{z/\pi}$, is **marginally unsafe** for complex $z$: in the rescaled variable it is $\operatorname{Im}s\le2\sqrt2$, which cuts $\mathcal C$ at $\varphi=68.6136\ldots^\circ>\frac{3\pi}{8}$, i.e. at $\Lambda_{\rm B4}=1.5342613\ldots>\Lambda_{\max}$, *beyond* the point where $\operatorname{Re}x$ changes sign at $\arg z=\frac\pi4$. That is precisely the $-2\cdot10^{-4}$ excursion that the old grid scan detected. The correct hypothesis is the $z$-independent one, $\operatorname{Re}p_1\ge-\sqrt2-\Lambda$ with $\Lambda\le1$, under which the deformation stays in $\{\operatorname{Re}x\ge\varkappa_1\lvert x\rvert\}$ and the discarded pieces remain $O(z^{-N}e^{-2\sqrt{\pi mz}})$. For $z>0$ nothing changes and Lemma B4 stands as printed. The sector statement is still restricted by the endpoint term discussed after Lemma B.

**Lemma B4 (both ends of the path are negligible; theorem).** Let $z>0$, $m\ge1$, and let $\mathcal C_m^{\rm tr}$ be $\mathcal C_m$ truncated at $|x|\ge\rho_0(m):=\tfrac14\sqrt{z/(\pi m)}$ and $\operatorname{Im}x\le Y_0:=2\sqrt{z/\pi}$. Write $x=\rho e^{i\vartheta}$.
(i) On the descent branch of $\mathcal C_m$ one has $\vartheta\in(0,\frac\pi4]$ and $\sin\vartheta\le c_m\rho/z=2\sqrt{\pi m/z}\,\rho$; hence for $\rho\le\rho_0(m)$ we get $\vartheta\le\frac\pi6$ and $\operatorname{Re}\varphi_m\le-\frac{\sqrt3}{2}\frac{z}{\rho}\le-2\sqrt3\,\sqrt{\pi mz}$.
(ii) For $\operatorname{Im}x\ge Y_0$ we have $\operatorname{Re}\varphi_m\le-2\pi Y_0=-4\sqrt{\pi z}$.
Hence the two discarded pieces are $O\bigl(z\,e^{-2\sqrt3\sqrt{\pi mz}}\bigr)$ and $O\bigl(z^{-1/4}e^{-4\sqrt{\pi z}}\bigr)$, both $o\bigl(|z|^{-N}e^{-2\sqrt{\pi mz}}\bigr)$ for every $N$. The connector on the real axis from $x=1$ to the foot of the path is $O(e^{-\operatorname{Re}z})$: $\bigl|\int_0^1f_ze^{2\pi ix}dx\bigr|\le\frac{\pi^2}{\sqrt{2\pi}}\max_{0<x\le1}\bigl(x^{-3/2}e^{-z/x}\bigr)=\frac{\pi^2}{\sqrt{2\pi}}e^{-z}$ for $z\ge\frac32$ — a term of the same size as $R_0$, and therefore *not* negligible in the sector (see below).

*Proof.* (i) The level condition reads $\frac{z\sin\vartheta}{\rho}+2\pi\rho\cos\vartheta=c_m$, so $z\sin\vartheta\le c_m\rho$ and $\vartheta\le\frac\pi6$ once $c_m\rho/z\le\frac12$, which is exactly $\rho\le\rho_0(m)$; $\vartheta\le\frac\pi4$ because the branch leaves the saddle monotonically towards the real axis. Then $\operatorname{Re}\varphi_m=-\frac{z\cos\vartheta}{\rho}-2\pi\rho\sin\vartheta\le-\frac{z\cos\vartheta}{\rho}$ and $\cos\vartheta\ge\frac{\sqrt3}{2}$; at $\rho=\rho_0(m)$, $z/\rho=4\sqrt{\pi mz}$. (ii) By Lemma B3, $\operatorname{Re}x\ge0$ on the descent branch, so $\operatorname{Re}\varphi_m=-\frac{z\operatorname{Re}x}{|x|^2}-2\pi\operatorname{Im}x\le-2\pi\operatorname{Im}x$; the truncated tail is estimated by $\int|f_z|\le C\int_{Y_0}^\infty y^{-3/2}dy\cdot e^{-4\sqrt{\pi z}}$. The connector: $x^{-3/2}e^{-z/x}$ is increasing on $(0,1]$ for $z\ge\frac32$, and $e^{2\pi ix}$ has modulus $1$ there. $\square$

**Proposition B5 (the constant is exact; theorem).** For every $z$ with $|\arg z|<\pi$ and every $m\ge1$,
$$
A_m=a(x_m)e^{i\alpha_m}\sqrt{\frac{2\pi}{|\varphi_m''(x_m)|}}=\frac{\pi^2}{\sqrt{2z}}
\qquad(\text{principal branch}),\qquad A_m\ \text{independent of }m .
$$

*Proof.* $|\varphi_m''(x_m)|=\frac{2|z|}{|x_m|^3}=2^{5/2}\pi^{3/2}|z|^{-1/2}m^{3/2}$ and $|x_m|=2^{-1/2}\pi^{-1/2}|z|^{1/2}m^{-1/2}$, so $|a(x_m)|=\pi^{9/4}2^{1/4}|z|^{-3/4}m^{3/4}$ and $\sqrt{2\pi/|\varphi_m''|}=2^{-3/4}\pi^{-1/4}|z|^{1/4}m^{-3/4}$; the product is $\pi^2|z|^{-1/2}2^{-1/2}m^0$. Phases: $\arg x_m^{-3/2}=-\frac32\bigl(\frac\pi4+\frac{\arg z}{2}\bigr)$, $\arg\varphi_m''=\frac\pi4-\frac{\arg z}{2}$, hence $\alpha_m=\frac{3\pi}{8}+\frac{\arg z}{4}$ and $\arg a(x_m)+\alpha_m=-\frac{\arg z}{2}$. $\square$

In the fixed-saddle variable $s=x\sqrt{2\pi/z}$ the same statement is the identity $g(s_1)e^{i\alpha}=1$ with $g(s)=s^{-3/2}$, $s_1=e^{i\pi/4}$, $p(s)=-1/s+is$, $p''(s_1)=2e^{i\pi/4}$: the phase of the amplitude and the phase of the descent direction cancel *exactly*, which is why no $\sqrt{1\pm i}$ survives in $A_m$. Consequently
$$
T_1(z)\sim-i\,A_1\,e^{\varphi_1(x_1)}=-\frac{i\pi^2}{\sqrt{2z}}\,e^{2\sqrt{\pi z}(-1+i)},
\qquad
-2\operatorname{Im}T_1\sim\frac{\sqrt2\,\pi^2}{\sqrt z}e^{-2\sqrt{\pi z}}\cos\bigl(2\sqrt{\pi z}\bigr).
$$
The factor $-i$ is *not* part of $A_1$: it is the Jacobian of $dx=i\,dy$ in $T_1=-i\int_1^{1+i\infty}$. Mixing the two conventions is exactly how a spurious real constant $\pi^2/\sqrt2$ (and hence $\sin$ instead of $\cos$) is produced; see the console check below.

**Wolfram console check (paste as is).**
```mathematica
a[x_] := Pi^2/Sqrt[2 Pi] x^(-3/2);
phi[z_][x_] := -z/x + 2 Pi I x;
x1[z_] := Sqrt[z/(2 Pi)] Exp[I Pi/4];
phi2[z_] = D[phi[z][x], {x, 2}] /. x -> x1[z];
Amp[z_] := a[x1[z]] Exp[I (Pi - Arg[phi2[z]])/2] Sqrt[2 Pi/Abs[phi2[z]]];
Simplify[Amp[r], r > 0]                                    (* Pi^2/(Sqrt[2] Sqrt[r]) *)
Table[N[Amp[z]/(Pi^2/Sqrt[2 z]), 25], {z, {10, 3 + 4 I, 5 + 15 I}}]   (* all 1.000... *)
Simplify[phi[z][x1[z]] - 2 Sqrt[Pi z] (-1 + I)]            (* 0 *)
```
Result (script `numerics/ch07_lemmaB_amplitude.wl`, Part 1): $\arg\varphi''(x_1)=\pi/4$, $\alpha=3\pi/8$, $\mathrm{Amp}(r)=\pi^2/\sqrt{2r}$ symbolically, and the ratio to $\pi^2/\sqrt{2z}$ is $1$ to $25$ digits at $z=10,\ 50,\ 200,\ 3+4i,\ 10\pm5i,\ 5+15i,\ 40-20i$.

**Lemma B (final form: a fixed saddle plus an endpoint term, both standard).** There is an absolute constant $C$ such that, for $|\arg z|\le\frac\pi4$, $|z|\ge8\pi$,
$$
\Bigl|\,T_1(z)+\frac{i\pi^2}{\sqrt{2z}}e^{2\sqrt{\pi z}(-1+i)}\Bigr|
\le C\Bigl(|z|^{-1/2}\,\bigl|T_1^{\rm asy}\bigr|+e^{-\operatorname{Re}z}\Bigr),
\qquad
|T_m(z)|\le C\,\frac{|f_z(1)|}{m}+C'|z|^{-1/2}e^{-2\operatorname{Re}\sqrt{\pi m z}}\quad(m\ge2),
$$
with $T_1^{\rm asy}=-\frac{i\pi^2}{\sqrt{2z}}e^{2\sqrt{\pi z}(-1+i)}$. The second term in the $m\ge2$ bound is the endpoint contribution of $x=1$ (Lemma B1(i)); *both* terms are needed, because the saddle term alone is **false**: at $z=20$, $|T_{80}|=1.49\times10^{-11}$ while $|z|^{-1/2}e^{-2\sqrt{\pi\cdot80\cdot20}}=5.9\times10^{-63}$, a discrepancy of $52$ orders of magnitude. The endpoint term is *not* optional even for $m=1$: it is of the same order as $R_0$, so in the sector it may dominate the saddle. Concretely, $|T_1^{\rm asy}|\propto e^{-2(\operatorname{Re}w+\operatorname{Im}w)}$, $|f_z(1)|=\pi^2e^{-1-\operatorname{Re}z}$, and the saddle is the larger of the two iff
$$
2\bigl(\operatorname{Re}\sqrt{\pi z}+\operatorname{Im}\sqrt{\pi z}\bigr)\ <\ \operatorname{Re}z
\qquad\Longleftrightarrow\qquad
2\sqrt{2\pi r}\,\cos\Bigl(\frac{\theta}{2}-\frac{\pi}{4}\Bigr)\ <\ r\cos\theta\quad(z=re^{i\theta}),
$$
which for real $z$ reads $z>4\pi$ ($=12.57$) and at $\theta=\frac\pi4$ reads $r>16\pi=50.3$. The printed hypothesis is
$|z|\ge8\pi$: it is Stirling's $\lvert x_1\rvert\ge2$ that sets it (see Lemma A), and it dominates both the endpoint
criterion $z>4\pi$ and the absorption step of Theorem 8.4.7.4 (where $\operatorname{Re}z-\operatorname{Re}w\ge
\frac12\log r-0.2593$, the subtraction being the corrected form of the false "$\ge\frac12\log r$ for $r\ge22$").

*Status.* The saddle part is the standard Laplace/steepest-descent estimate for $\int g(s)e^{up(s)}ds$ with a **fixed** saddle and large parameter $u=\sqrt{2\pi z}$: Olver, *Asymptotics and Special Functions*, Ch. 4 §7; Wong, *Asymptotic Approximations of Integrals*, Ch. II §4; Bleistein–Handelsman, Ch. 6. After the substitution $x=s\sqrt{z/(2\pi)}$ there is no moving saddle. The hypotheses are Lemma B3 (path in $\operatorname{Re}x>0$, decay at both ends), Lemma B4 (truncation and connector — note that B4 is exactly what produces the second term), Proposition B5 (the constant), and Lemma A (Stirling with $|x|\ge|z|^{1/2}2^{-1/2}\pi^{-1/2}\ge2$ for $|z|\ge8\pi$). The endpoint term is the standard contribution of a finite endpoint of the integration path; its coefficient is measured in Numerical Result B6 as $\alpha\approx0.027+0.020i$ with $T_1-T_1^{\rm asy}=\alpha\,f_z(1)$.

Two corrections with respect to the statement in §8.8.4: the remainder is $C|z|^{-1/2}|T_1^{\rm asy}|$, not $Cz^{-3/2}$ (the relative error of the saddle term is $O(|z|^{-1/2})$, not $O(|z|^{-1})$), and the constant is $-i\pi^2/\sqrt2$ when written in the form $C_1z^{-1/2}e^{\varphi_1}$.

**Numerical Result B6 (the remainder, measured).** Script `numerics/ch07_T1_robust.wl`: two independent quadratures — finite-interval `"DoubleExponential"` and `"GlobalAdaptive"` with panels split at the peak $y\approx\sqrt{|z|/(2\pi)}$. They agree to $10^{-22}$–$10^{-26}$ for $|z|\le60$; at $z=200$ only to $3\times10^{-5}$ (the adaptive method is the weaker one there, and that is still $10^{3}$ times below the $1.5\%$ effect being measured).

*Real axis (the law of Lemma B).* With $T_1^{\rm asy}=-\frac{i\pi^2}{\sqrt{2z}}e^{2\sqrt{\pi z}(-1+i)}$,

| $z$ | $T_1/T_1^{\rm asy}$ | $\dfrac{|T_1-T_1^{\rm asy}|\sqrt{|z|}}{|T_1^{\rm asy}|}$ |
|---|---|---|
| $14$ | $0.92837+0.09003i$ | $0.430$ |
| $25$ | $0.96865+0.02822i$ | $0.2109$ |
| $50$ | $0.97823+0.02032i$ | $0.2106$ |
| $200$ | $0.98934+0.01032i$ | $0.2098$ |
| $25+10i$ | $0.97261+0.03240i$ | $0.2202$ |
| $25-10i$ | $0.96564+0.02091i$ | $0.2087$ |

The last column is constant to $5\%$ over a factor $8$ in $|z|$ and is invariant under $i\to-i$: the remainder is $0.21\,|z|^{-1/2}|T_1^{\rm asy}|=1.5\,|z|^{-1}e^{-2\sqrt{\pi z}}$ on the real axis, i.e. exactly the rate of Lemma B with $C\approx1.5$. The row $z=14$ sits at the crossover $e^{-z}\sim e^{-2\sqrt{\pi z}}$ and is inflated by the endpoint term, as the criterion $z>4\pi$ predicts.

*Sector (the endpoint term takes over).* At $|z|=25$, writing $T_1-T_1^{\rm asy}=\alpha\,f_z(1)$ with $f_z(1)=\pi^2e^{-1-z}$:

| $\arg z/\pi$ | $|T_1^{\rm asy}|$ | $|f_z(1)|$ | $|T_1-T_1^{\rm asy}|$ | $\alpha=(T_1-T_1^{\rm asy})/f_z(1)$ |
|---|---|---|---|---|
| $0.10$ | $2.18\times10^{-9}$ | $1.71\times10^{-10}$ | $8.7\times10^{-11}$ | not resolved (saddle remainder dominates) |
| $0.15$ | $7.29\times10^{-10}$ | $7.69\times10^{-10}$ | $4.7\times10^{-11}$ | $0.060+0.015i$ |
| $0.20$ | $2.79\times10^{-10}$ | $5.97\times10^{-9}$ | $2.2\times10^{-10}$ | $0.025+0.026i$ |
| $0.25$ | $1.22\times10^{-10}$ | $7.63\times10^{-8}$ | $2.6\times10^{-9}$ | $0.027+0.020i$ |
| $0.30$ | $6.19\times10^{-11}$ | $1.51\times10^{-6}$ | $5.0\times10^{-8}$ | $0.029+0.016i$ |

For $\arg z\ge0.2\pi$ the difference is *purely* the endpoint term, with a stable coefficient $\alpha\approx0.027+0.020i$, while the saddle term has already dropped below $|f_z(1)|$ — the criterion $2(\operatorname{Re}w+\operatorname{Im}w)<\operatorname{Re}z$ above. This is why the "uniform in $\arg z$" reading of Lemma B must be the two-term one: a bound of the form $C|z|^{-1}e^{-2\operatorname{Re}\sqrt{\pi z}}$ alone is *false* by 5 orders of magnitude at $z=25e^{i\pi/4}$.

*Geometry of the descent branch (third check; superseded).* The level curve $\operatorname{Im}\varphi_1=\operatorname{Im}\varphi_1(x_1)$ extracted on a $0.05$ grid, keeping the part with $\operatorname{Re}\varphi_1\le\operatorname{Re}\varphi_1(x_1)$, has $\min\operatorname{Re}x=-1.6\times10^{-4}$ and $\min\operatorname{Im}x=-0.05$ at $z=25e^{\pm i\pi/8}$ and $z=25e^{i\pi/4}$ — i.e. it touches the axes at the resolution of the scan. **This is now a theorem, not a scan:** Lemma B3′ proves $\operatorname{Re}x\ge c_1\lvert x\rvert$ with $c_1=0.0444610\ldots$ for $\lvert\arg z\rvert\le\frac\pi4$, and the $-1.6\cdot10^{-4}$ is understood as the orbit of the old (unsafe) truncation level $\Lambda_{\rm B4}=1.5343>\Lambda_{\max}=1.3512$.

**Theorem 8.4.1′ (reassembled; theorem modulo the cited Lemma B).** *(The prime marks this as a reassembled restatement of Theorem 8.4.1 — the same conclusion with the corrected derivation — not a distinct numbered theorem.)* For real $z\ge8\pi$,
$$
\mathcal F(z)=\frac{\sqrt2\,\pi^2}{\sqrt z}\,e^{-2\sqrt{\pi z}}\Bigl[\cos\bigl(2\sqrt{\pi z}\bigr)+O\bigl(z^{-1/2}\bigr)\Bigr],
$$
because $\mathcal F=R_0+R_1+M_2$ (Theorem 8.3.2), $M_2=-2\operatorname{Im}\sum_mT_m$ (Lemma B1), the $m=1$ term gives the boxed expression with relative error $O(|z|^{-1/2})$ and an endpoint contribution of the same order as $R_0$ (Lemma B), and the tail $m\ge2$ is estimated by Lemma B1(i): $\operatorname{Im}T_m$ has no $1/m$ term ($f_z(1)$ is real for real $z$), so
$$
\Bigl|\sum_{m\ge2}\operatorname{Im}T_m\Bigr|\le C\sum_{m\ge2}m^{-2}=O(e^{-\operatorname{Re}z}),
$$
while $R_0+R_1=O(e^{-z})$. Both are $o(|z|^{-1}e^{-2\sqrt{\pi z}})$ exactly when $z>4\pi$ — the endpoint tail is the *same size* as $R_0$ (measured $\sum_{m=2}^{60}\operatorname{Im}T_m=1.535\times10^{-9}=0.745\,e^{-z}$ at $z=20$), so the threshold $4\pi$ is what makes it negligible, not a saddle estimate. The earlier step "$\sum_{m\ge2}|T_m|\le2|T_2|=O(|z|^{-1/2}e^{-2\sqrt{2\pi z}})$" was **false** (Lemma B1(ii),(E3)): it used absolute convergence, which fails. The $O(z^{-1/2})$ in the bracket is an $O(z^{-1})$ *after* multiplication by the prefactor, which is why the envelope-relative ratio in Numerical Result 8.8.5 behaves like $0.1\,|z|^{-1/2}$.

**What this changes downstream, and what it does not.** $(H_\sigma)$ of Theorem 8.9.3 needs $\eta\to0$ uniformly in $\arg z$ along the corners of $R_n$. Lemma B now supplies the analytic input on the real axis (where the endpoint term is negligible for $z>4\pi$), and it shows that in the sector the statement must be two-term: the saddle estimate alone fails by orders of magnitude at $|z|=25$, $\arg z=\frac\pi4$ (Numerical Result B6). Moreover the passage from $T_m$ to $\mathcal F$ used $M_2=-2\operatorname{Im}\sum_mT_m$, which to be valid in the sector must be written in the paired form of Lemma B1(iii), $M_2=i\sum_m[T_m(z)-\overline{T_m(\bar z)}]$ — a theorem for every $z$ in the cut plane, so **item (b) of §8.11 is closed** (the continuation of the identity $M_2$ into the sector; measured to $9\cdot10^{-8}$ at $z=20e^{i\pi/4}$). So the honest status is unchanged in kind: Theorem 8.9.3 and Corollary 8.4.2 remain *conditional on $(H_\sigma)$*, the real-axis half of which is now proved, while the sector half is measured ($\eta\le0.03$ for $|z|\ge10$ in Table 8.8.5) and has a clear mechanism (two terms, with the crossover computed above). What is definitely still missing is (a) of §8.11, the constant in the fixed-saddle estimate, and — after the 2026-10-29 falsification — any hope of $(H_\sigma)$ up to $\sigma=\pi/2$: the zeros of $\mathcal F$ accumulate there (§8.4).

---

## 8.9 Zeros: what is proved, what is conditional

### 8.9.1 The model in the square-root variable

The map $w=2\sqrt{\pi z}$ is a biholomorphism from the slit plane $\Omega$ onto $\{\operatorname{Re}w>0\}$, with $z=w^2/(4\pi)$. Since $z^{-1/2}e^{-2\sqrt{\pi z}}=(2\sqrt\pi/w)e^{-w}$,
$$
L(z)=\frac{2\sqrt2\,\pi^{5/2}}{w}e^{-w}\cos w=:A(w)\cos w,
\qquad A(w)=\frac{2\sqrt2\,\pi^{5/2}}{w}e^{-w}\neq0 .
$$
Hence the model zeros are precisely $w_n=\bigl(n+\frac12\bigr)\pi$, i.e. $z_n^0=\frac\pi4\bigl(n+\frac12\bigr)^2$, and $L$ has no other zeros in $\operatorname{Re}w>0$.

**Lemma 8.9.2 (geometry of $\cos$ on rectangles).** For $w=u+iv$,
$$|\cos w|^2=\cos^2u+\sinh^2v .$$
Let $R_n=\{n\pi\le u\le(n+1)\pi,\ |v|\le\sigma\}$ with $0<\sigma<\pi$. Then $|\cos w|\ge\sinh\sigma$ on $\partial R_n$, with equality only at $u=(n+\frac12)\pi$, $v=\pm\sigma$, and $|\cos w|=\cosh v\ge1$ on the vertical sides. Moreover $\cos$ has exactly one zero in $R_n$, simple.

### 8.9.2 The reduction

**Theorem 8.9.3 (zeros in a parabolic neighbourhood; conditional on one estimate).** Fix $0<\sigma\le\pi/4$ and suppose that for some $\eta<\sinh\sigma$ and some $w_0$,
$$
\textbf{(H}_\sigma\textbf{)}\qquad
|\mathcal F(z(w))-A(w)\cos w|\le\eta\,|A(w)|,
\qquad \operatorname{Re}w\ge w_0,\quad |\operatorname{Im}w|\le\sigma .
$$
Then for every $n\ge n_0:=w_0/\pi$ the rectangle $R_n$ contains exactly one zero of $\mathcal F$; that zero is real and simple. Consequently all zeros of $\mathcal F$ with
$$
|\operatorname{Im}\sqrt{\pi z}|\le\tfrac\sigma2,\qquad \operatorname{Re}\sqrt{\pi z}\ge\tfrac{w_0}2
$$
are the numbers $z_n$, one per interval, and $|\operatorname{Im}z|\lesssim\frac{\sigma}{\pi}\sqrt{\pi\operatorname{Re}z}$ (a parabola). If in addition $\eta=\eta(w)\to0$ as $|w|\to\infty$ with $\eta(w)=O(1/|w|)$, then $w_n=(n+\frac12)\pi+O(n^{-1})$, hence $z_n=\frac\pi4(n+\frac12)^2+O(1)$ and $\Delta^2z_n=\frac\pi2+O(n^{-1})$.

*Proof.* $\mathcal F$ is holomorphic on the simply connected region $\{R_n\}$ (it lies in $\Omega$), and $A\cos w$ is holomorphic and nonzero on $\partial R_n$. On $\partial R_n$, by Lemma 8.9.2 and $(H_\sigma)$,
$$|\mathcal F-A\cos w|\le\eta|A|<\sinh\sigma\,|A|\le|A|\,|\cos w|=|A\cos w| .$$
Rouché gives exactly one zero of $\mathcal F$ in $R_n$ counting multiplicity. To see that it is real, let $\delta=\eta$ and evaluate on the real axis: for $u=(n+\frac12)\pi\pm\delta$,
$$\mathcal F(u)=A(u)\cos u\bigl(1+O(\eta)\bigr),\qquad \cos\bigl((n+\tfrac12)\pi\pm\delta\bigr)=\mp(-1)^n\sin\delta,$$
with $A(u)>0$ real, so $\mathcal F$ has opposite signs at the two points; by the intermediate value theorem $R_n$ contains a real zero, and by uniqueness it is *the* zero. Simplicity: $\mathcal F'(u)\approx-A(u)\sin u\neq0$ near the zero. $\square$

**Remark 8.9.4 (the hypothesis is not circular, and what is proved versus measured).** $(H_\sigma)$ is a uniform version of Theorem 8.4.1: one needs $|\mathcal F-L|\le\eta|A|$ with $\eta$ independent of $n$ on the rectangle $R_n$, whose corners have $|\arg z|\approx2\sigma/(n\pi)$. Three separate pieces are involved, and their status differs:
1. *Real axis*: Lemma B of §8.8.7 gives $|\mathcal F-L|=O(z^{-1/2}|L|)$ with an absolute (non-explicit) constant, so $\eta\to0$ along $\mathbb R_{>0}$ — proved, and measured as $1.5\,z^{-1}e^{-2\sqrt{\pi z}}$ (Numerical Result B6).
2. *Sector*: the same saddle estimate holds, but the endpoint term $\alpha f_z(1)$, $\alpha\approx0.027+0.020i$, must be carried, and it dominates the saddle for $|z|<50$ at $\arg z=\frac\pi4$ (§8.8.7). Since the corners of $R_n$ have $|\arg z|\to0$, the crossover radius shrinks as $n$ grows; an explicit $n_0(\sigma)$ would need the constant in Lemma B and the crossover computed there.
3. *The reduction itself*: passing from $T_m$ to $\mathcal F$ uses $M_2=-2\operatorname{Im}\sum_mT_m$, derived for real $z$ (§8.3.1); its continuation into the sector is not established.

What the numerics adds is the quantitative half: $r=|\mathcal F-L|/\mathrm{env}$ (Table 8.8.5) is $\le0.03$ already for $|z|\ge10$ in $|\arg z|\le\frac\pi4$, comfortably below $\sinh\sigma$ for $\sigma\le\frac\pi4$ — a factor-30 margin. For $\sigma$ close to $\frac\pi2$ the hypothesis certainly fails in its naive form ($r=2.9$ at $z=10i$), and Remark 8.8.6 explains why (the imaginary axis is a Stokes line).

### 8.9.3 The left half-plane needs no asymptotics

**Theorem 8.9.5 (no zeros for $\operatorname{Re}z\le-2$, elementary).** Let $R=-\operatorname{Re}z\ge0$ and $u=e^{R/2}$. Then
$$
|\mathcal F_H(z)|\ge\pi^2\Bigl(e^{R-1}-(1-e^{-1})e^{R/2}\Bigr)
=\pi^2\,e^{R/2-1}\bigl(u-(e-1)\bigr),
$$
which is positive **iff** $R>2\log(e-1)=1.08265\ldots$, and equals $\pi^2$ exactly at $R=2$. Moreover
$$
|\mathcal F_K(z)|\le C\bigl(1+\log(1+|z|)\bigr)|z|^{-1/4}
\quad(\operatorname{Re}z\le0),
$$
where $C$ is absolute. Hence $\mathcal F$ has **no zeros in $\{\operatorname{Re}z\le-2,\ |z|\ge Z_0\}$** for a computable $Z_0$, uniformly in $\operatorname{Im}z$; and in the sector $|\arg z-\pi|\ge\delta$ the stronger bound $|\mathcal F_K(z)|\le C_\delta|z|^{-1/2}$ holds, so no zeros occur there for $\operatorname{Re}z\le-2$ at any $|z|$.

*Proof.* By Proposition 8.2.2, $F_H(z)=\pi^2\sum_{n\ge1}a_ne^{-z/n}$ with $a_n=n^{n-1}e^{-n}/n!>0$, so $a_1=e^{-1}$ and $\sum_{n\ge1}a_n=1$, i.e. $\sum_{n\ge2}a_n=1-e^{-1}$. For $R=-\operatorname{Re}z$ each term has modulus $a_ne^{R/n}$, and $1/n\le\frac12$ for $n\ge2$:
$$|\mathcal F_H(z)|\ge\pi^2\Bigl(a_1e^{R}-\sum_{n\ge2}a_ne^{R/n}\Bigr)\ge\pi^2\Bigl(e^{R-1}-(1-e^{-1})e^{R/2}\Bigr)=\frac{\pi^2}{e}\,u\bigl(u-(e-1)\bigr).$$
At $R=2$, $u=e$ and the bracket is $e-(e-1)=1$, so the bound is $\pi^2$. (The constant $a_1=e^{-1}$ is essential: the naive $a_1=1$ would give $e^{R}-e^{R/2}>0$ for every $R>0$ and would hide the threshold $R>2\log(e-1)$.)
For $\mathcal F_K$ use $|K_0(w)|\le\int_0^\infty e^{-\operatorname{Re}(w)\cosh u}du=K_0(\operatorname{Re}w)$ when $\operatorname{Re}w\ge0$, together with the uniform bound
$$|K_0(w)|\le C\bigl(1+|\log|w||\bigr)\bigl(1+|w|\bigr)^{-1/2},\qquad \operatorname{Re}w\ge0,$$
which combines $K_0\sim\sqrt{\pi/2w}\,e^{-w}$ for large $|w|$, $K_0(r)\le C(1+|\log r|)$ for $0<r\le1$, and $J_0^2+Y_0^2\le C/(1+y)$ on the imaginary axis. Here $w=2\sqrt{zG_e(t)}$ and $\operatorname{Re}w=2\cos(\tfrac12\arg z)\sqrt{|z|G_e}>0$ for every $t$ when $\operatorname{Re}z\le0$, because $\tfrac12\arg z\in(\tfrac\pi4,\tfrac{3\pi}4)$. Put $u(t)=2\sqrt{|z|G_e(t)}$, so $u\approx\sqrt2\pi\sqrt{|z|}\,t$ at $t\approx0$ and $1-t\approx4|z|/u^2$ at $t\approx1$, and $dt/du=1/(\sqrt2\pi\sqrt{|z|})$ resp. $8|z|/u^3$. Then
$$\int_0^1|K_0(2\sqrt{zG_e})|\,dt\le C\int_0^1\frac{1+|\log u(t)|}{\sqrt{1+u(t)}}\,dt=O\bigl(|z|^{-1/4}\log|z|\bigr),$$
the first regime contributing $O(|z|^{-1/2})$, the second $O(|z|^{-1/4}\log|z|)$. Multiplying by $2\pi^2$ gives the claim; the sector version follows from the same formula with $\operatorname{Re}w\ge2\sin(\delta/2)\sqrt{|z|G_e}$, which is $\ge$ an absolute constant times $\sqrt{|z|G_e}$ and removes the $|\log|$. $\square$

At $\operatorname{Re}z=-2$ the lower bound is exactly $\pi^2$, independent of $\operatorname{Im}z$, while the bound for $\mathcal F_K$ tends to $0$ like $|z|^{-1/4}\log|z|$; so $\mathcal F$ has no zero in the half-plane minus a compact set, and there the scan of §8.9.4 decides. The bound is asymptotically sharp: on $\operatorname{Re}z<0$ the $n=1$ term of $F_H$ dominates the whole sum, so the ratio of $|\mathcal F|$ to the bracket tends to $1$ (Numerical Result 8.9.7).

**Remark 8.9.6 (sharp threshold: $0.7017$, and why $0.6948$ is a wall).** The proof above discards the values of $a_n$ for $n\ge2$ beyond $\sum a_n=1-e^{-1}$. Keeping them, i.e. using $g(R)=\sum_{n\ge2}a_ne^{R/n}$ in place of $(1-e^{-1})e^{R/2}$, gives
$$
|\mathcal F_H(z)|\ge\pi^2\bigl(e^{R-1}-g(R)\bigr),\qquad R=-\operatorname{Re}z,
$$
and $g(R)<e^{R-1}$ iff $R>R_*=0.6947872944\ldots$; with the explicit tail bound $\sum_{n>40}a_ne^{R/n}\le e^{R/41}(2\pi)^{-1/2}(2/\sqrt{40}+40^{-3/2})$ the rigorous threshold is $R_*=0.7017012668$ (40 terms), $0.6965379623$ (100), $0.6950062157$ (400). At $R=0.72$: the crude bound $0.90604>e^{R-1}=0.75578$ fails while the exact $g=0.74132$ works. Since $|\sum_{n\ge2}a_ne^{-z/n}|\le g(R)$ is attained term by term, **no estimate that ignores the phases $e^{-i\operatorname{Im}z/n}$ can go below $0.6948$**: $g(0)=1-e^{-1}=0.632>e^{-1}=0.368$. The remaining strip is therefore a genuinely different problem (min modulus of an almost-periodic sum); see [§7.9.6–7.9.7](07_Hankel_Contour.md#796-the-zeta-ladder-the-moments-of-a_n-and-the-sharp-left-threshold). Two exact by-products are recorded there: the ladder $\mathcal F_H=\pi^2\sum_k(-z)^kS_k/k!$ with $S_k\in\mathbb Q$ (Lemma 7.24, Prop. 7.25) and $\mathcal F_K(z)=c\sqrt{\pi/z}\,(1-\frac1{24z}+O(z^{-2}))$ (7.23).

**Numerical Result 8.9.7 (the bound of Theorem 8.9.5, evaluated).** At 28 digits (`numerics/ch07_lefthalf_bound.wl`), with $\mathrm{bound}(R)=\pi^2\bigl(e^{R-1}-(1-e^{-1})e^{R/2}\bigr)$:

| $z$ | $|\mathcal F(z)|$ | $\mathrm{bound}(R)$ | $|\mathcal F_H(z)|$ | $|\mathcal F_K(z)|$ | $|\mathcal F|/\mathrm{bound}$ |
|---|---|---|---|---|---|
| $-2$ | $37.3691$ | $9.86960$ | $36.9926$ | $5.03$ | $3.786$ |
| $-2+i$ | $30.9267$ | $9.86960$ | $34.9575$ | $4.75$ | $3.134$ |
| $-2+3i$ | $23.6750$ | $9.86960$ | $23.2112$ | $3.70$ | $2.399$ |
| $-2+7i$ | $25.1293$ | $9.86960$ | $27.7055$ | $2.59$ | $2.546$ |
| $-3+5i$ | $66.6964$ | $44.9668$ | $64.7168$ | $2.90$ | $1.483$ |
| $-5+10i$ | $545.669$ | $462.858$ | $543.758$ | $2.09$ | $1.179$ |
| $-8$ | $1.09181\times10^{4}$ | $1.04827\times10^{4}$ | $1.09181\times10^{4}$ | $2.48$ | $1.042$ |
| $-15+20i$ | $1.18673\times10^{7}$ | $1.18579\times10^{7}$ | $1.18673\times10^{7}$ | $1.40$ | $1.0008$ |
| $-20+10i$ | $1.76156\times10^{9}$ | $1.76141\times10^{9}$ | $1.76156\times10^{9}$ | $1.48$ | $1.0001$ |

The row $-2$ confirms the threshold numerically: $\mathrm{bound}(2)=\pi^2$ to $24$ digits (the source of the $10^{-24}$ mismatch in the printed value is only the finite-precision evaluation of $e^{R-1}$), and $\mathrm{bound}(1)=-0.4164<0$. Also $a_1=e^{-1}=0.36787944$ as claimed, and $\sum_{n\le1200}a_n=0.976972$ with the expected tail $\sqrt{2/\pi}\,N^{-1/2}=0.0230$. Note that $|\mathcal F_K|$ is only $O(1)$ on this half-plane - the bound $|z|^{-1/4}\log|z|$ is a ceiling, not the size - so the domination comes entirely from $|\mathcal F_H|\to\infty$.

This is the honest status of the second open problem: **the left half-plane is closed unconditionally** (up to a bounded numerical check), and the right half-plane reduces to $(H_\sigma)$.

### 8.9.4 Numerical scan (scale-free)

**Numerical Result 8.9.8.** Put $\rho(z)=|\mathcal F(z)|/\mathrm{env}(z)$; a zero gives $\rho=0$ and a generic point gives $\rho=O(1)$. Computed at 28 digits with a 35-digit control (`numerics/ch07_rho_scan.wl`), so that values equal to $10^{-11}$ inside a cancellation of size $1$ are still resolved.

| region | points | $\min\rho$ | median $\rho$ | $\#\{\rho<10^{-2}\}$ |
|---|---|---|---|---|
| control: $z=z_n$, $n\le5$ | $5$ | $1.0\times10^{-7}$ | — | $5$ |
| control: midpoints between $z_n$ | $3$ | — | $0.92$ | $0$ |
| $\operatorname{Re}z>0,\ \operatorname{Im}z>0$, step $2.5$ | $81$ | $0.1187$ (at $3+20.3i$) | $0.478$ | $0$ |
| $\operatorname{Re}z<0,\ \operatorname{Im}z>0$, step $2.5$ | $72$ | $0.0316$ (at $-2.5+0.3i$) | $20.9$ | $0$ |

The control row calibrates the instrument: at the known zeros $\rho$ drops by 8 orders of magnitude (the residual $10^{-7}$ is just the 7-digit input), while the midpoints sit at $0.9$. On both grids nothing comes within a factor $10^{4}$ of the calibration, and the median is $O(1)$ in the right half-plane. **There is no numerical evidence for a non-real zero**, in agreement with Theorems 8.9.3 and 8.9.5.

*Superseded 2026-10-29.* This scan could not have found one: with step $2.5$ and a zero whose $\lvert\mathcal F\rvert$ decays like $0.1\times$(distance), a grid point shows $\rho<10^{-2}$ only within $0.1$ of a root. The two rows above are a statement about the grid, not about $\mathcal F$. See Conjecture 8.9.9 for the falsification.

**A stronger test (2026-10-27).** The ratio $\rho$ is a pointwise diagnostic; the argument principle counts zeros. On eight rectangles covering $\lvert z\rvert\le60$ and $\operatorname{Re}z\ge-20$ the winding number of $\mathcal F$ equals the number of real zeros inside *exactly* — including the strips $0.4<\lvert\operatorname{Im}z\rvert<8$, where the count is $0$ up to $\operatorname{Re}z=60$. Details, the evaluator and its validation: [§7.9.4](07_Hankel_Contour.md#794-numerical-result-723-argument-principle).

***Correction 2026-10-29 — the strips were the whole story.*** The count is indeed $0$ for $0.4<\lvert\operatorname{Im}z\rvert<8$
and for $10\le\lvert\operatorname{Im}z\rvert\le60$ at $\operatorname{Re}z\le0$, but the band
$\operatorname{Re}z>0$, $8\le\lvert\operatorname{Im}z\rvert\le60$ was **not** covered by any of the rectangles. Completed,
that band has winding $4$ at $[0.05,60]\times[8,60]$ (stable for $n=32\to256$ quadrature nodes), and a seedless
localiser returns exactly four boxes there — the pairs at $2.72+19.6i$, $1.54+32.0i$, $1.27+43.6i$, $2.65+54.6i$.
***Completed 2026-10-30:*** that band is only part of it. The full census of
$0.02\le\operatorname{Re}z\le32$, $1\le\operatorname{Im}z\le320$ — ten rectangles of height $20$ with windings
$1,2,2,2,3,2,3,3,2,3$, each counted on two grids, plus winding $0$ on the outer strip $[32,240]\times[8,208]$ at
$70$ digits, plus five rectangles of height $24$ above $208$ with windings $3,3,3,4,4$ (global winding $15$ on two
grids), plus winding $0$ on $1\le\operatorname{Im}z<8$ and on $[\varepsilon,0.02]\times[4,320]$ — returns
**thirty-eight** pairs, sixteen of them absent from the printed table, four of them inside the
apparent gap ($60.82$, $70.17$, $80.78$, $89.98$), all at $\arg z/\pi=0.456$–$0.499$. The lesson is recorded
because it is the general one: a zero census is only as good as its cover — both in space and in height — and a
$0.1$-wide zero leaves no trace on a $\rho$-grid. A second lesson came with the extension: the census evaluator must be
degree-aware. At $\texttt{maxdegree}=6$ it stops converging above $\operatorname{Im}z\approx215$ (factors
$10^{4}$–$10^{53}$ wrong at $320$), which is why the extension was run at degree $8$.

**Conjecture 8.9.9 (= Conjecture 8.4a) — falsified 2026-10-29.** The statement was: *the zeros of $\mathcal F$ in $\Omega$ are exactly the real $z_n$, all simple.* False: thirty-eight conjugate pairs of non-real zeros exist, table and certification in [§8.4](08_Product_Formula_F.md#84-large-z-asymptotics-zeros-and-the-envelope). They are simple ($\lvert\mathcal F'\rvert=0.014$–$1.58$) and lie at $\arg z/\pi=0.456$–$0.499$, in the sector where the envelope $e^{-2\sqrt{\pi z}}$ stops decaying ($\lvert\arg z\rvert<\pi/4$ is the proved range; $\lvert\arg z\rvert=\pi/2$ is where the saddle degenerates onto the imaginary axis). The replacement is Conjecture 8.4a′ (zero-free sub-sector plus a family accumulating on the imaginary axis), not a stronger version of the old statement.

*Remaining gap, explicitly.* (i) $(H_\sigma)$ with $\sigma=\pi/4$ in the sector. §8.8.7 now proves the real-axis estimate (Lemma B, with an absolute constant) and identifies the two-term structure in the sector — saddle plus endpoint $\alpha f_z(1)$ — but leaves open (a) the constant and hence an explicit $n_0(\sigma)$, and (b) the continuation of $M_2=-2\operatorname{Im}\sum_mT_m$ off the real axis, which is what would carry the estimate from $T_1$ to $\mathcal F$. (ii) The region outside the parabola $|\operatorname{Im}\sqrt{\pi z}|\le\sigma/2$ in $\operatorname{Re}z>0$, where $\mathrm{env}$ *grows* and a domination argument of the type used in Theorem 8.9.5 should apply with $\mathcal F_H$ replaced by the oscillatory dominance of the $n\approx|z|$ terms. (iii) The narrow cone around $(-\infty,0]$ with $|z|>\exp(ce^{R/2})$, where Theorem 8.9.5 only gives a logarithmic bound.

---

## 8.10 Summary

| statement | status |
|---|---|
| $\mathcal F$ holomorphic on $\mathbb C\setminus(-\infty,0]$ (8.1b) | theorem |
| $\mathcal F=F_H+F_K$, two-cut collapse (8.2.1) | theorem; signs by orientation, checked to $10^{-9}$ |
| $F_H=\pi^2\sum a_ne^{-z/n}$, entire (8.2.2) | theorem |
| $\mathcal F=\sum f_z(n)-\int_0^\infty f_z$ (8.2.4) | theorem |
| $\mathcal F=R_0+R_1+M_2$, Abel–Plana (8.3.2) | theorem; checked to $4\times10^{-22}$ |
| $\mathcal F=O(z^{-N})$ (8.2.6) | theorem |
| $F_H$ and $\int_0^\infty f_z$ share the expansion $\pi^2(2z)^{-1/2}(1+c_1/z+\dots)$, so $\mathcal F$ is flat (8.8.1) | theorem |
| $\mathcal F\sim\sqrt2\pi^2z^{-1/2}e^{-2\sqrt{\pi z}}\cos2\sqrt{\pi z}$ (8.4.1) | theorem modulo the cited Lemma B of §8.8.7, for real $z\ge8\pi$ (**corrected 2026-10-31** from $16$: Stirling at the saddle needs $\lvert x_1\rvert\ge2$); rate, phase and amplitude $\pi^2/\sqrt{2z}$ proved symbolically (Prop. B5), remainder measured $1.5\lvert z\rvert^{-1}e^{-2\sqrt{\pi z}}$; in the sector a two-term form (saddle $+$ endpoint) is required |
| $z_n=\frac\pi4(n+\frac12)^2+c+O(1/n)$, $\Delta^2z_n\to\frac\pi2$ (8.4.2) | conditional on $(H_\sigma)$ of 8.9.3 — real-axis half proved (Lemma B), sector half measured; $c=-0.0831$ numerically |
| no zeros of $\mathcal F$ with $\operatorname{Re}z\le-2$ (8.9.5) | theorem, elementary; bound $\pi^2 e^{R/2-1}(e^{R/2}-e+1)$, sharp as $\lvert z\rvert\to\infty$ |
| the same for $\operatorname{Re}z\le-0.7017$ (Remark 8.9.6, Cor. 7.26) | theorem, same proof with the exact $g(R)=\sum_{n\ge2}a_ne^{R/n}$; threshold $R_*=0.6947872944$ ideally, $0.7017012668$ rigorously (40-term tail). **$0.6948$ is a wall for every phases-free estimate**, since $g(0)=1-e^{-1}>e^{-1}$ |
| all zeros in the parabola $\lvert\operatorname{Im}\sqrt{\pi z}\rvert\le\pi/8$ are the real $z_n$ (8.9.3) | conditional on $(H_\sigma)$; two-term structure identified (endpoint vs saddle), constant and $n_0$ open |
| no non-real zeros at all (8.9.9) | **FALSE — falsified 2026-10-29**: thirty-eight conjugate pairs at $\arg z/\pi=0.456$–$0.499$ (§8.4). The ten rectangles of Numerical Result 7.23 do not cover $\operatorname{Re}z>0$, $8\le\lvert\operatorname{Im}z\rvert\le60$; completed, the band has winding $4$, and the full census of $1\le\operatorname{Im}z\le320$ has winding $38$ (ten rectangles plus five, two grids each, plus $0$ on the outer strip and below $8$). What survives: $\operatorname{Re}z\le-0.7017$ (Cor. 7.26), Prop. 7.21 for $\widetilde{\mathcal F}$ in the far field $r\ge R(\delta)\approx89$, Thm 8.4.1 in $\lvert\arg z\rvert<\pi/4$ |
| $\mathcal F=\pi^2\log z+c_0+o(1)$ (8.5) | theorem; $c_0=\pi^2(1+2\gamma)=21.2633849\ldots$, **conditional** on the integral identity $\int_0^1\log G_e=0$, which is numerical ($1.1\cdot10^{-23}$) only |
| Hadamard product of $F_H$ (8.6.2) | theorem |
| product over $z_n$ for $\mathcal F$ (8.4a) | **withdrawn** (8.4a false, 2026-10-29); the real zeros alone do not generate $\mathcal F$, and $\mathcal F$ is not entire |
| Weierstrass product for $\mathcal F$ on the slit plane (8.6.11) | **theorem, unconditional since 2026-11-01**: genus $1$; the convergence $\sum\lvert\zeta_k\rvert^{-2}<\infty$ is Proposition 8.6.13, proved from $\lvert\mathcal F\rvert\le e^{C(1+\lvert z\rvert)}$ (Lemma 8.6.12) and Jensen on the disc via $\xi\mapsto a((1+\xi)/(1-\xi))^2$, giving $N(R)=O(R^{3/2})$; genus $0$ is impossible, since the zeros sit against the imaginary axis at height $\approx\lvert z\rvert$ with a measured density $0.1218$ per unit (38 pairs in $1\le\operatorname{Im}z\le320$), so $\sum\lvert\zeta_k\rvert^{-1}$ diverges like $\sum1/k$; $e^{h}=\mathcal F/P$ is holomorphic and zero-free, $h$ is **not affine** (8.4.6). What stays open is $h$ itself, not the product: its asymptotic constant needs the counting function (§8.11 items 11–12) |
| $h$ affine, i.e. $\mathcal F=z^{1/2}e^{az+b}\prod(1-z/\zeta_k)e^{z/\zeta_k}$ | **false** (8.4.6): $z^{1/2}\mathcal F$ is not entire, all four one-sided limits at $0$ are $0$, and $e^{h}=\mathcal F/P=\pi^2\operatorname{Log}z+c_0+O(z\log^2z)$, i.e. $h=\log\log z+\log\pi^2+O(1/\operatorname{Log}z)$ at $0$ (corrected 2026-10-31) and $h=-2\sqrt{\pi z}-(\sigma_1+\rho\pi)z+o(z)$ at $\infty$ (**corrected 2026-10-31**: $\rho\pi=0.3826$ is not cancelled, §8.11 item 11) |
| order and type of $\mathcal F$ (8.4.6.1) | theorem (sketch): $\operatorname{ord}=1$, type $1$, indicator $\max(0,-\cos\theta)$, attained at $\arg z=\pi$ where $\mathcal F(-R)=\pi^2e^{R-1}(1+O(e^{-R/2}))$ |
| Hadamard sum rules $\sigma_m(a)=\sum_k(\zeta_k-a)^{-m}$ (8.4.5) | theorem for entire $F$ of genus 1, **hypothesis** for $\mathcal F$; measured deficit $3.3\%$, $12.9\%$, $3.1\%$ of $\sigma_2$ at $a=2,3,6$, of shape $(-1)^mca^{-m}$ with $c\approx-0.78$ — consistent with a cut term (**conjecture**), not with a missing shell of zeros |
| $A(z)R(u)$ asymptotics (8.4b) | void — its hypothesis 8.4a is false |
| Mellin transform and Möbius lift (8.7.1) | theorem, independently verified to $3\cdot10^{-6}$ in $0<\operatorname{Re}s<\frac12$; its **inversion** is unavailable (illegal $\sum_n\leftrightarrow\oint$, §8.11 item 9) |
| Cauchy representation of $\operatorname{Log}\mathcal F$ on a disc (8.4.7.1) | theorem; residuals $1.1\cdot10^{-10}$ ($D(5,3.5)$, $m=2$) and $1.5\cdot10^{-15}$ ($D(4,1.5)$, $m=1$); winding recovered as $2.000000000$, $1.000000000$ |
| $\operatorname{Log}\mathcal F=\log A+\log\cos w+D$, $\lvert D\rvert=0.25,0.45,0.10,0.039,0.039$ (8.4.7.3) | numerical ($dps=40$); the corrected statement is **theorem (sketch)** in 8.4.7.4–8.4.7.5 and 8.4.7.7: $\lvert\rho\rvert\le C_1z^{-1/2}$ with $\lvert c_1\rvert=\sqrt{2\pi}/12$ asymptotic and $C_1\approx0.23$ as a bound at $\lvert z\rvert\ge8\pi$, $D=O_\delta(z^{-1/2})$ off the ladder, $D=B_n+O(z^{-1/2})$ near $c_n$ — **no analytic gap remains** ((G2) closed 2026-10-31 by Lemma B3′, $\varkappa_1=0.0444610$) |
| defect law $\rho\sqrt z=-\frac{\sqrt\pi}{12}(\sin w+\cos w)+\frac1{\sqrt z}\bigl[\frac{\pi}{144}\sin w-\frac1{24}\cos w\bigr]+O(z^{-1})$ (8.4.7.13) | **theorem (sketch)**, 8.4.7.7: the constants are **equal**, $a=b=-\sqrt\pi/12=-0.1477045$; asymptotic constant $\lvert c_1\rvert=\sqrt{2\pi}/12=0.2088857$, bound constant $C_1\approx0.23$ for $z\ge8\pi$; the older fitted pair $(-0.14382,-0.15336)$ of (8.4.7.10) is the least-squares *projection* of the true law onto $\{\sin w,\cos w\}$ over $20\le z\le90$ (numerical, $6.4\cdot10^{-4}$/$3.4\cdot10^{-4}$; zero phase drifts $2.309\to2.334$ against $3\pi/4$); the law predicts $\rho\sqrt z$ at $z=200$–$2000$ to $1.5\cdot10^{-4}$ with no adjusted parameter |
| rate of the defect: $z^{-1/2}$ or $z^{-1/4}$ | numerical: $z^{-1/2}$ **survives** ($\max\lvert\rho\rvert\sqrt z=0.20925$ over $20\le z\le2000$, attained at $z=500$); $z^{-1/4}$ excluded by $24\times$ on the real axis and $78\times$ in the sector. Method: the $F_H+F_K$ evaluator is a **dead end** at $z\ge100$ (absolute floor $2.2\cdot10^{-18}$), the Abel–Plana route $R_0+R_1+M_2$ reaches $z=2000$ at $dps=96$ |
| $h'=\mathcal F'/\mathcal F-\sum_k[1/(z-\zeta_k)+1/\zeta_k]\to-(\sigma_1+\rho\pi)$, $\sigma_1+\rho\pi=1.66\ldots$ (8.9 item 11) | numerical, **theorem (sketch)** for the shift; $\sigma_1$ alone **refuted numerically** (residual against $-\rho\pi-\sqrt\pi/\sqrt z$ within $\pm6\cdot10^{-3}$ for $z\ge640$, implied $\rho=0.121$–$0.124$); **Liouville on $\Omega$ is unavailable** (negative result) |

## 8.11 Open problems

1. **Remainder in Theorem 8.4.1 — one quoted lemma left, its hypotheses proved.** §8.8 proves the flatness of $\mathcal F$ (Theorem 8.8.1), separates identity, saddle value and uniformity, and §8.8.7 closes the three specific verifications that were outstanding: (i) the contour truncation in $\operatorname{Re}x>0$ avoiding the branch point $x=0$ — Lemma B3 (descent branch in $0<\operatorname{Re}x<\sqrt{mz/\pi}$ for $z>0$) plus Lemma B4 (truncation and connector); (ii) the lower branch of the level curve and the $\cot$ — *dissolved*, because the $m$-series is used only on the fixed half-line $\operatorname{Im}x>0$ and each $T_m$ is deformed separately (Lemma B1), no $\cot\pi x$ ever appearing on a deformed contour; (iii) the constant — proved, not bookkept: $A_m=\pi^2/\sqrt{2z}$ exactly for every $m$, with the phases of the amplitude and of the descent direction cancelling identically (Proposition B5), and the extra $-i$ identified as the Jacobian of $dx=i\,dy$. What remains is (a) the textbook fixed-saddle Laplace estimate itself (Olver Ch. 4 §7; Wong Ch. II §4; Bleistein–Handelsman Ch. 6), quoted with an absolute but *non-explicit* constant — numerically $C\approx1.5$ (Numerical Result B6); (b) the endpoint coefficient, now **in closed form** $E(z)=\frac{i}{z}+\frac{2\pi-i\gamma}{z^2}+\cdots$ ([Problem 9.3](09_LogF_Analytic_Structure.md); the earlier "$\alpha\approx0.027+0.020i$" is a $z$-dependent point value, not a constant); and (c) the observation, forced by the numerics, that in the sector the saddle and the endpoint term must be carried together, the endpoint winning once $2(\operatorname{Re}\sqrt{\pi z}+\operatorname{Im}\sqrt{\pi z})>\operatorname{Re}z$.
   **Update 2026-10-29 (correction of the lemma itself).** Lemma B1 was wrong in one clause: the $m$-series is **not** absolutely convergent — by Tonelli its absolute sum is $\int_0^\infty|f_z(1+iy)|(e^{2\pi y}-1)^{-1}dy$, which diverges logarithmically at $y=0$. The harmonic tails cancel only after pairing, and the correct identity for every $z$ in the cut plane is $M_2=i\sum_m[T_m(z)-\overline{T_m(\bar z)}]$, absolutely convergent because $T_m=f_z(1)/(2\pi m)+O(m^{-2})$ with a real $m^{-1}$ coefficient. Consequences: the tail estimate $\sum_{m\ge2}|T_m|\le2|T_2|$ is **withdrawn** (the tail is the endpoint term, $O(e^{-\operatorname{Re}z})$: measured $0.745\,e^{-z}$ at $z=20$), the $m\ge2$ bound of Lemma B gains the term $C|f_z(1)|/m$, and the sector continuation of $M_2$ — the last item of §8.8.7 — is now a **theorem** (measured to $9\cdot10^{-8}$ at $z=20e^{i\pi/4}$). The conclusion of Theorem 8.4.1 and the threshold $4\pi$ are unchanged; only their derivation is. Evidence: `Thrash/report_m2_sector.md`, `numerics/route_m2_sector.py`, re-checked by the lead.
2. **No non-real zeros of $\mathcal F$ in $\Omega$ — half closed.** Theorem 8.9.5 excludes $\operatorname{Re}z\le-2$ unconditionally by $|\mathcal F_H|\ge\pi^2e^{R/2-1}(e^{R/2}-e+1)$ (with $a_1=e^{-1}$, so the bound is $\pi^2$ at $R=2$ and vanishes at $R=2\log(e-1)=1.0826$) versus $|\mathcal F_K|=O(|z|^{-1/4}\log|z|)$. Theorem 8.9.3 reduces the parabolic neighbourhood of the positive axis to the single hypothesis $(H_\sigma)$ — the *same* lemma as item 1 — via Rouché on the rectangles $n\pi\le\operatorname{Re}w\le(n+1)\pi$, $|\operatorname{Im}w|\le\sigma$ and the identity $|\cos w|^2=\cos^2u+\sinh^2v$. Open: (a) $(H_\sigma)$ uniformly; (b) the region outside the parabola in $\operatorname{Re}z>0$; (c) the cone around $(-\infty,0]$ with $|z|>\exp(ce^{R/2})$, where only a logarithmic bound on $\mathcal F_K$ is available.
   **Update 2026-10-27 ([§7.9](07_Hankel_Contour.md#79-zeros-of-mathcal-f-the-state-of-op-72)).** (b) is now reduced to a *single-dominant-term* statement with an elementary proof for $\widetilde{\mathcal F}$: for $|\varphi|=\lvert\arg z\rvert\ge\delta$, $\operatorname{Re}z>0$, the Poisson term $m=\operatorname{sign}\varphi$ exceeds all the others by $\exp\{-2\sqrt{2\pi r}(\sqrt2-1)\cos(\varphi/2+\pi/4)\}$, so the sum cannot vanish (Prop. 7.21, verified to $10^{-4}$ at $z=60+20i$). Moreover $|\mathcal F(ir)|$ is $O(1)$ (2.2–11.6 for $r\le60$), *not* $O(r^{-1/2})$: the two-term model is not uniform at $\arg z=\pm\pi/2$, where the saddle degenerates onto the imaginary axis. Remaining: (a) as above; (c) now sharpened to $-2<\operatorname{Re}z<0$, where a van der Corput estimate of $\sum_{n\ge2}a_ne^{-z/n}$ (using the phases $e^{-i\operatorname{Im}z/n}$, which the triangle inequality discards) should extend Theorem 8.9.5 to every $\operatorname{Re}z\le-\varepsilon$; and the compact region $|z|\le60$ is settled numerically by the argument principle (Numerical Result 7.23: 8 compact rectangles at the time, ten after the 2026-10-28 revision, winding $=$ number of real zeros).
   **Update 2026-10-28 ([§7.9.6–7.9.7](07_Hankel_Contour.md#796-the-zeta-ladder-the-moments-of-a_n-and-the-sharp-left-threshold)).** The van der Corput sentence above is **withdrawn**; it is now a recorded dead end (§7.9.7c). Three facts replace it. (i) The triangle-inequality bound is *sharpened and then exhausted*: with $g(R)=\sum_{n\ge2}a_ne^{R/n}$ the theorem holds for $\operatorname{Re}z\le-0.7017$ instead of $-1.0826$, and no phases-free estimate can pass $R_*=0.6948$ (Remark 8.9.6, Cor. 7.26). (ii) Summation by parts cannot improve it: splitting at $N=\lfloor\sqrt T\rfloor$ leaves almost all the mass on $n\le N$ ($0.46$ of $0.67$ at $T=231.2$), where the weights have total variation $\approx a_2e^{R/2}=0.15$ but the exponential sum $\sum_{n\le\sqrt T}e^{-iT/n}$ is of size $T^{1/4}$ (measured $3.41$ at $T=231$), so the resulting bound $0.15T^{1/4}$ is unbounded and weaker than the triangle inequality. (iii) On $\operatorname{Re}z=-R$ one has $\mathcal F=\mathcal F_H-c\sqrt{\pi/z}(1+O(\lvert z\rvert^{-1}))$ with $\mathcal F_K=c\sqrt{\pi/z}(1-\frac1{24z}+O(z^{-2}))$ exactly (7.23), so the strip question *is* zero-freeness of the Bohr almost-periodic sum $\mathcal F_H(-R+iT)=\pi^2\sum_na_ne^{R/n}e^{-iT/n}$, whose mean square $\pi^4\sum_na_n^2e^{2R/n}$ is explicit (Prop. 7.28) and never vanishes. **The target is $\lvert\mathcal F_H(-R+iT)\rvert>c\sqrt{\pi/T}$** ((7.24a) in §7.9.7a): a zero of $\mathcal F$ would need equality of the two moduli, and the measured margin is $1.29$-$40$ on $10\le T\le300$ — a bound $9$–$17$ times below the rms on the $R$-range needed, not an $O(1)$ min-modulus theorem. The relative form $\mathcal F=\mathcal F_H(1+O(T^{-1/2}))$ holds only where $\lvert\mathcal F_H\rvert\ge2c\sqrt{\pi/T}$, i.e. for $T\gtrsim10$–$50$; below that $\mathcal F\approx-\mathcal F_K$, which is itself zero-free. Also retracted: positivity of $\operatorname{Im}\widetilde{\mathcal F}$ in $\mathbb H$ (it equals $-5.50$ at $-1+i$), and all $\lvert\mathcal F\rvert$ values quoted in earlier drafts for $\lvert z\rvert\gtrsim100$ (the evaluator's fixed $N=600$ was invalid there). The ten-rectangle scan now also covers the strip $10\le\lvert\operatorname{Im}z\rvert\le60$, with winding $0$.
   **Update 2026-10-28 (evening, [§7.9.7a](07_Hankel_Contour.md#797-the-strip--2operatornamerez0-is-not-an-asymptotic-problem)).** (7.24a) is no longer a grid statement only. Since $\lvert\partial_T\mathcal F_H(-R+iT)\rvert\le\pi^2S_1(R)$ (eq. (7.24b); $S_1(0)=\frac12$ exactly, Prop. 7.25), a mesh turns the sampled minima into a *continuum* certificate. On $60\le T\le2000$ with mesh $0.02$ and on $2000\le T\le8000$ with mesh $0.05$ this gives, at $R=0$, the per-window margins $1.183,\,1.240,\,1.155,\,3.247,\,2.645,\,3.287,\,2.343$; the global minimum is $1.15486$ at $T=758.64$ ($\lvert\mathcal F_H\rvert=0.34197\ge0.29262>0.25338=c\sqrt{\pi/(T-\frac h2)}$), and $R=0.25,\,0.7$ give $2.305,\,5.077$. So the tight point **moves once**, from $T=231.12$ (margin $1.18$) to $T=758.64$ (margin $1.15$), after which the margin is $\ge2.3$; the drifting minimum of $\lvert\mathcal F_H\rvert$ falls only $1.84\times$ over $29\times$ in $T$ ($0.5926\to0.3218$), where $T^{-1/2}$ would give $5.4\times$. Two caveats, both recorded: a grid of step $0.5$ *understates* the dips (it gave $0.4795$ at $T=758.5$ where the truth at $758.64$ is $0.34197$, i.e. margins $1.89$ vs $1.35$), and $h=0.1$ on the last window fails the certificate (ratio $0.886$) because the Lipschitz slack exceeds the surplus, while $h=0.05$ passes with $2.343$. What remains is a *rate*, $\min_{T\le T_{\max}}\lvert\mathcal F_H\rvert\gtrsim T_{\max}^{-1/2}$: a Diophantine statement about the frequencies $1/n$. It is **not** $\inf_T\lvert\mathcal F_H\rvert>0$ - that is unproved, unnecessary, and would follow from nothing here.
   **Update 2026-10-29 (decisive, negative).** The question of this item is answered: **$\mathcal F$ does have non-real zeros** — eleven conjugate pairs, certified by the argument principle (nine of them a complete census of $8\le\operatorname{Im}z\le100$) and re-computed independently at 50–60 digits (§8.4). *[Extended 2026-10-30: the census is now complete in $8\le\operatorname{Im}z\le208$ and contains twenty-three pairs.]* Theorem 8.9.3 is not in conflict with anything, but $(H_\sigma)$ *cannot* be extended to $\sigma=\pi/2$: the new zeros sit at $\arg z/\pi=0.456$–$0.499$. The programme is therefore re-scoped: prove the zero-free sub-sector $\lvert\arg z\rvert<\theta_0$ (Conjecture 8.4a′(i)) and *separately* describe the family accumulating on the imaginary axis (8.4a′(ii)), which is family C of the ladder object $H$ ([Problem 14.39](14_Open_Problems.md#problem-1439-the-three-zero-families-of-the-ladder-object-h-asymptotics-and-the-constant-q_2)). The cover argument that produced the falsification is recorded in §8.9.4; it also withdraws the sentence, written here on 2026-10-27, that the numerical census was closed.
3. **Next order.** Compute the $O(z^{-1/2})$ term of Theorem 8.4.1. **Update 2026-10-27:** the constant is $c=-\tfrac1{12}$ exactly, the first Stirling coefficient of $\Gamma^*$; see [Theorem 7.18](07_Hankel_Contour.md#75-y_e-cancellation-in-mathcal-f-the-function-widetildemathcal-f-and-the-zeros). The numerical $-0.0831$ approaches $-0.0833$ with an $O(1/n)$ correction. Still open: that $O(1/n)$ term, and (new, §8.4) the fact that *off* the real axis the $k=2$ Stirling term $+1/288$ does **not** decay but is a constant offset of the family-C zeros. **Update 2026-11-01 (derived, not fitted):** with $F\approx A\cos w\,(1+\rho)$, $w=2\sqrt{\pi z}$, $\rho=a\,z^{-1/2}\tan w+b_1z^{-1}+\dots$ from (7.18a), $a=-\sqrt\pi/12$, the zero condition gives $\delta_n=z_n-c_n=-\tfrac1{12}+c_2z_n^{-1/2}+O(z_n^{-1})$ with $c_2=-a^2+b_1=-\tfrac{\pi}{144}+\tfrac{\pi}{144}=0$. So the $O(z^{-1/2})$ correction **vanishes identically** and the first correction is $O(1/z)$. Measured: $(z_n-c_n+\tfrac1{12})\,z_n=0.0205,\dots,0.0189$ for $n=12,\dots,24$ (24 zeros by Newton, `numerics/ch08_zeros_defect_product_2026-11-01.py`). Conversely, the amplitude $a$ follows from the real ladder alone: by the Mittag-Leffler identity $\sum_{n\ge0}(z-c_n)^{-1}=-\sqrt{\pi/z}\,\tan 2\sqrt{\pi z}$ (checked to the truncation error $3.2\times10^{-4}$ at $n\le4000$), $\log\prod_n\frac{z-z_n}{z-c_n}\approx\frac1{12}\sum_n\frac1{z-c_n}=-\frac{\sqrt\pi}{12}z^{-1/2}\tan w$. At $z=40$: $\log P=-0.011873$ vs $-0.010677$, the remainder $\times\sqrt z=-0.0076$ and decreasing. The real ladder supplies the $\tan$-half of the defect; the rest must come from the off-axis family and $\varphi$. Still open: the $+0.019/z$ coefficient (third Stirling order).
4. **Closed form of $R(u)$, or of $A$ up to $e^{-2\sqrt{\pi z}}$.**
5. **Zeros of $F_H$.** Prove the asymptotic location $\zeta_k\approx x_k+2\pi i(k-\tfrac12)$ suggested by the indicator diagram.
6. **Relation to the zeta connections of [Chapter 6](06_Zeta_Connections.md)** through $E(s)$ of Proposition 8.7.1.
7. **Explicit formula for $\operatorname{Log}\mathcal F$ — closed 2026-10-31; quantitative refinements open (Theorems 8.4.7.4–8.4.7.7).** With
   $w=2\sqrt{\pi z}$ and $A(w)=2\sqrt2\,\pi^{5/2}e^{-w}/w$, the defect is
   $D=\mathcal L-\log A-\log\cos w=\log[\mathcal F/(A\cos w)]$, and the chapter now proves
   $$
   \mathcal L(z)=-2\sqrt{\pi z}-\tfrac12\log z+\log(\sqrt2\,\pi^2)+\log\cos\bigl(2\sqrt{\pi z}\bigr)+D(z),
   $$
   with (i) $\lvert\rho\rvert\le C_1\lvert z\rvert^{-1/2}$, $\rho=\mathcal F/A-\cos w$, and $C_1$ **explicit** — asymptotic
   $\lvert c_1\rvert=\sqrt{2\pi}/12=0.2088857$, bound $C_1\approx0.23$ for $\lvert z\rvert\ge8\pi$ — hence
   $D=O_\delta(z^{-1/2})$ where $\lvert\cos w\rvert\ge\delta$; (ii) $D=B_n+O(z^{-1/2})$ near the model
   zeros $c_n$, $B_n=\log\frac{z-z_n}{z-c_n}$; and (iii) off the ladder the closed form
   $D=z^{-1/2}(a\tan w+b)+O(z^{-1})$ with $a=b=-\sqrt\pi/12$.
   **Both gaps named here on 2026-10-30 are closed.** *(G2)* is Lemma B3′: the descent branch through $x_1$ stays in
   $\{\operatorname{Re}x\ge\varkappa_1\lvert x\rvert\}$, $\varkappa_1=0.0444610\ldots$, uniformly for $\lvert\arg z\rvert\le\frac\pi4$, so the
   deformation never reaches the branch point $x=0$ — proved, not scanned, and it also exposed the old Lemma B4 truncation as
   marginally unsafe ($\Lambda_{\rm B4}=1.5343>\Lambda_{\max}=1.3512$). *(G1)* is closed in value by Theorem 8.4.7.7, which
   derives the first Stirling coefficient $c_1=-\frac{\sqrt\pi}{12}(1-i)$ of the fixed-saddle expansion and thereby
   **corrects the fitted pair**: $a=b=-\sqrt\pi/12=-0.1477045$, the observed asymmetry $(-0.14382,-0.15336)$ being the
   least-squares projection of the true law onto $\{\sin w,\cos w\}$ over a finite window. The $z^{-1/4}$ alternative is dead:
   $\max\lvert\rho\rvert\sqrt z=0.20925$ over $20\le z\le2000$, and the sector plateaus $0.21022,\,0.20998,\,0.20977,\,0.20953$
   are flat to $0.3\%$ where $z^{-1/4}$ would demand $+26\%$. What remains is **quantitative only**: the sharp uniform
   constant (the $c_k$ themselves are now derived to $c_4$, 2026-11-04; only the uniform bound constant is not), the
   endpoint coefficient (now **closed** as [Problem 9.3](09_LogF_Analytic_Structure.md): it is the $z$-dependent
    $E(z)=\frac{i}{z}+\frac{2\pi-i\gamma}{z^2}+\cdots$, not a constant), and (G3) the uniformity of the $O(m^{-2})$ tail. *Status: **theorem (sketch)**; nothing structural is missing.*

   **Recorded dead end (2026-11-03): there is no Mellin–Bromwich (Cauchy–Bromwich) representation of $\mathcal L$.** Three independent obstructions, any one of which is fatal. (i) *Growth*: (8.4.7.16) itself gives $\mathcal L(z)=-2\sqrt{\pi z}+O(\log z)$, measured as $\lvert\mathcal F\rvert e^{2\sqrt{\pi z}}\in[0.71,2.97]$ for $z=5,\ldots,80$ and $\lvert\mathcal F\rvert e^{2\sqrt{\pi z}}\sqrt z\to\sqrt2\,\pi^2=13.958$ ($1.59,3.28,13.28,12.25,13.08$ at $z=5,10,20,40,80$). Hence $\int_0^\infty\lvert\mathcal L\rvert z^{\sigma-1}dz$ diverges like $z^{\sigma+1/2}$ for **every** $\sigma$: the Mellin transform of $\mathcal L$ does not exist in any strip. (ii) *Branch points on the contour*: $\mathcal F$ has zeros on $\mathbb R_{>0}$ (from (8.4.7.16), $z_n\approx(\pi/4)(n+\tfrac12)^2-\tfrac1{12}$; seven of them below $z=40$, six detected on a $0.25$ grid), and at each one $\mathcal L$ has a logarithmic branch point, so the integral over $(0,\infty)$ is not even well defined without a branch choice. (iii) *The weaker statement already fails*: inverting Prop. 8.7.1 for $\mathcal F$ itself does not work — `Thrash/SYNTHESIS_2026-10-30_F_LogF.md` (row F4) records errors $-2.72,-16.9,+111$ at $z=0.3,1,2$, with the cause identified as the illegal exchange $\sum_n\leftrightarrow\oint$ at $\operatorname{Re}s=\tfrac12$. If $\mathcal F$ does not invert, there is nothing to invert for $\mathcal L$. What *does* exist is a **Cauchy** formula (not a Bromwich one), on a disk $D(a,R)\Subset\{\operatorname{Re}z>0\}$ free of zeros on the circle, with the zeros $z_k$ removed: $\mathcal L(z)=\sum_k\log(z-z_k)+\frac{1}{2\pi}\int_0^{2\pi}[\mathcal L(\zeta)-\sum_k\log(\zeta-z_k)]\frac{Re^{i\theta}}{Re^{i\theta}-(z-a)}d\theta$ — verified to $10^{-10}$–$10^{-15}$, winding number on the circle $2.000000000$ and $1.000000000$ (`Thrash/report_logF_cauchy_2026-10-30.md`). It is a boundary-value representation, not a closed form: it presupposes $\mathcal L$ on the circle. The two names are not interchangeable, and the Mellin route is exactly the one killed above. **Reframed 2026-11-06 (superseded for *existence*, not for the Mellin verdict):** the convergent flat-at-zero Poisson/cosine form (9.21) of [§9.3.6](09_LogF_Analytic_Structure.md#936-the-exact-convergent-cosine-form) gives $\operatorname{Log}\mathcal F$ a *global* convergent representation (9.22) with a genuinely exponential remainder, so "no representation" is now "no *Mellin–Bromwich* representation" — the three obstructions above (growth, branch points on the contour, the illegal $\sum_n\leftrightarrow\oint$) are specific to Mellin–Bromwich and are *not* fatal to the Poisson object of (9.21). The Cauchy/disk formula is likewise superseded by (9.21) as the sharpest global form; the Mellin route remains dead.
8. **Prove $\int_0^1\log G_e(t)\,dt=0$.** Then $c_0=\pi^2(1+2\gamma)$ becomes unconditional (Remark after Proposition
   8.5). Currently numerical: $1.1\cdot10^{-23}$ at $dps=30$ in one quadrature, $\lvert I\rvert<2\cdot10^{-20}$ in an
   independent one (2026-10-31); the integral is elementary but not elementary-evaluable,
   so the natural routes are the reflection $t\mapsto1-t$ with the $W_\pm$ branch algebra, or Jensen applied to a
   function whose modulus is $G_e$.
9. **Mellin–Barnes inversion of Proposition 8.7.1 — closed negatively; the transform itself is confirmed.** The
   transform $\int_0^\infty\mathcal F z^{s-1}dz=\pi^2\Gamma(s)E(s)$ was re-checked independently at $dps=30$ with the
   exact Abel–Plana evaluator $R_0+R_1+M_2$ for $\mathcal F$ and Abel–Plana for $E$:

   | $s$ | $\int_0^\infty\mathcal F z^{s-1}dz$ | $\pi^2\Gamma(s)E(s)$ | $\lvert\cdot-1\rvert$ |
   |---|---|---|---|
   | $0.25$ | $-101.5881812$ | $-101.5883124$ | $1.3\cdot10^{-6}$ |
   | $0.4$ | $-32.7313085$ | $-32.7314108$ | $3.1\cdot10^{-6}$ |
   | $0.25+0.5i$ | $15.128231+4.510784i$ | $15.128242+4.510651i$ | $8.5\cdot10^{-6}$ |

   so the earlier suspicion of an error in the chapter is **withdrawn**: the residuals are at quadrature level. What
   fails is the **inversion**. Closing the contour of $(2\pi i)^{-1}\int\Gamma(s)E(s)z^{-s}ds$ to the left requires
   $(n/z)^{\lvert\operatorname{Re}s\rvert}$ to stay bounded, which it does not on $0<\operatorname{Re}s<\tfrac12$; hence
   $\sum_n\leftrightarrow\oint$ is an illegal interchange on the edge of the convergence strip, not a normalisation
   error. Numerically the full contour misses $\mathcal F$ by $-2.72$, $-16.9$ and $+111$ at $z=0.3,1,2$ (stable under
   $\tau_{\max}=20,30,40$ to $10^{-13}$, so neither truncation nor normalisation), and the block split at $z=1$ inverts
   $F_K$ to $1.8\%$ and $F_H$ to $56\%$. Consequently the Möbius lift of §8.7 also stands only on $\operatorname{Re}s>1$
   and cannot be re-derived by this route. *Status: **dead end** for a new representation; **theorem (verified)** for
   Proposition 8.7.1. Evidence: `numerics/check_mellin_moment_v2_2026-10-30.py`,
   `Thrash/report_F_cauchy_mellin_2026-10-30.md`.*
10. **The free-node Abel–Plana gives $\mathcal F$ only at $a=1$.** Applying Abel–Plana to $h(x)=f_z(a+x)$ produces the
    shifted-lattice defect, not $\mathcal F$:
    $$
    A(a):=\tfrac12f_z(a)-\int_0^af_z+M_2(a)=\sum_{n\ge0}f_z(a+n)-\int_0^\infty f_z,
    \qquad A(1)=\mathcal F,\quad A(m)=\mathcal F-\sum_{n=1}^{m-1}f_z(n).
    $$
    At $z=1$ the pieces are $\lvert R_0\rvert,\lvert R_1\rvert,\lvert M_2\rvert=0.668,\,0.958,\,0.0518$ at $a=1$ and
    $0.646,\,0.259,\,0.0801$ at $a=0.5$, with $\lvert A(a)-\mathcal F\rvert=0$ only at $a=1$ (and $5.5\cdot10^{-1}$ at
    $a=0.5$, $7.5\cdot10^{-1}$ at $a=1.5$). As $a\to0^+$, $A(a)\to\mathcal F$ linearly but $M_2(0)$ diverges — a
    boundary layer of width $\sim a$, not a representation. *Status: **theorem** for the identity, **dead end** for a
    representation. Evidence: `numerics/route_F_transforms.py`, `Thrash/report_F_transforms_2026-10-30.md`.*
11. **The exponent $h$ does not obey Liouville; the sum rule is $h'\to-(\sigma_1+\rho\pi)$, not $-\sigma_1$.** Writing
    $\mathcal F=e^{h}\prod_k(1-z/\zeta_k)e^{z/\zeta_k}$ (§8.4.6), the measured derivative of the non-product part,
    $$
    h'=\frac{\mathcal F'}{\mathcal F}-\sum_k\Bigl(\frac1{z-\zeta_k}+\frac1{\zeta_k}\Bigr),
    $$
    is $h'=-2.220,\,-1.969,\,-1.877,\,-1.828$ at $z=2,5,10,20$ and $-1.859+0.038i,\,-1.562+0.296i,\,-1.632+0.103i,\,-1.701+0.044i$
    at $10+5i,\,-2+2i,\,-5+3i,\,-10+5i$. **The inference drawn from these numbers on 2026-10-30 is withdrawn** (see the
    correction below): they are correct, but they do not tend to $-\sigma_1=1.279066\ldots$; they tend to
    $-(\sigma_1+\rho\pi)=-1.6617\ldots$, and the off-axis family is the reason. In any case **Liouville on $\Omega$ gives
    nothing** (three independent hypotheses fail: $h'\neq0$, no single limit on $\Omega$, $h'$ unbounded at the cut).
    What survives is a **sum rule**: $\sigma_1+\rho\pi=1.28\ldots+0.38\ldots$ is the value to prove, and the same
    computation predicts $\sigma_2$. *Status: **numerical** for the values, **negative result** for Liouville.*

    *Correction 2026-10-31 (the off-axis family enters the constant).* The subtracted sum does **not** tend to
    $\sigma_1=\sum_k1/\zeta_k$: the Hadamard sum over the thirty-eight pairs of §8.4, with density
    $\rho=0.1218$ per unit of $\operatorname{Im}z$ and $\operatorname{Re}\zeta_k=O(1)$, contains the Riemann sum
    $\sum_k2(z-a_k)/\bigl((z-a_k)^2+b_k^2\bigr)\to2\rho\int_0^\infty z\,db/(z^2+b^2)=\rho\pi$, independent of $z$,
    hence $\rho\pi=0.3826$ in the limit along $\mathbb R_+$, and nothing in the chapter cancels it.
    A precision ladder on the canonical evaluator (`--conv`, `dps` from $(120,16)$ up at $z=2560$) gives
    $h'=-1.8801,\,-1.8314,\,-1.8044,\,-1.7870,\,-1.7711,\,-1.7523,\,-1.7319,\,-1.7210,\,-1.7155,\,-1.7102,\,-1.7009$
    at $z=10,20,\dots,2560$, whose residual against $-\rho\pi-\sqrt\pi/\sqrt z$ stays within $\pm6\cdot10^{-3}$ for
    $z\ge640$ and implies $\rho=0.1210$–$0.1235$ against the census $0.1218$. So
    $$
    h'(z)=-\sigma_1-\rho\pi-\frac{\sqrt\pi}{\sqrt z}+o\bigl(z^{-1/2}\bigr),\qquad
    h(z)=-2\sqrt{\pi z}-(\sigma_1+\rho\pi)z+o(z),
    \tag{8.11.11}
    $$
    with no $O(\log z)$ remainder available. The three determinations of $\sigma_1$ ($1.281683$ here, $1.284123$ from the
    Hadamard sum, $1.279066$ from the chapter's own $N=400$ truncation plus pairs) differ by $5\cdot10^{-3}$, so the
    constant is quoted only to that accuracy. A tempting alternative, $h'+\sigma_1\to-\log(\pi/2)=-0.4516$, fits at
    $z\approx640$ and is refuted at $z=2560$ (the residual grows monotonically, $+0.0014\to+0.0324$). *Status:
    **theorem (sketch)** for the shift, **numerical** for the values and for $\rho$ (an almost-periodic average, not a clean constant — see item 12); the claim $h'\to-\sigma_1$ is
    **refuted numerically**. Evidence: `numerics/ch08_h_shift_2026-10-31.py`,
    `Thrash/report_h_asymptotics_lead_2026-10-31.md`, `Thrash/report_h_asymptotics_2026-10-31.md`.*
12. **The counting function of the non-real zeros — no longer needed for the product, still needed for $h$.**
    Proposition 8.6.13 gives only $N(R)=O(R^{3/2})$, which suffices for the genus-$1$ product (§8.6.10) but not for
    any statement about $h$: both constants in (8.11.11) are sums over the whole zero set, and $\rho$ in particular
    is the density of the off-axis family. The measured rate is linear, $N(R)=0.1218\,R+O(1)$, and it is not
    available from the growth class: order $1$ on $\Omega$ gives $N(R)=O(R^{1+\varepsilon})$ only after a conformal
    map that costs $R^{-1/2}$ in $(1-|\xi|)$ (§8.6.10, remark), and the disc form of Jensen's inequality needs a
    lower bound at the centre — i.e. a min-modulus statement for the almost-periodic sum $\mathcal F_H(iT)$, which
    is the Diophantine problem of item 2. So the chain is: asymptotics of family C
    ([Problem 14.39](14_Open_Problems.md#problem-1439-the-three-zero-families-of-the-ladder-object-h-asymptotics-and-the-constant-q_2))
    $\Rightarrow$ $n(R)$ $\Rightarrow$ the two constants of (8.11.11). *Status: **open**; the measured values are
    **numerical**.*

    *Update 2026-11-07 (the first arrow of this chain has been resolved — negatively).* The fine asymptotics of the
    off-axis families is now settled ([Problem 14.39](14_Open_Problems.md#problem-1439-the-three-zero-families-of-the-ladder-object-h-asymptotics-and-the-constant-q_2),
    2026-11-07 update): family **B** has a closed density $c_B=\tfrac1{2\pi}$ and an exact angular law, but family
    **C** (the non-real zeros of $\mathcal F$ itself) has a density that **does not converge** — it oscillates in
    ${\sim}[0.126,0.142]$ with no limit, the zeros being almost-zeros of the exponential sum
    $S(\sigma+it)=\sum_n n^{-3/2}e^{-\sigma/n}e^{-it/n}$ in a strip. Consequently the $\rho$ of (8.11.11) is not a
    clean constant but an almost-periodic average, and there is **no** linear $n(R)$ with a closed constant to be
    had for family C. This is consistent with the item-11 measurement (whose precision ladder gave
    $\rho=0.1210$–$0.1235$, a low window of the same non-convergent quantity, against the census's $0.1218$); the
    exponent $h$ therefore closes only *up to* this almost-periodic constant, and the honest status of its two
    constants is "sums over an almost-periodic zero family", not "closed form".

---
