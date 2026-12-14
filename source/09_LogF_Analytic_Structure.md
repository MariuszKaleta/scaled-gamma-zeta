# 9. The Analytic Structure of $\operatorname{Log}\mathcal F$

*Reading note.* This chapter assembles the analytic-structure results for
$\operatorname{Log}\mathcal F(z)$, first written 2026-11-04 and **closed 2026-11-05**. The base results
come from four notes —
`numerics/ch08_LogF_trig_simplest.py`, and
`notes/SYNTHESIS_2026-11-04_Full_Routes.md` (routes #17 and #19) — and the four open problems are closed by
the 2026-11-05 notes `NOTE_LogF_uniform_m_…`, `NOTE_LogF_halfinteger_pi_…`, `NOTE_LogF_endpoint_alpha_…`,
`NOTE_LogF_c3_saddle_…` (Problems 9.1–9.4 below). It presupposes
[Chapter 8](08_Product_Formula_F.md) — in particular §8.4.7–8.4.8 (the trans-series and its Stirling/Bessel
amplitude), §8.8 (flatness), §8.7 (the Mellin transform), §8.5 (the small-$z$ regime), §8.6.10 (the
Weierstrass product) — and [Chapter 7](07_Hankel_Contour.md) (Prop. 7.18.1, the zero law). The base object is
Definition 8.1:

$$
\mathcal F(z)=\frac{\pi}{i}\int_{-\infty}^{\infty}\Bigl(K_0\bigl(2\sqrt{(x+i\pi)z}\bigr)-K_0\bigl(2\sqrt{(x-i\pi)z}\bigr)\Bigr)g(x)\,dx,
$$

holomorphic on $\Omega=\mathbb C\setminus(-\infty,0]$. Sections here are numbered 9.1–9.6; the source
notes' open questions $\mathrm{OS}1$–$\mathrm{OS}4$ are carried over as Problems 9.1–9.4 (now all closed).
Status markers (*proved*, *verified*, *hypothesis*) follow the convention of the rest of the manuscript.

Where Chapter 8 proves *what* the trans-series of $\operatorname{Log}\mathcal F$ is
(Theorem 8.4.8.2, Eq. (8.4.8.3)), this chapter proves *what its coefficients are made of and why*: the
coefficient ring, the mechanism that excludes $\gamma$, $\gamma_k$, $\zeta(s)$ and the zeta-zero heights
$\gamma_n$, the closed form of the correction tower, and the precise domain in which each statement holds.

---

## 9.1 The trans-series and its coefficient ring

Standing convention. Throughout $\theta=2\sqrt{\pi z}$, and $\theta\to\infty$ along
$z\to\infty$. By Theorem 8.4.8.2 ([§8.4.8](08_Product_Formula_F.md)), off the real ladder and for
$z\gtrsim 8\pi$,

$$
\operatorname{Log}\mathcal F(z)=-2\sqrt{\pi z}-\tfrac12\log z+\log\bigl(\sqrt2\,\pi^2\bigr)
+\log\cos\bigl(2\sqrt{\pi z}\bigr)+\sum_{k\ge1}z^{-k/2}\,\Phi_k\bigl(\tan 2\sqrt{\pi z}\bigr),
\tag{9.1}
$$

with the two exhibited tower coefficients (Thm 8.4.8.2 and purity note (P.4))

$$
\Phi_1=-\tfrac{\sqrt\pi}{12}\bigl(1+T\bigr),\qquad
\Phi_2=-\Bigl[\bigl(\tfrac1{24}+\tfrac{\pi}{288}\bigr)+\tfrac{\pi}{288}T^2\Bigr],
\qquad T=\tan 2\sqrt{\pi z},
\tag{9.2}
$$

and leading $z^{-3/2}$ coefficient $\Phi_3$ in closed form (see Problem 9.4). The series
is asymptotic in $1/\sqrt z$: the $k$th partial sum leaves a remainder $O(z^{-(k+1)/2})$.

The coefficients of this tower are built from a single rational generating sequence. Let
$s=(s_0,s_1,s_2,\dots)$ with $s_0=1$ be the **rational** coefficients of the inverse scaled gamma
(equivalently of $1/\Gamma^*$),

$$
\frac{x^{x-1}e^{-x}}{\Gamma(x+1)}=\frac{1}{\sqrt{2\pi}}\,x^{-3/2}\sum_{j\ge0}s_j\,x^{-j},\qquad
s=\Bigl(1,\,-\tfrac1{12},\,\tfrac1{288},\,\tfrac{139}{51840},\,-\tfrac{571}{2488320},\,\dots\Bigr);
\tag{9.3}
$$

each $s_j\in\mathbb Q$ and is a polynomial with rational coefficients in the Bernoulli numbers
$B_2,B_4,\dots$ under the identification $\zeta(2k)=\tfrac{(-1)^{k+1}B_{2k}(2\pi)^{2k}}{2(2k)!}$. Define the
coefficient ring

$$
\mathcal K:=\mathbb Q\bigl[\sqrt\pi,\,B_2,B_4,\dots\bigr]\;\supset\;\mathbb Q\bigl[\sqrt\pi,\,s_1,s_2,\dots\bigr].
\tag{9.4}
$$

The entire content of §9.2 is the assertion that every $\Phi_k$ lies in $\mathcal K[t]$, and §9.3 that the
whole tower $\sum_k z^{-k/2}\Phi_k(\tan\theta)$ is the Taylor data of **one** complex function of $z$
(equivalently of one function $Y_e$; §9.3.3–§9.3.4).

---

## 9.2 The purity theorem

The following theorem upgrades the empirical observation (closure note L5, "no $\gamma$, no Stieltjes, no
zeta value at any order") into a rigorous statement with hypotheses. It is proposed in the purity note under
the (then-free) label `8.20`; here it is **Theorem 9.1**.

**Theorem 9.1 (purity of the $\operatorname{Log}\mathcal F$ trans-series).** *Assume the five structural
inputs (H1)–(H5) below, all proved in Chapter 8 except the one textbook estimate explicitly quoted in
Lemma B. Then, for $|\arg z|\le\tfrac\pi4$ and $z\ge8\pi$, off the real ladder (away from a
$z^{-1/2}$-neighbourhood of each zero $z_n$), $\operatorname{Log}\mathcal F$ has the trans-series (9.1) in
which each $\Phi_k$ is a polynomial of degree exactly $k$ (leading coefficient
$-\varphi_1^k/k$, with $\varphi_1=\tfrac{\sqrt\pi}{12}\neq0$) with coefficients in $\mathcal K$, and
the series is asymptotic (remainder $O(z^{-(k+1)/2})$ after $k$ terms). In particular, **no Euler–Mascheroni
$\gamma$, no Stieltjes constant $\gamma_k$, no zeta value $\zeta(s)$ of any kind, and no zeta-zero imaginary
part $\gamma_n$ appears in any coefficient $\Phi_k$.***

The hypotheses and their provenance:

- **(H1) Abel–Plana** — $\mathcal F=R_0+R_1+M_2$ with $M_2=-2\operatorname{Im}\sum_{m\ge1}T_m$ on
  $\operatorname{Im}x>0$ (Thm 8.3.2, Lemma B1(iii)). *Proved.*
- **(H2) Uniform Stirling (Lemma A)** — (9.3) with $s_j\in\mathbb Q$, valid for $|\arg x|\le\tfrac\pi2+\delta$,
  $|x|\ge2$. *Proved (standard); the rationality of $s_j$ is the classical Stirling–Bernoulli connection.*
- **(H3) Fixed-saddle Laplace (Lemma B)** — the uniform estimate
  $|T_1-T_1^{\rm asy}|\le C\bigl(|z|^{-1/2}|T_1^{\rm asy}|+e^{-\operatorname{Re}z}\bigr)$ and
  $|T_m|\le C|z|^{-1/2}e^{-2\operatorname{Re}\sqrt{\pi m z}}$ ($m\ge2$), with the exact amplitude
  $A_m=\pi^2/\sqrt{2z}$ (Prop B5) and the exact identity
  $\int_0^\infty t^{-3/2}e^{-\lambda(t+1/t-2)}dt=\sqrt{\pi/\lambda}$ (8.4.7.15). *Proved modulo the quoted
  textbook Laplace estimate (Olver/Wong/Bleistein–Handelsman); §8.8.7 verifies its hypotheses
  (Lemmas B1–B4, Prop B5).*
- **(H4) Flatness (Thm 8.8.1)** — $\mathcal F(z)=O(z^{-N})$ for every $N$ in
  $|\arg z|\le\tfrac\pi2-\varepsilon$: the two blocks $F_H$ and $\int_0^\infty f_z$ share *the same* power
  expansion $\pi^2(2z)^{-1/2}(1+O(z^{-1}))$, so their difference has no algebraic power part. *Proved.*
- **(H5) The $m=1$ harmonic dominates** — $\operatorname{Log}\mathcal F=\operatorname{Log}(-2\operatorname{Im}T_1)
  +O\bigl(e^{-2(\sqrt2-1)\sqrt{\pi z}},\,e^{-z}\bigr)$ (the "convergent object underneath", (8.4.8)).
  *Proved from (H3).*

*Proof sketch — the five cancellations.*

**(a) The trans-series is generated by one convergent integral, not by a Mellin shift.** By (H1)+(H5),

$$
\operatorname{Log}\mathcal F(z)=\operatorname{Log}\bigl(-2\operatorname{Im}T_1(z)\bigr)
+O\bigl(e^{-2(\sqrt2-1)\sqrt{\pi z}},e^{-z}\bigr),\qquad
T_1=-i\int_1^{1+i\infty}f_z(x)\,e^{2\pi ix}\,dx,
$$

up to exponentially-small error. $T_1$ is convergent (no resummation), and its $z\to\infty$ expansion is
generated *solely* by (H2) at the receding saddle $x_1=\sqrt{z/(2\pi)}\,e^{i\pi/4}$ plus the exact Bessel
integrals (H3)/(8.4.7.15). Since $f_z$ is analytic and Stirling-expanded in $x^{-1}$, every coefficient is a
polynomial combination of $\{\sqrt\pi\}\cup\{s_j\}$. The structural closure: **no contour crosses a pole of
$\Gamma$ or $\zeta$ anywhere in the argument**, so no residue of $\Gamma$ or $\zeta$ is ever evaluated.
(Contrast: the small-$z$ route *does* shift the Mellin contour left and picks up exactly those residues — §9.4.)

**(b) Killing $\gamma$.** $\gamma$ enters $f_z$ only through $\Gamma(x+1)$'s *Taylor* coefficients at the
origin (equivalently $\Gamma^*(x)$'s regular part at $x=0$), because $\Gamma(x+1)\to1$. At the saddle
$x\sim\sqrt z$ only the asymptotic refinement $1/\Gamma^*(x)=\sum s_jx^{-j}$ is probed, and its coefficients
$s_j$ are rational — the $\gamma$-bearing Taylor coefficients are exponentially small along the descent
contour, hence beyond all orders in $z^{-1/2}$. Concretely: the $\tfrac1{12}$ in $\Phi_1$ is
$s_1\eta$ with $\eta=\sqrt\pi$ the $\int_0^\infty y^{-3/2}e^{-1/y}dy$ factor, *not* a $\gamma$. *Proved given
(H2)–(H3).*

**(c) Killing $\zeta(s)$ and $\gamma_k$.** These live in the residues/regular parts of the Mellin completion
$\pi^2\Gamma(s)E(s)$: $\zeta(\tfrac32+k)$ and $\zeta(1+2k)$ (hence $\gamma_k$) are born in the
Stirling-ladder of $\phi_s$ (Prop 8.7.1), and $\zeta(2k+1)$ in the $\Gamma^*$-tail of $\int_0^1\phi_s$
(SYNTHESIS #19). But Remark 8.8.3 is explicit that the Mellin image of a harmonic
$z^{-1/2}e^{-2\sqrt{\pi m z}}\cos(\cdot)$ is $\Gamma$-*entire* with poles only at $s=-\tfrac{k}{2}$: the
Mellin completion sees $z\to0$ and **never** $z\to\infty$. Therefore no $\zeta(\cdot)$ or $\gamma_k$ enters a
$z\to\infty$ coefficient; the constant field $\{\pi,\gamma_0,\zeta(\tfrac12+k),\zeta(2k+1)\}$ is attached to
the *small-$z$* blocks $\{z^nP_n(\log\tfrac1z)\}$, not to (9.1). *Proved* (domain split, §9.4).

**(d) Killing $\gamma_n$ (zeta-critical zeros).** $\gamma_n=\operatorname{Im}\rho$ enter only through the
Möbius/theta **lift** multiplier $1/\zeta(s)$ (Remark 8.7.2; SYNTHESIS #6/#9:
$C_\rho=\pi^2\Gamma(\rho/2)E(\rho/2)/(2\zeta'(\rho))$), whose poles $s=\rho$ the lifts carry as
$z^{-\rho/2}$ terms. $\mathcal F$'s *own* multiplier is $E(s)$, whose poles (SYNTHESIS #8/#15) are only at
$s=0,-n$; and the Poisson/Mellin inversion at play is **diagonal in $i$**, producing the $\Gamma^*$-defect
(Stirling data, (7.16j)) and never coupling two zeta tails. Hence no $\gamma_n$ at either end of $\mathcal
F$'s own expansion. *Proved for $\mathcal F$ itself (negative statement about its multiplier); the transport
of $\gamma_n$ into lifts is a different object, out of scope.*

**(e) Flatness fixes the free constants (reality).** A generic $\operatorname{Log}$ carries an arbitrary
additive constant; here flatness (H4) plus reality of $\mathcal F$ on $\mathbb R_+$ pins
$\log(\sqrt2\pi^2)$ from the exact amplitude $A_m=\pi^2/\sqrt{2z}$ (Prop B5), not from a $\gamma$-bearing
constant of integration. Equivalently (8.4.8.3) item 3: flatness forces the power series of
$\operatorname{Log}\mathcal F-\log\cos$ to carry **no free constants**, so the only constant that can appear
is the amplitude's logarithm $\log(\sqrt2\pi^2)\in\mathcal K$. The small-$z$ constant $c_0=\pi^2(1+2\gamma)$
is the *same* reality condition at the **other** end of the scale (§9.4). $\square$

The $\tan\to\tan^2$ cancellation at order $z^{-1}$ ((8.4.8.3) item (i)) is a consistency check *within*
$\mathcal K$: the $(c_1z^{-1/2})^2$ feedthrough $-\tfrac{\sqrt\pi}{144}z^{-1}T$ cancels the $c_2$ term
$+\tfrac{\pi}{144}z^{-1}T$ identically, so at $z^{-1}$ only $T^2$ survives with coefficient
$\tfrac{\pi}{288}=s_2$-type — **no new constant appears, and none is transcendental.** This is the mechanism
in miniature: every cross-term recombines the same finite set $\{\sqrt\pi,s_j\}$.

---

## 9.3 Collapse to one amplitude and one phase

The tower of (9.1) is generated by a single complex function. Let $C(z)=1+c_1z^{-1/2}+c_2z^{-1}+\cdots$ be
the Stirling amplitude of Theorem 8.4.7.7,

$$
c_1=\tfrac{\sqrt\pi}{12}(-1+i),\qquad c_2=-\tfrac1{24}-i\tfrac{\pi}{144},
$$

and write the $m=1$ harmonic as $F=\sqrt2\,\pi^2z^{-1/2}e^{-\theta}B(z)$ with
$B(z)=\operatorname{Re}[e^{i\theta}C(z)]$ (Thm 8.4.8.1).

### 9.3.1 The modulus/argument split and the generator

**Proposition 9.2 (modulus/argument split of the tower).** *To all algebraic orders,*

$$
\operatorname{Log}\mathcal F=-\theta-\tfrac12\log z+\log(\sqrt2\,\pi^2)
+\log|C(z)|+\log\cos\bigl(\theta+\arg C(z)\bigr)+(\text{exp.\ small}),
\tag{9.5}
$$

*i.e. the entire $\Phi_k(\tan\theta)$ tower is the Taylor expansion of
$\log\cos(\theta+\arg C)-\log\cos\theta$ (in powers of $\arg C$) plus $\log|C|$.*

*Proof.* $e^{i\theta}C=|C|\,e^{i(\theta+\arg C)}$, so $B=\operatorname{Re}[e^{i\theta}C]=|C|\cos(\theta+\arg C)$
(elementary). Taking logs of $F=\sqrt2\pi^2z^{-1/2}e^{-\theta}B$ and comparing with (9.1) gives the claim; the
comparison is exact because both sides carry the same exponentially-small remainder. $\square$

Write $\varphi=\arg C(z)=\sum_{k\ge1}\varphi_k z^{-k/2}$ and $\ell=\log|C(z)|=\sum_{k\ge1}\lambda_k z^{-k/2}$.
Then the tower admits the closed generation

$$
\sum_{k\ge1}z^{-k/2}\Phi_k(\tan\theta)=\ell(z)+\log\cos(\theta+\varphi)-\log\cos\theta,
\tag{9.6}
$$

which is proved (and reproduces $\Phi_1,\Phi_2$) from the elementary expansion
$\log\cos(\theta+\varphi)=\log\cos\theta-\varphi\tan\theta-\tfrac12\varphi^2(1+\tan^2\theta)+O(\varphi^3)$
together with

$$
\varphi_1=\operatorname{Im}c_1=\tfrac{\sqrt\pi}{12},\qquad
\varphi_2=\operatorname{Im}c_2-\tfrac12\operatorname{Im}(c_1^2)=0,\qquad
\lambda_1=\operatorname{Re}c_1=-\tfrac{\sqrt\pi}{12},\qquad
\lambda_2=\operatorname{Re}c_2-\tfrac12\operatorname{Re}(c_1^2)=-\tfrac1{24}.
$$

(The key fact $c_1^2=-i\pi/72$, hence $\operatorname{Re}(c_1^2)=0$, is *why* the $\tan\theta$ term cancels at
$z^{-1}$ and only $\tan^2\theta$ survives — the mechanism of §9.2(e).) Substitution reproduces:

- $z^{-1/2}$: $\lambda_1-\varphi_1\tan\theta=-\tfrac{\sqrt\pi}{12}(1+\tan\theta)=\Phi_1$; ✓
- $z^{-1}$: $\lambda_2-\tfrac12\varphi_1^2(1+\tan^2\theta)=-\tfrac1{24}-\tfrac\pi{288}(1+\tan^2\theta)=\Phi_2$. ✓

**Phase-shift identity (sign-corrected).** The prompt's lemma holds with a *minus* on the $\delta^2$ term:

$$
\log\cos(\theta+\delta)=\log\cos\theta-\delta\tan\theta-\tfrac12(1+\tan^2\theta)\,\delta^2
-\tfrac13\tan\theta\,(1+\tan^2\theta)\,\delta^3+O(\delta^4).
\tag{9.7}
$$

The sign matters: $\Phi_2$ carries $-\tfrac{\pi}{288}\tan^2\theta$ (negative), and since
$\delta^2=\tfrac\pi{144}z^{-1}$, matching the $\tan^2$ coefficient requires the **minus** sign. *Verified* at
$z=8,12,20,40$ (errors $5.0\cdot10^{-5},\dots,2.4\cdot10^{-6}$ at order $\delta^2$, dropping one order per
additional term).

### 9.3.2 Simplest closed forms and where the collapse stops

**The 1/12-calibrated collapse, and where it stops.** If one insists on the closed *translation* phase
$\theta_c=2\sqrt{\pi(z+\tfrac1{12})}$ (whose zeros are the leading law of the real zeros), then the collapse is
exact through $z^{-1}$ and leaves a residual at $z^{-3/2}$:

$$
\operatorname{Log}\mathcal F=-\theta_c-\tfrac12\log z+\log(\sqrt2\,\pi^2)+\log\cos(\theta_c)
-\tfrac1{24}\,z^{-1}+O(z^{-3/2}).
\tag{9.8}
$$

*Verified* against Abel–Plana $\log|F|$ at $z=8,12,20,40$ (residuals of magnitude $0.005$–$0.10$ after
multiplying by $z^{3/2}$). The reason the $z^{-1}$ term is *only* $-\tfrac1{24}z^{-1}$ (no phase piece) is that
$\arg C$ and $\theta_c-\theta$ agree through $z^{-1}$ (both have vanishing $z^{-1}$ coefficient); they first
differ at $z^{-3/2}$. With the **full** Bessel saddle factor of §9.3.5 the phase mismatch closes as

$$
\arg C(z)-\bigl(\theta_c-\theta\bigr)
=-\tfrac{\pi^{3/2}}{180}\,z^{-3/2}+O(z^{-5/2})
=-0.03093\,z^{-3/2}+O(z^{-5/2}),
$$

(the two $\tfrac{\sqrt\pi}{576}$ pieces **cancel**: the saddle curvature shifts $\arg C$'s $z^{-3/2}$ term by
$-\tfrac{\sqrt\pi}{576}$ while the calibration offset
$\theta_c-\theta=2\sqrt{\pi z}\bigl(\sqrt{1+\tfrac1{12z}}-1\bigr)$ carries the *same* $-\tfrac{\sqrt\pi}{576}\,z^{-3/2}$;
see §9.3.5). Consequently the exact collapse (9.5) has **no residual tower**, while the naive 1/12-calibration
leaves at $z^{-3/2}$ the polynomial

$$
\Phi_3(T)=\lambda_3-\varphi_3\,T-\tfrac{\varphi_1^3}{3}T(1+T^2)
=-\tfrac{\pi^{3/2}}{180}(1-T)-\tfrac{\pi^{3/2}}{5184}T(1+T^2)+\tfrac{\sqrt\pi}{576}(1+T),
$$

with the two *logarithmic* coefficients now **split** by the saddle curvature (§9.3.5),

$$
\lambda_3=-\tfrac{\pi^{3/2}}{180}+\tfrac{\sqrt\pi}{576}=-0.027858,\qquad
\varphi_3=-\tfrac{\pi^{3/2}}{180}-\tfrac{\sqrt\pi}{576}=-0.034012 .
$$

i.e. a real amplitude piece ($\lambda_3$, the $z^{-3/2}$ term of $\log|C|$) plus a phase piece
$\varphi_3T+\tfrac{\varphi_1^3}{3}T(1+T^2)$; before the Bessel refinement they *coincided*
($\lambda_3=\varphi_3=-\tfrac{\pi^{3/2}}{180}$, the Stirling-only reading), and it is the saddle curvature
$\tfrac{\sqrt\pi}{576}(1-i)$ that breaks the equality (Remark 9.3.4). The earlier values $-0.00723$ (amplitude) and
$+0.00816$ (phase) of a prior draft were the $c_3=0$ truncation of $\log|C|,\arg C$ and are **void** (Problem 9.4).
The `brief_logF_c3_numcheck.py` run ($-0.02838,-0.02800,-0.02789,-0.02787$ at $z=100,400,1600,6400$) measured the
**Stirling-only** phase residual $-\tfrac{\pi^{3/2}}{180}+\tfrac{\sqrt\pi}{576}=-0.02786$, which *coincides* with
the refined $\lambda_3$ but is **not** the refined $\arg C-(\theta_c-\theta)$ coefficient (that is
$-\tfrac{\pi^{3/2}}{180}$).

**Fourier form is not finite.** In $u=e^{2i\theta}$, $\tan\theta=-i(u-1)/(u+1)$, so each
$\Phi_k(\tan\theta)$ becomes a **rational function of $u$** with denominator $(u+1)^{\deg\Phi_k}$, all poles at
$u=-1$ (the zeros of $\cos\theta$):

$$
\Phi_1=-\tfrac{\sqrt\pi}{12}\,\frac{(1-i)u+(1+i)}{u+1},\qquad
\Phi_2=-\Bigl[\tfrac1{24}+\tfrac\pi{288}\Bigr]-\tfrac\pi{288}\Bigl(\frac{u-1}{u+1}\Bigr)^2.
$$

Because these have a pole at $u=-1$, their Laurent (explicit-formula) series is **infinite**, not finite; a
"finite Fourier sum $\sum_j c_{k,j}e^{2ij\theta}$" does not exist. The arctan/calibrated-phase form is the
simplest: it avoids the $u=-1$ singularity outright.

The single amplitude $A(z)=|C(z)|$ is one special function: numerically
$\log|C|-\log|1/\Gamma^*(x_1)|=-4.5,-3.0,-1.9,-0.96\cdot10^{-3}$ at $z=8,12,20,40$ with
$x_1=\sqrt{z/(2\pi)}\,e^{i\pi/4}$, i.e. $\approx-\tfrac1{24}z^{-1}$ (diff $\cdot\, z\to-\tfrac1{24}$), so
$|C|=|1/\Gamma^*(x_1)|\,e^{-B_2 z^{-1}/4}(1+O(z^{-3/2}))$: the modulus of a $\Gamma^*$-type function *times* a
real Bernoulli correction — the saddle-Gaussian prefactor $\sqrt{2\pi/|\phi''(x_1)|}$ plus the $z/x$ phase term.

**Fewest-term closed form.** The cleanest is (9.8): three pieces —
$-2\sqrt{\pi(z+\tfrac1{12})}$, $\log\cos(2\sqrt{\pi(z+\tfrac1{12})})$, and $-\tfrac1{24z}$ — with no residual
$\Phi$-tower. Independent constants are only Bernoulli/Stirling: $\sqrt2\pi^2$ (amplitude),
$\tfrac{\sqrt\pi}{12}$ (Stirling $s_1\cdot\sqrt\pi$, absorbed into $\theta_c$), and
$\tfrac1{24}=\tfrac{B_2}{4}$; the only transcendental content is $\sqrt\pi$ (all $B_{2m}\in\mathbb Q$).

**One-line zero law (added 2026-11-06, via the convergent form).** The exact zero condition (9.23) of §9.3.6
reads $\cos(\theta+\arg\mathcal C)=O(e^{-0.83\sqrt{\pi z}})$, so the real zeros satisfy
$\theta+\arg\mathcal C=(n+\tfrac12)\pi$ to exponentially-small error. With the leading phase
$\arg\mathcal C=\operatorname{Im}c_1z^{-1/2}=\tfrac{\sqrt\pi}{12}z^{-1/2}$ ($c_1=\tfrac{\sqrt\pi}{12}(-1+i)$, (9.11)),

$$
2\sqrt{\pi z_n}+\frac{\sqrt\pi}{12\sqrt{z_n}}=(n+\tfrac12)\pi
\ \Longrightarrow\ z_n=\tfrac\pi4(n+\tfrac12)^2-\tfrac1{12}+O(1/z_n),
$$

recovering Prop. 7.18.1 / Theorem 7.18 as a **one-line corollary**: the $-\tfrac1{12}$ is forced by
$\arg\mathcal C$, and all higher orders follow from $\arg\mathcal C=\sum_k\operatorname{Im}c_k z^{-k/2}$ with the closed
$c_k$ of (9.11). This supersedes the $\theta_c$-calibrated ladder as the *derivation* of the law (it makes it exact
to all orders and traceable to the single closed amplitude $\mathcal C=X$); the ladder remains the convenient
model hypothesis for the near-zero defect (§9.6.6).

**Proposition 9.3.2a (exact convergent zero equation, added 2026-11-07).** *The real zeros of $\mathcal F$ are
exactly the solutions of*

$$
\boxed{\;2\sqrt{\pi z_n}+\arg\mathcal C(z_n)=\bigl(n+\tfrac12\bigr)\pi+(-1)^n\arcsin R(z_n),\qquad
R(z):=\frac{\sum_{m\ge2}\operatorname{Re}\mathcal T_m(z)}{|\mathcal T_1(z)|}.\;}
\tag{9.25a}
$$

*The correction $\arcsin R=O(e^{-2(\sqrt2-1)\sqrt{\pi z}})$ is genuinely (not merely asymptotically) small, and the
right-hand side is a **convergent** expression — the Poisson-harmonic tail, not a divergent series. Hence the zeros are
obtained to arbitrary precision by iterating this convergent fixed-point equation, with no resummation. Setting $R=0$
recovers the one-line law above. Verified to $10^{-12}$ for $n=6..16$ (the floor is the reference-zero precision); the
only truncation is the finite harmonic cut $m\le M$, whose residual $O(e^{-2(\sqrt M-1)\sqrt{\pi z}})$ falls as
$M$ grows ($\approx10^{-3}$ at $n=1$, $m=5$). *Source: `numerics/ch07_zero_convergent.py`.*

**Remark 9.3.2a (zeta-content of the zero law: even zetas are a Bernoulli redressing, added 2026-11-07).** Writing
the zero-series coefficients of (9.25) in the even-zeta basis confirms — at the level of the zeros themselves — the
purity of Theorem 9.1:

$$
\frac{\pi^2}{45}=\frac{2}{15}\zeta(2),\qquad
\frac{2\pi^2}{15}=\frac45\zeta(2),\qquad
\frac{\pi^2(105+32\pi^2)}{630}=\zeta(2)+\frac{32}{7}\zeta(4),
$$

and in general every coefficient of $Z(x)$ lies in $\sqrt\pi\,\mathbb Q[\pi]$. Since $\zeta(2n)=q_n\pi^{2n}$ with
$q_n\in\mathbb Q$, the "zeta" entries are **rationally equivalent to powers of $\pi$** — a redressing, not an
independent transcendental datum. Consequently the on-axis zero set depends on *no* transcendental constant except
$\pi$ (and $n$); the odd/half-integer zetas, $\gamma$, and the zeta-zero heights remain confined to the small-$z$ face
and the Möbius lift (§9.4.3). No relation *among* zeta values can be extracted from the zeros: the even zetas are
already fixed as $q_n\pi^{2n}$, so writing out $N$ zeros yields $N$ equations on zero unknown zeta data ($0=0$).
This sharpens Theorem 9.1 from "the amplitude is zeta-free" to "the zero set is zeta-free".

**Remark 9.3.2b (the zero law, originally closed to $z^{-5/2}$, added 2026-11-07; now closed to $z^{-9/2}$ by Remark 9.3.2c, 2026-11-09).** *Caveat up front:* the main display (9.25c) below lists the **naive** coefficients
$c_2=\tfrac{105+32\pi^2}{10080}$, $c_{5/2}=0$; the **self-consistent** values (powers of $z_n$ itself) are recorded in
the erratum immediately below (9.25c′) and closed through $z^{-9/2}$ in Remark 9.3.2c — do not quote (9.25c)'s $c_2,c_{5/2}$
as final. Solving the convergent equation
(9.25a) — equivalently $\Theta(z_n)=(n+\tfrac12)\pi+(-1)^n\arcsin R$ — perturbatively in $1/z_n$, using the phase
coefficients $\varphi_1=\tfrac{\sqrt\pi}{12}$, $\varphi_2=0$, $\varphi_3=-\tfrac{\pi^{3/2}}{180}-\tfrac{\sqrt\pi}{576}$,
$\varphi_4=-\tfrac{\pi}{60}$ of (9.11)/(9.19), gives the *closed* refinement of the one-line law $z_n=\tfrac\pi4(n+\tfrac12)^2-\tfrac1{12}+O(1/z_n)$:

$$
z_n=\frac\pi4\Bigl(n+\tfrac12\Bigr)^2-\frac1{12}+\frac{\pi}{180}z^{-1}+\frac{\sqrt\pi}{60}z^{-3/2}
+\frac{105+32\pi^2}{10080}z^{-2}+0\cdot z^{-5/2}+O(z^{-3}),
\tag{9.25c}
$$

all four displayed coefficients rational in $\sqrt\pi,\pi$ (purity preserved, cf. Remark 9.3.2a), and the
$z^{-5/2}$ coefficient **exactly zero** — the same vanishing pattern as the $z^{-1/2}$ of Remark 9.3.7a and the
$b_1=0$ of (9.25). *Independently verified on the reference zeros $n=1..20$* ($dps=40$): after subtracting
$\tfrac\pi4(n+\tfrac12)^2-\tfrac1{12}+c_1z^{-1}+c_{3/2}z^{-3/2}+c_2z^{-2}$ the residual decays as $z^{-3}$ with no
surviving $z^{-5/2}$ (the product residual$\times z^3$ shows no $z^{1/2}$ growth), confirming
$c_1=\tfrac\pi{180}$, $c_{3/2}=\tfrac{\sqrt\pi}{60}$, $c_2=\tfrac{105+32\pi^2}{10080}$, $c_{5/2}=0$
(`numerics/ch09_zerolaw_higher_order_check.py`). The closure stops at $z^{-5/2}$: the next coefficient $c_3$ closes only once the phase
coefficient $\varphi_7$ is known, and beyond $c_3$ the series is Gevrey (divergent), the fitted values
already large ($c_3\approx-0.45$, the $z^{-7/2}$ coefficient $\approx-130$) — so (9.25c) must be read as an
*asymptotic* law, of which only the displayed four coefficients ($c_1,c_{3/2},c_2,c_{5/2}=0$) are closed; those four
coincide with the argument-space series (9.25) to the corresponding order.

**Erratum (2026-11-07, `numerics/ch13_zero_series_next.py`).** Displays (9.25c) above list the *naive*
coefficients $c_2=\frac{105+32\pi^2}{10080}$, $c_{5/2}=0$, obtained by the substitution $T^{-m}=(4\pi z)^{-m/2}$
with $T^2$ set equal to $4\pi z$. Since $T^2=4\pi(z_n+\tfrac1{12}-D)\ne4\pi z_n$ (the $-\tfrac1{12}$ offset), the
lower $T$-terms correct the higher $z$-powers, and the *self-consistent* law (powers of $z_n$ itself) is
$$
c_1=\tfrac{\pi}{180},\quad c_{3/2}=\tfrac{\sqrt\pi}{60},\quad
c_2=\tfrac{96\pi^2-14\pi+315}{30240},\quad c_{5/2}=-\tfrac{\sqrt\pi}{480},\quad
c_3=-\Bigl(\tfrac{\pi^3}{210}+\tfrac{11\pi^2}{18144}+\tfrac{1079\pi}{25920}+\tfrac1{576}\Bigr).
$$
The difference $c_2^{\rm naive}-c_2^{\rm self}=\tfrac{\pi}{2160}=0.001454\ldots$ is confirmed against high-precision
zeros ($dps=40$, $n=16..80$): $R_2(n)$ approaches $0.0402943\ldots$, *not* $0.0417487\ldots$. $c_1,c_{3/2}$ are
unaffected (they agree in both conventions); the earlier $n=1..20$ check used 10-digit reference zeros and could not
resolve the $1.45\times10^{-3}$. The next phase coefficient $\varphi_7=\frac{2875}{1327104}\sqrt\pi+\frac{575}{13824}\pi^{3/2}
+\frac{221}{302400}\pi^{5/2}+\frac1{210}\pi^{7/2}=0.509936126\ldots$ closes $c_3$ as above; beyond it the series is Gevrey.

**Remark 9.3.2c (the zero law, closed to $z^{-9/2}$, and the phases through $\varphi_{10}$, added 2026-11-09).**
Extending the self-consistent reversion of Remark 9.3.2b two further orders (through $d_9$, which requires
$\varphi_9,\varphi_{10}$) closes the remaining coefficients to $z^{-9/2}$:

$$
c_{7/2}=-\frac{\pi^{5/2}}{15}-\frac{\pi^{3/2}}{21600}-\frac{383\sqrt\pi}{4608}=-1.3138055\ldots,
\qquad
c_4=-\frac{4\pi^4}{297}+\frac{149\pi^3}{113400}-\frac{81617\pi^2}{362880}+\frac{17617\pi}{1555200}-\frac{215}{4608}=-3.5020553\ldots,
$$

$$
c_{9/2}=\frac{67\pi^{5/2}}{3150}+\frac{7\pi^{3/2}}{518400}+\frac{43597\sqrt\pi}{1658880}=0.4187393\ldots .
\tag{9.25d}
$$

**Erratum to an earlier note:** the value $c_4=+0.074\ldots$ quoted in the 2026-11-07 note was **wrong** — it was
obtained with only $d_2,\dots,d_7$ in the fixed-point reversion and misses the direct $d_8(4\pi)^{-4}$ term, which is
invisible at $z^{-4}$ until $\varphi_9$ is supplied. The corrected value is the $-3.5020553\ldots$ displayed above
(confirmed against ground-truth zeros: $\mathrm{res}\,z^4\to-3.50$, decisively away from $+0.074$). The phase
coefficients completing this order are (all exact; $\varphi_6$ was previously unrecorded in this chapter, and
$\varphi_7$ is the closed form already quoted in the Remark 9.3.2b erratum above):

$$
\varphi_6=\frac{\pi}{360},\qquad
\varphi_8=\frac{\pi^3}{15}+\frac{239\pi}{2880},
$$

$$
\varphi_9=\frac{4\pi^{9/2}}{297}-\frac{23\pi^{7/2}}{15120}+\frac{233159\pi^{5/2}}{1036800}-\frac{13097\pi^{3/2}}{995328}+\frac{1482919\sqrt\pi}{31850496}=6.1849257\ldots,
\qquad
\varphi_{10}=-\frac{13\pi^3}{540}-\frac{773\pi}{25920}.
$$

Purity ($\sqrt\pi\,\mathbb Q[\pi]$) is preserved throughout: even-index $\varphi_k$ are pure $\mathbb Q[\pi]$, the
$c_{k}$ run $\dots,c_{7/2}\approx-1.31,\ c_4\approx-3.50,\ c_{9/2}\approx+0.42$ (a local dip), and the growth is in the
*integer* subsequence ($c_5\approx+83$). *Source: `numerics/ch13_c72_phi8_2026-11-09.py`,
`numerics/ch13_phi9phi10_c92_2026-11-09.py` (sympy exact + mpmath dps 40, confirmed against ground-truth zeros
$n=12\dots144$).*

### 9.3.3 The complete coefficient machine and the recursion chain

**General closed form of the tower (all $\Phi_k$).** The two reproductions above are the $k=1,2$
instances of a single coefficient machine. In the variable $t=z^{-1/2}$, with
$\varphi=\arg C=\sum_{j\ge1}\varphi_j t^j$ and $\ell=\log|C|=\sum_{j\ge1}\lambda_j t^j$, the generator
(9.6) yields

$$
\Phi_k(T)=\lambda_k+\sum_{m=1}^{k}\frac{g^{(m)}(T)}{m!}\,[t^k]\Bigl(\sum_{j\ge1}\varphi_j t^j\Bigr)^m,
\qquad
g^{(m)}=(1+T^2)\,\tfrac d{dT}g^{(m-1)},\quad g^{(0)}=-\tfrac12\ln(1+T^2),
\tag{9.9}
$$

where $g^{(m)}(T)$ is $\tfrac{d^m}{d\theta^m}\log\cos\theta$ rewritten in $T=\tan\theta$ via
$\tfrac d{d\theta}=(1+T^2)\tfrac d{dT}$; hence $g^{(1)}=-T$, $g^{(2)}=-(1+T^2)$,
$g^{(3)}=-2T(1+T^2)$, $g^{(4)}=-2(1+T^2)(1+3T^2)$ — $g^{(m)}$ has parity $m\bmod2$ and degree
exactly $m$ (leading coefficient $-(m-1)!$). The leading coefficient is read off immediately: only
$m=k$ reaches $T^k$, so $[T^k]\Phi_k=\tfrac{[T^k]g^{(k)}}{k!}\varphi_1^k=-\tfrac1k\varphi_1^k
=-\tfrac{(\sqrt\pi/12)^k}{k}\neq0$ — the $\deg\Phi_k=k$ claim of Theorem 9.1 in closed form.

**The recursion chain $C[n]\to\gamma_n\to s_n\to c_k\to(\lambda_k,\varphi_k)\to\Phi_k$.** Every
ingredient of (9.9) is generated recursively from the *one* coefficient sequence $C[n]$ of
[Definition 1.1](01_Introduction.md#12-the-coefficient-sequence-cn). Write
$\Gamma^*(x)=\sum_{n\ge0}\gamma_n x^{-n}$ and $1/\Gamma^*(x)=\sum_{n\ge0}s_n x^{-n}$ ($\gamma_0=s_0=1$).
By [Remark 1.5a](01_Introduction.md) ($Y_e(z)=\Gamma^*(1/z)$) and the $Y_e$-series, the Stirling
coefficients $\gamma_n$ *are* the $Y_e$/$C[n]$ coefficients, and inversion is an elementary convolution:

$$
\gamma_n=\frac{2^n}{\sqrt\pi}\,C[2n]\,\Gamma(n+\tfrac12),\qquad
s_n=-\sum_{j=1}^{n}\gamma_j\,s_{n-j}\quad(n\ge1).
\tag{9.10}
$$

This carries the Nemes sequence into the rational $s_n=(1,-\tfrac1{12},\tfrac1{288},\tfrac{139}{51840},\dots)$
of (9.3). Substituting the Stirling argument $x_1=\sqrt{z/2\pi}\,e^{i\pi/4}$ into $1/\Gamma^*$ and
multiplying by the saddle factor $e^{-1/(24z)}$ (the $r=0$ term, plus its Bernoulli shifts $r\ge1$),

$$
C(z)=\frac{1}{\Gamma^*(x_1)}\,e^{-1/(24z)},\qquad
c_k=\sum_{\substack{j,r\ge0\\ j+2r=k}} s_j\,(2\pi)^{j/2}\,e^{-ij\pi/4}\,\frac{(-1)^r}{24^r\,r!},
\tag{9.11}
$$

and the tower closes as $\lambda_k+i\varphi_k=[t^k]\log\bigl(1+\sum_{j\ge1}c_j t^j\bigr)$. Thus the
entire $\Phi$-tower is recursive from Nemes' recurrence (Definition 1.1); the only genuinely
transcendental datum entering is the Gaussian constant $\sqrt\pi$ (all $C[2n]\in\mathbb Q$, and the
$\Gamma(n+\tfrac12)$ factors absorb into half-integer $\pi$-powers). The chain is

$$
C[n]\ \xrightarrow{\ \text{(Def.\ 1.1)}\ }\ \gamma_n\ \xrightarrow{\ \text{(9.10) convolution}\ }\ s_n
\ \xrightarrow{\ x\mapsto x_1,\ e^{-1/(24z)}\ }\ c_k
\ \xrightarrow{\ \log\ }\ (\lambda_k,\varphi_k)\ \xrightarrow{\ \text{(9.9)}\ }\ \Phi_k(T).
$$

### 9.3.4 The $Y_e$-form and the incomplete-gamma decomposition

Since $Y_e(u)=\Gamma^*(1/u)$ ([Remark 1.5a](01_Introduction.md)), the amplitude $C(z)$ of (9.11) is
*exactly* the reciprocal of the even extension at the saddle-reciprocal point $1/x_1=\sqrt{2\pi/z}\,e^{-i\pi/4}$:

$$
C(z)=\frac{e^{-1/(24z)}}{\Gamma^*(x_1)}=\frac{e^{-1/(24z)}}{Y_e\bigl(\sqrt{\tfrac{2\pi}{z}}\,e^{-i\pi/4}\bigr)},\qquad x_1=\sqrt{\tfrac{z}{2\pi}}\,e^{i\pi/4}.
\tag{9.12}
$$

(Here $Y_e$ is continued to the fourth quadrant via $Y_e(-u)=1/Y_e(u)$; the Stirling series
$\Gamma^*(x)=\sum_{n\ge0}\gamma_n x^{-n}$ of (9.10) is valid for $|\arg x|\le\tfrac\pi2$, which covers
$\arg x_1=\tfrac\pi4$.) Because $Y_e(u)=\sum_{k\ge0}\gamma_k u^k$ is a divergent Stirling series,
[Definition 2.16](02_Ye_Function.md#28-the-incomplete-even-extension-y_ezm) splits it *exactly*, for every
$m$, into a principal part plus the **incomplete even extension** $Y_e(u,m)=\sum_{k\ge m}\gamma_k u^k$:

$$
C(z)=\frac{e^{-1/(24z)}}{\displaystyle\sum_{k=0}^{m-1}\gamma_k\,(2\pi)^{k/2}z^{-k/2}e^{-ik\pi/4}\;\;+\;\;Y_e\bigl(\sqrt{\tfrac{2\pi}{z}}\,e^{-i\pi/4},\,m\bigr)}.
\tag{9.13}
$$

By [Theorem 2.19](02_Ye_Function.md#284-hypergeometricu-representation) the incomplete tail $Y_e(u,m)$ is a
Lambert-$W$ integral of two upper incomplete Gammas (via
$U(\tfrac12+m,\tfrac12+m,\chi)=e^{\chi}\Gamma(m-\tfrac12,\chi)$, DLMF 13.6.5), so the
"complete $\to$ incomplete" transition is *precisely* the truncation of the Stirling series at order $m$:
the $\gamma_k$ ($k<m$, i.e. the Nemes $C[2k]$) form the principal part and the remainder is carried by
$\Gamma(m-\tfrac12,\cdot)$. In this form the exact collapse (9.5) reads, for real $z>0$,

$$
\operatorname{Log}\mathcal F=-2\sqrt{\pi z}-\tfrac12\log z+\log(\sqrt2\,\pi^2)-\tfrac1{24z}
-\log\Bigl|Y_e\bigl(\sqrt{\tfrac{2\pi}{z}}e^{-i\pi/4}\bigr)\Bigr|
+\log\cos\Bigl(2\sqrt{\pi z}-\arg Y_e\bigl(\sqrt{\tfrac{2\pi}{z}}e^{-i\pi/4}\bigr)\Bigr)+(\text{exp.\ small}),
\tag{9.14}
$$

i.e. beyond the elementary block $-2\sqrt{\pi z}-\tfrac12\log z-\tfrac1{24z}+\log(\sqrt2\pi^2)$, the whole
$\operatorname{Log}\mathcal F$ **is** the logarithm and argument of the single even-extension function $Y_e$ at
the saddle-reciprocal point; the $m$-th-order incomplete remainder is an incomplete Gamma
$\Gamma(m-\tfrac12,\cdot)$ — the same Nemes $C[n]$ data, written through the incomplete Gamma instead of the
power series.

> **Reading-A caveat (corrected 2026-11-05).** The amplitude in (9.14) is Reading A,
> $C=e^{-1/(24z)}/\Gamma^*(x_1)$, which differs from the exact amplitude $X$ (Reading B, §9.3.5) by
> $\log X-\log C=\frac{\sqrt\pi}{576}(1-i)z^{-3/2}+(\frac1{576}-\frac{i\pi}{60})z^{-2}+O(z^{-5/2})$ (9.19).
> Hence the residual in (9.14) is **$O(z^{-3/2})$, not "$(\text{exp.\ small})$"**: (9.14) is exact only through
> $z^{-1}$. The "$m$-th-order incomplete remainder $\Gamma(m-\frac12,\cdot)$" controls only the *truncation* of
> the Stirling series, not the saddle-curvature defect that separates Reading A from Reading B. The genuinely
> exponentially-small (convergent) form is Theorem 9.3.6 (§9.3.6), whose amplitude $\mathcal C=X$ is a convergent
> integral, not a Stirling series.

**The "$(\text{exp.\ small})$" term, closed to leading order.** It is *not* the incomplete-Gamma tail of
(9.13): that tail is the **algebraic** remainder $O(z^{-m/2})$ of the Stirling series, whereas the
"$(\text{exp.\ small})$" of (9.14) is the **exponentially-small** tower of the $m\ge2$ harmonics plus the
$O(e^{-z})$ endpoint. Writing the complete trans-series (8.4.8.1) as
$\mathcal F=\sum_{m\ge1}H_m+O(e^{-z})$ with the $m$-th harmonic
$H_m=\sqrt2\,\pi^2z^{-1/2}e^{-2\sqrt{\pi m z}}\cos(2\sqrt{\pi m z})\,C_m(z)$ — where $C_m$ is the
$m$-dependent Stirling dressing below, $C_1=C$ — one has

$$
(\text{exp.\ small})=\log\Bigl(1+\sum_{m\ge2}\frac{H_m}{H_1}\Bigr)+O(e^{-z}),
$$

whose leading (subleading-exponential) term is the $m=2$ ratio

$$
\frac{H_2}{H_1}=e^{-2(\sqrt2-1)\sqrt{\pi z}}\;\frac{\cos\bigl(2\sqrt{2\pi z}\bigr)}{\cos\bigl(2\sqrt{\pi z}\bigr)}
\;\frac{C_2(z)}{C_1(z)},\qquad
\frac{C_2}{C_1}=1+\frac{\sqrt\pi\,(\sqrt2-1)}{12}\,(-1+i)\,z^{-1/2}+O(z^{-1}),
$$

triggered by $e^{-2(\sqrt2-1)\sqrt{\pi z}}=e^{-0.8284\sqrt{\pi z}}$ and carrying its own algebraic
$z^{-1/2}$ dressing. **The $m$-dependence of $C_m$ (correction to the "same amplitude" reading).**
Proposition B5 makes only the *leading* Gaussian amplitude $A_m=\pi^2/\sqrt{2z}$ exact and
$m$-independent; the Stirling dressing *does* depend on $m$ through the saddle
$x_m=\sqrt{z/(2\pi m)}\,e^{i\pi/4}$, giving

$$
C_m(z)=\sum_{k\ge0}c_k^{(m)}z^{-k/2},\qquad
c_k^{(m)}=\sum_{j+2r=k}s_j\,(2\pi m)^{j/2}\,e^{-ij\pi/4}\,\frac{(-1)^r}{24^r\,r!},
$$

i.e. $\operatorname{Re}c_1^{(m)}=-\frac{\sqrt{2\pi m}}{12}$ (scales as $\sqrt m$),
$\operatorname{Re}c_2^{(m)}=-\frac1{24}$ ($m$-independent Bernoulli term) and
$\operatorname{Im}c_2^{(m)}=-\frac{\pi m}{144}$. For $m=2$:

$$
c_1^{(2)}=\tfrac{\sqrt{2\pi}}{12}(-1+i),\qquad c_2^{(2)}=-\tfrac1{24}-i\tfrac{\pi}{72}.
$$

*Verified* to $10^{-7}$ against the exact $m=2$ harmonic $-2\operatorname{Im}T_2$ at its pure points
$2\sqrt{2\pi z}=k\pi$ ($c_0^{(2)}=0.99996$, $c_1^{(2)}=-0.2075$ vs $-\sqrt{2\pi}/12=-0.2089$;
`numerics/ch09_exp_small_C2.py`, `ch09_extract_Cm_fit.py`, dps 60).

**Lemma 9.3a (closed Bernoulli form of the amplitude).** *(Relabelled from "Lemma 9.3" on 2026-11-25 to avoid colliding with the section label §9.3.)* *With $x_1=\sqrt{z/(2\pi)}\,e^{i\pi/4}$ and $B_{2n}$ the
Bernoulli numbers, the logarithm of the amplitude $C(z)=e^{-1/(24z)}/\Gamma^*(x_1)$ of (9.11) has the closed form*

$$
\log C(z)=-\frac{1}{24z}-\sum_{n\ge1}\frac{B_{2n}}{2n(2n-1)}\Bigl(\frac{z}{2\pi}\Bigr)^{(1-2n)/2}e^{i(1-2n)\pi/4},
\tag{9.15}
$$

*equivalently*

$$
C(z)=\exp\Bigl(-\frac{1}{24z}-\sum_{n\ge1}\frac{B_{2n}}{2n(2n-1)}\Bigl(\frac{z}{2\pi}\Bigr)^{(1-2n)/2}e^{i(1-2n)\pi/4}\Bigr).
$$

*Proof.* [Theorem 2.8](02_Ye_Function.md#251-exponential-formula-bernoulli-numbers) states
$\log Y_e(1/z)=\sum_{n\ge1}\frac{B_{2n}}{2n(2n-1)}z^{1-2n}$; since $Y_e(1/z)=\Gamma^*(z)$
([Remark 1.5a](01_Introduction.md)) this is $\log\Gamma^*(x)=\sum_{n\ge1}\frac{B_{2n}}{2n(2n-1)}x^{1-2n}$.
Substituting $x=x_1$ gives $x_1^{1-2n}=(z/(2\pi))^{(1-2n)/2}\,e^{i(1-2n)\pi/4}$, and
$\log C=-\log\Gamma^*(x_1)-\tfrac1{24z}$ follows from $C=e^{-1/(24z)}/\Gamma^*(x_1)$ (9.12). $\square$

**The $\zeta(2n)$ form; the OS2 / power-of-$\pi$ structure made closed.** Substituting Euler's identity
$B_{2n}=(-1)^{n+1}\frac{2\,(2n)!\,\zeta(2n)}{(2\pi)^{2n}}$, each term of (9.15) becomes an *even-zeta value* times a
*half-integer power of $\pi$* and a fixed eighth root of unity:

$$
-\frac{B_{2n}}{2n(2n-1)}\Bigl(\frac{z}{2\pi}\Bigr)^{(1-2n)/2}e^{i(1-2n)\pi/4}
=(-1)^{n}\,\frac{2\,(2n)!}{2n(2n-1)}\,\frac{\zeta(2n)}{(2\pi)^{(2n+1)/2}}\;z^{(1-2n)/2}\,e^{i(1-2n)\pi/4}.
$$

Because $\zeta(2n)=q_n\,\pi^{2n}$ with $q_n\in\mathbb Q$, the $\pi$-power collapses to
$\pi^{2n-(2n+1)/2}=\pi^{(2n-1)/2}=\sqrt\pi\,\pi^{n-1}$; and $e^{i(1-2n)\pi/4}=\pm(1\pm i)/\sqrt2$ (an eighth root
of unity, since $1-2n$ is odd). Hence every coefficient of $\log C$ is a $\mathbb Q$-linear combination of
$\sqrt\pi\,\pi^{n-1}(1\pm i)$-monomials, so $C(z)$ — and therefore $\log|C|$ and $\arg C$, i.e. the
$(\lambda_k,\varphi_k)$ of §9.3.3 — is a *pure function of the even zeta values*, with $\sqrt\pi$ as the only
transcendental datum. This is the closed form of the "OS2 / power-of-$\pi$ structure" of Problem 9.2.

**Leading coefficients recovered (check of (9.11)).** Writing $\log C=\sum_{k\ge1}l_k\,z^{-k/2}$, (9.15) gives
$l_1=\tfrac{\sqrt\pi}{12}(-1+i)$ (from $n=1$, $B_2=\tfrac16$), $l_2=-\tfrac1{24}$ (the saddle factor), and the
**Stirling-only** $l_3^{\rm Stirling}=-\tfrac{\pi^{3/2}}{180}(1+i)$ (from $n=2$, $B_4=-\tfrac1{30}$); explicitly
$l_1=-\tfrac{B_2}{2}\sqrt{2\pi}\,e^{-i\pi/4}=\tfrac{\sqrt\pi}{12}(-1+i)$ and
$l_3^{\rm Stirling}=-\tfrac{B_4}{12}(2\pi)^{3/2}e^{-3i\pi/4}=\tfrac1{360}\,2\sqrt2\,\pi^{3/2}\bigl(-\tfrac{1+i}{\sqrt2}\bigr)=-\tfrac{\pi^{3/2}}{180}(1+i)$.
The Bessel saddle curvature of §9.3.5 adds $\Delta l_3=\tfrac{\sqrt\pi}{576}(1-i)$, so the refined log-coefficient is
$l_3=-\tfrac{\pi^{3/2}}{180}(1+i)+\tfrac{\sqrt\pi}{576}(1-i)$. Exponentiating
$C=\exp(\log C)=1+l_1z^{-1/2}+(l_2+\tfrac12l_1^2)z^{-1}+(l_3+l_1l_2+\tfrac16l_1^3)z^{-3/2}+\cdots$:

$$
c_1=l_1=\tfrac{\sqrt\pi}{12}(-1+i),\qquad
c_2=l_2+\tfrac12l_1^2=-\tfrac1{24}-i\tfrac{\pi}{144},\qquad
c_3=l_3+l_1l_2+\tfrac16l_1^3=\Bigl(\tfrac{\sqrt\pi}{192}-\tfrac{139\pi^{3/2}}{25920}\Bigr)-i\Bigl(\tfrac{\sqrt\pi}{192}+\tfrac{139\pi^{3/2}}{25920}\Bigr),
$$

using $l_1^2=-i\pi/72$, $l_1l_2=\tfrac{\sqrt\pi}{288}(1-i)$ and $l_1^3/6=\tfrac{\pi^{3/2}}{5184}(1+i)$ (with
$-\tfrac1{180}+\tfrac1{5184}=-\tfrac{139}{25920}$), so the **refined** amplitude coefficient carries the
$\tfrac{\sqrt\pi}{192}=\tfrac{\sqrt\pi}{288}+\tfrac{\sqrt\pi}{576}$ prefactor. These reproduce $c_1,c_2$ of (9.11)
*exactly*, and $c_3$ matches the closed form of Problem 9.4: the $-i\tfrac{\pi}{144}$ (quadratic) and the
$\tfrac{139\pi^{3/2}}{25920}$ pieces are cross-terms of the exponentiation, **not** new $\log$-coefficients (the
$\log$-data is only $\{l_1,l_2,l_3\}\subset\mathbb Q[\sqrt\pi,\pi^{3/2}]$).

**Remark 9.3.4 ($\lambda_3,\varphi_3$ are log-coefficients; $c_3$ is the amplitude coefficient).** The $z^{-3/2}$
coefficients of $\log|C|$ and $\arg C$ are the *logarithmic* coefficient $l_3=\lambda_3+i\varphi_3$ of (9.15), and
the Bessel saddle curvature of §9.3.5 **splits** the previously-coincident pair:

$$
\lambda_3=-\tfrac{\pi^{3/2}}{180}+\tfrac{\sqrt\pi}{576}=-0.027858,\qquad
\varphi_3=-\tfrac{\pi^{3/2}}{180}-\tfrac{\sqrt\pi}{576}=-0.034012,
$$

whereas the full amplitude coefficient at order $z^{-3/2}$ is
$c_3=l_3+l_1l_2+\tfrac16l_1^3=\bigl(\tfrac{\sqrt\pi}{192}-\tfrac{139\pi^{3/2}}{25920}\bigr)-i\bigl(\tfrac{\sqrt\pi}{192}+\tfrac{139\pi^{3/2}}{25920}\bigr)$,
with $\operatorname{Re}c_3=-0.02063$, $\operatorname{Im}c_3=-0.03909$, $|c_3|=0.04420$ (versus the Stirling-only
$c_3^{\rm Stirling}$ with $\tfrac{\sqrt\pi}{288}$, $\operatorname{Re}c_3=-0.02371$, $|c_3|=0.04312$). $\lambda_k,\varphi_k$
coincide with $\operatorname{Re}c_k,\operatorname{Im}c_k$ **only** for $k=1$ (no cross-terms below $z^{-3/2}$); at $k=3$
the amplitude picks up the cross-terms $l_1l_2+\tfrac16l_1^3$ *and* the saddle curvature breaks the former Stirling
equality $\lambda_3=\varphi_3$. This settles the old "$\operatorname{Re}c_3$ ($0.047$ vs $\dots$)" / "$c_4$ mismatch"
discrepancy of the notes: the "$0.047$" was $|c_2|=\sqrt{(1/24)^2+(\pi/144)^2}$ (a **different order**, $z^{-1}$),
the genuine Stirling$\to$refined move is $0.0431\to0.0442$ ($\sim2.6\%$, not $9\%$), and $\lambda_3,\varphi_3$ are
log-coefficients, **not** $\operatorname{Re}c_3,\operatorname{Im}c_3$.

### 9.3.5 Bessel refinement: the exact saddle factor, and why $\lambda_3\neq\varphi_3$

**Two readings of the amplitude.** The collapse $C(z)=e^{-1/(24z)}/\Gamma^*(x_1)$ of (9.11) is the **Gaussian**
(Stirling) reading of the amplitude, here called *Reading A*. The substitution $x=s\sqrt{z/(2\pi)}$, $s=St$ with
$S=e^{i\pi/4}$, $u=\sqrt{2\pi z}$ turns the phase of the $m=1$ integral into $p(s)=is-1/s$ with
$p(St)=S^3(t+1/t)$; since $\int_C s^{-a}e^{u\,p(s)}ds=2s_1^{1-a}K_{a-1}\bigl(2ue^{-i\pi/4}\bigr)$ and $K_{1/2}$
is elementary, **every** monomial is a half-integer modified Bessel $K_{n+1/2}$, not a bare Gaussian. The exact
amplitude is therefore (*Reading B*)

$$
X(z)=\sum_{n\ge0}r_n\,x_1^{-n}\,P_n\bigl(2\sqrt{2\pi z}\,e^{-i\pi/4}\bigr),\qquad
r=\Bigl(1,-\tfrac1{12},\tfrac1{288},\tfrac{139}{51840},-\tfrac{571}{2488320},\dots\Bigr),
$$

with $P_n$ the Bessel polynomials ($K_{n+1/2}(w)=\sqrt{\pi/(2w)}\,e^{-w}P_n(w)$) and
$x_1^{-n}=(2\pi)^{n/2}z^{-n/2}e^{-in\pi/4}$. **Reading A is Reading B with every $P_n$ ($n\ge1$) reduced to its
leading $1$** — i.e. $e^{-1/(24z)}$ is *only the $z^{-1}$ curvature, truncated*: the exact saddle factor carries
further half-integer-power curvature $z^{-(n+1)/2}$ that the collapse discards.

**The full saddle factor.** Writing $\mathcal S(z):=X(z)\,\Gamma^*(x_1)$ (the exact amplitude divided by Reading A's
$\Gamma^*$-part), its logarithm closes as

$$
\boxed{\;\log\mathcal S(z)=-\frac{1}{24z}+\frac{\sqrt\pi}{576}(1-i)\,z^{-3/2}
+\Bigl(\frac1{576}-\frac{i\pi}{60}\Bigr)z^{-2}+O(z^{-5/2}).\;}
$$

Read off the Bessel series directly (all verified to $<10^{-62}$ by `sympy`, and $c_3$ independently to
$5\times10^{-6}$ by Richardson-extrapolated quadrature over $z=20$–$1300$):

1. **$z^{-1}$:** the only $z^{-1}$ curvature is the $n=1$ term, $r_1x_1^{-1}\cdot\frac1w=-\frac1{12}\cdot\frac12\,z^{-1}=-\frac1{24z}$ — exact; there are no other $z^{-1}$ pieces.
2. **$z^{-3/2}$:** the $n=2$ curvature $r_2x_1^{-2}\cdot\frac3w$ is the first correction the collapse misses; its *net* contribution to $\log\mathcal S$ (and, folded through the exponentiation, to $c_3$) is $\tfrac{\sqrt\pi}{576}(1-i)\,z^{-3/2}$.
3. **$z^{-2}$:** the $n=1,k=2$ and $n=3,k=1$ curvature give $\tfrac1{576}-\tfrac{i\pi}{60}$.

**The split.** Because $\Delta l_3=\tfrac{\sqrt\pi}{576}(1-i)$ has real part $+\tfrac{\sqrt\pi}{576}$ and imaginary
part $-\tfrac{\sqrt\pi}{576}$, the saddle curvature moves $\lambda_3$ and $\varphi_3$ *apart*:

$$
\lambda_3=\lambda_3^{\rm Stirling}+\tfrac{\sqrt\pi}{576}=-\tfrac{\pi^{3/2}}{180}+\tfrac{\sqrt\pi}{576},\qquad
\varphi_3=\varphi_3^{\rm Stirling}-\tfrac{\sqrt\pi}{576}=-\tfrac{\pi^{3/2}}{180}-\tfrac{\sqrt\pi}{576},
$$

and equally $c_3=c_3^{\rm Stirling}+\tfrac{\sqrt\pi}{576}(1-i)$ with
$|\Delta c_3|=\tfrac{\sqrt{2\pi}}{576}=0.004352$, i.e. $|c_3|:0.0431\to0.0442$ ($2.6\%$, **not** $9\%$). The
refinement is *ring-safe*: it is a rational prefactor inside the same $\pi^{k/2}$ power, so it cannot break the
$\pi^{k/2}\mathbb Q[T]$ structure of Problem 9.2. *Source: numerics/ch09_LogF_c3_saddle.py; Chapter 8
§8.4.7 (updated 2026-11-04).*

### 9.3.6 The exact (convergent) cosine form

The $Y_e$-form (9.14) uses Reading A's amplitude ($C=e^{-1/(24z)}/\Gamma^*(x_1)$), so it is **not exact**: by
§9.3.5 the true amplitude is Reading B's $X=\mathcal S/\Gamma^*(x_1)$, and

$$
\log X-\log C=\frac{\sqrt\pi}{576}(1-i)\,z^{-3/2}+\Bigl(\frac1{576}-\frac{i\pi}{60}\Bigr)z^{-2}+O(z^{-5/2}),
\tag{9.19}
$$

an **algebraic** residual $O(z^{-3/2})$ — not the "$(\text{exp.\ small})$" printed in (9.14), which therefore
holds only through $z^{-1}$. The *genuinely* exponentially-small error belongs to a different, **convergent**
form obtained by starting the Abel–Plana/Poisson decomposition at $x=0$ (where $f_z$ is flat), rather than at
$x=1$.

**Theorem 9.3.6 (flat-at-zero Poisson cosine) — theorem (sketch).** *Let
$f_z(x)=\pi^2x^{-3/2}e^{-z/x}\bigl(\sqrt{2\pi}\,\Gamma^*(x)\bigr)^{-1}$, flat at $0^+$ (all derivatives vanish;
Thm 8.8.1). Poisson summation from $0$ (equivalent to Thm 8.3.2 plus flatness) gives, on rotating to the
ray $\arg x=\frac\pi4$, where each term is absolutely convergent,*

$$
\mathcal F(z)=2\operatorname{Re}\sum_{m\ge1}\mathcal T_m,\qquad
\mathcal T_m=e^{i\pi/4}\int_0^\infty f_z(re^{i\pi/4})\,e^{2\pi i m\,r e^{i\pi/4}}dr .
\tag{9.20}
$$

*The geometric series in $m$ has ratio $e^{2\pi i re^{i\pi/4}}$ of modulus $e^{-\sqrt2\,\pi r}<1$ for $r>0$, so
it sums to the single integral*

$$
\mathcal F(z)=2\operatorname{Re}\,e^{i\pi/4}\int_0^\infty
\frac{f_z(re^{i\pi/4})}{e^{-2\pi i r e^{i\pi/4}}-1}\,dr .
\tag{9.21}
$$

*Define the exact amplitude $\mathcal C(z):=\sqrt2\,e^{\theta}e^{-i\theta}z^{1/2}\mathcal T_1/\pi^2$ (this is
Reading B's $X$ to all orders). Then the exact collapse (9.5) holds with the **convergent** amplitude
$\mathcal C=X$ in place of $C$:*

$$
\operatorname{Log}\mathcal F=-\theta-\tfrac12\log z+\log(\sqrt2\,\pi^2)
+\log|\mathcal C|+\log\cos(\theta+\arg\mathcal C)
+\log\Bigl(1+\frac{\sum_{m\ge2}\operatorname{Re}\mathcal T_m}{\operatorname{Re}\mathcal T_1}\Bigr),
\tag{9.22}
$$

*where now the final term is genuinely $O\bigl(e^{-2(\sqrt2-1)\sqrt{\pi z}}\bigr)$. Equivalently the exact zero
condition reads*

$$
\cos(\theta+\arg\mathcal C)=-\frac{\sum_{m\ge2}\operatorname{Re}\mathcal T_m}{|\mathcal T_1|}.
\tag{9.23}
$$

*Relation to Abel–Plana.* Theorem 9.3.6 is the **flat twin** of
[Theorem 8.3.2](08_Product_Formula_F.md#83-abelplana-form-and-the-oscillatory-part-m_2): the same base
object $\mathcal F$, the same Poisson/Abel–Plana engine, differing only in the index origin $x\in\{0,1\}$.
The $x=1$ start of 8.3.2 produces the $\gamma$-bearing endpoint tower
$E(z)=\tfrac{i}{z}+\tfrac{2\pi-i\gamma}{z^2}+\cdots$; the flat $x=0$ start here folds $E(z)$ into
$\mathcal T_1$, which is why the purity theorem of §9.4 is stated through this form rather than through
$R_0+R_1+M_2$.

*Status.* The identity (9.20)–(9.21) rests on the flatness theorem (Thm 8.8.1, proved) and the
Poisson-equivalence of the $x=0$ start with Theorem 8.3.2; the contour rotation is legitimate because $f_z$
is analytic in $\operatorname{Re}x>0$ and flat at $0^+$. Only the fixed-saddle uniformity of the rotation
(quoted as Lemma B elsewhere) is not re-proved here, so the label is *(sketch)*. *Verified* to
$12$–$13$ digits (`numerics/ch09_exact_cosine_check_2026-11-05.py`, dps 30):
$\mathcal F(1)=-0.2379734072073516$, $\mathcal F(2)=0.0249484954136972$, matching the Chapter-8 anchors
$\mathcal F(1)=-0.237973407207$, $\mathcal F(2)=0.024948495414$. Readout vs (9.19): $\Delta\log|\mathcal C|\cdot
z^{3/2}=0.00484$ ($z{=}40$), $0.00348$ ($z{=}160$), limit $\tfrac{\sqrt\pi}{576}=0.003077$; the $m=1$-only
$\operatorname{Log}$ error is $1.1\cdot10^{-8}$ at $z=160$ (rate $e^{-0.8284\sqrt{\pi z}}$), where (9.14) leaves
$6.0\cdot10^{-6}$. $\square$

**Consequence for the endpoint (Problem 9.3).** The $x{=}0$ start has no $x{=}1$ terminal, so the
$e^{-z}$ endpoint tower $E(z)=\tfrac{i}{z}+\tfrac{2\pi-i\gamma}{z^2}+\cdots$ is the *difference* between the
$x{=}1$ and $x{=}0$ starts — i.e. it is folded into the convergent $\mathcal T_1$ of (9.20) and need not be
tracked separately. The Euler-constant entry $\gamma$ of Problem 9.3 is therefore an artefact of splitting
$\mathcal F=R_0+R_1+M_2$ at $x=1$, not a datum of the cosine form (9.22).

**Caveat (real-axis, added 2026-11-06).** The identity (9.20)–(9.21) is a **real-axis** representation, not a
$z$-plane identity: $\mathcal F=2\operatorname{Re}w$ with $w$ holomorphic equals $\mathcal F$ only on
$\mathbb R_{>0}$ (and a small sector). Off the real axis the lower ray $\arg x=-\tfrac\pi4$ contributes a
dominant Stokes piece (there $|e^{-z/x}|$ grows, not decays) that is absent from (9.20)/(9.21). Measured: at
$z=3+20i$ the (9.21) integral gives $2.8\times10^{-10}$ (tracking $e^{-2\sqrt{2\pi\operatorname{Im}z}}$) while
$\mathcal F=-0.0427+0.0110i$; at the off-axis zero $2.720746+19.617889i$ it gives $4.35\times10^{-10}\neq0$.
The form is exact for the *on-axis* object (zeros on $\mathbb R_{>0}$, the real amplitude $\mathcal C=X$);
off-axis zeros (density $\rho$, §14.39) need the Abel–Plana form $R_0+R_1+M_2$.
*Source: `numerics/ch09_921_offaxis_defect_2026-11-06.py`.*

**Remark 9.3.1 (reflection-folded single-integral form, added 2026-11-07).** On the ray $\arg x=\tfrac\pi4$
the $\Gamma^*$-reflection reads

$$
\frac{1}{\Gamma^*(x)}=\Gamma^*(-x)\bigl(1-e^{2\pi i x}\bigr)
\tag{9.24a}
$$

(tag on the ray $\arg x=\tfrac\pi4$; see the sheet caveat below). The Bose denominator of (9.21) then cancels
*pointwise*,

$$
\frac{1-e^{2\pi i x}}{e^{-2\pi i x}-1}=e^{2\pi i x},
$$

because $1-e^{2\pi i x}=e^{2\pi i x}\bigl(e^{-2\pi i x}-1\bigr)$. Substituting into (9.21), the single integral
collapses to

$$
\boxed{\;\mathcal F(z)=2\operatorname{Re}\,e^{i\pi/4}\int_0^\infty
\frac{\pi^2\,x^{-3/2}\,e^{-z/x}}{\sqrt{2\pi}}\,\Gamma^*(-x)\,e^{2\pi i x}\,dr,\qquad x=re^{i\pi/4}.\;}
\tag{9.24}
$$

This is an **exact** identity — its integrand equals that of (9.21) pointwise — and it inverts the kernel of
(9.21): the $1/\Gamma^*(x)$ on $\arg x=\tfrac\pi4$ is traded for $\Gamma^*(-x)$ on $\arg(-x)=\tfrac{5\pi}4$,
and the entire "harmonic family" $1\big/(e^{-2\pi ix}-1)$ is absorbed into the one oscillatory factor
$e^{2\pi ix}=e^{-\sqrt2\,\pi r}\,e^{i\sqrt2\,\pi r}$, which is also what enforces convergence at $r\to\infty$.

**Caveat (sheet-dependence of the reflection sign).** The sign in (9.24a) is *not* uniform in the plane. On
the real axis $\operatorname{Re}x>0$ the same reflection reads
$\Gamma^*(-x)(1-e^{-2\pi i x})=1/\Gamma^*(x)$ (**minus** sign; verified to $10^{-31}$), whereas on the rotated
ray $\arg x=\tfrac\pi4$ it is (9.24a) with the **plus** sign. The $+/{-}$ pair are the two sides of a single
branch cut, exchanged by analytic continuation in $e^{\pm2\pi i x}$. Conflating them is the sign slip that
naturally arises when deriving (9.24) from the real-axis form of the reflection; the correct choice on the
Poisson ray is the plus sign. *Verified to $30$ digits (`numerics/ch07_reflection_ray.py`,
`numerics/ch07_routeB_final.py`).*

**Lemma 9.3.1a (residue bridge — corrected with a branch-cut monodromy term, 2026-11-07).** *For $z>0$ set
$f_z(x)=\pi^2 x^{x-2}e^{-x}e^{-z/x}/\Gamma(x)$ on $x>0$, with Fourier coefficients
$A_k(z)=\int_0^\infty f_z(x)e^{-2\pi ikx}\,dx$, and let $g_z$ be the integrand of (9.24). Then*

$$
A_k(z)=2\pi^2\int_0^1 K_0\bigl(2\sqrt{z(G_e(u)+2\pi ik)}\bigr)\,du\qquad(k\in\mathbb Z),\qquad
A_0=-F_K=2\pi^2\mathcal K(z),
\tag{9.24b}
$$

*and the lower real-axis block is*

$$
\boxed{\;L(z):=2\operatorname{Re}\int_{0(\text{below})}^{\infty}g_z(r)\,dr
=2\operatorname{Re}A_1(z)+F_H(z)-F_K(z).\;}
\tag{9.24c}
$$

*The correction to the naive (univalent) statement is the branch-cut monodromy*

$$
M(z)=-2\bigl(\operatorname{Re}A_1(z)-\mathcal F(z)\bigr),\qquad
\boxed{\;\mathcal F(z)=2\operatorname{Re}\int_{0(\text{below})}^{\infty}g_z(r)\,dr-2F_H(z)+M(z).\;}
\tag{9.24d}
$$

*Proof.* The pole contribution $-2F_H$ (residues $\operatorname{Res}_{x=n}\Gamma^*(-x)=i/(2\pi\Gamma^*(n))$, with
$n^{-3/2}/\Gamma^*(n)=\sqrt{2\pi}a_n$, $a_n=n^{n-1}e^{-n}/n!$) is correct. What the univalent deformation missed is
that the ray $\arg x=\tfrac\pi4$ and the lower axis $x=r-i\delta$ lie on **opposite sheets** of $\Gamma^*(-x)$: the
factor $(-x)^{1/2+x}$ has a branch cut along $x\in(0,\infty)$ with branch point $x=0$, and the monodromy
$(-x)^{1/2+x}\mapsto e^{2\pi i(1/2+x)}(-x)^{1/2+x}=-e^{2\pi ix}(-x)^{1/2+x}$ flips the residue sign $+i\to-i$ across
the cut. On the lower sheet $|e^{-2\pi ix}|=e^{-2\pi\delta}<1$, so $g_z^{(\text{below})}=f_z\sum_{j\ge0}e^{2\pi i(1-j)x}$
uniformly and $W_{\text{below}}=\overline{A_1}+A_0+\sum_{m\ge1}A_m$. Poisson summation gives
$\sum_{m\ge1}\operatorname{Re}A_m=\tfrac12\mathcal F$, and $A_0=-F_K$ (Thm 8.2.4), hence (9.24c); subtracting
$\mathcal F=F_H+F_K$ gives (9.24d). The closed form (9.24b) follows from $x=1/t$, (13.E13) and
$\int_0^\infty t^{-1}e^{-zt-a/t}dt=2K_0(2\sqrt{az})$. $\square$

*Verified to $10^{-30}$–$10^{-32}$ (`numerics/ch07_monodromy_A1.py`): the two-sheet sign, the residue flip,
$A_0=-F_K$, the closed form at $k=0,1$ against direct Fourier quadrature, and (9.24c)/(9.24d) at $z=1,2,4,5,10$.
The monodromy decays **exponentially**, $|M(z)|=O(z^{-1/2}e^{-2\sqrt{\pi z}}|\cos(2\sqrt{\pi z}+\varphi)|)$ — the
same Stirling envelope and frequency as $\mathcal F$ itself, not the power $z^{-3/2}$ the raw numbers suggest.*

**Remark 9.3.1b ($\Gamma^*$-multiplication, 2026-11-07).** Substituting
$\Gamma(w)=\Gamma^*(w)\sqrt{2\pi}\,w^{w-1/2}e^{-w}$ into the Gauss multiplication formula
$\prod_{k=0}^{n-1}\Gamma(z+\tfrac kn)=(2\pi)^{(n-1)/2}n^{1/2-nz}\Gamma(nz)$ absorbs every elementary prefactor into
one explicit constant:

$$
\prod_{k=0}^{n-1}\Gamma^*\!\big(z+\tfrac kn\big)=P_n(z)\,\Gamma^*(nz),\qquad
P_n(z)=n^{1/2-nz}(nz)^{nz-1/2}\,e^{(n-1)/2}\prod_{k=0}^{n-1}\big(z+\tfrac kn\big)^{1/2-z-k/n}.
$$

For $n=2$ this reads $\Gamma^*(z)\Gamma^*(z+\tfrac12)=e^{1/2}(2z/(2z+1))^z\Gamma^*(2z)$ (Legendre duplication).
*Verified to $10^{-35}$ for $n=2,4,8,16$ (`numerics/ch07_mult_formula.py`). Negative consequence:* the factors of the
$2^k$-order multiplication are **translations** $z+k/n$, not rotations by $\pi/2^k$, so the phases
$i^{1/2},i^{1/4},i^{1/8}$ do **not** form a dyadic hierarchy of new representations — every ray
$0<\arg x<\tfrac\pi2$ gives the same $\mathcal F$ (the fold angle is a free parameter, not a quantised ladder).

### 9.3.7 Inversion of the phase: the pure-cosine variable and Lagrange–Bürmann

The exact cosine form (9.22) suggests reading $\mathcal F$ through the *phase variable*
$z\mapsto x=\Theta(z)=2\sqrt{\pi z}+\arg\mathcal C(z)$. Inverting this map gives a **pure** $\cos x$: the
real zeros of $\mathcal F$ are obtained from those of $\cos x$ by a substitution whose *only* defect is
exponentially small. On $\mathbb R_{>0}$, $\Theta$ is strictly increasing, so its inverse $Z=\Theta^{-1}$
(''$z$ as a function of the cosine argument $x$'') is an exact function; its explicit form is the following
divergent (Gevrey) series, obtained term-by-term by Lagrange–Bürmann reversion.

**Proposition 9.3.7 (Lagrange–Bürmann inversion of the phase).** *With* $u=1/\sqrt z$, $a=2\sqrt\pi$, and
$\Phi(u)=\sum_{k\ge1}\varphi_k u^k$ *the phase of* $\arg\mathcal C$ *as above, the inversion
$x=\frac{a}{u}+\Phi(u)$ is solved by*

$$
u=\sum_{n\ge1}\frac{x^{-n}}{n!}\Bigl[\frac{d^{\,n-1}}{du^{n-1}}\bigl(a+u\Phi(u)\bigr)^{n}\Bigr]_{u=0},
\qquad Z(x)=\frac1{u^2},
\tag{9.24e}
$$

*whose coefficients are exact and lie in* $\mathbb Q[\sqrt\pi,\pi]$ (purity, Thm 9.1). *The leading terms are*

$$
Z(x)=\frac{x^2}{4\pi}-\frac1{12}+\frac{\pi^2}{45}\frac1{x^2}+\frac{2\pi^2}{15}\frac1{x^3}
+\frac{\pi^2(105+32\pi^2)}{630}\frac1{x^4}+O(x^{-6}),
\tag{9.25}
$$

*with the phase coefficients* $\varphi_1=\tfrac{\sqrt\pi}{12}$, $\varphi_2=0$,
$\varphi_3=-\tfrac{\pi^{3/2}}{180}-\tfrac{\sqrt\pi}{576}$, $\varphi_4=-\tfrac{\pi}{60}$ *from* (9.11)/(9.19).

**The $-\tfrac1{12}$ from $b_1=0$.** Write $Z(x)=\tfrac{x^2}{4\pi}\bigl[1+\sum_{k\ge1}b_k x^{-k}\bigr]$; the
two independent reverts give $b_1=0$, $b_2=-\tfrac\pi3$. The constant term is $b_2/(4\pi)=-\tfrac1{12}$, and
$b_1=0$ is precisely the *absence* of an $x^{-1}$ phase contribution — i.e. (9.25) reproduces the
zero law $z_n=\tfrac\pi4(n+\tfrac12)^2-\tfrac1{12}+O(1/z_n)$ of §9.3.2 from a different (purely algebraic)
standpoint: the shift is forced by the vanishing $x^{-1}$ term of the reverted phase, not fitted.

**Purity of the substitution (the "$(b)$" test).** Substituting $z=Z(x)$ into the *true* $\mathcal F$ gives
cosine zeros clean to exponentially small error only. With $z^{(0)}_n=Z((n+\tfrac12)\pi)$ (phase *exactly*
$(n+\tfrac12)\pi$) and $z^*_n$ the true zero (bisection on the convergent (9.21)), the shift
$\delta z_n=z^*_n-z^{(0)}_n$ satisfies $\delta/e^{-0.83\sqrt{\pi z}}=O(1)$ oscillating (sign from the $m{=}2$
harmonic $\cos(2\sqrt{2\pi z})/\cos(2\sqrt{\pi z})$), measured $n=1..12$: $-0.746, +0.157, +1.64, +0.946,
-2.04, -2.55, +4.80, -0.79, +30.6$ (the last two at the dps floor). Hence $\delta z_n=O(e^{-0.83\sqrt{\pi z}})$:
**no algebraic drift** — the substitution isolates $\cos$ up to the $m\ge2$ tail of (9.23). The apparently large
$\delta$ at $n=1,2$ is *not* the tail but the **algebraic truncation** of the divergent phase series (the exact
$\arg\mathcal C$ from the convergent $\mathcal T_1$ differs from the 3-term truncation by $0.0166$ rad at $n=1$,
$7\times10^{-4}$ at $n=2$, then $\le3\times10^{-5}$); it is reducible by taking more series terms, whereas the
tail is not.

*Source: scripts `numerics/ch09_inverse_phase_cos.py`,
`ch09_inverse_lagrange.py`, `ch09_inverse_zeros_test.py`.*

**Remark 9.3.7a (the divergent series (9.25) and the convergent equation (9.25a) are one object, added 2026-11-07).**
The Lagrange–Bürmann series $Z(x)$ of Proposition 9.3.7 is the inverse of the *phase*
$\Theta=2\sqrt{\pi z}+\arg\mathcal C$ alone, so its zeros come through $z^{(0)}_n=Z((n+\tfrac12)\pi)$ and carry the
measured defect $\delta z_n=z_n^\*-z^{(0)}_n=O(e^{-0.83\sqrt{\pi z}})$ (the "$(b)$" test above). The measured constant
$0.83$ is **exactly** the exponent of the $m=2$ harmonic in (9.25a):
$$
2(\sqrt2-1)=0.828427\ldots,
\qquad\text{the } e^{-2(\sqrt2-1)\sqrt{\pi z}} \text{ tail of } R(z)=\frac{\sum_{m\ge2}\operatorname{Re}\mathcal T_m}{|\mathcal T_1|}.
$$
The convergent equation (9.25a) and the exact canonical factorization (9.6.8) therefore describe the *same* residual —
once in the argument $x$, once in the value $z$ — and each closes the other:
$$
\Theta^\*(z_n)-\Theta(z_n)=\arg(1+d\,e^{-i\varphi})\big|_{z_n}=-(-1)^n\arcsin R(z_n),
\tag{9.25b}
$$
so $\arg(1+d e^{-i\varphi})$ of §9.6.8 evaluated at a real zero *is*, up to the alternating sign, the $\arcsin R$ of
Proposition 9.3.2a. Concretely: the Gevrey series (9.25) attains the convergent equation's accuracy at its optimal
truncation (error $\sim e^{-2(\sqrt2-1)\sqrt{\pi z}}$, the same exponent), while (9.25a) is the *argument-space* form of
that exponentially-small residue with no series at all. The two are interchangeable at the level of the zeros, and the
series-of-(9.25) route differs from the fixed-point route of (9.25a) only in *where* the $m\ge2$ defect is made
explicit (value vs phase).

### 9.3.8 Borel resummation of $\log\mathcal S$: radius, sector, and the Stokes constant $S_1=1$

The full saddle factor $\mathcal S(z)=X(z)\Gamma^*(x_1)$ of §9.3.5 has a formal (divergent, Gevrey-1)
logarithm $\log\mathcal S=\sum_{m\ge1}l_m z^{-m/2}$ ($l_1=0$, $l_m\in\mathbb Q[\sqrt\pi,\pi,i]$). Its Borel
transform $B(t)=\sum_{m\ge1}\tfrac{l_m}{m!}t^m$ has finite radius of convergence, and the Laplace integral
$\log\mathcal S(z)=\int_0^\infty e^{-\tau}B(\tau/\sqrt z)\,d\tau$ is a **convergent** resummation on
$|\arg z|<\tfrac\pi2$ requiring no optimal truncation (Padé $[40/40]$ + adaptive quadrature: relative error
$8\times10^{-32}$ at $z=100$, versus $8\times10^{-11}$ for optimal truncation — a $21$-order gain).

**Proposition 9.3.8 (Borel data of $\log\mathcal S$).** *(a) The nearest singularity of $B(t)$ is*

$$
c_1=R\,e^{-i\pi/4},\qquad R=\sqrt{2\pi}\bigl(2\sqrt2-2\bigr)=2.07655885\ldots\ ;
\tag{9.26}
$$

*the second (Binet/Stirling) singularity is the farther $c_2=\sqrt{2\pi}\,e^{i3\pi/4}$ ($|c_2|/|c_1|=1.207$), and
both share the modulus scale $\sqrt{2\pi}$. (b) The branches are logarithmic (Gevrey-1 of $(m-1)!$ type), with
lateral amplitude $C_1=-i/(2\pi)$, hence the Stokes constant of the nearest singularity is exactly*

$$
S_1=2\pi i\,C_1=1,
\qquad\operatorname{Disc}[\log\mathcal S]=e^{-c_1\sqrt z}\ (\text{across }\arg z=\tfrac\pi2).
\tag{9.27}
$$

*Confirmed to $|S_1-1|<10^{-16}$ by Richardson limit of the even subsequence (the clean single log branch,
$c_2$-free), extended to $m=200$; the even coefficient ratio pins $\arg c_1=-45^\circ$ to 9 digits.*

**The origin of the "0.8284" rate.** The two independent computations now meet: for the nearest singularity
(9.26),

$$
\operatorname{Re}c_1=\frac{R}{\sqrt2}=2(\sqrt2-1)\sqrt\pi,
$$

so the instanton magnitude on the real axis $e^{-\operatorname{Re}c_1\sqrt z}=e^{-2(\sqrt2-1)\sqrt{\pi z}}$ is
**exactly** the exponential tail $O\bigl(e^{-2(\sqrt2-1)\sqrt{\pi z}}\bigr)$ of the harmonic ratio in Theorem 9.3.6
(9.22)–(9.23). The "0.83" in §9.3.6 and this chapter's $e^{-0.8284\sqrt{\pi z}}$ is $2(\sqrt2-1)=0.828427\ldots$,
and it now has a *Borel provenance*: it is the real part of the nearest singularity of $\log\mathcal S$, i.e. the
subdominant instanton that optimal truncation of the saddle series cannot see. The Stokes lines are
$\arg z=\pm\tfrac\pi2$ (where $c_1$ meets the integration ray), consistent with §9.3.6's real-axis-only reach: off
the positive real axis the lower-ray Stokes piece is the same $e^{-c_1\sqrt z}$ mechanism.

*Source: script `numerics/ch09_LogS_borelsum.py`.*

---

## 9.4 Domain of purity

Purity is a **large-$z$** theorem, and it must be read along two perpendicular axes.

**9.4.1 Large $z$ vs small $z$.** Purity (9.1) holds on $|\arg z|\le\tfrac\pi4$, $z\ge8\pi$, off the ladder.
At $z\to0$ it **fails by design**, and the failure is exactly where $\gamma$ and the zeta values live
(Prop 8.5.1 / Prop 8.5.2):

$$
\mathcal F(z)=\pi^2\log z+\underbrace{\pi^2(1+2\gamma)}_{\gamma\ \text{appears}}
+\sum_{n\ge1}z^n\,P_n\bigl(\log\tfrac1z\bigr),\qquad \deg P_n=n+1,
\tag{9.16}
$$

with $P_n$'s coefficients in $\mathbb Q[\pi,\gamma,\zeta(\tfrac12+k),\zeta(2k+1)]$ (SYNTHESIS #19). The two
regimes are separated by the Mellin transform's blindness at $\infty$ (Remark 8.8.3): its poles lie at
$s=-\tfrac{k}{2}$ and produce the *Taylor* side only. Hence the permitted $\gamma$ at small $z$ is not a
counterexample to Theorem 9.1 — no single constant belongs to both regimes.

**9.4.2 $\operatorname{Log}\mathcal F$ vs the Weierstrass exponent $h$.** Theorem 9.1 is about
$\operatorname{Log}\mathcal F$ (the trans-series (8.4.8.3)), **not** about the genus-1 exponent $h$ of
Proposition 8.6.11. They differ by the zero product,

$$
\operatorname{Log}\mathcal F=h(z)+\sum_k\Bigl[\log\bigl(1-\tfrac{z}{\zeta_k}\bigr)+\tfrac{z}{\zeta_k}\Bigr],
$$

and $h$ has the asymptotics $h=-2\sqrt{\pi z}-(\sigma_1+\rho\pi)z+o(z)$ where
$\sigma_1=\sum_k1/\zeta_k$ is the Hadamard sum over the zeros and $\rho\pi\approx0.446$ with $\rho\approx0.142$ the
off-axis zero **density** (Prop 8.6.13; the asymptotic value — the earlier $0.1218$ was a near-field average,
corrected by E5). These two constants are **not** in $\mathcal K$: $\rho$ is a
spectral/density datum of the zero set (transport, not generation — the SYNTHESIS leitmotif). In
$\operatorname{Log}\mathcal F$ the linear $-(\sigma_1+\rho\pi)z$ is cancelled by the $+z\sum_k1/\zeta_k$ of
the product, leaving the *pure* fractional-power trans-series (9.1); in the $h$-split it is displayed. So
"purity" is a property of the amplitude of $\mathcal F$ (equivalently of $h$ at the non-affine level only),
not of $h$'s affine coupling to the zero set. Any statement of purity that quotes
$h=-2\sqrt{\pi z}-(\sigma_1+\rho\pi)z+\dots$ must carry this caveat.

**Remark 9.4.2a (structural status of the transport density; 2026-11-20 — `numerics/ch13_rho_transcendence_2026-11-20.py`).**
By the Jessen–Tornehave mean-motion theorem the family-C density $\rho$ is a *rotation number* of the $1$-dimensional rational
solenoid associated to the limit-periodic sum $S(z)=\sum_n n^{-3/2}e^{-z/n}$ (spectrum $\{1/n\}$, rank-$1$ commensurable; phase
space $\widehat{\mathbb Z}$). This separates it, by *dimension*, from the family-B constant: a $2$-D (area) zero density is an integer
winding divided by a period, hence lies in $\mathbb Q(\pi)$ (so $c_B=\tfrac1{2\pi}$ closes); a $1$-D (line) density along $\arg z=\tfrac\pi2$
is the full unwrapped-argument slope, a limit of rationals with **no** integrality constraint. The mean motions of the two boundary
objects are provably integral ($\mu(S)=1$, $\mu(R)=0\in\mathbb Z$); $\rho$ is not of the form (integer)$\cdot\tfrac1{2\pi}$ (since
$\rho\pi\approx0.446$). The three *prima facie* transcendence routes are structurally inapplicable: there is no AGM-type mean
($\rho$ is a counting rate, not a hypergeometric self-mean), no modular period ($S$ has reciprocal spectrum $\{1/n\}$, not integer
frequencies), and no differential module ($S$ is **not** D-finite, its Taylor coefficients $(-1)^k\zeta(\tfrac32+k)/k!$ decay
super-exponentially). The height/Roth route is vacuous because $N(T)/T=\rho+\varphi(T)/T$ with $\varphi$ bounded gives approximation
exponent $1$. Conjectures D6a–D6d therefore reduce, without loss, to the single open statement: the odometer rotation number $\rho$
is transcendental over $\overline{\mathbb Q}(\pi,\zeta(\tfrac32),\zeta(\tfrac52),\dots)$, i.e. over the field generated by its own
linear (Dirichlet) data — a Lindemann-type theorem for solenoid rotation numbers that is not known. *Source:
`numerics/ch13_rho_transcendence_2026-11-20.py` (dps 40).*

**9.4.3 What $\operatorname{Log}\mathcal F$ does *not* carry (negative ledger).** The positive purity claim
Theorem 9.1 tells us what *is* in the tower ($\mathcal K=\mathbb Q[\sqrt\pi,B_{2m}]$). The following three
independent negatives certify what is *not*, and pin down exactly where the excluded constants actually live.
*Sources: (G1, I1, S); `numerics/ch09_summation_families.py` (S).*

**(i) Stieltjes constants stay out of the large-$z$ amplitude (G1).** $\gamma_1,\gamma_2$ do **not** appear in
the beyond-all-orders / log-corrected trans-series of $\operatorname{Log}\mathcal F$, nor in the flat amplitude
$X=T_1/T_1^{\rm asy}$; only $\gamma_0$ does, in two *boundary* places but in no power coefficient of the
$z^{-k/2}$ tower: in the small-$z$ constant $c_0=\pi^2(1+2\gamma_0)$ (§9.4.1), and at the $e^{-z}$ endpoint
where it enters as the $2\pi-i\gamma$ of the endpoint-amplitude function $E(z)=i/z+(2\pi-i\gamma)/z^2+\cdots$
(Problem 9.3). Confirmed four ways (dps $70$): the flat coefficients $c_k\in\mathbb
Q[\sqrt\pi,\pi]$; the exhaustion residual $\sim1.27\times$ the least flat term decays as $e^{-a\sqrt z}$ with a
$\gamma_1\,z^{-p}\log z$ residue excluded at $>12$ orders; the Stokes floor $C\approx0.11$ is *not* $\gamma_1$;
and the pure-point defect $\lambda_1=-\sqrt\pi/12$ is Stirling ($\sim0.1\%$), not $\gamma$-bearing. This closes
the Stieltjes avenue: the amplitude is *flat* (a pure $z^{-1/2}$ power series, no $\log$, no $\gamma_n$), so the
non-$\gamma_0$ Stieltjes constants live nowhere in the large-$z$ data — consistent with N's localization (the
critical datum is the reflection defect alone).

**(ii) The log-moment tower carries no extra relation (I1).** The log-moments
$\ell_n=\int_0^1(\log G_e)^ndt=\partial_s^n M_e(-s)\big|_{s=0}$ probe the flatness one derivative below
Bernoulli. $\ell_1=0$ **certifies exactly** (residual $\sim10^{-81}$) — this is flatness read as a moment
statement. But $\ell_2,\ell_3,\ell_4$ admit **no** integer relation (PSLQ, coeff bound $10^{16}$) over
$\{\gamma,\log2\pi,\pi^2,\zeta'(0),\zeta''(0),\zeta'''(0),\zeta''''(0),\gamma_1\}$ and their degree-2 monomials:
the rational-power-moment analogy (§8.6.3) does **not** lift to the log-moment level. Values (reliable to
$\sim65$ digits, dps $75$): $\ell_2=5.6723420432577877\ldots$,
$\ell_3=-14.983169762660692\ldots$, $\ell_4=198.91339394297016\ldots$. So the "one derivative up" tower is a
*genuinely transcendental* object (carrying $\gamma,\zeta'(0),\zeta''(0),\dots$), in sharp contrast to the flat
large-$z$ tower of Theorem 9.1, which is closed in $\mathcal K$.

**(iii) Summation families move the Stieltjes constants only softly (S).** Lifting $\mathcal F$ by a
multiplier $\log D=m\log\zeta(2s)$ brings $\gamma_1,\gamma_2$ in **only** at contact order $2,3$ — the "$-m$
rule": $\gamma_1$ with coefficient $-m$ at $(2s-1)^2$, $\gamma_2$ with $+m/2$ at $(2s-1)^3$ — i.e. **in the
regular part only**, subleading to the $z^{-1/2}/\log z$ term whose coefficient $E(1/2)$ is $\gamma$-free. They
never become clean $c_0$-type power coefficients (unlike $\gamma_0$, already at $c_0=\pi^2(1+2\gamma_0)$ in the
base object). The single genuinely new object here is the log-zeta lift
$S(z)=\sum_n\tfrac{\Lambda(n)}{\log n}F(n^2z)$ with multiplier literally $\log\zeta(2s)$, giving the new law
$S(z)\sim-18.83\,z^{-1/2}/\log(1/z)$ — a $\log$ in the denominator, native to no single-$\mathcal F$ trans-series.
Odd zeta values and Glaisher are re-dressings (already carried by the small-$z$ face of a single $\log L$ and by
the Barnes-$G$ object, $\zeta'(-1)=\tfrac1{12}-\log A$).

Taken together, (i)–(iii) sharpen the localization leitmotif of this chapter: the *large-$z$* tower is closed
in $\mathcal K$ (nothing Stieltjes, nothing $\gamma_1$), while the *small-$z$* and *log-moment* faces are where
$\gamma$, $\zeta^{(k)}(0)$, and the Stieltjes constants genuinely reside — and even there they are transported
(by the Mellin shift / the log-zeta multiplier), never generated by $\mathcal F$ itself.

---

## 9.5 Status and open problems

The independent numerical certification of every constant (convergent reference `numerics/route_logF.py`,
$F=F_H+F_K$; Abel–Plana `numerics/ch08_logF_routes.py`; exact harmonics $T_m$ in `numerics/ch09_exp_small_C2.py`,
dps 30–70) is in the closure notes; the ledger below reports its status. All Bernoulli/Stirling constants are confirmed; two
stale loop values were corrected ($C_1=-0.1525\to-\sqrt\pi/12$; the $z^{-1}$ coefficient
$-(1/24+\pi^2/288)\to-(1/24+\pi/288)$, note the *linear* $\pi$).

| quantity | status | value |
|---|---|---|
| $z^{-1/2}$ coeff $-\sqrt\pi/12$ | proved + verified ($dps\,60$) | $-0.1477044876$ |
| $z^{-1}$ coeff $-(1/24+\pi/288)$ | proved + verified | $-\tfrac1{24}-\tfrac\pi{288}$ |
| $z^{-3/2}$: $\Phi_3=\lambda_3-\varphi_3T-\tfrac{\varphi_1^3}{3}T(1+T^2)$ | derived (Bessel saddle, full factor) + verified ($dps\,60$) | $\lambda_3{=}{-}\tfrac{\pi^{3/2}}{180}{+}\tfrac{\sqrt\pi}{576}$, $\varphi_3{=}{-}\tfrac{\pi^{3/2}}{180}{-}\tfrac{\sqrt\pi}{576}$ |
| Collapse (9.5) | proved (Thm 8.4.8.1 + identity) | — |
| $\Phi$-tower closed form (9.6) | proved + verified | reproduces $\Phi_1,\Phi_2$ |
| 1/12-calibrated collapse (9.8) | verified to $O(z^{-3/2})$ | $z=8..40$ |
| general $\Phi_k$ machine (9.9) and chain (9.10)–(9.11) | proved (identity) + verified | reproduces $\Phi_1..\Phi_3$; $c_1,c_2,c_3$ exact |
| $Y_e$-form and incomplete decomposition (9.12)–(9.13) | proved (identity) + verified | equals (9.5) through $z^{-1}$ (Reading A) |
| (9.14) cosine collapse (Reading A amplitude) | derived + verified | residual $O(z^{-3/2})$ via (9.19), *not* exp-small |
| exact cosine form §9.3.6, amplitude $\mathcal C=X$ | theorem (sketch) + verified | residual genuinely $O(e^{-0.83\sqrt{\pi z}})$ |
| $m$-dependent dressing $c_k^{(m)}=\sum_{j+2r=k}s_j(2\pi m)^{j/2}e^{-ij\pi/4}(-1)^r/(24^rr!)$ | derived + verified ($dps\,60$) | $m=2$: $c_0{=}1$, $c_1{=}\tfrac{\sqrt{2\pi}}{12}(-1{+}i)$, $c_2{=}{-}\tfrac1{24}{-}i\tfrac{\pi}{72}$; residual $O(z^{-2})$ |
| "exp. small" of (9.14), $= \log(1+\sum_{m\ge2}H_m/H_1)+O(e^{-z})$ | defined + $m=2$ closure to $z^{-1/2}$ | trigger $e^{-0.8284\sqrt{\pi z}}$, ratio $C_2/C_1=1+\tfrac{\sqrt\pi(\sqrt2-1)}{12}(-1+i)z^{-1/2}$ |
| Cauchy representation of $\operatorname{Log}\mathcal F$ | verified | err $6.5\cdot10^{-12}$ |

**Problem 9.1 (all-orders purity of the exponentially-small terms; = OS1) — closed 2026-11-05.** The
uniform-in-$m$ structure is now an **exact identity**, not a hypothesis. The key algebraic move
$e^{-i\pi/4}=(1-i)/\sqrt2$ turns $(2\pi m)^{j/2}e^{-ij\pi/4}=\bigl((1-i)\sqrt{\pi m}\bigr)^j$ (with
$(1-i)^j\in\mathbb Z[i]$ since $(1-i)^2=-2i$), so every dressing coefficient collapses to a single fixed
polynomial in $X=\sqrt{\pi m}$ with $\mathbb Q[i]$ coefficients:

$$
c_k^{(m)}=\sum_{r=0}^{\lfloor k/2\rfloor} q_{k,r}\,X^{\,k-2r},\qquad
q_{k,r}=\frac{s_{k-2r}\,(1-i)^{k-2r}(-1)^{r}}{24^{r}\,r!}\in\mathbb Q[i],
\qquad X=\sqrt{\pi m}.
\tag{9.17}
$$

Equivalently — **all harmonics share one universal amplitude**, differentiated only by the algebraic dilation
$\sqrt m$:

$$
C_m(z)=\frac{e^{-1/(24z)}}{Y_e\bigl((1-i)\sqrt{\tfrac{\pi m}{z}}\bigr)},\qquad
x_m^{-1}=(1-i)\sqrt{\tfrac{\pi m}{z}}=\sqrt m\,x_1^{-1},
\tag{9.18}
$$

giving the exponentially-small tower in one line
$\mathcal F=\sqrt2\,\pi^2z^{-1/2}\sum_{m\ge1}e^{-2\sqrt{\pi m z}}\cos(2\sqrt{\pi m z})\,C_m(z)+O(e^{-z})$.
The $m$-th tone has rate $e^{-c_m\sqrt z}$, $c_m=2\sqrt{\pi m}$, trigger
$e^{-2(\sqrt m-1)\sqrt{\pi z}}$ ($0.8284$ for $m=2$), and ratio dressing with
$\rho^{(m)}_1=\tfrac{\sqrt\pi}{12}(\sqrt m-1)(-1+i)$ and $\rho^{(m)}_2=-\tfrac{\pi i}{144}(\sqrt m-1)^2$ —
the uniform echo of the $\tan\to\tan^2$ cancellation ($\operatorname{Re}\rho^{(m)}_2=0$: the
$\operatorname{Re}c_2^{(m)}=-\tfrac1{24}$ Bernoulli term cancels identically between numerator and
denominator). *Domain:* the ring statement (9.17)/(9.18) is an identity for **all $m\ge2$, no cutoff**; the
asymptotic validity of the $z^{-1/2}$-expansion of $C_m$ needs the Stirling saddle range
$|x_m|=\sqrt{|z|/(2\pi m)}\gtrsim2$, i.e. $2\le m\lesssim|z|/(8\pi)$, harmonics beyond which are
$\le e^{-|z|/\sqrt2}$ and absorbed into $O(e^{-z})$. The only transcendental is $\pi$; $\sqrt m$ is algebraic
and $i$ a fixed root of unity. *Verified dps 60* (identity exact to $10^{-60}$; universal amplitude to
$10^{-8}$–$10^{-10}$ in full complex form; harmonic extraction $m=2..5$ to $\sim10^{-5}$ with a $0.06z^{-2}$
steepest-descent curvature residual — the Problem 9.4 object). *Source:
numerics/ch09_LogF_uniform_m.py.*

**Problem 9.2 (are even zeta values genuinely absent?; = OS2) — closed 2026-11-05 as a THEOREM.** The
hypothesis is true and sharper than stated. The exact $\Phi_4,\dots,\Phi_8$ (sympy, exact):

$$
\begin{aligned}
\Phi_4&=\tfrac{571\pi^{2}}{1244160}+\tfrac{139\pi^{2}}{311040}T^{2}-\tfrac{\pi^{2}}{82944}T^{4},\\
\Phi_5&=\tfrac{\pi^{5/2}}{315}+\tfrac{41969\pi^{5/2}}{13063680}T+\tfrac{139\pi^{5/2}}{3732480}T^{3}-\tfrac{\pi^{5/2}}{1244160}T^{5},\\
\Phi_6&=\tfrac{1176589\pi^{3}}{4702924800}+\tfrac{2382893\pi^{3}}{9405849600}T^{2}+\tfrac{139\pi^{3}}{44789760}T^{4}-\tfrac{\pi^{3}}{17915904}T^{6},\\
\Phi_7&=\tfrac{\pi^{7/2}}{210}-\tfrac{267629557\pi^{7/2}}{56435097600}T+\tfrac{1123823\pi^{7/2}}{56435097600}T^{3}+\tfrac{139\pi^{7/2}}{537477120}T^{5}-\tfrac{\pi^{7/2}}{250822656}T^{7},
\end{aligned}
$$

($\Phi_8$ in `numerics/ch09_LogF_halfinteger_pi.py`; leading coefficient $-\pi^{k/2}/(12^k k)$ all
confirmed). The pattern is **stronger** than $\mathbb Q[\sqrt\pi]$: every nonzero coefficient of $\Phi_k$ is a
rational multiple of the **single** power $\pi^{k/2}$ (equivalently $\Phi_k\in\pi^{k/2}\mathbb Q[T]$ for
$k\neq2$, $\Phi_2\in\pi\mathbb Q[T]\oplus\mathbb Q$), the unique $\pi^0$ term in the whole tower being the
rational constant $-\tfrac1{24}$ of $\Phi_2$. This is a **theorem** (a pure-algebra deduction, not a pattern
at order 8), in four identities: **(i)** the Binet log $\log\Gamma^*(x)=\sum_n\frac{B_{2n}}{2n(2n-1)}x^{1-2n}$
has only *odd negative* inverse powers (Thm 2.8); **(ii)** the saddle substitution
$x_1=\sqrt{z/(2\pi)}e^{i\pi/4}$ sends $x_1^{1-2n}\propto z^{-(2n-1)/2}$, so $\log C=-\tfrac1{24z}+$
(odd-$k$ terms) has $\ell_k=0$ for every even $k\ge4$; **(iii)** the exact collapse
$(2\pi)^{j/2}e^{-ij\pi/4}=(1-i)^j\pi^{j/2}$ (since $\sqrt2\,e^{-i\pi/4}=1-i$) kills $\sqrt2$ and confines
coefficients to $\mathbb Q[\sqrt\pi]$ for every $j$; **(iv)** closure of $\mathbb Q[\sqrt\pi]$ under the
generator (9.9). The sharp answer to "even zeta genuinely absent": at the log-amplitude level *yes, provably*
— $\ell_k$ carries only odd half-integer $\pi^{k/2}$ and the single $\pi^0$, so $B_{2n}$ enters only linearly
via $-\tfrac{B_{2n}}{2n(2n-1)}$, never as a $\pi^{2n}$-weighted recombination; at the $\Phi_k$ level the even
$\pi$-powers are only the order-tied pairing $\pi^{k/2}\leftrightarrow z^{-k/2}$ with Stirling prefactors.
*Caveat:* the $O(z^{-3/2})$ saddle refinement (Problem 9.4) is ring-safe (a rational prefactor inside
$\pi^{k/2}$), so it cannot break the structure.

**Problem 9.3 (the endpoint constant $\alpha$; = OS3) — closed 2026-11-05, negatively.** The presupposition
fails: **there is no constant $\alpha$.** The endpoint is $x=1$ (the lower terminal of the Abel–Plana harmonic
$T_1=\int_0^\infty f_z(1+iy)e^{-2\pi y}dy$; *not* $t=1$, which is the $F_K$ block), with
$f_z(1)=\pi^2e^{-1-z}$. Writing $T_1=f_z(1)E(z)$, the endpoint coefficient is a *function* of $z$, given by
exact integration-by-parts (Watson at $y=0$, $h(y)=iy/(1+iy)$, $h'(0)=i$, $g(0)=1$, and
$\psi(2)=1-\gamma$):

$$
\boxed{\;E(z)=\frac{T_1(z)}{f_z(1)}=\frac{i}{z}+\frac{2\pi-i\gamma}{z^{2}}+O(z^{-3})\;}
\qquad\Longrightarrow\qquad
\boxed{\;T_1^{\mathrm{endpoint}}(z)=\pi^{2}e^{-1-z}\Bigl(\frac{i}{z}+\frac{2\pi-i\gamma}{z^{2}}+\cdots\Bigr).\;}
$$

(The remainder is not cleanly $z^{-3}$ — $h(y)=iy+y^2-iy^3-\dots$ has a real $y^2$ term mixing half-integer
powers — but the first two coefficients $i$ and $2\pi-i\gamma$ are exact.) The chapter's
"$\alpha\approx0.027+0.020i$" is just $E(z)$ evaluated at $|z|=25$, $\arg z=\pi/4$, reproduced by the series
but genuinely $z$-dependent (measured $|\alpha|$ falls $0.048\to0.021$ over $|z|=16\to40$). **The hypothesis
$\alpha\in\mathbb Q[\pi,i]$ is false**: the subleading coefficient $2\pi-i\gamma$ contains Euler's constant
$\gamma$, not in $\mathbb Q[\pi,i]$. This is the precise purity boundary: the $z^{-k/2}$ tower (Thm 9.1) is
$\gamma$-free; $\gamma$ *first* appears at the $e^{-z}$ endpoint, at order $z^{-2}$ of its amplitude — exactly
the "beyond all orders" regime §9.4 anticipates. *Verified dps $50$–$55$* ($zE\to i$ to $3$–$4$ digits;
$c_2=6.2789-0.5695i$ vs $2\pi-i\gamma=6.2832-0.5772i$). *Source:
numerics/ch09_LogF_endpoint_alpha.py.*

**Problem 9.4 (the $z^{-3/2}$ coefficient; = OS4) — closed 2026-11-05.** The "9% gap to 0.047" was a
**mis-identification**: $0.04703=\sqrt{(1/24)^2+(\pi/144)^2}=|c_2|$ is the *$z^{-1}$* coefficient (a different
order), plus finite-$z$ $c_4/\sqrt z$ contamination in the Thm 8.4.7.7 table. The exact amplitude is not the
collapsed $1/\Gamma^*(x_1)e^{-1/(24z)}$ but the **Bessel-polynomial series**
$X=\sum_n r_n\,x_1^{-n}P_n\bigl(2\sqrt{2\pi z}\,e^{-i\pi/4}\bigr)$ (each monomial a modified Bessel $K_{n+1/2}$,
exact because $K_{1/2}$ is elementary, so the saddle exponential cancels identically); the collapse is this with
every $P_n$ ($n\ge1$) reduced to its leading $1$. The **full saddle factor** $\mathcal S=X\,\Gamma^*(x_1)$
closes as

$$
\boxed{\;\log\mathcal S(z)=-\frac{1}{24z}+\frac{\sqrt\pi}{576}(1-i)\,z^{-3/2}
+\Bigl(\frac1{576}-\frac{i\pi}{60}\Bigr)z^{-2}+O(z^{-5/2}),\;}
$$

so the $z^{-3/2}$ successor of the quartic $-\tfrac1{24z}$ is $+\tfrac{\sqrt\pi}{576}(1-i)$ — the curvature is
indexed by *half-integer* powers $z^{-(n+1)/2}$, not the integer $1/z^2$ the task assumed. Consequently the
$z^{-3/2}$ amplitude coefficient is $c_3=c_3^{\rm Stirling}+\Delta c_3$ with $\Delta c_3=\tfrac{\sqrt\pi}{576}(1-i)$:

$$
\boxed{\;c_3=\Bigl(\tfrac{\sqrt\pi}{192}-\tfrac{139\pi^{3/2}}{25920}\Bigr)-i\Bigl(\tfrac{\sqrt\pi}{192}+\tfrac{139\pi^{3/2}}{25920}\Bigr),\qquad |c_3|=0.0442018,\;}
$$

and the saddle term **splits** the previously-coincident modulus/argument pair:

$$
\lambda_3=-\tfrac{\pi^{3/2}}{180}+\tfrac{\sqrt\pi}{576}=-0.027858,\qquad
\varphi_3=-\tfrac{\pi^{3/2}}{180}-\tfrac{\sqrt\pi}{576}=-0.034012,
$$

$$
\boxed{\;\Phi_3(T)=-\tfrac{\pi^{3/2}}{180}(1-T)-\tfrac{\pi^{3/2}}{5184}T(1+T^2)+\tfrac{\sqrt\pi}{576}(1+T).\;}
$$

The genuine Stirling→refined move is $0.0431\to0.0442$ ($\sim2.6\%$), *not* $9\%$. (The earlier
$\Phi_3\approx-\sqrt\pi/64$ and the $-0.00723$/$+0.00816$ split remain void.) *Verified dps $60$*: `sympy`
reproduces $c_1,\dots,c_4$ and all log-coefficients to $<10^{-62}$; direct $T_1/T_1^{\rm asy}$ quadrature
$z=20$–$1300$ with Richardson extrapolation gives $c_3=-0.0206299-0.0390977i$, matching the closed form to
$5\times10^{-6}$. The only residual is the endpoint $\alpha$ (Problem 9.3, order $e^{-z}$, now closed) and the
uniform-$m$ bound (Problem 9.1), neither affecting $c_3$. *Source: numerics/ch09_LogF_c3_saddle.py.*

---

## 9.6 Research directions

The four closures leave a residue of *structure*, not *form*: the tower is now fully determined, but the objects it
has been reduced to carry further algebra that is not yet exposed. Directions, in increasing order of conjectural
content:

**9.6.1 The Bessel refinement as an enrichment, not a correction — RESOLVED (negative, 2026-11-05).** Reading B
of §9.3.5 ($X=\sum_n r_n x_1^{-n}P_n(w)$, with the exact Bessel optimal truncation cross-checked against convergent
quadrature $T_1/T_1^{\rm asy}$ to $4\times10^{-11}$ at $z=100$) does **not** close to any recognized special function.
Each candidate fails for a structural reason: $K_\nu(w)$ with $\operatorname{Re}w=2\sqrt{\pi z}>0$ is $|K_\nu|\approx7\times10^{-17}$
($16$ orders short of the $O(z^{-1/2})$ algebraic defect $X-1$); ${}_0F_1/{}_{1}F_1$ are exponentially growing
($5\times10^4$–$5\times10^{13}$); the Borel/heat $c_m$ are Gevrey-1 (Stirling-typed, $|c_m|^{1/m}\sim0.16m$, no zeta) with
$B(1)=0.8296+0.1279i$ vs the 08E Hurwitz ansatz $-1.2664$. The reason is intrinsic: $X$ is a *pure half-integer-power
trans-series with no exponential factor*, whereas every candidate with the natural $\sqrt z\,e^{\pm i\pi/4}$ argument
carries $e^{\pm\,\mathrm{const}\sqrt z}$. The minimal closed form of $X$ **is** the Bessel-polynomial series itself
(equivalently $T_1/T_1^{\rm asy}$). Bonus correction recorded: $r_5=-\tfrac{163879}{209018880}$ (negative), extending the
Stirling list past $r_4$.

**Positive analogue (2026-11-06, added).** The negative "no special function" applies to the amplitude's *series*,
not to the existence of a convergent object: by Theorem 9.3.6 the amplitude $X=\mathcal C$ has the **convergent**
integral form $\mathcal T_1=e^{i\pi/4}\int_0^\infty f_z(re^{i\pi/4})e^{2\pi i re^{i\pi/4}}dr$ (equivalently
$\mathcal C=\sqrt2 e^{\theta}e^{-i\theta}z^{1/2}\mathcal T_1/\pi^2$), so $X$ is computable to arbitrary precision
by quadrature and its Bessel-polynomial series (Reading B) is merely its asymptotic shadow. The sharpest statement
is therefore: *the minimal exact form of $X$ is the convergent $\mathcal T_1$; "no closed special function"
persists, but the object is convergent, not divergent.* This is the resolution of the "RESOLVED (negative)" above:
the divergence/Borel content of the Bessel series is not an obstruction to a convergent representation of $X$
itself.

**9.6.2 The endpoint $2\pi-i\gamma$ as a Stokes datum — WITHDRAWN (2026-11-06).** The former conjecture paired
the two appearances of Euler's constant in $\operatorname{Log}\mathcal F$ — the small-$z$ amplitude
$c_0=\pi^2(1+2\gamma)$ (§9.4.1) and the endpoint coefficient $E(z)=\tfrac{i}{z}+\tfrac{2\pi-i\gamma}{z^2}+\cdots$
(Problem 9.3) — as "two Borel-plane sheets of one Stokes constant". The convergent form (9.21) *removes the second
member*: the $x{=}0$ start of §9.3.6 has no $x{=}1$ terminal, so the $\gamma$ in $E(z)$ is a pure artefact of
splitting $\mathcal F=R_0+R_1+M_2$ at $x=1$ (it is folded into the convergent $\mathcal T_1$ of (9.20) and is not a
datum of (9.22)). There is therefore only **one** genuine appearance of $\gamma$ (the small-$z$ $c_0$), and no
"pair" to be two sheets of anything. Reframed statement: *the single small-$z$ datum $c_0=\pi^2(1+2\gamma)$ is the
lone $\gamma$-bearing constant of $\mathcal F$; the large-$z$ endpoint $\gamma$ is not intrinsic to $\mathcal F$.*

**9.6.3 Uniform-$m$ purity across the crossover $m\sim|z|$.** Problem 9.1 closed the ring identity
(9.17)/(9.18) for *all* $m\ge2$, but its asymptotic validity needs the Stirling saddle range $|x_m|\gtrsim2$
(i.e. $m\lesssim|z|/(8\pi)$); deeper harmonics are $\le e^{-|z|/\sqrt2}$ and absorbed into $O(e^{-z})$. Open: is the
$\mathbb Q[i][\sqrt{\pi m}]$ ring *uniform* across the crossover after Borel/optimal truncation of $C_m$, rather than
the naive Stirling expansion?

**9.6.4 The $\pi^{k/2}\mathbb Q[T]$ tower as a graded ring.** Problem 9.2 proved
$\Phi_k\in\pi^{k/2}\mathbb Q[T]$ ($k\neq2$). This is a *grading by half-integer $\pi$-power* over the Nemes/Stirling
data. Direction: read the generator (9.9) as an infinitesimal character of a formal group — an umbral algebra over
$\mathbb Q[\sqrt\pi]$ graded by $k$-homogeneity — so that the vanishings $\ell_k=0$ ($k\ge4$ even) become a
parity/homogeneity theorem instead of an identity-by-computation.

**9.6.5 A master trans-series unifying the zeta-free amplitude with the zeta-pure $D$-ladder.** The amplitude $C$
is zeta-free (§9.2); the companion $\sum_k k^{-1/2}/(k+a)$ (the $D(a)$-object of the even-odd synthesis,
$\mathrm{Li}_{1-k}(e^s)$-ladder) is zeta-*pure*. Open: is there a single object — a Lerch transcendent at the saddle
$s=e^{i\pi/4}$ — of which the $\Phi_k$ tower of §9.3 and the half-zeta ladder of Chapter 7 are the two asymptotic
edges?

**9.6.6 Is $\arg C-(\theta_c-\theta)$ generated by $\log\mathcal S$ alone? — RESOLVED (negative, 2026-11-05).**
§9.3.2 closed the $z^{-3/2}$ phase mismatch ($-\tfrac{\pi^{3/2}}{180}$, with the $\tfrac{\sqrt\pi}{576}$ pieces cancelling).
Testing the *entire* residual against $\operatorname{Im}\log\mathcal S$ (using the exact
$\log\rho=\log\tfrac1{\Gamma^*(x_1)}=\sum_k\frac{-B_{2k}}{2k(2k-1)}x_1^{-(2k-1)}$) gives a **clean negative**: the identity
$\arg C-(\theta_c-\theta)=\operatorname{Im}\log\mathcal S$ holds **only at integer powers** $z^{-k}$ and fails at **every
half-integer** $z^{-(k+1/2)}$. Concretely, at $z^{-3/2}$ the phase mismatch is $-\tfrac{\pi^{3/2}}{180}=-0.0309352$ while
$\operatorname{Im}\log\mathcal S=-\tfrac{\sqrt\pi}{576}=-0.0030772$; at $z^{-2}$ both are $-\tfrac{\pi}{60}$ (the specific
$z^{-2}$ check *is* affirmed); at $z^{-3}$ both $+0.0087266$. The exact decomposition is
$$\arg C-(\theta_c-\theta)-\operatorname{Im}\log\mathcal S=\operatorname{Im}\log\rho-(\theta_c-\theta),$$
whose $z^{-3/2}$ term is $-\tfrac{\pi^{3/2}}{180}+\tfrac{\sqrt\pi}{576}=-0.027858$ (the "Stirling-only" residual of §9.3.2).
The reason is structural: the calibration $\theta_c=2\sqrt{\pi(z+\tfrac1{12})}$ absorbs only the *leading* Stirling phase
$\tfrac{\sqrt\pi}{12}z^{-1/2}$; the higher Stirling phase $-\tfrac{\pi^{3/2}}{180}z^{-3/2}+\cdots$ is a genuinely independent
residual that the saddle curvature $\log\mathcal S$ does **not** generate. **Reading B is therefore not minimal** — §9.3.2's
residual does not collapse into a single $\operatorname{Im}\log\mathcal S$ identity.

**9.6.7 The harmonic tail *is* the instanton sequence of $\log\mathcal S$ — RESOLVED (positive, 2026-11-06).**
§9.3.6 decomposes $\mathcal F$ into the Poisson harmonics $T_m$, §9.3.8 gives the Borel singularities of the saddle
factor $\log\mathcal S$. These two objects are the **same**: the $m$-th harmonic contributes a trans-series instanton
whose full complex action is

$$
c^{(m)}=s_m(1-i),\qquad s_m=2(\sqrt m-1)\sqrt\pi,
\qquad \Bigl|\frac{T_m}{T_1}\Bigr|\sim e^{-\operatorname{Re}c^{(m)}\sqrt z}=e^{-s_m\sqrt z},
\tag{9.28}
$$

so that the saddle of $T_m$ at $x_m=\sqrt{z/(2\pi m)}\,e^{i\pi/4}$ (value
$-2\sqrt{\pi m z}\,(1-i)=2\sqrt{2\pi m z}\,e^{i3\pi/4}$) and the
$m{=}1$ saddle collide precisely at the Borel singularity of $\log\mathcal S$. Measured (fit v. theory, dps 30):
$m{=}2,3,4,5$ give rate $1.4683,\ 2.5949,\ 3.5447,\ 4.3813$ against $s_m=1.4683,\ 2.5950,\ 3.5449,\ 4.3817$ (agreement
$\sim10^{-4}$), *and* the oscillation phase follows $-\operatorname{Im}c^{(m)}\sqrt z=s_m\sqrt z$ to the same accuracy.
The decisive test is in the $c_2$-free **even sector** of $\log S$: with $u=\sqrt z$ and $v_m=(c^{(m)})^2=-2i s_m^2$,
the even Borel coefficients carry log-singularities at $v_m$ on the negative imaginary axis, and inserting the predicted
ratios $\rho_m=(\sqrt2-1)^2/(\sqrt m-1)^2$ into the $v_m$ tower reduces the coefficient residual monotonically $250\times$
($1.1\times10^{-5}\to4.6\times10^{-8}$ for $m=3..6$). **The resonance dictionary is therefore
$\{s_m:m\ge2\}=\{\text{Borel singular actions }c^{(m)}=s_m(1-i)\}$ of $\log\mathcal S$**, with the Binet tower $n c_2$
sitting orthogonally in the odd (Stirling) sector. Caveat (honest): $v_3$ resolves cleanly, $v_4$ only moderately (a flat
free-fit landscape), $m\ge5$ overfits; the cause is collinearity of the $v_m$ on the $-i$ axis, which squeezes the tower
signal into $n\lesssim15$. *Source: numerics/ch09_D1_resurgence_dictionary.py.*

**9.6.8 Exact canonical factorization $\mathcal F=A\cos\Theta^{\ast}$ — RESOLVED (positive, 2026-11-06).** The
exponentially-small defect of §9.3.7 can be folded so that the cosine is **exact**. Writing the zero condition (9.23) as
$\mathcal F=2|\mathcal T_1|[\cos\varphi+d]$ with $d=\tfrac{\sum_{m\ge2}\operatorname{Re}\mathcal T_m}{|\mathcal T_1|}$ and
$\varphi=\theta+\arg\mathcal C$, the identity $1+de^{-i\varphi}=re^{i\psi}$ gives an exact, strictly-monotone phase:

$$
\mathcal F=A\cos\Theta^{\ast},\qquad
A=2|\mathcal T_1|\,|1+de^{-i\varphi}|=\sqrt2\pi^2 z^{-1/2}e^{-\theta}|\mathcal C|\,|1+de^{-i\varphi}|,
\qquad
\Theta^{\ast}=\theta+\arg\mathcal C+\arg(1+de^{-i\varphi}),
\tag{9.29}
$$

so the real zeros are *exactly* $\Theta^{\ast}(z_n)=(n+\tfrac12)\pi$ (verified to $10^{-13}$, dps 30). **The defect is
genuinely complex and cannot be absorbed into the phase alone:** $\Theta^{\ast}-\Theta=-d\sin\varphi+O(d^2)$ and
$A/A_0=1+d\cos\varphi+O(d^2)$ are both of size $e^{-2(\sqrt2-1)\sqrt{\pi z}}$; keeping $A\equiv A_0=2|\mathcal T_1|$ fixed
would require $\arccos(\cos\varphi+d)$ whose argument reaches $1+|d|>1$ at the maxima — no real monotone phase exists with
the pure amplitude. The quadrature ($\sin\varphi$) part moves into the phase, the co-phasal ($\cos\varphi$) part into the
amplitude. *Source: numerics/ch09_D2_canonical_phase.py.*

**9.6.9 Inverse-Borel duality of $Z(x)=\Theta^{-1}$ — RESOLVED (positive, 2026-11-06).** The reverted phase of §9.3.7 is
Gevrey-1 (the $d_n=\log|u_n|/n-\log n$ diagnostic converges, so $p{=}1$), and its Borel singularities are the images of
those of $\log\mathcal S$ under the leading-map Jacobian. The nearest pair is

$$
\rho=c_1/(2\sqrt\pi)=(2-\sqrt2)\,e^{-i\pi/4}=(\sqrt2-1)(1-i),
\tag{9.30}
$$

measured $\rho=0.585780005$ against $2-\sqrt2=0.585786438$ (**11 ppm**) and $\arg=45.000016^\circ$ against $\pm45^\circ$;
the clean estimator is the period-8 ratio $b_{n+8}/b_n$ (the $\theta{=}45^\circ$ cosine cancels exactly). The
secondary image (of $c_2$) is predicted at $c_2/(2\sqrt\pi)=(1/\sqrt2)e^{i3\pi/4}$, outside the nearest radius. Purity
confirms: $b_0..b_{13}$ and $u_1..u_{14}$ all lie in $\mathbb Q[\sqrt\pi,\pi]$. This thread also corrected the committed
$b_6,b_7$ of (9.25) (see the 2026-11-06 erratum commit). *Source: numerics/ch09_D3_inverse_borel.py.*

**9.6.10 The Stokes algebra of $\log\mathcal S$: $S_2=1$, simple — RESOLVED (positive, 2026-11-06).** The second (Binet)
singularity $c_2=\sqrt{2\pi}e^{i3\pi/4}$ carries the **same** unit Stokes constant as $c_1$. Its Borel transform is the
everywhere-convergent closed form $G(p)=\sum_{n\ge1}\tfrac1{\pi n}\arctan\tfrac{p}{2\pi n}$, whose singularities are the
image under $1/x_1$ of the poles of $1/(e^s-1)$; the $n{=}1$ poles at $p=\pm2\pi i$ give $t=\pm c_2$ and amplitude
$C_2=1/(2\pi i)$, hence

$$
S_2=2\pi i\,C_2=1,
\tag{9.31}
$$

verified three ways (closed-form v. Borel coefficients $2.4\times10^{-61}$; Richardson on the pure-Binet odd subsequence
$3.2\times10^{-36}$; circle residue $1.9\times10^{-55}$). Both singularities are simple logs (resurgence index 0) and
*additive*, so $\Delta_{c_j}\log\mathcal S=e^{-c_j\sqrt z}$ ($j=1,2$), the bridge is trivial
($\Delta_{c_1}\Delta_{c_2}=\Delta_{c_2}\Delta_{c_1}=0$), and $\log\mathcal S$ is **simple/1-summable** with no alien tower.
The angles are geometric: $\arg c_1=-45^\circ$ because $c_1^2=-iR^2$ is purely imaginary (the Bessel singularity is
conjugate to the steepest-descent ray $\arg x_1=+45^\circ$), and $\arg c_2=135^\circ=\tfrac\pi2+\tfrac\pi4$ is the
conjugate-saddle direction rotated by the Stirling turn $\arg(2\pi i)=\tfrac\pi2$. *Source:
numerics/ch09_D4_stokes_algebra.py.*

**9.6.11 The harmonic-tower Stokes constants: $S^{(2)}=1$ but $S^{(3)}=\tfrac12$ — RESOLVED (new, 2026-11-06).**
The singularity tower $\{v_m=(c^{(m)})^2=-2i s_m^2\}$ of §9.6.7 carries amplitudes, not just positions. In the even
sector $E(v)=\sum_n a_n v^n$ ($a_n=l_{2n}/(2n)!$), a bare log $B(t)=C^{(m)}\log(1-t/c^{(m)})$ gives
$n\,a_n v_m^n\to-C^{(m)}/2$, hence $C^{(m)}=-2\lim d_n^{(m)}$ and the Stokes constant $S^{(m)}=2\pi i\,C^{(m)}$
(the factor $\tfrac12$ is the even projection $[B(t)+B(-t)]/2$, cross-confirmed by the odd sector without it:
$c_{2n+1}c_1^{2n+1}/(2n)!\to i/2\pi$ to $4.6\times10^{-16}$). The result

$$
\boxed{\;C^{(2)}=-\frac{i}{2\pi}\ (S^{(2)}=1),\qquad
C^{(3)}=-\frac{i}{4\pi}\ \Bigl(S^{(3)}=\tfrac12\Bigr),\;}
\tag{9.32}
$$

**refutes the unit-constant universality** of the tower: $S^{(2)}=1$ (this is $c_1$ itself) but $S^{(3)}=\tfrac12$ —
every fit gives $\operatorname{Im}B_3\approx+i/8\pi$, half the $i/4\pi$ that $S=1$ would require (unambiguous $2\times$;
$S^{(4)}$ and beyond stay unresolved by the same collinear-mode contamination as in 9.6.7). The two candidate
continuations, both fitting $1,\tfrac12$ and undecidable at $m\ge4$, are $S^{(m)}=\tfrac1{m-1}$ (compatible with the
saddle $t^{*}_m\propto m^{-1/2}$) and $S^{(m)}=2^{2-m}$. **The bridge matrix stays trivial**: every singularity
(Bessel $c_1$, Stirling $c_2$, harmonic $c^{(m)}$) is a bare log of resurgence index 0, so no sum-singularity or alien
tower forms and $\log\mathcal S$ remains globally 1-summable with identity bridge and commuting alien derivatives.
Only the *diagonal* is non-unit: $\Delta_{c^{(3)}}\log\mathcal S=\tfrac12 e^{-c^{(3)}\sqrt z}$. *Source:
numerics/ch09_E1_stokes_constants.py (dps 160).*

**9.6.12 The Bessel Borel transform has no closed form — RESOLVED (negative, 2026-11-06).** The Binet sector alone
closes ($G(p)=\sum_n\tfrac1{\pi n}\arctan\tfrac{p}{2\pi n}$, 9.6.10) *precisely because* its singularities
$\{\pm2\pi in\}$ are an arithmetic lattice. The Bessel sector $\log X=\sum_m c_m z^{-m/2}$ does **not**: with the
Gevrey-1 convention $B_X(t)=\sum_m c_m t^m/m!$ (**$m!=\Gamma(m+1)$, not** $\Gamma(m/2+1)$, the latter being the
Gevrey-$\tfrac12$-in-$z$ normalization), its singularities $\{\pm2(\sqrt m-1)\sqrt\pi\}$ are $\sqrt m$-spaced — a
field, not a lattice — so no partial-fraction/theta/$q$ collapse exists, and an infinite set of distinct
singularities rules out D-finiteness (nullity $0$ for all orders $r,d\le6$). All explicit candidates (Binet-rescaled
arctan sum, two-log model, lattice/theta sum, hypergeometric/Meijer-G) fail; the coefficients are **not**
P-recursive. So the full Borel transform of $\log\mathcal S$ does not become elementary — only the Binet sector does.
*Source: numerics/ch09_E2_bessel_borel_closed.py (dps 80, $m\le220$).*

**9.6.13 The instanton actions are exact saddle values — RESOLVED (theorem, 2026-11-06).** §9.6.7 established the
$s_m$ by fit; the explicit steepest-descent computation proves them exactly. From §9.3.6,
$T_m=\tfrac{\pi^2}{\sqrt{2\pi}}\int_0^{\infty e^{i\pi/4}}t^{-3/2}\Gamma^*(t)^{-1}e^{2\pi i m t-z/t}dt$; the saddle
solves $2\pi i m+z/(t^*)^2=0$, giving

$$
t^{*}_m=\sqrt{\tfrac{z}{2\pi m}}\,e^{i\pi/4},\qquad
\Phi_m(t^{*}_m)=2\pi i m t^{*}_m-\tfrac{z}{t^{*}_m}=-2\sqrt{\pi m z}\,(1-i)=2\sqrt{2\pi m z}\,e^{i3\pi/4},
\tag{9.33}
$$

(the two leading terms are *equal* at the saddle), and the Gaussian curvature cancels the algebraic powers
identically, leaving the closed amplitude

$$
T_m\sim\frac{\pi^2}{\sqrt2}\,\frac{z^{-1/2}}{\Gamma^*(x_m)}\,e^{-2\sqrt{\pi m z}(1-i)}\,[1+O(z^{-1/2})],\qquad
x_m=t^{*}_m e^{-i\pi/4}.
\tag{9.34}
$$

Hence the action is **exactly** $c^{(m)}=s_m(1-i)$, $s_m=2(\sqrt m-1)\sqrt\pi$, and the $m{=}2$ value collides exactly
with the Borel singularity $c_1=\sqrt{2\pi}(2\sqrt2-2)e^{-i\pi/4}=c^{(2)}$ (since $\operatorname{Re}c_1=s_2$). The
subleading log terms ($\tfrac32\ln t$, $\ln\Gamma^*$) shift the saddle only by $O(1)$ and change the exponent only by
$O(z^{-1/2})$ — the action is **curvature-robust**. Verified dps 40: amplitude ratio $\to1$ as $z^{-1/2}$
($4\times10^{-4}$ at $z=100$), action to $2\times10^{-6}$ at $z=100$. *Source:
numerics/ch09_E3_saddle_proof.py.*

**9.6.14 The canonical phase is a first-order complex (Riccati) problem — RESOLVED (structural, 2026-11-06).** The exact
$A\cos\Theta^{*}$ factorization of §9.6.8 is **not** the phase of a real pure-coefficient Sturm–Liouville operator, for
a sharper reason than "the defect is complex". The key identity

$$
U=2\mathcal T_1(1+de^{-i\varphi})=\sqrt2\,\pi^2 z^{-1/2}e^{(i-1)\theta}\,C(z)
\tag{9.35}
$$

makes the *decay* $e^{-\theta}$ and the *oscillation* $e^{i\theta}$ the real/imaginary parts of **one** complex
exponent $(i-1)2\sqrt{\pi z}$; the amplitude is exponentially (not adiabatically) varying, so $A^2p\neq\mathrm{const}$
and the SL amplitude/phase decoupling fails. The algebraic tower is **pure in $\mathbb Q[\sqrt\pi]$** ($\sqrt2$ never
enters algebraically): $p_{\rm alg}=\sqrt{\pi/z}[1-\tfrac1{24}z^{-1}+(\tfrac\pi{120}+\tfrac1{384})z^{-2}+\cdots]$,
$p_{\rm alg}^2=(\pi/z)[1-\tfrac1{12}z^{-1}+\cdots]$ (leading relative coefficient $-\varphi_1/\sqrt\pi=-\tfrac1{12}$),
and

$$
V=p^2-\frac{A''}{A}=-\tfrac32\sqrt\pi\,z^{-3/2}-\tfrac34 z^{-2}+\tfrac3{16}\sqrt\pi\,z^{-5/2}+\cdots,
\tag{9.36}
$$

whose leading $\pi/z$ cancels exactly (verified $Vz^{3/2}\to-\tfrac32\sqrt\pi=-2.65868$, dps 42). The **instanton is
intrinsic and non-pure**: $\psi'=\tfrac{d}{dz}\arg(1+de^{-i\varphi})=O(e^{-0.8284\sqrt{\pi z}})$ is the Stokes tail
$e^{-c_1\sqrt z}$ and cannot be absorbed into the $\mathbb Q[\sqrt\pi]$ tower. The zero condition
$\Theta^{*}(z_n)=(n+\tfrac12)\pi$ is thus a Bohr–Sommerfeld quantization of the oscillatory part alone. *Source:
numerics/ch09_E4_wkb_phase.py (dps 42).*

---

*Nothing in this chapter is a new independent proof of §8. The analytic content is 8.4.7.7, 8.4.8.1–2,
8.8.1, 8.2.6, 8.7.1, 8.3.2, 8.6.13; this chapter's contribution is (i) the extraction of the mechanism
(one convergent integral + Stirling at a receding saddle, never a Mellin shift), (ii) the hypotheses (H1)–(H5)
under which purity is a theorem, (iii) the exact modulus/argument collapse of the correction tower (Prop 9.2),
and (iv) the honest split of what is proved at the exhibited orders versus what remains a hypothesis for the
full exponentially-small tower (Problems 9.1–9.4), together with the two-axis domain-of-purity clarification
(large vs small $z$; $\operatorname{Log}\mathcal F$ vs $h$). Problems 9.1–9.4 are now **all closed**
(2026-11-05): 9.1 uniform-in-$m$ purity (theorem, $\mathbb Q[i][\sqrt{\pi m}]$); 9.2 half-integer-$\pi$
structure (theorem, $\pi^{k/2}\mathbb Q[T]$); 9.3 endpoint (no constant $\alpha$; Euler's $\gamma$ enters at
$z^{-2}$); 9.4 the $z^{-3/2}$ coefficient (Bessel-saddle, $c_3=0.044202$, the "0.047" was $|c_2|$). The 2026-11-06
directions 9.6.7–9.6.14 then collapse the *structure* left open by these four and sharpen it: the harmonic tail of
§9.3.6 is exactly the instanton/trans-series of $\log\mathcal S$ (9.6.7, proved exact as a saddle in 9.6.13), the
defect admits an exact $A\cos\Theta^{\ast}$ factorization (9.6.8, shown to be a first-order complex/Riccati problem
in 9.6.14), the inverse phase is inverse-Borel-dual to $c_1$ (9.6.9), and $\log\mathcal S$ is a simple 1-summable
object with unit Stokes constants $S_1=S_2=1$ (9.6.10) but a *non-unit harmonic diagonal* $S^{(2)}=1,S^{(3)}=\tfrac12$
(9.6.11) whose Bessel sector is provably non-elementary (9.6.12).*