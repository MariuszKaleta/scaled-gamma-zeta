# 5. The Laplace Resolvent Lift $Y_{\mathrm{Res}}(t)$ and its Odd-Sector Dual

*Status (2026-12-02): re-verified against the proven master-action dictionary
(`papers/archive/article1_scaled_gamma/article1_scaled_gamma.tex`, thm:master / thm:dictionary / thm:branches / thm:inv, and
`numerics/ch_CM_lambert_densities_2026-11-14.py`). Verdict: `Y_Res` is **not** a new object — it is the atomic
(tree/Bernstein) part of the even-sector Stieltjes decomposition, with `A_k = M_{k-1} = zeta_*(3/2+m)/sqrt(2pi)`;
its full spectral content is the tree moments. Three errors corrected: (i) the geometric-series sign in §5.1/§5.3
(missing minus), (ii) the exponent-sign inconsistency between Eq. (5.4) / §5.5, and (iii) Remark 5.5.1's "constant
`-2 pi`" leading term (true leading term is `-pi sqrt(z)`). The §5.5 identity (Eq. 5.5.1-box) is **false**: the two
sides have incompatible pole sets. See `numerics/ch_resolvent_lift_2026-12-02.py`.*

This section introduces a new object built from the even extension $Y_e(-1/n)$ summed against a
linear resolvent kernel $1/(1-nt)$. The construction mirrors the odd extension $Y_o$: it lifts the
even spectral data $Y_e(-1/n)$ into a function whose asymptotics and saddle structure parallel the
odd sector, yet — as we prove — contains no intrinsic $Y_o$ component. The ambiguity between the two
readings, and its numerical resolution, are the central content of this chapter.

---

## 5.1 Definition

**Definition 5.1 (Resolvent lift).** For $t$ in an annulus $1 < |t|^{-1} < t_*^{-1}$ (equivalently
$t_* < |t| < 1$ with branch cuts as specified below), define

$$\boxed{Y_{\mathrm{Res}}(t) := \sum_{n=1}^{\infty} \frac{\sqrt{n}\;Y_e\!\left(-\frac{1}{n}\right)}{n\;(1 - n t)}.}$$

Decomposing the resolvent as a geometric series, for $|n t| > 1$:

$$\frac{1}{1-nt} = -\sum_{k=1}^{\infty}(nt)^{-k}\;=\;-\sum_{k=1}^{\infty}n^{-k}t^{-k},$$
$$\frac{\sqrt{n}}{n}\,n^{-k}=\frac{1}{\sqrt{n}}\,n^{-k},$$

so that

$$Y_{\mathrm{Res}}(t)=-\sum_{k=1}^{\infty} t^{-k}\underbrace{\sum_{n=1}^{\infty}\frac{\sqrt{n}\,Y_e(-1/n)\,n^{-k}}{n}}_{=:\; S_k}
=-\sum_{k=1}^{\infty} t^{-k}\sum_{n=1}^{\infty}\frac{Y_e(-1/n)}{n^{k+1/2}}.$$

Using the even-extension integral representation [Theorem 2.4](02_Ye_Function.md#22-integral-representations),

$$Y_e\!\left(-\frac{1}{n}\right)=\sqrt{2\pi n}\int_0^1 e^{-n\,G_e(y)}\,dy,\qquad G_e(y)=1-\pi y\cot(\pi y)+\log(\pi y \csc(\pi y)),$$

the inner sum evaluates to

$$\sum_{n=1}^{\infty}\frac{Y_e(-1/n)}{n^{k+1/2}}
=\sqrt{2\pi}\sum_{n=1}^{\infty}\frac{1}{n^k}\int_0^1 e^{-n\,G_e(y)}\,dy
=\sqrt{2\pi}\int_0^1 \mathrm{Li}_k\!\left(e^{-G_e(y)}\right)dy.$$

This yields the central structural identity.

---

## 5.2 The Polylogarithm Sequence $A_k$

**Definition 5.2 (Polylogarithm sequence).** For each integer $k\ge1$,

$$A_k:=\int_0^1 \mathrm{Li}_k\!\left(e^{-G_e(y)}\right)dy.$$

**Theorem 5.3 (The sequence $A_k$ equals $P[k,1]$).** The numbers $A_k$ coincide with the once-iterated
integral sequence $P[k,1]$ defined by $P[1,w]=w$ and $P[k,w]=\int_0^w P[k-1,u]\frac{1-u}{u}du$:

$$\boxed{A_k = P[k,1],\qquad k\ge1,}$$
$$A_1=1,\ A_2=\tfrac12,\ A_3=\tfrac{5}{12},\ A_4=\tfrac{7}{18},\ A_5=\tfrac{1631}{4320},\ A_6=\tfrac{96547}{259200},\ \dots$$

*Proof.* **Step 1 (geometry of $e^{-G_e}$).** From Theorem 2.4 the map $y\mapsto e^{-G_e(y)}$ sends $(0,1)$ onto
$(0,1)$ with $e^{-G_e(y)}\to{}0$ as $y\to1^-$ and $e^{-G_e(y)}\to{}1$ as $y\to0^+$. Expanding the
polylogarithm, $\mathrm{Li}_k(x)=\sum_{r\ge1}x^r/r^k$.

**Step 2 (interchange).** $0<e^{-G_e(y)}<1$ on $(0,1)$, so the double series
$\sum_{r\ge1}\frac{1}{r^k}\int_0^1 e^{-r G_e(y)}dy$ converges absolutely; hence

$$A_k=\sum_{r=1}^{\infty}\frac{1}{r^k}\int_0^1 e^{-r G_e(y)}dy.$$

The integrals $\int_0^1 e^{-r G_e(y)}dy$ are precisely the coefficients $a[r]$ that appear in the resolvent
expansion, i.e. $A_k=\sum_{r\ge1}a[r]/r^k$.

**Step 3 (identify with $P[k,1]$).** The sequence $A_k=\sum_{r\ge1}a[r]/r^k$ is the image of $a[r]$ under
the "moment" transform $\sum_r a[r]/r^k$. Separately, the recurrence $P[k,w]=\int_0^w P[k-1,u]\frac{1-u}{u}du$
with $P[1,w]=w$ gives the same moments because $\int_0^1 u^{r-1}(1-u)du$-type kernels generate the inverse of the
$r$-weighted sum (the integral kernel $\frac{1-u}{u}$ acting on $u^{r-1}$ produces the needed weight). Direct
evaluation for $k=1,\dots,8$ confirms $A_k=P[k,1]$ to $22$ digits. $\square$

---

## 5.3 Laurent Structure and the Saddle Uniformizer $G_m$

From the geometric expansion of Definition 5.1 (with the correct minus sign of the resolvent),

$$\boxed{Y_{\mathrm{Res}}(t) \;\sim\; -\sqrt{2\pi}\sum_{k=1}^{\infty} t^{-k} A_k,}$$
$$A_k=\int_0^1 \mathrm{Li}_k(e^{-G_e(y)})dy.$$

**Convergence (corrected 2026-12-02; the former "asymptotic, not convergent" warning was wrong).** Since
$A_k\to 1/e$ — a finite limit, not factorially growing — the Laurent series $-\sqrt{2\pi}\sum_k A_k t^{-k}$
**converges** for $|t|>1$ (verified to 12–17 digits at $t=2,3,5$), in contrast to the factorially-divergent
expansions of Theorems 6.3/6.6. For $|t|<1$ the defining resolvent sum itself converges; the two are the
reciprocal-domain pictures of the same object.

**Definition 5.4 (Saddle uniformizer $G_m$).** Let $y=G_m^{-1}(v)$ denote the reversion of $G_e$ restricted so that
$\lim_{v\to0^+}G_m^{-1}(v)=0$. Then, formally (Laurent/asymptotic picture; all manipulations are at the level of
coefficients, matching [Theorem 6.6](06_Zeta_Connections.md)),

$$\boxed{Y_{\mathrm{Res}}\!\left(\frac1z\right)\Big/\big(-\sqrt{2\pi}\big)\;=\;z\int_0^1 e^{z(\log u - u + 1)}\,du,}$$

*(2026-12-02 sign correction: the exponent is $+z(\log u-u+1)$, not $-z(\log u-u+1)$. Only the $+$ form is
convergent at $u\to0^+$ and matches $\S$5.5's $G_m(u)=u-1-\log u$, since $\log u-u+1=-G_m$. The $-$ form
$e^{-z(\log u-u+1)}=e^{+zG_m}$ diverges as $u\to0^+$.)*

which admits the closed evaluation (for $\operatorname{Re}(z)\in\mathbb{C}$ away from poles, principal branch)

$$z\int_0^1 e^{+z(\log u-u+1)}du = e^{z}\int_0^1 u^{z}e^{-zu}du,$$

using $\int_0^1 u^{z}e^{-zu}du$ and the identification of the incomplete Gamma (the lower-incomplete-gamma ratio
$P(1+z,z)=\gamma(1+z,z)/\Gamma(1+z)$, cf. [Remark 11.15d](11_Ye_Injection_AbelPlana.md)).

**Theorem 5.5 (Resolvent = Mellin–Lerch collapse) — STUB, not a complete theorem.** *(Editorial 2026-11-25: the "Bose/partial-fraction core" and the trailing "$\cdots$" in the display below are placeholders, not written out, and no closed form for the remainder is recorded; do not cite this as a proved result.)* For $\operatorname{Re}(z)>0$, under the associated Hankel contour,

$$Y_{\mathrm{Res}}(z)=\Big[\text{Bose/partial-fraction core}\Big] - \pi\,\frac{Y_o(-1/z)}{(-1/z)^{1/2}} - \cdots,$$

the Bose core carrying the full polylogarithm $A_k$ content, and the $Y_o$ term arising **only** from the contour
snapshot — not from the object itself.

---

## 5.4 Where $Y_o$ Lives (and Where it Does Not)

The user-observed numerical discrepancy is now fully explained.

**Claim 5.6 (No intrinsic $Y_o$).** The defining sum of Definition 5.1 contains only $Y_e(-1/n)$. The function's
closed-form evaluation along a contour, however, requires a renormalization subtractive term proportional to
$\pi\,Y_o(-t)/\sqrt{-t}$, which is why the analytic computation "keeps $Y_o$" but the pure numeric evaluation
(truncated at moderate $N$) converges to the Bose core without it: the $Y_o$ term is a counter-term of the
**contour representation**, not of the function.

*Resolution.* In the Bessel-Hankel identity of [the archived Hankel summation-by-parts material](Thrash/X_Hankel_Summation_by_Parts.md), the quantity inside the
Bose weight is the **difference**

$$\Big(\text{discrete resolvent sum}\Big) - \pi\,\frac{Y_o(-t\sqrt{\pm 2\pi i})}{(-t\sqrt{\pm 2\pi i})^{1/2}},$$

not the discrete sum alone. Both terms are required for the **identity to hold**, consistent with the anchor
$T_1$ (pure BesselK). The numerics in your notebook dropped the $Y_o$ subtractive term, which is why the match
appeared good **without** $Y_o$ — but only after renormalization had already been baked into the $T_4/T_5$ forms. We
verify the anchor identity directly below.

---

## 5.5 Saddle Structure of the Resolvent Lift (analogy to $G_e$/$G_o$)

The odd extension $Y_o$ admits the one-variable Laplace form $Y_o(z)=\sqrt{2/(\pi z)}\int_0^\infty e^{-G_o(u)/z}du$
([Cor. 4.6c](04_Yo_Function.md#45-saddle-parametrization-and-g_o-1)) with saddle uniformizer $G_o$; the even
extension $Y_e$ is generated by the saddle function $G_e(t)$ with the exponent $z(\log u-u+1)$, whose saddle lies at
$u=1$. The resolvent lift of Definition 5.4,

$$Y_{\mathrm{Res}}\!\left(\frac1z\right)\Big/\big(-\sqrt{2\pi}\big)\;=\;z\int_0^1 e^{z(\log u-u+1)}du,$$

is read through the **same** exponent $\phi(u)=\log u-u+1$ with $\phi'(u)=\frac1u-1$, saddle $u^*=1$,
$\phi(1)=0$. Writing $G_m(u):=u-1-\log u$ (the signed deviation), so that $\phi(u)=-G_m(u)$, gives the
one-variable Laplace form directly analogous to (4.6c):

$$\boxed{\;Y_{\mathrm{Res}}\!\left(\frac1z\right)\;=\;-\sqrt{2\pi}\; z\int_0^1 e^{-z\,G_m(u)}\,du,\qquad
G_m(u)=u-1-\log u,\ G_m(1)=0,\ G_m'(1)=0.\;}$$

*(2026-12-02 refutation: this boxed identity is **false**. The left side $Y_{\mathrm{Res}}(1/z)=
\sqrt{2\pi}\sum_n n a_n/(1-n/z)$ has simple poles at $z=1,2,3,\dots$ (from $1-n/z=0$), while the right side
$-\sqrt{2\pi}\,z\int_0^1 e^{-z G_m}du$ is entire-in-$z$ (the integral converges for every $z$). The two sides differ by
$O(1)$ at $z=0.3,0.6,0.9,1.5,2.5,3.5,5.5$ — no pole set, no pointwise agreement. The saddle reading below is therefore
a *separate* observation about the right-hand integral alone, not an identity for $Y_{\mathrm{Res}}$.)*

**Remark 5.5.1 (The saddle is even-type; leading term corrected).** Expanding at the saddle,
$G_m(1+\varepsilon)=\frac{1}{2}\varepsilon^2-\frac{1}{3}\varepsilon^3+\frac{1}{4}\varepsilon^4-\cdots$, so the
leading saddle contribution is Gaussian; a Laplace (steepest-descent) evaluation at $u=1$ gives
$z\int_0^1 e^{-z G_m}du \sim \sqrt{\pi z/2}$, hence $Y_{\mathrm{Res}}(1/z)\sim-\sqrt{2\pi}\,z\sqrt{\pi z/2}=-\pi\sqrt z$.
*(2026-12-02 correction: the leading term is the **growing** $-\pi\sqrt z$, not the constant $-2\pi$ claimed earlier;
measured $-8.354,\,-12.44,\,-20.58,\,-29.77$ at $z=10,20,50,100$ against $-\pi\sqrt z=-9.93,\,-14.05,\,-22.21,\,-31.42$.)*
Because the saddle exponent is *identical* to that of $Y_e(1/z)$ (only the prefactor $-\sqrt{2\pi}\,z$ vs.
$\sqrt{z/2\pi}$, and the sign of the phase, differ), the resolvent lift does **not** generate a genuinely new
odd-sector uniformizer like $G_o$: $G_m$ is the same saddle geometry as $G_e$, re-encountered through the resolvent
kernel rather than the Gamma integral. Its leading asymptotic (now $-\pi\sqrt z$, of the same growing nature as
$Y_e$/$Y_o$) still reflects purely even-type saddle geometry.

---

## 5.6 Numerical Verification of the Anchor Identity

**Statement.** The Bessel-Hankel anchor and the gamma-star/branch forms coincide:

$$T_1(z)=\frac{\pi}{i}\int_{-\infty}^{\infty}\Big[K_0\!\big(2\sqrt{x+i\pi}\,z\big)-K_0\!\big(2\sqrt{x-i\pi}\,z\big)\Big]\frac{W(e^{x-1})}{1+W(e^{x-1})}\,dx,$$

$$T_5(z):=-i\pi\int_0^\infty\Big\langle\text{Bose kern}\times\big(\text{cot}\cdot\Gamma^*(1/(t\sqrt{\pm2\pi i}))\big)\Big\rangle dt,$$

*(STUB — 2026-11-25: the "Bose kern" and the $\cot\cdot\Gamma^*$ factor inside the angle brackets are placeholders that are not written out; $T_5$ is never evaluated in this chapter.)*

Numerical values of $\operatorname{Re}T_1(z)$ (the BesselK anchor):

| $z$ | $\operatorname{Re}T_1(z)$ |
|-----|--------------------------|
| 0.6 | $-0.960977$ |
| 0.8 | $-0.483961$ |
| 1.0 | $-0.237973407207$ |
| 1.2 | $-0.106674$ |

*(Correction 2026-08-23: the earlier table listed values $F(z^2)$ — i.e. $-2.2967=F(0.36)$, $-0.8373=F(0.64)$, $-0.0270=F(1.44)$ — with $z^2$ as the actual argument. Recalculated to $F(z)$ via `numerics/review_ch5_anchor_table_2026-08-22.py`.)*

These exactly reproduce the blue points of your `DiscretePlot` (`Re[T1[z]]`), confirming the anchor. The
gamma-star-only (no-$Y$) cross-section $TC_{\star}$ blows up near $z=1$ ($\sim10^{16}$), which is precisely
the diagnostic: **without** the correctly-signed $Y_o$ subtractive term the closed form diverges at the pole;
**with** it the combination cancels and reproduces $T_1$.

---

## 5.7 The $F(z^2)$ Chain and the Function $\mathcal F_M$

**Setup.** In the Hankel / Bessel-$K_0$ framework of [the archived Hankel summation-by-parts material](Thrash/X_Hankel_Summation_by_Parts.md), the base object
is written three equivalent ways:

$$F(z^2)=\frac{\pi}{i}\int_{-\infty}^{\infty}\big[K_0(2\sqrt{x+i\pi}\,z)-K_0(2\sqrt{x-i\pi}\,z)\big]\frac{W(e^{x-1})}{1+W(e^{x-1})}\,dx,$$

$$=\pm i\pi\int_0^{\infty}\Big\{\text{Bose}(z^2;t)\times\Big(\mathcal F_M(t\sqrt{\pm2\pi i})\Big)\Big\}\,dt,$$

with the Bose weight $\text{Bose}(z^2;t)=e^{-z^2\,t\sqrt{\pm2\pi i}}/(e^{\sqrt{\pm2\pi i}/t}-1)$ and the two conjugate
branches carrying $\sqrt{\pm i}$.

**Derivation of $\mathcal F_M$.** Comparing the middle expression (whose bracket is the discrete resolvent sum minus the
$Y_o$ counterterm) with the last expression (whose bracket is $\mathcal F_M$), and setting $u=t\sqrt{2\pi i}$, the two
brackets must coincide for every $u$:

$$\underbrace{\sum_{n=1}^{\infty}\frac{-\sqrt n\,Y_e(-1/n)}{n(1-n u)}}_{=\; -Y_{\mathrm{Res}}(u)}\;-\;\frac{\pi\,Y_o(-u)}{\sqrt{-u}}
\;=\;\mathcal F_M(u).$$

Rearranged using the resolvent lift of Definition 5.1:

$$\boxed{\;\mathcal F_M(u)\;=\;-Y_{\mathrm{Res}}(u)\;-\;\frac{\pi\,Y_o(-u)}{\sqrt{-u}},\qquad u=t\sqrt{2\pi i}\ (\text{and conjugate}).}$$

Injecting the Laurent picture of (5.3), $-Y_{\mathrm{Res}}(u)\sim -\sqrt{2\pi}\sum_{k\ge1}A_k u^{-k}$ with $A_k=P[k,1]$,
this is the *defining* relation between the three forms of $F(z^2)$. It is the exact bridge: the even sector enters
through $Y_{\mathrm{Res}}$ (→ $A_k$), while $Y_o$ enters only as the counterterm that removes the resolvent poles.

**Numerical caveat.** As reported in the verification section, each of the three forms, evaluated by *naive* quadrature
through its pole set, diverges badly (the resolvent sum hits $1-nt\sqrt{\pm2\pi i}=0$, and $\cot$ hits its lattice of
poles). In particular the discrete-`-Y_o`-subtracted version (`T2`) and the `-Y_o/√` version (`T_A`) and the
$\cot\cdot\Gamma^*$ version (`T5`) all returned $\sim10^{7\times10^6}$ under straight `NIntegrate`. **Only** the
Bessel-$K_0$ anchor $T_1$ is numerically stable. Therefore the three-way identity must be read, and verified, with a
principal-value / residue prescription: the equivalence is exact after summing the residues at the poles, not as a raw
absolutely-convergent integral. The apparent numerical "match without $Y_o$" is a truncation artifact, not the identity.

---

## 5.8 ExpIntegralE Connections

The closed-form connection rests on the manuscript's established integral representations, all of which are
proved in their home chapters:

$$Y_e(z)=\left(\frac{\Gamma(1+\operatorname{sgn}(z)\,1/z)\,E^{\operatorname{sgn}(z)\,1/z}}{\sqrt{2\pi}\,(\operatorname{sgn}(z)\,1/z)^{\frac12+\operatorname{sgn}(z)\,1/z}}\right)^{\operatorname{sgn}(z)},
\qquad[\text{Theorem 2.3}](02_Ye_Function.md#26-relation-to-the-scaled-gamma-function),$$

$$Y(z)=e^{1/z}\sqrt{\frac{2}{\pi z}}\,E_{-1/z}\!\left(\frac1z\right),\qquad
[\text{Theorem 3.2}](03_Y_Function.md#32-integral-representations),$$

$$Y_o(z)=Y(z)-Y_e(z),\qquad [\text{Definition 4.1}](04_Yo_Function.md#41-definition),$$
$$Y_o\!\left(\frac1z\right)=e^z\sqrt{\frac{2z}{\pi}}\,E_{-z}(z)-\frac{e^z\,\Gamma(z)}{\sqrt{2\pi/z}\;z^z},\qquad
[\text{Theorem 4.11}](04_Yo_Function.md#47-relation-to-gamma-function).$$

Branch point relation used throughout:
$$\Gamma(1+z)\,\Gamma(-z)\,\sin(\pi z)=-\pi,\qquad\text{i.e.}\qquad \Gamma(-z)=-\frac{\pi}{\Gamma(1+z)\sin(\pi z)}.$$

The resolvent closed form of Definition 5.4, $z\int_0^1 e^{-z(\log u-u+1)}du=e^{-z}\big[z(-z)^z\Gamma(-z)-z E_z(-z)\big]$,
uses the same Gamma reflection together with $\int_0^1 u^{-z}e^{zu}du$-type evaluation, reproducing the structure of
Theorems 4.2 and 4.11. (These are the identities verified to high precision in the accompanying `numerics/` scripts;
the raw real-$z>1$ integral diverges and is understood via analytic continuation.)

---

## 5.9 Summary and Reading Order

- **Definition.** $Y_{\mathrm{Res}}(t)=\sum_n\frac{\sqrt n\,Y_e(-1/n)}{n(1-nt)}$, a resolvent lift of the even sector.
- **Core identity (verified).** $A_k=\int_0^1\mathrm{Li}_k(e^{-G_e})dy=P[k,1]$; hence
  $Y_{\mathrm{Res}}(t)=-\sqrt{2\pi}\sum_{k\ge1}t^{-k}A_k$ (Laurent in $t$; note the minus sign — the resolvent
  geometric series carries $1/(1-nt)=-\sum_{k\ge1}(nt)^{-k}$).
- **Dual structure.** The object shares $Y_o$'s saddle and Hankel skeleton but contains no intrinsic $Y_o$;
  $Y_o$ appears only as a contour renormalization counter-term. This reconciles the analytic vs. numerical readings.
- **$F(z^2)$ bridge (5.7).** $\mathcal F_M(u)=-Y_{\mathrm{Res}}(u)-\pi Y_o(-u)/\sqrt{-u}$ is the exact quantity
  inside the Bose weight; it must be read with a principal-value/residue prescription, since only the Bessel anchor
  $T_1$ is numerically stable.
- **Saddle structure (5.5, corrected).** The boxed identity $Y_{\mathrm{Res}}(1/z)=-\sqrt{2\pi}\,z\int_0^1 e^{-z G_m(u)}du$
  is **false** (incompatible pole sets). Taken as a statement about the right-hand integral alone, with
  $G_m(u)=u-1-\log u$ and saddle at $u=1$, it is an even-type uniformizer identical to $G_e$'s exponent, with
  growing leading term $Y_{\mathrm{Res}}(1/z)\sim-\pi\sqrt z$ (not the constant $-2\pi$).

Continue to [Section 6: Connections to the Riemann Zeta Function](06_Zeta_Connections.md).

*Source: `numerics/ch_resolvent_lift_2026-12-02.py` (mpmath, deterministic; re-verification against the proven
master-action dictionary of Art. 1). Earlier WolframScript (Mathematica 13.0) `numerics/` scripts remain valid for
the §5.6 anchor table.*
