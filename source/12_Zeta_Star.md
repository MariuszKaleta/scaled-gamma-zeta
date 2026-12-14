# 12. The $Y_e$-Lifted Zeta $\zeta_*$

> **Part III — full-fledged chapter, numbered 12 (assigned 2026-11-25).** $\zeta_*$ is the third pillar of
> [Część III](../Structure_Variant_A.md) (zeta connections, the base object $\mathcal F$, and $\zeta_*$), standing
> beside Chapters 6–11. This file is its complete home: definition, the delimitation theorem ZS.1 (rationality is
> *weight-only*), the triple unification, the analytic structure (order 1, no FE, no Euler product, the corrected zero
> law), and the common singularity lattice $2\pi i\mathbb Z$. Its chapter number was deferred through the assembly and
> is now fixed at 12; cross-references cite `12_Zeta_Star.md` by name (results carry the local `ZS.N` labels, and the
> sections keep their local numbers 1–6). The injection-side *derivation* ($\zeta_*$ as the Abel–Plana lift of $\Gamma^*$) remains
> [Chapter 11](11_Ye_Injection_AbelPlana.md) §11.3 and §11.15.5, which this file complements and cross-links (see §6).*

---

## 1. Definition and equivalent forms

**Definition ($\zeta_*$).** This is the same object as the *Ye-lifted zeta* of [Definition (11.5)](11_Ye_Injection_AbelPlana.md#113-the-ye-lifted-zeta), restated here in its canonical tree and master-action forms. For $\operatorname{Re}s>1$, the *lifted zeta* is

$$\zeta_*(s):=\sum_{n\ge1}\frac{n^{-s}}{\Gamma^*(n)}=\sum_{n\ge1}n^{-s}\,Y_e\!\Bigl(-\tfrac1n\Bigr),\qquad \Gamma^*(n)=\frac{\Gamma(n)}{\sqrt{2\pi}\,n^{n-1/2}e^{-n}},$$

so that $1/\Gamma^*(n)=\sqrt{2\pi}\,n^{3/2}a_n$ with the tree atom $a_n=n^{n-1}e^{-n}/n!$. The tree form

$$\zeta_*(s)=\sqrt{2\pi}\sum_{n\ge1}a_n\,n^{\,3/2-s},\qquad \sum_n a_n(ex)^n=T(x)=-W_0(-x), \tag{ZS.1}$$

and the master-action form

$$\zeta_*(s)=\frac{\sqrt{2\pi}}{\Gamma\bigl(s-\tfrac12\bigr)}\int_0^1\bigl[-w-\log(1-w)\bigr]^{s-\tfrac32}\,\mathrm dw \tag{ZS.2}$$

are exact. At $s=\tfrac12$, $\zeta_*(\tfrac12)=-\tfrac23\sqrt{2\pi}=-1.671085516420861$ (Thm 11.3 / Cor. 11.4).
Near $s=0$: $\zeta_*(s)=-\tfrac1{12s}+c_0+O(s)$ with $c_0=-0.5398928$; the Laurent coefficients
$c_\psi=0.0158421629$, $\kappa=0.9362901688$ are the Stieltjes-type constants of $\zeta_*$.

**Semigroup/Mellin reading (2026-11-25, verdict "full").** The tree form (ZS.1) is a **Mellin transform over the
multiplicative semigroup $\mathbb N$**: $\zeta_*(s)=\sqrt{2\pi}\,\mathcal M[\mu](s-\tfrac32)$ with
$\mu=\sum_{n\ge1}a_n\,\delta_{\log n}$. The index $n$ that runs the Mellin/weight is the *same* index that
parametrizes the additive gamma convolution semigroup $\{\mathrm{Gamma}(n,1)\}_n$ (closed under
$\mathrm{Gamma}(m,1)*\mathrm{Gamma}(n,1)=\mathrm{Gamma}(m+n,1)$, i.e. $n\mapsto n+1$): the normalizer
$\Gamma(n)=(n-1)!$ is the $n$-fold convolution of $\mathrm{Exp}(1)$, its **Stirling rectification** $\Gamma^*(n)$
(Def. 2.12) is the unit correction of that normalizer, and $\Gamma^*(n)$'s reciprocal is exactly the tree atom
$1/\Gamma^*(n)=\sqrt{2\pi}\,n^{3/2}a_n$ (verified term-by-term to $9\times10^{-72}$). So "$\zeta_*$ = the Dirichlet
series over the gamma semigroup weighted by the tree atom", and the tree weight and the semigroup weight are the
*same* number. *Source: `numerics/ch_levy_cumulants_2026-11-25.py`.*

**Why exactly $\tfrac32$ (exponent split, symbolic, residual 0).** The weight
$n^{-s}/\Gamma^*(n)=\sqrt{2\pi}\,n^{-s}\,n^{3/2}a_n$ has exponent $3/2=\tfrac12+1$: the $\tfrac12$ is the synthetic
Stirling scale $\sqrt{2\pi n}$ (the CLT scale), the $1$ is the tree/Poisson anomaly
$n\,a_n=n^{n}e^{-n}/n!=\Pr(\mathrm{Pois}(n){=}n)$. Clean form
$$\Gamma^*(n)=\frac1{\sqrt{2\pi n}\,\Pr(\mathrm{Pois}(n){=}n)},$$
witness $1/\Gamma^*(n)=\sqrt{2\pi}n^{3/2}a_n$ to $2.85\times10^{-39}$.

**Additive ↔ multiplicative duality.** $\mu=\sum_n a_n\delta_{\log n}$ is the log-image of $\sum_n a_n\delta_n$; the
Mellin transform is the Laplace transform of the log-image. Additively, $\hat\rho(t)=\sum_n a_n e^{-nt}=-W_0(-e^{-1-t})$
(verified to $0.0$) with generator ODE $\hat\rho''=-\hat\rho'(1-\hat\rho')^2$ (Riccati in disguise, $10^{-42}$) and
resolvent $=$ Laplace of the survival function — the *same* tree object drives both the multiplicative-Dirichlet and
the additive-exponential reading.

**Proposition ZS.3 (Stieltjes-transform coupling of $\zeta_*$).** With the completely-monotone Stieltjes function
$\phi(\lambda)=\sum_{n\ge1}a_n/(n+\lambda)$ and $\psi(\lambda)=\lambda\,\phi(\lambda)$, the Fubini + Euler-$\beta$ identity
$\int_0^\infty t^{-w}(1+t)^{-1}\,dt=\pi\csc(\pi w)$ (verified $10^{-13}\ldots10^{-22}$) gives the exact coupling
$$\zeta_*(s)=\sqrt{\tfrac2\pi}\,\cos(\pi s)\int_0^\infty\lambda^{\tfrac12-s}\,\psi(\lambda)\,d\lambda,\qquad
\psi(\lambda)=\lambda\sum_{n\ge1}\tfrac{a_n}{n+\lambda},$$
witness $w=0.3\to2.8\times10^{-12}$.

**Corollary ZS.3 (Taylor coupling to the rational tree moments).** Expanding at $\lambda=0$,
$\psi=\sum_{m\ge1}(-1)^{m-1}M_m\lambda^m$ with the rational moments $M_m=\sum_n n^{n-1-m}e^{-n}/n!$, i.e.
$M_m=\zeta_*(\tfrac32+m)/\sqrt{2\pi}$ (verified $9.8\times10^{-21}$ at $m=4$): the Stieltjes coupling reproduces the upward
rational lattice of §3 term by term.

**Remark ZS.5 (Riccati-difference identity for the tree Dirichlet series; 2026-11-26).**
Write $S(a)=\sum_{n\ge1}a_n n^{-a}$ (so $\zeta_*(s)=\sqrt{2\pi}\,S(s-\tfrac32)$) and
$\rho(t)=(1-w)/w$, $w=1+W_0(-e^{-1-t})$, so that $S(a)=\tfrac1{\Gamma(a+1)}\int_0^\infty t^a\rho(t)\,dt$.
The generator Riccati ODE $\rho'=-\rho(1+\rho)^2$ (cf. the additive duality above) integrates — by parts in $t$
against $t^a$, then by the discrete Bernstein measure $\rho=\sum_n n\,a_n e^{-nt}$ — into the **exact
positive difference identity**
$$S(a-1)-S(a)\;=\;2\,D_2(a+1)+D_3(a+1),\qquad
D_2(b)=\sum_{n,m}\frac{n\,m\,a_n a_m}{(n+m)^b},\quad
D_3(b)=\sum_{n,m,p}\frac{n\,m\,p\,a_n a_m a_p}{(n+m+p)^b},$$
whose right side is a sum of *positive* tree convolutions, convergent for $b>1$ (i.e. $a>0$). For integer $a$ it
is rational, e.g. $S(1)-S(2)=\tfrac12-\tfrac5{12}=\tfrac1{12}=2D_2(3)+D_3(3)$ (verified to $10^{-16}\ldots10^{-34}$).
*Qualification:* the positivity is genuine only above the abscissa ($a>0$); descending to the probe arguments
$a=s-\tfrac32<-\tfrac32$ of the "$\le2$ zeros per gap" question (§6, open item 3) continues the identity
meromorphically, but $D_2,D_3$ there become divergent Dirichlet series whose continuation oscillates in sign —
so this identity does **not** yield a sign control for the gap zeros. It is the same all-positive object as the
tree moments, but reads one order below the abscissa. *Source: `numerics/ch11_dirichlet_tail.py`.*

**Proposition ZS.4 (closed form for $\phi$ via the lower incomplete Gamma).**
$$\phi(\lambda)=\tfrac1\lambda-\tfrac{e^\lambda}{\lambda^{\lambda+2}}\,\gamma(\lambda+1,\lambda),$$
consistent with the independent Laplace integral to $\sim10^{-15}$; it re-expresses the same resolvent kernel through the
incomplete-gamma ratio that enters the bridge $1-Y_o/Y_e=2P(1{+}s,s)$.

*Source for this block: `numerics/ch_semigroup_zetastar_2026-11-25.py`
(Sato 1999 semigroup; Widder 1941 Mellin–Stieltjes; Johnson–Kotz Gamma; Flajolet–Sedgewick §II.5 tree function).*

---

## 2. Delimitation theorem: the rationality of $\zeta_*$ is weight-only

The central structural fact, established in this session (`notes/SYNTHESIS_halfzeta_ladder.md`,
`numerics/ch_weight_zetastar_2026-11-25.py`):

**Theorem ZS.1 (rationality regulator is the tree atom; not a property of $\zeta$).**
*The minimal regulator that turns the divergent/lattice sum into a rational sequence is exactly the
tree atom; no polynomial or truncated-Stirling weight does it.*

(i) **The regulator is minimal.** $w(n)=1$ gives $\zeta$ (transcendental half-integer values). Any weight
$w(n)=n^\alpha$, any polynomial weight, or any truncated-Stirling weight $\sum_{j\le J}r_j n^{-j}$ leaves the
sum at half-integers **seed-transcendental** (it is a $\mathbb Q$-linear combination of the $\zeta(\tfrac12+j)$ seeds).
Only $1/\Gamma^*(n)=\sqrt{2\pi}\,n^{3/2}a_n$ rationalizes, because the Cayley substitution $x=eTe^{-T}$
($dt/t=(1-T)dT/T$) turns **every** tree-moment integral $\int_0^1 T^{m}(1-T)\,dT/T$ into a **rational polynomial
integral**, $M_m=P_m(1)\in\mathbb Q$.

(ii) **The ladder runs on raw seeds.** The half-zeta ladder (the bilateral decomposition of $Y_o$) is built from
$\zeta(\tfrac12\pm i)$; the $\Gamma^*$-weighting does **not** re-weight those coefficients — it re-weights the defining
series $n^{-s}\to n^{-s}/\Gamma^*(n)$, a *different* object. Crisp witness: $\zeta(\tfrac12)=-1.460354\dots$ (inert)
versus $\zeta_*(\tfrac12)=-\tfrac23\sqrt{2\pi}$.

(iii) **Same regulator, same log-generator.** $1/\Gamma^*(n)$ is the unit weight of the two fundamental
log-generators $\{1/(n a_n),\ \theta_n\}$ ($\sum Q(n)n^{n-1}z^n/n!=\ln\frac1{1-T}$, $\sum\theta_n n^{n-1}z^n/n!=\ln\frac{1-T}{\sqrt{1-ez}}$).
Hence the chain $\text{tree-atom-weighted sums}\leftrightarrow\log/T\leftrightarrow\text{rationality of }\zeta_*$ is one dictionary. $\square$

**Consequence (delimitation).** There is **no** formula for $\zeta(\tfrac12+n)$ extracted from this circle: the
transcendental seeds survive, and the rationality lives **entirely in the weight**. What the Ramanujan/Borel
summation of the divergent half-zeta ladder produces is $\zeta_*$ — a genuinely new meromorphic object — not new
information about $\zeta$ itself.

---

## 3. The triple unification (coefficient dictionary)

**Canonical statement.** This is the single full statement of the triple-unification identity
$E(m)\leftrightarrow\zeta_*\leftrightarrow C[2m-1]$; the fuller narrative version is
[Remark 11.4.1](11_Ye_Injection_AbelPlana.md#114-the-ye-injected-abelplana-formula),
and [Remark 4.10b](04_Yo_Function.md), §4.11 and [Part II](Parts/Part2_Probabilistic_Bridge.md) restate it in the
context where it is applied.

For $m\ge2$, the **same** rational number is (i) the $\Gamma^*$-weighted zeta value, (ii) the rational tree moment
$E(m)$, and (iii) the odd Nemes coefficient $C[2m-1]$ (Remark 11.4.1, Remark 4.10b):

$$E(m)=\tfrac{2}{\sqrt{2\pi}}\zeta_*\bigl(\tfrac32-m\bigr)=(-1)^m(m-1)!\,2^m C[2m-1]=-\Gamma(m)\operatorname*{Res}_{u=0}\bigl(u+\log(1-u)\bigr)^{-m},$$
$$E(1)=-\tfrac13=1-2C[1]\ \ (\text{the lone branch-point arc, exceptional only for the preceding $E(m)$ identification}).$$
The separate coefficient bridge nevertheless holds for **every** $m\ge1$:
$$\zeta_*(\tfrac32-m)=\sqrt{2\pi}\,(-1)^m(m-1)!\,2^{m-1}C[2m-1].$$
In particular $\zeta_*(\tfrac12)=-\tfrac23\sqrt{2\pi}$, while the analytic continuation gives
$C_{\rm odd}(1)=\tfrac16\ne C[1]=\tfrac23$; the exception at $m=1$ is not an exception to this separate bridge.

Upward: $\zeta_*(3/2+m)=\sqrt{2\pi}M_m$ with $M_m=\sum_n n^{n-1-m}e^{-n}/n!\in\mathbb Q$ ($M_0..M_5=1,\tfrac12,\tfrac5{12},\tfrac7{18},\tfrac{1631}{4320},\tfrac{96547}{259200}$),
and $M_m\to e^{-1}$ (only the **lower** branch $C[2m-1]$ decays super-exponentially). The Ramanujan ladder reads
$\rho_r=-\tfrac{(-1)^r}2 E(r+1)$ for $r\ge1$, $\rho_0=\tfrac13=-E(1)$.

**Corollary ZS.1 (the bridge — an exact split of $\zeta$ at half-integers into rational and transcendental parts).**
Combining Prop. 11.14 ($\zeta=\zeta_*-R$) with eq. 11.9c gives, for $m\ge2$,

$$\boxed{\;\zeta\bigl(\tfrac32-m\bigr)=\tfrac{\sqrt{2\pi}}{2}\,E(m)\;-\;R\bigl(\tfrac32-m\bigr),\qquad
R(s)=\sum_{n\ge1}n^{-s}\Bigl(\tfrac1{\Gamma^*(n)}-1\Bigr)\;}$$

(2-line consequence; verified on three independent legs to $10^{-12}\ldots10^{-44}$, `numerics/ch_ramanujan_P1_2026-11-25.py`).
The split is *exact*: the rational content of $\zeta$ on the negative half-integer lattice sits entirely in the
$E(m)$ term, while the transcendental odd-half content $\zeta(m-\tfrac12)$ (via the functional equation) sits
entirely in $-R$. Consequently $R(\tfrac32-m)$ is **not** a Bernoulli/$\zeta(2n)$ combination — the ladder
$R(s)=\sum_k c_k\zeta(s+k)$ runs over half-integer arguments only (the even/Bernoulli sector is absent). The
$m=1$ position is the lone exception to that $E(m)$-term form: $\zeta(\tfrac12)=-\tfrac23\sqrt{2\pi}-R(\tfrac12)$
($=2\sqrt{2\pi}E(1)-R(\tfrac12)$), matching the branch-point arc $E(1)=1-2C[1]$. This is the concrete form of the
delimitation of §2: there is no formula *for* $\zeta(\tfrac12+n)$ here — the bridge merely separates what is rational
(from the tree) from what is transcendental (the odd-half zeta), cleanly.

**Convergent polylogarithmic representation (proved, with numerical checks).**
Let $T_K$ have the normalized density $K(t)$ from §1 (so
$\mathbb E[e^{-sT_K}]=1-1/\Gamma^*(s)$). Then, throughout $\operatorname{Re}s>0$,
$$\boxed{\;R(s)=-\mathbb E\big[\operatorname{Li}_s(e^{-T_K})\big]
=\sqrt{2\pi}\int_0^\infty K(t)\operatorname{Li}_s(e^{-t})\,dt\;}$$
with **absolute convergence**. Indeed, expanding the polylogarithm and applying Tonelli gives
$$-\mathbb E\big[\operatorname{Li}_s(e^{-T_K})\big]
=\sum_{n\ge1}n^{-s}\mathbb E[e^{-nT_K}]
=\sum_{n\ge1}n^{-s}\bigl(\Gamma^*(n)^{-1}-1\bigr)=R(s),$$
and Robbins' bound supplies $|1/\Gamma^*(n)-1|\le1/(12n)$, hence domination by
$\zeta(1+\operatorname{Re}s)/12$. The single integral follows by Tonelli and
$\mu_K=-\sqrt{2\pi}K>0$. The same positive-domination argument justifies the endpoints $s=1$ and
$s=\tfrac12+i\gamma_1$; this is a convergent representation, not a new zero-location mechanism.
*Numerically checked at dps 40–50 (`numerics/ch_W_polylog_convolution.wl`); the proof is the Tonelli argument above.*

**Corollary ZS.2 (the functional equation on the half-integer ladder — explicit $C[2m{-}1]$ from $\zeta(m-\tfrac12)$).**
Combining the triple unification with the Riemann functional equation (for $\zeta$ itself, *not* $\zeta_*$, which has
none — §4) gives, for $m\ge2$,
$$\zeta\big(\tfrac32-m\big)=\kappa_m\,(2m-3)!!\;2^{2-2m}\,\pi^{1-m}\;\zeta\big(m-\tfrac12\big),$$
where $\kappa_m=\cos\frac{m\pi}2+\sin\frac{m\pi}2\in\{\pm1\}$ ($+1$ for $m\equiv0,1\pmod4$, $-1$ for $m\equiv2,3\pmod4$),
and, equivalently, $\Gamma(m-\tfrac12)=\sqrt\pi\,(2m-3)!!\,2^{1-m}$ and $\sin\tfrac{\pi(3/2-m)}2=\tfrac{\sqrt2}{2}\kappa_m$.
Substituting into the bridge (Cor. ZS.1) yields the explicit identity
$$\boxed{\;C[2m-1]=\frac{(-1)^m}{\sqrt{2\pi}\;2^{m-1}(m-1)!}\Big[\kappa_m\,(2m-3)!!\;2^{2-2m}\,\pi^{1-m}\,\zeta\big(m-\tfrac12\big)+R\big(\tfrac32-m\big)\Big]\;}$$
with $R(s)=\sum_{n\ge1}n^{-s}\big(\tfrac1{\Gamma^*(n)}-1\big)$ as in Cor. ZS.1. The equivalent form with the raw FE factor
$2^{3/2-m}\pi^{1/2-m}\sin\frac{\pi(3/2-m)}2\Gamma(m-\tfrac12)$ in place of $\kappa_m(2m-3)!!\,2^{2-2m}\pi^{1-m}$ is verified
identically; both forms hold to $10^{-41}$.

**Honest qualification.** This is a *tautology* (the composition P1 $\circ$ FE): substituting back
$R(\tfrac32-m)=\zeta_*(\tfrac32-m)-\zeta(\tfrac32-m)$ and the triple unit reduces it identically to the classical FE, so
the *only* new content is the pure FE read on the half-integer ladder. The FE is the involution $s\mapsto1-s$, which
preserves the class mod $\tfrac12$: it **never mixes the even sector (integer, $\zeta(2n)\leftrightarrow\zeta(1-2n)=-B_{2n}/(2n)$)
with the odd one (half-integer, $\zeta(m-\tfrac12)\leftrightarrow\zeta(\tfrac32-m)$)**. Thus this identity is a bridge
*within* the odd sector (lower branch of the ladder $\leftrightarrow$ upper branch), **not** a bridge to the
Bernoulli / $\zeta(2n)$ sector.

*Source: `numerics/ch_ramanujan_P2_2026-11-25.py`.*

**Remark ZS.3 (analytic structure of $E(s)$: the Laurent tower; $\Phi$ is meromorphic of order 2).**
The master-action pair
$$E(s)=\frac{\Gamma(s)\Phi(s)}{2\pi i},\qquad
\Phi(s)=\int_0^\infty\Big[(1+u+\log u+i\pi)^{-s}-(1+u+\log u-i\pi)^{-s}\Big]du ,$$
has the following (corrected) analytic structure, replacing the earlier "$\Phi$ entire" shorthand: $\Phi$ is
**meromorphic (not entire)**, holomorphic on $\operatorname{Re}s>0$, with at $s=-n$ ($n\ge1$) a pole of **order $n$** and
leading coefficient $-2\pi i\,n!$, and the finite regular value $\Phi(0)=-2\pi i$. Correspondingly $E$ has at $s=-n$
($n\ge0$) a pole of **order $n+1$** with principal part
$$\boxed{\;E(s)=\sum_{k=0}^{n}\frac{(-1)^{k+1}p_{n-k}}{(s+n)^{k+1}}+E^{\rm reg}_n(s),\qquad
p_j=[x^j]P(x),\quad P(x)=\exp\!\Big((\gamma-1)x-\tfrac{\zeta(2)}2x^2+\tfrac{\zeta(3)}3x^3-\cdots\Big).\;}$$
The leading coefficient is $(-1)^{n+1}$ (an integer $\pm1$), **not** $-d_n$. Low orders: $s=0$: $-\frac1s$;
$s=-1$: $\frac1{(s+1)^2}+\frac{1-\gamma}{s+1}$; $s=-2$: $-\frac1{(s+2)^3}+\frac{\gamma-1}{(s+2)^2}-\frac{\frac{(\gamma-1)^2}{2}-\frac{\pi^2}{12}}{s+2}$.

The inverse-Stirling numbers $d_n$ are residues of $\zeta_*$, **not** of $E$:
$\operatorname{Res}_{s=1-n}\zeta_*(s)=d_n$ with $d_n=[x^{-n}]1/\Gamma^*_{\rm std}(x)$ (rational, Bernoulli), while
$p_j\in\mathbb Q(\gamma,\zeta(2),\zeta(3),\dots)$ are transcendental. Only the $n=0$ position coincides,
$\operatorname{Res}_{s=0}E=-1=-d_0$ (there the pole is genuinely simple). Consequently
$C_{\rm odd}(s)=e^{i\pi s}\Phi(s)/(2^{s+1}\pi i)$ is **meromorphic (not entire)**: a pole of order $n$ at $s=-n$ with
leading coefficient $(-1)^{n+1}2^n n!$; $C_{\rm odd}(0)=-1$ and $C_{\rm odd}(m)=C[2m-1]$ for $m\ge2$ are unchanged.

**Closed form of the tower (single-index).** From $F(u)=P(-u)/\Gamma(u)=\frac{e^u\sin(\pi u)}{\pi}$ (via the exact
cancellation $P(-u)\Gamma(1-u)=e^u$),
$$a_{n,n-\nu}=-2\pi i\sum_{\rho=0}^{\nu+1}(-1)^{\nu+1-\rho}F_\rho\,\bigl|s(n+1,\nu+2-\rho)\bigr|,\qquad
F_\rho=\frac{(1+\pi^2)^{\rho/2}\sin(\rho\arctan\pi)}{\pi\,\rho!},$$
where $|s(n,m)|$ are the unsigned Stirling numbers of the first kind. Leading $a_{n,n}=-2\pi i\,n!$, subleading
$a_{n,n-1}=2\pi i\,n!(H_n-1)$; there is **no** "$n!\times f_\nu$" factorization (the $\nu$-side is the universal kernel
$F$, the $n$-side the Stirling polynomial).

**Order 2 / genus 2.** $\Phi$ has genus $2$; its canonical product is fixed by the two constants (through the finite
parts of $E=-1/s+e_0+e_1s+\cdots$): $q_1=\Phi'(0)/\Phi(0)=-1$ (from $S_0=T(e^{-1})=1$ and the Frullani-type
$I_{10}+I_{\infty0}=-\gamma$) and
$$q_2=-e_1-\frac{(1+\gamma)^2}{2}-\frac{\pi^2}{12}=0.202896441205802488\ldots$$
(transcendental, through the tree-log constant $S_1=\sum_m m^{m-1}e^{-m}\ln m/m!$).

The leading-order datum $(-1)^{n+1}$ (pole order $n+1$) already appears as the input to
[Prop. 8.5.2](08_Product_Formula_F.md#85-behaviour-at-the-origin); the present remark is its full Bell/tower/closed-form/genus-2
home. This **supersedes** the earlier shorthand "$\Phi$ entire", "simple poles of $E$",
"$\operatorname{Res}E(-n)=-d_n$", "$C_{\rm odd}$ entire" (cf. `numerics/ch13_E_residues_2026-11-15.py`,
`numerics/ch13_Codd_continuation_2026-11-13.py`, both already flagged SUPERSEDED).

*Source: `numerics/ch13_E_Laurent_tower_2026-11-18.py`, `numerics/ch13_Laurent_tower_closedform_2026-11-19.py`,
`numerics/ch13_E_Laurent_tower_2026-11-18.py`, `numerics/ch13_Laurent_tower_closedform_2026-11-19.py`.*

**Remark ZS.4 (real zeros of $E(s)$).**
The real zeros $\sigma_n$ of $E(s)$ follow
$$\boxed{\;\sigma_n=2n+\tfrac32-\tfrac1{6n}+O(n^{-2}\log n),\;}$$
with $\sigma_1=3.3316930311985\ldots$ (the "internal" zero $s_E\approx3.33$ is the $n=1$ member of the same family).
Mechanism: $E(s)=\frac{\zeta(\tfrac32-s)}{\sqrt{2\pi}}+R(s)$ with
$R(s)=\frac1{\sqrt{2\pi}}\sum_{k\ge1}c_k\,\zeta(\tfrac32-s+k)$ and the inverse-Stirling coefficients
$c_k=(1,-\tfrac1{12},\tfrac1{288},\tfrac{139}{51840},\dots)$; the zeros are the skeleton of the trivial zeros
$\zeta(\tfrac32-s)$ (at $2n+\tfrac32$) plus the Stirling correction
$\delta_n=+R(\sigma_m)\sqrt{2\pi}/\zeta'(-2m)\to-\tfrac1{6n}$ (the constant $-\tfrac16=-2c_1$ from $c_1=-\tfrac1{12}$).
The integer values $E(m)$ are the Ramanujan Entry-48 sequence (O'Sullivan arXiv:2205.08504 / 2208.02898; OEIS
A260306 / A065973) — **no new zeta content**; the novelty is the coherent repackaging through the master-action / $W$.
(First zeros: $\sigma_2=5.4089225$, $\sigma_3=7.4406177$, $\sigma_4=9.4565592$, $\sigma_5=11.4657986$,
$\sigma_{11}=23.4847886$.)

*Source: `numerics/ch13_E_zero_asymptotics_2026-11-15.py`.*

---

## 4. Analytic structure of $\zeta_*$ (order 1, no FE, no Euler product)

**Proposition ZS.2 (Hadamard).** $\zeta_*$ is meromorphic of order $1$, infinite type; the entire reduction
$f(s)=\zeta_*(s)(1-s)/\Gamma(s)$ is a genus-$1$ canonical product with $f(0)=-1/12$,
$f'(0)/f(0)=-12c_0-1+\gamma=6.0559294527903859165$:

$$\zeta_*(s)=-\frac1{12}\,e^{(-12c_0-1+\gamma)s}\,\frac{\Gamma(s)}{1-s}\,\Pi_{\rm real}(s)\,\Pi_{\rm complex}(s),\qquad
\Pi_{\rm real}=\prod_{z\in\mathbb R}(1-\tfrac sz)e^{s/z},\quad
\Pi_{\rm complex}=\prod_{\operatorname{Im}\rho^*>0}(1-\tfrac s{\rho^*})(1-\tfrac s{\overline{\rho^*}})e^{2s\operatorname{Re}(1/\rho^*)}.$$

*(erratum 2026-12-02: the formula now carries the conjugate-pair product $\Pi_{\rm complex}$ over the complex zeros; the earlier
real-only form omitted it — see `numerics/ch_laguerre_polya_fix.py`.)*

**No functional equation.** The pole lattice $\{1-j\}_{j\ge0}$ is one-sided (residues $r_j$), so no
$\zeta_*(s)=\gamma(s)\zeta_*(c-s)$ holds for any $c$. **No Euler product:** $1/\Gamma^*$ is non-multiplicative.
**Real zero law:** for every $n\ge1$ the gap $(-n,-n{+}1)$ contains exactly two zeros when $n$ is odd and one when
$n$ is even, all real and simple ($N(T)\sim\tfrac32T$). Theorem ZS.6 gives the analytic proof for $n\ge5$ and the
40-digit certification for $n=1,\dots,4$. Separately, there are locally certified **Riemann-image** zeros and an
infinite **Bohr--Liouville** family, described below; these are not part of the negative-axis census.
**Local examples (homotopy / `numerics/ch_homotopy_zeta_tau.py`):** $\zeta_*$ is not strip-zero-free. Its first
Riemann-image examples include $0.5545590873+14.1312727572i$, $0.5467352955+21.0246871070i$, and
$0.5433466897+25.0059449908i$ (independent complex Newton, residuals $10^{-45}$–$10^{-47}$). These finite examples
do not imply a universal rightward-drift law.
Reflection reduction (Prop. 11.17): $\zeta_*(s)=-\sqrt{\tfrac2\pi}\Gamma(\tfrac32-s)\cos(\pi s)G(s)$, so the zeros are
those of a $\sin$-modulated Mellin transform of the completely monotone tree density $\rho=(1-w)/w$.
The on-axis continuum values: $\zeta_*(\tfrac14)=-1.18874456051002$, $\zeta_*(\tfrac34)=-3.59818918880668$,
$\zeta_*(\tfrac54)=4.47961365445466$. Hierarchy $\zeta_*^{(m)}(s)=\sum n^{-s}/\Gamma^*(n)^m$ has residue $-m/12$ at $s=0$.

**Local strip census for the first 21 Riemann zeros (2026-11-25; `numerics/ch_zetastar_stripzeros_2026-11-25.py`).**
The homotopy $\zeta_\tau=\tau\zeta+(1-\tau)\zeta_*$ tracks each of $\rho_1,\dots,\rho_{21}$ to exactly one zero of
$\zeta_*$ (independent Newton, dps 45, residuals $\sim10^{-45}$), with no extra zero detected in this finite computation.
All 21 images have $\operatorname{Re}\in(0.527,0.555)$. Writing $\Delta(s)=\zeta_*(s)-\zeta(s)$, the corresponding
first-order offset is $\delta_n=-\Delta(\rho_n)/\zeta'(\rho_n)$; it reproduces the computed real parts to RMS
$1.3\cdot10^{-3}$. Their slow, non-monotone variation is not a pure power law. In the same tested boxes the argument
principle gives $N_*(T)=N(T)$ at $T=30,50,60,70,80$ (values $3,10,13,17,21$), with no $(3/2)T$ surplus in the strip;
the negative-axis surplus is a separate census. These are finite-range statements, not a global bijection or a universal
rightward-drift law. The path starting at $\rho_1$ has $\operatorname{Re}_\tau$ increasing monotonically from $0.500$
to $0.5546$ as $\tau\to0$, with total imaginary motion $3.5\cdot10^{-3}$.

**Lehmer-pair delimitation (local Riemann-image zeros).** Near
$(\gamma_{6709},\gamma_{6710})=(7005.06287,7005.10056)$, individual-zero Rouché fails because the inter-zero peak
$|\zeta(\tfrac12+it)|=0.003967$ is below the perturbation floor $0.031378$, whereas cluster Rouché succeeds on
$|w-\rho_{\rm mid}|=0.20$ (ratio $2.811$). The two local $\zeta_*$ zeros are
$w_1^*=0.588765428388+7005.0489423236i$ and $w_2^*=0.434124015081+7005.1013911275i$.
Thus one lies right and the other **left** of $\operatorname{Re}s=\tfrac12$: individual pairing and universal
rightward drift are both false, while cluster-level zero counting survives.
*Source: `notes/NOTE_R4_bose_rouche.md`.*

**Bohr–Liouville family (separate from all Riemann-image censuses).** The Liouville surrogate
$$F_\lambda(\sigma)=\frac{\zeta(2\sigma)}{\zeta(\sigma)}+R_\lambda(\sigma)$$
has a simple real zero at $\sigma_0=1.03261947832301890628814126541\ldots$, with
$F_\lambda'(\sigma_0)=1.4538449\neq0$. Bohr–Kronecker–Hurwitz therefore gives infinitely many $\zeta_*$ zeros with
$\operatorname{Re}\rho\to\sigma_0$ and $\operatorname{Im}\rho\to\pm\infty$. These zeros lie in $\operatorname{Re}s>1$
and are not perturbations of Riemann zeros in the critical strip. Consequently
$1.0326194783\ldots\le\Theta_*<1.09$, where $\Theta_*$ is the supremum of the real parts of zeros in
$\operatorname{Re}s>1$; a specific large-height representative has not been located. This third family must be
included in the zero factor of Proposition ZS.2 and must not be conflated with either the real integer-gap spectrum or
the finite Riemann-image samples. *Source: `notes/NOTE_bohr_zetastar.md`.*

**No $p$-adic interpolation — no Kubota–Leopoldt analogue (negative, proven).** The tree moments
$E(m)=\tfrac2{\sqrt{2\pi}}\zeta_*(\tfrac32-m)$ ($m\ge2$) admit **no** Kummer-type congruences, hence $\zeta_*$ has no $p$-adic
interpolation for any odd $p$ ($p=3$ included). Mechanism: $\nu_p(\operatorname{den}E(m))\to\infty$ roughly like
$m/(p-1)$, and $p$ first enters $\operatorname{den}E(m)$ at $m=\tfrac{p-1}2$, so the $p$-integral values form only a
**finite** set — with no infinite residue class to interpolate. The blanket counterexample is $m=1$, $m'=p$ (both
$\equiv1\bmod(p-1)$): $\nu_p(E(1)-E(p))<0$, e.g. $E(1)-E(3)=-\tfrac{929}{2835}$ with $\nu_3=-4$. This is the **same
single obstruction** as the missing functional equation and Euler product: Bernoulli numbers carry
$\nu_p(\operatorname{den}B_k/k)\le1$ (von Staudt–Clausen), so the one Euler factor $(1-p^{k-1})$ — precisely the
$p$-Euler factor of $\zeta$ — clears their denominators; $1/\Gamma^*$ is non-multiplicative, so $\zeta_*$ has no such
factor and the denominators drift to $-\infty$. At $p=3$, the linear term of $\nu_3(\operatorname{den}E(m))=m+g(m)$
(driven by the leading residue coefficient $a_1=\tfrac23$) is what makes the sequence $3$-adically unbounded; the
self-similar correction $g(m)$ is irrelevant to this failure. *Sources: `numerics/ch_kummer_E_2026-11-25.py`,
`numerics/ch_kummer_E.py`.*

**The transition $\zeta_*\to\zeta$ is a smooth homotopy with no bifurcation (Q1/Q2/Q3, 2026-11-25).**
Put $\zeta_\tau(s)=\zeta(s)+(1-\tau)R(s)$ with $R(s)=\sum_{n\ge1}n^{-s}\bigl(1/\Gamma^*(n)-1\bigr)$, so $\zeta_0=\zeta_*$
and $\zeta_1=\zeta$; since $R$ converges absolutely for $\operatorname{Re}s>0$, the strip is never singular at any
$\tau\in[0,1]$. Three questions resolved (`numerics/ch_homotopy_zeta_tau.py`,
`numerics/ch_homotopy_zeta_tau_2026-11-25.py`): **(Q1)** the odd-gap pair ($-2.9609,-2.2852$) moves *monotonically
apart*, each flowing into an adjacent integer pole — **no collision, no double zero, no conjugate-pair detachment**
(same in every odd gap). **(Q3)** each even-gap zero flows monotonically to the trivial zero $\zeta(-2k)=0$, reaching it
exactly at $\tau=1$; the clean $3\to1$-per-cell accounting: every trivial zero receives **two** incoming $\zeta_*$ zeros
(one from each adjacent gap) that coalesce into the single simple zero, while every odd-integer pole ($0$ included)
swallows **one** zero and leaves nothing. This reproduces $N_\star(T)\sim\tfrac32T\to$ trivial density. **(Q2)** the
tracked Riemann-image zeros in this tested family are **neither born from infinity nor from a real-axis collision**:
their local $\zeta_*$ pre-images (the first few with $\operatorname{Re}\approx0.54$) deform *continuously* onto the line as $\tau\to1$ (e.g.
$0.554559\to0.5$ in Re, $14.1313\to14.1347$ in Im). **Verdict:** the arithmetic content of $\zeta$ (position, the line)
lives in *how the perturbation moves the pre-existing strip zeros onto* $\operatorname{Re}s=\tfrac12$, not in any
creation event in this finite tracked family; the negative axis is a single degenerate ($\tau=1$, non-transversal) topological "smash", the strip a
smooth crossing-free $1$-parameter family.

**The entry speed of the critical zeros (Q4+, 2026-11-25; `numerics/ch_zeros_entry_speed_2026-11-25.py`).** Differentiating $\zeta_\tau(\rho_n(\tau))=0$ at $\tau=1$ (with
$R=\zeta_*-\zeta$, so on a zero $R(\rho_n)=\zeta_*(\rho_n)$) gives the velocity of the $n$-th nontrivial zero as it
enters the line:
$$\rho_n'(1)=\frac{\zeta_*(\rho_n)}{\zeta'(\rho_n)}.$$
**(i) Direction in the tested sample, not a universal law.** The computation gives
$\operatorname{Re}\rho_n'(1)<0$ for every $n=1,\dots,300$ ($\gamma_n\le541.8$), with modulus decreasing from
$-0.0514$ at $n=1$ to $-0.0061$ at $n=289$. Thus these 300 tested paths approach the line from the right; this says
neither that every $\zeta_*$ zero lies right of the line nor that the sign persists for all $n$.
**(ii) Speed — power-law, not exponential.** $|\rho_n'(1)|=|\zeta_*|/|\zeta'|$: the numerator $|\zeta_*(\rho_n)|$ is
*bounded* ($0.04$–$0.10$, no decay; $\approx\tfrac1{12}|\zeta(\tfrac32+i\gamma_n)|$), and all the decay sits in
$|\zeta'(\rho_n)|\sim\gamma^{1/4}$; hence $|\rho_n'(1)|\sim\gamma^{-\alpha}$ with $\alpha\approx0.22$ ($\approx\gamma^{-1/4}$)
— an $e^{-\pi\gamma/4}$ model is rejected by a $120\times$ spread. $\operatorname{Im}\rho_n'(1)$ is bounded (in
$[-0.031,0.033]$), oscillating, not growing. **(iii) Mechanism — the $-1/12$ is the whole story.** Since
$1/\Gamma^*(n)-1=-\tfrac1{12n}+O(n^{-2})$, on the zero (where $\zeta(\rho_n)=0$):
$$\rho_n'(1)=\frac{-\tfrac1{12}\zeta(\rho_n{+}1)+\tfrac1{288}\zeta(\rho_n{+}2)+\cdots}{\zeta'(\rho_n)},$$
and the single term $-\zeta(\rho_n{+}1)/(12\zeta'(\rho_n))$ reproduces **$90$–$94\%$ of $\operatorname{Re}\rho_n'(1)$**
(adding $+\zeta(\rho_n{+}2)/288$ cuts the residual to $\lesssim2\cdot10^{-3}$). Because
$\operatorname{Re}\zeta(\tfrac32+i\gamma_n)>0$ *rigorously* ($\sum_p\arcsin(p^{-3/2})=0.85<\tfrac\pi2$; numerically
$0.54$–$1.18$), the coefficient $r_1=-\tfrac1{12}$ places $-\tfrac1{12}\zeta(\rho_n{+}1)$ in the left half-plane: the
**single inverse-Stirling coefficient $r_1=-1/12$ — the leading Binet/even-sector correction of $\Gamma^*$ — accounts
for the rightward velocities observed in this tested sample.** This is purely a finite-sample statement about a
$1$-parameter deformation, with no universal one-sided-drift claim.

**Theorem ZS.6 (saddle/contour asymptotics of $\zeta_*(-x)$ closes the negative-axis zero law, 2026-11-26 —
`numerics/ch11_zetastar_saddle.py`).** A Hankel loop in the
$w$-plane, deformed onto the cut $[1,\infty)$ and pushed down to the horizontal line $\operatorname{Im}t=-\pi$, collapses
$\zeta_*(-x)$ onto an **exact sum over the branch cuts** $L_{-k}=(-\infty,0]-2\pi i k$ ($k\ge1$), parametrised by the
master function $r(v)=G_e(v/\pi)=1-v\cot v+\log\tfrac{v}{\sin v}$, $v\in(0,\pi)$:
$$K(x)=2i\sum_{k\ge1}\int_0^\pi\bigl(r(v)+2\pi i k\bigr)^{-x-3/2}\,dv,\qquad
\zeta_*(-x)=\frac{\Gamma(x+\tfrac32)}{\sqrt{2\pi}\,\sin(\pi x)}\operatorname{Re}\!\bigl[e^{-i\pi x}K(x)\bigr].$$
The Watson–Bety expansion of the dominant cut $k=1$ (saddle at $t=-2\pi i$) gives, with the *same* inverse-Stirling
coefficients $r_j$,
$$F(x):=\frac{(2\pi)^{x+1}}{\Gamma(x+1)}\sin(\pi x)\,\zeta_*(-x)\;\sim\;\sum_{j\ge0}r_j\frac{(2\pi)^j}{(x)_j^{\downarrow}}\cos\!\Bigl(\tfrac{3\pi}{2}x-\tfrac{\pi}{2}j\Bigr)
=\cos\tfrac{3\pi x}{2}-\frac{\pi}{6x}\sin\tfrac{3\pi x}{2}+O(x^{-2}),$$
a single formula that explains (i) the density $\tfrac32$ and spacing $\to\tfrac23$, (ii) the **2 zeros (odd gap) / 1 zero
(even gap)** pattern, (iii) the offsets $t_-(n)\sim\tfrac1{9n}$, $t_+(n)\sim\tfrac23+\tfrac1{9n}$, $t_0(n)\sim\tfrac13+\tfrac1{9n}$, and
(iv) the residue ratio $\rho_n=r_{n+1}/r_n\to-\tfrac1{12}$ for odd $n$. Twice integrating by parts (constants
$A_2=0.0479$, $A_{2,\log}=0.0725$, $C_{\log}=0.968$) bounds the remainder and its derivative, giving **exactly 2 zeros per odd
gap and 1 per even gap for every $n\ge N_0=5$** (spacing $\ge\tfrac12$, in fact $\ge\tfrac{13}{24}$ for $n\ge6$); together with the
40-digit check of $n=1,\dots,4$ this **closes open item 3 of §6** for all $n\ge1$. *Status `[twierdzenie+numeryka]`; the three
interval constants carry a routine 45-digit quadrature margin (see the note's §4 caveat).*

---

## 5. The common singularity lattice $2\pi i\,\mathbb Z$

The divergent half-zeta ladder (Gevrey-$1$, radius $\sigma=2\pi$), the Borel transform of $Y_o$
($B(t)=(G_o^{-1})'(t)$), and the Bose/$\Gamma^*$ factor share **the same lattice** $2\pi i\mathbb Z$, with different
order and generator (erratum to Remarks 4.10a/4.10e, `numerics/ch_2pi_lattice.py`):

| object | locus | order | mechanism |
|---|---|---|---|
| Bose / $\Gamma^*$ (even) | $2\pi i\mathbb Z$ | **simple poles**, trivial monodromy | reflection $e^{-2\pi iz}$ |
| Borel of $Y_o$ (odd) | $2\pi i\mathbb Z$ | **order-2 branch points**, $\mathbb Z/2$ monodromy | Lambert inversion $e^{2p}=2p+1$ |

The critical points are $p_c=-\tfrac12(1+W_k(-\tfrac1e))$ with $\mathcal G(p_c)=2\pi i k$, $\mathcal G''(p_c)=4$,
$q'(p_c)=-1$. The ladder radius $\sigma=2\pi$ is the modulus of the nearest member $\pm2\pi i$; the Stirling/Binet
constant behind $|c_k|\sim k!(2\pi)^{-k}$ is the **same** lattice spacing, not an independent constant.

---

## 6. Relation to the main line, and open items

**Home.** The injection-side derivation ($\zeta_*$ as the Abel–Plana lift, Lambert–$W$ closed form, Binet moments,
$\zeta_*(\tfrac12)$) remains [Chapter 11](11_Ye_Injection_AbelPlana.md); the coefficient/EGF side
(triple unification, median read) is [§4.11](04_Yo_Function.md#411-the-ramanujan-sequence-theta_n-and-y_o-as-its-generating-series)
and [Remark 4.10b](04_Yo_Function.md#410-generating-borel-residue-and-combinatorial-representations-of-yo).
This file is the standalone $\zeta_*$ home; numbering/numbering into the TOC is left open.

**Open.**
1. $v_3(\operatorname{den}E(m))=m+g(m)$, $g(m)=\lfloor\tfrac{m+1}3\rfloor+g(\lfloor\tfrac{m+1}3\rfloor)$ — **now fully proved** (see and the L1 proof, `numerics/ch_v3_L1_proof.py`). The closed form of $g(m)$ and the full valuation are **proved**: $g(m)=\tfrac{m+s_3(m-1)-s_3(2m-1)}2=\sum_{k\ge1}\lfloor\tfrac{m+(3^k-1)/2}{3^k}\rfloor$, hence $v_3(\operatorname{den}E(m))=\tfrac{3m+s_3(m-1)-s_3(2m-1)}2$. **Lemma L1 is now CLOSED (verdict (a), no exception, no finite-list reduction):** the unique minimiser of $V=v_3\binom{m+r-1}{r}-\sum_i v_3(n_i{+}2)$ is the all-$u^1$ monomial $(\tfrac23u)^{2m-1}$. Proof: $V-V_\ast=D-\Delta$ with $D=\sum_i f(e_i)\ge\tfrac56 k$ (Lemma A, deficit) and the exact reduction $\Delta(m,k)=v_3\binom{3m-2}{k}-v_3\binom{2m-1}{k}$ (Lemma B(i)), uniformly bounded by $\Delta(m,k)\le\lfloor\log_3 k\rfloor+1$ via the indicator form $T_a=\mathbf 1[N\bmod3^a<k\bmod3^a]-\mathbf 1[M\bmod3^a<k\bmod3^a]$, $N=3m-2$, $M=2m-1$ (Lemma B(ii): low part $3^a\le k$ gives $\le\lfloor\log_3 k\rfloor$, high part $3^a>k$ gives $\le1$ from $N\equiv1\bmod3$ and $3M=2N+1$). Hence $D-\Delta\ge\tfrac56k-(\lfloor\log_3 k\rfloor+1)>0$ for $k\ge2$, and $k=1$ gives $\Delta=-v_3(2m-1)\le0$, $D=2$ — so $V-V_\ast>0$ always and the all-$u^1$ monomial is the **unique** minimiser. *This removes the last open step: $v_3(\operatorname{den}E(m))=m+g(m)$ is now a theorem end-to-end.*
2. General $v_p$ — **bridged to the odd-Nemes side** (see `numerics/ch_vp_general.py`). Exact bridge (proven, 0 mismatches to $m\le180$):
   $v_p(\operatorname{den}E(m))=\max(0,\,v_p(\operatorname{den}C[2m{-}1])-v_p((m{-}1)!))$, so all anomalies are *internal to* $C[2m{-}1]$; support $p\le2m{+}1$ and first entrance $m_0=(p-1)/2$ (von Staudt–Clausen). Primes split into **clean** (monotone, e.g. $5,7,11,13,17,19,37,47$) and **anomalous** ($23,29,31,41,43,53,\dots$), with **no** simple residue/criterion separating them; the drop-loci form arithmetic progressions of common difference $p-2$ (so $2m{-}1$ advances by $2p-4$), all drops by $1$, all denominator-side (only exception $p=101,m=64$). Closed form for clean $p\ge5$ stays **[conjecture]**; $v_3=m+g(m)$ remains the **only** exact self-similar case.

   **Update 2026-11-25 (`numerics/ch_vp_anomalous_2026-11-25.py`) — census and a precise drop mechanism.** Extended to $m\le600$, all odd $p\le1201$: **120 clean / 75 anomalous**, exact lists reproduced programmatically. Drop **type**, precisely attributed: every anomalous prime has a **D-drop** ($v_p(\operatorname{den}C[2m{-}1])$ falls — the anomaly proper); **69 are purely D-drop**; only **6** ($23,29,41,53,103,281$) also carry an isolated **F-drop** (the prefactor $(m{-}1)!$ acquires a $p$-factor at $m\equiv1\bmod p$), and **no** prime is anomalous by F-drop alone. Numerator $=0$ everywhere except the lone $p=101,m=64$. Drops are by exactly $1$ except **three double-drops** $(29,235),(43,94),(67,580)$, all with $2m{+}1\equiv0\bmod3$. **Mechanism:** write $D_p=M_p-C_p$ with $C_p\ge0$ a cumulative cancellation counter — $p$ is *clean* iff $M_p$ grows wherever $C_p$ fires, *anomalous* iff $C_p$ fires while $M_p$ is flat. **Negative (descriptors):** *no* residue class, $\operatorname{ord}_2(p)$, Legendre symbol, or irregular-prime criterion separates clean from anomalous, and "clean" is **window-dependent** ($p=167$ flips at $m^*=195$). The seed $m^*(p)$ (first drop position) remains **open**.

   **Update 2026-11-26 (`numerics/ch_vp_p57_proof_2026-11-26.py`) — the clean-$p$ inequality becomes a carries count (Kummer).** The remaining inequality $(\ast\ast)$ $P_g-P_c\le k-1$ (the "cleanliness forever" obstruction for $p=5,7$: $b=p-2$, $N=2m-1=bq+s$, greedy has reward $q$, competitor reward $q-k$) is now **exactly** a statement about base-$p$ carries. With $P(\mathcal M)=v_p((m+r-1)!)-\sum_a v_p(m_a!)$ and $C(\mathcal M)=\tfrac{s_p(m-1)+\sum_a s_p(m_a)-s_p(m+r-1)}{p-1}$ (the number of carries in $m-1+\sum_a m_a=m+r-1$), Legendre's formula gives $P(\mathcal M)-C(\mathcal M)=v_p((m-1)!)$ *independently of* $\mathcal M$, hence

   $$P_g-P_c=C_g-C_c,\qquad C_g=v_p\binom{m+r_g-1}{r_g}+[s>0]\,v_p(q+1),\qquad r_g=q+[s>0].$$

   So $(\ast\ast)\Longleftrightarrow C_c\ge C_g-(k-1)$: the $v_p((m-1)!)$ term **cancels exactly**, and the nontrivial zone is only $k\lesssim\log_p m$ (where a competitor can be close to greedy). For $k<K_0$ ($K_0(5)=5$, $K_0(7)=7$, Lemma A′) fat parts ($a\ge2$) are absent, so the patch has bounded degrees and count — a **finite** catalogue per $(p,k)$, verified exhaustively: all partitions $m\le22$ ($p=5$), $m\le24$ ($p=7$) with $0$ violations, and the tight stripe $k=1,2$ enumerated to $m\le5\cdot10^5$ with $\max(C_g-C_c)=0$ ($k=1$) and $1$ ($k=2$). What remains is *uniform in $m$* for $k\ge3$, now reduced to the **single constant** $(\dagger)$: $P_g-P_c\le2$ ($p=5$) and $\le1$ ($p=7$) for all $m$, all $k\ge3$ — i.e. one carries inequality $C_c\ge C_g-(k-1)$ on patch-competitors of bounded excess $s+bk$. Status: reformulation + reduction **[twierdzenie]**; $k=1,2$ **[numeryka]** (pure `int` arithmetic, no PSLQ/mpmath); uniform $k\ge3$ still **[otwarte]**.

   **Closed in general 2026-11-26 (`numerics/ch_vp_p57_anomalous_2026-11-26.py`) — Theorem 1 (the carries inequality), stated on the *Nemes* sequence, with the Kummer criterion as corollary.** The inequality $(\ast\ast)\Longleftrightarrow(\ast\ast\ast)$, i.e. $P_g-P_c=C_g-C_c\le k-1$, holds **for every odd prime $p\ge5$, every $m\ge1$, and every competitor $\mathcal M\vdash(2m-1)$ of loss $k=q-R\ge1$** (not just $p=5,7$ as in the previous update). The key novel ingredient obviates the earlier "single constant $(\dagger)$" obstruction: the carries count $C_c$ is **dominated by the (constant) binomial part** $c_1=v_p\binom{m-1+r-1}{r-1}-v_p\binom{m-1}{r-1}$ whenever a competitor accumulates carries, and one extra shifting identity closes the sub-cases $k\le1$; the patch carries then reduce to the argument recalled above. The **Kummer criterion** that follows: for an odd prime $p\ge5$, **$p$ is *clean* for all $m$ ⟺ $p\nmid\operatorname{num}C[s]$ for every $s<p-2$**, with $C[s]$ the *Nemes* coefficient sequence ($C[0]=1$, $C[n]=\tfrac{n+1}{n+2}(\tfrac{C[n-1]}n-\sum_{k=1}^{n-1}\tfrac{C[k]C[n-k]}{k+1})$), **not** $B_{2k}$; equality forced by the identity $\sum_{s<p-2}v_p(\operatorname{num}C[s])\equiv\text{(drop count)}\bmod(p-1)$. The *anomalous* primes $\{23,29,31,41,43,\dots\}$ are precisely those with a drop, and the only double-drops are $(29,235),(43,94),(67,580)$; the first drops are $m^\ast(23)=27$, $m^\ast(29)=19$, $m^\ast(31)=22$, and $\delta=2$ occurs at $p=43,m=94$. For $p>97$ the clean/anomalous classification is a **finite test** (of the same carries inequality on the $p$-adic valuations), carried out explicitly to $p\le97$, $m\le120$. *This upgrades item 2 from "$v_3$ exact, clean $p\ge5$ conjectural" to: the branching condition is now a theorem (the Kummer/Nemes criterion), and "clean forever" is *reduced to a per-$p$ finite check*, leaving only the *closed form* of $v_p(\operatorname{den}E(m))$ for general clean $p$ still **open**.*

   **Update 2026-12-02 (`numerics/ch_nemes_irregular_cong.py`) — the Kummer/Nemes criterion as a pure $\mathbb Z/p$ congruence test (the *finite* form, `[twierdzenie]`).** The clean/anomalous branching condition of the 2026-11-26 update is now stated exactly as Kummer's classical test, but on the *Nemes* sequence: **$p$ is Nemes-irregular (anomalous) $\iff\exists\,s\in\{0,\dots,p-3\}:C[s]\equiv0\pmod p$**. For $s\le p-3$ every recursion divisor ($n{+}2,n,k{+}1$) is a $p$-unit, so $\operatorname{den}C[s]$ is a $p$-unit and the numerator congruence $\equiv0\pmod p$ is equivalent to $C[s]\equiv0\pmod p$ in $\mathbb Z/p\mathbb Z$ — **no float, no $p$-adic valuation**. Equivalent truncated residue-inversion (Lagrange–Bürmann): $C[s]=(-1)^s[u^s]A(u)^{-(s+1)/2}$ with $u+\log(1-u)=-\tfrac{u^2}2 A(u)$, $A(u)=\sum_n\tfrac2{n+2}u^n$ (verified via $[u^{2m-1}]A^{-m}\equiv-C[2m-1]\bmod p$). The "$p\mid\operatorname{den}E(m)$" test (general $m$, $2m-1=(p-2)q+s$) is $v_p(\operatorname{den}E(m))=\max(0,G_g-\delta)$ with $P_s(m+q)\equiv(-1)^s C[s]\pmod p$: if $p\nmid\operatorname{num}C[s]$ then $p\mid\operatorname{den}E(m)\iff G_g\ge1$ (pure carry count); if $p\mid\operatorname{num}C[s]$ the drop $\delta\ge1$ lowers it. **Table $\bmod p$ to $p\le250$:** $28$ Nemes-irregular out of $51$, every irregular-$s$ set, $s^\ast$ and first-drop $m^\ast$ reproduced exactly (seeds $23\to27$, $29\to19$, $31\to22$, …, $229\to177$). Clean primes: $5,7,11,13,17,19,37,47,61,73,79,83,89,107,127,149,157,163,173,179,181,197,211$. **$\bmod p^2$ multiplicity:** all $43$ irregular indices in range have $\nu_s=v_p(\operatorname{num}C[s])=1$ (zero double roots $\le250$), so $\delta=1$ (simple root of the drop polynomial $P_s$) is unconditional here. *The only open item is the* mechanism *(irregular-prime density $1-1/e$ and the $\operatorname{Poisson}(1)|_{\ge1}$ multi-drop law); the test itself is deterministic and finite.*
3. "At most two zeros per gap" for $\zeta_*$ — equivalent to a global consecutive-zero spacing $>\tfrac12$; TP/CM/Sturm/LP routes all excluded (Notes `NOTE_signregular`, `NOTE_sturm_zeta`, `NOTE_bm_laguerre`). **Update 2026-11-25 (`numerics/ch11_zetastar_spacing_2026-11-25.py`).** The *parity* is now proved by a residue-sign argument ($r_j$ are the inverse-Stirling coefficients with period-4 sign pattern $+,-,+,+,-,-,\dots$, verified exactly in sympy to $j>160$): odd gaps carry an even number of zeros (observed 2), even gaps an odd number (observed 1) — with no monotonicity input. The zero *locations* are pinned uniformly: even gap $x_n=-n+\tfrac13+O(\tfrac1n)$, odd gap $x_n=-n+O(\tfrac1n)$ and $-n+\tfrac23+O(\tfrac1n)$, so the **minimum consecutive-zero spacing $\to\tfrac23$** (always $>\tfrac12$; measured $0.6969\to0.6704\to\dots\to\tfrac23$), with cross-boundary spacing $\approx\tfrac43$; mechanism: the zeros are the $\cos(\pi x)$ zeros repelled from the $G$-pole at the gap centre, settling at $\tfrac13,\tfrac23$ rather than $\tfrac12$. The single missing theorem (**X**) is unchanged: uniform sign-definiteness of $\zeta_*'$ on even gaps / $\zeta_*''$ on odd gaps (the existing Lemma A/B), equivalently a uniform $O(\tfrac1n)$ error in the offset asymptotics. (Independent findroot cross-check confirms counts $\{1{:}2,2{:}1,3{:}2,4{:}1,\dots\}$ and min spacing $\to\tfrac23$; the subagent's seeded scan mis-reported the pole at $x=-n$ as a left zero — see the note's trap.)

   **Update 2026-11-26 (`numerics/ch11_lemmaX_biparity_2026-11-26.py`) — biparity of the residues, and why the trinomial fails by $O(1)$.** The residue asymptotics $c_k=\tfrac{R^{-k}}{\sqrt{\pi k}}\sin\tfrac{k\pi}{4}(1+O(\tfrac1k))$, $R=\sqrt{2\pi}$ (A2: corrected from the false $|c_k|\sim\Gamma(k/2)$ of the original Lemma X) has period $4$ in $k$ = period $2$ in $n$: the dominant gap-end switches each step (odd $n$ → right end $C\to2\sqrt\pi$, even $n$ → left end $B\to1/\sqrt\pi$). In the $\zeta_*$ residue basis $r_j=\sqrt{2\pi}\,c_{2j}/\Gamma(\tfrac12-j)$ the ratio is cleaner still: $\rho_n=r_{n+1}/r_n\to-\tfrac1{12}$ for odd $n$ (exactly $r_1$!) and $\to+\infty$ for even $n$ — an asymmetry of scale that reproduces the parity of the zero counts (odd gap: two opposite-pole terms, negative-definite, zeros carried by the tail alone; even gap: one dominant pole) with no monotonicity input. **However it does not localise:** the trinomial (T) and its reduced 2-pole biparity form give offsets converging to $0.61$ and $0.18$ instead of $\tfrac23$ and $\tfrac13$ — an $O(1)$ error, because the Gevrey-1 tail ($\tilde R_n=O(r_n)$, the same object as $R_K=O(1)$ of `NOTE_lemmaX`) is essential in *every* residue basis; the locations $\{0,\tfrac13,\tfrac23\}$ are a property of the fully resummed $H$, not of the residue ratios. **Verdict `[negatywne+precyzyjne]`**, with the minimal closing hypothesis **(H$_{\rm bip}$), sign-corrected 2026-11-26 (`note`)**: for every odd $n$, $\zeta_*(-n+\tfrac1{12})\cdot\zeta_*(-n+\tfrac7{12})>0$ (not $<0$; both probes $t=\tfrac1{12},\tfrac7{12}$ lie in the *same* mid-wedge $t_-(n)<\tfrac1{12}<\tfrac7{12}<t_+(n)$, so they see the same sign). **As such it is a consequence of Lemma B, not an independent hypothesis** — it certifies neither the wedge *width* nor the consecutive-zero spacing, so it does not close "≤2 zeros per gap". The earlier $<0$ form (here and in the A2 note) was a sign error. One unexplored route: attack the Dirichlet-series tail $S(a)=\sum_n a_n n^{-a}$ ($a_n$ = tree sequence, Riccati $\rho'=-\rho(1+\rho)^2$) in the $n$-variable with a two-term Hurwitz tail bound, rather than the pole/residue basis.

   **Closed 2026-11-26 (`numerics/ch11_zetastar_saddle.py`) — Theorem ZS.6 (saddle/contour asymptotics).** A Hankel loop in the $w$-plane deformed onto the cuts $L_{-k}=(-\infty,0]-2\pi i k$ collapses $\zeta_*(-x)$ onto an exact sum over the cuts parametrised by $r(v)=G_e(v/\pi)=1-v\cot v+\log\tfrac{v}{\sin v}$; the Watson expansion of $F(x)=\tfrac{(2\pi)^{x+1}}{\Gamma(x+1)}\sin(\pi x)\zeta_*(-x)$ gives $F(x)=\cos\tfrac{3\pi x}2-\tfrac{\pi}{6x}\sin\tfrac{3\pi x}2+O(x^{-2})$ **exactly**. Twice integrating by parts settles **exactly 2 zeros per odd gap and 1 per even gap for every $n\ge N_0=5$** (spacing $\ge\tfrac12$, in fact $\ge\tfrac{13}{24}$ for $n\ge6$), and a 40-digit check covers $n=1,\dots,4$. Together with the residue-sign parity of the 2026-11-25 update, **item 3 is now closed** `[twierdzenie+numeryka]`: the six prior negatives (TP/CM/Sturm/LP/biparity/Dirichlet) remain as *background*, not as open items. The offset $t_0(n)\sim\tfrac13+\tfrac1{9n}$ and the spacing $\to\tfrac23$ follow as corollaries of the single cosine waveform.

   **Update 2026-12-02 (`numerics/ch_signregular_d2.py`) — the residue sign law in closed form, and the exact boundary half of Lemma A/B.** The inverse-Stirling residues $r_j$ ($\zeta_*$ residue at $s=1-j$) obey the **exact** sign law $\operatorname{sign}(r_j)=(-1)^{\lfloor j/2\rfloor+1}$ for $j\ge1$ (with the single exception $r_0=+1$), verified in exact sympy arithmetic to $j\le400$ — sharpening the earlier period-4 pattern (verified to $j>160$) into a closed form. Writing $\varphi(x)=\zeta_*(-x)$ on the gap $(-n{+}1,-n)$ with residues $-r_n$ (left pole $x=n{-}1$) and $-r_{n+1}$ (right pole $x=n$), the Laurent analysis gives **exact boundary signs**: $\varphi'\to\operatorname{sign}(r_n)$ at the left end and $\operatorname{sign}(r_{n+1})$ at the right; $\varphi''\to-\operatorname{sign}(r_n)$ (left) and $+\operatorname{sign}(r_{n+1})$ (right). Hence **every even gap** ($\operatorname{sign}r_n=\operatorname{sign}r_{n+1}$) has $\varphi'$ of one sign at both ends (Lemma A's boundary half, sign $(-1)^{(n-2)/2}$), and **every odd gap** ($\operatorname{sign}r_{n+1}=-\operatorname{sign}r_n$) has $\varphi''$ of one sign at both ends (Lemma B's boundary half, sign $(-1)^{(n-1)/2}$, i.e. convex for $n\equiv1\bmod4$, concave for $n\equiv3\bmod4$). **`[negatywne]`** the leading $\pm2\pi i$ Borel singularity / $W_1=\cos\tfrac{3\pi x}2-\tfrac{\pi}{6x}\sin\tfrac{3\pi x}2$ waveform does **not** carry the derivative signs — the mechanism is the residue/pole interplay (the $\sin\pi x$ and $\Gamma(x{+}1)$ factors) plus subleading terms, not the leading singularity. **Conjecture C is now resolved *asymmetrically*** by the exact branch-cut census (the only evaluator reliable deep on the negative axis; the finite-$J$ recombination diverges already at $x\simeq15.4$), which counts turning points directly for $n=17..30$: every *odd* gap has exactly $1$ turning point (**Lemma B holds**), but every *even* gap $n=18..30$ has $2$ — a shallow interior wiggle — while still holding exactly $1$ zero. The wiggle is genuine (dps-50 central differences on gap 18: $\varphi'\colon +0.80\to-0.15\to+0.44$, amplitude $\simeq6.8\cdot10^{-3}$, five orders above evaluator noise $\sim4\cdot10^{-13}$; even gaps $n=8..16$ confirmed monotone, so the wiggle sets in exactly at $n=18$), and its mechanism is a Watson sub-leading correction *within* the $m=1$ cut term ($m\ge2$ contributes only $\sim2^{-x}\sim10^{-6}$, three orders too small). So **the even-gap monotonicity half of Lemma A is *false*** (the zero *count* of the parity law — exactly $1$ per even gap — is untouched), while the **odd-gap unimodality half survives** to $n=29$ and stays open, now reduced to propagating the *exact boundary sign of Lemma B* (the endpoint theorem above) across the open gap, not to any even-gap statement. **Trap:** `mp.zeta(s, a)` in mpmath is the *Hurwitz* zeta $\zeta(s,a)$, **not** $\partial^a$; the derivative is `mp.zeta(s, derivative=a)`. Every earlier derivative-sign table (including a reported "sign flip between gaps 3 and 5", now understood as the mod-4 convex/concave alternation) was a Hurwitz-API artefact.

   **Update 2026-12-02 (`numerics/ch_lemmaA18.py`) — why the wiggle first appears exactly at $n=18$ (`[twierdzenie]`), and Lemma B survives to $n=60$ (`[numeryka]`).** The wiggle is the **$j{=}2$ Bethe–Watson sub-leading term**, located *inside* the leading $m{=}1$ $\pm2\pi i$ singular cut (not among the subdominant $m\ge2$ lattice members, which are $\lesssim2^{-x}$): on the smooth object $B(x)=F'(x)+F(x)[\psi(x{+}1)-\ln2\pi-\pi\cot\pi x]\propto\varphi'(x)$, the correction is
   $$T_2(x)=-\frac{\pi^2}{72}\,\frac{\cos\frac{3\pi x}{2}}{x(x-1)},\qquad r_2=\tfrac1{288}\ \text{(inverse-Stirling)},$$
   with amplitude law $\max|\delta B_2(n)|=C/n^2$, $C\approx2.05$ (measured $2.10\to2.06$ for $n=8..24$). The model $J{=}1$ (leading $\cos-\tfrac{\pi}{6x}\sin$) has **$0$** turning points on every even gap $n=8..24$; $J\ge2$ flips it to **$2$**, doing so exactly at $n=18$ — the monotone-baseline margin $\min|B_1|$ decays faster and is overtaken at $n=18$ ($0.068\to1.5\times10^{-3}$ from $n{=}16$ to $18$). So the onset is the **explicit crossover of two asymptotics**, not numerology. **Lemma B to $n=60$ survives:** the exact branch-cut census (`zs_cut`, Thm ZS.6 — the Watson series is asymptotic and diverges at $x\gtrsim40$) gives **exactly one turning point on every odd gap $n=31..59$** (zero violations). The asymmetry is thus real and mechanistically pinned: the $j{=}2$ Watson correction kills even-gap monotonicity but leaves odd-gap unimodality intact in the whole probed range.

   **Update 2026-12-03 (`numerics/ch_lemmaB_*_2026-12-03u.py`) — the strict odd-gap half (Lemma B) is *false* from $n=21$; what survives is only weak unimodality.** The 2026-11-26/12-02 censuses counted *turning points of $\varphi$* (zeros of $\varphi'$) and hence could only certify weak unimodality, not strict Lemma B ($\varphi''$ sign-definite). Using the exact branch-cut evaluator as the whole function $F$ (Thm ZS.6) with $\varphi=\zeta_*(-x)=M(x)F(x)$, $M>0$ on odd gaps, so $\operatorname{sign}\varphi''=\operatorname{sign}Q$ with $Q=\tfrac{M''}{M}F+2\tfrac{M'}{M}F'+F''$ *non-exploding* ($O((3\pi/2)^2)$; normalization $M F=\zeta_*(-x)$ re-checked to $10^{-15}$), $Q$ changes sign **twice** on every odd gap $n=21,23,\dots,37$ (transition amplitudes $10^{-4}\dots10^{-1}$, $10^3$–$10^9$ above the $<10^{-10}$ noise floor; decisive dps 40, $N=800$, kmax=5, O$(h^4)$). Decisive for $n=21$: $\#\text{zer}(\varphi')=1$ (**unimodal** — exactly what the old census measured) but $\#\text{zer}(\varphi'')=2$ — so **Lemma B sensu stricto is FALSE**, exactly mirroring the even-gap failure of Lemma A from $n=18$, and **Conjecture C falls in both halves as a global sign-regularity statement.** What survives: the zero law Thm ZS.6 (2/1, spacing $>\tfrac12\to\tfrac23$), the boundary-sign theorem (exact), and the *weak* unimodality ($\varphi'$ one zero per odd gap) — *stronger* than "2 zeros" but *weaker* than Lemma B. The row $n=39$ ($\min|Q|=8.23$) is an outlier, likely dps-30 evaluator loss at $x\simeq39$, not a return to sign-definiteness; do not cite it.

*Sources: `notes/SYNTHESIS_halfzeta_ladder.md`, `numerics/ch_weight_zetastar.py`,
`numerics/ch11_zeta_star_lattice.py`, `numerics/ch11_zetastar_structure.py`,
`numerics/ch_rho_C_arithmetic.py`, `numerics/ch_2pi_lattice.py`,
`numerics/ch11_zetastar_saddle.py`.*