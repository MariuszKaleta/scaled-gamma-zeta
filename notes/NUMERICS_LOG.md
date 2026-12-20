# NUMERICS_LOG — archiwum brzmień uwag liczbowych skróconych w R28 (2026-12-20)

W ramach P1 z `notes/REFEREE_R27.md` skrócono w monografii uwagi numeryczne i usunięto zdanie powtórzone w Tw. `thm:divisor-star` (iv)/(v). Poniżej zachowano **verbatim** pełne brzmienia przed skróceniem (źródła `.tex` w momencie edycji). Jedyna treść przeniesiona z monografii do tego pliku to surowe listy ilorazów `Delta_k/Delta_{k-1}` z `rem:muphi-numerics`; wszystkie pozostałe liczby pozostają w monografii. Skrypty autora w `numerics/` nie były zmieniane.

## thm:divisor-star (iv)/(v) (ch2_zst.tex) — przed usunięciem zdania powtórzonego w (iv)

```
whose first term is $\tfrac{x^{-1}}{3456}$ (Proposition~\ref{prop:divisor-ladder}(iv)). This is a formal asymptotic expansion, not a convergent series: by
Theorem~\ref{thm:dj-asym}, $|d_j|\asymp j!\,(2\pi)^{-j}$ up to a factor $j^{-2}$ (even $j$) or $j^{-1}$ (odd $j$), and $|\zeta(1-j)|=|B_j|/j\asymp j!\,(2\pi)^{-j}$ for even $j$,
so the terms are of order $(j!)^{2}(2\pi)^{-2j}x^{-j}$ up to factors polynomial in $j$ and do not tend to $0$ for any $x$. Nor is a shift of the Perron contour across all poles available:
for $-1\le\sigma<0$ and large $|t|$, $|\zeta\zst(\sigma+it)|\gg_\sigma|t|^{1-2\sigma}$ by the functional equation of $\zeta$ and Theorem~\ref{thm:zst-J} with $J=1$
(as in the proof of (ii), (iii)), so $\int|\zeta\zst(\sigma+it)|\,\dd t/|t|=\infty$ and the integrals over the horizontal sides of such a rectangle are not known to tend to $0$. What is proved is
the truncated form (ii)--(iii), in which the factor $F_k$ supplies the convergence.
\item \emph{Status of the hypotheses.} No bound $o(\sqrt{x}\log x)$ for $S(x)-x\log x-c_*x$ is proved, and no shift of the Perron contour across all poles of $\zeta\zst$ is proved that would give (iv) a meaning beyond the truncated forms (ii)--(iii). The classical Dirichlet divisor problem is governed by $\zeta(s)^2$; here it is
```

## rem:muphi-numerics (ch2_zst.tex)

```
Numerical computation up to $10^7$ gives $M^*(10^7)=2254.66\ldots$ (against $M(10^7)=1037$; scripts \texttt{numerics/ch2\_star\_summatory.py} and \texttt{numerics/ch2\_star\_coeff.py}), $M^*(x)/\sqrt x=-0.39$, $-0.30$, $0.38$, $0.71$ at $x=10^4,\dots,10^7$, and $\max_{x\le X}|M^*(x)|=4.40$, $15.85$, $67.92$, $244.1$, $717.8$, $2520$ for $X=10^2,\dots,10^7$, a growth by a factor between $2.9$ and $4.3$ per decade (a pure $x^{1/2}$ law would give $3.16$ and a pure $x^{\sigma_0}$ law $\approx10.8$); as in Observation~\ref{obs:Q-growth}, this does not determine an exponent. Further $L^*(10^7)=885.9\ldots$, the ratio $L^*(x)/\sqrt x$ equals $-0.063$, $-0.29$, $-1.03$, $-1.05$, $-0.37$, $0.28$ at $x=10^2,\dots,10^7$, and its mean over $x\in[10^6,10^7]$ is $-0.625$, against the main term $c_{\mathrm L}=-0.598$ of Theorem~\ref{thm:muphi-omega}, which the oscillations dominate. For the totient-star function, $\Phi^*(10^7)=3.22454070\cdot10^{13}$ against $x^2/(2\zst(2))=3.22454058\cdot10^{13}$, i.e.\ $\bigl(\Phi^*(x)-\frac{x^2}{2\zst(2)}\bigr)/x^2=1.22\cdot10^{-8}$, of the same size as the classical $(\Phi(x)-\frac{3}{\pi^2}x^2)/x^2\approx1.3\cdot10^{-8}$ at $x=10^7$. For the abscissae of absolute convergence of Proposition~\ref{prop:muphi-series}(i), the increments $\Delta_k:=\sum_{10^{k-1}<n\le10^k}|\mu^*(n)|n^{-\sigma}$ satisfy $\Delta_k/\Delta_{k-1}=0.962$, $0.857$, $0.681$, $0.341$, $0.108$ for $k=7$ and $\sigma=1.05$, $1.1$, $1.2$, $1.5$, $2$ (for $\mu^*$; for $\lambda^*$ the ratios are $0.961$, $0.856$, $0.680$, $0.341$, $0.108$), against $10^{\Theta_*-\sigma}$ with $\Theta_*=\sigma_0$, i.e.\ $0.961$, $0.856$, $0.680$, $0.341$, $0.108$, and against $10^{1-\sigma}$, i.e.\ $0.891$, $0.794$, $0.631$, $0.316$, $0.100$; at $\sigma=1$ the increments grow by $7.5$--$8\%$ per decade. The exponent $\sigma+\log_{10}(\Delta_7/\Delta_6)$ is $1.0331\pm0.001$ for $\mu^*$ and $1.0326\pm0.0005$ for $\lambda^*$, consistent with $\sigma_a=\Theta_*\in[\sigma_0,1.032635)$ (Theorem~\ref{thm:bohr-zeros} and the numerical envelope of Remark~\ref{rem:Theta-sharp}) and inconsistent with $\sigma_a=1$; the computation up to $10^7$ cannot distinguish finer (\texttt{numerics/ch2\_star\_abscissae.py}). Finally, as a check of Proposition~\ref{prop:muphi-series}, the partial sums $\sum_{n\le N}\mu^*(n)n^{-s}$, $\sum_{n\le N}\lambda^*(n)n^{-s}$ and $\sum_{n\le N}\varphi^*(n)n^{-s}$ ($N=10^{7}$) agree with $1/\zst(s)$, $\zst(2s)/\zst(s)$ and $\zst(s-1)/\zst(s)$ at $s=\tfrac32$, $2$, $\tfrac52$, $3$ within the truncation estimate, e.g.\ to $2\cdot10^{-11}$ at $s=2$ for the first series (\texttt{numerics/ch2\_star\_ds\_check.py}), and $\lambda^*(6)=1.1256587616\ldots\ne\lambda^*(2)\lambda^*(3)=1.0975762196\ldots$ (\texttt{numerics/ch2\_star\_coeff.py}).
```

## rem:growth-numerics (ch2_zst.tex), akapit po tabeli

```
the limits being $2\gamma-1=0.1544313\ldots$, $2\gamma_0^{*}-1+S_2=-0.0995744\ldots$, $2R(1)=-0.2614098\ldots$ and $S_2=0.0074040\ldots$ (Proposition~\ref{prop:growth-lindelof-moments}(iii)); the second column is the sum of the first and the two last ones. The errors $C(T)/T-2R(1)$ equal $0.0263$, $0.0125$, $0.0080$, $0.0047$ at $T=100,200,400,800$: each doubling of $T$ reduces them by a factor between $1.5$ and $2.1$, which is consistent with (and faster than) the rate $T^{-1/4}\log T$ of the remainder in \eqref{eq:growth-cross-block}, while $\mathcal V(T)/T$ agrees with $S_2$ to three digits already at $T=100$. Numerically $S_2=0.0074040219\ldots$, $R(1)=-0.1307048902\ldots$ (\texttt{numerics/ch2\_stieltjes\_check.py}), and $\sup_{0\le t\le800}|R(\tfrac12+it)|=0.210731\ldots$, against the sharp bound $-R(\tfrac12)=0.2107310076\ldots$ of Proposition~\ref{prop:D-sharp}. On the grid $t\in[50,200]$ (step $0.05$; \texttt{numerics/ch2\_lindelof\_grid.py}), $\max|R(\sigma+it)|$ equals $0.1906$, $0.1571$, $0.1352$ at $\sigma=\tfrac14,\tfrac12,\tfrac34$, against the bounds $-R(\sigma)=0.3755\ldots$, $0.2107\ldots$, $0.1569\ldots$ and $\zeta(\sigma+1)/12=0.3829\ldots$, $0.2177\ldots$, $0.1635\ldots$ of Proposition~\ref{prop:growth-lindelof-moments}(ii).
```

## rem:divisor-mellin-status (ch2_zst.tex)

```
The identity \eqref{eq:divisor-mellin} is now proved for $\ReE s>1$; the only unproved assertion is the asymptotic law \eqref{eq:divisor-Q-asym}, which is not used elsewhere in this monograph. Its origin is the behaviour of $\rho_{W_0}$ at the origin: by $w=\sqrt{2t}-\tfrac23t+O(t^{3/2})$ (the inverse of $h$), $\rho_{W_0}(t)=\frac{\dd w}{\dd t}=(2t)^{-1/2}-\tfrac23+O(t^{1/2})$ as $t\to0^{+}$, so in the third form of $\mathcal W$ the integrand is, for $u\gg v$, close to $(2v/u)^{-1/2}u^{-1/2}/(e^{u}-1)=(2v)^{-1/2}/(e^{u}-1)$, whose integral up to $u\asymp1/v$ produces the term $\log(1/v)/(\sqrt2\,v)$, while the constant $-\tfrac23$ produces, on the same range, the correction $v^{-1/2}\cdot\bigl(-\tfrac23\bigr)\int_{0}^{\infty}u^{-1/2}/(e^{u}-1)\dd u=c^{\mathcal W}_{1/2}\,v^{-1/2}$ with $\int_{0}^{\infty}u^{-1/2}/(e^{u}-1)\dd u=\Gamma(\tfrac12)\zeta(\tfrac12)$; this argument is heuristic (the matching of the two ranges of $u$ is not controlled), and the value of $\kappa_{\mathcal W}$ has no such derivation: it depends on $\rho_{W_0}$ globally. Numerically, the two integral representations of $\mathcal W$ agree to $10^{-26}$ at $v\in\{\tfrac12,1,3\}$, and
the asymptotic law is confirmed: the quantity $\sqrt2\,v\,\mathcal W(v)-\log(1/v)$ takes the values $-0.828$, $-1.283$,
$-1.441$, $-1.493$ at $v=10^{-1},10^{-2},10^{-3},10^{-4}$ (the limit predicted by \eqref{eq:divisor-Q-asym}
being $\kappa_{\mathcal W}=-1.5170$, with the next term $c^{\mathcal W}_{1/2}\sqrt{2v}=0.024$ at $v=10^{-4}$), while
$(\mathcal W(v)-(\log(1/v)+\kappa_{\mathcal W})/(\sqrt2\,v))\sqrt v$ takes the values $1.540$, $1.653$, $1.698$, $1.716$
(the predicted limit being $c^{\mathcal W}_{1/2}=1.7256$) (\texttt{numerics/ch2\_prod\_mellin\_identity.py}). As a check of the proof, the two sides of \eqref{eq:divisor-mellin},
evaluated independently ($\zst$ through the finite-$J$ ladder, $\mathcal W$ through its third form and the outer
integral by quadrature at $25$ digits), agree to a relative difference of $10^{-19}$ at $s=2$ and $s=3$ and
$8\cdot10^{-16}$ at $s=\tfrac32$. The identity of Theorem~\ref{thm:divisor-heat} is
confirmed numerically to $3\cdot10^{-16}$ at $s=2$ and $s=3$ (\texttt{numerics/ch2\_prod\_heat\_kernel.py}).
```

