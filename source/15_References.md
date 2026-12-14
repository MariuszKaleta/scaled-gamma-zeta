# 15. References

## Primary References

1. **Nemes, G.** (2013). "An explicit formula for the coefficients in Laplace's method." *Constructive Approximation*, 38(3): 471--487. DOI: 10.1007/s00365-013-9202-6. arXiv:1207.5222.
   - *Used in:* [Theorem 1.2](01_Introduction.md#12-the-coefficient-sequence-cn), [Theorem 2.1](02_Ye_Function.md#211-the-coefficients-c2k), [Conjecture 13.7](14_Open_Problems.md#conjecture-147).

2. **Nemes, G.** (2016). "The resurgence properties of the incomplete gamma function, I." *Anal. Appl. (Singap.)*, 14(5): 631--677. DOI: 10.1142/S0219530515500128. arXiv:1408.0674.
   - *Used in:* [Theorem 2.13](02_Ye_Function.md#263-relation-to-the-scaled-gamma) (scaled Gamma relation), [Theorem 2.14](02_Ye_Function.md#264-resurgence-formula) (resurgence integral), [Theorem 2.18](02_Ye_Function.md#283-scaled-gamma-integral-representation) (scaled Gamma integral for $Y_e(z,m)$), [Theorem 3.4a / Remark 3.4b](03_Y_Function.md#32-integral-representations) (incomplete Gamma representation and Nemes asymptotic coefficients for $Y(z)$), [Theorem 4.13](04_Yo_Function.md#48-hypergeometricu-representation) (odd-sector Nemes coefficients and HypergeometricU representation for $Y_o$), [Corollary 6.6.1a](06_Zeta_Connections.md#633-closed-form-kernel-y_ey_o-cancellation) (asymptotic expansion of $\Gamma(z,z)$ via the Side A/B mechanism).

3. **Jeffrey, D.J. and Murdoch, N.** (2017). "Stirling Numbers, Lambert W and the Gamma Function." In: *Mathematical Aspects of Computer and Information Sciences*, J. Blomer, I.S. Kotsireas, T. Kutsia, and D.E. Simos (Eds.), Cham, pp. 275--279.
   - *Used in:* [Theorem 3.5](03_Y_Function.md#33-relation-to-lambert-w-function), [Remark 1.3](01_Introduction.md#12-the-coefficient-sequence-cn).

4. **Kalugin, G.A.; Jeffrey, D.J.; Corless, R.M.** (2012). "Bernstein, Pick, Poisson and related integral expressions for Lambert W." *Integral Transforms and Special Functions*, 23(11): 817--829. DOI: 10.1080/10652469.2011.640327.
   - Kalugin et al., Thm 3.4, p. 821: Integral representation $W_0(x) = \frac{1}{\pi}\int_0^{\pi}\ln(1+x\frac{\sin t}{t}e^{t\cot t})dt$.
   - *Used in:* [Corollary 2.3.1](02_Ye_Function.md#22-integral-representations) (Kalugin integral in $G_e$-parametrized form), [Corollary 2.3.2](02_Ye_Function.md#22-integral-representations) (Fermi--Dirac decomposition of Lambert W kernel), Section 7.1.2 (Hankel transform decomposition via Fermi--Dirac substitution), [Relation to Known Literature](#relation-to-known-literature) (Lambert W integral representations).

5. **Temme, N.M.** (1996). *Special Functions: An Introduction to the Classical Functions of Mathematical Physics*. Wiley-Interscience. ISBN 0-471-11313-1.
   - §3.4: Stirling series for $\log\Gamma(z)$ and the Bernoulli number expansion.
   - §3.6: Asymptotic expansion of $\Gamma(z)$ via the saddle point method; origin of the function $G_e(t)$ and the coefficient sequence $C[n]$.
   - *Used in:* [Theorem 2.3](02_Ye_Function.md#212-definition-of-y_ez) (asymptotic character), [Theorem 2.4](02_Ye_Function.md#22-integral-representations) (saddle point integral with $G_e$), [Theorem 2.8](02_Ye_Function.md#251-exponential-formula-bernoulli-numbers) (Bernoulli number formula), [Definition 2.12](02_Ye_Function.md#261-the-scaled-gamma-function-gammaz) (scaled Gamma), [Section 6.3](06_Zeta_Connections.md#63-summation-by-parts) (exact formula for $Y_e(-1/z)$ via scaled Gamma as Side B of the product identity), [Section 7](07_Hankel_Contour.md) (Bessel function from Hankel integral).

---

## Additional References

6. **Corless, R.M.; Gonnet, G.H.; Hare, D.E.G.; Jeffrey, D.J.; Knuth, D.E.** (1996). "On the Lambert W Function." *Advances in Computational Mathematics*, 5(1): 329--359.
   - *Used in:* [Proposition 2.9](02_Ye_Function.md#241-lambert-w-series-in-terms-of-y_e) (Lagrange expansion of $W$), [Relation to Known Literature](#relation-to-known-literature).

7. **Olver, F.W.J.; Lozier, D.W.; Boisvert, R.F.; Clark, C.W.** (Eds.) (2010). *NIST Handbook of Mathematical Functions*. Cambridge University Press. (Print form of the *NIST Digital Library of Mathematical Functions*, dlmf.nist.gov, cited throughout as "DLMF".)
   - §13.6.5: Identity $\Gamma(a,z) = e^{-z}\,U(1-a,1-a,z)$ relating incomplete gamma to HypergeometricU.
   - **§5.9.2**: Hankel's loop integral $\Gamma(s)^{-1}=\tfrac1{2\pi i}\int_{-\infty}^{(0+)}e^{t}t^{-s}\,dt$ (also §5.9.3 Schläfli; reflection §5.9.1).
   - **§5.11.1 / 5.11.3**: the Bernoulli log-$\Gamma$ (Stirling) series $\log\Gamma^*(z)=\sum_{r\ge1}\tfrac{B_{2r}}{2r(2r-1)}z^{1-2r}$ and the Stirling coefficients.
   - **§10.43.19**: Mellin transform of the modified Bessel function $\int_0^\infty z^{s-1}K_\nu(2\sqrt{wz})\,dz=\tfrac12 w^{-s}\Gamma(s{+}\tfrac\nu2)\Gamma(s{-}\tfrac\nu2)$.
   - **§16.17.1**: Meijer-$G$ representation of the Bessel $K$ function.
   - *Used in:* [Theorem 2.15](02_Ye_Function.md#27-hypergeometricu-representation-of-y_ez) (HypergeometricU for $Y_e$, Step 4), [Proposition 2.3.4](02_Ye_Function.md#23-lambert-w-connections) (polylogarithm expansion), [§6.5](06_Zeta_Connections.md) (the ascending half via $\int_0^\infty K_\nu(x)x^{s-1}dx=2^{s-2}\Gamma(\tfrac{s+\nu}2)\Gamma(\tfrac{s-\nu}2)$), [Prop. 8.7.6](08_Product_Formula_F.md) (the theta-lift factorisation), [§4.7h(a)](04_Yo_Function.md) (the Bernoulli log-$\Gamma$ series), [Appendix A1](A1_Regularization.md) (Meijer-$G$ for $K$).

8. **Abramowitz, M.; Stegun, I.A.** (1964). *Handbook of Mathematical Functions with Formulas, Graphs, and Mathematical Tables*. Dover Publications.
   - *Used in:* [Section 7](07_Hankel_Contour.md) (HypergeometricU integral in Hankel contour analysis).

9. **Whittaker, E.T.; Watson, G.N.** (1927). *A Course of Modern Analysis*, 4th ed. Cambridge University Press.
   - *Used in:* [Theorem 2.5](02_Ye_Function.md#22-integral-representations) (Hankel contour integral), [Theorem 2.8.2](02_Ye_Function.md#252-integral-representations-of-log-y_e) (Binet's second formula), [Theorem 2.8.3](02_Ye_Function.md#252-integral-representations-of-log-y_e) (Binet's first formula).

---

## Historical References

10. **Stirling, J.** (1730). *Methodus Differentialis: sive Tractatus de Summatione et Interpolatione Serierum Infinitarum*. London.
    - *Used in:* [Relation to Known Literature](#relation-to-known-literature) (Stirling's formula).

11. **Lagrange, J.L.** (1770). "Nouvelle méthode pour résoudre les équations littérales par le moyen des séries." *Mémoires de l'Académie Royale des Sciences et Belles-Lettres de Berlin*, 24: 251--326.
    - *Used in:* [Relation to Known Literature](#relation-to-known-literature) (Lagrange inversion).

---

## Related Work

12. **Barry, D.A.; Culligan-Hensley, P.J.; Barry, S.J.** (1995). "Real values of the Lambert W function." *ACM SIGSAM Bulletin*, 29(2): 19--27.
    - *Used in:* [Relation to Known Literature](#relation-to-known-literature) (real branches of $W$).

13. **Hövelmann, M.** (2021). "Generalized Lambert W Functions." *Results in Mathematics*, 76(4): 207.
    - *Used in:* [Relation to Known Literature](#relation-to-known-literature) (generalized Lambert $W$).

14. **Erdélyi, A.; Magnus, W.; Oberhettinger, F.; Tricomi, F.G.** (1953). *Higher Transcendental Functions*, Vol. I. McGraw-Hill, New York.
   - *Used in:* [Theorem 10.19 (formerly 7J.10)](10_Ye_Cancelation.md#1011-what-survives-when-ntonu) (Lerch's expansion of $\Phi(z,s,a)$ as $z\to1$, hence the lattice–continuum defect whose constant term is $\zeta(s)$).

---

## Supplementary References

15. **Boyd, W.G.C.** (1994). "Gamma function asymptotics by an extension of the method of steepest descents." *Proc. R. Soc. Lond. A*, 447: 609--630. DOI: 10.1098/rspa.1994.0158.
    - Resurgence representation of $\Gamma^*$ and the asymptotic behaviour of the Stirling coefficients $\gamma_n$ (hence of $C[n]$). This is the origin of the resurgence formula restated in Nemes (2016, [Ref. 2](15_References.md#primary-references)) and the source cited as "Boyd 1994" in [Remark 1.5a](01_Introduction.md#12-the-coefficient-sequence-cn).

16. **Berry, M.V.; Howls, C.J.** (1991). "Hyperasymptotics for integrals with saddles." *Proc. R. Soc. Lond. A*, 434: 657--675.
    - The reformulation of the method of steepest descents (`exact` remainder) on which Boyd (1994) and Nemes's resurgence papers (1310.0166, 1408.0674) build. Underlies [Theorem 2.13](02_Ye_Function.md#263-relation-to-the-scaled-gamma) and [Theorem 2.14](02_Ye_Function.md#264-resurgence-formula).

17. **Paris, R.B.** (2014). "On the asymptotic expansion of $\Gamma(x)$, Lagrange's inversion theorem and the Stirling coefficients." *arXiv:1405.3423* [math.CA].
    - **Priority note:** the recurrence of [Definition 1.1](01_Introduction.md#12-the-coefficient-sequence-cn) is verbatim Paris's recurrence for the coefficients $d_n$, together with his bridge to the Stirling coefficients $\gamma_n=\tfrac{(-2)^n\Gamma(n+\tfrac12)}{\sqrt{\pi}}d_{2n}$. Cited in [Remark 1.3](01_Introduction.md#12-the-coefficient-sequence-cn) and [Remark 4.7i(a)](04_Yo_Function.md#45-saddle-parametrization-and-g_o-1).

18. **Paris, R.B.; Cang, S.** (1997). "An asymptotic representation for $\zeta(\tfrac12+it)$." *Methods Appl. Anal.*, 4(4): 449--470.
    - The Riemann–Siegel-type representation of $\zeta$ via incomplete Gamma functions; the prototype for the half-integer/bilateral $\zeta$ ladder of [§6.5](06_Zeta_Connections.md#65-the-bilateral-half-zeta-ladder-identity).

19. **Kuznetsov, A.** (2024). "Series expansions for the Riemann zeta function." *arXiv:2312.03261* [math.NT].
    - Convergent series for $\zeta$ in a vertical strip containing the critical line, in terms of incomplete Gamma, hypergeometric and Meijer-$G$ functions; the modern generalization of [Ref. 18](15_References.md#supplementary-references) relevant to [§6.5](06_Zeta_Connections.md#65-the-bilateral-half-zeta-ladder-identity).

20. **Nemes, G.** (2015). "Error bounds and exponential improvements for the asymptotic expansions of the gamma function and its reciprocal." *Proc. R. Soc. Edinb. A*. arXiv:1310.0166.
    - The $\gamma_n$ Stirling-coefficient convention (Eqs. (1.1)--(1.2)), the recursion for $\gamma_n$, and the resurgence formulas of Boyd restated ((4.4)--(4.6)); the companion to [Ref. 2](15_References.md#primary-references).

21. **O'Sullivan, C.** (2022). "Ramanujan's approximation to the exponential function and generalizations." arXiv:2205.08504 [math.NT].
    - **Priority note (spectral moment $E(m)$):** the integer values $E(m)$ of the Abel–Plana discrepancy are the **Ramanujan Entry 48 coefficients**: $E(1)=-\tfrac13=\psi_0$ and $E(m)=-2\,\psi_{m-1}$ for $m\ge2$, where $\psi_r=(-1)^{r+1}\rho_r$ and $\sum_r\rho_r\,x^{r+1}/(r+1)!=\log(\sinh f/f)$, $x=f\coth f+\log(\sinh f/f)-1$ (Theorem 1.1). Numerators $\rho_r$ = **OEIS A260306**, denominators = **OEIS A065973** (cf. A001163/A001164, A090804). See also Berndt, *Ramanujan's Notebooks*, Part II, Entry 48, p. 181; MathWorld "Ramanujan Sequence". Thus the "triple unification" of [Remark 11.4.1](11_Ye_Injection_AbelPlana.md) / [Remark 5B.13.3](08_Product_Formula_F.md) restates this known sequence — the $E(m)$ values are **not** new.

22. **O'Sullivan, C.** (2022; rev. 2023). "Stirling's approximation and a hidden link between two of Ramanujan's approximations." arXiv:2208.02898 [math.NT].
    - Establishes (via Stirling and second-order Eulerian numbers) the link between Ramanujan's exponential and exponential-integral coefficients — the connection to the Stirling coefficients $\gamma_n$ (hence $C[n]$) that underlies the discrete $\leftrightarrow$ continuous identification of $E(s)$ in `numerics/ch13_E_zero_asymptotics_2026-11-15.py`.

23. **Brassesco, S.; Méndez, M.A.** (2011). "The asymptotic expansion for $n!$ and the Lagrange inversion formula." *Ramanujan J.*, 24(2): 219--234. DOI: 10.1007/s11139-010-9237-2. arXiv:1002.3894.
    - **Priority note ("purely rational bridge" via Lagrange–Bürmann).** The master-action inversion $\mathcal G^{-1}\equiv\mathcal X$ and the "elementary, no-residue" bridge Bernoulli $\leftrightarrow$ odd Nemes $C[2k+1]$ of [Remark 4.4b](04_Yo_Function.md#45-saddle-parametrization-and-g_o-1) and `numerics/ch04_Go_Gp_duality_2026-11-13.py` restate this paper: Brassesco–Méndez obtain the Stirling coefficients of $n!$ explicitly by Lagrange inversion, which (via [Ref. 17](15_References.md#supplementary-references)) is the same coefficient sequence $C[n]=\gamma_n$. The Lagrange-inversion mechanism attributed to the manuscript is therefore **known**, not new.

24. **Boyd, W.G.C.** (1995). "Approximations for the late coefficients in asymptotic expansions arising in the method of steepest descents." *Methods Appl. Anal.*, 2(4): 475--489.
    - **Priority note (late coefficients / odd sector $C[2m-1]$).** The asymptotic behaviour of the "late coefficients" $C[2m-1]$ (the odd-sector/Nemes odd coefficients studied throughout [Ch. 4](04_Yo_Function.md) and the lower half-integer branch of [Remark 11.4.1](11_Ye_Injection_AbelPlana.md)) is the subject of this paper; its steepest-descents analysis of late coefficients is the origin of the growth/asymptotic law for $C[2m-1]$ used in the manuscript. See also Boyd (1994, [Ref. 15](15_References.md#supplementary-references)).

---

## Supplementary References (continued)

25. **Ramanujan, S.** (1911). "Question 294." *J. Indian Math. Soc.* 3, 128. (Answer in *J. Indian Math. Soc.* 4 (1912), 151–152.)
    - Origin of the *Ramanujan sequence* $\theta_n$ (numerators OEIS A260306, denominators OEIS A065973): the decreasing median-defect sequence $\theta_n\downarrow\tfrac13$. See Berndt, *Ramanujan's Notebooks*, Part II, Entry 48, p. 181; Weisstein, "Ramanujan Sequence", MathWorld. cf. [Ref. 21–22](15_References.md#supplementary-references).
    - *Used in:* [§4.11](04_Yo_Function.md) (the Ramanujan sequence $\theta_n$ and $Y_o$ as its Borel-generating series), [Part II](Parts/Part2_Probabilistic_Bridge.md).

26. **Choi, K.P.** (1994). "On the medians of gamma distributions and an equation of Ramanujan." *Proc. Amer. Math. Soc.* 121(1), 245–251.
    - Choi's median identity (eq. (3), p. 249): $1-\theta_n=\int_n^{\lambda_n}(t/n)^n e^{n-t}\,dt$, with $\lambda_n$ the median of $\mathrm{Gamma}(n{+}1,1)$.
    - *Used in:* [§4.11 point (3)](04_Yo_Function.md), [Part II](Parts/Part2_Probabilistic_Bridge.md).

27. **Alm, S.E.** (2003). "Monotonicity of the difference between median and mean of gamma distributions and of a related Ramanujan sequence." *Bernoulli* 9(2), 351–371.
    - *Used in:* [§4.11](04_Yo_Function.md) (attribution of the $\theta_n$ median properties).

28. **Adell, J.A.; Jodrá, P.** (2008). "On a Ramanujan equation connected with the median of the gamma distribution." *Trans. Amer. Math. Soc.* 360(7), 3631–3644. DOI: 10.1090/S0002-9947-07-04411-X.
    - *Used in:* [§4.11](04_Yo_Function.md) and [Part II](Parts/Part2_Probabilistic_Bridge.md) ($\theta_n\downarrow\tfrac13$).

29. **Adell, J.A.; Jodrá, P.** (2008). "On the complete monotonicity of a Ramanujan sequence connected with $e^n$." *Ramanujan J.* 16(1), 1–5. DOI: 10.1007/s11139-007-9100-0.
    - *Used in:* [§4.11 point (22)](04_Yo_Function.md), recorded with the caveat "novelty not claimed".

30. **Bakan, A.; Ruscheweyh, S.; Salinas, L.** (2016). "More properties of the Ramanujan sequence." arXiv:1605.05479 [math.CA]. Also in *J. Approx. Theory*.
    - **Citation correction (2026-11-26, via).** The earlier entry mis-credited this as "Bakan, Craven, Csordas"; the correct authors are **Bakan–Ruscheweyh–Salinas** ("BRS 2016"). Their **Theorem 2.1** gives the *explicit* cdf $G$ on $[0,1]$ via the two Watson functions $U,u$ (solutions of $w e^{1-w}=e^{-x}$, i.e. the two branches of $W$), so $(n+1)(\theta_n-\tfrac13)=\tfrac4{135}+\tfrac{37}{270}\int_0^1 x^n\,dG(x)$; they also prove $\{(n+1)(\theta_n-\tfrac13)\}$ CM. This is the *explicit-measure* source (in discrete variable) contrasted with the continuous realization $g=-6H''$ of [Part II §1 (1f)](Parts/Part2_Probabilistic_Bridge.md).
    - *Used in:* [§4.11](04_Yo_Function.md), [Part II](Parts/Part2_Probabilistic_Bridge.md).

31. **Knuth, D.E.** (1973). *The Art of Computer Programming, Vol. 1: Fundamental Algorithms* (2nd ed.). Addison-Wesley.
    - Origin of the $Q$-function $Q(n)=\sum_{k=0}^{n-1}\tfrac{(n-1)!}{n^k(n-1-k)!}$ linked to Ramanujan's $\theta$-problem; analysed in Flajolet–Grabner–Kirschenhofer–Prodinger (1995, [Ref. 32](15_References.md#supplementary-references-continued)). (The manuscript labels this "Knuth 1985".)
    - *Used in:* [§4.11 point (14)](04_Yo_Function.md), [Remark 4.10c](04_Yo_Function.md).

32. **Flajolet, P.; Grabner, P.J.; Kirschenhofer, P.; Prodinger, H.** (1995). "On Ramanujan's Q-function." *J. Comput. Appl. Math.* 58(1), 103–116.
    - *Used in:* [§4.11](04_Yo_Function.md) ($Q(n)$ and $-\ln(1-T)$), [12_Zeta_Star.md](12_Zeta_Star.md), [Part II](Parts/Part2_Probabilistic_Bridge.md).

33. **Flajolet, P.; Sedgewick, R.** (2009). *Analytic Combinatorics*. Cambridge University Press.
    - The labelled-species transfer (§II.5: $\mathrm{SET}$, $\mathrm{CYC}$, $\exp\leftrightarrow$moments / $\log=\mathrm{CYC}\leftrightarrow$cumulants); the tree function $T/(1-T)=\sum_n n^n x^n/n!$ (eqs. (4.8)–(4.9)), $T=xe^T$.
    - *Used in:* [§4.11 point (17)](04_Yo_Function.md), [Remark 4.10g](04_Yo_Function.md), [12_Zeta_Star.md](12_Zeta_Star.md).

34. **Hansen, E.R.** (1975). *A Table of Series and Products*. Prentice-Hall.
    - The SEQ/pointing identity $T/(1-T)=\sum_{n\ge1} n^n z^n/n!$ ($T=ze^T$).
    - *Used in:* [Remark 4.10c](04_Yo_Function.md), [Remark 4.10g](04_Yo_Function.md).

35. **Olver, F.W.J.** (1974). *Asymptotics and Special Functions*. Academic Press. (Reprinted A K Peters, 1997.)
    - Ch. 4 §7 (Laplace/steepest descent with a **fixed** saddle). Distinct from the NIST *Handbook* ([Ref. 7](15_References.md#additional-references)).
    - *Used in:* [§8.8.7](08_Product_Formula_F.md), [§7.9](07_Hankel_Contour.md).

36. **Wong, R.** (2001). *Asymptotic Approximations of Integrals*. SIAM. (First ed. Academic Press, 1989.)
    - Ch. II §4 (steepest descent).
    - *Used in:* [§8.8.7](08_Product_Formula_F.md).

37. **Bleistein, N.; Handelsman, R.A.** (1986). *Asymptotic Expansions of Integrals*. Dover.
    - Ch. 6 (multidimensional saddle points; finite-endpoint estimates).
    - *Used in:* [§8.8.7](08_Product_Formula_F.md).

38. **Gradshteyn, I.S.; Ryzhik, I.M.** (2014). *Table of Integrals, Series, and Products* (8th ed.), D. Zwillinger, V. Moll (Eds.). Academic Press.
    - Eq. 3.771.2: $\int_{\mathbb R}e^{isx}(a^2+x^2)^{-\nu}dx=\tfrac{2\sqrt\pi}{\Gamma(\nu)}\big(\tfrac{|s|}{2a}\big)^{\nu-\tfrac12}K_{\nu-\tfrac12}(a|s|)$.
    - *Used in:* [§6.5](06_Zeta_Connections.md) (the Bessel-$K$ rung identity), [Remark 6.18.8](06_Zeta_Connections.md).

39. **Riemann, B.** (1859). "Über die Anzahl der Primzahlen unter einer gegebenen Größe." *Monatsber. Königl. Preuss. Akad. Wiss. Berlin*, 671–680.
    - *Used in:* [Remark 11.15c](11_Ye_Injection_AbelPlana.md) (the $\theta$-sum reproduces $\xi(s)$ directly), [Part IV](Parts/Part4_Delimitations.md).

40. **França, G.; LeClair, A.** (2013). "Statistical and other properties of Riemann zeros based on an explicit equation for the $n$-th zero on the critical line." arXiv:1307.8395 [math.NT].
    - The $t_n\approx 2\pi\big(n-\tfrac{11}{8}\big)\big/W\!\big(\tfrac{n-11/8}{e}\big)$ approximation. The manuscript refers to this as "França–LeClair 2011" (first preprint).
    - *Used in:* [Remark 11.15d](11_Ye_Injection_AbelPlana.md).

41. **Komatsu, T.; Liptai, K.; Mező, I.** (2015/2016). "Incomplete poly-Bernoulli numbers associated with incomplete Stirling numbers." arXiv:1510.05799 [math.NT]. (In-text label "[KLM 2016]".)
    - The poly-Bernoulli representation $\zeta(s)=\sum_{n\ge0}B^{(s)}_{n,\ge2}(W_k(-1))^n/n!$ ($k\in\{0,-1\}$), evaluated at its own branch point.
    - *Used in:* [Remark 11.15b](11_Ye_Injection_AbelPlana.md).

42. **Laguerre, E.** (1898). *Œuvres de Laguerre*, Vol. I. Gauthier-Villars. (The **Laguerre–Pólya class**.)
    - *Used in:* [Remark 11.15b(ii)](11_Ye_Injection_AbelPlana.md) (the historical Laguerre–Pólya route and its withdrawal) and [Remark 11.16b](11_Ye_Injection_AbelPlana.md) ($f\notin\mathcal{LP}$ and the two-factor Hadamard product).

43. **Pólya, G.; Schur, I.** (1914). "Über zwei Arten von Faktorenfolgen in der Theorie der algebraischen Gleichungen." *J. Reine Angew. Math.* 144, 89–113.
    - *Used in:* [Remark 11.15b(ii)](11_Ye_Injection_AbelPlana.md) (the historical Laguerre–Pólya route and its withdrawal) and [Remark 11.16b](11_Ye_Injection_AbelPlana.md) ($f\notin\mathcal{LP}$ and the two-factor Hadamard product).

44. **Sato, K.** (1999). *Lévy Processes and Infinitely Divisible Distributions*. Cambridge Studies in Advanced Mathematics 68, Cambridge University Press.
    - *Used in:* [12_Zeta_Star.md](12_Zeta_Star.md) (the gamma convolution semigroup).

45. **Widder, D.V.** (1941). *The Laplace Transform*. Princeton Mathematical Series 6, Princeton University Press.
    - Mellin–Stieltjes / Bernstein–Widder completely-monotone correspondence.
    - *Used in:* [12_Zeta_Star.md](12_Zeta_Star.md), [Remark 11.15d](11_Ye_Injection_AbelPlana.md).

46. **Johnson, N.L.; Kotz, S.; Balakrishnan, N.** (1994). *Continuous Univariate Distributions*, Vol. 1 (2nd ed.). Wiley.
    - Gamma distribution (§17).
    - *Used in:* [12_Zeta_Star.md](12_Zeta_Star.md).

47. **Jessen, B.; Tornehave, H.** (1945). "Mean motions and zeros of almost-periodic functions." *Acta Math.* 77, 137–279.
    - The off-axis closure $c_B=\tfrac1{2\pi}$.
    - *Used in:* [Part IV](Parts/Part4_Delimitations.md), [14_Open_Problems.md](14_Open_Problems.md).

48. **Robbins, H.** (1955). "A remark on Stirling's formula." *Amer. Math. Monthly* 62(1), 26–29.
    - The two-sided bound $e^{1/(12n+1)}<n!/\big(\sqrt{2\pi n}\,(n/e)^n\big)<e^{1/(12n)}$, i.e. the reciprocal-$\Gamma^*$ form used in §11.15.
    - *Used in:* [§11.15.5](11_Ye_Injection_AbelPlana.md), [§8.8](08_Product_Formula_F.md).

49. **Schoenberg, I.J.** (1951). "On Pólya frequency functions. I. The totally positive functions and their Laplace transforms." *J. Analyse Math.* 1, 331–374.; **Karlin, S.** (1968). *Total Positivity*, Vol. 1. Stanford University Press.
    - Variation-diminishing / Pólya-frequency theory ("Schoenberg–Karlin"); together with the two-sided Pólya-frequency ("Schoenberg–Edrei") and Bernstein–Widder results of [Ref. 45](15_References.md#supplementary-references-continued).
    - *Used in:* [Remark 11.15d](11_Ye_Injection_AbelPlana.md), [Part IV](Parts/Part4_Delimitations.md).

50. **Choudhury, P.N.; Kannan, M.R.; Khare, A.** (2023). "Sign regular matrices and variation diminution: single-vector tests and characterizations." arXiv:2307.11822.
    - *Used in:* [§11.15.5](11_Ye_Injection_AbelPlana.md) (total positivity of the Mellin kernel).

51. **Karp, D.** (2024). "Unimodality preservation by ratios of functional series and integral transforms." arXiv:2408.01755.
    - Sign-regularity of the Mellin/Stieltjes kernel.
    - *Used in:* [§11.15.5](11_Ye_Injection_AbelPlana.md).

52. **Beurling, A.; Malliavin, P.** (1962). "On Fourier transforms of measures with compact support." *Acta Math.* 107, 291–309. (And the 1967 multiplier theorem.)
    - The Landau/Beurling–Malliavin upper-uniform-density bound (vacuous for the infinite-type $\zeta_*$).
    - *Used in:* [Remark 11.15e](11_Ye_Injection_AbelPlana.md), [Part IV](Parts/Part4_Delimitations.md).

53. **Koumandos, S.** (2013). "A Bernstein function related to Ramanujan's approximations of $\exp(n)$." *Ramanujan J.* 30(3), 447–459. DOI: 10.1007/s11139-012-9409-3.
    - Gives the strictly positive density $k$ on $[0,\infty)$ with $\tfrac4{135}-n(\theta_n-\tfrac13)=\tfrac12\int_0^\infty e^{-nx}k(x)\,dx$ (quoted in BRS as eq. (6)) — the Laplace-shape representation in the **discrete** variable $n$, the direct precursor of the continuous kernel $g=-6H''$ of [Part II §1 (1f)](Parts/Part2_Probabilistic_Bridge.md).
    - *Used in:* [Part II](Parts/Part2_Probabilistic_Bridge.md) §1, [§4.11](04_Yo_Function.md).

54. **Volkmer, H.** (2008). "Factorial series connected with the Lambert function, and a problem posed by Ramanujan." *Ramanujan J.* 16(3), 235–245. DOI: 10.1007/s11139-007-9104-y.
    - **Attribution note (2026-11-26, via).** This is a **Volkmer** title, not an Adell–Jodrá one (an earlier draft mis-credited it). It expands the Ramanujan sequence in an explicit factorial series derived from $W$, with positive rational coefficients, and states the bound $k_n\le\tfrac8{45}$. Since $\tfrac8{45}=g(0)=-3E(2)$ is the project's density $g$ at $x=0$, that bound is exactly the value of $g$ at $0$.
    - *Used in:* [Part II](Parts/Part2_Probabilistic_Bridge.md) §1, [§4.11](04_Yo_Function.md).

---

## Relation to Known Literature

The functions studied here are related to several classical results:

1. **Stirling's Formula**: The asymptotic expansion of $\log\Gamma(z)$ involves similar coefficients (Stirling numbers). See Stirling (1730) ([Ref. 10](15_References.md#historical-references)).

2. **Lagrange Inversion**: The coefficients $C[n]$ arise from Lagrange inversion applied to certain transcendental equations. See Lagrange (1770) ([Ref. 11](15_References.md#historical-references)).

3. **Nemes' Work**: The resurgence properties of the incomplete Gamma function (Nemes, 2016) ([Ref. 2](15_References.md#primary-references)) are closely related to our $Y_e(z)$ ([Section 2](02_Ye_Function.md)).

4. **Jeffrey--Murdoch Formula**: The connection between Stirling numbers, Lambert W, and the Gamma function (2017) ([Ref. 3](15_References.md#primary-references)) motivates our study and provides the key identity [Theorem 3.5](03_Y_Function.md#33-relation-to-lambert-w-function).

5. **Lambert W Function**: Comprehensive treatment in Corless et al. (1996) ([Ref. 6](15_References.md#additional-references)) and Kalugin, Jeffrey, and Corless (2012) ([Ref. 4](15_References.md#primary-references)).

6. **Real values of $W$**: The real branches of the Lambert $W$ function and their numerical evaluation — Barry, Culligan-Hensley, and Barry (1995) ([Ref. 12](15_References.md#related-work)).

7. **Generalized Lambert $W$**: Hövelmann (2021) ([Ref. 13](15_References.md#related-work)) — generalized Lambert $W$ beyond the classical branches.

---

## Key Definitions

| Symbol | Definition | Reference |
|--------|------------|-----------|
| $C[n]$ | Recursively defined coefficients, $C[0]=1$ | [Def. 1.1](01_Introduction.md#12-the-coefficient-sequence-cn) |
| $Y_e(z)$ | $\frac{1}{\sqrt{\pi}}\sum_{k=0}^{\infty} C[2k]\, \Gamma(1/2+k)\,(2z)^k$ | [Def. 2.2](02_Ye_Function.md#212-definition-of-y_ez) |
| $Y(z)$ | $\frac{1}{\sqrt{\pi}}\sum_{k=0}^{\infty} C[k]\, (2z)^{k/2}\, \Gamma((1+k)/2)$ | [Def. 3.1](03_Y_Function.md#31-definition) |
| $Y_o(z)$ | $Y(z) - Y_e(z)$ | [Def. 4.1](04_Yo_Function.md#41-definition) |
| $\mathcal{E}(z)$ | even part, $\sum_{k=0}^{\infty} \frac{C[2k]\,(2z)^{1/2+k}}{1+2k}$ (=$P_{\text{even}}(2z)$) | [Cor. 3.6](03_Y_Function.md#33-relation-to-lambert-w-function) |
| $G_e^{-1}(z)$ | $\sum_{k=0}^{\infty} \frac{C[2k]\,(-1)^k\,(2z)^{1/2+k}}{(1+2k)\,\pi}$; equals $-i\,\mathcal{E}(-z)/\pi$ | [Cor. 2.4.1](02_Ye_Function.md#22-integral-representations) |
| $G_o^{-1}(z)$ | $\sum_{k=0}^{\infty} \frac{C[2k+1]}{2(k+1)}\,(2z)^{k+1}$ | [Def. 4.3](04_Yo_Function.md#45-saddle-parametrization-and-g_o-1) |

## Key Identities

1. $Y_e(z)\,Y_e(-z) = 1$ -- [Theorem 2.6](02_Ye_Function.md#25-functional-relations)
2. $Y(z) = Y_e(z) + Y_o(z)$ -- [Definition 3.1](03_Y_Function.md#31-definition)
3. $W(-e^{-1-z}) = -1 + \sum_{k=1}^{\infty} \frac{(-1)^{k-1}\,C[k-1]}{k}\,(2z)^{k/2}$ -- [Theorem 3.5](03_Y_Function.md#33-relation-to-lambert-w-function)
4. $G_e^{-1}(G_e(t)) = t$ -- [Theorem 2.4](02_Ye_Function.md#22-integral-representations) (implied)
5. $G_o^{-1}(G_o(t)) = t$ -- [Theorem 4.4](04_Yo_Function.md#45-saddle-parametrization-and-g_o-1)
6. $\log(i\pi\, G_e^{-1}(z)) = z + 2\,G_o^{-1}(-z) + \frac{\log(-2z)}{2} + \sum_{k=1}^{\infty} \frac{(-2z)^{k/2}}{k}\sum_{n=0}^{k}C[k-n]\,C[n]\,(-1)^n$ -- Theorem 12.13 (Fundamental Identity)

## Representations of the Base Object $\mathcal F$ (the one family)

The three forms below are the *same* function $\mathcal F$, grouped here for reference; they differ in the
index origin of the Poisson/Abel–Plana engine and hence in where $\gamma$ enters.

| # | Form | Start | Carries $\gamma$? | Reference |
|---|------|-------|-------------------|-----------|
| I | BesselK/ProductLog integral | — | (definition) | [Def. 8.1](08_Product_Formula_F.md#81-definition-and-notation) |
| II | Abel–Plana $R_0+R_1+M_2$ | $x=1$ | yes — endpoint tower $E(z)=\frac{i}{z}+\frac{2\pi-i\gamma}{z^2}+\cdots$ | [Thm 8.3.2](08_Product_Formula_F.md#83-abelplana-form-and-the-oscillatory-part-m_2) |
| III | flat Poisson $2\operatorname{Re}\sum_{m\ge1}\mathcal T_m$ (single integral (9.21)) | $x=0$ | no — $E(z)$ folded into $\mathcal T_1$ | [Thm 9.3](09_LogF_Analytic_Structure.md#936-the-exact-convergent-cosine-form) |
| III′ | reflection-folded single integral $\mathcal F=2\operatorname{Re}\,e^{i\pi/4}\!\int_0^\infty \frac{\pi^2 x^{-3/2}e^{-z/x}}{\sqrt{2\pi}}\Gamma^*(-x)e^{2\pi i x}dr$ ($x=re^{i\pi/4}$) | $x=0$ | no | [Remark 9.3.1, (9.24)](09_LogF_Analytic_Structure.md#936-the-exact-convergent-cosine-form) |

Form III is the flat twin of II; the difference $x\in\{0,1\}$ is precisely what makes the purity theorem
(§9.4) stated through III rather than II. Form III′ is III after the $\Gamma^*$-reflection
$\Gamma^*(-x)(1-e^{2\pi i x})=1/\Gamma^*(x)$ (plus sign on the ray $\arg x=\tfrac\pi4$) cancels the Bose
denominator pointwise.

The poles of $\Gamma^*(-x)$ at $x=n\in\mathbb Z_{\ge0}$ in III′ are the tree series $F_H$ of Thm 8.2.1: the
residue bridge (and its **branch-cut monodromy** correction, since the ray and the lower real axis are on opposite
sheets of $\Gamma^*(-x)$) is [Lemma 9.3.1a](09_LogF_Analytic_Structure.md#936-the-exact-convergent-cosine-form),
with $A_k(z)=2\pi^2\int_0^1K_0(2\sqrt{z(G_e(u)+2\pi ik)})du$ and $A_0=-F_K$; the correct lower-axis identity is
$2\operatorname{Re}\int_{\text{below}}g_z=2\operatorname{Re}A_1+F_H-F_K$ (not $F_K+3F_H$). The $\Gamma^*$-multiplication
formula (Remark 9.3.1b) absorbs the Gauss prefactors into $P_n(z)$.

## Zeta Relations

$$\sum_{k=0}^{\infty} \frac{C[2k]\,\Gamma(1/2+k)\,(-1)^{k+m}}{\pi\, 2^{1/2+m-k}\,\Gamma(m+1)}\,\zeta\!\left(\frac{3}{2}+k-m\right) = \frac{C[2m-1]}{2m}.$$

See [Theorem 6.3](06_Zeta_Connections.md#62-expansion-of-y_o-in-zeta-values).

## Key Theorems

| Theorem | Statement | Location |
|---------|-----------|----------|
| **Thm 17.1 (archived ch. 17)** | Asymptotic decay law $\log\|c_\rho\| = -\frac{\pi}{4}\gamma + \frac{5}{4}\log\gamma + O(1)$ | §17.8.5; main-line home: §8.7.5 of `08_Product_Formula_F.md` (the $1/\zeta(2s)$ reciprocal multiplier) |
| **Thm 17.2 (archived ch. 17)** | Effective decay law $\log\|c_n\| \approx 3.21 - 0.784\gamma_n + 0.830\log\gamma_n$ (num. verified n=1..40) | §17.8.5 (archived ch. 17) |

---

## New Results (2026-11-12)

- [Problem 14.3](14_Open_Problems.md#problem-143-zeta-at-half-integers) — structural negative.
- [Problem 14.4](14_Open_Problems.md#problem-144-functional-equation) — odd-only functional-equation progress.
- [Problem 14.22](14_Open_Problems.md#problem-1422-canonical-passage-from-f-to-its-arithmetic-shadow) — arithmetic shadow, sharp negative.
- [Problem 14.16](14_Open_Problems.md#problem-1416-connection-to-moments-of-zeta-on-the-critical-line) — moments / theta-in-mean.

Deliverables:.

---

*All formulas require verification and rigorous proof. See [Chapter 14](14_Open_Problems.md) for discussion.*

