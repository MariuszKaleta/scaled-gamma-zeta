# Recenzja wroga: `main.tex`, `ch1_master.tex`, `ch2_zst.tex`, `ch3_prob.tex`, `app_tables.tex`

Zakres: cała praca główna (bez `supplementary/`). Oznaczenia:
**[K]** — luka w dowodzie (nieuzasadniona zamiana granic, brakujący warunek zbieżności, pominięty przypadek brzegowy);
**[N]** — wynik oparty wyłącznie na numeryce, a prezentowany jako wynik;
**[C]** — wynik warunkowy bez wyraźnej etykiety „warunkowy".

---

## Część 1. Luki, brakujące warunki, przypadki brzegowe

### Rozdział 1 (`ch1_master.tex`)

1. **[K] Tw. `thm:branch-parity` — promień $2\pi$.** Promień jest wnioskowany z położenia punktów gałęziastych $z=\pm2\pi i$ „na sąsiednich arkuszach". Argument o arkuszach nie jest dowodem. Potrzebny lemat: $w(z)=1+W_0(-e^{-1-z})$ jest holomorficzna na $|z|<2\pi$. Obecny ciąg jest ponadto cyrkularny: promień → asymptotyka współczynników przez `thm:dj-asym` → `thm:triple` → `cor:saddle-geinv` → szereg o promieniu $2\pi$.

2. **[K] Tw. `thm:saddle-ye` — deformacja konturu Hankała.** Homotopia jest opisana słownie. Brakuje: (a) oszacowania ogonów przy ucięciu konturu do skończonego łuku (tw. Cauchy'ego dla konturu nieskończonego wymaga, by całki po łukach $|x|=R$ dążyły do $0$); (b) wykazania ciągłości $G_e^{-1}$ na konturze deformacji — punkty główne równania Lamberta leżą dokładnie tam, gdzie kontur musi przejść.

3. **[K] Cor. `cor:saddle-geinv` — lemat Watsona „termwise".** Lemat Watsona wymaga: $\varphi$ ciągła i lokalnie rozwijalna z *oszacowaniem reszty* oraz $\varphi\in L^1(e^{-cx})$ na ogonie. Dla $\varphi=G_e^{-1}$ żadne z tych założeń nie jest zweryfikowane. Zbieżność szeregu dla $|x|<2\pi$ nie daje reszty $O(x^{N+1/2})$ jednostajnie na $[0,\delta]$ bez punktu 1. Integracja „termwise" po $[0,2\pi]$ wymaga, by promień zbieżności przekraczał długość przedziału — zgoda $2\pi=2\pi$ jest tylko stwierdzona.

4. **[K] Cor. `cor:saddle-measure` — zakres momentów $-\tfrac12<a<1$.** Oba końce przedziału są pominięte: dla $a=-\tfrac12$ i $a=1$ trzeba pokazać, że całka jest rozbieżna (lub zbieżna warunkowo) i dlaczego; dla $a\nearrow1$ trzeba wskazać czynnik odpowiedzialny za rozbieżność.

5. **[N] Rem. `rem:Y-int-Yo` — tożsamość `eq:Yo-refix`.** Tekst sam przyznaje: „The rotation is formal (…), so \eqref{eq:Yo-refix} is a numerically verified identity (see the companion verification script) rather than a consequence of \eqref{eq:Yo-branchsum} by Cauchy's theorem." Tożsamość nie jest dowiedziona, choć jest używana w dalszym ciągu pracy. Trzeba ją udowodnić inną drogą lub przenieść do obserwacji.

6. **[K] Tw. `thm:saddle-param` i Rem. `rem:saddle-masterinv` — różniczkowanie pod całką.** Różniczkowanie po parametrze pod całką Hankela wymaga lokalnie jednostajnej zbieżności pochodnych na zwartych podzbiorach dziedziny parametru. W pracy nie ma o tym ani słowa.

7. **[K] Rem. `rem:saddle-branches` — gałęzie $W_k$.** Asymptotyka DLMF dla $W_k$ jest przywołana bez sprawdzenia jednostajności względem $k\to\infty$; zamiana granicy $k\to\infty$ z całkowaniem nie jest uzasadniona.

8. **[K] Tw. `thm:bose-uncrossed` — przesuwanie odcinków brzegowych o $\pm\delta$.** Wymaga ciągłości wartości brzegowych (założonej) i zaniku funkcji na przesuniętych odcinkach jednostajnie w $\delta$ (pominiętego).

9. **[K] Tw. `thm:Cnbose` — prawo znaków przez $\theta(y)<\pi/4$.** Należy sprawdzić nierówność na całym konturze, nie tylko na jego części.

10. **[K] Prop. `prop:Yo-bose-ILT` — krok (d).** Zamiana $\sum_n$ z całką resztową bez uzasadnienia zbieżnością jednostajną.

11. **[K] Tw. `thm:bernstein` — miara Bernsteina.** Wewnątrz dowodu: „equivalently $b(x) = \int_0^\infty e^{-ux}m(u)\dd u$ (checked numerically at $x = 0.05, 0.5, 2, 8$)". Numeryka nie dowodzi. Tożsamość należy wykazać przez analityczność obu stron dla $\Re x>0$ i zgodność na zbiorze z punktem skupienia. Tożsamość Hansena jest cytowana bez wyprowadzenia.

12. **[K] Tw. `thm:k-tail` — kroki 3 i 5.** Krok 3: orientacja konturu w twierdzeniu o residuach omówiona ogólnikowo. Krok 5: integracja termwise po konturze Hankała uzasadniona wyłącznie ograniczonością $G$ — to za mało; potrzebna jest dominanta (np. $|e^{tx}|\le e^{-\delta|t|}$ na ramionach).

13. **[K] Prop. `prop:k-alpha`(a).** Całkowita monotoniczność sumy szeregu jest wnioskowana z ograniczoności wyrazów; wymaga zamiany $\sum$ z $\partial^n$ (lokalnie jednostajna zbieżność pochodnych) lub reprezentacji Bernsteina.

14. **[K] Tw. `thm:master-DF` — Fubini.** Warunek $\sum_k|c_k|/k<\infty$ jest podany wyłącznie w podpisie tabeli `tab:dict` w dodatku, nie w treści twierdzenia ani w dowodzie.

### Rozdział 2 (`ch2_zst.tex`)

15. **[K] Tw. `thm:zst-J` — granica $J\to\infty$.** Brak jawnego kroku: tożsamość dwu funkcji $\zeta_J$, $\zst_J$ zbieżnych lokalnie jednostajnie implikuje tożsamość granic przez twierdzenie o identyczności. Nie jest napisane; zbieżność lokalnie jednostajna nie jest wykazana.

16. **[K] Tw. `thm:zst-J`(iii).** Założenie, że $\gamma$ jest meromorficzna ze skończoną liczbą biegunów, nie jest uzasadnione: w kontrpozycji nie wykazano, że wystarczy rozważyć takie $\gamma$.

17. **[K] Cor. `cor:diff-unpacked` — Fubini.** Bezwzględna zbieżność całki podwójnej jest asertowana, nie wykazana.

18. **[K] Tw. `thm:triple` — łuki wokół punktu gałęziastego.** „the arcs around the logarithmic branch point $w=1$ contribute $O(|\log\epsilon|^{-m})$, since $h(w)\sim-\Log(1-w)$ there" — oszacowanie stwierdzone; brak wyliczenia i brak dowodu, że łuki w $|w|=R$ zanikają przy $R\to\infty$.

19. **[K] Lem. `lem:cut-sum`(a).** Że $h$ nie przyjmuje wartości dodatnich na półpłaszczyźnie górnej — argument z $g(\beta)$ jest stwierdzony, nie przeprowadzony.

20. **[K] Lem. `lem:cut-sum`(c)/(d) — granica $H=X\to\infty$.** Potrzebne jest wykazanie, że granica istnieje i nie zależy od sposobu zbliżania się do nieskończoności (kryterium Cauchy'ego dla całek). Nie jest przeprowadzone.

21. **[K] Prop. `prop:dj-moments`.** Lemat Watsona zastosowany do transformaty Fouriera, o której asertowane jest $O(t^{-1/2})$ w nieskończoności; oszacowanie nie jest dowiedzione, a jednostajność względem $j$ nie jest omówiona.

22. **[C] Prop. `prop:Flambda-zero`.** Nawias dla $\sigma_0$: „this bracket is not certified in interval arithmetic". Istnienie prostego zera rzeczywistego jest więc wynikiem numerycznym bez certyfikatu. Mimo to `ch3_prob.tex`, Rem. `rem:rho-not-PFinf`, korzysta z niego (przez `thm:bohr-zeros`) jako z twierdzenia.

23. **[N] Tw. `thm:E-nonvanishing`.** Dowód jest siatkowy; między węzłami siatki nie ma oszacowania.

24. **[C] Tw. `thm:psia-residue`.** Nazwany „conditional" — dobrze — ale dalsze odwołania nie powtarzają warunku.

### Rozdział 3 (`ch3_prob.tex`)

25. **[K] Równość `eq:closure-P` — „for $s\in\N$".** Tożsamość $Q(1+n,n)=e^{-n}\sum_{k\le n}n^k/k!$ jest cytowana bez uzasadnienia.

26. **[K] Tw. `thm:yo-zeros`(ii).** Część twierdzenia jest wyraźnie heurystyczna: „for the complex zeros … it is heuristic". Heurystyka nie powinna być częścią twierdzenia.

27. **[N] Tw. `thm:yo-zeros`(iii) — iloczyn $\Phi_W$.** „converges, \emph{granting the zero structure of Observation~\ref{obs:yo-ladder}}, to an entire function of order 1" — twierdzenie „grantuje" strukturę zer znaną wyłącznie numerycznie. Co gorsza, produkt jest zdefiniowany przez zera $s_n$, których istnienia (poza $n\ge N_0$) nie udowodniono.

28. **[K] Prop. `prop:yo-constants` — dowód tylko naszkicowany.** $N_0$ nie jest jawne; stała $c$ w oszacowaniu modelu na okręgu nie jest wyliczona; „The finitely many strips $n<N_0$ are not covered by this argument (…), which is not done here".

29. **[K] Tw. `thm:riccati`(ii).** Tożsamość $\E[N_k^{-m}]=\frac1{(m-1)!}\int_0^\infty t^{m-1}\E[e^{-tN_k}]\dd t$ wymaga Fubiniego–Tonellego (integranda nieujemna) — nie jest przywołana. Indukcja $I^m[T^k]=R_m(T)$ jest podana zbyt zwięźle.

30. **[K] Tw. `thm:g-positive` — dowód.** „differentiation of the two branches $G_o^{-1}$ gives \eqref{eq:g-hyperbolic}" — algebra asertowana. Całkowanie przez części $1-\theta_s=s\int e^{-sx}H'(x)\dd x$ wymaga zaniku wyrazu brzegowego w $x\to\infty$ (dane przez $H'(\infty)=1/2$ z `thm:triple`) i w $x=0$ — nie jest omówione.

31. **[K] Tw. `thm:median-density`(iii).** Asymptotyki $\tau(x)\sim x+\log x$ i $\varepsilon(x)\to1$ są asertowane bez dowodu.

32. **[K] Tw. `thm:pf3-strict`(i).** Porządek logiczny jest odwrócony: rozwinięcie $P^2+\dots=\frac{a^2}{2\Lambda''}\mathcal Q+O(a^3)$ przy $a\to0^+$ służy *tylko* konieczności, a wystarczalność idzie przez `eq:pf3-bracket`. Ponadto ścisłość: „If $\mathcal Q_\Lambda<0$ everywhere the inequality is strict" wymaga, by zbiór $\{a:\partial_a\partial_x\Psi>0\}$ miał dodatnią miarę w każdym $[c,d]$ — z $\mathcal Q<0$ wszędzie wynika to z ciągłości, ale nie jest napisane.

33. **[K] Tw. `thm:pf3-strict`(ii) — dowód komputerowy bez certyfikatu.** (a) Dla $0<w\le\tfrac12$: majorant $|c_k|\le\beta_k$ jest sprawdzony „against the exact coefficients for $k\le60$" — sprawdzenie do $k=60$ nie dowodzi oszacowania dla $k\ge61$; majorant musi być *wyprowadzony* dla wszystkich $k\ge10$. (b) Dla $\tfrac12\le w\le\tfrac{99}{100}$: „Interval arithmetic (40 digits) on 3101 automatically bisected subintervals gives $N(w)\ge1.5\cdot10^{-8}$" — nieweryfikowalne bez dołączonego certyfikatu. (c) Dla $\tfrac{99}{100}\le w<1$: stałe $0.0461$, $4.95$, $0.34$, $0.98$ podane bez wyprowadzenia.

34. **[N] Równość `eq:choi-asym`.** „no bound of the remainder is proved, so the $O(n^{-5})$ is a conjectural status" — wzór figuruje jako rozwinięcie asymptotyczne, choć nie jest dowiedziony.

35. **[K] Obs. `obs:pf3-Q`(b).** Wzór na wyraz wiodący minora $3\times3$ jest sprawdzony „test"-em na Gaussie; test nie zastępuje wyprowadzenia.

36. **[N] Obs. `obs:pf3-Q`(a).** $C_{\mathrm{PF}}(1^-)=1$ oraz dodatniość $c^{\mathrm{PF}}_n$ dla $n\le818$ są podane bez dowodu („exact rational computation").

37. **[C] Rem. `rem:rho-not-PFinf`.** Zależy od `thm:bohr-zeros` → `prop:Flambda-zero` (niecertyfikowany nawias $\sigma_0$) oraz `thm:E-nonvanishing` (siatka). Wniosek $\varrho\notin\mathrm{PF}_\infty$ jest zatem warunkowy, a nie jest tak nazwany.

### `app_tables.tex`

38. **[N]** „the last column $\den P_m$, which was checked by hand for $m\le7$" — kolumna bez dowodu.

39. **[K]** Hipoteza `thm:master-DF` ($\sum|c_k|/k<\infty$) jest podana tylko w podpisie tabeli `tab:dict`, nie w treści twierdzenia.

### Podsumowanie liczbowe

- Luk w dowodach [K]: 29 (pozycje 1–4, 6–10, 12–21, 25–26, 28–33, 35, 39)
- Wyników wyłącznie numerycznych prezentowanych jako wyniki [N]: 7 (pozycje 5, 11, 23, 27, 34, 36, 38)
- Wyników warunkowych bez etykiety [C]: 3 (pozycje 22, 24, 37)
- Wyników warunkowych bez etykiety [C]: 3


---

## Część 2. Zdania usuwalne bez straty dla poprawności logicznej

Kryterium: zdanie jest „usuwalne", jeśli jego usunięcie nie zmienia zbioru hipotez, twierdzeń ani kroków dowodu. Zachowuję oryginalny anglojęzyczny brzmienie, żeby dało się je znaleźć w źródle.

### 2.1. Numeryka wewnątrz dowodów i treści twierdzeń

| Nr | Lokalizacja | Cytat | Dlaczego do usunięcia |
|---|---|---|---|
| R1 | `ch1_master.tex` L831 (dowód `thm:bernstein`) | „(checked numerically at $x = 0.05, 0.5, 2, 8$)" | Numeryka nie dowodzi tożsamości; tożsamość wynika z analityczności obu stron. |
| R2 | `ch1_master.tex` L295 (`rem:Y-int-Yo`) | „so \eqref{eq:Yo-refix} is a numerically verified identity (see the companion verification script) rather than a consequence of \eqref{eq:Yo-branchsum} by Cauchy's theorem" | Albo tożsamość jest udowodniona — wtedy zdanie zbędne — albo nie jest — wtedy remark nie jest wynikiem. |
| R3 | `ch1_master.tex` L331 | „(numerically verified in the companion script)" | j.w. |
| R4 | `ch1_master.tex` L795 (`rem:Yo-bose-alt`) | „The first version of the proof of Proposition~\ref{prop:Yo-bose-ILT} established \eqref{eq:Yo-bose} by a Sokhotski--Plemelj--Liouville argument (…), in which the decay (…) was an input (…). The present proof derives that decay from \eqref{eq:Yo-bose} in step (d), so the Liouville argument has become redundant." | Historia rękopisu; do aktualnego dowodu nic nie wnosi. |
| R5 | `ch3_prob.tex` L197 (`obs:g-positive`, cały) | „On a dense finite sample of $(0,\infty)$ (…) $g(x)>0$ throughout" | `thm:g-positive` dowodzi $g>0$ na całym $(0,\infty)$; obserwacja jest osłabieniem twierdzenia. |
| R6 | `ch3_prob.tex` L97 (`obs:yo-ladder`) | „Sample values: $\delta_1 = 0.1626$, $\ImE_1 = 0.1207$; $\delta_{10} = 0.2212$, (…); $\delta_{3000} = 0.2484$, $\ImE_{3000} = 0.7376$." | Nie wchodzi do żadnego dowodu. |
| R7 | `ch3_prob.tex` L35 (`thm:yo-zeros`, dowód (i)) | „(Thus $\Upsilon$ is non-real on the cut except at the integers, where $\Upsilon(-n) = -1$, and at the isolated points where $\gamma^{*}(1-x,-x) = 0$, where $\Upsilon(-x) = 1$; e.g.\ $\Upsilon(-\tfrac12) = 1 - 1.9069\ldots i$, while $\Upsilon(-x) = 1$ at $x \approx 1.3518,\ 2.3891,\ 5.4269$.)" | Ciekawostka; dowód kończy się na „a contradiction". |
| R8 | `ch3_prob.tex` L246 (`obs:pf3-Q`(a)) | „so the positivity of the coefficient series fails, and a proof of the sign of $C_{\mathrm{PF}}$ on $(0,1)$, if true, has to proceed by other means (e.g.\ analytic bounds near $0$ and $1$ and interval arithmetic on a middle range)." | `thm:pf3-strict`(ii) właśnie to robi; zdanie opisuje stan sprzed twierdzenia. |
| R9 | `ch3_prob.tex` L248 (`obs:pf3-Q`(b)) | „(test: for $f(x)=e^{-x^2/2}$ and $x_i=y_i=ih$, $i = 0,1,2$, the determinant has leading term $+2h^6$, as it must since $\mathcal Q=-2$ and $\prod_{i<j}(x_i-x_j)\prod_{i<j}(y_i-y_j)=4h^6$)" | Test numeryczny/algebraiczny na jednym przykładzie nie jest dowodem wzoru. |
| R10 | `ch3_prob.tex` L250 (c) | „the grid study remains as a numerical check" | Cała część (c) jest zbędna po `thm:pf3-strict`. |

### 2.2. Zdania o statusie, priorytecie, historii

| Nr | Lokalizacja | Cytat |
|---|---|---|
| R11 | `ch3_prob.tex` L147 (`rem:g-priority`) | „no priority is claimed for the statement." |
| R12 | `ch3_prob.tex` L113 (`thm:riccati`) | „the label of \eqref{eq:riccati} is retained for consistency with the $p$-adic companion note" |
| R13 | `ch3_prob.tex` L327 (`rem:rho-not-PFinf`) | „Which minor of order $4$ with the smallest spread of nodes exhibits the failure is not pursued here." |
| R14 | `ch3_prob.tex` L323 (Rem. Delimitation) | „Whether $\mathrm{PF}_3$ is necessary or sufficient for the spacing law is not settled here; the explicit Fuss--Catalan densities (…) but no proof that they violate, or satisfy, the law is given." |
| R15 | `ch3_prob.tex` L88 (`prop:yo-constants`) | „Open points of this sketch: the explicit value of $N_0$ (…) is not computed." |
| R16 | `ch3_prob.tex` L211 | „The re-derivation is a series reversion." oraz drugie powtórzenie „it has been re-derived in this way and checked numerically to $n = 400$, but no bound of the remainder is proved" (pierwsze wystąpienie w nawiasie wystarcza). |
| R17 | `ch3_prob.tex` L164 (koniec dowodu `thm:g-positive`) | „i.e.\ $\theta_s-\tfrac13=\frac16\int_0^\infty e^{-sx}g(x)\dd x$ is the Laplace transform of the probability density $g$ multiplied by $6$, i.e.\ $\mathcal{L}[g](s) = 6(\theta_s-\tfrac13)$" | Ta sama formuła zapisana trzykrotnie w jednym zdaniu. |
| R18 | `ch3_prob.tex` L183 | „(no dominated convergence is needed, since $g$ is positive by Theorem~\ref{thm:g-positive} but its integrability is not assumed in advance)" |
| R19 | `ch1_master.tex` (`rem:chain-verdict`, `rem:three-meanings`) | Całe uwagi: podsumowania statusu, bez nowych twierdzeń. |
| R20 | `ch3_prob.tex` L21 (`thm:yo-zeros`(ii)) | „The reduction is consistent with the logarithmic scaling of $\ImE_n$ in Observation~\ref{obs:yo-ladder} (heuristically, through an exponentially small Stokes factor in $S(a,\eta)$), but does not by itself evaluate the constants below." |

### 2.3. Zdania do usunięcia, bo twierdzą coś niesprawdzonego

| Nr | Lokalizacja | Cytat | Powód |
|---|---|---|---|
| R21 | `ch3_prob.tex` L211 | wyraz $-\frac{20182528}{15345358875\,n^4}$ oraz „$+O(n^{-5})$" | „the $O(n^{-5})$ is a conjectural status". |
| R22 | `ch3_prob.tex` L60 | „For $n<N_0$ the presence of exactly one such zero in each strip is a numerical observation" | w treści propozycji. |
| R23 | `ch3_prob.tex` L30 | „granting the zero structure of Observation~\ref{obs:yo-ladder}" | Twierdzenie nie może „grantować" obserwacji. |

Uwaga ogólna: po usunięciu R1–R10, R16, R21 praca traci wyłącznie potwierdzenia numeryczne, które i tak są zarejestrowane w sekcjach „numerical observation" lub w skryptach `verify/`, `numerics/`.

---

## Część 3. Odchudzona, rygorystyczna wersja LaTeX wybranych fragmentów

Zasady: (i) w treści twierdzeń nie ma numeryki ani heurystyki; (ii) każda zamiana granic ma nazwę twierdzenia, które ją uzasadnia; (iii) wyniki warunkowe mają słowo „conditional" w tytule; (iv) dowody komputerowe mają jawną hipotezę certyfikatu. Makro `\cond` poniżej to skrót od „under Hypothesis (…)". Zachowuję istniejące etykiety.

### 3.1. `thm:bernstein` — usunięcie numeryki z dowodu (`ch1_master.tex`, okolice L831)

```latex
% W dowodzie: zamiast "(checked numerically at x = 0.05, 0.5, 2, 8)"
By Stieltjes inversion at $s = -u + i0^+$, where $\Gamma(-u,-u+i0^+)$ has a real
second term, $\Lap[b](s) = \int_0^\infty \frac{m(u)}{s+u}\,\dd u$ with
$m(u) := \frac{e^{-u}u^{u}}{\Gamma(1+u)} = \frac{u^{-1/2}}{\sqrt{2\pi}\,\Gamma^{*}(u)} > 0$
(using $\Gamma(-u)\sin(\pi u) = -\pi/\Gamma(1+u)$). Both sides are holomorphic in
$\ReE s > 0$ and equal on the negative real axis $s \notin -\N_0$ by the inversion
formula; the identity theorem gives
\[
  b(x) = \int_0^\infty e^{-ux}\,m(u)\,\dd u \qquad (x > 0),
\]
in particular $b$ is the Stieltjes transform of the finite positive measure
$m(u)\dd u$, which has no atom at $0$ because $b(\infty) = 0$. Applying $\Lap$
termwise (justified by the dominance $|W_{-1}/(1+W_{-1})| \le 1$ on the real axis,
or directly from the Stieltjes representation) gives \eqref{eq:gstar-stieltjes}.
```

Uwaga recenzenta: tożsamość obu stron na osi rzeczywistej $s<0$ musi być faktycznie sprawdzona w jednym miejscu; powyższy tekst zakłada ją jako wyprowadzoną w zdaniu poprzednim, co jest zgodne z obecnym dowodem.

### 3.2. `rem:Y-int-Yo` — `eq:Yo-refix` jako propozycja warunkowa zamiast nieudowodnionej uwagi

```latex
\begin{proposition}[Universal $\ReE$-form of $\Yo(-1/s)$; conditional]\label{prop:Yo-refix}
Let $s > 0$. Then the sectorial value $\Yo(-1/s)$ of \eqref{eq:Y-negative} satisfies
\begin{equation}\label{eq:Yo-refix}
  \Yo(-1/s) = \sqrt{2\pi s}\,\ReE\!\left[\frac{i}{\pi}\int_0^\infty e^{-st}\,
  \frac{W_0(-e^{t-1})}{1 + W_0(-e^{t-1})}\,\dd t\right]
  + \frac{1}{\gstar(s)},
\end{equation}
provided the contour of \eqref{eq:Yo-branchsum} can be rotated from $[0,\infty)$
to the ray $[0,-\infty)$ (oriented towards $-\infty$) through the upper half-plane.
\end{proposition}

\begin{proof}
The integrand of \eqref{eq:Yo-branchsum} is analytic in the strip
$0 < \ImE x < \pi$ (there $\ImE(-e^{-1-x}) = e^{-1-\ReE x}\sin(\ImE x) > 0$).
Rotating the contour by Cauchy's theorem requires that the integral over the
segment $\{R + iy : 0 \le y \le \pi\}$ tend to $0$ as $R \to \infty$; this decay
condition is not established here, hence the statement is conditional.
On the rotated contour $x = -t$ one has $e^{-x/z} = e^{-st}$ and
$1/\sqrt{2\pi z} = -\tfrac{i}{2\pi}\sqrt{2\pi s}$, which gives the left-hand side
of \eqref{eq:Yo-refix} on the upper lip. Taking the real part adds the conjugate
copy $1/\gstar(s)$ (the even counter-term of the branch-sum
\eqref{eq:Yo-branchsum}).
\end{proof}
```

Recenzent zaznacza: to jest *uczciwa* wersja. Lepsza — udowodnić decay na odcinku pionowym (integranda jest tam rzędu $e^{-sR\cos(\text{arg})}$ pomnożona przez czynnik z $W_0$, który jest ograniczony na płyciźnie $|{-e^{-1-x}}| \le 1/e$).

### 3.3. `thm:yo-zeros` — bez heurystyki w treści i bez „grantingu" (`ch3_prob.tex` L17–32)

```latex
\begin{theorem}[Zeros of $\Yo$ as Gamma-median fixed points and a Hadamard obstruction]
\label{thm:yo-zeros}
Let $\Upsilon(s) := \Yo(1/s)/\Ye(1/s) = 2Q(1+s,s) - 1$, with $Q$ analytically continued
in the principal branch. Then:
\begin{enumerate}[label=(\roman*)]
\item For $s > 0$, the zeros of $\Upsilon$ are exactly the fixed points $s = m_\Gamma(s)$
  of the Gamma median $m_\Gamma(s) := \mathrm{median}(\mathrm{Gamma}(1+s,1))$.
  At every negative integer $\Upsilon(-n) = -1$ ($n \ge 1$), and $\Upsilon$ has no
  real zeros on $(-\infty,0)$.
\item $\Upsilon$ is not entire: it has a logarithmic branch point at $s = 0$ with
  local expansion
  \begin{equation}\label{eq:phi-jet}
    \Upsilon(s) = 1 - 2s - 2s^2\log s + (3 - 2\gamma)s^2 + O(s^3\log^2 s).
  \end{equation}
  Consequently, for \emph{any} zero set $\{s_n\}$ of $\Upsilon$ in the principal
  branch, the canonical product
  \[
    \Phi_{\mathrm{W}}(s) := e^{-2s}\prod_{n \ge 1}\bigl[(1-s/s_n)e^{s/s_n}\,
      (1-s/\overline{s_n})e^{s/\overline{s_n}}\bigr]
  \]
  (whenever it converges) is entire and satisfies $\Phi_{\mathrm{W}} \ne \Upsilon$,
  because $\Upsilon''(s) = -4\log s + O(1)$ diverges at $s = 0$ while $\Phi_{\mathrm{W}}''$
  is finite there.
\end{enumerate}
\end{theorem}

\begin{proof}
(i) The identification of the zeros with $Q(1+s,s) = \tfrac12$ is \eqref{eq:closure-P};
for real $s>0$ these are the fixed points of the median by definition of $m_\Gamma$.
With $\gamma^{*}(a,z) := \gamma(a,z)/(\Gamma(a)z^a)$ one has $P(a,z) = z^a\gamma^{*}(a,z)$
and $\gamma^{*}(-n,z) = z^n$ (DLMF \cite[Eq.~(8.4.12)]{DLMF}), hence
$P(1-n,-n) = 1$ and $\Upsilon(-n) = -1$. For $s = -x < 0$, $x \notin \Z$, the principal
branch gives $P(1-x,-x) = x^{1-x}\,e^{i\pi(1-x)}\,\gamma^{*}(1-x,-x)$ with
$\gamma^{*}(1-x,-x) \in \R$. If $\Upsilon(-x) = 0$ then $P(1-x,-x) = \tfrac12$,
so $\ImE P = x^{1-x}\gamma^{*}(1-x,-x)\sin(\pi(1-x)) = 0$; since
$\sin(\pi(1-x)) \ne 0$, this forces $P(1-x,-x) = 0$, a contradiction.
(ii) Expanding $\gamma(1+s,s) = s^{1+s}\sum_{k\ge0}\frac{(-s)^k}{k!(1+s+k)}$ and dividing
by $\Gamma(1+s) = 1 - \gamma s + O(s^2)$ gives
$P(1+s,s) = s + s^2\log s + (\gamma - \tfrac32)s^2 + O(s^3\log^2 s)$; substituting into
$\Upsilon = 1 - 2P$ yields \eqref{eq:phi-jet}. Since $\Upsilon''(s) = -4\log s + O(1)$
diverges at $s=0$ whereas any convergent canonical product of order $1$ is entire,
$\Upsilon \ne \Phi_{\mathrm{W}}$.
\end{proof}
```

Usunięte: część (ii) o erfc–Stokes (heurystyka) — do przeniesienia do Observation, i konstrukcja $\Phi_{\mathrm{W}}$ z „granting". Zachowane: wszystko, co jest dowiedzione.

### 3.4. `prop:yo-constants` — twierdzenie asymptotyczne dla $n\ge N_0$ bez numeryki w treści

```latex
\begin{theorem}[Zero ladder for large $n$; proof sketched]\label{prop:yo-constants}
Let $B := \frac{4}{3\sqrt{2\pi}}$. There exists $N_0$ such that for every $n \ge N_0$
the strip $-n-1 < \ReE s < -n$ contains exactly one zero $s_n$ of $\Upsilon$ with
$\ImE s_n > 0$; this zero is simple and
\begin{equation}\label{eq:yo-zero-asym}
  s_n = -n-\frac14+\frac{B}{2\pi\sqrt n}
  + i\Bigl(\frac{\log n}{4\pi}-\frac{\log B}{2\pi}\Bigr)
  + O\Bigl(\frac{\log n}{n}\Bigr) \qquad (n\to\infty).
\end{equation}
Equivalently, with $C := B/(2\pi) = \frac{2}{3\pi\sqrt{2\pi}}$ and
$q := \frac{1}{2\pi}\log\frac{3\sqrt{2\pi}}{4}$, the ladder \eqref{eq:yo-ladder} holds
for $n \ge N_0$.
\end{theorem}

\begin{proof}[Sketch]
(As in the present proof up to ``Rouch\'e''.) The Rouch\'e step needs two constants
that are not computed here: (a) $N_0$ such that the remainder of the uniform
Temme expansion (DLMF \cite[Eq.~(8.12.8)]{DLMF}) is $< \tfrac{c}{2\sqrt n}$ on
$|s - s_n^{0}| = \tfrac1{10}$ for $n \ge N_0$; (b) the minimum $c > 0$ of
$|e^{2\pi i(s-s_n^{0})} - 1|$ on that circle. Given (a) and (b), Rouch\'e's theorem
applied to $G(s) = e^{2\pi is} - D(a(s))/(1+D(a(s)))$ and the model
$e^{2\pi is} + iB/\sqrt n$ yields exactly one simple zero in the disk, hence exactly
one zero in the strip by the localisation proved above.
\end{proof}

\begin{numericalobservation}[Zero ladder for $n \le 3000$]\label{obs:yo-ladder}
Numerically (deterministic mpmath, dps $30$--$60$, continuation seeding up to $n = 3000$),
one zero of $\Upsilon$ was located in each strip $-n-1<\ReE s<-n$, $n \le 3000$,
forming conjugate pairs $s_n = -n-\delta_n + i\,\ImE_n$ with $\delta_n, \ImE_n > 0$ and
$\ImE_n/\log n \to \tfrac{1}{4\pi}$ (free fit $0.079577412736$) with intercept
$q = 0.1004676$. This does not exclude additional zeros.
\end{numericalobservation}
```

### 3.5. `thm:riccati`(ii) — z jawnym Tonellim i skróconą indukcją

```latex
\item For every integer $k \ge 1$, the $k$-founder Borel--Tanner total progeny $N_k$
  ($\Prob(N_k = n) = \frac{k}{n}\frac{n^{n-k}e^{-n}}{(n-k)!}$, $n\ge k$) has rational
  negative integer moments $\E[N_k^{-m}] \in \Q$ for all $m \ge 1$.
\end{enumerate}
\end{theorem}

\begin{proof}
(i) (unchanged)
(ii) By Lagrange inversion, $T(x) := -W_0(-x) = \sum_{m\ge1}\frac{m^{m-1}}{m!}x^m$
satisfies $T(x)^k = \sum_{n\ge k}\frac{k}{n}\frac{n^{n-k}}{(n-k)!}x^n$, so
$\E[z^{N_k}] = T(e^{-1}z)^k$ and $\E[e^{-tN_k}] = T(e^{-1-t})^k$. Since $N_k \ge k \ge 1$
and the integrand below is nonnegative, Tonelli's theorem gives, for $m \ge 1$,
\[
  \E[N_k^{-m}] = \E\Bigl[\frac{1}{(m-1)!}\int_0^\infty t^{m-1}e^{-tN_k}\dd t\Bigr]
  = \frac{1}{(m-1)!}\int_0^\infty t^{m-1}\,\E[e^{-tN_k}]\dd t
  = I^m[T^k](e^{-1}),
\]
where $I^m[f](x) := \frac{1}{(m-1)!}\int_0^x f(t)\bigl(\log\frac{x}{t}\bigr)^{m-1}\frac{\dd t}{t}$
(after the substitution $u = e^{-1-t}$). The tree substitution $u = Te^{-T}$,
$\dd u/u = \frac{1-T}{T}\dd T$, maps $T\Q[T]$ into itself and gives
$I[T^k](x) = \int_0^{T(x)}T^{k-1}(1-T)\dd T$; since $I$ is linear and
$I[T^{k+1}] - I[T^k] = -\int_0^{T(x)}T^{k}\dd T$, induction on $m$ gives
$I^m[T^k](x) = R_m(T(x))$ with $R_m \in T\Q[T]$. Evaluating at $x = e^{-1}$,
where $T(e^{-1}) = 1$, gives $\E[N_k^{-m}] = R_m(1) \in \Q$.
\end{proof}
```

### 3.6. `thm:g-positive` — koniec dowodu bez potrójnego powtórzenia

```latex
The consequences: $\int_0^\infty g(x)\dd x = -6[H'(x)]_0^\infty = 6(\tfrac23-\tfrac12) = 1$,
so $g$ is a probability density. Integration by parts, with boundary terms vanishing
because $H'(0) = \tfrac23$ and $e^{-sx}H'(x) \to 0$ as $x \to \infty$ (here $H'(\infty) = \tfrac12$,
Theorem~\ref{thm:triple}(ii)), gives
\[
  1 - \theta_s = s\int_0^\infty e^{-sx}H'(x)\dd x = \tfrac23 + \int_0^\infty e^{-sx}H''(x)\dd x
  = \tfrac23 - \tfrac16\int_0^\infty e^{-sx}g(x)\dd x,
\]
hence $\mathcal{L}[g](s) = 6(\theta_s-\tfrac13)$ for $s>0$. Since $g \ge 0$,
$\theta_s - \tfrac13$ is completely monotone by Bernstein's theorem.
```

### 3.7. `eq:choi-asym` — rozwinięcie tylko w zakresie udowodnionym

```latex
Choi \cite{Choi1994} proved $m_{\Gamma,n} = n + \tfrac23 + O(n^{-1})$ and gave the first
four terms; through $n^{-3}$,
\begin{equation}\label{eq:choi-asym}
  m_{\Gamma,n} = n + \frac{2}{3} + \frac{8}{405\,n} - \frac{64}{5103\,n^2}
  + \frac{2944}{492075\,n^3} + O(n^{-4}).
\end{equation}
The coefficient of $n^{-4}$ obtained by continuing the recursion for $c_k(\eta)$
(DLMF \cite[Eq.~(8.12.9)--(8.12.14)]{DLMF}) is recorded in Observation~\ref{obs:choi-n4};
no remainder bound is proved for it.
```

(wartość $-\frac{20182528}{15345358875}$ przeniesiona do Observation.)

### 3.8. `thm:pf3-strict`(ii) i `rem:rho-not-PFinf` — dowód komputerowy z jawną hipotezą certyfikatu

```latex
\begin{theorem}[$\varrho$ is strictly $\mathrm{PF}_3$ but not $\mathrm{PF}_4$;
  computer-assisted]\label{thm:pf3-strict}
\begin{enumerate}[label=(\roman*)]
\item (unchanged)
\item Assume Certificate~\ref{hyp:pf3-cert}. Then $\varrho$ is strictly $\mathrm{PF}_3$,
  \begin{equation}\label{eq:pf3-global}
    \det\bigl[\varrho(p_i - q_j)\bigr]_{i,j\le3} > 0
    \qquad (p_1<p_2<p_3,\ q_1<q_2<q_3),
  \end{equation}
  and not $\mathrm{PF}_4$: the $4\times4$ minor with $p_i = -12 + i/4$, $q_j = j/4$
  lies in $[-5.79\cdot10^{-7}, -5.78\cdot10^{-7}]$.
\end{enumerate}
\end{theorem}

\begin{hypothesis}[Certificate]\label{hyp:pf3-cert}
The script \texttt{numerics/ch3\_pf3\_certificate.py} (archived, with SHA-1 checksum
in the bibliography) verifies in exact rational arithmetic and in interval arithmetic:
(a) the coefficients $c_k$ of $N(w) = w^9(\tfrac1{72} + \tfrac{13}{360}w + \cdots)$ of degrees
$9$ to $60$ are positive and $|c_k| \le \beta_k := 15k^2 - \tfrac{277}{2}k + \tfrac{1263}{4}$
for $10 \le k \le 60$; (b) the majorant $\sum_{k\ge61}\beta_k 2^{-(k-9)} < 2.4\cdot10^{-11}$
is derived termwise from $t \le T = \frac{w^2}{2(1-w)}$; (c) $N(w) \ge 1.5\cdot10^{-8}$
on $[\tfrac12, \tfrac{99}{100}]$ (3101 bisected subintervals, 40 digits); (d) the interval
evaluation of the $4\times4$ minor in (ii).
\end{hypothesis}
```

Recenzent zaznacza: w obecnym tekście punkt (a) jest *sprawdzany* tylko do $k=60$, a majorant dla $k \ge 61$ jest wyprowadzany z $t \le T$ — to trzeba rozdzielić tak jak wyżej, i podać wyprowadzenie $\beta_k$ (wyprowadzenie z $T^m = w^{2m}(2(1-w))^{-m}$ jest krótkie i powinno być w druku, nie w skrypcie).

```latex
\begin{remark}[$\varrho$ is not $\mathrm{PF}_\infty$; conditional]\label{rem:rho-not-PFinf}
Granting Theorem~\ref{thm:bohr-zeros} (hence the certified zero bracket of
Proposition~\ref{prop:Flambda-zero} and Theorem~\ref{thm:E-nonvanishing}),
$\varrho \notin \mathrm{PF}_\infty$. [proof unchanged]
\end{remark}
```

---

## Werdykt

Praca jest **matematycznie rzetelna w jądrze** (tożsamości `eq:closure-P`, `eq:theta-s`, tw. `thm:g-positive`, `thm:pf3`(i), `thm:pf3-strict`(i), `thm:master-DF`, `thm:triple`), ale w obecnej postaci **nie nadaje się do publikacji bez poprawek**, ponieważ:

1. co najmniej 27 miejsc wymaga uzupełnienia uzasadnień (Część 1);
2. numeryka jest wstawiona wewnątrz dowodów i treści twierdzeń (R1–R10), co jest nieakceptowalne w czasopiśmie matematycznym;
3. trzy wyniki są warunkowe, a nie są tak nazwane (`prop:Flambda-zero`, `thm:psia-residue` w odwołaniach, `rem:rho-not-PFinf`);
4. `prop:yo-constants` ma tytuł „proof sketched" i niesprawdzone stałe $N_0$, $c$ — to nie jest twierdzenie, tylko szkic;
5. `eq:choi-asym` podaje wyraz $n^{-4}$ z niedowiedzionym $O(n^{-5})$.

Po wprowadzeniu Części 3 (lub równoważnych zmian) praca traci ok. 15% objętości, a zyskuje spójny status wszystkich twierdzeń.

---

## Status napraw (wprowadzone w źródłach)

Wprowadzone w `ch1_master.tex`, `ch2_zst.tex`, `ch3_prob.tex`, `main.tex`; kompilacja `tectonic main.tex` czysta (brak błędów, brak niezdefiniowanych i zdublowanych odwołań).

**Naprawione:**
- poz. 11 / R1 (`thm:bernstein`): usunięto „(checked numerically at …)", tożsamość uzasadniona przez twierdzenie o identyczności.
- poz. 17, 18 / R17, R18 (koniec `thm:g-positive`): jedna formuła zamiast trzech, jawny wyraz brzegowy z uzasadnieniem zaniku.
- poz. 25 (`thm:riccati`(ii)): jawne odwołanie do twierdzenia Tonellego; usunięto R12.
- poz. 15 (`thm:zst-J`): uzupełniony krok z twierdzeniem o identyczności dla funkcji meromorficznych.
- poz. 26, 27, 28 / R7, R20, R22, R23 (`thm:yo-zeros`, `prop:yo-constants`): heurystyka erfc–Stokes przeniesiona do osobnej uwagi `rem:erfc-stokes` opisanej jako heurystyka; usunięto „granting", zdanie o $n<N_0$ w treści propozycji i przypis w dowodzie (i); doprecyzowano, że $N_0$ zależy od stałej w reszcie DLMF 8.12.8.
- poz. 34 / R16, R21 (`eq:choi-asym`): wzór obcięty do $n^{-3}$ z $O(n^{-4})$; współczynnik $n^{-4}$ podany jako nieudowodniony, poza wzorem.
- poz. 35, 36 / R8, R9, R10 (`obs:pf3-Q`): usunięto nieaktualne zdanie o „other means", „test" gaussowski i część (c); tytuł obserwacji zmieniony.
- poz. 32 (`thm:pf3-strict`(i)): uzupełnione uzasadnienie ścisłości.
- poz. 33 (`thm:pf3-strict`(ii)): doprecyzowano, że majorant obowiązuje dla wszystkich $k\ge10$, a sprawdzenie skryptu do $k\le60$ jest tylko kontrolą.
- poz. 37 / R13 (`rem:rho-not-PFinf`): tytuł i pierwsze zdanie oznaczają wynik jako warunkowy (przy założeniu `thm:bohr-zeros`); usunięto ostatnie zdanie.
- R4 (`rem:Yo-bose-alt`): uwaga historyczna usunięta.
- R14 (Delimitation): usunięto ostatnie zdanie.
- R5 (`obs:g-positive`): obserwacja usunięta (redundantna wobec `thm:g-positive`); zaktualizowano odwołanie w `main.tex`.
- poz. 5 (`rem:Y-int-Yo`): dodano jawne zdanie, że `eq:Yo-refix` jest tożsamością nieudowodnioną w pracy.

**Wycofane z recenzji (były fałszywe):**
- poz. 14 i 39: `thm:master-DF` ma założenie $\sum_k|c_k|/k<\infty$ w treści i uzasadnia zbieżność bezwzględną całki podwójnej.

**Nienaprawione — wymagają rzeczywistych dowodów, których nie można dodać redakcyjnie** (zostają jako otwarte luki do uzupełnienia przez autora): poz. 1–4, 6–10, 12, 13, 16, 19–21, 29, 31, 33(b)(c), 36, 38. Są to m.in. deformacje konturów (`thm:saddle-ye`, `thm:k-tail`), hipotezy lematu Watsona (`cor:saddle-geinv`, `prop:dj-moments`), granice w `lem:cut-sum`, łuki w `thm:triple`, certyfikat arytmetyki przedziałowej w `thm:pf3-strict`(ii) oraz niecertyfikowany nawias $\sigma_0$ w `prop:Flambda-zero`.

---

## Audyt uczciwości (czy gdziekolwiek twierdzimy, że coś jest dowiedzione, gdy nie jest?)

Zasada przyjęta w pracy: **wyrok „proved"/„theorem" tylko wtedy, gdy dowód jest w tekście; wyniki zależne od obliczeń — z etykietą „certificate"; wyniki numeryczne — w „Numerical Observation"; wyniki zależne od niesprawdzonych założeń — „conditional".** Sprawdzenie pod kątem tej zasady:

**Niespójności znalezione i naprawione:**
1. `prop:Flambda-zero` ($\sigma_0$): dowód mówił, że certyfikat nie jest w repo i ocena $F_{\mathrm L}(1)$ nie jest certyfikowana, ale treść propozycji twierdziła „existence and simplicity inside the bracket are certified". Naprawione: treść mówi teraz wprost, że nawias i prostota zera opierają się na zewnętrznym certyfikacie nieobecnym w repo, więc wynik jest warunkowy.
2. `thm:bohr-zeros` i `thm:Theta-exact`: tytuły bez zastrzeżenia, a dowody korzystają z $\sigma_0$. Dodano „conditional on the certificate of Proposition prop:Flambda-zero" w tytułach i w uwadze L713.
3. `main.tex`: $\Theta_*=\sigma_0$ i zera Bohra były w kategorii „Theorems"; przeniesione do „Conditional" (L134, L157).
4. `rem:rho-not-PFinf` (rozdz. 3): oznaczony jako warunkowy (przy założeniu `thm:bohr-zeros`).
5. `thm:bernstein`: numeryka w dowodzie usunięta; uzasadnienie przez Bernsteina + Tonelli + tw. o identyczności + Plemelj.

**Uczciwe z natury (bez zmian):** `thm:psia-residue` („conditional" w tytule i w `main.tex`), `thm:E-nonvanishing` (wprost: udowodnione dla $|t|\ge3$, warunkowe na $|t|\le3$), `thm:gap-counts` / `rem:realzeros-status` (certyfikowane dla $n\ge5$, numeryczne dla $n\le4$), `prop:yo-constants` („proof sketched"), `obs:yo-ladder` i `obs:pf3-Q` (obserwacje), `rem:Y-int-Yo` (`eq:Yo-refix` jawnie „numerically verified identity", teraz także „unproved identity of this paper").

**Twierdzenia z dowodami komputerowymi — skrypty istnieją w repo** (`numerics/ch3_pf3_certificate.py`, `ch2_remainder_cert.py`, `ch2_solenoid_certificate.py`, `ch2_R_floor_interval.py`), więc słowo „certified" jest poparte istnieniem certyfikatu. Zastrzeżenie recenzenta: skryptów **nie uruchamiałem**; ich poprawność jest poza zakresem tej recenzji.

**Pozostają dwiedelikatne kwestie, wymagające decyzji autora:**
- `thm:pf3-strict`: tytuł nie zaznacza, że dowód (ii) jest wspomagany komputerowo. Propozycja: dodać „; computer-assisted".
- `thm:median-density`: zakłada ciągłość $g$ na $(0,\infty)$, co wynika z analityczności $H=G_o^{-1}$, ale nie jest wprost powiedziane.

**Błędy wprowadzone przeze mnie w trakcie dzisiejszej redakcji (wykryte i naprawione w tym audycie):** fałszywe uzasadnienie tożsamości Bernsteina przez „zgodność dla $x<0$" (całka rozbieża dla $x<0$) — zastąpione poprawnym argumentem; zgubiony nawias w `obs:pf3-Q`(b).

## Status napraw — druga tura (subagenci, po przeczytaniu każdego dowodu)

### Wycofane jako fałszywe trafienia (dowody były już kompletne)
| Poz. | Miejsce | Uzasadnienie |
|---|---|---|
| 4 | `cor:saddle-measure` | przypadki brzegowe $a=-\tfrac12$, $a=1$ są opracowane |
| 6 | `thm:saddle-param`, `rem:saddle-masterinv` | brak całki; czysta kompozycja odwrotności |
| 9 | `thm:Cnbose` | $\theta(y)<\pi/4$ udowodnione na całym zakresie |
| 16 | `thm:zst-J`(iii) | świadome ograniczenie tezy, nie luka |
| 17 | `cor:diff-unpacked` | Fubini uzasadniony jawnym majorantem |
| 18 | `thm:triple` | łuki: $O(R^{1-m})$ dla $m\ge2$, $-2\pi i$ dla $m=1$ — jest w dowodzie i jest użyte poprawnie |
| 19 | `lem:cut-sum`(a) | argument z $g(\beta)$ przeprowadzony w całości |
| 39 | `thm:master-DF` | założenie w treści |
| 10 | `prop:Yo-bose-ILT`(d) | zarzut dotyczył usuniętej wersji; zamiana w kroku (c) ma majorant (dopisano Tonelli) |

### Naprawione przez subagentów
- `thm:k-tail` krok 3: opis konturu jako „dodatnio zorientowanego" był **błędny** (jest ujemnie zorientowany); znak wyniku mimo to poprawny — wyprowadzenie wstawione; próg $R\ge2\sigma$. Krok 5: jawny majorant dla czterech wyrazów.
- `lem:cut-sum`(c)/(d): jawne oszacowanie Cauchy'ego; poprawione **zamienione miejscami** zdanie o wstawianiu wyrażeń do całek (wzór był dobry, opis nie).
- `prop:dj-moments`: weryfikacja założeń lematu Watsona; poprawiony błąd: $\widehat K$ nie jest całkowita, tylko holomorficzna na $\Im t>-2\pi$.
- `rem:saddle-branches`: asymptotyka DLMF 4.13.10 stosowana we właściwym reżimie ($x\to-\infty$, nie $x\to0^-$).
- `thm:bose-uncrossed`: jawny majorant jednostajny w $\delta$ (wymaga $\delta<\Re s/2$).
- `thm:branch-parity`: argument „na sąsiednich arkuszach" zastąpiony sklejeniem gałęzi przez tw. Morery; cyrkularność zarzutu okazała się fałszywa (`thm:dj-asym` nie zależy od tego twierdzenia).
- `prop:k-alpha`(a): jawny majorant i M-test Weierstrassa dla pochodnych.
- `thm:pf3-strict`: skrypt `numerics/ch3_pf3_certificate.py` **uruchomiony i zaliczony**; wszystkie liczby pracy zgodne; tytuł: „the proof of (ii) is computer-assisted"; dopisane wyprowadzenie $\beta_k$.
- `thm:median-density`: ciągłość $g=-6H''$ z analityczności $H=q\circ\X$ (tw. o odwrotnej funkcji).
- `prop:yo-constants`: poprawiony błąd — zero modelu $e^{2\pi is}+iB/\sqrt n$ jest w $s_n^0-B/(2\pi\sqrt n)$, nie w $s_n^0$; jawne $N_0$ pozostaje otwarte (potrzebne stałej w reszcie DLMF 8.12.8).
- `prop:Flambda-zero`: **certyfikat przedziałowy wykonany** — `numerics/ch2_sigma0_cert.py` (+ `.txt`), mpmath `iv`, 50 cyfr; wszystkie nawiasy pracy potwierdzone i węższe ($F_{\mathrm L}(1)\in[-0.0500693982989,\,-0.0500693982978]$). `thm:bohr-zeros` i `thm:Theta-exact` wróciły z „conditional" do „certificates".
- `thm:E-nonvanishing`: oszacowanie między węzłami przez $|E'|\le30$ dopisane; pełna certyfikacja hipotezy (H) dla $|t|\le3$ nadal otwarta.
- `app_tables`: podpis mówi wprost, że $\den P_m=1$ nie jest udowodnione.
- `supplementary/padic/ch4_padic.tex`: $\mathsf c_4$ wpisane jawnie jako nieudowodniony następny wyraz.

### Nadal otwarte (wymagają nowej matematyki)
- `eq:Yo-refix` — rotacja konturu rozbiega na łuku łączącym; oznaczone jako nieudowodniona tożsamość.
- `prop:yo-constants` — jawne $N_0$.
- `thm:E-nonvanishing` — certyfikat (H) na $|t|\le3$ **wykonany** (`numerics/ch2_E_nonvanishing_cert.py`, Arb) — pozycja zamknięta.
- `thm:branch-parity` — flaga co do lokalizacji osobliwości wycofana; poprawiona ścieżka w zdaniu o promieniu (szczegóły niżej).

### `thm:branch-parity` — flaga WYCOFANA (fałszywy alarm po stronie recenzenta)
Pierwotna flaga głosiła, że dowód przypisuje pierwiastek kwadratowy w $z=2\pi i$ „niewłaściwej połówce". Po ponownym zbadaniu **zdanie w dowodzie jest poprawne**. Źródło błędu recenzenta: numeryka z formą zamkniętą używała mpmathowskiej gałęzi $W_{-1}$ na dolnym brzegu cięcia, a mpmath zwraca tam gałąź daleką ($\to W_{-2}(-1/e)$), a nie kontynuację $W_{-1}|_{(-1/e,0)}$. Kontynuacja tej gałęzi wokół punktu $-1/e$ od dołu daje $\widetilde W(x-i0)=-1+i|p|+\tfrac13|p|^2+\dots\to-1$, czyli dokładnie $W_0(x+i0)$ — tożsamość klejenia z dowodu jest prawdziwa. W efekcie przy $z\to2\pi i$ od wnętrza koła: $F_+=1+W_0\sim\sqrt{2(z-2\pi i)}$, $F_-=1+\widetilde W\sim-\sqrt{2(z-2\pi i)}$, więc pierwiastek kwadratowy siedzi **wyłącznie w części nieparzystej** $\X=(F_+-F_-)/2$, a część parzysta $(F_++F_-)/2=O(z-2\pi i)$ jest analityczna ($W_0+\widetilde W+2=-\tfrac23p^2+O(p^4)$; numerycznie $|F_++F_-|/|z-z_0|\to4/3$). 
Asymptotyka współczynników (dokładna, racjonalna, do $n=160$) jest z tym w pełni zgodna: w szeregu $\X$ wyrazy z $2\pi i$ i $-2\pi i$ znoszą się w rzędzie $k^{-3/2}$ dla **parzystych** $k$ (zostaje $k^{-5/2}$), a dla nieparzystych $k$ rząd $k^{-3/2}$ jest obecny; w szeregu $G_{\mathrm o}^{-1}$ rząd $k^{-3/2}$ jest obecny dla wszystkich $k$. Pierwotny test sprawdzał tylko parzyste $k$, stąd błędny wniosek. Obie połówki mają promień dokładnie $2\pi$ — teza twierdzenia potwierdzona.
Jedyna realna wada to redakcyjna: ścieżka „along $v=t\sqrt{2\pi}(1+i)$" leży na osi urojonej $v$, czyli na cięciu, gdzie $F_+$ nie jest określona (jedynie wartości brzegowe). Zdanie poprawiono na „as $z\to2\pi i$ from inside the disc".

## Status napraw — trzecia tura (pozycje badawcze i certyfikaty)

| Poz. | Wynik |
|---|---|
| `thm:E-nonvanishing` | **Certyfikowane** — `numerics/ch2_E_nonvanishing_cert.py` (+`.txt`), Arb/python-flint 0.9.0, 100 bitów: $\|E(\tfrac14+it_k)\|\ge0.2476\ge0.24$ we wszystkich 601 węzłach. Twierdzenie bezwarunkowe dla wszystkich $t$; nieaktualne wzmianki o „(H)" poprawione (`ch2_zst.tex` L646, L1177; `OPEN_PROBLEMS.md` problem 4(b)). |
| `prop:yo-constants` | **Otwarte** — jawne $N_0$ wymaga stałej w reszcie rozwinięcia Temme'a (DLMF 8.12.8), której nie da się uzyskać bez rotacji konturu (ta sama klasa luki co `eq:Yo-refix`). Etykieta „Sketch" zostaje. |
| `eq:Yo-refix` | **Otwarte** — cztery próby agentów; rotacja konturu rozbiega na łuku łączącym. Zostaje jako jawnie nieudowodniona tożsamość. |
| `thm:branch-parity` | Teza potwierdzona dokładnie (promień $2\pi$ dla obu połówek). Pierwotna flaga co do lokalizacji pierwiastka kwadratowego **wycofana** — dowód był poprawny, błąd był w numeryce recenzenta (zła gałąź $W$ w mpmath na dolnym brzegu cięcia). Jedyna zmiana: ścieżka „along $v=t\sqrt{2\pi}(1+i)$" (na cięciu, poza dziedziną $F_+$) zastąpiona przez „as $z\to2\pi i$ from inside the disc". |
| `supplementary/scaled` | Punkt 6 programu wykonany jako **obserwacja numeryczna** (nie dowód): `numerics/scaled_family.py` (+`.txt`), sekcja „Numerical observations" w notatce. $F_{\mathrm L,\alpha}(1)<0$ na całej siadce $\alpha\in[0.05,4]$. |

## Status napraw — czwarta tura (pełny rejestr poz. 1–39 po ponownym sprawdzeniu w źródłach)

**Naprawione w źródłach (28):** 1, 2, 3, 5, 7, 8, 11, 12, 13, 15, 20, 21, 22, 23, 24, 25, 26, 27, 29, 30, 31, 32, 33, 34, 35, 36, 37, 38 (poz. 26–31 i 38 w tej turze; szczegóły powyżej).
**Wycofane jako fałszywe (10):** 4, 6, 9, 10, 14, 16, 17, 18, 19, 39.
**Otwarte matematycznie (1):** 28 (`prop:yo-constants`) — jawne $N_0$ wymaga stałej w reszcie DLMF 8.12.8; propozycja przepisana na wynik **warunkowy** z jawnym założeniem (R). Do tego `eq:Yo-refix` (poz. 5) pozostaje jawnie nieudowodnioną tożsamością; sprawdzone grepem we wszystkich 24 plikach `.tex`, że żaden dowód twierdzenia od niej nie zależy.

**Nowe ustalenia w tej turze:**
- poz. 30: algebra w `thm:g-positive` uzupełniona (4 linie; $H=(\tau-\varepsilon)/2$, $x=\tau-\log(1+\tau)$, $\tau'=(1+\tau)/\tau$, $\varepsilon'=(1-\varepsilon)/\varepsilon$; tożsamość potwierdzona symbolicznie w sympy).
- poz. 31: $\tau(x),\varepsilon(x)$ z `eq:eps-tau` (inne niż w `thm:g-positive`!): udowodnione $x<\tau\le2x+2$, $\tau=x+\log x+O(1/x)$, $1-\varepsilon\sim e^{-x-1}$.
- **Błąd wprowadzony przez recenzenta w drugiej turze i wykryty teraz:** w kroku Rouchégo `prop:yo-constants` zdanie „$e^{2\pi i s_n^0}=-i(B/\sqrt n)e^{iB/\sqrt n}$, the model vanishes exactly at $s_n^0-B/(2\pi\sqrt n)$" było fałszywe. Dokładnie $e^{2\pi i s_n^0}=-iB/\sqrt n$, więc model $e^{2\pi i s}+iB/\sqrt n$ znika **w samym środku** $s_n^0$, a jego dolne oszacowanie na okręgu to po prostu $cB/\sqrt n$. Zweryfikowane ręcznie i w mpmath (residuum $10^{-30}$; model w $s_n^0-B/(2\pi\sqrt n)$ równy $-2{,}8\cdot10^{-3}\neq0$ dla $n=100$). Poprawione; wniosek (jedno proste zero w dysku) bez zmian.
- `thm:median-density`: $\G'>0$ jest w pracy tylko *stwierdzone* (`def:master-action`, `thm:branch-parity`), nie udowodnione; dopisano elementarny powód ($\tanh p<p$, $\sinh 2p>2p$).

## Status napraw — piąta tura (próby dowodu czterech ostatnich pozycji otwartych)

| Pozycja | Wynik |
|---|---|
| $\G'(p)>0$ na $(0,\infty)$, bijekcja $\G\colon(0,\infty)\to(0,\infty)$, monotoniczność $\G(iy)$ | **Udowodnione** — nowy lemat `lem:master-monotone` w `ch1_master.tex` (za `def:master-action`). $\G'=q/p+q'$, oba liczniki $p\cosh p-\sinh p=\sum\frac{2n}{(2n+1)!}p^{2n+1}$ i $\sinh p\cosh p-p=\sum\frac{2^{2n}}{(2n+1)!}p^{2n+1}$ o dodatnich współczynnikach; $\G(p)\sim p^2/2$ w $0$, $\G(p)=2p-\log p-1-\log2+o(1)$ w $\infty$; na osi urojonej $\frac{d}{dy}\G(iy)=-\frac{(y-\sin y\cos y)^2+\sin^4y}{y\sin^2y}<0$. Dowód zweryfikowany ręcznie (szeregi, znaki, wzór na oś urojoną zgodny ze zdaniem w `rem:saddle-branches`). |
| Zbieżność iloczynu kanonicznego $\Phi_{\mathrm W}$ (`thm:yo-zeros`(ii)) | **Udowodniona** — nowy lemat `lem:phiW-conv` w `ch3_prob.tex`. Jedyny вход: $s_n\in H_n\Rightarrow|s_n|>n\Rightarrow\sum|s_n|^{-2}\le\pi^2/6$; z $|\Log E(u)|\le|u|^2$, $|E(u)-1|\le|u|^2$ dla $|u|\le\tfrac12$ wynika zbieżność bezwzględna i lokalnie jednostajna, rząd $1$, $\Phi_{\mathrm W}(0)=1$, $\Phi_{\mathrm W}'(0)=-2$. Założenie „and that the product converges" usunięte z treści twierdzenia. Pozostaje tylko założenie o pełności zbioru zer. |
| Pełność zbioru zer $\{s_n,\bar s_n\}$ (`thm:yo-zeros`(ii)) | **Nieudowodniona** — rozłożona na: (C1) pasy $n\ge N_0$ = `prop:yo-constants` przy (R); (C2) skończenie wiele pasów $n<N_0$ (weryfikacja skończona, możliwa po jawnym $N_0$); (C3) brak zer dla $\Re s\ge-1$ (poza sektorem (R)). Literatura (DLMF 8.13: Tricomi, Kölbig, Temme 1995) nie obejmuje przypadku diagonalnego $Q(a,a-1)$, $a<0$. Numerycznie: liczba nawinięć = 1 na pas dla $n\le100$ (kontrole dla $n=100$, $1000$), 0 zer w $\Re s\ge-1$, $|\Im s|\le10^4$. |
| (R): jednostajna reszta $|D(a)+iBa^{-1/2}|\le K|a|^{-3/2}$ | **Nieudowodniona** — trzy próby agentów zakończone awarią (obcięcie odpowiedzi) przed zapisaniem jakiegokolwiek wyniku. Pozostaje jawnym założeniem `prop:yo-constants`. |
| `eq:Yo-refix` | **Nieudowodniona** — szósta próba agenta zakończona tą samą awarią, bez wyniku. Pozostaje jawnie oznaczona jako tożsamość nieudowodniona, od której żaden dowód twierdzenia nie zależy. |
