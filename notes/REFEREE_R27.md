# Referee audit R27 — audyt nowego materiału autora (2026-12-20)

Zakres: nowe, niezacommitowane dodatki autora od `8fe27c8` (czyste uzupełnienia, bez usunięć): `ch1_master.tex` (+260 linii: podejście spektralne, wersety jądrowe, `rem:kernel-exponent`), `ch2_zst.tex` (+1366 linii: sekcje 2.7 „Lambert index swaps", 2.9 „The Star Divisor Problem", 2.10 „Lindelöf Exponent, Moments on the Critical Line, and Universality", rozszerzenie sekcji 2.6 i tabela `tab:analogs`), `bibliography.tex` (+24), `main.tex` (wpis w introduction), `notes/OPEN_ITEMS.md` (pozycje 7 i 8). Audyt merytoryczny: każdy dowód przeczytany, każda liczba sprawdzona własnym obliczeniem.

**Status napraw: wszystkie pozycje z tabeli zostały zastosowane w drzewie roboczym (razem z nowym materiałem autora); patrz sekcja „Status napraw".**
Kompilacja bieżącego drzewa: czysta (171 stron, 0 błędów, 0 nieokreślonych odwołań, 0 „Float too large", 0 overfull >= 20 pt).

## Tabela priorytetów

| Nr | Priorytet | Miejsce | Problem | Naprawa |
|---|---|---|---|---|
| K1 | Krytyczny | Tw. 2.75(iv) `thm:divisor-star` | „absolutely convergent series" jest fałszywe: wyrazy rzędu $(j!)^2(2\pi)^{-2j}x^{-j}$ | punkt (iv) przeformułowany jako „Residue form (formal)", suma po parzystych $j$, dowód rozbieżności |
| K2 | Krytyczny | Prop. 2.77(iii) `prop:divisor-ladder` | „simple pole at $s=1-j$ for every integer $j\ge2$" fałszywe dla nieparzystych $j\ge3$ (zero $\zeta$ kasuje biegun $\zst$) | biegun tylko dla parzystych $j\ge2$; dopisek w dowodzie |
| K3 | Krytyczny | Prop. 2.78, `eq:divisor-T3` i dowód | błąd $O(x^{1/2}\log^3x)$ nieudowodniony (całka po boku pionowym wyceniona przez wartość integranda w $t=T$; zła cytowana nierówność; zepsuty odsyłacz; błąd znaku przy $\gamma_1^*$) | $O_\varepsilon(x^{1/2+\varepsilon})$ z pełnym dowodem |
| K4 | Krytyczny | dowód Tw. 2.75(ii),(iii) | kontur przy $\sigma_0=\varepsilon>0$ nie przekracza $s=0$, a reszta w $s=0$ jest użyta; linia $\sigma<0$ rozbieżna przy dostępnej ocenie | obcięty kontur Perrona przesunięty do $\sigma_1=-\delta$, $T=x$ |
| K5 | Istotny | Tw. 2.61(ii) `thm:Q-mellin` i dowód | $\F$ zamiast $\mathcal M_Q$ (2 miejsca); „pole of $\zeta$ cancelled by the zero of $\eta_*$" fałszywe | poprawione |
| R1 | Redakcyjny | dowód Tw. 2.57(ii) | zdanie bez sensu „the series $\sum n^{-s-v}(\log n)^{j}L$-terms converges absolutely" | $\sum_{n\ge1}n^{-s-v}(\log n)^{j}$ |
| R2 | Redakcyjny | dowód Lem. 2.60 `lem:L-spectral` | tw. Abela dla szeregu niezbieżnego absolutnie w $y=0$ | szereg przemienny, malejący, potem Abel |
| R3 | Redakcyjny | dowód Prop. 2.85(i) `prop:growth-lindelof-moments` | „absolutely convergent for $\ReE s>-J-1$" | $>-J$ |
| R4 | Redakcyjny | Rem. 1.41 `rem:kernel-exponent`, rozdz. 1 | „$w(n)=1/\gstar(n)$ plays the role that $1/\gstar(n)$ plays" | zapis bez kółka |
| R5 | Redakcyjny | Rem. 2.76 `rem:divisor-delta` | zagnieżdżony `\ref{thm:divisor-star}` (drukuje nazwę etykiety) | poprawiony odsyłacz |
| R6 | Redakcyjny | Tw. 2.61(ii), `tab:analogs` | overfull 30 pt (dwa sąsiednie `\dfrac`), tabela o 22,9 pt za wysoka | jeden ułamek; `\footnotesize` |
| R7 | Redakcyjny | sekcje 2.7, 2.9, 2.10 | przeciążenia symboli | patrz „Zmiany oznaczeń" |

## 1. Ustalenia krytyczne

**K1.** W oryginale Tw. 2.75(iv) mówiło: przesunięcie konturu przez wszystkie bieguny daje $S(x)=x\log x+c_*x+\frac{\log x}{24}+A+\sum_{j\ge2}\frac{d_j\zeta(1-j)}{1-j}x^{1-j}$ „with an absolutely convergent series". To jest fałsz: z Tw. `thm:dj-asym`, $|d_j|\asymp j!(2\pi)^{-j}$ z dokładnością do czynnika $j^{-1}$ (nieparzyste $j$) lub $j^{-2}$ (parzyste), oraz $|\zeta(1-j)|=|B_j|/j\asymp j!(2\pi)^{-j}$ dla parzystych $j$, więc wyrazy mają rząd $(j!)^2(2\pi)^{-2j}x^{-j}$ i nie dążą do zera dla żadnego $x$. Dowód (iv) wnosił zbieżność z $d_j=O((2\pi)^{-j}j!)$, co jest niewystarczające (potrzebny jest czynnik $j^{-j}$). Ponadto założenie „całki po bokach poziomych dążą do zera" nie może być spełnione z absolutnie zbieżnymi całkami: dla $-1\le\sigma<0$ mamy $|\zeta\zst(\sigma+it)|\asymp_\sigma|t|^{1-2\sigma}$ (równanie funkcjonalne $\zeta$ i `thm:zst-J` z $J=1$), więc $\int|\zeta\zst(\sigma+it)|\,\dd t/|t|=\infty$. Po poprawce (iv) jest jawnie „formalnym rozwinięciem asymptotycznym", suma biegnie tylko po parzystych $j\ge2$, pierwszy wyraz $\frac{x^{-1}}{3456}$ (sprawdzony: $d_2=1/288$, $\zeta(-1)=-1/12$), a punkt (v) mówi, że przesunięcia konturu nie udowodniono.

**K2.** Dla nieparzystych $j\ge3$ zachodzi $\zeta(1-j)=0$ ($B_j=0$), więc $\zeta\zst$ jest regularne w $s=1-j$ (biegun $\zst$ kasowany przez zero $\zeta$). Po poprawce: biegun prosty tylko dla parzystych $j\ge2$, z resztą $-d_jB_j/j\ne0$.

**K3.** Dowód `eq:divisor-T3` w oryginale: (a) używa \eqref{eq:divisor-product-bound} „applied thrice", czyli oceny $\zeta\zst$, nie $\zst^3$; (b) po boku pionowym $\sigma=\tfrac12$ całka $\int_1^T|\zst(\tfrac12+it)|^3\frac{\dd t}{t}$ zastąpiona przez wartość integranda w $t=T$ — poprawna ocena to $x^{1/2}T^{3/4}\log^3T$, a więc nic nie dowodzi; (c) odsyłacz `\ref{thm:psia}` był zepsuty (`\ref{thm:psia}`); (d) „$O(x^{7/8+\varepsilon})$" nie zgadzało się z własnym rachunkiem; (e) w rozwinięciu $\zst(1+u)^3$ wyraz $\frac{3(\gamma_0^{*2}+\gamma_1^{*})}{u}$ ma zły znak: przy konwencji $\zst(1+u)=\frac1u+\gamma_0^*-\gamma_1^*u+\dots$ (l. 1521 i 2514 w oryginale) szescian daje $3(\gamma_0^{*2}-\gamma_1^*)$, co jest zgodne z $P(L)$ (wyraz $-3\gamma_1^*$). Po poprawce: $T_3(x)=xP(L)+O_\varepsilon(x^{1/2+\varepsilon})$ z pełnym dowodem: obcięta formuła Perrona dla $\zst^3$ (wyrazy błędu $O(x^{1+\varepsilon}T^{-1}\log^2x+x^\varepsilon)$ przez $w^{*3}(n)\le d_3(n)$), ocena $|\zst(\sigma+it)|\ll_\eta|t|^{(1-\sigma)/2}\log|t|$ dla $\sigma\ge-1+\eta$ z `thm:zst-J` ($J=1$) i `eq:divisor-convexity`, kontur $\beta=-1+\eta$, $T=x^{1/2}$: boki poziome $O(x^{1/2+\varepsilon}\log^3x)$, bok pionowy $O(x^{1/2+\eta/4}\log^3x)$, reszty w $s=0$ ($O(\log^3x)$) i $s=-1$ ($O(\log^2x)$). Wykładnik $1/2$ można obniżyć do $1/3$ przy większym $J$; nie wprowadzałem tego do tekstu. Uwaga: główny wyraz $xP(L)$ w oryginale był poprawny (sprawdzony wywodem i rachunkiem reszty).

**K4.** W oryginale dowód (ii),(iii) przesuwał kontur do $\sigma_0=\varepsilon>0$ dla $k=1$ i liczył resztę w $s=0$. To jest niespójne: linia $\sigma=\varepsilon$ nie przekracza $s=0$, a dla linii $\sigma<0$ całka $\int|t|^{-1-\sigma}\log^2|t|\,\dd t$ rozbieżna. Po poprawce: dla $k=2$ kontur $\sigma_1=-\delta$ (całka zbieżna absolutnie, jak u autora), dla $k=1$ obcięty kontur Perrona wysokości $T$ przesunięty do $\sigma_1=-\delta$, z wyświetlonym elementarnym oszacowaniem $\bigl|\frac{1}{2\pi i}\int_{c-iT}^{c+iT}\frac{y^s}{s+a}\dd s-\mathbf 1_{y>1}y^{-a}\bigr|\ll y^c\min(1,\frac{1}{T|\log y|})$ (sprawdzonym także numerycznie) i wyceną błędu obcięcia $O(x^{1+\varepsilon}T^{-1}\log x+x^\varepsilon)$; przy $T=x$ wszystko jest $O_\varepsilon(x^\varepsilon)$. Same twierdzenia (ii),(iii) były poprawne: numerycznie $T_1(x)-\frac{x}{2}(\log x+b-\frac32)-(\frac{\log x}{24}+A-\frac1{24})$ równa się $0.0027$, $-0.0069$, $0.0035$, $-0.0013$ przy $x=10^3,10^4,10^5,10^6$ (obliczenie bezpośrednie, $w(n)=\sqrt{2\pi}\,n^{n-1/2}e^{-n}/\Gamma(n)$).

## 2. Ustalenia redakcyjne

- **R2.** W `lem:L-spectral` drugi szereg $G(y)$ nie jest zbieżny absolutnie przy $y=0$; jest jednak przemienny o malejących wyrazach ($w(m)m^{-1/2}$ maleje, bo $\gstar(m+1)/\gstar(m)=e(1+1/m)^{-m-1/2}>\sqrt{m/(m+1)}$), więc tw. Abela ma zastosowanie po uzupełnieniu tego argumentu.
- **R5.** W `rem:divisor-delta` odsyłacz `(Theorem~\ref{thm:divisor-star}(i))` drukowałby „Theorem thm:divisor-star(i)"; poprawione na `\ref{thm:divisor-star}(i)`.
- **R6.** Overfull 30,6 pt (w stanie autora) w Tw. 2.61(ii) pochodził z dwóch sąsiednich `\dfrac` bez punktu złamania; złączone w jeden ułamek (ten sam wzór). Tabela `tab:analogs` była o 22,9 pt za wysoka na stronę; zmienione `\small` na `\footnotesize`.

## 3. Zmiany oznaczeń (kolizje z istniejącymi symbolami)

Zasada: żadnych przeciążeń. Zmieniam tylko w nowym tekście, aby usunąć rzeczywiste kolizje; autor może cofnąć każdą z nich.

| Było | Jest | Miejsce | Kolizja |
|---|---|---|---|
| $M(v)$, $M^{(r)}$, $\Res M$ | $\mathcal M_{L}(v)$, $\mathcal M_{L}^{(r)}$ | Tw. 2.57 `thm:L-expansion` i następująca uwaga | $M(s)$ (l. 949) i funkcja Mertensa $M(x)$ (l. 1935) |
| $c_0,c_1,c_\rho,r_j,t_m$ | $c^{Q}_{0},c^{Q}_{1},c^{Q}_{\rho},r^{Q}_{j},t^{Q}_{m}$ | Tw. 2.61 `thm:Q-mellin`, `rem:Q-status`, `num:Q-values` | $c_0,c_1$ w sekcji 2.5 (l. 970, 1011) |
| jadro $Q(v)$, $\kappa$, $c_{1/2}$ | $\mathcal W(v)$, $\kappa_{\mathcal W}$, $c^{\mathcal W}_{1/2}$ | Tw. 2.81 `thm:divisor-mellin`, Conj. 2.82, `rem:divisor-mellin-status`, wiersz `tab:analogs`, `OPEN_ITEMS.md` l. 137 | Lambertowskie $Q(x)$ z Tw. 2.61, $\kappa_p,\kappa_q,\kappa(x)$ (l. 1036–1128), $c_{1/2}$ (l. 970/1011) |
| $Q(T)$ | $\mathcal V(T)$ | Prop. 2.85(iii), Rem. 2.86 `rem:growth-numerics` | Lambertowskie $Q$ |
| $\Delta(u)$ | $\Delta_{T_0}(u)$ | Lem. 2.84 `lem:growth-offdiagonal` i dowód Prop. 2.85(iii) | klasyczna reszta $\Delta(x)$ w tym rozdziale; $\Delta_0,\Delta_1$ (l. 2786–2793) |
| $\Delta(x)$, $\max|\Delta|$ | $\Delta_{\mathrm{cl}}(x)$, $\max|\Delta_{\mathrm{cl}}|$ | `rem:divisor-delta` … `rem:divisor-powers-numerics` | $\Delta(a)$ w sekcji Hurwitza |
| $\sigma_0$ (lokalne w dowodzie) | $\sigma_1$ | dowód Tw. 2.75 | $\sigma_0$ = zero $F_{\mathrm L}$ |
| $c_n$ (współczynniki $\zst/\zeta$) | $\mathfrak c_n$ | Prop. 2.87 `prop:growth-quotient` i dowód | $c_n$ = współczynniki $1/\zst$ (l. 35, 811, 1800) |

Nowe nazwy sprawdzone jako nieużywane we wszystkich plikach `.tex` przed zmianą. Etykiety (`thm:Q-mellin`, `eq:Q-mellin`, `eq:Q-rectangle`, `rem:Q-status`, `num:Q-values`, `conj:divisor-Q-asym`, `lem:growth-offdiagonal`) zachowane.

## 4. Sprawdzone liczby i twierdzenia (bez zarzutów)

Własne obliczenia (mpmath, 20–50 cyfr): $k^{(j)}(0)=-d_{j+1}$; $g(1/2)=3.4432183\cdot10^{-3}$; $\eta_*(1/2)=0.545972980102858$; $\eta_*(1)=0.62961030723563$; $c^{Q}_{0}=-0.1491498840903707$; $\gamma_0^*=0.446510774695811$; stałe z Conj. 2.82: $\kappa_{\mathcal W}=\gamma_0^*-\gamma-2\log2=-1.51699925132561$ i $c^{\mathcal W}_{1/2}=-\tfrac23\sqrt{\pi}\zeta(\tfrac12)=1.72560731521786$ (zgodne do wszystkich podanych cyfr); wartości $\sqrt2\,v\mathcal W(v)-\log(1/v)$ w $v=10^{-1},\dots,10^{-4}$: $-0.8283$, $-1.2833$, $-1.4411$, $-1.4927$ oraz $(\mathcal W(v)-(\log(1/v)+\kappa_{\mathcal W})/(\sqrt2\,v))\sqrt v$: $1.5400$, $1.6529$, $1.6983$, $1.7156$ (zgodne z `rem:divisor-mellin-status`); $R(1)=-0.1307048902$; $S_2=0.0074040219$; $2\gamma_0^*-1+S_2=-0.0995744286$; tabela $\Delta(a)$; trzy sumy `ex:hurst-sums` do 20 cyfr (0.9711136599477801187652, 0.488181754848011085919, 0.7296477073978956023421); reszty w $s=-1,-3$ oraz wartości w $s=-2,-4$ z `prop:divisor-ladder` (skrypt autora `ch2_prod_laurent.py` odtwarza je do podanych cyfr); reszta $c^{Q}_{\rho}$ przy pierwszym zerze z `num:Q-values` ($5.1365828737109086640\cdot10^{-12}+1.5813123610957603009\cdot10^{-12}i$, zgodna do wszystkich 21 cyfr), $c^{Q}_{0}$, $\eta_*(1/2)$, $\eta_*(1)$.

Bez zarzutu: promień $\sqrt{1+\pi^2}$ i punkt (iii) Tw. 2.57; reszta AFE (`eq:growth-afe-remainder`); Prop. 2.85 (i)–(iv) razem z Lem. 2.84; Prop. 2.87 (i)–(ii); `lem:eta-star-nonvanishing`; reszty w Tw. 2.75(ii)/(iii); `eq:defect-bound`; twierdzenia o jądrowej postaci (`thm:divisor-heat`, `thm:divisor-mellin`) z dowodami (niezależna kwadratura tożsamości Mellina z `rem:divisor-mellin-status` potwierdziła ją u mnie tylko do $10^{-6}$–$10^{-8}$ przy $s=2,3$ — ograniczenie mojego podziału całki, nie tekst; wartość $10^{-19}$ pochodzi z rachunku autora); równości (ii) w `prop:growth-lindelof-moments` (iii) i (iv).

Uwaga: $\eta_*(-2),\eta_*(-4),\eta_*(-6)\ne0$ używane w Tw. 2.61(ii) są sprawdzone tylko numerycznie; dowodu w tekście nie ma (nie jest to błąd, bo tekst sam mówi „numerically" — ale patrz propozycja P3).

## 5. Propozycje dla autora (odchudzenie) — WPROWADZONE w R28

*Status (2026-12-20): propozycje P1–P4 zostały wprowadzone w rundzie R28 (`notes/REFEREE_R28.md`); poniżej oryginalne brzmienie propozycji. P4 zrealizowano przez istniejącą nazwę $\rho_{W_0}$ zamiast nowej $\rho_{\mathrm{st}}$; `num:kernel` pozostał bez zmian (wszystkie liczby są nośne).*

- **P1.** `rem:muphi-numerics`, `rem:growth-numerics`, `rem:divisor-mellin-status`, `num:kernel` — długie opisy błędów numerycznych; część można przenieść do `numerics/` jako docstringi skryptów. Podwójne statusy: Tw. 2.75(iv)/(v) i `rem:Q-status` powtarzają to samo zdanie o statusie.
- **P2.** Sekcja 2.6 jest teraz bardzo długa; sugerowany podział (z R22): „Classical Representations of $\zeta$ and Their Analogs for $\zst$" jako osobna sekcja.
- **P3.** `conj:divisor-Q-asym` jest hipotezą; dopisek „numerically $\eta_*(-2m)\ne0$" w Tw. 2.61(ii) byłby uczciwszy.
- **P4.** Gęstość $\rho(t)$ (`prop:zst-G`) i zera $\rho$ $\zeta$ w tej samej sekcji — przeciążenie, ale w starym tekście; proponowane $\rho_{\mathrm{st}}(t)$, nie zmieniałem.

## 6. Status napraw

- Zastosowano: K1–K5, R1–R6, wszystkie zmiany oznaczeń z sekcji 3 oraz poprawka notacji w `notes/OPEN_ITEMS.md` l. 137 (`Q(v)`→`W(v)`, `k`→`kappa_W`, `c_{1/2}`→`c^W_{1/2}`; notacja zwykłym tekstem, jak w reszcie pliku).
- Nie zastosowano / nie zmieniano: treści notatek autora (`RESEARCH_PLAN_*.md`, `INVESTIGATION_L*.md`, `notes/reports/`) i skryptów w `numerics/` (nieśledzone); pliku `main.tex` nie zmieniałem (wpis w introduction nie wymagał poprawek).
- Sprawdzenia: `tectonic` czysto, `verify/run_core_checks.py` — wynik w `verify_r27.log` (patrz sekcja 7).
- Odstępstwa od zaproponowanych napraw: w K3 nie wprowadzałem wykładnika $1/3$ (wymaga większego $J$; nie jest potrzebny).

## 7. Wynik sprawdzeń rdzeniowych

`verify/run_core_checks.py` na drzewie po poprawkach: **283 PASS, 0 FAIL, „ALL CORE CHECKS PASSED"** (`C:/Users/marja/AppData/Local/Temp/opencode/verify_r27.log`, 2026-12-20 17:28–17:55).

