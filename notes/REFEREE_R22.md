# Referee audit R22 — pełny audyt monografii (2026-12-19)

Zakres: `main.tex`, `ch1_master.tex`, `ch2_zst.tex`, `ch3_prob.tex`, `ch4_padic.tex`, `app_tables.tex`, `bibliography.tex`.
Stan tekstu: HEAD `de8439d` oraz niezacommitowane zmiany autora (nowa Uwaga 1.31 `rem:binet`, sekcja E w `notes/OPEN_ITEMS.md`), zacommitowane później jako `a1fad30`.

**Status napraw: wszystkie pozycje z tabeli poniżej zostały zastosowane w kolejnym commicie po `a1fad30`; lista odstępstw od zaproponowanych napraw jest na końcu raportu (sekcja „Status napraw").**
Kompilacja bieżącego drzewa: czysta (128 stron, 0 błędów, 0 nieokreślonych odwołań, 0 overfull >= 20 pt).

Każde ustalenie sprawdziłem niezależnie w tekście, a liczby także własnym obliczeniem, chyba że zaznaczono inaczej.

## Tabela priorytetów

| Nr | Priorytet | Miejsce | Problem | Naprawa |
|---|---|---|---|---|
| K1 | Krytyczny (otwarty) | Uw. 1.31 `rem:binet`(ii), `ch1_master.tex` l. 844 | fałszywa tożsamość Bernoulliego w dowodzie | prawa strona: $(-1)^k B_{2k+2}/(2k+2)$ |
| K2 | Krytyczny (usunięty) | Uw. 1.32 `rem:prodlog-branch`, l. 847 | brak linii `\begin{remark}`; książka nie kompilowała się | linia przywrócona (commit `a1fad30`) |
| I1 | Istotny | Tw. 2.33 `thm:E-nonvanishing` | twierdzenie „dla każdego $t$", a $|t|\le3$ pod niesprawdzonym warunkiem (H) | rozdzielić część dowiedzioną od warunkowej |
| I2 | Istotny | Prop. 2.20 `prop:Flambda-zero`, l. 659 i 945 | certyfikat poza repozytorium; notatki redakcyjne w tekście książki | uczciwy opis statusu; notatki do `OPEN_ITEMS.md` |
| I3 | Istotny | Tw. 2.11 `thm:gap-counts` wobec Uw. 2.16 | dwa sprzeczne opisy statusu danych liczbowych | w twierdzeniu nazwać certyfikat przedziałowy |
| I4 | Istotny | Prop. 2.29 `prop:R-floor`, l. 845 | obliczenie przedziałowe $S_N$ bez skryptu w repozytorium | dodać skrypt albo zmienić sformułowanie |
| I5 | Istotny | Prop. 3.2 `prop:yo-constants` | dowód tylko zarysowany, $N_0$ niejawne | przeformułować dla $n\ge N_0$ |
| I6 | Istotny | Uw. 2.17 `rem:conjC` | „Interval arithmetic gives" bez skryptu w repozytorium | wyświetlić rachunek, dodać skrypt |
| I7 | Istotny | Uw. 2.24 `rem:Theta-sharp`, `eq:Theta-cert` | niecertyfikowane ograniczenie z 12 cyframi i wielokropkiem | $\Theta_*<1.0326343$ (numerical envelope) |
| I8 | Istotny | Obs. 4.8 `obs:four-families`, l. 181 | gęstość Nemesa dla $p\le10^4$ bez zarejestrowanego przebiegu | dodać zastrzeżenie lub przebieg |
| R1 | Redakcyjny | Lemat 2.14 `lem:remainder`, l. 525 | zbędny $A_2$ w mianowniku, „=" zamiast „$\le$" | poprawić linię |
| R2 | Redakcyjny | Tw. 2.19 `thm:psia`, l. 623 | „so that" przypisuje dolne ograniczenie niewłaściwemu faktowi | przeformułować |
| R3 | Redakcyjny | dowód Tw. 2.12, l. 577 | nie mówi, która część zależy od certyfikatu | dodać nawias |
| R4 | Redakcyjny | Przykład 2.57 `ex:analogs-values`, l. 1523 | nie mówi, skąd cyfry trzeciego składnika | odesłanie do postaci jawnej |
| R5 | Redakcyjny | Obs. 2.15 `obs:gap-census` | „two zeros" to więcej niż daje skan znaków | dopisać wzorzec znaków |
| R6 | Redakcyjny | dowód Tw. 1.36 `thm:master-DF`, l. 997 | majoranta $e^x$ nie dominuje; chybiony odsyłacz | $e^{x/2}$; dowód w miejscu |
| R7 | Redakcyjny | dowód Prop. 1.28 `prop:Yo-bose-ILT`, l. 726, 772 | brak uzasadnienia holomorficzności; „uniformly" bez podstawy; jeden akapit 2485 znaków | Morera; „in a closed sector"; rozbić |
| R8 | Redakcyjny | Uw. 1.27 `rem:chain-verdict`(iii), l. 671 | prawo ilorazów wyrazów nie zachodzi dla kolejnych wyrazów | prawo dwuskokowe |
| R9 | Redakcyjny | rozdz. 1, l. 612, 807 | $a_n$ użyte przed definicją (rozdz. 2, l. 23) | zdefiniować przy pierwszym użyciu |
| R10 | Redakcyjny | dowód Tw. 4.9 `thm:Om-bridge`, `ch4_padic.tex` l. 232 | waluacja o jeden za mała | $n-1-v_2(n)$ |
| R11 | Redakcyjny | Uw. 4.7 `rem:greedy-general`, l. 244 | z własnego założenia wychodzi inna wartość | $m+1$ |
| R12 | Redakcyjny | Obs. 4.8, l. 180 | mianownik 98 przy 97 liczbach pierwszych w zakresie | wyjaśnić albo poprawić |
| R13 | Redakcyjny | Prop. 4.16 `prop:palindromic`, l. 311 | odsyłacz do miejsca, gdzie $D_m$ i $E^{(\infty)}$ nie są zdefiniowane | poprawić odsyłacz |
| R14 | Redakcyjny | podpis `tab:odd`, `app_tables.tex` l. 70 | skrypt nie liczy kolumny $\den P_m$ | dodać sprawdzenie albo osłabić podpis |
| R15 | Redakcyjny | `bibliography.tex` | niecytowany wpis `Bohr1913`; kolejność alfabetyczna | usunąć lub zacytować; przebudować |
| R16 | Redakcyjny | etykiety `conj:bohr-zeros`, `conj:g-positive` | nazwy „conj" przy twierdzeniach | zmienić nazwy etykiet |
| R17 | Redakcyjny | cała książka | przeciążenia symboli | patrz sekcja 2 |

Numery linii w raporcie odnoszą się do stanu sprzed napraw (`a1fad30`).

## 1. Dowody

**K1 (krytyczny).** Uwaga 1.31 `rem:binet`, punkt (ii), `ch1_master.tex` linia 844 (nowa uwaga; zmiana niezacommitowana). Tekst używa tożsamości
$$2\int_0^{\infty}\frac{t^{2k+1}}{e^{2\pi t}-1}\,\mathrm dt = \frac{B_{2k+2}}{(2k+2)(2k+1)}.$$
Poprawna wartość to
$$2\int_0^{\infty}\frac{t^{2k+1}}{e^{2\pi t}-1}\,\mathrm dt = \frac{(-1)^k B_{2k+2}}{2k+2}.$$
Całka jest równa $2\Gamma(2k+2)\zeta(2k+2)/(2\pi)^{2k+2}$, a wzór na $\zeta(2n)$ daje powyższe.

| $k$ | całka | wzór w tekście | wzór poprawny |
|---|---|---|---|
| 0 | $1/12$ | $1/12$ | $1/12$ |
| 1 | $1/120$ | $-1/360$ | $1/120$ |
| 2 | $1/252$ | $1/1260$ | $1/252$ |

Liczba podana w tekście jest współczynnikiem przy $z^{-(2k+1)}$ w szeregu Stirlinga, czyli całką po pomnożeniu przez czynnik $(-1)^k/(2k+1)$ szeregu arcus tangens. Wniosek uwagi (znak reszty oraz nierówność $\log\gstar(x)>\frac1{12x}-\frac1{360x^3}+\frac1{1260x^5}-\frac1{1680x^7}$) jest poprawny; sprawdziłem go wywodem.

*Naprawa:* zastąpić prawą stronę wzorem poprawnym i dodać „together with the factor $\frac{(-1)^k}{2k+1}$ of the arctangent series, so that the coefficient of $z^{-(2k+1)}$ is $\frac{B_{2k+2}}{(2k+2)(2k+1)}$".

**K2 (krytyczny, już usunięty).** Przy wstawianiu Uwagi 1.31 zniknęła linia `\begin{remark}[ProductLog branch densities and the full-sector kernel]\label{rem:prodlog-branch}`. Wiersz `\end{remark}` w l. 893 był osierocony i kompilacja całej książki przerywała się błędem. Przywróciłem brakujący wiersz (obecnie l. 847); cztery odwołania do tej etykiety działają.

**I5 (istotny).** Propozycja 3.2 `prop:yo-constants`. Tytuł zapowiada „proof sketched", ale treść orzeka, że zera $s_n$ spełniają równanie (178). W zarysie dowodu próg $N_0$ nie jest jawny (l. 87), pasy $n<N_0$ mają być rozpatrzone osobno, a samo istnienie drabiny zer $s_n$ jest tylko treścią Obserwacji 3.3.

*Naprawa:* sformułować: „for all $n\ge N_0$ (not explicit) the strip contains exactly one zero with $\Im s>0$, and it satisfies (178); for $n<N_0$ this is verified numerically".

**R6.** Dowód Twierdzenia 1.36 `thm:master-DF`, l. 997. Iloczyn dwóch podanych tuż przedtem ograniczeń to $e^{3x/4}\cdot e^{-x/4}=e^{x/2}$, a dla $x<0$ jest $e^{x/2}>e^x$. Majoranta $\mathbf 1_{x\ge0}+e^x$ jest więc mniejsza od iloczynu, który ma dominować. Błąd jest niegroźny, bo $e^{x/2}$ też jest całkowalna. Odsyłacz „(proof of Theorem 1.39)" do ograniczenia $\ell(x)\le e^{3x/4}$ jest chybiony; w dowodzie Twierdzenia 1.39 takie ograniczenie nie występuje.

*Naprawa:* „$\le\mathbf 1_{x\ge0}+e^{x/2}$ (product of the two preceding bounds)", a ograniczenie $\ell(x)\le W_0(e^{x-1})\le e^{x-1}$ wyprowadzić w tym miejscu.

**R7.** Dowód Propozycji 1.28 `prop:Yo-bose-ILT`.
- Krok (a), l. 726: „extends continuously across $(-\infty,0)$, and is then holomorphic" — ciągłość przez prostą nie daje holomorficzności bez jednego zdania (twierdzenie Morery albo odbicie Schwarza). Dalej w dowodzie Morera jest przywołany poprawnie.
- Krok (d), l. 772: podane ograniczenie części $R/2\le t\le2R$ rośnie jak $\log(1/|\Re w|)$, więc nie daje jednostajnego $O(|w|^{-1})$ wobec $w$ blisko osi urojonej; słowo „uniformly" nie ma podstawy w tym rachunku.
- Ten sam krok (d) to jeden akapit o 2485 znakach, który miesza nowy dowód z „pierwszą wersją" i kończy się „a point not carried out here".

*Naprawa:* dodać zdanie o Morerze; „uniformly" zastąpić przez „in a closed sector off $i\mathbb R$" (to wszystko, co jest używane); z akapitu (d) zostawić nowy dowód, a „pierwszą wersję" przenieść do osobnej uwagi albo usunąć.

**Dowiedzione poprawnie (sprawdzone ręcznie i liczbowo):** wszystkie twierdzenia rozdziału 1 (`thm:bose-uncrossed`, `thm:C0-tetra`, `thm:Cnbose`, `thm:bilinear-B`, `thm:branch-parity`, `thm:bernstein`, `thm:master-DF`, `thm:hyperU-Ye`, `thm:hyperU-contour`) oraz `cor:DF-apps`; w rozdziale 3 dowody Twierdzeń 3.5 `conj:g-positive`, 3.9 `thm:pf3` i 3.7 `thm:median-density`; w rozdziale 4 dowody Twierdzenia 4.1 `thm:v3`, Propozycji 4.2 `prop:onset` i Przykładu 4.3 `ex:m2`.

## 2. Notacja i definicje

**R17.** Te same litery mają w książce po kilka znaczeń. Każde lokalne określenie jest zapowiedziane, więc żadne zdanie nie jest przez to fałszywe, ale tabela słownika w Aneksie i Wnioski mieszają te znaczenia na jednej stronie.

| Symbol | Znaczenia |
|---|---|
| $M$ | $M_k$ w dowodzie Tw. 1.36 (`ch1_master.tex` l. 988); momenty drzewa $M_m$ (`ch2_zst.tex` l. 173); $M(s)$ (`ch2_zst.tex` l. 949) |
| $J(z)$ | funkcja Bineta (Uw. 1.31, l. 831); całka z funkcją $\mathcal U$ (Tw. 1.39, l. 1068) — obie w rozdziale 1 |
| $a_n$ | $n^{n-1}e^{-n}/n!$ (`ch2_zst.tex` l. 23); $w_n/w_1$ w dowodzie Prop. 2.25 (`ch2_zst.tex` l. 807), gdzie l. 1400 używa $\widetilde w_n$ |
| $K$, $D$, $H$, $C$, $B$, $F$, $T$, $P$, $Q$, $E$ | po 2 do 6 znaczeń w rozdziałach 1, 2 i 4 |
| $\rho$, $\kappa$, $\Lambda$, $R$, $x_0$ | gęstości, zera, współrzędna solenoidu, liczba przeniesień, reszty, promień i świadek (`ch2_zst.tex` l. 512 oraz 1019) |
| $q$, $T$, $S$, $B$, $C$, $P$, $p$, $E$ | po kilka znaczeń w rozdziałach 3 i 4 |

*Naprawa:* (i) funkcje pomocnicze Uwagi 1.31 nazwać $J_{\mathrm B}$, $K_{\mathrm B}$; (ii) $M_k$ w dowodzie Tw. 1.36 nazwać $\mathcal M_k$, a $M(s)$ z l. 949 nazwać $\mathcal M_E(s)$; (iii) w dowodzie Prop. 2.25 pisać $\widetilde w_n$; (iv) $\kappa(\mathcal M)$ w rozdziale 4 nazwać $c_2(\mathcal M)$; (v) dodać krótką tabelę „Notation" po Wnioskach z symbolami globalnymi i zdaniem, że pozostałe litery są lokalne.

## 3. Obliczenia

**R1.** Dowód Lematu 2.14 `lem:remainder`, l. 525. Zapis „$2C(x)\eta(x)(2\pi)^{2-\nu} = \frac{4\pi\sqrt{x+1}}{(x+\frac12)(x-\frac12)A_2}$" ma zbędny czynnik $A_2$ w mianowniku. Ponadto obie tożsamości są nierównościami, a „=" na początku drugiej linii wyświetlenia powinno być „$\le$". Wynik końcowy jest mimo to poprawny.

*Naprawa:* „using $2C(x)\eta(x)(2\pi)^{2-\nu}A_2 \le b_{\mathrm{rem}}(x)$ and hence $2C(x)\eta(x)(2\pi)^{2-\nu} \le b_{\mathrm{rem}}(x)/A_2 = \frac{4\pi\sqrt{x+1}}{(x+\frac12)(x-\frac12)}$", oraz „=" na „$\le$".

**R10.** Dowód Twierdzenia 4.9 `thm:Om-bridge`, `ch4_padic.tex` l. 232. Waluacja współczynnika $2(1+\frac1{2n})\beta_n n!$ jest równa $n-1-v_2(n)$, nie $n-1-v_2(2n)=n-2-v_2(n)$. Wartość podana w tekście daje $0$ dla $n=4$ i $-1$ dla $n=1,2$, co przeczy temu samemu zdaniu („0 for $n=1,2$ and positive for $n\ge3$"). Wniosek nie jest dotknięty.

*Naprawa:* „$n-1-v_2(n)$".

**R11.** Uwaga 4.7 `rem:greedy-general`, l. 244. Zdanie podaje waluację sumanda greedy równą $1-v_2((m-1)!)$. Ponieważ $E(m)=(-1)^{m+1}(m-1)!\,2^m K_m$, jedyny minimalizer dawałby $v_2(E(m))=m+1$, czyli wartość poprawną, a nie $m+1-s_2(m-1)$.

*Naprawa:* zastąpić „$m+1-s_2(m-1)$" przez „$m+1$" i dopisać, że greedy daje akurat poprawną wartość, ale nie jest jedynym minimalizerem $c+\kappa$, więc to nie jest dowód.

## 4. Struktura i przejrzystość

**R3.** Dowód Twierdzenia 2.12 `thm:zst-realzeros`, l. 577. Zdanie „Item (ii) is the spacing law … established in the proof of Theorem 2.11" nie mówi, że pozycja (ii) z progiem $n\ge5$ zależy od certyfikowanych wartości stałych Lematu 2.14, a pozycja (i) nie.

*Naprawa:* dopisać nawias „(with the threshold $n\ge5$ resting on the interval enclosures of the three constants of Lemma 2.14; the counting law (i) does not)".

**R13.** Propozycja 4.16 `prop:palindromic`, l. 311. Odsyłacz „as in Proposition 4.15(i)" dla $D_m$ i $E^{(\infty)}(m)$ jest chybiony: Propozycja 4.15(i) definiuje $E^{(d)}(m)$ dla całkowitych $d\ge2$ i granicę współczynników, ale nie $E^{(\infty)}$ ani $D_m$.

**R14.** Podpis tabeli `tab:odd`, `app_tables.tex` l. 70: „All entries of this table … are verified in `verify/run_core_checks.py`". Skrypt nie oblicza kolumny $\den P_m$ (sprawdza tylko palindromiczność $P_m(d)$ dla $m\le4$, $d\in\{2,3,5\}$). Wartości są poprawne: $\den P_m=1$ dla $m\le7$.

*Naprawa:* dodać do skryptu sprawdzenie mianownika wielomianu interpolowanego $P_m(d)$ dla $m=2,\dots,6$, albo osłabić podpis.

**R9.** $a_n$ jest użyte w rozdziale 1 (l. 612, 807) przed definicją w rozdziale 2 (l. 23).

**R5.** Obserwacja 2.15 `obs:gap-census`: „the derivative being nonzero at each of them" i liczba „two zeros" wykraczają poza skan zmian znaku. Obserwacja jest poprawna (sześć zer i znaki między nimi potwierdzone).

## 5. Kontekst, oryginalność i zgodność deklaracji z dowiedzionymi wynikami

**I1.** Twierdzenie 2.33 `thm:E-nonvanishing`: „For every $t\in\mathbb R$, $E(\frac14+it)\ne0$", z dopiskiem w nawiasie, że dla $|t|\le3$ dowód jest pod warunkiem (H), którego certyfikat przedziałowy jest otwarty (pozycja A5 `notes/OPEN_ITEMS.md`). Streszczenie i Wnioski powtarzają pełne sformułowanie.

*Naprawa:* główne zdanie ograniczyć do $|t|\ge3$; część $|t|\le3$ wyrazić jako osobne stwierdzenie warunkowe.

**I2.** Propozycja 2.20 `prop:Flambda-zero`. Nawias dla $\sigma_0$ jest „certified by exact rational interval arithmetic", ale skrypt certyfikatu i jego log leżą „in a separate companion repository". W tekście książki są notatki redakcyjne „to be corrected by its author" (l. 659) i „left to its author" (l. 945), a nawias dla $F_{\mathrm L}(1)$ ma drugi status („not certified"). Matematyka jest poprawna: $\sigma_0=1{,}032619478355876$, $\zeta''(L)=57623{,}4<57632$, $r_0=1{,}0092\cdot10^{-7}$.

*Naprawa:* dodać poprawiony skrypt z logiem do `numerics/` i cytować go jak pozostałe; do tego czasu opisać status uczciwie („obtained by interval evaluation …, not reproduced in this repository"). Notatki o poprawkach przenieść do `notes/OPEN_ITEMS.md`. Status $F_{\mathrm L}(1)<0$ podać osobno: suma częściowa jest zmiennoprzecinkowa, ale ograniczenie ogona jest rygorystyczne, więc znak jest ustalony modulo błąd zaokrągleń sumy $10^5$ składników (poniżej $2\cdot10^{-10}$).

**I3.** Twierdzenie 2.11 `thm:gap-counts` opisuje dane liczbowe jako „Riemann-sum enclosures … evaluated at 80-digit working precision". Uwaga 2.16, do której odsyła, opisuje certyfikat przedziałowy `numerics/ch2_remainder_cert.py`, a starsze obliczenie wymienia jako uzupełniające. Czytelnik samego twierdzenia wziąłby Twierdzenie 2.11 (i 2.12) za wynik zmiennoprzecinkowy.

*Naprawa:* w twierdzeniu napisać: „(The proof uses three numerical constants $A_2$, $A_{2,\log}$, $C_{\log}$ of Lemma 2.14; they are enclosed in interval arithmetic with outward rounding by `numerics/ch2_remainder_cert.py`, with $A_2<0.0479$, $A_{2,\log}<0.0725$ and $C_{\log}<0.968$; see Remark 2.16. Everything else in the proof is analytic.)"

**I4.** Propozycja 2.29 `prop:R-floor`: „For $N=10^6$ the partial sum was evaluated in interval arithmetic". Żaden skrypt w `numerics/` ani w `verify/` tego obliczenia nie wykonuje. Wartość jest poprawna ($0{,}0069669381104$ w podanym przedziale, zgodna z tożsamością $\zeta(3/2)/12-\mathcal E_1(1/2)=\zeta(1/2)+\frac23\sqrt{2\pi}$).

*Naprawa:* dodać skrypt do `numerics/` i zacytować; do tego czasu „was evaluated" zastąpić przez „can be evaluated in interval arithmetic (the method is displayed here; the script is not reproduced in this repository)".

**I6.** Uwaga 2.17 `rem:conjC`: „Interval arithmetic gives $\underline D(161409)>1.37\times10^{-6}$". Wartość jest poprawna ($1{,}371\cdot10^{-6}$, najmniejszy próg, $k\ge80705$), ale w repozytorium nie ma skryptu, który by ją dawał.

*Naprawa:* wyświetlić rachunek w tym miejscu ($H(161409)=4{,}71242$, $R_{\mathrm{hi}}=9{,}28\cdot10^{-9}$, $R_{1,\mathrm{hi}}=5{,}78\cdot10^{-8}$, dwa składniki $3{,}3321744$ i $3{,}3321730$) i dodać skrypt.

**I7.** Uwaga 2.24 `rem:Theta-sharp`, równanie `eq:Theta-cert`. Górne ograniczenie $\Theta_*<1.032634312039\ldots$ pochodzi z kontroli znaku przy 30 cyfrach, którą tekst sam nazywa „not interval arithmetic". Jest jednak wyświetlone z 12 cyframi i wielokropkiem, a nazwa etykiety i słowa „At the current level of certification" sugerują certyfikat.

*Naprawa:* „$\Theta_*<1.0326343$ (numerical envelope, not certified)".

**I8.** Obserwacja 4.8, l. 181: gęstość nieregularnych liczb Nemesa dla $p\le10^4$ ($0{,}621$, średnia $1{,}6024$) jest podana bez zastrzeżenia, choć wiersz tabeli `tab:ch4-census` mówi, że przebiegu do $10^4$ nie ma w repozytorium.

*Naprawa:* dopisać „(numerical; no run to $10^4$ is recorded in the repository, see Table 3)".

**R2.** Twierdzenie 2.19 `thm:psia`, l. 623: „converges absolutely for $\Re s>\frac32$, so that its abscissa of absolute convergence lies in $[1,\frac32]$". Z zbieżności wynika tylko górne ograniczenie; dolne pochodzi z Propozycji 2.25 i Twierdzenia 2.21.

**R4.** Przykład 2.57 `ex:analogs-values`, l. 1523: trzeci składnik rozkładu $\eta_*(-1)$ ma cyfry, których szereg naprzemienny nie dostarcza (wyrazy maleją jak $1/(288m)$); pochodzą one z postaci jawnej.

**R12.** Obserwacja 4.8, l. 180: przy wcześniejszym spisie oczekiwana liczba $35\cdot29/98$ ma w mianowniku 98, choć w zakresie $5\le p\le523$ jest 97 liczb pierwszych. Druga wartość ($35\cdot56/98=20{,}0$) używa 98 tak samo. Nie umiem ustalić zakresu tamtego spisu; jeśli obejmował 97 liczb, obie wartości trzeba przeliczyć ($10{,}46$ i $20{,}2$).

**R15.** Bibliografia: wpis `Bohr1913` nie jest nigdzie cytowany, a rok w kluczu nie zgadza się z datami 1911/1912 w opisie; `CJK1997` stoi po `Corless1996`, a przed `Cohen2020`; `Ramanujan1911` stoi po `Robbins1955`.

**R16.** Etykiety `conj:bohr-zeros` (Twierdzenie 2.21) i `conj:g-positive` (Twierdzenie 3.5) należą do środowisk `theorem`. Tekst drukowany jest spójny.

## 6. Co zweryfikowano jako poprawne

- **Kompilacja:** czysta; 33 pozycje bibliografii bez nieokreślonych cytowań; wszystkie nazwane skrypty istnieją; wszystkie makra są zdefiniowane przed użyciem.
- **Streszczenie, lista wkładów (3)–(5) i Wnioski:** statusy zgodne z rozdziałami, poza I1.
- **Rozdział 1:** tożsamości `eq:bose-refl`, `eq:bose-Ye`, `eq:bose-inv`, `eq:Cn-LB` (do $n\le12$), `eq:logYe`, `thm:bilinear-B`, `cor:saddle-measure`, `eq:Yo-bose` (do $10^{-31}$), most Lagrange'a (1.30) dla $K\le12$, obie postaci Bineta z Uwagi 1.31, $\rho_{\mathrm{odd}}'''(0^+)=32/8505$, $\ell(0)=0{,}2178$, $\Re J(1)=0{,}750292313081$.
- **Rozdział 2:** residua $d_j$, wartości $\zst(3/2+m)$, reszty Lematu 2.14 i stałe Twierdzenia 2.11, sześć zer z Obserwacji 2.15, dowody Twierdzeń 2.21 i 2.33 (dla $|t|\ge3$), $\mathcal E_1(1/2)$.
- **Rozdziały 3–4:** patrz sekcja 3; dodatkowo pierwsze spadki dla $p\le101$ przy $K=100$ odtworzone skryptem autora, liczba po liczbie.
- **Spis Choi:** liczby z Obserwacji 4.8 (65 / 17 / 38 / 10 / 20 / 32) przeliczone przeze mnie do $k\le310$ — bez zmian wobec $K=300$. Przebieg do $K=360$ trwa.

## Nie odtworzono

- `rem:greedy-general` i kanał B Obserwacji `obs:FC-census` (liczby ze spisu nie przeliczone).
- Stałe $p$-adyczne Uwagi 2.24 i wartość $\vartheta_{\mathrm{st}}(10^{-4})$.
- Numeryka pary Lehmera w Obserwacji `obs:cluster-rouche`.
- Historyczne przypisanie w Uwadze 1.20 (kwadratrysa Hippiasza, odsyłacz do Corless i in.); brak dostępu do tej pracy.
- Certyfikat `numerics/ch2_remainder_cert.py` nie został uruchomiony ponownie; sprawdzone tylko, że jego stałe są spójnie użyte.

## Moje własne poprawki w tej rundzie

- **de8439d** (`ch2_zst.tex`): przywrócenie $1{,}006$, $0{,}374$, $0{,}2012$ w certyfikacie krótkiego odstępu. W poprzedniej rundzie zmieniłem te stałe w złą stronę ($1{,}007$, $0{,}375$, $0{,}2013$); poprawne są zaokrąglenia w górę wartości $1{,}0059837$, $0{,}373972$, $0{,}2011967$.
- **`ch1_master.tex` l. 847**: przywrócona linia `\begin{remark}` Uwagi 1.32 (patrz K2); zacommitowana w `a1fad30`.

## Status napraw (2026-12-19)

Zastosowano wszystko z tabeli priorytetów: K1, I1–I8, R1–R8, R10, R11, R13–R16 oraz R17 (tylko punkty (i)–(iii)). Po naprawach kompilacja jest czysta (0 błędów, 0 nieokreślonych odwołań, 0 overfull >= 20 pt).

Odstępstwa od zaproponowanych napraw:

- **R17 (ii).** $M_k$ w dowodzie Twierdzenia 1.36 przemianowano na $\mathfrak M_k$, nie na $\mathcal M_k$, bo $\mathcal M_\sigma(\lambda)$ już oznacza wielomian z Lematu `lem:bohr-apollonius`. $M(s)$ (`ch2_zst.tex`, dowód Propozycji `prop:Flambda-zero`) zostaje bez zmiany: nazwa $\mathcal M_E(s)$ kolidowałaby z $\mathcal E$ i nie usunęłaby kolizji z $M_m$.
- **R17 (iii).** $\widetilde w_n$ wprowadzono w Uwadze `rem:wiener-strict`, nie w dowodzie Propozycji 2.25 (tam $a_n$ już nie występuje).
- **R17 (iv), (v).** Nie zastosowano (poza zakresem zatwierdzonej listy: zmiana nazw tylko w punktach 1–3 tabeli symboli). $\kappa(\mathcal M)$ w rozdziale 4 i tabela „Notation" pozostają do decyzji autora.
- **R9.** Bez zmiany: $a_n$ jest definiowane przy pierwszym użyciu w rozdziale 1 (l. 807; wersja znormalizowana $a_n^{\mathrm N}$ w l. 612), więc nie jest użyte przed definicją.
- **R7.** „Pierwsza wersja" argumentu o zaniku nie została usunięta: przeniesiono ją dosłownie do nowej uwagi `rem:Yo-decay-early` (bezpośrednio po dowodzie Propozycji 1.28). Nowa uwaga ma numer 1.31; Uwaga `rem:binet` jest teraz Uwagą 1.32, a `rem:prodlog-branch` — Uwagą 1.33 (numery w tekście raportu odnoszą się do stanu sprzed napraw).
- **R8.** W nowym sformułowaniu użyto „last retained term" zamiast „smallest term".
- **R12.** Zdanie o wcześniejszym spisie (mianownik 98 przy 97 liczbach pierwszych) zostaje w tekście bez zmiany; kwestia zapisana jako otwarta w `notes/OPEN_ITEMS.md` (pozycja A7, razem z brakiem zarejestrowanego przebiegu Nemesa do $10^4$).
- **R15.** Wpis `Bohr1913` nie został usunięty (nie usuwamy treści); poprawiono tylko kolejność alfabetyczną.
- **I1.** Streszczenie i Wnioski miały już odpowiednio przeskalowane sformułowania; zmieniono tylko treść twierdzenia.
- **I2.** Notatki redakcyjne przeniesiono do `notes/OPEN_ITEMS.md` (pozycja A6). Poprawiony skrypt certyfikatu nie został dodany do `numerics/`: pozostaje do autorstwa autora skryptu.
- **I4, I6.** Po zatwierdzeniu przez autora dopisano skrypty `numerics/ch2_R_floor_interval.py` (przedziałowe $S_N$ dla $N=10^6$, ok. 15 min) i `numerics/ch2_conjC_Dbound.py` ($\underline D(161409)$, także $\underline D(161408)<0$); skrócone sprawdzenia ( $S_N$ dla $N=2\cdot10^4$ oraz $\underline D$) są w sekcji 17 `verify/run_core_checks.py`. Tekst w Propozycji 2.29 i Uwadze 2.17 odsyła do tych skryptów.
- **R14.** Podpis osłabiono (kolumna $\den P_m$ sprawdzona ręcznie dla $m\le7$); skrypt `verify/run_core_checks.py` nie został rozszerzony.
- **R3.** Dodany nawias „the counting law (i) does not" jest zgodny z treścią Uwagi `rem:realzeros-status`.
- **I7.** Nazwę etykiety `eq:Theta-cert` zmieniono na `eq:Theta-envelope` (razem z odwołaniami).

Typografia: w trzech miejscach dopiski spowodowały overfull >= 20 pt; usunięto je przeniesieniem dopisków poza wzory wyświetlane (Przykład 2.57, Uwaga 2.24) i punktem złamania wewnątrz interwału $S_N$ (dowód Propozycji 2.29).

## Skrócenie tekstu (2026-12-19, po zatwierdzeniu przez autora)

Pomiar przed cięciami: 528 tys. znaków, z tego dowody 43%, twierdzenia i propozycje 13%, uwagi 21% (47 uwag, 111 tys.). Zastosowano (ok. 9 tys. znaków, ok. 2,5 strony):

- `rem:Yo-decay-early` (rozdz. 1) usunięta (zbyteczna własnymi słowami, z „punktem nie przeprowadzonym"); `rem:Yo-bose-alt` skrócona do trzech zdań o treści matematycznej (historia dowodu i poprawiony błąd; alternatywny wywód przez $H''$ jest teraz krokiem (c) dowodu).
- `rem:hyperU-family`: usunięta spekulacja o przedłużeniu zespolonym i liniach Stokesa („pozostawione bez kontroli").
- `rem:E-status`: usunięte zdanie o dwóch poprawkach do skryptu certyfikatu (jest w `notes/OPEN_ITEMS.md` A6); samo ograniczenie $|F_{\mathrm L}''|\le\zeta''(L)\le57632$ zostaje.
- `ex:analogs-values`: akapit księgowy („który skrypt sprawdza co do jakiej tolerancji") zastąpiony dwoma zdaniami.
- `rem:realzeros-status`: opis strategii podziału komórek skryptu certyfikatu skrócony (skrypt jest w repozytorium); usunięte zdanie o zgodzie ze starszym obliczeniem zmiennoprzecinkowym.
- `rem:chain-verdict`: usunięte liczby zgód numerycznych ($10^{-41}$, $10^{-37}$) i zdanie o „pointwise companion check"; dokładny wywód (ii) i prawo zbieżności zostają.
- Wstęp: akapit „Verification" skrócony o połowę (lista odtwarzanych pozycji jest w wydruku skryptu); w punkcie (3) wkładów i w abstrakcie usunięte powtórzone statusy; usunięte drugie objaśnienie arytmetyki przedziałowej (`rem:solenoid-status`).

Nie cięto: `rem:purity-outline` (13,8 tys.) — po uważnym przeczytaniu to zarys dowodu z rzeczywistymi argumentami (w tym dowód (H4) przez transformację Mellina), a nie tłucz; usunięcie fragmentów (H3) psułoby dowód (H5), który się na nie powołuje. Przekrojenie tekstu poniżej ~515 tys. znaków wymagałoby skracania dowodów.

Sugestia bez zmiany objętości: tytuł sekcji 2.6 „Classical Representations of $\zeta$ and Their Analogs for $\zst$" obejmuje główne twierdzenia rozdziału (zera Bohra, nieznikanie $E$, solenoid); właściwe analogie to ostatnie ok. 25 tys. znaków — warto rozdzielić na dwie sekcje.
