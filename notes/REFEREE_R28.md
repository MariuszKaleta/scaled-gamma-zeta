# REFEREE_R28 — wprowadzenie propozycji P1–P4 z R27 (2026-12-20)

Runda wdrożeniowa: bez nowych ustaleń merytorynych. Wprowadzone zostały cztery propozycje z `notes/REFEREE_R27.md` § 5, zaakceptowane przez autora. Numeracja twierdzeń, lematów, propozycji, uwag i obserwacji **nie zmieniła się**; zmieniła się tylko numeracja podsekcji rozdz. 2 (patrz P2). Kompilacja czysta: 171 stron, 0 błędów, 0 niezdefiniowanych odwołań, 0 „Float too large”, 0 overfull ≥ 20 pt. `verify/run_core_checks.py`: 283 PASS / 0 FAIL (`verify_r28.log`).

## 1. P4 — gęstość $\rho(t)$ przemianowana na $\rho_{W_0}(t)$

Przeciążenie symbolu $\rho$ (gęstość z `prop:zst-G` vs zera $\zeta$) usunięte nie przez nowe $\rho_{\mathrm{st}}$, lecz przez **nazwę już istniejącą w monografii**: rozdz. 1 definiuje (linia 1011) $\rho_{W_0}(z):=-W_0(-e^{-1-z})/(1+W_0(-e^{-1-z}))=\sum_k k a_k e^{-kz}$, czyli dokładnie tę samą funkcję, a nowy tekst autora w rozdz. 2 (linie 295–549) i rozdz. 3 (linie 189, 191) już używał $\rho_{W_0}$ dla tej gęstości. Dotychczas tabela w `app_tables.tex` (linia 23 vs 25) opisywała tę samą funkcję pod dwiema nazwami; teraz jest jedna.

Zakres (86 wystąpień, każde sklasyfikowane ręcznie jako gęstość; **żadne wystąpienie zer $\rho$ nie zostało dotknięte**):
- `ch2_zst.tex`: 56 wystąpień na 44 liniach (m.in. `prop:zst-G`, `lem:zst-hadamard`, `rem:rho-Cn` z tytułem, `prop:gamstar-moments` z tytułem, `prop:xi-hadamard`, `rem:theta-classical`, dowód `thm:divisor-heat`, `rem:divisor-mellin-status`). Ponadto lokalne „put $\rho_{W_0}(t):=\dots$” w linii 295 (nowy tekst autora) zamienione na przywołanie definicji z `prop:zst-G` („$=$ (the density of Proposition~\ref{prop:zst-G})”), żeby nie było drugiej definicji tym samym symbolem.
- `ch3_prob.tex`: 26 wystąpień na 10 liniach (definicja $\rho_{W_0}(t):=-L'(t)$ w linii 111, równanie Riccatiego, dowody $\mathrm{PF}_2$, $\varrho(p)=e^{-p/2}\rho_{W_0}(e^p)$).
- `main.tex`: linie 115 i 145 ($\varrho(p)=e^{-p/2}\rho_{W_0}(e^p)$ w opisie rozdziału).
- `app_tables.tex`: linia 25 (obie kolumny wiersza).
- `notes/OPEN_ITEMS.md`: linia 137 (notacja w tekście jawnym).

Pozostawione: etykiety `rem:rho-Cn`, `eq:rho-Cn` zachowały nazwę (jak wszystkie etykiety w tej serii rund). Rozdz. 3 definiuje $\rho_{W_0}$ jeszcze raz z $L$ („let $\rho_{W_0}(t):=-L'(t)$”) — to powtórzenie definicji z rozdz. 1 w innym kontekście (probabilistycznym), spójne z nią; nie zmieniałem.

## 2. P2 — podział podsekcji 2.6

Dotychczasowa podsekcja 2.6 „Classical Representations of $\zeta$ and Their Analogs for $\zst$” (`sec:zst-analogs`, ok. 25 tys. znaków) została rozdzielona:
- **2.6** „Classical Representations of $\zeta$ and Their Analogs for $\zst$” (`sec:zst-analogs`, bez zmiany tytułu) — stałe Stieljesa-gwiazdka, momenty, drabinka biegunów, iloczyny Hadamarda, defekt równania funkcjonalnego (`thm:stieltjes-star` … `prop:D-sharp`).
- **2.7** (nowa) „Theta, Eta and Prime-Power Representations: Classical Forms and Star Analogs” (`sec:zst-analogs-ii`) — `prop:star-theta`, `rem:theta-classical`, `prop:star-eta`, `prop:pi-a`, `thm:omega`, `obs:Q-growth`; jedno zdanie wstępne odsyła do 2.6.

Wskutek tego dalsze podsekcje rozdz. 2 przesunęły się o jeden: 2.7→2.8 (`sec:lambert-swaps`), 2.8→2.9, 2.9→2.10, 2.10→2.11 (`sec:growth-star`), 2.11→2.12 (Hurwitz). We wstępie (`main.tex`, linia 143) odwołanie do `sec:lambert-swaps` jest przez `\ref`, więc zaktualizowało się automatycznie (w PDF: „Section 2.8”). Brak w tekście wpisanego na stałe numeru podsekcji (sprawdzone grep-em). `README.md` odsyła do `sec:zst-analogs` dla łańcucha Stieljesa-gwiazdka — nadal trafne (2.6).

## 3. P3 — Tw. 2.61(ii): bieguny w $v=-2m-\tfrac12$

Usunięta niekonsekwencja: dowód twierdził, że $\eta_*(-2m)\ne0$ „bo punkt $v=-2m-\tfrac12$ nie jest biegunem $\Gamma$” — $\Gamma$ nie ma z tym związku, bo $\eta_*$ jest całkowite. Nowe brzmienie:
- w tezie: bieguny $v=-2m-\tfrac12$ „simple provided $\eta_{*}(-2m)\ne0$ (see the proof)”;
- w dowodzie: $\Gamma$ jest tam skończona i niezerowa, więc biegun $\mathcal M_Q$ jest prosty **o ile** $\eta_*(-2m)\ne0$; nieznikanie sprawdzone numerycznie dla $m=1,2,3$, dla ogólnych $m$ pozostaje hipotezą.

Niezależna weryfikacja numeryczna (skrypt `chk_eta_neg.py` w katalogu roboczym recenzenta): drabinka `eq:star-eta-J` z $d_j$ wyliczonymi z szeregu odwrotnego Stirlinga ($d_0=1$, $d_1=-1/12$, $d_2=1/288$ sprawdzone; $1/\gstar(100)$ zgodne do $10^{-17}$); kontrola drabinki: $\eta_*(1)=0.629610$ (tekst: $0.6296$). Wyniki: $\eta_*(-2)=-0.0178195$, $\eta_*(-4)=0.0107058$, $\eta_*(-6)=-0.0211916$ (sumy częściowe $M=20000$ i $40000$ zgodne do $\sim10^{-7}$). Żadna wartość nie jest zerem.

Uwaga: $\eta_*$ **nie** równa się $(1-2^{1-s})\zst(s)$ (współczynniki $1/\gstar(m)$ nie mają własności multiplikatywnej), więc jedyną drogą obliczenia jest drabinka — tak też czyni tekst.

## 4. P1 — skrócenie uwag liczbowych, usunięcie zdania powtórzonego

Zasada: wszystkie liczby i odwołania do skryptów pozostają w monografii; usunięte zostały tylko powtórzenia i dopiski procedurowe. Pełne brzmienia przed skróceniem są zachowane **verbatim** w nowym, śledzonym pliku `notes/NUMERICS_LOG.md` (do przywrócenia przez autora). Skrypty w `numerics/` nie były dotykane (są poza repozytorium).

- `thm:divisor-star` (iv)/(v): zdanie o braku przesunięcia konturu Perrona (z argumentem $\gg_\sigma|t|^{1-2\sigma}$) było w (iv) i ponownie w (v). Pozostawione w (v) („Status of the hypotheses”), (iv) kończy się na dowodzie rozbieżności szeregu residueów. `rem:Q-status` zostaje — niesie inny punkt (równoważność z hipotezą Riemanna).
- `rem:muphi-numerics`: surowe listy ilorazów $\Delta_k/\Delta_{k-1}$ (pięć liczb dla $\mu^*$, pięć dla $\lambda^*$, dwie listy przewidywań) zastąpione jednym zdaniem: ilorazy przy $\sigma=1.05,1.1,1.2,1.5,2$ zgadzają się z $10^{\Theta_*-\sigma}$ (dla $\Theta_*=\sigma_0$) co do $10^{-3}$ i przekraczają $10^{1-\sigma}$ o $0.008$–$0.071$ (wartości wyliczone z listy oryginalnej: największe odchylenie od $10^{\sigma_0-\sigma}$ to $0.001$, od $10^{1-\sigma}$: $0.071$, $0.063$, $0.050$, $0.025$, $0.008$). Listy przeniesione do `NUMERICS_LOG.md`. Wszystkie pozostałe liczby ($M^*$, $L^*$, $\Phi^*$, wykładniki $1.0331\pm0.001$, $1.0326\pm0.0005$, $\lambda^*(6)$) bez zmian.
- `rem:growth-numerics`: usunięte dwa zdania bez liczb („the second column is the sum of the first and the two last ones” — widoczne z tabeli; „$\mathcal V(T)/T$ agrees with $S_2$ to three digits already at $T=100$” — widoczne z tabeli). Tabela, błędy, $S_2$, $R(1)$, $\sup|R|$, siatka $t\in[50,200]$ i akapit o $\sigma<0$ bez zmian.
- `rem:divisor-mellin-status`: akapit liczbowy skrócony o powtórzenia słów („the quantity … takes the values”, „confirmed numerically to”, „evaluated independently” z nawiasem), wszystkie liczby ($10^{-26}$, cztery i cztery wartości, $\kappa_{\mathcal W}$, $c^{\mathcal W}_{1/2}$, $10^{-19}$, $8\cdot10^{-16}$, $3\cdot10^{-16}$) i oba skrypty zostają. Nazwa skryptu `ch2_prod_mellin_identity.py` przeniesiona na początek zdania, do którego należy.
- `num:kernel` (rozdz. 1): **bez zmian** — po ponownym przeczytaniu wszystkie siedem wartości i siedem skal $\log^2t/t^2$ są nośne, a tekst nie zawiera tłuczu; skracanie wymagałoby usunięcia liczb.

## 5. Skutek dla numeracji w PDF

Tw. 2.61, 2.75; Rem. 2.6, 2.73, 2.83, 2.86; Prop. 2.42 — numery jak w R27. Nowa podsekcja 2.7 (s. 93); `sec:lambert-swaps` to teraz 2.8 (s. 99); `sec:growth-star` 2.11 (s. 119); Hurwitz 2.12 (s. 127).

## 6. Co pozostaje otwarte

Bez zmian względem `notes/OPEN_ITEMS.md` (pozycje A5–A7, R17(iv)/(v), `rem:purity-outline`, `lem:remainder`, `thm:pf3-strict` i inne z wcześniejszych rund). Do rozważenia przez autora: ponowna definicja $\rho_{W_0}$ w rozdz. 3 (linia 111) — można zamienić „$:=$” na „$=$” z odesłaniem do rozdz. 1.
