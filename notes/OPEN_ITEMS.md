# Otwarte punkty po audytach (stan: runda 20)

Konsolidacja tego, co po audytach `archive/REFEREE_R17.md` i `archive/REFEREE_R19.md` pozostaje niezałatwione.
Punkty wykonane są opisane w historii Git (rundy 1–17 oraz commity „R20 part …"); raporty przeniesiono
do archiwum jako rejestr tego, co było sprawdzane. `archive/RESEARCH_PLAN.md` to pierwotny plan badawczy;
jest nieaktualny wobec treści monografii (stare wartości $\sigma_0$, $\Theta_*<1.09$, T1/P1) i służy tylko
celom historycznym.

## A. Do zrobienia w tekście

| nr | Miejsce | Co brakuje | Rodzaj pracy |
|---|---|---|---|
| A1 | `lem:remainder` (rozdz. 2) i jego dowód | **Zamknięte 2026-12-17.** Dowód zapisany wprost w pięciu krokach (i)–(v): rotacja konturu i całki Beta pokazują, że dwa jawne człony $v'$ dają dokładnie $L(x)$; dwa całkowania przez części dają $I=\eta J$ i ograniczenie $b_{\mathrm{rem}}$; monotoniczność majorant człon po członie przez pochodne logarytmiczne (bez siatki). Poprawiono błędny warunek „człony brzegowe znikają dokładnie dla $\nu>5/2$" (właściwie: dla $\nu>3/2$; $x>1$ jest potrzebne tylko do rozbicia $\lvert\eta'/\eta\rvert$). Stałe majoranty w lemacie bez zmian — dowód daje stałą $\pi\le 3\pi/2$, więc podane $R_{\mathrm{hi}}(4)<0.1569$, $R_{\mathrm{hi}}(5)<0.0965$, $R_{1,\mathrm{hi}}(4)<1.006$, $R_{1,\mathrm{hi}}(5)<0.617$ pozostają ważne. | analityczna |
| A2 | `rem:realzeros-status`, dowód `thm:E-nonvanishing` | Stałe $A_2$, $A_{2,\log}$, $C_{\log}$ i ocena w dowodzie $E(\tfrac14+it)\neq0$ są obliczone numerycznie bez arytmetyki przedziałowej. Niezależne sprawdzenie 17.12.2026 (mpmath, 30 cyfr, bez arytmetyki przedziałowej): $A_2=0.0478572$, $C_{\log}=0.967052$, $A_{2,\log}=0.0724505$, zgodne z wartościami w lemacie. | obliczeniowa (arytmetyka przedziałowa) |
| A3 | `obs:four-families` (rozdz. 4) | Brak tabeli czterech zmiennych (osobno Nemes nieparzyste/parzyste, ich przecięcie). Kod spisu nie jest w repozytorium. | odtworzenie spisu ze źródeł |
| A4 | Zakończenie | **Zamknięte 2026-12-17.** Pytania `prob:cumulant`, `conj:Om-nonDfinite`, `prob:frob-cartier` dopisane jako pozycje (vii)–(ix) listy „Main open questions" w `main.tex`. | decyzja autora |

## B. Publikacja danych (recenzja R19, §3)

- wejścia i algorytm certyfikatu zera $\sigma_0$; pełne przedziały dla `thm:E-nonvanishing`; oba certyfikaty `thm:solenoid`;
- dla każdego spisu z `tab:ch4-census`: zakres i konfiguracja, na której go wykonano.

## C. Potencjał badawczy (poza zakresem napraw)

1. Gęstość zer $\zst$ przy prawej krawędzi; największy rząd PF jądra $\varrho$ i najmniejszy minor, przy którym odpada.
2. Pas o rosnącej szerokości w argumencie Rouchégo dla zer zespolonych.
3. Prawo znaku licznika $\num_m$ (obecnie obserwacja do $m\le300$).
4. Nierówność no-beater dla wszystkich $m$ (obecnie: dokładnie do $m=300$).
5. Krotności zer $\zst$ z $\Re s>1$ i pytanie, czy leżą one wzdłuż jednej prostej.
6. Układ zer przy sprzężonych parametrach $a=1+s$, $z=s$ (nowe zagadnienie wg R19 §5).
