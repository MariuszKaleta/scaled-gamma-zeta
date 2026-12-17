# Otwarte punkty po audytach (stan: runda 20)

Konsolidacja tego, co po audytach `archive/REFEREE_R17.md` i `archive/REFEREE_R19.md` pozostaje niezałatwione.
Punkty wykonane są opisane w historii Git (rundy 1–17 oraz commity „R20 part …"); raporty przeniesiono
do archiwum jako rejestr tego, co było sprawdzane. `archive/RESEARCH_PLAN.md` to pierwotny plan badawczy;
jest nieaktualny wobec treści monografii (stare wartości $\sigma_0$, $\Theta_*<1.09$, T1/P1) i służy tylko
celom historycznym.

## A. Do zrobienia w tekście

| nr | Miejsce | Co brakuje | Rodzaj pracy |
|---|---|---|---|
| A1 | `lem:remainder` (rozdz. 2) i jego dowód | Dowód ograniczenia $\lvert R^{(1)}(x)\rvert\le b_{\mathrm{rem}}(x)$ to jedno zdanie („dwa całkowania przez części"); monotoniczność $R_{1,\mathrm{hi}}(x)$ jest sprawdzona na siatce, nie udowodniona. | analityczna |
| A2 | `rem:realzeros-status`, dowód `thm:E-nonvanishing` | Stałe $A_2$, $A_{2,\log}$, $C_{\log}$ i ocena w dowodzie $E(\tfrac14+it)\neq0$ są obliczone numerycznie bez arytmetyki przedziałowej. | obliczeniowa (arytmetyka przedziałowa) |
| A3 | `obs:four-families` (rozdz. 4) | Brak tabeli czterech zmiennych (osobno Nemes nieparzyste/parzyste, ich przecięcie). Kod spisu nie jest w repozytorium. | odtworzenie spisu ze źródeł |
| A4 | Zakończenie | Pytania sformułowane w tekscie, a niewymienione w zakończeniu: `prob:cumulant`, `conj:Om-nonDfinite`, `prob:frob-cartier`. | decyzja autora |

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
