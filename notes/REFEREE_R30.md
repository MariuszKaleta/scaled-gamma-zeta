# Ocena badawcza i redakcyjna po R30

Stan monografii przed ta runda: `57e1e2a` (uwagi R29), 171 stron PDF. Po randze 30: 98 stron PDF.
Trzy propozycje z R29 zostaly wykonane, a nastepnie - za zgoda autora - monografia zostala odchudzona:
piec blokow tekstu przeniesiono do notatek uzupelniajacych w katalogu `work/`, kazda z wlasnym sterownikiem PDF.

## 1. Prawa krawedz zer: $\Theta_*=\sigma_0$ (bylo `prob:Theta-exact`)

Dowod z R29 (§1) zostal wpisany do rozdzialu 2 jako `thm:Theta-exact` (dowod w szesciu krokach; rownania
`eq:Z-factor`, `eq:eps-bounds`, `eq:a-bound`, `eq:U0`, `eq:T-bound`, `eq:C-def`, `eq:phase-ineq`, `eq:B-ratio`,
`eq:gain-loss`, `eq:M2-value`, `eq:H-max`). Notacja nowa, bez przeciazen: $Z_\chi$, $\zeta_\chi$, $H_\chi$,
$\mathfrak a,\mathfrak b$, $B_\chi$, $x_p$, $M_p(\sigma)$, $C_H$. Twierdzenie stwierdza tylko
$m(\sigma)>0$ dla $\sigma>\sigma_0$ (wiec $\ReE\rho\le\sigma_0$ dla zer z $\ReE\rho>1$ oraz $\Theta_*=\sigma_0$);
NIE stwierdza, ze zera leza na prostej $\ReE s=\sigma_0$.

**Niezalezna weryfikacja (decyzja autora: najpierw sprawdzic).** Krok 5 zawieral blad: w rownaniu na
$\mathcal E_p^{(j)}$ brakowalo czynnika $p$ przed drugim czlonem. Po poprawce
$$\mathcal E_p^{(j)}=\frac{\zeta(2)}{\zeta(4)}(W^{(p)}_s+V^{(p)}_sG_2)+p\,\zeta(s)(F_sE^{(p)}_v+E^{(p)}_{\Omega v}),$$
dowod zostal sprawdzony skryptem `numerics/ch2_theta_step5.py` (30 cyfr):
- $p=2$: tozsamosc $\mathfrak b(2^km)=\sum_{e\mid m}\frac{\mu(e)}{e}[\mathfrak a(2^km/e)-\tfrac12\mathfrak a(2^{k-1}m/e)]$
  potwierdzona do 12 cyfr dla $n=6,12,24,40$; czesc skonczona ($k\le17$, $d\le4000$) daje $0.02165543337$,
  reszta $<1.5\cdot10^{-9}$; w tekscie $M_2(1)<0.0217$; suma wprost dla $n\le20000$: $0.01602$ (zgodnosc).
- $p\ge3$: jawna malejaca majoranta daje $pM_p(1)<0.086$ (luzne $0.0855$ przy $p=3$; dokladna granica Eulera
  $0.0805$).
- Krok 6: $C_HM_2<2.71\cdot0.0217=0.0588<28/225$ oraz $(C_H/2)\,pM_p<1.36\cdot0.086=0.117<11/48$ - arytmetyka
  zgodna.
Pozostale odwolania do `prob:Theta-exact` w `ch2_zst.tex` (9 miejsc) przepisane na `thm:Theta-exact`
lub na opis historyczny (`rem:Theta-sharp`).

## 2. Krotkie dowody w §2.10 (analogie klasyczne)

`conj:divisor-Q-asym` -> `thm:divisor-Q-asym` (dowod asymptotyki jadra $\mathcal W$), dodano pozycje
`Huxley1993` do bibliografii; `rem:divisor-mellin-status` wskazuje teraz skrypt
`numerics/ch2_prod_mellin_constant.py`. Po przeniesieniu §2.6-2.11 (punkt 3) twierdzenie to jest w notatce
`work/analogs/`; w monografii zostalo tylko omowienie w podsumowaniu.

## 3. Odchudzanie monografii (za zgoda autora; nic nie zostalo usuniete)

| Co | Gdzie teraz | Sterownik | Stron | Co zostalo w monografii |
|---|---|---|---|---|
| Rozdzial 4 ($p$-adyczny) | `work/padic/ch4_padic.tex` | `work/padic/main_padic.tex` | 18 | wzmianki w wstepie i konkluzji |
| §2.12 Hurwitz $\zst(s,a)$ | `work/hurwitz/hurwitz_star.tex` | `work/hurwitz/main_hurwitz.tex` | 10 | `rem:hurst-summary` |
| §2.5 defekt $\F$ | `work/defect/defect_F.tex` | `work/defect/main_defect.tex` | 10 | sformulowania `conj:purity-F`, `thm:solenoid` |
| §2.6-2.11 analogie klasyczne | `work/analogs/analogs_star.tex` | `work/analogs/main_analogs.tex` | 45 | podsumowanie `sec:zst-analogs` + `thm:omega` |
| §1.8 reprezentacje $\mathcal U$ | `work/hyperU/hyperU_star.tex` | `work/hyperU/main_hyperU.tex` | 4 | `rem:hyperU-pointer` |

Zasady notatek: wspolny preambule `work/work_preamble.tex`; odwolania do wynikow monografii sa czytane z
`main.aux` (xr-hyper), literatura z `bibliography.tex` monografii; etykiety powtorzonych sformuowan maja w
notatkach sufiks `-note` (bez zdublowanych etykiet); numeracja wynikow w notatkach jest lokalna. Notatki
kompiluje sie z katalogu glownego po `main.tex` z opcjami `--keep-intermediates --keep-logs`.
Poprawki kosmetyczne w notatkach: `subsection -> section`, w `work/analogs/` dodano `\graphicspath`
(rysunek `numerics/plots/pi_a.png`), kilka nadpelnych wierszy >= 20 pt rozbite na osobne wyswietlenia.

## 4. `main.tex`

Abstrakt i wstep: usunieto odwolania do etykiet przeniesionych do notatek (`sec:lambert-swaps`,
`thm:L-expansion`, `thm:Q-mellin`, `lem:eta-star-nonvanishing`, `prop:twist`, `prob:cumulant`); katalog statusow
w punkcie (3) kontrybucji skrocony (twierdzenia, certyfikaty, numeryka, hipoteza z zarysem dowodu;
`thm:Theta-exact` dopisane do twierdzen); konkluzja: akapit o zerach przepisany (okno
$\sigma_0-r_0<\ReE\rho\le\sigma_0$), pytanie otwarte (i) dotyczy teraz ulozenia zer przy $\sigma_0$
(czy $m(\sigma)>0$ dokladnie dla $\sigma>\sigma_0$), pytania p-adyczne wskazuja notatke.

## 5. Weryfikacja

- `main.tex`: 0 bledow, 0 niezdefiniowanych odwolan, 0 zdublowanych etykiet, 0 nadpelnych wierszy >= 20 pt
  (poprawiono 3 nowe wiersze w kroku 5 dowodu `thm:Theta-exact`); wszystkie piec notatek: LOG OK.
- Koncowe znaki LF: wszystkie pliki `.tex` i `notes/*.md` - 0 znakow CR.
- `verify/run_core_checks.py`: ALL CORE CHECKS PASSED (283 checks, 0 failures)
- Nowy skrypt referencyjny: `numerics/ch2_theta_step5.py`.

## 6. Co nadal pozostaje otwarte (bez zmian, poza zasiegiem tej rundy)

`lem:remainder`, `thm:pf3-strict`, Prop. 4.16/4.15(iii) (teraz w `work/padic/`), Lem 2.14(iv), Prop 1.28(51),
Thm 2.53, Rem 2.17/4.6/2.22/2.30, Obs 2.31, `rem:Delta-refined`; OPEN_ITEMS A5-A7, R17(iv)/(v).
