# Otwarte punkty po audytach (stan: runda 20, po naprawach z pełnego audytu recenzenckiego, 2026-12-18)

Konsolidacja tego, co po audytach `archive/REFEREE_R17.md` i `archive/REFEREE_R19.md` oraz po pełnym
audycie sześciu obszarów (2026-12-18) pozostaje niezałatwione. Punkty wykonane są opisane w historii Git
(rundy 1–17, commity „R20 part …", „A1 + A4" oraz commit naprawczy z 2026-12-18); raporty przeniesiono
do archiwum jako rejestr tego, co było sprawdzane. `archive/RESEARCH_PLAN.md` to pierwotny plan badawczy;
jest nieaktualny wobec treści monografii (stare wartości $\sigma_0$, $\Theta_*<1.09$, T1/P1) i służy tylko
celom historycznym.

**Runda 30 (2026-12-20):** rozdział 4 ($p$-adyczny) został przeniesiony z monografii do katalogu `work/padic/`
(szkic osobnego artykułu, sterownik `work/padic/main_padic.tex`), a sekcja 2.12 o funkcji Hurwitza $\zst(s,a)$ — do `work/hurwitz/`
(uwaga uzupełniająca; w monografii pozostało jej podsumowanie w uwadze kończącej rozdział 2). Punkty poniżej odnoszące się do „rozdz. 4"
dotyczą teraz tekstu `work/padic/ch4_padic.tex`; numeracja wyników w tym szkicu jest lokalna (rozdział 1), a odwołania do wyników monografii
są czytane z `main.aux` (xr-hyper).

**Runda 30, cd. (2026-12-21):** dalsze odchudzanie monografii za zgoda autora. Do `work/` przeniesiono: sekcje 2.5
(dwa wyniki graniczne dla defektu $\F$; w monografii zostaly ich sformułowania - `conj:purity-F`, `thm:solenoid` - a dowod i zarys dowodu
sa w notatce `work/defect/`, sterownik `work/defect/main_defect.tex`), sekcje 2.6-2.11 (analogie klasycznych
reprezentacji $\zeta$; notatka `work/analogs/`, sterownik `work/analogs/main_analogs.tex`; w monografii zostalo
podsumowanie oraz twierdzenie `thm:omega`, ktore jest uzywane w rozdziale 2) oraz sekcje 1.8 (reprezentacje
hipergeometryczne $\mathcal U$; notatka `work/hyperU/`, sterownik `work/hyperU/main_hyperU.tex`; w monografii
zostala uwaga `rem:hyperU-pointer`). Etykiety powtórzonych sformułowań mają w notatkach sufiks `-note`.
Pytanie otwarte $\Theta_*=\sigma_0$ (`prob:Theta-exact`) zastapiono twierdzeniem `thm:Theta-exact` (dowod w rozdziale 2,
niezaleznie sprawdzony skryptem `numerics/ch2_theta_step5.py`); w `main.tex` katalog statusow w punkcie (3) kontrybucji
zostal skrocony, a w konkluzji pytanie (i) dotyczy teraz ulozenia zer przy $\sigma_0$ (czy $m(\sigma)>0$ dokladnie dla
$\sigma>\sigma_0$).

## A. Do zrobienia w tekście

| nr | Miejsce | Co brakuje | Rodzaj pracy |
|---|---|---|---|
| A1 | `lem:remainder` (rozdz. 2) i jego dowód | **Zamknięte 2026-12-17.** Dowód zapisany wprost w pięciu krokach (i)–(v): rotacja konturu i całki Beta pokazują, że dwa jawne człony $v'$ dają dokładnie $L(x)$; dwa całkowania przez części dają $I=\eta J$ i ograniczenie $b_{\mathrm{rem}}$; monotoniczność majorant człon po członie przez pochodne logarytmiczne (bez siatki). Poprawiono błędny warunek „człony brzegowe znikają dokładnie dla $\nu>5/2$" (właściwie: dla $\nu>3/2$; $x>1$ jest potrzebne tylko do rozbicia $\lvert\eta'/\eta\rvert$). Stałe majoranty w lemacie bez zmian — dowód daje stałą $\pi\le 3\pi/2$, więc podane $R_{\mathrm{hi}}(4)<0.1569$, $R_{\mathrm{hi}}(5)<0.0965$, $R_{1,\mathrm{hi}}(4)<1.006$, $R_{1,\mathrm{hi}}(5)<0.617$ pozostają ważne. Dowód do przejrzenia przez autora. | analityczna |
| A2 | `rem:realzeros-status` (rozdz. 2) | **Zamknięte 2026-12-17.** Stałe $A_2$, $A_{2,\log}$, $C_{\log}$ są certyfikowane w arytmetyce przedziałowej (mpmath `iv`, dps 40) skryptem `numerics/ch2_remainder_cert.py`: $A_2\in[0.0478607035,\,0.0478607206]$, $A_{2,\log}\in[0.0724726703,\,0.0724750624]$, $C_{\log}\in[0.9670452945,\,0.9670578527]$; przedziały pokrywają wcześniejsze wartości 80-cyfrowe i dowodzą oszacowań z lematu ($A_2<0.0479$, $A_{2,\log}<0.0725$, $C_{\log}<0.968$). Skrypt `ch_interval_zs6_2026-11-26.py` z ZetaProofV2 **nie** jest arytmetyką przedziałową i nie został użyty. | obliczeniowa (zrobione) |
| A3 | `obs:four-families` (rozdz. 4), Tablica 3 | **W toku 2026-12-18 — spis referencyjny zastąpiony.** Dokładna arytmetyka wymierna (punkt kontrolny `numerics/_choi_ckpt_K360.pkl`, współczynniki $c_1..c_{300}$; tekst zapisuje je $\mathsf c_k$) daje **co najmniej 65** liczb pierwszych nieregularnych w sensie Choi ze spadkiem przy $k\le300$ (spis referencyjny autora z `ZetaProofV2/numerics/choi_census_523_merged.json` podawał 35 — jest zastąpiony; 30 liczb, które uznawał za regularne, ma spadki przy $k\le300$ (w tym 223 przy $k=288$ i 151 przy $k=295$), a jego spadki 409, 449, 463 przy $k=281,293,298$ są potwierdzone dokładnie (przeliczone niezależnie 2026-12-18; spójność punktu kontrolnego sprawdzona równaniem definiującym $Q(1+s,m_\Gamma(s))=\tfrac12$)). Liczby przez $K=300$: Kummer 29, Nemes 56 (nieparzyste 46, parzyste 30, obie 20), Choi ≥65, wyłącznie-Choi 20, Choi$\cap$Kummer 17, Choi$\cap$Nemes 38, potrójne 10; bez spadku 32. Niezależne potwierdzenie własną rekurencją: `numerics/_census_p101_K100.json` ($k\le100$: 18 liczb Choi $\le101$ ze spadkami $\le100$; pierwsze spadki zgodne dla wszystkich wspólnych liczb). Tekst (`obs:four-families`, Tablica 3, `main.tex`) podaje stan "przez $K=300$, dolne oszacowanie" (zaktualizowane 2026-12-18).. **Do zrobienia:** wznowiony dokładny przebieg do $K=360$ (`numerics/ch4_choi_exact_run.py`, punkty kontrolne; plik wynikowy `numerics/_census_p523_K360.json` jeszcze nie istnieje) i aktualizacja liczb po jego zakończeniu. | obliczeniowa (dokładna) |
| A4 | Zakończenie | **Zamknięte 2026-12-17.** Pytania `prob:cumulant`, `conj:Om-nonDfinite`, `prob:frob-cartier` dopisane jako pozycje listy „Main open questions" w `main.tex` (po naprawie 2026-12-18 są to pozycje (vi)–(viii)). | decyzja autora |
| A5 | `thm:E-nonvanishing` (rozdz. 2), koniec dowodu | **Otwarte.** Certyfikat przedziałowy hipotezy siatkowej (H): $\min_{0\le k\le600}\lvert E(\tfrac14+ik/200)\rvert\ge0.24$ na $[0,3]$. Tekst (`rem:E-status`) podaje stan uczciwie: dla $\lvert t\rvert\ge3$ twierdzenie jest certyfikowane ($c_A\le0.1155$, $M<36$, margines $\ge0.00299$, wszystkie stałe w arytmetyce przedziałowej), dla $\lvert t\rvert\le3$ warunkowo na (H). Odtworzenie zmiennoprzecinkowe w `verify/run_core_checks.py` obejmuje tylko $[0,2]$. Potrzebna metoda Taylor-jet jak w `numerics/ch2_remainder_cert.py`. | obliczeniowa (arytmetyka przedziałowa) |
| A6 | `prop:Flambda-zero` (rozdz. 2), `rem:E-status` | **Otwarte.** Skrypt certyfikatu (`ch_bohr_constructive_certificate_2026-12-10.py` i jego log) nie jest w repozytorium. Dwie poprawki pozostawione autorowi skryptu: (1) procedura dla $\zeta''$ ma błąd znaku (zalogowana wartość $56319.007$ jest za mała; ważne ograniczenie to $\zeta''(L)\le57632$); (2) ograniczenie reszty $2^{-64}(\tfrac3x+65^{-(x-1)})$ dla transformacji Eulera $\eta(x)$ jest za małe dla $x\gtrsim5$ (o czynnik $1{,}8$ przy $x=7$); ważne ograniczenie $2^{-64}$ zastępuje je, a zakres wadliwy $x\ge5$ jest osiągany tylko w wyrazach ogona z $|b_j|\le1/(j!\,12^j)\le3{,}4\cdot10^{-8}$, więc przedziały $F_{\mathrm L}$ zmieniają się o mniej niż $10^{-26}$. Nawias dla $F_{\mathrm L}(1)$ to obliczenie zmiennoprzecinkowe (suma częściowa $n\le10^5$, rygorystyczne ograniczenie ogona). |
| A7 | `obs:four-families` (rozdz. 4), Tablica 3 | **Otwarte (audyt R22, R12).** W zdaniu o wcześniejszym spisie wartości oczekiwane mają mianownik 98 ($35\cdot29/98=10{,}36$, $35\cdot56/98=20{,}0$), choć w zakresie $5\le p\le523$ jest 97 liczb pierwszych. Jeśli tamten spis obejmował 97 liczb, obie wartości trzeba przeliczyć ($10{,}46$ i $20{,}2$). Do wyjaśnienia przez autora. Gęstość Nemesa dla $p\le10^4$ ($0{,}621$, średnia $1{,}6024$) nie ma zarejestrowanego przebiegu w repozytorium (zastrzeżenie dopisane w tekście). |

Uwaga do certyfikatu $\sigma_0$ (audyt $\sigma_0$, 2026-12-18): skrypt certyfikujący autora z ZetaProofV2
zawiera błąd znaku przy $\zeta''$; poprawne stałe to $\lvert F_{\mathrm L}''\rvert\le\zeta''(L)\le57632$,
$F_{\mathrm L}'(\sigma_0)\in[1.453040,\,1.454258]$, margines $\ge9.4\cdot10^{-6}$. Drugi błąd w tym skrypcie: ograniczenie ogonu transformacji Eulera dla $\eta(x)$ jest za małe dla $x\gtrsim5$ (1{,}8$\times$ przy $x=7$); poprawne jest $2^{-64}$, a zmiana obwiedni $F_{\mathrm L}$ jest mniejsza niż $10^{-26}$. Skrypt nie został
skopiowany do repozytorium; tekst (`rem:E-status`) odnotowuje konieczność korekty jego logu.
Promień: tekst podaje $R=2^{-17}$ (jak skrypt autora); niezależne sprawdzenie w arytmetyce przedziałowej daje wtedy margines $m\in[9.407,\,9.413]\cdot10^{-6}\ge9.4\cdot10^{-6}$ i $\zeta''(C-R)\le57663.85\le57664$;
dla $R=2^{-27}$ margines wynosi tylko ok. $8.4\cdot10^{-9}$ (sprawdzone 2026-12-18).
Sugestie notacyjne (katalog roboczy `notation/suggested_for_author`) **zastosowano 2026-12-18** na polecenie autora:
$\lambda\to\lambda_{\mathrm L}$ i $F_\lambda\to F_{\mathrm L}$ w rozdziałach 3–4 i `main.tex`; medianę gammy zapisano
$m_\Gamma(s)$, $m_{\Gamma,n}$ (było $\lambda(s)$, $\lambda_n$), a $\lambda:=z/a$ w rozdz. 3 -- $\lambda_{\mathrm{D}}$.
Oznaczenie $\kappa_k$ dla współczynników Choi odrzucono ($\kappa$ jest już używane w rozdz. 2: $\kappa_p$, $\kappa_q$,
$\kappa_n^{(j)}$, $\kappa(x)$); zamiast tego współczynniki Choi w rozdz. 4 zapisuje się $\mathsf{c}_k$.

Uwaga do certyfikatu $\mathrm{PF}_3$ (rozdz. 3): `numerics/ch3_pf3_certificate.py` to wersja poprawiona
(wersja robocza z 2026-12-17 miała błąd w majorancie człon po członie: poprawnie $\lvert c_k\rvert\le\beta_k=
15k^2-\tfrac{277}{2}k+\tfrac{1263}{4}$ dla $k\ge10$ — oraz omyłkę znaku przy $\tfrac{dr}{ds}\le2$);
z repozytoryjnego miejsca skrypt kończy się `CERTIFICATE PASSED`.

## B. Publikacja danych (recenzja R19, §3)

- **Certyfikat $\sigma_0$:** wejścia i algorytm są w `verify/run_core_checks.py` (sekcja z `iv`); patrz też uwaga do $\sigma_0$ wyżej;
- **`thm:E-nonvanishing`:** pełnych przedziałów brak — patrz A5;
- **`thm:solenoid`:** **Zamknięte 2026-12-17.** Świadek $(x_0,k_0)$ w `numerics/solenoid_witness.json` ($x_0=881072985637164/10^{15}$, $k_0$ 246 cyfr, $N=300000$, $p_{\max}=251$, $q_{\max}=10^5$, $c_S=0.499$, $N_\zeta=20000$); oba skończone obliczenia (C1: głowa i ogon gładki; C2: dominacja ogona po liczbach pierwszych $257\le p\le20000$, $\zeta(3/2)$, $h$) certyfikowane w pełnej arytmetyce przedziałowej samodzielnym skryptem `numerics/ch2_solenoid_certificate.py` (wynik w `numerics/solenoid_certificate.out`); blok C2 w `verify/run_core_checks.py` (§16) przepisany na `iv` z tymi samymi testami.
- **`thm:pf3-strict`:** `numerics/ch3_pf3_certificate.py` (samodzielny; arytmetyka przedziałowa i dokładna wymierna).
- **Spisy z `tab:ch4-census`:** czterorodzinny spis $p\le 523$: `numerics/ch4_four_families_census.py` (predykaty Kummera i Nemesa dokładnymi rekurencjami mod $p$; moduł ma stałą `NPREC = 200`, co wystarcza dla trajektorii $p$-adycznych tylko w ograniczonym zakresie — według szacunku z audytu przy $K=360$ dla $p=5$ potrzeba ok. $18\,100$ cyfr, dlatego części Choi nie wolno odtwarzać trajektorią $p$-adyczną z modułu) oraz `numerics/ch4_choi_exact_run.py` (dokładne współczynniki wymierne, punkty kontrolne; dostępne: `_choi_cfrac_K60.txt`, `_census_p101_K60.json`, `_census_p101_K100.json`). Wiersze Tablicy 3 „independent exact re-check" nie mają skryptu w repozytorium (skrypty sprawdzające leżą poza nim). **Nie odtworzone:** spis kanału B do $m\le800$ (liczby 45/21/11/8/2 w `obs:FC-census`), „no odd numerator event" do $m\le800$ oraz zakres $p\le10^4$; skrypt autora odwołuje się do punktu kontrolnego `numerics/_q5_c1levels_ckpt.json`, który nie istnieje — do uzupełnienia lub oznaczenia zakresu przez autora.

## D. Propozycje strukturalne — **zastosowane 2026-12-18** (decyzją autora)

- Zamiana kolejności twierdzeń o zliczaniu luk i o zerach rzeczywistych (`thm:gap-counts` jest teraz 2.11, `thm:zst-realzeros` 2.12);
- Uwaga `rem:rho-Cn` (szereg $\rho$, dawne równanie (86)) przeniesiona w całości, razem z dowodem, bezpośrednio przed twierdzenie `thm:triple` (które przenumerowało się z 2.6 na 2.7); wskaźnik „of Remark" w dowodzie usunięty jako zbędny;
- `prop:yo-constants` (3.2) nad `obs:yo-ladder` (3.3); zdanie numeryczne przeniesione na koniec obserwacji;
- rozdz. 1: zmiana kolejności bloków; podział akapitu po lemacie 2.14 już istniał; kolejność w rozdz. 3.

## C. Potencjał badawczy (poza zakresem napraw)

1. Gęstość zer $\zst$ przy prawej krawędzi; największy rząd PF jądra $\varrho$ i najmniejszy minor, przy którym odpada (ścisłe $\mathrm{PF}_3$: udowodnione, `thm:pf3-strict`; nie-$\mathrm{PF}_4$: certyfikat numeryczny).
2. Pas o rosnącej szerokości w argumencie Rouchégo dla zer zespolonych.
3. Nierówność no-beater dla wszystkich $m$ (obecnie: dokładnie do $m=300$).
4. Krotności zer $\zst$ z $\Re s>1$ i pytanie, czy leżą one wzdłuż jednej prostej.
5. Układ zer przy sprzężonych parametrach $a=1+s$, $z=s$ (nowe zagadnienie wg R19 §5).

Prawo znaku licznika $\num_m$ jest udowodnione (`thm:triple`(iii)) i nie jest już punktem badawczym.
Uwaga 2.17 (`rem:conjC`): słaba jednoimodalność w dużych nieparzystych lukach jest **fałszywa** — $\zst'$ ma co najmniej trzy zera w każdej nieparzystej luce o numerze $k\ge80705$ (przemienne punkty $161408$, $161409$); tekst został poprawiony, dowód negacji do przejrzenia przez autora.

### E. Reprezentacje stałych $\gamma_n^*$ poza tekstem (analiza 2026-12-18, decyzja autora: punkt 1 w tekście, reszta tutaj)

Punkt 1 (funkcja Bineta i pełna monotoniczność $\log\gstar$) **został dodany do tekstu** jako `rem:binet` w `ch1_master.tex`
(bezpośrednio po dowodzie `thm:bernstein`). Punkty 2–6 poniżej są zweryfikowane numerycznie, ale nie zostały wpisane do monografii; punkt 7 został wpisany do tekstu 2026-12-20 (patrz niżej);
skrypty sprawdzające leżą poza repozytorium (`%TEMP%\opencode\stieltjes_final.py`, `stieltjes_final2.py`, `binet2.py`, `em_deriv.py`, `hyp5b.py`).
Oznaczenia: $w:=1/\gstar$, $R(s):=\zst(s)-\zeta(s)=\sum_{k\ge1}k^{-s}(w(k)-1)$ (holomorficzna dla $\Re s>0$), $\gamma_n^*=(-1)^nR^{(n)}(1)+\gamma_n$.

2. **Abel–Plana dla $R(s)$ i $\gamma_n^*$** (odpowiednik wzoru Jensen–Franela dla $\gamma_n$):
   $$R(s)=G(s)+\frac{w(1)-1}{2}+i\int_0^\infty\frac{(w(1+iy)-1)(1+iy)^{-s}-(w(1-iy)-1)(1-iy)^{-s}}{e^{2\pi y}-1}\,dy,\qquad G(s)=\int_1^\infty x^{-s}(w(x)-1)\,dx,$$
   $$\gamma_n^*=\gamma_n+\delta_{n0}\frac{w(1)-1}{2}+I_1(n)-I_2(n),\quad I_1(n)=\int_1^\infty(w(x)-1)(\log x)^n\frac{dx}{x},\quad I_2(n)=-i\int_0^\infty\frac{\ImE\big[(w(1+iy)-1)(\log(1+iy))^n/(1+iy)\big]}{e^{2\pi y}-1}\,dy .$$
   (Należy pamiętać: $(-1)^n$ siedzi już w $R^{(n)}(1)$, więc wzór nie ma dodatkowego $(-1)^n$.)
   Zgodność: $1.1\cdot10^{-17}$ ($n=0$) … $3.7\cdot10^{-14}$ ($n=4$). Całka $I_1$ w zmiennej $x=e^t$ plus analityczny ogon ($d_1=-1/12$, $d_2=1/288$, $d_3=139/51840$);
   $I_1(n)$ to dokładnie „drabina” \eqref{eq:gamstar-ladder} po wymianie sumy i całki: $I_1(n)=n!\sum_jd_jj^{-n-1}$ (szereg Stirlinga w $G$), stąd `eq:gamstar-gevrey`.
   Ocena: poprawne i użyteczne, ale korygujące tylko istniejące już w tekście odpowiedniki $R(s)$.

3. **Jawny wniosek z `cor:diff-unpacked` (typu Bose–Stieltjes):**
   $$\gamma_n^*=\gamma_n-\frac{(-1)^n}{\pi}\ReE\int_0^\infty e^{-2\pi\xi}\,\gstar(-i\xi)\,S_n(\xi)\,d\xi,\qquad S_n(\xi)=\sum_{k\ge1}\frac{(-\log k)^n}{k(k-i\xi)},$$
   ze zgodnością $4\cdot10^{-12}$ ($n=0$) … $2\cdot10^{-10}$ ($n=2$). Jądro nie zależy od $n$, a $S_n$ resumuje $\zeta^{(n)}(j+2)$.
   Ocena: formalnie ładne, ale to tylko pochodna istniejącego wniosku; nie wnosi nowej struktury.

4. **Postać „piłokształtna” Eulera–Maclaurina:** $R(s)=G(s)+\frac{w(1)-1}{2}+A(s)-sB(s)$, gdzie $A,B$ to całki z resztą EM
   (wariant pochodny: $\gamma_n^*=\gamma_n+\delta_{n0}\frac{w(1)-1}{2}+I_1(n)+A_n-B_n+nB_{n-1}$); zgodność $1.6\cdot10^{-13}$ ($s=2$),
   $3.3\cdot10^{-12}$ ($s=1.5$), $10^{-11}$…$10^{-9}$ dla pochodnych. Ocena: poprawne, ale mało interesujące (powolna zbieżność, brak struktury).

5. **Hipoteza (CM dla $u=1-1/\gstar$):** $u(x)=1-w(x)$ jest całkowicie monotoniczna na $(0,\infty)$, tj. $w=1/\gstar$ jest funkcją Bernsteina,
   $$u(x)=\int_0^\infty e^{-xt}\,d\mu(t),\qquad\text{więc}\qquad R(s)=-\int_0^\infty \Li_s(e^{-t})\,d\mu(t)\quad(\Re s>1),$$
   gdzie $\Li_s(e^{-t})=\sum_{k\ge1}e^{-kt}k^{-s}$; $\gamma_n^*$ byłyby wtedy momentami $(-\log)^n$ odpowiednio przesuniętej miary $\mu$.
   Dowód analityczny: brak; miara $\mu$ nie jest jawna. **Numerycznie:** $(-1)^ku^{(k)}(x)>0$ dla $k\le6$, $x\in[0.05,30]$;
   nowy test z 2026-12-18 (`hyp5b.py`, dps 80): dla każdego $x\in\{1/16,1/4,0.4,0.7,1,2,4\}$ ciąg $n_k(x)=(-1)^kx^ku^{(k)}(x)$ jest dodatni
   oraz macierze Hankela $H=(n_{i+j})$, $H'=(n_{i+j+1})$ rozmiaru $25\times25$ są PSD (minimalne pivoty $2\cdot10^{-2}$…$1.5\cdot10^{-1}$, dobrze uwarunkowane),
   co jest warunkiem koniecznym istnienia miary na $[0,\infty)$. Kontrola metody: $u=1/(1+x)$ (CM) przechodzi, $u=1-e^{-1/x}$ w $x=1$ (nie CM, $u''<0$) jest wykrywane.
   Dla $x=10$ macierze są źle uwarunkowane numerycznie w dps 80 (pivoty rzędu $10^{38}$) — wynik nierozstrzygnięty, wymaga wyższej precyzji.
   Uwaga ogólna: $u=1-e^{-\mu}$ z $\mu$ CM **nie** gwarantuje CM dla $u$ (kontraprzykład: $\mu=1/x$), więc hipoteza nie jest trywialna.
   **Kontrola wysoko rzędowa 2026-12-18 (`hyp5f.py`, `hyp5g.py`, `hyp5e.py`, `hyp5h.py`; dps 150/300/600, macierz po normalizacji przekątnej $D H D$):**
   dla $x\in\{1/16,\dots,4\}$, $N=25$ obie macierze $H,H'$ są PSD z pivotami $\approx3.6\cdot10^{-14}$ (skala $4^{-N}$, czyli „zdrowa” miara);
   dla $x=10$ i $20$ przy $N=20$ macierz $H'$ ma **ujemny** pivot $-3.5\cdot10^{-10}$ (przy dodatnich pivotach rzędu $10^{-11}$),
   stabilny co do 12 cyfr przy wzroście precyzji — to nie błąd zaokrągleń. Wszystkie minory $2\times2$ ($H$ i $H'$, $k\le57$) są jednak dodatnie ($\ge1.7\cdot10^{-2}$ względnie),
   a momenty do $k=35$ potwierdzone niezależnie całką Cauchy'ego na okręgu $|z-10|=5$.
   **Wniosek: numeryczne świadectwo jest przeciwko hipotezie 5** (naruszenie jest jednak malutkie i niemonotoniczne w $x$: $x=5,6,7$ i $10,20$ odpadają, $x=4,8,9$ przechodzą przy $N=20$), więc werdykt „prawie na pewno fałszywa, do potwierdzenia analitycznego”.
   **Rodzina $u_t=1-\gstar^{-t}$:** CM dla $t\le2$ (test $N=15$, $x=1$), dla $t=3$ złamany jest już znak pewnego $u_t^{(k)}$ ($13\le k\le32$). Próg z warunku $t\mu''\le t^2\mu'^2$ (drugiej pochodnej) to $\inf_x\mu''/\mu'^2\approx2.32$; granica $x\to0^+$ daje $2$.

6. **Porażki / ślepe uliczki:** tożsamość $\zst(s)=\sqrt{2\pi}\int_0^\infty b(x)x^{1/2-s}dx$ jest **fałszywa** (przemienne $\rho\ne\Lap[b]$);
   $\sum_jd_j\zeta^{(n)}(j+1)$ po wszystkich $j$ jest rozbieżny — uczciwa jest tylko skończona drabina `eq:gamstar-ladder`.

7. **Przenoszenie klasycznych reprezentacji $\gamma_n$ (Wikipedia: Jensen–Franel, Hermite, Fermi, cosh², Cauchy, Israilov, Connon–Blagouchine–Coppo, Gregory) na $\zst$** (analiza 2026-12-18; korekta błędów i wpisanie do tekstu 2026-12-20):
    każdy klasyczny wzór powstaje z formuły sumacyjnej zastosowanej do $\sum k^{-s}$; ta sama formuła działa na $R(s)=\sum k^{-s}(w(k)-1)$, bo $w(k)-1=O(1/k)$.
    **Stan:** materiał **został wpisany do monografii** jako `sec:muphi-star`, `sec:divisor-star`, `sec:growth-star` i `sec:hurst` na końcu `ch2_zst.tex`
    (oraz nowe wiersze `tab:analogs`). Poniższe punkty odnotowują błędy pierwotnej analizy i ich korekty; obowiązują wartości z tekstu.
    - **Gwiazdkowy wzór Hermite'a i stałe Hurwitza–Stieltjesa gwiazdkowe $\gamma_n^*(a)$** (`prop:hurst-stieltjes`, `eq:gamstar-a-hermite`):
      $\gamma_n^*(a)=\gamma_n(a)+\int_0^\infty f_a(u)\,du+\frac{f_a(0)}2+i\int_0^\infty\frac{f_a(iy)-f_a(-iy)}{e^{2\pi y}-1}dy$, $f_a(u)=\frac{(\log(u+a))^n(w(u+a)-1)}{u+a}$.
      Zgodność szeregu `eq:gamstar-a-series`, drabiny `eq:gamstar-a-ladder` i wzoru Hermite'a: co najmniej $15$ cyfr dla $a\in\{\tfrac13,\tfrac12,1,\tfrac32,2\}$, $n\le3$.
      Pierwotna rozbieżność $10^{-4}$…$10^{-3}$ **nie była cechą wzoru**, lecz błędem `mp.quad` na przedziale $[10,\infty]$ (całka Abel–Plany);
      po całkowaniu z jawnym ogonem zgodność $\le5.2\cdot10^{-16}$. Rekurencja $\gamma_n^*(a+1)=\gamma_n^*(a)-(\log a)^nw(a)/a$ to `eq:gamstar-a-recurrence`.
    - **Wzór Cauchy'ego na okręgu $|s-1|=1$ nie przenosi się** (biegun $\zst$ w $s=0$ leży na okręgu, promień zbieżności $=1$).
      Wersja z odjętym biegunem na okręgu $r<1$ **jest liczona i zgodna** (to jedna z dróg w `ex:hurst-values` i `ex:hurst-c-values`).
    - **Odpowiednik Lercha**: tożsamość $\partial_s\zeta(0,a)=\log\Gamma(a)-\tfrac12\log2\pi$ żyje w **$c_1(a)$** (współczynnik przy $s$ w rozwinięciu Laurentego w $s=0$),
      **nie** w $c_0(a)$; poprawki to $\gamma_1(a)/12$ i suma resztowa (`prop:hurst-laurent`, `eq:hurst-c1`). Dla dużego $a$:
      $\Delta(a)=c_1(a)-\partial_s\zeta(0,a)=-\frac{(\log a)^2}{24}+\frac{11\log a-1}{288a}+O\bigl(\frac{(\log a)^2}{a^2}\bigr)$ (`eq:hurst-delta-asym`).
    - **Brak wzoru duplikacji**: $w(2x)=w(x)^2\sqrt x\,\Gamma(x)/\Gamma(x+\tfrac12)$ (`eq:hurst-w2x`), więc
      $\zst(s,a)-2^{-s}[\zst(s,\tfrac a2)+\zst(s,\tfrac{a+1}2)]=\tfrac1{12}\zeta(s+1,a)+O(\zeta(\sigma+2,a))\ne0$ (`rem:hurst-duplication`).
    - **Gwiazdkowa eta przesunięta** $\eta_*(s,a)=\sum_{k\ge0}(-1)^k(k+a)^{-s}w(k+a)$ (dla $a=1$ daje dokładnie `eta_*` z tekstu, bez zmiany znaku);
      naprzemienny Abel–Plana ma jądro $\tfrac1{2\sinh\pi y}$ (nie Fermiego). **Tożsamość $\eta_*(s)=(1-2^{1-s})\zst(s)$ jest fałszywa.**
      Poprawna jest wersja z dwuskalowym defektem $D(s)=\sum_{k\ge1}(w(k)-w(2k))k^{-s}$ (meromorficzna, bieguny $1-j$, $j\ge1$, o resztach $d_j(1-2^{-j})$):
      $\eta_*(s)=(1-2^{1-s})\zst(s)+2^{1-s}D(s)$, $D(1)=-0.06353687332431569145\ldots$, $\eta_*(1)=\log2+D(1)=0.62961030723562961766\ldots$ (`prop:hurst-eta`).
    - **Sumy $\sum(\zst(n)-1)$ rozbiegają się** (bo $\zst(n)\to w_1\ne1$). Poprawna rodzina odejmuje $w_1=w(1)=\sqrt{2\pi}/e=0.92213700889578911688\ldots$:
      $\sum_{n\ge2}(\zst(n)-w_1)=0.97111365994778011851\ldots$, $\sum_{n\ge2}(-1)^n(\zst(n)-w_1)=0.48818175484801108579\ldots$,
      $\sum_{n\ge1}(\zst(2n)-w_1)=0.72964770739789560215\ldots$ (`prop:hurst-sums`, `ex:hurst-sums`).
    - **cosh² (Blagouchine) nie przenosi się przez proste podstawienie** $w(\tfrac12+ix)$: różnice $7.6\cdot10^{-2}$ ($n=0$), $8.2\cdot10^{-2}$ ($n=1$).
    - Szeregi dwumianowe/Gregory'ego/Hardy'ego: formalnie przenoszą się, nie testowane (wolna zbieżność, silna kancelacja).

8. **Punkty otwarte pozostawione w nowych podrozdziałach (2026-12-20)**, do ewentualnej dalszej pracy:
     - `thm:divisor-mellin` (tozamosc iloczynowa Mellina) **jest udowodniona dla Re s > 1** (2026-12-20; dowod przez tw. Tonellego: iloczyn dwoch całek Mellina, podstawienie v = t u, zamiana rzedu calkowania, wszystko nieujemne i skonczone). Poprzednia wersja byla oznaczona jako formalna, bo subagent szedl przez rozwiniecie (e^{v/h}-1)^{-1} = suma e^{-mv/h}, ktore nie jest potrzebne.
       **Otwarta pozostaje** tylko asymptotyka jadra W(v) przy v -> 0+ (`conj:divisor-Q-asym`; kappa_W = gamma*_0 - gamma - 2 log 2, c^W_{1/2} = -(2/3) sqrt(pi) zeta(1/2)): kappa_W nie ma wyprowadzenia, c^W_{1/2} pochodzi heurystycznie od rho_{W_0}(t) = (2t)^{-1/2} - 2/3 + O(t^{1/2}).
    - `cor:muphi-phi` ($\Phi^*(x)=\Omega_\pm(x^b)$) jest warunkowe wobec hipotezy (H): $\zst$ bez zer w pasie $0<\Re s\le\Theta_*-1$; numerycznie brak zer dla $|\Im s|\le300$ (`obs:muphi-H`), bez dowodu.
    - Pełna uniwersalność Voronina dla $\zst$ nie jest udowodniona; udowodniona jest tylko wersja z ustaloną tolerancją (`rem:growth-universality`).
    - Problem dywizorów gwiazdkowych: jedyna udowodniona ocena to $O(\sqrt x\log x)$; brak wzoru sumacyjnego Voronoi dla $\sigma_*$ (`thm:divisor-star`(v)).
     - W `prop:growth-lindelof-moments` klasyczne wyniki sa teraz cytowane: dodano pozycje `Titchmarsh1986`, `Ingham1926`, `HardyLittlewood1923`, a takze `Voronin1975`, `Bagchi1981`, `Landau1909`, `Hurwitz1882` (2026-12-20).
     - Skrypty liczbowe dla nowych podrozdzialow **zostaly skopiowane do numerics/** (prefiks `ch2_`: `ch2_zst_common.py`, `ch2_star_*.py`, `ch2_prod_*.py`, `ch2_lindelof_grid.py`, `ch2_meansquare*.py`, `ch2_afe_*.py`, `ch2_stieltjes_check.py`, `ch2_left_halfplane.py`, `ch2_hurst_*.py`), uruchomione i odwzorowane na liczby w tekscie. Przy przenoszeniu poprawiono bledy skryptow roboczych (klasyczne sito tylko do sqrt(N), waga w(n) w float64, falszywy ogon e_1 <= 1/(180 n^3), D(1), suma naprzemienna, przesuniecie o 1 w szeregu Eulera-Hassego `eq:hurst-eta-hasse`) i zaktualizowano wartosci w tekscie (m.in. M(10^7) = 1037, M*(10^7) = 2254.66...).
    - Skrypty liczbowe dla nowych podrozdziałów leżą poza repozytorium (`%TEMP%\opencode\`) **zostały skopiowane do `numerics/`** (prefiks `ch2_`: `ch2_zst_common.py`, `ch2_star_*.py`, `ch2_prod_*.py`, `ch2_lindelof_grid.py`, `ch2_meansquare*.py`, `ch2_afe_*.py`, `ch2_stieltjes_check.py`, `ch2_left_halfplane.py`, `ch2_hurst_*.py`) i przetestowane; uwagi liczbowe w tekście wskazują skrypty. Przy przenoszeniu poprawiono błędy skryptów roboczych (sito klasyczne, float64 waga w(n), błędny ogon e₁, D(1), suma naprzemienna, przesunięcie o 1 w szeregu Eulera–Hassego `eq:hurst-eta-hasse`) i zaktualizowano wartości w tekście.
