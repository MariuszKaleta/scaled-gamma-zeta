# Ocena badawcza i redakcyjna po R28

Stan monografii: `8ba785b`, 171 stron PDF. Najważniejszy wynik to dowód równości z pytania `prob:Theta-exact`: dokładna prawa krawędź zer to zero skręcenia Liouville’a. Dowód jest analityczny. Niezależne obliczenie przedziałowe daje dodatkowo wąski przedział dla pierwiastka.

## 1. Prawa krawędź zer: $\Theta_*=\sigma_0$

W tym punkcie $Z_\chi(s)=\sum_n w(n)\chi(n)n^{-s}$ i $\zeta_\chi(s)=\sum_n\chi(n)n^{-s}$ dla charakteru $\chi$ o fazach na liczbach pierwszych oraz $w(n)=1/\Gamma^*(n)$. Piszemy $\lambda$ dla charakteru Liouville’a, więc $Z_\lambda=F_{\mathrm L}$ w notacji pracy. Przy $\sigma>1$ połóżmy

$$
H_\chi(\sigma)=1-\frac{Z_\chi(\sigma)}{\zeta_\chi(\sigma)}
=\frac1{12}\frac{\zeta_\chi(\sigma+1)}{\zeta_\chi(\sigma)} B_\chi(\sigma),\qquad
B_\chi(\sigma)=1+\sum_{n\ge1}b(n)\chi(n)n^{-\sigma}.
$$

Tu $a(n)=12(1-w(n))-1/n$ oraz $b=a*(\mu/\mathrm{id})$, gdzie drugą funkcją splotu Dirichleta jest $n\mapsto\mu(n)/n$. Pokazujemy, że $(\log|H_\chi|)(\sigma)$ osiąga maksimum dokładnie dla $\chi=\lambda$, a $H_\lambda(\sigma)$ maleje od $+\infty$ do $1-w(1)<1$. Stąd równanie $H_\lambda(\sigma)=1$ ma jeden prosty pierwiastek $\sigma_0>1$ i dla $\sigma>\sigma_0$ wszystkie skręcenia $Z_\chi(\sigma)$ są niezerowe.

### 1.1. Dwa oszacowania współczynników

Z reszt w formule Bineta i z $u=\log\Gamma^*(n)$ mamy $0<u<1/(12n)$ oraz $0<1/(12n)-u<1/(360n^3)$. Nierówność $0<u-(1-e^{-u})\le u^2/2$ daje

$$
0<-a(n)<\frac{1}{24n^2}+\frac{1}{30n^3}\le\frac{3}{40n^2}.
\tag{1}
$$

Do najmniejszej liczby pierwszej przydaje się mocniejsza informacja o reszcie. Niech $u_0=1/(12n)$. Piszemy $u=u_0-1/(360n^3)+r$ z $0<r<1/(1260n^5)$ oraz $12(1-e^{-u})=12u-6u^2+2u^3-r'$ z $0<r'<u^4/2$. Wtedy

$$
a(n)=-\frac{1}{24n^2}-\frac{139}{4320n^3}+\varepsilon_n,\qquad
|\varepsilon_n|<\frac{1}{80n^3}.
\tag{2}
$$

Dokładnie $\varepsilon_n=12r+6(u_0^2-u^2)-2(u_0^3-u^3)-r'$. Z $u_0-u<1/(360n^3)$ dostajemy
$$
-\frac{1}{8640n^5}-\frac{1}{41472n^4}
<\varepsilon_n<\frac{1}{105n^5}+\frac{1}{360n^4}.
$$
Obie granice dają (2) dla każdego $n\ge1$.

Z (1) oraz $\sum_d |\mu(d)|/d^2=15/\pi^2$ wynika $\sum_n |b(n)|/n<0.14$. Użycie dokładniejszej pierwszej nierówności w (1) daje
$$
\sum_n\frac{|b(n)|}{n}\le\frac{15}{\pi^2}\left(\frac{\zeta(3)}{24}+\frac{\zeta(4)}{30}\right)<0.10.
\tag{3}
$$
W szczególności $0.90<|B_\chi(\sigma)|<1.10$. Oceny liczbowe poniżej używają wyłącznie $3.14<\pi<22/7$, $\zeta(3)<1.21$ i $\zeta(4)<\zeta(3)$.

### 1.2. Kontrola faz w $B_\chi$

Oznaczmy przez $\Omega(n)$ liczbę czynników pierwszych z krotnościami, a przez $v_p(n)$ wykładnik $p$ w $n$. Użyjmy momentów bezwzględnych

$$
M_p(\sigma)=\sum_n |b(n)|n^{-\sigma}\Omega(n)v_p(n),\qquad
A_p(\sigma)=\sum_n |b(n)|n^{-\sigma}v_p(n)\le M_p(\sigma).
$$

**Dla $p\ge3$.** Majoranta splotowa $|b(n)|\le(3/40)\sum_{dm=n}|\mu(d)|/(d m^2)$ z (1) sprowadza $M_p(1)$ do rozkładu na niezależnych liczbach $d,m$ z wagami $|\mu(d)|d^{-2}$ i $m^{-3}$. Czynnik normalizujący wraz ze stałą $3/40$ jest mniejszy od $0.14$. Wykładniki przy różnych liczbach pierwszych są niezależne: dla $v_p(d)$ jest to rozkład Bernoulliego z parametrem $1/(p^2+1)$, dla $v_p(m)$ rozkład geometryczny z ilorazem $p^{-3}$. Średnia łączna $\Omega$ jest mniejsza od $0.73$, bo
$$
\sum_p\left(\frac{1}{p^2+1}+\frac{1}{p^3-1}\right)
\le\frac15+\frac17+\frac1{26}+0.24+\frac{27}{26}\left(\frac78\zeta(3)-1\right)<0.73.
$$
Dla liczby pierwszej $p$ średnia wykładnika to $1/(p^2+1)+1/(p^3-1)$, a wariancja wynosi co najwyżej $p^{-2}+p^3/(p^3-1)^2$. Iloczyn średnich plus ta wariancja daje
$$
pM_p(1)\le 0.14\left[0.73\left(\frac13+\frac3{26}\right)+\frac13+\left(\frac9{26}\right)^2\right]<0.11.
\tag{4}
$$

**Dla $p=2$.** W splocie zachowujemy rzeczywiste odejmowanie dwóch składników z $d$ nieparzystym i z $d$ parzystym. Dla $k\ge1$, $m$ nieparzystego,
$$
b(2^km)=\sum_{d\mid m}\frac{\mu(d)}d\left(a(2^km/d)-\tfrac12 a(2^{k-1}m/d)\right).
$$
Z (2) dostajemy dla $y=2^km/d$
$$
|a(y)-\tfrac12 a(y/2)|\,y^2
\le |1/24-139/(1440y)|+1/(16y).
$$
Dla $y\ge2$ prawa strona jest funkcją wypukłą w $1/y\in[0,1/2]$. Na pierwszym końcu ma wartość $1/24$, a na drugim $|1/24-139/2880|+1/32=109/2880<1/24$, więc nie przekracza $1/24$.

Waga splotowa dla $M_2(1)$ jest teraz majoryzowana przez $(1/24)\,2^{-3k}|\mu(d)|d^{-2}u^{-3}$, gdzie $d,u$ są nieparzyste, a $m=du$. Ich czynnik normalizujący to $(12/\pi^2)(7/8)\zeta(3)$. Średnia $\Omega(d)+\Omega(u)$ jest mniejsza od $0.302$ (usuń składniki dla $p=2$ z powyższej sumy i oceń przez $0.24+(27/26)((7/8)\zeta(3)-1)$). Zatem, pisząc $q=1/8$,
$$
2M_2(1)\le \frac{24}{\pi^2}\frac{7\zeta(3)}{8}\frac1{24}
\left[\frac{q(1+q)}{(1-q)^3}+0.302\frac{q}{(1-q)^2}\right]<0.056.
\tag{5}
$$
Ponieważ $p\mid n$ w każdym składniku $M_p$, mamy ogólnie $M_p(\sigma)\le p^{1-\sigma}M_p(1)$.

Zapiszmy $\chi(p)=-e^{i\theta_p}$, $x_p=1-\cos\theta_p$. Po wydzieleniu znaków $\lambda(n)$ szereg dla $B_\chi$ ma rzeczywiste współczynniki, więc w kwadracie modułu można brać cosinusy różnic faz. Dla całkowitego wektora $\nu$ o skończonym nośniku,
$$
1-\cos\langle\nu,\theta\rangle\le
\left(\sum_p|\nu_p|\right)\sum_p|\nu_p|x_p
$$
przez nierówność trójkąta dla $|1-e^{i\langle\nu,\theta\rangle}|$, rozpisaną na $\sum_p|\nu_p|$ czynników, i Cauchy’ego–Schwarza. Podstawiamy $\nu=v(n)-v(m)$ (wektor różnic wykładników liczb pierwszych). Wtedy $\sum_p|\nu_p|\le\Omega(n)+\Omega(m)$ i $|\nu_p|\le v_p(n)+v_p(m)$. Przy $u_n=|b(n)|n^{-\sigma}$ dla $n>1$ i $u_1=1+b(1)>0$:
$$
\bigl||B_\chi|^2-|B_\lambda|^2\bigr|
\le \sum_p 2\left[M_p\sum_n u_n+A_p\sum_n u_n\Omega(n)\right]x_p.
$$
Mamy $\sum_n u_n\le1.10$ z (3) oraz $\sum_n u_n\Omega(n)<0.14\cdot0.73<0.103$ z dowodu (4). Ponieważ $A_p\le M_p$ oraz $2(1.10+0.103)/0.90^2<3$, z $\log(1+x)\le x$ i (3) wynika
$$
\log\frac{|B_\chi|^2}{|B_\lambda|^2}\le 3\sum_p M_p(\sigma)x_p.
\tag{6}
$$

### 1.3. Maksimum torusowe i jedyność przecięcia

Dla $r=p^{-\sigma}$ i $R_p=r/p$ czynnik Eulera ilorazu $\zeta_\chi(\sigma+1)/\zeta_\chi(\sigma)$ ma kwadrat modułu
$(1+r)^2(1-\mathcal A x_p)/[(1+R_p)^2(1-\mathcal B x_p)]$, gdzie
$\mathcal A=2r/(1+r)^2>\mathcal B=2R_p/(1+R_p)^2$. W porównaniu z $\lambda$ strata logarytmiczna wynosi co najmniej $(\mathcal A-\mathcal B)x_p$. Dla $p\ge3$ różnica $\mathcal A-\mathcal B$ wynosi co najmniej $(11/24)r$, bo $r\le 1/3$. Dla $p=2$ wynosi co najmniej $(56/225)r$: funkcja $2/(1+r)^2-1/(1+r/2)^2$ maleje na $[0,1/2]$ i ma tę wartość przy $1/2$. Współczynnik z (6) jest nie większy niż $0.33r$ dla $p\ge3$ i $0.171r$ dla $p=2$, więc każdy $x_p>0$ daje ścisłą stratę. Wszystkie rachunki są w bezwzględnie zbieżnych szeregach dla $\sigma>1$; (3)–(5) uzasadniają też sumowanie oszacowań. To dowodzi $|H_\chi(\sigma)|\le H_\lambda(\sigma)$, z równością tylko dla $\lambda$.

Na osi rzeczywistej $B_\lambda>0$. Pochodna logarytmu czynnika Eulera w $H_\lambda$ wynosi
$$
-(\log p)\frac{r(1-1/p)}{(1+r)(1+r/p)},
$$
więc jest co najwyżej $-(4/15)r\log p$. Z drugiej strony $|B'_\lambda/B_\lambda|\le(1/0.90)\sum_p A_p(\sigma)\log p\le (0.11/0.90)\sum_p r\log p$. Stąd $H_\lambda'<0$. Granice to $+\infty$ przy $\sigma\downarrow1$ (iloraz $\zeta_\lambda(\sigma+1)/\zeta_\lambda(\sigma)$, przy $\zeta_\lambda(s)=\zeta(2s)/\zeta(s)$) i $1-w(1)$ przy $\sigma\to\infty$. To dowodzi istnienia i prostoty $\sigma_0$ analitycznie. Ponadto $|\zeta_\chi|\ge\zeta_\lambda$ przez każdy czynnik Eulera, zatem dla $\sigma>\sigma_0$:
$$
|Z_\chi(\sigma)|=|\zeta_\chi(\sigma)|\,|1-H_\chi(\sigma)|
\ge\zeta_\lambda(\sigma)(1-H_\lambda(\sigma))=F_{\mathrm L}(\sigma).
$$
Minimum jest osiągane na torusie dla $\lambda$ (a infimum po $t$ wynosi to samo). W $\sigma_0$ istnieje zero skręcenia Liouville’a; argument Kroneckera i Rouchégo z `prop:abscissae`(iii) aproksymuje je zerami właściwej funkcji. Ostatecznie
$$
\boxed{\Theta_*=\sigma_0}\,,\qquad
1.0326194781<\sigma_0<1.0326194786.
$$
Przedział nie jest potrzebny w dowodzie jakościowym. Otrzymano go osobno z sumy po $n\le5000$ po wydzieleniu wyrazu $-1/(12n)$: reszta wag ma moduł $\le1/(160n^2)$ z (1), ogon $\le 1/(320\cdot5000^2)$ dla $\sigma>1$. Wartości $\zeta$ w ilorazach obliczono przez Eulera–Maclaurina przy $K=600$, z resztą po członie $B_4$ ograniczoną przez $s(s+1)(s+2)K^{-s-3}/720$ dla rzeczywistego $s>1$. Przedziały dla $F_{\mathrm L}$ na końcach, w jednostkach $10^{-9}$, to odpowiednio $[-0.497,-0.246]$ i $[0.230,0.481]$ (zaokrąglenia na zewnątrz). Nierówność dla modułów sprawdzono też numerycznie na kilku zestawach faz małych liczb pierwszych przy $\sigma=1.001$, $\sigma_0+10^{-6}$, $1.1$ i $2$.

**Co dalej.** Jest to wynik o $\zeta_{\Gamma^*}$. Naturalnym następnym pytaniem jest tempo zaniku gęstości zer przy ustalonej już krawędzi, np. przez funkcję Jensena (por. `notes/archive/REFEREE_R19.md`, §5.2). Osobny temat to trwałość powyższego argumentu w rodzinie wag $\Gamma^*(n)^{-\alpha}$. Dla małych $\alpha>0$ samo skręcenie Liouville’a ma analityczną gałąź zer
$$
\sigma_0(\alpha)=1+c\alpha+O(\alpha^2),\qquad c=\frac1{\zeta(2)}\sum_{n\ge1}\frac{\lambda(n)\log\Gamma^*(n)}{n}=0.0320673\ldots>0.
$$
Twierdzenie o funkcji uwikłanej stosuje się do $\zeta(2s)/\zeta(s)+\sum_n\lambda(n)(e^{-\alpha\log\Gamma^*(n)}-1)n^{-s}$ przy $(s,\alpha)=(1,0)$. Pochodna po $s$ to $\zeta(2)$; po $\alpha$ to minus szereg w liczniku. Znak licznika jest dodatni już z dolnego ograniczenia $\zeta(4)/(12\zeta(2))-\zeta(4)/360$ (Binet). Wartość liczbowa uwzględnia cały szereg. Jest to punkt zaczepienia dla osobnej pracy o deformacji $\alpha$. Dalszym celem byłoby wykazanie, dla jakiego przedziału $\alpha$ gałąź $\sigma_0(\alpha)$ wyznacza prawą krawędź.

W obecnej monografii krótszym zadaniem jest domknięcie `thm:E-nonvanishing` na $[0,3]$ (`notes/OPEN_ITEMS.md`, A5). Poza wątkiem analitycznym najbardziej konkretny problem to prawo $5$-adyczne dla wszystkich $m$: z `eq:G-gap` wynika, że wystarczy dowieść ścisłej nierówności przeniesień dla każdej konkurencyjnej partycji. Wartość tego celu polega na przejściu od skończonego spisu do wzoru ogólnego.

## 2. Sekcja 2.10: dwa krótkie dowody w miejsce heurystyk

**Dzielniki (`thm:divisor-star`, `rem:divisor-delta`).** Niech $r_n=w(n)-1$ i $D(x)=\sum_{n\le x}d(n)$. Wystarczy przekształcenie, które jest już w tekście, oraz jawna majoranta $|r_n|<1/(12n)$:
$$
S(x)-D(x)=\sum_{n\le x}r_n\lfloor x/n\rfloor
=xR(1)+O(\log x),\qquad R(1)=\sum_n r_n/n=\gamma_0^*-\gamma.
$$
Błąd przejścia do $x/n$ jest $\le\sum_{n\le x}|r_n|$, a błąd dopełnienia szeregu $\le x\sum_{n>x}|r_n|/n=O(1)$. Zatem dla normalizacji obu reszt użytej w monografii $\Delta_*(x)=\Delta_{\mathrm{cl}}(x)+O(\log x)$. W szczególności klasyczne oszacowanie $O(\sqrt{x})$ już przez to przenosi się, podobnie każde klasyczne oszacowanie o błędzie większym od $\log x$. Stwierdzenie o braku poprawy w `thm:divisor-star`(v) można zastąpić tym rachunkiem. Osobno, różnica reszt nie jest $O(1)$: jej skok w $N=\prod_{p\le y}p$ jest
$$
\sum_{d\mid N}r_d=-\tfrac1{12}\prod_{p\le y}(1+1/p)+O(1),
$$
z $r_d=-1/(12d)+O(d^{-2})$ i $\sum_d d^{-2}<\infty$. Iloczyn rozbiega się. Mała różnica na siatce do $10^6$ jest obserwacją skończonego zakresu. Głębszy temat, jeśli rozwijać tę sekcję: wtórna reszta jest związana z klasyczną sumą $\sum_{n\le x}\sum_{d\mid n}d^{-1}$, ponieważ odjęcie pierwszego członu Stirlinga pozostawia korektę $O(1)$ po usunięciu jej wyrazu liniowego.

**Jądro $\mathcal W$ (`conj:divisor-Q-asym`).** W `thm:divisor-mellin` transformata wynosi
$$
M(s)=\frac{\Gamma(s)\Gamma(s-\tfrac12)}{\sqrt{2\pi}}\,\zeta(s)\zeta_{\Gamma^*}(s).
$$
Jądro jest ciągłe na $v>0$, całkowalność z wagą Mellina daje to twierdzenie, a transformata na prostej $c>1$ jest całkowalna przez wykładniczy zanik iloczynu funkcji Gamma. Inwersja Mellina i przesunięcie do $\Re s=-\delta$, $0<\delta<1/2$, są więc uzasadnione: drabinka skończonego $J$ daje wzrost wielomianowy w domkniętym pasie dla dużego $|\Im s|$, a iloczyn Gamma zanika jak $e^{-\pi|\Im s|}$ razy czynnik wielomianowy. Na nowej prostej całka jest $O(v^\delta)$.

- Przy $s=1$ współczynniki $M(s)$ przy $(s-1)^{-2}$ i $(s-1)^{-1}$ to $1/\sqrt2$ i $(\gamma_0^*-\gamma-2\log2)/\sqrt2$ (użyj $\psi(1)+\psi(1/2)=-2\gamma-2\log 2$).
- Przy $s=1/2$ reszta to $-\frac23\sqrt\pi\,\zeta(1/2)$, dzięki $\zeta_{\Gamma^*}(1/2)=-\frac23\sqrt{2\pi}$.
- Przy $s=0$ użyj $\zeta(s)\zeta_{\Gamma^*}(s)=1/(24s)+A+O(s)$ oraz $\Gamma(-1/2)=-2\sqrt\pi$. Dwa współczynniki to $-1/(12\sqrt2)$ i $C=-\sqrt2[A+(\psi(-1/2)-\gamma)/24]$.

Zatem
$$
\mathcal W(v)=\frac{\log(1/v)+\kappa_{\mathcal W}}{\sqrt{2}v}
+c^{\mathcal W}_{1/2}v^{-1/2}-\frac{\log(1/v)}{12\sqrt2}+C+O(v^\delta),
$$
co dowodzi obecnej hipotezy i dodaje dwa człony. Niezależna kwadratura z gęstością Lamberta daje po odjęciu pierwszych trzech składników odpowiednio $-0.45797884\ldots$ przy $v=10^{-4}$ i $-0.45819507\ldots$ przy $v=10^{-8}$; przewidywana stała to $-0.4581972489\ldots$. Rachunek pozwala usunąć rozbieżną całkę występującą w heurystyce po (221).

## 3. Objętość i proponowane przeniesienia

Po cięciach A+B PDF miał 127 stron (`8fe27c8`); R27 podniósł liczbę do 171, R28 jej nie zmienił. Największy blok jest w `ch2_zst.tex`: od §2.8 do końca rozdziału (strony fizyczne PDF 99–137, ok. 145 tys. znaków źródła). To rozmiar obecnej części, nie deklaracja, że cała stanowi nadmiar.

| Gdzie | Co zostawić w głównym tekście | Co przenieść do materiału towarzyszącego |
|---|---|---|
| §2.12, od s. 127 (około 10–11 stron) | Krótką wzmiankę o przesunięciu i, jeśli potrzebna, relację z defektem dwuskalowym dla $\eta_*$. | Rozwinięcia Hurwitza–Stieltjesa, wielokrotne wyznaczanie $c_0(a),c_1(a)$, tablice, oddzielną rodzinę sum. To pierwsze duże, dobrze odseparowane cięcie. |
| §2.9–2.11, s. 105–126 | Wynik o odciętych i oscylacjach $M^*,L^*$ (wspólny argument Landaua z wynikiem dla $\psi_a$); krótkie twierdzenia o $\Delta_*$ i $\mathcal W$; drugi moment z wyrazem poprawkowym. | Tablice i serie kontrolne, rachunki Riesz/Perron i sploty wyższych potęg, warunkową część o $\Phi^*$, przeniesienie klasycznego czwartego momentu przez ograniczoną poprawkę, dyskusję uniwersalności ze stałą tolerancją. Osobno skrócić tabelę `tab:analogs`, która ponownie streszcza całe bloki. |
| §2.4–2.5 | Zera Bohra i zasadnicze twierdzenia o $E$ i solenoidzie; zwięzłe sformułowanie hipotezy czystości. | Starą numeryczną obwiednię $\Theta_*$ i komentarze o zastępowanych certyfikatach po włączeniu dowodu z §1; całe `rem:purity-outline` jako osobną notę (jego kroki zależą od siebie); obliczeniowe przykłady klastrów Rouchégo; szczegóły drugiej drogi do nieznikania $E$. |
| §1.8, s. 42–44; §3.1 | W §3.1 dokładną zależność z niepełną gammą i przeszkodę logarytmiczną; w §3.2–3.3 most drzewiasty i ostry wynik $\mathrm{PF}_3$/nie-$\mathrm{PF}_4$. | Dowody i warianty $\mathcal U$ z §1.8 (brak odwołań spoza tej sekcji); szczegółowe tabele i heurystykę zespolonej drabinki Choi. |
| `main.tex`, s. 1 i 4–6, zakończenie s. 166 | Jeden krótki opis wkładu i jedno miejsce, w którym wynik otrzymuje prawidłowy status; rozróżnienie od znanych wyników Watsona/O’Sullivana. | Powtórzony po raz trzeci katalog statusów, precyzji i numerów skryptów; wystarczy tabela w suplemencie lub repozytorium. |
| Rozdz. 4, s. 149–165 | Przy zachowaniu czterech rozdziałów: prawa $v_2$, $v_3$ i mechanizm przeniesień Kummera; jedno ostro postawione pytanie, np. $p=5$. | Spisy czterech rodzajów nieregularności, kolejne kohorty i szczegóły rodziny Fuss–Catalana. Cały rozdział można też opracować jako samodzielną pracę arytmetyczną; to osobny wynik, nie zbędna treść. |

Wariant jednej monografii: sensowny cel to ok. **140–150 stron**, z zachowaniem analizy i części arytmetycznej. Po wydzieleniu rozdziału 4 do osobnej pracy pozostaje monografia o funkcji Lamberta $W$, podniesieniu spektralnym $E$ i zerach $\zeta_{\Gamma^*}$, z rozdziałem probabilistycznym. W tym wariancie szacuję **120–135 stron** po przeniesieniu także pobocznych analogów. Dokładną liczbę stron da ponowny skład. Największy zysk daje przeniesienie całych wątków.
