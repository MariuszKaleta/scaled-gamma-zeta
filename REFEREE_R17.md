# Recenzja 17 — ScaledGammaZeta, wersja 190a3be

Numeracja według `main.pdf` tej wersji. Rekomendacja: **duża rewizja przed publikacją**. Poniżej podaję zastrzeżenia i propozycje dowodów. Nie są to twierdzenia o pierwszeństwie. Weryfikacja punktowa ani poprzednie 258 testów nie zastępują dowodu. Nie odtwarzałem wszystkich zewnętrznych spisów, nie poświadczam też każdego kroku monografii.

Piszę $Z=\zeta_{\Gamma^*}$, $w_n=1/\Gamma^*(n)$, $R=Z-\zeta$, $H=G_{\rm o}^{-1}$. Odsyłacze do kodu dotyczą `verify/run_core_checks.py`.

## 1. Poprawność i kompletność

### Rozdział 1

* **1.4(ii), 1.8.** Sam powrót argumentu $W$ do $-1/e$ nie identyfikuje arkusza. Dla promienia wystarczy połączyć wzory na współczynniki z 1.28: moduły całek ogranicza moment $e^{-2\pi y}|\Gamma^*(iy)|$, a na podciągach z kątem oddalonym od zera sinus ma jednostajne dolne ograniczenie dla dużych $y$. Po Stirlingu daje to promień $2\pi$ w obu sektorach. Nie twierdzić, że każda kontynuacja ma osobliwość w każdym preobrazie.
* **1.12–1.13.** Na obu gałęziach $dt/dx=W/(1+W)$, odwrócenie granic jest osobnym minusem. Obrót w całej górnej półpłaszczyźnie napotyka $2\pi i k$; dodatniość sinusa w pierwszym pasie nie wystarcza. Całkę po brzegach Hankela z kurczącym się kółkiem obliczyć najpierw dla $0<z<1$, potem kontynuować z konturem o ustalonym promieniu.
* **1.21, kroki 3–5.** Nawias w w. 454 ma rząd $O_z(|x|^{-3/2})$, nie $|x|^{-1/2}$: wynika to z formuły $U$ w kroku 4. Przy $u\downarrow0$ w w. 410 brakuje fazy $-i$ (argument dąży do $-\pi$); można pisać asymptotykę modułu. Po stronie $x<0$ dominować przez $Ce^{3x/4}$, po dodatniej przez $C_z(1+x)^{-3/2}$, co domyka granicę Abela.
* **1.25–1.27.** Ograniczyć całkę z $\operatorname{sgn}(t-s)$ oraz obie postacie z częścią rzeczywistą do rzeczywistego $s>0$. W 1.26 prościej zastosować wzór Cauchy’ego do obu półpierścieni dla kawałkami określonego $F$: mały łuk daje $O(\sqrt r)$, duży $O(1/R)$ dla ustalonego punktu. Odpada potrzeba jednostajnych oszacowań transformaty przy osi. W 1.27 poprawne parowanie jest $1/[(e^{2\pi t}-1)\Gamma^*(it)]=e^{-2\pi t}\Gamma^*(-it)$. Zamiana znaku bez zmiany wagi i odwrotności nie jest tożsamością. Błędny wariant z $1+$ i $\Gamma^*(it)/(s+it)$ daje $2-1/\Gamma^*(s)$ z 1.26; różnica dla dużego $s$ ma rząd $s^{-2}$, nie $s^{-1}$.
* **1.31, w. 725–763 (krytyczne; zależy od niego 1.22).** Z $k>s-1$ nie wynika $1-s-k>0$. Dla $s=2,k=2$ całka $I_k$ rozbiega się. Rekurencja zawodzi już dla $k=3$ (wyraz brzegowy ma mnożnik $3-1/w$). Podstawienie $w=-s+i0$ daje dolny brzeg $1/w$. Ciągłość na cięciu nie przenosi asymptotyki na półpłaszczyznę. W w. 754 powinien być plus przed $e^{-i\pi/4}$; skok jest poprzeczny, $i\xi\pm0$, nie $i\xi\pm i0$. Poniżej zamiennik całego argumentu.

Z 1.4 i nieparzystej formuły 1.28, przez rozwinięcie wykładnika, dla rzeczywistego $|x|<2\pi$:

$$H''(x)=-\frac1{\sqrt{2\pi}}\Re\int_0^\infty e^{i\pi/4}\sqrt t\,e^{-2\pi t}\Gamma^*(it)e^{itx}\,dt.$$

Istotnie współczynnik $x^j$ lewej strony to $(j+1)2^{j+1}C[2j+3]$; w 1.28 dla $m=j+2$ faza to $e^{-i\pi/4}i^j$ i potrzebna tożsamość to $\Im(e^{-i\pi/4}z)=-\Re(e^{i\pi/4}z)$. Majoranta na $|x|\le r<2\pi$ to $C(1+\sqrt t)e^{-(2\pi-r)t}$. Obie strony są rzeczywiście analityczne na $(0,\infty)$, więc tożsamość zachodzi wszędzie tam. Z 1.32(i), przez części,

$$\sqrt z\,Y_o(1/z)=\sqrt{2/\pi}\,[H'(0)+\mathcal L(H'')(z)].$$

Rozpisać część rzeczywistą na dwie sprzężone funkcje **przed** transformatą; Fubini dla $\Re z>0$ daje mianowniki $z\mp it$ i dokładnie `eq:Yo-bose`. Dla drugiej części 1.31 zachodzi

$$\gamma(\nu,\pm ist)/(\pm it)^\nu=s^\nu\int_0^1 u^{\nu-1}e^{\mp istu}\,du.$$

Nie ma czynnika $\pm i$. Moduł jest co najwyżej $s^{\Re\nu}/\Re\nu$; z $e^{-s\Re z}$ i wagą Bosego daje to Fubiniego dla **całego** $\Re\nu>0$. Do samej tożsamości brzegowej `eq:Yo-lips` wystarczy obliczenie dla $0<s<1$ i rzeczywista analityczność obu brzegów na $s>0$.

* **1.32(ii).** Miara $dt/t$ po zmianie zmiennej nie jest jeszcze miarą Bernsteina. Dla $b=1/\tau$ mamy $-b'=b^2(1+b)$, więc $(-1)^jb^{(j)}$ jest wielomianem w $b$ o nieujemnych współczynnikach (indukcja operatorem $b^2(1+b)\partial_b$). Zdefiniować $\mu_c$ jako miarę Bernsteina $b$; bez dalszego dowodu nie przypisywać jej absolutnej ciągłości.
* **1.36–1.38.** W 1.36 dopisać $\int_{\mathbb R}(\pi+iu)^{-3/2}du=0$ z funkcji pierwotnej i ograniczenie $\ell(x)e^{-\varepsilon x}\le1$ dla $0<\varepsilon<1/4$. W 1.38 zbieżność do $-1$ jest algebraiczna, z poprawką $-1/z$, nie logarytmiczna.

### Rozdział 2

* **2.1(iii), 2.2–2.4.** Niezerowość wszystkich $d_j$ wynika z 1.28, nie z samej asymptotyki. Dla zespolonego $c$ porównywać części rzeczywiste lub tylko przecięcie zbiorów biegunów. W 2.2 iloczyn gamma i cosinusa w dodatnich półcałkowitych interpretować granicznie. W 2.3 nie kontynuować operatora $\Re$; dla zespolonego $s$ użyć 2.4, gdzie sprzężeniu podlega jądro, nie współczynniki.
* **2.5(ii), w. 137.** $u+\log(1-u)$ ma w zerze zwykłe zero podwójne, rozgałęzienie jest w $1$. Po $w=1+u$ w `eq:E-def` obie wartości dotyczą brzegów $[1,\infty)$. Wykluczyć inne zera: dla $w\ne0$ iloraz $h(w)/w^2=\int_0^1 t/(1-tw)\,dt$ ma część urojoną znaku $\Im w$, a dla rzeczywistych $w<1$ jest dodatni. Łuki przy $1$ i w nieskończoności dają odpowiednio $O(r|\log r|^{-m})$ i $O(R^{1-m})$. Górny brzeg daje $-i\pi$ w logarytmie, stąd minus przed residuum. Część zetową udowodnić bez koła z 2.31: różniczkowanie szeregu $w=1+W_0$ z 1.4 daje $\rho=w'=\sum_{j\ge0}(-1)^j C[j](2t)^{(j-1)/2}$. Biegun momentu znosi zero $1/\Gamma$. To daje też wartość przy $s=1/2$.
* **2.9–2.12 (krytyczne).** W 2.2 nie ma przywołanej sumy cięć. W S1 zwykła całka rozbiega się. S2 wymaga niezależnego dowodu deformacji: wybór gałęzi, skoki, regularizacja przy zerze, znikanie zewnętrznego konturu i granica sumy. Do tego czasu formułę S2 traktować jako hipotezę, a konsekwencje jako warunkowe. W S3 podać całkę beta dla każdego jednomianu (obrót przez granicę z dodatniej części rzeczywistej) i kontrolę reszty. W S4 rozróżnić rzeczywistą resztę od jej majoranty $B=b_{\rm rem}+\sqrt{x+1}z_{\rm hi}$. Użyć $\sum_{k\ge2}k^{-\nu}\le2^{-\nu}(1+2/(\nu-1))$. Przy $x\ge4$ każdy składnik $xB$ maleje: dla pierwszego pochodna logarytmiczna $1/x+1/(2(x+1))-2x/(x^2-1/4)<0$, dla drugiego wystarcza $1/x+1/(2(x+1))<\log2$. Analogicznie dla majoranty pochodnej. Uzasadnić $\psi(x+3/2)-\psi(x+1)\le1/(2(x+1))$ **lub zastąpić** przez $1/(2x+1)$: pierwsza nierówność jest fałszywa, bo różnica to $\int_0^\infty e^{-(x+1)t}/(1+e^{-t/2})\,dt$. Dla drugiej użyć $1/(1+e^{-t/2})\le e^{t/2}/2$. Przeliczyć progi pochodnych. W S5 użyć dolnych zaokrągleń $0.3826$ i $4.353$ i bezpiecznego wyniku $>2.69$.

  Po zamianie obu wystąpień $1/(2(x+1))$ na $1/(2x+1)$ i przy założeniu trzech deklarowanych ograniczeń całkowych otrzymuję w $x=4,5$ odpowiednio $1.00555559\ldots$ i $0.61638528\ldots$. Bezpieczne progi to $1.006$ i $0.617$; wystarczają do argumentu o monotoniczności. Zmienić również testy S4.

  Dla $a=(2k+1)/3$ i zera $a+h$ w sąsiedztwie S5 najpierw $h=O(a^{-1})$ z dolnej granicy pochodnej. Następnie $\sin(3\pi h/2)+\pi\cos(3\pi h/2)/(6(a+h))=O(a^{-3/2})$, więc $h=-1/(9a)+O(a^{-3/2})$. Odejmowanie dla $a=n,n-2/3$ daje deklarowany odstęp, lecz nie podane oszacowanie każdego przesunięcia. Aby wykazać poprawkę $2/27$, wystarczy reszta $o(a^{-2})$ po składniku $j=2$; dla pełnego błędu $O(n^{-4})$ rozwinąć przesunięcie do rzędu trzeciego z resztą $O(a^{-4})$. Skończona siatka nie wykazuje braku dodatkowych zer. Dla samego prawa asymptotycznego wystarczą skończone stałe S4, bez ich dziesiętnych wartości.
* **2.13(i).** Brak zer nie jest sam w sobie dowodem zbieżności bezwzględnej szeregu odwrotnego. W normie $\|a\|_c=\sum |a_n|n^{-c}$ przy $c=3/2$ mamy $\|R/\zeta\|_c\le \zeta(c+1)\zeta(c)/(12\zeta(2c))<1$. Użyć szeregu Neumanna, następnie pomnożyć przez $-Z'$. W (ii) liczyć krotności i jawnie żądać zaniku całek po trzech pozostałych bokach ciągu prostokątów omijających bieguny. W (iii) dla ustalonego $x$ wyraz $x^{\rho}/\rho$ przy $\Re\rho\to\sigma_0$ dąży do zera; samo to nie rozstrzyga zbieżności.
* **2.14–2.17.** Wartość w $1$ zdefiniować przez granicę z prawej albo przywołać twierdzenie o liczbach pierwszych. W w. 316 przedział dla $F'_\lambda(C)$ trzeba powiększyć z każdej strony o $56319.007\,2^{-28}<0.000210$ dla $F'_\lambda(\sigma_0)$; to wystarcza dla prostoty. Nie podano algorytmu odtwarzającego wszystkie racjonalne przedziały. Zob. §5 poniżej. W 2.16 brak definicji $g_0,B_{\rm re},B_{\rm im2},t$ i kontroli wszystkich pominiętych liczb pierwszych oraz wszystkich $\sigma$. Pozostawić jako oszacowanie eksperymentalne.
* **2.18, 2.21–2.23.** W 2.18 $0.210731$ jest mniejsze od $|R(1/2)|=0.2107310076\ldots$; użyć $0.210732$. W 2.21(iv) zsumować nierówności stycznych $\ell_p(u)\ge\ell_p(s_p)+\lambda(u-s_p)$ zamiast formalnego mnożnika na nieskończonym torusie, końce $S=0,A$ oddzielnie; w (v) różniczkować po $\lambda$ lokalnie jednostajnie przez $O(p^{-\sigma})$.

  **2.22 (krytyczne).** Otrzymałem $\lambda=3.8241591325058\ldots$, $\mathcal M=0.20586118278466\ldots<0.2059$. Kod w. 533–534 sprawdza odejmowanie zaokrąglonej liczby; test w. 527 dotyczy tylko $p\le10^4$. Bezpieczny cel to $\mathcal M>0.2058$, $\delta=0.0880$. Do niezależnego rachunku wziąć $u=\arctan\lambda$, $b_j=\binom{2j}j/4^j$, $P_j=\mathrm P((2j+1)5/4)$. Rozwiązać $\sum_{j\ge0}b_j P_j\sin^{2j+1}u/(2j+1)=u$. Logarytm minimum to $\log(\zeta(5/2)/\zeta(5/4))+\log\cos u+\sum b_jP_j\int_0^u\sin^{2j+1}v\,dv$, przez różniczkowanie kosztu. Użyłem 30 wyrazów i 50 cyfr roboczych; do certyfikacji ogona wystarcza $P_j\le2^{-a}(1+2/(a-1))$, $a=(2j+1)5/4$. Potrzebne też jawne oszacowanie $M$, przesunięcie na brzeg pasa i kontrola błędów siatki. Stałą 45 można uzyskać bez siatki: $\sqrt{2\pi}|E'|\le\sum n^{-5/4}\log n+\int_0^\infty x^{-5/4}|\log x|/\Gamma^*(x)\,dx$. Pierwszy składnik $<17$ (całka plus maksimum), całka na $[1,\infty)$ co najwyżej 16. Na $(0,1)$ użyć $1/\Gamma^*(x)\le\sqrt{2\pi x}$ z $\Gamma(1+x)\ge e^{-\gamma x}$. Razem po podzieleniu przez $\sqrt{2\pi}$ mniej niż 30. Do pełnego certyfikatu oznaczyć 2.22 jako warunkowe lub obserwację. W 2.23 wzór z $\zeta'(\rho)$ wymaga zera prostego; rezultat na jednej prostej nic nie przesądza o kasowaniu poza nią.
* **2.26–2.27 (krytyczne).** `eq:V-sum` daje $W_j\to\sqrt{2\pi}\widehat P$. Zatem $W_j-z\to\sqrt{2\pi}\widehat P-z$ i `eq:trap` daje $\widehat P=z/\sqrt{2\pi}$. Promień gwarantowany dla $\widehat P$ wynosi $(B_0-|W_{54}|)/\sqrt{2\pi}\ge0.00151449147$. Dla brzegu użyć domkniętości obrazu, bo budżet jest ścisły. Argument dla $z=0$, szerokość łuku i nieodwracalność nie wymagają zmiany skali. W kroku 3 pisać $1+\cos(2\pi r/p+\theta)$, by zgadzał się rozkład na charaktery; stała $0.499$ jest potrzebna dopiero dla $p\ge257$.

  W kodzie w. 675 zastąpić końce `float` przez `iv.mpf([(L-err).a,(L+err).b])`. Po tej zmianie w osobnym przeliczeniu (30 cyfr przedziałowych) dostałem $|W_{\rm head}|<1.157217\cdot10^{-9}$, ogon $<0.000370898754$, budżet obcięty $>0.00416716707651$. W. 707–712 sumują w zwykłej arytmetyce zmiennoprzecinkowej. Niezależnie potwierdziłem dolny próg przez liczby całkowite: dla $D=10^{18}$ i każdej pierwszej $257\le p\le20000$ wartość

  $$D^{-2}\lfloor\sqrt{D^2p^3}\rfloor\sum_{p<q\le10^5,\ q\text{ pierwsza}}\lfloor\sqrt{\lfloor D^2/q^3\rfloor}\rfloor$$

  jest dolnym ograniczeniem; minimum tych ograniczeń przekracza $67.81292969$. Nie ma potrzeby udowadniać, gdzie wypada minimum dokładne. Do skryptu włączyć test promienia po przeskalowaniu.
* **2.28, 2.32.** Cauchy na $r<J+1$ nie daje błędu na promieniu granicznym. Odjąć jeszcze biegun $-(J+1)$ i wybrać $J+1<r<J+2$. Analogicznie w 2.32 odjąć bieguny w odległości 2, następnie użyć $2<r<3$. Dla $j=0$ istnieje tylko sąsiad $u=-1$.
* **2.30–2.31.** W w. 646 wyraz z $(-1)!$ pominąć dla $m=n$. Dla współczynników gamma użyć $e_j=B_j(-\psi,-\psi',\ldots,-\psi^{(j-1)})/j!$ z wykładniczymi wielomianami Bella w $3/2$. W w. 706 reszta $O(t^{m+1})$ daje $\Re s>-m-1/2$, nie $1/2-m$; wcześniejszy zakres nie obejmuje $-m$. Najprościej zastąpić cały dowód 2.31 różniczkowaniem z 1.4, przed 2.5.
* **2.34.** Rozbieżność gołej sumy nie wyklucza rozwinięcia Mittag-Lefflera z wielomianami kompensującymi. Iloczyn Hadamarda istnieje, patrz §5. Usunąć „none” w tabeli analogii.
* **2.37, w. 791.** $R=-\sum\mathsf k_n n^{-it}$; pochodna fazy $\overline\chi(nm)^{-it}$ to $\log(t/2\pi)-\log(nm)+O(t^{-2})$. Dodać monotoniczność z drugiej pochodnej $1/t+O(t^{-3})$. W wyborze $M$ wymagać $\mathsf K-2\sum_{n>M}\mathsf k_n>\rho$, $0<\rho<\mathsf K$. Wyniki pozostają bez zmiany.
* **2.40, w. 844–856.** Górne oszacowanie mianownika gamma nie ogranicza ilorazu z góry. Po lewej wystarczy $|z-k|\ge k-3/4$, co daje iloraz $\le n!\Gamma(1/4)/\Gamma(n+5/4)=O(n^{-1/4})$. Po prawej produkt jest **co najmniej** $(n+1)!$. Dla $x^{-s}$ zachować stałą zależną od $S$. Prostokąt stosować od $n=1$.
* **2.41–2.42 i rysunek.** Sumować od $n=2$ i uzgodnić półskoki. Uniwersalny wzór na residuum $-U'_Z$ to $\operatorname{ord}\zeta-\operatorname{ord}Z$, więc w $-2m$ wynosi 2. W rozwinięciu przy zerze wielokrotnym brakuje $m_\rho!$, w $1$ składniki mają residua $+1,-1$. Skoki poza potęgami pierwszych nie są zawsze ujemne: z `eq:c-n` mamy $c_{30}=\widetilde w_{30}-\widetilde w_2\widetilde w_{15}-\widetilde w_3\widetilde w_{10}-\widetilde w_5\widetilde w_6+2\widetilde w_2\widetilde w_3\widetilde w_5=0.02544533838\ldots$. Wykres do miliona nie określa wykładnika asymptotycznego; $-x^\rho/\rho$ dotyczy $\psi_a$, a nie bezpośrednio $\Pi_a$.

### Rozdziały 3–4

* **3.1–3.2.** Wydzielić (ii) z twierdzenia. Znalezienie jednego pierwiastka nie liczy pozostałych. W (iii) $\eta<0$ odnosi się do rzeczywistego $a>1$; DLMF 8.12.7 nie jest jednostajne przy $\arg a\to\pi$. W (iv) sam warunek pasa daje zbieżność iloczynu rodzaju 1 i rząd co najwyżej 1; dla równości wystarczy oszacowanie z §5. Defekt logarytmiczny dotyczy bezpośrednio ilorazu $\varphi$; dla $Y_o(1/s)$ uwzględnić też czynnik $\Gamma^*(s)\sim(2\pi s)^{-1/2}$.
* **3.3(ii), 3.4–3.6.** W w. 80 podstawienie to $u=e^{-1-t}$, a operator zachowuje $T\mathbb Q[T]$, nie wszystkie wielomiany. W w. 105 granica Abela dotyczy $\int e^{-sx}g(x)dx$, bez dodatkowego $s$ (z nim granica wynosi zero). Nie różniczkować samej równoważności ogona; użyć wzoru z §5. Twierdzenie Bernsteina daje nieujemność ciągłej gęstości, nie automatycznie ścisłą dodatniość.
* **3.7–3.9.** Dowód ścisłej log-wklęsłości działa. Przy zlewaniu punktów sam wyznacznik znika. Należy dzielić przez oba czynniki Vandermonde’a; granica trzeciego rzędu to $-e^{3\Lambda}\mathcal Q/4$. Warunek drugiego rzędu badać osobno. Dane o $\mathcal Q$ są dyskretne. Zastąpić „neither necessary nor sufficient” przez brak wykorzystania PF3 w dowodzie, chyba że podano dwie jawne rodziny i dowody kontrprzykładów; brak monotoniczności nie oznacza błędnej liczby zer.
* **4.1–4.2.** Początkowe $V_p$ dotyczy nieparzystych $p$; dla 2 dochodzi $r$. W 4.2 wystarczy całkowitość $p$-adyczna sumy. Jedna jednostka nie wyklucza redukcji sumy do zera modulo $p$; sam tekst podaje $p=23,m=6$. W akapicie po 4.2 poprawić $\delta=v_p(p^{v_p((m-1)!)+G_{\max}}\sum_{\mathcal M}T(\mathcal M))$. Sama kohorta maksymalna rozstrzyga tylko modulo $p$. Po pierwszej redukcji kolejne warstwy mogą zmienić dokładną wartość.
* **4.3–4.6.** W 4.3 dla $s>0$ do silni wchodzi $B+1$, a nie $B$. Uzasadnienie równości wartościowań: dla $m=3t,3t+1$ mamy odpowiednio $m+q=5t-1,5t+1$, obie jednostki. W 4.5 pierwszy moment utraty pełnego remisu nie zawsze jest początkiem mianownika: $p=13,m=5$ daje $3m-2=13$ i $2m+1=11$. Multizbiór samych jedynek ma $G=-1$, singleton $G=0$. W 4.6 nie nazywać dwóch przecięć dowodem niezależności czterech rodzin. Podać operacyjny wzorzec „drop” dla Choi, granice indeksów i liczebności odd/even osobno.
* **4.7–4.12.** Dolne ograniczenie 4.7 jest uzasadnione. Znak licznika w 4.9 jest już twierdzeniem 2.5(iii). Dla $O_m=1$ w 4.11 ustalić $\min\mathrm{pf}(1)=+\infty$. W 4.12 usunąć błędną motywację: $\mathcal BA(t)=\sum_{n\ge0}2t^n/((n+2)n!)$ jest całkowita. Osobliwości funkcji odwrotnej nie przechodzą automatycznie na ciąg zredukowanych liczników. Zachować hipotezę.
* **4.13(iii)–4.15.** Obie pochodne $w'_\pm$ mają rozgałęzienie; residuum brać dopiero po zsumowaniu śladu obu gałęzi. W 4.15 dodać warunek $p^v j\ge2$, inaczej poziom zerowy zawiera $2/u$. Zdefiniować $S_0=[u^{2m-1}]\widetilde A_p^{-m}$ oraz $S_{\ge1}=K_m-S_0$. Zastąpić „no-cancellation” konkretną nierównością; warunek $v_p(K_m)\le0$ sam nie wyklucza $p\mid O_m$ po mnożeniu przez $(m-1)!$. Periodyczność kanału B wymaga osobnego argumentu. W tabeli 2 podać też granicę $m$ dla ostatniego spisu, a dla początku liczb pierwszych wymagać $p\ge5$.

## 2. Notacja i definicje

* 1.11 i 3.1: ujednolicić $\mathrm E_\nu$ dla całki wykładniczej; jej całka definicyjna nie zbiega przy $z=-n$, tam chodzi o kontynuację. W 1.12 i 1.31 oznaczać brzeg zawsze w tej samej zmiennej.
* 2.9: $r_j=d_j$, więc usunąć $r_j$; funkcję $r(\theta)$ odróżnić od reszty $r(t)$ w 2.30. Oznaczenie $z'_{\rm hi}$ w S4 jest **minusem** pochodnej; użyć $-z'_{\rm hi}$ lub nowego symbolu na majorantę.
* 2.14, 2.21, 3.1: $\lambda(n)$ oznacza zarówno funkcję Liouville’a, jak i medianę przy argumencie całkowitym, a $\lambda_\sigma$ jest jeszcze mnożnikiem. Proponuję $\lambda_{\rm L}(n)$, $m_\Gamma(s)$, $\lambda_{\rm opt}(\sigma)$. W 2.30 $e_j$ koliduje z resztą $e_J(n)$ z 2.1; użyć $b_j^{(\Gamma)}$. W 3.3 $N_k$ jest zmienną losową, a w 2.30 $\mathcal N_k$ momentem; zachować rozróżnienie typograficzne.
* 4.1: $N=2m-1$ zostaje przemianowane na $N=3m-2$ w lemacie B; użyć $N_2,N_3$. W 4.3 rozdzielić $G_5(m)$ od $G_5(\mathcal M)$ np. przez $G^{\rm gr}_5(m)$. W 4.14 podać definicję mianownika wielomianu jako NWW mianowników współczynników.

## 3. Rachunki i odtwarzalność

Niezależne kontrole: rozwinięcie przez funkcję zeta liczb pierwszych dla 2.21, bezpośrednia rekursja logarytmu szeregu Dirichleta dla 2.41, ponowne obliczenie głowy i ogona 2.26 bez utraty końców przedziałów, całkowitoliczbowe oszacowanie sum pierwszych, a dla 3.2 pierwiastki metodą hipergeometryczną. To nie jest ponowne wykonanie całego zestawu testów. W skrypcie rozdzielić testy zgodności dziesiętnej, sprawdzenia nierówności na siatce i certyfikaty przedziałowe. Raportować osobno testy operujące wyłącznie na wpisanych stałych.

`RESEARCH_PLAN.md`, T1: infimum zbioru dobrych prostych nie wyznacza prawego krańca zer. Kontrprzykład $f=(1-4\,2^{-s})\zeta(s)$ ma $\sigma_a=1$, zero na $\Re s=2$ i dodatnie infimum modułu na każdej prostej $1<\sigma<2$. Zastąpić definicję supremum złych prostych albo wymagać wszystkich prostych na prawo. P1: dla $1.0868$ podana różnica wynosi $-0.00631145\ldots$, dla $1.09$ nadal $-0.00210439\ldots$; przy $1.1$ wynosi $+0.01080585\ldots$ i dalej rośnie. C1: bieguny wykluczają zbieżność na lewo od $\sigma_0$, nie od $\sigma_0+\varepsilon$.

## 4. Struktura i prezentacja

1. Poprowadzić rozdział 1 w kolejności: rozszczepienie, transformaty 1.32(i), Bose 1.26 i 1.28, 1.31, 1.34, następnie 1.21–1.22 i 1.36. Usuwa to serię odesłań w przód. W 1.5 zestawić dosłownie znaną parametryzację z nową parą funkcji; sam wzór na fazę pojawia się już w wykazie wcześniejszych prac we wstępie.
2. W rozdziale 2 wydzielić lemat o cięciach i osobny lemat o reszcie. Przed S5 narysować trzy kolejne zera kosinusa i zaznaczyć, dlaczego przesunięcie z nieparzystej liczby całkowitej jest w lewo. Przenieść 2.14–2.15 przed dyskusję zbieżności w 2.13.
3. Po 3.1 umieścić jego dowód przed obserwacją 3.2. W 4.2 dać przykład $p=23,m=6$ tuż po rozróżnieniu jednostki i całkowitości. We wstępie w. 147 skrypt w. 933 obejmuje $m\le60$, nie 40. W tabeli analogii nie wyprowadzać asymptotyki z wykresu i nie wykluczać iloczynu Hadamarda.

## 5. Wkład, oryginalność i potencjał badawczy

Wstęp trafnie wskazuje wspólne źródło obu rozwinięć i przypisuje wcześniejszym autorom rozszczepienie współczynników. Główny wkład warto opisać przez **konkretne nowe tożsamości i ich konsekwencje**, zamiast deklarować nowość całego aparatu. W szczególności transfer Bohra jest zastosowaniem klasycznej prawie okresowości, a dodatniość trzeba skonfrontować z literaturą o miarach Watsona i Ramanujana wskazaną we wstępie. Poniższe argumenty są propozycjami do niezależnej recenzji, nie wynikiem kwerendy pierwszeństwa.

### A. 2.14–2.15: istnienie bez certyfikatu i dodatnia dolna gęstość

Niech $F(s)=\sum\lambda(n)w_nn^{-s}$. Dla $\sigma\downarrow1$ część $\zeta(2\sigma)/\zeta(\sigma)$ znika, a reszta ma granicę co najwyżej $\sqrt{2\pi}/e-1+(\zeta(2)-1)/12<0$ z Robbinsa. W nieskończoności $F\to w_1>0$. Zatem istnieje zero rzeczywiste $\beta>1$. Nawet prostota nie jest potrzebna do transferu. Po utożsamieniu z zerem 2.14 można przyjąć $\beta=\sigma_0$.

Wybierz dowolnie mały dysk $D$ wokół $\beta$, z domknięciem w $\Re s\ge c>1$ i bez innych zer na domknięciu. Niech $m=\min_{\partial D}|F|>0$. Dobierz $N$ tak, by $2\sum_{n>N}n^{-c}<m/2$. Wystarczy, by $(p^{-it})_{p\le N}$ należało do pewnego otoczenia $(-1,\ldots,-1)$: przez ciągłość skończonej sumy różnica głów $Z(s+it)-F(s)$ ma wtedy moduł $<m/2$ jednostajnie na brzegu. Kronecker daje takie $t$ dowolnie daleko dzięki jednoznaczności rozkładu na czynniki pierwsze. Rouché daje tyle samo zer z krotnościami w $D+it$, co $F$ w $D$. Kurcząc dyski, uzyskujemy 2.15. Dla zera prostego każde z przeniesionych zer jest proste.

Co więcej, przy **ustalonym** dysku powroty są względnie gęste: przesunięcia otoczenia przez dodatni półtor pokrywają torus, skończone podpokrycie ogranicza czas oczekiwania. Wybierając czasy z odstępem większym niż średnica dysku, dostajemy $\gg_D T$ różnych zer do wysokości $T$. To mocniejsze i bardziej informacyjne niż sam ciąg; nie daje praktycznej wysokości pierwszego zera.

### B. 2.13 i 2.42: dokładna odcięta i oscylacje

Niech $\Theta=\sup\{\Re\rho:Z(\rho)=0\}>1$. Dla $c>\Theta$ element $A(c)=\sum w_nn^{-c}\delta_n$ w algebrze splotowej $\ell^1(\mathbb Q_{>0},\times)$ jest odwracalny: zero jego transformaty na torusie dałoby przez argument A dla dowolnego skręcenia zera $Z$ o częściach rzeczywistych dowolnie bliskich $c$. Skręcenie nie jest identycznie zerowe, bo wyraz stały wynosi $w_1$. Stosujemy twierdzenie Wienera dla grupy dyskretnej. Dla dużych $c$ odwrotność jest skupiona na liczbach naturalnych przez szereg Neumanna. Ta własność jest domknięta przez ciągłość odwrotności i otwarta przez lokalny szereg Neumanna w domkniętej podalgebrze o nośniku w $\mathbb N$. Zachodzi więc na całym $(\Theta,\infty)$. Mnożenie przez szereg $-Z'$ daje zbieżność bezwzględną tamże; z drugiej strony każdy biegun logarytmicznej pochodnej ogranicza odciętą zwykłej zbieżności od dołu. **Obie odcięte są równe $\Theta$.**

Dla $1<b<\Theta$ i $A(x)=\psi_a(x)$ lub $Q_\Pi(x)$ mamy $A(x)=\Omega_\pm(x^b)$. Istotnie, $s\int_1^\infty A(x)x^{-s-1}dx$ daje odpowiednio $-Z'/Z$ lub $U_Z$ w obszarze zbieżności. Na rzeczywistej półosi $s>1$ obie funkcje są regularne, lecz przy zerze $Z$ na prawo od $b$ występuje biegun lub osobliwość logarytmiczna ($\zeta$ nie znika). Gdyby $Cx^b\pm A(x)$ było od pewnego miejsca nieujemne, jego transformata Mellina miałaby skończoną odciętą $>b$ z powodu tej osobliwości i musiałaby mieć tam osobliwość rzeczywistą z twierdzenia Landaua. To sprzeczność; początkowy skończony odcinek daje funkcję całkowitą. Nie potrzeba warunkowej formuły 2.13(ii).

### C. 2.34: rząd dokładnie jeden

Rozciąć Mellina z 2.2 w małym $a>0$ wewnątrz promienia szeregu $\rho(t)=\sum c_jt^{(j-1)/2}$. Dolna część po kontynuacji to $\sum c_ja^{s-1+j/2}/(s-1+j/2)$. Na $|s|=k+1/4$ mianowniki mają moduł co najmniej $1/4$, a cały szereg jest $O_a(e^{C_a|s|})$. Górna część ma wzrost $\exp(O(r\log r))$ z wykładniczego ogona. Czynniki $1/\Gamma(s-1/2)$ i $1/\Gamma(s-1)$ mają rząd 1. Funkcja $\xi_*=Z/\Gamma(s-1)$ jest całkowita; zasada maksimum na tych okręgach daje rząd co najwyżej 1. Dolne ograniczenie wynika np. z $\xi_*(1-j)=(-1)^jj!d_j$ i 2.8. W konsekwencji istnieje iloczyn rodzaju 1, z prefaktorem $-\exp[(\gamma-1-12c_{Z,0})s]/12$ (rozwinąć w zerze). Nie wymaga to znajomości położeń zer.

### D. 3.4–3.6: ścisła dodatniość gęstości

Z 1.4 mamy $\tau=p+q$, $\varepsilon=p-q$, $q=p\coth p-1$ i $(1+\tau)/(1-\varepsilon)=e^{2p}$. Różniczkowanie równań obu gałęzi daje

$$g(x)=3\left(\frac{1+\tau}{\tau^3}-\frac{1-\varepsilon}{\varepsilon^3}\right).$$

Zatem $g>0$ wtedy i tylko wtedy, gdy $\tau/\varepsilon<e^{2p/3}$, czyli $q/p<\tanh(p/3)$. Po pomnożeniu przez dodatnie mianowniki otrzymujemy $\sinh p\cosh(p/3)>p\cosh(2p/3)$. Dla $y=2p/3$ jest to

$$\sinh(2y)+\sinh y-3y\cosh y>0.$$

Współczynnik przy $y^{2j+1}/(2j+1)!$ wynosi $2^{2j+1}+1-3(2j+1)$: zero dla $j=0,1$, dodatni dla $j\ge2$. To dowodzi 3.6, a także $g(x)\sim3/x^2$ z powyższego wzoru. Z 3.4(i) dostajemy ścisłe nierówności wszystkich rzędów dla transformaty Laplace’a. W szczególności $H'>1/2$ i 1.32(i) wyklucza dodatnie rzeczywiste zera w 3.1.

### E. 3.2: zamknięta postać obu stałych i droga do jednoznaczności

Użyć [DLMF 8.12.5, 8.12.8, 8.12.17](https://dlmf.nist.gov/8.12), nie 8.12.7 przy ujemnej osi. Dla $\Im s>0$ i $-n-1<\Re s<-n$ przyjąć $a=-1-s$, $z=a+1$, $v=e^{-2\pi ia}=e^{2\pi is}$. Wówczas $ze^{i\pi}=s$ na właściwym brzegu, $\Re a>n-1$, $\lambda=1+1/a$ i $\eta=1/a+O(a^{-2})$. Równanie $Q(1+s,s)=1/2$ według 8.12.5 ze znakiem plus jest dokładnie

$$\frac1{2(1-v)}=\tfrac12\operatorname{erfc}(i\eta\sqrt{a/2})-iT(a,\eta).$$

Ponieważ $c_0(0)=-1/3$, prawa strona to $1/2-2i/(3\sqrt{2\pi a})+O(|a|^{-3/2})$ jednostajnie w rozważanym półpasie ($|\arg a|\le\pi/2$). Oznaczając podwojoną prawą stronę minus 1 przez $D(a)$ oraz $B=4/(3\sqrt{2\pi})$, otrzymujemy

$$v=D/(1+D),\qquad D=-iB/\sqrt a+O(|a|^{-3/2}).$$

Stąd $\Im s=\log|a|/(4\pi)-\log B/(2\pi)+O(|a|^{-1/2})$, więc $\Im s=O(\log n)$ (użyć $|a|\le n+\Im s$). Rozwijając logarytm wokół argumentu $-\pi/2$, mamy $\log v=\log B-\tfrac12\log n-i\pi/2+iB/\sqrt n+O((\log n)/n)$. W wybranym pasie wszystkie zera muszą zatem spełniać

$$s=-n-\tfrac14+\frac{B}{2\pi\sqrt n}+i\left(\frac{\log n}{4\pi}-\frac{\log B}{2\pi}\right)+O((\log n)/n).$$

Dla istnienia wziąć okrąg o stałym promieniu $1/10$ wokół punktu $s_n^0$ danego powyższym wzorem bez poprawki rzeczywistej $B/(2\pi\sqrt n)$ i bez reszty. Funkcja $e^{2\pi is}+iB/\sqrt n$ ma tam moduł co najmniej $c/\sqrt n$ na brzegu, bo $|e^{2\pi i(s-s_n^0)}-1|$ ma na nim dodatnie minimum. Różnica względem $e^{2\pi is}-D/(1+D)$ jest $O(1/n)$; mianownik nie znika. Rouché daje jedno proste zero dla dostatecznie dużych $n$, a wcześniejsza lokalizacja wyklucza pozostałe w górnym półpasie. Sprzężenie daje dolne. Nie rozstrzyga to skończonych początkowych pasów ani całej pozostałej płaszczyzny.

Wynik: **$C=2/(3\pi\sqrt{2\pi})$ i $q=\log(3\sqrt{2\pi}/4)/(2\pi)=0.100467586087517758\ldots$**. Sprawdzenie niezależne przez $1-2s^{1+s}{}_1F_1(1+s;2+s;-s)/\Gamma(2+s)$ przy 40 cyfrach: dla $n=10,50,100,300$ odległość od centrum z poprawką wynosi odpowiednio $0.003112,0.0007893,0.0004323,0.0001645$. Najcenniejszy dalszy krok: efektywny próg z jawną resztą i zasada argumentu na pozostałych pasach.

### F. 4.14(ii): palindromiczność dla wszystkich m

Niech $b=1/d$. Mamy $t_d(w)=(1-b)w^2\sum_{j\ge0}(1+b+\cdots+b^j)w^j/(j+2)$. Oznaczyć sumę przez $A_b(w)$. Ponieważ $A_{1/b}(bw)=A_b(w)$, wielomian $L_m(b)=[w^{2m-1}]A_b(w)^{-m}$ spełnia $L_m(b)=b^{2m-1}L_m(1/b)$. Jest wielomianem, bo wyraz stały w $w$ to $1/2$; $L_m(0)\ne0$ z 2.5. Stopień jest dokładnie $2m-1$, a nieparzysta symetria stopnia wymusza czynnik $1+b$. Po podstawieniu do definicji z 4.14 dostajemy $P_m(d)=D_m(-1)^{m+1}(m-1)!L_m(d)/(1+d)$, więc jest palindromiczny stopnia $2m-2$. Nie wynika stąd całkowitość ani prawo mianowników.

## 6. Priorytety

| Ranga | Miejsce | Wymagana decyzja |
|---|---|---|
| Krytyczne | 1.31 → 1.22; 2.9 S2–S5; 2.22; 2.26–27 | Zastąpić błędne dowody, wydzielić wyniki warunkowe, naprawić normalizację i rzeczywistą certyfikację. |
| Istotne | 2.5, 2.13–17, 2.28–34, 2.37, 2.40–42, 3.1–6, 4.2, 4.12–15 | Uzupełnić dziedziny, reszty, znaki i definicje; rozdzielić hipotezy od konsekwencji, które mają krótkie dowody. |
| Redakcyjne | Wstęp, 1.11–13, 2.9, 2.30, 3.3, tabela 2 | Ujednolicić symbole, zakresy i odsyłacze; przenieść wyniki przed pierwsze użycie. |
