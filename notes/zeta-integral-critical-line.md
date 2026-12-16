# Wzór całkowy na ζ(s) (Lambert W + Li_s): dziedzina i wersja na prostą krytyczną

Dotyczy: `ch2_zst.tex`, Corollary `cor:zeta-integral` (eq. `eq:zeta-integral`), wraz z Prop. `prop:zst-G` i Cor. `cor:DF-apps`(iii) z `ch1_master.tex`.

Status: pliki `.tex`/`.py` w repozytorium **nie zostały zmienione**. To notatka z analizy i testów w mpmath.
Kod Wolframa poniżej **nie był uruchamiany** (brak Mathematica na tej maszynie); wartości referencyjne z mpmath są podane w sekcji 4.

---

## 1. Dziedzina wzoru jak jest zapisany (erratum)

> **Status:** erratum poprawione w `ch2_zst.tex` (linia 58: próg `Re s > 1/2` → `Re s > 1`, z odwołaniem do formy Hadamarda `eq:zst-hadamard`). Poniższy tekst zostawiam jako uzasadnienie.

| człon wzoru | zbieżność bezwzględna |
|---|---|
| `∫₀¹ h(w)^{s−3/2} dw` = `∫₀^∞ t^{s−3/2} ρ(t) dt` | **Re s > 1** |
| `−R(s) = −Σ_{n≥1} n^{−s} (1/Γ*(n) − 1)` (całka podwójna) | Re s > 0 |

**Erratum**, `ch2_zst.tex` linia 58: *„the integral over w ∈ (0,1) converges exactly for Re s > 1/2, since h(w) ∼ ½w²"*.
Ponieważ `h(w) ∼ ½w²`, mamy `h(w)^{s−3/2} ∼ C·w^{2s−3}`, a `∫₀ w^{2s−3} dw` zbiega dokładnie dla `2·Re s − 3 > −1`, czyli **Re s > 1**.
Przy s = 3/4 integranda zachowuje się jak `1.68·w^{−3/2}` i nie jest całkowalna. Prop. `prop:zst-G` (linia 44) ma próg poprawnie.

**Wniosek.** Wzór „tak jak stoi" jest tożsamością dla **Re s > 1**. Dla `0 < Re s ≤ 1` pierwszy człon trzeba rozumieć przez kontynuację; jej jawna postać jest w sekcji 2.

---

## 2. Wersja ważna dla Re s > 0, s ≠ 1 (w tym cała prosta krytyczna)

Oznaczenia: `Γ*(s) = Γ(s)·s^{1/2−s}·e^s/√(2π)`,
`ρ(t) = −W₀(−e^{−1−t})/(1 + W₀(−e^{−1−t})) = 1/w − 1`, gdzie `w = 1 + W₀(−e^{−1−t})`, `t = h(w) = −w − log(1−w)`.

### (a) Pierwszy człon: część skończona Hadamarda

Rozwój ρ w zero, z `u = √(2t)`:

```
ρ(t) = (2t)^(−1/2) − 2/3 + r(t),      r(t) = u/12 + 2u²/135 + u³/864 − u⁴/2835 − …
```

(czyli `ρ(t) − (2t)^(−1/2) → −2/3`; stąd też `ζ*(1/2) = −(2/3)√(2π)` z `thm:triple`(ii)).

Dla dowolnego ε ∈ (0, 1):

```
ζ(s) = √(2π)/Γ(s + 1/2) · [ (s − 1/2)·( I₁(ε) + I₂(ε) + ε^(s−1)/(√2·(s−1)) ) − (2/3)·ε^(s−1/2) ] − R(s)

I₁(ε) = ∫₀^ε t^(s−3/2)·[ ρ(t) − (2t)^(−1/2) + 2/3 ] dt
I₂(ε) = ∫_ε^∞ t^(s−3/2)·ρ(t) dt
R(s)  = Σ_{n≥1} n^(−s)·(1/Γ*(n) − 1)
```

Własności:
- wynik **nie zależy od ε** (sprawdzone dla ε = 0.5 i 0.3),
- `I₁` i `I₂` są całkowite (bo `ρ(t) ∼ e^(−1−t)` w ∞), więc jedyny biegun pochodzi z `1/(s−1)`; residuum w s = 1 jest równe 1,
- postać ze scalonym czynnikiem `(s−1/2)·(…) − (2/3)ε^(s−1/2)` jest regularna także przy **s = 1/2** (gdzie `Γ(s−1/2)` ma biegun),
- dla Re s > 1 to czysto algebraiczne przestawienie Prop. `prop:zst-G`,
- to jawna postać „Hankel continuation of G(s)" wspomnianej w dowodzie `thm:triple`.

### (b) Drugi człon: rozcięcie wagi dla zespolonego s

Tożsamość z `Re[…]` w `cor:DF-apps`(iii) jest udowodniona dla rzeczywistych wag `c_k`. Dla `s = σ + iτ` rozcinamy `c_k = k^(−s) = a_k + i·b_k` i korzystamy z liniowości zespolonej `R(s) = Σ c_k (1/Γ*(k) − 1)`:

```
R(s) = √(2π)·( Re T(a) + i·Re T(b) )
T(c) = e^(−iπ/4)·D(c)/(4π^(3/2))
D(c) = −2√2·e^(iπ/4)·∫₀^∞ e^(−2πξ)·Γ*(−iξ)·W_c(ξ) dξ,      W_c(ξ) = Σ_k c_k/(k − iξ)
```

Dla `a_k = Re k^(−s)` w całce podwójnej występuje `F = Re Li_s(e^(−w))`, dla `b_k = Im k^(−s)` — `F = Im Li_s(e^(−w))`.
Tak robi `route3` w `numerics/ch_critline_checks.py`. Naiwne `Re T(c)` z zespoloną wagą myli się o `5·10⁻³` w ρ₁; wersja rozcięta zgadza się z `R(ρ₁)` do `1.85·10⁻¹³`.

**Uwaga (po włączeniu do monografii):** rozcięcie wagi nie jest już potrzebne. Corollary `cor:diff-unpacked` (eq. `eq:diff-unpacked`) daje postać bez `Re`, ważną wprost dla zespolonego `s` (Re s > 0):

```
R(s) = −(1/2π)·∫₀^∞ e^(−2πξ)·[ Γ*(−iξ)·S(s,ξ) + Γ*(iξ)·S(s,−ξ) ] dξ,      S(s,ξ) = Σ_k k^(−s)/(k − iξ) = ∫₀^∞ e^(iξu)·Li_s(e^(−u)) du.
```

Dla rzeczywistego `s` redukuje się do `R(s) = −(1/π)·Re ∫₀^∞ e^(−2πξ)·Γ*(−iξ)·S(s,ξ) dξ`. Sprawdzana w `verify/run_core_checks.py` (s = ½, 3/2 przeciw wartościom dokładnym z `thm:triple`, ρ₁ i ¼+7i przeciw szeregowi; błąd względny ≤ 3·10⁻⁹).

### (c) Uwaga numeryczna: precyzja rośnie z τ

Na prostej krytycznej `|Γ(iτ)| ≈ √(2/τ)·e^(−πτ/2)`, więc `𝒢(1/2 + iτ) = ζ*(s)·Γ(s−1/2)/√(2π)` ma rząd `e^(−πτ/2)`,
a poszczególne człony `I₁, I₂` i wyrazy jawne są O(1). Redukcja to ok. `0.68·τ` cyfr dziesiętnych,
więc pracuj z precyzją co najmniej **35 + 0.75·τ cyfr** (jak przy klasycznym przedstawieniu ζ przez `∫θ(t)t^(s/2)dt`).
Dodatkowo: `r(t)` przy małych `t` licz szeregiem (bo `ProductLog` traci cyfry przy punkcie gałęzi).

---

## 3. Wolfram Language — kod do skopiowania

Bloki zależą od siebie: 3.1 zawsze najpierw, potem 3.2–3.5 w dowolnej kolejności (3.5 korzysta z 3.3 i 3.4); blok 3.6 (sekcja 5.2) również wymaga 3.1.

### 3.1 Definicje (uruchomić jako pierwsze)

```mathematica
ClearAll["Global`*"];

(* Γ*(s) = Γ(s)·s^(1/2−s)·e^s/√(2π) *)
Gstar[s_] := Gamma[s] s^(1/2 - s) E^s/Sqrt[2 Pi];

(* ρ(t) = −W₀(−e^(−1−t)) / (1 + W₀(−e^(−1−t)))  — postać stabilna numerycznie *)
rho[t_] := Module[{w = ProductLog[-E^(-1 - t)]}, -w/(1 + w)];

(* szereg r(u), u = √(2t):  r = ρ − (2t)^(−1/2) + 2/3 = Σ_{n≥1} a_n u^n  (wyrazy 1..20) *)
a = {1/12, 2/135, 1/864, -1/2835,
     -0.0001787551440329218106995885`25, -0.00003919263178522437781697041`25,
     -0.000002185448510679992161473643`25, 0.000001854062210715159960701799`25,
     0.0000008296711340953086005016242`25, 0.0000001766595273682607930436005`25,
     6.707853543401498580369397`22*^-9, -1.026180978424030804257396`22*^-8,
     -4.382036018453353186552975`22*^-9, -9.147699582236790234182488`21*^-10,
     -2.551419399494624976687795`20*^-11, 5.830772132550425067464089`21*^-11,
     2.436194802066741624369407`21*^-11, 5.02766928011417558909055`21*^-12,
     1.100439203195613477083742`20*^-13, -3.371763262400985378827699`20*^-13};

rSer[u_] := Fold[(#2 + #1) u &, 0, Reverse[a]];   (* Horner *)
rReg[t_] := Module[{u = Sqrt[2 t]},
   If[u < 0.02`25, rSer[u], rho[t] - 1/u + 2/3]];

(* R(s) = Σ n^(−s) (1/Γ*(n) − 1):  głowa do N + ogon Hurwitza *)
R[s0_, nmax_: 2000, wp_: 60] := Module[{s = N[s0, wp], n = N[Range[nmax], wp]},
   Total[n^(-s) (1/Gstar[n] - 1)]
    - Zeta[s + 1, nmax + 1]/12 + Zeta[s + 2, nmax + 1]/288];
```

### 3.2 Test erratum: całka po w zbiega tylko dla Re s > 1

```mathematica
h[w_] := -w - Log[1 - w];
(* s = 3/4 < 1:  ∫_δ^1 h(w)^(s−3/2) dw  rośnie jak 2^(7/4)·δ^(−1/2)  => rozbieżna w 0 *)
Table[{\[Delta], NIntegrate[h[w]^(3/4 - 3/2), {w, \[Delta], 1}]},
   {\[Delta], {0.1, 0.01, 0.001, 0.0001}}] // TableForm
(* dla porównania s = 5/4 > 1: wartości stabilizują się *)
Table[{\[Delta], NIntegrate[h[w]^(5/4 - 3/2), {w, \[Delta], 1}]},
   {\[Delta], {0.1, 0.01, 0.001, 0.0001}}] // TableForm
```

### 3.3 Pierwszy człon po regularyzacji (Hadamard)

```mathematica
(* ζ*(s) = √(2π)·(s−1/2)·G_ε(s)/Γ(s+1/2),  G_ε = I₁ + I₂ + ε^(s−1)/(√2 (s−1)) *)
zstReg[s0_, eps0_, wp_: 60] := Module[{s = N[s0, wp], eps = N[eps0, wp], le, xmin, nodes, i1, i2, rest, scaled},
   le = Log[eps];
   xmin = -Floor[2.5 wp/Re[s]] - 10;                         (* ogon w x = log t zachowuje się jak e^(σ·x) *)
   nodes = Append[Select[N[Range[xmin, -1], wp], # < le &], le];
   i1 = NIntegrate[Exp[(s - 1/2) x] rReg[Exp[x]], ##, WorkingPrecision -> wp] & @@ nodes;
   i2 = NIntegrate[t^(s - 3/2) rho[t], {t, eps, 1, 2, 4, 8, 16, 32, Infinity}, WorkingPrecision -> wp];
   rest = i1 + i2 + eps^(s - 1)/(Sqrt[2] (s - 1));
   scaled = (s - 1/2) rest - 2/3 eps^(s - 1/2);
   Sqrt[2 Pi] scaled/Gamma[s + 1/2]];

(* test: pierwszy człon == ζ*(s) = ζ(s) + R(s);  ε = 1/2 i 3/10 muszą dać to samo *)
check[s0_, wp_: 60] := Module[{s = N[s0, wp], ref, a1, a2},
   ref = Zeta[s] + R[s, 2000, wp];
   a1 = zstReg[s, 1/2, wp]; a2 = zstReg[s, 3/10, wp];
   {s, ref, a1, Abs[a1 - ref], Abs[a2 - a1], a1 - R[s, 2000, wp] - Zeta[s]}];

Table[check[s, 60], {s, {3/4, 1/2, ZetaZero[1], 1/2 + 30 I, 1/4 + 7 I}}] // TableForm
```

Ostatnia kolumna to `ζ*(reg) − R − ζ(s)`; powinna być bliska zera (w ρ₁ — rząd 10⁻¹²).

### 3.4 Drugi człon jako CZYSTA całka (PolyLog + Γ*), bez żadnych szeregów

Całka po x z `ℓ(x)` (ProductLog) jest wykonywana jawnie wzorem z Lemmy `lem:ell-laplace` (to samo, co w dowodzie `thm:master-DF`); zostaje

```
D[F] = −2√2·e^{iπ/4} ∫₀^∞ e^{−2πξ} Γ*(−iξ)·W(ξ) dξ,       W(ξ) = ∫₀^∞ e^{iξu}·F(u) du,   F(u) = Li_s(e^{−u})
T(F) = e^{−iπ/4}·D[F]/(4π^{3/2}),        R(s) = √(2π)·( Re T(Re Li_s) + i·Re T(Im Li_s) )
```

(zamiana ξ = u² usuwa osobliwość ξ^{−1/2} w zerze). Wynik mpmath dla s = 3/2: `R = −0.105747` vs szereg diagnostyczny `−0.105735` (zgodność 1.2·10⁻⁵ przy dps 25).

```mathematica
WPure[s_, xi_, part_, wp_] := NIntegrate[part[PolyLog[s, E^(-u)]] E^(I xi u),
   {u, 0, 1, 5, 20, 60}, WorkingPrecision -> wp];
TPure[s_, part_, wp_] := Module[{Dc},
   Dc = -2 Sqrt[2] E^(I Pi/4) NIntegrate[
      If[u == 0, 0, 2 u Exp[-2 Pi u^2] Gstar[-I u^2] WPure[s, u^2, part, wp]],
      {u, 0, 0.3, 0.7, 1.5, 3}, WorkingPrecision -> wp];
   E^(-I Pi/4) Dc/(4 Pi^(3/2))];
RPure[s0_, wp_: 30] := Sqrt[2 Pi] (Re@TPure[N[s0, wp], Re, wp] + I Re@TPure[N[s0, wp], Im, wp]);
```

### 3.4b (wariant) dosłowna postać z `ProductLog` × `PolyLog` (wolna; ogon ~X^{−3/2})

```mathematica
ell[x_] := Module[{W = ProductLog[E^(x - 1)]}, W/(1 + W)];
Ix[s_, x_?NumericQ, part_, wp_] := NIntegrate[part[PolyLog[s, E^(-w)]]/(Pi + I (x - w))^(3/2),
   {w, 0, 1, 5, 20, 60}, WorkingPrecision -> wp];
Dlit[s_, part_, X_, wp_] := Module[{main, A0},
   main = NIntegrate[(ell[x] - 1) Ix[s, x, part, wp], {x, -40, -10, 0, 10, 40, 100, X},
      WorkingPrecision -> wp];
   A0 = NIntegrate[part[PolyLog[s, E^(-u)]], {u, 0, 1, 5, 20, 60}, WorkingPrecision -> wp];
   main - A0 (I)^(-3/2) (2/3) X^(-3/2)];      (* ogon x > X:  (l-1) ~ -1/x,  I(x) ~ A0 (ix)^(-3/2) *)
Rlit[s0_, X_: 2000, wp_: 25] := Module[{s = N[s0, wp]},
   Sqrt[2 Pi]/(4 Pi^(3/2)) (Re[E^(-I Pi/4) Dlit[s, Re, X, wp]] + I Re[E^(-I Pi/4) Dlit[s, Im, X, wp]])];
```

### 3.4c (wariant szybko-dokładny) postać ξ z szeregiem `W_c(ξ) = Σ c_k/(k−iξ)` (używana w `route3`)

```mathematica
(* T(c) = e^(−iπ/4) D(c)/(4π^(3/2)),  D(c) = −2√2 e^(iπ/4) ∫₀^∞ e^(−2πξ) Γ*(−iξ) W_c(ξ) dξ.
   Podstawienie ξ = u² usuwa osobliwość (−iξ)^(−1/2)Γ*(−iξ) w ξ = 0. *)
TC[wfun_, wp_: 40] := Module[{Dc},
   Dc = -2 Sqrt[2] E^(I Pi/4) NIntegrate[
      If[u == 0, 0, 2 u Exp[-2 Pi u^2] Gstar[-I u^2] wfun[u^2]],
      {u, 0, Infinity}, WorkingPrecision -> wp];
   E^(-I Pi/4) Dc/(4 Pi^(3/2))];

(* W_a(ξ) = Σ_{k≤N} Re(k^(−s))/(k − iξ) + Σ_{j≤8} (iξ)^j Re ζ(s+1+j, N+1)  (ogon: dokładny asymptotycznie)
   W_b  analogicznie z Im. *)
Wa[s0_, nmax_, wp_: 40] := Module[{s = N[s0, wp], ca = N[Table[Re[k^-s], {k, nmax}], wp], kk = N[Range[nmax], wp]},
   Function[xi, Total[ca/(kk - I xi)] + Sum[(I xi)^j Re[Zeta[s + 1 + j, nmax + 1]], {j, 0, 8}]]];
Wb[s0_, nmax_, wp_: 40] := Module[{s = N[s0, wp], cb = N[Table[Im[k^-s], {k, nmax}], wp], kk = N[Range[nmax], wp]},
   Function[xi, Total[cb/(kk - I xi)] + Sum[(I xi)^j Im[Zeta[s + 1 + j, nmax + 1]], {j, 0, 8}]]];

(* uczciwa wersja:  R(s) = √(2π) ( Re T(a) + i Re T(b) )   *)
Rsplit[s0_, nmax_: 400, wp_: 40] := Sqrt[2 Pi] (Re@TC[Wa[s0, nmax, wp], wp] + I Re@TC[Wb[s0, nmax, wp], wp]);

(* wersja naiwna (zespolona waga w Re[...]) — tylko do pokazania, że MYLI się o ~5·10⁻³ w ρ₁ *)
Rnaive[s0_, nmax_: 400, wp_: 40] := Module[{s = N[s0, wp], cc = N[Range[nmax], wp]^(-s), kk = N[Range[nmax], wp]},
   Sqrt[2 Pi] Re@TC[Function[xi, Total[cc/(kk - I xi)] + Sum[(I xi)^j Zeta[s + 1 + j, nmax + 1], {j, 0, 8}]], wp]];

(* porównanie z szeregiem referencyjnym R(s) *)
Module[{s = N[ZetaZero[1], 40]},
   {R[s, 2000, 40], Rsplit[s], Rnaive[s], Abs[R[s, 2000, 40] - Rsplit[s]]}]
```

### 3.5 CZYSTY TEST CAŁKOWY: `ζ(s) = A(s) − R(s)` wyłącznie z całek, przeciw wbudowanej `Zeta[s]`

```mathematica
fullPure[s0_, wp_: 45] := Module[{s = N[s0, wp], z},
   z = zstReg[s, 1/2, wp] - RPure[s, wp];
   {s, Zeta[s], z, Abs[Zeta[s] - z]}];
fullPure[1/2]
fullPure[ZetaZero[1]]
```

Oczekiwany wynik: trzecia i druga kolumna zgodne (dokładność ~10⁻⁵–10⁻⁷: granica zagnieżdżonej kwadratury; dla porównania naiwna wersja bez rozcięcia wagi myli się o 5·10⁻³ w `ZetaZero[1]`).

### 3.5b (wariant) test z szeregiem diagnostycznym `R` (wysoka dokładność)

```mathematica
(* precyzja musi rosnąć z τ:  wp = 35 + 0.75 τ  (redukcja ~e^(−πτ/2) w 𝒢_ε(s)) *)
full[s0_, wp_: 60] := Module[{s = N[s0, wp]},
   {s, Zeta[s], zstReg[s, 1/2, wp] - Rsplit[s, 400, Min[wp, 40]], Abs[Zeta[s] - (zstReg[s, 1/2, wp] - R[s, 2000, wp])]}];

full[1/2, 60]
full[ZetaZero[1], 60]
full[1/2 + 30 I, 60]
```

Oczekiwany wynik: druga i trzecia kolumna zgodne do ~10⁻¹² (ograniczenie dokładności szeregu `R` z N = 2000); w `ZetaZero[1]` obie ≈ 0.

---

## 4. Wartości referencyjne (mpmath, dps 35–57, ε = 0.5 i 0.3 dają identyczne wyniki)

| s | ζ(s) | ζ*(s) = ζ + R | człon 1 (reg.) | ζ*(reg) − R |
|---|---|---|---|---|
| 3/4 | −3.441285386945 | −3.598189188807 | −3.598189188807 | −3.441285386944 |
| 1/2 | −1.460354508810 | −1.671085516421 = −⅔√(2π) | −1.671085516421 | −1.460354508810 |
| ρ₁ = ½ + 14.1347251417…i | ≈ 0 | −0.0406809458295 − 0.0039569081646i | −0.0406809458295 − 0.0039569081646i | ≈ 0 (≈ −5·10⁻¹³) |
| ½ + 30i | −0.120642287590 − 0.583691214764i | −0.173199471586 − 0.553994674808i | −0.173199471586 − 0.553994674805i | −0.120642287590 − 0.583691214764i |
| ¼ + 7i | 1.015765407351 + 0.450856550837i | 0.935825711443 + 0.429502392304i | 0.935825711443 + 0.429502392304i | 1.015765407351 + 0.450856550837i |

Zgodność między „ζ + R" a „człon 1 (reg.)": 8·10⁻¹³ (3/4), 6·10⁻¹² (1/2), 1·10⁻¹² (ρ₁), 4·10⁻¹² (½+30i), 1.4·10⁻¹¹ (¼+7i) — to dokładność szeregu referencyjnego `R` (ogon z N = 2000), nie wzoru.

Kolumna „człon 1 (reg.)" to `Sqrt[2 Pi] (s-1/2) G_ε(s)/Gamma[s+1/2]` z bloku 3.3, liczone niezależnie od szeregu `R`.

Skrypty mpmath użyte do tej tabeli (katalog tymczasowy, poza repozytorium):
`C:\Users\marja\AppData\Local\Temp\opencode\critline_final.py` (zregularizowany pierwszy człon + pełny wzór),
`...\r_series.py` (wyprowadzenie szeregu r(u) metodą Newtona na szeregach potęgowych).

---

## 5. Stałe Stieltjesa–gwiazdki (Tw. 2.25) z momentów gęstości ρ — reprezentacja bez klasycznych γ_n

> **Status:** dopisane do pracy jako Proposition `prop:gamstar-moments` (z dowodem; krok 1 = forma Hadamarda `eq:zst-hadamard` ważna dla Re s > 0, s ≠ 1) oraz Remark `rem:rho-Cn` (rozwinięcie ρ w potęgi `u = √(2t)` ma współczynniki `(−1)^{k+1}C[k+1]` — gęstość ρ koduje współczynniki Nemesa), w `ch2_zst.tex` zaraz po uwadze „Contrast with ζ". Kompilacja `tectonic main.tex` czysta.

### 5.1 Wzór

Reprezentacja (100) z monografii, `γ_n^* = γ_n + Σ_{k≥2} (log k)^n/k·(1/Γ*(k) − 1)`, ma dwie wady obliczeniowe: wymaga klasycznych stałych Stieltjesa `γ_n` (trudnych do wyznaczenia przy dużym n) i szeregu o wyrazach `~ −(log k)^n/(12k²)` (ogon po K wyrazach `~ (log K)^n·n!/(12K)`). Rozwinięcie Laurenta można wykonać **pod znakiem całki Mellina** z sekcji 2(a); wtedy klasyczne `γ_n` znikają całkowicie.

Oznaczenia (ε-wolna część skończona Hadamarda momentów ρ):

```
𝒩_k := f.p. ∫₀^∞ t^(−1/2) (log t)^k ρ(t) dt  :=  lim_{δ→0} [ ∫_δ^∞ t^(−1/2)(log t)^k ρ(t) dt + (log δ)^(k+1) / (√2 (k+1)) ]
e_j  := [u^j] Γ(3/2)/Γ(3/2 + u)        (e_0 = 1,  e_1 = γ + 2 log 2 − 2,  e_j = wielomian Bella z −ψ^(k−1)(3/2)/k!)
```

Twierdzenie (zweryfikowane numerycznie, patrz 5.3): dla n ≥ 0

```
γ_n^* = (−1)^n n! · [ e_{n+1} + 2 e_n + 2√2 · Σ_{m=0}^{n} e_m · ( 𝒩_{n−m} / (2 (n−m)!) + 𝒩_{n−m−1} / (n−m−1)!) ],      𝒩_{−1} := 0
```

równoważnie, jako rozwinięcie Laurenta jawnej funkcji:

```
ζ*(1+u) = 2√2 · Γ(3/2)/Γ(3/2+u) · (u + 1/2) · [ 1/(√2 u) + Σ_{k≥0} 𝒩_k u^k / k! ]
```

(bo `(u+½)/(√2 u)` daje biegun `1/u` z residuum 1 — stąd `1/(s−1)` w (99)).

Własności:
- **Nie ma w tym klasycznych stałych Stieltjesa.** Jedyne stałe „z zewnątrz" to `ψ^(k−1)(3/2)`, które są jawne: `ψ(3/2) = 2 − γ − 2 log 2`, `ψ^(k)(3/2) = (−1)^(k+1) k! ζ(k+1, 3/2)` — czyli γ, log 2 i wartości ζ(2), ζ(3), ….
- Momenty `𝒩_k` to całki o **wykładniczo zbieżnych** integrandach (ρ(t) ~ e^(−1−t) w ∞; po odjęciu `(2t)^(−1/2) − 2/3` integranda jest ograniczona w 0), więc są tańsze niż szereg (100).
- Przypadek n = 0 ma zamkniętą postać: **`γ_0^* = γ + 2 log 2 + √2·𝒩_0`** = 0.44651077469581110646…
- Most do kodu 3.3 (momenty z rozcięciem w ε, `M_k` = `I₁, I₂` z 2(a) dla `(log t)^k`):
  `𝒩_k/k! = M_k/k! + (log ε)^(k+1)/(√2 (k+1)!) − (2/3)√ε·[u^k] ε^u/(u+½)`. Wynik jest niezależny od ε (sprawdzone dla ε = 0.5, 0.3).

### 5.2 Wolfram Language

```mathematica
(* 3.6 Stałe Stieltjesa–gwiazdki z momentów ρ  (wymaga bloku 3.1: rho, rReg) *)
Mom[k_, eps_, wp_] := NIntegrate[t^(-1/2) Log[t]^k rReg[t], {t, 0, eps/4, eps}, WorkingPrecision -> wp] +
   NIntegrate[t^(-1/2) Log[t]^k rho[t], {t, eps, 1, 2, 4, 8, 16, 32, Infinity}, WorkingPrecision -> wp];
(* NU[k] = 𝒩_k/k!,  𝒩_k = część skończona Hadamarda ∫₀^∞ t^(-1/2)(log t)^k ρ(t) dt *)
NU[k_, eps_: 1/2, wp_: 40] := Module[{le = Log[N[eps, wp]]},
   Mom[k, eps, wp]/k! + le^(k + 1)/(Sqrt[2] (k + 1)!) -
    (2/3) Sqrt[eps] SeriesCoefficient[eps^u/(u + 1/2), {u, 0, k}]];
gamStar[n_, eps_: 1/2, wp_: 40] := Module[{e, S},
   e = Table[SeriesCoefficient[Gamma[3/2]/Gamma[3/2 + u], {u, 0, k}], {k, 0, n + 1}];
   S = Table[If[k == 0, 1/Sqrt[2], 0] + NU[k, eps, wp]/2 + If[k >= 1, NU[k - 1, eps, wp], 0], {k, 0, n}];
   (-1)^n n! (e[[n + 2]] + 2 Sqrt[2] Sum[e[[m + 1]] S[[n - m + 1]], {m, 0, n}])];
Table[gamStar[n], {n, 0, 6}]
```

Niezależny wzorzec (100) liczony bez akceleracji: głowa do K + ogon przez rozwinięcie asymptotyczne `1/Γ*(k) − 1 = Σ_j q_j k^(−j)`, `q_j` z `exp(−x/12 + x³/360 − x⁵/1260 + x⁷/1680)` (wykorzystuje `∫_K^∞ (log t)^n t^(−a) dt = K^(1−a) Σ_{i=0}^n n!/(n−i)! (log K)^(n−i)/(a−1)^(i+1)`):

```mathematica
refGam[n_, K_: 200000] := Module[{q},
   q = CoefficientList[Normal@Series[Exp[-x/12 + x^3/360 - x^5/1260 + x^7/1680], {x, 0, 6}], x];
   StieltjesGamma[n] + Sum[Log[k]^n (1/Gstar[k] - 1)/k, {k, 2, K}] +
    Sum[q[[j + 1]] K^(-j) Sum[n!/(n - i)! Log[K]^(n - i)/j^(i + 1), {i, 0, n}], {j, 1, 6}]];
Table[refGam[n] - gamStar[n], {n, 0, 6}]     (* oczekiwane ~1e-10 … 1e-6 *)
```

### 5.3 Weryfikacja (mpmath, dps 40)

- ε-niezależność (ε = 0.5 vs 0.3): zgodność γ_0^*…γ_6^* do 10⁻³⁵ … 10⁻²⁹.
- Wzorzec (100) brutem (K = 200000 + ogon asymptotyczny) vs wzór z momentów: 1.3·10⁻¹¹ (n = 0), 1.3·10⁻¹¹ (n = 1), 1.6·10⁻¹⁰ (n = 2), 1.9·10⁻⁹ (n = 3), 2.3·10⁻⁸ (n = 4), 2.8·10⁻⁷ (n = 5), 3.5·10⁻⁶ (n = 6) — to dokładność ogona, nie wzoru.
- Uwaga numeryczna: `nsum` z mpmath **daje błędne wyniki** zarówno dla tego szeregu (n ≥ 1), jak i dla szeregu Dirichleta `ζ*(1.1) = Σ n^(−1.1)/Γ*(n)` (zbieżność zbyt wolna dla akceleracji); dlatego wzorzec liczony brutem. W Mathematica analogicznie nie polegać na `NSum` z domyślnymi opcjami — użyć `refGam` powyżej.
- Definicja graniczna `𝒩_k` (δ = 10⁻²⁰) zgadza się z mostem z ε = 0.5 do 1.3·10⁻¹⁰ (k = 0) … 3·10⁻⁵ (k = 4) — zgodnie z błędem obcięcia O(δ·(log δ)^k).
- `γ_n^*/n! + 1/12` maleje jak `1/(288·2^(n+1))` — zgodnie ze zdaniem o zbieżności w Tw. 2.25; pochodzi z rozwinięcia `1/Γ*(k) − 1` wstawionego do (100), więc obie reprezentacje są spójne.

| n | γ_n^* | γ_n^*/n! + 1/12 | 1/(288·2^(n+1)) |
|---|---|---|---|
| 0 | 0.446510774695811106 | — | — |
| 1 | −0.150087099431559 | −0.066754 | 8.68·10⁻⁴ |
| 2 | −0.174468821974213 | −3.90·10⁻³ | 4.34·10⁻⁴ |
| 3 | −0.496475318250976 | 5.87·10⁻⁴ | 2.17·10⁻⁴ |
| 4 | −1.99493674390674 | 2.11·10⁻⁴ | 1.09·10⁻⁴ |
| 5 | −9.99233256020831 | 6.39·10⁻⁵ | 5.43·10⁻⁵ |
| 6 | −59.9798505738701 | 2.80·10⁻⁵ | 2.71·10⁻⁵ |
| 7 | −419.930117255650 | 1.39·10⁻⁵ | 1.36·10⁻⁵ |
| 8 | −3359.72145216073 | 6.91·10⁻⁶ | 6.78·10⁻⁶ |
| 10 | −302393.792781554 | 1.69·10⁻⁶ | 1.70·10⁻⁶ |

(OSTATNIA kolumna to tylko asymptotyka `n → ∞`; dla małych n poprawki Eulera–Maclaurina w `Σ_{k≥2}` są jeszcze widoczne — stąd np. n = 1, 2 odbiegają.)

Momenty `𝒩_k/k!` (most z ε = 0.5): −1.072680457667, 2.593982779977, −5.183602755559, 10.5503246713, −21.2093342430, …

Skrypty (katalog tymczasowy): `...\Temp\opencode\stieltjes_star.py` (wzór + wzorzec), `...\stieltjes_ref.py` (sprawdzenie przez szereg Dirichleta i brut).

---

## 6. Podsumowanie

- Wzór `eq:zeta-integral` jest ważny dla **Re s > 1** (w tekście jest błędny próg ½).
- Na prostej krytycznej (i dla każdego Re s > 0, s ≠ 1) działa po dwóch poprawkach:
  1. pierwszy człon jako część skończona Hadamarda `G_ε(s)` (sekcja 2a),
  2. w całce podwójnej waga `k^(−s)` rozcięta na `Re` i `Im` (sekcja 2b).
- Numerycznie wymagana precyzja rośnie z τ jak `35 + 0.75·τ` cyfr.
- Stałe Stieltjesa–gwiazdki `γ_n^*` wyrażają się bez klasycznych `γ_n`: przez momenty `𝒩_k` gęstości ρ (część skończona Hadamarda) i `ψ^(k)(3/2)` — sekcja 5.
