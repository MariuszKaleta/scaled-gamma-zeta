# Plan badawczy: Zera Bohra funkcji ζ_Γ*(s) w półpłaszczyźnie Re s > 1

**Podstawa:** monografia *Extended Gamma Functions from Lambert W* (M. Kaleta), rozdz. 2, podrozdz. „Complex zeros".
**Cel:** zamknięcie Hipotezy `thm:bohr-zeros` (ch2_zst.tex) w twierdzenie.
**Poziom / czas:** praca magisterska, 6 miesięcy (26 tygodni), bufor ok. 20 %.
**Zasady:** ścisły podział *udowodnione / obserwacja numeryczna / hipoteza*; bez twierdzeń o RH; weryfikacja numeryczna deterministyczna; nowe twierdzenia z pełnym dowodem, obserwacje pozostają obserwacjami.

---

## ETAP 1 — Stan wiedzy

### 1A. Wyniki klasyczne (UDOWODNIONE)

| # | Twierdzenie | Źródło | Znaczenie |
|---|---|---|---|
| K1 | **Kronecker:** jeśli ω₁,…,ω_N są ℚ‑linearno niezależne z 1, to krzywa {t·ω mod 2π} jest gęsta w 𝕋^N. | L. Kronecker, 1884 | Daje liczby t, w których fazy p^{−it} zadają dowolny punkt torusa (punkt Liouville'a). |
| K2 | **Gelfond:** e^π jest przestępne, więc ∏ p^{m_p} ≠ e^{2πm} dla niezerowych wektorów całkowitych. | A. O. Gelfond, 1929 | Uzasadnia niezależność z 1 układu {log p}, wymaganą w K1 dla ω_p = log p. |
| K3 | **Bohr:** dla σ > 1 wartości ζ(σ+it) są gęste w obrazie funkcji torusa Π_p (1 − p^{−σ}e^{iθ_p})^{−1}. | H. Bohr, 1911–1912 (klucz `Bohr1913`) | Szablon „redukcji Bohra" (torus + Kronecker) użyty w Lemacie L1. |
| K4 | **Hurwitz:** jeśli f_n → f jednostajnie na zwartach, f ≢ 0, a f ma zero rzędu μ w s₀, to dla dużych n funkcja f_n ma dokładnie μ zer blisko s₀. | A. Hurwitz, 1889 (podręcznikowo: Titchmarsh, *The Theory of Functions*) | Krok „persistencji": przenosi zero σ₀ surrogatu na zera ζ_Γ*. |
| K5 | **Rouché:** jeśli |g − f| < |f| na brzegu obszaru, to f i g mają tyle samo zer wewnątrz. | E. Rouché, 1862 | Równoważna forma kroku persistencji (Lemat L4). |
| K6 | **Robbins:** e^{1/(12n+1)} < Γ*(n) < e^{1/(12n)}. | H. Robbins, 1955 (`Robbins1955`) | Jednolite oszacowanie współczynników 1/Γ*(n) − 1 w L3 i P1. |

### 1B. Wyniki monografii (UDOWODNIONE)

| # | Twierdzenie | Etykieta | Znaczenie |
|---|---|---|---|
| M1 | ζ_Γ*(s) = Σ n^{−s}/Γ*(n) jest absolutnie zbieżna dla Re s > 1, ma przedłużenie meromorficzne na ℂ z biegunami tylko w s = 1 − j, i **nie ma iloczynu Eulera ani równania funkcjonalnego**. | `thm:zst-J` | Definiuje arenę; brak iloczynu Eulera to powód, dla którego zera w Re s > 1 są możliwe. |
| M2 | R(s) := ζ_Γ*(s) − ζ(s) = Σ n^{−s}(1/Γ*(n) − 1) ma współczynniki ujemne rzędu O(1/n), więc jest absolutnie zbieżne dla Re s > 0. | dowód `prop:R-floor` | R jest małym członem o zwartej kontroli. |
| M3 | Surrogat Liouville'a F_λ(σ) = ζ(2σ)/ζ(σ) + 𝓡_λ(σ), gdzie 𝓡_λ(σ) := Σ λ(n)n^{−σ}(1/Γ*(n) − 1), ma **proste zero rzeczywiste** σ₀ ∈ (1.0326194763…, 1.0326194837…), F_λ'(σ₀) ∈ [1.453, 1.454], oraz dysk kompleksowy bez innych zer o marginesie ≥ 9.4·10⁻⁶ wokół σ₀ (arytmetyka przedziałowa). | `prop:Flambda-zero` | **Ziarno** dowodu: zero, z którego przenosimy zera na ζ_Γ*. |
| M4 | Na prostej krytycznej 0.0314 ≤ |R(½ + it)| ≤ 0.2107 oraz Re R(½ + it) ≤ −0.0314. | `prop:R-floor` | Pokazuje, że pojedyncze przenoszenie zer ζ nie działa — kontrast z naszym transferem. |
| M5 | inf_t Re ζ(σ − it) = 𝓜_σ(λ_σ) ze wzorem jawnym; w szczególności inf Re ζ(3/2 − it) = ζ(5/2)/ζ(3/2) = 0.460. | `lem:bohr-apollonius` | Wzorzec metodologiczny: redukcja Bohra + sprzężenie moduł–argument. |
| M6 | ζ_Γ*(s) ≠ 0 dla Re s ≥ 3/2: |ζ_Γ*(σ+it)| ≥ ζ(3)/ζ(3/2) − (1/12)ζ(5/2) > 0.34. | `thm:psia`(i) | Udowodniona półpłaszczyzna bez zer. |
| M7 | Abscysa zbieżności szeregu −ζ_Γ*'/ζ_Γ* leży w [1, 3/2]. | `thm:psia`(i) | Nasz wynik podniesie dolną granicę do σ₀ > 1. |
| M8 | Prawo zer rzecz.: N_ℝ(T) = (3/2)T + O(1) na (−∞, 0). | `thm:zst-realzeros` | Pokazuje bogactwo zer ζ_Γ*; zera w Re s > 1 są naturalnym uzupełnieniem. |
| M9 | E(¼ + it) ≠ 0 dla każdego t. | `thm:E-nonvanishing` | Punkt odniesienia dla bezwarunkowej niezanikania w tej rodzinie. |

### 1C. Hipotezy i obserwacje (NIE udowodnione — nie wolno używać jako przesłanek)

| Obiekt | Etykieta | Status |
|---|---|---|
| ζ_Γ*(s) ma nieskończenie wiele zer z Re ρ → σ₀, |Im ρ| → ∞ (Θ_* ≥ σ₀) — **cel pracy** | `thm:bohr-zeros` | hipoteza |
| Θ_* < 1.032634312039… („exact-torus envelope") | `rem:Theta-sharp` | numeryczne, niecertyfikowane |
| Klastrowe przenoszenie Rouchégo w parze Lehmera | `obs:cluster-rouche` | obserwacja numeryczna |
| Czysta trans‑seria Log F | `conj:purity-F` | hipoteza |
| Pozytywność g = −6H″ | `conj:g-positive` | hipoteza |
| p = 5 w pełni czyste | `conj:p5-clean` | hipoteza |
| Frobenius/Cartier no‑acceleration | `prob:frob-cartier` | problem otwarty |

---

## ETAP 2 — Luka badawcza

**Co jest udowodnione:** istnieje proste zero σ₀ > 1 surrogatu F_λ (M3) oraz półpłaszczyzna bez zer Re s ≥ 3/2 (M6).

**Czego brakuje:** dowodu, że samo ζ_Γ* (nie surrogate) ma zera z Re s > 1. Monografia wprost: „writing out that transfer (uniform approximation of ζ_Γ*(σ+it) by torus functions along Kronecker sequences, plus a Rouché/Hurwitz step) remains open".

**Dlaczego wykonalne na poziomie magisterium:** cały argument toczy się w Re s > 1, gdzie ζ_Γ* jest szeregiem Dirichleta **absolutnie zbieżnym**. Nie potrzeba przedłużenia meromorficznego ani teorii funkcji prawie‑okresowych — wystarczą Kronecker + Gelfond + jedno oszacowanie jednostajne + Rouché/Hurwitz.

**Główny problem badawczy:**

> Czy dla każdego r > 0 istnieje zero ρ funkcji ζ_Γ*(s) z |ρ − σ₀| < r oraz dowolnie dużym |Im ρ|, i czy te zera są proste dla dużych |Im ρ|?

---

## ETAP 3 — Plan dowodu

### Ustawienie

Niech a_n := 1/Γ*(n), ν(n) := (v_p(n))_p, θ(t) := (t·log p mod 2π)_p ∈ 𝕋^𝒫, oraz

- Φ_σ(θ) := Σ_n a_n n^{−σ} e^{−i ν(n)·θ}  (funkcja torusa),
- G_*(s) := Σ_n a_n n^{−s} e^{−i ν(n)·θ*}  ze θ* := (π)_p (punkt Liouville'a).

Dla Re s > 1 mamy **tożsamość dokładną** ζ_Γ*(σ+it) = Φ_σ(θ(t)) oraz G_*(s) = ζ(2s)/ζ(s) + 𝓡_λ(s) =: F_λ(s) (absolutna zbieżność obu szeregów).

### Łańcuch lematów (w kolejności zależności)

**L1 — Redukcja Bohra.** Dla σ > 1 funkcja Φ_σ jest ciągła na 𝕋^𝒫 i obraz {ζ_Γ*(σ+it) : t ∈ ℝ} jest gęsty w obrazie Φ_σ(𝕋^𝒫); w szczególności inf_t |ζ_Γ*(σ+it)| = min_θ |Φ_σ(θ)|.
- *Metoda:* zbieżność jednostajna (|Φ_σ| ≤ ζ(σ)) ⇒ ciągłość; gęstość Kroneckera dla projekcji na pierwsze P współrzędnych; ogon p > P jednostajnie mały, bo Σ_p p^{−σ} < ∞.
- *Założenia:* σ > 1.

**L2 — Sekwencja Liouville'a.** Istnieje ciąg t_k → +∞ z η_k := max_{p ≤ k‑tej pierwszej} dist(θ_p(t_k), π) → 0, przy czym dla każdego P i η > 0 zbiór {t : max_{p≤P} dist(θ_p(t), π) < η} jest względnie gęsty.
- *Metoda:* K1 dla skończonego układu {log p}_{p≤P} z niezależnością od K2; przekątlenie po P; względna gęstość z zwartości torusa (argument gołębnikowy).
- *Założenia:* K2 (e^π przestępne).

**L3 — Jednostajne przybliżenie.** Dla każdego przedziału [σ₁, σ₂] ⊂ (1, ∞), dla s z σ₁ ≤ Re s ≤ σ₂,
  |ζ_Γ*(s + i t_k) − F_λ(s)| ≤ η_k · ζ(σ₁) · Σ_p p^{−σ₁}/(1 − p^{−σ₁}) + 2 ζ(σ₁) · Σ_{p > P_k} p^{−σ₁}/(1 − p^{−σ₁}),
  co dąży do 0, gdy P_k → ∞ i η_k → 0.
- *Metoda:* |e^{−iν·δ} − 1| ≤ Σ_p ν_p(n)|δ_p| dla p ≤ P_k oraz ≤ 2 dla p > P_k; Σ_n n^{−σ} Ω(n) = ζ(σ) Σ_p p^{−σ}/(1 − p^{−σ}) < ∞.
- *Założenia:* σ₁ > 1.

**L4 — Transfer Rouchégo.** Niech D := {|s − σ₀| ≤ r}, r < 9.44·10⁻⁶. Dla wszystkich dostatecznie dużych k funkcja ζ_Γ* ma dokładnie jedno zero w D + i t_k.
- *Metoda:* z M3 F_λ ≠ 0 na ∂D i ma dokładnie jedno zero w D. m := min_{∂D} |F_λ| > 0 (zwartość). Z L3 |ζ_Γ*(s+it_k) − F_λ(s)| < m na D; Rouché (K5).
- *Założenia:* promień r mniejszy niż certyfikowany margines bez zer z M3.

**L5 — Prostota.** Dla dużych k zero ρ_k z L4 jest proste.
- *Metoda:* z L3 i wzorów Cauchy'ego ζ_Γ*'(s + i t_k) → F_λ'(s) jednostajnie na zwartach; skoro ρ_k − i t_k → σ₀ i F_λ'(σ₀) ≠ 0 (M3), to ζ_Γ*'(ρ_k) ≠ 0 dla dużych k.

### Twierdzenia docelowe

**T1 — Ogólny transfer.** Dla f(s) = Σ a_n n^{−s} z Σ|a_n| n^{−σ} < ∞ dla σ > σ_a niech Θ_f := sup{Re ρ : f(ρ) = 0, Re ρ > σ_a} oraz σ_u := inf{σ > σ_a : inf_t |f(σ+it)| > 0}. Wtedy **Θ_f = σ_u**.
- *Dowód:* „≥" przez L1–L4 zastosowane do dowolnego punktu torusa, w którym Φ_σ znika (istnieje na mocy inf = 0 i zwartości); „≤" trywialne (zero na prostej σ wymusza inf = 0).

**T2 — Zera Bohra ζ_Γ*.** ζ_Γ*(s) ma nieskończenie wiele zer ρ_k z |ρ_k − σ₀ − i t_k| < r_k, gdzie r_k można wybrać dowolnie małe; zatem Re ρ_k → σ₀ = 1.0326194783…, |Im ρ_k| → ∞, zera są proste dla dużych k. W konsekwencji **Θ_* ≥ σ₀ > 1**.
- *Dowód:* F_λ = G_* (tożsamość szeregów), M3, L2–L5.

**P1 — Półpłaszczyzna bez zer.** Dla σ ≥ 1.0868: |ζ_Γ*(σ+it)| ≥ ζ(2σ)/ζ(σ) − (1/12)ζ(σ+1) > 0, zatem Θ_* < 1.09.
- *Metoda:* dolne oszacowanie Eulera |ζ(σ+it)| ≥ ζ(2σ)/ζ(σ) i K6 dla ogona R.

**C1 — Następstwo.** Abscysa zbieżności szeregu Dirichleta −ζ_Γ*'/ζ_Γ* należy do [σ₀, 3/2].
- *Metoda:* szereg zbieżny w punkcie jest analityczny w otwartej półpłaszczyźnie na prawo; bieguny w zerach ρ_k wykluczają zbieżność dla Re s < σ₀ + ε.

---

## ETAP 4 — Struktura pracy

1. **Wstęp** — rodzina Γ*, funkcja ζ_Γ*(s), miejsce problemu, sformułowanie głównych twierdzeń T1, T2, P1, C1.
2. **Przegląd literatury** — Kronecker, Gelfond, Bohr (1911–1912), Hurwitz, Rouché, Robbins; wyniki monografii M1–M9 z jawnym oznaczeniem statusu (twierdzenie / obserwacja / hipoteza).
3. **Narzędzia** — torus 𝕋^𝒫, funkcja torusa Φ_σ, punkt Liouville'a, redukcja Bohra (L1), sekwencja Liouville'a (L2).
4. **Transfer Rouchégo–Hurwitza** — jednostajne przybliżenie (L3), transfer (L4), prostota (L5); dowody T1 i T2.
5. **Półpłaszczyzna bez zer i abscysa** — P1 (bez zer dla σ ≥ 1.0868) i C1 (abscysa w [σ₀, 3/2]).
6. **Weryfikacja numeryczna** — certyfikat przedziałowy jednego zera z Re s > 1 (Arb), tabele zbieżności wzdłuż sekwencji t_k, skrypty w `numerics/`.
7. **Wnioski** — co udowodniono, co pozostaje otwarte (równość Θ_* = σ₀, certyfikacja górnego ograniczenia `rem:Theta-sharp`).

---

## ETAP 5 — Weryfikacja i ryzyka

### Weryfikacja poprawności

- **Przypadek modelowy:** sprawdzić T1 na szeregu skończonym z jawnie znanymi zerami (np. 1 + c·2^{−s} + c·3^{−s}) — porównać Θ_f z σ_u.
- **L3 numerycznie:** dla P ∈ {4, 8, 12} (pierwsze P liczb pierwszych) skonstruować t_k przez ułamki łańcuchowe i sprawdzić, że sup na dysku |ζ_Γ*(s+it_k) − F_λ(s)| → 0.
- **L4 numerycznie:** sprawdzić nierówność Rouchégo na ∂D oraz lokalizację ρ_k (zgodnie z `obs:cluster-rouche`).
- **Certyfikat:** jedno zero z Re s > 1 przez Rouchégo w arytmetyce przedziałowej (python‑flint/Arb: ζ przez `flint.arb.zeta`, R = −ζ(s+1)/12 + E₁(s) z szybkim ogonem O(n^{−2})).
- **Granice znane:** zgodność z M4 (brak zer na prostej krytycznej) i M6 (brak zer dla σ ≥ 3/2); T2 daje Θ_* ∈ [σ₀, 1.09).

### Trzy największe ryzyka i Plan B

1. **Jawnie wybrane t_k są astronomicznie duże** (Kronecker dla wielu pierwszych), więc numeryczna demonstracja sekwencji jest niemożliwa.
   *Plan B:* twierdzenie pozostaje jakościowe (Rouché wymaga tylko „dla dużych k"); numerycznie certyfikujemy pojedyncze zero bezpośrednio, nie przez sekwencję.
2. **Twierdzenie T1 jest znane jako folklor teorii szeregów Dirichleta** (Bohr/Jessen).
   *Plan B:* wartość pracy przeniesiona na aplikację do ζ_Γ* z certyfikowanymi stałymi (σ₀, r, m) oraz na C1; T1 sformułować z pełnym odwołaniem do źródeł.
3. **Górne ograniczenie Θ_* < 1.032635 (`rem:Theta-sharp`) nie daje się certyfikować w arytmetyce przedziałowej w ramach pracy.**
   *Plan B:* ograniczyć się do P1 (Θ_* < 1.09), a równość Θ_* = σ₀ zostawić jako otwarty problem z dowodem warunkowym.

---

## ETAP 6 — Harmonogram (26 tygodni)

| Tygodnie | Etap | Efekt |
|---|---|---|
| 1–4 | E1, L1, L2; rozdz. 1–2 | wstęp, przegląd literatury, REDUKCJA Bohra udowodniona |
| 5–8 | L3 | jednostajne przybliżenie z jawnymi stałymi |
| 9–12 | L4, L5, T1, T2 | główne twierdzenie udowodnione |
| 13–16 | P1, C1; rozdz. 6 | półpłaszczyzna bez zer, abscysa, skrypty numeryczne |
| 17–20 | certyfikat Arb, tabele | zero z Re s > 1 certyfikowane przedziałowo |
| 21–23 | redakcja, uzupełnienia | pełny tekst |
| 24–26 | bufor | poprawki, korekta, odpowiedź na recenzenta |
