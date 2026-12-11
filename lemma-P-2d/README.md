# lemma-P-2d — Il Lemma P in SU(2) 2D: enunciato, dimostrazione, costanti
*English version below: [English version](#english-version)*

> **Referee GPT Sol (10 dic, `review-lemma-P-2d/`): corretto con correzioni.** Sviluppo in caratteri, segno del twist e confronto di Riccati verificati; entrambe le versioni valgono per A ≥ A₀ ≥ 1 reali (estensione ad aree reali tramite le serie). Il controllo razionale esatto del referee dimostra anche F1–F3 (1,69912 < sup m ≤ 1,6992) e 0,88276 < κ* < 0,88282: la versione κ = 0,88 sale a [D] (controllo nuovo, attende un secondo referee). C = 1 per ogni x resta [C]. Correzioni di testo: precisare l'estensione ad aree reali; Aℓ è l'esponente esatto del termine fondamentale e l'energia libera di vortice è −log(1−δ); il rapporto di tensioni per il 3D è un modello e il segno della correzione UV in 3D resta aperto. Script del referee rieseguito dal coordinatore: output identico.

Claude Fable 5.2, 10 dic 2026. **Non rivisto.** Etichette: **[D]** dimostrato qui; **[cert]** certificato con ipotesi (serie razionali esatte,
conversione in double e `log`/`sqrt` di libm corretti a 10⁻¹²); **[N]** numerico (double, su griglia); **[S]** stima; **[C]** congettura;
**[K]** noto (a memoria). Script: `check_lemma_P.py` → `out_check_lemma_P.txt` (14 s, 1 thread; termina con `ALL CHECKS PASSED`):
`.venv/bin/python lemma-P-2d/check_lemma_P.py > lemma-P-2d/out_check_lemma_P.txt`.

**Errata per `nucleus-twist/README.md` §0.3 e §3 (non modificato: è in lettura da un referee).** La frase «da A₀ = 4 il Lemma P non vale
con κ ≤ 1 per x ≥ 4» è **sbagliata**: lì κ(A₀,x) > 1 vuol dire che il reticolo grosso è *meno* cieco del continuo, quindi P vale a maggior
ragione. P vale **da ogni A₀ ≥ 1** (Teorema sotto). Quello che manca a un A₀ piccolo è l'utilità: lì δ è piccolo solo come potenza.

## 0. Esito
- **[D] Teorema P (2D), κ = 3/4.** Per ogni A ≥ A₀ ≥ 1 e ogni x ≥ x₁: **δ(A, A/x) ≤ C·δ(A₀, A₀/(κx))**, con C = 1,252 (x₁ = 2), 1,120
  (x₁ = 4), 1,078 (x₁ = 6); per A₀ ≥ 16: C = 1,109; 1,012; 1,002. Dimostrazione completa, solo disuguaglianze elementari più un lemma di
  confronto per un'equazione di Riccati.
- **[D | F1–F3 cert] Teorema P (2D), κ = 0,88.** Stesso enunciato con κ = 0,88 e C = 1,214 (x₁ = 2), 1,102 (4), 1,067 (6); per A₀ ≥ 16:
  1,074; 1,006; 1,001. Usa tre fatti su **una sola funzione di una variabile**, m(b) = b·(−log(I₂(b)/I₁(b))), certificati con serie esatte.
- **[N] Ottimalità.** κ* = 1,5/sup m = **0,8828** è il valore ottimo uniforme in A₀: con κ = 0,89 il rapporto cresce senza limite in A₀
  (3,6 a A₀ = 256, 170 a A₀ = 1024). Con κ = 1 serve C ≈ e^{0,0867·A₀}.
- **[N] Di più del dimostrato.** Sulla griglia il rapporto δ_fine/δ_grosso(κx) è ≤ 0,998 per **ogni** x ∈ [0,01; 500] (cioè C = 1 e nessun x₁),
  per κ = 0,75 e 0,88. Non dimostrato: **[C]**.
- **Nessuna soglia A₀.** Il lemma non fallisce sotto alcuna area; non è monotono in A (NUC §3) ma la forma con κ < 1 assorbe la non monotonia.

## 1. Enunciato
Toro 2D con A placchette, azione di Wilson SU(2), peso e^{(β/2)tr U_p}. Sviluppo in caratteri [K]: Z = c₀^A Σ_{n≥0} u_n^A, Z[twist] =
c₀^A Σ_{n≥0} (−1)^n u_n^A, con n = 2j, **u_n(β) = I_{n+1}(β)/I₁(β) = Π_{k=1}^n R_k(β)**, R_ν := I_{ν+1}/I_ν. Quindi
**δ(A,β) := 1 − Z[twist]/Z = 2O/(E+O)**, E = Σ_{n pari} u_n^A ≥ 1, O = Σ_{n dispari} u_n^A. Taglia fisica: **x = A/β** (= g²·Area/4 con
β = 4/(g²a²)); nel continuo u_n^A → e^{−x·n(n+2)/2}. Poniamo ℓ(b) := −log R₁(b) («tensione di stringa» reticolare: il termine dominante
di δ è 2e^{−Aℓ(β)}, legge dell'area esatta) e **m(b) := b·ℓ(b)** (tensione in unità fisiche; m(∞) = 3/2).

**Teorema P.** Sia κ = 3/4, oppure κ = 0,88 (con F1–F3). Per A ≥ A₀ ≥ 1 reali e x ≥ x₁ > 0:
δ(A, A/x) ≤ C(x₁,κ,A₀)·δ(A₀, A₀/(κx)), con
C = (1 + Σ_{j≥1} Π_{k=2}^{2j+1} e^{−A₀ asinh((k+½)x₁/A₀)}) · (1 + Σ_{n≥1} Π_{k=1}^{n} e^{−A₀ asinh((k+½)κx₁/A₀)}), decrescente in A₀ e in x₁.

## 2. Dimostrazione
**Lemma 1 (Riccati) [D].** Per ν ≥ 0, b > 0, con G_{a,c}(b) := b/(a + √(b²+c²)):
**G_{ν+½, ν+3/2} ≤ R_ν ≤ G_{ν+½, √((ν+½)(ν+3/2))} ≤ G_{ν+½, ν+½} = e^{−asinh((ν+½)/b)}.**
*Dim.* Dalle ricorrenze I_ν′ = I_{ν+1} + (ν/b)I_ν, I_{ν+1}′ = I_ν − ((ν+1)/b)I_{ν+1} [K]: R′ = f(b,R) := 1 − (2ν+1)R/b − R². Con
s = √(b²+c²) un calcolo diretto dà Φ(G) := G′ − f(b,G) = [s²(2ν+1−2a) + s(a(2ν+2−a) − c²) + c²]/(s(a+s)²). Per a = ν+½: Φ ∝
s((ν+½)(ν+3/2) − c²) + c², che è > 0 se c² ≤ (ν+½)(ν+3/2) e vale c(c − s) < 0 se c = ν+3/2. Confronto: sia D = G − R, D(0⁺) = 0. Se Φ > 0 e
D(b₁) < 0, allora o esiste un ultimo zero b₀ < b₁ con D′(b₀) = Φ > 0 (assurdo), oppure D < 0 su (0,b₁], dove D′ > −((2ν+1)/b + G + R)D > 0,
quindi D > 0 (assurdo). Simmetrico per Φ < 0. L'ultima disuguaglianza: G_{a,c} decresce in c; G_{a,a} = e^{−asinh(a/b)}. ∎
(Sono i limiti di Amos e di Simpson–Spector [K a memoria]; qui ridimostrati. Griglia ν = 0…60, b ∈ [10⁻³,10³]: nessuna violazione [N].)
**Conseguenze [D].** (a) R₁′ = −(R₁ − G_{3/2,3/2})(R₁ − ρ₋) > 0 (ρ₋ < 0): ℓ è decrescente. (b) ℓ_lo ≤ ℓ ≤ ℓ_hi, ℓ_lo(b) = log((1,5+√(b²+3,75))/b),
ℓ_hi(b) = log((1,5+√(b²+6,25))/b). (c) m′ = ℓ + 3 − b(1/R₁ − R₁) ∈ [ℓ_lo − 4/(1,5+√(b²+6,25)), ℓ_hi − 1,5/(1,5+√(b²+3,75))].
(d) t ↦ t·asinh(c/t) è crescente (asinh concava).

**Lemma 2 (termine dominante), κ = 3/4 [D].** Per A ≥ A₀ > 0, x > 0: u₁(A/x)^A ≤ u₁(A₀/(κx))^{A₀}.
*Dim.* Con z = x/A₀: per il Lemma 1 e (d), u₁(A/x)^A ≤ e^{−A asinh(1,5x/A)} ≤ e^{−A₀ asinh(1,5z)} = (1,5z + √(1+2,25z²))^{−A₀}; e
u₁(A₀/(κx))^{A₀} ≥ (1,5κz + √(1+6,25κ²z²))^{−A₀}. Con κ = 3/4 basta √(1+1,875²z²) − √(1+1,5²z²) ≤ 0,375z, vera perché
√(1+p²z²) − √(1+q²z²) = (p²−q²)z²/(somma) ≤ (p−q)z. ∎

**Lemma 2′ (termine dominante), κ = 0,88 [D | F1–F3].** Stessa tesi, se: **F1** m ≤ M̄ := 1,7017 su (0,∞) (κM̄ ≤ 1,5); **F2** m ≥ 1,5 su
[1,6; ∞); **F3** m crescente su (0; 1,6]. *Dim.* La tesi è m(b_f) ≥ κ·m(b_c) con b_f = A/x ≥ κb_c, b_c = A₀/(κx). Se b_f ≥ 1,6: m(b_f) ≥ 1,5
≥ κM̄ ≥ κm(b_c). Se b_f < 1,6: m(b_f) ≥ m(κb_c) = κb_c·ℓ(κb_c) ≥ κb_c·ℓ(b_c) = κm(b_c) (F3, poi ℓ decrescente). ∎
**F1–F3.** F3 **[D]**: su (0;1], (1;1,3], (1,3;1,5], (1,5;1,6] il minorante di m′ in (c) è ≥ 0,302; 0,127; 0,041; 0,013 (i due termini sono
monotoni). F2: per b ≥ 1,8 **[D]**, perché m ≥ b·ℓ_lo(b), b·ℓ_lo(1,8) = 1,5009 ≥ 1,5 e φ(y) − 1,5y, φ(y) = log(1,5y + √(1+3,75y²)), ha derivata
che cambia segno una volta sola (positiva poi negativa); su [1,6; 1,8] **[cert]**: griglia di passo 1/1024, minimo 1,6205, margine di
Lipschitz 0,0008 (|m′| ≤ 1,5 da (c)). F1: su (0;1] **[D]** m ≤ b·log(1+4/b) ≤ log 5 = 1,6095; su [15,5; ∞) **[D]** m ≤ 1,5 + 3,125/b ≤
1,7017; su [1; 15,5] **[cert]**: griglia di passo 1/512 con I₁, I₂ racchiuse da serie razionali esatte (80 termini, coda geometrica),
massimo 1,699124 a b = 2,738, più 1,5/1024 → 1,7006.

**Dimostrazione del Teorema P [D dati i Lemmi].** Fine: δ ≤ 2O (E ≥ 1) e O = u₁^A(1 + Σ_{j≥1}Π_{k=2}^{2j+1}R_k^A), con R_k(A/x)^A ≤
e^{−A asinh((k+½)x/A)} ≤ e^{−A₀ asinh((k+½)x₁/A₀)} (Lemma 1, (d)). Grosso: δ ≥ 2u₁^{A₀}/Z_c, Z_c := E+O ≤ 1 + Σ_n Π_{k≤n} e^{−A₀ asinh((k+½)κx₁/A₀)}.
Lemma 2 (o 2′) confronta i due termini dominanti. ∎ Verifica **[N]**: A₀ ∈ {1,2,4,16,64}, A/A₀ fino a 4096 e continuo, 142 valori di x:
rapporto massimo fra 0,75 e 0,994 per x ≥ 1, sempre sotto il C dimostrato.

## 3. Ottimalità e varianti [N]
m sale da 0 (b → 0, legge di potenza u₁ ≈ b/4) a **sup m = 1,699124** in b* = 2,7375, poi scende a 3/2 (m = 3/2 + 3/(4b) + O(b⁻²)).
κ non può superare κ* = 1,5/sup m = 0,88281 uniformemente in A₀ (prendere x = A₀/(κb*): il rapporto è ≈ e^{x(κ·sup m − 1,5)}). A A₀ fisso
si può prendere κ = 1 pagando C ≈ e^{c₀A₀}, c₀ = sup_b (m(b) − 1,5)/b = 0,0867 (A₀ = 16: C ≈ 4,0; A₀ = 64: ≈ 257).

## 4. Che cosa è specifico del 2D e che cosa può sopravvivere in 3D
- **Specifico del 2D.** (i) Fattorizzazione esatta: l'energia libera di flusso è A·ℓ(β), funzione della sola area, legge dell'area esatta a
  ogni β; niente propagazione trasversa, niente stringa che fluttua (termine di Lüscher, entropia L_j), niente glueball (N è vuoto: Δ⁰ non
  esiste). (ii) Tutto il passo reticolare sta in **una funzione di una variabile**, m(b), che obbedisce a un'equazione di Riccati.
  (iii) I settori sono etichettati da un solo intero e il twist è la parità.
- **Che cosa suggerisce per il 3D [S/C].** (1) **Forma di P:** κ è un rapporto fra tensioni in unità fisiche, κ* = σ_continuo/sup_a σ_ret(a);
  in 3D l'area entra come ℓ², quindi **κ_3D² ≈ (σ/g⁴)_continuo / sup_β (σ̂(β)β²/16)**, più un fattore C che non è più costante (prefattori
  di stringa: potenza di ℓ). (2) **P_UV** in 2D è F2: «m(b) ≥ m(∞) per b ≥ b₁», cioè **la prima correzione di reticolo ha un segno definito**
  (+3/(4b): il reticolo confina di più del continuo) e vale non solo asintoticamente. L'analogo 3D: σ̂β²/16 tende al limite **dall'alto**
  per β ≥ β₁ — coerente con i dati di `fixed-box/` §4 (ℓ_c sale con n) ma è un enunciato sul segno di una correzione O(a), non una stima di
  stabilità; in 2D si dimostra con una **sopra-soluzione di un'equazione di flusso** (Riccati). Un analogo 3D sarebbe una disuguaglianza
  differenziale in β per l'energia libera di flusso a taglia fissa: non ne conosco [C]. (3) **P_medio** in 2D è F1+F3: nel regime di
  forte accoppiamento m è crescente (F3, facile: sviluppo convergente), e nel crossover serve solo un **tetto** sup m (F1), ottenuto con
  una certificazione numerica su un compatto di β. In 3D il tetto sup_β σ̂β² è una quantità del crossover (β ≈ 2–6) non certificabile oggi.
  (4) Serve solo un verso per ciascun lato: maggiorante sul fine, **minorante** sul grosso (in 3D il secondo è un certificato finito).
- **Onestamente:** la prova 2D non contiene alcuna idea che controlli la dinamica 3D; dà la forma giusta dell'enunciato (κ da un rapporto
  di tensioni, non monotonia compensata da κ < 1, segno della prima correzione) e un modello sottoponibile a referee e a Lean.

## 5. Enunciato per Lean (schizzo)
`R ν b := besselI (ν+1) b / besselI ν b`; `u n b := ∏ k in Finset.Icc 1 n, R k b`; `E A b := ∑' n, u (2n) b ^ A`; `O A b := ∑' n, u (2n+1) b ^ A`;
`δ A b := 2 * O A b / (E A b + O A b)`.
`theorem lemmaP_2d (A A₀ x : ℝ) (h₁ : 1 ≤ A₀) (h₂ : A₀ ≤ A) (hx : 2 ≤ x) : δ A (A / x) ≤ (1252/1000) * δ A₀ (A₀ / ((3/4) * x))`.
Lemmi intermedi: `riccati_R` (R′ = 1 − (2ν+1)R/b − R²), `R_le_exp_asinh`, `R_ge_amos`, `mul_asinh_div_mono`, `lead_term`, sommabilità di E, O.
La versione κ = 3/4 non richiede alcun calcolo numerico oltre alla maggiorazione di due serie geometriche; la versione κ = 0,88 richiede F1–F2
su un compatto (aritmetica a intervalli). Ostacolo pratico: le funzioni di Bessel modificate e le loro ricorrenze in Mathlib [non verificato].

## 6. Non verificato
Nessun referee. Le ricorrenze di Bessel e lo sviluppo in caratteri sono citati a memoria [K]. F1 e F2 su [1,6; 1,8] sono [cert] con le
ipotesi dette (non aritmetica a intervalli completa). C = 1 per ogni x è solo [N]. Il §4 è interpretazione [S/C], non dimostrazione.

---

## English version

# lemma-P-2d — Lemma P in 2D SU(2): statement, proof, constants

> **GPT Sol referee (10 Dec, `review-lemma-P-2d/`): correct with corrections.** Character expansion, twist sign and Riccati comparison checked; both versions hold for real A ≥ A₀ ≥ 1 (extension to real areas through the series). The referee's exact rational check also proves F1–F3 (1.69912 < sup m ≤ 1.6992) and 0.88276 < κ* < 0.88282: the κ = 0.88 version rises to [D] (new check, awaiting a second referee). C = 1 for every x stays [C]. Text corrections: state the extension to real areas; Aℓ is the exact exponent of the fundamental term and the vortex free energy is −log(1−δ); the tension ratio for 3D is a model and the sign of the UV correction in 3D stays open. Referee script rerun by the coordinator: identical output.


Claude Fable 5.2, 10 Dec 2026. **Not reviewed.** Labels: **[D]** proved here; **[cert]** certified with hypotheses (exact rational series,
conversion to double and libm `log`/`sqrt` correct to 10⁻¹²); **[N]** numerical (double, on a grid); **[S]** estimate; **[C]** conjecture;
**[K]** known (from memory). Script: `check_lemma_P.py` → `out_check_lemma_P.txt` (14 s, 1 thread; ends with `ALL CHECKS PASSED`):
`.venv/bin/python lemma-P-2d/check_lemma_P.py > lemma-P-2d/out_check_lemma_P.txt`.

**Erratum for `nucleus-twist/README.md` §0.3 and §3 (not modified: a referee is reading it).** The sentence "from A₀ = 4 Lemma P does not
hold with κ ≤ 1 for x ≥ 4" is **wrong**: there κ(A₀,x) > 1 means that the coarse lattice is *less* blind than the continuum, so P holds a
fortiori. P holds **from every A₀ ≥ 1** (Theorem below). What a small A₀ lacks is usefulness: there δ is small only as a power.

## 0. Outcome
- **[D] Theorem P (2D), κ = 3/4.** For every A ≥ A₀ ≥ 1 and every x ≥ x₁: **δ(A, A/x) ≤ C·δ(A₀, A₀/(κx))**, with C = 1.252 (x₁ = 2), 1.120
  (x₁ = 4), 1.078 (x₁ = 6); for A₀ ≥ 16: C = 1.109; 1.012; 1.002. Complete proof, only elementary inequalities plus a comparison lemma
  for a Riccati equation.
- **[D | F1–F3 cert] Theorem P (2D), κ = 0.88.** Same statement with κ = 0.88 and C = 1.214 (x₁ = 2), 1.102 (4), 1.067 (6); for A₀ ≥ 16:
  1.074; 1.006; 1.001. It uses three facts about **a single function of one variable**, m(b) = b·(−log(I₂(b)/I₁(b))), certified with exact series.
- **[N] Optimality.** κ* = 1.5/sup m = **0.8828** is the optimal value uniform in A₀: with κ = 0.89 the ratio grows without bound in A₀
  (3.6 at A₀ = 256, 170 at A₀ = 1024). With κ = 1 one needs C ≈ e^{0.0867·A₀}.
- **[N] More than proved.** On the grid the ratio δ_fine/δ_coarse(κx) is ≤ 0.998 for **every** x ∈ [0.01, 500] (i.e. C = 1 and no x₁),
  for κ = 0.75 and 0.88. Not proved: **[C]**.
- **No threshold A₀.** The lemma does not fail below any area; δ is not monotone in A (NUC §3) but the form with κ < 1 absorbs the non-monotonicity.

## 1. Statement
2D torus with A plaquettes, SU(2) Wilson action, weight e^{(β/2)tr U_p}. Character expansion [K]: Z = c₀^A Σ_{n≥0} u_n^A, Z[twist] =
c₀^A Σ_{n≥0} (−1)^n u_n^A, with n = 2j, **u_n(β) = I_{n+1}(β)/I₁(β) = Π_{k=1}^n R_k(β)**, R_ν := I_{ν+1}/I_ν. Hence
**δ(A,β) := 1 − Z[twist]/Z = 2O/(E+O)**, E = Σ_{n even} u_n^A ≥ 1, O = Σ_{n odd} u_n^A. Physical size: **x = A/β** (= g²·Area/4 with
β = 4/(g²a²)); in the continuum u_n^A → e^{−x·n(n+2)/2}. Put ℓ(b) := −log R₁(b) (lattice "string tension": the leading term of δ is
2e^{−Aℓ(β)}, an exact area law) and **m(b) := b·ℓ(b)** (tension in physical units; m(∞) = 3/2).

**Theorem P.** Let κ = 3/4, or κ = 0.88 (with F1–F3). For real A ≥ A₀ ≥ 1 and x ≥ x₁ > 0:
δ(A, A/x) ≤ C(x₁,κ,A₀)·δ(A₀, A₀/(κx)), with
C = (1 + Σ_{j≥1} Π_{k=2}^{2j+1} e^{−A₀ asinh((k+½)x₁/A₀)}) · (1 + Σ_{n≥1} Π_{k=1}^{n} e^{−A₀ asinh((k+½)κx₁/A₀)}), decreasing in A₀ and in x₁.

## 2. Proof
**Lemma 1 (Riccati) [D].** For ν ≥ 0, b > 0, with G_{a,c}(b) := b/(a + √(b²+c²)):
**G_{ν+½, ν+3/2} ≤ R_ν ≤ G_{ν+½, √((ν+½)(ν+3/2))} ≤ G_{ν+½, ν+½} = e^{−asinh((ν+½)/b)}.**
*Proof.* From the recurrences I_ν′ = I_{ν+1} + (ν/b)I_ν, I_{ν+1}′ = I_ν − ((ν+1)/b)I_{ν+1} [K]: R′ = f(b,R) := 1 − (2ν+1)R/b − R². With
s = √(b²+c²) a direct computation gives Φ(G) := G′ − f(b,G) = [s²(2ν+1−2a) + s(a(2ν+2−a) − c²) + c²]/(s(a+s)²). For a = ν+½: Φ ∝
s((ν+½)(ν+3/2) − c²) + c², which is > 0 if c² ≤ (ν+½)(ν+3/2) and equals c(c − s) < 0 if c = ν+3/2. Comparison: let D = G − R, D(0⁺) = 0. If
Φ > 0 and D(b₁) < 0, then either there is a last zero b₀ < b₁ with D′(b₀) = Φ > 0 (absurd), or D < 0 on (0,b₁], where
D′ > −((2ν+1)/b + G + R)D > 0, hence D > 0 (absurd). Symmetric for Φ < 0. Last inequality: G_{a,c} decreases in c; G_{a,a} = e^{−asinh(a/b)}. ∎
(These are the Amos and Simpson–Spector bounds [K from memory]; re-proved here. Grid ν = 0…60, b ∈ [10⁻³,10³]: no violation [N].)
**Consequences [D].** (a) R₁′ = −(R₁ − G_{3/2,3/2})(R₁ − ρ₋) > 0 (ρ₋ < 0): ℓ is decreasing. (b) ℓ_lo ≤ ℓ ≤ ℓ_hi, ℓ_lo(b) = log((1.5+√(b²+3.75))/b),
ℓ_hi(b) = log((1.5+√(b²+6.25))/b). (c) m′ = ℓ + 3 − b(1/R₁ − R₁) ∈ [ℓ_lo − 4/(1.5+√(b²+6.25)), ℓ_hi − 1.5/(1.5+√(b²+3.75))].
(d) t ↦ t·asinh(c/t) is increasing (asinh concave).

**Lemma 2 (leading term), κ = 3/4 [D].** For A ≥ A₀ > 0, x > 0: u₁(A/x)^A ≤ u₁(A₀/(κx))^{A₀}.
*Proof.* With z = x/A₀: by Lemma 1 and (d), u₁(A/x)^A ≤ e^{−A asinh(1.5x/A)} ≤ e^{−A₀ asinh(1.5z)} = (1.5z + √(1+2.25z²))^{−A₀}; and
u₁(A₀/(κx))^{A₀} ≥ (1.5κz + √(1+6.25κ²z²))^{−A₀}. With κ = 3/4 it suffices that √(1+1.875²z²) − √(1+1.5²z²) ≤ 0.375z, true because
√(1+p²z²) − √(1+q²z²) = (p²−q²)z²/(sum) ≤ (p−q)z. ∎

**Lemma 2′ (leading term), κ = 0.88 [D | F1–F3].** Same claim, if: **F1** m ≤ M̄ := 1.7017 on (0,∞) (κM̄ ≤ 1.5); **F2** m ≥ 1.5 on
[1.6, ∞); **F3** m increasing on (0, 1.6]. *Proof.* The claim is m(b_f) ≥ κ·m(b_c) with b_f = A/x ≥ κb_c, b_c = A₀/(κx). If b_f ≥ 1.6:
m(b_f) ≥ 1.5 ≥ κM̄ ≥ κm(b_c). If b_f < 1.6: m(b_f) ≥ m(κb_c) = κb_c·ℓ(κb_c) ≥ κb_c·ℓ(b_c) = κm(b_c) (F3, then ℓ decreasing). ∎
**F1–F3.** F3 **[D]**: on (0,1], (1,1.3], (1.3,1.5], (1.5,1.6] the lower bound of m′ in (c) is ≥ 0.302; 0.127; 0.041; 0.013 (both terms
are monotone). F2: for b ≥ 1.8 **[D]**, because m ≥ b·ℓ_lo(b), b·ℓ_lo(1.8) = 1.5009 ≥ 1.5 and φ(y) − 1.5y, φ(y) = log(1.5y + √(1+3.75y²)),
has a derivative that changes sign only once (positive then negative); on [1.6, 1.8] **[cert]**: grid of step 1/1024, minimum 1.6205,
Lipschitz margin 0.0008 (|m′| ≤ 1.5 from (c)). F1: on (0,1] **[D]** m ≤ b·log(1+4/b) ≤ log 5 = 1.6095; on [15.5, ∞) **[D]** m ≤ 1.5 +
3.125/b ≤ 1.7017; on [1, 15.5] **[cert]**: grid of step 1/512 with I₁, I₂ enclosed by exact rational series (80 terms, geometric tail),
maximum 1.699124 at b = 2.738, plus 1.5/1024 → 1.7006.

**Proof of Theorem P [D given the Lemmas].** Fine: δ ≤ 2O (E ≥ 1) and O = u₁^A(1 + Σ_{j≥1}Π_{k=2}^{2j+1}R_k^A), with R_k(A/x)^A ≤
e^{−A asinh((k+½)x/A)} ≤ e^{−A₀ asinh((k+½)x₁/A₀)} (Lemma 1, (d)). Coarse: δ ≥ 2u₁^{A₀}/Z_c, Z_c := E+O ≤ 1 + Σ_n Π_{k≤n} e^{−A₀ asinh((k+½)κx₁/A₀)}.
Lemma 2 (or 2′) compares the two leading terms. ∎ Check **[N]**: A₀ ∈ {1,2,4,16,64}, A/A₀ up to 4096 and the continuum, 142 values of x:
maximal ratio between 0.75 and 0.994 for x ≥ 1, always below the proved C.

## 3. Optimality and variants [N]
m rises from 0 (b → 0, power law u₁ ≈ b/4) to **sup m = 1.699124** at b* = 2.7375, then decreases to 3/2 (m = 3/2 + 3/(4b) + O(b⁻²)).
κ cannot exceed κ* = 1.5/sup m = 0.88281 uniformly in A₀ (take x = A₀/(κb*): the ratio is ≈ e^{x(κ·sup m − 1.5)}). At fixed A₀ one can
take κ = 1 at the price C ≈ e^{c₀A₀}, c₀ = sup_b (m(b) − 1.5)/b = 0.0867 (A₀ = 16: C ≈ 4.0; A₀ = 64: ≈ 257).

## 4. What is specific to 2D and what may survive in 3D
- **Specific to 2D.** (i) Exact factorisation: the flux free energy is A·ℓ(β), a function of the area only, an exact area law at every β;
  no transverse propagation, no fluctuating string (Lüscher term, entropy L_j), no glueballs (N is empty: Δ⁰ does not exist).
  (ii) The whole lattice-spacing dependence sits in **one function of one variable**, m(b), which obeys a Riccati equation.
  (iii) Sectors are labelled by a single integer and the twist is its parity.
- **What it suggests for 3D [S/C].** (1) **Form of P:** κ is a ratio of tensions in physical units, κ* = σ_continuum/sup_a σ_lat(a);
  in 3D the area enters as ℓ², so **κ_3D² ≈ (σ/g⁴)_continuum / sup_β (σ̂(β)β²/16)**, plus a factor C that is no longer constant (string
  prefactors: a power of ℓ). (2) **P_UV** in 2D is F2: "m(b) ≥ m(∞) for b ≥ b₁", i.e. **the first lattice correction has a definite sign**
  (+3/(4b): the lattice confines more than the continuum) and this holds not only asymptotically. The 3D analogue: σ̂β²/16 tends to its
  limit **from above** for β ≥ β₁ — consistent with the data of `fixed-box/` §4 (ℓ_c rises with n) but it is a statement on the sign of an
  O(a) correction, not a stability estimate; in 2D it is proved with a **supersolution of a flow equation** (Riccati). A 3D analogue would
  be a differential inequality in β for the flux free energy at fixed size: I know of none [C]. (3) **P_mid** in 2D is F1+F3: in the
  strong-coupling regime m is increasing (F3, easy: convergent expansion), and in the crossover only a **ceiling** sup m is needed (F1),
  obtained by a numerical certification on a compact set of β. In 3D the ceiling sup_β σ̂β² is a crossover quantity (β ≈ 2–6) that cannot
  be certified today. (4) Only one direction is needed on each side: an upper bound on the fine lattice, a **lower** bound on the coarse
  one (in 3D the latter is a finite certificate).
- **Honestly:** the 2D proof contains no idea that controls the 3D dynamics; it gives the right form of the statement (κ from a ratio of
  tensions, non-monotonicity compensated by κ < 1, sign of the first correction) and a model that can be refereed and formalised in Lean.

## 5. Statement for Lean (sketch)
`R ν b := besselI (ν+1) b / besselI ν b`; `u n b := ∏ k in Finset.Icc 1 n, R k b`; `E A b := ∑' n, u (2n) b ^ A`; `O A b := ∑' n, u (2n+1) b ^ A`;
`δ A b := 2 * O A b / (E A b + O A b)`.
`theorem lemmaP_2d (A A₀ x : ℝ) (h₁ : 1 ≤ A₀) (h₂ : A₀ ≤ A) (hx : 2 ≤ x) : δ A (A / x) ≤ (1252/1000) * δ A₀ (A₀ / ((3/4) * x))`.
Intermediate lemmas: `riccati_R` (R′ = 1 − (2ν+1)R/b − R²), `R_le_exp_asinh`, `R_ge_amos`, `mul_asinh_div_mono`, `lead_term`, summability of E, O.
The κ = 3/4 version needs no numerical computation beyond bounding two geometric series; the κ = 0.88 version needs F1–F2 on a compact
set (interval arithmetic). Practical obstacle: modified Bessel functions and their recurrences in Mathlib [not verified].

## 6. Not verified
No referee. The Bessel recurrences and the character expansion are quoted from memory [K]. F1 and F2 on [1.6, 1.8] are [cert] under the
stated hypotheses (not full interval arithmetic). C = 1 for every x is only [N]. §4 is interpretation [S/C], not proof.
