# lean-pilot — pilota di formalizzazione in Lean 4

Stato al 4 dic 2026, 16:58 circa (aggiunto il 10 dic: §4 `SeedCriterion.lean`). Lean v4.36.0 + Mathlib v4.36.0 (già in `.lake/`, nessuna nuova dipendenza).
**`lake build` passa senza `sorry`** (verificato con `grep` e con `#print axioms`: solo `propext`, `Classical.choice`,
`Quot.sound`, gli assiomi standard di Mathlib). Etichetta: **[D, verificato da Lean]** per gli enunciati qui sotto, che
sono *versioni formalizzate di pezzi* della catena, non la catena intera.

Tutti e tre i pezzi del prompt sono stati fatti; il pezzo 1 sia in forma diagonale sia in forma matriciale
(matrice reale simmetrica semidefinita positiva, tramite il teorema spettrale di Mathlib).

## Che cosa è formalizzato (enunciati Lean)

### 1. `LeanPilot/SpectralV.lean` — nucleo spettrale del Lemma V (`complete-theory/README.md` §C.2)
Base degli autovettori di T: λ₀ = `l0` > 0, altri autovalori `l r ∈ [0, l0]` (r in un `Finset I`), elementi diagonali
`k0`, `k r` di K con |k| ≤ a·λ₀^τ (è ciò che |⟨ψ,Kψ⟩| ≤ a·λ₀^τ‖ψ‖² dà sugli autovettori unitari). Con s = t − τ:
```lean
theorem lemmaV_core {ι : Type*} (I : Finset ι) (s τ : ℕ) (a l0 k0 : ℝ) (l k : ι → ℝ)
    (hl0 : 0 < l0) (hl : ∀ r, 0 ≤ l r) (hle : ∀ r, l r ≤ l0)
    (hk0 : |k0| ≤ a * l0 ^ τ) (hk : ∀ r, |k r| ≤ a * l0 ^ τ) :
    |(l0 ^ s * k0 + ∑ r ∈ I, l r ^ s * k r) / (l0 ^ (s + τ) + ∑ r ∈ I, l r ^ (s + τ)) - k0 / l0 ^ τ|
      ≤ 2 * a * nu I l0 l s          -- nu I l0 l s = ∑ r ∈ I, (l r / l0) ^ s
```
cioè |Tr(T^{t−τ}K)/Tr(T^t) − a₀| ≤ 2a·ν(t−τ) con a₀ = ⟨0|K|0⟩/λ₀^τ. Inoltre `nu_antitone` (ν decrescente in s) e
`lemmaV_core_mono` (stessa stima con ν(m) per ogni m ≤ t − τ), cioè esattamente il passo «≤ 2‖A‖_T ν_S(m)» della prova.
Osservazione: la semplicità di λ₀ non serve per la disuguaglianza (serve solo perché ν(s) → 0); a ≥ 0 è dedotto.

**Forma matriciale** (`LeanPilot/SpectralMatrix.lean`): T reale simmetrica semidefinita positiva su un tipo finito ι,
K matrice reale qualsiasi (basta il controllo della forma quadratica), i₀ indice dell'autovalore massimo:
```lean
theorem lemmaV_matrix {T : Matrix ι ι ℝ} (hT : T.PosSemidef) (K : Matrix ι ι ℝ) (i₀ : ι)
    (hpos : 0 < hT.1.eigenvalues i₀) (hmax : ∀ i, hT.1.eigenvalues i ≤ hT.1.eigenvalues i₀)
    (s τ : ℕ) (a : ℝ)
    (hK : ∀ v : ι → ℝ, |v ⬝ᵥ (K *ᵥ v)| ≤ a * hT.1.eigenvalues i₀ ^ τ * (v ⬝ᵥ v)) :
    |trace (T ^ s * K) / trace (T ^ (s + τ))
        - (⇑(hT.1.eigenvectorBasis i₀) ⬝ᵥ (K *ᵥ ⇑(hT.1.eigenvectorBasis i₀))) / hT.1.eigenvalues i₀ ^ τ|
      ≤ 2 * a * nu (univ.erase i₀) (hT.1.eigenvalues i₀) hT.1.eigenvalues s
```
cioè |Tr(T^{t−τ}K)/Tr(T^t) − ⟨e₀,Ke₀⟩/λ₀^τ| ≤ 2a·Σ_{i≠i₀}(λ_i/λ₀)^{t−τ}. Lemmi ausiliari: `trace_pow_mul`
(Tr(T^sK) = Σ_i λ_i^s (UᵀKU)_ii, da `spectral_theorem` + `map_pow` di `conjStarAlgAut`), `conj_diag`, `col_unit`.

### 2. `LeanPilot/Constants.lean` — aritmetica dei certificati (`architecture/assembly.py`, `gap_const`)
`C = 147/5`, `deltaS = -log(97/98)`, `gapConst ε` definita con gli stessi tre rami di `gap_const`.
- `deltaS_ge : 0.0102565 ≤ deltaS`, `deltaS_le : deltaS ≤ 0.0102566`;
- `log_seed_ge : 1.4283 ≤ log (1 / (C * 0.0081534))` e `gapConst_0081534 : 1.4283 ≤ gapConst 0.0081534`
  (controlla anche che 0,0081534 sia nel primo ramo, ε₀ ≤ δ_s);
- `half_log_ge : 0.6120 ≤ log (500/147) / 2`, `gapConst_031 : 0.6120 ≤ gapConst 0.031`, `gapConst_050 : 0.3060 ≤ gapConst 0.050`;
- `phys_031`: c(0,031)/Λ_M ≥ 0,1224 / 0,0612 / 0,0306 per Λ_M = 5 / 10 / 20 (Teorema 1 di `architecture/`, parte aritmetica);
- `seed_150`: a β = 1,50 con Δ(4) ≤ 0,0081534, m > c/4 ≥ 0,3570 e m/g² > c·β/16 ≥ 0,1339;
- `two_log_14_ge : 12.2 ≤ 2 * log (14 / 0.031)` (condizione t·E ≥ 2ln(14/ε₀) = 12,2).
Metodo: `Real.le_log_iff_exp_le` + maggioranti di Taylor di Mathlib (`Real.exp_bound'`, `Real.sum_le_exp_of_nonneg`),
spezzando l'esponente (exp 1,4283 = exp(0,71415)², exp 6,1 = exp(0,61)¹⁰), poi `norm_num` su razionali esatti.
Il margine più stretto è c(0,0081534): 1,428325… contro 1,4283 (margine relativo 2·10⁻⁵): passa con 12 termini di Taylor.

### 3. `LeanPilot/Doubling.lean` — mappa del raddoppio Δ ↦ 16Δ²
- `closed_form : 16 * iter Δ₀ k = (16 * Δ₀) ^ (2 ^ k)` e `iter_eq`;
- soglia: `step_lt_of_lt` (0 < Δ < 1/16 ⇒ 16Δ² < Δ), `lt_step_of_gt` (Δ > 1/16 ⇒ cresce), `step_eq_self_iff` (punti fissi 0 e 1/16);
- `iter_le_init`, `iter_antitone_step` (sotto 1/16 la successione decresce e resta ≥ 0);
- `doubly_exp_decay : 0 ≤ Δ₀ ≤ 0.031 → iter Δ₀ k ≤ 0.496 ^ (2 ^ k) / 16` e `doubly_exp_decay_half` (≤ (1/2)^(2^k)/16);
- `iter_succ_le_half` e `tail_sum_le : Σ_{j<N} Δ_{k+j} ≤ 2Δ_k` per Δ₀ ≤ 1/32 (somma convergente, come serve al Corollario V∞);
- esempi numerici: Δ₀ = 0,031 ⇒ Δ₃ < 2,3·10⁻⁴, Δ₅ < 10⁻¹⁰.

### 4. `LeanPilot/SeedCriterion.lean` — criterio «seme + raddoppio ⇒ gap» per sistemi di trasferimento (10 dic 2026)
Enunciati astratti, **senza `sorry`**, assiomi solo `propext`, `Classical.choice`, `Quot.sound` (`#print axioms` su tutti i
teoremi principali). Etichetta: **[D, verificato da Lean]** per le implicazioni; tutto ciò che è specifico di Yang–Mills è
**ipotesi esplicita**. *Non rivisto* da referee.
- **Punto 1, forma spettrale.** `defect T t := 2 log Tr T^t − log Tr T^(2t)`; per T reale simmetrica semidefinita positiva
  con autovalore massimo λ₀ > 0 in i₀: `defect_spectral` : d(T,t) = 2 log(1+a) − log(1+b), a = Σ_{i≠i₀}(λ_i/λ₀)^t,
  b = Σ_{i≠i₀}(λ_i/λ₀)^{2t} (λ₀ si cancella; da `trace_pow_mul`). `defect_nonneg` : d ≥ 0 è **dimostrato**, non ipotesi.
- **Punto 2, dal difetto al gap.** `ratio_le_of_defect` : d ≤ ε ⇒ (λ_i/λ₀)^t ≤ e^ε − 1 (è la stima di purezza dell'articolo,
  eq. (gap) nella prova del Lemma 3.3: **coincide**). `ratio_le_gSharp` : se ε < log 2, (λ_i/λ₀)^t ≤ g(ε) = u/(2 − u²),
  u = e^ε − 1, dalla disuguaglianza (1+y)²/(1+y²) ≤ e^d (un livello y più un resto r: b ≤ y² + r, a = y + r). `gap_of_defect` :
  t·(log λ₀ − log λ_i) ≥ log(1/g(ε)) per λ_i > 0. **Confronto [numerico, double]:** g ≈ u/2, quindi si guadagna ≈ log 2 su t·m
  rispetto all'articolo (ε = 0,031: 3,458 → 4,150; ε = 0,050: 2,970 → 3,662). Perché: l'articolo usa p₁ ≤ 1 − p₀ (come se tutto
  il peso eccitato potesse stare su un livello *senza* contare il suo quadrato in b); il caso peggiore vero è un solo livello,
  dove e^d = (1+y)²/(1+y²) ≈ 1 + 2y. Il guadagno è un fattore 2 in y, non cambia l'ordine di grandezza.
- **Punto 3, il criterio.** Struttura `Slice` (tipo finito, T simmetrica PSD — la positività di riflessione entra qui come
  ipotesi —, i₀, λ₀ > 0 massimo) e `TransferTelescope` (`slice : ℕ → Fin 3 → Slice`, le fette n×n, 2n×n, 2n×2n).
  (H1) è la **definizione** `Δ n = 4 d(T₁(n),n) + 2 d(T₂(n),n) + d(T₃(n),n)`; d_S ≥ 0 e d_S ≤ Δ sono dimostrati.
  (H2) `Δ(2^{k+1} n₀) ≤ K Δ(2^k n₀)²` (solo lungo la catena diadica) e (H3) `K Δ(n₀) ≤ q < 1`, K ≥ 2, sono **ipotesi**.
  `decay` : K Δ(2^k n₀) ≤ (K Δ(n₀))^{2^k}; `decay16` (K = 16, Δ(n₀) ≤ 0,031): Δ(2^k n₀) ≤ `iter` Δ(n₀) k ≤ 0,496^{2^k}/16
  (da `Doubling.lean`). `criterion` : per ogni k, ogni fetta s e ogni i ≠ i₀, (λ_i/λ₀)^{n₀} ≤ q; `criterion_gap` :
  n₀·(log λ₀ − log λ_i) ≥ log(1/q), **uniforme in k**; `criterion16_gap` : con K = 16 e seme 0,031, n₀·m ≥ 0,6931
  (il valore vero log(1/0,496) = 0,70117… [numerico]; Lean dimostra il minorante 0,6931 < log 2 < log(1/0,496)).
- **Confronto con il Lemma 3.3 (riga Δ(n₀) ≤ 0,031: m_M > ½ log(500/147)/n₀ = 0,61208/n₀, arrotondato per difetto).**
  Il nostro 0,6931/n₀ *sembra* migliore ma **non è confrontabile**: (i) (H2) con K = 16 è un'ipotesi, non un lemma
  dell'articolo — l'articolo dimostra la mappa a tre passi con F (Lemma 3.2) sui difetti direzionali, con C = 147/5 e limiti
  sulle orbite dei vertici, e non contiene Δ(2n) ≤ 16Δ(n)²; (ii) noi copriamo solo le tre fette del telescopio alle scale
  2^k n₀ (tempo n_k), l'articolo tutte le fette quadrate M ≥ n₀ (interpolazione d₁(n,M,M) ≤ Δ(n)); (iii) la nostra catena
  usa la stima grezza e^Δ − 1 ≤ 2Δ ≤ KΔ. La forma generale n₀·m ≥ log(1/(K Δ₀)) è la stessa della prima riga del Lemma 3.3,
  log(1/(C ε₀)), con K al posto di C = 147/5: istanziare (H2) con la mappa vera è il passo mancante.
- **Punto 4, Lemma A.** `lemmaA` : a ≤ 1, 0 ≤ y ≤ a, y² ≤ b ⇒ y(1/(1+a) − y/(1+b)) ≥ 0 (prova del referee:
  1 + b − y(1+a) = (1−y)² + y(1−a) + (b − y²)); `lemmaA_matrix` : la stessa per ogni livello j ≠ i₀ di una fetta.
- **Tempo di build** (portatile, `LEAN_NUM_THREADS=4`): modulo 2,6 s, `lake env lean` 2,3 s, `lake build` completo 5,0 s,
  3,3 GB RSS massimi.
- **Proposta al gruppo YM** (`repo-study/README.md` §4, decisione del committente): riscrivere `Slice`/`TransferTelescope` come
  istanza di `TransferSystem` (Tr T^t = Z tramite `partition_eq_trace`) e dedurre da `criterion` un `GappedTransfer` per ogni
  fetta del telescopio, lasciando (H2) e il seme come ipotesi numeriche dichiarate: un enunciato piccolo che non chiede di
  validare i nostri numeri.

## Che cosa resta fuori
- Pezzo 1: il caso complesso hermitiano (qui solo reale simmetrico, che è il caso del nucleo di trasferimento reale);
  la versione in dimensione infinita (operatori di classe traccia su L² della fetta);
  la definizione di K_A dal nucleo di trasferimento; le disuguaglianze C.1 (a),(b) e la somma sui d passi del Lemma V.
- Pezzo 2: il collegamento con il Lemma «Ordinary seed» (qui si verifica solo l'aritmetica delle costanti, non il lemma).
- Pezzo 3: il legame Δ_{k+1} ≤ 16Δ_k² con la teoria di gauge (qui la mappa è un'iterazione reale astratta).
- Nessuna parte della fisica (misure di Gibbs, matrice di trasferimento di SU(2)) è formalizzata.

## Tempo di compilazione (portatile, un file alla volta)
`lake env lean`: Doubling 3,8 s (1,9 GB RSS), Constants 3,9 s (2,6 GB), SpectralV 5,8 s (1,9 GB),
SpectralMatrix 2,8 s (3,2 GB). `lake build` dei singoli moduli in sequenza: 5–7 s ciascuno; `lake build` finale 4 s. Gli import sono mirati (non `import Mathlib`) per contenere la memoria.

## Dove riprendere / piano per il passo successivo
1. Pezzo 1: estendere `lemmaV_matrix` a 𝕜 = ℂ (`RCLike`) e collegarlo a un modello finito del nucleo di trasferimento
   (K_A con |K_A(U′,U)| ≤ ‖A‖_∞ T^τ(U′,U) ⇒ ipotesi `hK`, cioè la stima ‖A‖_T ≤ ‖A‖_∞ di §C.2).
2. Formalizzare C.1(a) (ν ≤ e^{d} − 1, è una disuguaglianza su vettori di probabilità) e il Corollario R.
3. Certificati: per costanti con molte cifre o funzioni come F(u) = −log(1 − (e^u − 1)²/2) su intervalli conviene
   un'aritmetica a intervalli verificata. **`leancert`** (roadmap Tau Ceti; descrizione *a memoria, non verificata*:
   libreria Lean 4 di aritmetica a intervalli/modelli di Taylor con tattiche che certificano limiti su funzioni
   trascendenti) sostituirebbe i passi manuali «spezza l'esponente + Taylor + `norm_num`» di `Constants.lean`.
   Come usarla: in un ramo separato, aggiungerla a `lakefile.toml` fissando una versione compatibile con Mathlib v4.36.0,
   riprovare prima gli stessi enunciati di `Constants.lean` (confronto diretto), poi le tabelle di `lemma_v.py`.
   Non installata ora, come richiesto.

---

# lean-pilot — Lean 4 formalization pilot (English)

Status as of 4 Dec 2026, about 16:58 (added 10 Dec: §4 `SeedCriterion.lean`). Lean v4.36.0 + Mathlib v4.36.0 (already in `.lake/`, no new dependency).
**`lake build` passes with no `sorry`** (checked with `grep` and `#print axioms`: only `propext`, `Classical.choice`,
`Quot.sound`, the standard Mathlib axioms). Label: **[D, checked by Lean]** for the statements below, which are
*formalized versions of pieces* of the chain, not the whole chain.

All three pieces of the prompt were done; piece 1 both in diagonal form and in matrix form (real symmetric
positive semidefinite matrix, through Mathlib's spectral theorem).

## What is formalized (Lean statements)

### 1. `LeanPilot/SpectralV.lean` — spectral core of Lemma V (`complete-theory/README.md` §C.2)
Eigenbasis of T: λ₀ = `l0` > 0, other eigenvalues `l r ∈ [0, l0]` (r in `Fin n`), diagonal elements `k0`, `k r` of K
with |k| ≤ a·λ₀^τ (what |⟨ψ,Kψ⟩| ≤ a·λ₀^τ‖ψ‖² gives on unit eigenvectors), r ranging over a `Finset I`. With s = t − τ, theorem `lemmaV_core`
(statement as in the Italian section) says |Tr(T^{t−τ}K)/Tr(T^t) − a₀| ≤ 2a·ν(t−τ), a₀ = ⟨0|K|0⟩/λ₀^τ,
ν(s) = Σ_r (λ_r/λ₀)^s. Also `nu_antitone` (ν decreasing in s) and `lemmaV_core_mono` (same bound with ν(m) for any
m ≤ t − τ), i.e. exactly the step "≤ 2‖A‖_T ν_S(m)" of the proof. Remark: simplicity of λ₀ is not needed for the
inequality (only for ν(s) → 0); a ≥ 0 is derived.

**Matrix form** (`LeanPilot/SpectralMatrix.lean`, theorem `lemmaV_matrix`, statement as in the Italian section): T real
symmetric positive semidefinite on a finite type ι, K any real matrix with |vᵀKv| ≤ a·λ₀^τ (v·v), i₀ the index of the
largest eigenvalue (> 0): |Tr(T^{t−τ}K)/Tr(T^t) − ⟨e₀,Ke₀⟩/λ₀^τ| ≤ 2a·Σ_{i≠i₀}(λ_i/λ₀)^{t−τ}. Auxiliary lemmas:
`trace_pow_mul` (Tr(T^sK) = Σ_i λ_i^s (UᵀKU)_ii, from `spectral_theorem` + `map_pow` of `conjStarAlgAut`), `conj_diag`, `col_unit`.

### 2. `LeanPilot/Constants.lean` — certificate arithmetic (`architecture/assembly.py`, `gap_const`)
`C = 147/5`, `deltaS = -log(97/98)`, `gapConst ε` defined with the same three branches as `gap_const`.
- `deltaS_ge : 0.0102565 ≤ deltaS`, `deltaS_le : deltaS ≤ 0.0102566`;
- `log_seed_ge : 1.4283 ≤ log (1 / (C * 0.0081534))` and `gapConst_0081534 : 1.4283 ≤ gapConst 0.0081534`
  (also checks that 0.0081534 is in the first branch, ε₀ ≤ δ_s);
- `half_log_ge : 0.6120 ≤ log (500/147) / 2`, `gapConst_031 : 0.6120 ≤ gapConst 0.031`, `gapConst_050 : 0.3060 ≤ gapConst 0.050`;
- `phys_031`: c(0.031)/Λ_M ≥ 0.1224 / 0.0612 / 0.0306 for Λ_M = 5 / 10 / 20 (Theorem 1 of `architecture/`, arithmetic part);
- `seed_150`: at β = 1.50 with Δ(4) ≤ 0.0081534, m > c/4 ≥ 0.3570 and m/g² > c·β/16 ≥ 0.1339;
- `two_log_14_ge : 12.2 ≤ 2 * log (14 / 0.031)` (condition t·E ≥ 2ln(14/ε₀) = 12.2).
Method: `Real.le_log_iff_exp_le` + Mathlib Taylor bounds (`Real.exp_bound'`, `Real.sum_le_exp_of_nonneg`), splitting the
exponent (exp 1.4283 = exp(0.71415)², exp 6.1 = exp(0.61)¹⁰), then `norm_num` on exact rationals. Tightest margin is
c(0.0081534): 1.428325… vs 1.4283 (relative margin 2·10⁻⁵); it passes with 12 Taylor terms.

### 3. `LeanPilot/Doubling.lean` — doubling map Δ ↦ 16Δ²
- `closed_form : 16 * iter Δ₀ k = (16 * Δ₀) ^ (2 ^ k)` and `iter_eq`;
- threshold: `step_lt_of_lt` (0 < Δ < 1/16 ⇒ 16Δ² < Δ), `lt_step_of_gt` (Δ > 1/16 ⇒ increases), `step_eq_self_iff` (fixed points 0 and 1/16);
- `iter_le_init`, `iter_antitone_step` (below 1/16 the sequence decreases and stays ≥ 0);
- `doubly_exp_decay : 0 ≤ Δ₀ ≤ 0.031 → iter Δ₀ k ≤ 0.496 ^ (2 ^ k) / 16` and `doubly_exp_decay_half` (≤ (1/2)^(2^k)/16);
- `iter_succ_le_half` and `tail_sum_le : Σ_{j<N} Δ_{k+j} ≤ 2Δ_k` for Δ₀ ≤ 1/32 (convergent sum, as needed for Corollary V∞);
- numerical examples: Δ₀ = 0.031 ⇒ Δ₃ < 2.3·10⁻⁴, Δ₅ < 10⁻¹⁰.

### 4. `LeanPilot/SeedCriterion.lean` — "seed + doubling ⇒ gap" criterion for transfer systems (10 Dec 2026)
Abstract statements, **no `sorry`**, axioms only `propext`, `Classical.choice`, `Quot.sound` (`#print axioms` on all main
theorems). Label: **[D, checked by Lean]** for the implications; everything specific to Yang–Mills is an **explicit
hypothesis**. *Not reviewed* by a referee.
- **Point 1, spectral form.** `defect T t := 2 log Tr T^t − log Tr T^(2t)`; for T real symmetric PSD with top eigenvalue
  λ₀ > 0 at i₀: `defect_spectral` : d(T,t) = 2 log(1+a) − log(1+b), a = Σ_{i≠i₀}(λ_i/λ₀)^t, b = Σ_{i≠i₀}(λ_i/λ₀)^{2t}
  (λ₀ cancels; from `trace_pow_mul`). `defect_nonneg` : d ≥ 0 is **proved**, not assumed.
- **Point 2, from defect to gap.** `ratio_le_of_defect` : d ≤ ε ⇒ (λ_i/λ₀)^t ≤ e^ε − 1 (the paper's purity bound, eq. (gap)
  in the proof of Lemma 3.3: **identical**). `ratio_le_gSharp` : if ε < log 2, (λ_i/λ₀)^t ≤ g(ε) = u/(2 − u²), u = e^ε − 1,
  from (1+y)²/(1+y²) ≤ e^d (one level y plus a remainder r: b ≤ y² + r, a = y + r). `gap_of_defect` :
  t·(log λ₀ − log λ_i) ≥ log(1/g(ε)) for λ_i > 0. **Comparison [numerical, double]:** g ≈ u/2, so t·m gains ≈ log 2 over the
  paper (ε = 0.031: 3.458 → 4.150; ε = 0.050: 2.970 → 3.662). Why: the paper uses p₁ ≤ 1 − p₀ (as if all excited weight could
  sit on one level *without* its square counting in b); the true worst case is a single level, where e^d = (1+y)²/(1+y²) ≈ 1 + 2y.
  The gain is a factor 2 in y, not a change of order.
- **Point 3, the criterion.** Structure `Slice` (finite type, symmetric PSD T — reflection positivity enters here as a
  hypothesis —, i₀, top eigenvalue λ₀ > 0) and `TransferTelescope` (`slice : ℕ → Fin 3 → Slice`, slices n×n, 2n×n, 2n×2n).
  (H1) is the **definition** `Δ n = 4 d(T₁(n),n) + 2 d(T₂(n),n) + d(T₃(n),n)`; d_S ≥ 0 and d_S ≤ Δ are proved.
  (H2) `Δ(2^{k+1} n₀) ≤ K Δ(2^k n₀)²` (only along the dyadic chain) and (H3) `K Δ(n₀) ≤ q < 1`, K ≥ 2, are **hypotheses**.
  `decay` : K Δ(2^k n₀) ≤ (K Δ(n₀))^{2^k}; `decay16` (K = 16, Δ(n₀) ≤ 0.031): Δ(2^k n₀) ≤ `iter` Δ(n₀) k ≤ 0.496^{2^k}/16
  (from `Doubling.lean`). `criterion` : for every k, slice s and i ≠ i₀, (λ_i/λ₀)^{n₀} ≤ q; `criterion_gap` :
  n₀·(log λ₀ − log λ_i) ≥ log(1/q), **uniform in k**; `criterion16_gap` : with K = 16 and seed 0.031, n₀·m ≥ 0.6931
  (true value log(1/0.496) = 0.70117… [numerical]; Lean proves the lower bound 0.6931 < log 2 < log(1/0.496)).
- **Comparison with Lemma 3.3 (row Δ(n₀) ≤ 0.031: m_M > ½ log(500/147)/n₀ = 0.61208/n₀, rounded down).** Our 0.6931/n₀
  *looks* better but is **not comparable**: (i) (H2) with K = 16 is a hypothesis, not a lemma of the paper — the paper proves
  the three-step map with F (Lemma 3.2) on directional defects, with C = 147/5 and vertex-orbit bounds, and does not contain
  Δ(2n) ≤ 16Δ(n)²; (ii) we cover only the three telescope slices at scales 2^k n₀ (time n_k), the paper all square slices
  M ≥ n₀ (interpolation d₁(n,M,M) ≤ Δ(n)); (iii) our chain uses the crude e^Δ − 1 ≤ 2Δ ≤ KΔ. The general form
  n₀·m ≥ log(1/(K Δ₀)) is the same as the first row of Lemma 3.3, log(1/(C ε₀)), with K in place of C = 147/5: instantiating
  (H2) with the true map is the missing step.
- **Point 4, Lemma A.** `lemmaA` : a ≤ 1, 0 ≤ y ≤ a, y² ≤ b ⇒ y(1/(1+a) − y/(1+b)) ≥ 0 (referee's proof:
  1 + b − y(1+a) = (1−y)² + y(1−a) + (b − y²)); `lemmaA_matrix` : the same for every level j ≠ i₀ of a slice.
- **Build time** (laptop, `LEAN_NUM_THREADS=4`): module 2.6 s, `lake env lean` 2.3 s, full `lake build` 5.0 s, 3.3 GB peak RSS.
- **Proposal to the YM group** (`repo-study/README.md` §4, the commissioner's decision): restate `Slice`/`TransferTelescope` as
  an instance of `TransferSystem` (Tr T^t = Z via `partition_eq_trace`) and derive from `criterion` a `GappedTransfer` for each
  telescope slice, keeping (H2) and the seed as declared numerical hypotheses: a small statement that does not ask anyone to
  validate our numbers.

## What is left out
- Piece 1: the complex Hermitian case (here only real symmetric, the case of a real transfer kernel); the
  infinite-dimensional version (trace-class operators on L² of the slice); the
  definition of K_A from the transfer kernel; inequalities C.1 (a),(b) and the sum over the d steps of Lemma V.
- Piece 2: the link with the "Ordinary seed" lemma (only the arithmetic of the constants is checked, not the lemma).
- Piece 3: the link Δ_{k+1} ≤ 16Δ_k² with the gauge theory (here the map is an abstract real iteration).
- No part of the physics (Gibbs measures, SU(2) transfer matrix) is formalized.

## Compile time (laptop, one file at a time)
`lake env lean`: Doubling 3.8 s (1.9 GB RSS), Constants 3.9 s (2.6 GB), SpectralV 5.8 s (1.9 GB),
SpectralMatrix 2.8 s (3.2 GB). `lake build` of the single modules in sequence: 5–7 s each; final `lake build` 4 s. Imports are targeted (not `import Mathlib`) to keep memory low.

## Where to resume / plan for the next step
1. Piece 1: extend `lemmaV_matrix` to 𝕜 = ℂ (`RCLike`) and connect it to a finite model of the transfer kernel
   (K_A with |K_A(U′,U)| ≤ ‖A‖_∞ T^τ(U′,U) ⇒ hypothesis `hK`, i.e. the bound ‖A‖_T ≤ ‖A‖_∞ of §C.2).
2. Formalize C.1(a) (ν ≤ e^{d} − 1, an inequality on probability vectors) and Corollary R.
3. Certificates: for constants with many digits or functions like F(u) = −log(1 − (e^u − 1)²/2) on intervals, verified
   interval arithmetic is preferable. **`leancert`** (Tau Ceti roadmap; description *from memory, not verified*: a Lean 4
   library of interval arithmetic / Taylor models with tactics certifying bounds on transcendental functions) would
   replace the manual "split exponent + Taylor + `norm_num`" steps of `Constants.lean`. How: on a separate branch, add
   it to `lakefile.toml` pinned to a version compatible with Mathlib v4.36.0, first re-prove the same statements of
   `Constants.lean` (direct comparison), then the tables of `lemma_v.py`. Not installed now, as requested.
