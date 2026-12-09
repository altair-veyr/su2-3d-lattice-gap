# Sussman–Alpöge YM3: dichiarazioni e architettura (27/11/2026)

Scritto dal coordinatore sul rapporto dell'agente SA (l'harness impedisce ai
subagenti di scrivere .md). [L] letto nelle fonti, [D] dedotto. Fonti in
`sa-3d/src/` (non committate): YM3_*.tex (HEAD), CHANGES, YMM2.pdf al commit
52cee13 (→ YMM2.txt). Le citazioni di YM3_main r.324 e YM3_II r.26096 sono state
ricontrollate dal coordinatore.

## 1. Dichiarazioni e stato
- [L] **Ambito**: SU(2) 3D, peso exp(−β Σ a_p), a_p = 1 − ½ tr U_p; spaziatura
  a_K = L^{−K} (L dispari), β = L^K b, label b = a_K β ~ 1/g² (lunghezza).
  Gruppi generali solo come schizzo (supplement r.195–200).
- [L] **Incondizionato (dichiarato)**: YM3_I (Teor. 0, A–C) limite del continuo
  delle correlazioni connesse di tr F² su tori fissati, OS e Wightman nelle
  componenti di clustering a piccolo accoppiamento di riferimento; YM3_main OS per
  tr[FF]; YM3_alt idem con RG a kernel di probabilità esatto che conserva Z.
- [L] **Aperto (dichiarato)**: YM3_main r.324 "The result leaves contact terms,
  uniqueness of the cutoff limit and a mass gap open". YM3_I r.669 nessun gap.
- [L] **Gap condizionale**: YMM2 §19 Teor. BK / YM3_II Teor. lh:box: sotto la
  *box inequality* BI (Def. 19.1) → Gibbs unico per cutoff, limite indipendente,
  vuoto unico, gap m* = 2 log(1/θ)/ℓ₀, area law. "The box inequality itself is an
  additional input" (YM3_II r.26096).
- [L] **Stato**: README "work-in-progress… written largely by LLM… not
  satisfactorily vetted".
- [D] UV/OS dichiarati completi ma non verificati; il gap dipende da una sola
  ipotesi, BI.

## 2. Architettura
- [L] **UV**: RG alla Bałaban (Teor. YMM1:D), traiettorie di first-passage con
  g ≤ γ, label b ≥ γ⁻²; confronto tra cutoff con errore C K^{p₀} L^{−K/10}.
- [L] **BI[b,ℓ₀,K₀;x₀]**: per ogni K ≥ K₀, con l_K = ℓ₀/(2a_K),
  e(l_K) = 2F(l,2l,2l) − F((2l)³) ≤ x₀ ≤ 0.069. Seme a lato fisico fisso, a ogni
  cutoff, per l'azione di Wilson.
- [L] **Scala del seme**: BM(6) dipende solo da t = ℓ/b; BI ⇔ δ∞(t₀) < 0.008625;
  Prop. 18.5: per β ≥ β♭, e(l) > 0.069 per l ≤ t◦β ⇒ lato reticolare ∝ β;
  per t → 0, δ ≈ log(1/t) + 2.09 (tori piccoli falliscono).
- [L] **Semi analitici** (Prop. 18.2): β ≤ x₀/(48 l³); X(l) ≤ 64 l² (6β)^{l/2}
  per β < 1/6. Nessuno a label fissa.
- [L] **"One cutoff decides"** (Teor. BM): BI da una sola disuguaglianza a un
  cutoff K₁ ≥ K⋆, ma con L > 2.13·10¹⁹ e cubi con > 10^{1.42·10¹¹} siti per lato.
- [L] **Raddoppio** (Prop. 19.4–19.6, Teor. BH/BI): (l,2l,2l) vs (2l)³,
  e_A(2m) ≤ 3.1072 e_A(m)², soglia 0.140559; criterio cubico alternativo
  X(l₀) ≤ 1/20; quattro settori di flusso (Lemma 18.9), tensione dei vortici.
- [L] **Continuo** (Teor. BK, BL): dato BI, gap uniforme nel cutoff, ∝ 1/b.
- [D] Stesso schema di OpenAI O(3) (RG esatto + seme a t = O(1) + raddoppio). In
  O(3) il seme è analitico; in YM3 manca: BI è esattamente il crossover.
