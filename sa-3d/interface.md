# Interfaccia: il nostro seme SU(2) L=3 e la costruzione di Sussman–Alpöge

Scritto dal coordinatore sul rapporto dell'agente SA. [L] letto, [D] dedotto.

## Il nostro seme è un input? Solo in parte
**Esistente**
1. [L+D] Stessa normalizzazione (exp(β Tr U/2) = e^β·exp(−βΣa_p), le costanti si
   cancellano): il nostro Δ(3) è il loro X(3), ed e(3) ≤ X(3).
2. [D] Per β ≤ 1.465: e(3) ≤ 0.0484 < 0.069 e X(3) ≤ 1/20 (margine 1.6·10⁻³):
   **su quel reticolo a β fisso** Gibbs periodico unico, area law, gap sulle
   sezioni ≥ 6 (Prop. 19.6(a)). Risultato reticolare, non continuo.

**Distanza da BI**
3. [D] β: BI chiede la disuguaglianza lungo β = L^K b → ∞; noi β ≤ 1.465.
4. [D] Lato: BI impone l ≳ t◦β; stima fisica non certificata (√σ ≈ 0.335 g²,
   m₀₊₊ ≈ 1.6 g²): l ≈ (1–1.5)β; noi l = 3 in forte accoppiamento (a√σ ≈ 1).
5. [D] Azione: BI è sull'azione di Wilson fine; un seme grossolano richiede un RG
   esatto che conservi Z (YM3_alt). e(l) è bilanciato in volume, quindi
   e_fine(l) = e_eff(l/L^k), ma l'azione effettiva a β_eff ~ 2 ha correzioni non piccole.
6. [D] Robustezza: |δe| ≤ 3Σ|δS| sul box (2l)³; a l=3 con margine 1.6·10⁻³ si
   tollerano ~2·10⁻⁶ per sito, molto meno delle correzioni RG.

## Cosa servirebbe per chiudere YM3 continuo con gap
**Da adattare**
7. Controllo RG con costanti effettive fino a β_eff ~ 3–10 su tori (l,2l,2l),
   con stime numeriche delle correzioni polimeriche (oggi L > 10¹⁹, γ non quantificato).
8. Certificato esteso da Wilson puro a una famiglia di azioni (Wilson + polimeri
   di norma ≤ ε), con soglia x₀ = 0.069 invece di δ_s per guadagnare margine.

**Idea nuova**
9. Certificare e(l) ≤ 0.069 a l ≈ 6–15, β ≈ 3–10 (box 15×30×30 per SU(2)): il
   nostro metodo a L=3 non scala; servirebbe un'espansione in cluster attorno a
   un'azione bloccata o un bound di Peierls/variazionale sui settori di flusso.
10. Oppure un argomento analitico per δ∞(t₀) < 0.008625: equivale al gap 3D non
    perturbativo.

**Stima onesta [D]**: combinare i due lavori non chiude il problema. Il nostro
seme vive a β = O(1), l = 3; BI richiede β → ∞ con l ∝ β. La finestra
intermedia (crossover) resta scoperta da entrambi — come in 4D.
