# note-scaling — Nota: difetto di raddoppio a grandezza fisica fissa
*English version below: [English version](#english-version)*

Agente Claude Opus 5.5, 9 dic 2026, su `prompts/NSC-nota-scaling-opus.md`; **rivista** il 9 dic dopo il referee GPT Sol
(`review-note-scaling/`, verdetto «pubblicabile come nota dopo correzioni sostanziali alla lettura numerica»). **Stato: correzioni
applicate; seconda lettura GPT (`review-note-scaling-2/`): «pubblicabile come nota con correzioni minori», applicate.** Nota LaTeX in inglese, 12 pagine con l'appendice, compila con `pdflatex` + `bibtex`
(nessun riferimento indefinito). Etichette: [D] dimostrato, [D | ip.] dimostrato date ipotesi, [cert] certificato con ipotesi,
[N] numerico, [stima], [C] congettura, [L] letteratura, [a memoria].

## Riassunto (italiano)
La nota affianca `paper-2026/` e non è una dimostrazione del gap: è **una riduzione più evidenza numerica**.
1. **Quadro.** Seme certificato Δ(4;β) < 0,050 su [1,50; 1,80] e lemma ordinario (Δ ≤ 0,050 ⇒ gap di fetta m_M > 0,3060/n) [cert/D,
   da `paper-2026/`]; Δ(2n) ≤ 16Δ(n)² per Δ(n) ≤ 0,031 è un corollario del Lemma 3.2. Oltre 1,80 serve una scatola di **grandezza fisica
   fissa** ℓ = g²L = 4n/β (piccole scatole falliscono: Prop. 18.5 di Sussman–Alpöge, sotto le loro ipotesi).
2. **Riduzione (Proposizione R) [D | A, B, C, seme].** m/g² > min{0,0336; 0,306/ℓ_max} per ogni β ≥ 1,5 (gap di fetta; realisticamente
   ≳ 0,034 ≈ 1/45 del valore fisico). **Priorità a Sussman–Alpöge**, con le differenze precise: Teorema BI(a) con X = Δ e 1/20; BI
   (Def. 19.1) sul difetto direzionale e lungo cutoff geometrici; Teorema BM con X_K = D_L e margini; δ∞(t) limite dell'**eccesso**.
3. **Mappa di Δ [N].** Integrazione termodinamica; per n = 8, 10, 12 **ancora Δ(B₀) = 0 assunta** (in riquadro nel testo). Soglie con
   bootstrap gaussiano dei nodi (matrice W), ultimo attraversamento crescente, attraversamenti multipli segnalati (14 % e 24 % delle
   repliche per n = 10, 12 a livello 1/20), Simpson–trapezi come sistematico. Sensibilità all'ancora (n = 8): ℓ_m(1/20) 7,46 → 8,10.
4. **Scaling [N + fit di letteratura].** «Riscalatura efficace coerente su n = 4…12»: con la scala fisica (glueball, c = 0,9: coefficiente della stringa
   trasferito alla massa, 1,20/1,324 = 0,906 da Teper eq. (63), β ≥ 4,5, incertezza indicativa; o tensione di stringa, eq. (67)) rms 1,0/0,8 % (glueball) ai livelli 0,25/0,5 contro 5,7/5,6 % in unità nude.
   La correzione 1 + c/β assorbe derive O(1/n) (c ottimale sugli stessi punti 0,95–1,02); **una deriva logaritmica asintotica non è
   esclusa**. Estrapolazioni marcate (n = 4: β_c < 3,75 per le masse, < 3,0 per l'eq. 67). Soglia 1/20 (senza n = 10): L·m = 11,8–12,5,
   L√σ = 2,50–2,75 [stima].
5. **Difetto a un passo [N].** Dipende dalla scala: 4→8 a taglia 6: +0,116 ± 0,028 (nuda), +0,011 ± 0,031 (glueball), −0,149 ± 0,031
   (stringa); errori nominali, semi uguali fra campagne a pari (N, β, catena), covarianza incrociata non stimata.
6. **Monotonia.** 2D [D]; ℤ₂ 3D falso [D + N] (esclude solo le dimostrazioni basate sulle sole proprietà comuni); Lemma A [D, non
   rivisto]; dati: nessuna violazione significativa, test del segno compatibile con zero.
7. **Coda gaussiana e Lemma C.** κ (GLS, covarianza piena) 0,104–0,109 per n = 4, 6, 8, 12, ma **0,092 ± 0,005 per n = 10** contro
   σ/g⁴ = 0,112: l'attribuzione ai toreleoni è un'**ipotesi** da verificare con le misure spettrali dirette (`flux-box/`, coda `out_flux`);
   il modello di stringa senza parametri di `fixed-box/` §8 la sostiene con le stesse riserve. Lemma C (criterio sufficiente): soglia
   2 log(14/ε₀) ≤ 12,23 (ε₀ = 0,031), ≤ 11,27 (0,050).

## Correzioni dopo il referee GPT (`review-note-scaling/`)
Applicate tutte e nove le richieste del coordinatore:
1. Soglie: niente inviluppi Δ ± σ; bootstrap gaussiano sui g con la matrice W (20 000 repliche, seme fisso), percentili 1σ e 3σ,
   attraversamenti multipli/assenti in tabella, colonna Simpson→trapezi. Gli enunciati a 3σ restano solo ai nodi misurati.
2. Ancora Δ(B₀) = 0 in riquadro; tabella di sensibilità n = 8 (0 / 0,0487 / bootstrap con ancora N(0,0487; 0,0507)); scenario +0,02
   (rms a 1/20 da 4,4 a 7,4 %) citato dall'output del referee.
3. Scaling riformulato; origine di c = 0,9 documentata (Teper eq. 63; eq. 65 dà 0,7 ± 0,3); estrapolazioni marcate (eq. 67 da β = 3,
   tab. 23 da 3,75, eq. 63 da 4,5); Lucini–Teper tab. 5 per 0,3351(8) (voce nuova in `note.bib`, dati di rivista a memoria); corretta
   la lettura dell'eq. (49) di Teper (riguarda rapporti di masse).
4. Difetto a un passo con tre scale; tolto «compatibile con 0 ovunque»; semi e covarianza incrociata dichiarati; condizioni mancanti per (B).
5. Test del segno «compatibile con zero»; obiezione ℤ₂ circoscritta.
6. κ per n = 10 riportato; attribuzione come ipotesi; `flux-box/` e `fixed-box/` §8 citati.
7. Lemma C: soglie esatte arrotondate per eccesso; tolta l'attribuzione quantitativa del fattore 1,3 ai flussi.
8. Sussman–Alpöge: distinzioni BI(a)/Def. 19.1/BM/δ∞ (ricontrollate su `sa-3d/src/YMM2.txt`); dettagli UV marcati «from memory»;
   Bałaban: abstract e DOI verificati dal referee, contenuto a memoria.
9. Appendice di riproducibilità (campagne, semi, regole d'analisi, comandi) e `MANIFEST.sha256` (23 file).
Inoltre: precisati gap di fetta, raddoppio interno al lemma, unicità solo periodica, (C) dimostrabile anche analiticamente.
**Non applicato:** stima della covarianza incrociata fra campagne e snapshot dei dati a blocchi (richiedono le catene grezze sul
workstation, escluso da questo compito); la derivazione del fit di progetto per la massa resta quella di `lit-continuum/` (nessun nuovo fit).

**Seconda lettura GPT: correzioni minori applicate** (`review-note-scaling-2/`): 1/20 coincide con la terza soglia; Prop. 18.5(c)
come minimo lineare in β (la taglia fisica fissa è una scelta da studiare); dettagli UV a memoria omessi (Bałaban: solo abstract);
filtro sul nodo finale e percentili condizionati all'accettazione; partenze sopra soglia (49,1 %) distinte dall'assenza di
attraversamento (30,7 %) nello scenario dell'ancora, con indipendenza dichiarata; quadratura come confronto; c come coefficiente della
stringa trasferito alla massa, incertezza di scala non propagata; massimo scarto di D in unità di errore nominale; inversione su griglia
fitta; Lemma C con gap relativi al vuoto, ipotesi sulle tracce, criterio sufficiente e confronti alla stessa soglia e scala
(ℓ_m ≥ 7,11 contro 7,46–7,86; ℓ_σ ≥ 10,02 contro 7,45–8,19); κ adimensionale. Restano non applicate covarianza incrociata e snapshot a blocchi.

## File
- `note.tex`, `note.bib`, `note.pdf` (compilato), file ausiliari LaTeX.
- `tables.py` → `tables.txt` e `tables/{thresholds,anchor,spread,onestep,tail}.tex`. Riproduzione: `.venv/bin/python note-scaling/tables.py`
  (< 1 s), poi in `note-scaling/`: `pdflatex note; bibtex note; pdflatex note; pdflatex note`. I numeri coincidono con
  `review-note-scaling/output.txt` (stessa matrice W, ricalcolo dai nodi archiviati entro 10⁻⁷).
- `MANIFEST.sha256`: hash di sorgenti, CSV e script usati (`sha256sum -c note-scaling/MANIFEST.sha256` da `mass_gap_YM/`).

## Che cosa NON è verificato
Le correzioni minori della seconda lettura non sono state rilette. Ancora Δ(B₀) = 0 per n ≥ 8, sistematico Simpson–trapezi e covarianza fra campagne
fuori dalle barre d'errore. Deriva logaritmica asintotica non esclusa. Euristiche sul continuo non documentate.

---

## English version

Agent Claude Opus 5.5, 9 Dec 2026, on `prompts/NSC-nota-scaling-opus.md`; **revised** on 9 Dec after the GPT Sol referee
(`review-note-scaling/`, verdict "publishable as a note after substantial corrections to the numerical reading"). **Status: corrections
applied; second GPT reading (`review-note-scaling-2/`): "publishable as a note with minor corrections", applied.** LaTeX note in English, 12 pages with the appendix, builds with `pdflatex` + `bibtex`
(no undefined references). Labels: [D] proved, [D | hyp.] proved given hypotheses, [cert] certified with hypotheses, [N] numerical,
[estimate], [C] conjecture, [L] literature, [from memory].

### Summary
The note accompanies `paper-2026/` and is not a proof of the gap: it is **a reduction plus numerical evidence**.
1. **Framework.** Certified seed Δ(4;β) < 0.050 on [1.50, 1.80] and the ordinary lemma (Δ ≤ 0.050 ⇒ slice gap m_M > 0.3060/n) [cert/D,
   from `paper-2026/`]; Δ(2n) ≤ 16Δ(n)² for Δ(n) ≤ 0.031 is a corollary of Lemma 3.2. Beyond 1.80 one needs a box of **fixed physical
   size** ℓ = g²L = 4n/β (small boxes fail: Sussman–Alpöge Prop. 18.5, under their hypotheses).
2. **Reduction (Proposition R) [D | A, B, C, seed].** m/g² > min{0.0336, 0.306/ℓ_max} for every β ≥ 1.5 (slice gap; realistically
   ≳ 0.034 ≈ 1/45 of the physical value). **Priority to Sussman–Alpöge**, with the precise differences: Theorem BI(a) with X = Δ and 1/20;
   BI (Def. 19.1) on the directional defect along geometric cutoffs; Theorem BM with X_K = D_L and margins; δ∞(t) is the limit of the **excess**.
3. **Map of Δ [N].** Thermodynamic integration; for n = 8, 10, 12 **anchor Δ(B₀) = 0 assumed** (boxed in the text). Thresholds by a
   Gaussian bootstrap of the nodes (matrix W), last upward crossing, multiple crossings flagged (14 % and 24 % of the replicas for
   n = 10, 12 at level 1/20), Simpson–trapezoid as a systematic. Anchor sensitivity (n = 8): ℓ_m(1/20) 7.46 → 8.10.
4. **Scaling [N + literature fits].** "Effective rescaling consistent on n = 4…12": with the physical scale (glueball, c = 0.9: string coefficient
   transferred to the mass, 1.20/1.324 = 0.906 from Teper eq. (63), β ≥ 4.5, indicative uncertainty; or string tension, eq. (67)) rms 1.0/0.8 % (glueball) at levels 0.25/0.5 vs 5.7/5.6 % in bare units. The
   correction 1 + c/β absorbs O(1/n) drifts (optimal c on the same points 0.95–1.02); **an asymptotic logarithmic drift is not
   excluded**. Extrapolations marked (n = 4: β_c < 3.75 for masses, < 3.0 for eq. 67). Level 1/20 (without n = 10): L·m = 11.8–12.5,
   L√σ = 2.50–2.75 [estimate].
5. **One-step defect [N].** Scale-dependent: 4→8 at size 6: +0.116 ± 0.028 (bare), +0.011 ± 0.031 (glueball), −0.149 ± 0.031 (string);
   nominal errors, seeds equal across campaigns at equal (N, β, chain), cross-covariance not estimated.
6. **Monotonicity.** 2D [D]; 3D Z₂ false [D + N] (excludes only proofs based on the shared properties alone); Lemma A [D, not reviewed];
   data: no significant violation, sign test compatible with zero.
7. **Gaussian tail and Lemma C.** κ (GLS, full covariance) 0.104–0.109 for n = 4, 6, 8, 12, but **0.092 ± 0.005 for n = 10** vs
   σ/g⁴ = 0.112: the torelon attribution is a **hypothesis** to be tested by direct spectral measurements (`flux-box/`, queue `out_flux`);
   the parameter-free string model of `fixed-box/` §8 supports it with the same reservations. Lemma C (sufficient criterion): threshold
   2 log(14/ε₀) ≤ 12.23 (ε₀ = 0.031), ≤ 11.27 (0.050).

### Corrections after the GPT referee (`review-note-scaling/`)
All nine items requested by the coordinator were applied:
1. Thresholds: no Δ ± σ envelopes; Gaussian bootstrap of g with matrix W (20 000 replicas, fixed seed), 1σ and 3σ percentiles,
   multiple/absent crossings in the table, Simpson→trapezoid column. 3σ statements kept only at measured nodes.
2. Anchor Δ(B₀) = 0 boxed; n = 8 sensitivity table (0 / 0.0487 / bootstrap with anchor N(0.0487, 0.0507)); +0.02 scenario (rms at 1/20
   from 4.4 to 7.4 %) quoted from the referee output.
3. Scaling reworded; origin of c = 0.9 documented (Teper eq. 63; eq. 65 gives 0.7 ± 0.3); extrapolations marked (eq. 67 from β = 3,
   Tab. 23 from 3.75, eq. 63 from 4.5); Lucini–Teper Tab. 5 for 0.3351(8) (new `note.bib` entry, journal data from memory); corrected the
   reading of Teper eq. (49) (it concerns mass ratios).
4. One-step defect with three scales; removed "compatible with 0 everywhere"; seeds and cross-covariance stated; missing conditions for (B).
5. Sign test "compatible with zero"; Z₂ objection restricted.
6. κ for n = 10 reported; attribution as hypothesis; `flux-box/` and `fixed-box/` §8 cited.
7. Lemma C: exact thresholds rounded up; removed the quantitative attribution of the factor 1.3 to flux sectors.
8. Sussman–Alpöge: BI(a)/Def. 19.1/BM/δ∞ distinctions (rechecked in `sa-3d/src/YMM2.txt`); UV details marked "from memory"; Bałaban:
   abstract and DOI checked by the referee, content from memory.
9. Reproducibility appendix (campaigns, seeds, analysis rules, commands) and `MANIFEST.sha256` (23 files).
Also: slice gap, doubling internal to the lemma, periodic-only uniqueness, (C) also provable analytically.
**Not applied:** estimate of the cross-campaign covariance and a snapshot of block-level data (they need the raw chains on the workstation,
excluded from this task); the project mass fit is still the one of `lit-continuum/` (no new fit).

**Second GPT reading: minor corrections applied** (`review-note-scaling-2/`): 1/20 coincides with the third threshold; Prop. 18.5(c)
as a lower bound linear in β (fixed physical size is a choice under study); UV details from memory omitted (Bałaban: abstract only);
final-node filter and percentiles conditional on acceptance; start-above (49.1 %) distinguished from no crossing (30.7 %) in the anchor
scenario, with independence stated; quadrature as a comparison; c as a string coefficient transferred to the mass, scale uncertainty
not propagated; largest deviation of D in units of nominal error; inversion on a fine grid; Lemma C with gaps relative to the vacuum,
trace hypotheses, sufficient criterion and comparisons at the same threshold and scale (ℓ_m ≥ 7.11 vs 7.46–7.86; ℓ_σ ≥ 10.02 vs
7.45–8.19); κ dimensionless. Still not applied: cross-covariance and block-level snapshot.

### Files
- `note.tex`, `note.bib`, `note.pdf` (built), LaTeX auxiliary files.
- `tables.py` → `tables.txt` and `tables/{thresholds,anchor,spread,onestep,tail}.tex`. Reproduce: `.venv/bin/python note-scaling/tables.py`
  (< 1 s), then in `note-scaling/`: `pdflatex note; bibtex note; pdflatex note; pdflatex note`. Numbers agree with
  `review-note-scaling/output.txt` (same matrix W; recomputation from the archived nodes within 10⁻⁷).
- `MANIFEST.sha256`: hashes of sources, CSV and scripts used (`sha256sum -c note-scaling/MANIFEST.sha256` from `mass_gap_YM/`).

### Not verified
The minor corrections of the second reading have not been re-read. Anchor Δ(B₀) = 0 for n ≥ 8, Simpson–trapezoid systematic and cross-campaign covariance
outside the error bars. Asymptotic logarithmic drift not excluded. Continuum heuristics not documented.
