# Riassunto dello stato del paper (italiano)

Il paper (`paper.tex`, in inglese) è una bozza per lettori esperti di teoria di gauge su reticolo. Stato:
- **Dimostrato.** Lemma di raddoppio ordinario, identità twist–traccia per SU(2) e **Teorema FF** (criterio a flusso nullo
  con ritorno alla traccia ordinaria al doppio del lato del seme), riletto da due referee di modello (Sonnet e GPT).
- **Certificato con ipotesi.** Difetti ordinari ai singoli β = 1,0; 1,465; 1,5; 1,508; con FF, difetto sotto soglia ai singoli
  accoppiamenti isolati β = 1,50; 1,55; 1,60; 1,65; 1,70; 1,75; 1,80 (nessun intervallo continuo): sotto la soglia simmetrica a β = 1,50–1,65 e sotto una soglia asimmetrica
  fino a β = 1,80 (margine sottile a 1,80). Valgono solo ai punti calcolati, non fra l'uno e l'altro.
- **Programma di induzione H1–H3 (condizionale).** H1 = base certificata su un'ottava di β, H2 = passo unilaterale
  Δ(2N;φ(β)) − Δ(N;β) ≤ C/N², H3 = raddoppio. Il teorema condizionale è dimostrato; la stima chiave H2 è **aperta**
  (solo evidenza numerica: Casimir reticolare, perturbazione, Monte Carlo, Z₂ esatto).
- **Numerico.** Soglia necessaria sui toreleoni (n/β ≳ 1,9 a δ = 0,031).
- **Aperto.** H2 e il crossover fra accoppiamento debole e semi; copertura continua in β; revisione umana (finora solo
  referee di modello).

# Summary of the paper's status (English)

The paper (`paper.tex`, written in English) is a draft for readers expert in lattice gauge theory. Status:
- **Proved.** Ordinary doubling lemma, twist–trace identity for SU(2) and the **FF Theorem** (flux-free criterion with a
  return to the ordinary trace at twice the seed side), re-read by two model referees (Sonnet and GPT).
- **Certified with hypotheses.** Ordinary defects at individual β = 1.0; 1.465; 1.5; 1.508; with FF, defect below threshold
  at the isolated couplings β = 1.50, 1.55, 1.60, 1.65, 1.70, 1.75, 1.80 (no continuous interval): below the symmetric threshold at β = 1.50–1.65 and below an
  asymmetric threshold up to β = 1.80 (thin margin at 1.80). They hold only at the computed points, not in between.
- **Induction programme H1–H3 (conditional).** H1 = certified base on one octave of β, H2 = one-sided step
  Δ(2N;φ(β)) − Δ(N;β) ≤ C/N², H3 = doubling. The conditional theorem is proved; the key estimate H2 is **open**
  (numerical evidence only: lattice Casimir, perturbation theory, Monte Carlo, exact Z₂).
- **Numerical.** Necessary threshold on torelons (n/β ≳ 1.9 at δ = 0.031).
- **Open.** H2 and the crossover between weak coupling and the seeds; continuous coverage in β; human review (so far only
  model referees).

---

# PF2 · Doubling criteria and the cost of electric flux

Bozza in inglese per un lettore esperto di teoria di gauge su reticolo. La nota raccoglie il lemma ordinario, i semi Wilson a `n = 3, 4`, l'identità twist–traccia per SU(2), il teorema FF e il limite spettrale necessario sui toreleoni. Attribuisce il precedente del raddoppio al programma Sussman–Alpöge. Le verifiche scientifiche finora documentate sono di referee modello. La bozza è destinata a revisione umana.

## Compilazione

Dal repository, con LaTeX e BibTeX già disponibili:

```sh
cd paper-ff
pdflatex -interaction=nonstopmode paper.tex
bibtex paper
pdflatex -interaction=nonstopmode paper.tex
pdflatex -interaction=nonstopmode paper.tex
```

La bibliografia si legge da [note/refs.bib](../note/refs.bib). Ricompilare mantenendo la struttura del repository.

## Stato dei risultati

- **Dimostrato.** Lemma ordinario, identità twist–traccia, mappa FF stretta e disuguaglianza spettrale a una scala. Ripetuti i sei controlli razionali dei vertici per le soglie asimmetriche. [Lemma SU(2)](../su2-design/lemma-su2.md) · [Referee FF](../review-fluxfree/README.md) · [Prova e referee Day 2](../review-day2/README.md).
- **Certificato con ipotesi.** Difetti ordinari ai singoli accoppiamenti 1.0, 1.465, 1.5 e 1.508, con ipotesi aritmetiche e stato delle repliche per riga. Per 1.465 la nota usa il tetto 0.04835283, arrotondato per eccesso dal log. La versione corrente a `n = 3, β = 1.5` è successiva alla revisione R5. Verificata la ricombinazione razionale degli estremi dei due semi a `n = 4`. [Nota tecnica](../note/note.tex) · [R3](../review-su2/review.md) · [R4](../review-t3/review.md) · [Log a β = 1.465](../su2-beta/results/certify-T2b-1.465.log) · [Log a n = 3, β = 1.5](../su2-tail/rigorous/exact-interval-1.5-rigorous.log) · [R7](../review-final/review.md) · [R8](../review-1508/review.md).
- **Numerico.** La soglia necessaria (n/β ≳ 1.9) a `δ = 0.031` usa il modello di stringa e la conversione della tensione. Il rapporto del referee discute il settore diagonale, mentre il ciclo che stampa la tabella riprodotta usa il ramo assiale con fononi e momenti e lascia il termine diagonale disattivato. La coincidenza con la rottura MC resta compatibile. Le ancore termiche 2.6 e 2.0 in unità di `1/T_c` usano criteri diversi e, per FF, la taglia base. [Rapporto](../review-nogo/README.md) · [Script numerico](../review-nogo/check_extra_states.py) · [Scala termica](../elegant-numeric/README.md).
- **Aperto.** Restano da giustificare (Hess) per il funzionale interagente e la stima del difetto su una taglia fisica ammissibile con margine per la coda fra cutoff. La scala di circa `2/T_c` è un riferimento numerico. [Hess](../hess-status/README.md) · [Riduzione](../reduction-core/README.md) · [Traccia e gap di scatola](../elegant-config/README.md).

## Stato FF e segnaposti

Nessun `\todo{}` rimasto in `paper.tex` (resta solo la definizione della macro). La bozza ora è di 14 pagine.

- **CFF2, β = 1.5.** Riportato come *certificato con ipotesi*: `Δ(4) ≤ 0.013779427`, con soli tori di lato ≤ 4; sotto 0.031 e 0.050, **non** sotto δ_s ≈ 0.0102565. Nessun dato Monte Carlo nel maggiorante; il toro `8³` e il tetto `4³` non sono vincolanti. Confronto ordinario: 0.0390358186 (usa `8³`). Revisione: un referee di modello (Sonnet 5.5), nessuna revisione umana; motore strands e Rayleigh `double8` non rivisti in modo indipendente. Include una frase sulla discrepanza apparente di `r₂` (limite di risoluzione MC). [Referee](../review-cff2/README.md) · [Bilancio CFF2](../certify-ff/README.md) · [Log aggregato](../certify-ff/assemble.log).
- **CFF3, β = 1.75.** Riportato come stato: maggiorante certificato 0.130918744, sopra soglia, non rivisto da referee; collo di bottiglia: maggiorante della traccia `P422` sulla fetta `2×2`; lavoro in corso (CFF4). [Esito CFF3](../certify-ff/README.md).
- **Aperto.** CFF4, revisione di CFF3, revisione umana, raggiungimento di δ_s.
