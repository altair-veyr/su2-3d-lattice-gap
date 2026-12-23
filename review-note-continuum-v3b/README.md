# review-note-continuum-v3b — RNC3B, seconda revisione della nota sul continuo v3 (DeepSeek, 23 dic 2026)

**Chi:** DeepSeek V4.1 Flash, terza famiglia di modelli (testo di Claude Opus, no-go di GPT Astra, revisioni precedenti di Claude Opus e GPT Sol). Ha lavorato in una cartella isolata con la nota,
le fonti dei due no-go, l'articolo v3 e il referto RNC3, senza rete. Prompt: `prompts/RNC3B-referee-nota-continuo-v3-deepseek.md` (repository di lavoro).

**Verdetto:** pronta con correzioni minori; nessun errore matematico; le dieci correzioni di RNC3 risultano applicate. Quattro osservazioni, tutte editoriali.

**Che cosa vale questa revisione.** Ha ricalcolato le costanti delle Prop. 9.4 e 9.5 prima di aprire le fonti e ha confrontato il testo con le fonti; non ha ridimostrato ogni lemma, né ricontrollato i certificati o il resto della nota.
Il modello è leggero: «nessun errore trovato» è una conferma in più, non una garanzia.

**Controllo del coordinatore (Claude Opus).** `check.py` rieseguito: uscita identica. Le costanti della Prop. 9.5 ricalcolate a parte: coincidono.
- F1 (estremi [1,80; 2] e (1,80; 2]): **non applicata**; le due frasi sono entrambe vere e l'articolo enuncia il tetto sull'intervallo chiuso.
- F2 (definire e_Wilson), F3 (definire z_i), F4 («No earlier number changes» troppo larga): **applicate**.
- Due punti **non visti dal referee**, trovati nel controllo e corretti: (a) la nota diceva (R_G) «the weakest» della famiglia (R3)–(R0), ma (R_G) è una condizione sufficiente per (R0), che è la più debole
  (`induction-rule/` §2.1–2.2); frase già presente nella v2; (b) la definizione G(s,β) = e(s;2β) − e(s;β) era caduta riscrivendo il paragrafo: ripristinata.
Queste ultime modifiche editoriali non sono state riviste da altri.

Il referto che segue è quello di DeepSeek, senza modifiche; i numeri di riga sono quelli del testo prima delle correzioni.

---

*English.* **Second review of the additions of version 3, by a model of a third family (DeepSeek V4.1 Flash).** Verdict: ready with minor corrections, no mathematical error found. It recomputed the constants before opening the
sources and compared the text with them; it did not re-prove every lemma. Coordinator's check: `check.py` rerun with identical output; F1 not applied (both sentences are true), F2–F4 applied; two further
points missed by the referee were corrected: (R_G) is a sufficient condition for (R0), not the weakest rule of the family, and the definition G(s,β) = e(s;2β) − e(s;β) was restored. These last editorial changes were not reviewed. The report below is unmodified.

---

# RNC3B — Independent third-family report on `note/note.tex` v3

## Verdict

**Ready with minor corrections (no high- or medium-severity mathematical finding).**

I re-derived the two new no-go statements, `prop:nogo15` and `prop:nogo17`, from the text of the note before opening the source folders, checked the finite-volume/plane computations and the arithmetic against independent Python (stdlib only), then compared the result with `sources/` and with `sources/article-v3.tex`. The statements, constants and proof structure are sound. The only findings are low-severity editorial imprecisions: one endpoint mismatch (`[1.80,2]` versus `(1.80,2]`), one undefined shorthand (`e_{\rm Wilson}`), one undefined index (`z_i`), and one sentence about “no earlier number changes” that could be read too broadly. None changes a number or a proof. The ten corrections from `previous-review/README.md` are all applied; I found no wrongly applied correction.

## Findings

### F1. Endpoint mismatch for the later article's cell bound — low, editorial (d)

- **Line:** `note/note.tex` line 288 (and compare lines 451 and 735).
- **Quote:** “$e(3;\beta)\le0.055126704135$ throughout $[1.80,2]$ under its stated certificate hypotheses.”
- **Why:** The note's own coverage table (line 451) says the new fixed-coupling coverage is “$(0,1.80]$ and $(1.80,2]$”, and Section “What is missing” (line 735) says “$e(3;\beta)\le0.055126704135$ on the whole interval $(1.80,2]$”. The later article `sources/article-v3.tex` states the theorem on the closed interval `[1.80,2]` but its consequence on the next page is written for `(1.80,2]`. The note should use one endpoint convention consistently; since the existing result already covers `1.80` (and the cell theorem covers it too), `(1.80,2]` is the safer and internally consistent wording. This is not a mathematical error: both endpoints are covered by the cited work.
- **Paste-ready LaTeX:**
  ```latex
  $e(3;\beta)\le0.055126704135$ throughout $(1.80,2]$ under its stated
  ```

### F2. Undefined shorthand `e_{\rm Wilson}` — low, editorial (d)

- **Line:** `note/note.tex` line 534.
- **Quote:** “for each fixed $s\ge3$, $e(s;b)-e_{\rm Wilson}(s;b)\to0$ as $b\to\infty$”
- **Why:** `e(s;b)` is defined earlier in the section, but `e_{\rm Wilson}` is not defined anywhere in the note. The intended meaning is the Wilson defect `e(s;b)` of the Wilson theory (the same functional defined at line 467 for the Wilson action), not a separate symbol. The statement is clear in context, but a referee should not have to guess.
- **Paste-ready LaTeX:**
  ```latex
  for each fixed $s\ge3$, $e(s;b)-e_{\rm Wilson}(s;b)\to0$ as $b\to\infty$, where
  $e_{\rm Wilson}$ is the defect defined above for the Wilson action;
  ```

### F3. Undefined index in the perturbation `E_p` — low, editorial (d)

- **Line:** `note/note.tex` line 547.
- **Quote:** “$E_p=c(1-\mathbf1_{z_i=0})+\lambda[2-\mathbf1_{z=0}(1+u)]$.”
- **Why:** In the preceding sentence `z` is introduced as the finite curvature of a plaquette normal to axis `i`, but `z_i` is not defined. The intended meaning is the `i`-th component of `z \in (\mathbb Z/q)^3` (the factor paired with the normal axis). This is a minor symbol-definition gap; the formula is otherwise unambiguous from “Cubic symmetries permute the finite factors with the axes.”
- **Paste-ready LaTeX:**
  ```latex
  For a plaquette normal to axis $i$, let $u$ be half the trace of the
  $SU(2)$ curvature and $z=(z_1,z_2,z_3)\in(\mathbb Z/q)^3$ its finite
  curvature; write $z_i$ for the component in the factor paired with axis $i$.
  Set $E=\sum_p E_p$ with
  ```

### F4. “No earlier number changes” versus the updated table row — low, editorial (d)

- **Line:** `note/note.tex` line 80.
- **Quote:** “We also add a pointer to a later article \cite{Francescato2026new}, which covers the interval $(1.80,2]$ at fixed $\beta$. No earlier number changes,”
- **Why:** The sentence is true about numerical constants (none of the older proposition constants changes), but the same v3 revision updates the coverage entry of Table~\ref{tab:verif} (line 451) from isolated points to “$(0,1.80]$ and $(1.80,2]$” and adds the cell bound at line 288. A reader may read “no earlier number changes” as “no earlier row or claim changes”. The intended meaning is narrower. This is editorial only.
- **Paste-ready LaTeX:**
  ```latex
  No numerical constant in an earlier proposition changes, and nothing here is
  progress towards the rule for the Wilson theory.
  ```

## Status of the ten earlier corrections

All ten items of `previous-review/README.md` were checked against the current `note/note.tex`; each is present. I looked for over-corrections or errors introduced by the edits; none found.

| # | Earlier correction (short) | Status in v3 | Comment |
|---|---|---|---|
| 1 | Normalization, seed, convexity hypotheses of `prop:nogo15` | Applied | Lines 493–527 now state the finite-volume estimate, seed assumption, convexity $h''=6|\phi''|$ and the matching hypotheses explicitly. No error introduced. |
| 2 | Proof text for the linear-action no-go | Applied | Lines 540–624 include the plane model, the equal-plaquette-count error bounds, the variance and fixed-volume limit. The factor of $M_s$ in the defect error is consistent because each difference is between balanced terms of equal multiplicity. |
| 3 | Global estimates and limit for the no-go | Applied | `|e'|/M_s<1`, variance $<110^2$, plateau $e(8;b)\ge108.6$ and the $b\to\infty$ agreement are stated with the correct constants. |
| 4 | Scope/abstract/version changes/(A)/(B) | Applied | Abstract and line 80 now delimit the two input sets; “not progress towards the rule for Wilson” is present. |
| 5 | Move $e_\phi$, $e^\pm$, $e_\infty$, negative shifted-ray loss out of `prop:rule2d` | Applied | The negative loss is now in the paragraph after `prop:rule2d`; proposition statements are cleaner. |
| 6 | Coverage/chronology/spectral pointer/(B) opening | Applied (with the wording caveat in F4) | Table line 451 and line 735 use $(1.80,2]$; line 288 uses $[1.80,2]$ (see F1). The pointer to `\cite{Francescato2026new}` is present. The word “weakest” at line 479 remains, but it is explicitly within the displayed family, which matches the earlier review's alternative (“or limit it to the family compared”). |
| 7 | van Enter–Shlosman published reference | Applied | `refs.bib` now has the published `Communications in Mathematical Physics` entry with volume/pages/DOI; line 670 cites Eq. (5), Theorem 5. |
| 8 | Priority/references/OpenAI/Grover/rStation/SussmanAlpoge | Applied | The priority paragraph and new references are present; no misattribution found. |
| 9 | Attribution/review table/status | Applied | The attribution paragraph (line 752) and review table distinguish GPT Sol as v3 reviewer and state “corrected text was not reviewed again”. |
| 10 | $P_Q$, variance, $T$ semidefinite, titles/spectral wording | Applied | Line 468 defines $P_Q$; line 557 says $T$ is positive semidefinite and trace class; titles/wording updated. |

## Recomputed numbers

Independent check script: `out/check.py` (stdlib only, decimal/fractions); output: `out/check.txt`. The script runs in well under one minute.

| Quantity | Note value | Independent recomputation | Verdict |
|---|---|---|---|
| $0.05-0.0271906$ | $0.0228094$ | $0.0228094$ | agrees |
| $19\cdot0.0228094$ | $0.4333786$ | $0.4333786$ | agrees |
| $4454/625$ | $7.1264$ | $7.1264$ | agrees |
| $10-64\cdot0.0449$ | $4454/625$ | $7.1264$ | agrees |
| $0.044888407760$ vs $0.0449$ | rounded ceiling | $0.044888407760<0.0449$ | agrees |
| Window $t=n/\beta$ | $[20/9,25/11)$ | $[2.2222\ldots,2.2727\ldots)$ | agrees |
| $r(\beta)$ on $[1.76,1.80]$ | $[0.393461,0.411073]$ | $[0.393461,0.411073]$ | agrees |
| $r(2\beta)$ | $[0.936562,0.944403]$ | $[0.936562,0.944403]$ | agrees |
| $32H(r(2\beta)^{128})$ | $[0.44939,1.29759]$ | $[0.44939,1.29759]$ | agrees |
| Perturbation of increment | $<1.3\cdot10^{-4}$ | $3\cdot1.80\cdot12288\cdot2^{-29}=0.000123596$ | agrees |
| $\Delta(4)$ upper bound | $0.001986$ | $0.001983616$ | agrees |
| $e(4)$ upper bound | $5.2\cdot10^{-6}$ | $5.150281\cdot10^{-6}$ | agrees |
| $G(8,\beta)$ lower bound | $0.447477$ | $0.44939-0.000124=0.449266>0.447477$ | agrees |
| Area ratio $1/(-\log r)$ across step | between 14 and 16 | $14.232$ to $15.541$ | agrees |
| Variance bound | $<110^2$ | $11907.03<12100$ | agrees |
| $K=qc^2/4$ | $24.5$ | $24.5$ | agrees |
| $32\log32$ | $>108.6$ | $110.9035$ | agrees |
| $q^{6-6v}\lambda^{1-3v}=q^{12v}$ | identity | true for $v=1,\ldots,9$ | agrees |
| $3^{10}C<B$ with $C=2^{86043}$ | implicit | $\log_{10}(3^{10}2^{86043})=25901.6<28000$ | agrees |

## What was not checked

- Matrix rows, Wilson certificates, Lean formalisations, and the project's own code were not rerun or audited beyond the numerical/constant checks above.
- The full proofs in `sources/osare-astra-15/` and `sources/osare-astra-17/` were read for comparison, but I did not independently re-prove every lemma of those source notes (in particular the reflection-positivity and transfer-operator details in OSA17 beyond the plane-model and fixed-volume statements used here).
- Monte Carlo data, the plan v2 numerical evidence in Section `sec:num`, and the two-dimensional $SU(2)$ checks were not recomputed.
- The unchanged v2 material (the rest of the 805-line note) was not re-reviewed line by line; only the v2→v3 diff and the new/modified sections were examined.
- Bibliography entries not cited in the modified passages were not checked, and no external sources outside `/work/sources` and `/work/note` were consulted (no network access).
- The cell certificates of `sources/article-v3.tex` themselves were not re-run; I checked only the stated constants and the logical compatibility of the intervals.

## Files produced

- `out/check.py` — independent arithmetic/interval checks.
- `out/check.txt` — output of `out/check.py`.
- `out/diff.txt` — diff `note/note_v2.tex` → `note/note.tex`.
