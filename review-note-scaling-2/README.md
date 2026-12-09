# RNS2 — Seconda lettura GPT

**Pubblicabile come nota con le correzioni minori qui elencate.** R è dimostrata sotto (AB), (C) e il seme già certificato con ipotesi. La mappa e lo scaling sono numerici. Il limite 3D e l’attribuzione spettrale restano aperti. Righe del [TeX rivisto](../note-scaling/note.tex).

| Punto del primo rapporto | Esito e correzione residua |
|---|---|
| Lemma, seme e R | **In parte** (52–61, 92–112). Applicate le precisazioni su fette, soglie del seme, corollario, periodicità e (AB)+(C). A r. 92, $1/20$ **coincide** con la terza soglia. |
| UV e priorità | **In parte** (64–87, 115). Distinzioni BI(a)/BI/BM/eccesso applicate. A r. 64, Prop. 18.5(c) dà un minimo lineare per $n\ge3$ e $\beta$ sufficientemente grande. Una taglia fisica fissa è la scelta da studiare. Citare le fonti per le affermazioni UV rimaste a memoria oppure omettere i dettagli. [YMM2](../sa-3d/src/YMM2.txt#L50865) |
| Mappa e ancora | **In parte** (124–143). Covarianza interna, controlli ai nodi e segnaposto corretti. Dichiarare il filtro sul nodo finale e che i percentili sono condizionati all’accettazione. A r. 143 distinguere partenze sopra soglia (49,075%) e assenza di attraversamento (30,735% a 0,05). Esplicitare l’indipendenza assunta nello scenario dell’ancora, poiché il nodo $\beta=3$ contribuisce a entrambi gli integrali. Chiamare la differenza di quadratura un confronto, senza interpretarla come stima garantita dell’errore. |
| Monotonia | **Applicato correttamente** (190–195). Test del segno compatibile con zero e obiezione ℤ₂ circoscritta. |
| Scaling e un passo | **In parte** (152–183). RMS, scenario +0,02, tre scale e telescopio applicati. Descrivere $c$ come coefficiente della stringa trasferito alla massa, senza incertezza della scala propagata. Sostituire «small only» con il massimo scarto in unità di errore nominale sulla griglia riportata. L’inversione delle tabelle usa una griglia fitta. |
| Coda e Lemma C | **In parte** (201–216, 235). $\kappa$ per $n=10$, ipotesi di flusso e soglie corrette. Definire $E_{S,1}$ come gap relativo al vuoto, dichiarare subito le ipotesi sulle tracce e dire che il criterio è sufficiente. Confrontare quantità alla stessa soglia e nella stessa scala, oppure togliere «lies between». $\kappa$ è adimensionale nelle coordinate usate. |
| Riproducibilità | **In parte** (247–262). Tutti i 23 hash coincidono. **Non applicati** la stima della covarianza incrociata (178, 253) e lo snapshot a blocchi (262). Limiti accettabili per un’analisi esplorativa dai nodi con errori nominali. Gli errori a blocchi e la significatività tra campagne restano senza verifica indipendente. |

**Ricalcolo numerico, rivisto da GPT.** A 0,05, attraversamenti multipli 13,895/23,470% per $n=10/12$. A 0,50 per $n=12$, 1,185% senza attraversamento. Il filtro finale non aggiunge scarti nei campioni verificati. Per l’ancora a 0,05, $\ell_m$ passa da 7,46 a 8,10 e lo scenario gaussiano dà 7,75 [7,34–8,37]. A 0,25/0,50 RMS nudo 5,69/5,56%, glueball 0,98/0,84%, stringa 1,50/0,94%. A taglia 6, $4\to8$, $D=+0,116\pm0,028$, $+0,011\pm0,031$, $-0,149\pm0,031$ (errori nominali). $\kappa_{10}=0,0922\pm0,0051$ statistico. Soglie sufficienti **dimostrate** $2\log(14/\epsilon_0)$, con maggioranti razionali verificati 12,23 e 11,27 per $\epsilon_0=0,031$ e $0,050$. [Output](output.txt)

**Fonti aperte.** Teper Eq. (63), $\beta\ge4,5$, dà $1,20/1,324=0,9063$ per la tensione di stringa. $\pm0,08$ è approssimato: intercetta e pendenza anticorrelate, covarianza assente dalla formula pubblicata. Confermati $0,3351(8)$ per SU(2) rianalizzato (Tab. 5), $4,716(21)$ (Tab. 4) e i dati di rivista di Lucini–Teper. [Teper](https://arxiv.org/pdf/hep-lat/9804008#page=44), [Lucini–Teper](https://arxiv.org/pdf/hep-lat/0206027#page=10), [riferimento di rivista](https://arxiv.org/abs/hep-lat/0206027).

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  nice timeout 300 .venv/bin/python -B review-note-scaling-2/recompute.py
```

## English version

**Publishable as a note with the minor corrections listed here.** R is proved under (AB), (C), and the seed already certified with hypotheses. The map and scaling are numerical. The 3D limit and spectral attribution remain open. Line numbers refer to the [revised TeX](../note-scaling/note.tex).

| First report item | Assessment and remaining correction |
|---|---|
| Lemma, seed and R | **Partly applied** (52–61, 92–112). Slice, seed threshold, corollary, periodicity and (AB)+(C) clarifications applied. On line 92, $1/20$ **equals** the third threshold. |
| UV and priority | **Partly applied** (64–87, 115). BI(a)/BI/BM/excess distinctions applied. On line 64, Prop. 18.5(c) gives a linear minimum for $n\ge3$ and sufficiently large $\beta$. Fixed physical size is the choice under study. Cite sources for UV claims still recalled from memory or omit the details. [YMM2](../sa-3d/src/YMM2.txt#L50865) |
| Map and anchor | **Partly applied** (124–143). Within-run covariance, node checks and placeholders corrected. State the final-node filter and that percentiles condition on acceptance. On line 143, distinguish starting above threshold (49.075%) from absence of a crossing (30.735% at 0.05). State the independence assumed in the anchor scenario, since the $\beta=3$ node contributes to both integrals. Describe the quadrature difference as a comparison, without interpreting it as a guaranteed error estimate. |
| Monotonicity | **Correctly applied** (190–195). Sign test consistent with zero and scoped ℤ₂ objection. |
| Scaling and one step | **Partly applied** (152–183). RMS, +0.02 scenario, three scales and telescope applied. Describe $c$ as a string coefficient carried over to the mass, with scale uncertainty left unpropagated. Replace “small only” with the maximum deviation in units of nominal error on the reported grid. The tables invert on a fine grid. |
| Tail and Lemma C | **Partly applied** (201–216, 235). $\kappa$ for $n=10$, flux hypothesis and thresholds corrected. Define $E_{S,1}$ as the gap relative to the vacuum, state trace assumptions upfront, and describe the criterion as sufficient. Compare quantities at the same threshold and on the same scale, or remove “lies between”. $\kappa$ is dimensionless in the coordinates used. |
| Reproducibility | **Partly applied** (247–262). All 23 hashes match. **Unapplied** cross-covariance estimation (178, 253) and block-level snapshot (262). These are acceptable limitations for an exploratory node-level analysis with nominal errors. Block errors and cross-run significance remain independently unverified. |

**Numerical recomputation, reviewed by GPT.** At 0.05, multiple crossings in 13.895/23.470% for $n=10/12$. At 0.50 for $n=12$, 1.185% with no crossing. The final-node filter adds no rejections in the checked samples. For the anchor at 0.05, $\ell_m$ shifts from 7.46 to 8.10 and the Gaussian scenario gives 7.75 [7.34–8.37]. At 0.25/0.50, RMS 5.69/5.56% bare, 0.98/0.84% glueball, 1.50/0.94% string. At size 6, $4\to8$, $D=+0.116\pm0.028$, $+0.011\pm0.031$, $-0.149\pm0.031$ (nominal errors). $\kappa_{10}=0.0922\pm0.0051$ statistical. **Proved** sufficient thresholds $2\log(14/\epsilon_0)$, with verified rational upper bounds 12.23 and 11.27 for $\epsilon_0=0.031$ and $0.050$. [Output](output.txt)

**Sources opened.** Teper Eq. (63), $\beta\ge4.5$, gives $1.20/1.324=0.9063$ for the string tension. $\pm0.08$ is approximate: the intercept and slope are anticorrelated, with covariance absent from the published formula. Confirmed $0.3351(8)$ for reanalysed SU(2) (Table 5), $4.716(21)$ (Table 4), and Lucini–Teper’s journal details. [Teper](https://arxiv.org/pdf/hep-lat/9804008#page=44), [Lucini–Teper](https://arxiv.org/pdf/hep-lat/0206027#page=10), [journal reference](https://arxiv.org/abs/hep-lat/0206027).

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  nice timeout 300 .venv/bin/python -B review-note-scaling-2/recompute.py
```
