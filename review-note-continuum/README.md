# Referee della nota verso il continuo

**Verdetto: da rivedere.** La deduzione della banda è dimostrata condizionatamente a (S) e ai criteri reticolari citati. La redazione corrente richiede correzioni di ambito, della copertura nella strada B e del margine strettamente necessario in CP′. (S) resta aperto. I semi a n piccolo sono certificati con ipotesi e le stime del continuo restano scenari. Il titolo dovrebbe dire «uniform lattice bounds towards the continuum».

Righe riferite al [sorgente esaminato](../note-continuum-2026/note.tex). I blocchi tra virgolette sono testi sostitutivi in inglese. Aritmetica delle costanti e deduzioni logiche ricontrollate; le revisioni dei certificati e i rilanci Monte Carlo sono quelli delle fonti. Ho consultato Lean §11 e gli enunciati, senza ricompilare Lean o rigenerare kernel. Il presente referee è GPT/Codex, distinto dagli autori Claude e dalla variante Astra, ma della stessa famiglia GPT di Astra. La condizione di famiglia diversa per l'intero manoscritto rimane quindi insoddisfatta.

## Correzioni

1. **49, 63–69, 104–113, 386–392 — Ambito e unità.** In 3D il quadrato su a è errato. La banda è una deduzione diretta: N=⌈βt_*⌉ cade nella banda, Δ≤8δ, e≤Δ. Il lemma ordinario copre ogni fetta quadrata M≥N(β). AL riguarda ogni punto limite debole dei cubi diadici scelti, per rettangoli coordinati fissati. La trasmissione a una teoria limite richiede convergenza di osservabili e forme OS, e controllo dei Wilson fisici. Scrivere 0<η<1/160 senza perdita di generalità.

   > “In three dimensions β=4/(ag₃²), ℓ=g₃²aN=4N/β, m_phys/g₃²=βm_lat/4 and σ_phys/g₃⁴=β²σ_lat/16. Assuming (S) with 0<η<1/160, choose N=⌈βt_*⌉. For every square M≥N the ordinary lemma gives m_phys/g₃²>0.306/(4t_{**}). Every weak limit point along 2^i N has the stated bound for fixed coordinate rectangles, with tension in physical units. These estimates are uniform as the lattice spacing tends to zero. A continuum conclusion additionally requires construction and passage of the estimates to the limit.” Replace the status of the corollary by “Proved from (F1)–(F3) by the direct band argument, checked in this report.”

   [Ordinary lemma](../paper-2026-v3/paper.tex#L253), [AL referee](../review-bh-foundation/README.md#L3), [continuum scope](../continuum-toy/README.md#L76)

2. **49, 72, 80–92, 102, 158, 428 — Tradizione, novità e referee.** «Published» confonde preprint e pubblicazione. F2 usa il lemma ordinario, non la riga per rettangoli. F3 richiede x₀ positivo. F4 va circoscritto a N≥3. C-361-6(1) enuncia la stima cubica per ρ reale nella portata N≥3, non le due disuguaglianze rettangolari della nota. La frase «only its written proof» implica priorità non dimostrata.

   > “Earlier preprint results. FB and AL are proved given the respective seed certificates on 0<β≤1.80; see the reviews cited in the preprint and RAL (GPT) for AL. F2 is the ordinary doubling lemma, with coefficient log(500/147)/4>0.306, for square M≥n; R2/R3 and review-lemmaV checked the argument and arithmetic. F3 is proved given 0<x₀≤0.069 and e(l)≤x₀ at l≥3, by the AL criterion (RAL). F4 is asserted in C-361-6(2) for l,N≥3. We collect project results and give the band deduction here. The real-ratio cubic inequality already appears in C-361-6(1). The rectangular bounds use the proof in continuum-push §4.1. We make no priority claim for the finite-size principle or its formulation here.”

   [FB and reviews](../paper-2026-v3/paper.tex#L920), [RAL](../review-bh-foundation/README.md), [continuum-push](../continuum-push/README.md), C-361-6(1)–(2), ll. 26256–26257

3. **105–113, 146–158, 414 — Costanti e provenienza.** 1/160 è la soglia stretta scelta tramite Δ≤8δ, non un valore critico. Le tre costanti sono compatibili. Il valore esatto di log(1/0.645)/32 è maggiore di 0.0137, e la metà del log è maggiore di 0.2192. La riga Lean 0.018 è dimostrata nel modello astratto, con 0.306 come ipotesi separata. Il test a ℓ=10 dà 0.002192; il confronto 0.112 va attribuito come stima indiretta o tolto.

   > “Since 8/160=1/20, the strict seed margin suffices. The exact coefficients are log(200/129)/32 and log(200/129)/2, bounded below by 0.0137 and 0.2192 respectively. Lean verifies 0.018 for the abstract model via the 0.055 row, and 0.70 via the 0.031 row with the stronger seed. The 0.306 conclusion uses the paper’s proved vertex-orbit row, which Lean takes as a hypothesis. The reported axiom audit is the one documented in §11.”

   [Lean §11](../lean-pilot/README.md#L314), [GapRow](../lean-pilot/LeanPilot/ContinuumGap.lean#L48), [paper row](../paper-2026-v3/paper.tex#L260)

4. **116–148 — CP e CP′.** La prova di CP invoca il corollario sbagliato: serve il ragionamento puntuale, non (S). Il primo nodo è separato e ρ>1 segue dall'aumento dei lati. In CP′ la soglia di coda va stretta; la perdita locale sostituisce η′ e si riavvia da un nodo. Esplicitare l'assoluta continuità e il significato di e_N. Per passare da quasi ovunque a puntuale basta la continuità da destra nei punti con spazio a destra; l'estremo destro necessita della convenzione appropriata o di un'ipotesi aggiuntiva.

   > “Use the seed directly at β_{k₀}; on each later window apply (F1)–(F3) at the selected N_k. Here e_N=1−F_N′/(3N³). Finite convex pressure is locally absolutely continuous and F_N is analytic, so integrate the a.e. derivative at fixed N_k. For consecutive sides choose a tail node N_* with 3K/N_*<1/160−η inside the seed tail and use η′=η+3K/N_* on all subsequent windows. The Lean proof uses a right-derivative comparison on the interior, with its pointwise hypothesis as specified in the formal statement.”

   [GPT-6 referee §§1–2](../review-monotonicity-M/README.md#L13), [Lean §11](../lean-pilot/README.md#L314)

5. **69, 163, 168, 202, 357–358, 386–390 — Copertura e due variabili nella coda.** Un raggio sparso con K finito non basta senza 3K log ρ < 1/160−η o versione di coda. (H⁺) per D_L non è la stessa ipotesi del lemma Lean per δ. La disuguaglianza R1 evita di dover trasferire gli incrementi. Un solo cutoff su un raggio dà solo nodi. La soglia vale per qualsiasi cutoff con margine, anche sotto il massimo disponibile. Le riduzioni nodali non sostituiscono da sole (S).

   > “For x_j=D_L use its own nonnegative increment budget E_J. With x_J+E_J<(L−1)³/160, the fixed-β comparison δ≤D_L/(L−1)³ gives (P3*) at all subsequent nodes. For y_j=δ use the separate additive criterion y_J+Σ ε_j<1/160 with increments bounded for y_j itself. To cover every large β, add a window hypothesis with sufficient margin or establish a uniform cutoff budget over a full period [t₁,Lt₁]. A later certified cutoff is needed only if available cutoffs cannot meet a proved budget. (K4) needs its own four-node hypotheses at the enlarged size.”

   [H⁺ §1](../continuum-hplus/README.md#L5), [Opus §4](../review-continuum-dic14/README.md#L61), [GPT-6](../review-monotonicity-M/README.md#L13)

6. **171–190 — Traccia corta e informazione mutua.** Il tetto è dimostrato per L esatto. U(0.147)≈0.04964655, non 0.0496 come maggiorante. Il rapporto 16 è del quadrato dei prefattori sotto un modello di costo, non della varianza effettiva. Il vecchio tetto n=6 è 0.0375 nel controllo del referee; 1.4σ documenta compatibilità, non una causa. A l=β=4 il dato è un proxy 2L.

   > “For exact L≤0.147, U(L)<0.05 (for instance U(0.147)<0.04965). The squared prefactor is 16 times smaller; the variance gain assumes comparable errors of the integrated plaquette contrasts. The old 2σ ceilings recomputed by the referee were 0.0467 and 0.0375. The old n=4 estimate is compatible with v2 at about 1.4 combined standard errors. At l=β=4, the numerical proxy is 2L=0.088±0.057, an upper bound on e only for exact L. Define r_l=Σ_{i>0}(λ_i/λ₀)^l.”

   [Opus §§5, 7](../review-continuum-dic14/README.md#L70), [OSA6](../osare-astra-6/README.md#L20)

7. **192–218 — Raddoppio e quattro nodi.** I cinque q corrispondono alla fonte. Il bound 0.022/7 richiede propagazione del rettangolo invariante e telescopio a β fisso. Non c'è un'implicazione inversa sugli stessi nodi prima e dopo q. Specificare n=n_j nel cumulante; il referee dà 0.04010009. Le proprietà viste nel fotone Villain e SU(2) 2D sono numeriche dove indicato.

   > “After entering the invariant region, Δ(2^s ql)≤0.022 for all s at the same β, whence δ((ql)³)≤0.022/7. In the other direction, a δ-seed bounds e at the δ-seed size. In (K4) take n=n_j throughout the window and assume h>0 and l_j integers ≥3 eventually. The referee’s bound with the exact weight 9/8 is Δ≤0.04010009. The Villain-photon and 2D SU(2) checks of (K4) are numerical. These examples delimit the discriminatory power of regularity assumptions.”

   [Opus §1](../review-continuum-dic14/README.md#L18), [OSA4 referee](../review-osare-astra-4/README.md#L246)

8. **223–255, 424–425 — Certificati puntuali.** Tetti e margini dei due n di OSA7 e dei sei punti OSA8 concordano, inclusi i denominatori corretti a n=4. L'aggregazione delle ipotesi a r. 223 attribuisce al n=3 di OSA7 il ramo sbagliato. Il referee stesso verifica ulteriori punti usando un ingresso migliorato. La scala calibrata rende le taglie piccole poco informative per l'asintotica.

   > “OSA7 at n=2 and OSA8 at n=2,3 inherit (I1)–(I3), (N1); OSA7 at n=3 inherits (H2)–(H5) and Lemma M through the archived 1.70 point, without β interpolation; OSA8 at n=4 inherits (H2)–(H5), Lemma M and the FB point assembly. The OSA7 referee also tested improved ceilings using max(Z⁻,P⁻), finding additional isolated points. The certified rows test the finite-size method in strong or intermediate coupling. They provide no evidence for the eventual seed at those t.”

   [OSA7 referee §§2.4–4](../review-seed-certified/README.md#L47), [OSA8 referee](../review-seed-certified-t22/README.md#L5)

9. **255, 377, 425 — Scenari OSA8.** I fattori 739/8837 sono respinti come artefatti. La prima diminuzione di e è nel modello spettrale e non è il medesimo dato misurato per L. L'addizione E+e∞ vale solo nello scenario con stima della variazione positiva. Circoscrivere il «che cosa manca» al programma di certificazione.

   > “Opus rejects both multiplicative extrapolations. In its spectral scenario the additive estimates are about 0.00105 and 0.0124, and the first e increment can be negative. These are heuristic; the required bound concerns the sum of positive increments in the chosen seed observable, with a rigorous margin. Small certified e values alone do not control that sum.”

   [OSA8 referee §§2–3](../review-seed-certified-t22/README.md#L48)

10. **258–260, 388, 426 — Ponte orizzontale.** I tre tetti e i due K orizzontali concordano. Il massimo h è numerico. I preventivi a r. 390 sono stime di fattibilità, con la cautela di Opus sul costo del solo residuo Temple. La frase su e(5) va letta dopo q=4 per CP′, e t≥2.77 è arrotondato nel verso sbagliato come limite letterale. 1.85 esiste come punto esplorativo, senza un seme utile nella portata del ponte. Il rapporto 0.00934 è approssimato per difetto; con η>0 la soglia effettiva è più bassa. A N=5 lo scarto dalla soglia a tutto intervallo è circa 2.1×10⁴, non oltre 10⁵.

   > “The bridge is certified under the archived FB inputs, including the exploratory input at 1.85, and the corrected OSA8 bound. The numerical maximum h is about 0.007266. No new useful seed of this bridge is certified above 1.80725. The e(5) seeds have t=5/β≥5/1.80725≈2.7666; they give δ-seeds at side 20 after q=4, or direct e-based area estimates at side 5. The conditional e(3) thresholds at β=2,2.4,2.8,3.2 are 0.067,0.064,0.058,0.051. For ρ=5/4 the actual requirement is K<(1/160−η)/(3 log(5/4)); the full-interval elementary bounds 195,402,742,1184 are rounded-up sufficient upper bounds, far too large to close CP′. The [1.60,1.72] observation was derived by the tail referee from the same inherited inputs and has no separate review.”

   [Opus §§2–4, 6](../review-tail-t25/README.md#L22), [tail source](../tail-t25/README.md)

11. **266–269 — Modelli giocattolo.** La formula per il Wilson 2D è del piano nel limite termodinamico. Distinguere il calcolo esatto dei limiti dalla verifica numerica di una finestra. La citazione a r. 269 è sbagliata: Gross tratta la carica fissa e Göpfert–Mack tengono fissa la massa di Debye. Villain richiede la comparazione del gaussiano col compatto nella coda a taglia fisica fissata, non un'asserzione a ogni cutoff. I valori decimali sui controlli non sono tutti limiti rigorosi.

   > “In 2D the plane Wilson loop equals u₂^{A(C)}. The character calculation gives the flux and tension limits, with the quoted first-window check numerical. Gross proves the massless fixed-charge Villain limit; Göpfert–Mack concern confinement at fixed coupling and a different, massive scaling limit with fixed Debye mass. In 3D Villain the compact-to-Gaussian comparison at fixed t yields the stated seed obstruction asymptotically; the numerical minimisation of B is a separate check. Apply the bound on Δ only with the fixed-coupling comparison. The obstruction is proved in the Villain model; the (K4) observation there concerns the photon model and is numerical.”

   [Gross](https://link.springer.com/article/10.1007/BF01210842), [Göpfert–Mack](https://bib-pubdb1.desy.de/record/483373?ln=en), [TOY](../continuum-toy/README.md), [Opus §3](../review-continuum-dic14/README.md#L53), [GPT-6 §1](../review-monotonicity-M/README.md#L13)

12. **272, 275, 285–290, 292–301 — Limiti delle ostruzioni.** Il controesempio Ising non rende necessaria l'assenza di una seconda fase. La monotonia dei twist è relativa alla somma e per SU(2) il singolo z₋ vale solo per un twist elementare. A β=0 i rapporti sono via estensione. Il limite a grande β è uno schizzo riesaminato in parte, con N fisso, non un certificato. Il controesempio gaussiano non identifica l'unico ingrediente UV possibile. L'equivalenza con il budget U va motivata o tolta.

   > “The Ising example rules out a proof from the listed common properties alone. For the cubic SU(2) twist average the relevant sum is 3r₁+3r₂+r₃. Gaussian locality, reflection positivity, stability and convexity alone do not imply (H⁺). Read the β=0 entries by continuous extension. The fixed-N large-β asymptotic is a detailed proof sketch, with the central triples and pressure input not rechecked by Opus. The intermediate window remains uncovered. Fixed-β area bounds do not supply a uniform seed in this argument; a uniform quantitative twist bound of the required form would provide further input.”

   [Ising referee §§2–4](../review-monotonicity-M/README.md#L27), [Opus §§2, 4](../review-continuum-dic14/README.md#L46), [continuum-push](../continuum-push/README.md)

13. **306–309, 318–325 — Mappa numerica.** I quattro valori G2 e i tre attraversamenti concordano. Il budget 0.0459 è sufficiente con dati e inclusioni richiesti, non necessario in generale. «Flat» confonde assenza di deriva sistematica con uguaglianza statistica, soprattutto da 4 a 6. n=12 dipende da G4 e twist doppi non misurati. Il criterio di deriva è uno scenario, non un test superato con livello uniforme.

   > “Use ℓ_m as an empirical calibration. W≤0.0459 is a sufficient budget check with the required upper bounds. The measured G2 values show no sustained growth with n, with a resolved dip at n=6 on reported errors; n=8 and 12 are compatible. The n=12 budget edge and its drift depend on the missing sectors and are scenario estimates. Coverage-map §§4–7 have no separate review; the earlier GPT review was of the scenario map.”

   [Map §7](../coverage-map/README.md#L538), [GPT review](../review-coverage-map/README.md)

14. **327–331 — Gap neutro e anomalia.** Le stime Astra inseriscono un gap modellato, non un minorante valido per tutti gli stati. La ridefinizione da v2 del tetto L non ricalcola P3. I limiti G3/G4 sono posteriori troncati e il denominatore dei rapporti è la media G2. «Was noise» eccede il dato.

   > “The plug-in estimates are numerical scenarios for the Astra criterion, with no validated lower bound on the full neutral spectrum. V2 supersedes the earlier L datum used in the scenario, and the Astra budget was not recomputed here. At n=4 and ℓ_m=10 the G3/G4 anomaly is unconfirmed. The 95% upper limits use a flat prior truncated at zero; the ratios 0.37 and 0.63 divide by central G2 and are not joint limits.”

   [Map §§6–7](../coverage-map/README.md#L540), [v2 referee](../review-seed-v2/README.md#L57)

15. **334, 413 — Contrasto surrogato.** È più forte del referee dire che e∞−e_N è deciso positivo o che la griglia certifica un margine. ±2σ è marginale; mancano bias del riferimento, termalizzazione e controllo tra nodi.

   > “At t=1.6 the measured surrogate contrasts e_ref−e_N are positive at 10.2 and 6.9 standard errors. The signs of e∞−e_N remain unverified. The values 0.00150 and 0.00659 are grid-based estimates of the negative variation using marginal 2σ bands and an interpolation assumption. Neither gives a verified CP′ margin (GPT-6 referee, serious statistical gap).”

   [GPT-6 §5](../review-monotonicity-M/README.md#L46)

16. **337–362, 388, 423 — Otto verdetti v2.** La tabella riproduce le otto classificazioni. Esplicitare il significato di margine e qualificarli come esiti numerici già nelle celle. I tetti stampati alla cifra più vicina sono stime, non maggioranti per eccesso. C'è una tensione interna alla fonte: la tabella dà anche 0.041–0.043 per (6,10), e M3 ha varianti di estrapolazione. Evitare «solo in tutti i modelli» come classificazione letterale e distinguere M0–M3 da intervalli di confidenza.

   > “All eight numerical threshold verdicts were reproduced by Claude Opus. A kσ margin is the distance from the central estimate to the decision threshold in declared σ after charging quadrature, not a simultaneous significance level. No residual autocorrelation was detected at the resolution tested. The referee identifies (6,11) as convincingly below 0.05 across its scenarios, with estimates up to about 0.025; (6,10) is borderline, at 0.041–0.043 in pessimistic models. For t≲1.8 the spread is at least a factor ten across plausible extrapolations, not a statistical confidence interval. None of these rows tests the eventual ray seed or the needed window bounds.”

   [Opus §§0–4](../review-seed-v2/README.md#L7)

17. **367–381, 390, 427 — Strada B e segno.** Il segno della formula vale con X∞ decrescente. L'errore cumulativo non è limitato dal modello convesso senza resto controllato e somma delle parti positive. A ℓ_m e t_eff fissati il referee confronta con circa zero, e i due intervalli osservati differiscono. I fattori G2 non si trasferiscono a e né L. La fit-exclusion di κ=0 è relativa alla famiglia provata.

   > “In the unreviewed one-loop ansatz the leading increment is −(κ₁/8)t X∞′(t)(4/β_j). Convexity and decrease bound the model shift alone; an explicit summable remainder is needed for an upper bound on positive increments. V2 gives L(6)−L(4)=−0.032 to −0.012 at fixed nominal t, opposite to the predicted positive sign. At fixed ℓ_m it gives −0.109 to −0.030 and at fixed t_eff −0.110 to −0.034, both compared with an approximately zero shift-model residual. This is a finite-cutoff discrepancy. The ×12, ×5.9 and ×2.7 extrapolations and rejection of κ=0 within the tested fits concern δ_G2.”

   [Unreviewed UV analysis](../uv-perturbative/README.md#L35), [v2 referee §4](../review-seed-v2/README.md#L97), [Moore preprint](https://arxiv.org/abs/hep-lat/9709053)

18. **381, 390 — Stima SA e soglie.** La stima SA è per D_L cubico sul cammino ammesso, con fattore polinomiale in K, non un puro β^{-1/10}. L'esponenziale in ℓ³ entra nei termini di errore, non è un asintotico per K_bf. L dispari ≥13 è preliminare; le soglie effettive sono nel teorema. Lo stesso simbolo κ₁ nei due lavori non identifica due costanti.

   > “SA assert a bilateral summable tail for the cubic observable on admitted sequences conditional on their UV input, with rate of order K^p L^{-K/10}. The admitted blocking factors satisfy the much stronger odd-L threshold of C-361-5(7), and the cutoff depends on side and label. The small cube in criterion (2) exceeds 10^{1.42·10^{11}} sites per side. Extending this to the required boxes or twists, to dyadic refinements, or to explicit moderate-cutoff errors would require further estimates.”

   (M4)(ii), ll. 26292–26298, C-361-13(a)–(b), ll. 26743–26752, C-361-5(7), l. 26250

19. **396–429 — Dichiarazione IA e registro.** La dichiarazione attuale è trasparente sul ruolo sostanziale dell'IA e sui limiti delle repliche, ma la frase su Lean è senza verbo e le attribuzioni globali sono più forti delle singole fonti. Registrare la banda separatamente con questo referee, senza qualificarlo di famiglia diversa: questo rapporto è GPT/Codex e condivide la famiglia GPT con Astra. Conservare attribuzioni granulari e correggere la discrepanza Alberto/autrice nel mandato, senza inferire l'identità di chi ha derivato la banda.

   > “Language models contributed substantially to proofs, code, calculations, drafting and review. For each item we identify the recorded contributor and reviewer where documented; replay, formal verification in an abstract model, and review of mathematical arguments are distinct. The project records report no human expert peer review. The named author takes responsibility for the manuscript. Band corollary: direct deduction in this draft; checked by GPT/Codex in review-note-continuum. CP′: GPT-6, correct with corrections; only the logical model and specified rows are checked in Lean.”

   [Draft declaration](../note-continuum-2026/note.tex#L396), [Lean audit](../lean-pilot/README.md#L314), [GPT-6 review](../review-monotonicity-M/README.md)

20. **72, 275, 369, 390, 434–435 e refs.bib — Bibliografia.** I sette riferimenti usati risolvono. L'entry SA parla del solo PDF YMM2 a una revisione mentre qui si verifica soprattutto YM3_II.tex. Riportare l'identificativo esatto dell'istantanea consultata se disponibile. Moore va in bibliografia. Attribuire letture indirette di Bałaban e Chatterjee al filone, senza promuoverle a teoremi di confronto. L'identificativo Hexagon non è stato verificabile via web in questo lavoroe; i teoremi sono stati confrontati con la copia locale.

   > “SA citations refer to the archived YM3_II.tex by statement and line. The one-loop matching input is Moore, arXiv:hep-lat/9709053, Eq. (25), as used in the unreviewed project calculation. Our comparison with Bałaban and Chatterjee follows the project reading in continuum-hplus §2; we use no published quantitative two-torus remainder from those works.”

   [Local preprint](../paper-2026-v3/paper.tex), BibTeX output, [Bałaban](https://deepblue.lib.umich.edu/bitstream/handle/2027.42/46460/220_2005_Article_BF01229380.pdf?sequence=1#page=1), [Chatterjee](https://arxiv.org/abs/1803.01950), [Moore](https://arxiv.org/abs/hep-lat/9709053), [Tomboulis–Yaffe, Appendix I](https://scispace.com/pdf/finite-temperature-su-2-lattice-gauge-theory-530spmhqyk.pdf#page=19), [Göpfert–Mack record](https://bib-pubdb1.desy.de/record/483373?ln=en)

## Compilazione e verifiche

Copia in [build](build/), compilata con pdfLaTeX, BibTeX e altri due passaggi pdfLaTeX. Il [PDF](build/note.pdf) ha 18 pagine. Sequenza dei comandi `pdflatex -interaction=nonstopmode -halt-on-error note.tex`, `bibtex note`, poi altri due passaggi pdfLaTeX identici. I tre minoranti scalari sono stati verificati con somme parziali razionali positive della serie di atanh per il log; il tetto a 0.147 con otto iterate razionali per eccesso e resto di Taylor per exp. Il log finale e il log BibTeX non riportano citazioni o riferimenti indefiniti, avvisi o box fuori margine. La verifica riproduce il sorgente ricevuto. Le correzioni sono proposte in questo rapporto.

## English version

**Verdict: revise.** The band deduction is proved conditional on (S) and the cited lattice criteria. The current text needs corrections to scope, coverage in route B, and the strict margin required in CP′. (S) remains open. The small-n seeds are certified with hypotheses, and the continuum estimates remain scenarios. The title should say “uniform lattice bounds towards the continuum.”

Line numbers refer to the [source reviewed](../note-continuum-2026/note.tex). The quoted passages are suggested replacement text. I rechecked the arithmetic of the constants and the logical deductions; certificate review and Monte Carlo replays are those of the cited sources. I consulted Lean §11 and the statements, without rebuilding Lean or regenerating kernels. This referee is GPT/Codex, distinct from the Claude authors and the Astra variant, but in the same GPT family as Astra. The different-family requirement for the entire manuscript therefore remains unmet.

## Corrections

1. **49, 63–69, 104–113, 386–392 — Scope and units.** In 3D the square on a is wrong. The band is a direct deduction: N=⌈βt_*⌉ lies in the band, Δ≤8δ, and e≤Δ. The ordinary lemma covers every square slice M≥N(β). AL concerns every weak limit point of the chosen dyadic cubes, for fixed coordinate rectangles. Transfer to a limiting theory requires convergence of observables and OS forms, and control of physical Wilson loops. State 0<η<1/160 without loss of generality.

   > “In three dimensions β=4/(ag₃²), ℓ=g₃²aN=4N/β, m_phys/g₃²=βm_lat/4 and σ_phys/g₃⁴=β²σ_lat/16. Assuming (S) with 0<η<1/160, choose N=⌈βt_*⌉. For every square M≥N the ordinary lemma gives m_phys/g₃²>0.306/(4t_{**}). Every weak limit point along 2^i N has the stated bound for fixed coordinate rectangles, with tension in physical units. These estimates are uniform as the lattice spacing tends to zero. A continuum conclusion additionally requires construction and passage of the estimates to the limit.” Replace the status of the corollary by “Proved from (F1)–(F3) by the direct band argument, checked in this report.”

   [Ordinary lemma](../paper-2026-v3/paper.tex#L253), [AL referee](../review-bh-foundation/README.md#L3), [continuum scope](../continuum-toy/README.md#L76)

2. **49, 72, 80–92, 102, 158, 428 — Prior work, novelty and referees.** “Published” conflates a preprint with publication. F2 uses the ordinary lemma, rather than the rectangular row. F3 requires positive x₀. Restrict F4 to N≥3. C-361-6(1) states the cubic estimate for real ρ within its N≥3 scope and omits the note’s two rectangular inequalities. “Only its written proof” implies unestablished priority.

   > “Earlier preprint results. FB and AL are proved given the respective seed certificates on 0<β≤1.80; see the reviews cited in the preprint and RAL (GPT) for AL. F2 is the ordinary doubling lemma, with coefficient log(500/147)/4>0.306, for square M≥n; R2/R3 and review-lemmaV checked the argument and arithmetic. F3 is proved given 0<x₀≤0.069 and e(l)≤x₀ at l≥3, by the AL criterion (RAL). F4 is asserted in C-361-6(2) for l,N≥3. We collect project results and give the band deduction here. The real-ratio cubic inequality already appears in C-361-6(1). The rectangular bounds use the proof in continuum-push §4.1. We make no priority claim for the finite-size principle or its formulation here.”

   [FB and reviews](../paper-2026-v3/paper.tex#L920), [RAL](../review-bh-foundation/README.md), [continuum-push](../continuum-push/README.md), C-361-6(1)–(2), ll. 26256–26257

3. **105–113, 146–158, 414 — Constants and provenance.** 1/160 is the chosen strict threshold via Δ≤8δ, rather than a critical value. The three constants are consistent. The exact value of log(1/0.645)/32 exceeds 0.0137, and half the logarithm exceeds 0.2192. Lean proves the 0.018 row within the abstract model, with 0.306 as a separate hypothesis. At ℓ=10 the bound is 0.002192; attribute the comparison with 0.112 as an indirect estimate or drop it.

   > “Since 8/160=1/20, the strict seed margin suffices. The exact coefficients are log(200/129)/32 and log(200/129)/2, bounded below by 0.0137 and 0.2192 respectively. Lean verifies 0.018 for the abstract model via the 0.055 row, and 0.70 via the 0.031 row with the stronger seed. The 0.306 conclusion uses the paper’s proved vertex-orbit row, which Lean takes as a hypothesis. The reported axiom audit is the one documented in §11.”

   [Lean §11](../lean-pilot/README.md#L314), [GapRow](../lean-pilot/LeanPilot/ContinuumGap.lean#L48), [paper row](../paper-2026-v3/paper.tex#L260)

4. **116–148 — CP and CP′.** CP’s proof invokes the wrong corollary: it needs the pointwise argument, rather than (S). Treat the first node separately; increasing sides imply ρ>1. CP′ needs a strict tail threshold; the local loss replaces η′ and the argument restarts from a node. State absolute continuity and the meaning of e_N. Right-continuity suffices to pass from almost everywhere to pointwise wherever there is room on the right; the right endpoint needs the appropriate convention or a further assumption.

   > “Use the seed directly at β_{k₀}; on each later window apply (F1)–(F3) at the selected N_k. Here e_N=1−F_N′/(3N³). Finite convex pressure is locally absolutely continuous and F_N is analytic, so integrate the a.e. derivative at fixed N_k. For consecutive sides choose a tail node N_* with 3K/N_*<1/160−η inside the seed tail and use η′=η+3K/N_* on all subsequent windows. The Lean proof uses a right-derivative comparison on the interior, with its pointwise hypothesis as specified in the formal statement.”

   [GPT-6 referee §§1–2](../review-monotonicity-M/README.md#L13), [Lean §11](../lean-pilot/README.md#L314)

5. **69, 163, 168, 202, 357–358, 386–390 — Coverage and two tail variables.** A sparse ray and finite K are insufficient without 3K log ρ < 1/160−η or its tail version. (H⁺) for D_L differs from the Lean lemma’s hypothesis on δ. The R1 bound removes the need to transfer increments. A single cutoff on one ray only gives nodes. Any cutoff meeting the margin suffices, including below the present maximum. Nodal reductions alone cannot replace (S).

   > “For x_j=D_L use its own nonnegative increment budget E_J. With x_J+E_J<(L−1)³/160, the fixed-β comparison δ≤D_L/(L−1)³ gives (P3*) at all subsequent nodes. For y_j=δ use the separate additive criterion y_J+Σ ε_j<1/160 with increments bounded for y_j itself. To cover every large β, add a window hypothesis with sufficient margin or establish a uniform cutoff budget over a full period [t₁,Lt₁]. A later certified cutoff is needed only if available cutoffs cannot meet a proved budget. (K4) needs its own four-node hypotheses at the enlarged size.”

   [H⁺ §1](../continuum-hplus/README.md#L5), [Opus §4](../review-continuum-dic14/README.md#L61), [GPT-6](../review-monotonicity-M/README.md#L13)

6. **171–190 — Short trace and mutual information.** The ceiling is proved for exact L. U(0.147)≈0.04964655; 0.0496 rounds down. The factor 16 compares squared prefactors under a cost model, rather than measured variance. The referee’s old n=6 ceiling is 0.0375; 1.4σ indicates compatibility rather than identifying a cause. At l=β=4 the datum is a 2L proxy.

   > “For exact L≤0.147, U(L)<0.05 (for instance U(0.147)<0.04965). The squared prefactor is 16 times smaller; the variance gain assumes comparable errors of the integrated plaquette contrasts. The old 2σ ceilings recomputed by the referee were 0.0467 and 0.0375. The old n=4 estimate is compatible with v2 at about 1.4 combined standard errors. At l=β=4, the numerical proxy is 2L=0.088±0.057, an upper bound on e only for exact L. Define r_l=Σ_{i>0}(λ_i/λ₀)^l.”

   [Opus §§5, 7](../review-continuum-dic14/README.md#L70), [OSA6](../osare-astra-6/README.md#L20)

7. **192–218 — Doubling and four nodes.** All five q agree with the source. The 0.022/7 bound requires invariant-region propagation and a fixed-β telescope. There is no reverse implication on the same nodes before and after q. Specify n=n_j in the cumulant; the referee gives 0.04010009. The properties observed for the Villain photon and 2D SU(2) are numerical where indicated.

   > “After entering the invariant region, Δ(2^s ql)≤0.022 for all s at the same β, whence δ((ql)³)≤0.022/7. In the other direction, a δ-seed bounds e at the δ-seed size. In (K4) take n=n_j throughout the window and assume h>0 and l_j integers ≥3 eventually. The referee’s bound with the exact weight 9/8 is Δ≤0.04010009. The Villain-photon and 2D SU(2) checks of (K4) are numerical. These examples delimit the discriminatory power of regularity assumptions.”

   [Opus §1](../review-continuum-dic14/README.md#L18), [OSA4 referee](../review-osare-astra-4/README.md#L246)

8. **223–255, 424–425 — Point certificates.** The two OSA7 and six OSA8 ceilings and margins agree, including the corrected n=4 denominators. Line 223 assigns the wrong hypotheses to the OSA7 n=3 point. The referee checks additional points using an improved input. The calibrated scale gives small sizes little asymptotic evidential value.

   > “OSA7 at n=2 and OSA8 at n=2,3 inherit (I1)–(I3), (N1); OSA7 at n=3 inherits (H2)–(H5) and Lemma M through the archived 1.70 point, without β interpolation; OSA8 at n=4 inherits (H2)–(H5), Lemma M and the FB point assembly. The OSA7 referee also tested improved ceilings using max(Z⁻,P⁻), finding additional isolated points. The certified rows test the finite-size method in strong or intermediate coupling. They provide no evidence for the eventual seed at those t.”

   [OSA7 referee §§2.4–4](../review-seed-certified/README.md#L47), [OSA8 referee](../review-seed-certified-t22/README.md#L5)

9. **255, 377, 425 — OSA8 scenarios.** The factors 739/8837 are rejected as artefacts. The initial decrease in e is in the spectral model and differs from the measured L datum. E+e∞ is an accounting estimate within a scenario that bounds positive variation. Restrict the gap in the argument to the certification programme.

   > “Opus rejects both multiplicative extrapolations. In its spectral scenario the additive estimates are about 0.00105 and 0.0124, and the first e increment can be negative. These are heuristic; the required bound concerns the sum of positive increments in the chosen seed observable, with a rigorous margin. Small certified e values alone do not control that sum.”

   [OSA8 referee §§2–3](../review-seed-certified-t22/README.md#L48)

10. **258–260, 388, 426 — Horizontal bridge.** The three ceilings and two horizontal K bounds agree. The maximum h is numerical. The line 390 budgets are feasibility estimates, with Opus's qualification that the tail cost model covers only the Temple residual. For CP′ read the e(5) statement after q=4, and t≥2.77 rounds in the wrong direction as a literal bound. There is an exploratory 1.85 endpoint without a useful seed within the scope of the bridge. The 0.00934 approximation is rounded down; the actual threshold is smaller for η>0. At N=5 the full-interval bound misses the threshold by about 2.1×10⁴, rather than more than 10⁵.

   > “The bridge is certified under the archived FB inputs, including the exploratory input at 1.85, and the corrected OSA8 bound. The numerical maximum h is about 0.007266. No new useful seed of this bridge is certified above 1.80725. The e(5) seeds have t=5/β≥5/1.80725≈2.7666; they give δ-seeds at side 20 after q=4, or direct e-based area estimates at side 5. The conditional e(3) thresholds at β=2,2.4,2.8,3.2 are 0.067,0.064,0.058,0.051. For ρ=5/4 the actual requirement is K<(1/160−η)/(3 log(5/4)); the full-interval elementary bounds 195,402,742,1184 are rounded-up sufficient upper bounds, far too large to close CP′. The [1.60,1.72] observation was derived by the tail referee from the same inherited inputs and has no separate review.”

   [Opus §§2–4, 6](../review-tail-t25/README.md#L22), [tail source](../tail-t25/README.md)

11. **266–269 — Toy models.** The 2D Wilson formula is for the plane in the thermodynamic limit. Distinguish the exact derivation of the limits from numerical window checks. Line 269 cites the wrong paper: Gross treats fixed charge, while Göpfert–Mack hold the Debye mass fixed. Villain needs the Gaussian-to-compact comparison on a fixed-physical-size tail; the bound is not asserted at every cutoff. The decimal checks are not all rigorous bounds.

   > “In 2D the plane Wilson loop equals u₂^{A(C)}. The character calculation gives the flux and tension limits, with the quoted first-window check numerical. Gross proves the massless fixed-charge Villain limit; Göpfert–Mack concern confinement at fixed coupling and a different, massive scaling limit with fixed Debye mass. In 3D Villain the compact-to-Gaussian comparison at fixed t yields the stated seed obstruction asymptotically; the numerical minimisation of B is a separate check. Apply the bound on Δ only with the fixed-coupling comparison. The obstruction is proved in the Villain model; the (K4) observation there concerns the photon model and is numerical.”

   [Gross](https://link.springer.com/article/10.1007/BF01210842), [Göpfert–Mack](https://bib-pubdb1.desy.de/record/483373?ln=en), [TOY](../continuum-toy/README.md), [Opus §3](../review-continuum-dic14/README.md#L53), [GPT-6 §1](../review-monotonicity-M/README.md#L13)

12. **272, 275, 285–290, 292–301 — Scope of obstructions.** The Ising counterexample does not make the absence of a second phase necessary. Twist monotonicity concerns the sum, and a single z₋ in SU(2) applies only to one elementary twist. Ratios at β=0 use continuous extension. The large-β fixed-N limit is a partially checked proof sketch, without certification. The Gaussian counterexample does not identify a unique required UV input. Justify or remove the asserted equivalence with budget U.

   > “The Ising example rules out a proof from the listed common properties alone. For the cubic SU(2) twist average the relevant sum is 3r₁+3r₂+r₃. Gaussian locality, reflection positivity, stability and convexity alone do not imply (H⁺). Read the β=0 entries by continuous extension. The fixed-N large-β asymptotic is a detailed proof sketch, with the central triples and pressure input not rechecked by Opus. The intermediate window remains uncovered. Fixed-β area bounds do not supply a uniform seed in this argument; a uniform quantitative twist bound of the required form would provide further input.”

   [Ising referee §§2–4](../review-monotonicity-M/README.md#L27), [Opus §§2, 4](../review-continuum-dic14/README.md#L46), [continuum-push](../continuum-push/README.md)

13. **306–309, 318–325 — Numerical map.** The four G2 values and three crossings agree. The 0.0459 budget is sufficient with the required data and enclosures, rather than necessary in general. “Flat” conflates absence of systematic drift with statistical equality, especially from 4 to 6. At n=12 the estimate depends on unmeasured G4 and double twists. The drift criterion is a scenario, without a uniform statistical pass.

   > “Use ℓ_m as an empirical calibration. W≤0.0459 is a sufficient budget check with the required upper bounds. The measured G2 values show no sustained growth with n, with a resolved dip at n=6 on reported errors; n=8 and 12 are compatible. The n=12 budget edge and its drift depend on the missing sectors and are scenario estimates. Coverage-map §§4–7 have no separate review; the earlier GPT review was of the scenario map.”

   [Map §7](../coverage-map/README.md#L538), [GPT review](../review-coverage-map/README.md)

14. **327–331 — Neutral gap and anomaly.** The Astra estimates insert a modelled gap rather than a valid lower bound for all states. The v2 ceiling for L does not recompute P3. The G3/G4 limits are truncated-posterior limits and the ratios use central G2. “Was noise” overstates the data.

   > “The plug-in estimates are numerical scenarios for the Astra criterion, with no validated lower bound on the full neutral spectrum. V2 supersedes the earlier L datum used in the scenario, and the Astra budget was not recomputed here. At n=4 and ℓ_m=10 the G3/G4 anomaly is unconfirmed. The 95% upper limits use a flat prior truncated at zero; the ratios 0.37 and 0.63 divide by central G2 and are not joint limits.”

   [Map §§6–7](../coverage-map/README.md#L540), [v2 referee](../review-seed-v2/README.md#L57)

15. **334, 413 — Surrogate contrast.** Saying the sign of e∞−e_N is settled or that the grid secures a margin exceeds the referee’s result. The ±2σ bands are marginal, with reference bias, thermalisation and between-node control unresolved.

   > “At t=1.6 the measured surrogate contrasts e_ref−e_N are positive at 10.2 and 6.9 standard errors. The signs of e∞−e_N remain unverified. The values 0.00150 and 0.00659 are grid-based estimates of the negative variation using marginal 2σ bands and an interpolation assumption. Neither gives a verified CP′ margin (GPT-6 referee, serious statistical gap).”

   [GPT-6 §5](../review-monotonicity-M/README.md#L46)

16. **337–362, 388, 423 — Eight v2 verdicts.** The table reproduces all eight classifications. Define margin and identify the cells as numerical outcomes. Ceilings printed to nearest are estimates rather than outward bounds. The source has an internal tension: its table also gives 0.041–0.043 for (6,10), and M3 has extrapolation variants. Avoid a literal “only in all models” classification and distinguish M0–M3 from confidence intervals.

   > “All eight numerical threshold verdicts were reproduced by Claude Opus. A kσ margin is the distance from the central estimate to the decision threshold in declared σ after charging quadrature, not a simultaneous significance level. No residual autocorrelation was detected at the resolution tested. The referee identifies (6,11) as convincingly below 0.05 across its scenarios, with estimates up to about 0.025; (6,10) is borderline, at 0.041–0.043 in pessimistic models. For t≲1.8 the spread is at least a factor ten across plausible extrapolations, not a statistical confidence interval. None of these rows tests the eventual ray seed or the needed window bounds.”

   [Opus §§0–4](../review-seed-v2/README.md#L7)

17. **367–381, 390, 427 — Route B and sign.** The coefficient has the stated sign when X∞ decreases. The convex model does not bound the cumulative error without a controlled remainder and positive-variation accounting. At fixed ℓ_m and t_eff the referee compares with approximately zero, and the two observed ranges differ. The G2 factors transfer to neither e nor L. The fit-based exclusion of κ=0 is relative to the tested family.

   > “In the unreviewed one-loop ansatz the leading increment is −(κ₁/8)t X∞′(t)(4/β_j). Convexity and decrease bound the model shift alone; an explicit summable remainder is needed for an upper bound on positive increments. V2 gives L(6)−L(4)=−0.032 to −0.012 at fixed nominal t, opposite to the predicted positive sign. At fixed ℓ_m it gives −0.109 to −0.030 and at fixed t_eff −0.110 to −0.034, both compared with an approximately zero shift-model residual. This is a finite-cutoff discrepancy. The ×12, ×5.9 and ×2.7 extrapolations and rejection of κ=0 within the tested fits concern δ_G2.”

   [Unreviewed UV analysis](../uv-perturbative/README.md#L35), [v2 referee §4](../review-seed-v2/README.md#L97), [Moore preprint](https://arxiv.org/abs/hep-lat/9709053)

18. **381, 390 — SA bound and thresholds.** The SA bound is for cubic D_L on admitted sequences, with a polynomial factor in K, rather than a pure β^{-1/10} bound. The exponential in ℓ³ enters the error terms and gives no stated asymptotic for K_bf. Odd L≥13 is preliminary; the theorem gives the actual thresholds. The common notation κ₁ does not identify the two constants.

   > “SA assert a bilateral summable tail for the cubic observable on admitted sequences conditional on their UV input, with rate of order K^p L^{-K/10}. The admitted blocking factors satisfy the much stronger odd-L threshold of C-361-5(7), and the cutoff depends on side and label. The small cube in criterion (2) exceeds 10^{1.42·10^{11}} sites per side. Extending this to the required boxes or twists, to dyadic refinements, or to explicit moderate-cutoff errors would require further estimates.”

   (M4)(ii), ll. 26292–26298, C-361-13(a)–(b), ll. 26743–26752, C-361-5(7), l. 26250

19. **396–429 — AI disclosure and review register.** The disclosure is transparent about substantial AI involvement and replay limits, but the Lean sentence lacks a verb and blanket attributions exceed the individual records. List the band separately with this review, without calling it a different-family review: this report is GPT/Codex and shares the GPT family with Astra. Keep granular attributions and resolve the Alberto/“autrice” discrepancy in the brief without inferring who derived the band.

   > “Language models contributed substantially to proofs, code, calculations, drafting and review. For each item we identify the recorded contributor and reviewer where documented; replay, formal verification in an abstract model, and review of mathematical arguments are distinct. The project records report no human expert peer review. The named author takes responsibility for the manuscript. Band corollary: direct deduction in this draft; checked by GPT/Codex in review-note-continuum. CP′: GPT-6, correct with corrections; only the logical model and specified rows are checked in Lean.”

   [Draft declaration](../note-continuum-2026/note.tex#L396), [Lean audit](../lean-pilot/README.md#L314), [GPT-6 review](../review-monotonicity-M/README.md)

20. **72, 275, 369, 390, 434–435 e refs.bib — Bibliography.** All seven used entries resolve. The SA entry describes the YMM2 PDF at a revision while this review chiefly checked YM3_II.tex. Give the exact snapshot identifier where available. Add Moore to the bibliography. Attribute indirect readings of Bałaban and Chatterjee to the project thread without elevating them to comparison theorems. The Hexagon identifier could not be verified on the web in this work; the theorems were compared with the local source.

   > “SA citations refer to the archived YM3_II.tex by statement and line. The one-loop matching input is Moore, arXiv:hep-lat/9709053, Eq. (25), as used in the unreviewed project calculation. Our comparison with Bałaban and Chatterjee follows the project reading in continuum-hplus §2; we use no published quantitative two-torus remainder from those works.”

   [Local preprint](../paper-2026-v3/paper.tex), BibTeX output, [Bałaban](https://deepblue.lib.umich.edu/bitstream/handle/2027.42/46460/220_2005_Article_BF01229380.pdf?sequence=1#page=1), [Chatterjee](https://arxiv.org/abs/1803.01950), [Moore](https://arxiv.org/abs/hep-lat/9709053), [Tomboulis–Yaffe, Appendix I](https://scispace.com/pdf/finite-temperature-su-2-lattice-gauge-theory-530spmhqyk.pdf#page=19), [Göpfert–Mack record](https://bib-pubdb1.desy.de/record/483373?ln=en)

## Build and checks

The copy in [build](build/) was compiled with pdfLaTeX, BibTeX and two more pdfLaTeX passes. The [PDF](build/note.pdf) has 18 pages. The command sequence was `pdflatex -interaction=nonstopmode -halt-on-error note.tex`, `bibtex note`, then two identical pdfLaTeX passes. The three scalar lower bounds were checked by positive rational partial sums of the atanh series for log; the ceiling at 0.147 was checked by eight outward rational iterations with a Taylor remainder for exp. The final log and BibTeX log show no undefined citations or references, warnings or overfull boxes. This build reproduces the received source. Proposed corrections are in this report.
