# Referto · OSA15 (no-go quantitativo sulla regola di induzione)

Referee: Claude Opus 5.5 (famiglia diversa dall'autore, GPT Astra 6.3). Oggetto: [`osare-astra-15/README.md`](../osare-astra-15/README.md), [`check.py`](../osare-astra-15/check.py), [`check.txt`](../osare-astra-15/check.txt). Data: 21 dic 2026.

**Verdetto complessivo: corretto con correzioni** (tutte editoriali o di portata; nessuna tocca i numeri dell'enunciato).

| Punto | Verdetto |
|---|---|
| 1. Stima di volume finito | corretto (correzioni 1, 2, 3) |
| 2. Costruzione di φ | corretto |
| 3. Conclusioni e definizioni | corretto (correzione 4) |
| 4. Significato | corretto con correzioni (5, 6, 7, 8) |
| 5. Codice | corretto con correzioni (9) |
| 6. Priorità | priorità da verificare; nessun precedente trovato per l'enunciato esplicito |

Etichette: [D] dimostrato, [cert] certificato con ipotesi, [N] numerico, [S] scenario/euristico.

## 1. Stima di volume finito — corretto

Ho rifatto la prova riga per riga.

- **Albero e Haar [D].** I link non avvolgenti in direzione 1 ovunque, in 2 sul piano x₁=0, in 3 sulla retta x₁=x₂=0 sono v−1 e formano un albero ricoprente (verificato anche con union-find, `indep.py` A). Il fissaggio d'albero per trasformazioni di gauge costruite lungo l'albero è un cambio di variabili che, a link d'albero fissati, agisce per traslazioni sinistra/destra: Haar prodotto preservata. Restano 3v−(v−1)=2v+1=k+3 link. Gli H_i sono le olonomie degli assi per l'origine.
- **Ricostruzione triangolare [D].** I tre passi usano (L₂−1)L₃ + (L₃−1) + 2(L₁−1)L₂L₃ + (L₂L₃−1) = 2v−2 = k facce distinte, e in ciascuna esattamente un link è ignoto. L'ho verificato esattamente su sei tori, fra cui 8×16×16 e 16³ (`indep.txt`). Dunque, a H fissate, le k placchette scelte sono i.i.d. Haar.
- **Maggiorante [D].** Densità cordale (2/π)u²√(1−u²/4): corretta (θ↦u=2 sin(θ/2)). ∫₀^∞(2/π)u²e^{−bu²/4}du = 4/(√π b^{3/2}) esatto (verificato [N] a 10⁻⁶). Stokes non abeliano sul rettangolo fondamentale: |1−[H_i,H_j]| ≤ Σ_piano|1−U_p| (bi-invarianza) e |H_iH_j−H_jH_i| = 2|x_i×x_j| (controlli [N] in `indep.txt`: rapporto massimo 0,40 ≤ 1; errore 2·10⁻¹⁶). Cauchy con L_iL_j ≤ A, piani di orientazioni diverse disgiunti: E/2 ≥ A⁻¹Σ|x_i×x_j|² [D]. Lemma trasverso: per r ≤ 1/2 la densità di x è ≤ 2/(π²√3) ≤ 2/π², e 2r·π/(cr²)·2/π² = 4/(πcr) ≤ 2/(cr); per r > 1/2 la proiezione di Haar su un 2-piano è uniforme sul disco (Archimede in R⁴), quindi ≤ 1/(cr²) < 2/(cr) [D]; quadratura [N]: rapporto massimo 0,46. ∫r⁻²dH = 2 [D]. Il costo vale in realtà 3·(2/c)²·2 = 24/c² ≤ 100/c², quindi la costante 100 è conservativa. Esponente: 3k/2+2 = 3v−1. Il maggiorante non usa b ≥ 1.
- **Minorante [D].** Calotta su S² di corda ρ: frazione ρ²/4, quindi (a²/64)² = (256b)⁻² [D]. Massa di Haar della palla cordale di raggio a ≤ 1/2: ≥ (2/(3π))√(15/16)a³ > a³/8 [D] (quadratura: rapporto massimo 0,60). La media condizionata di cW, con W uniforme in una palla centrata in 1, è c·λ, λ = E[Re W] ∈ [1−a²/2, 1], per invarianza per coniugio [D]; lo stesso per l'inverso. Indipendenza dei quattro link distinti (lati ≥ 3). (1−a²/2)⁵ ≥ 1−5a²/2 (Bernoulli). b·E[E] ≤ 3v·5/8 < 3v; Jensen. Potenza: b⁻²·b^{−3k/2} = b^{−(3v−1)}. Qui serve b ≥ 1 (a ≤ 1/2).

## 2. Costruzione di φ — corretto [D]

ψ è continua e lipschitziana con ψ' ≥ −1/2 q.o., supporto [5/2, 4+2B]. f = ψ∗m è C^∞, f ≥ 0, f' = ψ'∗m ≥ −1/2, supp f ⊂ [2,4; 4+2B+0,1] ⊂ (2, 5B). Quindi φ = id+f è liscia, φ ≥ x, φ' ≥ 1/2 > 0, identità su (0,2] e [5B,∞): diffeomorfismo crescente di (0,∞). Per β ∈ (1,76; 1,80]: [2β−0,1; 2β+0,1] ⊂ [3,42; 3,70] ⊂ [3,4], dunque φ(2β) = 2β+B ≥ B, mentre φ(β) = β. I valori a 2β sono quelli giusti.

## 3. Conclusioni — corretto [D dato il seme cert]

- Applicazione: Z_rect ≥ b^{−(3V−1)}/L(V), Z_cubo ≤ U(2V)b^{−(6V−1)}, quindi exp e(8;b) ≥ b/C con C = L(V)²U(2V) [D]. Aritmetica intera esatta (`indep.py` E): log₂C < 85039 (più stretto del 86043 dell'autore); log(B/C) ≥ 7975·log 2 > 5527 [D]. Quindi e_φ(8;2β) > 5527, molto più di 10.
- e_φ(4;β) = e(4;β) ≤ Δ(4;β) ≤ 0,044888407760 < 0,05 per (F1) (Δ = 4x+2y+e) e la cella I₃ di [paper.tex r. 487](../paper-new-2026/paper.tex#L487) [cert].
- e(8;β) ≤ Δ(8) ≤ 8δ(8³) ≤ 56δ(4³) ≤ 56Δ(4) (F1, Lemma A′ con ρ=2, δ ≥ 0) [D]. L'autore scrive 64Δ(4): valido ma lasco. G_φ(8,β) > 10 − 64·0,0449 = 4454/625 = 7,1264 [D dato il seme].
- **Definizioni.** e(s;b), G(N,β) = e(N;2β) − e(N;β) con N = 2n = 8, la soglia 0,0228094 di (R_G) e la trappola (R0) con c = 0,05 coincidono con [note.tex rr. 449–455](../note-continuum-2026/note.tex#L449) e [induction-rule r. 49](../induction-rule/README.md#L49). Il passo (4,β) → (8,2β) è a t fisso. Quindi falliscono (R0) e (R_G) su tutta la finestra t ∈ [20/9, 25/11).

## 4. Significato — corretto con correzioni

**Che cosa aggiunge.** La Prop. 3 della nota era qualitativa: un nodo, B → ∞, e il referee GPT ([review-middle-induction §3.3](../review-middle-induction/README.md#L33)) lasciava aperto se, nella variante crescente, un B sufficiente cadesse sotto la soglia UV β₀. OSA15 risponde sì per β₀ ≥ 5·10²⁸⁰⁰⁰, con φ' ≥ 1/2, φ = id su (0,2] (quindi tutti i semi certificati, incluso il nodo β = 2, restano quelli di Wilson) e su [5B,∞), su tutta la cella I₃ invece che su un nodo. Il contenuto matematico nuovo è la stima bilaterale non asintotica con costanti esplicite, che sostituisce, per questo scopo, lo «sketch dettagliato» asintotico di [monotonicity-cert r. 70](../monotonicity-cert/README.md#L70). È quindi un **rafforzamento reale ma di portata stretta**: dalla classe degli input invarianti per riparametrizzazione si possono ora togliere anche ogni enunciato su β ≤ 2 e ogni enunciato UV valido solo per β ≥ 5B, inclusa (se il suo pavimento è corretto) la soglia del Teorema D di S–A, 10^{31447,35}.

**Dove si ferma.**
- Logicamente il no-go dice solo che un enunciato che confronta due coupling (G) non segue da input che non vedono il legame fra β e il coupling nudo. Il modello riparametrizzato è, a ogni β, esattamente Wilson a coupling φ(β): è una teoria di gauge ragionevole a coupling fissato. Come famiglia, invece, cambia il legame β ↔ passo reticolare (a ∝ 1/φ(β) invece di 1/β): la regola (R_G) a t = n/β fisso codifica proprio quel legame.
- Proprietà di Wilson vero **non** condivise: la dipendenza lineare dell'azione (∂_β log Z = −⟨E⟩ diventa −φ'⟨E⟩, con φ' ~ 2B nella rampa); i limiti di Lipschitz in β (|∂_β F| ≤ 6v diventa 6vφ'); la regola e(l;β) ≤ 24βl³ del referto GPT; l'analiticità in β (φ è C^∞ ma non analitica, perché è identità su intervalli senza esserlo ovunque): argomenti con regioni senza zeri in β complesso, sviluppi a cluster analitici in β o in 1/β (Symanzik, spostamento κ₁) non sono coperti dal no-go.
- Il valore B = 10²⁸⁰⁰⁰ è un artefatto delle costanti: log₂C ≈ 85039 bit nasce da costanti per link che non si cancellano fra minorante e maggiorante (circa 10 bit per link), mentre in e(8;b) = log b + K la parte estensiva delle costanti asintotiche si cancella [S]. Il B davvero necessario è verosimilmente molto più piccolo, ma non è dimostrato. Con questo metodo non si arriva al pavimento alternativo 10^{2049,77} di `YM3_alt.tex` ([note.tex r. 442](../note-continuum-2026/note.tex#L442)); servirebbe una stima di Laplace con resto esplicito.
- Il confronto 5B < 10^{31447} dipende dall'esponente 1602 di S–A, che la nota segnala come non derivato nel testo locale (anche spostando L di un fattore 2 il pavimento resta sopra 10^{30965} > 5B, [S] aritmetico).

## 5. Codice — corretto con correzioni

`check.py` rieseguito (`.venv/bin/python -B osare-astra-15/check.py`): stessa uscita di `check.txt`. Controlla **solo l'aritmetica** (B > 3¹⁰C con interi esatti, 5B < 10³¹⁴⁴⁷, seme vs soglie, estremi di t). Non controlla le costanti analitiche, la combinatoria dell'albero e della ricostruzione, né la costruzione di φ; la riga stampata «e(8;b) > 10 for b ≥ 10^28000» è una conseguenza della prova, non un controllo. I controlli mancanti sono in [`indep.py`](indep.py) / [`indep.txt`](indep.txt) (combinatoria esatta; costanti con quadratura [N]; aritmetica intera [D]).

## 6. Priorità (regola 9)

Ho cercato sul web (arXiv, ricerca generale): «SU(2) torus partition function weak coupling asymptotics flat connections explicit bounds»; «lattice Yang–Mills reparametrization coupling no-go renormalization induction». Ho aperto solo l'abstract di [arXiv:2511.07297](https://arxiv.org/abs/2511.07297) (termine principale dell'energia libera di Yang–Mills reticolare U(N) su scatole: non contiene stime bilaterali su tori a β grande). Ho visto solo nei risultati di ricerca, senza leggerlo, Sengupta, [hep-th/9402140](https://arxiv.org/abs/hep-th/9402140) (limite a coupling debole sul toro, 2D, continuo). A memoria, non verificato: l'idea che i dati a coupling fisso non fissino la scala è un luogo comune del gruppo di rinormalizzazione su reticolo, e le formulazioni con variabili di placchetta in gauge d'albero sono note (Batrouni, anni '80). Non ho trovato lo stesso test esplicito. I precedenti interni citati dall'autore (Prop. 3, monotonicity-cert, S–A rr. 8481 e 26900) sono pertinenti. **Priorità da verificare.**

## Correzioni (elenco numerato)

1. **Campo piatto.** «Metterli sui rispettivi ritorni» va reso esplicito: H_i⁰ su **tutti** i link di ritorno in direzione i, identità altrove. Con H_i⁰ solo sui tre link degli assi il campo non è piatto (`indep.txt`: max|1−U_p| = 1,6–2,0 contro 10⁻¹⁶).
2. **Prodotto dei centri.** Dire perché dista ≤ a da 1: H₁⁰ = H₁ esattamente, H₂ e H₃ distano ≤ a/4 dai valori piatti, ogni faccia contiene al più due di essi, e il prodotto dei valori piatti è 1. Quindi ≤ a/2 ≤ a.
3. **Uso di b ≥ 1.** Dichiarare che serve solo nel minorante (a ≤ 1/2: massa della palla ≥ a³/8 e corda della calotta ≤ 2); il maggiorante vale per ogni b > 0, con costante effettiva 24A²4^k.
4. **Costante 64.** e(8) ≤ 56Δ(4) (Lemma A′ dà 7, non 8); l'enunciato resta valido, ma la catena va scritta con 7·8 = 56 oppure dichiarata lasca.
5. **Convessità e coda.** Il modello con vh(β) (convesso) e il modello che coincide esattamente con Wilson per β ≥ 5B sono due varianti diverse: con h'' = 6|φ''| il log Z assoluto differisce in una delle code per v·(funzione affine), e coincidono solo misure normalizzate e grandezze bilanciate. Va scritto esplicitamente nell'enunciato.
6. **«Risolve la questione quantitativa del referee».** Correggere in «risolve la questione per ogni soglia UV β₀ ≥ 5·10²⁸⁰⁰⁰»; per il pavimento 10^{2049,77} di YM3_alt resta aperta (come già detto in «Che cosa non è dimostrato»), e il confronto con 10^{31447} eredita lo stato non derivato dell'esponente 1602.
7. **Portata.** Aggiungere alle proprietà non conservate: analiticità in β, limiti di Lipschitz in β e la regola e ≤ 24βl³. Il no-go non riguarda argomenti che le usano.
8. **Etichetta.** «[D]» per G_φ > 4454/625 e e_φ(4;β) < 0,05 va letto come «[D] dato il seme [cert] (H2)–(H5)»; e_φ(8;2β) > 10 (anzi > 5527) è [D] senza ipotesi.
9. **check.py.** Dichiarare che controlla solo l'aritmetica; la riga stampata su e(8;b) non è un controllo. Rimandare a `review-osare-astra-15/indep.py` per combinatoria e costanti.

Riproduzione: `OMP_NUM_THREADS=1 nice .venv/bin/python -B review-osare-astra-15/indep.py` (≈ 1 minuto, 1 thread).

---

## English version

# Review · OSA15 (quantitative no-go for the induction rule)

Referee: Claude Opus 5.5 (a different family from the author, GPT Astra 6.3). Object: [`osare-astra-15/README.md`](../osare-astra-15/README.md), [`check.py`](../osare-astra-15/check.py), [`check.txt`](../osare-astra-15/check.txt). Date: 21 Dec 2026.

**Overall verdict: correct with corrections** (all editorial or of scope; none affects the numbers of the statement).

| Item | Verdict |
|---|---|
| 1. Finite-volume estimate | correct (corrections 1, 2, 3) |
| 2. Construction of φ | correct |
| 3. Conclusions and definitions | correct (correction 4) |
| 4. Meaning | correct with corrections (5, 6, 7, 8) |
| 5. Code | correct with corrections (9) |
| 6. Priority | priority to be verified; no precedent found for the explicit statement |

Labels: [D] proved, [cert] certified with hypotheses, [N] numerical, [S] scenario/heuristic.

## 1. Finite-volume estimate — correct

I redid the proof line by line.

- **Tree and Haar [D].** The non-wrapping links in direction 1 everywhere, in 2 on the plane x₁=0, in 3 on the line x₁=x₂=0 are v−1 and form a spanning tree (also verified with union-find, `indep.py` A). Tree gauge fixing by gauge transformations built along the tree is a change of variables that, for fixed tree links, acts by left/right translations: product Haar is preserved. 3v−(v−1)=2v+1=k+3 links remain. The H_i are the holonomies of the axes through the origin.
- **Triangular reconstruction [D].** The three steps use (L₂−1)L₃ + (L₃−1) + 2(L₁−1)L₂L₃ + (L₂L₃−1) = 2v−2 = k distinct faces, each with exactly one unknown link. I verified this exactly on six tori, including 8×16×16 and 16³ (`indep.txt`). Hence, for fixed H, the k selected plaquettes are i.i.d. Haar.
- **Upper bound [D].** Chord density (2/π)u²√(1−u²/4): correct (θ↦u=2 sin(θ/2)). ∫₀^∞(2/π)u²e^{−bu²/4}du = 4/(√π b^{3/2}) exactly (checked [N] to 10⁻⁶). Non-abelian Stokes on the fundamental rectangle: |1−[H_i,H_j]| ≤ Σ_plane|1−U_p| (bi-invariance) and |H_iH_j−H_jH_i| = 2|x_i×x_j| ([N] checks in `indep.txt`: maximal ratio 0.40 ≤ 1; error 2·10⁻¹⁶). Cauchy with L_iL_j ≤ A, planes of different orientations disjoint: E/2 ≥ A⁻¹Σ|x_i×x_j|² [D]. Transverse lemma: for r ≤ 1/2 the density of x is ≤ 2/(π²√3) ≤ 2/π², and 2r·π/(cr²)·2/π² = 4/(πcr) ≤ 2/(cr); for r > 1/2 the Haar projection onto a 2-plane is uniform on the disk (Archimedes in R⁴), so ≤ 1/(cr²) < 2/(cr) [D]; quadrature [N]: maximal ratio 0.46. ∫r⁻²dH = 2 [D]. The cost is in fact 3·(2/c)²·2 = 24/c² ≤ 100/c², so the constant 100 is conservative. Exponent: 3k/2+2 = 3v−1. The upper bound does not use b ≥ 1.
- **Lower bound [D].** Cap on S² of chord ρ: fraction ρ²/4, hence (a²/64)² = (256b)⁻² [D]. Haar mass of the chord ball of radius a ≤ 1/2: ≥ (2/(3π))√(15/16)a³ > a³/8 [D] (quadrature: maximal ratio 0.60). The conditional mean of cW, with W uniform in a ball centred at 1, is c·λ, λ = E[Re W] ∈ [1−a²/2, 1], by conjugation invariance [D]; the same for the inverse. Independence of the four distinct links (sides ≥ 3). (1−a²/2)⁵ ≥ 1−5a²/2 (Bernoulli). b·E[E] ≤ 3v·5/8 < 3v; Jensen. Power: b⁻²·b^{−3k/2} = b^{−(3v−1)}. Here b ≥ 1 is needed (a ≤ 1/2).

## 2. Construction of φ — correct [D]

ψ is continuous and Lipschitz with ψ' ≥ −1/2 a.e., support [5/2, 4+2B]. f = ψ∗m is C^∞, f ≥ 0, f' = ψ'∗m ≥ −1/2, supp f ⊂ [2.4, 4+2B+0.1] ⊂ (2, 5B). Hence φ = id+f is smooth, φ ≥ x, φ' ≥ 1/2 > 0, the identity on (0,2] and [5B,∞): an increasing diffeomorphism of (0,∞). For β ∈ (1.76, 1.80]: [2β−0.1, 2β+0.1] ⊂ [3.42, 3.70] ⊂ [3,4], so φ(2β) = 2β+B ≥ B, while φ(β) = β. The values at 2β are the right ones.

## 3. Conclusions — correct [D given the cert seed]

- Application: Z_rect ≥ b^{−(3V−1)}/L(V), Z_cube ≤ U(2V)b^{−(6V−1)}, hence exp e(8;b) ≥ b/C with C = L(V)²U(2V) [D]. Exact integer arithmetic (`indep.py` E): log₂C < 85039 (tighter than the author's 86043); log(B/C) ≥ 7975·log 2 > 5527 [D]. Hence e_φ(8;2β) > 5527, far more than 10.
- e_φ(4;β) = e(4;β) ≤ Δ(4;β) ≤ 0.044888407760 < 0.05 by (F1) (Δ = 4x+2y+e) and cell I₃ of [paper.tex l. 487](../paper-new-2026/paper.tex#L487) [cert].
- e(8;β) ≤ Δ(8) ≤ 8δ(8³) ≤ 56δ(4³) ≤ 56Δ(4) (F1, Lemma A′ with ρ=2, δ ≥ 0) [D]. The author writes 64Δ(4): valid but loose. G_φ(8,β) > 10 − 64·0.0449 = 4454/625 = 7.1264 [D given the seed].
- **Definitions.** e(s;b), G(N,β) = e(N;2β) − e(N;β) with N = 2n = 8, the threshold 0.0228094 of (R_G) and the trap (R0) with c = 0.05 coincide with [note.tex ll. 449–455](../note-continuum-2026/note.tex#L449) and [induction-rule l. 49](../induction-rule/README.md#L49). The step (4,β) → (8,2β) is at fixed t. Hence (R0) and (R_G) fail on the whole window t ∈ [20/9, 25/11).

## 4. Meaning — correct with corrections

**What it adds.** Prop. 3 of the note was qualitative: one node, B → ∞, and the GPT referee ([review-middle-induction §3.3](../review-middle-induction/README.md#L33)) left open whether, in the increasing variant, a sufficient B falls below the UV threshold β₀. OSA15 answers yes for β₀ ≥ 5·10²⁸⁰⁰⁰, with φ' ≥ 1/2, φ = id on (0,2] (so all certified seeds, including the node β = 2, stay those of Wilson) and on [5B,∞), on the whole cell I₃ instead of one node. The new mathematical content is the non-asymptotic two-sided estimate with explicit constants, which replaces, for this purpose, the asymptotic "detailed sketch" of [monotonicity-cert l. 70](../monotonicity-cert/README.md#L70). It is therefore a **real but narrow strengthening**: from the class of reparametrisation-invariant inputs one can now also remove every statement about β ≤ 2 and every UV statement valid only for β ≥ 5B, including (if its floor is correct) the threshold of Theorem D of S–A, 10^{31447.35}.

**Where it stops.**
- Logically the no-go only says that a statement comparing two couplings (G) does not follow from inputs that do not see the link between β and the bare coupling. The reparametrised model is, at each β, exactly Wilson at coupling φ(β): a reasonable gauge theory at fixed coupling. As a family, however, it changes the relation β ↔ lattice spacing (a ∝ 1/φ(β) instead of 1/β): the rule (R_G) at fixed t = n/β encodes exactly that relation.
- Properties of true Wilson **not** shared: the linear dependence of the action (∂_β log Z = −⟨E⟩ becomes −φ'⟨E⟩, with φ' ~ 2B on the ramp); Lipschitz bounds in β (|∂_β F| ≤ 6v becomes 6vφ'); the bound e(l;β) ≤ 24βl³ of the GPT review; analyticity in β (φ is C^∞ but not analytic, since it is the identity on intervals without being so everywhere): arguments with zero-free regions in complex β, or cluster expansions analytic in β or in 1/β (Symanzik, the κ₁ shift), are not covered by the no-go.
- The value B = 10²⁸⁰⁰⁰ is an artefact of the constants: log₂C ≈ 85039 bits comes from per-link constants that do not cancel between lower and upper bound (about 10 bits per link), while in e(8;b) = log b + K the extensive part of the asymptotic constants cancels [S]. The B really needed is likely much smaller, but this is not proved. This method does not reach the alternative floor 10^{2049.77} of `YM3_alt.tex` ([note.tex l. 442](../note-continuum-2026/note.tex#L442)); a Laplace estimate with explicit remainder would be needed.
- The comparison 5B < 10^{31447} depends on the exponent 1602 of S–A, which the note flags as not derived in the local text (even moving L by a factor 2 the floor stays above 10^{30965} > 5B, [S] arithmetic).

## 5. Code — correct with corrections

`check.py` rerun (`.venv/bin/python -B osare-astra-15/check.py`): same output as `check.txt`. It checks **only the arithmetic** (B > 3¹⁰C with exact integers, 5B < 10³¹⁴⁴⁷, seed vs thresholds, endpoints of t). It does not check the analytic constants, the combinatorics of the tree and of the reconstruction, or the construction of φ; the printed line "e(8;b) > 10 for b ≥ 10^28000" is a consequence of the proof, not a check. The missing checks are in [`indep.py`](indep.py) / [`indep.txt`](indep.txt) (exact combinatorics; constants by quadrature [N]; integer arithmetic [D]).

## 6. Priority (rule 9)

I searched the web (arXiv, general search): "SU(2) torus partition function weak coupling asymptotics flat connections explicit bounds"; "lattice Yang–Mills reparametrization coupling no-go renormalization induction". I opened only the abstract of [arXiv:2511.07297](https://arxiv.org/abs/2511.07297) (leading term of the U(N) lattice Yang–Mills free energy on boxes: no two-sided bounds on tori at large β). I saw only in search results, without reading it, Sengupta, [hep-th/9402140](https://arxiv.org/abs/hep-th/9402140) (weak-coupling limit on the torus, 2D, continuum). From memory, not verified: that fixed-coupling data do not fix the scale is commonplace in lattice renormalisation-group lore, and plaquette-variable formulations in tree gauge are known (Batrouni, 1980s). I found no instance of the same explicit test. The internal precedents cited by the author (Prop. 3, monotonicity-cert, S–A ll. 8481 and 26900) are relevant. **Priority to be verified.**

## Corrections (numbered list)

1. **Flat field.** "Place them on the corresponding return links" must be made explicit: H_i⁰ on **all** return links in direction i, identity elsewhere. With H_i⁰ only on the three axis links the field is not flat (`indep.txt`: max|1−U_p| = 1.6–2.0 against 10⁻¹⁶).
2. **Product of centres.** Say why it is within a of 1: H₁⁰ = H₁ exactly, H₂ and H₃ are within a/4 of the flat values, each face contains at most two of them, and the product of the flat values is 1. Hence ≤ a/2 ≤ a.
3. **Use of b ≥ 1.** State that it is needed only in the lower bound (a ≤ 1/2: ball mass ≥ a³/8 and cap chord ≤ 2); the upper bound holds for every b > 0, with effective constant 24A²4^k.
4. **Constant 64.** e(8) ≤ 56Δ(4) (Lemma A′ gives 7, not 8); the statement remains valid, but the chain should be written with 7·8 = 56 or declared loose.
5. **Convexity and tail.** The model with vh(β) (convex) and the model coinciding exactly with Wilson for β ≥ 5B are two different variants: with h'' = 6|φ''| the absolute log Z differs in one of the tails by v·(affine function), and only normalised measures and balanced quantities coincide. This should be written explicitly in the statement.
6. **"Resolves the referee's quantitative question".** Correct to "resolves the question for every UV threshold β₀ ≥ 5·10²⁸⁰⁰⁰"; for the floor 10^{2049.77} of YM3_alt it remains open (as already said in "What is not proved"), and the comparison with 10^{31447} inherits the non-derived status of the exponent 1602.
7. **Scope.** Add to the properties not preserved: analyticity in β, Lipschitz bounds in β and the bound e ≤ 24βl³. The no-go does not concern arguments that use them.
8. **Label.** "[D]" for G_φ > 4454/625 and e_φ(4;β) < 0.05 should read "[D] given the seed [cert] (H2)–(H5)"; e_φ(8;2β) > 10 (indeed > 5527) is [D] without hypotheses.
9. **check.py.** State that it checks only the arithmetic; the printed line on e(8;b) is not a check. Refer to `review-osare-astra-15/indep.py` for combinatorics and constants.

Reproduction: `OMP_NUM_THREADS=1 nice .venv/bin/python -B review-osare-astra-15/indep.py` (≈ 1 minute, 1 thread).
