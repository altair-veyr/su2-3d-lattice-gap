# FIXED-BOX — La fascia di mezzo come enunciato in una scatola di grandezza fisica fissa
*English version below: [English version](#english-version)*

Coordinatore (Claude Opus 5.5), 7 dic 2026, sera. **Stato: rivisto da un referee Opus (`review-fixed-box/`): corretto con correzioni, applicate qui il 7 dic sera.** Nessun calcolo nuovo oltre a
`crossings.py` (pochi ms, sui dati di `delta-map/out/`). Etichette: **[D]** dimostrato qui; **[D-eredit.]** dimostrato altrove
(rivisto); **[cert]** certificato con ipotesi; **[N]** numerico; **[stima]**; **[C]** congettura/ipotesi aperta; **[L]** letteratura
letta in un filone del progetto (fonte indicata); **[a memoria]**.

## 0. In breve
1. Tutto si legge con **una sola variabile fisica**: la grandezza della scatola **ℓ := g²L = 4n/β** (lato n, passo a, β = 4/(g²a)).
   In 3D g² ha le dimensioni di una massa, quindi ℓ è un numero puro: dice quanto è grande la scatola in unità della teoria.
2. **Riduzione (Proposizione R) [D | A, B, C, seme].** Il gap reticolare a ogni β ≥ 1,5 segue da tre enunciati: **(A)** nel continuo
   il difetto di raddoppio di una scatola di grandezza ℓ₀ è < 1/20 (un solo numero, per una sola scatola); **(B)** il reticolo
   approssima il continuo in quella scatola, con errore che va a zero quando a → 0 (controllo UV a grandezza fisica fissa); **(C)** una
   finestra finita β ∈ (1,80; β₁] coperta da certificati. È la forma di progetto della *box inequality* di Sussman–Alpöge, che ha già
   la versione nel continuo (δ∞(t)), il criterio cubico X(l₀) ≤ 1/20 e il Teorema BM («one cutoff decides») [L, via `sa-3d/summary.md`]: la priorità dello schema è loro.
3. **Numeri di oggi [N].** Δ supera 1/20 a ℓ_c = 5,93 (n = 4), 6,32 (n = 6), ≈ 6,8 (n = 8, poco preciso). Una sola scatola fisica di
   grandezza ≈ 6–7 decide, come previsto. La soglia si sposta del 6 % fra n = 4 e n = 6 (g²a = ℓ/n ≈ 1,5 e 1,05); poiché Δ è
   esponenzialmente piccolo vicino alla soglia, questo basta a raddoppiare Δ a parità di ℓ. Estrapolazione grezza: **ℓ_c(∞) ≈ 6,6–7,1**
   secondo la forma del fit (1/n o 1/n²), intervallo 1σ 6,4–7,9 [stima, due punti], cioè L·√σ ≈ 2,3 e L·m ≈ 11 (con √σ/g² = 0,3351, m/g² = 1,586 [L, via `nogo/`, `virial-lit/`]).
4. **Il nodo, detto chiaramente.** (A) è un enunciato non perturbativo su una scatola di grandezza O(1): è il crossover, cioè il cuore
   del problema del gap in 3D, ridotto però a **un numero solo**, senza volume infinito. (B) è un enunciato UV di tipo Bałaban, più
   forte delle stime di stabilità (serve convergenza con errore piccolo, non solo limiti superiori e inferiori). (C) con i certificati
   diretti si ferma a 1,80 (tetto della mappa FF ≈ 2,25): da sola non chiude la finestra fino a β₁ ≳ 50 [stima, `uv-continuum/` §5].
5. **Che cosa decide la coda in corso** (`out_delta2/`, n = 8, 10, 12): se ℓ_c(n) si stabilizza (≈ 7) o continua a salire. Nel primo
   caso la riduzione è coerente coi dati e la costante del gap è m/g² ≥ 0,306/ℓ_max ≳ 0,034, circa 1/45 del valore vero 1,586 [stima]; nel secondo le correzioni di reticolo
   sarebbero più grandi del previsto.

## 1. Convenzioni
Wilson SU(2) 3D, β = 4/(g²a), tori periodici cubici. **Δ(n;β) = 8 log Z(n³) − log Z((2n)³)** (`paper-ff/` (1)). Raddoppio
[D-eredit.]: Δ(2n;β) ≤ 16Δ(n;β)²; lemma ordinario [D-eredit., `paper-ff/` «Ordinary seed»; costanti in `architecture/` §0]: se
Δ(n;β) ≤ ε₀ ≤ 0,050 allora m_M(β) > c(ε₀)/n per ogni fetta M ≥ n, con c(0,050) ≥ 0,3060, c(0,031) ≥ 0,6120.
**Grandezza fisica** della scatola: **ℓ = g²·n·a = 4n/β**. Seme [cert]: Δ(4;β) < 0,050 per β ∈ [1,50; 1,80] (ℓ = 10,7…8,9).

## 2. Il limite nel continuo a grandezza fissa [C]
Per ℓ > 0 fissato e β → ∞ con 4n/β = ℓ, ci si aspetta che **Δ(n;β) → Δ∞(ℓ)**, una funzione della sola ℓ. Motivo [a memoria,
standard per teorie superrinormalizzabili]: in 3D le divergenze UV di log Z (energia del vuoto ∝ a⁻³, g²a⁻², g⁴a⁻¹, g⁶ log a) sono
tutte **proporzionali al volume**, e un toro non ha bordo; in 8 log Z(n³) − log Z((2n)³) i termini proporzionali al volume si
cancellano esattamente (volume 8 volte più grande). Resta una quantità finita che dipende solo da ℓ. Sussman–Alpöge enunciano lo
stesso fatto per il loro difetto («dipende solo da t = ℓ/b»; δ∞(t); per t → 0, δ ≈ log(1/t) + 2,09: le scatole piccole falliscono)
[L, via `sa-3d/summary.md`]. **Lacuna dell'argomento (referee):** non mostra che le potenze non estensive di β e n (modi zero, log det′) si combinano in funzione
solo di 4n/β. **Controllo esatto 2D (referee, `review-fixed-box/twoD_fixed_area.py`, rieseguito, identico) [N su formula esatta]:**
ad area fisica fissa Δ₂D converge **senza termini in log n**, dal basso, con errore ∝ n⁻² (esponente 1,99–2,00). In 2D non ci sono gluoni
propaganti; in 3D ci si aspettano correzioni ∝ 1/n [a memoria]. Comportamento atteso: Δ∞(ℓ) grande per ℓ piccolo (regime perturbativo, modi zero e toreleoni),
Δ∞(ℓ) ~ e^{−c·m·L} per ℓ grande se c'è il gap.

## 3. La riduzione
**(A) [C] continuo.** Esistono ℓ₀ e δ > 0, η > 0 con **Δ∞(ℓ) ≤ 1/20 − 2η per ogni ℓ ∈ [ℓ₀, ℓ₀ + δ]**.
**(B) [C] UV a grandezza fissa.** Esiste β₁ tale che **|Δ(n;β) − Δ∞(4n/β)| ≤ η** per ogni β ≥ β₁ e ogni n con 4n/β ∈ [ℓ₀, ℓ₀ + δ].
**(C) [C] finestra.** Per ogni β ∈ (1,80; β₁] esiste n con Δ(n;β) < 1/20, certificato, e 4n/β ≤ ℓ_max.

**Proposizione R [D | A, B, C, seme].** Posto β₁′ := max(β₁, 4/δ) (con (C) su (1,80; β₁′]) e ℓ_max ≥ ℓ₀ + δ, per ogni β ≥ 1,5 e
ogni fetta M ≥ n(β): **m/g² = βm_M/4 > min{0,0336; 0,306/ℓ_max}** (sulla banda del seme con le soglie delle celle, c(0,031) ≥ 0,612
fino a 1,76 e c(0,050) sopra: `architecture/` Teorema 1; per β > 1,80, m_M > c(0,050)/n(β)).
*Dim.* β ∈ [1,50; 1,80]: seme e lemma ordinario (`architecture/` Teorema 1). β ∈ (1,80; β₁′]: (C), scritta direttamente su (1,80; β₁′]. β > β₁′: n := ⌈ℓ₀β/4⌉ dà
4n/β ∈ [ℓ₀, ℓ₀ + 4/β] ⊂ [ℓ₀, ℓ₀ + δ]; da (B) e (A), Δ(n;β) ≤ 1/20 − η < 1/20; lemma ordinario con ε₀ = 0,050 e
β/(4n) ≥ 1/ℓ_max. ∎
Osservazioni. (i) È l'architettura `architecture/` §1 (BI_Λ con Λ_M = ℓ_max) scritta in variabili fisiche: (A)+(B) sostituiscono
i contratti UV/MEDIO con un enunciato nel continuo più un enunciato di approssimazione. (ii) Non serve volume infinito né controllo
di correlazioni: tutto avviene su **due tori** di grandezza ℓ e 2ℓ. (iii) Il raddoppio non serve nella prova (basta un solo Δ ≤ ε₀,
grazie al lemma ordinario); serve per l'area law e per l'unicità (`paper-2026/`). (iv) La monotonia di Δ in β studiata oggi
(`study-monotonicity/`), se vale per ogni n grande, implica la monotonia di Δ∞ in ℓ (non il viceversa): se Δ∞ fosse decrescente, (A)
varrebbe per ogni ℓ ≥ ℓ₀. (v) R usa solo l'enunciato combinato (A)+(B), non l'esistenza di Δ∞; coincide con il Teorema 1 di
`architecture/` con ε₀ = 0,050.

## 4. Che cosa dicono i dati [N] (`crossings.py` → `crossings.txt`, dati `delta-map/out/delta_table.csv`)
| n | β_c (Δ = 1/20) | intervallo 1σ | ℓ_c = 4n/β_c | g²a = ℓ_c/n |
|---|---|---|---|---|
| 4 | 2,696 | [2,638; 2,752] | **5,93** [5,81; 6,07] | 1,48 |
| 6 | 3,799 | [3,679; 3,880] | **6,32** [6,19; 6,52] | 1,05 |
| 8 | 4,69 | indeterminato (σ ≈ 0,05) | ≈ 6,8 | ≈ 0,85 |

A parità di ℓ: ℓ = 6 → Δ(4) = 0,044 ± 0,011, Δ(6) = 0,114 ± 0,026; ℓ = 5 → 0,455 vs 0,913; ℓ ≥ 7 → entrambi ≈ 0. Quindi la soglia
dipende soprattutto da ℓ (scaling approssimato); il fattore 2 fra Δ(4) e Δ(6) a parità di ℓ viene da uno spostamento di soglia del
6 % su un Δ esponenzialmente piccolo, non da correzioni O(1). Fit sui due punti affidabili: A + B/n dà 7,1, A + B/n² dà 6,6 (1σ
6,4–7,9) [stima]; il dato n = 8 non è informativo. Gli errori di Δ sono cumulativi lungo β (integrale) e manca un sistematico di
integrazione ≈ 0,5σ (referee). La coda `out_delta2/` (n = 8, 10, 12, da B0)
misura ℓ_c(8), ℓ_c(10), ℓ_c(12) e decide se ℓ_c(n) converge. Unità fisiche [stima, valori di letteratura [L]]: ℓ = 7 ↔ L√σ ≈ 2,3,
L·m ≈ 11; confronta il Lemma C (`architecture/` §1.4): t·E₁ ≥ 12,2 ↔ ℓ ≳ 7,7 [stima], e la grandezza del seme (ℓ ≈ 9–11).

**Aggiornamento 9 dic (coda `out_delta2/`, n = 8, 10, 12; `scaling.py` → `scaling.txt`) [N].** Grandezza ℓ a cui Δ raggiunge un livello:
| livello | n = 4 | 6 | 8 | 10 | 12 |
|---|---|---|---|---|---|
| 0,05 | 5,93 | 6,32 | 6,37 | 7,35 (mal det.) | 6,94 |
| 0,25 | 5,27 | 5,67 | 5,81 | 6,12 | 6,18 |
| 0,50 | 4,95 | 5,33 | 5,49 | 5,73 | 5,78 |
La soglia **continua a salire lentamente con n**. Ai livelli robusti (0,25 e 0,5) i dati non distinguono una convergenza A + B/n
(A ≈ 6,5 e 6,1; per il livello 0,1 A ≈ 6,8, quindi ℓ_c(∞) ≈ 7–7,5 a 1/20) da una crescita logaritmica ≈ 0,8·ln n (χ² simili): **Q1 resta
aperta**. Una crescita in ln n vorrebbe dire che Δ a ℓ fissa ha un termine ∝ ln n (non visto in 2D, `review-fixed-box/`), e la riduzione
andrebbe riformulata. Difetto a passi D = Δ(2n;2β) − Δ(n;β): ≈ 0 entro 1σ per ℓ ≥ 7, ma +0,03 ± 0,03 (4→8) e +0,13 ± 0,05 (6→12) a
ℓ = 6,4: vicino alla soglia un passo di reticolo **non** è ancora piccolo.
**Q1: deriva spiegata nell'intervallo osservato (correzione del referee GPT `review-note-scaling/`: «risolta» era troppo forte)**, 9 dic (`scaling_improved.py` → `scaling_improved.txt`) [N + fit di letteratura [L]].** La deriva viene dalla
relazione fra β nudo e scala fisica, che ha una correzione O(a) nota. Misurando la grandezza fisica con il glueball
(a·m = 6,3/β·(1 + 0,9/β)) o con la tensione di stringa (Teper eq. 67, β_I = β·⟨plaq⟩; `lit-continuum/`), le soglie di **tutti** i lati
coincidono: livello 0,5 → ℓ_m = 6,28 / 6,34 / 6,30 / 6,43 / 6,36 (n = 4…12); livello 0,25 → 6,72–6,92; livello 1/20 → 7,5–8,5
(rumoroso). Le due scale indipendenti danno gli stessi numeri entro ≈ 3 %. **Δ dipende solo dalla grandezza fisica della scatola** (scaling
entro ≈ 1–2 %), e la soglia 1/20 sta a **ℓ_phys ≈ 7,5–8, cioè L·m ≈ 12, L·√σ ≈ 2,6** [stima]. La deriva in ℓ₀ = 4n/β è O(1/β) e sparisce
nel continuo. **Limite (referee):** una correzione orizzontale 1 + c/β assorbe qualunque deriva O(1/n) a soglia quasi fissa (a ℓ fissa
β ∝ n); c = 0,9 viene dalla letteratura (da documentare), ma una deriva logaritmica asintotica oltre n = 12 **non è esclusa**. Inoltre il
difetto a un passo dipende dalla scala scelta: per 4→8 a grandezza normalizzata 6, D = +0,011 ± 0,031 (scala glueball) ma −0,149 ± 0,031
(scala stringa); i semi coincidono fra campagne a pari (N, β, catena) e la covarianza incrociata non è stata stimata. Coerente con il Lemma C (L·m ≥ 12,2).

## 5. Dove sta la difficoltà (valutazione del coordinatore)
| pezzo | che cosa chiede | strumenti noti | stato |
|---|---|---|---|
| (A) | Δ∞(ℓ₀) < 1/20 per una scatola ℓ₀ ≈ 7–8 | nessun metodo rigoroso non perturbativo a ℓ = O(1); perturbazione solo per ℓ ≪ 1 | [C], è il crossover |
| (B) | convergenza Δ(n;β) → Δ∞ con errore ≤ η a ℓ fissa, uniforme per β ≥ β₁ | Bałaban (stabilità UV in volume finito) [a memoria]; Sussman–Alpöge: confronto fra cutoff con errore C·K^{p₀}L^{−K/10} [L, non vagliato, costanti enormi] | [C], esplicito solo con β₁ ≈ 50–150 nel caso migliore [stima, `uv-continuum/` §5] |
| (C) | certificati su Wilson per β ∈ (1,80; β₁] con n ≈ ℓβ/4 fino a ≈ 90–260 (β₁ = 50–150) | seme a matrice di trasferimento: fino a 1,80; tetto FF ≈ 2,25 a n = 2 (`seed-up/`) | non realistico per forza bruta |

Conclusione onesta: la fascia di mezzo **non è un buco tecnico della nostra catena**: con la Proposizione R equivale (a meno di
(B), che è UV) a un solo enunciato non perturbativo su una scatola di grandezza fissa, (A). È esattamente l'ingrediente che
Sussman–Alpöge dichiarano mancante («the box inequality itself is an additional input» [L]). Quello che il progetto aggiunge:
(1) il collegamento della forma con Δ cubico e soglia 1/20 (che è anche di Sussman–Alpöge) al seme certificato e al lemma ordinario; (2) la misura di ℓ_c ≈ 6–7 per Wilson e
degli effetti di reticolo; (3) l'osservazione che (C) non si chiude per forza bruta, quindi la finestra va coperta anch'essa da
(A)+(B) con β₁ basso, o da un piano medio a teorie efficaci (`architecture/` §1.3).

**Domande aperte che si possono attaccare.** (Q1) ℓ_c(n) converge? (coda in corso). (Q2) Δ∞ è decrescente in ℓ? (è implicata dalla
monotonia in β per ogni n grande; ℤ₂ dice che non si dimostra con soli strumenti condivisi con ℤ₂). (Q3) Esiste una versione di (B) con
β₁ basso per **la sola quantità Δ** (più debole del controllo UV completo: è un rapporto di funzioni di partizione su due tori)?
(Q4) Una stima di (A) con ipotesi dichiarate, per esempio via Lemma C (gap di fetta e traccia a metà tempo su una scatola ℓ₀).

## 6. Piano per la Q3 (coordinatore, 7 dic sera; idee, nulla dimostrato)
**Forma a passi di (B) [D, elementare].** Per (B) basta controllare il difetto di **un passo di reticolo a grandezza fissa**,
D(n;β) := Δ(2n;2β) − Δ(n;β) (stessa ℓ = 4n/β, passo dimezzato). Lungo la catena β_k = 2^kβ, n_k = 2^kn:
Δ(n_k;β_k) = Δ(n;β) + Σ_{i<k} D(n_i;β_i), quindi **Σ_k |D(n_k;β_k)| ≤ η** sostituisce (B) sui punti della catena (per gli altri β si usano
catene che partono da [β₁, 2β₁)). Per il Lemma Z, D(n;β) = Δ_θ(n) − Δ_W(n;β) con θ = Wilson(2β) bloccato una volta: D misura quanto la
teoria bloccata differisce da Wilson **solo attraverso Δ**.
**(a) Numerico, gratis.** La coda `out_delta2/` contiene già le coppie (n, β) → (2n, 2β): n = 4 → 8 per β ∈ [1,5; 3,25] e n = 6 → 12 per
β ∈ [2,0; 4,25]. Alla fine: stimare D e la sua decrescita (O(a) dà un fattore 2 per passo, O(a²) un fattore 4) e quindi un β₁ numerico
per la forma a passi [N]. Limite: errori di Δ ≈ 0,03–0,04 a n = 8, 12.
**(b) Teoria: tolleranza relativa (candidato «Lemma T′») [C].** Il Lemma T (`architecture/` §1.4) è assoluto e paga n³ per sito
(7,3·10⁻⁶ a n = 4). Esattamente: dΔ_{θ_λ}/dλ = −(8⟨V⟩_{n,λ} − ⟨V⟩_{2n,λ}), una **differenza di volume finito** di una densità locale,
che per una teoria con gap è piccola come e^{−mL} (correzioni di Lüscher), non O(n³). Con matrice di trasferimento positiva lungo
l'interpolazione, il telescopio spettrale di Δ (Lemma C) dà la forma: |dΔ/dλ| ≲ (somma sulle fette di t·sup_j|∂_λ(E_j − E₀)|·
e^{−(t−τ)E₁}n_S(τ)), cioè una derivata **proporzionale a una quantità del tipo di Δ stesso**: per Grönwall una tolleranza
**moltiplicativa**. Con la stima grezza |∂_λ(E_j − E₀)| ≤ 2‖∂_λH‖ ∝ (area della fetta)·‖v‖ si guadagnerebbero 2–3 ordini sul Lemma T
[stima]; con un controllo «a particella singola» di ∂_λ(E_j − E₀) (O(1), non O(area)) di più. Resta il problema R2: serve positività
della matrice di trasferimento lungo l'interpolazione (resti non a primi vicini).
**Primo lemma da attaccare:** scrivere e dimostrare la tolleranza relativa per interpolazioni che conservano la positività di
riflessione, con costanti esplicite, e verificarla sul modello 2D esatto e su ℤ₂.
**Esito (agente Opus, `relative-tolerance/`, 7 dic sera, non rivisto; controlli rieseguiti dal coordinatore, identici):** Lemma T′
**dimostrato con ipotesi** [D] in tre forme (Grönwall; agli estremi Δ(1) ≤ e^{tA}Δ(0)/(2 − e^{Δ(0)}); a energia relativa, che coincide
con EU′ di `endpoint-lemma/`). Guadagno sul Lemma T **≈ ×31** a parità di margine (2,30·10⁻⁴ contro 7,32·10⁻⁶ per sito a n = 4), non
2–3 ordini: la scala n³ resta. Solo per la parte di V a un tempo (placchette spaziali); per le placchette temporali sup|∂_λ(E_j − E₀)| = ∞.
L'ipotesi «a particella singola» O(1) è falsa (stati a k particelle, toreleoni); la forma giusta è relativa |ε̇_j| ≤ a + bε_j, con cui la
tolleranza non dipende da n a lato fisico fisso: vale in 2D (b ≈ 0,1), plausibile in 3D [C]. Non risolve R2 né il passo D(n;β): per la
catena servirebbe una stabilità relativa O(a²) dello spettro basso fra Wilson(β) e Wilson(2β) bloccato, cioè il problema UV stesso [C].
**Referee (Claude Fable, `review-relative-tolerance/`, 9 dic; script rieseguiti dal coordinatore: identici): corretto con correzioni.** Le tre
forme reggono (κ = 1/ln 2 ora dimostrato); rapporto esatto 31,50. **Ma** i tre passi del telescopio raddoppiano assi diversi: ogni placchetta è
temporale per due fette su tre, dove A_S = ∞, quindi per Δ di Yang–Mills puro la classe delle costanti esplicite è vuota: il «×31» vale per un
singolo d_S, non per Δ. La conclusione negativa ne esce rafforzata.

## 7. Piano per la Q4 (coordinatore, 7 dic sera; idee + un fit [stima])
**Che cosa domina Δ vicino alla soglia [stima].** Nella coda dei dati (Δ > 4σ, Δ < 1,5) ln Δ è lineare in ℓ²: pendenza 0,215 (n = 4,
ℓ 4,6–5,8) e 0,177 (n = 6, ℓ 4,8–6,0), contro σ/g⁴ = 0,112 e 2σ/g⁴ = 0,225 (√σ/g² = 0,3351 [L]). Un decadimento gaussiano in ℓ,
e^{−κℓ²} con κ tra σ e 2σ, è la firma degli **stati di flusso (toreleoni)**: un tubo di flusso avvolto sulla scatola costa energia ≈ σL
per un tempo L, azione σL². Regione non asintotica e reticoli grossi: l'identificazione è indicativa.
**Lemma C come stima di (A) [D | ipotesi].** Per il Lemma C (`architecture/` §1.4), Δ(t) < ε₀ se su ogni fetta del telescopio
t·E_{S,1} ≥ 2 ln(14/ε₀) (= 12,2 per ε₀ = 0,031) e n_S(t/2) ≤ 1. Nel continuo sono enunciati sulla **hamiltoniana 2+1D di Yang–Mills su
tori spaziali piccoli** (ℓ₀×ℓ₀, 2ℓ₀×ℓ₀, 2ℓ₀×2ℓ₀): (H-flusso) i settori di flusso elettrico hanno energia ≥ σ_eff·L con σ_eff ℓ₀² ≥ 12,2;
(H-glue) gap del settore senza flusso (glueball, m ≈ 1,586 g² [L]) con m L ≥ 12,2; (H-conta) pochi stati bassi, n_S(t/2) ≤ 1. Con
σ_eff = σ: ℓ₀ ≳ 10,4; col glueball: ℓ₀ ≳ 7,7 [stima]. Quindi il Lemma C perde un fattore ≈ 1,5 in ℓ rispetto a ℓ_c ≈ 7, ma resta a
grandezza fissa (ℓ_max ≈ 11 dà m/g² ≳ 0,028). (A) diventa: **confinamento in una scatola finita** (tensione di stringa efficace
nella scatola) più un conteggio degli stati: lo stesso nodo, ma in una forma misurabile direttamente.
**(a) Misura proposta [N].** Energie dei settori di flusso (correlatori di anelli di Polyakov), glueball 0⁺⁺ e una stima di n_S(τ) su tori
n×n×T (T ≫ n) a ℓ = 6–11 per n = 4, 6, 8: verifica il quadro dei toreleoni e dà i numeri delle ipotesi del Lemma C. Serve estendere
`delta-map/hb3d.c` a tori anisotropi con le misure di Polyakov (lavoro di codice), poi una coda autonoma sulla workstation.
**(b) Teoria.** Scrivere la versione del Lemma C risolta per settori di flusso (pesi e degenerazioni dei quattro settori) e cercare
che cosa si sa (o si può dimostrare) sulla tensione efficace in volume finito; collegamento con il Teorema BH (legge dell'area sulla
banda del seme, `paper-2026/`).

## 8. Modello di stringa efficace per Δ, senza parametri liberi (coordinatore, 9 dic) [stima; ingressi di letteratura]
`string_model.py` → `string_model.txt`. Telescopio esatto (positività di riflessione): Δ = 4d(L×L) + 2d(L×2L) + d(2L×2L), con
d = 2 log(1+a) − log(1+b), a = Σ_j e^{−t(E_j−E₀)}, b = Σ_j e^{−2t(E_j−E₀)}, t = L. Spettro modello di ogni fetta periodica: stati di
flusso elettrico ℤ₂ (toreleoni) con energia di Nambu–Goto E₀(ℓ) = √(σ²ℓ² − πσ/3) e impulso trasverso, più glueball 0⁺⁺ (m = 4,72√σ) e
2^± (7,8√σ) con impulso [L: Athenodorou–Teper]. **Nessun parametro adattato.** Confronto con i Δ misurati, con L√σ dalla scala di Teper:
rapporto dati/modello 0,9–1,15 per n = 6…12 su tutta la curva (Δ da 0,1 a 1,3); per n = 4 (reticolo grosso) 1,1–1,6 vicino alla soglia.
Soglia del modello: **Δ = 1/20 a L√σ = 2,62** (ℓ_σ = 7,8), contro 7,5–8,5 nei dati; Δ = 0,5 a L√σ = 2,11 (ℓ_σ = 6,3) contro 6,3–6,4.
**Lettura.** Vicino alla soglia Δ è fatto quasi solo dei tubi di flusso avvolti sulla scatola (il glueball pesa e^{−mL} ≈ e^{−12}). Quindi (A)
equivale, numericamente, a un enunciato di **confinamento in una scatola finita**: le energie dei settori di flusso elettrico della fetta
crescono come σL (con σ vicina a quella vera) e gli stati bassi sono pochi. Basterebbe un qualunque limite inferiore esplicito alla
tensione efficace in volume finito, σ_eff > 0 uniforme nel passo reticolare: con σ_eff = 0,8σ la soglia si sposta solo a L√σ ≈ 2,9.
Collegamento naturale: per dualità di 't Hooft le energie libere di flusso elettrico sono trasformate di Fourier dei rapporti di funzioni di
partizione con twist del centro (Z_e = ¼ Σ_m (−1)^{e·m} Z_m), quindi (A) si legge anche come «la scatola non sente i twist del centro».

File: `crossings.py`, `crossings.txt` (riproduzione: `.venv/bin/python fixed-box/crossings.py > fixed-box/crossings.txt`).

---

## English version

Coordinator (Claude Opus 5.5), 7 Dec 2026, evening. **Status: reviewed by an Opus referee (`review-fixed-box/`): correct with corrections, applied here.** No new computation besides `crossings.py` (ms, on
`delta-map/out/` data). Labels as in the Italian part ([D], [D-inherited], [cert], [N], [estimate], [C], [L] literature read in a
project folder, [from memory]).

### 0. In brief
1. Everything reads in **one physical variable**: the box size **ℓ := g²L = 4n/β**. In 3D g² is a mass, so ℓ is dimensionless.
2. **Reduction (Proposition R) [D | A, B, C, seed].** The lattice gap at every β ≥ 1.5 follows from: **(A)** in the continuum the
   doubling defect of a box of size ℓ₀ is < 1/20 (one number, one box); **(B)** the lattice approximates the continuum in that box with
   an error → 0 as a → 0 (UV control at fixed physical size); **(C)** a finite window β ∈ (1.80, β₁] covered by certificates. This is
   the project form of the Sussman–Alpöge *box inequality*, who already have the continuum version δ∞(t) [L, via `sa-3d/`]; the
   scheme's priority is theirs.
3. **Today's numbers [N].** Δ crosses 1/20 at ℓ_c = 5.93 (n = 4), 6.32 (n = 6), ≈ 6.8 (n = 8, imprecise). At equal ℓ, n = 4 and n = 6
   differ by a factor ≈ 2 for ℓ ≤ 6, explained by a 6 % threshold shift on an exponentially small Δ. Rough
   extrapolation ℓ_c(∞) ≈ 6.6–7.1 (fit 1/n or 1/n²; 1σ 6.4–7.9) [estimate, two points], i.e. L√σ ≈ 2.3, Lm ≈ 11 (√σ/g² = 0.3351, m/g² = 1.586 [L]).
4. **The crux.** (A) is a non-perturbative statement about one box of size O(1): the crossover, i.e. the core of the 3D gap problem,
   reduced to **a single number** with no infinite volume. (B) is a Bałaban-type UV statement, stronger than stability bounds. (C)
   with direct certificates stops at 1.80 (FF ceiling ≈ 2.25) and cannot alone reach β₁ ≳ 50 [estimate].
5. **The running queue** (`out_delta2/`, n = 8, 10, 12) decides whether ℓ_c(n) stabilises (≈ 7) or keeps growing. In the first case
   the gap constant is m/g² ≥ 0.306/ℓ_max ≳ 0.034 (≈ 1/45 of 1.586) [estimate].

### 1–2. Conventions; continuum limit at fixed size [C]
Δ(n;β) = 8 log Z(n³) − log Z((2n)³); doubling Δ(2n) ≤ 16Δ² and the ordinary lemma (Δ ≤ ε₀ ≤ 0.050 ⇒ m_M > c(ε₀)/n, c(0.050) ≥
0.3060) [D-inherited]. For fixed ℓ and β → ∞ with 4n/β = ℓ one expects Δ(n;β) → Δ∞(ℓ): in 3D all UV divergences of log Z are
proportional to the volume [from memory, standard for superrenormalizable theories], a torus has no boundary, and volume terms cancel
exactly in 8 log Z(n³) − log Z((2n)³). Sussman–Alpöge state the same for their defect (δ∞(t), δ ≈ log(1/t) + 2.09 as t → 0) [L]. Gap in the argument (referee): the
non-extensive powers of β and n must combine into 4n/β. Exact 2D check (referee, rerun, identical): at fixed physical area Δ₂D converges
with no log n terms, from below, error ∝ n⁻².

### 3. The reduction
**(A) [C]** ∃ ℓ₀, δ, η > 0: Δ∞(ℓ) ≤ 1/20 − 2η on [ℓ₀, ℓ₀ + δ]. **(B) [C]** ∃ β₁: |Δ(n;β) − Δ∞(4n/β)| ≤ η for β ≥ β₁, 4n/β ∈ [ℓ₀, ℓ₀ + δ].
**(C) [C]** for every β ∈ (1.80, β₁] some n with certified Δ(n;β) < 1/20 and 4n/β ≤ ℓ_max.
**Proposition R [D | A, B, C, seed].** With β₁′ = max(β₁, 4/δ) and ℓ_max ≥ ℓ₀ + δ: for every β ≥ 1.5 and every slice M ≥ n(β),
m/g² > min{0.0336, 0.306/ℓ_max} (seed band: cell thresholds, c(0.031) ≥ 0.612 up to 1.76; above 1.80: m_M > c(0.050)/n(β)). *Proof.* Seed band: seed + ordinary lemma. Window: (C). β > β₁′:
n = ⌈ℓ₀β/4⌉ gives 4n/β ∈ [ℓ₀, ℓ₀ + δ]; (A)+(B) give Δ ≤ 1/20 − η; ordinary lemma, β/(4n) ≥ 1/ℓ_max. ∎ Remarks: it is
`architecture/` §1 (BI_Λ with Λ_M = ℓ_max) in physical variables; only two tori of sizes ℓ and 2ℓ enter; monotonicity of Δ in β for all
large n implies (not equivalent to) monotonicity of Δ∞ in ℓ; R uses only (A)+(B) combined.

### 4. Data [N]
ℓ_c = 5.93 [5.81, 6.07] (n = 4, g²a = 1.48), 6.32 [6.19, 6.52] (n = 6, 1.05), ≈ 6.8 (n = 8, undetermined). At ℓ = 6: Δ(4) = 0.044 ±
0.011, Δ(6) = 0.114 ± 0.026; at ℓ = 5: 0.455 vs 0.913; ℓ ≥ 7: both ≈ 0. Fit ℓ_c = A + B/n: A ≈ 7.1 [estimate]. Compare Lemma C
(t·E₁ ≥ 12.2 ↔ ℓ ≳ 7.7 [estimate]) and the seed size (ℓ ≈ 9–11).

### 5. Where the difficulty is (coordinator's assessment)
(A): no rigorous non-perturbative method at ℓ = O(1) [C] — the crossover. (B): Bałaban [from memory], Sussman–Alpöge cutoff
comparison C·K^{p₀}L^{−K/10} [L, unvetted]; explicit only with β₁ ≈ 50–150 at best [estimate]. (C): n up to ≈ 90–260; direct certificates reach 1.80
(FF ceiling ≈ 2.25): not closable by brute force. Honest conclusion: the middle band is not a technical hole of our chain; by
Proposition R it is equivalent (up to the UV statement (B)) to one non-perturbative statement about one fixed-size box — exactly the
input Sussman–Alpöge declare missing. Project additions: tying the cubic-Δ/threshold-1/20 form (also Sussman–Alpöge's, cf. their Theorem BM) to the certified seed; the measured
ℓ_c ≈ 6–7 and lattice effects; the remark that (C) needs (A)+(B) with low β₁ or a middle floor of effective theories.
**Open questions:** (Q1) does ℓ_c(n) converge (running queue)? (Q2) is Δ∞ decreasing in ℓ? (Q3) a version of (B) with low β₁ for
the single quantity Δ? (Q4) an estimate of (A) under stated hypotheses, e.g. via Lemma C.

### 6. Plan for Q3 (coordinator; ideas, nothing proved)
**Step form of (B) [D, elementary]:** D(n;β) := Δ(2n;2β) − Δ(n;β) (same ℓ, half spacing); along β_k = 2^kβ, Σ_k|D| ≤ η replaces (B) on the
chain points; by Lemma Z, D = Δ_θ(n) − Δ_W(n;β) with θ = once-blocked Wilson(2β). **(a) Numerical, free:** `out_delta2/` already
contains the pairs 4 → 8 (β ∈ [1.5, 3.25]) and 6 → 12 (β ∈ [2.0, 4.25]); estimate D and its decay (factor 2 per step for O(a), 4 for
O(a²)) [N]. **(b) Theory, candidate "Lemma T′" [C]:** dΔ/dλ = −(8⟨V⟩_n − ⟨V⟩_{2n}) is a finite-size difference of a local density
(≈ e^{−mL} with a gap, not O(n³)); with a positive transfer matrix along the interpolation, the spectral telescope of Lemma C bounds
|dΔ/dλ| by a Δ-like quantity ⇒ a **multiplicative** tolerance by Grönwall; with the crude bound on ∂_λ(E_j − E₀) a gain of 2–3 orders
over Lemma T [estimate]. R2 (positivity along the interpolation) remains. First lemma: the relative tolerance for RP-preserving
interpolations, with explicit constants, checked on exact 2D and Z₂.
**Outcome (Opus, `relative-tolerance/`, not reviewed; checks rerun, identical):** Lemma T′ proved under hypotheses in three forms; gain
≈ ×31 over Lemma T (not 2–3 orders; n³ scaling stays), only for the one-time part of V; the O(1) single-particle hypothesis is false, the
relative form |ε̇_j| ≤ a + bε_j gives n-independent tolerance at fixed size (holds in 2D, plausible in 3D [C]). R2 and the step D(n;β) remain.

### 7. Plan for Q4 (coordinator; ideas + one fit [estimate])
In the data tail ln Δ is linear in ℓ²: slope 0.215 (n = 4), 0.177 (n = 6), vs σ/g⁴ = 0.112 and 2σ/g⁴ = 0.225: a Gaussian decay
e^{−κℓ²} is the signature of **flux states (torelons)** (energy ≈ σL for time L) [estimate, non-asymptotic]. Via Lemma C, (A) follows
from Hamiltonian statements for 2+1D YM on small spatial tori: flux sectors with σ_eff ℓ₀² ≥ 12.2 (ℓ₀ ≳ 10.4 with σ_eff = σ), glueball
gap mL ≥ 12.2 (ℓ₀ ≳ 7.7), few low states n_S(t/2) ≤ 1 [D | hypotheses; numbers estimates]: (A) becomes **confinement in a finite box**
plus state counting. Proposed: (a) measure flux-sector energies (Polyakov-loop correlators), the 0⁺⁺ glueball and n_S(τ) on n×n×T tori
at ℓ = 6–11 (needs an anisotropic extension of `hb3d.c`), autonomous workstation queue; (b) a flux-sector-resolved Lemma C.

Files: `crossings.py`, `crossings.txt`.
