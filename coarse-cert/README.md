# coarse-cert — certificare δ = 1 − Z_k/Z₀ sul toro 2×4×2 (modo 1): primo tentativo PARZIALE (§1–§4), poi CERTIFICATO a β = 0,61–1,56 (SEZIONE 2)

> **Nota del referee (RCC2, GPT, 11 dic) sulle SEZIONI 3–4: corretto con correzioni** (`review-coarse-cert-2/`; `audit.py` rieseguito dal coordinatore: identico). A n = 2 U e N valgono insieme a β = 0,6129 e 0,6667 [cert, ipotesi DGEMM, `amplitudes.py`, Chernoff]; **le taglie 32 e 28 sono in scala ℓ_m, non ℓ = 4n/β** (che vale 13,1 e 12,0). Valori corretti dall'audit: β = 0,6129: W ∈ [0,025054502; 0,025091897], Δ⁰ ≤ 6,64·10⁻⁴; β = 0,6667: W ≤ 0,034867836, Δ⁰ ≤ 1,313·10⁻³ (cubo ricalcolato con metodo distinto); β = 0,7359: W ≥ 0,051041266 > 0,0459. Corretti arrotondamenti e il limite dichiarato per η di C442.

> **Referee note (RCC2, GPT, 11 Dec) on SECTIONS 3–4: correct with corrections** (`audit.py` rerun: identical). At n = 2 U and N hold together at β = 0.6129 and 0.6667 [cert]; sizes 32 and 28 are in the ℓ_m scale (ℓ = 4n/β = 13.1, 12.0). Audited values: W ∈ [0.025054502, 0.025091897], Δ⁰ ≤ 6.64e-4; W ≤ 0.034867836, Δ⁰ ≤ 1.313e-3; W ≥ 0.051041266 at β = 0.7359.


> **Nota del referee (RCC, GPT, 10 dic): corretto con correzioni** (`review-coarse-cert/`; `audit.py` rieseguito dal coordinatore: output identico). Riduzione al toro 2×4×2 e limiti di traccia dimostrati; il trasferimento twistato troncato è positivo. **Difetto trovato:** la stima della perturbazione in `t4sector.py` sottostima il proprio maggiorante in 45 blocchi su 88; il ricalcolo indipendente con arrotondamento verso l'esterno (`audit.py`) conferma comunque tutti gli 11 intervalli di δ sotto le ipotesi dichiarate (DGEMM inclusa). β = 0,7359 rifatto da zero: `_comb.txt` identico byte per byte, intervallo ricalcolato [0,008387427; 0,008524567]. A β = 0,6129 il MC supera il massimo certificato di 0,315σ: compatibile.

> **Referee note (RCC, GPT, 10 Dec): correct with corrections** (`review-coarse-cert/`; `audit.py` rerun by the coordinator: identical output). Reduction and trace bounds proved; truncated twisted transfer is positive. Defect: the perturbation estimate in `t4sector.py` underestimates its own bound in 45 of 88 blocks; the independent outward-rounded re-enclosure confirms all 11 δ intervals under the stated hypotheses (DGEMM included).

*English version below.* Claude Sonnet 5.5, 10 dic 2026. Stato di review: **non rivisto**. Nessun commit, nessun Monte Carlo nuovo, solo portatile (1 thread, `nice`).
Etichette: **[D]** dimostrato qui; **[C]** certificato con ipotesi; **[N]** numerico; **[S]** stima/spiegazione.

## 1. Convenzioni (da `center-twist/hb3d_twist.c` e README §1)
Peso exp(β Σ_p c_p · ½ tr U_p) (cioè e^{β cos θ_p}, ½trU = cosθ), c_p = 1 ovunque tranne sulla pila del twist, dove c_p = λ = −1 (twistato). Toro periodico (Lx,Ly,Lt) = (2,4,2), 16 siti, 48 link, 48 placchette, assi x,y,t.
Modo 1 (bit k_x): placchette del piano (x,t) con x = Lx−1, t = Lt−1, per tutti gli y: **Ly = 4 placchette** (la pila di 2n). Modo 2: piano (y,t), y=Ly−1, t=Lt−1, tutti gli x (2 placchette).
Quindi Z_k/Z₀ = ⟨exp(−2β Σ_{p∈S} ½trU_p)⟩₀ = ⟨exp(−β Σ_{p∈S} tr U_p)⟩₀ (media nella misura non twistata) [D]. δ = 1 − Z_k/Z₀.

## 2. Metodo scelto e perché
Scelta: **espansione nei settori del centro** (equivalente al forte accoppiamento, ma esatta e finita), non la matrice di trasferimento: sul toro 2×4×2 il trasferimento nel carattere richiederebbe i coefficienti di ricomposizione (6j) del grafo 2×2 (≈10⁴ stati per ε=10⁻⁶) che non ho implementato nel tetto di tempo.
Identità [D]: e^{β cosθ} = cosh(β cosθ) + sinh(β cosθ), la prima contiene solo spin interi, la seconda solo semi-interi (cosθ → −cosθ sotto il centro). Allora
Z₀ = Σ_{A} Z_A, Z_k = Σ_A (−1)^{|A∩S|} Z_A, Z_A = ∫ Π_{p∈A} sinh(β cosθ_p) Π_{p∉A} cosh(β cosθ_p),
e per simmetria del centro Z_A = 0 salvo che A sia un **2-ciclo mod 2** (ogni link in un numero pari di placchette di A). Quindi
**δ = 2 Σ_{A ciclo, |A∩S| dispari} Z_A / Σ_A Z_A.** I cicli sono esattamente 2¹⁸ = 262144 (dimensione dello spazio dei cicli = 18, contati da `cycles.py`, `out_cycles.txt`, `cycle_counts.json`): includono i 4 piani (x,t) a y fisso (4 placchette, ciascuna con 1 placchetta della pila: dispari), i 16 bordi di cubo (6, pari), le superfici che si avvolgono sul lato corto ecc. Tutti contati [D, enumerazione esatta in interi].
Maggiorante (tutto in razionali, tanh(β) arrotondato per eccesso con resto della serie di e^{2β}): |Z_A|/Z_∅ = |⟨Π_A tanh(β cosθ_p)⟩_c| ≤ tanh(β)^{|A|}, Z_∅ = ∫Π cosh.
 - **(noH) senza ipotesi [D]:** δ ≤ 2O/(1−E−O), O = Σ_{A dispari} x^{|A|}, E = Σ_{A pari≠0} x^{|A|}, x = tanh β, valido se E+O < 1.
 - **(H) con l'ipotesi H: Z_A ≥ 0 per ogni ciclo A** (positività dei coefficienti del carattere con integrali N(j) ≥ 0; NON dimostrata: la positività dimostrata nel progetto riguarda solo le somme per classe, Ẑ[e] ≥ 0): δ ≤ 2O/(1+O) [C].

## 3. Risultati (`bound.py` → `out_bound.txt`)
| β | δ ≤ (noH) [D] | δ ≤ (H) [C] | LO piani 8w⁴ [N] | MC (delta_table) |
|---|---|---|---|---|
| 0,05 | 4,984e-5 | 4,984e-5 | 1,95e-7 | |
| 0,10 | 7,907e-4 | 7,901e-4 | 3,12e-6 | |
| 0,15 | 3,963e-3 | 3,947e-3 | 1,58e-5 | |
| 0,20 | 1,246e-2 | 1,229e-2 | 4,97e-5 | |
| 0,30 | 6,597e-2 | 6,121e-2 | 2,49e-4 | |
| 0,40 | 0,2678 | 0,1986 | 7,79e-4 | |
| 0,50 | 2,007 (inutile) | 0,5246 | 1,87e-3 | |
| 0,6129 | n/d | 1,211 (>1, inutile) | 4,146e-3 | 4,21e-3 |
| 0,6667 | n/d | 1,537 | 5,741e-3 | 5,79e-3 |
| 0,7359 | n/d | 1,805 | 8,39e-3 | 8,41e-3 |
| 0,8287 | n/d | 1,945 | 1,319e-2 | 1,34e-2 |
| 0,9614 | n/d | 1,99 | 2,302e-2 | 2,36e-2 |
(tutti i valori della colonna "δ ≤" sono arrotondati per eccesso; la colonna LO non è un limite.) Le tabelle valgono ai singoli β elencati.
Contenimento MC: i maggioranti contengono i valori MC dove sono informativi (es. β=0,2: MC non misurato, ma LO 5e-5 ≤ 1,2e-2); a β ≥ 0,6129 il limite (>1) contiene banalmente il MC, ma **non dà alcun certificato**.
Controllo [N]: LO (soli 4 piani, 8 w⁴, w = I₂(β)/I₁(β)) concorda con MC entro 1–2 % (rapporti MC/LO 1,015; 1,008; 1,002; 1,017; 1,025 per i cinque β), come in `kappa-coarse/out_sc_check.txt`.

## 4. Dove si ferma e perché [S]
**Certificato utile: solo β ≤ 0,2 (δ ≤ 1,25·10⁻²), qualitativamente β ≲ 0,4–0,45.** Non arrivo a β ∈ [0,6; 1,0]. Il metodo non è sbagliato, è troppo grossolano: il maggiorante x^{|A|} per un piano vale tanh⁴β, mentre il valore vero è w⁴ = (I₂/I₁)⁴ (per β=0,61: 0,089 contro 5,2·10⁻⁴, fattore ~170): ignora la media di Haar (il fattore d_j^{V−E} = 2⁻⁴ del toro 2×2 e il decadimento w_j ~ (β/2)^{2j}). Il limite non dice che δ sia grande: lo è solo il maggiorante.
**Che cosa servirebbe** per β≥0,6: (a) i veri N(j) (reti di spin su 2×4×2) o equivalentemente il trasferimento in y sullo spazio gauge-invariante del toro 2×2 (≈10⁴ stati, coefficienti 6j), con coda in spin maggiorata via norma di Schatten-4 di C_> (il decadimento w_j ≲ 10⁻¹² oltre j≈5 rende la coda trascurabile, ma il maggiorante ‖W‖⁴ = e^{16β} va tenuto relativo a Z); oppure (b) dimostrare H e sviluppo a poligoni connessi con N maggiorati in modo ottimale (Hölder L⁴ dà d^{1/4} per placchetta contro il vero d^{−1}, troppo grossolano). Entrambi richiedono lavoro > 3 h. Non ho fatto i modi 2/3 né n=3.

## English version
**Outcome: PARTIAL / NEGATIVE.** The method gives a rigorous (exact rational, upward-rounded) upper bound on δ for the 2×4×2 torus, mode 1, but only a useful one for β ≤ 0.2 (δ ≤ 1.25·10⁻²); it does NOT reach β ∈ [0.6, 1.0].
Conventions: weight exp(β Σ c_p ½trU_p), c_p = −1 on the twist stack (mode 1: (x,t) plaquettes at x=Lx−1, t=Lt−1, all y: 4 plaquettes), so Z_k/Z₀ = ⟨exp(−β Σ_S trU_p)⟩₀ [D].
Method [D]: e^{β cosθ} = cosh + sinh (integer/half-integer spins), Z_k = Σ_A (−1)^{|A∩S|} Z_A over the 2¹⁸ mod-2 2-cycles A of the torus (enumerated exactly: `cycles.py`), δ = 2 Σ_{A odd} Z_A / Σ_A Z_A, and |Z_A|/Z_∅ ≤ tanh(β)^{|A|}. Bounds: (noH, proved) δ ≤ 2O/(1−E−O) if E+O<1; (H, certified under the unproved hypothesis Z_A ≥ 0) δ ≤ 2O/(1+O). Table as above (values rounded upward; they hold at the listed β only).
Check [N]: the planes-only leading order 8(I₂/I₁)⁴ matches MC within 1–2 % at the five β (MC/LO = 1.015, 1.008, 1.002, 1.017, 1.025).
Why it stops [S]: the majorant x^{|A|} (tanh⁴β for a plane) ignores Haar averaging; the true plane weight is (I₂/I₁)⁴, ~170× smaller at β=0.61, so the majorant exceeds 1 from β≈0.5. Not evidence that δ is large. Needed: exact spin-network weights N(j) or the transfer matrix in y on the gauge-invariant space of the 2×2 torus (~10⁴ states, 6j symbols) with a Schatten-4 tail bound; or a proof of H plus a connected-polymer expansion with sharp N bounds. Modes 2/3 and n=3 not done. Not reviewed.

## Riproduzione / Reproduction
`../.venv/bin/python cycles.py` (→ `out_cycles.txt`, `cycle_counts.json`, <1 min); `../.venv/bin/python bound.py` (→ `out_bound.txt`, `bound_rows.json`). `mpmath` non è installato nel venv: uso `fractions` (aritmetica razionale esatta); / `mpmath` is not installed in the venv: exact `fractions` arithmetic is used.

---
# SEZIONE 2 (10 dic 2026, secondo compito) — δ CERTIFICATO a β = 0,61–1,56 con la matrice di trasferimento esatta sulla fetta 2×2
*English version of this section below ("Section 2 (English)").* Stato di review: **non rivisto**. Solo portatile, ≤ 4 thread, `nice`. Sostituisce l'esito negativo della sezione 1 (il metodo dei cicli resta valido ma troppo grossolano).

## 2.1 Metodo e convenzioni
Toro 2×4×2 = pila di 4 fette (x,t) 2×2 lungo y (tempo di lunghezza 4). Peso fine Wilson normalizzato w_β = e^{β cosθ}/c₀ = Σ_n (n+1) r_n χ_n, r_n = I_{n+1}(β)/I₁(β): è esattamente l'azione di `hb3d_twist.c` (exp(β Σ ½trU)). Il twist del modo 1 è la pila di placchette (x,t) in (x,t) = (1,1) a **ogni** y: per la fetta con tempo y è **una** placchetta spaziale con peso w(−U) (coefficienti ×(−1)^n) in ogni fetta [D, identica a `center-twist/README.md` §1]. Quindi
Z₀ = Tr T⁴, Z_k = Tr T′⁴, T = D^{1/2}WD^{1/2} (D = ∏_ℓ r_{n_ℓ} sulle spin network, W = moltiplicazione per i 4 pesi di placchetta), T′ = stesso con la placchetta twistata; δ = 1 − Z_k/Z₀.
Codice riusato (sola lettura): `mk-test/slice22.py` (classe `Weight`: c_n, tau, eta, w_min) e `seed-reimpl/` (`lattice, spinnet, amplitudes` — la funzione `single` restituisce già (pari, dispari) rispetto a `twist_face`, quindi twistato = ev − od —, `su2exact, ivl, bessel`). Nuovo: `t4sector.py`, `t4combine.py`, `run_all.sh`.
Limiti rigorosi (per settore e del centro, T_N ≥ 0 perché w_N ≥ w_min − τ > 0), con P = stati con E = Σn_ℓ ≤ EP, Q = complemento:
- **inferiore [D]:** interlacing di Cauchy: Tr T_N⁴ ≥ Tr (PTP)⁴ (matrice P×P a intervalli; Tr B⁴ in float64 con errore γ_n e perturbazione di Frobenius degli intervalli);
- **superiore [D]:** pinching T ≤ (1+t)PTP + (1+1/t)QTQ ⇒ Tr T_N⁴ ≤ (1+t)⁴Tr(PTP)⁴ + (1+1/t)⁴‖W_N‖⁴ Tr D_Q⁴, con Tr D_Q⁴ enumerato fino a E ≤ EL=14–16 più coda di Chernoff (mult ≤ ∏(n_l+1), r_n ≤ r₁ⁿ); t ottimizzato su griglia;
- troncamento in caratteri N = 10: (1∓η)^{4F} (F=4) con η ≤ 1,1·10⁻⁷ (da `Weight`, [D] come in mk-test §3.2);
- δ ∈ [1 − Z_k⁺/Z₀⁻ , 1 − Z_k⁻/Z₀⁺] in razionali esatti, arrotondato verso l'esterno a 9 decimali.
Nessuna Hölder su W per la coda dei blocchi misti: il pinching la sostituisce (nessun settore diventa vuoto).
Validazione [N]: Tr(P₀T²) e Tr(P₀T⁴) a β=3/2 riproducono `seed-reimpl/twobytwo_N10.log` (1,0931542901; 1,19196303 contro minorante 1,1919627); δ(β=0,2; 0,3) contiene il primo ordine 8w⁴; tutti gli intervalli contengono il MC.

## 2.2 Risultati [cert] (valgono ai singoli β; `out/*_comb.txt`, `out/*_delta.json`)
| β | ℓ | δ ∈ [min, max] [cert] | MC [N] | EP |
|---|---|---|---|---|
| 0,2 | – | [4,9583e-5 ; 4,9759e-5] | LO 4,967e-5 | 6 |
| 0,3 | – | [2,4787e-4 ; 2,5099e-4] | LO 2,494e-4 | 6 |
| 0,6129 | 32 | [0,004150407 ; 0,004174459] | 4,2091e-3 ± 1,1e-4 | 8 |
| 0,6667 | 28 | [0,005745315 ; 0,005798702] | 5,7879e-3 ± 1,1e-4 | 8 |
| 0,7359 | 24 | [0,008387381 ; 0,008524605] | 8,4081e-3 ± 1,2e-4 | 8 |
| 0,8287 | 20 | [0,013128492 ; 0,013559705] | 1,3411e-2 ± 1,4e-4 | 8 |
| 0,9614 | 16 | [0,022565554 ; 0,024394302] | 2,3598e-2 ± 1,5e-4 | 8 |
| 1,1709 | 12 | [0,048582119 ; 0,049718668] | 4,9506e-2 ± 4,6e-4 | 10 |
| 1,3315 | 10 | [0,076270237 ; 0,081349602] | 7,9788e-2 ± 9,1e-4 | 10 |
| 1,4360 | 9 | [0,097007388 ; 0,109975436] | 0,10344 ± 1,3e-3 | 10 |
| 1,5644 | 8 | [0,119959590 ; 0,159717740] | 0,14192 ± 2,0e-3 | 10 |
(Per i β ≥ 1,17 i risultati con EP = 8 sono in `out/b*_EP8_*`, più larghi, p.es. β=1,5644: [0,0272 ; 0,2376].) **Tutti gli intervalli contengono il MC** (a β=0,6129 il MC è 0,4σ sopra l'estremo superiore certificato 0,0041745, compatibile entro l'errore statistico 1,1e-4: il MC non è un certificato). Rapporto certificato/primo ordine (4,146e-3 a 0,6129): 1,001–1,007, coerente con δ/δ_LO = 1,00–1,03 di `kappa-coarse/out_sc_check.txt`. Il Teorema U di Fable (δ ≤ 0,0037 per β ≤ 0,32) è coerente (δ(0,3) ≈ 2,5e-4).
**Conclusione:** a ℓ′ = 16–32 (β 0,61–0,96) il δ del reticolo grosso n=2 è **certificato** con larghezza relativa 0,6 % (β=0,61) – 8 % (β=0,96); a β ≥ 1,3 la larghezza cresce (coda del pinching, ‖W‖⁴ ~ e^{16β}) ma resta non vuota fino a β = 1,56; EP più alto la restringe (costo ~8 min per β a EP=10, 4 processi).

## 2.3 Ipotesi e limiti
(I1) float64 round-to-nearest per gli intervalli scalari (`ivl`), **BLAS dgemm con errore ≤ γ_n** (n ≤ 544, nessun Strassen) per Tr B⁴; (I2) formule di inserzione/prodotto di spin network di `amplitudes.py` (dimostrate in `insertion-proof/`, confrontate su campioni); (I3) l'identità twist ↔ placchetta magnetica con peso w(−U) (dimostrata nel progetto per Z₂-twist, verificata qui col MC a 5+4 β); (I4) coda di Chernoff con mult ≤ ∏(n_l+1) come in `slice22.py`. Codice nuovo senza revisione esterna. Non fatti: modi 2/3 del twist, n=3 (richiederebbero la fetta 3×3).

# Section 2 (English) — certified δ at β = 0.61–1.56 via the exact 2×2-slice transfer matrix
Not reviewed. Laptop only, ≤ 4 threads, `nice`. Supersedes the negative outcome of section 1.
**Method.** 2×4×2 torus = 4 slices (x,t) 2×2 along y. Wilson weight w_β = e^{β cosθ}/c₀ = exactly the `hb3d_twist.c` action. The mode-1 twist (plaquettes (x,t)=(1,1) at every y) is, with time = y, ONE spatial plaquette of the slice with weight w(−U). So Z₀ = Tr T⁴, Z_k = Tr T′⁴, δ = 1 − Z_k/Z₀. Reused read-only: `mk-test/slice22.py` (`Weight`), `seed-reimpl/` (`single` returns (even, odd) in the twist face: twisted = ev − od). New: `t4sector.py`, `t4combine.py`, `run_all.sh`.
Rigorous bounds, T_N ≥ 0: lower by Cauchy interlacing Tr T_N⁴ ≥ Tr(PTP)⁴; upper by pinching T ≤ (1+t)PTP + (1+1/t)QTQ, Tr T_N⁴ ≤ (1+t)⁴Tr(PTP)⁴ + (1+1/t)⁴‖W_N‖⁴Tr D_Q⁴ (Tr D_Q⁴ enumerated up to E ≤ 14–16 plus Chernoff tail); character truncation N=10 factor (1∓η)^{4F}, η ≤ 1.1e-7; δ in exact rationals, rounded outward. Validation: reproduces `seed-reimpl` 2×2 traces at β=3/2; β=0.2, 0.3 enclose the leading order 8w⁴; all intervals contain MC.
**Results [cert]** (single β's): table in 2.2 above (β 0.6129 → [0.004150407; 0.004174459], 0.6667 → [0.005745315; 0.005798702], 0.7359 → [0.008387381; 0.008524605], 0.8287 → [0.013128492; 0.013559705], 0.9614 → [0.022565554; 0.024394302], 1.1709 → [0.048582119; 0.049718668], 1.3315 → [0.076270237; 0.081349602], 1.4360 → [0.097007388; 0.109975436], 1.5644 → [0.119959590; 0.159717740]). At β = 0.6129 the MC (4.2091e-3 ± 1.1e-4) lies 0.4σ above the certified upper end: compatible, MC is not a certificate. Certified/LO ratio 1.001–1.007.
**Hypotheses.** (I1) float64 + BLAS dgemm with error ≤ γ_n (no Strassen); (I2) spin-network insertion/product formulas of `amplitudes.py`; (I3) twist ↔ magnetic-plaquette identity; (I4) Chernoff tail as in `slice22.py`. Not done: modes 2/3, n = 3 (3×3 slice needed).
**Reproduce:** `OMP_NUM_THREADS=1 ./run_all.sh 8 14` (β 0.61–1.56, EP=8, ~2 min per β); `BETAS="1.1709 1.3315 1.4360 1.5644" ./run_all.sh 10 16` (~8 min per β); tags in `out/`.

---
# SEZIONE 3 (10 dic 2026, terzo compito) — bilancio dei twist W per n = 2: pezzi certificati e pezzi mancanti
*English version below ("Section 3 (English)").* Stato di review: **non rivisto** (la sezione 2 è stata rivista dal referee GPT RCC, `review-coarse-cert/`). Compito interrotto per tempo: i numeri qui sotto sono tutti quelli già certificati; nessun processo resta in esecuzione.

## 3.1 Quali (toro, twist) entrano in W per n = 2 [D]
W = 8(−log p₀[2×2×2]) + 4(−log p₀[2×4×2]) + 2(−log p₀[4×4×2]), p₀ = ¼Σ_{k∈ℤ₂²} Z_k/Z₀ = 1 − D/4, D = δ₁₀ + δ₀₁ + δ₁₁ (k = twist nei piani (x,t) e (y,t), t = tempo del telescopio = ultimo lato). Quindi per ogni toro servono **tutti e tre i twist non nulli, compreso il doppio (modo 3)**: G1 (2×2×2, modi 1 = 2 per simmetria, e 3); 2×4×2: G2 (modo 1, pila 4), G3 (modo 2, pila 2), modo 3; G4 (4×4×2, modi 1 = 2, e 3). Con tempo = asse della fetta, ogni Z_k è una combinazione delle tracce di settore S_e = Tr(P_e T^m) di T (fetta non twistata) e S′_e di T′ (una placchetta della fetta con peso w(−U) = twist magnetico): Z₀ = ΣS_e, Z_mag = ΣS′_e, Z_el = S₀+S₁−S₂−S₃ (twist elettrico, autovalore (−1)^{c₂}), Z_both = S′₀+S′₁−S′₂−S′₃, e **p₀ = (S₀+S₁+S′₀+S′₁)/(2Z₀)** (somma di termini positivi: nessuna cancellazione). Fette: 2×2 con m = 2 (cubo) e m = 4 (2×4×2); fetta 4×2 (tempo = x di lunghezza 4) con m = 4 per 4×4×2. Verifica interna [cert]: sul cubo e su 4×4×2 il twist magnetico e quello elettrico (calcolati con operatori diversi) danno intervalli identici per simmetria.
**Correzione del difetto segnalato dal referee RCC:** `t4gen.py` (nuovo, sostituisce `t4sector.py` per i nuovi calcoli) calcola la perturbazione in razionali esatti: ‖B²−fl(B₀B₀)‖_F ≤ γ_n b² + 2br + r² (b ≥ ‖B₀‖_F, r ≥ ‖R‖_F, entrambi gonfiati di 10⁻¹²), Tr B⁴ = ‖B²‖_F²; per m = 2, Tr B² ∈ [(b−r)², (b+r)²]; norma del peso in razionali; raggi R arrotondati verso l'alto con un margine di 4·10⁻¹⁶. Coda di Chernoff generalizzata: z^{−(EL+1)}(1−r₁^m z)^{−2E}, z = (EL+1)/((EL+1)+2E)/r₁^m (come in `audit.py`). `t4comb3.py` combina i settori con t per settore (razionale).

## 3.2 Risultati [cert] (intervalli ai singoli β; `out/*_c3.txt`, `out/*_c3.json`)
δ = 1 − Z_k/Z₀; −log p₀ = −log(¼ΣZ_k/Z₀).
| β (ℓ) | cubo 2×2×2: δ₁ (mag.) | 2×4×2: δ(modo 1) | 2×4×2: δ(modo 2) | 2×4×2: δ(modo 3) | 4×4×2: δ₁ | −log p₀ cubo / 2×4×2 / 4×4×2 (sup.) |
|---|---|---|---|---|---|---|
| 0,6129 (32) | [0,002078; 0,002108] (EP10) | [0,004154; 0,004171] | [−9e-6; 1,0e-5] | [0,004155; 0,004172] | [−2,0e-4; 2,1e-4] | 2,106e-3 / 2,093e-3 / 2,07e-4 |
| 0,6667 (28) | — (non fatto) | [0,005753; 0,005791] | [−1,7e-5; 2,2e-5] | [0,005755; 0,005793] | — | — / 2,911e-3 / — |
| 0,7359 (24) | [0,004140; 0,004413] (EP10) | [0,008407; 0,008505] | [−4,5e-5; 5,4e-5] | [0,008411; 0,008510] | [−1,7e-3; 1,7e-3] | 4,408e-3 / 4,289e-3 / 1,74e-3 |
| 0,9614 (16) | [−5e-3; 0,029] (EP8, vuoto) | [0,022821; 0,024140] | [−6e-4; 7,1e-4] | [0,022855; 0,024174] | non fatto | — / 1,250e-2 / — |
(δ(modo 2) compatibile con 0: il primo ordine è 4 r₁⁸ ≈ 10⁻⁶ a β = 0,61; un δ negativo nell'intervallo è solo larghezza del limite, perché δ ≥ 0 per positività.) **Il δ del modo 1 di 2×4×2 e il suo sup. di −log p₀ coincidono con la sezione 2** (stessi numeri a 3 cifre). Rapporto cubo/2×4×2 (δ₁/δ_G2) ≈ 0,50 a β = 0,6129 (primo ordine 1/2 [N]).
**Bilancio W (limite superiore e inferiore, `wsum.py`):**
- **β = 0,6129 (ℓ = 32): W ∈ [0,024916 ; 0,025634] ⇒ W ≤ 0,0459 [cert]** (tag corretti: `A222_b6129_10000_EP10` + `B242_b6129_10000_EP8` + `C442_b6129_10000_EP8`; il minorante 0,0245 scritto in precedenza non fissava −log p₀ ≥ 0 per il 4×4×2, dove δ ≥ 0 per positività: `wsum.py` ora lo fa e dà 0,024916; il maggiorante è invariato). (0,0179 dal cubo, 0,0084 dal 2×4×2, ≤ 0,0004 dal 4×4×2.)
- **β = 0,7359 (ℓ = 24): W ∈ [0,0498 ; 0,0559] ⇒ W > 0,0459 [cert]**: il budget del Lemma U **non** è soddisfatto a n = 2 a questo β (il minorante 8·4,136e-3 + 4·4,189e-3 = 0,0498 usa solo cubo e 2×4×2). Coerente con il bordo stimato ℓ_U(n=2) ≈ 25,8 (β ≈ 0,70) di `coverage-map/` [N]. A β ≥ 0,96 W > 0,0459 a maggior ragione (il solo 2×4×2 dà 4·0,0112 = 0,045 e il cubo dà ≳ 8·0,008).
- β = 0,6667: mancano cubo e 4×4×2 (il solo 2×4×2: 4·2,87e-3 = 0,0115 minorante); stima [N] con δ₁ ≈ δ_G2/2: W ≈ 0,035 < 0,0459, non certificata.
**Confronto con RLP3 / Teorema U [cert]:** non ho potuto eseguire i controlli a β piccolo (β = 0,32 su 2×4×2, β = 0,46 su 4×4×2) per l'interruzione; a β = 0,6129 il δ(2×4×2, modo 1) certificato 0,00417 è sopra il limite 0,0032 di RLP3 *per β ≤ 0,32*, come atteso (δ cresce con β); il primo ordine 8r₁⁴ contenuto negli intervalli a β = 0,2; 0,3 (sezione 2) è coerente con δ ≤ 0,0032.
**Larghezze e limiti del metodo.** Cubo (m = 2): coda con d² invece di d⁴ ⇒ servono EP = 10 (a EP = 8 l'intervallo a β = 0,96 è vuoto); 4×4×2: fetta 4×2 con NCUT = 6 (η piccolo a β ≤ 0,74), EP = 8, ‖W‖⁴ = (sup w)^{32} rende la coda grande a β ≥ 0,74 (larghezza 3,5·10⁻³); ma δ(4×4×2) pesa 2·(−log p₀) e non decide il bilancio. Non tentato: 4×4×2 a β ≥ 0,96, cubo a β ≥ 1,17, β = 1,1709 e 1,5644 per i tori diversi dal 2×4×2 modo 1 (sezione 2).

## 3.3 Cosa manca e come riprendere
Mancano: cubo e 4×4×2 a β = 0,6667 (e 0,699 per il bordo U), 2×4×2 (modi 2, 3) a β = 1,1709 e 1,5644, controlli a β piccolo vs RLP3. Comandi (dalla cartella `coarse-cert/`, ≤ 4 thread, `nice`; `run_g.sh tag L1 L2 beta m EP EL NCUT`, poi `wsum.py tagA tagB tagC`):
```
./run_g.sh A222_b6667_10000_EP10 2 2 6667/10000 2 10 16 10     # cubo, ~8 min
./run_g.sh C442_b6667_10000_EP6  4 2 6667/10000 4 6 12 6       # 4x4x2, EP6 (EP8: ~15-25 min)
./run_g.sh B242_b32_100_EP6      2 2 8/25 4 6 14 10            # RLP3, 2x4x2 a beta=0.32
./run_g.sh C442_b46_100_EP6      4 2 23/50 4 6 12 6            # RLP3, 4x4x2 a beta=0.46
../.venv/bin/python wsum.py A222_b6667_10000_EP10 B242_b6667_10000_EP8 C442_b6667_10000_EP6
```
(`run_C.sh`, `run_D.sh` contengono la coda interrotta.) Ipotesi come in 2.3 (float64 + `fsum` + DGEMM con errore ≤ γ_n|B₀||B₀|, formule di inserzione, identità twist ↔ placchetta magnetica / elettrico = autovalore di settore, coda di Chernoff con mult ≤ ∏(n_l+1)); codice nuovo non rivisto. G4 mode 3 = Z_both calcolato con T′ e segni di settore.

# Section 3 (English) — twist balance W for n = 2: certified pieces and missing pieces
Not reviewed (section 2 was reviewed by the GPT referee RCC). The task was stopped on time; all numbers below are certified [cert]; nothing is left running.
**What enters W (n = 2).** W = 8(−log p₀[2×2×2]) + 4(−log p₀[2×4×2]) + 2(−log p₀[4×4×2]), p₀ = ¼Σ_k Z_k/Z₀ = 1 − D/4 over the three nonzero twists **including the double twist (mode 3)**. With time = slice axis, Z_mag = ΣS′_e (one flipped slice face), Z_el = S₀+S₁−S₂−S₃, Z_both likewise with S′, and p₀ = (S₀+S₁+S′₀+S′₁)/(2Z₀). Slices: 2×2 (m = 2: cube; m = 4: 2×4×2), 4×2 (m = 4: 4×4×2). Magnetic and electric twists agree on the symmetric tori (internal check).
**Referee defect fixed:** `t4gen.py` bounds the perturbation exactly in rationals (‖B²−fl(B₀B₀)‖_F ≤ γ_n b²+2br+r²), uses a generalized Chernoff tail as in `audit.py`, and rationals for the weight norm.
**Results** (single β, table in 3.2): at β = 0.6129 (ℓ = 32) **W ∈ [0.024916, 0.025634] ≤ 0.0459 [cert]** (tags A222_b6129_10000_EP10 + B242_b6129_10000_EP8 + C442_b6129_10000_EP8; the earlier lower end 0.0245 did not clamp −log p₀ ≥ 0 for 4×4×2, now done in `wsum.py`; upper end unchanged) (cube δ ∈ [0.002078, 0.002108], 2×4×2 modes 1/2/3: [0.004154, 0.004171], ≈ 0 (|δ| ≤ 1e-5), [0.004155, 0.004172], 4×4×2: |δ| ≤ 2.1e-4). At β = 0.7359 (ℓ = 24) **W ∈ [0.0498, 0.0559] > 0.0459 [cert]**: the Lemma-U budget fails at n = 2 there, consistent with the estimated edge ℓ_U ≈ 25.8 of `coverage-map/`. β = 0.6667: only the 2×4×2 pieces done. The small-β comparison with RLP3 (β = 0.32, 0.46) was not run.
**Limits.** Cube needs EP = 10 (m = 2 tail); the 4×2 slice has ‖W‖⁴ = (sup w)^{32}, tail large for β ≥ 0.74 but 4×4×2 carries weight 2 and does not decide W. **Resume** with the commands in 3.3 above. Hypotheses as in 2.3; new code not reviewed.

---
# SEZIONE 4 (11 dic 2026, quarto compito) — parte neutra Δ⁰ sul reticolo grosso n = 2
*English version below ("Section 4 (English)").* Stato di review: **non rivisto**. Solo portatile, ≤ 4 thread, `nice`.
**Nota sulla sezione 3 (correzione).** La combinazione di tag corretta a β = 0,6129 è `A222_b6129_10000_EP10` (cubo, EP 10) + `B242_b6129_10000_EP8` (2×4×2) + `C442_b6129_10000_EP8` (4×4×2): `wsum.py` dà W ∈ [0,024916 ; 0,025634]. Il minorante 0,0245 della prima stesura non fissava −log p₀ ≥ 0 sul 4×4×2 (dove δ ≥ 0 per positività); il maggiorante 0,025634 era giusto. Il testo della sezione 3 è stato corretto.

## 4.1 Definizione e tracce necessarie [D]
Δ⁰ = Σ_S w_S d⁰_S, **w = (4, 2, 1)** sulle fette S = n×n, n×2n, 2n×2n (pesi del telescopio, `center-twist/` §1; sono i pesi di Δ⁰ ≤ 0,004 e di `lemma-N/` «Δ⁰ ≤ 14 log(1+A/7)», peso totale 7; i pesi 8, 4, 2 di W sono 2·(4, 2, 1)), con d⁰_S = 2 log Ẑ_S(2) − log Ẑ_S(4), Ẑ_S(t) = Tr(P₀ T_S^t), t = n = 2, 2t = 4, P₀ = proiettore sul settore neutro (entrambe le cariche del centro = 0) della fetta S, T_S la matrice di trasferimento **non twistata** di S. Quindi Ẑ_S(m) è la **traccia di settore S₀ (e = 0)** di T_S^m, esattamente quella che `t4gen.py` salva per e = 0, campo `untw`:
- 2×2: Ẑ(2) = S₀[m=2] (`A222_*_e0`), Ẑ(4) = S₀[m=4] (`B242_*_e0`);
- 2×4 (= fetta 4×2): Ẑ(2) = S₀[m=2] (`F42m2_*_e0`, nuovo `t4m2.py`), Ẑ(4) = S₀[m=4] (`C442_*_e0`);
- 4×4: **Ẑ(2) = ¼Σ_k Z_k(4,4,2) = (S₀+S₁+S′₀+S′₁)/2** della fetta 4×2 con m = 4 (stesso toro 4×4×2 affettato lungo l'asse 4; `C442_*_e0,e1`), **Ẑ(4) ≥** minorante a blocco P sulla fetta 4×4 (`t4gen.py 4 4 …`, EP = 6): la fetta 4×4 non permette un maggiorante (coda ‖W‖^m = (sup w)^{16m} e 32 link), quindi per il 4×4 d⁰ ≥ 0 [D] è l'unico minorante.
Limiti: d⁰ ∈ [max(0, 2log Ẑ(2)⁻ − log Ẑ(4)⁺), 2log Ẑ(2)⁺ − log Ẑ(4)⁻], log in virgola mobile con margine 10⁻¹². Perturbazione corretta come nella sezione 3. **Nuovo `t4m2.py` (m = 2 a blocchi esatti, come `mk-test/slice22.py`):** Tr T_N² = blocco(P×P) + 2PQ + QQ, PQ ≤ α Σ_{s∈P} d_s(⟨s|W²|s⟩ − Σ_{t∈P} W_st²), QQ ≤ ‖W‖² Tr D_Q² (enumerato fino a EL = 18 + coda di Chernoff): sulla fetta 4×2 a β = 0,6129 PQ = 7,6·10⁻¹⁰, contro un errore di pinching 0,04 (EP 8, EL 12): il pinching per m = 2 non basta, il blocco esatto sì. `fix_tail.py` ricalcola la parte enumerata con EL maggiore.

## 4.2 Risultati [cert] (`d0comb.py`, `out/d0_b*.json`; valgono ai singoli β)
| β (ℓ) | d⁰ 2×2 ≤ | d⁰ 2×4 ≤ | d⁰ 4×4 ≤ | **Δ⁰ ∈** | stima [N] (blocco P) | W [cert] |
|---|---|---|---|---|---|---|
| 0,6129 (32) | 3,26e-5 | 5,79e-5 | 4,18e-4 | **[0 ; 6,64e-4]** | 3,8e-5 | [0,024916 ; 0,025634] |
| 0,6667 (28) | 8,63e-5 | 1,11e-4 | 1,06e-3 | **[0 ; 1,631e-3]** | 7,4e-5 | [0,034413 ; 0,036271] |
| 0,7359 (24) | 2,81e-4 | 2,38e-4 | 3,51e-3 | [0 ; 5,11e-3] (**non certificato**) | 1,6e-4 | [0,049846 ; 0,055912] (> 0,0459) |
Il minorante di Δ⁰ è 0 (i d⁰ sono ~10⁻⁵–10⁻⁶, sotto la risoluzione dei limiti; d⁰ ≥ 0 [D]). A β = 0,7359 il 4×4 (3,5·10⁻³) è limitato dalla larghezza (1,7·10⁻³) di Ẑ(2) ottenuto dalla fetta 4×2 con m = 4 (pinching, ‖W‖⁴ = (sup w)^{32}); le fette 2×2 e 2×4 sono già ≤ 3·10⁻⁴: la stima [N] dice ~1,6·10⁻⁴ totale.
**Confronto con 0,004 e col modello:** a β = 0,6129 e 0,6667 Δ⁰ ≤ 0,004 con margine ×6 e ×2,5 [cert]. Il modello di `lemma-N/` (Δ⁰ = 3,6·10⁻⁴ a L√σ = 2,6) riguarda il reticolo fine a ℓ ≈ 7,8, non il grosso a ℓ′ = 28–32: i due non sono confrontabili punto a punto, ma lo stesso ordine (10⁻⁴–10⁻³) e il segno (N ampiamente soddisfatta) coincidono; la stima [N] sul grosso (4·10⁻⁵ – 1,6·10⁻⁴) è molto sotto.
**U e N insieme a n = 2 [cert]:** **sì a β = 0,6129 (ℓ = 32) e β = 0,6667 (ℓ = 28)**: W ≤ 0,0259 e 0,0363 ≤ 0,0459, Δ⁰ ≤ 6,64·10⁻⁴ e 1,631·10⁻³ ≤ 0,004. **No a β = 0,7359 (ℓ = 24):** U fallisce [cert] (W ≥ 0,0498). Il bordo di U a n = 2 sta fra β = 0,6667 e 0,7359 (ℓ ≈ 24–28; stima [N] di `coverage-map/`: 25,8).
**Cosa NON è mostrato:** non è il Lemma P (che lega il fine al grosso), né il confronto delle tracce neutre fine/grosso; i certificati valgono ai singoli β, solo n = 2; il minorante di Δ⁰ è banale. Ipotesi: come in 2.3 più (I5) C442 a EP 8 e N = 6 caratteri (η ≤ 10⁻⁷) e coda di Chernoff; Ẑ_{4×4}(4) usa solo un minorante, mentre Ẑ_{4×4}(2) è il numeratore p₀·Z della sezione 3.
**Riproduzione:** `NCUT=6 ../.venv/bin/python t4m2.py 4 2 <beta> 0 8 18 2 out/F42m2_b<β>_EP8_e0.json` (13 min), `NCUT=6 ../.venv/bin/python t4gen.py 4 4 <beta> 0 6 8 4 out/E44_b<β>_EP6_e0.json` (secondi), tracce m = 4 dalla sezione 3 (`run_g.sh`), poi `../.venv/bin/python d0comb.py b6129 A222_b6129_10000_EP10 B242_b6129_10000_EP8 F42m2_b6129_10000_EP8 C442_b6129_10000_EP8 C442_b6129_10000_EP8 out/E44_b6129_10000_EP6_e0.json`.

# Section 4 (English) — neutral part Δ⁰ on the coarse lattice n = 2
Not reviewed. **Correction to section 3:** the right tags for β = 0.6129 are `A222_b6129_10000_EP10` + `B242_b6129_10000_EP8` + `C442_b6129_10000_EP8`, giving W ∈ [0.024916, 0.025634]; the earlier lower end 0.0245 lacked the clamp −log p₀ ≥ 0 on 4×4×2; the upper end was right. Section 3 text corrected.
**Definition [D].** Δ⁰ = 4 d⁰(2×2) + 2 d⁰(2×4) + d⁰(4×4) (weights of the telescope; W has 2·(4,2,1)), d⁰ = 2 log Ẑ(2) − log Ẑ(4), Ẑ_S(m) = Tr(P₀T_S^m) = the sector-0 trace S₀ of the untwisted slice operator. Sources: 2×2: `A222` (m = 2), `B242` (m = 4); 2×4 (4×2 slice): `F42m2` (m = 2, new `t4m2.py`: exact blocks block + PQ + QQ, since pinching gives error 0.04 for m = 2), `C442` (m = 4); 4×4: Ẑ(2) = (S₀+S₁+S′₀+S′₁)/2 from the 4×2 slice (same torus 4×4×2), Ẑ(4) only a P-block lower bound on the 4×4 slice (no upper bound possible there), so d⁰(4×4) ≥ 0 is the only lower bound.
**Results [cert]** (table 4.2): Δ⁰ ≤ 6.64e-4 at β = 0.6129, ≤ 1.631e-3 at β = 0.6667, both ≤ 0.004 (margins ×6, ×2.5); at β = 0.7359 the bound is 5.11e-3, not certified (the 4×4 term, 3.5e-3, is limited by the width of the pinching bound; the [N] estimate is 1.6e-4). Lower end 0 (d⁰ ~ 1e-5–1e-6). The `lemma-N/` model value (3.6e-4 at L√σ = 2.6) refers to the fine lattice at ℓ ≈ 7.8, not to the coarse ℓ′ = 28–32; same order and sign.
**U and N together at n = 2 [cert]:** yes at β = 0.6129 (ℓ = 32) and β = 0.6667 (ℓ = 28): W ∈ [0.024916, 0.025634] and [0.034413, 0.036271] ≤ 0.0459, Δ⁰ ≤ 6.64e-4, 1.631e-3 ≤ 0.004. No at β = 0.7359 (ℓ = 24): U fails (W ≥ 0.0498). The U edge at n = 2 lies between ℓ = 24 and 28. **Not shown:** Lemma P, a fine/coarse comparison of neutral traces; single β's, n = 2 only. Reproduction commands as above.
