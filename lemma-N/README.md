# LN — Il Lemma N: la parte neutra Δ⁰ del nucleo

> **Nota del referee (RLNN, GPT, 10 dic): corretto con correzioni** (`review-lemma-N/`, script rieseguito dal coordinatore: output identico). Confermati [D]: riformulazione Rényi-2 (con costanti precisate: Δ⁰ ≤ 14 log(1 + A/7)), controesempio gaussiano (Δ_φ = 0,1169 a mL = 6, n = 6), N ⇐ U in 2D (Turán, coefficienti positivi per Vandermonde). Modello [S]: Δ⁰ = 3,606·10⁻⁴, margine ×11 (3,608·10⁻⁴ con due modi diagonali); la soglia 0,756 m₀⁺⁺ vale per riscalamento congiunto delle masse. Dati MC: risoluzioni 4,2 / 5,6 / 17,4 volte la soglia (ℓ = 9, 8, 7): non decidono N. Un gap sul reticolo grosso **non basta**: serve anche un confronto fine/grosso delle tracce neutre (analogo del Lemma P per il settore neutro), aperto.

> **Referee note (RLNN, GPT, 10 Dec): correct with corrections** (`review-lemma-N/`, script rerun by the coordinator: identical output). Spectral reformulation, Gaussian counterexample and 2D implication confirmed [D]; string model margin ×11 confirmed [S]; MC data do not decide N. A coarse-lattice gap is not enough: a fine/coarse comparison of neutral traces (a neutral analogue of Lemma P) is needed and open.

*English version below: [English version](#english-version)*

Claude Opus 5.5, 10 dic 2026. **Non rivisto.** Etichette: **[D]** dimostrato qui (o nel filone indicato); **[C]** congettura / aperto;
**[N]** numerico (double o Monte Carlo, 1σ); **[S]** stima / modello; **[K]** letteratura («a memoria» = non riaperta in questa sessione).
Nessun calcolo nuovo sul workstation, nessun Monte Carlo nuovo: solo rianalisi di dati esistenti e modelli.
File: `neutral_model.py` → `out_neutral_model.txt` (domande 1, 2, 4); `delta0_estimate.py` → `out_delta0_estimate.txt` (domanda 3). Entrambi < 10 s:
`.venv/bin/python lemma-N/neutral_model.py > lemma-N/out_neutral_model.txt` (idem per `delta0_estimate.py`).

## 0. In breve
1. **Che cos'è [D].** d⁰_S(t) = 2 log Ẑ_S0 (`t`, non pubblico) − log Ẑ_S0 (`2t`, non pubblico) è l'entropia di Rényi-2 dello stato di Gibbs del trasferimento ristretto al settore
   neutro. Con a⁰_S(t) = Σ_{stati neutri eccitati} e^{−t(E−E_vuoto)}: **log(1 + 2a/(1+a²)) ≤ d⁰ ≤ 2 log(1+a)**. Quindi **N ⇔ Σ_S w_S a⁰_S(n) ≲ 0,002**:
   il settore neutro, a rapporto d'aspetto 1, è dominato dal vuoto al livello 2·10⁻³.
2. **Modello [S].** Alla soglia L√σ = 2,6: Δ⁰ = 3,6·10⁻⁴ (glueball 2,4·10⁻⁴, coppie di toreleoni 1,2·10⁻⁴): margine ×11 su 0,004. Nel modello N vale
   già da L√σ = 2,26 (ℓ ≈ 6,75), molto prima di U (2,65). Basta un gap neutro ≥ 0,76 m₀⁺⁺ (m·L ≳ 9,3).
3. **N non segue da U [D, controesempio].** SU(2) × scalare gaussiano disaccoppiato di massa m: stessi twist (U identico), Δ⁰ aumentato di
   Δ_φ(mL) (0,12 a mL = 6). Nessuna riduzione che usi solo positività di riflessione, Fourier sul centro e Schwarz fra tempi può dare N.
   In 2D invece N ⇐ U esattamente (disuguaglianza di Turán, u₁ ≤ u_{1/2}²) [D]; in 3D «il primo neutro pesa almeno due flussi» è falso da L√σ = 2,57 [S].
4. **Dati [N + S].** n = 6: Δ⁰ = −0,002 ± 0,017 (ℓ = 9), −0,004 ± 0,022 (ℓ = 8), +0,008 ± 0,070 (ℓ = 7): compatibili con 0 e col modello, ma la
   risoluzione è 4–6 volte la soglia. **I dati non decidono N.** Errore dominato da Δ (integrazione termodinamica), non dai twist.
5. **Verdetto.** Dimostrabile oggi: la riformulazione spettrale, la monotonia nel tempo, la riduzione a U in 2D, l'indipendenza in generale.
   N è un **gap di massa in volume finito (settore neutro, scatola L√σ ≈ 2,3–2,6), uniforme nel passo** [C]: aperto quanto la parte (H-glue) del Lemma C.

## 1. Che cosa è Δ⁰
**Esatto [D].** Notazione di `center-twist/` §1. P₀ = ¼Σ_k Ω^k commuta con T_S > 0, quindi Ẑ0 (`t`, non pubblico) = Tr(P₀T^t) = Σ_j e^{−tE⁰_j}. Con w_j ∝ e^{−tE⁰_j},
d⁰(t) = −log Σ_j p_j² (Rényi-2). Siccome Σe^{−2tE} ≤ (Σe^{−tE})², vale la doppia disuguaglianza del §0.1 (a = a⁰(t), b = a⁰(2t) ∈ [0, a²]).
**Stati del settore neutro** (fetta periodica, nessun twist magnetico): vuoto (unico, Perron–Frobenius, invariante per il centro); glueball
0⁺⁺, 0⁺⁺*, 2^± con impulsi 2πk/L; **stati a più toreleoni con flusso totale nullo in ℤ₂²**: due toreleoni dello stesso flusso (x+x, y+y,
diag+diag) con impulsi qualsiasi, la terna x+y+diag; coppie di glueball (trascurabili). **Stati di parete** (tunnelling fra vuoti del centro)
contano solo in volume piccolo, L√σ ≲ 1 (L < 1/T_c, T_c ≈ 1,1√σ [K, a memoria]), dove però fallisce già U [S].
**Modello di stringa (`fixed-box/` §8) con il settore neutro completo [S]** (`out_neutral_model.txt` (1)):

| L√σ (ℓ) | 2,4 (7,2) | 2,5 (7,5) | 2,6 (7,8) | 2,65 (7,9) | 3,0 (9,0) |
|---|---|---|---|---|---|
| Δ⁰ glueball | 5,7e-4 | 3,7e-4 | 2,4e-4 | 1,9e-4 | 4,1e-5 |
| Δ⁰ più toreleoni | 8,4e-4 | 3,3e-4 | 1,2e-4 | 7,3e-5 | 1,6e-6 |
| Δ⁰ totale | 1,41e-3 | 7,0e-4 | 3,6e-4 | 2,7e-4 | 4,3e-5 |

Δ⁰ = 0,004 a L√σ = 2,26 (ℓ = 6,75); 0,001 a 2,45. Lo 0⁺⁺* cambia Δ⁰ dello 0,4 %. La parte a più toreleoni è ≈ 1,5·Σ_S w_S Σ_e a_e² (quadratica nei
pesi di flusso, cioè in U); domina sotto L√σ = 2,5. Massa neutra minima per Δ⁰ = 0,004: 0,756 m₀ a L√σ = 2,6, 0,65 m₀ a 3,0 (sempre m·L ≈ 9,25).
**Alla soglia del nucleo la soglia 0,004 è comoda nel modello (×11)**; la sensibilità è alla massa dei glueball, non alla tensione.

## 2. N è indipendente da U?
**Fatti rigorosi [D].** (i) **Monotonia nel tempo:** d/dt[2 log Z(t) − log Z(2t)] = −2(⟨E⟩_t − ⟨E⟩_{2t}) ≤ 0 (⟨E⟩_t non crescente), per d e d⁰;
d⁰(t) → 0 per t → ∞. N riguarda solo il rapporto d'aspetto t = L. (ii) Z_k > 0 per SU(2) ⇒ Ẑe (`t`, non pubblico) ≤ Ẑ0 (`t`, non pubblico): il neutro domina ogni settore di
flusso (verso sbagliato). (iii) Δ⁰ = Δ − T è un'identità: (Δ, twist) non danno altro.
**Controesempio [D; valori N].** Teoria prodotto SU(2) × φ (scalare gaussiano libero di massa m, disaccoppiato): misura RP, centro che agisce
solo su SU(2), quindi Z_k/Z₀ identici (U invariato) e **Δ⁰_tot = Δ⁰_YM + Δ_φ**, Δ_φ = 8 log Z_n − log Z_{2n} ≥ 0. Δ_φ(n = 6) = 0,52; 0,12; 0,029;
0,0081; 0,0025 per mL = 4, 6, 8, 10, 12. Ogni dimostrazione di N deve usare la dinamica di Yang–Mills puro (assenza di particelle neutre leggere).
Analogo interagente: Georgi–Glashow 3D (Higgs aggiunto, centro intatto, confinante, fotone con m_γ ≪ √σ) [K, a memoria: Polyakov 1977];
il fotone libero U(1) (Δ⁰ = 0,93, `nucleus-twist/`) è il caso m = 0.
**«Il primo neutro pesa almeno due flussi».** *2D, reticolo [D].* u_j = I_{2j+1}(β)/I₁(β); la disuguaglianza di Turán I₂² ≥ I₁I₃ [K, a memoria;
controllata numericamente per β ∈ [0,01, 200], massimo di u₁/u_{1/2}² = 0,995] e la log-concavità in j danno u_j ≤ u_{1/2}^{2j}. Su una fetta
di lunghezza L e tempo t: a⁰ = Σ_{j intero ≥ 1} u_j^{Lt} ≤ q²/(1−q²), q = u_{1/2}^{Lt} ≤ peso del flusso, quindi **d⁰ ≤ 2q²/(1−q²)**: N ⇐ U,
quadraticamente. L'esponente log u₁/log u_{1/2} va da 2 (forte accoppiamento) a 8/3 (Casimir, continuo). *3D [S].* Falso: nel modello
E⁰₁ = min(m₀, 2E_flusso) e m₀ < 2E_flusso per L√σ > 2,572 (alla soglia 4,72 contro 4,78: marginale). A forte accoppiamento [S, a memoria]
E_glue ≈ 4|log u|, E_flusso ≈ n|log u|: log Δ⁰ ~ −m n, log U ~ −σ̂ n², **nessuna legge di potenza Δ⁰ ≤ C·U^θ**.
**La riduzione più forte [D + C].** N ⇔ Σ w_S a⁰_S(n) ≲ 0,002 (§1). a⁰ = (parte a più flussi, ≈ quadratica in U [S; nessuna decomposizione
rigorosa del settore neutro in prodotti di stati di flusso, C]) + (parte glueball = **gap neutro in volume finito con conteggio degli stati**,
Lemma C₀: d⁰ ≤ 2 log(1 + e^{−(t−τ)E⁰₁} n⁰(τ))). La seconda è genuinamente diversa da U [C, confermato dal controesempio].

## 3. Prima stima numerica di Δ⁰ in SU(2) 3D (`out_delta0_estimate.txt`)
**Metodo.** Δ⁰ = Δ − T. Δ(6;β) ai β dei twist (fuori griglia): integrale quadratico di g = 24n³(p_n − p_2n) con i pannelli di `delta-map/analyze.py`
(riproduce la tabella ai nodi), da β₀ = 0 e da β₀ = 2 con Δ(6;2) := 0 [S: termini di taglia finita ~ u^{4n}, u(2) = 0,43; test nullo ∫₀² g = −0,007 ± 0,017].
**T non è misurato**: c'è solo δ₁₀ su (6,12,6) (G2). Il pezzo G2 di T (2δ_G2) è dato; il resto (fetta n×n, 2n×2n, R(2t)) viene dal modello calibrato
su δ_G2 (L√σ efficace 3,13; 2,68; 2,34, contro 3,09; 2,72; 2,36 dalla scala), con **errore sistematico 50 %** su quella parte.

| β (ℓ_m) | δ_G2 [N] | T [N+S] | Δ (β₀ = 2) [N] | **Δ⁰ [N+S]** | 95 % unilat. | modello Δ⁰ |
|---|---|---|---|---|---|---|
| 3,3579 (9) | 4,7e-4 ± 2,7e-4 | 0,0029 ± 0,0019 | +0,0005 ± 0,0166 | **−0,002 ± 0,017** | ≤ 0,025 | 2e-5 |
| 3,7032 (8) | 5,73e-3 ± 2,7e-4 | 0,037 ± 0,013 | +0,033 ± 0,018 | **−0,004 ± 0,022** | ≤ 0,033 | 1,7e-4 |
| 4,1442 (7) | 2,75e-2 ± 2,8e-4 | 0,19 ± 0,07 | +0,196 ± 0,021 | **+0,008 ± 0,070** | ≤ 0,12 | 7,5e-4 |

(Da β₀ = 0 gli errori crescono a 0,024–0,027.) **Lettura.** Compatibile con Δ⁰ ≈ 0 e col modello; la soglia 0,004 è sotto la risoluzione di
un fattore 4–6: **né comoda né al limite secondo i dati; comoda nel modello.** A n = 4 (T tutto dal modello) Δ − T = 0,008 ± 0,005 (ℓ = 9) e
0,022 ± 0,013 (ℓ = 8): non significativo, e più probabilmente un T sottostimato sul reticolo grosso (dati/modello 1,1–1,6 a n = 4) che un vero Δ⁰.
**Misure che servono.** (a) Twist G1 = 6³ (modi 1 e 3) e G4 agli stessi β: i punti 6³ esistono già ma sono saltati per la griglia in λ non uniforme;
basta una rianalisi con quadratura su nodi non uniformi (dati grezzi solo sul workstation). (b) Twist a n = 4 (G1, G2, G4, σ ≈ 3·10⁻⁴, poche ore-core) e
Δ(4;β) con σ ≈ 10⁻³ da β₀ = 2 (oggi 0,005–0,015: statistica ×20–100 sui nodi β ∈ [2; 3], reticoli 4³ e 8³, economico) [S]. (c) Misura diretta di d_S
(Rényi-2 «a incollamento»: λ sulle ≈ 4n² placchette temporali di due tagli, come `hb3d_twist.c`): errore di superficie, non di volume;
ordine 10²–10³ ore-core per punto a σ = 10⁻³ [S, da K ≈ 0,75β²]. (d) Spettroscopia del settore neutro (0⁺⁺ e coppie di Polyakov su n×n×T,
la coda dei flussi in pausa): dà E⁰₁ e il conteggio per il Lemma C₀, la via più economica verso un numero affidabile.

## 4. Lemma N e Lemma P
Serve un analogo **P⁰** se N va propagato dal seme: Δ⁰(2n;2β) ≤ C·Δ⁰(n;β)^κ, meglio formulato sui pesi a⁰_S (moltiplicativi). **Più facile** in un
senso: margine ×11 alla soglia (basta m_eff ≥ 0,76 m₀, cioè κ ≈ 0,75 nell'esponente lineare mL), artefatti di reticolo piccoli sui glueball [K, a memoria];
in 2D il verso è quello buono (esponente da 2 a 8/3: il reticolo fine ha meno peso neutro a parità di flusso) [N]. **Più difficile** nella struttura:
Δ⁰ non è il Δ di un'unica funzione RP (proiezioni diverse per direzione), non c'è raddoppio esatto, e non c'è un banco esatto con settore neutro
indipendente (in 2D N è automatico, U(1) fallisce). Ricavare P⁰ da P su Δ e U è numericamente inutile (Δ⁰/Δ ≈ 0,7 % alla soglia).

## 5. Verdetto
**Dimostrato:** la caratterizzazione spettrale di N (Rényi-2, a⁰ ≲ 0,002), la monotonia nel tempo, Ẑ[e] ≤ Ẑ[0], N ⇐ U in 2D (Turán), e che in generale
N non segue da U (controesempio prodotto). **Equivalente a problemi noti:** il pezzo glueball di N è un gap di massa in volume fisico finito,
uniforme nel passo, con controllo del numero di stati: la parte (H-glue)+(H-conta) del Lemma C, aperta (nessuna costruzione del limite continuo
di YM₃ su un toro con gap) [K, a memoria]. **Numeri:** modello comodo (×11), dati non risolutivi (σ ≈ 0,017). **Passo successivo:** rianalisi di G1 a
n = 6 e spettroscopia neutra (d), poi twist + Δ ad alta statistica a n = 4 (b).

---

## English version

# LN — Lemma N: the neutral part Δ⁰ of the core

Claude Opus 5.5, 10 Dec 2026. **Not reviewed.** Labels: **[D]** proved here (or in the indicated thread); **[C]** conjecture / open; **[N]** numerical
(double or Monte Carlo, 1σ); **[S]** estimate / model; **[K]** literature («from memory» = not reopened in this session). No new workstation runs, no new
Monte Carlo: only reanalysis of existing data and models. Files: `neutral_model.py` → `out_neutral_model.txt` (questions 1, 2, 4);
`delta0_estimate.py` → `out_delta0_estimate.txt` (question 3). Both < 10 s: `.venv/bin/python lemma-N/neutral_model.py > lemma-N/out_neutral_model.txt`.

## 0. In brief
1. **What it is [D].** d⁰_S(t) = 2 log Ẑ_S0 (`t`, non pubblico) − log Ẑ_S0 (`2t`, non pubblico) is the Rényi-2 entropy of the Gibbs state of the transfer matrix restricted to the
   neutral sector. With a⁰_S(t) = Σ_{excited neutral states} e^{−t(E−E_vac)}: **log(1 + 2a/(1+a²)) ≤ d⁰ ≤ 2 log(1+a)**. Hence **N ⇔ Σ_S w_S a⁰_S(n) ≲ 0.002**:
   at aspect ratio 1 the neutral sector is vacuum-dominated at the 2·10⁻³ level.
2. **Model [S].** At the threshold L√σ = 2.6: Δ⁰ = 3.6·10⁻⁴ (glueballs 2.4·10⁻⁴, torelon pairs 1.2·10⁻⁴): margin ×11 on 0.004. In the model N already
   holds from L√σ = 2.26 (ℓ ≈ 6.75), well before U (2.65). A neutral gap ≥ 0.76 m₀⁺⁺ (m·L ≳ 9.3) suffices.
3. **N does not follow from U [D, counterexample].** SU(2) × decoupled Gaussian scalar of mass m: same twists (U identical), Δ⁰ increased by
   Δ_φ(mL) (0.12 at mL = 6). No reduction using only reflection positivity, centre Fourier analysis and Schwarz between times can give N.
   In 2D instead N ⇐ U exactly (Turán inequality, u₁ ≤ u_{1/2}²) [D]; in 3D «the first neutral state weighs at least two fluxes» is false from L√σ = 2.57 [S].
4. **Data [N + S].** n = 6: Δ⁰ = −0.002 ± 0.017 (ℓ = 9), −0.004 ± 0.022 (ℓ = 8), +0.008 ± 0.070 (ℓ = 7): compatible with 0 and with the model, but the
   resolution is 4–6 times the threshold. **The data do not decide N.** The error is dominated by Δ (thermodynamic integration), not by the twists.
5. **Verdict.** Provable today: the spectral reformulation, monotonicity in time, the reduction to U in 2D, independence in general. N is a
   **finite-volume mass gap (neutral sector, box L√σ ≈ 2.3–2.6), uniform in the lattice spacing** [C]: as open as the (H-glue) part of Lemma C.

## 1. What Δ⁰ is
**Exact [D].** Notation of `center-twist/` §1. P₀ = ¼Σ_k Ω^k commutes with T_S > 0, so Ẑ0 (`t`, non pubblico) = Tr(P₀T^t) = Σ_j e^{−tE⁰_j}. With w_j ∝ e^{−tE⁰_j},
d⁰(t) = −log Σ_j p_j² (Rényi-2). Since Σe^{−2tE} ≤ (Σe^{−tE})², the two-sided bound of §0.1 holds (a = a⁰(t), b = a⁰(2t) ∈ [0, a²]).
**States of the neutral sector** (periodic slice, no magnetic twist): the vacuum (unique, Perron–Frobenius, centre invariant); glueballs 0⁺⁺, 0⁺⁺*,
2^± with momenta 2πk/L; **multi-torelon states with zero total ℤ₂² flux**: two torelons of the same flux (x+x, y+y, diag+diag) with arbitrary momenta,
the triple x+y+diag; glueball pairs (negligible). **Wall states** (tunnelling between centre vacua) matter only in small volume, L√σ ≲ 1
(L < 1/T_c, T_c ≈ 1.1√σ [K, from memory]), where U already fails [S].
**String model (`fixed-box/` §8) with the complete neutral sector [S]** (`out_neutral_model.txt` (1)):

| L√σ (ℓ) | 2.4 (7.2) | 2.5 (7.5) | 2.6 (7.8) | 2.65 (7.9) | 3.0 (9.0) |
|---|---|---|---|---|---|
| Δ⁰ glueballs | 5.7e-4 | 3.7e-4 | 2.4e-4 | 1.9e-4 | 4.1e-5 |
| Δ⁰ multi-torelon | 8.4e-4 | 3.3e-4 | 1.2e-4 | 7.3e-5 | 1.6e-6 |
| Δ⁰ total | 1.41e-3 | 7.0e-4 | 3.6e-4 | 2.7e-4 | 4.3e-5 |

Δ⁰ = 0.004 at L√σ = 2.26 (ℓ = 6.75); 0.001 at 2.45. The 0⁺⁺* changes Δ⁰ by 0.4 %. The multi-torelon part is ≈ 1.5·Σ_S w_S Σ_e a_e² (quadratic in the
flux weights, i.e. in U); it dominates below L√σ = 2.5. Minimal neutral mass for Δ⁰ = 0.004: 0.756 m₀ at L√σ = 2.6, 0.65 m₀ at 3.0 (always m·L ≈ 9.25).
**At the core threshold the 0.004 bound is comfortable in the model (×11)**; the sensitivity is to the glueball masses, not to the tension.

## 2. Is N independent of U?
**Rigorous facts [D].** (i) **Monotonicity in time:** d/dt[2 log Z(t) − log Z(2t)] = −2(⟨E⟩_t − ⟨E⟩_{2t}) ≤ 0 (⟨E⟩_t non-increasing), for d and d⁰;
d⁰(t) → 0 as t → ∞. N only concerns aspect ratio t = L. (ii) Z_k > 0 for SU(2) ⇒ Ẑe (`t`, non pubblico) ≤ Ẑ0 (`t`, non pubblico): the neutral sector dominates every flux sector
(wrong direction). (iii) Δ⁰ = Δ − T is an identity: (Δ, twists) give nothing more.
**Counterexample [D; values N].** Product theory SU(2) × φ (free Gaussian scalar of mass m, decoupled): RP measure, centre acting only on SU(2), so
Z_k/Z₀ unchanged (U unchanged) and **Δ⁰_tot = Δ⁰_YM + Δ_φ**, Δ_φ = 8 log Z_n − log Z_{2n} ≥ 0. Δ_φ(n = 6) = 0.52; 0.12; 0.029; 0.0081; 0.0025 for
mL = 4, 6, 8, 10, 12. Any proof of N must use the dynamics of pure Yang–Mills (absence of light neutral particles). Interacting analogue: 3D
Georgi–Glashow (adjoint Higgs, centre intact, confining, photon with m_γ ≪ √σ) [K, from memory: Polyakov 1977]; the free U(1) photon
(Δ⁰ = 0.93, `nucleus-twist/`) is the case m = 0.
**«The first neutral state weighs at least two fluxes».** *2D lattice [D].* u_j = I_{2j+1}(β)/I₁(β); Turán's inequality I₂² ≥ I₁I₃ [K, from memory;
checked numerically for β ∈ [0.01, 200], max u₁/u_{1/2}² = 0.995] and log-concavity in j give u_j ≤ u_{1/2}^{2j}. On a slice of length L and time t:
a⁰ = Σ_{integer j ≥ 1} u_j^{Lt} ≤ q²/(1−q²), q = u_{1/2}^{Lt} ≤ flux weight, hence **d⁰ ≤ 2q²/(1−q²)**: N ⇐ U, quadratically. The exponent
log u₁/log u_{1/2} goes from 2 (strong coupling) to 8/3 (Casimir, continuum). *3D [S].* False: in the model E⁰₁ = min(m₀, 2E_flux) and m₀ < 2E_flux for
L√σ > 2.572 (at threshold 4.72 vs 4.78: marginal). At strong coupling [S, from memory] E_glue ≈ 4|log u|, E_flux ≈ n|log u|: log Δ⁰ ~ −m n,
log U ~ −σ̂ n², **no power law Δ⁰ ≤ C·U^θ**.
**The strongest reduction [D + C].** N ⇔ Σ w_S a⁰_S(n) ≲ 0.002 (§1). a⁰ = (multi-flux part, ≈ quadratic in U [S; no rigorous decomposition of the
neutral sector into products of flux states, C]) + (glueball part = **finite-volume neutral gap with a state count**, Lemma C₀:
d⁰ ≤ 2 log(1 + e^{−(t−τ)E⁰₁} n⁰(τ))). The second is genuinely different from U [C, confirmed by the counterexample].

## 3. First numerical estimate of Δ⁰ in 3D SU(2) (`out_delta0_estimate.txt`)
**Method.** Δ⁰ = Δ − T. Δ(6;β) at the twist β (off-grid): quadratic integral of g = 24n³(p_n − p_2n) with the panels of `delta-map/analyze.py`
(reproduces the table at the nodes), from β₀ = 0 and from β₀ = 2 with Δ(6;2) := 0 [S: finite-size terms ~ u^{4n}, u(2) = 0.43; null test ∫₀² g = −0.007 ± 0.017].
**T is not measured**: only δ₁₀ on (6,12,6) (G2) exists. The G2 piece of T (2δ_G2) is data; the rest (n×n and 2n×2n slices, R(2t)) comes from the model
calibrated on δ_G2 (effective L√σ 3.13, 2.68, 2.34 vs 3.09, 2.72, 2.36 from the scale), with a **50 % systematic error** on that part.

| β (ℓ_m) | δ_G2 [N] | T [N+S] | Δ (β₀ = 2) [N] | **Δ⁰ [N+S]** | 95 % one-sided | model Δ⁰ |
|---|---|---|---|---|---|---|
| 3.3579 (9) | 4.7e-4 ± 2.7e-4 | 0.0029 ± 0.0019 | +0.0005 ± 0.0166 | **−0.002 ± 0.017** | ≤ 0.025 | 2e-5 |
| 3.7032 (8) | 5.73e-3 ± 2.7e-4 | 0.037 ± 0.013 | +0.033 ± 0.018 | **−0.004 ± 0.022** | ≤ 0.033 | 1.7e-4 |
| 4.1442 (7) | 2.75e-2 ± 2.8e-4 | 0.19 ± 0.07 | +0.196 ± 0.021 | **+0.008 ± 0.070** | ≤ 0.12 | 7.5e-4 |

(From β₀ = 0 the errors grow to 0.024–0.027.) **Reading.** Compatible with Δ⁰ ≈ 0 and with the model; the 0.004 threshold is below the resolution by a
factor 4–6: **neither comfortable nor marginal according to the data; comfortable in the model.** At n = 4 (T entirely from the model) Δ − T = 0.008 ± 0.005
(ℓ = 9) and 0.022 ± 0.013 (ℓ = 8): not significant, and more likely an underestimated T on the coarse lattice (data/model 1.1–1.6 at n = 4) than a real Δ⁰.
**Measurements needed.** (a) Twists G1 = 6³ (modes 1 and 3) and G4 at the same β: the 6³ points already exist but were skipped because of the non-uniform
λ grid; a reanalysis with a non-uniform-node quadrature suffices (raw data only on the workstation). (b) Twists at n = 4 (G1, G2, G4, σ ≈ 3·10⁻⁴, a few core-hours)
and Δ(4;β) with σ ≈ 10⁻³ from β₀ = 2 (today 0.005–0.015: statistics ×20–100 on the nodes β ∈ [2, 3], lattices 4³ and 8³, cheap) [S]. (c) Direct measurement of
d_S («gluing» Rényi-2: λ on the ≈ 4n² temporal plaquettes of two cuts, as in `hb3d_twist.c`): surface rather than volume error; order 10²–10³ core-hours
per point at σ = 10⁻³ [S, from K ≈ 0.75β²]. (d) Spectroscopy of the neutral sector (0⁺⁺ and Polyakov pairs on n×n×T, the paused flux queue): gives E⁰₁ and
the count for Lemma C₀, the cheapest route to a reliable number.

## 4. Lemma N and Lemma P
An analogue **P⁰** is needed if N is to be propagated from the seed: Δ⁰(2n;2β) ≤ C·Δ⁰(n;β)^κ, better formulated on the weights a⁰_S (multiplicative).
**Easier** in one sense: margin ×11 at threshold (m_eff ≥ 0.76 m₀ suffices, i.e. κ ≈ 0.75 in the linear exponent mL), small lattice artefacts on glueballs
[K, from memory]; in 2D the direction is the good one (exponent from 2 to 8/3: the fine lattice has less neutral weight at equal flux) [N]. **Harder** in
structure: Δ⁰ is not the Δ of a single RP functional (different projections per direction), there is no exact doubling, and there is no exact benchmark
with an independent neutral sector (in 2D N is automatic, U(1) fails). Deriving P⁰ from P on Δ and U is numerically useless (Δ⁰/Δ ≈ 0.7 % at threshold).

## 5. Verdict
**Proved:** the spectral characterisation of N (Rényi-2, a⁰ ≲ 0.002), monotonicity in time, Ẑ[e] ≤ Ẑ[0], N ⇐ U in 2D (Turán), and that in general N does
not follow from U (product counterexample). **Equivalent to known problems:** the glueball piece of N is a mass gap in finite physical volume, uniform in
the lattice spacing, with control of the number of states: the (H-glue)+(H-count) part of Lemma C, open (no construction of the continuum limit of YM₃ on a
torus with a gap) [K, from memory]. **Numbers:** model comfortable (×11), data inconclusive (σ ≈ 0.017). **Next step:** reanalysis of G1 at n = 6 and neutral
spectroscopy (d), then high-statistics twists + Δ at n = 4 (b).
