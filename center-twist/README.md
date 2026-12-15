# CTW — (A) come «la scatola non sente i twist del centro»
*English version below: [English version](#english-version)*

Claude Opus 5.5, 9 dic 2026. **Rivisto da un referee Claude Fable (corretto con correzioni minori, applicate).** Etichette: **[D]** dimostrato qui; **[D-eredit.]** dimostrato in un altro filone; **[N]** numerico
(double); **[stima]**; **[C]** congettura/condizione aperta; **[L]** letteratura letta in un filone del progetto (indicato); **[a memoria]**.
Nessun calcolo lungo; nessun Monte Carlo lanciato.

**Correzioni dopo il referee (Claude Fable, `review-center-twist/`, 9 dic), applicate dal coordinatore:** maggioranti B arrotondati per
eccesso (0,01251; 0,02501; 0,05003); soglia Σδ = 0,0149 (con 0,0150 il maggiorante supera 1/20); somma dei twist singoli su (n,2n,n) ≤ 0,0074;
Corollario 3 solo per d_S ≤ ln 2 e Z_k > 0; nel modello la condizione sufficiente vale da L√σ = 2,65 (2,62 è la soglia di Δ = 1/20). Il
maggiorante del loop di Wilson nella forma (1 − Z_k/Z₀)^{A_C/A} è visto solo come citato in Kovács–Tomboulis (hep-lat/0002004, eq. 4): le
costanti «2» e q = δ/2 restano non verificate.

## 0. In breve
1. **Identità esatta [D]** (fetta S, tempo t): **d_S = d⁰_S + 2 log(1+R_S(t)) − log(1+R_S(2t))**, con 1+R_S = 4/Σ_k Z_k/Z₀ (rapporti con
   twist del centro nei piani (i, tempo)) e d⁰_S la parte a flusso nullo (glueball). Vale anche il verso opposto: δ_k = 1 − Z_k/Z₀ ≤ B(d_S).
   Quindi **Δ piccolo ⇔ (twist invisibili sui tori del telescopio) ∧ (Δ⁰ piccolo)**, con costanti esplicite.
2. **Verifica [N]** su ℤ₂ 3D esatto (fette fino a 3×3 e 2×4): identità a 1,6·10⁻¹⁵, Fourier di 't Hooft a 7·10⁻¹⁵, twist = trasferimento
   lungo un altro asse (dove il twist è magnetico) e somma diretta su 2²⁴ configurazioni a 7·10⁻¹⁵; disuguaglianze mai violate.
3. **Modello di stringa [stima]** a L√σ = 2,6: Δ = 0,0544, di cui **99,6 % dal flusso**; Δ⁰ = 2,4·10⁻⁴. Per Δ ≤ 1/20 basta
   Δ⁰ ≤ 0,004 e Σ_k δ_k ≤ 0,0149 sui tori n³ e (n,2n,n) (un singolo twist ≲ 0,0037 su n³). Il modello dà 0,0187 e 0,0168: Δ = 1/20 a L√σ = 2,62, ma la condizione sufficiente è soddisfatta solo da L√σ = 2,65.
4. **Verdetto.** Formulazione esatta, quasi ottimale e misurabile direttamente (§5, codice e pilota pronti), con un lemma di
   tolleranza **moltiplicativo** nuovo (§4). Ma un maggiorante rigoroso di 1 − Z_k/Z₀ a taglia fisica fissa, uniforme nel passo, è un
   enunciato di confinamento in volume finito: **nessuno strumento noto lo dà** (è il punto in cui si ferma Tomboulis). Più trattabile per
   numeri e struttura, non (ancora) per la dimostrazione.

## 1. Identità e corollari [D]
**Convenzioni.** Wilson SU(2) (o ℤ₂), fetta periodica S = Lx×Ly, T_S = W^{1/2}CW^{1/2} > 0 sullo spazio gauge-invariante (RP), Z_S(t) =
Tr T_S^t. Ω_i (i = x, y) cambia segno ai link in direzione i che attraversano un piano x_i = cost.: commuta con W, C e Gauss. Per k ∈ ℤ₂²,
**Z_k(t) := Tr(Ω^k T^t)** = funzione di partizione euclidea sul toro (Lx,Ly,t) con β → −β su una pila di L_j placchette nel piano (i,t)
per ogni bit k_i = 1 (cambio di variabili alla giunzione; twist «temporale» n_{it} di 't Hooft; segni irrilevanti in ℤ₂). Settori
elettrici e ∈ ℤ₂²: P_e = ¼Σ_k(−1)^{e·k}Ω^k, **Ẑ[e] = Tr(P_eT^t) = ¼Σ_k(−1)^{e·k}Z_k ≥ 0**. Pesi p_e = Ẑ[e]/Z, r_k = Z_k/Z₀ = Σ_e(−1)^{k·e}p_e,
**δ_k := 1 − r_k = 2Σ_{k·e dispari}p_e** (≈ energia libera di vortice F_v = −log r_k), D_S := Σ_{k≠0}δ_k = 4(1 − p₀),
**R_S := (1−p₀)/p₀ = D_S/(4−D_S) = Σ_{e≠0}e^{−F_e}**, F_e = −log(Ẑ[e]/Ẑ[0]) energie libere di flusso elettrico.
Telescopio: Δ = Σ_S w_S d_S, S ∈ {n×n, n×2n, 2n×2n}, w = 4, 2, 1, t = n, d_S = 2 log Z_S(t) − log Z_S(2t) (`study-monotonicity/` §Q2).

**Teorema 1.** d_S = d⁰_S + 2 log(1+R_S(t)) − log(1+R_S(2t)), d⁰_S := 2 log Ẑ_S0 − log Ẑ_S0 ≥ 0.
*Dim.* Z = Ẑ0; d⁰ ≥ 0 da Tr(A²) ≤ (Tr A)² con A = P₀T^t ≥ 0. ∎ Quindi **Δ = Δ⁰ + Σ_S w_S[2 log(1+R_S(t)) − log(1+R_S(2t))]**.
**Corollario 2 (twist ⇒ Δ).** Δ ≤ Δ⁰ + 2Σ_S w_S log(4/(4 − D_S(t))).
**Corollario 3 (Δ ⇒ twist), per d_S ≤ ln 2 e con Z_k > 0.** δ_k(S) ≤ B(d_S), B(x) = 1 − √(2e^{−x} − 1) (come `vortex-bounds/` §2, qui per ogni k su ogni fetta).
*Dim.* e^{−d} = Z(2t)/Z(t)² ≤ Σ_e p_e² ≤ (1 − δ_k/2)² + (δ_k/2)², e δ_k/2 < ½ perché Z_k > 0. ∎
**Corollario 4.** R(2t) ≤ e^{d⁰}R(t)², quindi d⁰ ≤ d − log(1 − e^{d}R(t)²) se e^dR(t)² < 1.
**Lemma C₀ (parte senza flusso).** d⁰_S ≤ 2 log(1 + e^{−(t−τ)E⁰₁}n⁰(τ)), con E⁰_j i livelli del settore e = 0 (Lemma C di
`architecture/` ristretto a P₀, che commuta con T). Con Δ ≤ 1/20: δ_k ≤ B(1/80) ≤ 0,01251 su n³, ≤ 0,02501 su (n,2n,n), ≤ 0,05003 su (2n,2n,n) (arrotondati per eccesso).
*Osservazione.* Δ⁰ non è il Δ di un'unica funzione (proiezioni diverse per direzioni diverse, `fluxfree/` §0): niente lemma di raddoppio
per Δ⁰, ma per (A) serve solo Δ ≤ 1/20. La versione simmetrica di FF (8 twist, doppietti magnetici) è l'alternativa per il raddoppio.

## 2. Verifica numerica [N] (`z2_twist_check.py` → `out_z2_twist_check.txt`, 18 s)
ℤ₂ 3D, base a albero massimale (dimensione 2^{E−V+1} ≤ 1024). (1a) log Z_k da Tr(Ω^kT^t) = somma diretta su 2²⁴ configurazioni del toro
2×2×2, K = 0,3 e 0,76, differenza ≤ 3,6·10⁻¹⁵. (1b) Tori (2,2,4), (2,4,2), (3,3,3), (2,3,2), tutti i k, tre assi del tempo diversi (il
twist è Ω per uno, placchetta spaziale ribaltata per un altro): scarto massimo 7,1·10⁻¹⁵. (2) Ẑ[e] dagli autovalori del blocco e (costruito
dalle orbite del centro) = ¼Σ(−1)^{e·k}Z_k: 6,9·10⁻¹⁵ relativo. (3) Teorema 1 su fette 2×2, 2×3, 3×2, 2×4, 4×2, 3×3, t = 2, 3, K = 0,2…1,2:
residuo ≤ 1,55·10⁻¹⁵. (4) Corollari 2–4: 0 violazioni. Lettura: anche in ℤ₂ confinato (K = 0,2) il flusso fa il 99,8 % di d_S e B(d_S)
è quasi esatto (δ = 0,01233 contro B = 0,01243 su 2×2, t = 2); nella fase deconfinata d_S → ln 4 tutto dal flusso (`study-monotonicity/` Q2.2).

## 3. Che cosa servirebbe per (A) (`string_twist.py` → `out_string_twist.txt`)
**Condizione sufficiente [D].** Se Δ⁰ ≤ 0,004, D su (2n,2n,n) ≤ 0,0019 e D_S ≤ 4(1 − e^{−0,045/12}) = **0,01497** su n³ e (n,2n,n), allora
Δ ≤ 1/20 (Corollario 2). Con δ_{11} ≤ δ_{10} + δ_{01} (`vortex-bounds/` §1) basta: **δ ≤ 0,0037 per il twist singolo su n³** e somma dei
due twist singoli ≤ 0,0074 su (n,2n,n). Il toro (2n,2n,n) pesa 10⁻⁴ nel modello.
**Nel modello di stringa a L√σ = 2,6 [stima]** (ℓ ≈ 7,8 nel continuo): δ(n³) = 4,77·10⁻³ (doppio 9,13·10⁻³), D = 0,0187; (n,2n,n): flusso
lungo il lato corto 8,38·10⁻³, lungo il lato lungo 5,9·10⁻⁶, D = 0,0168; (2n,2n,n): D = 4·10⁻⁵. Δ⁰ = 2,4·10⁻⁴ (3,2·10⁻⁴ con gli stati a due
stringhe). Il Corollario 2 è quasi esatto (5,449·10⁻² contro 5,445·10⁻²). Sensibilità: σ_eff = 0,9σ sposta la soglia a L√σ = 2,75 (0,8σ: 2,90);
masse dei glueball ×0,8 (m₀ ≈ 3,8√σ) danno Δ⁰ = 2,3·10⁻³, ×0,7 danno 7·10⁻³. **Il bersaglio di (A) è quindi: vortici quasi gratuiti, F_v ≲ 4·10⁻³, su due
tori di lato L√σ ≈ 2,6–2,7, più un gap neutro grossolano (≈ 75–80 % del vero) nella stessa scatola.**

## 4. Strumenti rigorosi e dove si fermano
- **Positività [D-eredit., `vortex-bounds/`]:** e^{−2βs} ≤ r_k < 1, Ẑ[e] ≥ 0, max δ_{e_i} ≤ δ_z ≤ Σδ_{e_i}, raddoppio trasverso
  q(D_jL) ≤ e^{d_j}q(L)², δ ≤ B(d). Propagano la piccolezza verso tori più grandi o la ricavano da Δ; **non la creano** a una taglia data.
- **Tomboulis–Yaffe [L, via `flux-vortex/`]:** ⟨W(C)⟩ ≤ 2q^{A/(L_μL_ν)}: twist ⇒ legge dell'area (non ⇒ Δ). **Sviluppi a forte accoppiamento**
  danno F_v ~ e^{−σ̂A} solo per β piccolo [a memoria: Münster 1981; Tomboulis 0707.2179 §6, L via `tomboulis/`].
- **Monotonia in L:** per ℤ₂ via dualità con l'energia d'interfaccia di Ising e GKS [a memoria]; per SU(2) nessun risultato generale, e la
  sola struttura spettrale non basta (controesempi in `vortex-bounds/` §2).
- **Blocchi covarianti per il centro:** con nuclei K1–K4 i rapporti Z_k/Z₀ delle marginali esatte coincidono con quelli fini [D, Fubini
  come il Lemma Z di `architecture/`]. È il meccanismo di Tomboulis; la lacuna (5.14)/(5.23) è confrontare il rapporto fine con quello di
  un'azione grossolana *fissata* (`tomboulis/` §3). Kanazawa controlla solo scarti O(V⁻¹) di densità.
- **Nuovo, Lemma T_tw (tolleranza moltiplicativa) [D].** Se T_λ = e^{−λV/2}T e^{−λV/2} con V moltiplicatore reale, gauge- e
  centro-invariante sulla fetta, allora per q_k = δ_k/2: **|log(q_k/(1−q_k))|_{λ=1} − log(q_k/(1−q_k))|_{λ=0}| ≤ t·osc(V)**.
  *Dim.* d/dλ log Tr(P T_λ^t) = −t⟨V⟩_P, P = proiettore pari/dispari di Ω^k, e P V P ∈ [inf V, sup V]·P. ∎ Confronto: il Lemma T dà
  un errore *assoluto* su Δ ≤ 16n³·(norma); qui l'errore su δ è *relativo* (fattore e^{t·osc V}): basta |Λ|·(norma) ≲ 0,3, non ≲ 10⁻³.
  Limite: solo perturbazioni compatibili col trasferimento (non i polimeri generali di 𝒞(u)).
- **Esiste una via per maggiorare 1 − Z_k/Z₀ a taglia fisica fissa, uniformemente nel passo?** Incondizionata: **no, non nota** [a memoria].
  Condizionata: (i) controllo UV di tipo (B) per i soli rapporti con twist, che grazie a T_tw serve solo con precisione relativa
  [C]; (ii) decimazioni covarianti per il centro fino a un toro grossolano di taglia fissa in regime di sviluppo convergente: è la
  sincronizzazione di Tomboulis, in volume finito (finitamente molti passi K ≈ log₂β) ma ancora aperta [C].

## 5. Misura (codice pronto, pilota fatto; produzione da lanciare sulla workstation) [N per il pilota, stima per i costi]
**Metodo.** `hb3d_twist.c` = `delta-map/hb3d.c` (stesso RNG, heat bath, overrelaxation, convenzione U·staple) su tori Lx×Ly×Lt (tempo = terzo asse),
con peso exp(β Σ_p c_p ½trU_p), c_p = λ sulla pila (modo 1: piano (x,t), L_y placchette; modo 2: (y,t), L_x; modo 3: entrambe), 1 altrove.
**F_v = −log(Z_k/Z₀) = β∫_{−1}^{1}⟨S_pila⟩_λ dλ**, Simpson su 17 nodi uniformi (la parte dispari si cancella esattamente coi nodi simmetrici).
Stimatore migliorato di S_pila: in ogni placchetta della pila (non hanno link in comune) un link è integrato con la sua legge condizionata
esatta, E[½trU_p | resto] = I₂(βk)/I₁(βk)·Re(V̄†s_p): stessa media, varianza 2× (fino a 10× a β piccolo) più piccola. Uscita JSONL a blocchi
con checkpoint (`run_twist.py`, come `delta-map/run_job.py`); analisi `twist_analyze.py` (δ_k, D_S, R_S, maggiorante U del flusso, condizioni del §3).
**Controlli.** (a) [N] a λ = 1 la catena è identica bit per bit a `hb3d` con lo stesso seme (5 blocchi di placchetta uguali in tutte le cifre,
modi 1 e 3); riavvio da checkpoint identico. (b) [N] forte accoppiamento, toro 2×3×2: ordine dominante **δ_LO = 2Σ_pile L_j u^{L_iL_t}**,
u = I₂(β)/I₁(β) (foglio avvolto nel piano (i,t), L_j posizioni), correzioni relative O(u⁴) (protuberanze e gradini del foglio). Rapporto MC/LO,
modo 1 (A = 4): 1,029 ± 0,021 (β = 0,75), 1,035 ± 0,012 (1,0), 1,102 ± 0,020 (1,5), 1,261 ± 0,010 (2,0), cioè (rapporto − 1)/u⁴ = 26 ± 19,
10 ± 4, 7,3 ± 1,4, 7,4 ± 0,3: compatibile con 1 + c·u⁴, c ≈ 7. Modo 2 (A = 6, L_j = 2): 1,30 ± 0,23 (1,5), 2,36 ± 0,08 (2,0) (correzioni più
grandi); modo 3 a 1,5: 1,070 ± 0,024 (somma dei due fogli). Geometria della pila, segno e normalizzazione tornano.
**Pilota [N]** (`out_pilot2/`, 0,15 ore-core): n = 4 a ℓ_m = 7, 8, 9 e n = 6 a ℓ_m = 8, 16×1000 sweep per nodo. Costo 0,48 µs per sito-sweep
(1 thread, portatile; `hb3d` 0,46). Con lo stimatore migliorato **K/n_pila := σ_F²·N_sweep/n_pila = 3,0–5,4 a β = 2,4–3,0 e 10,3 a β = 3,7,
cioè ≈ 0,57–0,75 β²**; τ_int ≈ 0,5 sweep. La varianza cresce con β (la placchetta della pila è libera a λ ≈ 0), quindi **il costo scala come
β²·n·n³ ∝ n⁶/ℓ², non come n⁴**: la stima del primo rapporto (c_v ≈ 0,5 costante) era sbagliata. Valori del pilota (troppo imprecisi per
conclusioni): δ(G1) = 0,022 ± 0,009 a ℓ_m = 7, 0,001 ± 0,008 a ℓ_m = 8 (modello 0,017 e 0,003).
**Produzione [stima].** `gen_twist_jobs.py`: β da `flux-box/gen_flux_jobs.py`, N = 0,75β²·n_pila/σ² sweep per toro, ripartiti come i pesi
di Simpson, 1,0 µs/sito-sweep (0,48 ×2 per 24 lavori). σ(δ) = 3·10⁻⁴ su G1, G2 per n = 4, 6 a ℓ_m = 7, 8, 9; 10⁻³ su G1, G2 altrove; 2·10⁻³
su G3, G4. Con il tetto di 900 ore-core entrano **n = 4, 6, ℓ_m = 6–11: 816 lavori, ≈ 820 ore-core, ≈ 34 h con 24 lavori** (lavoro più lungo
≈ 17 h); n = 8 a ℓ_m = 7–9 con σ = 10⁻³ è un'estensione separata da ≈ 450 ore-core. Precisione attesa sul maggiorante del flusso
U ≈ 8δ(G1) + 2δ(G2): σ(U) ≈ 2,5·10⁻³ vicino alla soglia (soglia U ≤ 0,046 con Δ⁰ ≤ 0,004).
**Comandi (workstation, dalla radice `<project root>/`):**
```
# portatile -> workstation (una volta)
rsync -av <project root>/center-twist/{hb3d_twist.c,run_twist.py,gen_twist_jobs.py,twist_analyze.py} workstation:<project root>/center-twist/
# sulla workstation: compilare UNA volta (run_twist.py compilerebbe da sé, ma 24 lavori in parallelo farebbero a gara)
cd <project root>/ && gcc -O3 -march=native -o center-twist/hb3d_twist center-twist/hb3d_twist.c -lm
.venv/bin/python center-twist/gen_twist_jobs.py center-twist/jobs_prod.txt            # n = 4, 6 (≈ 820 ore-core)
.venv/bin/python center-twist/gen_twist_jobs.py center-twist/jobs_n8.txt --n 8 --lm 7,8,9 --budget 500   # facoltativo (≈ 450)
mkdir -p <project root>/center-twist/out_prod && cd backgrounds && \
  SUMMARY_CMD="<project root>/.venv/bin/python <project root>/center-twist/twist_analyze.py OUT" \
  nohup ./bkg_queue.sh <project root>/center-twist/jobs_prod.txt <project root>/center-twist/out_prod \
  > <project root>/center-twist/out_prod/dispatcher.log 2>&1 &
# stato: cat center-twist/out_prod/STATUS.txt ; analisi in corso: .venv/bin/python center-twist/twist_analyze.py center-twist/out_prod
# ritorno: rsync -av workstation:<project root>/center-twist/out_prod/ <project root>/center-twist/out_prod/
```
Riproduzione locale: `gen_twist_jobs.py center-twist/jobs_sc.txt --set sc --root $PWD` (e `--set pilot`), poi ogni riga `NAME|cmd` con
OUT → cartella di uscita (4 processi, ≈ 2–3 min ciascuno); `twist_analyze.py center-twist/out_sc --sc`, `… out_pilot2`.

## 6. Verdetto e primo lemma
La formulazione con i twist **rende (A) più trattabile come oggetto** (esatta, due versi con costanti, il 99,6 % di Δ vicino alla soglia,
misurabile direttamente, stabile in modo moltiplicativo) **ma non come dimostrazione**: il pezzo duro diventa «F_v ≲ 4·10⁻³ a L√σ ≈ 2,6,
uniformemente nel passo», un confinamento quantitativo in volume finito, aperto quanto il crossover. Il resto (Δ⁰) chiede solo un gap
neutro grossolano. **Primo lemma concreto:** estendere T_tw alla classe 𝒞(u) di `architecture/` (polimeri non compatibili col
trasferimento e campi grandi in media), cioè un **Lemma T moltiplicativo per i rapporti con twist**: |log(q/(1−q))(θ) − log(q/(1−q))(θ₀)|
≤ C·n³(r + 3pR_∞) + Cω. Con esso il piano medio per (A) chiederebbe norme ≈ 300× meno piccole di quelle del Lemma T per Δ [stima].

**File.** `z2_twist_check.py` (+ out, 18 s, 4 thread BLAS), `string_twist.py` (+ out, < 10 s); misura (§5): `hb3d_twist.c`, `run_twist.py`,
`twist_analyze.py`, `gen_twist_jobs.py`, `jobs_sc*.txt`, `jobs_pilot.txt`, `out_sc*/`, `out_pilot*/`, `out_*_analysis.txt`. Riproduzione:
`.venv/bin/python center-twist/<script>.py > center-twist/out_<script>.txt` dalla radice del progetto.

---

## English version

# CTW — (A) as "the box does not feel centre twists"
Claude Opus 5.5, 9 Dec 2026. **Not reviewed.** Labels: **[D]** proved here; **[D-inher.]** proved in another thread; **[N]** numerical
(double); **[estimate]**; **[C]** conjecture/open condition; **[L]** literature read in a project thread (named); **[from memory]**.
No long computation; no Monte Carlo launched.

**Corrections after the referee (Claude Fable, `review-center-twist/`, 9 Dec), applied by the coordinator:** B bounds rounded up
(0.01251; 0.02501; 0.05003); Σδ threshold 0.0149; sum of single twists on (n,2n,n) ≤ 0.0074; Corollary 3 only for d_S ≤ ln 2 and Z_k > 0; in
the model the sufficient condition holds from L√σ = 2.65. The Wilson-loop bound (1 − Z_k/Z₀)^{A_C/A} is seen only as quoted in
Kovács–Tomboulis (hep-lat/0002004, eq. 4): the constants "2" and q = δ/2 are unverified.

## 0. In brief
1. **Exact identity [D]** (slice S, time t): **d_S = d⁰_S + 2 log(1+R_S(t)) − log(1+R_S(2t))**, with 1+R_S = 4/Σ_k Z_k/Z₀ (centre-twist ratios
   in the (i, time) planes) and d⁰_S the zero-flux (glueball) part. The converse holds too: δ_k = 1 − Z_k/Z₀ ≤ B(d_S). Hence
   **Δ small ⇔ (twists invisible on the telescope tori) ∧ (Δ⁰ small)**, with explicit constants.
2. **Check [N]** on exact 3D ℤ₂ (slices up to 3×3 and 2×4): identity to 1.6·10⁻¹⁵, 't Hooft Fourier to 7·10⁻¹⁵, twist = transfer along another
   axis (where the twist is magnetic) and brute force over 2²⁴ configurations to 7·10⁻¹⁵; inequalities never violated.
3. **String model [estimate]** at L√σ = 2.6: Δ = 0.0544, **99.6 % from flux**; Δ⁰ = 2.4·10⁻⁴. Δ ≤ 1/20 follows from Δ⁰ ≤ 0.004 and
   Σ_k δ_k ≤ 0.0149 on the tori n³ and (n,2n,n) (a single twist ≲ 0.0037 on n³). The model gives 0.0187 and 0.0168: Δ = 1/20 at L√σ = 2.62, but the sufficient condition holds only from L√σ = 2.65.
4. **Verdict.** Exact, nearly sharp, and directly measurable (§5, code and pilot ready), with a new **multiplicative** tolerance lemma
   (§4). But a rigorous upper bound on 1 − Z_k/Z₀ at fixed physical size, uniform in the spacing, is a finite-volume confinement statement:
   **no known tool gives it** (this is where Tomboulis stops). More tractable for numbers and structure, not (yet) for the proof.

## 1. Identity and corollaries [D]
**Conventions.** Wilson SU(2) (or ℤ₂), periodic slice S = Lx×Ly, T_S = W^{1/2}CW^{1/2} > 0 on the gauge-invariant space (RP), Z_S(t) = Tr T_S^t.
Ω_i (i = x, y) flips the sign of the i-links crossing a plane x_i = const.; it commutes with W, C and Gauss. For k ∈ ℤ₂²,
**Z_k(t) := Tr(Ω^k T^t)** = Euclidean partition function on (Lx,Ly,t) with β → −β on a stack of L_j plaquettes in the (i,t) plane for each
bit k_i = 1 (change of variables at the junction; 't Hooft's temporal twist n_{it}; signs irrelevant in ℤ₂). Electric sectors e ∈ ℤ₂²:
P_e = ¼Σ_k(−1)^{e·k}Ω^k, **Ẑ[e] = Tr(P_eT^t) = ¼Σ_k(−1)^{e·k}Z_k ≥ 0**. Weights p_e = Ẑ[e]/Z, r_k = Z_k/Z₀ = Σ_e(−1)^{k·e}p_e,
**δ_k := 1 − r_k = 2Σ_{k·e odd}p_e** (≈ vortex free energy F_v = −log r_k), D_S := Σ_{k≠0}δ_k = 4(1 − p₀),
**R_S := (1−p₀)/p₀ = D_S/(4−D_S) = Σ_{e≠0}e^{−F_e}**, F_e = −log(Ẑ[e]/Ẑ[0]) electric-flux free energies.
Telescope: Δ = Σ_S w_S d_S, S ∈ {n×n, n×2n, 2n×2n}, w = 4, 2, 1, t = n, d_S = 2 log Z_S(t) − log Z_S(2t) (`study-monotonicity/` §Q2).

**Theorem 1.** d_S = d⁰_S + 2 log(1+R_S(t)) − log(1+R_S(2t)), d⁰_S := 2 log Ẑ_S0 − log Ẑ_S0 ≥ 0.
*Proof.* Z = Ẑ0; d⁰ ≥ 0 from Tr(A²) ≤ (Tr A)² with A = P₀T^t ≥ 0. ∎ Hence **Δ = Δ⁰ + Σ_S w_S[2 log(1+R_S(t)) − log(1+R_S(2t))]**.
**Corollary 2 (twists ⇒ Δ).** Δ ≤ Δ⁰ + 2Σ_S w_S log(4/(4 − D_S(t))).
**Corollary 3 (Δ ⇒ twists), for d_S ≤ ln 2 and with Z_k > 0.** δ_k(S) ≤ B(d_S), B(x) = 1 − √(2e^{−x} − 1) (as in `vortex-bounds/` §2, here for every k on every slice).
*Proof.* e^{−d} = Z(2t)/Z(t)² ≤ Σ_e p_e² ≤ (1 − δ_k/2)² + (δ_k/2)², and δ_k/2 < ½ since Z_k > 0. ∎
**Corollary 4.** R(2t) ≤ e^{d⁰}R(t)², hence d⁰ ≤ d − log(1 − e^{d}R(t)²) if e^dR(t)² < 1.
**Lemma C₀ (flux-free part).** d⁰_S ≤ 2 log(1 + e^{−(t−τ)E⁰₁}n⁰(τ)), E⁰_j the levels of the e = 0 sector (Lemma C of `architecture/`
restricted to P₀, which commutes with T). With Δ ≤ 1/20: δ_k ≤ B(1/80) ≤ 0.01251 on n³, ≤ 0.02501 on (n,2n,n), ≤ 0.05003 on (2n,2n,n) (rounded up).
*Remark.* Δ⁰ is not the Δ of a single function (different projections in different directions, `fluxfree/` §0): no doubling lemma for Δ⁰,
but (A) only needs Δ ≤ 1/20. FF's symmetric version (8 twists, magnetic doublets) is the alternative when doubling is needed.

## 2. Numerical check [N] (`z2_twist_check.py` → `out_z2_twist_check.txt`, 18 s)
3D ℤ₂, maximal-tree basis (dimension 2^{E−V+1} ≤ 1024). (1a) log Z_k from Tr(Ω^kT^t) = direct sum over 2²⁴ configurations of the 2×2×2 torus,
K = 0.3 and 0.76, difference ≤ 3.6·10⁻¹⁵. (1b) Tori (2,2,4), (2,4,2), (3,3,3), (2,3,2), all k, three different time axes (the twist is Ω for
one, a flipped spatial plaquette for another): largest spread 7.1·10⁻¹⁵. (2) Ẑ[e] from the eigenvalues of the e block (built from centre
orbits) = ¼Σ(−1)^{e·k}Z_k: 6.9·10⁻¹⁵ relative. (3) Theorem 1 on slices 2×2, 2×3, 3×2, 2×4, 4×2, 3×3, t = 2, 3, K = 0.2…1.2: residual ≤ 1.55·10⁻¹⁵.
(4) Corollaries 2–4: 0 violations. Reading: even in confined ℤ₂ (K = 0.2) flux makes 99.8 % of d_S and B(d_S) is nearly exact (δ = 0.01233 vs
B = 0.01243 on 2×2, t = 2); in the deconfined phase d_S → ln 4 entirely from flux (`study-monotonicity/` Q2.2).

## 3. What (A) would need (`string_twist.py` → `out_string_twist.txt`)
**Sufficient condition [D].** If Δ⁰ ≤ 0.004, D on (2n,2n,n) ≤ 0.0019 and D_S ≤ 4(1 − e^{−0.045/12}) = **0.01497** on n³ and (n,2n,n), then Δ ≤ 1/20
(Corollary 2). With δ_{11} ≤ δ_{10} + δ_{01} (`vortex-bounds/` §1) it suffices: **δ ≤ 0.0037 for the single twist on n³** and the sum of the
two single twists ≤ 0.0074 on (n,2n,n). The large torus (2n,2n,n) weighs 10⁻⁴ in the model.
**In the string model at L√σ = 2.6 [estimate]** (ℓ ≈ 7.8 in the continuum): δ(n³) = 4.77·10⁻³ (double 9.13·10⁻³), D = 0.0187; (n,2n,n): flux
along the short side 8.38·10⁻³, along the long side 5.9·10⁻⁶, D = 0.0168; (2n,2n,n): D = 4·10⁻⁵. Δ⁰ = 2.4·10⁻⁴ (3.2·10⁻⁴ with two-string
states). Corollary 2 is nearly exact (5.449·10⁻² vs 5.445·10⁻²). Sensitivity: σ_eff = 0.9σ moves the threshold to L√σ = 2.75 (0.8σ: 2.90);
glueball masses ×0.8 (m₀ ≈ 3.8√σ) give Δ⁰ = 2.3·10⁻³, ×0.7 give 7·10⁻³. **The target of (A) is therefore: nearly free vortices, F_v ≲ 4·10⁻³, on two tori of
side L√σ ≈ 2.6–2.7, plus a crude neutral gap (≈ 75–80 % of the true one) in the same box.**

## 4. Rigorous tools and where they stop
- **Positivity [D-inher., `vortex-bounds/`]:** e^{−2βs} ≤ r_k < 1, Ẑ[e] ≥ 0, max δ_{e_i} ≤ δ_z ≤ Σδ_{e_i}, transverse doubling
  q(D_jL) ≤ e^{d_j}q(L)², δ ≤ B(d). They propagate smallness to larger tori or derive it from Δ; **they do not create it** at a given size.
- **Tomboulis–Yaffe [L, via `flux-vortex/`]:** ⟨W(C)⟩ ≤ 2q^{A/(L_μL_ν)}: twists ⇒ area law (not ⇒ Δ). **Strong-coupling expansions** give
  F_v ~ e^{−σ̂A} only at small β [from memory: Münster 1981; Tomboulis 0707.2179 §6, L via `tomboulis/`].
- **Monotonicity in L:** for ℤ₂ via duality with the Ising interface free energy and GKS [from memory]; for SU(2) no general result, and the
  spectral structure alone does not suffice (counterexamples in `vortex-bounds/` §2).
- **Centre-covariant blocking:** with K1–K4 kernels the ratios Z_k/Z₀ of the exact marginals equal the fine ones [D, Fubini as in Lemma Z of
  `architecture/`]. This is Tomboulis's mechanism; the gap (5.14)/(5.23) is comparing the fine ratio with that of a *fixed* coarse action
  (`tomboulis/` §3). Kanazawa controls only O(V⁻¹) density mismatches.
- **New, Lemma T_tw (multiplicative tolerance) [D].** If T_λ = e^{−λV/2}T e^{−λV/2} with V a real, gauge- and centre-invariant multiplier on the
  slice, then for q_k = δ_k/2: **|log(q_k/(1−q_k))|_{λ=1} − log(q_k/(1−q_k))|_{λ=0}| ≤ t·osc(V)**.
  *Proof.* d/dλ log Tr(P T_λ^t) = −t⟨V⟩_P, P = even/odd projector of Ω^k, and P V P ∈ [inf V, sup V]·P. ∎ Comparison: Lemma T gives an *absolute*
  error on Δ ≤ 16n³·(norm); here the error on δ is *relative* (factor e^{t·osc V}): |Λ|·(norm) ≲ 0.3 suffices, not ≲ 10⁻³.
  Limitation: only transfer-compatible perturbations (not the general polymers of 𝒞(u)).
- **Is there a way to bound 1 − Z_k/Z₀ at fixed physical size, uniformly in the spacing?** Unconditionally: **not known** [from memory].
  Conditionally: (i) a (B)-type UV control for the twist ratios only, which thanks to T_tw is needed only to relative precision [C];
  (ii) centre-covariant decimations down to a coarse torus of fixed size in the convergent-expansion regime: Tomboulis's synchronisation,
  in finite volume (finitely many steps K ≈ log₂β) but still open [C].

## 5. Measurement (code ready, pilot done; production to be launched on the workstation) [N for the pilot, estimate for the costs]
**Method.** `hb3d_twist.c` = `delta-map/hb3d.c` (same RNG, heat bath, overrelaxation, U·staple convention) on Lx×Ly×Lt tori (time = third axis), with
weight exp(β Σ_p c_p ½trU_p), c_p = λ on the stack (mode 1: (x,t) plane, L_y plaquettes; mode 2: (y,t), L_x; mode 3: both), 1 elsewhere.
**F_v = −log(Z_k/Z₀) = β∫_{−1}^{1}⟨S_stack⟩_λ dλ**, Simpson on 17 uniform nodes (the odd part cancels exactly on symmetric nodes). Improved
estimator of S_stack: in each stack plaquette (they share no link) one link is integrated with its exact conditional law,
E[½trU_p | rest] = I₂(βk)/I₁(βk)·Re(V̄†s_p): same mean, variance 2× (up to 10× at small β) smaller. Block JSONL output with checkpoint
(`run_twist.py`, like `delta-map/run_job.py`); analysis `twist_analyze.py` (δ_k, D_S, R_S, flux upper bound U, conditions of §3).
**Checks.** (a) [N] at λ = 1 the chain is bit-identical to `hb3d` with the same seed (5 plaquette blocks equal in all digits, modes 1 and 3);
restart from checkpoint identical. (b) [N] strong coupling, 2×3×2 torus: leading order **δ_LO = 2Σ_stacks L_j u^{L_iL_t}**, u = I₂(β)/I₁(β)
(sheet wrapped in the (i,t) plane, L_j positions), relative corrections O(u⁴) (bumps and steps of the sheet). Ratio MC/LO, mode 1 (A = 4):
1.029 ± 0.021 (β = 0.75), 1.035 ± 0.012 (1.0), 1.102 ± 0.020 (1.5), 1.261 ± 0.010 (2.0), i.e. (ratio − 1)/u⁴ = 26 ± 19, 10 ± 4, 7.3 ± 1.4,
7.4 ± 0.3: consistent with 1 + c·u⁴, c ≈ 7. Mode 2 (A = 6, L_j = 2): 1.30 ± 0.23 (1.5), 2.36 ± 0.08 (2.0) (larger corrections); mode 3 at 1.5:
1.070 ± 0.024 (sum of the two sheets). Stack geometry, sign and normalisation are right.
**Pilot [N]** (`out_pilot2/`, 0.15 core-hours): n = 4 at ℓ_m = 7, 8, 9 and n = 6 at ℓ_m = 8, 16×1000 sweeps per node. Cost 0.48 µs per
site-sweep (1 thread, laptop; `hb3d` 0.46). With the improved estimator **K/n_stack := σ_F²·N_sweep/n_stack = 3.0–5.4 at β = 2.4–3.0 and 10.3 at
β = 3.7, i.e. ≈ 0.57–0.75 β²**; τ_int ≈ 0.5 sweeps. The variance grows with β (the stack plaquette is free at λ ≈ 0), so **the cost scales as
β²·n·n³ ∝ n⁶/ℓ², not as n⁴**: the estimate of the first report (constant c_v ≈ 0.5) was wrong. Pilot values (too imprecise for conclusions):
δ(G1) = 0.022 ± 0.009 at ℓ_m = 7, 0.001 ± 0.008 at ℓ_m = 8 (model 0.017 and 0.003).
**Production [estimate].** `gen_twist_jobs.py`: β from `flux-box/gen_flux_jobs.py`, N = 0.75β²·n_stack/σ² sweeps per torus, split as the Simpson
weights, 1.0 µs/site-sweep (0.48 ×2 for 24 jobs). σ(δ) = 3·10⁻⁴ on G1, G2 for n = 4, 6 at ℓ_m = 7, 8, 9; 10⁻³ on G1, G2 elsewhere; 2·10⁻³ on G3,
G4. Within the 900 core-hour cap: **n = 4, 6, ℓ_m = 6–11: 816 jobs, ≈ 820 core-hours, ≈ 34 h with 24 jobs** (longest job ≈ 17 h); n = 8 at
ℓ_m = 7–9 with σ = 10⁻³ is a separate ≈ 450 core-hour extension. Expected precision on the flux bound U ≈ 8δ(G1) + 2δ(G2): σ(U) ≈ 2.5·10⁻³
near threshold (threshold U ≤ 0.046 with Δ⁰ ≤ 0.004).
**Commands:** see the Italian section (identical code block: rsync, single compilation, job generation, launch with `bkg_queue.sh`, rsync back).
Local reproduction: `gen_twist_jobs.py center-twist/jobs_sc.txt --set sc --root $PWD` (and `--set pilot`), then every `NAME|cmd` line with
OUT → output folder (4 processes, ≈ 2–3 min each); `twist_analyze.py center-twist/out_sc --sc`, `… out_pilot2`.

## 6. Verdict and first lemma
The twist formulation **makes (A) more tractable as an object** (exact, two-sided with constants, 99.6 % of Δ near threshold, measurable at
directly, multiplicatively stable) **but not as a proof**: the hard piece becomes "F_v ≲ 4·10⁻³ at L√σ ≈ 2.6, uniformly in the spacing", a
quantitative finite-volume confinement statement, as open as the crossover. The rest (Δ⁰) only needs a crude neutral gap. **First concrete
lemma:** extend T_tw to the class 𝒞(u) of `architecture/` (polymers not compatible with the transfer matrix, large fields on average), i.e.
a **multiplicative Lemma T for twist ratios**: |log(q/(1−q))(θ) − log(q/(1−q))(θ₀)| ≤ C·n³(r + 3pR_∞) + Cω. With it the middle plan for (A)
would require norms ≈ 300× less small than Lemma T for Δ [estimate].

**Files.** `z2_twist_check.py` (+ out, 18 s, 4 BLAS threads), `string_twist.py` (+ out, < 10 s); measurement (§5): `hb3d_twist.c`, `run_twist.py`,
`twist_analyze.py`, `gen_twist_jobs.py`, `jobs_sc*.txt`, `jobs_pilot.txt`, `out_sc*/`, `out_pilot*/`, `out_*_analysis.txt`. Reproduce:
`.venv/bin/python center-twist/<script>.py > center-twist/out_<script>.txt` from the project root.
