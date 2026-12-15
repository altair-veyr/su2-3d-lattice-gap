# review-seed-v2 — Referee dell'analisi del «piano v2» (592 lavori MC SU(2) 3D)

14 dicembre 2026 · Referee: Claude Opus 5.5, indipendente dall'autore di `seed-v2-analysis/`. Etichette: **[D]** dimostrato, **[N]** numerico (Monte Carlo, errori a blocchi), **[S]** stima o scenario non provato. Questa revisione **non è rivista**. Nessun commit, nessun file fuori da questa cartella, nessun calcolo sulla workstation: un thread sul portatile, circa 1 s.

Oggetto: `seed-v2-analysis/analyze.py` → `out_final.txt` sui dati `seed-v2-analysis/data_final/` (lista `osare-astra-6/jobs_v2_combined.txt`). Criteri: `osare-astra-6/README.md` §2, `review-continuum-dic14/README.md` §7, `osare-astra-5/README.md` §1. Script indipendente, scritto da zero (non importa `analyze.py`): [`indep.py`](indep.py) → [`indep.txt`](indep.txt).

## 0. Esito in breve

**I verdetti numerici dichiarati sono riprodotti tutti e otto**, anche con errori e quadrature più prudenti (§1). Sono però verdetti sul **valore numerico del seme** e(n; β). Le ipotesi che servono per usarli (§2–§3) **non sono verificate dal piano v2**. La stima del **seme del continuo** (§4) dipende dal modello e i dati v2 **contraddicono il segno** della strada B fra n = 4 e n = 6.

| | ℓ_m = 8 | ℓ_m = 9 | ℓ_m = 10 | ℓ_m = 11 |
|---|---|---|---|---|
| n = 4, dichiarato | e < 0,0758 | e < 0,0758 | e < 0,05 a 3σ | e < 0,05 a 3σ |
| n = 4, verdetto del referee | **affidabile con riserve** (decide solo la via diretta, margine 4,2σ) | **affidabile** (due vie concordi, margini 4,8σ / 7,5σ; non < 0,05) | **affidabile** (L: 9,7σ; diretta: 3,6σ) | **affidabile** (L: 13,8σ; diretta: 4,2σ) |
| n = 6, dichiarato | e < 0,05 a 3σ | e < 0,05 a 3σ | e < 0,05 a 3σ | e < 0,05 a 3σ |
| n = 6, verdetto del referee | **affidabile con riserve** (una sola via, margine 4,8σ, U ripida) | **affidabile** (12σ) | **affidabile** (15,5σ) | **affidabile** (18σ) |

«Margine kσ» = numero di σ dichiarate che il limite superiore può aggiungere prima di toccare la soglia del verdetto (con |trapezi − spline| incluso). Tutte le righe sono **[N]**. Riserva comune a tutte le righe: le soglie 0,05 e 0,0758 sono condizionali (§2).

Tetti ricalcolati per n = 6, U(L + 3σ + quad) [N]: dichiarati 0,040504 / 0,014031 / 0,007225 / 0,003849; prudenti (B, §1.5) **0,040993 / 0,015528 / 0,008731 / 0,004574**.

## 1. Statistica [N]

### 1.1 Integrità e convenzioni dei dati
- 592/592 lavori conformi: numero di blocchi, B, β, geometria, `.done`, therm = 2000, nor = 1, k = 0. I semi sono **592 tutti distinti**: seme = catena + 1000·⌊10⁴β⌉ + 10⁹·geometria, poi `seedrng` (splitmix64) in `flux-box/hb3d_aniso.c`. Le catene di nodi, volumi e vie diverse sono quindi indipendenti. In particolare le vie L (71–74) e diretta (61–64) **non condividono** il cubo 8³, a differenza di OSA6.
- p = media dei tre orientamenti entro 7·10⁻¹³: è la grandezza giusta per d log Z/dβ = 3V⟨P⟩. A β = 0,125 si ha ⟨P⟩ = 0,031234 contro I₂/I₁ = 0,031230: convenzione S = β Σ ½ tr U_p confermata.
- Fattori dell'integranda ricontrollati [D]: 4·6n³ − 24n³ (via L: 4 log Z(n/2) − log Z(2n), volume totale uguale) e 2·12n³ − 24n³ (diretta). Inoltre log Z(β = 0) = 0 con Haar normalizzata.

### 1.2 Autocorrelazioni e termalizzazione
- Blocchi di 1000–21000 sweep. Autocorrelazione a passo 1 fra blocchi: z medio +0,043 ± 0,041, deviazione standard 0,97, 3 casi su 592 con |z| > 3 (circa 1,6 attesi). **Nessuna autocorrelazione residua.**
- Rifusione ×2, ×4, ×8, ×16: rapporto d'errore mediano 1,00 / 0,99 / 0,97 / 0,95, cioè nessuna crescita. Il «massimo su ×1, ×2, ×4» di `analyze.py` è già leggermente prudente: σ ×8 e ×16 sono ≤ σ dichiarata in tutti i punti.
- Termalizzazione (partenza calda, 2000 sweep). Primo blocco contro il resto: z medio −0,05 ± 0,04 su tutto. Per geometria: 12³ dà −0,28 ± 0,09 (3,1σ) e 8³ dà +0,19 ± 0,08 (2,5σ, segno opposto a un transitorio). Effetto sugli integrali, togliendo il primo blocco o il primo 10 %:
  - L(n = 4): +0,0015 … +0,0032 (≤ 0,5σ_L), verso l'alto;
  - L(n = 6): −0,0008 … −0,0021 (direzione prudente);
  - e diretta: ≤ +0,0025.

  **Trascurabile per i verdetti.** Lo spostamento verso l'alto è comunque incluso nel budget prudente B.

### 1.3 Indipendenza e coerenza delle 4 catene
- χ² fra catene per nodo e volume (3 gdl, errori interni): somma **469,9 su 444 gdl (p = 0,19)**. Test KS dei p-value: p = 0,24. Per via: L4 1,10, D4 1,05, L6 1,04 per gdl. Il nodo peggiore (8³, β = 1,75, χ² = 17, p = 7·10⁻⁴) è compatibile con 148 prove (p globale ≈ 0,1).
- Stime per catena dell'integrale, per n = 6 a ℓ_m = 9: 0,037 / 0,060 / 0,062 / 0,070. La dispersione è coerente con σ: jackknife per catene 0,0072 contro 0,0075 dichiarata.

### 1.4 Controlli indipendenti degli errori
Ai punti del piano, rispetto alla σ dichiarata, i rapporti sono: bootstrap a blocchi (2000 repliche) 0,96–1,02; bootstrap per catene (×√(4/3)) 0,97–1,03; σ ×8 / ×16 0,95–0,99. Jackknife e dispersione per catena (3 gdl, molto rumorosi) stanno fra 0,64 e 1,34. **Gli errori dichiarati sono affidabili** [N].

### 1.5 Quadratura e integrazione da β ≈ 0
- Spline not-a-knot (quella usata), spline naturale, PCHIP, Akima, makima, Simpson composito più spline e trapezi: stesse misure, pesi diversi. Differenze rispetto alla spline:
  - L: ≤ 0,0012 per i metodi di ordine alto (spline naturale, PCHIP, Akima, makima); trapezi ≤ 0,0018. Simpson + spline arriva a 0,0032, ma il suo σ di differenza è ±0,0022 (rumore);
  - e diretta: ≤ 0,0005, salvo Simpson + spline (0,0023 ± 0,0037).

  Ordine alto ≤ 0,2σ; Simpson ≤ 0,5σ, dominato dal rumore. Le differenze sono più piccole di |trapezi − spline| (già nel verdetto) o confrontabili.
- Nodi dimezzati (passo 0,25): differenze fino a −0,0063 (n = 6). Il loro σ statistico, cioè gli stessi dati con pesi diversi, è 0,007–0,008. **Sono rumore, non distorsione.** La colonna «dimez.nodi» non indica quindi un errore di quadratura.
- Partenza da β = 0: l'integranda ai nodi β ≤ 1 è compatibile con zero, come vuole l'accoppiamento forte. χ²(g = 0) vale 14,3/8 (p = 0,07) per L4, 8,5/8 per D4 e 8,6/8 per L6. Questi nodi portano però il **26–38 %** della varianza.
  - *Suggerimento:* sostituire l'integranda a β ≤ 1 con lo sviluppo di accoppiamento forte, maggiorato in modo dimostrato, ridurrebbe σ di circa il 14–21 % senza nuovo MC.
- Budget prudente B: σ = massimo fra dichiarata, ×8, ×16 e i due bootstrap; quad = massimo fra |trapezi − spline|, |altri metodi − spline|, |nodi dimezzati| e lo spostamento iniziale. Budget C: inoltre σ ≥ jackknife. **Con A, B e C i verdetti restano identici** (`indep.txt` §7).

### 1.6 n = 4: coerenza delle due vie
Le vie usano catene e cubi indipendenti. Vale sempre 0 ≤ e_dir ≤ U(L) [D per i valori esatti]:

| ℓ_m | e_dir | U(L centrale) |
|---|---|---|
| 8 | 0,0135 ± 0,0147 | 0,115 |
| 9 | 0,0091 ± 0,0138 | 0,036 |
| 10 | 0,0020 ± 0,0130 | 0,015 |
| 11 | −0,0022 ± 0,0124 | 0,008 |

Nessuna violazione: −0,18σ sotto zero al massimo. **Coerenti.** A ℓ_m = 9 i due limiti superiori sono quasi uguali (0,0504 / 0,0505), entrambi appena sopra 0,05. Accordo con i dati vecchi OSA6 (catene 1–4): |z| ≤ 1,35 per L ed e.

## 2. Logica dei verdetti

- **Tetto U(L) [D, dato L esatto e trasferimento positivo].** Valido per **ogni** L < log 8/4 = 0,52, non solo per L ≤ 0,147. Lì K = e^{4L} < 8 forza R ≤ 1 e quindi Σr_i⁴ ≤ R⁴. Ricontrollato con la radice esatta di (1+R)⁴ = K(1+R⁴): l'iterazione a 8 passi di `measure.py` sovrastima U di ≤ 5·10⁻¹¹ (direzione sicura). Il numero 0,147 è solo il punto dove **U = 0,05: h\* = 0,147490**; U = 0,0758 a h = 0,179060.
- **Dove è usato.** `analyze.py` applica U a h = L + 3σ + |quad| ovunque e dichiara «< 0,05» solo se U < 0,05. Questo succede solo con h ≤ 0,1343 < h\* (n = 6, ℓ_m = 8 è il caso più vicino). A n = 4, ℓ_m = 9 si ha h = 0,1481 > h\*: la via L dà correttamente solo «< 0,0758». **Corretto.**
- **n = 4, ℓ_m = 8.** L = 0,217 (h = 0,241, U = 0,145): la via L non decide e `analyze.py` la segna «indeciso». Il verdetto «e < 0,0758» viene **solo dalla via diretta**, e + 3σ + quad = 0,0579 (prudente 0,0588), margine 4,2σ. **Corretto.** Riserve:
  - una sola misura;
  - ℓ_m = 8 a n = 4 è al bordo della fascia di `osare-astra-6` §3;
  - la via diretta ha σ doppia rispetto alla via L.
- **Soglie e loro ipotesi** (`osare-astra-5` §1, `check.txt`, ricontrollato da `review-continuum-dic14/osa5_indep.txt`).
  - e(l) ≤ 0,05 ⇒ fattore q = 4. e(l) ≤ 0,0758 ⇒ **q = 512**, non 4096: 4096 vale per 0,07583, e il testo del compito va corretto su questo punto.
  - Entrambe danno P3\* solo **ai nodi**, a taglia q·l, e solo se e(l_j; β_j) ≤ x **definitivamente lungo il raggio**, con l_j = tβ_j interi.
  - Fra i nodi serve (K4) a scala q·l (OSA5, teorema condizionale) oppure (B_K) di CP′. Per q = 512, (K4) con la stima di disco senza zeri è puramente asintotica: β ≫ (2qt)³ ~ 10⁹t³ (`review-continuum-dic14` §1 (iii)).
  - Il piano v2 misura **un solo β per raggio e per n**. Verifica quindi il valore del seme, non le ipotesi «definitivamente» e (K4)/(B_K).
  - Etichetta corretta dei verdetti: «**valore numerico del seme sotto soglia [N]**», non «seme certificato».
- Dettaglio estetico di `analyze.py`, senza effetto sui verdetti: nelle righe n = 4 la colonna «dimez.nodi» mostra solo la via L (la variabile `half` non viene riassegnata per la via diretta).

## 3. Convenzioni rispetto al Teorema CP′ (`lean-pilot/` §11)

| | piano v2 (OSA5/OSA6) | CP′ |
|---|---|---|
| grandezza | e(n; β) = 2F(n, 2n, 2n) − F(2n, 2n, 2n), scatola n × 2n × 2n contro (2n)³ | δ(N³; β) = F_N − N³P (eccesso del cubo rispetto alla pressione) |
| soglia | e ≤ 0,05 (q = 4) o ≤ 0,0758 (q = 512) | δ ≤ η, η′ = η + 3K log ρ < 1/160 |
| taglia | t = n/β | t\* = N/β, con N = q·n ⇒ **t\* = q·t** |
| β, g² | S = βΣ½ tr U, g² = 4/β | stesso (`phys_gap`) |
| ℓ_m | 3,972·t·(1 + 0,9/β), etichetta calibrata | non compare: CP′ usa t\* nominale |

**Non è lo stesso seme.** Il seme v2 entra in CP′ solo attraverso OSA5: e(n) ≤ x ⇒ δ((qn)³) ≤ 0,022/7 < 1/160 ai nodi, con le ipotesi del §2. La costante del gap si indebolisce di q: m/g² > c/(4ρ·q·t). Inoltre righe con lo stesso ℓ_m e n diverso **non stanno sullo stesso raggio** CP′: a ℓ_m = 8, t = 1,505 (n = 4) e 1,620 (n = 6). n pari, positività del trasferimento e g² = 4/β sono coerenti [D].

## 4. Significato per il continuo [S]

**Test diretto della strada B con i dati v2 [N].** L(n; β) è disponibile a ogni β della griglia, quindi si confrontano n = 4 e n = 6, con dati indipendenti, a t fisso (`indep.txt` §10):

| confronto | L(6) − L(4) | predizione della strada B |
|---|---|---|
| t nominale fisso, t = 1,6 … 2,6 | **−0,032 … −0,012** (z = −3,0 … −1,5) | > 0 (il difetto cresce raffinando) |
| ℓ_m fisso, 8 … 12 | −0,109 … −0,030 (z fino a −10) | ≈ 0 |
| t_eff = n/(β − κ₁) fisso, κ₁ = 0,633 | −0,110 … −0,034 (z fino a −10) | ≈ 0 (O(a²)) |

**Da n = 4 a n = 6, L cala raffinando, con il segno opposto a quello della strada B.** L(6) ≈ L(4)/2 a ℓ_m fisso. Il meccanismo a un loop (spostamento di β) non descrive L a questi n. Il toro corto di n = 4 ha estensione 2, quindi probabilmente domina il forte accoppiamento. Questo coincide con il «primo incremento negativo» di `review-seed-certified-t22/` §2.4. I fattori ×12 e ×6 vengono da δ_G2 a ℓ_m = 8: per L **non sono sostenuti da questi dati**. Restano lo scenario pessimista.

**Seme del continuo sul raggio t = n/β di ogni punto** (`indep.txt` §11; tetto U a 3σ):

| punto | t | M0: nessuna deriva | M1: strada B ×12,2 / ×5,9 | M2: L_∞(t) = L(6; 6/t + κ₁) | M3: L_∞ da 1/n (O(a) / O(a²)) |
|---|---|---|---|---|---|
| n = 4, ℓ_m = 8 | 1,505 | 0,058 | 0,71 | fuori dai dati | — |
| n = 4, ℓ_m = 9 | 1,652 | 0,050 | 0,62 | fuori | 0,030 ± 0,027 / 0,069 ± 0,015 |
| n = 4, ℓ_m = 10 | 1,794 | 0,024 | 0,29 | fuori | 0,00 ± 0,03 / 0,034 ± 0,014 |
| n = 4, ℓ_m = 11 | 1,931 | 0,014 | 0,17 | 0,045 | ≈ 0 / 0,020 ± 0,014 |
| n = 6, ℓ_m = 8 | 1,620 | 0,041 | 0,24 | fuori | 0,043 ± 0,027 / 0,082 ± 0,015 |
| n = 6, ℓ_m = 9 | 1,787 | 0,014 | 0,083 | fuori | 0,00 ± 0,03 / 0,035 ± 0,014 |
| n = 6, ℓ_m = 10 | 1,948 | 0,0072 | **0,043** | **0,041** | ≈ 0 / 0,019 ± 0,014 |
| n = 6, ℓ_m = 11 | 2,105 | 0,0038 | **0,023** | **0,019** | ≈ 0 / 0,006 ± 0,013 |

In M3, U(L_∞ + 3σ) < 0,05 in tutte le righe dove è calcolabile (t ≥ 1,62), anche con il termine O(a²).

**Risposta.**
- **Sotto 0,05 in tutti i modelli:** solo il raggio di **n = 6, ℓ_m = 11** (t ≈ 2,1; seme del continuo ≲ 0,02–0,025 a 3σ). Quello di **n = 6, ℓ_m = 10** (t ≈ 1,95) è al limite: 0,041–0,043 nei modelli pessimisti, margine circa 0,007. Per n = 4 il caso migliore è ℓ_m = 11, ancora a t = 1,93: 0,045 in M2, 0,17 in M1.
- **Per t ≲ 1,8** (ℓ_m ≤ 9 a n = 6, ℓ_m ≤ 10 a n = 4) il seme del continuo **non è determinato**. I modelli vanno da ≈ 0,01–0,04 (andamento dei dati, M3) a 0,08–0,7 (strada B moltiplicativa). L'incertezza onesta è un fattore ≥ 10, con il segno della deriva in discussione.
- Il modello spettrale glueball di `review-seed-certified-t22` §2.4 ([S], letto e non ricontrollato) mette e_∞ = 0,05 verso t ≈ 1,2. Se vale, tutti i raggi v2 (t ≥ 1,5) restano sotto soglia. Nessuno di questi modelli è una dimostrazione: manca la stima UV lungo il raggio (C/(B_K)).

## 5. Riproduzione e limiti

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
nice .venv/bin/python review-seed-v2/indep.py > review-seed-v2/indep.txt     # ~1 s, legge seed-v2-analysis/data_final
nice .venv/bin/python seed-v2-analysis/analyze.py seed-v2-analysis/data_final  # riproduce out_final.txt
```
La riesecuzione di `analyze.py` dà `out_final.txt` **identico** (diff vuoto). Seme RNG del bootstrap fisso (20261214). **Non verificato:**
- il codice C del Monte Carlo (heat bath / overrelaxation), oltre alla convenzione a β piccolo;
- la qualità statistica del generatore oltre i test χ² e di autocorrelazione;
- il modello glueball di t22 e i fit di `uv-perturbative`, letti e non rifatti;
- (K4) e (B_K);
- la causa dello scarto n = 4 / n = 6 in L. L'ipotesi è il forte accoppiamento sul toro di estensione 2, ed è [S].

---

## English version

# review-seed-v2 — Referee report on the "plan v2" analysis (592 SU(2) 3D MC jobs)

14 Dec 2026 · Referee: Claude Opus 5.5, independent of the author of `seed-v2-analysis/`. Labels: **[D]** proved, **[N]** numerical (Monte Carlo, block errors), **[S]** estimate or unproved scenario. This review is **not reviewed**. No commits, no files outside this folder, no workstation computation: one laptop thread, about 1 s.

Subject: `seed-v2-analysis/analyze.py` → `out_final.txt` on `seed-v2-analysis/data_final/` (list `osare-astra-6/jobs_v2_combined.txt`). Criteria: `osare-astra-6/README.md` §2, `review-continuum-dic14/README.md` §7, `osare-astra-5/README.md` §1. Independent script written from scratch (it does not import `analyze.py`): [`indep.py`](indep.py) → [`indep.txt`](indep.txt).

## 0. In brief

**All eight declared numerical verdicts are reproduced**, also with more conservative errors and quadratures (§1). They are, however, verdicts on the **numerical value of the seed** e(n; β). The hypotheses needed to use them (§2–§3) are **not checked by plan v2**. The **continuum seed** estimate (§4) is model-dependent, and the v2 data **contradict the sign** of road B between n = 4 and n = 6.

| | ℓ_m = 8 | ℓ_m = 9 | ℓ_m = 10 | ℓ_m = 11 |
|---|---|---|---|---|
| n = 4, declared | e < 0.0758 | e < 0.0758 | e < 0.05 at 3σ | e < 0.05 at 3σ |
| n = 4, referee verdict | **reliable with reservations** (only the direct route decides, margin 4.2σ) | **reliable** (two routes agree, margins 4.8σ / 7.5σ; not < 0.05) | **reliable** (L: 9.7σ; direct: 3.6σ) | **reliable** (L: 13.8σ; direct: 4.2σ) |
| n = 6, declared | e < 0.05 at 3σ | e < 0.05 at 3σ | e < 0.05 at 3σ | e < 0.05 at 3σ |
| n = 6, referee verdict | **reliable with reservations** (single route, margin 4.8σ, steep U) | **reliable** (12σ) | **reliable** (15.5σ) | **reliable** (18σ) |

"Margin kσ" = number of declared σ the upper bound can add before it touches the verdict threshold (with |trapezoid − spline| included). All rows are **[N]**. Reservation common to all rows: the 0.05 and 0.0758 thresholds are conditional (§2).

Recomputed ceilings for n = 6, U(L + 3σ + quad) [N]: declared 0.040504 / 0.014031 / 0.007225 / 0.003849; conservative (B, §1.5) **0.040993 / 0.015528 / 0.008731 / 0.004574**.

## 1. Statistics [N]

### 1.1 Data integrity and conventions
- 592/592 jobs conform: number of blocks, B, β, geometry, `.done`, therm = 2000, nor = 1, k = 0. The seeds are **all 592 distinct**: seed = chain + 1000·⌊10⁴β⌉ + 10⁹·geometry, then `seedrng` (splitmix64) in `flux-box/hb3d_aniso.c`. Chains for different nodes, volumes and routes are therefore independent. In particular the L (71–74) and direct (61–64) routes **do not share** the 8³ cube, unlike OSA6.
- p = mean of the three orientations to 7·10⁻¹³: this is the right quantity for d log Z/dβ = 3V⟨P⟩. At β = 0.125, ⟨P⟩ = 0.031234 versus I₂/I₁ = 0.031230: convention S = β Σ ½ tr U_p confirmed.
- Integrand factors rechecked [D]: 4·6n³ − 24n³ (L route: 4 log Z(n/2) − log Z(2n), equal total volume) and 2·12n³ − 24n³ (direct). Also log Z(β = 0) = 0 with normalized Haar measure.

### 1.2 Autocorrelations and thermalization
- Blocks of 1000–21000 sweeps. Lag-1 autocorrelation between blocks: mean z +0.043 ± 0.041, standard deviation 0.97, 3 of 592 cases with |z| > 3 (about 1.6 expected). **No residual autocorrelation.**
- Rebinning ×2, ×4, ×8, ×16: median error ratio 1.00 / 0.99 / 0.97 / 0.95, i.e. no growth. The "max over ×1, ×2, ×4" of `analyze.py` is already slightly conservative: σ ×8 and ×16 are ≤ the declared σ at every point.
- Thermalization (hot start, 2000 sweeps). First block versus the rest: mean z −0.05 ± 0.04 overall. By geometry: 12³ gives −0.28 ± 0.09 (3.1σ) and 8³ gives +0.19 ± 0.08 (2.5σ, the opposite sign to a transient). Effect on the integrals of dropping the first block or the first 10 %:
  - L(n = 4): +0.0015 … +0.0032 (≤ 0.5σ_L), upward;
  - L(n = 6): −0.0008 … −0.0021 (the conservative direction);
  - direct e: ≤ +0.0025.

  **Negligible for the verdicts.** The upward shift is in any case included in the conservative budget B.

### 1.3 Independence and consistency of the 4 chains
- χ² between chains per node and volume (3 dof, within-chain errors): sum **469.9 on 444 dof (p = 0.19)**. KS test on the p-values: p = 0.24. Per route: L4 1.10, D4 1.05, L6 1.04 per dof. The worst node (8³, β = 1.75, χ² = 17, p = 7·10⁻⁴) is compatible with 148 trials (global p ≈ 0.1).
- Per-chain estimates of the integral, for n = 6 at ℓ_m = 9: 0.037 / 0.060 / 0.062 / 0.070. The spread is consistent with σ: chain jackknife 0.0072 versus 0.0075 declared.

### 1.4 Independent error checks
At the plan points, relative to the declared σ, the ratios are: block bootstrap (2000 replicas) 0.96–1.02; chain bootstrap (×√(4/3)) 0.97–1.03; σ ×8 / ×16 0.95–0.99. Jackknife and per-chain spread (3 dof, very noisy) lie between 0.64 and 1.34. **The declared errors are reliable** [N].

### 1.5 Quadrature and integration from β ≈ 0
- Not-a-knot spline (the one used), natural spline, PCHIP, Akima, makima, composite Simpson plus spline, and trapezoid: same measurements, different weights. Differences from the spline:
  - L: ≤ 0.0012 for the high-order methods (natural spline, PCHIP, Akima, makima); trapezoid ≤ 0.0018. Simpson + spline reaches 0.0032, but its difference σ is ±0.0022 (noise);
  - direct e: ≤ 0.0005, except Simpson + spline (0.0023 ± 0.0037).

  High order ≤ 0.2σ; Simpson ≤ 0.5σ, noise-dominated. The differences are smaller than |trapezoid − spline| (already in the verdict) or comparable.
- Halved nodes (step 0.25): differences up to −0.0063 (n = 6). Their statistical σ, i.e. the same data with different weights, is 0.007–0.008. **They are noise, not bias.** The "dimez.nodi" column therefore does not indicate a quadrature error.
- Start from β = 0: the integrand at nodes with β ≤ 1 is compatible with zero, as strong coupling requires. χ²(g = 0) is 14.3/8 (p = 0.07) for L4, 8.5/8 for D4 and 8.6/8 for L6. These nodes nevertheless carry **26–38 %** of the variance.
  - *Suggestion:* replacing the integrand at β ≤ 1 with the strong-coupling expansion, bounded in a proved way, would cut σ by about 14–21 % with no new MC.
- Conservative budget B: σ = maximum of declared, ×8, ×16 and the two bootstraps; quad = maximum of |trapezoid − spline|, |other methods − spline|, |halved nodes| and the initial shift. Budget C: additionally σ ≥ jackknife. **Under A, B and C the verdicts stay identical** (`indep.txt` §7).

### 1.6 n = 4: consistency of the two routes
The routes use independent chains and cubes. 0 ≤ e_dir ≤ U(L) always holds [D for the exact values]:

| ℓ_m | e_dir | U(central L) |
|---|---|---|
| 8 | 0.0135 ± 0.0147 | 0.115 |
| 9 | 0.0091 ± 0.0138 | 0.036 |
| 10 | 0.0020 ± 0.0130 | 0.015 |
| 11 | −0.0022 ± 0.0124 | 0.008 |

No violation: at most −0.18σ below zero. **Consistent.** At ℓ_m = 9 the two upper bounds are almost equal (0.0504 / 0.0505), both just above 0.05. Agreement with the old OSA6 data (chains 1–4): |z| ≤ 1.35 for L and e.

## 2. Logic of the verdicts

- **Ceiling U(L) [D, given exact L and positive transfer].** Valid for **every** L < log 8/4 = 0.52, not only for L ≤ 0.147. There K = e^{4L} < 8 forces R ≤ 1 and hence Σr_i⁴ ≤ R⁴. Rechecked against the exact root of (1+R)⁴ = K(1+R⁴): the 8-step iteration of `measure.py` overestimates U by ≤ 5·10⁻¹¹ (the safe direction). The number 0.147 is just the point where **U = 0.05: h\* = 0.147490**; U = 0.0758 at h = 0.179060.
- **Where it is used.** `analyze.py` applies U to h = L + 3σ + |quad| everywhere and declares "< 0.05" only if U < 0.05. This happens only with h ≤ 0.1343 < h\* (n = 6, ℓ_m = 8 is the closest case). At n = 4, ℓ_m = 9, h = 0.1481 > h\*: the L route correctly gives only "< 0.0758". **Correct.**
- **n = 4, ℓ_m = 8.** L = 0.217 (h = 0.241, U = 0.145): the L route cannot decide and `analyze.py` marks it "indeciso". The verdict "e < 0.0758" comes **only from the direct route**, e + 3σ + quad = 0.0579 (conservative 0.0588), margin 4.2σ. **Correct.** Reservations:
  - a single measurement;
  - ℓ_m = 8 at n = 4 is at the edge of the range of `osare-astra-6` §3;
  - the direct route has twice the σ of the L route.
- **Thresholds and their hypotheses** (`osare-astra-5` §1, `check.txt`, rechecked by `review-continuum-dic14/osa5_indep.txt`).
  - e(l) ≤ 0.05 ⇒ factor q = 4. e(l) ≤ 0.0758 ⇒ **q = 512**, not 4096: 4096 is for 0.07583, and the task text should be corrected on this point.
  - Both give P3\* only **at the nodes**, at size q·l, and only if e(l_j; β_j) ≤ x **eventually along the ray**, with l_j = tβ_j integers.
  - Between nodes one needs (K4) at scale q·l (OSA5, conditional theorem) or (B_K) of CP′. For q = 512, (K4) via the zero-free disc estimate is purely asymptotic: β ≫ (2qt)³ ~ 10⁹t³ (`review-continuum-dic14` §1 (iii)).
  - Plan v2 measures **one β per ray and per n**. It therefore checks the seed value, not the "eventually" and (K4)/(B_K) hypotheses.
  - Correct label for the verdicts: "**numerical seed value below threshold [N]**", not "certified seed".
- Cosmetic detail of `analyze.py`, with no effect on the verdicts: in the n = 4 rows the "dimez.nodi" column shows only the L route (the variable `half` is not reassigned for the direct route).

## 3. Conventions relative to Theorem CP′ (`lean-pilot/` §11)

| | plan v2 (OSA5/OSA6) | CP′ |
|---|---|---|
| quantity | e(n; β) = 2F(n, 2n, 2n) − F(2n, 2n, 2n), box n × 2n × 2n against (2n)³ | δ(N³; β) = F_N − N³P (cube excess over the pressure) |
| threshold | e ≤ 0.05 (q = 4) or ≤ 0.0758 (q = 512) | δ ≤ η, η′ = η + 3K log ρ < 1/160 |
| size | t = n/β | t\* = N/β, with N = q·n ⇒ **t\* = q·t** |
| β, g² | S = βΣ½ tr U, g² = 4/β | same (`phys_gap`) |
| ℓ_m | 3.972·t·(1 + 0.9/β), a calibrated label | absent: CP′ uses the nominal t\* |

**It is not the same seed.** The v2 seed enters CP′ only through OSA5: e(n) ≤ x ⇒ δ((qn)³) ≤ 0.022/7 < 1/160 at the nodes, under the hypotheses of §2. The gap constant weakens by q: m/g² > c/(4ρ·q·t). Moreover, rows with the same ℓ_m and different n **are not on the same** CP′ ray: at ℓ_m = 8, t = 1.505 (n = 4) and 1.620 (n = 6). Even n, transfer positivity and g² = 4/β are consistent [D].

## 4. Meaning for the continuum [S]

**Direct test of road B with the v2 data [N].** L(n; β) is available at every β of the grid, so n = 4 and n = 6 can be compared, with independent data, at fixed t (`indep.txt` §10):

| comparison | L(6) − L(4) | road B prediction |
|---|---|---|
| fixed nominal t, t = 1.6 … 2.6 | **−0.032 … −0.012** (z = −3.0 … −1.5) | > 0 (the defect grows under refinement) |
| fixed ℓ_m, 8 … 12 | −0.109 … −0.030 (z down to −10) | ≈ 0 |
| fixed t_eff = n/(β − κ₁), κ₁ = 0.633 | −0.110 … −0.034 (z down to −10) | ≈ 0 (O(a²)) |

**From n = 4 to n = 6, L decreases under refinement, with the opposite sign to road B.** L(6) ≈ L(4)/2 at fixed ℓ_m. The one-loop mechanism (a β shift) does not describe L at these n. The short torus of n = 4 has extent 2, so strong coupling probably dominates. This matches the "negative first increment" of `review-seed-certified-t22/` §2.4. The ×12 and ×6 factors come from δ_G2 at ℓ_m = 8: for L they are **not supported by these data**. They remain the pessimistic scenario.

**Continuum seed on the ray t = n/β of each point** (`indep.txt` §11; ceiling U at 3σ):

| point | t | M0: no drift | M1: road B ×12.2 / ×5.9 | M2: L_∞(t) = L(6; 6/t + κ₁) | M3: L_∞ from 1/n (O(a) / O(a²)) |
|---|---|---|---|---|---|
| n = 4, ℓ_m = 8 | 1.505 | 0.058 | 0.71 | outside the data | — |
| n = 4, ℓ_m = 9 | 1.652 | 0.050 | 0.62 | outside | 0.030 ± 0.027 / 0.069 ± 0.015 |
| n = 4, ℓ_m = 10 | 1.794 | 0.024 | 0.29 | outside | 0.00 ± 0.03 / 0.034 ± 0.014 |
| n = 4, ℓ_m = 11 | 1.931 | 0.014 | 0.17 | 0.045 | ≈ 0 / 0.020 ± 0.014 |
| n = 6, ℓ_m = 8 | 1.620 | 0.041 | 0.24 | outside | 0.043 ± 0.027 / 0.082 ± 0.015 |
| n = 6, ℓ_m = 9 | 1.787 | 0.014 | 0.083 | outside | 0.00 ± 0.03 / 0.035 ± 0.014 |
| n = 6, ℓ_m = 10 | 1.948 | 0.0072 | **0.043** | **0.041** | ≈ 0 / 0.019 ± 0.014 |
| n = 6, ℓ_m = 11 | 2.105 | 0.0038 | **0.023** | **0.019** | ≈ 0 / 0.006 ± 0.013 |

In M3, U(L_∞ + 3σ) < 0.05 in every row where it can be computed (t ≥ 1.62), also with the O(a²) term.

**Answer.**
- **Below 0.05 in every model:** only the ray of **n = 6, ℓ_m = 11** (t ≈ 2.1; continuum seed ≲ 0.02–0.025 at 3σ). The ray of **n = 6, ℓ_m = 10** (t ≈ 1.95) is borderline: 0.041–0.043 in the pessimistic models, a margin of about 0.007. For n = 4 the best case is ℓ_m = 11, still at t = 1.93: 0.045 in M2, 0.17 in M1.
- **For t ≲ 1.8** (ℓ_m ≤ 9 at n = 6, ℓ_m ≤ 10 at n = 4) the continuum seed is **not determined**. The models range from ≈ 0.01–0.04 (the data trend, M3) to 0.08–0.7 (multiplicative road B). The honest uncertainty is a factor ≥ 10, with the sign of the drift in question.
- The glueball spectral model of `review-seed-certified-t22` §2.4 ([S], read and not rechecked) puts e_∞ = 0.05 near t ≈ 1.2. If it holds, every v2 ray (t ≥ 1.5) stays below threshold. None of these models is a proof: the UV estimate along the ray (C/(B_K)) is missing.

## 5. Reproduction and limits

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
nice .venv/bin/python review-seed-v2/indep.py > review-seed-v2/indep.txt     # ~1 s, reads seed-v2-analysis/data_final
nice .venv/bin/python seed-v2-analysis/analyze.py seed-v2-analysis/data_final  # reproduces out_final.txt
```
Rerunning `analyze.py` gives an **identical** `out_final.txt` (empty diff). Fixed bootstrap RNG seed (20261214). **Not verified:**
- the C code of the Monte Carlo (heat bath / overrelaxation), beyond the small-β convention;
- the statistical quality of the generator beyond the χ² and autocorrelation tests;
- the glueball model of t22 and the fits of `uv-perturbative`, read and not redone;
- (K4) and (B_K);
- the cause of the n = 4 / n = 6 gap in L. The hypothesis is strong coupling on the extent-2 torus, and it is [S].
