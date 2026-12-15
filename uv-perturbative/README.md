# uv-perturbative — Il difetto a taglia fisica fissa all'ordine g²: (H⁺) quantitativa

14 dicembre 2026 · Agente Claude Opus 5.5 · **Non rivisto.** Etichette: **[D]** dimostrato (qui o nella fonte citata), **[K]** letto in una fonte, **[N]** numerico, **[S]** stima o ipotesi standard non dimostrata, **[C]** aperto. Nessun file fuori da questa cartella è stato modificato; nessun Monte Carlo nuovo: i dati sono letti da `coverage-map/`, `osare-astra-6/`, `rupture/`, `montecarlo-flux/`.

## 0. Esito in breve

1. **Il termine a un loop è uno spostamento di β [K+S].** In 3D l'unico effetto O(a) è la rinormalizzazione finita del coupling. Per SU(2) puro, β = 4/(g²a) + κ₁ con **κ₁ = 0,6334** (Moore, hep-lat/9709053, eq. (25)). La formula di Moore riproduce i suoi valori (80), (88), (94) a 4 cifre [N]. Le parti estensive si cancellano esattamente in e, δ, L e D_L [D]. Quindi X(n;β) = X_∞(t_eff) + O(a²), con t_eff = n/(β − κ₁) [S, Symanzik].
2. **Forma di ε_j [D dato 1].** ε_j = X(2n;2β) − X(n;β) = **C(t)·g_j² + O(g_j⁴, N_j⁻²)**, con g_j² = 4/β_j e **C(t) = (κ₁/8)·t·|X_∞′(t)|**. Il segno è **positivo** se X_∞ decresce in t: il difetto cresce raffinando e il continuo si raggiunge dal basso. La serie è geometrica, Σ_{j≥J} ε_j ≈ 2ε_J. Se X_∞ è convessa vale il maggiorante Σ_{j≥J} ε_j ≤ κ₁ t|X_∞′(t)|/(β_J − κ₁). A t piccolo, con e_∞ ≈ log(1/t), si ha C_e → κ₁/8 = 0,079 e C_{D₂} → 7κ₁/8 [S]. Controllo 2D esatto: il meccanismo è confermato a 10⁻⁴ [D+N].
3. **I dati lo confermano in segno e ordine di grandezza [N].** «δ_G2 piatto da n = 4 a 12» vale a ℓ_m fisso. ℓ_m contiene già il fattore (1 + 0,9/β), cioè proprio questo termine. **A t nominale fisso** gli stessi dati crescono molto raffinando: 4→8 a t ≈ 1,505 dà +0,0207 ± 0,0011 (δ × 3,8); 6→12 a t ≈ 1,78 dà +0,0068 ± 0,0011. Il fit di κ dalla dipendenza da n:
   - δ_G2: **0,638 [0,630; 0,645]** nella forma n/(β − κ), contro κ₁ = 0,633;
   - δ_G2, varianti di modello: 0,43 con un termine c/n² e 0,99 nella forma (1 + κ/β);
   - D₂ periodico: 0,48 ± 0,03.

   κ = 0 è escluso (χ² 5741 contro 70 su 10 punti). I χ²/gdl sono 3–11, quindi le barre sono solo statistiche e κ_eff ∈ [0,3; 1,0] dipende dal modello. Compatibile con C·g²; il coefficiente non è isolabile a β ≤ 6,75.
4. **Il margine del seme non è piccolo [N/S].** Sul raggio a t fisso la somma Σ_j ε_j è tutta la deriva O(a). Dal seme a ℓ_m = 8, la δ_G2 del continuo vale ×12 il seme a n₀ = 4 (Σε = 0,075), ×5,9 a n₀ = 6 e ×2,7 a n₀ = 12. In altre parole, i semi a ℓ_m = 8 hanno come limite continuo ℓ_m^∞ = 3,972·t = 6,0–7,1, sotto il bordo di U (≈ 8). Per atterrare a ℓ_m^∞ = 8 il seme va certificato a ℓ_m nominale 9,2 (n₀ = 12) … 11,6 (n₀ = 4). In alternativa si usano raggi migliorati β_j = N_j/t + κ₁: la deriva residua è ×0,5–1,6, dipendente dal modello [S].
5. **Verso una prova [K/C].** (H⁺) con ε_j sommabili segue da una stima di velocità |X(N;β) − X_∞(N/β)| ≤ C·β^{−θ}, θ > 0, a t in un compatto. Nella bozza SA la Prop. C-361-13(b), da (M4)(ii) e C-361-13(a), dà proprio (H) bilaterale per il numero del cubo X_K = D_L, con θ = 1/10, condizionale al Teorema D (stabilità UV). Mancano quattro cose:
   - la stessa stima per le scatole n×2n×2n e per i tori con twist (e, δ_G);
   - fattore di blocco L ≥ 13 invece di 2;
   - costanti esplicite: soglie K_bf ~ exp(ℓ³);
   - il coefficiente a un loop come termine principale.

   Quest'ultimo servirebbe per un margine quantitativo. Il termine κ₁ (θ = 1) sta dentro il resto L^{−K/10} di SA: nessuna contraddizione.

## 1. Convenzioni

- SU(2) di Wilson 3D, Haar di probabilità, S = β Σ_p (1 − ½ tr U_p). Coupling reticolare g² := g₀² = 4/β. Taglia fisica nominale t = n/β, con ℓg² = 4t. In `coverage-map/twistlib.py` la taglia calibrata è ℓ_m = 3,972·t·(1 + 0,9/β).
- Grandezze X (tutte con la stessa β sui due tori, quindi il bulk si cancella esattamente [D]):
  - **e(n;β)** = 2 log Z(n×2n×2n) − log Z((2n)³), convenzione OSA6 di `review-continuum-dic14/` §7;
  - **L** = log Z(n/2×(2n)²) − ¼ log Z((2n)³), con e ≤ 2s ≤ U(L);
  - **δ_G** = 1 − Z_tw/Z (twist G1 = n³, G2 = n×2n×n), da `coverage-map/`;
  - **D₂** = 8 log Z(n³) − log Z((2n)³) (Δ periodico);
  - **δ** = F − n³P.
- Raggio: N_j = 2^j N₀ e β_j = N_j/t, quindi g_j² = 4t/N_j si dimezza a ogni passo. Incremento ε_j := X(N_{j+1};β_{j+1}) − X(N_j;β_j). Il Lean `ContinuumCP.lean`, `one_cutoff`, chiede ε_j ≥ 0 sommabili e y_{k₁} + Σ_{j≥k₁} ε_j < c.

## 2. Calcolo a un loop

### 2.1 Perché all'ordine g²a conta solo il coupling [D/S]
- **Bulk [D].** Termini estensivi in log Z, a ogni ordine (a⁻³, g²a⁻², g⁴a⁻¹, g⁶ log a, …): stessa β e stesso volume totale (2·4n³ = 8n³; 8·n³ = (2n)³), quindi si cancellano **esattamente** in e, L, D₂ e δ.
- **Teoria efficace di Symanzik [S, standard, non dimostrata non perturbativamente].** Il reticolo equivale alla teoria continua con operatori locali gauge-invarianti e pari per parità. In 3D (A di dimensione 1):
  - dimensione 4: solo tr F², con coefficiente 1/g² + c₁a + c₂g²a² + …;
  - dimensione 5: nessun operatore (Chern–Simons è dispari ed è di dimensione 3);
  - dimensione 6: termini O(a²).

  Sul toro periodico non ci sono controtermini di bordo. Dunque **l'unico effetto O(a) è g² → g²_eff**, cioè β → β − κ₁ − κ₂/β − …. Il conteggio delle potenze per lo stesso schema è in Moore §2 [K].
- **Costante [K].** Moore, eq. (25), letta in `hep-lat/9709053` (PDF aperto), senza le parentesi dei campi di Higgs come prescrive il testo dopo l'eq. (30). Ne segue Z_g⁻¹ − 1 = (g²a/4π)[2π(2N²−3)/(9N) + N(37ξ/12 − π/9)], con ξ = 0,152859325. Dall'azione (23), β = 2N/(Z_g g²a). Quindi:
  - **SU(2): κ₁ = 0,633383**; SU(3): 1,8418;
  - con le parentesi di Higgs la stessa formula riproduce 0,6674, 1,3299 e 2,4535, contro i valori (80), (88), (94) del lavoro (0,6674, 1,3299, 2,454) [N].
  - Confronto con le calibrazioni empiriche del progetto, lette asintoticamente: glueball 0,9/β → κ = 0,90; Teper eq. 67 (stringa) → κ = 0,686; campo medio β⟨u_p⟩ → κ = 1. Solo κ₁ è derivato; gli altri assorbono O(β⁻²) e O(a²).

### 2.2 Forma di ε_j [D, data la forma di Symanzik]
Si pone X(n;β) = X_∞(t_eff) + R, con t_eff = n/(β − κ₁) = t(1 + κ₁/β + O(β⁻²)) e R = O(β⁻², n⁻²). Lungo il raggio t_eff(2n,2β) − t_eff(n,β) = −nκ₁/((2β−κ₁)(β−κ₁)). Quindi

> **ε_j = C(t)·g_j² + O(g_j⁴) + O(N_j⁻²),  C(t) = (κ₁/8)·t·|X_∞′(t)|,  g_j² = 4/β_j.**

- **Segno:** ε_j > 0 se X_∞ decresce in t. Questo vale per e, L, δ e δ_G alle taglie di interesse [N].
- **Somma:** Σ_{j≥J} ε_j = X_∞(t) − X(N_J;β_J) ≈ 2ε_J = κ₁ t|X_∞′(t)|/β_J. Se X_∞ è convessa e decrescente, il maggiorante esatto (nel modello) è **Σ_{j≥J} ε_j ≤ κ₁ t|X_∞′(t)|/(β_J − κ₁)**. La linearizzazione al punto finale sovrastima.
- **Forma operativa:** ε_j ≈ (κ₁/2)·∂_βX(N_j;β_j) a n fisso. Per e, OSA6 dà ∂_β e = 24n³(P_n − P_{2n}), quindi **ε_j ≈ 12κ₁ n³ (P_n − P_{2n}) = 7,60·n³·ΔP**. È una grandezza misurabile con le placchette già prodotte.
- **Dipendenza da t:**
  - a t grande X_∞ ≈ A e^{−λℓ_m}, quindi C(t) ≈ (κ₁/8)·λℓ_m^∞·X_∞(t), con λℓ_m^∞ ≈ 8–12 per δ_G2 a t = 1,5–2,25;
  - a t piccolo vedi §2.3.

### 2.3 Modi zero e olonomie
- **A n fisso, β → ∞ [D, `monotonicity-cert/` r. 55 e 70–80].** log Z = −(3V−1) log β + log A_V + o(1). Il luogo piatto ha dimensione 5 (triple commutanti di olonomie con un asse comune). Le direzioni normali sono 6V − 2; i punti centrali (quartici) danno solo correzioni. Ogni toro porta quindi **+log β non estensivo**: e(n;β) = log β + O_n(1) e D₂ = 7 log β + O_n(1). Questo regime è la scatola piccola, t = n/β → 0.
- **A t fisso [S].** Le olonomie (toreleoni, modi a impulso zero) vivono alla scala della scatola, con coupling adimensionale g²ℓ = 4t = O(1). Sono non perturbative e appartengono a X_∞(t), non agli effetti di cutoff. Il trattamento standard è l'hamiltoniana efficace dei modi costanti di Lüscher (Nucl. Phys. B219, 1983) [citata a memoria] e la rassegna di van Baal, «QCD in a finite volume», hep-ph/0008206 [K, abstract letto]. I modi UV si integrano in un fondo di olonomia qualunque. A un loop il determinante gaussiano attorno a una connessione piatta ha artefatti O(a²), visti numericamente come n⁻² nel gaussiano di `continuum-hplus/` §3 e §4. L'O(a) entra solo con le interazioni (tadpole, polarizzazione), cioè **solo via g²_eff**. Per Symanzik vale anche per il settore delle olonomie: la loro misura vede la stessa g²_eff.
- **Coerenza e limite t → 0 [S].** Perché e dipenda solo da t, il log β per toro deve combinarsi in log(1/(g²_eff ℓ)). Allora e_∞(t) = log(1/t) + c + o(1) e **C_e(t) → κ₁/8 = 0,0792**, cioè ε_j → 0,317/β_j. Allo stesso modo C_{D₂} → 7κ₁/8 = 0,554. A n fisso ne seguirebbe e(n;β) = log(β − κ₁) − log n + c + …, quindi un coefficiente di 1/β → −κ₁ per n grande: è un controllo MC possibile, ma costoso (servirebbe ΔP a 10⁻⁶).
- **Controllo esatto in 2D [D+N]** (`kappa_oneloop.py` §3). Per SU(2) 2D sul toro, Z = Σ_j (I_{2j+1}(β)/I₁(β))^A, che include tutta la somma sulle olonomie. Asintoticamente, dalla serie di Bessel, ln(I_ν/I₁) = −(ν²−1)/(2(β − ½)) + O(β⁻³), quindi κ_2D = ½ (il campo medio darebbe 3/2). Per τ = 0,25, 0,5 e 1, con A da 8 a 8192:
  - ε_j/[(3/4)κ τ|e′|/β] = 0,72–0,91 (A = 8) → 0,9999 (A = 8192), mentre il campo medio dà rapporti verso 1/3;
  - lo spostamento β → β − ½ riduce e − e_∞ da ~1/β a ~1/β².

### 2.4 Quale margine deve avere il seme [D dato 2.2 / N]
La Lean `one_cutoff` chiede y_{k₁} + Σ ε < c. Con ε_j ≥ 0 tutti dello stesso segno, la condizione equivale in pratica a **X_∞(t) < c**: il seme deve assorbire tutta la deriva O(a), non un resto piccolo. In forma moltiplicativa, il margine è M = X_∞(t)/X(n₀;β₀) ≈ exp[λ·ℓ_m^∞·κ₁/(β₀ − κ₁)], con λ = |d ln X/dℓ_m| ≈ 1,3–1,6 (δ_G2). Numeri in §3.3.

## 3. Controllo numerico [N]

Script `twist_fit.py` → `out_twist_fit.txt` e `defect_check.py` → `out_defect_check.txt`. I dati sono letti senza modifiche.

### 3.1 κ dalla dipendenza da n a taglia fissa (δ_G, `coverage-map/map7_deltas.json`, punti con δ > 3σ)

| dati | modello | κ (Δχ² = 1) | χ²/gdl | χ²(κ = 0) | χ²(κ₁ = 0,633) |
|---|---|---|---|---|---|
| G2, n = 4, 6, 8, 12 (10 punti) | M1: ln δ quadratico in n/(β−κ) | **0,638 [0,630; 0,645]** | 69,6/6 | 5741 | 69,8 |
| idem | M2: x = (n/β)(1 + κ/β) | 0,985 [0,968; 1,003] | 43,2/6 | 5741 | 516 |
| idem | M1 + c/n² | 0,425 [0,393; 0,458] | 31,0/5 | 126 | 66,7 |
| G1, n = 4, 6, 8 (8 punti) | M1 / M2 / M1 + c/n² | 0,655 / 1,023 / 0,313 | 61/4, 42/4, 23/3 | 3096 | 64,5 |
| D₂ periodico, n ≥ 3 (8 punti) | M1 | 0,480 [0,450; 0,515] | 12,5/4 | 173 | 30,5 |

Con n = 3 incluso i fit sono pessimi (χ² ≈ 2600–3100 su 14–15 gdl): n = 3 (β = 1,3–3,7) è fuori dal regime descritto. **Lettura:** κ = 0, cioè «nessun termine O(a)» o «piatto a t nominale», è escluso in modo netto. Il termine di ordine g² c'è, con κ_eff fra 0,3 e 1,0 secondo come si modellano O(β⁻²) e O(n⁻²). Il valore a un loop 0,633 sta dentro questa forchetta ed è il migliore nel modello più semplice. Le barre vanno gonfiate di √(χ²/gdl) ≈ 2–3,4, perché sono solo statistiche e il modello quadratico non basta.

### 3.2 Coppie a t quasi uguale (nessun fit)

| passo | t | δ_G2 grosso | δ_G2 fine | incremento |
|---|---|---|---|---|
| 2 → 4 | 1,502 / 1,505 | 0,0798 ± 0,0009 (β = 1,33) | 0,00749 ± 0,00025 | −0,0723 ± 0,0010 |
| 3 → 6 | 1,414 / 1,448 | 0,02078 ± 0,00052 | 0,02753 ± 0,00031 | +0,0067 ± 0,0006 |
| **4 → 8** | 1,505 / 1,507 | 0,00749 ± 0,00025 | 0,02817 ± 0,00109 | **+0,0207 ± 0,0011** |
| 4 → 8 | 1,652 / 1,692 | 0,00174 ± 0,00024 | 0,00678 ± 0,00100 | +0,0050 ± 0,0010 |
| **6 → 12** | 1,787 / 1,777 | 0,00047 ± 0,00027 | 0,00724 ± 0,00107 | **+0,0068 ± 0,0011** |

Da n = 3–4 in poi gli incrementi sono positivi e grandi, come predetto. A 4→8, t = 1,505, il modello κ₁ dà +0,0213. Ma il fit usa quegli stessi punti, quindi questo non è un test indipendente. Il passo 2→4 (β < 1,6, accoppiamento forte) ha segno opposto: è fuori dal regime perturbativo.

### 3.3 Deriva lungo il raggio e margine del seme (G2, M1 con κ₁) [N/S]

| seme (n₀, β₀) | t | ℓ_m seme | ℓ_m^∞ = 3,972t | δ seme (fit) | δ_∞(t) | ×  | Σ_j ε_j | β_jε_j per j = 0…4 |
|---|---|---|---|---|---|---|---|---|
| (4; 2,6585) | 1,5046 | 8,00 | 5,98 | 0,0067 | 0,082 | 12,2 | 0,075 | 0,057 → 0,19 |
| (6; 3,7032) | 1,6202 | 8,00 | 6,44 | 0,0075 | 0,045 | 5,9 | 0,037 | 0,046 → 0,115 |
| (12; 6,7525) | 1,7771 | 8,00 | 7,06 | 0,0073 | 0,019 | 2,7 | 0,012 | 0,033 → 0,056 |
| (4; 2,0) | 2,0 | 11,52 | 7,94 | 4·10⁻⁵ | 0,0059 | 152 | 0,0059 | 0,0015 → 0,018 |

- C(t) per δ_G2 (κ₁): t = 1,5: 0,053; t = 1,75: 0,0165; t = 2,0: 0,0050; t = 2,25: 0,0015.
- Il regime lineare β_jε_j ≈ 4C si raggiunge solo per β ≳ 20–40. A β ≈ 3–7 l'incremento è più piccolo del lineare, perché X_∞ è convessa.

**Dove mettere il seme** (raggi con ℓ_m^∞ fissato):

| ℓ_m^∞ | n₀ | β₀ | ℓ_m nominale del seme (0,9/β) | con κ₁: 3,972·n₀/(β₀ − κ₁) |
|---|---|---|---|---|
| 8 | 4 | 1,986 | 11,63 | 11,75 |
| 8 | 6 | 2,979 | 10,42 | 10,16 |
| 8 | 8 | 3,972 | 9,81 | 9,52 |
| 8 | 12 | 5,958 | 9,21 | 8,95 |
| 9 | 12 | 5,296 | 10,53 | 10,22 |

**Raggi migliorati** β_j = N_j/t_eff + κ₁ (`out_twist_fit.txt` §E) [S]. Nei modelli alternativi M2 e M1 + c/n² la deriva residua da seme a continuo è ×1,46–1,64 (M2) o ×0,47–0,70 (M1 + c/n²), contro ×2,7–12 dei raggi non migliorati. L'incertezza residua è O(β⁻², n⁻²) e dipende dal modello.

### 3.4 e, L (OSA6) e D₂
- **OSA6, n = 4 → 6 allo stesso t:**
  - L, t = 2,0: osservato +0,025 ± 0,036; predetto +0,036 ± 0,033 (κ₁) o +0,056 ± 0,030 (κ = 0,9);
  - L, t = 2,5: +0,024 ± 0,033 contro +0,016 ± 0,028;
  - e: errori ±0,15, nessuna informazione;
  - a t = 1,6 il punto n = 6 cade fuori dall'intervallo n = 4 in t_eff.

  Compatibile, non discriminante.
- **D₂ periodico a t = 1:** n = 3, 4, 5 danno 2,12 / 2,63 / 3,27; incrementi +0,51 ± 0,08 e +0,64 ± 0,14, positivi. Il fit con κ₁ dà 2,03 / 2,80 / 3,33. L'estrapolazione D₂,∞(1) ≈ 6 [S] è comunque lontanissima da ogni soglia.

### 3.5 Verdetto
La pendenza osservata **è compatibile con C·g²** in segno e ordine di grandezza, e il κ_eff misurato contiene κ₁. **La piattezza di δ_G2 a ℓ_m fisso è la conferma**, non l'assenza, del termine g²: ℓ_m ingloba il fattore 1 + 0,9/β. Il coefficiente preciso non è separabile da O(β⁻²) e O(a²) a β ≤ 6,75 [N].

## 4. Verso una prova

**Che cosa basta [D].** Sia I un compatto di t. Basta uno dei due enunciati seguenti.
- **(UV-θ)** Per X ∈ {e, δ, δ_G, D_L} esistono X_∞, C_I, θ > 0 e β_I tali che |X(N;β) − X_∞(N/β)| ≤ C_I β^{−θ} per N/β ∈ I e β ≥ β_I. Da qui ε_j ≤ 2C_I β_j^{−θ}, geometrica, con Σ_{j≥J} ε_j ≤ 2C_I β_J^{−θ}/(1 − 2^{−θ}). Questo è (H⁺) con ε_j sommabili, anzi (H).
- **(UV-θ)⁺** La sola forma unilaterale X(2N;2β) − X(N;β) ≤ C_I β^{−θ}.

Il calcolo a un loop dice che θ = 1 è il valore vero, con C_I ≈ κ₁ t|X_∞′(t)|. Per un margine **quantitativo** servirebbe la forma migliorata |X(N;β) − X_∞(N/(β − κ₁))| ≤ C(β⁻² + N⁻²) con costanti esplicite a β ≈ 3–12.

**Che cosa dà SA [K, bozza non rivista; `sa-3d/src/YM3_II.tex`].** Nella bozza la retta di un'etichetta è β = L^K·b (r. 26124), cioè il nostro raggio a t fisso senza spostamento; X_K = D_L è il «numero del cubo» (r. 26129).
- (M4)(ii) (r. 26292 e seguenti): |log Z_{K+1,ℓ} − log Z_{K,ℓ} − 𝔎_K(ℓ,b)| ≤ 𝔬_K, con 𝔎_K «a sum of local vacuum constants» e 𝔬_K ≤ C_bf ℓ³K^{p₀}L^{−K/10} per K ≥ K_bf(ℓ, J).
- C-361-13(a) (r. 26743–26752): le costanti locali sui tori ℓ e Lℓ sono uguali «on every region that lifts to both». L'errore su L³𝔎_K − 𝔎_K(Lℓ) è C(Lℓ)³exp[−κ₁′ℓL^{⌈K/1260⌉}].
- C-361-13(b): Σ_{k≥K}|X_{k+1} − X_k| ≤ η_K.

È esattamente (UV-θ) per D_L con **θ = 1/10**, quindi (H) bilaterale, **condizionale** al Teorema D (stabilità UV di tipo Bałaban: piccolo e grande campo, calibrazione (k0)–(k6)). È coerente con il nostro conto: l'effetto κ₁, ~L^{−K}, sta dentro L^{−K/10}. Con rette spostate β = L^K b + κ₁ il resto vero sarebbe O(L^{−2K}).

**Che cosa manca, in modo preciso [C].**
1. La stessa catena (M4)(ii) + C-361-13(a) per le scatole periodiche **n×2n×2n** (per e e L) e per i **tori con twist** (δ_G). L'argomento di località di (a) non usa la forma cubica, ma va riscritto.
2. Il **fattore di blocco**: SA usa L dispari ≥ 13 (r. 1296). Il raggio deve essere N_j = 13^j N₀, oppure va rifatta la costruzione per L = 2. Per (H⁺) non è un problema; per CP il ρ = N_{k+1}/N_k entra nella costante del gap.
3. **Costanti esplicite.** K_bf dipende da ℓ tramite exp[(…)ℓ³] (testo dopo (M4)(ii)). Senza numeri il risultato dà la sommabilità ma nessun margine a β ≈ 3–12.
4. Per il margine, il **coefficiente principale**: identificare in Bałaban/SA il termine O(a) come κ₁·∂_t X_∞. Questo richiede il controllo di ∂_t X_∞, una grandezza non perturbativa alla scala della scatola. Si può maggiorare con dati certificati di ∂_βX = 24n³(P_n − P_{2n}) tramite la forma operativa di §2.2.

Su Bałaban (CMP 102, 1985, Teor. 1) mi baso sulla lettura in `continuum-hplus/` §2, che non ho riaperto. Le stime valgono per la partizione normalizzata, e la normalizzazione E contiene i termini perturbativi e gaussiani. Il passo mancante «controllare L³E_N − E_{LN}» è proprio il luogo dove vive il termine κ₁ di questo calcolo: la parte estensiva si cancella, e lo spostamento di coupling è il primo resto non estensivo.

**Enunciato che chiuderebbe (H⁺) [C].** Si richiede (M4)(ii) + C-361-13(a) di SA, cioè il confronto a un passo di cutoff modulo costanti locali di vuoto, uguali sui sollevamenti comuni, con resto ≤ Cℓ³L^{−θK}. Deve valere per i tori periodici cubici, rettangolari (1,2,2) e con twist, sull'intervallo di etichette b ∈ [4/t₂, 4/t₁]. Ne segue (H) per D_L, e, L e δ_G, con ε_K ≤ C′L^{−θK} sommabili. Per l'uso quantitativo in CP′ serve in più la versione con costanti esplicite e β spostato di κ₁.

## 5. Limiti e cosa NON è verificato
- La forma di Symanzik X = X_∞(t_eff) + O(a²) è un'ipotesi [S]: standard in teoria delle perturbazioni, non dimostrata qui né in fonti lette, salvo il caso 2D esatto.
- κ₁ è preso da Moore [K]. Ho riprodotto i suoi numeri dalla sua formula ma non ho rifatto i diagrammi. Il calcolo indipendente del coefficiente 1/β di e(n;β) a n fisso (→ −κ₁) non è stato fatto.
- Il limite e_∞ ≈ log(1/t) e C → κ₁/8 a t piccolo sono [S], perché scambiano i limiti.
- I fit di §3 hanno χ²/gdl = 3–11 e barre solo statistiche. Le estrapolazioni a δ_∞(t) usano il modello quadratico entro l'intervallo dei dati in t_eff (1,46–2,8). Il margine ×12 dipende da questo.
- Dati e ed L di OSA6 troppo rumorosi per un test. Nessun MC nuovo; nessun certificato.

## 6. File e riproduzione

| file | contenuto |
|---|---|
| `kappa_oneloop.py` → `out_kappa_oneloop.txt` | κ₁ da Moore (25) con controlli (80), (88), (94); confronto con le calibrazioni; controllo 2D esatto |
| `twist_fit.py` → `out_twist_fit.txt` | fit di κ da δ_G2 e δ_G1; coppie a t uguale; deriva sul raggio; posizione del seme; raggi migliorati |
| `defect_check.py` → `out_defect_check.txt` | e ed L (OSA6) a t fisso; D₂ periodico |

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
nice -n 10 .venv/bin/python -B uv-perturbative/kappa_oneloop.py > uv-perturbative/out_kappa_oneloop.txt
nice -n 10 .venv/bin/python -B uv-perturbative/twist_fit.py     > uv-perturbative/out_twist_fit.txt
nice -n 10 .venv/bin/python -B uv-perturbative/defect_check.py  > uv-perturbative/out_defect_check.txt
```
Ogni script gira in meno di 5 s su un thread del portatile.

Fonti aperte: [Moore, hep-lat/9709053](https://arxiv.org/abs/hep-lat/9709053), PDF, eq. (23), (25), (48), (80), (88), (94); [van Baal, hep-ph/0008206](https://arxiv.org/abs/hep-ph/0008206), solo l'abstract. A memoria, non riaperti: Lüscher, Nucl. Phys. B219 (1983) 233; Symanzik, programma di miglioramento.

---

## English version

# uv-perturbative — The fixed-physical-size defect at order g²: quantitative (H⁺)

14 December 2026 · Agent Claude Opus 5.5 · **Not reviewed.** Labels: **[D]** proved (here or in the cited source), **[K]** read in a source, **[N]** numerical, **[S]** estimate or standard unproved assumption, **[C]** open. No file outside this folder was modified; no new Monte Carlo. Data are read from `coverage-map/`, `osare-astra-6/`, `rupture/`, `montecarlo-flux/`.

## 0. In brief

1. **The one-loop term is a shift of β [K+S].** In 3D the only O(a) effect is the finite renormalization of the coupling. For pure SU(2), β = 4/(g²a) + κ₁ with **κ₁ = 0.6334** (Moore, hep-lat/9709053, Eq. (25)). Moore's formula reproduces his values (80), (88), (94) to 4 digits [N]. Extensive parts cancel exactly in e, δ, L and D_L [D]. Hence X(n;β) = X_∞(t_eff) + O(a²), with t_eff = n/(β − κ₁) [S, Symanzik].
2. **Form of ε_j [D given 1].** ε_j = X(2n;2β) − X(n;β) = **C(t)·g_j² + O(g_j⁴, N_j⁻²)**, with g_j² = 4/β_j and **C(t) = (κ₁/8)·t·|X_∞′(t)|**. The sign is **positive** if X_∞ decreases in t: the defect grows under refinement and the continuum is approached from below. The series is geometric, Σ_{j≥J} ε_j ≈ 2ε_J. If X_∞ is convex, the bound Σ_{j≥J} ε_j ≤ κ₁ t|X_∞′(t)|/(β_J − κ₁) holds. At small t, with e_∞ ≈ log(1/t), C_e → κ₁/8 = 0.079 and C_{D₂} → 7κ₁/8 [S]. Exact 2D check: the mechanism is confirmed to 10⁻⁴ [D+N].
3. **The data confirm it in sign and order of magnitude [N].** "δ_G2 flat from n = 4 to 12" holds at fixed ℓ_m. ℓ_m already contains the factor (1 + 0.9/β), which is exactly this term. **At fixed nominal t** the same data grow strongly under refinement: 4→8 at t ≈ 1.505 gives +0.0207 ± 0.0011 (δ × 3.8); 6→12 at t ≈ 1.78 gives +0.0068 ± 0.0011. Fitting κ from the n-dependence:
   - δ_G2: **0.638 [0.630, 0.645]** in the form n/(β − κ), against κ₁ = 0.633;
   - δ_G2, model variants: 0.43 with a c/n² term and 0.99 in the form (1 + κ/β);
   - periodic D₂: 0.48 ± 0.03.

   κ = 0 is excluded (χ² 5741 against 70 on 10 points). χ²/dof is 3–11, so the bars are statistical only and κ_eff ∈ [0.3, 1.0] depends on the model. Compatible with C·g²; the coefficient cannot be isolated at β ≤ 6.75.
4. **The seed margin is not small [N/S].** On a fixed-t ray, the sum Σ_j ε_j is the whole O(a) drift. From the ℓ_m = 8 seed, the continuum δ_G2 is ×12 the seed at n₀ = 4 (Σε = 0.075), ×5.9 at n₀ = 6 and ×2.7 at n₀ = 12. In other words, the ℓ_m = 8 seeds have continuum limit ℓ_m^∞ = 3.972·t = 6.0–7.1, below the U edge (≈ 8). To land at ℓ_m^∞ = 8 the seed must be certified at nominal ℓ_m 9.2 (n₀ = 12) … 11.6 (n₀ = 4). Alternatively one uses improved rays β_j = N_j/t + κ₁: the residual drift is ×0.5–1.6, model-dependent [S].
5. **Towards a proof [K/C].** (H⁺) with summable ε_j follows from a rate bound |X(N;β) − X_∞(N/β)| ≤ C·β^{−θ}, θ > 0, for t in a compact set. In the SA draft, Prop. C-361-13(b), from (M4)(ii) and C-361-13(a), gives exactly two-sided (H) for the cube number X_K = D_L, with θ = 1/10, conditional on Theorem D (UV stability). Four things are missing:
   - the same estimate for n×2n×2n boxes and for twisted tori (e, δ_G);
   - blocking factor L ≥ 13 instead of 2;
   - explicit constants: thresholds K_bf ~ exp(ℓ³);
   - the one-loop coefficient as the leading term.

   The last item would be needed for a quantitative margin. The κ₁ term (θ = 1) lies inside SA's L^{−K/10} remainder: no contradiction.

## 1. Conventions

- 3D SU(2) Wilson, probability Haar measure, S = β Σ_p (1 − ½ tr U_p). Lattice coupling g² := g₀² = 4/β. Nominal physical size t = n/β, with ℓg² = 4t. In `coverage-map/twistlib.py` the calibrated size is ℓ_m = 3.972·t·(1 + 0.9/β).
- Quantities X (all at the same β on both tori, so the bulk cancels exactly [D]):
  - **e(n;β)** = 2 log Z(n×2n×2n) − log Z((2n)³), OSA6 convention of `review-continuum-dic14/` §7;
  - **L** = log Z(n/2×(2n)²) − ¼ log Z((2n)³), with e ≤ 2s ≤ U(L);
  - **δ_G** = 1 − Z_tw/Z (twist G1 = n³, G2 = n×2n×n), from `coverage-map/`;
  - **D₂** = 8 log Z(n³) − log Z((2n)³) (periodic Δ);
  - **δ** = F − n³P.
- Ray: N_j = 2^j N₀ and β_j = N_j/t, so g_j² = 4t/N_j halves at each step. Increment ε_j := X(N_{j+1};β_{j+1}) − X(N_j;β_j). The Lean `ContinuumCP.lean`, `one_cutoff`, requires summable ε_j ≥ 0 and y_{k₁} + Σ_{j≥k₁} ε_j < c.

## 2. One-loop computation

### 2.1 Why only the coupling matters at order g²a [D/S]
- **Bulk [D].** Extensive terms in log Z, at every order (a⁻³, g²a⁻², g⁴a⁻¹, g⁶ log a, …): same β and same total volume (2·4n³ = 8n³; 8·n³ = (2n)³), so they cancel **exactly** in e, L, D₂ and δ.
- **Symanzik effective theory [S, standard, not proved non-perturbatively].** The lattice equals the continuum theory plus local gauge-invariant parity-even operators. In 3D (A of dimension 1):
  - dimension 4: only tr F², with coefficient 1/g² + c₁a + c₂g²a² + …;
  - dimension 5: no operator (Chern–Simons is odd and of dimension 3);
  - dimension 6: O(a²) terms.

  On the periodic torus there are no boundary counterterms. So **the only O(a) effect is g² → g²_eff**, i.e. β → β − κ₁ − κ₂/β − …. Power counting for the same scheme is in Moore §2 [K].
- **Constant [K].** Moore, Eq. (25), read in `hep-lat/9709053` (PDF opened), without the Higgs brackets as prescribed in the text after Eq. (30). This gives Z_g⁻¹ − 1 = (g²a/4π)[2π(2N²−3)/(9N) + N(37ξ/12 − π/9)], with ξ = 0.152859325. From the action (23), β = 2N/(Z_g g²a). Hence:
  - **SU(2): κ₁ = 0.633383**; SU(3): 1.8418;
  - with the Higgs brackets the same formula reproduces 0.6674, 1.3299 and 2.4535, against the paper's values (80), (88), (94) (0.6674, 1.3299, 2.454) [N].
  - Comparison with the project's empirical calibrations, read asymptotically: glueball 0.9/β → κ = 0.90; Teper Eq. 67 (string) → κ = 0.686; mean field β⟨u_p⟩ → κ = 1. Only κ₁ is derived; the others absorb O(β⁻²) and O(a²).

### 2.2 Form of ε_j [D, given the Symanzik form]
Set X(n;β) = X_∞(t_eff) + R, with t_eff = n/(β − κ₁) = t(1 + κ₁/β + O(β⁻²)) and R = O(β⁻², n⁻²). Along the ray t_eff(2n,2β) − t_eff(n,β) = −nκ₁/((2β−κ₁)(β−κ₁)). Hence

> **ε_j = C(t)·g_j² + O(g_j⁴) + O(N_j⁻²),  C(t) = (κ₁/8)·t·|X_∞′(t)|,  g_j² = 4/β_j.**

- **Sign:** ε_j > 0 if X_∞ decreases in t. This holds for e, L, δ and δ_G at the sizes of interest [N].
- **Sum:** Σ_{j≥J} ε_j = X_∞(t) − X(N_J;β_J) ≈ 2ε_J = κ₁ t|X_∞′(t)|/β_J. If X_∞ is convex and decreasing, the exact (in-model) bound is **Σ_{j≥J} ε_j ≤ κ₁ t|X_∞′(t)|/(β_J − κ₁)**. Linearizing at the end point overestimates.
- **Operational form:** ε_j ≈ (κ₁/2)·∂_βX(N_j;β_j) at fixed n. For e, OSA6 gives ∂_β e = 24n³(P_n − P_{2n}), so **ε_j ≈ 12κ₁ n³ (P_n − P_{2n}) = 7.60·n³·ΔP**. This is measurable from plaquettes already produced.
- **t-dependence:**
  - at large t, X_∞ ≈ A e^{−λℓ_m}, so C(t) ≈ (κ₁/8)·λℓ_m^∞·X_∞(t), with λℓ_m^∞ ≈ 8–12 for δ_G2 at t = 1.5–2.25;
  - at small t, see §2.3.

### 2.3 Zero modes and holonomies
- **Fixed n, β → ∞ [D, `monotonicity-cert/` l. 55 and 70–80].** log Z = −(3V−1) log β + log A_V + o(1). The flat locus has dimension 5 (commuting holonomy triples with a common axis). There are 6V − 2 normal directions; the central (quartic) points only give corrections. Each torus therefore carries a **non-extensive +log β**: e(n;β) = log β + O_n(1) and D₂ = 7 log β + O_n(1). This regime is the small box, t = n/β → 0.
- **Fixed t [S].** Holonomies (torelons, zero-momentum modes) live at the box scale, with dimensionless coupling g²ℓ = 4t = O(1). They are non-perturbative and belong to X_∞(t), not to cutoff effects. The standard treatment is Lüscher's effective Hamiltonian for constant modes (Nucl. Phys. B219, 1983) [cited from memory] and van Baal's review, "QCD in a finite volume", hep-ph/0008206 [K, abstract read]. UV modes are integrated in an arbitrary holonomy background. At one loop, the Gaussian determinant around a flat connection has O(a²) artifacts, seen numerically as n⁻² for the Gaussian of `continuum-hplus/` §3 and §4. O(a) enters only with interactions (tadpoles, polarization), i.e. **only via g²_eff**. By Symanzik this also holds for the holonomy sector: its measure sees the same g²_eff.
- **Consistency and the t → 0 limit [S].** For e to depend on t only, the log β per torus must combine into log(1/(g²_eff ℓ)). Then e_∞(t) = log(1/t) + c + o(1) and **C_e(t) → κ₁/8 = 0.0792**, i.e. ε_j → 0.317/β_j. Likewise C_{D₂} → 7κ₁/8 = 0.554. At fixed n this would give e(n;β) = log(β − κ₁) − log n + c + …, hence a 1/β coefficient → −κ₁ for large n: a possible MC check, but expensive (ΔP would be needed to 10⁻⁶).
- **Exact 2D check [D+N]** (`kappa_oneloop.py` §3). For 2D SU(2) on the torus, Z = Σ_j (I_{2j+1}(β)/I₁(β))^A, which includes the full sum over holonomies. Asymptotically, from the Bessel series, ln(I_ν/I₁) = −(ν²−1)/(2(β − ½)) + O(β⁻³), hence κ_2D = ½ (mean field would give 3/2). For τ = 0.25, 0.5 and 1, with A from 8 to 8192:
  - ε_j/[(3/4)κ τ|e′|/β] = 0.72–0.91 (A = 8) → 0.9999 (A = 8192), while mean field gives ratios approaching 1/3;
  - the shift β → β − ½ reduces e − e_∞ from ~1/β to ~1/β².

### 2.4 What margin the seed needs [D given 2.2 / N]
The Lean `one_cutoff` requires y_{k₁} + Σ ε < c. With all ε_j ≥ 0 of the same sign, the condition is in practice equivalent to **X_∞(t) < c**: the seed must absorb the whole O(a) drift, not a small remainder. In multiplicative form, the margin is M = X_∞(t)/X(n₀;β₀) ≈ exp[λ·ℓ_m^∞·κ₁/(β₀ − κ₁)], with λ = |d ln X/dℓ_m| ≈ 1.3–1.6 (δ_G2). Numbers in §3.3.

## 3. Numerical check [N]

Scripts `twist_fit.py` → `out_twist_fit.txt` and `defect_check.py` → `out_defect_check.txt`. Data are read unchanged.

### 3.1 κ from the n-dependence at fixed size (δ_G, `coverage-map/map7_deltas.json`, points with δ > 3σ)

| data | model | κ (Δχ² = 1) | χ²/dof | χ²(κ = 0) | χ²(κ₁ = 0.633) |
|---|---|---|---|---|---|
| G2, n = 4, 6, 8, 12 (10 points) | M1: ln δ quadratic in n/(β−κ) | **0.638 [0.630, 0.645]** | 69.6/6 | 5741 | 69.8 |
| same | M2: x = (n/β)(1 + κ/β) | 0.985 [0.968, 1.003] | 43.2/6 | 5741 | 516 |
| same | M1 + c/n² | 0.425 [0.393, 0.458] | 31.0/5 | 126 | 66.7 |
| G1, n = 4, 6, 8 (8 points) | M1 / M2 / M1 + c/n² | 0.655 / 1.023 / 0.313 | 61/4, 42/4, 23/3 | 3096 | 64.5 |
| periodic D₂, n ≥ 3 (8 points) | M1 | 0.480 [0.450, 0.515] | 12.5/4 | 173 | 30.5 |

Including n = 3 the fits are very poor (χ² ≈ 2600–3100 on 14–15 dof): n = 3 (β = 1.3–3.7) is outside the described regime. **Reading:** κ = 0, i.e. "no O(a) term" or "flat at nominal t", is clearly excluded. The g²-order term is present, with κ_eff between 0.3 and 1.0 depending on how O(β⁻²) and O(n⁻²) are modelled. The one-loop value 0.633 lies inside this range and is the best in the simplest model. Bars must be inflated by √(χ²/dof) ≈ 2–3.4, since they are statistical only and the quadratic model is not enough.

### 3.2 Near-equal-t pairs (no fit)

| step | t | coarse δ_G2 | fine δ_G2 | increment |
|---|---|---|---|---|
| 2 → 4 | 1.502 / 1.505 | 0.0798 ± 0.0009 (β = 1.33) | 0.00749 ± 0.00025 | −0.0723 ± 0.0010 |
| 3 → 6 | 1.414 / 1.448 | 0.02078 ± 0.00052 | 0.02753 ± 0.00031 | +0.0067 ± 0.0006 |
| **4 → 8** | 1.505 / 1.507 | 0.00749 ± 0.00025 | 0.02817 ± 0.00109 | **+0.0207 ± 0.0011** |
| 4 → 8 | 1.652 / 1.692 | 0.00174 ± 0.00024 | 0.00678 ± 0.00100 | +0.0050 ± 0.0010 |
| **6 → 12** | 1.787 / 1.777 | 0.00047 ± 0.00027 | 0.00724 ± 0.00107 | **+0.0068 ± 0.0011** |

From n = 3–4 on, increments are positive and large, as predicted. At 4→8, t = 1.505, the κ₁ model gives +0.0213. But the fit uses these same points, so this is not an independent test. The 2→4 step (β < 1.6, strong coupling) has the opposite sign: it is outside the perturbative regime.

### 3.3 Drift along the ray and seed margin (G2, M1 with κ₁) [N/S]

| seed (n₀, β₀) | t | seed ℓ_m | ℓ_m^∞ = 3.972t | seed δ (fit) | δ_∞(t) | × | Σ_j ε_j | β_jε_j for j = 0…4 |
|---|---|---|---|---|---|---|---|---|
| (4; 2.6585) | 1.5046 | 8.00 | 5.98 | 0.0067 | 0.082 | 12.2 | 0.075 | 0.057 → 0.19 |
| (6; 3.7032) | 1.6202 | 8.00 | 6.44 | 0.0075 | 0.045 | 5.9 | 0.037 | 0.046 → 0.115 |
| (12; 6.7525) | 1.7771 | 8.00 | 7.06 | 0.0073 | 0.019 | 2.7 | 0.012 | 0.033 → 0.056 |
| (4; 2.0) | 2.0 | 11.52 | 7.94 | 4·10⁻⁵ | 0.0059 | 152 | 0.0059 | 0.0015 → 0.018 |

- C(t) for δ_G2 (κ₁): t = 1.5: 0.053; t = 1.75: 0.0165; t = 2.0: 0.0050; t = 2.25: 0.0015.
- The linear regime β_jε_j ≈ 4C is reached only for β ≳ 20–40. At β ≈ 3–7 the increment is below the linear value, because X_∞ is convex.

**Where to put the seed** (rays with fixed ℓ_m^∞):

| ℓ_m^∞ | n₀ | β₀ | nominal seed ℓ_m (0.9/β) | with κ₁: 3.972·n₀/(β₀ − κ₁) |
|---|---|---|---|---|
| 8 | 4 | 1.986 | 11.63 | 11.75 |
| 8 | 6 | 2.979 | 10.42 | 10.16 |
| 8 | 8 | 3.972 | 9.81 | 9.52 |
| 8 | 12 | 5.958 | 9.21 | 8.95 |
| 9 | 12 | 5.296 | 10.53 | 10.22 |

**Improved rays** β_j = N_j/t_eff + κ₁ (`out_twist_fit.txt` §E) [S]. Under the alternative models M2 and M1 + c/n², the residual seed-to-continuum drift is ×1.46–1.64 (M2) or ×0.47–0.70 (M1 + c/n²), against ×2.7–12 for unimproved rays. The residual uncertainty is O(β⁻², n⁻²) and model-dependent.

### 3.4 e, L (OSA6) and D₂
- **OSA6, n = 4 → 6 at the same t:**
  - L, t = 2.0: observed +0.025 ± 0.036; predicted +0.036 ± 0.033 (κ₁) or +0.056 ± 0.030 (κ = 0.9);
  - L, t = 2.5: +0.024 ± 0.033 against +0.016 ± 0.028;
  - e: errors ±0.15, no information;
  - at t = 1.6 the n = 6 point falls outside the n = 4 range in t_eff.

  Compatible, not discriminating.
- **Periodic D₂ at t = 1:** n = 3, 4, 5 give 2.12 / 2.63 / 3.27; increments +0.51 ± 0.08 and +0.64 ± 0.14, positive. The κ₁ fit gives 2.03 / 2.80 / 3.33. The extrapolation D₂,∞(1) ≈ 6 [S] is in any case very far from every threshold.

### 3.5 Verdict
The observed slope **is compatible with C·g²** in sign and order of magnitude, and the measured κ_eff range contains κ₁. **The flatness of δ_G2 at fixed ℓ_m is the confirmation**, not the absence, of the g² term: ℓ_m absorbs the factor 1 + 0.9/β. The precise coefficient cannot be separated from O(β⁻²) and O(a²) at β ≤ 6.75 [N].

## 4. Towards a proof

**What suffices [D].** Let I be a compact set of t. Either of the following two statements suffices.
- **(UV-θ)** For X ∈ {e, δ, δ_G, D_L} there exist X_∞, C_I, θ > 0 and β_I such that |X(N;β) − X_∞(N/β)| ≤ C_I β^{−θ} for N/β ∈ I and β ≥ β_I. Then ε_j ≤ 2C_I β_j^{−θ}, geometric, with Σ_{j≥J} ε_j ≤ 2C_I β_J^{−θ}/(1 − 2^{−θ}). This is (H⁺) with summable ε_j, indeed (H).
- **(UV-θ)⁺** Only the one-sided form X(2N;2β) − X(N;β) ≤ C_I β^{−θ}.

The one-loop computation says that θ = 1 is the true value, with C_I ≈ κ₁ t|X_∞′(t)|. For a **quantitative** margin one would need the improved form |X(N;β) − X_∞(N/(β − κ₁))| ≤ C(β⁻² + N⁻²) with explicit constants at β ≈ 3–12.

**What SA gives [K, unreviewed draft; `sa-3d/src/YM3_II.tex`].** In the draft, the line of a label is β = L^K·b (l. 26124), i.e. our fixed-t ray without a shift; X_K = D_L is the "cube number" (l. 26129).
- (M4)(ii) (l. 26292 ff.): |log Z_{K+1,ℓ} − log Z_{K,ℓ} − 𝔎_K(ℓ,b)| ≤ 𝔬_K, with 𝔎_K "a sum of local vacuum constants" and 𝔬_K ≤ C_bf ℓ³K^{p₀}L^{−K/10} for K ≥ K_bf(ℓ, J).
- C-361-13(a) (l. 26743–26752): the local constants on the tori ℓ and Lℓ are equal "on every region that lifts to both". The error on L³𝔎_K − 𝔎_K(Lℓ) is C(Lℓ)³exp[−κ₁′ℓL^{⌈K/1260⌉}].
- C-361-13(b): Σ_{k≥K}|X_{k+1} − X_k| ≤ η_K.

This is exactly (UV-θ) for D_L with **θ = 1/10**, hence two-sided (H), **conditional** on Theorem D (Bałaban-type UV stability: small and large fields, calibration (k0)–(k6)). It is consistent with our computation: the κ₁ effect, ~L^{−K}, lies within L^{−K/10}. With shifted lines β = L^K b + κ₁ the true remainder would be O(L^{−2K}).

**What is missing, precisely [C].**
1. The same chain (M4)(ii) + C-361-13(a) for **n×2n×2n** periodic boxes (for e and L) and for **twisted tori** (δ_G). The locality argument of (a) does not use the cubic shape, but it must be rewritten.
2. The **blocking factor**: SA uses odd L ≥ 13 (l. 1296). The ray must be N_j = 13^j N₀, or the construction must be redone for L = 2. For (H⁺) this is not a problem; for CP, ρ = N_{k+1}/N_k enters the gap constant.
3. **Explicit constants.** K_bf depends on ℓ through exp[(…)ℓ³] (text after (M4)(ii)). Without numbers the result gives summability but no margin at β ≈ 3–12.
4. For the margin, the **leading coefficient**: identify in Bałaban/SA the O(a) term as κ₁·∂_t X_∞. This requires control of ∂_t X_∞, a non-perturbative box-scale quantity. It can be bounded with certified data on ∂_βX = 24n³(P_n − P_{2n}) via the operational form of §2.2.

On Bałaban (CMP 102, 1985, Thm. 1) I rely on the reading in `continuum-hplus/` §2, which I did not reopen. The bounds hold for the normalized partition function, and the normalization E contains the perturbative and Gaussian terms. The missing step "control L³E_N − E_{LN}" is exactly where the κ₁ term of this computation lives: the extensive part cancels, and the coupling shift is the first non-extensive remainder.

**Statement that would close (H⁺) [C].** One needs SA's (M4)(ii) + C-361-13(a), i.e. the one-cutoff-step comparison modulo local vacuum constants, equal on common lifts, with remainder ≤ Cℓ³L^{−θK}. It must hold for cubic, rectangular (1,2,2) and twisted periodic tori, on the label interval b ∈ [4/t₂, 4/t₁]. It yields (H) for D_L, e, L and δ_G, with summable ε_K ≤ C′L^{−θK}. Quantitative use in CP′ additionally requires the version with explicit constants and β shifted by κ₁.

## 5. Limits and what is NOT verified
- The Symanzik form X = X_∞(t_eff) + O(a²) is an assumption [S]: standard in perturbation theory, not proved here nor in sources read, except for the exact 2D case.
- κ₁ is taken from Moore [K]. I reproduced his numbers from his formula but did not redo the diagrams. The independent computation of the 1/β coefficient of e(n;β) at fixed n (→ −κ₁) was not done.
- The limit e_∞ ≈ log(1/t) and C → κ₁/8 at small t are [S], because they interchange limits.
- The §3 fits have χ²/dof = 3–11 and statistical bars only. The extrapolations to δ_∞(t) use the quadratic model inside the data range in t_eff (1.46–2.8). The ×12 margin depends on this.
- OSA6 e and L data are too noisy for a test. No new MC; no certificate.

## 6. Files and reproduction

| file | content |
|---|---|
| `kappa_oneloop.py` → `out_kappa_oneloop.txt` | κ₁ from Moore (25) with checks (80), (88), (94); comparison with calibrations; exact 2D check |
| `twist_fit.py` → `out_twist_fit.txt` | κ fits from δ_G2 and δ_G1; equal-t pairs; ray drift; seed placement; improved rays |
| `defect_check.py` → `out_defect_check.txt` | e and L (OSA6) at fixed t; periodic D₂ |

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
nice -n 10 .venv/bin/python -B uv-perturbative/kappa_oneloop.py > uv-perturbative/out_kappa_oneloop.txt
nice -n 10 .venv/bin/python -B uv-perturbative/twist_fit.py     > uv-perturbative/out_twist_fit.txt
nice -n 10 .venv/bin/python -B uv-perturbative/defect_check.py  > uv-perturbative/out_defect_check.txt
```
Each script runs in under 5 s on one laptop thread.

Sources opened: [Moore, hep-lat/9709053](https://arxiv.org/abs/hep-lat/9709053), PDF, Eqs. (23), (25), (48), (80), (88), (94); [van Baal, hep-ph/0008206](https://arxiv.org/abs/hep-ph/0008206), abstract only. From memory, not reopened: Lüscher, Nucl. Phys. B219 (1983) 233; Symanzik, improvement programme.
