# monotonicity-M — L'anello mancante del Teorema CP: la monotonia (M_δ)

*English version below: [English version](#english-version)*

Agente: Claude (Fable 5.2), 13–14 dicembre 2026. Scritto solo in `monotonicity-M/`; nessun commit, nessuna installazione,
nessuna workstation remota. Calcoli locali: 15 run Monte Carlo, 3 processi a 1 thread, ciascuno sotto i 20 minuti
(circa 110 minuti di orologio, in due sessioni: 13 e 14 dicembre in tutto), più uno script esatto di circa un minuto.
**Stato di review: non rivisto** (né da un referee di altro modello né da un umano). **Nessun certificato nuovo.**

Etichette: **[D]** dimostrato (prova scritta qui o nel luogo indicato); **[cert]** certificato con ipotesi (altri filoni);
**[N]** numerico (virgola mobile o Monte Carlo: non è una prova); **[S]** stima o euristica; **[K]** noto in letteratura
(«via X» = letto nelle note del filone X; «a memoria» = non riaperto); **[C]** congettura o problema aperto.
Maggioranti per eccesso, minoranti per difetto.

**Letto da me:** `AGENTS.md`, `CLAUDE.md`, le due skill; `continuum-push/README.md` (parte italiana) e `mc/out_M.txt`;
`bh-foundation/README.md` r. 91–147 (solo le righe con z₋); del manoscritto di Sussman–Alpöge (SA)
`sa-3d/src/YM3_II.tex` r. 26254–26262 (Teor. C-361-6, punti (1)–(3)); le prime 45 righe dei README di `monotonicity-cert/`, `continuum-toy/`,
`osare-astra-4/` (solo gli esiti). Nient'altro.

## 0. Esito in breve

**In una frase:** (M_δ) **non è dimostrata** e con gli strumenti elencati nel compito **non può esserlo**; ma il Teorema CP
ne ha bisogno molto meno di quanto sembrava, e nella finestra utile il Monte Carlo ora dà una risposta quantitativa.

1. **Teorema CP′ [D] (§2).** Nel Teorema CP la monotonia si può sostituire con una **limitazione da un solo lato**:
   basta che β·N³·(e_N − e_∞) ≤ K per una costante K **qualunque** (M_δ è il caso K = 0). L'errore non si accumula lungo la
   semiretta: è 3K·log(N_k/N_{k−1}) a ogni passo, e con tutti gli interi tende a zero come 3K/N. In parole: non serve
   che l'energia di Casimir del toro *cali* con la taglia fisica; basta che, a t\* fissato, non *cresca* più in fretta di
   una costante, uniformemente in N.
2. **Che cosa usa davvero CP [D] (§2.3).** Solo che il sottolivello {β : δ(N³; β) ≤ η} sia un intervallo che parte da 0,
   per η < 1/160. **Il controesempio di Ising 2D non tocca questa forma [N esatto]:** lì δ cala soltanto dopo aver
   superato log 2 ≈ 0,693, e resta sopra log 2; ogni sottolivello sotto log 2 è un intervallo.
3. **Nessuno strumento della lista può bastare [D, dato il controesempio esatto] (§3.1).** Disuguaglianze di Griffiths,
   convessità, espansione a coefficienti positivi, positività per riflessione: Ising 2D le ha tutte, e (M_δ) vi fallisce.
4. **Dove sta il fallimento [D + N esatto] (§3.2).** δ = δ_tw + δ_Σ (parte di twist + parte mediata sui twist). In Ising
   δ_tw è monotona **per teorema** (Griffiths) e il fallimento sta tutto in δ_Σ, che scende a −log 2 nella fase ordinata.
   Per SU(2) la monotonia di δ_tw equivale a «il peso z₋ del flusso elettrico dispari non decresce con β» [C]: è una
   disuguaglianza di tipo Griffiths che per i gruppi non abeliani non si conosce [K, a memoria].
5. **Monte Carlo nella finestra utile [N] (§4).** Energia di placchetta con errori 3–5·10⁻⁶ (dieci volte meglio di `continuum-push/`).
   Il segno di e_∞ − e_N è **deciso e positivo** solo al bordo basso della finestra (t = 1,6: +10,2σ a N = 4, +6,9σ a
   N = 6). Per t ≥ 1,8 il segnale è **sotto l'errore** (fra −1,7σ e +1,8σ): lì il segno **non è deciso**. Ciò che i dati
   limitano è la grandezza: variazione negativa di δ su tutta la finestra ≤ 0,0015 (N = 4) e ≤ 0,0066 (N = 6) a 2σ, contro
   la soglia 1/160 = 0,00625. Per N = 4 è dentro il margine di CP′; per N = 6 **non** lo è con questa statistica.
6. **La convessità da sola non basta, con conto esplicito [D + S] (§2.4).**
7. **SU(2) contro U(1) [S] (§5):** (M_δ) non distingue i due modelli; la differenza sta nel seme (P3\*).

## 1. Notazioni

Come in `continuum-push/` §1. SU(2), Wilson, peso exp(β/2·tr U_p), toro periodico 3D. F = log Z; P(β) pressione;
δ(N³; β) = F(N³) − N³P ≥ 0; e_N(β) = 1 − ⟨½ tr U_p⟩ sul toro N³; e_∞ := 1 − P′/3 (definita dove P è derivabile, cioè
quasi ovunque: P è convessa). t = N/β. **Identità [D]:** dδ/dβ = 3N³·(e_∞ − e_N). Coefficiente di taglia finita
c_N(β) := β·N³·(e_∞ − e_N), così che dδ/d log β = 3c_N.
**(M_δ) [C]:** a N fisso δ(N³; ·) non decresce, cioè c_N ≥ 0.
**Teorema CP** (`continuum-push/` §4.2): t\* > 0, ρ ≥ 1, interi 3 ≤ N₁ < N₂ < … con N_{k+1} ≤ ρN_k, β_k = N_k/t\*;
(P3\*): δ(N_k³; β_k) ≤ η < 1/160 per k ≥ k₀; più (M_δ) su [β_{k−1}, β_k]. Conclusione: gap e legge dell'area per ogni
β ≥ β_{k₀}, con m/g² > 0,306/(4ρt\*) e σ/g⁴ ≥ log(1/(103,2·η))/(32ρ²t\*²).

## 2. Aggirare (M_δ): che cosa basta al posto della monotonia

### 2.1 Teorema CP′ (limitazione da un lato) [D]
**Ipotesi.** t\*, ρ, N_k, β_k come nel Teorema CP, e (P3\*) con η. Al posto di (M_δ):
- **(B_K)** esiste K ≥ 0 tale che, per ogni k > k₀ e quasi ogni β ∈ [β_{k−1}, β_k], c_{N_k}(β) ≥ −K,
  cioè e_{N_k}(β) − e_∞(β) ≤ K/(β·N_k³).

**Tesi.** Per ogni k > k₀ e β ∈ [β_{k−1}, β_k]: **δ(N_k³; β) ≤ η + 3K·log(N_k/N_{k−1}) ≤ η + 3K·log ρ =: η′.**
Se η′ < 1/160 valgono le conclusioni (i)–(iii) del Teorema CP con η′ al posto di η.

*Prova.* F(N³; ·) è analitica; P è convessa, quindi localmente lipschitziana e assolutamente continua. Dunque
δ(N³; β_k) − δ(N³; β) = ∫_β^{β_k} 3N³(e_∞ − e_N) ds = ∫_β^{β_k} 3c_N(s) ds/s ≥ −3K·log(β_k/β) ≥ −3K·log(β_k/β_{k−1}),
e β_k/β_{k−1} = N_k/N_{k−1} ≤ ρ. Con (P3\*): δ(N_k³; β) ≤ η + 3K log ρ. Il resto è la prova del Teorema CP. ∎

**Corollario (tutti gli interi) [D].** Se N_k = k, allora log(N_k/N_{k−1}) ≤ 1/(k−1): **per ogni K finito** e ogni
η < 1/160 la tesi vale da k ≥ 1 + 3K/(1/160 − η) in poi. L'errore **non si somma**: a ogni β si usa un solo passo.

**Che cosa chiede (B_K), in parole.** Nella variabile t = N/β: δ(N³; N/t) non cresce, quando t cresce da t\* a ρt\*, più di
3K·log ρ. Con tutti gli interi la finestra si restringe a [t\*, t\*(1 + 1/(N−1))]: è una **limitazione unilaterale della
pendenza** della funzione di Casimir a N finito nel solo punto t\*, uniforme in N. Segue, per esempio, se
δ(N³; N/t) converge per N → ∞ a una funzione f(t) insieme alla derivata in t in un intorno destro di t\* [D, ovvio].
È più debole di (M_δ) (K = 0) e non chiede alcun segno.

**Stato numerico di (B_K) [N].** In tutti i dati di `continuum-push/mc/out_M.txt` (β da 0,5 a 14, N = 2, 3, 4, 6) c_N sta
fra −0,010 ± 0,032 e +0,82: nessun valore negativo significativo, e |c_N| ≤ 0,82. I dati nuovi sono al §4.

### 2.2 Variante «a fascia» [D, ovvio]
Se (P3\*) vale con gli stessi η e k₀ su **ogni** semiretta t ∈ [t\*, t\*\*] (t\*\* > t\*), allora per N ≥ t\*\*/(t\*\* − t\*) gli
intervalli [N/t\*\*, N/t\*] coprono tutti i β grandi e non serve alcuna monotonia. CP′ dice che una semiretta più la
limitazione (B_K) dà la fascia.

### 2.3 La forma minima: sottolivelli [D]
La prova del Teorema CP usa (M_δ) solo così: **(S_η)** «se δ(N_k³; β_k) ≤ η allora δ(N_k³; β) ≤ η per β ∈ [β_{k−1}, β_k]».
È implicata da: «il sottolivello {β : δ(N³; β) ≤ η} è un intervallo [0, b_N(η)]». Questa forma è **vera in Ising 2D per
ogni livello sotto log 2** [N esatto, `out_ising_twist.txt`]: δ cresce fino a un massimo (0,7010 a N = 2; 0,6938 a
N = 10), poi cala restando sopra log 2 = 0,693147. Il controesempio di Ising riguarda quindi solo livelli ≥ 0,693,
cioè 110 volte la soglia 1/160. Per la dicotomia di SA (C-361-6(2), r. 26257: «δ(N³) ≤ 0.008625 for one N ≥ 3»
equivale a δ → 0) la regione δ ≤ η è tutta dentro la fase con un solo stato; il calo di Ising avviene dove gli stati
sono due. **Questo non dimostra (S_η) per SU(2)** [C]: dice che il controesempio noto non la contraddice.

### 2.4 Perché la convessità da sola non basta [D + S]
**Lemma C [D].** Per β₁ < β < β₂: δ(N³; β) ≤ max{δ(N³; β₁), δ(N³; β₂)} + (3/4)·N³·(β₂ − β₁)·[e_∞(β₁⁺) − e_∞(β₂⁻)].
*Prova.* F(N³; ·) è convessa (la derivata seconda è una varianza), quindi sta sotto la sua corda; P è convessa, e la
distanza fra la corda di P e P è al più s(1−s)(β₂−β₁)(P′(β₂⁻) − P′(β₁⁺)) ≤ ¼(β₂−β₁)·3·[e_∞(β₁⁺) − e_∞(β₂⁻)]. ∎
I due estremi sono noti: δ(N_k³; β_k) ≤ η per (P3\*) e δ(N_k³; β_{k−1}) ≤ (3ρ²−3ρ+1)·η per il Lemma A′.
**Ma il termine d'errore è enorme [S]:** con e_∞ ≈ 1/β e β₂ − β₁ = 1/t\* vale ≈ (3/4)·N³/(t\*²β²) = 3N/4. Per renderlo ≤ ε
servirebbero semirette a distanza relativa ≈ √ε·N^{−3/2}: una fascia densa. La ragione: δ″ è la differenza di due
varianze di ordine N³/β², e la convessità ne controlla una sola. **Esito negativo.**

## 3. Attacco diretto: struttura di (M_δ)

### 3.1 Un no-go per gli strumenti della lista [D, dato il controesempio esatto]
Ising 2D sul toro possiede: disuguaglianze di Griffiths (GKS I e II) e FKG; convessità di log Z; espansione ad alta
temperatura a coefficienti positivi; matrice di trasferimento positiva e positività per riflessione; δ ≥ 0, R1.a e il
Lemma A′ (controllato in `continuum-push/` §4.1). E (M_δ) vi è **falsa** per K > K_c (`continuum-push/` §4.3; riconfermato
qui con un calcolo indipendente, stessi cali: 0,0077; 0,0020; 0,0007 per N = 2, 4, 8). Quindi **nessun argomento che usi
soltanto questi strumenti può dimostrare (M_δ)**: una prova deve usare un fatto falso in Ising a K > K_c (unicità dello
stato, decadimento esponenziale, simmetria di centro non rotta). Per SU(2), inoltre, la seconda disuguaglianza di
Griffiths non è nemmeno disponibile [K, a memoria: nota per i gruppi abeliani (Ginibre), aperta per i non abeliani].

### 3.2 Scomposizione in parte di twist e parte mediata [D]
Sia Z_n, n ∈ ℤ₂³, la funzione di partizione del toro N³ con twist di centro n (segno rovesciato su una colonna di
placchette per ogni piano con n ≠ 0); Z₀ = Z. Definisco
**δ_tw := log(8·Z₀/Σ_n Z_n)**, **δ_Σ := log(Σ_n Z_n/8) − N³P**, così che **δ = δ_tw + δ_Σ** (identità).
- 0 ≤ δ_tw ≤ log 8 [D, dato 0 ≤ Z_n ≤ Z₀: per un twist è Z⁻/Z = 1 − 2z₋ ∈ [0, 1], `bh-foundation/` r. 91–100 (via)];
  δ_Σ ≥ −log 8 [D].
- **δ_tw è monotona se ogni rapporto Z_n/Z₀ non cresce con β** [D, ovvio]. Per un solo twist Z⁻/Z = 1 − 2z₋: la condizione
  è **(M_U): z₋(N³; β) non decresce con β** (il peso del flusso elettrico dispari cresce con β).
- ∂_β log(Z_n/Z₀) = ⟨S_n⟩_n − ⟨S₀⟩₀ con S_n = Σ_p s_p^{(n)}·½ tr U_p: (M_U) dice che **il settore con twist ha energia di
  placchetta non minore** di quello periodico.

**Teorema (Ising, e ℤ₂ di gauge) [D, con la disuguaglianza di Griffiths a memoria].** Nel modello di Ising ferromagnetico
su un grafo finito, sia Z′ la funzione di partizione con il segno di alcuni accoppiamenti rovesciato. Allora Z′/Z non
cresce con K. *Prova.* ∂_K log(Z′/Z) = Σ_b [s_b⟨σσ⟩′_b − ⟨σσ⟩_b], e |⟨σ_A⟩_{J′}| ≤ ⟨σ_A⟩_J se |J′| ≤ J (Griffiths). ∎
Lo stesso vale per la teoria di gauge ℤ₂ (è un modello di Ising generalizzato). Quindi lì **δ_tw è monotona per teorema**.

**Dove fallisce Ising [N esatto]** (`ising_twist.py` → `out_ising_twist.txt`; toro N×N, N = 2, 3, 4, 6, 8, 10, matrice di
trasferimento esatta, quattro condizioni al bordo):

| N | calo totale di δ | calo di δ_tw | calo di δ_Σ | massimo di δ (a K) | minimo di δ_Σ |
|---|---|---|---|---|---|
| 2 | 0,00774 | 0 | 0,668 | 0,70102 (0,58) | −0,6596 |
| 4 | 0,00200 | 0 | 0,695 | 0,69515 (0,54) | −0,6926 |
| 8 | 0,00070 | 0 | 0,694 | 0,69385 (0,50) | −0,6932 |
| 10 | 0,00062 | 0 | 0,694 | 0,69376 (0,49) | −0,6932 |

δ_tw sale da 0 a log 4; δ_Σ è positiva e minuscola nella fase disordinata (fra 0,04 e 0,11 volte δ_tw² nei punti
tabulati), diventa negativa poco **prima** di K_c (N = 4: −0,0042 a K = 0,40) e scende a −log 2. Il calo di δ è la piccola
differenza fra una salita e una discesa quasi uguali. **Il fallimento sta tutto nella parte mediata sui twist**, ed è la
firma della rottura di simmetria (i settori con twist si spengono, la somma sui twist perde un fattore).

### 3.3 Che cosa ne segue per SU(2) [S, C]
- **(M_δ) ⇐ (M_U) per tutti i twist + (M_Σ)** [D, ovvio], con (M_Σ): δ_Σ non decresce. Entrambe [C].
- **Gas diluito di toroni [S].** Se Z_n ≈ e^{N³P}·exp(Σ_k (−1)^{n_k} w), con w il peso di un tubo di flusso che avvolge
  una direzione (w ≈ e^{−σN²} a meno di prefattori), allora δ_tw ≈ 3w − 3 log cosh w e δ_Σ ≈ 3 log cosh w ≈ δ_tw²/6:
  **nella finestra dove δ ≤ 1/160 la parte δ_Σ è del second'ordine (≲ 10⁻⁵)** e (M_δ) è, in sostanza, (M_U). Il dato esatto
  di Ising conferma l'ordine di grandezza (δ_Σ ≈ 0,04–0,11·δ_tw²) [N].
- **(M_U) è una disuguaglianza di Griffiths mancante [C].** In ℤ₂ e in Ising è un teorema; per SU(2) direbbe
  ⟨tr U_p⟩ con twist ≤ ⟨tr U_p⟩ periodico, somma per somma. Non la so dimostrare. Tentativi falliti: (a) espansione in
  caratteri: i coefficienti c_j(β) sono positivi, ma l'integrale di gruppo dei caratteri in 3D (prodotti di simboli 6j)
  non ha segno definito; (b) scrivere U = ±V e condizionare su V: gli accoppiamenti ℤ₂ indotti, (β/2)·tr V_p, hanno segno
  variabile (modello frustrato, Griffiths non vale); (c) rappresentazione di flusso: Z_n/Z₀ = Σ_e (−1)^{e·n} q_e con q_e ≥ 0
  pesi dei settori elettrici, ma la dipendenza di q_e da β passa per le derivate dei livelli.
- **Condizione spettrale** (`continuum-push/` §4.3) [D]: (M_δ) vale se tutti i gap in unità reticolari non crescono con β.
  In Ising i gap calano fino a K_c e poi **risalgono**: è questo che la fase ordinata rompe. In SU(2) 3D il punto critico
  è β = ∞ e ci si aspetta che ogni massa reticolare cali per ogni β [C]: è l'enunciato «la lunghezza di correlazione è
  monotona in β», che per i modelli con Griffiths II è un teorema e per SU(2) no.

### 3.4 Perché il controesempio di Ising non si applica: risposta onesta
Non c'è un **teorema** che lo escluda. Ci sono tre fatti:
1. [D] il Teorema CP non usa (M_δ) ma (S_η) o (B_K), e il controesempio non contraddice (S_η) sotto log 2 (§2.3);
2. [D + N esatto] il fallimento sta in δ_Σ e richiede che i settori con twist si spengano (δ_tw vicino al massimo), cioè
   δ ≳ log 2; nella finestra di CP è δ ≤ 1/160 e i twist sono quasi liberi;
3. [S] in SU(2) a N fisso e β → ∞ i twist si spengono lo stesso (toro piccolo), ma δ non satura: cresce come log β
   (gruppo continuo, modi di torone), e i dati di `continuum-push/` danno c_N > 0 fino a β = 14.

## 4. Controllo numerico nella finestra utile [N]

**Metodo.** dδ/dβ = 3N³(e_∞ − e_N). Codice nuovo `mc/su2hb.c` (solo heat-bath di Kennedy–Pendleton), con lo stimatore
**integrato sul link**: quando si aggiorna un link con somma delle graffe di modulo k, si accumula il valore atteso
condizionato k·I₂(βk)/I₁(βk) invece della placchetta. È non distorto e costa nulla; insieme al codice più snello dà, a
parità di tempo, un errore circa 4 volte minore di `continuum-push/mc/`. Lo stimatore semplice, misurato ogni 16 sweep,
serve da controllo: le 15 differenze fra i due stanno fra −0,9 e +1,7 errori standard. e_∞ è sostituita da e_8 (β ≤ 2,5) o e_12
(β ≥ 2,9), con taglia t_ref ≥ 3,2. 15 run di 4,5·10⁷ (N = 4), 1,35·10⁷ (N = 6), 5,7·10⁶ (N = 8), 1,65·10⁶ (N = 12) sweep; tre
run interrotti il 13 dicembre sono stati completati il 14 con semi diversi (`run_mc2.sh`). Errori a blocchi.
Altre riduzioni di varianza considerate e scartate [S]: twist dinamici (nella finestra i settori sono quasi
equiprobabili: il segnale è uno scarto relativo 10⁻³ su una frequenza 1/8); «serpente» sui twist (stesso costo della
forza bruta); catene accoppiate con numeri casuali comuni (dinamica non contrattiva a questi β).

**Risultati** (`mc/out_mc.txt`); d = e_ref − e_N in unità 10⁻⁶; c_N = βN³d:

| N | β | t | d ± err | d/err | dδ/dβ ± err | c_N ± err |
|---|---|---|---|---|---|---|
| 4 | 1,60 | 2,50 | −7,5 ± 4,4 | −1,7 | −0,0014 ± 0,0009 | −0,0008 ± 0,0004 |
| 4 | 1,90 | 2,11 | −5,6 ± 5,5 | −1,0 | −0,0011 ± 0,0011 | −0,0007 ± 0,0007 |
| 4 | 2,20 | 1,82 | +11,0 ± 6,2 | +1,8 | +0,0021 ± 0,0012 | +0,0016 ± 0,0009 |
| 4 | 2,50 | 1,60 | +68,7 ± 6,8 | +10,2 | +0,0132 ± 0,0013 | +0,0110 ± 0,0011 |
| 6 | 2,50 | 2,40 | +5,7 ± 6,9 | +0,8 | +0,0037 ± 0,0045 | +0,0031 ± 0,0037 |
| 6 | 2,90 | 2,07 | −5,6 ± 6,6 | −0,9 | −0,0036 ± 0,0043 | −0,0035 ± 0,0041 |
| 6 | 3,30 | 1,82 | +10,1 ± 6,3 | +1,6 | +0,0065 ± 0,0041 | +0,0072 ± 0,0045 |
| 6 | 3,75 | 1,60 | +36,4 ± 5,3 | +6,9 | +0,0236 ± 0,0035 | +0,0295 ± 0,0043 |

| N | finestra in β (in t) | δ(β_max) − δ(β_min) | variazione negativa, maggiorante a 2σ | K a 2σ | 3K·log(N/(N−1)) |
|---|---|---|---|---|---|
| 4 | [1,6; 2,5] (2,5 → 1,6) | +0,0021 ± 0,0006 (+3,9σ) | ≤ 0,0015 | 0,0020 | 0,0018 |
| 6 | [2,5; 3,75] (2,4 → 1,6) | +0,0073 ± 0,0027 (+2,7σ) | ≤ 0,0066 | 0,0118 | 0,0065 |

**Lettura onesta.**
- **Il segno è deciso solo a t = 1,6** (positivo, 10σ e 7σ). A t ≈ 1,8 è positivo a meno di 2σ in entrambi i reticoli
  (insieme: circa 2,4σ). A t ≥ 2,1 il segnale è sotto l'errore; i due punti N = 4 sono negativi (−1,7σ e −1,0σ),
  compatibili con zero e **non** una violazione. Sei punti su otto non decidono il segno: **l'obiettivo «decidere il segno
  in tutta la finestra» non è raggiunto.**
- **La grandezza è limitata.** Dove il segno non si vede, |dδ/dβ| ≤ 0,003 (N = 4) e ≤ 0,013 (N = 6) a 2σ. Per N = 4 la
  variazione negativa possibile (≤ 0,0015) è un quarto di 1/160: nel senso di CP′ il dato basta, purché η ≤ 0,0047. Per
  N = 6 il maggiorante (0,0066) supera 1/160: **il dato non basta**; servirebbe un errore circa 3 volte minore (9 volte
  il tempo: ≈ 2,5 ore per punto su un thread). Il costo cresce come N⁶ a errore fisso su δ: il metodo non scala oltre N ≈ 8.
- **Lo scaling non c'è ancora:** c_4(t = 1,6) = 0,011 e c_6(t = 1,6) = 0,030 differiscono di un fattore 2,7: a β ≈ 2,5
  gli artefatti di reticolo sono grandi. Estrapolare da N = 4, 6 al continuo non è lecito.
- **Coerenza con il §3.3 [S]:** il segnale cala molto in fretta con t (fattore ≥ 6 fra t = 1,6 e 1,82), come vuole un
  peso di torone e^{−σN²}; dove δ è misurabile, cresce con β.
- Limiti: un solo seme per punto (due nei tre run completati); e_ref al posto di e_∞ (l'effetto atteso a t_ref ≥ 3,2 è
  molto sotto l'errore [S]); nessuna verifica indipendente del codice oltre al confronto fra i due stimatori e con
  `continuum-push/` (e_4(2,5) = 0,452682(41) lì, 0,452700(5) qui; e_8(2,5) = 0,452742(45) lì, 0,452769(5) qui).

## 5. Verdetto e passi successivi

**Dimostrato qui [D].** Teorema CP′ e il suo corollario (basta una limitazione da un lato, con K qualunque, e l'errore
non si accumula); la forma a sottolivelli (S_η); il Lemma C (con esito negativo per la convessità); la scomposizione
δ = δ_tw + δ_Σ; la monotonia di δ_tw in Ising e in ℤ₂ di gauge (con Griffiths a memoria); il no-go per gli strumenti
della lista. **Nessuno di questi dimostra (M_δ), né il gap nel continuo.**
**Numerico [N].** Ising esatto: il fallimento sta in δ_Σ e solo sopra log 2. SU(2) 3D: segno positivo a t = 1,6; non
deciso per t ≥ 1,8; variazione negativa limitata (dentro il margine per N = 4, non per N = 6).
**Aperto [C].** (M_δ), (S_η), (B_K) per SU(2) 3D nella fascia intermedia; (M_U) (Griffiths per il twist); (M_Σ).

**Rapporto con i risultati arrivati nel frattempo** (letti solo gli esiti; non rivisti da me).
`monotonicity-cert/` copre β piccolissimo e β → ∞ a N fisso: qui nulla di nuovo su quei regimi. `continuum-toy/` dimostra
(M_δ) in 2D: non ripetuto. `osare-astra-4/` aggira (M_δ) con (K4), un controllo **bilaterale del quarto cumulante** dopo due
raddoppi; **(B_K) è un'alternativa diversa**: un controllo **unilaterale della prima derivata** (energia di placchetta) sul
cubo del seme, senza raddoppi e senza perdita di taglia fisica (ρ → 1 invece del fattore 4–5). Nessuna delle due è
dimostrata; entrambe valgono verosimilmente anche in U(1), quindi il contenuto fisico resta in (P3\*).
**Che cosa distingue SU(2) da Ising e da U(1) [S].** Da Ising: l'assenza di una fase con simmetria di centro rotta nel
limite di volume infinito; è l'unico punto in cui (M_δ) fallisce lì (§3.2). Da U(1): **nulla, per quanto riguarda (M_δ)**:
U(1) ha Ginibre, quindi (M_U) vi è plausibilmente un teorema, e la monotonia non distingue i due modelli. La differenza
sta tutta nel seme: in U(1) Villain il seme cade (`continuum-toy/` §2), in SU(2) si congettura che tenga. Dunque **(M_δ)
non è il posto dove cercare la specificità non abeliana**; lo è (P3\*).

**Passi utili.**
1. Referee di altro modello su §2.1 (CP′) e §3.2 (scomposizione, teorema di Griffiths).
2. Cercare in letteratura una disuguaglianza «twist ≤ periodico» per i valori attesi in SU(2) (la versione per Z è nota);
   se esistesse, (M_U) sarebbe un teorema e resterebbe solo δ_Σ, del second'ordine.
3. Per N = 6, 8: non l'energia di placchetta, ma una misura diretta di z₋(β) a N fisso (metodi di `center-twist/`) su tre β:
   controlla (M_U), che nella finestra è quasi tutta (M_δ).
4. Dimostrare (B_K) è dimostrare che la funzione di Casimir a N finito ha pendenza limitata in t\*: va chiesto a chi
   controlla l'UV (SA), insieme a (P3\*).

## 6. Limiti, file, riproduzione

- Non rivisto. La disuguaglianza di Griffiths per il cambio di segno, lo stato di GKS II per i gruppi non abeliani e
  0 ≤ Z_n ≤ Z₀ per twist multipli sono citati a memoria o «via» (per un twist: `bh-foundation/`).
- Il no-go del §3.1 riguarda argomenti che usano **solo** quegli strumenti; non esclude prove che ne aggiungano altri.
- Il gas di toroni del §3.3 è un'euristica; δ_Σ in SU(2) non è stata misurata.
- Monte Carlo: vedi i limiti in fondo al §4. Ising: virgola mobile, N ≤ 10, griglia in K di passo 0,01.
- Di SA ho letto solo le righe indicate; nessuna loro prova è stata verificata qui.

| File | Contenuto |
|---|---|
| `ising_twist.py` → `out_ising_twist.txt` | Ising 2D esatto: δ, δ_tw, δ_Σ, rapporti di twist |
| `mc/su2hb.c` | Monte Carlo SU(2) 3D, heat-bath, stimatore integrato sul link |
| `mc/run_mc.sh`, `mc/tasks.txt`; `mc/run_mc2.sh`, `mc/tasks2.txt` | lotto di 15 run; completamento di 3 run |
| `mc/raw/` | uscite grezze, una riga per bin (`*_b.txt`: completamenti) |
| `mc/analyze.py` → `mc/out_mc.txt` | tabelle del §4 |

Riproduzione (dalla radice del progetto): `.venv/bin/python monotonicity-M/ising_twist.py > monotonicity-M/out_ising_twist.txt`
(≈ 1 min); `gcc -O3 -march=native -o monotonicity-M/mc/su2hb monotonicity-M/mc/su2hb.c -lm && monotonicity-M/mc/run_mc.sh`
(≈ 80–95 min, 3 processi, ogni run sotto i 20 min); `.venv/bin/python monotonicity-M/mc/analyze.py > monotonicity-M/mc/out_mc.txt`.

---

## English version

# monotonicity-M — The missing link of Theorem CP: the monotonicity (M_δ)

Agent: Claude (Fable 5.2), 13–14 December 2026. Written only in `monotonicity-M/`; no commit, no installation, no remote
workstation. Local computations: 15 Monte Carlo runs, 3 single-thread processes, each under 20 minutes (about 110 minutes
of wall time, in two sessions), plus an exact script of about one minute.
**Review status: not reviewed** (neither by a referee of another model nor by a human). **No new certificate.**

Labels: **[D]** proved (proof written here or in the place indicated); **[cert]** certified with hypotheses (other folders);
**[N]** numerical (floating point or Monte Carlo: not a proof); **[S]** estimate or heuristic; **[K]** known in the literature
("via X" = read in the notes of folder X; "from memory" = not reopened); **[C]** conjecture or open problem.
Upper bounds rounded up, lower bounds rounded down.

**Read by me:** `AGENTS.md`, `CLAUDE.md`, the two skills; `continuum-push/README.md` (Italian part) and `mc/out_M.txt`;
`bh-foundation/README.md` l. 91–147 (only the lines with z₋); of the Sussman–Alpöge manuscript (SA)
`sa-3d/src/YM3_II.tex` l. 26254–26262 (Thm C-361-6, items (1)–(3)); the first 45 lines of the READMEs of `monotonicity-cert/`,
`continuum-toy/`, `osare-astra-4/` (outcomes only). Nothing else.

## 0. In brief

**In one sentence:** (M_δ) is **not proved**, and with the tools listed in the task it **cannot be**; but Theorem CP needs it
much less than it seemed, and in the useful window Monte Carlo now gives a quantitative answer.

1. **Theorem CP′ [D] (§2).** In Theorem CP monotonicity can be replaced by a **one-sided bound**: it suffices that
   β·N³·(e_N − e_∞) ≤ K for **any** constant K (M_δ is the case K = 0). The error does not accumulate along the ray: it is
   3K·log(N_k/N_{k−1}) at each step, and with all integers it tends to zero like 3K/N. In words: the Casimir energy of
   the torus need not *decrease* with physical size; it suffices that, at fixed t\*, it does not *grow* faster than a
   constant, uniformly in N.
2. **What CP really uses [D] (§2.3).** Only that the sublevel set {β : δ(N³; β) ≤ η} is an interval starting at 0, for
   η < 1/160. **The 2D Ising counterexample does not touch this form [N exact]:** there δ decreases only after exceeding
   log 2 ≈ 0.693, and stays above log 2; every sublevel set below log 2 is an interval.
3. **No tool on the list can suffice [D, given the exact counterexample] (§3.1).** Griffiths inequalities, convexity,
   positive-coefficient expansion, reflection positivity: 2D Ising has them all, and (M_δ) fails there.
4. **Where the failure lies [D + N exact] (§3.2).** δ = δ_tw + δ_Σ (twist part + twist-averaged part). In Ising δ_tw is
   monotone **by theorem** (Griffiths) and the failure lies entirely in δ_Σ, which falls to −log 2 in the ordered phase.
   For SU(2) the monotonicity of δ_tw is equivalent to "the weight z₋ of odd electric flux is non-decreasing in β" [C]: a
   Griffiths-type inequality that is not known for non-abelian groups [K, from memory].
5. **Monte Carlo in the useful window [N] (§4).** Plaquette energy with errors 3–5·10⁻⁶ (ten times better than
   `continuum-push/`). The sign of e_∞ − e_N is **decided and positive** only at the lower edge of the window (t = 1.6:
   +10.2σ at N = 4, +6.9σ at N = 6). For t ≥ 1.8 the signal is **below the error** (between −1.7σ and +1.8σ): there the sign
   is **not decided**. What the data bound is the size: negative variation of δ over the whole window ≤ 0.0015 (N = 4) and
   ≤ 0.0066 (N = 6) at 2σ, against the threshold 1/160 = 0.00625. For N = 4 this is within the margin of CP′; for N = 6 it
   is **not**, with these statistics.
6. **Convexity alone is not enough, with an explicit count [D + S] (§2.4).**
7. **SU(2) versus U(1) [S] (§5):** (M_δ) does not distinguish the two models; the difference lies in the seed (P3\*).

## 1. Notation

As in `continuum-push/` §1. SU(2), Wilson, weight exp(β/2·tr U_p), periodic 3D torus. F = log Z; P(β) pressure;
δ(N³; β) = F(N³) − N³P ≥ 0; e_N(β) = 1 − ⟨½ tr U_p⟩ on the torus N³; e_∞ := 1 − P′/3 (defined where P is differentiable,
i.e. almost everywhere: P is convex). t = N/β. **Identity [D]:** dδ/dβ = 3N³·(e_∞ − e_N). Finite-size coefficient
c_N(β) := β·N³·(e_∞ − e_N), so that dδ/d log β = 3c_N.
**(M_δ) [C]:** at fixed N, δ(N³; ·) is non-decreasing, i.e. c_N ≥ 0.
**Theorem CP** (`continuum-push/` §4.2): t\* > 0, ρ ≥ 1, integers 3 ≤ N₁ < N₂ < … with N_{k+1} ≤ ρN_k, β_k = N_k/t\*;
(P3\*): δ(N_k³; β_k) ≤ η < 1/160 for k ≥ k₀; plus (M_δ) on [β_{k−1}, β_k]. Conclusion: gap and area law for every
β ≥ β_{k₀}, with m/g² > 0.306/(4ρt\*) and σ/g⁴ ≥ log(1/(103.2·η))/(32ρ²t\*²).

## 2. Bypassing (M_δ): what suffices in place of monotonicity

### 2.1 Theorem CP′ (one-sided bound) [D]
**Hypotheses.** t\*, ρ, N_k, β_k as in Theorem CP, and (P3\*) with η. In place of (M_δ):
- **(B_K)** there is K ≥ 0 such that, for every k > k₀ and almost every β ∈ [β_{k−1}, β_k], c_{N_k}(β) ≥ −K,
  i.e. e_{N_k}(β) − e_∞(β) ≤ K/(β·N_k³).

**Claim.** For every k > k₀ and β ∈ [β_{k−1}, β_k]: **δ(N_k³; β) ≤ η + 3K·log(N_k/N_{k−1}) ≤ η + 3K·log ρ =: η′.**
If η′ < 1/160, conclusions (i)–(iii) of Theorem CP hold with η′ in place of η.

*Proof.* F(N³; ·) is analytic; P is convex, hence locally Lipschitz and absolutely continuous. So
δ(N³; β_k) − δ(N³; β) = ∫_β^{β_k} 3N³(e_∞ − e_N) ds = ∫_β^{β_k} 3c_N(s) ds/s ≥ −3K·log(β_k/β) ≥ −3K·log(β_k/β_{k−1}),
and β_k/β_{k−1} = N_k/N_{k−1} ≤ ρ. With (P3\*): δ(N_k³; β) ≤ η + 3K log ρ. The rest is the proof of Theorem CP. ∎

**Corollary (all integers) [D].** If N_k = k, then log(N_k/N_{k−1}) ≤ 1/(k−1): **for every finite K** and every
η < 1/160 the claim holds from k ≥ 1 + 3K/(1/160 − η) on. The error **does not add up**: at each β a single step is used.

**What (B_K) asks, in words.** In the variable t = N/β: δ(N³; N/t) does not grow, as t grows from t\* to ρt\*, by more than
3K·log ρ. With all integers the window shrinks to [t\*, t\*(1 + 1/(N−1))]: it is a **one-sided bound on the slope** of
the finite-N Casimir function at the single point t\*, uniform in N. It follows, for instance, if δ(N³; N/t) converges
as N → ∞ to a function f(t) together with its t-derivative in a right neighbourhood of t\* [D, obvious].
It is weaker than (M_δ) (K = 0) and asks for no sign.

**Numerical status of (B_K) [N].** In all the data of `continuum-push/mc/out_M.txt` (β from 0.5 to 14, N = 2, 3, 4, 6) c_N lies
between −0.010 ± 0.032 and +0.82: no significant negative value, and |c_N| ≤ 0.82. The new data are in §4.

### 2.2 "Band" variant [D, obvious]
If (P3\*) holds with the same η and k₀ on **every** ray t ∈ [t\*, t\*\*] (t\*\* > t\*), then for N ≥ t\*\*/(t\*\* − t\*) the
intervals [N/t\*\*, N/t\*] cover all large β and no monotonicity is needed. CP′ says that one ray plus the bound (B_K)
gives the band.

### 2.3 The minimal form: sublevel sets [D]
The proof of Theorem CP uses (M_δ) only as: **(S_η)** "if δ(N_k³; β_k) ≤ η then δ(N_k³; β) ≤ η for β ∈ [β_{k−1}, β_k]".
It is implied by: "the sublevel set {β : δ(N³; β) ≤ η} is an interval [0, b_N(η)]". This form is **true in 2D Ising for
every level below log 2** [N exact, `out_ising_twist.txt`]: δ grows up to a maximum (0.7010 at N = 2; 0.6938 at
N = 10), then decreases while staying above log 2 = 0.693147. The Ising counterexample therefore concerns only levels
≥ 0.693, i.e. 110 times the threshold 1/160. By SA's dichotomy (C-361-6(2), l. 26257: "δ(N³) ≤ 0.008625 for one N ≥ 3"
is equivalent to δ → 0) the region δ ≤ η lies inside the single-state phase; the Ising decrease happens where there are
two states. **This does not prove (S_η) for SU(2)** [C]: it says the known counterexample does not contradict it.

### 2.4 Why convexity alone is not enough [D + S]
**Lemma C [D].** For β₁ < β < β₂: δ(N³; β) ≤ max{δ(N³; β₁), δ(N³; β₂)} + (3/4)·N³·(β₂ − β₁)·[e_∞(β₁⁺) − e_∞(β₂⁻)].
*Proof.* F(N³; ·) is convex (its second derivative is a variance), so it lies below its chord; P is convex, and the
distance between the chord of P and P is at most s(1−s)(β₂−β₁)(P′(β₂⁻) − P′(β₁⁺)) ≤ ¼(β₂−β₁)·3·[e_∞(β₁⁺) − e_∞(β₂⁻)]. ∎
Both endpoints are known: δ(N_k³; β_k) ≤ η by (P3\*) and δ(N_k³; β_{k−1}) ≤ (3ρ²−3ρ+1)·η by Lemma A′.
**But the error term is huge [S]:** with e_∞ ≈ 1/β and β₂ − β₁ = 1/t\* it is ≈ (3/4)·N³/(t\*²β²) = 3N/4. To make it ≤ ε
one would need rays at relative distance ≈ √ε·N^{−3/2}: a dense band. The reason: δ″ is the difference of two
variances of order N³/β², and convexity controls only one of them. **Negative outcome.**

## 3. Direct attack: the structure of (M_δ)

### 3.1 A no-go for the tools on the list [D, given the exact counterexample]
2D Ising on the torus has: Griffiths inequalities (GKS I and II) and FKG; convexity of log Z; a high-temperature
expansion with positive coefficients; a positive transfer matrix and reflection positivity; δ ≥ 0, R1.a and Lemma A′
(checked in `continuum-push/` §4.1). And (M_δ) is **false** there for K > K_c (`continuum-push/` §4.3; reconfirmed here by an
independent computation, same drops: 0.0077; 0.0020; 0.0007 for N = 2, 4, 8). Hence **no argument using only these
tools can prove (M_δ)**: a proof must use a fact that is false in Ising at K > K_c (uniqueness of the state, exponential
decay, unbroken centre symmetry). For SU(2), moreover, the second Griffiths inequality is not even available
[K, from memory: known for abelian groups (Ginibre), open for non-abelian ones].

### 3.2 Decomposition into a twist part and a twist-averaged part [D]
Let Z_n, n ∈ ℤ₂³, be the partition function of the torus N³ with centre twist n (sign reversed on a column of
plaquettes for each plane with n ≠ 0); Z₀ = Z. Define
**δ_tw := log(8·Z₀/Σ_n Z_n)**, **δ_Σ := log(Σ_n Z_n/8) − N³P**, so that **δ = δ_tw + δ_Σ** (identity).
- 0 ≤ δ_tw ≤ log 8 [D, given 0 ≤ Z_n ≤ Z₀: for one twist it is Z⁻/Z = 1 − 2z₋ ∈ [0, 1], `bh-foundation/` l. 91–100 (via)];
  δ_Σ ≥ −log 8 [D].
- **δ_tw is monotone if every ratio Z_n/Z₀ is non-increasing in β** [D, obvious]. For a single twist Z⁻/Z = 1 − 2z₋: the
  condition is **(M_U): z₋(N³; β) is non-decreasing in β** (the weight of odd electric flux grows with β).
- ∂_β log(Z_n/Z₀) = ⟨S_n⟩_n − ⟨S₀⟩₀ with S_n = Σ_p s_p^{(n)}·½ tr U_p: (M_U) says that **the twisted sector has plaquette
  energy not smaller** than the periodic one.

**Theorem (Ising, and ℤ₂ gauge) [D, with Griffiths' inequality from memory].** In the ferromagnetic Ising model on a
finite graph, let Z′ be the partition function with the sign of some couplings reversed. Then Z′/Z is non-increasing in
K. *Proof.* ∂_K log(Z′/Z) = Σ_b [s_b⟨σσ⟩′_b − ⟨σσ⟩_b], and |⟨σ_A⟩_{J′}| ≤ ⟨σ_A⟩_J if |J′| ≤ J (Griffiths). ∎
The same holds for ℤ₂ gauge theory (a generalised Ising model). So there **δ_tw is monotone by theorem**.

**Where Ising fails [N exact]** (`ising_twist.py` → `out_ising_twist.txt`; torus N×N, N = 2, 3, 4, 6, 8, 10, exact transfer
matrix, four boundary conditions):

| N | total drop of δ | drop of δ_tw | drop of δ_Σ | maximum of δ (at K) | minimum of δ_Σ |
|---|---|---|---|---|---|
| 2 | 0.00774 | 0 | 0.668 | 0.70102 (0.58) | −0.6596 |
| 4 | 0.00200 | 0 | 0.695 | 0.69515 (0.54) | −0.6926 |
| 8 | 0.00070 | 0 | 0.694 | 0.69385 (0.50) | −0.6932 |
| 10 | 0.00062 | 0 | 0.694 | 0.69376 (0.49) | −0.6932 |

δ_tw rises from 0 to log 4; δ_Σ is positive and tiny in the disordered phase (between 0.04 and 0.11 times δ_tw² at the
tabulated points), turns negative shortly **before** K_c (N = 4: −0.0042 at K = 0.40) and falls to −log 2. The drop of δ is
the small difference between an almost equal rise and fall. **The failure lies entirely in the twist-averaged part**, and
it is the signature of symmetry breaking (twisted sectors die out, the twist sum loses a factor).

### 3.3 What follows for SU(2) [S, C]
- **(M_δ) ⇐ (M_U) for all twists + (M_Σ)** [D, obvious], with (M_Σ): δ_Σ non-decreasing. Both [C].
- **Dilute torelon gas [S].** If Z_n ≈ e^{N³P}·exp(Σ_k (−1)^{n_k} w), with w the weight of a flux tube winding one
  direction (w ≈ e^{−σN²} up to prefactors), then δ_tw ≈ 3w − 3 log cosh w and δ_Σ ≈ 3 log cosh w ≈ δ_tw²/6:
  **in the window where δ ≤ 1/160 the part δ_Σ is second order (≲ 10⁻⁵)** and (M_δ) is, in substance, (M_U). The exact
  Ising data confirm the order of magnitude (δ_Σ ≈ 0.04–0.11·δ_tw²) [N].
- **(M_U) is a missing Griffiths inequality [C].** In ℤ₂ and Ising it is a theorem; for SU(2) it would say
  ⟨tr U_p⟩ twisted ≤ ⟨tr U_p⟩ periodic, sum by sum. I cannot prove it. Failed attempts: (a) character expansion: the
  coefficients c_j(β) are positive, but the group integral of characters in 3D (products of 6j symbols) has no definite
  sign; (b) writing U = ±V and conditioning on V: the induced ℤ₂ couplings, (β/2)·tr V_p, have variable sign (frustrated
  model, Griffiths fails); (c) flux representation: Z_n/Z₀ = Σ_e (−1)^{e·n} q_e with q_e ≥ 0 the weights of the electric
  sectors, but the β-dependence of q_e goes through the derivatives of the levels.
- **Spectral condition** (`continuum-push/` §4.3) [D]: (M_δ) holds if all gaps in lattice units are non-increasing in β.
  In Ising the gaps decrease up to K_c and then **rise again**: this is what the ordered phase breaks. In 3D SU(2) the
  critical point is β = ∞ and every lattice mass is expected to decrease for all β [C]: it is the statement "the
  correlation length is monotone in β", a theorem for models with Griffiths II and not for SU(2).

### 3.4 Why the Ising counterexample does not apply: an honest answer
There is no **theorem** excluding it. There are three facts:
1. [D] Theorem CP does not use (M_δ) but (S_η) or (B_K), and the counterexample does not contradict (S_η) below log 2 (§2.3);
2. [D + N exact] the failure lies in δ_Σ and requires the twisted sectors to die out (δ_tw near its maximum), i.e.
   δ ≳ log 2; in the CP window δ ≤ 1/160 and the twists are almost free;
3. [S] in SU(2) at fixed N and β → ∞ the twists die out all the same (small torus), but δ does not saturate: it grows like
   log β (continuous group, toron modes), and the data of `continuum-push/` give c_N > 0 up to β = 14.

## 4. Numerical check in the useful window [N]

**Method.** dδ/dβ = 3N³(e_∞ − e_N). New code `mc/su2hb.c` (Kennedy–Pendleton heat bath only), with the **link-integrated**
estimator: when a link with staple sum of modulus k is updated, the conditional expectation k·I₂(βk)/I₁(βk) is
accumulated instead of the plaquette. It is unbiased and free; together with the leaner code it gives, at equal time, an
error about 4 times smaller than `continuum-push/mc/`. The plain estimator, measured every 16 sweeps, serves as a check:
the 15 differences between the two lie between −0.9 and +1.7 standard errors. e_∞ is replaced by e_8 (β ≤ 2.5) or e_12
(β ≥ 2.9), with size t_ref ≥ 3.2. 15 runs of 4.5·10⁷ (N = 4), 1.35·10⁷ (N = 6), 5.7·10⁶ (N = 8), 1.65·10⁶ (N = 12) sweeps;
three runs interrupted on 13 December were completed on the 14th with different seeds (`run_mc2.sh`). Blocked errors.
Other variance reductions considered and discarded [S]: dynamical twists (in the window the sectors are almost
equiprobable: the signal is a relative deviation 10⁻³ on a frequency 1/8); a "snake" on the twists (same cost as brute
force); coupled chains with common random numbers (non-contractive dynamics at these β).

**Results** (`mc/out_mc.txt`); d = e_ref − e_N in units 10⁻⁶; c_N = βN³d:

| N | β | t | d ± err | d/err | dδ/dβ ± err | c_N ± err |
|---|---|---|---|---|---|---|
| 4 | 1.60 | 2.50 | −7.5 ± 4.4 | −1.7 | −0.0014 ± 0.0009 | −0.0008 ± 0.0004 |
| 4 | 1.90 | 2.11 | −5.6 ± 5.5 | −1.0 | −0.0011 ± 0.0011 | −0.0007 ± 0.0007 |
| 4 | 2.20 | 1.82 | +11.0 ± 6.2 | +1.8 | +0.0021 ± 0.0012 | +0.0016 ± 0.0009 |
| 4 | 2.50 | 1.60 | +68.7 ± 6.8 | +10.2 | +0.0132 ± 0.0013 | +0.0110 ± 0.0011 |
| 6 | 2.50 | 2.40 | +5.7 ± 6.9 | +0.8 | +0.0037 ± 0.0045 | +0.0031 ± 0.0037 |
| 6 | 2.90 | 2.07 | −5.6 ± 6.6 | −0.9 | −0.0036 ± 0.0043 | −0.0035 ± 0.0041 |
| 6 | 3.30 | 1.82 | +10.1 ± 6.3 | +1.6 | +0.0065 ± 0.0041 | +0.0072 ± 0.0045 |
| 6 | 3.75 | 1.60 | +36.4 ± 5.3 | +6.9 | +0.0236 ± 0.0035 | +0.0295 ± 0.0043 |

| N | window in β (in t) | δ(β_max) − δ(β_min) | negative variation, 2σ upper bound | K at 2σ | 3K·log(N/(N−1)) |
|---|---|---|---|---|---|
| 4 | [1.6, 2.5] (2.5 → 1.6) | +0.0021 ± 0.0006 (+3.9σ) | ≤ 0.0015 | 0.0020 | 0.0018 |
| 6 | [2.5, 3.75] (2.4 → 1.6) | +0.0073 ± 0.0027 (+2.7σ) | ≤ 0.0066 | 0.0118 | 0.0065 |

**Honest reading.**
- **The sign is decided only at t = 1.6** (positive, 10σ and 7σ). At t ≈ 1.8 it is positive at less than 2σ on both
  lattices (together: about 2.4σ). At t ≥ 2.1 the signal is below the error; the two N = 4 points are negative (−1.7σ and
  −1.0σ), compatible with zero and **not** a violation. Six points out of eight do not decide the sign: **the goal "decide
  the sign over the whole window" is not reached.**
- **The size is bounded.** Where the sign is not visible, |dδ/dβ| ≤ 0.003 (N = 4) and ≤ 0.013 (N = 6) at 2σ. For N = 4 the
  possible negative variation (≤ 0.0015) is a quarter of 1/160: in the sense of CP′ the data suffice, provided η ≤ 0.0047.
  For N = 6 the upper bound (0.0066) exceeds 1/160: **the data do not suffice**; an error about 3 times smaller would be
  needed (9 times the time: ≈ 2.5 hours per point on one thread). The cost grows like N⁶ at fixed error on δ: the method
  does not scale beyond N ≈ 8.
- **Scaling is not there yet:** c_4(t = 1.6) = 0.011 and c_6(t = 1.6) = 0.030 differ by a factor 2.7: at β ≈ 2.5 lattice
  artefacts are large. Extrapolating from N = 4, 6 to the continuum is not legitimate.
- **Consistency with §3.3 [S]:** the signal drops very fast with t (factor ≥ 6 between t = 1.6 and 1.82), as a torelon
  weight e^{−σN²} would; where δ is measurable, it grows with β.
- Limits: one seed per point (two in the three completed runs); e_ref in place of e_∞ (the expected effect at t_ref ≥ 3.2
  is far below the error [S]); no independent verification of the code beyond the comparison of the two estimators and
  with `continuum-push/` (e_4(2.5) = 0.452682(41) there, 0.452700(5) here; e_8(2.5) = 0.452742(45) there, 0.452769(5) here).

## 5. Verdict and next steps

**Proved here [D].** Theorem CP′ and its corollary (a one-sided bound suffices, with any K, and the error does not
accumulate); the sublevel form (S_η); Lemma C (with a negative outcome for convexity); the decomposition δ = δ_tw + δ_Σ; the
monotonicity of δ_tw in Ising and in ℤ₂ gauge theory (with Griffiths from memory); the no-go for the tools on the list.
**None of these proves (M_δ), nor the continuum gap.**
**Numerical [N].** Exact Ising: the failure lies in δ_Σ and only above log 2. 3D SU(2): positive sign at t = 1.6; not
decided for t ≥ 1.8; bounded negative variation (within the margin for N = 4, not for N = 6).
**Open [C].** (M_δ), (S_η), (B_K) for 3D SU(2) in the intermediate band; (M_U) (Griffiths for the twist); (M_Σ).

**Relation to the results that arrived meanwhile** (only outcomes read; not reviewed by me).
`monotonicity-cert/` covers very small β and β → ∞ at fixed N: nothing new here on those regimes. `continuum-toy/` proves
(M_δ) in 2D: not repeated. `osare-astra-4/` bypasses (M_δ) with (K4), a **two-sided control of the fourth cumulant** after two
doublings; **(B_K) is a different alternative**: a **one-sided control of the first derivative** (plaquette energy) on the
seed cube, with no doubling and no loss of physical size (ρ → 1 instead of the factor 4–5). Neither is proved; both
plausibly hold in U(1) too, so the physical content stays in (P3\*).
**What distinguishes SU(2) from Ising and from U(1) [S].** From Ising: the absence of a phase with broken centre symmetry
in the infinite-volume limit; it is the only place where (M_δ) fails there (§3.2). From U(1): **nothing, as far as (M_δ) is
concerned**: U(1) has Ginibre, so (M_U) is plausibly a theorem there, and monotonicity does not distinguish the two
models. The difference lies entirely in the seed: in Villain U(1) the seed fails (`continuum-toy/` §2), in SU(2) it is
conjectured to hold. So **(M_δ) is not the place to look for non-abelian specificity**; (P3\*) is.

**Useful steps.**
1. Referee of another model on §2.1 (CP′) and §3.2 (decomposition, Griffiths theorem).
2. Search the literature for a "twisted ≤ periodic" inequality for expectations in SU(2) (the version for Z is known);
   if it existed, (M_U) would be a theorem and only δ_Σ, second order, would remain.
3. For N = 6, 8: not the plaquette energy, but a direct measurement of z₋(β) at fixed N (methods of `center-twist/`) at
   three β: it checks (M_U), which in the window is almost all of (M_δ).
4. Proving (B_K) is proving that the finite-N Casimir function has bounded slope at t\*: to be asked of whoever controls
   the UV (SA), together with (P3\*).

## 6. Limits, files, reproduction

- Not reviewed. Griffiths' inequality for sign changes, the status of GKS II for non-abelian groups and 0 ≤ Z_n ≤ Z₀ for
  multiple twists are cited from memory or "via" (for one twist: `bh-foundation/`).
- The no-go of §3.1 concerns arguments using **only** those tools; it does not exclude proofs that add others.
- The torelon gas of §3.3 is a heuristic; δ_Σ in SU(2) has not been measured.
- Monte Carlo: see the limits at the end of §4. Ising: floating point, N ≤ 10, K grid of step 0.01.
- Of SA I read only the lines indicated; none of their proofs was verified here.

| File | Content |
|---|---|
| `ising_twist.py` → `out_ising_twist.txt` | exact 2D Ising: δ, δ_tw, δ_Σ, twist ratios |
| `mc/su2hb.c` | 3D SU(2) Monte Carlo, heat bath, link-integrated estimator |
| `mc/run_mc.sh`, `mc/tasks.txt`; `mc/run_mc2.sh`, `mc/tasks2.txt` | batch of 15 runs; completion of 3 runs |
| `mc/raw/` | raw outputs, one line per bin (`*_b.txt`: completions) |
| `mc/analyze.py` → `mc/out_mc.txt` | tables of §4 |

Reproduction (from the project root): `.venv/bin/python monotonicity-M/ising_twist.py > monotonicity-M/out_ising_twist.txt`
(≈ 1 min); `gcc -O3 -march=native -o monotonicity-M/mc/su2hb monotonicity-M/mc/su2hb.c -lm && monotonicity-M/mc/run_mc.sh`
(≈ 80–95 min, 3 processes, each run under 20 min); `.venv/bin/python monotonicity-M/mc/analyze.py > monotonicity-M/mc/out_mc.txt`.
