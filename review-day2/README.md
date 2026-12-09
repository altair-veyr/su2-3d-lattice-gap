# Referee giorno 2 — identità twist↔traccia, FL4, bi-step (Day-2 referee — twist↔trace identity, FL4, bi-step)
*English version below: [English version](#english-version)*

Referee indipendente (Claude Sonnet 5.5), 1 dic 2026. Nessun commit, nessuna installazione.
Tutto in `review-day2/`. Etichette: **[D]** dimostrato (prova scritta qui), **[D\*]** dimostrato sotto ipotesi
dichiarate, **[V]** verificato numericamente (calcolo esatto su gruppo finito, doppia precisione),
**[N]** numerico/Monte Carlo, **[L]** letteratura/sorgente aperta e riletta, **[C]** non dimostrato.
Stato di review di questo rapporto: *non rivisto*.

File: `tw_check.py`, `tw_run.py`, `tw_zhat.py` (verifica indipendente, §1.7), `quad_check.py`,
`attrib.py` (§2), copie di `summary_fl4.py` e dei dati per la riesecuzione, `summary_rerun.json`,
`out_*.txt` (log).

---

## 1. Identità twist ↔ traccia per SU(2) Wilson 3D

### 1.0 Enunciato

Toro n = (n₁,n₂,n₃), n_a ≥ 1 (sono ammessi lati 1 e 2: link e placchette periodici letti con le
stesse formule). Link U_a(x) ∈ G = SU(2) (misura di Haar normalizzata). Placchetta p = (x,μ<ν):
U_p = U_μ(x) U_ν(x+μ) U_μ(x+ν)⁻¹ U_ν(x)⁻¹. Peso w(g) = exp(β(½ tr g − 1)) > 0, β > 0.

**Colonne e twist.** Per a ∈ {1,2,3} e posizione trasversa c = (c_b,c_c) (b<c gli altri due assi) la
colonna C_a(c) è l'insieme delle placchette del piano (b,c) con x_b = c_b, x_c = c_c, per **tutti** gli
x_a (placchette di normale a). Per z ∈ Z₂³ e posizioni c = (c₁,c₂,c₃) si pone
Z[z;c] = ∫ ∏ dU ∏_p w(s_p U_p), con s_p = −1 sulle colonne C_a(c_a) con z_a = 1 e +1 altrove.
Le tre famiglie sono sottoinsiemi disgiunti (piani diversi). Poiché w(−g) = e^{β(−½ tr g −1)} > 0,
**Z[z;c] > 0** (integrando positivo): tutti i rapporti Z[z]/Z sono positivi.

**Lemma 0 (posizione) [D].** Z[z;c] non dipende da c.
*Prova.* Per la colonna di normale 3 in (c₁,c₂): si moltiplichino per −1 i link U₂(c₁+1,c₂,x₃) per ogni x₃.
Questo è un cambio di variabili che conserva Haar. Una placchetta (1,2) in base (x₁,c₂,x₃) contiene
U₂(x₁+1,c₂,x₃) e U₂(x₁,c₂,x₃): cambia segno esattamente per x₁ = c₁ e x₁ = c₁+1 (per ogni x₃).
Le placchette (2,3) contengono U₂(x₂,x₃) e U₂(x₂,x₃+1) con gli stessi (x₁,x₂): due ribaltamenti, nessun
effetto (per n₃ = 1 lo stesso link compare due volte). Le placchette (1,3) non contengono link 2.
Quindi la colonna in c₁ diventa la colonna in c₁+1 (il segno su c₁ si cancella due volte), e le altre
colonne sono intatte. Gli altri spostamenti seguono per simmetria degli assi. ∎

Quindi **Z[z]** è ben definita. (Il README di `fluxfree/` non fissa la posizione: questo lemma è
quello che manca.)

**Operatori.** Si fissa l'asse tempo i e j<k gli altri due. Fetta Λ = Z_{n_j}×Z_{n_k}, X = G^{E_s} lo spazio
dei link spaziali di una fetta, L²(X) rispetto a Haar. Sia
- W(U) = ∏_{p spaziale} w(U_p) e W₁ = W con il segno −1 sulla placchetta spaziale p\* = (j,k) in posizione
  (c_j,c_k) (colonna di z_i): moltiplicatori gauge-invarianti positivi;
- M(U′,U) = ∫ ∏_y dV_y ∏_{(y,d), d∈{j,k}} w(V_y U_d(y) V_{y+d}⁻¹ U′_d(y)⁻¹) (integrale sui link
  temporali di un passo; ogni link temporale compare solo nelle placchette tempo-spazio di quel passo);
- T_m = W_m^{1/2} M W_m^{1/2}, m ∈ {0,1}, W₀ = W;
- S_k: (S_k f)(U) = f(S_k U), dove S_k U ha U_k(y) → −U_k(y) per i link k con y_k = k₀ (per ogni y_j);
  S_j analogamente con i link j a y_j = j₀. Sono involuzioni unitarie che commutano fra loro.

**Teorema [D] (identità twist↔traccia).** Per ogni i, n_i ≥ 1 e z ∈ Z₂³, con le colonne
C_i(c_j,c_k) = p\* (z_i), C_j(x_i = n_i−1, x_k = k₀) (z_j), C_k(x_i = n_i−1, x_j = j₀) (z_k):

  **Z[z] = Tr_{L²(X)} ( S_k^{z_j} S_j^{z_k} T_{z_i}^{n_i} ),**

con T_m positivi, autoaggiunti, di classe traccia, T_m = P_G T_m P_G, [S_a,T_m] = 0, [S_j,S_k] = 0.

La (ii) di `fluxfree/README.md` §1 (con Tr_{H_m}) è questo enunciato, perché T_m annulla il complemento
ortogonale di H = Ran P_G (Lemma 1c).

### 1.1 Lemma 1: M è un operatore positivo, gauge-invariante, di classe traccia [D]

(a) *Positività del nucleo.* I coefficienti di Fourier di w sono, con n = 2j ≥ 0,
c_n = ∫ w χ_n = e^{−β}(I_n(β) − I_{n+2}(β)) > 0, perché I_ν(β) è strettamente decrescente in ν ≥ 0
(per ½ tr g = cos θ, χ_n = sin((n+1)θ)/sin θ, e sin((n+1)θ) sin θ = ½[cos nθ − cos(n+2)θ]).
Inoltre Σ c_n (n+1) = w(1) < ∞, quindi w = Σ c_n χ_n converge uniformemente. Da
χ_n(gh⁻¹) = Σ_{ab} D^n_{ab}(g) conj D^n_{ab}(h) segue, per Q(X,Y) := ∏_ℓ w(X_ℓ Y_ℓ⁻¹),
Q(X,Y) = Σ_ν φ_ν(X) conj φ_ν(Y) (prodotto tensore dei nuclei dei singoli link, convergenza uniforme):
nucleo di tipo positivo, reale e simmetrico (w(g⁻¹) = w(g)).
Con l'azione di gauge (V·U)_d(y) = V_y U_d(y) V_{y+d}⁻¹ si ha M(U′,U) = ∫dV Q(V·U, U′).
Q è invariante per gauge simultanea (w è funzione di classe). Quindi
∫dV Q(V·U,U′) = ∫dV∫dV′ Q(V·U,V′·U′) = Σ_ν (Pφ_ν)(U) conj (Pφ_ν)(U′), con (Pφ)(U) = ∫dV φ(V·U).
Dunque M ≥ 0, con nucleo continuo su uno spazio compatto: per Mercer è di classe traccia, con
tr M = ∫M(U,U)dU.
(b) *Invarianza.* M(U′^{g′},U^{g}) = M(U′,U) per gauge indipendenti su U e U′ (si sostituisce
V_y → g′_y⁻¹V_y g_y e si usa la ciclicità della traccia). Quindi M = P_G M P_G, con P_G la media
sulle gauge. W e W₁ sono gauge-invarianti (la placchetta cambiata di segno resta una funzione
di classe di U_p), quindi T_m = P_G T_m P_G.
(c) T_m = W_m^{1/2} M W_m^{1/2} ≥ 0, di classe traccia (W_m limitato). Come T_m annulla (Ran P_G)^⊥,
Tr_{L²(X)} = Tr_{H}.

### 1.2 Lemma 2: simmetrie di centro [D]

Sia ε: link → {±1} con ε = −1 su un taglio e S_ε U = εU.
(a) W(S_εU) = W(U), W₁(S_εU) = W₁(U). Una placchetta spaziale (j,k) in base (y_j,y_k) contiene U_j(y_j,y_k),
U_j(y_j,y_k+1) (stesso y_j) e U_k(y_j,y_k), U_k(y_j+1,y_k) (stesso y_k): ogni taglio la ribalta zero
o due volte. Vale anche per n_j = 1 o n_k = 1 (stesso link due volte, segno al quadrato).
(b) M(S_εU′,S_εU) = M(U′,U): ogni placchetta tempo-spazio contiene U_d(y) e U′_d(y) con lo stesso
ε_{(y,d)}, e ε² = 1.
(c) S_ε commuta con le gauge, perché −1 è centrale: ε g U g′⁻¹ = g (εU) g′⁻¹.
Quindi S_ε commuta con W_m, M, P_G, e [S_ε,T_m] = 0: (S T S⁻¹)(U′,U) = T(SU′,SU) = T(U′,U).

### 1.3 Prova del Teorema [D]

Z[z] = ∫ ∏_{t,x} dU_·(t) ∏_{t} W_{(m_t)}(U(t)) ∏_t Ξ_t(U(t+1),U(t)), dove la fetta t ha i link spaziali
U(t) ∈ X (t ∈ Z_{n_i}), e per ogni passo t→t+1 si integrano i link temporali V_y(t).
Senza twist tempo-spazio, ognuno dei passi è M e ogni fetta pesa W (o W₁ se z_i = 1: la colonna C_i
attraversa tutte le fette in p\*). Dunque Z[z_i,z_j=z_k=0] = ∫∏ dU(t) ∏ T(U(t+1),U(t)) = Tr T_{z_i}^{n_i}
(T con nucleo continuo, Fubini).
Con le colonne z_j, z_k nel passo n_i−1 → 0: i segni su (i,k) a y_k = k₀ (per ogni y_j) e su (i,j) a y_j = j₀
(per ogni y_k) sono ottenuti da U′_k(y) → −U′_k(y) (y_k = k₀) e U′_j(y) → −U′_j(y) (y_j = j₀) nel solo passo
n_i−1 → 0, perché in w(V_yU_d V_{y+d}⁻¹ U′_d⁻¹) il fattore ε entra come w(ε·g) = w con segno cambiato per
g la placchetta; una placchetta (i,k) non contiene link j, quindi i due insiemi non interferiscono. Nel
nucleo, questo è T(S U′,U) = (S T)(U′,U) con S = S_k^{z_j}S_j^{z_k} (usando W(S U′) = W(U′)).
Il nucleo di Tr(S T T^{n_i−1}) è ∫ (ST)(U(0),U(n_i−1)) ∏T. Segue la formula. ∎

I casi per numero di componenti non nulle sono tutti coperti dalla stessa prova, perché le tre colonne
sono disgiunte e le tre azioni (W₁, S_k, S_j) agiscono su placchette diverse:

| componenti | z | Z[z] |
|---|---|---|
| 0 | (0,0,0) | Tr T₀^{n_i} |
| 1 | e_i | Tr T₁^{n_i} |
| 1 | e_j | Tr(S_k T₀^{n_i}) |
| 1 | e_k | Tr(S_j T₀^{n_i}) |
| 2 | e_j+e_k | Tr(S_kS_j T₀^{n_i}) |
| 2 | e_i+e_j | Tr(S_k T₁^{n_i}) |
| 2 | e_i+e_k | Tr(S_j T₁^{n_i}) |
| 3 | (1,1,1) | Tr(S_kS_j T₁^{n_i}) |

L'enunciato vale per ogni gruppo compatto con un elemento centrale di ordine 2 e un peso w di tipo
positivo con coefficienti c_n ≥ 0, in particolare per i sottogruppi finiti di SU(2) che contengono −1
(Q₈, 2T, 2I). Per un asse tempo diverso si ottiene un'altra espressione di Z[z]: l'accordo fra le tre
è un controllo, non un'ipotesi (§1.7).

### 1.4 Conseguenze [D]

1. **Positività dei blocchi e commutazione.** T₀, T₁ ≥ 0, [S_a,T_m] = 0, [S_j,S_k] = 0: spettro congiunto
   su H; Z[z] = Σ_α ε_α λ_α^{n_i} con ε_α ∈ {±1}.
2. **Proiezione e (1.1).** Sommando su z_j,z_k, ¼Σ_{z_j,z_k}(−1)^{f_jz_j+f_kz_k} S_k^{z_j}S_j^{z_k} = P_e, il
   proiettore su S_k = (−1)^{f_j}, S_j = (−1)^{f_k}. Quindi
   Ẑ[f] = ½ Σ_m (−1)^{f_i m} Tr(P_e T_m^{n_i}), con e_k = f_j, e_j = f_k: è la (1.1) di `fluxfree/README.md`,
   e ne segue Ẑ[f] ≥ 0 se qualche f_i = 0, per ogni direzione i con f_i = 0. L'etichetta e = (e_j,e_k)
   di quel README è coerente con il mio S_k ↔ f_j.
3. **Z[z] ≤ Z per ogni z** (con la correzione a due passi che il primo referee aveva chiesto e che il README
   non riporta): se z ha una componente z_i = 0, Z[z] = Σ ε λ^{n_i} ≤ Σ λ^{n_i} = Tr T₀^{n_i} = Z con T = T₀.
   Se z = (1,1,1): Z[111] ≤ Tr T₁^{n_i} = Z[e_i] (stessa argomentazione con T₁), e Z[e_i] letta
   dall'asse j ≠ i è Tr(S T₀^{n_j}) ≤ Z. Il passo "S = ±1 commuta con T ≥ 0" da solo non basta quando
   tutte le componenti sono non nulle. In più Z[z] > 0.
4. **Ẑ₀ > 0 e R := Z/Ẑ₀ − 1 ≥ 0.** Ẑ₀ = ½(Y₀+Y₁) ≥ ½Tr(P₀T₀^n) ≥ ½λ₀^n > 0 (il fondamentale è pari: nogo §3.1);
   Ẑ₀ = ⅛ΣZ[z] ≤ Z.
5. **nogo §3.1 (x ≥ −log(¼ΣZ[k]/Z)).** Con Π₀ = ¼Σ_{k∈Z₂²}S^k: Tr(T^nΠ₀) = ¼ΣZ[(0,k)], quindi
   P ≤ w₀ ≤ Tr(Π₀T^n)/Tr T^n dà la formula. [D] con questa prova.

### 1.5 Verifiche numeriche [V]

Implementazione indipendente (`tw_check.py`), scritta dalla derivazione sopra e non dal codice di
`fluxfree-L4/check_group.py`: enumerazione brute force su **tutte** le configurazioni (senza gauge fixing)
contro la formula di traccia, 8 twist, colonne in posizioni casuali (anche per testare il Lemma 0).

| gruppo | toro | β | direzioni tempo | max errore relativo |
|---|---|---|---|---|
| Q₈ | (1,1,2) | 0,9 | 0, 1, 2 | 2,0·10⁻¹⁵ |
| 2T | (1,1,2) | 1,5 | 2 | 3,2·10⁻¹⁵ |
| 2I (120 elementi) | (1,1,1) | 1,5 | 0, 1, 2 | 3,3·10⁻¹⁶ |

Posizione delle colonne: differenza relativa fra brute force con posizioni diverse = 0 (Lemma 0). Rapporti
Z[z]/Z a Q₈ e 2T uguali (a 6 cifre) a quelli di `fluxfree-L4/check_group.log`. Il toro (1,1,1) non prova
il prodotto di più passi (n_i = 1): lo provano Q₈ e 2T su (1,1,2) con n_i = 2 nella direzione tempo 2.
Non è stato verificato SU(2) continuo (non c'è enumerazione); vale la prova.

Verifica della (1.1) e delle proprietà (`tw_zhat.py`, `tw_check.py`): Ẑ[f] = ½Σ_m(−1)^{f_i m}Tr(P_eT_m^n) con
e_k = f_j, e_j = f_k: errore relativo massimo 1,3·10⁻¹³ (Q₈ (1,1,3) β=1,5), 1,3·10⁻¹⁴ (Q₈ (1,1,2)),
8,4·10⁻¹⁵ (2T (1,1,2)). [S,T_m] = 0 esatto; autovalore minimo di T_m / massimo ≥ −7·10⁻¹⁶ (positività [V]).
Z[z]/Z ≤ 0,79 (Q₈), 0,62 (2T), 0,33 (2I) e Ẑ[f] > 0 per tutti gli f nei casi provati.

### 1.6 Errori e lacune nei testi

1. `fluxfree/README.md` §1, "Z[z] ≤ Z perché Tr(ST^t) ≤ Tr T^t": vale solo per z con una componente nulla;
   per z = (1,1,1) servono due passi (§1.4.3). Segnalato dal primo referee, **non corretto** nel README.
2. `fluxfree/README.md` non fissa la posizione delle colonne: serve il Lemma 0.
3. `nogo/README.md` §3.1 passo 2 ("stesso cambio di variabili"): corretto ma incompleto; qui il S_k va applicato al
   solo passo di chiusura, con W invariante (Lemma 2a). Dettaglio che nel testo manca.
4. `su2-design/lemma-su2.md` §1 "Tracce sul toro": formula Σ_k(−1)^{e·k} Tr(C^kT^t) coerente con 1.4.2. La
   positività di T₁ (twist magnetico) non vi è trattata: è banale (W₁ > 0).
5. Nessun errore di segno o di etichetta trovato nella (1.1) né nel legame e ↔ f.

**Verdetto 1.** (T_tw)(i)–(ii) per SU(2) Wilson 3D: **[D]**, prova completa sopra (qualunque n_a ≥ 1), controllata
[V] su Q₈, 2T, 2I. Il Teorema FF diventa condizionato solo a R, R, Q, P (già rivisti), non più a (T_tw).
Manca: un secondo referee di altro modello su questa prova; il caso del SU(2) continuo non ha test numerico diretto.

---

## 2. fluxfree-L4/README.md

**Riesecuzione.** `summary_fl4.py` (senza `--bins`) su `analysis_out.json` e `checks_fl4.json`: **JSON identico**
a `summary_fl4.json` (14 s, `summary_rerun.json`). Gli arrotondamenti della tabella sono per eccesso. [N]

**Formule.** Ho riderivato a mano la catena di `ff_tight.py` dai Lemmi R, Q, P: a = G(ẑ,r₂) (d̂₁(n,2n,2n) = ẑ
per simmetria di Ẑ₀), B₁ = 2ẑ + a + 2L(r₃) (R con i=3, j=1), ρ_b, ρ_c₂, ρ_c da (P1), d̂₂(4n,n,n) da R + Q. Ogni passo
è corretto e coerente con `fluxfree/README.md` §3; C₁ coincide con quello dell'originale. Le formule di
`analyze.py` (d̂ = d + 2log m − log m′; ρ_i = Σ(−1)^{z_i}r_z/Σr_z; R₂ = 1/m(4,4,4) − 1; r₀…r₄ ↔ tori/assi; mappa
delle maschere per permutazione) sono giuste. Nessun errore di formula. [D\*] (ora [D] grazie a §1).

**Statistica.**
- Il P97,5 è il percentile di f(dati + rumore gaussiano) con i dati misurati al centro: è un limite
  credibile "a prior piatto", non un limite di confidenza; i troncamenti (ρ ≥ 0, R₂ ≥ 0, v = max(·,0)) vanno
  nel verso conservativo. Le "centrali" non sono stime centrali: sono f(media) con soglia, e sono di molti ordini
  sotto la media dei campioni (β=1: 4·10⁻⁷ contro P84 = 8·10⁻⁴). Non monotone: 0,00013 (1,5), 0,0091 (1,508),
  0,0011 (1,55), 0,0005 (1,6). Solo i P97,5 hanno senso, e anche questi sono a 1,508 cinque volte i vicini (0,0218 contro
  0,0030/0,0039): il rumore su R₂ (8·R₂ ≈ 0,008) domina fino a β ≈ 1,75.
- Attribuzione (`attrib.py`, 20000 estrazioni, riproduce 0,03812 e 0,04685): a β=2,0 (2,1) il P97,5 passa da 0,0381
  (0,0468) a 0,0322 (0,0389) senza rumore sui ponti, a 0,0351 (0,0438) senza rumore su 4³; i tori 2³ e (4,2,2)
  contano ≤ 0,0005. Il valore senza rumore è 0,0211 (0,0261). Il margine a β=2,1 (0,0032) è meno del contributo di
  uno solo dei due errori dominanti.
- **Resto di quadratura.** Ho stimato lo spettro di Legendre degli integrandi in λ dai 8 nodi (`quad_check.py`,
  β = 1,6 e 2,0, tutti i tori e i ponti): i coefficienti pari di grado ≥ 4 stanno al livello del rumore statistico
  per nodo (≲ 0,03 contro integrali 0,002–0,55) e non crescono: la parte dispari, grande (7–58), si cancella
  esattamente per simmetria dei nodi. Il troncamento di grado ≥ 16 è quindi plausibilmente trascurabile [N]. Non è
  un limite certificato. Il resto non stimato resta dichiarato giustamente.
- hot/cold: max |χ| 2,3–3,5 su ≈ 150 confronti per β: compatibile con il caso. Rapporti su 4³ quasi tutti > 1
  (R₂ centrale negativo a 1,0–1,75): bias dell'ordine 3·10⁻⁴ possibile, effetto ≤ 0,0025 sul limite, non escluso.
- I ponti diretti hanno una centrale a −0,057 ± 0,028 (β=1,6), Δ ≥ 0 esatto: 2σ. Con quattro punti non
  è prova di errori sottostimati, ma i ponti non validano l'errore a 0,03.
- Dato che i P97,5 non sono limiti rigorosi (input MC, nessun certificato), "FF stretto < 0,050 fino a β ≈ 2,1"
  è un'affermazione [N] condizionata al modello d'errore. L'interpolazione 2,11 è corretta.
- **Il modello del fluxfree §4 è contraddetto.** Con a√σ(β) di Teper (la stessa formula del §4), a β=2,1
  n = 2 dà n·a√σ ≈ 1,94, a 2,2 ≈ 1,81; la soglia misurata (P97,5 = 0,05) cade a ≈ 1,9–1,95, contro 1,39 della
  variante stretta (1,794 dell'originale) del modello [C]. Il guadagno per ora è su β ≈ 2,1 (strong coupling),
  non il n ≈ 5–6 del modello. [N, usa a√σ da letteratura citata a memoria]

**Coerenza con Z₂.** Nel `z2-lab` la riga "ordinario L=4" (0,4650) **è** FF stretto (`scan.py`, `physical()`: "FF tight L4" =
(.4213,.4518,.4651); l'ordinario compare solo come "fail" 0,5331–0,5720): il pareggio a L = 4 è per costruzione.
A L = 2, dove Δ(2) è esatto, FF stretto è peggiore (0,17523 contro 0,18088 a δ=0,05): la mappa FF costa L(ρ)
e il fattore 2 di Q. Il confronto giusto è la **mappa ordinaria** applicata agli stessi semi n = 2: l'ho calcolato
in Z₂ (`z2_ordmap.py`, [V]): radice β della mappa ordinaria a L = 4: 0,2179 (δ=0,031), 0,2301 (0,050); FF originale 0,3958, 0,4076;
FF stretto 0,4518, 0,4651. Quindi anche in Z₂ FF vale ≈ 2× sulla mappa ordinaria. Spiegazione: Δ(4) è un numero
unico; FF e mappa ordinaria sono due maggioranti dallo stesso seme n = 2. Nel seme ordinario i pesi di flusso
dominano (SU(2), β=2: x,y,z = 0,44; 0,38; 0,07 contro x̂,ŷ,ẑ = 0,012; 0,038; 0,021) e la mappa ordinaria li
amplifica (non conosce la loro propagazione ρ → ρ²); FF li toglie. La mappa ordinaria dai dati MC dà ∞ da β=1,5
(0,0859 a β=1,0). I "tetti ordinari" della tabella (0,039 a 1,5, ..., 105 a 2,0) sono invece un'altra cosa:
bound diretti su Δ(4) con troncamento di guscio (`su2-L4beta`), limitati dalla tecnica, non dalla mappa.
Il confronto con loro mescola certificato e MC: va detto. Il Δ(4) vero a β=2 (0,029 ± 0,044) resta indeterminato.

**Verdetto 2.** Formule corrette, riesecuzione identica, statistica ragionevole ma solo plug-in [N]; non è un
certificato. Mancano: ponti L=4→8 più precisi (σ ≈ 0,03 ≫ margine), replica indipendente a β ≥ 1,8, un test del
bias su 4³ (R₂), i dati a β = 2,3 (non analizzati), e la correzione del paragrafo sul confronto con Z₂ / tetti.

---

## 3. bi-step/README.md

Controlli sulle sorgenti (`sa-3d/src`):
- Def. 19.1 (s19.txt r. 119–127): e = 2 log Z(l,2l,2l) − log Z(2l,2l,2l) ✓. YM3_II r. 19140 ✓. Segno di e [L,D] ✓
  (= d₁(l,2l,2l) ≥ 0, e(l) ≤ Δ(l) del progetto: Prop. onepair (a)).
- Prop. 19.18 (s19.txt 1823–1835) ✓ come citata; BM(1) 361–372, BM(5) 411–418, Step 12 (2682–2687) ✓: SA ottiene
  e_{K+1} − e_K = 2[d_K(s) − ½d_K(ℓ₀³)], |·| ≤ 2C L^{−K/10}, con |s|/h³ = ½ ✓; C_e = 2C e coda C_e L^{−K/10}/(1 − L^{−1/10}) ✓.
- L > 48·4096²e²⁴ = 2,1331·10¹⁹ (BM(7), YM3_II r. 27108) ✓; ma YM3_II r. 9603 (lista estesa) dà L ≥ 96C_E²e²⁴ > 4·10¹⁹:
  la soglia effettiva dipende dalla lista scelta; da dire. 9c_b > 3,27·10¹¹ ✓ (3,2757). 10^{1,42·10¹¹}, 10^{1,89·10¹²}, 10^{152} ✓.
- Conteggio polimeri 2048·9216ⁿ, C_E = 4096, c_E = log 18432 ✓ (YM3_I r. 37364–37375).

Prove: [D] interpolazione esatta: corretta (f(0) = log Z_β(D), f(1) = log Z_{3β}(3D), f′ = ⟨X⟩, f″ = Var ≥ 0; coarse
bond = prodotto di tre fini disgiunti, Haar). Normalizzazione a_p = 1 − ½tr come in SA ✓, β del progetto coincide.
[D\*] maggiorante convesso: corretto (f_H′ crescente ⇒ ∫ ≤ Δt·u_{j+1}; −f_B′ ≤ −v_j; q = Σ…); il max(0,·) è innocuo.
Conti: 512(m_H − m_B) ✓ (2·256 e 512 celle); 0,024/512 = 4,6875·10⁻⁵ ✓; 0,006/1024 = 5,859·10⁻⁶ ≥ 5,85·10⁻⁶ ✓;
siti 6912 e 13824, link 20736, 41472 ✓; osc_H = 2(1,5·768 + 4,5·20736) = 188928 ✓, cubo 377856, 755712/n,
755712/0,024 = 31,49·10⁶ ✓; margine 0,069 − 0,0390358186 = 0,0299641814 ✓ (0,02996 per difetto), residuo 0,0059641814 ✓;
0,069 − 0,0447458039 = 0,0242541961 ✓ (0,02425 a 1,508).
Nessun errore numerico trovato. Osservazioni: (i) e(4) ≤ Δ(4) dà il seme solo perché Δ(l) = 8logZ_l − logZ_{2l} ✓;
(ii) il seme a 1,5 è un certificato [C] non rivisto da altro modello per 1,508, ma 1,5 è rivisto (review-final);
(iii) un passo a fattore 3 con L = 3 non rientra nelle costruzioni di SA (L ≥ 13): Def. 19.1 e Prop. 19.5 valgono per ogni
coppia (l,β), ma il collegamento con BM(5) no, come il README già dice; (iv) il budget successivo 0,0059 deve coprire
infiniti passi su reticoli ×27: è il punto aperto vero, e la "certificabilità in principio" non dice nulla sul costo
(precisione relativa ≈ 10⁻⁶ su ⟨X⟩ di ordine 10²).

**Verdetto 3.** Citazioni, segno, deduzione [D]/[D\*], aritmetica: corretti. Manca il lemma accoppiato [C] (tutta la
sostanza) e la nota va riletta da un altro modello. Non è un risultato, è un piano.

---

## English version

# Referee day 2 — twist↔trace identity, FL4, bi-step

Independent referee (Claude Sonnet 5.5), 1 Dec 2026. No commits, no installations.
Everything in `review-day2/`. Labels: **[D]** proved (proof written here), **[D\*]** proved under declared
hypotheses, **[V]** verified numerically (exact computation on a finite group, double precision),
**[N]** numerical/Monte Carlo, **[L]** literature/source opened and re-read, **[C]** not proved.
Review status of this report: *not reviewed*.

Files: `tw_check.py`, `tw_run.py`, `tw_zhat.py` (independent check, §1.7), `quad_check.py`,
`attrib.py` (§2), copies of `summary_fl4.py` and of the data for the re-run, `summary_rerun.json`,
`out_*.txt` (logs).

---

## 1. Twist ↔ trace identity for SU(2) Wilson 3D

### 1.0 Statement

Torus n = (n₁,n₂,n₃), n_a ≥ 1 (sides 1 and 2 are allowed: periodic links and plaquettes read with the
same formulas). Link U_a(x) ∈ G = SU(2) (normalized Haar measure). Plaquette p = (x,μ<ν):
U_p = U_μ(x) U_ν(x+μ) U_μ(x+ν)⁻¹ U_ν(x)⁻¹. Weight w(g) = exp(β(½ tr g − 1)) > 0, β > 0.

**Columns and twist.** For a ∈ {1,2,3} and transverse position c = (c_b,c_c) (b<c the other two axes) the
column C_a(c) is the set of plaquettes of the (b,c) plane with x_b = c_b, x_c = c_c, for **all** the
x_a (plaquettes with normal a). For z ∈ Z₂³ and positions c = (c₁,c₂,c₃) one sets
Z[z;c] = ∫ ∏ dU ∏_p w(s_p U_p), with s_p = −1 on the columns C_a(c_a) with z_a = 1 and +1 elsewhere.
The three families are disjoint subsets (different planes). Since w(−g) = e^{β(−½ tr g −1)} > 0,
**Z[z;c] > 0** (positive integrand): all the ratios Z[z]/Z are positive.

**Lemma 0 (position) [D].** Z[z;c] does not depend on c.
*Proof.* For the column with normal 3 at (c₁,c₂): multiply by −1 the links U₂(c₁+1,c₂,x₃) for every x₃.
This is a change of variables that preserves Haar. A plaquette (1,2) at base (x₁,c₂,x₃) contains
U₂(x₁+1,c₂,x₃) and U₂(x₁,c₂,x₃): it changes sign exactly for x₁ = c₁ and x₁ = c₁+1 (for every x₃).
The plaquettes (2,3) contain U₂(x₂,x₃) and U₂(x₂,x₃+1) with the same (x₁,x₂): two flips, no
effect (for n₃ = 1 the same link appears twice). The plaquettes (1,3) do not contain link 2.
Hence the column at c₁ becomes the column at c₁+1 (the sign at c₁ cancels twice), and the other
columns are untouched. The other shifts follow by symmetry of the axes. ∎

Hence **Z[z]** is well defined. (The README of `fluxfree/` does not fix the position: this lemma is
what is missing.)

**Operators.** Fix the time axis i and let j<k be the other two. Slice Λ = Z_{n_j}×Z_{n_k}, X = G^{E_s} the space
of the spatial links of a slice, L²(X) with respect to Haar. Let
- W(U) = ∏_{p spatial} w(U_p) and W₁ = W with the sign −1 on the spatial plaquette p\* = (j,k) at position
  (c_j,c_k) (column of z_i): positive gauge-invariant multipliers;
- M(U′,U) = ∫ ∏_y dV_y ∏_{(y,d), d∈{j,k}} w(V_y U_d(y) V_{y+d}⁻¹ U′_d(y)⁻¹) (integral over the
  temporal links of one step; each temporal link appears only in the time-space plaquettes of that step);
- T_m = W_m^{1/2} M W_m^{1/2}, m ∈ {0,1}, W₀ = W;
- S_k: (S_k f)(U) = f(S_k U), where S_k U has U_k(y) → −U_k(y) for the k links with y_k = k₀ (for every y_j);
  S_j analogously with the j links at y_j = j₀. They are unitary involutions that commute with each other.

**Theorem [D] (twist↔trace identity).** For every i, n_i ≥ 1 and z ∈ Z₂³, with the columns
C_i(c_j,c_k) = p\* (z_i), C_j(x_i = n_i−1, x_k = k₀) (z_j), C_k(x_i = n_i−1, x_j = j₀) (z_k):

  **Z[z] = Tr_{L²(X)} ( S_k^{z_j} S_j^{z_k} T_{z_i}^{n_i} ),**

with T_m positive, self-adjoint, trace class, T_m = P_G T_m P_G, [S_a,T_m] = 0, [S_j,S_k] = 0.

Item (ii) of `fluxfree/README.md` §1 (with Tr_{H_m}) is this statement, because T_m annihilates the
orthogonal complement of H = Ran P_G (Lemma 1c).

### 1.1 Lemma 1: M is a positive, gauge-invariant, trace-class operator [D]

(a) *Positivity of the kernel.* The Fourier coefficients of w are, with n = 2j ≥ 0,
c_n = ∫ w χ_n = e^{−β}(I_n(β) − I_{n+2}(β)) > 0, because I_ν(β) is strictly decreasing in ν ≥ 0
(for ½ tr g = cos θ, χ_n = sin((n+1)θ)/sin θ, and sin((n+1)θ) sin θ = ½[cos nθ − cos(n+2)θ]).
Moreover Σ c_n (n+1) = w(1) < ∞, hence w = Σ c_n χ_n converges uniformly. From
χ_n(gh⁻¹) = Σ_{ab} D^n_{ab}(g) conj D^n_{ab}(h) it follows, for Q(X,Y) := ∏_ℓ w(X_ℓ Y_ℓ⁻¹),
Q(X,Y) = Σ_ν φ_ν(X) conj φ_ν(Y) (tensor product of the kernels of the individual links, uniform
convergence): a positive-definite, real and symmetric kernel (w(g⁻¹) = w(g)).
With the gauge action (V·U)_d(y) = V_y U_d(y) V_{y+d}⁻¹ one has M(U′,U) = ∫dV Q(V·U, U′).
Q is invariant under simultaneous gauge transformations (w is a class function). Hence
∫dV Q(V·U,U′) = ∫dV∫dV′ Q(V·U,V′·U′) = Σ_ν (Pφ_ν)(U) conj (Pφ_ν)(U′), with (Pφ)(U) = ∫dV φ(V·U).
Therefore M ≥ 0, with continuous kernel on a compact space: by Mercer it is trace class, with
tr M = ∫M(U,U)dU.
(b) *Invariance.* M(U′^{g′},U^{g}) = M(U′,U) for independent gauge transformations on U and U′ (one substitutes
V_y → g′_y⁻¹V_y g_y and uses the cyclicity of the trace). Hence M = P_G M P_G, with P_G the average
over gauge transformations. W and W₁ are gauge-invariant (the plaquette with reversed sign remains a class
function of U_p), hence T_m = P_G T_m P_G.
(c) T_m = W_m^{1/2} M W_m^{1/2} ≥ 0, trace class (W_m bounded). Since T_m annihilates (Ran P_G)^⊥,
Tr_{L²(X)} = Tr_{H}.

### 1.2 Lemma 2: centre symmetries [D]

Let ε: link → {±1} with ε = −1 on a cut and S_ε U = εU.
(a) W(S_εU) = W(U), W₁(S_εU) = W₁(U). A spatial plaquette (j,k) at base (y_j,y_k) contains U_j(y_j,y_k),
U_j(y_j,y_k+1) (same y_j) and U_k(y_j,y_k), U_k(y_j+1,y_k) (same y_k): every cut flips it zero
or two times. This also holds for n_j = 1 or n_k = 1 (same link twice, sign squared).
(b) M(S_εU′,S_εU) = M(U′,U): every time-space plaquette contains U_d(y) and U′_d(y) with the same
ε_{(y,d)}, and ε² = 1.
(c) S_ε commutes with the gauge transformations, because −1 is central: ε g U g′⁻¹ = g (εU) g′⁻¹.
Hence S_ε commutes with W_m, M, P_G, and [S_ε,T_m] = 0: (S T S⁻¹)(U′,U) = T(SU′,SU) = T(U′,U).

### 1.3 Proof of the Theorem [D]

Z[z] = ∫ ∏_{t,x} dU_·(t) ∏_{t} W_{(m_t)}(U(t)) ∏_t Ξ_t(U(t+1),U(t)), where slice t has the spatial links
U(t) ∈ X (t ∈ Z_{n_i}), and for every step t→t+1 one integrates the temporal links V_y(t).
Without time-space twist, each of the steps is M and each slice weighs W (or W₁ if z_i = 1: the column C_i
crosses all the slices at p\*). Hence Z[z_i,z_j=z_k=0] = ∫∏ dU(t) ∏ T(U(t+1),U(t)) = Tr T_{z_i}^{n_i}
(T with continuous kernel, Fubini).
With the columns z_j, z_k in the step n_i−1 → 0: the signs on (i,k) at y_k = k₀ (for every y_j) and
on (i,j) at y_j = j₀ (for every y_k) are obtained from U′_k(y) → −U′_k(y) (y_k = k₀) and
U′_j(y) → −U′_j(y) (y_j = j₀) in the single step
n_i−1 → 0, because in w(V_yU_d V_{y+d}⁻¹ U′_d⁻¹) the factor ε enters as w(ε·g) = w evaluated at the
plaquette with reversed sign; a plaquette (i,k) does not contain link j, so the two sets do not interfere. In the
kernel, this is T(S U′,U) = (S T)(U′,U) with S = S_k^{z_j}S_j^{z_k} (using W(S U′) = W(U′)).
The kernel of Tr(S T T^{n_i−1}) is ∫ (ST)(U(0),U(n_i−1)) ∏T. The formula follows. ∎

The cases by number of non-zero components are all covered by the same proof, because the three columns
are disjoint and the three actions (W₁, S_k, S_j) act on different plaquettes:

| components | z | Z[z] |
|---|---|---|
| 0 | (0,0,0) | Tr T₀^{n_i} |
| 1 | e_i | Tr T₁^{n_i} |
| 1 | e_j | Tr(S_k T₀^{n_i}) |
| 1 | e_k | Tr(S_j T₀^{n_i}) |
| 2 | e_j+e_k | Tr(S_kS_j T₀^{n_i}) |
| 2 | e_i+e_j | Tr(S_k T₁^{n_i}) |
| 2 | e_i+e_k | Tr(S_j T₁^{n_i}) |
| 3 | (1,1,1) | Tr(S_kS_j T₁^{n_i}) |

The statement holds for every compact group with a central element of order 2 and a weight w of positive
type with coefficients c_n ≥ 0, in particular for the finite subgroups of SU(2) containing −1
(Q₈, 2T, 2I). For a different time axis one obtains another expression for Z[z]: the agreement among the three
is a check, not a hypothesis (§1.7).

### 1.4 Consequences [D]

1. **Positivity of the blocks and commutation.** T₀, T₁ ≥ 0, [S_a,T_m] = 0, [S_j,S_k] = 0: joint spectrum
   on H; Z[z] = Σ_α ε_α λ_α^{n_i} with ε_α ∈ {±1}.
2. **Projection and (1.1).** Summing over z_j,z_k, ¼Σ_{z_j,z_k}(−1)^{f_jz_j+f_kz_k} S_k^{z_j}S_j^{z_k} = P_e, the
   projector onto S_k = (−1)^{f_j}, S_j = (−1)^{f_k}. Hence
   Ẑ[f] = ½ Σ_m (−1)^{f_i m} Tr(P_e T_m^{n_i}), with e_k = f_j, e_j = f_k: this is (1.1) of `fluxfree/README.md`,
   and it follows that Ẑ[f] ≥ 0 if some f_i = 0, for every direction i with f_i = 0. The label e = (e_j,e_k)
   of that README is consistent with my S_k ↔ f_j.
3. **Z[z] ≤ Z for every z** (with the two-step correction that the first referee asked for and that the README
   does not report): if z has a component z_i = 0, Z[z] = Σ ε λ^{n_i} ≤ Σ λ^{n_i} = Tr T₀^{n_i} = Z with T = T₀.
   If z = (1,1,1): Z[111] ≤ Tr T₁^{n_i} = Z[e_i] (same argument with T₁), and Z[e_i] read
   from the axis j ≠ i is Tr(S T₀^{n_j}) ≤ Z. The step "S = ±1 commutes with T ≥ 0" alone is not enough when
   all the components are non-zero. Moreover Z[z] > 0.
4. **Ẑ₀ > 0 and R := Z/Ẑ₀ − 1 ≥ 0.** Ẑ₀ = ½(Y₀+Y₁) ≥ ½Tr(P₀T₀^n) ≥ ½λ₀^n > 0 (the fundamental is even: nogo §3.1);
   Ẑ₀ = ⅛ΣZ[z] ≤ Z.
5. **nogo §3.1 (x ≥ −log(¼ΣZ[k]/Z)).** With Π₀ = ¼Σ_{k∈Z₂²}S^k: Tr(T^nΠ₀) = ¼ΣZ[(0,k)], hence
   P ≤ w₀ ≤ Tr(Π₀T^n)/Tr T^n gives the formula. [D] with this proof.

### 1.5 Numerical checks [V]

Independent implementation (`tw_check.py`), written from the derivation above and not from the code of
`fluxfree-L4/check_group.py`: brute-force enumeration over **all** the configurations (without gauge fixing)
against the trace formula, 8 twists, columns at random positions (also to test Lemma 0).

| group | torus | β | time directions | max relative error |
|---|---|---|---|---|
| Q₈ | (1,1,2) | 0.9 | 0, 1, 2 | 2.0·10⁻¹⁵ |
| 2T | (1,1,2) | 1.5 | 2 | 3.2·10⁻¹⁵ |
| 2I (120 elements) | (1,1,1) | 1.5 | 0, 1, 2 | 3.3·10⁻¹⁶ |

Position of the columns: relative difference between brute force with different positions = 0 (Lemma 0). Ratios
Z[z]/Z at Q₈ and 2T equal (to 6 digits) to those of `fluxfree-L4/check_group.log`. The torus (1,1,1) does not test
the product of several steps (n_i = 1): Q₈ and 2T on (1,1,2) with n_i = 2 in the time direction 2 do.
Continuum SU(2) has not been verified (there is no enumeration); the proof holds.

Check of (1.1) and of the properties (`tw_zhat.py`, `tw_check.py`): Ẑ[f] = ½Σ_m(−1)^{f_i m}Tr(P_eT_m^n) with
e_k = f_j, e_j = f_k: maximum relative error 1.3·10⁻¹³ (Q₈ (1,1,3) β=1.5), 1.3·10⁻¹⁴ (Q₈ (1,1,2)),
8.4·10⁻¹⁵ (2T (1,1,2)). [S,T_m] = 0 exact; minimum eigenvalue of T_m / maximum ≥ −7·10⁻¹⁶ (positivity [V]).
Z[z]/Z ≤ 0.79 (Q₈), 0.62 (2T), 0.33 (2I) and Ẑ[f] > 0 for all f in the cases tested.

### 1.6 Errors and gaps in the texts

1. `fluxfree/README.md` §1, "Z[z] ≤ Z because Tr(ST^t) ≤ Tr T^t": it holds only for z with a zero component;
   for z = (1,1,1) two steps are needed (§1.4.3). Reported by the first referee, **not corrected** in the README.
2. `fluxfree/README.md` does not fix the position of the columns: Lemma 0 is needed.
3. `nogo/README.md` §3.1 step 2 ("same change of variables"): correct but incomplete; here S_k must be applied to the
   closing step only, with W invariant (Lemma 2a). A detail missing in the text.
4. `su2-design/lemma-su2.md` §1 "Traces on the torus": formula Σ_k(−1)^{e·k} Tr(C^kT^t) consistent with 1.4.2. The
   positivity of T₁ (magnetic twist) is not treated there: it is trivial (W₁ > 0).
5. No sign or label error found in (1.1) nor in the e ↔ f relation.

**Verdict 1.** (T_tw)(i)–(ii) for SU(2) Wilson 3D: **[D]**, complete proof above (any n_a ≥ 1), checked
[V] on Q₈, 2T, 2I. The FF Theorem becomes conditional only on R, R, Q, P (already reviewed), no longer on (T_tw).
Missing: a second referee from another model on this proof; the continuum SU(2) case has no direct numerical test.

---

## 2. fluxfree-L4/README.md

**Re-run.** `summary_fl4.py` (without `--bins`) on `analysis_out.json` and `checks_fl4.json`: **identical JSON**
to `summary_fl4.json` (14 s, `summary_rerun.json`). The roundings of the table are upward. [N]

**Formulas.** I re-derived by hand the chain of `ff_tight.py` from Lemmas R, Q, P: a = G(ẑ,r₂) (d̂₁(n,2n,2n) = ẑ
by symmetry of Ẑ₀), B₁ = 2ẑ + a + 2L(r₃) (R with i=3, j=1), ρ_b, ρ_c₂, ρ_c from (P1), d̂₂(4n,n,n) from R + Q. Each step
is correct and consistent with `fluxfree/README.md` §3; C₁ coincides with that of the original. The formulas of
`analyze.py` (d̂ = d + 2log m − log m′; ρ_i = Σ(−1)^{z_i}r_z/Σr_z; R₂ = 1/m(4,4,4) − 1; r₀…r₄ ↔ tori/axes; map
of the masks by permutation) are right. No formula error. [D\*] (now [D] thanks to §1).

**Statistics.**
- The P97.5 is the percentile of f(data + Gaussian noise) with the measured data at the centre: it is a credible limit
  "with a flat prior", not a confidence limit; the truncations (ρ ≥ 0, R₂ ≥ 0, v = max(·,0)) go
  in the conservative direction. The "central" values are not central estimates: they are f(mean) with threshold, and they are many orders
  below the sample mean (β=1: 4·10⁻⁷ against P84 = 8·10⁻⁴). Not monotone: 0.00013 (1.5), 0.0091 (1.508),
  0.0011 (1.55), 0.0005 (1.6). Only the P97.5 make sense, and even these at 1.508 are five times the neighbours (0.0218 against
  0.0030/0.0039): the noise on R₂ (8·R₂ ≈ 0.008) dominates up to β ≈ 1.75.
- Attribution (`attrib.py`, 20000 draws, reproduces 0.03812 and 0.04685): at β=2.0 (2.1) the P97.5 goes from 0.0381
  (0.0468) to 0.0322 (0.0389) without noise on the bridges, to 0.0351 (0.0438) without noise on 4³; the tori 2³ and (4,2,2)
  contribute ≤ 0.0005. The value without noise is 0.0211 (0.0261). The margin at β=2.1 (0.0032) is less than the contribution of
  just one of the two dominant errors.
- **Quadrature remainder.** I estimated the Legendre spectrum of the integrands in λ from the 8 nodes (`quad_check.py`,
  β = 1.6 and 2.0, all tori and bridges): the even coefficients of degree ≥ 4 are at the level of the statistical noise
  per node (≲ 0.03 against integrals 0.002–0.55) and do not grow: the odd part, large (7–58), cancels
  exactly by symmetry of the nodes. The truncation of degree ≥ 16 is therefore plausibly negligible [N]. It is not
  a certified bound. The unestimated remainder remains rightly declared.
- hot/cold: max |χ| 2.3–3.5 over ≈ 150 comparisons per β: compatible with chance. Ratios on 4³ almost all > 1
  (central R₂ negative at 1.0–1.75): bias of order 3·10⁻⁴ possible, effect ≤ 0.0025 on the bound, not excluded.
- The direct bridges have a central value at −0.057 ± 0.028 (β=1.6), Δ ≥ 0 exact: 2σ. With four points this
  is not proof of underestimated errors, but the bridges do not validate the 0.03 error.
- Since the P97.5 are not rigorous bounds (MC input, no certificate), "tight FF < 0.050 up to β ≈ 2.1"
  is an [N] statement conditional on the error model. The interpolation 2.11 is correct.
- **The model of fluxfree §4 is contradicted.** With Teper's a√σ(β) (the same formula as §4), at β=2.1
  n = 2 gives n·a√σ ≈ 1.94, at 2.2 ≈ 1.81; the measured threshold (P97.5 = 0.05) falls at ≈ 1.9–1.95, against 1.39 of the
  tight variant (1.794 of the original) of the model [C]. The gain for now is at β ≈ 2.1 (strong coupling),
  not the n ≈ 5–6 of the model. [N, uses a√σ from literature cited from memory]

**Consistency with Z₂.** In `z2-lab` the row "ordinary L=4" (0.4650) **is** tight FF (`scan.py`, `physical()`: "FF tight L4" =
(.4213,.4518,.4651); the ordinary one appears only as "fail" 0.5331–0.5720): the match at L = 4 is by construction.
At L = 2, where Δ(2) is exact, tight FF is worse (0.17523 against 0.18088 at δ=0.05): the FF map costs L(ρ)
and the factor 2 of Q. The right comparison is the **ordinary map** applied to the same n = 2 seeds: I computed it
in Z₂ (`z2_ordmap.py`, [V]): β root of the ordinary map at L = 4: 0.2179 (δ=0.031), 0.2301 (0.050); original FF 0.3958, 0.4076;
tight FF 0.4518, 0.4651. Hence even in Z₂ FF is worth ≈ 2× over the ordinary map. Explanation: Δ(4) is a single
number; FF and the ordinary map are two upper bounds from the same n = 2 seed. In the ordinary seed the flux weights
dominate (SU(2), β=2: x,y,z = 0.44; 0.38; 0.07 against x̂,ŷ,ẑ = 0.012; 0.038; 0.021) and the ordinary map
amplifies them (it does not know their propagation ρ → ρ²); FF removes them. The ordinary map from the MC data gives ∞ from β=1.5
(0.0859 at β=1.0). The "ordinary ceilings" of the table (0.039 at 1.5, ..., 105 at 2.0) are instead something else:
direct bounds on Δ(4) with shell truncation (`su2-L4beta`), limited by the technique, not by the map.
The comparison with them mixes certified and MC: this should be said. The true Δ(4) at β=2 (0.029 ± 0.044) remains undetermined.

**Verdict 2.** Formulas correct, re-run identical, statistics reasonable but plug-in only [N]; it is not a
certificate. Missing: more precise L=4→8 bridges (σ ≈ 0.03 ≫ margin), independent replication at β ≥ 1.8, a test of the
bias on 4³ (R₂), the data at β = 2.3 (not analysed), and the correction of the paragraph on the comparison with Z₂ / ceilings.

---

## 3. bi-step/README.md

Checks on the sources (`sa-3d/src`):
- Def. 19.1 (s19.txt l. 119–127): e = 2 log Z(l,2l,2l) − log Z(2l,2l,2l) ✓. YM3_II l. 19140 ✓. Sign of e [L,D] ✓
  (= d₁(l,2l,2l) ≥ 0, e(l) ≤ Δ(l) of the project: Prop. onepair (a)).
- Prop. 19.18 (s19.txt 1823–1835) ✓ as cited; BM(1) 361–372, BM(5) 411–418, Step 12 (2682–2687) ✓: SA obtains
  e_{K+1} − e_K = 2[d_K(s) − ½d_K(ℓ₀³)], |·| ≤ 2C L^{−K/10}, with |s|/h³ = ½ ✓; C_e = 2C e tail C_e L^{−K/10}/(1 − L^{−1/10}) ✓.
- L > 48·4096²e²⁴ = 2.1331·10¹⁹ (BM(7), YM3_II l. 27108) ✓; but YM3_II l. 9603 (extended list) gives L ≥ 96C_E²e²⁴ > 4·10¹⁹:
  the effective threshold depends on the chosen list; worth saying. 9c_b > 3.27·10¹¹ ✓ (3.2757). 10^{1.42·10¹¹}, 10^{1.89·10¹²}, 10^{152} ✓.
- Polymer count 2048·9216ⁿ, C_E = 4096, c_E = log 18432 ✓ (YM3_I l. 37364–37375).

Proofs: [D] exact interpolation: correct (f(0) = log Z_β(D), f(1) = log Z_{3β}(3D), f′ = ⟨X⟩, f″ = Var ≥ 0; coarse
bond = product of three disjoint fine links, Haar). Normalization a_p = 1 − ½tr as in SA ✓, the β of the project coincides.
[D\*] convex upper bound: correct (f_H′ increasing ⇒ ∫ ≤ Δt·u_{j+1}; −f_B′ ≤ −v_j; q = Σ…); the max(0,·) is harmless.
Arithmetic: 512(m_H − m_B) ✓ (2·256 and 512 cells); 0.024/512 = 4.6875·10⁻⁵ ✓; 0.006/1024 = 5.859·10⁻⁶ ≥ 5.85·10⁻⁶ ✓;
sites 6912 and 13824, links 20736, 41472 ✓; osc_H = 2(1.5·768 + 4.5·20736) = 188928 ✓, cube 377856, 755712/n,
755712/0.024 = 31.49·10⁶ ✓; margin 0.069 − 0.0390358186 = 0.0299641814 ✓ (0.02996 rounded down), residual 0.0059641814 ✓;
0.069 − 0.0447458039 = 0.0242541961 ✓ (0.02425 at 1.508).
No numerical error found. Remarks: (i) e(4) ≤ Δ(4) yields the seed only because Δ(l) = 8logZ_l − logZ_{2l} ✓;
(ii) the seed at 1.5 is a [C] certificate not reviewed by another model for 1.508, but 1.5 is reviewed (review-final);
(iii) a step by a factor 3 with L = 3 does not fit the SA constructions (L ≥ 13): Def. 19.1 and Prop. 19.5 hold for every
pair (l,β), but the connection with BM(5) does not, as the README already says; (iv) the next budget 0.0059 must cover
infinitely many steps on ×27 lattices: this is the real open point, and "certifiability in principle" says nothing about the cost
(relative precision ≈ 10⁻⁶ on ⟨X⟩ of order 10²).

**Verdict 3.** Citations, sign, [D]/[D\*] deduction, arithmetic: correct. Missing is the coupled lemma [C] (all the
substance) and the note must be re-read by another model. It is not a result, it is a plan.
