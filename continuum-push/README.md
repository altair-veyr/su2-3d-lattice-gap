# continuum-push — Verso il gap nel continuo: che cosa si guadagna dai teoremi a β fissato

*English version below: [English version](#english-version)*

Agente: Claude (Fable 5.2), 13 dicembre 2026. Scritto solo in `continuum-push/`; nessun commit, nessuna installazione, nessuna
workstation remota. Calcoli locali: 3 processi a 1 thread per ≈ 17 minuti (Monte Carlo), più due script da pochi secondi.
**Stato di review: non rivisto** (né da un referee di altro modello né da un umano). **Nessun certificato nuovo.**

Etichette: **[D]** dimostrato (prova scritta qui o nel luogo indicato); **[cert]** certificato con ipotesi (altri filoni);
**[N]** numerico (virgola mobile o Monte Carlo: non è una prova); **[S]** stima o euristica; **[K]** noto in letteratura
(«via X» = letto nelle note del filone X; «a memoria» = non riaperto); **[C]** congettura o problema aperto.
Maggioranti per eccesso, minoranti per difetto.

**Letto da me:** `AGENTS.md`, `CLAUDE.md`, le due skill; `nucleus-state/README.md`; `sa-bridge-routes/README.md` Sezioni 2–3 e
note RR1/RR2; `bh-foundation/README.md` §0–3.4; `full-band/README.md` §0–2; `seed-up/README.md` §0; `osare-astra-2/README.md`
§1–3; `sa-bridge/README.md` (r. 145–150); `montecarlo-gauge/README.md` e `delta_prod.txt`; del manoscritto di Sussman–Alpöge
(SA) solo `sa-3d/src/YM3_II.tex` r. 26250–26262 (Teor. C-361-5, punto (7), e Teor. C-361-6, punti (1)–(3)). Tutto il resto
è citato «via» questi file.

## 0. Esito in breve

**In una frase:** il gap nel continuo **resta aperto**, e resta aperto nello stesso punto di prima (un controllo
ultravioletto a taglia fisica fissa); qui ci sono un enunciato condizionale un po' più forte, un corollario nuovo
(confinamento con tensione fisica uniforme, condizionale), un test numerico nuovo, e tre esiti negativi motivati.

1. **Direzione 3, la più fruttuosa. Teorema CP [D | ipotesi] (§4.2).** Basta controllare **una sola semiretta** N/β = t\*
   (cubi di lato qualunque, non solo L-adici) più una congettura di monotonia **più debole** della (M) di
   `sa-bridge-routes/` §3.4, che chiamo (M_δ): «a N fisso l'eccesso δ(N³; β) non decresce con β». Conclusione: gap uniforme
   per **ogni** β grande, m/g² > 0,306/(4ρt\*), **e** legge dell'area con tensione fisica σ/g⁴ ≥ 0,0137/(ρt\*)².
   (M) ⇒ (M_δ) [D]; (M_δ) è un teorema in SU(2) 2D [D, con un fatto classico a memoria].
2. **Test numerico di (M) in 3D [N] (§4.4).** Energia di placchetta su tori di lato 2, 3, 4, 6, 8, 12 a dodici valori di
   β ∈ [0,5; 14]: su 132 confronti, tutte le differenze significative hanno il segno previsto da (M) (fino a +344σ);
   le 19 negative sono rumore (la peggiore −2,2σ). **Limite onesto:** proprio nella finestra che serve al teorema
   (taglia fisica t ≥ 1,6) e per N ≥ 6 il segnale è sotto l'errore: lì il test non decide.
3. **(M) non è un fatto strutturale [N esatto] (§4.3).** Sul toro di Ising 2D (esatto) l'analogo di (M_δ) **fallisce**
   nella fase ordinata (calo totale fino a 0,0077 a N = 2; 0,0005 a N = 16). Quindi nessuna prova di (M) può usare solo
   la positività della matrice di trasferimento: deve usare l'assenza di una seconda fase.
4. **Direzione 2. Corollario K [D dato il Teorema AL] (§3.1):** l'enunciato (C) (o le ipotesi del Teorema R1) implica
   σ/g⁴ ≥ 0,2192/ℓ² uniformemente in β. **Il viceversa non si ottiene (§3.2):** dalla legge dell'area e dal gap a β fissato
   non si ricava P3. Controllo negativo: U(1) 3D ha legge dell'area e gap a ogni β [K via `nucleus-twist/`, a memoria],
   ma σ/g⁴ → 0. Ciò che manca è esattamente un minorante di σ·β² che non degeneri, e questo è già (la parte U di) (C).
5. **Direzione 1 (§2): esito negativo.** Spingere il seme oltre 1,80 è possibile solo di poco (β ≈ 2,0–2,1 a n = 4; forse
   3,0–3,5 a n = 6 con 10⁴–10⁶ ore-core [S via `seed-up/`]); il Lemma A non aiuta (va nel verso sbagliato, §2.2); e per il
   **continuo** la finestra è irrilevante. Il regime di SA comincia a taglie astronomiche (cubi con più di 10¹⁵² siti
   per lato solo per il margine, YM3_II r. 26250).
6. **(H⁺): nessun argomento nuovo [C].** Solo una riformulazione (§4.5).

## 1. Notazioni e fatti usati

SU(2), azione di Wilson, peso exp(β/2 · tr U_p), toro periodico 3D, Haar normalizzata. F = log Z; P(β) = lim F/|B|
(pressione); δ(B) = F(B) − |B|·P ≥ 0 (eccesso; nel limite a taglia fisica fissa è l'**energia libera di Casimir** del toro);
Δ(n) = 8F(n³) − F((2n)³) (difetto di raddoppio); D_q(N) = q³F(N³) − F((qN)³); t = N/β, ℓ = 4N/β = 4t (lato fisico in unità
1/g²); e_N(β) = 1 − ⟨½ tr U_p⟩ sul toro N³ (energia di placchetta), e_∞ il suo limite.

Fatti presi da altri filoni:
- **(F1), (F2)** matrice di trasferimento positiva; limite termodinamico (`sa-bridge-routes/` §2.1) [K, classici, a memoria lì].
- **R1.a [D, rivisto RR2]:** δ(N³) = Σ_{s≥0} q^{−3(s+1)} D_q(q^s N); in particolare Δ(N) ≤ 8·δ(N³).
- **Criterio del gap [D, cert, rivisti]:** Δ(n; β) < 1/20 a un n ⇒ gap uniforme nel volume; con ℓ ≤ Λ, m/g² > 0,306/Λ.
- **Teorema AL [D dato il seme, rivisto RAL]** (`bh-foundation/` §3.4): se e(l) := 2F(l,2l,2l) − F(2l,2l,2l) ≤ x₀ ≤ 0,069 per un
  intero l ≥ 3, allora ogni punto limite dei cubi di lato 2^i·l ha ν(W_{R×T}) ≤ θ^{RT/(2l²)}, θ = 12,9·x₀.
- **Identità del telescopio [D]:** Δ(l) = 4x + 2y + e(l) con x, y ≥ 0; quindi e(l) ≤ Δ(l).

## 2. Direzione 1 — La finestra fra β = 1,80 e il regime di SA

### 2.1 Che cosa c'è e che cosa manca
| Fatto | Etichetta | Fonte |
|---|---|---|
| Seme certificato fino a β = 1,80 (tori di lato ≤ 4) | [cert, rivisto] | `full-band/`, articolo |
| Il Δ(4) **vero** resta < 1/20 fino a β ≈ 3,3 | [N] | `seed-up/` §0 (via `delta-map/`) |
| La mappa FF con dati **perfetti** a scala 2 si ferma a β ≈ 2,1–2,2 | [N] | `seed-up/` §0 |
| Margine certificabile oggi: perdita 0,017 a 1,80; ≈ 0,19 a 2,0 | [cert − N] | `seed-up/` §0 |
| Δ(6) da fette 3×3: tetto ideale aperto fino a 3,0, incerto a 3,5; costo 10⁴–10⁶ ore-core | [N], [S] | `seed-up/` §0 |
| Taglia fisica minima del seme: ℓ ≈ 6–7, cioè n ≳ 1,6·β | [N] | `nucleus-state/` §4 |
| Regime di SA: blocco L > 2,13·10¹⁹; cubi con più di 10¹⁵² siti per lato | [K, letto] | YM3_II r. 26250 (C-361-5(7)) |
| β₀ di SA non esplicito | [K via] | `sa-bridge/` r. 150 |

Lettura: il seme deve vivere su un cubo di lato **fisico** ≈ 6–7, quindi di lato n ∝ β. Ogni unità in più di n moltiplica
il costo per ordini di grandezza (lo spazio di Hilbert della fetta cresce come exp(c·n²)) e guadagna ≈ 0,6 in β.
Fra β ≈ 3 e il regime di SA restano decine di ordini di grandezza: **la finestra non si chiude col calcolo**.

### 2.2 Le idee nuove proposte, una per una
- **Riduzione per simmetria, settori.** Riduce la base di un fattore ≤ |gruppo di simmetria| ≈ 10²–10³ [S]; le stime di
  `seed-up/` (10⁵–10⁶ stati neutri sulla fetta 3×3) sono già dopo la riduzione. Non cambia l'esponente.
- **Lemma A per passare da cubi piccoli a grandi. Non funziona, e si capisce perché [D].** Il Lemma A (qui A′, §4.1) trasporta
  la piccolezza di δ da un cubo **piccolo** a uno **grande** alla stessa β. Ma a β grande sono proprio i cubi piccoli a essere
  cattivi: a taglia fisica piccola il criterio fallisce (SA lo dimostrano sotto le loro ipotesi: C-361-6(3), r. 26258–26262;
  nei nostri dati il bordo è ℓ ≈ 6–7). Per certificare un cubo grande servono dati **su** un cubo grande.
- **Raddoppio con costanti migliori.** La soglia 1/20 può salire a 0,0554 (`lean-pilot/`) o, per e(l), a 0,069–0,0749
  (SA, C-361-6(1)–(2), r. 26256–26257). Ma Δ(4; β) cresce ripidamente: 0,016 ± 0,015 a β = 2,0 e 1,07 ± 0,03 a β = 3,5 [N,
  `montecarlo-gauge/delta_prod.txt`]. Raddoppiare la soglia sposta il bordo di ≈ 0,1–0,2 in β [S].
- **Realisticamente:** β ≈ 2,0–2,1 con settimane di sviluppo (n = 4); β ≈ 3,0–3,5 con uno sforzo di calcolo serio (n = 6);
  oltre no [S via `seed-up/`].

### 2.3 Verdetto
Per il **continuo** la finestra è irrilevante: conta solo il limite lungo una semiretta a taglia fisica fissa
(`sa-bridge/` r. 148). Colmarla servirebbe solo all'enunciato «gap a **ogni** β reticolare», che richiederebbe comunque un
β₀ esplicito e praticabile dal lato di SA, e non c'è. **Non conviene investire qui.**

## 3. Direzione 2 — Usare il confinamento certificato

### 3.1 Corollario K: dal nucleo (C) al confinamento con tensione fisica uniforme [D dato il Teorema AL]
**Enunciato.** Sia β > 0 e N ≥ 3 un cubo con Δ(N; β) ≤ x₀ ≤ 1/20, e ℓ = 4N/β. Allora ogni punto limite ν dei cubi
periodici di lato 2^i·N soddisfa, per ogni rettangolo R×T in un piano coordinato,
ν(W_{R×T}) ≤ exp(−σ·RT), con **σ·β²/16 ≥ log(1/(12,9·x₀))/(2ℓ²) ≥ 0,2192/ℓ²**.
In unità fisiche σ·β²/16 è σ/g⁴. Quindi se (C) vale con taglia ℓ ≤ Λ (o valgono le ipotesi del Teorema R1, con Λ = 4L·t₁),
la tensione di stringa fisica è **uniformemente positiva**: σ/g⁴ ≥ 0,2192/Λ² per ogni β grande.
*Prova.* e(N) ≤ Δ(N) ≤ x₀ ≤ 0,069 (telescopio). Teorema AL con l = N: σ ≥ log(1/θ)/(2N²), θ = 12,9·x₀ ≤ 0,645.
N² = ℓ²β²/16. log(1/0,645) ≥ 0,4385 (`out_lemmas.txt` §D). ∎

**Che cosa dice e che cosa no.** Dice che «gap nel continuo secondo (C)» porta **gratis** il confinamento nel continuo, con
costante esplicita: non serve un'ipotesi in più. Non è un confinamento dimostrato: è condizionale a (C). La costante è
debole: a ℓ = 10 dà σ/g⁴ ≥ 0,0021, contro il valore misurato ≈ 0,112 [K via `fixed-box/`]. Per confronto, il Teorema AL a
β = 1,80 dà σ/g⁴ ≥ 0,0034 [cert, rivisto]. È un maggiorante dei cappi di Wilson reticolari, che al continuo tendono
comunque a zero per la divergenza di perimetro: il contenuto è la positività uniforme del tasso d'area.

### 3.2 Il viceversa: si può ricavare P3 dalla legge dell'area + gap a β fissato? No, e si vede dove
1. **Verso delle disuguaglianze [D/K].** Il passo provato è «peso del twist piccolo ⇒ legge dell'area»
   (Tomboulis–Yaffe; `bh-foundation/` S4). P3 chiede il contrario: che il peso z₋ dell'intero settore di flusso elettrico
   dispari sia piccolo. La legge dell'area riguarda **un** osservabile nel limite di volume infinito; z₋ è la somma su
   **tutti** gli stati dispari di una scatola finita. Non conosco una disuguaglianza z₋ ≤ f(cappio di Wilson) [C].
2. **A β fissato non serve [D].** A β ≤ 1,80 abbiamo già di più della legge dell'area: il decadimento dei twist
   (`bh-foundation/` V6). Ma è un enunciato a β fissato e taglia fisica enorme, non a taglia fissa e β → ∞.
3. **Il raddoppio non si muove in β [D].** Raddoppio, Lemma A, tubi di vortice confrontano scatole diverse **alla stessa
   β**. Per salire in β serve confrontare (N, β) con (LN, Lβ): è l'ipotesi (H). A N fisso il twist cresce con β [N] e per
   β → ∞ satura (z₋ → ½ [S]): l'informazione a β = 1,80 non limita nulla a β maggiore.
4. **Controllo negativo: U(1) 3D [K via `nucleus-twist/` r. 54, a memoria lì].** Ha legge dell'area (e massa) a **ogni** β,
   ma σ/g⁴ → 0 esponenzialmente e nessun gap alla scala g². Quindi «legge dell'area + gap a ogni β fissato» **non può**
   implicare P3: SU(2) per β ≤ 1,80 è, quanto a teoremi, nella stessa posizione di U(1) a ogni β.
5. **Che cosa servirebbe, esattamente.** Un minorante **che non degeneri** di σ_t(β)·β², dove σ_t è il tasso d'area dei
   twist (z₋(N³) ≤ C·e^{−σ_t N²} con C limitato). Allora la parte U di P3 vale a t² ≥ log(C/0,0029)/(σ_t β²). Ma per il
   Corollario K e `bh-foundation/` V6, (C) implica a sua volta un tale minorante: la «stima di σ/g⁴ che non degenera» è
   **equivalente, a meno di costanti, alla parte U di (C)**. Non è un'ipotesi più debole: è la stessa. In più resta la
   parte N (neutra), che non segue da U (`nucleus-state/` §2).
6. **Una coerenza numerica [S]** (`out_lemmas.txt` §E). Se z₋ ≈ C·e^{−(σ/g⁴)ℓ²} con il valore misurato σ/g⁴ ≈ 0,112 e
   C fra 1 e 8, la soglia di U (0,0029) si raggiunge a ℓ ≈ 7,2–8,4: è dove i dati mettono il bordo di U (≈ 8 nella scala
   ℓ_m, che non coincide esattamente con ℓ). Con il minorante dimostrabile sotto (C) a ℓ = 10 (0,00219) servirebbe ℓ ≈ 52–60: la
   catena «gap ⇒ area ⇒ twist» è logicamente chiusa ma numericamente molto larga.

**Verdetto.** Il confinamento certificato a β ≤ 1,80 è un risultato sul reticolo; non dà presa sul continuo. La direzione
utile è l'altra (Corollario K).

## 4. Direzione 3 — (H⁺) e la congettura (M)

### 4.1 Lemma A′ (crescita d'area, rapporto reale) [D]
**Enunciato.** Per interi N′ ≥ N ≥ 1, ρ = N′/N, e ogni β > 0: δ(N′,N,N) ≤ ρ·δ(N³); δ(N′,N′,N) ≤ ρ²·δ(N³);
**δ(N′³) ≤ (3ρ² − 3ρ + 1)·δ(N³)**.
*Prova.* È la prova del Lemma A di `sa-bridge-routes/` §2.3, in cui il multiplo qN è sostituito da un intero N′ ≥ N
qualunque. Notazione di lì: ε(a,b) ≥ 0 eccesso per unità di lunghezza del tubo, ε₁(a) ≥ 0 per unità d'area della lastra,
G ≥ 0 non crescente nel tempo, δ₀ = δ(N³). (1) δ(n₁′,n₂,n₃) − δ(n₁,n₂,n₃) ≤ (n₁′ − n₁)·ε(n₂,n₃) per n₁′ ≥ n₁ (perché
G(n₁′) ≤ G(n₁)). (2) Dividendo per n₃ → ∞: ε(n₁′,n₂) ≤ ε(n₁,n₂) + (n₁′ − n₁)·ε₁(n₂). (3) ε₁ non crescente. (4) N·ε(N,N) ≤ δ₀,
N²·ε₁(N) ≤ δ₀. (5) N·ε(N′,N) ≤ ρδ₀; N·ε(N′,N′) ≤ ρδ₀ + (ρ−1)N²ε₁(N′) ≤ (2ρ−1)δ₀. (6) δ(N′,N,N) ≤ δ₀ + (ρ−1)N·ε(N,N) ≤ ρδ₀;
δ(N′,N′,N) ≤ ρδ₀ + (ρ−1)N·ε(N′,N) ≤ ρ²δ₀; δ(N′³) ≤ ρ²δ₀ + (ρ−1)N·ε(N′,N′) ≤ [ρ² + (ρ−1)(2ρ−1)]·δ₀. ∎
**Non è nuovo rispetto a SA:** la stessa disuguaglianza con ρ reale è in C-361-6(1) (YM3_II r. 26256). È nuova per noi la
prova scritta per ρ non intero. Controllo della forma 2D sul toro di Ising esatto, 891 coppie non banali: rapporti massimi
0,9241 e 0,8571 (devono essere ≤ 1) [N, `out_lemmas.txt` §A].

### 4.2 Teorema CP (una semiretta + monotonia debole) [D | ipotesi]
**Congettura (M_δ) [C].** A N fisso, β ↦ δ(N³; β) è non decrescente. Dove P è derivabile equivale a **e_N(β) ≤ e_∞(β)**:
il toro finito ha energia di placchetta non maggiore del volume infinito (dδ/dβ = 3N³·(e_∞ − e_N)).

**Lemma (M) ⇒ (M_δ) [D].** Se D_L(L^s N; β) è non decrescente in β per ogni s ≥ 0 (è la (M) di `sa-bridge-routes/` §3.4),
allora vale (M_δ) per N. *Prova.* R1.a: δ(N³) = Σ_s L^{−3(s+1)}·D_L(L^s N), serie convergente di funzioni non decrescenti. ∎
Non so se (M_δ) implichi (M): come ipotesi è più debole o al più equivalente.

**Teorema CP.** Siano t\* > 0, ρ ≥ 1 e 3 ≤ N₁ < N₂ < … interi con N_{k+1} ≤ ρ·N_k; β_k = N_k/t\*. Si assuma:
- **(P3\*)** esistono k₀ e η < 1/160 con δ(N_k³; β_k) ≤ η per ogni k ≥ k₀;
- **(M_δ)** per ogni k > k₀, δ(N_k³; ·) è non decrescente su [β_{k−1}, β_k].

Allora per ogni β ≥ β_{k₀}:
(i) esiste un cubo N = N_k con N/β ∈ [t\*, ρt\*) e Δ(N; β) ≤ 8η < 1/20;
(ii) gap della matrice di trasferimento uniforme nel volume, con m/g² > 0,306/(4ρt\*);
(iii) legge dell'area per ogni punto limite dei cubi 2^i·N, con σ/g⁴ ≥ log(1/(103,2·η))/(32ρ²t\*²) ≥ 0,0137/(ρt\*)².
*Prova.* Sia β_{k−1} < β ≤ β_k con k > k₀ (per β = β_{k₀} si usa k = k₀). Per (M_δ) e (P3\*): δ(N_k³; β) ≤ δ(N_k³; β_k) ≤ η.
Per R1.a, Δ(N_k; β) ≤ 8η. N_k/β ≥ t\* e N_k/β < N_k/β_{k−1} ≤ ρt\*: (i). (ii): criterio del gap con ℓ = 4N_k/β < 4ρt\*.
(iii): Corollario K con x₀ = 8η; 0,4385/32 ≥ 0,0137. ∎

**Variante «un cutoff decide» [D].** Se y_k := δ(N_k³; β_k) soddisfa y_{k+1} ≤ y_k + ε_k con Σε_k < ∞ (è (H⁺) scritta per δ) e
y_{k₁} + Σ_{k≥k₁} ε_k < 1/160 per un k₁, allora (P3\*) vale da k₁ in poi.

**Che cosa migliora rispetto a `sa-bridge-routes/` §3.5 (Lemma O4).**
| | Lemma O4 | Teorema CP |
|---|---|---|
| Monotonia richiesta | (M) per D_L | (M_δ), più debole |
| Cubi | solo N = 2L^j | qualunque famiglia con rapporti ≤ ρ (anche tutti gli interi) |
| Ipotesi UV | (H⁺) sull'intervallo, o (M) | nessuna oltre (P3\*) su una semiretta |
| Conclusione | gap | gap **e** legge dell'area uniforme |

**Che cosa NON migliora.** (P3\*) è ancora «(C) lungo una semiretta»: una disuguaglianza a **ogni** cutoff (resa «a un
cutoff + coda» solo da (H⁺)). (M_δ) è una congettura. Il teorema sposta la difficoltà, non la toglie.

### 4.3 Che cos'è (M_δ): dove è vera, dove è falsa
- **SU(2) 2D di Wilson: vera [D, con un fatto classico a memoria].** δ(A; β) = log Σ_{ν≥1} (I_ν(β)/I_1(β))^A, e I_ν/I_1 è
  crescente in β per ν > 1 [K, a memoria]. Controllo: nessun passo decrescente su 8 aree × 159 passi, né per δ né per
  D_L, L = 2, 3 [N, `out_lemmas.txt` §C].
- **Ising 2D sul toro: FALSA nella fase ordinata [N esatto, formula di Kaufman]** (`out_lemmas.txt` §B). δ(N,N; K) sale
  fino a un massimo poco oltre il punto critico (K = 0,580 per N = 2; 0,475 per N = 16) e poi **scende** verso log 2: calo
  totale 0,0077 (N = 2), 0,0020 (N = 4), 0,0007 (N = 8), 0,0005 (N = 16). Sotto il punto critico è monotona.
- **Lettura.** Il massimo sta a (K − K_c)·N ≈ 0,42–0,55 per N ≥ 4 (0,28 e 0,36 per N = 2, 3) [N]: nel limite di scala δ è funzione di questa variabile,
  cresce per tutta la fase disordinata (l'analogo della fase confinata), supera log 2 poco dentro la fase ordinata e poi
  vi ridiscende. Il fallimento è legato alla fase con due stati di Gibbs, dove δ → log 2 (è il secondo ramo della
  dicotomia di SA, C-361-6(2), r. 26257). In SU(2) 3D non ci si aspettano transizioni, e (M_δ) si legge così [S]:
  «l'energia di Casimir del toro cala con la taglia fisica» + «la taglia fisica a N fisso cala con β».
  **Conseguenza [D]:** una prova di (M) non può poggiare solo su positività per riflessione o della matrice di
  trasferimento (Ising le ha): deve usare l'assenza di una seconda fase.
- **Condizione sufficiente spettrale [D].** δ è somma di termini log Σ_i e^{−n·E_i(β)} sulle tre geometrie (cubo, tubo,
  lastra). Se tutti i gap E_i(β) della matrice di trasferimento non crescono con β, vale (M_δ). È della famiglia «la
  massa in unità reticolari cala con β»: vera numericamente, non dimostrata [C].
- **Accoppiamento debole a N fisso [S].** Intorno al vuoto ci sono 6N³ − 6 modi quadratici più 9 modi costanti il cui
  integrale scala come β^{−2}: β·e_N ≈ 1 − 1/(3N³), sotto il valore di volume infinito. Segno giusto; coefficiente atteso
  c_N := βN³(e_∞ − e_N) → 1/3.
- **Accoppiamento forte [S].** δ(N³) ≈ 3N·c·(I₂/I₁)^{N²} (piani che avvolgono il toro), crescente in β.

### 4.4 Test numerico di (M) in SU(2) 3D [N]
`mc/run_M.sh` (codice `gauge_ti.c`, copia di `montecarlo-gauge/`: heat-bath di Kennedy–Pendleton più un sovrarilassamento;
5000 sweep di termalizzazione; 10⁶ misure per N = 2, 3, 4; 4·10⁵ per N = 6; 10⁵ per N = 8; 4·10⁴ per N = 12; errori a blocchi).
(M) per la coppia (N, N′) dice d := e_{N′} − e_N ≥ 0. Tabella completa in `mc/out_M.txt`; estratto, d in unità 10⁻⁶ (σ):

| β | (2,4) | (3,6) | (4,8) | (6,12) | (4,12) |
|---|---|---|---|---|---|
| 0,5 | +470 (+4,2σ) | −67 (−1,1σ) | −60 (−1,1σ) | +37 (+0,8σ) | −71 (−1,3σ) |
| 1,0 | +3488 (+31σ) | +77 (+1,2σ) | +18 (+0,3σ) | −19 (−0,4σ) | −7 (−0,1σ) |
| 2,0 | +25447 (+180σ) | +536 (+7,4σ) | +131 (+2,1σ) | +21 (+0,4σ) | +35 (+0,5σ) |
| 3,0 | +33527 (+328σ) | +6624 (+92σ) | +587 (+9,9σ) | +24 (+0,5σ) | +556 (+10,5σ) |
| 4,0 | +20024 (+288σ) | +7458 (+172σ) | +2522 (+62σ) | +126 (+3,6σ) | +2491 (+65σ) |
| 6,5 | +8818 (+222σ) | +3086 (+127σ) | +1480 (+64σ) | +454 (+23σ) | +1594 (+76σ) |
| 14,0 | +3310 (+172σ) | +1029 (+98σ) | +466 (+47σ) | +165 (+20σ) | +528 (+58σ) |

- **132 confronti** (12 valori di β × 11 coppie). Negativi: 19, tutti entro il rumore; il più significativo −2,16σ
  (β = 0,5, coppia (4,6)). Tutti i confronti oltre 3σ in valore assoluto sono positivi. **Nessuna violazione di (M).**
- **Coefficiente di taglia finita** c_N = βN³(e₁₂ − e_N): sale fino a ≈ 0,8 intorno a t = N/β ≈ 0,7–0,8 e poi scende
  (a β = 14: 0,430; 0,451; 0,473; 0,499 per N = 2, 3, 4, 6, errori 0,002–0,025). Compatibile con una discesa lenta verso
  1/3, ma a β = 14 non c'è ancora: l'euristica del §4.3 è confermata solo nel segno e nell'ordine di grandezza [S].
- **Coerenza con dati precedenti [N]:** Δ(n; β) cresce da β = 2,0 a 3,5 per n = 2, 3, 4 (`montecarlo-gauge/delta_prod.txt`).
- **Che cosa il test NON dice.** Il Teorema CP usa (M_δ) nella finestra t ∈ [t\*, ρt\*], t\* ≈ 1,6–2,5. Lì δ è dell'ordine di
  10⁻³ e lo spostamento dell'energia è sotto l'errore per N ≥ 6 (esempio: (6,12) a β = 3,5, t = 1,71: −14 ± 43). Nella
  finestra (M) è verificata con chiarezza solo su reticoli grossi (N = 2 a β ≤ 1; N = 3 a β = 2) e in modo marginale a
  N = 4 (β = 2,0: +2,1σ). Per N ≥ 6 nella finestra servirebbero errori 30–100 volte più piccoli: non con questo metodo.
  Inoltre e₁₂ sostituisce e_∞, e (M) per coppie non multiple non è l'enunciato della congettura ma un controllo affine.

### 4.5 (H⁺): c'è un argomento nuovo? No [C]
Con la positività del trasferimento e il Lemma A (ora anche A′) si confrontano scatole **alla stessa β**. (H⁺) confronta
(N, β) con (LN, Lβ). L'esempio di Ising mostra che nemmeno la monotonia in β a N fisso segue da quegli strumenti. L'unica
cosa da aggiungere è una riformulazione [D]: dalla formula dδ/dβ = 3N³(e_∞ − e_N),
δ(N³; N/t) = ∫_t^∞ κ_N(t′) dt′, con κ_N(t′) = 3N⁴·(e_∞ − e_N)(N/t′)/t′².
Quindi (H) segue se la **densità di Casimir** κ_N(t′) converge per N → ∞ a t′ fisso, con una dominante integrabile; (M_δ) è
κ_N ≥ 0. È un enunciato su un'osservabile locale (lo spostamento di taglia finita della densità d'azione, moltiplicato
per N⁴): forse più familiare a uno specialista, ma non più facile. I dati del §4.4 misurano proprio κ_N (κ_N = 3c_N/t′):
a t′ ≲ 1 il segnale è netto e ha forma simile per N = 2, 3, 4, 6 (massimo di c_N fra 0,64 e 0,82 a t′ ≈ 0,7–0,9) [N];
a t′ ≥ 1,6 è sotto l'errore.

## 5. Verdetto e passi successivi

**Che cosa è dimostrato qui.** Lemma A′; (M) ⇒ (M_δ); Teorema CP; Corollario K. Sono implicazioni: nessuna dimostra il gap
nel continuo, né il confinamento nel continuo.
**Che cosa è solo numerico.** (M) in 3D (132 confronti, nessuna violazione, ma non decisivo nella finestra utile); il
controesempio di Ising (esatto in virgola mobile).
**Che cosa resta aperto.** (P3\*)/(C); (H⁺); (M_δ). Il nodo è lo stesso di `nucleus-state/` §5.

**Direzione più promettente [S].** La 3. L'enunciato da proporre a uno specialista diventa: *«lungo una semiretta
N/β = t\*, l'energia libera di Casimir del toro periodico resta sotto 1/160; e a N fisso essa non decresce con β»*; da
questo seguono gap **e** confinamento a ogni β grande.

**Passi utili, in ordine.**
1. Referee di altro modello su questo README (Teorema CP, Corollario K, uso del Teorema AL con l = N generico).
2. Misurare δ(N³; β) o D₂ direttamente (metodo a ponte di `montecarlo-gauge/`) a N = 6, 8 su tre β nella finestra
   t ∈ [1,6; 2,5]: controlla (M_δ) dove serve, cosa che l'energia di placchetta non riesce a fare.
3. Cercare un controesempio a (M_δ) in un modello di gauge esatto senza transizioni (ℤ₂ 2D è banale; ℤ₂ 3D è duale a
   Ising e ha la transizione: sarebbe il test negativo naturale).
4. Non investire nella finestra intermedia (§2.3).

## 6. Limiti, file, riproduzione

- Non rivisto. Il Teorema AL è usato con l = N qualunque ≥ 3, come nel suo enunciato; non ho ricontrollato la sua prova.
- (F1), (F2), la monotonia dei rapporti di Bessel e i fatti su U(1) 3D sono citati a memoria o «via».
- Monte Carlo: un solo seme per punto, partenza fredda, errori a blocchi (massimo fra tre livelli); nessuno studio
  dedicato dell'autocorrelazione dei modi lenti (toroni) a β grande e N piccolo.
- Il valore σ/g⁴ ≈ 0,112 è preso da `fixed-box/`, non riaperto alla fonte.
- Di SA ho letto solo le righe indicate; nessuna loro prova è stata verificata qui.

| File | Contenuto |
|---|---|
| `lemmas.py` → `out_lemmas.txt` | Lemma A′ su Ising 2D; (M_δ) su Ising 2D e SU(2) 2D; costanti del Corollario K; budget del twist |
| `mc/gauge_ti.c`, `mc/run_M.sh`, `mc/tasks_M.txt` | Monte Carlo dell'energia di placchetta (72 run) |
| `mc/raw/` | uscite grezze, una riga per bin |
| `mc/analyze_M.py` → `mc/out_M.txt` | tabelle di e_N, differenze, coefficiente c_N |

Riproduzione (dalla radice del progetto): `.venv/bin/python continuum-push/lemmas.py`;
`gcc -O3 -march=native -o continuum-push/mc/gauge_ti continuum-push/mc/gauge_ti.c -lm && continuum-push/mc/run_M.sh`
(≈ 17 min, 3 processi); `.venv/bin/python continuum-push/mc/analyze_M.py`.

---

## English version

# continuum-push — Towards the continuum gap: what the fixed-β theorems buy

Agent: Claude (Fable 5.2), 13 December 2026. Written only in `continuum-push/`; no commit, no installation, no remote
workstation. Local computations: 3 single-thread processes for ≈ 17 minutes (Monte Carlo), plus two scripts of a few seconds.
**Review status: not reviewed** (neither by a referee of another model nor by a human). **No new certificate.**

Labels: **[D]** proved (proof written here or in the place indicated); **[cert]** certified with hypotheses (other folders);
**[N]** numerical (floating point or Monte Carlo: not a proof); **[S]** estimate or heuristic; **[K]** known in the literature
("via X" = read in the notes of folder X; "from memory" = not reopened); **[C]** conjecture or open problem.
Upper bounds rounded up, lower bounds rounded down.

**Read by me:** `AGENTS.md`, `CLAUDE.md`, the two skills; `nucleus-state/README.md`; `sa-bridge-routes/README.md` Sections 2–3
and notes RR1/RR2; `bh-foundation/README.md` §0–3.4; `full-band/README.md` §0–2; `seed-up/README.md` §0;
`osare-astra-2/README.md` §1–3; `sa-bridge/README.md` (l. 145–150); `montecarlo-gauge/README.md` and `delta_prod.txt`; of the
Sussman–Alpöge manuscript (SA) only `sa-3d/src/YM3_II.tex` l. 26250–26262 (Thm C-361-5, item (7), and Thm C-361-6, items
(1)–(3)). Everything else is cited "via" these files.

## 0. In brief

**In one sentence:** the continuum gap **remains open**, and it is open at the same point as before (an ultraviolet control
at fixed physical size); here there are a somewhat stronger conditional statement, a new corollary (confinement with
uniform physical tension, conditional), a new numerical test, and three motivated negative outcomes.

1. **Direction 3, the most fruitful. Theorem CP [D | hypotheses] (§4.2).** It suffices to control **a single ray** N/β = t\*
   (cubes of any side, not only L-adic) plus a monotonicity conjecture **weaker** than (M) of `sa-bridge-routes/` §3.4,
   which I call (M_δ): "at fixed N the excess δ(N³; β) is non-decreasing in β". Conclusion: uniform gap for **every** large
   β, m/g² > 0.306/(4ρt\*), **and** an area law with physical tension σ/g⁴ ≥ 0.0137/(ρt\*)².
   (M) ⇒ (M_δ) [D]; (M_δ) is a theorem in 2D SU(2) [D, with one classical fact from memory].
2. **Numerical test of (M) in 3D [N] (§4.4).** Plaquette energy on tori of side 2, 3, 4, 6, 8, 12 at twelve values of
   β ∈ [0.5, 14]: out of 132 comparisons, all significant differences have the sign predicted by (M) (up to +344σ);
   the 19 negative ones are noise (worst −2.2σ). **Honest limit:** precisely in the window the theorem needs
   (physical size t ≥ 1.6) and for N ≥ 6 the signal is below the error: there the test does not decide.
3. **(M) is not a structural fact [N exact] (§4.3).** On the 2D Ising torus (exact) the analogue of (M_δ) **fails** in the
   ordered phase (total drop up to 0.0077 at N = 2; 0.0005 at N = 16). So no proof of (M) can use only positivity of the
   transfer matrix: it must use the absence of a second phase.
4. **Direction 2. Corollary K [D given Theorem AL] (§3.1):** statement (C) (or the hypotheses of Theorem R1) implies
   σ/g⁴ ≥ 0.2192/ℓ² uniformly in β. **The converse is not obtained (§3.2):** from the area law and the gap at fixed β one
   does not get P3. Negative control: 3D U(1) has an area law and a gap at every β [K via `nucleus-twist/`, from memory],
   but σ/g⁴ → 0. What is missing is exactly a non-degenerate lower bound on σ·β², and this is already (the U part of) (C).
5. **Direction 1 (§2): negative outcome.** Pushing the seed beyond 1.80 is possible only slightly (β ≈ 2.0–2.1 at n = 4;
   perhaps 3.0–3.5 at n = 6 with 10⁴–10⁶ core-hours [S via `seed-up/`]); Lemma A does not help (it goes the wrong way,
   §2.2); and for the **continuum** the window is irrelevant. The SA regime starts at astronomical sizes (cubes with more
   than 10¹⁵² sites a side for the margin alone, YM3_II l. 26250).
6. **(H⁺): no new argument [C].** Only a reformulation (§4.5).

## 1. Notation and facts used

SU(2), Wilson action, weight exp(β/2 · tr U_p), periodic 3D torus, normalised Haar measure. F = log Z; P(β) = lim F/|B|
(pressure); δ(B) = F(B) − |B|·P ≥ 0 (excess; in the limit at fixed physical size it is the **Casimir free energy** of the
torus); Δ(n) = 8F(n³) − F((2n)³) (doubling defect); D_q(N) = q³F(N³) − F((qN)³); t = N/β, ℓ = 4N/β = 4t (physical side in
units 1/g²); e_N(β) = 1 − ⟨½ tr U_p⟩ on the torus N³ (plaquette energy), e_∞ its limit.

Facts taken from other folders:
- **(F1), (F2)** positive transfer matrix; thermodynamic limit (`sa-bridge-routes/` §2.1) [K, classical, from memory there].
- **R1.a [D, reviewed RR2]:** δ(N³) = Σ_{s≥0} q^{−3(s+1)} D_q(q^s N); in particular Δ(N) ≤ 8·δ(N³).
- **Gap criterion [D, cert, reviewed]:** Δ(n; β) < 1/20 at one n ⇒ gap uniform in the volume; with ℓ ≤ Λ, m/g² > 0.306/Λ.
- **Theorem AL [D given the seed, reviewed RAL]** (`bh-foundation/` §3.4): if e(l) := 2F(l,2l,2l) − F(2l,2l,2l) ≤ x₀ ≤ 0.069 for
  an integer l ≥ 3, then every limit point of the cubes of side 2^i·l has ν(W_{R×T}) ≤ θ^{RT/(2l²)}, θ = 12.9·x₀.
- **Telescope identity [D]:** Δ(l) = 4x + 2y + e(l) with x, y ≥ 0; hence e(l) ≤ Δ(l).

## 2. Direction 1 — The window between β = 1.80 and the SA regime

### 2.1 What is there and what is missing
| Fact | Label | Source |
|---|---|---|
| Seed certified up to β = 1.80 (tori of side ≤ 4) | [cert, reviewed] | `full-band/`, paper |
| The **true** Δ(4) stays < 1/20 up to β ≈ 3.3 | [N] | `seed-up/` §0 (via `delta-map/`) |
| The FF map with **perfect** scale-2 data stops at β ≈ 2.1–2.2 | [N] | `seed-up/` §0 |
| Margin certifiable today: loss 0.017 at 1.80; ≈ 0.19 at 2.0 | [cert − N] | `seed-up/` §0 |
| Δ(6) from 3×3 slices: ideal ceiling open up to 3.0, uncertain at 3.5; cost 10⁴–10⁶ core-hours | [N], [S] | `seed-up/` §0 |
| Minimal physical size of the seed: ℓ ≈ 6–7, i.e. n ≳ 1.6·β | [N] | `nucleus-state/` §4 |
| SA regime: block L > 2.13·10¹⁹; cubes with more than 10¹⁵² sites a side | [K, read] | YM3_II l. 26250 (C-361-5(7)) |
| SA's β₀ not explicit | [K via] | `sa-bridge/` l. 150 |

Reading: the seed must live on a cube of **physical** side ≈ 6–7, hence of side n ∝ β. Each extra unit of n multiplies
the cost by orders of magnitude (the Hilbert space of the slice grows like exp(c·n²)) and gains ≈ 0.6 in β.
Between β ≈ 3 and the SA regime tens of orders of magnitude remain: **the window is not closed by computation**.

### 2.2 The proposed new ideas, one by one
- **Symmetry reduction, sectors.** Reduces the basis by a factor ≤ |symmetry group| ≈ 10²–10³ [S]; the estimates of
  `seed-up/` (10⁵–10⁶ neutral states on the 3×3 slice) are already after reduction. It does not change the exponent.
- **Lemma A to pass from small cubes to large ones. It does not work, and one sees why [D].** Lemma A (here A′, §4.1)
  transports the smallness of δ from a **small** cube to a **large** one at the same β. But at large β it is precisely the
  small cubes that are bad: at small physical size the criterion fails (SA prove it under their hypotheses: C-361-6(3),
  l. 26258–26262; in our data the edge is ℓ ≈ 6–7). To certify a large cube one needs data **on** a large cube.
- **Doubling with better constants.** The threshold 1/20 can rise to 0.0554 (`lean-pilot/`) or, for e(l), to 0.069–0.0749
  (SA, C-361-6(1)–(2), l. 26256–26257). But Δ(4; β) grows steeply: 0.016 ± 0.015 at β = 2.0 and 1.07 ± 0.03 at β = 3.5 [N,
  `montecarlo-gauge/delta_prod.txt`]. Doubling the threshold moves the edge by ≈ 0.1–0.2 in β [S].
- **Realistically:** β ≈ 2.0–2.1 with weeks of development (n = 4); β ≈ 3.0–3.5 with a serious computing effort (n = 6);
  not beyond [S via `seed-up/`].

### 2.3 Verdict
For the **continuum** the window is irrelevant: only the limit along a ray at fixed physical size matters
(`sa-bridge/` l. 148). Closing it would serve only the statement "gap at **every** lattice β", which would anyway require an
explicit and practicable β₀ on the SA side, and there is none. **Not worth investing here.**

## 3. Direction 2 — Using the certified confinement

### 3.1 Corollary K: from the core statement (C) to confinement with uniform physical tension [D given Theorem AL]
**Statement.** Let β > 0 and N ≥ 3 be a cube with Δ(N; β) ≤ x₀ ≤ 1/20, and ℓ = 4N/β. Then every limit point ν of the periodic
cubes of side 2^i·N satisfies, for every rectangle R×T in a coordinate plane,
ν(W_{R×T}) ≤ exp(−σ·RT), with **σ·β²/16 ≥ log(1/(12.9·x₀))/(2ℓ²) ≥ 0.2192/ℓ²**.
In physical units σ·β²/16 is σ/g⁴. Hence if (C) holds with size ℓ ≤ Λ (or the hypotheses of Theorem R1 hold, with
Λ = 4L·t₁), the physical string tension is **uniformly positive**: σ/g⁴ ≥ 0.2192/Λ² for every large β.
*Proof.* e(N) ≤ Δ(N) ≤ x₀ ≤ 0.069 (telescope). Theorem AL with l = N: σ ≥ log(1/θ)/(2N²), θ = 12.9·x₀ ≤ 0.645.
N² = ℓ²β²/16. log(1/0.645) ≥ 0.4385 (`out_lemmas.txt` §D). ∎

**What it says and what it does not.** It says that "continuum gap according to (C)" brings continuum confinement **for
free**, with an explicit constant: no extra hypothesis is needed. It is not a proved confinement: it is conditional on (C).
The constant is weak: at ℓ = 10 it gives σ/g⁴ ≥ 0.0021, against the measured value ≈ 0.112 [K via `fixed-box/`]. For
comparison, Theorem AL at β = 1.80 gives σ/g⁴ ≥ 0.0034 [cert, reviewed]. It is an upper bound on lattice Wilson loops, which
in the continuum tend to zero anyway because of the perimeter divergence: the content is the uniform positivity of the
area rate.

### 3.2 The converse: can P3 be derived from area law + gap at fixed β? No, and one sees where
1. **Direction of the inequalities [D/K].** The proved step is "small twist weight ⇒ area law" (Tomboulis–Yaffe;
   `bh-foundation/` S4). P3 asks for the opposite: that the weight z₋ of the whole odd electric-flux sector be small. The
   area law concerns **one** observable in the infinite-volume limit; z₋ is the sum over **all** odd states of a finite
   box. I know of no inequality z₋ ≤ f(Wilson loop) [C].
2. **At fixed β it is not needed [D].** At β ≤ 1.80 we already have more than the area law: the decay of the twists
   (`bh-foundation/` V6). But it is a statement at fixed β and huge physical size, not at fixed size and β → ∞.
3. **Doubling does not move in β [D].** Doubling, Lemma A, vortex tubes compare different boxes **at the same β**. To go
   up in β one must compare (N, β) with (LN, Lβ): this is hypothesis (H). At fixed N the twist grows with β [N] and for
   β → ∞ it saturates (z₋ → ½ [S]): the information at β = 1.80 bounds nothing at larger β.
4. **Negative control: 3D U(1) [K via `nucleus-twist/` l. 54, from memory there].** It has an area law (and a mass) at
   **every** β, but σ/g⁴ → 0 exponentially and no gap at the scale g². Hence "area law + gap at every fixed β" **cannot**
   imply P3: SU(2) for β ≤ 1.80 is, as far as theorems go, in the same position as U(1) at every β.
5. **What would be needed, exactly.** A **non-degenerate** lower bound on σ_t(β)·β², where σ_t is the area rate of the
   twists (z₋(N³) ≤ C·e^{−σ_t N²} with bounded C). Then the U part of P3 holds at t² ≥ log(C/0.0029)/(σ_t β²). But by
   Corollary K and `bh-foundation/` V6, (C) in turn implies such a bound: the "estimate of σ/g⁴ that does not degenerate"
   is **equivalent, up to constants, to the U part of (C)**. It is not a weaker hypothesis: it is the same one. In
   addition the N (neutral) part remains, which does not follow from U (`nucleus-state/` §2).
6. **A numerical consistency [S]** (`out_lemmas.txt` §E). If z₋ ≈ C·e^{−(σ/g⁴)ℓ²} with the measured value σ/g⁴ ≈ 0.112 and
   C between 1 and 8, the U threshold (0.0029) is reached at ℓ ≈ 7.2–8.4: this is where the data put the U edge (≈ 8 in
   the scale ℓ_m, which does not coincide exactly with ℓ). With the lower bound provable under (C) at ℓ = 10 (0.00219) one would need
   ℓ ≈ 52–60: the chain "gap ⇒ area ⇒ twist" is logically closed but numerically very loose.

**Verdict.** The certified confinement at β ≤ 1.80 is a lattice result; it gives no grip on the continuum. The useful
direction is the other one (Corollary K).

## 4. Direction 3 — (H⁺) and conjecture (M)

### 4.1 Lemma A′ (area growth, real ratio) [D]
**Statement.** For integers N′ ≥ N ≥ 1, ρ = N′/N, and every β > 0: δ(N′,N,N) ≤ ρ·δ(N³); δ(N′,N′,N) ≤ ρ²·δ(N³);
**δ(N′³) ≤ (3ρ² − 3ρ + 1)·δ(N³)**.
*Proof.* It is the proof of Lemma A of `sa-bridge-routes/` §2.3, with the multiple qN replaced by an arbitrary integer
N′ ≥ N. Notation from there: ε(a,b) ≥ 0 excess per unit length of the tube, ε₁(a) ≥ 0 per unit area of the slab, G ≥ 0
non-increasing in time, δ₀ = δ(N³). (1) δ(n₁′,n₂,n₃) − δ(n₁,n₂,n₃) ≤ (n₁′ − n₁)·ε(n₂,n₃) for n₁′ ≥ n₁ (because G(n₁′) ≤ G(n₁)).
(2) Dividing by n₃ → ∞: ε(n₁′,n₂) ≤ ε(n₁,n₂) + (n₁′ − n₁)·ε₁(n₂). (3) ε₁ non-increasing. (4) N·ε(N,N) ≤ δ₀, N²·ε₁(N) ≤ δ₀.
(5) N·ε(N′,N) ≤ ρδ₀; N·ε(N′,N′) ≤ ρδ₀ + (ρ−1)N²ε₁(N′) ≤ (2ρ−1)δ₀. (6) δ(N′,N,N) ≤ δ₀ + (ρ−1)N·ε(N,N) ≤ ρδ₀;
δ(N′,N′,N) ≤ ρδ₀ + (ρ−1)N·ε(N′,N) ≤ ρ²δ₀; δ(N′³) ≤ ρ²δ₀ + (ρ−1)N·ε(N′,N′) ≤ [ρ² + (ρ−1)(2ρ−1)]·δ₀. ∎
**Not new with respect to SA:** the same inequality with real ρ is in C-361-6(1) (YM3_II l. 26256). What is new for us is
the written proof for non-integer ρ. Check of the 2D form on the exact Ising torus, 891 non-trivial pairs: largest ratios
0.9241 and 0.8571 (must be ≤ 1) [N, `out_lemmas.txt` §A].

### 4.2 Theorem CP (one ray + weak monotonicity) [D | hypotheses]
**Conjecture (M_δ) [C].** At fixed N, β ↦ δ(N³; β) is non-decreasing. Where P is differentiable this is equivalent to
**e_N(β) ≤ e_∞(β)**: the finite torus has plaquette energy not larger than infinite volume (dδ/dβ = 3N³·(e_∞ − e_N)).

**Lemma (M) ⇒ (M_δ) [D].** If D_L(L^s N; β) is non-decreasing in β for every s ≥ 0 (this is (M) of `sa-bridge-routes/`
§3.4), then (M_δ) holds for N. *Proof.* R1.a: δ(N³) = Σ_s L^{−3(s+1)}·D_L(L^s N), a convergent series of non-decreasing
functions. ∎ I do not know whether (M_δ) implies (M): as a hypothesis it is weaker or at most equivalent.

**Theorem CP.** Let t\* > 0, ρ ≥ 1 and 3 ≤ N₁ < N₂ < … be integers with N_{k+1} ≤ ρ·N_k; β_k = N_k/t\*. Assume:
- **(P3\*)** there are k₀ and η < 1/160 with δ(N_k³; β_k) ≤ η for every k ≥ k₀;
- **(M_δ)** for every k > k₀, δ(N_k³; ·) is non-decreasing on [β_{k−1}, β_k].

Then for every β ≥ β_{k₀}:
(i) there is a cube N = N_k with N/β ∈ [t\*, ρt\*) and Δ(N; β) ≤ 8η < 1/20;
(ii) the transfer-matrix gap is uniform in the volume, with m/g² > 0.306/(4ρt\*);
(iii) area law for every limit point of the cubes 2^i·N, with σ/g⁴ ≥ log(1/(103.2·η))/(32ρ²t\*²) ≥ 0.0137/(ρt\*)².
*Proof.* Let β_{k−1} < β ≤ β_k with k > k₀ (for β = β_{k₀} use k = k₀). By (M_δ) and (P3\*): δ(N_k³; β) ≤ δ(N_k³; β_k) ≤ η.
By R1.a, Δ(N_k; β) ≤ 8η. N_k/β ≥ t\* and N_k/β < N_k/β_{k−1} ≤ ρt\*: (i). (ii): gap criterion with ℓ = 4N_k/β < 4ρt\*.
(iii): Corollary K with x₀ = 8η; 0.4385/32 ≥ 0.0137. ∎

**Variant "one cutoff decides" [D].** If y_k := δ(N_k³; β_k) satisfies y_{k+1} ≤ y_k + ε_k with Σε_k < ∞ (this is (H⁺)
written for δ) and y_{k₁} + Σ_{k≥k₁} ε_k < 1/160 for some k₁, then (P3\*) holds from k₁ on.

**What improves with respect to `sa-bridge-routes/` §3.5 (Lemma O4).**
| | Lemma O4 | Theorem CP |
|---|---|---|
| Monotonicity required | (M) for D_L | (M_δ), weaker |
| Cubes | only N = 2L^j | any family with ratios ≤ ρ (even all integers) |
| UV hypothesis | (H⁺) on the interval, or (M) | none beyond (P3\*) on one ray |
| Conclusion | gap | gap **and** uniform area law |

**What does NOT improve.** (P3\*) is still "(C) along a ray": an inequality at **every** cutoff (turned into "one cutoff +
tail" only by (H⁺)). (M_δ) is a conjecture. The theorem moves the difficulty; it does not remove it.

### 4.3 What (M_δ) is: where it is true, where it is false
- **2D SU(2) Wilson: true [D, with one classical fact from memory].** δ(A; β) = log Σ_{ν≥1} (I_ν(β)/I_1(β))^A, and I_ν/I_1 is
  increasing in β for ν > 1 [K, from memory]. Check: no decreasing step over 8 areas × 159 steps, neither for δ nor for
  D_L, L = 2, 3 [N, `out_lemmas.txt` §C].
- **2D Ising on the torus: FALSE in the ordered phase [N exact, Kaufman's formula]** (`out_lemmas.txt` §B). δ(N,N; K) rises
  to a maximum slightly beyond the critical point (K = 0.580 for N = 2; 0.475 for N = 16) and then **decreases** towards
  log 2: total drop 0.0077 (N = 2), 0.0020 (N = 4), 0.0007 (N = 8), 0.0005 (N = 16). Below the critical point it is monotone.
- **Reading.** The maximum sits at (K − K_c)·N ≈ 0.42–0.55 for N ≥ 4 (0.28 and 0.36 for N = 2, 3) [N]: in the scaling limit δ is a function of this
  variable, it increases throughout the disordered phase (the analogue of the confined phase), exceeds log 2 slightly
  inside the ordered phase and then comes back down to it. The failure is tied to the phase with two Gibbs states, where
  δ → log 2 (it is the second branch of SA's dichotomy, C-361-6(2), l. 26257). In 3D SU(2) no transitions are expected,
  and (M_δ) reads as follows [S]: "the Casimir energy of the torus decreases with the physical size" + "the physical size
  at fixed N decreases with β". **Consequence [D]:** a proof of (M) cannot rest only on reflection positivity or on
  positivity of the transfer matrix (Ising has them): it must use the absence of a second phase.
- **Spectral sufficient condition [D].** δ is a sum of terms log Σ_i e^{−n·E_i(β)} over the three geometries (cube, tube,
  slab). If all the gaps E_i(β) of the transfer matrix are non-increasing in β, (M_δ) holds. It belongs to the family "the
  mass in lattice units decreases with β": numerically true, not proved [C].
- **Weak coupling at fixed N [S].** Around the vacuum there are 6N³ − 6 quadratic modes plus 9 constant modes whose
  integral scales like β^{−2}: β·e_N ≈ 1 − 1/(3N³), below the infinite-volume value. Right sign; expected coefficient
  c_N := βN³(e_∞ − e_N) → 1/3.
- **Strong coupling [S].** δ(N³) ≈ 3N·c·(I₂/I₁)^{N²} (planes wrapping the torus), increasing in β.

### 4.4 Numerical test of (M) in 3D SU(2) [N]
`mc/run_M.sh` (code `gauge_ti.c`, a copy from `montecarlo-gauge/`: Kennedy–Pendleton heat bath plus one overrelaxation;
5000 thermalisation sweeps; 10⁶ measurements for N = 2, 3, 4; 4·10⁵ for N = 6; 10⁵ for N = 8; 4·10⁴ for N = 12; blocked
errors). (M) for the pair (N, N′) says d := e_{N′} − e_N ≥ 0. Full table in `mc/out_M.txt`; extract, d in units 10⁻⁶ (σ):

| β | (2,4) | (3,6) | (4,8) | (6,12) | (4,12) |
|---|---|---|---|---|---|
| 0.5 | +470 (+4.2σ) | −67 (−1.1σ) | −60 (−1.1σ) | +37 (+0.8σ) | −71 (−1.3σ) |
| 1.0 | +3488 (+31σ) | +77 (+1.2σ) | +18 (+0.3σ) | −19 (−0.4σ) | −7 (−0.1σ) |
| 2.0 | +25447 (+180σ) | +536 (+7.4σ) | +131 (+2.1σ) | +21 (+0.4σ) | +35 (+0.5σ) |
| 3.0 | +33527 (+328σ) | +6624 (+92σ) | +587 (+9.9σ) | +24 (+0.5σ) | +556 (+10.5σ) |
| 4.0 | +20024 (+288σ) | +7458 (+172σ) | +2522 (+62σ) | +126 (+3.6σ) | +2491 (+65σ) |
| 6.5 | +8818 (+222σ) | +3086 (+127σ) | +1480 (+64σ) | +454 (+23σ) | +1594 (+76σ) |
| 14.0 | +3310 (+172σ) | +1029 (+98σ) | +466 (+47σ) | +165 (+20σ) | +528 (+58σ) |

- **132 comparisons** (12 values of β × 11 pairs). Negative: 19, all within noise; the most significant −2.16σ
  (β = 0.5, pair (4,6)). All comparisons beyond 3σ in absolute value are positive. **No violation of (M).**
- **Finite-size coefficient** c_N = βN³(e₁₂ − e_N): rises to ≈ 0.8 around t = N/β ≈ 0.7–0.8 and then decreases
  (at β = 14: 0.430, 0.451, 0.473, 0.499 for N = 2, 3, 4, 6, errors 0.002–0.025). Compatible with a slow descent towards
  1/3, but at β = 14 it is not there yet: the heuristic of §4.3 is confirmed only in sign and order of magnitude [S].
- **Consistency with earlier data [N]:** Δ(n; β) grows from β = 2.0 to 3.5 for n = 2, 3, 4 (`montecarlo-gauge/delta_prod.txt`).
- **What the test does NOT say.** Theorem CP uses (M_δ) in the window t ∈ [t\*, ρt\*], t\* ≈ 1.6–2.5. There δ is of order
  10⁻³ and the energy shift is below the error for N ≥ 6 (example: (6,12) at β = 3.5, t = 1.71: −14 ± 43). In the window
  (M) is clearly verified only on coarse lattices (N = 2 at β ≤ 1; N = 3 at β = 2) and marginally at N = 4 (β = 2.0:
  +2.1σ). For N ≥ 6 in the window one would need errors 30–100 times smaller: not with this method. Moreover e₁₂ stands in
  for e_∞, and (M) for non-multiple pairs is not the statement of the conjecture but a kindred check.

### 4.5 (H⁺): is there a new argument? No [C]
With transfer positivity and Lemma A (now also A′) one compares boxes **at the same β**. (H⁺) compares (N, β) with
(LN, Lβ). The Ising example shows that not even monotonicity in β at fixed N follows from those tools. The only thing to
add is a reformulation [D]: from the formula dδ/dβ = 3N³(e_∞ − e_N),
δ(N³; N/t) = ∫_t^∞ κ_N(t′) dt′, with κ_N(t′) = 3N⁴·(e_∞ − e_N)(N/t′)/t′².
Hence (H) follows if the **Casimir density** κ_N(t′) converges as N → ∞ at fixed t′, with an integrable dominating
function; (M_δ) is κ_N ≥ 0. It is a statement about a local observable (the finite-size shift of the action density,
multiplied by N⁴): perhaps more familiar to a specialist, but not easier. The data of §4.4 measure precisely κ_N (κ_N = 3c_N/t′): at
t′ ≲ 1 the signal is clear and has a similar shape for N = 2, 3, 4, 6 (maximum of c_N between 0.64 and 0.82 at
t′ ≈ 0.7–0.9) [N]; at t′ ≥ 1.6 it is below the error.

## 5. Verdict and next steps

**What is proved here.** Lemma A′; (M) ⇒ (M_δ); Theorem CP; Corollary K. They are implications: none proves the continuum
gap, nor continuum confinement.
**What is only numerical.** (M) in 3D (132 comparisons, no violation, but not decisive in the useful window); the Ising
counterexample (exact in floating point).
**What remains open.** (P3\*)/(C); (H⁺); (M_δ). The knot is the same as in `nucleus-state/` §5.

**Most promising direction [S].** Direction 3. The statement to put to a specialist becomes: *"along a ray N/β = t\*, the
Casimir free energy of the periodic torus stays below 1/160; and at fixed N it is non-decreasing in β"*; from this follow
gap **and** confinement at every large β.

**Useful steps, in order.**
1. Referee of another model on this README (Theorem CP, Corollary K, use of Theorem AL with generic l = N).
2. Measure δ(N³; β) or D₂ directly (bridge method of `montecarlo-gauge/`) at N = 6, 8 at three β in the window
   t ∈ [1.6, 2.5]: this checks (M_δ) where it is needed, which the plaquette energy cannot do.
3. Look for a counterexample to (M_δ) in an exact gauge model without transitions (2D ℤ₂ is trivial; 3D ℤ₂ is dual to
   Ising and has the transition: it would be the natural negative test).
4. Do not invest in the intermediate window (§2.3).

## 6. Limits, files, reproduction

- Not reviewed. Theorem AL is used with any l = N ≥ 3, as in its statement; I did not recheck its proof.
- (F1), (F2), the monotonicity of Bessel ratios and the facts on 3D U(1) are cited from memory or "via".
- Monte Carlo: one seed per point, cold start, blocked errors (maximum over three levels); no dedicated study of the
  autocorrelation of slow modes (torons) at large β and small N.
- The value σ/g⁴ ≈ 0.112 is taken from `fixed-box/`, not reopened at the source.
- Of SA I read only the lines indicated; none of their proofs was verified here.

| File | Content |
|---|---|
| `lemmas.py` → `out_lemmas.txt` | Lemma A′ on 2D Ising; (M_δ) on 2D Ising and 2D SU(2); constants of Corollary K; twist budget |
| `mc/gauge_ti.c`, `mc/run_M.sh`, `mc/tasks_M.txt` | Monte Carlo of the plaquette energy (72 runs) |
| `mc/raw/` | raw outputs, one line per bin |
| `mc/analyze_M.py` → `mc/out_M.txt` | tables of e_N, differences, coefficient c_N |

Reproduction (from the project root): `.venv/bin/python continuum-push/lemmas.py`;
`gcc -O3 -march=native -o continuum-push/mc/gauge_ti continuum-push/mc/gauge_ti.c -lm && continuum-push/mc/run_M.sh`
(≈ 17 min, 3 processes); `.venv/bin/python continuum-push/mc/analyze_M.py`.
