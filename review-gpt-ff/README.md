# R2M · Secondo referee dell’identità twist–traccia e del Teorema FF (R2M · Second referee of the twist–trace identity and of the FF Theorem)
*English version below: [English version](#english-version)*

Referee indipendente GPT-6 (Codex). Ho ricostruito la dimostrazione per Wilson SU(2)
isotropo in tre dimensioni, con misura di Haar normalizzata, β ≥ 0 finito e
periodi interi positivi. Il rapporto e il nuovo controllo Z₂ sono da rivedere.

| Oggetto | Verdetto |
|---|---|
| Identità twist–traccia, (1.1), Z[z] ≤ Z | **Dimostrato**. Per z = 111 il confronto richiede due letture temporali. |
| Ẑ[f] per f con una componente nulla | **Dimostrato**, Ẑ[f] ≥ 0. |
| Segno di Ẑ[111] | La formula dà una differenza. Dedurne la positività con i soli blocchi positivi sarebbe **errato**. Il segno per Wilson SU(2) resta fuori da questa prova. |
| Lemmi R, Q, P e maggiorante FF, originale e stretto | **Dimostrato con ipotesi**. Wilson isotropo per le permutazioni, tutti gli argomenti di G nel dominio indicato e dati esatti oppure maggioranti con arrotondamento esterno per un certificato. |
| Passaggio al gap dell’intero spazio fisico | **Dimostrato con ipotesi**. Il maggiorante FF deve raggiungere una delle soglie del lemma ordinario. |
| Purezza → twist | **Dimostrato con ipotesi**. Il tempo è trasverso alla normale del twist per il limite di propagazione. Estenderlo al raddoppio magnetico è **errato**. |

## 1. Identità twist–traccia

Scrivo X = SU(2)^{E_s} per i link della fetta e P per la media delle
trasformazioni di gauge sui suoi siti. In direzione temporale i, indico con
j,k gli altri assi. I due valori del bit magnetico usano lo stesso spazio
fisico Ran P, con due moltiplicatori spaziali diversi.

1. **Posizione delle colonne.** Una colonna di normale a ha coordinate
   trasverse fissate b,c e tutte le coordinate x_a. Per spostarla di un passo
   lungo b si ribaltano i link c del bordo comune ai due insiemi di placchette,
   per tutti gli x_a. Il cobordo del ribaltamento contiene le due colonne
   di normale a. Nelle facce (a,c) i link ribaltati compaiono a coppie e le
   facce (a,b) sono intatte. Per un lato unitario i due bordi coincidono
   modulo 2. Ogni spostamento conserva la misura e lascia intatte le altre
   due famiglie di placchette. Posso quindi portare le due colonne temporali
   alla stessa cucitura con coordinate trasverse indipendenti.
   [Lemma 0 e convenzione delle colonne](../review-day2/README.md#L23)
2. **Positività e traccia.** Con χ la traccia della rappresentazione
   fondamentale, il peso a un link è
   w = e^{−β} Σ_{l≥0}(β/2)^l χ^l/l!. Ogni χ^l è il carattere di una
   potenza tensoriale e si decompone con molteplicità intere non negative.
   Scrivendo w = Σ_α c_α χ_α, si ha Σ_α d_α c_α = w(1) = 1, perché i
   coefficienti e le dimensioni sono non negativi. La convergenza è
   uniforme per |χ_α| ≤ d_α. Il nucleo a un link w(UU′⁻¹) ha autovalori
   c_α/d_α con molteplicità d_α². Il prodotto K su tutti i link della fetta
   è dunque positivo e di classe traccia. Per β > 0 ogni c_α è positivo,
   poiché l’irriducibile di dimensione l+1 compare nella l-esima potenza
   del fondamentale. A β = 0 rimane il solo modo costante.
3. **Gauge e twist magnetico.** La convoluzione prodotto K è invariante
   sotto l’azione simultanea di gauge, per centralità di w come funzione di
   classe. Integrare i link temporali equivale a M = KP = PKP. In particolare,
   per trasformazioni g su U e g′ su U′, nella formula del nucleo compare
   `Q((g′⁻¹Vg)·U,U′)` dopo l’invarianza simultanea. L’integrazione in
   V dà la stessa misura. Il peso W_m è gauge-invariante, limitato, e
   strettamente positivo anche nella placchetta magnetica. Quindi
   T_m = W_m^{1/2} M W_m^{1/2} è positivo, autoaggiunto e di classe traccia
   e annulla (Ran P)^⊥. Per β > 0 è iniettivo su Ran P. La stretta
   positività puntuale del nucleo vale anche a β = 0.
   [Definizione di M e Lemma 1](../review-day2/README.md#L42)
4. **Tagli e cucitura.** S_a ribalta i link in direzione a con una
   coordinata x_a fissata. È una involuzione unitaria. I due tagli
   commutano tra loro e con P per centralità di −1. Ogni placchetta
   spaziale riceve da ciascun taglio due fattori uguali oppure nessuno,
   anche se uno stesso link compare due volte. In K, il taglio agisce
   simultaneamente su U e U′ e i due fattori si cancellano. Dunque
   [S_a,T_m] = 0 per entrambi i valori di m.

   Per ogni passo la plaquette temporale nella direzione d ha peso
   w(V_y U_d(y)V_{y+d}^{−1} U′_d(y)^{−1}), anche con ordine di
   orientazione invertito, poiché w(g⁻¹) = w(g). Alla cucitura, cambiare
   U′ nei soli argomenti di quel nucleo in
   S_k^{z_j} S_j^{z_k} U′ introduce esattamente i segni sui piani (i,k)
   e (i,j). Il peso della fetta resta W_{z_i} a ogni passo. Le tre
   famiglie di plaquette sono disgiunte anche con due o tre bit attivi.
   Il prodotto ciclico dei nuclei dà
   Z[z] = Tr(S_k^{z_j} S_j^{z_k} T_{z_i}^{n_i}).
   Per giustificare la diagonale anche a n_i = 1, si può espandere K
   in coefficienti di matrice, proiettarli con P e moltiplicarli per
   W_m^{1/2}. Ne risulta una somma di operatori di rango uno con somma
   finita delle tracce, il cui nucleo converge uniformemente. Inserendo
   S nella prima variabile si può quindi integrare la diagonale termine
   per termine. Per n_i > 1 si compongono i nuclei limitati via Fubini.
   [Lemmi 1–2 e prova della cucitura](../review-day2/README.md#L62)

La somma sui due bit temporali dà il prodotto dei proiettori su
S_j = (−1)^{f_k} e S_k = (−1)^{f_j}. Perciò in ogni direzione i,
`Ẑ[f] = ½(Tr(P_e T₀^t) + (−1)^{f_i} Tr(P_e T₁^t))`, con t = n_i.
Questa è (1.1), con gli indici elettrici scambiati correttamente. Per
f_i = 0 entrambi i termini sono positivi in senso non stretto.
Per f = 111 si ha la semidifferenza delle tracce nel settore doppiamente
dispari. Per esempio, a un tempo fissato, la famiglia astratta dei rapporti
per peso di Hamming `(1, 4/5, 13/20, 3/5)` ha tutte le somme di Fourier
a due bit positive a m fissato, in ogni direzione, e Ẑ[111]/Z = −1/160.
Questi dati si rappresentano con operatori diagonali positivi sui quattro
settori. L’esempio mostra il limite della deduzione dai blocchi, senza
attribuire il segno al modello Wilson. [Formula (1.1)](../fluxfree/README.md#L64)

Per ogni z, la positività spettrale dà Z[z] ≤ Tr(T_{z_i}^t).
Con z_i = 0 ciò prova direttamente Z[z] ≤ Z. Per z = 111 prima si ottiene
Z[111] ≤ Z[e_i], poi si rilegge Z[e_i] in direzione j ≠ i e si ottiene
Z[e_i] ≤ Z. Tutti gli Z[z] sono strettamente positivi per l’integrando
originale, dunque 0 < Ẑ[0] ≤ Z e R ≥ 0. A β > 0, se z ≠ 0, un Wilson
loop fondamentale lungo un ciclo dispari per l’inserzione temporale
dà una funzione non nulla nel settore dispari. L’iniettività di T_m
rende stretta la disuguaglianza quando si rimuove un’inserzione temporale
non banale. [Confronto a due passi](../review-day2/README.md#L127)

## 2. Lemmi FF

Pongo H = Ẑ[0], L(r) = log(1+r²) e Y_m = Tr(P₀T_m^t), con P₀ il proiettore
elettricamente pari in entrambi i tagli. Per (1.1),
Y₀ = H(1+ρ_i), Y₁ = H(1−ρ_i). Si ha ρ_i ≥ 0 leggendo Ẑ[e_i] lungo un
altro tempo e ρ_i < 1 perché Y₁ è positivo. Anche il blocco m = 1
ha traccia positiva sul settore pari, per esempio per il quoziente
di Rayleigh della funzione costante con il nucleo strettamente positivo.

- **R.** Nel raddoppio lungo j, H(D_j N) ≤ (Y₀²+Y₁²)/2 = H(N)²(1+ρ_j²)
  dalla disuguaglianza delle somme di potenze nei due blocchi. Quindi
  d̂_j ≥ −L(ρ_j). Per ogni i ≠ j, espandendo d̂ come differenza di logaritmi,
  `d̂_i(D_j N) = 2d̂_i(N) + d̂_j(D_i N) − 2d̂_j(N)`.
  Sostituire l’ultimo termine con 2L(ρ_j) dà il verso utile.
- **Q.** Per un blocco, normalizzo le potenze degli autovalori con pesi w_a,
  purezza P = Σ w_a² e purezza al tempo doppio P′. Vale
  `1−P′ = 2Σ_{a<b}(w_aw_b)²/P² ≤ (1−P)²/(2P²)`,
  espandendo il quadrato della somma di prodotti non negativi. Per il
  doppietto pongo A = (1+ρ)², B = (1−ρ)², S = AP₀+BP₁ = 2e^{−d̂},
  dove qui P₀,P₁ denotano le purezze. Con α = AP₀/S e γ = BP₁/S,
  `e^{−d̂′} = 2(α²P₀′+γ²P₁′)`.
  La perdita rispetto a 2(α²+γ²) è al più
  `([A(1−P₀)]² + [B(1−P₁)]²)/S² ≤ (A+B−S)²/S²`.
  Poiché 2(α²+γ²) ≥ 1, segue d̂′ ≤ G(d̂,ρ) se
  `v = (1+ρ²)e^{d̂}−1 < 1`. Il valore fisico di v è ≥ 0 per R.
  Per i maggioranti G si usa v = max(0,(1+ρ²)e^s−1).
  Sul dominio, G è crescente in s e in ρ ∈ [0,1] e convessa come
  composizione di `s+log(1+ρ²)` con una funzione convessa non decrescente.
- **P1.** Se j ≠ i, nella lettura j, Ẑ[e_i] è metà della traccia di
  una somma diretta di blocchi positivi. Quindi al raddoppio è al più
  2Ẑ[e_i]². Dividendo per H(D_j N) = H(N)²e^{−d̂_j} si ottiene
  `ρ_i(D_j N) ≤ 2ρ_i(N)²e^{d̂_j(N)}`.
- **P2.** Se si raddoppia i, `ρ_i′ = (AP₀−BP₁)/S`. Il numeratore è
  al più 4ρ+B(1−P₁) ≤ 4ρ+2η, con η = 1+ρ²−e^{−d̂}. Segue
  `ρ_i′ ≤ (2ρ+η)e^{d̂}`.

P1 usa la non negatività di un coefficiente a un solo bit. Nessun
passo richiede il segno di Ẑ[111] o lo scarto di un d̂ che può
essere negativo. [Enunciati di R, Q, P](../fluxfree/README.md#L118)

## 3. Permutazioni e mappa FF stretta

Una permutazione π manda un toro N nel toro πN. Rietichetta i link,
preserva la misura di Haar prodotto e manda un piano normale ad a
in un piano normale a πa. Quando inverte l’orientazione della plaquette,
il peso resta invariato perché la traccia dell’olonomia è reale e
uguale a quella dell’inversa. La colonna trasformata può essere spostata
col Lemma 0. Quindi `Z_{πN}[πz] = Z_N[z]` e, poiché (πf)·(πz) = f·z,
`Ẑ_{πN}[πf] = Ẑ_N[f]`. In particolare
`d̂_{πi}(πN) = d̂_i(N)` e `ρ_{πi}(πN) = ρ_i(N)`.
L’uguaglianza riguarda la permutazione congiunta di lati e indici.
In un modello anisotropo vanno permutati anche gli accoppiamenti.

Uso le abbreviazioni di geometria della tabella in unità di n.
Scrivo x, y, z per x̂, ŷ, ẑ solo in questa sezione.
Il cammino del nuovo cubo è 222 → 422 → 442 → 444.

| Passo | Stima rieseguita |
|---|---|
| Primo difetto | d̂₁(122) = d̂₃(221) = z. Q lungo 1 dà d̂₁(222) ≤ a = G(z,r₂). |
| Ponte del secondo | R lungo 1, partendo da 221 per il difetto in 3, dà d̂₃(421) ≤ B₁ = 2z+a+2L(r₃), perché d̂₁(222) ≤ a e ρ₁(221) = r₃. Scambiando gli assi 2 e 3, d̂₃(421) = d̂₂(412). |
| Pesi al ponte | Q e le permutazioni danno d̂₁(212), d̂₁(221) ≤ g_y = G(y,r₁). P1 lungo 1 dà ρ₂(412) e ρ₃(421) ≤ p = min(1,2r₂²e^{g_y}) e ρ₂(421) ≤ p₂ = min(1,2r₃²e^{g_y}). |
| Secondo difetto | Q lungo 2 dà d̂₂(422) ≤ b = G(B₁,p). |
| Ponte del terzo | R in 421, raddoppiando 2 per il difetto in 3, dà d̂₃(441) ≤ C₁ = 2B₁+b+2L(p₂). |
| Peso del terzo | Su 411, R dà d̂₂(411) ≤ 2y+g_y+2L(r₄), e P1 dà ρ₂(411) ≤ min(1,2r₁²e^{G(x,r₀)}). Q lungo 2 dà d̂₂(421) ≤ D, con D = G dei due maggioranti precedenti. P1 lungo 2 dà ρ₃(441) ≤ min(1,2p²e^D). |
| Terzo difetto | Q lungo 3 dà d̂₃(442) ≤ c = G(C₁,min(1,2p²e^D)). |

La mappa originale rimpiazza z nel primo passo con
`4x+2y+z+4L(r₀)+2L(r₁)`, applicando R due volte da 111 a 122.
Al secondo passo applica R due volte da 211 a 412 e usa
`4y+2z+a+4L(r₁)+2L(r₃)`. Il terzo ponte è la stessa identità
di rettangolo con il maggiorante precedente in 421.
Le due sostituzioni allargano il limite perché
`x+L(r₀) ≥ 0` e `y+L(r₁) ≥ 0` per R. Sul dominio comune,
la variante stretta è quindi almeno altrettanto forte anche con
d̂ negativi. Ho verificato la corrispondenza di ciascun peso e argomento
con il codice. [FF originale](../fluxfree/README.md#L161) · [FF stretta](../review-fluxfree/ff_tight.py#L9)

Il telescopio è
`Δ̂(2n) = 4d̂₁(222)+2d̂₂(422)+d̂₃(442) ≤ 4a+2b+c`.
Da `log Z = log H + log(1+R)` si ottiene
`Δ(2n) = Δ̂(2n)+8log(1+R₂)−log(1+R(444))`.
L’ultimo logaritmo è ≥ 0. La monotonia di G, L e delle propagazioni
consente di sostituire ogni seme con il suo maggiorante valido, inclusi
gli esponenti con d̂ negativi. Si può tagliare ogni peso superiore a
1 perché il peso fisico è ≤ 1. Se un argomento superiore di G arriva
a v ≥ 1, da quella catena non segue un limite finito.
La variante solo cubi nel testo assume ρ ≤ r₀ sui rettangoli per i
propri limiti sul simplesso. I limiti così ottenuti rimangono
condizionati a questa ipotesi. [FF e variante solo cubi](../fluxfree/README.md#L173)

**Gap ordinario.** Nel trasferimento periodico T₀ i difetti ordinari
sono non negativi. La ricorrenza si ottiene con l’identità di rettangolo
e la disuguaglianza di purezza di un solo blocco dimostrata sopra, usando
F(s) = −log(1−(e^s−1)²/2). Se ogni difetto è ≤ ε ≤ δ_s,
gli argomenti sono ≤ 7ε ≤ 3/40 e F(s) ≤ 3s²/5, perciò l’aggiornamento
è ≤ Cε² con C = 147/5. Per le soglie 0,031 e 0,050 ho ricontrollato
a frazioni il passaggio da tutti i vertici del simplesso pesato alla
coda con difetti ≤ 1/100, in uno e due passi rispettivamente.
Convessità e monotonia trasferiscono i limiti all’intero simplesso.

A sezione fissa, la norma ℓ^p degli autovalori decresce con p, quindi
log Z/volume decresce in ciascun lato. Per n_k ≤ L ≤ 2n_k, i due
confronti col cubo piccolo e con quello grande danno
`d₁(n_k,L,L) ≤ (L/2n_k)²Δ(n_k)`.
Il nucleo strettamente positivo rende il massimo autovalore semplice
e lo stato fondamentale pari per i tagli. Se P è la purezza della
traccia intera e w₀ il peso massimo, `w₁/w₀ ≤ (1−P)/P` perché
P ≤ w₀ e w₁ ≤ 1−w₀. Dunque il limite riguarda il secondo autovalore
su tutto Ran P. La coda quadratica dà
`e^{−n_k m_L} ≤ e^{7ε_k}−1 ≤ 8ε_k < (Cε₀)^{2^k}`,
con ε_k = (Cε₀)^{2^k}/C. Prima della coda asimmetrica,
il limite e^{1/20}−1 ≤ 1/19 è già sufficiente. Ho verificato a
frazioni che 1,1988, 0,612 e 0,306 sono per difetto per le soglie
δ_s, 0,031 e 0,050. In FF la scala iniziale del lemma ordinario è 2n.
[Lemma ordinario e interpolazione](../lemma-u1/lemma.md#L69) · [Applicazione SU(2)](../su2-design/lemma-su2.md#L14)

## 4. Purezza → twist

Lungo j ≠ i, il twist z = e_i è un carattere temporale, m = 0.
Ponendo q = (1−Z[e_i]/Z)/2, le tracce pari e dispari a tempo t
sono (1−q)Z e qZ. Squadrando le due tracce separatamente si ottiene
`max(0,1−e^{d_j}(1−q)²) ≤ q′ ≤ e^{d_j}q²` e
`e^{−d_j} ≤ (1−q)²+q²`. Poiché 0 ≤ q < 1/2, l’ultima
disuguaglianza dà
`δ_{e_i} ≤ B(d_j) = 1−sqrt(max(0,2e^{−d_j}−1))`.
Il ramo della radice usa proprio la positività della partizione
twistata. Con j = i, il rapporto mette a confronto T₁ con T₀ e
la formula con q² non segue. Sul cubo Z₂ 2³, con u = 1/10 e il raddoppio magnetico, il rapporto
`q′/(e^{d_i}q²)` è in [9971,4915; 9971,4916], con estremi
arrotondati verso l’esterno. Le due direzioni trasverse rispettano
i limiti [dimostrato per enumerazione a frazioni].
[Propagazione e purezza](../vortex-bounds/README.md#L53) · [Osservazione del referee precedente](../review-twist/README.md#L7)

A m fissato, la perdita di una traccia con un carattere è due volte
la probabilità del settore dispari. Per due caratteri, la probabilità
della parità dispari del prodotto è al più la somma delle probabilità
dispari. Con m = 0 questo dà la subadditività per due bit. Per 111
uso m = 1 e ottengo
`δ₁₁₁ ≤ δ_{e_i+e_j}+δ_{e_i+e_k}−δ_{e_i} ≤ Σ δ_{e_a}`.
La maggiorazione Z[z] ≤ Z[e_i] per ogni i attivo dà l’altro verso
`max δ_{e_a} ≤ δ_z`. La formula di Fourier con δ_z dà
`R = barδ/(1−barδ)` e `ρ_i ≤ R` prendendo il valore assoluto
della somma con segno. Per il limite ρ_i ≤ 1 basta il doppietto.
Sul cubo, se a è il difetto elementare di twist, il numeratore
per ρ_i è ≤ 4a e il denominatore ≥ 8−12a. Ne segue
`ρ ≤ a/(2−3a)` nel dominio a < 2/3.
[Relazioni fra twist e conversione FF](../vortex-bounds/README.md#L31)

Partendo da `b = δ_{e_i}(D_i n³)` e raddoppiando nelle sole due
direzioni trasverse, si ottiene
`δ_{e_i}((2n)³) ≤ b⁴ exp(2y+z)/8`, dove y,z qui sono i difetti
ordinari del cammino i,j,k. Siccome i difetti ordinari sono ≥ 0,
`2y+z ≤ Δ(n)`. Sommare sui tre bit dà il fattore 3/8 per il
massimo e 3/16 per la media. Per isotropia b ≤ B(y) ≤ B(Δ/2),
e sul cubo piccolo a ≤ B(x) ≤ B(Δ/4). Le tre soglie indicate nel
testo seguono sostituendo questi limiti. In particolare
`barδ ≤ (3/16)(6/5)(1/11)^4 = 9/585640` dà
`R₂ ≤ 9/585631` quando Δ ≤ 1/6. [Soglie sufficienti](../vortex-bounds/README.md#L61)

## 5. Errori localizzati e portata delle verifiche precedenti

| Riferimento | Riscontro |
|---|---|
| [fluxfree, r. 78](../fluxfree/README.md#L78) | **Dimostrato**, con una lacuna nella giustificazione riportata. Il solo confronto spettrale per 111 dà Z[e_i] come maggiorante intermedio. |
| [fluxfree, r. 193](../fluxfree/README.md#L193) | **Errato** il segno di uguaglianza tra Δ̂(2n) e 4a+2b+c. Il telescopio usa i difetti effettivi e dà ≤ con a,b,c. Il maggiorante enunciato resta valido. |
| [review-day2, r. 76–77](../review-day2/README.md#L76) | La sostituzione è scritta nella direzione inversa se la freccia indica la nuova variabile. Con g sul primo argomento U di Q e g′ su U′, l’elemento che agisce su U dopo la rimozione di g′ è g′⁻¹Vg. L’invarianza segue come al §1. |
| [review-day2, r. 99](../review-day2/README.md#L99) | Refuso nell’etichetta del membro sinistro. Per m = 1 è Z[e_i], ossia Z[z_i=m,z_j=0,z_k=0]. |
| [fluxfree, r. 39–41](../fluxfree/README.md#L39) e [r. 275–280](../fluxfree/README.md#L275) | Gli otto rapporti adimensionati da soli non fissano i tre difetti direzionali. Servono anche i tre ponti ordinari, o le partizioni assolute dei quattro tori. Il solo Δ ordinario determina il telescopio, non le componenti necessarie alla mappa stretta. L’enunciato a r. 161–167 usa correttamente i dati progettati. |
| [review-day2, r. 146–166](../review-day2/README.md#L146), [tw_check.py](../review-day2/tw_check.py#L19), [tw_run.py](../review-day2/tw_run.py#L19) | I controlli Q₈, 2T e 2I sono enumerazioni finite con pesi e somme in doppia precisione. 2I usa inoltre chiavi quaternioniche arrotondate. Il codice confronta posizioni scelte per ciascun asse e tutti i bit. Le piccole differenze riportate sono **numeriche**. Ho letto il codice e rifatto la prova SU(2), senza rieseguire quelle tre enumerazioni. |

## 6. Controllo indipendente Z₂

Il nuovo script espande il peso ridotto di ogni placchetta come
`1+u τ_p U_p`, con u = tanh β. Dopo la media dei link sopravvivono
le superfici chiuse mod 2. Sul reticolo duale sono cocicli della forma
`h_f + dφ`, con h_f rappresentato da un taglio per ciascun bit
attivo e φ fissato a zero in un sito per eliminare il doppio conteggio.
Il peso di un cociclo è u elevato al numero di archi occupati.
Le otto somme per f danno Ẑ[f] ridotto, la loro somma dà Z ridotta e
la somma con i caratteri dà Z[z] ridotta. Il prefattore di volume si
cancella nei rapporti e nei difetti. Ho verificato tutti gli otto
Z[z] con una somma diretta sui link di (1,2,2), per due posizioni
delle colonne, e la covarianza di tutti i coefficienti per le sei
permutazioni di (1,2,3).

Per il seme n = 1, le somme fino a 16 siti e la mappa FF
esponenziata sono frazioni esatte. Il valore esatto di Δ(2) è
racchiuso in un intervallo razionale prima di prendere il logaritmo.
Sul toro 4³ la somma completa è controllata con una coda analitica.
Il grafo duale C₄×C₄×C₄ è l’ipercubo Q₆. Nel settore f = 0
si enumerano i tagli con lato minore fino a tre vertici.
Per k ≥ 4, se M_d(k) è il maggiorante degli archi interni di k
vertici in Q_d, la ricorrenza per due metà impone
`M_d(k) ≤ max_{a+b=k}(M_{d−1}(a)+M_{d−1}(b)+min(a,b))`
con dimensioni delle metà rispettate. Il peso dei rimanenti tagli
è al più `Σ_{k=4}^{32} binom(64,k) u^{6k−2M₆(k)}`, usando gli
estremi superiori interi della ricorrenza per M. Per ciascun f ≠ 0,
lungo un asse attivo il taglio ha parità dispari sulle 16 linee
disgiunte di lunghezza 4. Sopprimendo il costo degli altri link,
la somma con una divisione per le due scelte globali di φ è
≤ `(8u+8u³)^{16}/2`. Le code sono positive e il limite inferiore
usa i soli tagli enumerati. Il logaritmo finale usa la serie di
arctanh con resto geometrico e decimali verso l’esterno.
[Script indipendente](check_z2.py)

| u, Z₂ | Intervallo dimostrato del Δ(2) esatto | FF stretta, estremo superiore | FF originale, estremo superiore |
|---|---:|---:|---:|
| 1/200 | [0,0000000300000002; 0,0000000300000003] | 0,0000000300000029 | 0,0000001500320192 |
| 1/100 | [0,0000004800000743; 0,0000004800000745] | 0,0000004800007345 | 0,0000024020529069 |
| 1/40 | [0,0000187500903939; 0,0000187501135620] | 0,0000187511211830 | 0,0000942575361027 |
| 1/20 | [0,0002984645938664; 0,0003000290998646] | 0,0003002875530114 | 0,0015339761484180 |

Il confronto è fatto sulle frazioni prima della stampa. L’estremo
superiore del Δ esatto è strettamente sotto la mappa stretta in
tutti e quattro i casi. La tabella usa Z₂ a forte accoppiamento.
Per SU(2) continuo vale la prova analitica. Le soglie modellistiche
del filone FF e la loro realizzazione a β = 4–5 restano da verificare.

Riproduzione dalla radice del progetto, con un thread. Le
enumerazioni sono in streaming. Picco RSS osservato di circa 12 MiB e tempo
di circa 5,5 s [misurati].

```bash
env OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  nice -n 10 .venv/bin/python -B review-gpt-ff/check_z2.py
```

---

## English version

# R2M · Second referee of the twist–trace identity and of the FF Theorem

Independent referee GPT-6 (Codex). I have reconstructed the proof for isotropic Wilson SU(2)
in three dimensions, with normalized Haar measure, finite β ≥ 0 and
positive integer periods. The report and the new Z₂ check are to be reviewed.

| Item | Verdict |
|---|---|
| Twist–trace identity, (1.1), Z[z] ≤ Z | **Proved**. For z = 111 the comparison requires two temporal readings. |
| Ẑ[f] for f with one vanishing component | **Proved**, Ẑ[f] ≥ 0. |
| Sign of Ẑ[111] | The formula gives a difference. Inferring positivity from the positive blocks alone would be **wrong**. The sign for Wilson SU(2) remains outside this proof. |
| Lemmas R, Q, P and the FF majorant, original and tight | **Proved with hypotheses**. Isotropic Wilson under permutations, all the arguments of G in the stated domain and exact data or majorants with outward rounding for a certificate. |
| Passage to the gap of the full physical space | **Proved with hypotheses**. The FF majorant must reach one of the thresholds of the ordinary lemma. |
| Purity → twist | **Proved with hypotheses**. Time is transverse to the normal of the twist for the propagation bound. Extending it to the magnetic doubling is **wrong**. |

## 1. Twist–trace identity

I write X = SU(2)^{E_s} for the links of the slice and P for the average of the
gauge transformations over its sites. In temporal direction i, I denote by
j,k the other axes. The two values of the magnetic bit use the same physical
space Ran P, with two different spatial multipliers.

1. **Position of the columns.** A column with normal a has fixed transverse
   coordinates b,c and all coordinates x_a. To shift it by one step
   along b one flips the c links of the boundary common to the two
   sets of plaquettes, for all x_a. The coboundary of the flip contains the two columns
   with normal a. In the (a,c) faces the flipped links appear in pairs and the
   (a,b) faces are untouched. For a unit side the two boundaries coincide
   modulo 2. Every shift preserves the measure and leaves the other
   two families of plaquettes untouched. I can therefore bring the two temporal columns
   to the same seam with independent transverse coordinates.
   [Lemma 0 and column convention](../review-day2/README.md#L23)
2. **Positivity and trace.** With χ the trace of the fundamental
   representation, the weight at one link is
   w = e^{−β} Σ_{l≥0}(β/2)^l χ^l/l!. Every χ^l is the character of a
   tensor power and decomposes with non-negative integer multiplicities.
   Writing w = Σ_α c_α χ_α, one has Σ_α d_α c_α = w(1) = 1, because the
   coefficients and the dimensions are non-negative. Convergence is
   uniform for |χ_α| ≤ d_α. The one-link kernel w(UU′⁻¹) has eigenvalues
   c_α/d_α with multiplicity d_α². The product K over all links of the slice
   is therefore positive and of trace class. For β > 0 every c_α is positive,
   since the irreducible of dimension l+1 appears in the l-th power
   of the fundamental. At β = 0 only the constant mode remains.
3. **Gauge and magnetic twist.** The product convolution K is invariant
   under the simultaneous gauge action, by centrality of w as a class
   function. Integrating the temporal links is equivalent to M = KP = PKP. In particular,
   for transformations g on U and g′ on U′, in the kernel formula
   `Q((g′⁻¹Vg)·U,U′)` appears after the simultaneous invariance. Integration in
   V gives the same measure. The weight W_m is gauge-invariant, bounded, and
   strictly positive also in the magnetic plaquette. Hence
   T_m = W_m^{1/2} M W_m^{1/2} is positive, self-adjoint and of trace class
   and annihilates (Ran P)^⊥. For β > 0 it is injective on Ran P. The strict
   pointwise positivity of the kernel holds also at β = 0.
   [Definition of M and Lemma 1](../review-day2/README.md#L42)
4. **Cuts and seam.** S_a flips the links in direction a with a
   fixed coordinate x_a. It is a unitary involution. The two cuts
   commute with each other and with P by centrality of −1. Every spatial
   plaquette receives from each cut two equal factors or none,
   even if one and the same link appears twice. In K, the cut acts
   simultaneously on U and U′ and the two factors cancel. Hence
   [S_a,T_m] = 0 for both values of m.

   For each step the temporal plaquette in direction d has weight
   w(V_y U_d(y)V_{y+d}^{−1} U′_d(y)^{−1}), even with reversed
   orientation order, since w(g⁻¹) = w(g). At the seam, changing
   U′ in the arguments of that kernel only, in
   S_k^{z_j} S_j^{z_k} U′ introduces exactly the signs on the (i,k)
   and (i,j) planes. The weight of the slice remains W_{z_i} at every step. The three
   families of plaquettes are disjoint even with two or three active bits.
   The cyclic product of the kernels gives
   Z[z] = Tr(S_k^{z_j} S_j^{z_k} T_{z_i}^{n_i}).
   To justify the diagonal also at n_i = 1, one can expand K
   in matrix coefficients, project them with P and multiply them by
   W_m^{1/2}. The result is a sum of rank-one operators with finite
   sum of the traces, whose kernel converges uniformly. Inserting
   S in the first variable one can therefore integrate the diagonal term
   by term. For n_i > 1 one composes the bounded kernels via Fubini.
   [Lemmas 1–2 and proof of the seam](../review-day2/README.md#L62)

The sum over the two temporal bits gives the product of the projectors onto
S_j = (−1)^{f_k} and S_k = (−1)^{f_j}. Therefore in every direction i,
`Ẑ[f] = ½(Tr(P_e T₀^t) + (−1)^{f_i} Tr(P_e T₁^t))`, with t = n_i.
This is (1.1), with the electric indices correctly exchanged. For
f_i = 0 both terms are non-strictly positive.
For f = 111 one has the half-difference of the traces in the doubly
odd sector. For example, at a fixed time, the abstract family of ratios
by Hamming weight `(1, 4/5, 13/20, 3/5)` has all two-bit Fourier sums
positive at fixed m, in every direction, and Ẑ[111]/Z = −1/160.
These data are represented by positive diagonal operators on the four
sectors. The example shows the limit of the deduction from the blocks, without
attributing the sign to the Wilson model. [Formula (1.1)](../fluxfree/README.md#L64)

For every z, spectral positivity gives Z[z] ≤ Tr(T_{z_i}^t).
With z_i = 0 this proves directly Z[z] ≤ Z. For z = 111 one first obtains
Z[111] ≤ Z[e_i], then rereads Z[e_i] in direction j ≠ i and obtains
Z[e_i] ≤ Z. All Z[z] are strictly positive by the original
integrand, hence 0 < Ẑ[0] ≤ Z and R ≥ 0. At β > 0, if z ≠ 0, a fundamental
Wilson loop along a cycle that is odd for the temporal insertion
gives a nonzero function in the odd sector. The injectivity of T_m
makes the inequality strict when a nontrivial temporal insertion is removed. [Two-step comparison](../review-day2/README.md#L127)

## 2. FF lemmas

I set H = Ẑ[0], L(r) = log(1+r²) and Y_m = Tr(P₀T_m^t), with P₀ the
electrically even projector in both cuts. By (1.1),
Y₀ = H(1+ρ_i), Y₁ = H(1−ρ_i). One has ρ_i ≥ 0 by reading Ẑ[e_i] along
another time and ρ_i < 1 because Y₁ is positive. The block m = 1
also has positive trace on the even sector, for example by the Rayleigh quotient
of the constant function with the strictly positive kernel.

- **R.** In the doubling along j, H(D_j N) ≤ (Y₀²+Y₁²)/2 = H(N)²(1+ρ_j²)
  from the inequality of sums of powers in the two blocks. Hence
  d̂_j ≥ −L(ρ_j). For every i ≠ j, expanding d̂ as a difference of logarithms,
  `d̂_i(D_j N) = 2d̂_i(N) + d̂_j(D_i N) − 2d̂_j(N)`.
  Substituting the last term with 2L(ρ_j) gives the useful direction.
- **Q.** For one block, I normalize the powers of the eigenvalues with weights w_a,
  purity P = Σ w_a² and purity at double time P′. One has
  `1−P′ = 2Σ_{a<b}(w_aw_b)²/P² ≤ (1−P)²/(2P²)`,
  expanding the square of the sum of non-negative products. For the
  doublet I set A = (1+ρ)², B = (1−ρ)², S = AP₀+BP₁ = 2e^{−d̂},
  where here P₀,P₁ denote the purities. With α = AP₀/S and γ = BP₁/S,
  `e^{−d̂′} = 2(α²P₀′+γ²P₁′)`.
  The loss with respect to 2(α²+γ²) is at most
  `([A(1−P₀)]² + [B(1−P₁)]²)/S² ≤ (A+B−S)²/S²`.
  Since 2(α²+γ²) ≥ 1, it follows that d̂′ ≤ G(d̂,ρ) if
  `v = (1+ρ²)e^{d̂}−1 < 1`. The physical value of v is ≥ 0 by R.
  For the majorants G one uses v = max(0,(1+ρ²)e^s−1).
  On the domain, G is increasing in s and in ρ ∈ [0,1] and convex as a
  composition of `s+log(1+ρ²)` with a non-decreasing convex function.
- **P1.** If j ≠ i, in the j reading, Ẑ[e_i] is half the trace of
  a direct sum of positive blocks. Hence at the doubling it is at most
  2Ẑ[e_i]². Dividing by H(D_j N) = H(N)²e^{−d̂_j} gives
  `ρ_i(D_j N) ≤ 2ρ_i(N)²e^{d̂_j(N)}`.
- **P2.** If one doubles i, `ρ_i′ = (AP₀−BP₁)/S`. The numerator is
  at most 4ρ+B(1−P₁) ≤ 4ρ+2η, with η = 1+ρ²−e^{−d̂}. It follows that
  `ρ_i′ ≤ (2ρ+η)e^{d̂}`.

P1 uses the non-negativity of a one-bit coefficient. No
step requires the sign of Ẑ[111] or the discard of a d̂ that may
be negative. [Statements of R, Q, P](../fluxfree/README.md#L118)

## 3. Permutations and tight FF map

A permutation π sends a torus N to the torus πN. It relabels the links,
preserves the product Haar measure and sends a plane normal to a
to a plane normal to πa. When it reverses the orientation of the plaquette,
the weight stays unchanged because the trace of the holonomy is real and
equal to that of the inverse. The transformed column can be shifted
with Lemma 0. Hence `Z_{πN}[πz] = Z_N[z]` and, since (πf)·(πz) = f·z,
`Ẑ_{πN}[πf] = Ẑ_N[f]`. In particular
`d̂_{πi}(πN) = d̂_i(N)` and `ρ_{πi}(πN) = ρ_i(N)`.
The equality concerns the joint permutation of sides and indices.
In an anisotropic model the couplings must also be permuted.

I use the geometry abbreviations of the table in units of n.
I write x, y, z for x̂, ŷ, ẑ only in this section.
The path of the new cube is 222 → 422 → 442 → 444.

| Step | Recomputed estimate |
|---|---|
| First defect | d̂₁(122) = d̂₃(221) = z. Q along 1 gives d̂₁(222) ≤ a = G(z,r₂). |
| Bridge of the second | R along 1, starting from 221 for the defect in 3, gives d̂₃(421) ≤ B₁ = 2z+a+2L(r₃), because d̂₁(222) ≤ a and ρ₁(221) = r₃. Exchanging axes 2 and 3, d̂₃(421) = d̂₂(412). |
| Weights at the bridge | Q and the permutations give d̂₁(212), d̂₁(221) ≤ g_y = G(y,r₁). P1 along 1 gives ρ₂(412) and ρ₃(421) ≤ p = min(1,2r₂²e^{g_y}) and ρ₂(421) ≤ p₂ = min(1,2r₃²e^{g_y}). |
| Second defect | Q along 2 gives d̂₂(422) ≤ b = G(B₁,p). |
| Bridge of the third | R in 421, doubling 2 for the defect in 3, gives d̂₃(441) ≤ C₁ = 2B₁+b+2L(p₂). |
| Weight of the third | On 411, R gives d̂₂(411) ≤ 2y+g_y+2L(r₄), and P1 gives ρ₂(411) ≤ min(1,2r₁²e^{G(x,r₀)}). Q along 2 gives d̂₂(421) ≤ D, with D = G of the two preceding majorants. P1 along 2 gives ρ₃(441) ≤ min(1,2p²e^D). |
| Third defect | Q along 3 gives d̂₃(442) ≤ c = G(C₁,min(1,2p²e^D)). |

The original map replaces z in the first step with
`4x+2y+z+4L(r₀)+2L(r₁)`, applying R twice from 111 to 122.
At the second step it applies R twice from 211 to 412 and uses
`4y+2z+a+4L(r₁)+2L(r₃)`. The third bridge is the same rectangle
identity with the preceding majorant in 421.
The two substitutions widen the bound because
`x+L(r₀) ≥ 0` and `y+L(r₁) ≥ 0` by R. On the common domain,
the tight variant is therefore at least as strong even with
negative d̂. I have checked the correspondence of each weight and argument
with the code. [Original FF](../fluxfree/README.md#L161) · [Tight FF](../review-fluxfree/ff_tight.py#L9)

The telescope is
`Δ̂(2n) = 4d̂₁(222)+2d̂₂(422)+d̂₃(442) ≤ 4a+2b+c`.
From `log Z = log H + log(1+R)` one obtains
`Δ(2n) = Δ̂(2n)+8log(1+R₂)−log(1+R(444))`.
The last logarithm is ≥ 0. The monotonicity of G, L and of the propagations
allows one to substitute each seed with its valid majorant, including
the exponents with negative d̂. One can cut every weight above
1 because the physical weight is ≤ 1. If an upper argument of G reaches
v ≥ 1, no finite bound follows from that chain.
The cubes-only variant in the text assumes ρ ≤ r₀ on the rectangles for its
own bounds on the simplex. The bounds thus obtained remain
conditional on this hypothesis. [FF and cubes-only variant](../fluxfree/README.md#L173)

**Ordinary gap.** In the periodic transfer matrix T₀ the ordinary defects
are non-negative. The recursion is obtained with the rectangle identity
and the one-block purity inequality proved above, using
F(s) = −log(1−(e^s−1)²/2). If every defect is ≤ ε ≤ δ_s,
the arguments are ≤ 7ε ≤ 3/40 and F(s) ≤ 3s²/5, hence the update
is ≤ Cε² with C = 147/5. For the thresholds 0.031 and 0.050 I rechecked
in fractions the passage from all vertices of the weighted simplex to the
tail with defects ≤ 1/100, in one and two steps respectively.
Convexity and monotonicity transfer the bounds to the whole simplex.

At fixed section, the ℓ^p norm of the eigenvalues decreases with p, hence
log Z/volume decreases in each side. For n_k ≤ L ≤ 2n_k, the two
comparisons with the small and with the large cube give
`d₁(n_k,L,L) ≤ (L/2n_k)²Δ(n_k)`.
The strictly positive kernel makes the maximum eigenvalue simple
and the ground state even for the cuts. If P is the purity of the whole
trace and w₀ the maximum weight, `w₁/w₀ ≤ (1−P)/P` because
P ≤ w₀ and w₁ ≤ 1−w₀. Hence the bound concerns the second eigenvalue
on the whole Ran P. The quadratic tail gives
`e^{−n_k m_L} ≤ e^{7ε_k}−1 ≤ 8ε_k < (Cε₀)^{2^k}`,
with ε_k = (Cε₀)^{2^k}/C. Before the asymmetric tail,
the bound e^{1/20}−1 ≤ 1/19 is already sufficient. I checked in
fractions that 1.1988, 0.612 and 0.306 are lower bounds for the thresholds
δ_s, 0.031 and 0.050. In FF the initial scale of the ordinary lemma is 2n.
[Ordinary lemma and interpolation](../lemma-u1/lemma.md#L69) · [SU(2) application](../su2-design/lemma-su2.md#L14)

## 4. Purity → twist

Along j ≠ i, the twist z = e_i is a temporal character, m = 0.
Setting q = (1−Z[e_i]/Z)/2, the even and odd traces at time t
are (1−q)Z and qZ. Squaring the two traces separately gives
`max(0,1−e^{d_j}(1−q)²) ≤ q′ ≤ e^{d_j}q²` and
`e^{−d_j} ≤ (1−q)²+q²`. Since 0 ≤ q < 1/2, the last
inequality gives
`δ_{e_i} ≤ B(d_j) = 1−sqrt(max(0,2e^{−d_j}−1))`.
The branch of the root uses precisely the positivity of the twisted
partition function. With j = i, the ratio compares T₁ with T₀ and
the formula with q² does not follow. On the Z₂ cube 2³, with u = 1/10 and the magnetic doubling, the ratio
`q′/(e^{d_i}q²)` lies in [9971.4915; 9971.4916], with endpoints
rounded outward. The two transverse directions satisfy
the bounds [proved by enumeration over fractions].
[Propagation and purity](../vortex-bounds/README.md#L53) · [Observation of the previous referee](../review-twist/README.md#L7)

At fixed m, the loss of a trace with one character is twice
the probability of the odd sector. For two characters, the probability
of odd parity of the product is at most the sum of the odd
probabilities. With m = 0 this gives subadditivity for two bits. For 111
I use m = 1 and obtain
`δ₁₁₁ ≤ δ_{e_i+e_j}+δ_{e_i+e_k}−δ_{e_i} ≤ Σ δ_{e_a}`.
The majorization Z[z] ≤ Z[e_i] for every active i gives the other direction
`max δ_{e_a} ≤ δ_z`. The Fourier formula with δ_z gives
`R = barδ/(1−barδ)` and `ρ_i ≤ R` taking the absolute value
of the signed sum. For the bound ρ_i ≤ 1 the doublet suffices.
On the cube, if a is the elementary twist defect, the numerator
for ρ_i is ≤ 4a and the denominator ≥ 8−12a. It follows that
`ρ ≤ a/(2−3a)` in the domain a < 2/3.
[Relations between twist and FF conversion](../vortex-bounds/README.md#L31)

Starting from `b = δ_{e_i}(D_i n³)` and doubling in the two transverse
directions only, one obtains
`δ_{e_i}((2n)³) ≤ b⁴ exp(2y+z)/8`, where y,z here are the ordinary
defects of the path i,j,k. Since the ordinary defects are ≥ 0,
`2y+z ≤ Δ(n)`. Summing over the three bits gives the factor 3/8 for the
maximum and 3/16 for the mean. By isotropy b ≤ B(y) ≤ B(Δ/2),
and on the small cube a ≤ B(x) ≤ B(Δ/4). The three thresholds indicated in the
text follow by substituting these bounds. In particular
`barδ ≤ (3/16)(6/5)(1/11)^4 = 9/585640` gives
`R₂ ≤ 9/585631` when Δ ≤ 1/6. [Sufficient thresholds](../vortex-bounds/README.md#L61)

## 5. Localized errors and scope of the previous checks

| Reference | Finding |
|---|---|
| [fluxfree, l. 78](../fluxfree/README.md#L78) | **Proved**, with a gap in the reported justification. The spectral comparison for 111 alone gives Z[e_i] as an intermediate majorant. |
| [fluxfree, l. 193](../fluxfree/README.md#L193) | **Wrong** the equality sign between Δ̂(2n) and 4a+2b+c. The telescope uses the effective defects and gives ≤ with a,b,c. The stated majorant remains valid. |
| [review-day2, l. 76–77](../review-day2/README.md#L76) | The substitution is written in the reverse direction if the arrow denotes the new variable. With g on the first argument U of Q and g′ on U′, the element acting on U after the removal of g′ is g′⁻¹Vg. The invariance follows as in §1. |
| [review-day2, l. 99](../review-day2/README.md#L99) | Typo in the label of the left-hand side. For m = 1 it is Z[e_i], i.e. Z[z_i=m,z_j=0,z_k=0]. |
| [fluxfree, l. 39–41](../fluxfree/README.md#L39) and [l. 275–280](../fluxfree/README.md#L275) | The eight dimensionless ratios alone do not fix the three directional defects. One also needs the three ordinary bridges, or the absolute partitions of the four tori. The ordinary Δ alone determines the telescope, not the components needed for the tight map. The statement at l. 161–167 correctly uses the designed data. |
| [review-day2, l. 146–166](../review-day2/README.md#L146), [tw_check.py](../review-day2/tw_check.py#L19), [tw_run.py](../review-day2/tw_run.py#L19) | The checks Q₈, 2T and 2I are finite enumerations with weights and sums in double precision. 2I also uses rounded quaternion keys. The code compares chosen positions for each axis and all bits. The small differences reported are **numerical**. I read the code and redid the SU(2) proof, without rerunning those three enumerations. |

## 6. Independent Z₂ check

The new script expands the reduced weight of each plaquette as
`1+u τ_p U_p`, with u = tanh β. After averaging the links, the mod 2 closed
surfaces survive. On the dual lattice they are cocycles of the form
`h_f + dφ`, with h_f represented by one cut for each active
bit and φ fixed to zero at one site to eliminate double counting.
The weight of a cocycle is u raised to the number of occupied edges.
The eight sums over f give the reduced Ẑ[f], their sum gives the reduced Z and
the sum with the characters gives the reduced Z[z]. The volume prefactor
cancels in the ratios and in the defects. I checked all eight
Z[z] with a direct sum over the links of (1,2,2), for two positions
of the columns, and the covariance of all coefficients for the six
permutations of (1,2,3).

For the seed n = 1, the sums up to 16 sites and the exponentiated FF map
are exact fractions. The exact value of Δ(2) is
enclosed in a rational interval before taking the logarithm.
On the 4³ torus the full sum is controlled with an analytic tail.
The dual graph C₄×C₄×C₄ is the hypercube Q₆. In the sector f = 0
one enumerates the cuts with smaller side up to three vertices.
For k ≥ 4, if M_d(k) is the majorant of the internal edges of k
vertices in Q_d, the recursion for two halves imposes
`M_d(k) ≤ max_{a+b=k}(M_{d−1}(a)+M_{d−1}(b)+min(a,b))`
with dimensions of the halves respected. The weight of the remaining cuts
is at most `Σ_{k=4}^{32} binom(64,k) u^{6k−2M₆(k)}`, using the
integer upper endpoints of the recursion for M. For each f ≠ 0,
along an active axis the cut has odd parity on the 16 disjoint
lines of length 4. Suppressing the cost of the other links,
the sum with a division by the two global choices of φ is
≤ `(8u+8u³)^{16}/2`. The tails are positive and the lower bound
uses only the enumerated cuts. The final logarithm uses the
arctanh series with geometric remainder and outward decimals.
[Independent script](check_z2.py)

| u, Z₂ | Proved interval of the exact Δ(2) | Tight FF, upper endpoint | Original FF, upper endpoint |
|---|---:|---:|---:|
| 1/200 | [0.0000000300000002; 0.0000000300000003] | 0.0000000300000029 | 0.0000001500320192 |
| 1/100 | [0.0000004800000743; 0.0000004800000745] | 0.0000004800007345 | 0.0000024020529069 |
| 1/40 | [0.0000187500903939; 0.0000187501135620] | 0.0000187511211830 | 0.0000942575361027 |
| 1/20 | [0.0002984645938664; 0.0003000290998646] | 0.0003002875530114 | 0.0015339761484180 |

The comparison is made on the fractions before printing. The upper
endpoint of the exact Δ is strictly below the tight map in
all four cases. The table uses strong-coupling Z₂.
For continuous SU(2) the analytic proof holds. The model
thresholds of the FF branch and their realization at β = 4–5 remain to be verified.

Reproduction from the project root, with one thread. The
enumerations are streaming. Observed peak RSS of about 12 MiB and time
of about 5.5 s [measured].

```bash
env OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  nice -n 10 .venv/bin/python -B review-gpt-ff/check_z2.py
```
