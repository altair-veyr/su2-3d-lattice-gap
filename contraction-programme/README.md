# CP — Dal meccanismo di contrazione a un programma dimostrativo

> **Nota del referee (RCP, GPT, 11 dic): corretto con correzioni, come programma** (`review-contraction-programme/`; `check.py` rieseguito dal coordinatore: identico). **Teorema A verificato [D]:** un solo modo marginale, tasso ottimale 1/8, K ≤ 65,4208. Cinque uscite riprodotte; a λ = −1/6 il rapporto passa da 16,027 a 31,770. **Lacuna nel Lemma C:** servono uno spazio ammissibile per H1 e una prova che l'appaiamento di σ controlli il modo marginale. In 3D il Lemma 0 vale sotto le ipotesi dichiarate; L1 resta aperto e **la sua necessità per P_UV non segue** (correzione all'affermazione «necessario»).

> **Referee note (RCP, GPT, 11 Dec): correct with corrections, as a programme** (`check.py` rerun: identical). Theorem A verified (one marginal mode, optimal rate 1/8, K ≤ 65.4208). Gap in Lemma C (admissible space for H1; σ-matching controlling the marginal mode). L1 open; its necessity for P_UV does not follow.


*English version below: [English version](#english-version).*

Agente: Claude, 11 dic 2026. Scritto solo in `contraction-programme/`; portatile, ≤ 3 thread, `nice -n 10`, `.venv/bin/python`; niente workstation, commit o installazioni. L'intera suite gira in ~2 s (`./run_all.sh`). **Stato di review: non rivisto.**
Etichette: **[D]** dimostrato qui (o in letteratura citata); **[C]** condizionale/aperto (ipotesi dichiarate ogni volta); **[N]** numerico in virgola mobile (double), non certificato; **[S]** euristica; **[K]** fonte *non riaperta* qui (riportata dalle cartelle del repository indicate, o a memoria se detto).

## 0. Esito in parole semplici

1. **Nel modello gerarchico la contrazione c'è, ha una ragione semplice ed è quantificata.** Ogni passo di rinormalizzazione fa due cose: eleva al quadrato il peso di plaquette (rende la distribuzione più stretta) e ne fa la convoluzione di quattro copie (la allarga). Vicino al debole accoppiamento questo è, in buona approssimazione, un "teorema del limite centrale" ripetuto: la forma della distribuzione si avvicina a una gaussiana. L'unica cosa che *non* si dimentica è la larghezza (l'accoppiamento): è il modo rilevante, e la linea di fisica costante serve proprio a fissarlo. Tutto il resto (le deviazioni di forma) si riduce di un fattore **1/8 per livello**. **[D]** per la versione linearizzata attorno al punto fisso gaussiano, con costante esplicita (Teorema A, §1.2).
2. **Il mistero dell'1/4 e del 16 è risolto.** L'euristica dei cumulanti (1/8) era giusta. L'1/4 osservato nella differenza dei coefficienti c₁ è lo stesso 1/8 visto in una coordinata non riscalata (la larghezza raddoppia a ogni livello: 8/2 = 4). Il 16 di ΔF_j è 8 × 2: 8 dalla contrazione, 2 perché la deviazione iniziale dell'azione di Wilson dalla traiettoria rinormalizzata è proporzionale a 1/β e β raddoppia. **[N]** confermato in modo netto: un'azione "migliorata" che cancella il termine quartico di Wilson passa da 16 a 32, e l'ampiezza del termine 16^−j è proporzionale al coefficiente quartico entro lo 0,1% (§1.4).
3. **Il passaggio al 3D si può formulare con precisione, ma resta un programma per esperti.** La lezione strutturale del modello è: *non confrontare mai le azioni sul reticolo fine* (lì l'errore cresce col volume, la lacuna di Tomboulis), ma propagare il confronto fino alla scala finale, dove le celle sono in numero fisso. La differenza fra settore twistato e banale **non è un modo localizzato vicino al twist**: il foglio del twist si sposta con un cambio di variabili; la differenza è globale (olonomie e polimeri che avvolgono il toro), soppressa in modo esponenziale alle scale fini, e non deve contrarsi. Ciò che deve contrarsi è la differenza fra le due catene di azioni efficaci (passo j e passo j+1). **[C]**
4. **Verdetto.** Il programma evita la forma specifica della lacuna di Tomboulis (niente disuguaglianze di decimazione, niente confronto estensivo), ma sposta la difficoltà in tre punti aperti: una versione di Bałaban compatibile coi twist, una stima di *convergenza* (non solo stabilità) delle azioni efficaci a scala finale fissata, e la finestra di accoppiamento intermedio fra il regime controllato da Bałaban e il lato grosso certificato. Il terzo punto non ha strumenti noti. Credibile come programma, non come lemma a portata di mano (§4).

## 1. Modello gerarchico: la contrazione

### 1.1 Coordinate e norma
Modello e notazione come in `hierarchical-toy/` (MK, b = 2, d = 3; f = Σ(n+1)c_nχ_n, c₀ = 1; passo c̃ = coeff. normalizzati di f², c′ = c̃⁴).
- **Coordinate:** L_n = −log c_n (n ≥ 1), k = n+1, Casimir C_n = n(n+2)/4 = (k²−1)/4. Il passo è *lineare* nella convoluzione (L′ = 4L̃); la non linearità è tutta nel quadrato.
- **Scala:** vicino al debole accoppiamento c_n ≈ e^{−tC_n}, t ≈ 2/β (nucleo del calore). Variabile **standardizzata** u = k/√β_eff (larghezza gaussiana = 1).
- **Norma:** per una deviazione δL scritta come ψ(u), ‖ψ‖ = sup_u |ψ(u)|/(1+u²)², con ψ(0) = 0 (normalizzazione c₀ = 1). Il peso (1+u²)² cresce più di u²: è ciò che mette nella parte contraente anche le deviazioni non polinomiali (code alla Cauchy, e^{−ε|k|}); con un peso (1+u²)^m, m ≤ 1, la stima della coda sotto fallisce (raggio 2^{3−3m} ≥ 1).

### 1.2 Teorema A (linearizzazione attorno al punto fisso gaussiano) [D]
**Modello piatto.** Per t → 0 il gruppo SU(2) vicino all'identità diventa R³ e una funzione di classe diventa una funzione radiale: f(ψ)·sinψ = Σ_k k c_{k−1} sin kψ corrisponde a r·F(r) = (2π²)⁻¹∫k F̂(k) sin(kr) dk. Il quadrato è una convoluzione in k, la quarta potenza agisce su L. Linearizzando L ↦ L′ attorno alla gaussiana L = s k² (ĉ*ĉ di gaussiane: q | k ~ N(k/2, 1/(4s))) e riscalando u′ = √2 u si ottiene esattamente
  **Tψ(u) = 8 [E ψ(a u + η) − E ψ(η)],  a = 2^{−3/2},  η ~ N(0, ½ I₃),  u ∈ R³.**
**Enunciato.** Su X = {ψ radiale continua, ψ(0) = 0, ‖ψ‖ < ∞}:
(i) T|u|² = |u|² (autovalore 1: il modo dell'accoppiamento, marginale in unità standardizzate, = autovalore 2 in unità non riscalate);
(ii) il funzionale ℓ(ψ) = (Δ G_{4/7}ψ)(0)/6 (G_v = media gaussiana di varianza v per componente) soddisfa ℓ∘T = ℓ, ℓ(|u|²) = 1;
(iii) per ogni ψ ∈ ker ℓ e k ≥ 1: **‖T^kψ‖ ≤ K·8^{−k}‖ψ‖ con K ≤ 65,43** (costante calcolata in aritmetica razionale esatta, radici arrotondate per eccesso: `theorem_A_constant.py`, `out/theorem_A_constant.txt`).
(iv) Gli autovalori sui polinomi radiali di grado 2p sono 8^{1−p} = 1, 1/8, 1/64, …; l'autofunzione 1/8 è ψ₄ = |u|⁴ − (40/7)|u|². Quindi ρ = 1/8 è ottimale.
**Dimostrazione (completa nei passaggi).** Per induzione T^kψ(u) = 8^k[h_k(a^k u) − h_k(0)], h_k = G_{v_k}ψ, v_k = (4/7)(1 − 8^{−k}) ∈ [½, 4/7] (si usa G_{a²v}·G_w = G_{a²v+w}). ℓ∘T = ℓ perché G_{4/7}(ψ(a·)) = (G_{4/7·a²}ψ)(a·) e 4/7·1/8 + 1/2 = 4/7. *Zona vicina* |a^k u| ≤ 1: h_k è radiale e liscia, h_k(x) − h_k(0) = c₂(v_k)|x|² + R, |R| ≤ |x|⁴M₄/24; c₂(v) = Δ G_vψ(0)/6 soddisfa ∂_v c₂ = Δ²G_vψ(0)/12 e c₂(4/7) = ℓ(ψ) = 0, quindi |c₂(v_k)| ≤ (4/7)8^{−k}M_Δ/12; poiché 8^k a^{2k} = 1 e 8^k a^{4k} = 8^{−k}, il contributo pesato è ≤ 8^{−k}(M_Δ/84 + M₄/24). M₄ e M_Δ si maggiorano integrando per parti contro la gaussiana (He₄ e |z|⁴ − 10|z|² + 15) e con Cauchy–Schwarz: M₄ ≤ 1385,95‖ψ‖, M_Δ ≤ 644,54‖ψ‖. *Zona lontana* |a^k u| > 1: |h_k| ≤ ‖ψ‖E(1+|x+η_k|²)² ≤ ‖ψ‖|x|⁴E(3+2v|Z|²)², quindi |T^kψ(u)| ≤ 8^k a^{4k}|u|⁴(10 + 42v + 75v²)‖ψ‖ ≤ 58,49·8^{−k}(1+u²)²‖ψ‖. Il massimo dei due dà K. ∎ (iv): T|u|⁴ = |u|⁴/8 + 5|u|² (momenti gaussiani), da cui ψ₄.
**Che cosa NON dice.** È la linearizzazione del modello *piatto*. Il passo SU(2) differisce dal piatto per (a) la curvatura: identità esatta [D] del nucleo del calore, per somma di Poisson, f_t² = f_{t/2}·(ψ/sinψ) a meno di termini e^{−π²/t}; log(ψ/sinψ) = ψ²/6 + ψ⁴/180 + …, cioè uno spostamento dell'accoppiamento (β ↦ β/2 − 1/12 per passo) più una sorgente irrilevante di taglia standardizzata O(t²); (b) la non linearità. La stima ‖DR_t − T‖ = O(t + distanza dalla traiettoria) (ipotesi H1 sotto) **non è dimostrata** [S], solo verificata numericamente (§1.3).

### 1.3 Il passo vero SU(2): spettro del Jacobiano [N]
`jacobian_spectrum.py`: Jacobiano esatto ∂L′_n/∂L_m (fusione Clebsch–Gordan a termini positivi, precisione relativa piena; coincide con `hier.step` a 1,2·10⁻¹⁴). In coordinate non riscalate la previsione del Teorema A è 2^{3−2p} = 2, 1/2, 1/8, 1/32, 1/128.

| β | Wilson | Villain |
|---|---|---|
| 12,5 | 2,121; 0,601; 0,180; 0,0568; 0,0187 | 2,055; 0,528; 0,136; 0,0349; 0,0090 |
| 100 | 2,015; 0,5125; 0,1316; 0,0341; 0,0089 | 2,0067; 0,5034; 0,1263; 0,0317; 0,0079 |
| 1600 | 2,00094; 0,50078; 0,12541; 0,03143; 0,00788 | 2,00042; 0,50021; 0,12508; 0,03128; 0,00782 |

Un solo autovalore > 1 (l'accoppiamento), tutti gli altri ≤ 1/2 + O(1/β) (correzioni ≈ 1,5/β per Wilson), **uniformemente lungo la traiettoria verso β → ∞**: lungo il flusso da β = 1600 per 7 passi gli spettri restano 2,0009…2,056; 0,5005…0,528 (`out/jacobian_spectrum.txt`). Nel forte accoppiamento le coordinate L non sono quelle giuste (L ↦ ≈ 4L: legge dell'area); lì servono i c_n stessi, e i passi sono in numero finito (ipotesi H2).

### 1.4 Perché 1/4 e perché 16 [N, con previsioni D]
**Trascinamento (`slaving.py`).** Wilson e Villain con la stessa σ; la differenza in L si scrive ds·C_n + da·C_n² + …. Misurato per livello: **ds ×1/4, da ×1/2, ds/s ×1/8, da/s² ×1/8** (4,00; 2,00; 8,00; 8,00 a β = 3200). Il rapporto (ds/s)/(da/s²) = −2,856 coincide con **−20/7 = −2,857** previsto dall'autofunzione ψ₄ del Teorema A (iv). Quindi: l'1/4 visto in c₁ è la componente sull'accoppiamento della *stessa* autofunzione 1/8 (c₁ ≈ e^{−3s/4} misura ds, e s raddoppia: 8/2 = 4). L'euristica dei cumulanti (1/8) era giusta; era la coordinata a ingannare.
**Il 16 = 8 × 2.** Il termine quartico di log f è βψ⁴/24 per Wilson: deviazione standardizzata dalla traiettoria rinormalizzata O(1/β_j) ∝ 2^{−j}; contrazione 8^{−j} sui ~j livelli fino alla scala fisica: ΔF_j ∝ 2^{−j}8^{−j} = 16^{−j}. Per Villain la sorgente è ψ⁴/180, O(1/β²): 4 × 8 = 32 (come osservato).
**Test decisivo (`improved_action.py`).** Famiglia f_λ = exp(β cosψ + λβ(1−cosψ)²): coefficiente quartico β(1/24 + λ/4), nullo a λ* = −1/6. Stessa taglia fisica (σ₀ = σ_W(4) = 0,057059), linea σ-appaiata propria di ogni famiglia, A = 1:
- λ = −1/6: rapporti ΔF_j/ΔF_{j+1} = 31,4; 30,8; 31,2; 31,6; 31,8 (m₀ = 1) → **32**; per gli altri λ → 16,0.
- Ampiezza A(λ) = lim 16^jΔF_j (Richardson su j = 4, 5): **A(λ)/(λ + 1/6) = 2,583–2,586·10⁻² (m₀ = 1) e 9,342–9,354·10⁻⁴ (m₀ = 2) per λ ∈ {−1/3, −1/4, −1/12, 0, 1/6}**: costante entro lo 0,12%. L'ampiezza del 16^{−j} è proporzionale al coefficiente dell'operatore irrilevante quartico, come previsto.

### 1.5 Dalla contrazione a |ΔF_j| ≤ Cρ^j: Lemma C [C, condizionale]
**Ipotesi.** (H1) [S, supportata da §1.3] Per t ≤ t*, il passo SU(2) in coordinate standardizzate R_t è C¹ su una palla di X attorno alla traiettoria rinormalizzata x*(t) e ‖DR_t(x) − T‖ ≤ C₁(t + ‖x − x*(t)‖). (H2) [N] I passi finiti dal punto t* alla chiusura (forte accoppiamento) danno una F lipschitziana (costante Λ) dello stato in t*.
**Enunciato.** Due traiettorie con la stessa σ (la linea di fisica), a distanza standardizzata η_j al primo livello comune, soddisfano |ΔF_j| ≤ C·η_j·8^{−j}, con C dipendente da K, C₁, t*, Λ ma non da j. Per azioni di tipo Wilson η_j ≤ C₂|1/24 + λ/4|·(2/β_j) + O(β_j^{−2}), quindi **|ΔF_j| ≤ C′·16^{−j}** (32^{−j} se il termine quartico è nullo).
**Schizzo.** Differenza d_k = x_k − x′_k; d_{k+1} = (T + E_k)d_k con ‖E_k‖ ≤ C₁(t_k + …). Si scompone d = α|u|² + s, s ∈ ker ℓ: s_{k+1} = Ts_k + ΠE_kd_k (Duhamel con ‖T^m|_{ker ℓ}‖ ≤ K8^{−m}), α_{k+1} = α_k + ℓ(E_kd_k). L'uguaglianza di σ fissa α alla fine del tratto debole in funzione di s (funzione implicita), e all'indietro α_k = O(t_k‖d_k‖). Poiché t_k cresce geometricamente fino a t*, Σ_k t_k ≤ 2t*: con t* piccolo il bootstrap chiude con ‖d_k‖ ≤ 2Kη8^{−k}. I passi forti finali sono H2. Non ho scritto ogni costante: è un argomento standard di varietà stabile non autonoma, condizionato a H1–H2.
**Linea di fisica (`perturbative_line.py`) [N].** σ-appaiata: rapporti 16,0. "Perturbativa" β_{j+1} = 2β_j + c₀ (c₀ = 0,14286 per Wilson): rapporti **4,0** (il residuo O(1/β_j) nello spostamento dà ΔF = O(β_j^{−2})), comunque sommabile. Ingenua β_j = 4·2^j: rapporti 2,0. Previsione analitica controllata: per Villain β_{j+1} − 2β_j → 1/6 (da β ↦ β/2 − 1/12), misurato 0,166711 → 0,166667. **Conseguenza per il 3D [S]:** per la sommabilità basta una linea di fisica fissata in perturbazione con errore o(1/β); per il tasso geometrico ottimale serve l'appaiamento esatto.

### 1.6 Che cosa resta aperto nel toy
H1 (stime di nucleo SU(2) contro piatto, fattibile), H2 (un certificato per i passi forti), e una versione certificata (intervalli) dei numeri di §1.3–1.5.

## 2. Dalla gerarchia al 3D [C]

### 2.1 Dizionario
| gerarchico | 3D (Bałaban/Dimock) |
|---|---|
| stato: una funzione di classe f (i c_n) | azione efficace alla scala k: parte di piccolo campo attorno al campo di fondo + attività di polimeri E_k(X) + regioni di grande campo |
| coordinate L, variabile standardizzata u | norma di polimeri ‖E‖_κ = sup_x Σ_{X∋x} sup_{piccolo campo}|E(X)|e^{κ|X|}, campi misurati in unità della fluttuazione g_k (= standardizzazione) |
| modo rilevante t (autovalore 2) | l'accoppiamento g² (dimensione 1 in 3D, autovalore 2 per b = 2); la costante di vuoto, che si cancella nei rapporti se è la stessa nei settori |
| contrazione 1/8 (quartico standardizzato) | operatori irrilevanti invarianti di gauge; conteggio di potenze al punto fisso gaussiano [S]: tr(DF)² ha autovalore 1/4, tr F³ 2^{−3/2}; nessun operatore di dimensione 5 |
| chiusura su A celle grosse | scala finale: n_f³ blocchi con g²a_f = γ (piccolo fissato), n_f ≈ g²ℓ/γ: dipende solo da ℓ |
| identità di decimazione esatta | blocking di Bałaban: integrazione esatta con vincolo di media (Z conservata) |

### 2.2 La riduzione alla scala finale (Lemma 0) [D]
Se il blocking è esatto e compatibile col twist (la classe di flusso [B] ∈ H²(T³, ℤ₂) passa al reticolo grosso), allora Z_z(fine, β_{j+1}) = Z_z(S_f^{(j+1)}) sullo stesso reticolo finale e
  |F_{z,j+1} − F_{z,j}| ≤ sup_U |S_f^{z,(j+1)}(U) − S_f^{z,(j)}(U) − c| + sup_U |S_f^{0,(j+1)}(U) − S_f^{0,(j)}(U) − c|
per ogni costante c *comune ai settori*. Dimostrazione: se |δ − c| ≤ m, Z(S + δ) ∈ Z(S)e^{−c}e^{±m}, e c si cancella nel rapporto. Il contenuto è nell'ordine dei fattori: l'errore si conta **sul reticolo finale, con n_f³ celle fisse**; la lacuna di Tomboulis nasce dal confronto sul reticolo fine (n³ celle), dove un errore ε per cella dà n³ε nel logaritmo.

### 2.3 Dove la decimazione inesatta produce errore, e di che ordine
- **Bond moving / MK (Tomboulis; `lemma-P-3d/` §5).** Solo disuguaglianze settore per settore (Lieb–Thirring): limiti superiore e inferiore di log Z_z separati da O(1) per cella grossa; nel rapporto Z_z/Z₀ l'errore è O(V) [K, via `tomboulis/`, `lemma-P-3d/`]. Inutilizzabile per ε_j; il programma lo abbandona.
- **Blocking esatto di Bałaban.** Nessun errore in Z. Gli errori stanno nel *confronto* fra le due catene: (i) polimeri locali, irrilevanti, di taglia per blocco O(g_k²) in unità standardizzate dopo aver assorbito lo spostamento dell'accoppiamento [S]; (ii) grandi campi, peso ≤ e^{−p(g_k)} con p → ∞ per g_k → 0 [K, Bałaban, via `lit-balaban-twist/`]; (iii) polimeri che avvolgono il toro, ≤ e^{−κ n_k} (n_k = blocchi per lato alla scala k); (iv) la costante di vuoto: la sua parte locale è identica nei settori (cambio di variabili), la differenza viene solo da (iii), di tipo n_k²e^{−κn_k}.
- **Livello gaussiano [D, `constrained-hessian/`].** Hessiano vincolato con gap uniforme [8√3 − 12, 12] ⊂ [1,856; 12] in entrambi i settori ⇒ κ > 0 uniforme e differenza fra settori del fattore di fluttuazione esponenzialmente piccola in L. È esattamente l'ingrediente gaussiano di (iii).

### 2.4 Il "modo" twistato: localizzato? si contrae?
**No, non è un modo localizzato vicino al twist, e non deve contrarsi.** [D] I segni B_p di un twist si spostano con un cambio di variabili (U_l ↦ −U_l su un insieme di link: B ↦ B·δλ): il foglio è una scelta di gauge, quindi le attività locali sono le stesse funzioni nei due settori. Nel toy questo è esatto: f′_z(U) = f′(−U), l'azione efficace è la stessa e il twist entra solo nella chiusura finale. In 3D [C] la differenza fra settori è globale: olonomie/toroni (che il vincolo di blocco lascia tutti nel campo grosso, `constrained-hessian/`) e polimeri avvolgenti, soppressi come e^{−κn_k} a ogni scala fine e di ordine 1 solo alle ultime scale, dove F_k si *calcola* (come la chiusura del toy). Ciò che deve contrarsi, nel toy come in 3D, è la **differenza fra le due catene di azioni efficaci** (cutoff j e j+1) propagata fino alla scala finale.

### 2.5 Linea di fisica e tasso atteso in 3D [S]
In 3D l'accoppiamento ha dimensione: β_{j+1} = 2β_j + c₀ + O(1/β_j), con c₀ calcolabile in perturbazione (nel toy: §1.5). Il toy mostra che una linea perturbativa con errore O(1/β) basta per la sommabilità. Con l'accoppiamento appaiato, il conteggio di potenze dà ε_j ~ 4^{−j} (correzioni O(a²) alla Symanzik, eventualmente con logaritmi), **non** il 16^{−j} del toy: il toy contrae più forte. Comunque sommabile.

## 3. Il primo lemma concreto
**Catena.** (P0) Lemma 0 [D]. (P1) Stabilità UV di Bałaban sul toro periodico [K, via `lit-balaban-twist/`]. (P2) Versione compatibile coi twist di P1 [C]. (P3) **Stima di Cauchy nel cutoff a scala finale fissata** [C]: ‖S_f^{z,(j+1)} − S_f^{z,(j)} − c_j‖ ≤ ε_j, Σε_j < ∞, c_j uguale nei settori a meno di ε_j. P0 + P3 ⇒ P_UV. P3 è *più forte* di P_UV (controlla tutte le osservabili a scala finale, non solo F_k); P_UV ne è la proiezione su un'osservabile.

**Lemma L1 (contrazione trasversa gaussiana, uniforme nei settori) [C — enunciato; atteso dimostrabile].**
*Ipotesi.* Toro L³, L pari; campi reali per componente di colore con carattere χ ∈ {0,1}³ (periodico/antiperiodico per direzione, come in `constrained-hessian/` §1, che copre settore banale, twistati e toroni abeliani); media di blocco di Bałaban linearizzata Q̃ con b = 2; azioni quadratiche S_H(a) = ½⟨da, (1 + H) da⟩ con H nucleo invariante per traslazioni e simmetrie reticolari, ‖H‖_κ = Σ_x |H(0,x)|e^{κ|x|} < ∞. Mappa RG 𝓡_χ: H ↦ H′ = azione dell'integrale gaussiano vincolato ∫δ(Q̃a − a′)e^{−S_H(a)}da, scritta in unità grosse con β ↦ β/2.
*Enunciato.* 𝓡_χ ha un punto fisso H_* (lo stesso per ogni χ a meno di e^{−cL}); la sua linearizzazione, sul complemento della direzione dell'accoppiamento (autovalore 1 in queste unità, come |u|² nel Teorema A), ha raggio spettrale ≤ ρ < 1 (atteso ρ = 1/4) nella norma ‖·‖_{κ′}, κ′ < κ, **uniformemente in L e χ**, con differenze fra caratteri O(e^{−cL}).
*Rapporto con P_UV.* **Strettamente più debole**: è la parte lineare e gaussiana di P3 (niente interazione non abeliana, niente grandi campi, niente finestra intermedia). È però necessario: se fallisse, il programma cadrebbe. È l'analogo 3D del Teorema A, e si attacca con l'analisi di Fourier e il gap uniforme già dimostrato in `constrained-hessian/` (prossimo calcolo naturale: autovalori di 𝓡_χ linearizzata in impulsi, confronto con 1/4).
Secondo lemma, anch'esso più debole di P_UV: **(L2) località del controtermine di vuoto** — la differenza fra settori della costante prodotta al passo k è ≤ C n_k²e^{−κn_k}‖E_k‖_κ (area, non volume) [C].

## 4. Verdetto onesto
1. **Nel toy [D/N]:** la contrazione è dimostrata al livello linearizzato con costanti esplicite (ρ = 1/8, K ≤ 65,43); la struttura completa (un modo rilevante compensato dalla linea di fisica, contrazione trasversa uniforme, |ΔF_j| ≤ C16^{−j}) è ridotta a due ipotesi tecniche (H1, H2) e confermata numericamente con previsioni quantitative non banali (−20/7, 32 a λ = −1/6, proporzionalità entro 0,12%).
2. **In 3D [C]:** il programma *non* ricade nella lacuna di Tomboulis nella sua forma originale, perché (a) usa un blocking esatto invece di disuguaglianze, (b) confronta a scala finale con un numero fisso di celle, (c) usa la località per rendere la costante di vuoto uguale nei settori a meno di termini d'area. Ma la difficoltà si sposta, non sparisce:
   - **P2** (Bałaban con twist): tecnico, plausibile, mai scritto [K: elenco dei passi in `lit-balaban-twist/`].
   - **P3** (convergenza delle azioni efficaci, non solo stabilità): è il vero contenuto analitico; Bałaban dà limiti uniformi, non la proprietà di Cauchy nel cutoff. Secondo `lit-balaban-twist/` [K, non riaperto], Sussman–Alpöge (*YM3_II*) annunciano, sotto un'ipotesi (Hess), un errore O(L^{−K/10}) sui log-rapporti fra cutoff consecutivi: se verificata, sarebbe proprio una stima di tipo P3/P_UV.
   - **La finestra intermedia:** il controllo di piccolo campo vale finché g²a_k ≤ γ piccolo; il lato grosso certificato è a n = 2, β ≈ 0,61–0,74 (g²a = 4/β ≈ 6). Fra le due scale non c'è parametro piccolo e nessuno strumento noto: è qui che riappare, in forma non perturbativa, il problema che Tomboulis cercava di aggirare. Numericamente (`coverage-map/`) è proprio la zona in cui F si stabilizza (n = 4–8).
3. **Che cosa servirebbe da un esperto (Bałaban, Dimock, Sussman–Alpöge):** (i) la versione twist-compatibile della media di blocco e della decomposizione piccolo/grande campo, con regioni avvolgenti; (ii) una stima di Cauchy nel cutoff per le azioni efficaci a scala finale fissata, uniforme nei settori, con la costante di vuoto comune; (iii) costanti esplicite (il margine su U è ≈ 0,015); (iv) un'idea per la finestra intermedia — forse un certificato al computer sull'azione efficace a scala finale invece che sull'azione di Wilson. Il passo L1 si può fare qui.

## 5. File e riproduzione
`./run_all.sh` (≈ 2 s). `common.py` (fusione esatta, Jacobiano, linea di fisica; importa in sola lettura `../hierarchical-toy/hier.py`), `theorem_A_constant.py`, `jacobian_spectrum.py`, `slaving.py`, `improved_action.py`, `perturbative_line.py`; output in `out/`. Valori ΔF sotto ~10⁻¹¹ sono rumore di arrotondamento.

---
<a id="english-version"></a>
# CP — From the contraction mechanism to a proof programme (English)

Agent: Claude, 11 Dec 2026. Written only in `contraction-programme/`; laptop, ≤ 3 threads, `nice -n 10`; no workstation, commits or installs. The whole suite runs in ~2 s (`./run_all.sh`). **Review status: not reviewed.**
Labels: **[D]** proved here (or in cited literature); **[C]** conditional/open (hypotheses stated each time); **[N]** floating-point (double) numerics, uncertified; **[S]** heuristic; **[K]** source *not reopened* here (as reported by the named repository folders, or from memory when said).

## 0. Outcome in plain words

1. **In the hierarchical model the contraction is real, has a simple reason and is quantified.** Each RG step squares the plaquette weight (narrowing the distribution) and convolves four copies (widening it). Near weak coupling this is essentially a repeated central limit theorem: the shape approaches a Gaussian. The only thing *not* forgotten is the width (the coupling): it is the relevant mode, and the constant-physics line exists precisely to fix it. Everything else (shape deviations) shrinks by **1/8 per level**. **[D]** for the version linearised around the Gaussian fixed point, with an explicit constant (Theorem A, §1.2).
2. **The 1/4 and 16 puzzle is solved.** The cumulant heuristic (1/8) was right. The 1/4 seen in the c₁ difference is the same 1/8 seen in an unrescaled coordinate (the width doubles each level: 8/2 = 4). The 16 in ΔF_j is 8 × 2: 8 from contraction, 2 because the Wilson action's initial deviation from the renormalised trajectory is proportional to 1/β and β doubles. **[N]** sharply confirmed: an "improved" action cancelling Wilson's quartic term goes from 16 to 32, and the amplitude of the 16^−j term is proportional to the quartic coefficient within 0.1% (§1.4).
3. **The passage to 3D can be stated precisely, but remains an expert programme.** The model's structural lesson: *never compare actions on the fine lattice* (there the error grows with volume — the Tomboulis gap); propagate the comparison down to the final scale, where the number of cells is fixed. The twisted–trivial difference **is not a mode localised near the twist**: the twist sheet moves under a change of variables; the difference is global (holonomies and polymers winding around the torus), exponentially suppressed at fine scales, and need not contract. What must contract is the difference between the two chains of effective actions (cutoff j and j+1). **[C]**
4. **Verdict.** The programme avoids the specific form of the Tomboulis gap (no decimation inequalities, no extensive comparison) but moves the difficulty to three open points: a twist-compatible version of Bałaban, a *convergence* (not just stability) estimate for effective actions at fixed final scale, and the intermediate-coupling window between Bałaban's regime and the certified coarse side. The third has no known tools. Credible as a programme, not as a lemma within reach (§4).

## 1. Hierarchical model: the contraction

### 1.1 Coordinates and norm
Model and notation as in `hierarchical-toy/` (MK, b = 2, d = 3; f = Σ(n+1)c_nχ_n, c₀ = 1; step c̃ = normalised coefficients of f², c′ = c̃⁴).
- **Coordinates:** L_n = −log c_n (n ≥ 1), k = n+1, Casimir C_n = n(n+2)/4 = (k²−1)/4. The step is *linear* in the convolution (L′ = 4L̃); all nonlinearity is in the square.
- **Scale:** near weak coupling c_n ≈ e^{−tC_n}, t ≈ 2/β (heat kernel). **Standardised** variable u = k/√β_eff (unit Gaussian width).
- **Norm:** for a deviation δL written as ψ(u), ‖ψ‖ = sup_u |ψ(u)|/(1+u²)², with ψ(0) = 0 (normalisation c₀ = 1). The weight (1+u²)² grows faster than u²: this puts non-polynomial deviations (Cauchy-like tails, e^{−ε|k|}) in the contracting part; with weight (1+u²)^m, m ≤ 1, the tail bound below fails (radius 2^{3−3m} ≥ 1).

### 1.2 Theorem A (linearisation at the Gaussian fixed point) [D]
**Flat model.** As t → 0, SU(2) near the identity becomes R³ and a class function becomes a radial function: f(ψ)·sinψ = Σ_k k c_{k−1} sin kψ corresponds to r·F(r) = (2π²)⁻¹∫k F̂(k) sin(kr) dk. Squaring is a convolution in k, the fourth power acts on L. Linearising L ↦ L′ at the Gaussian L = s k² (for ĉ*ĉ of Gaussians, q | k ~ N(k/2, 1/(4s))) and rescaling u′ = √2 u gives exactly
  **Tψ(u) = 8 [E ψ(a u + η) − E ψ(η)],  a = 2^{−3/2},  η ~ N(0, ½ I₃),  u ∈ R³.**
**Statement.** On X = {ψ radial continuous, ψ(0) = 0, ‖ψ‖ < ∞}:
(i) T|u|² = |u|² (eigenvalue 1: the coupling mode, marginal in standardised units, = eigenvalue 2 in unrescaled units);
(ii) the functional ℓ(ψ) = (Δ G_{4/7}ψ)(0)/6 (G_v = Gaussian average with variance v per component) satisfies ℓ∘T = ℓ, ℓ(|u|²) = 1;
(iii) for every ψ ∈ ker ℓ and k ≥ 1: **‖T^kψ‖ ≤ K·8^{−k}‖ψ‖ with K ≤ 65.43** (constant computed in exact rational arithmetic, square roots rounded up: `theorem_A_constant.py`, `out/theorem_A_constant.txt`).
(iv) Eigenvalues on radial polynomials of degree 2p are 8^{1−p} = 1, 1/8, 1/64, …; the 1/8 eigenfunction is ψ₄ = |u|⁴ − (40/7)|u|². Hence ρ = 1/8 is sharp.
**Proof (complete in its steps).** By induction T^kψ(u) = 8^k[h_k(a^k u) − h_k(0)], h_k = G_{v_k}ψ, v_k = (4/7)(1 − 8^{−k}) ∈ [½, 4/7] (using G_{a²v}·G_w = G_{a²v+w}). ℓ∘T = ℓ since G_{4/7}(ψ(a·)) = (G_{4/7·a²}ψ)(a·) and 4/7·1/8 + 1/2 = 4/7. *Near zone* |a^k u| ≤ 1: h_k is radial and smooth, h_k(x) − h_k(0) = c₂(v_k)|x|² + R, |R| ≤ |x|⁴M₄/24; c₂(v) = Δ G_vψ(0)/6 satisfies ∂_v c₂ = Δ²G_vψ(0)/12 and c₂(4/7) = ℓ(ψ) = 0, so |c₂(v_k)| ≤ (4/7)8^{−k}M_Δ/12; since 8^k a^{2k} = 1 and 8^k a^{4k} = 8^{−k}, the weighted contribution is ≤ 8^{−k}(M_Δ/84 + M₄/24). M₄, M_Δ are bounded by Gaussian integration by parts (He₄ and |z|⁴ − 10|z|² + 15) and Cauchy–Schwarz: M₄ ≤ 1385.95‖ψ‖, M_Δ ≤ 644.54‖ψ‖. *Far zone* |a^k u| > 1: |h_k| ≤ ‖ψ‖E(1+|x+η_k|²)² ≤ ‖ψ‖|x|⁴E(3+2v|Z|²)², so |T^kψ(u)| ≤ 8^k a^{4k}|u|⁴(10 + 42v + 75v²)‖ψ‖ ≤ 58.49·8^{−k}(1+u²)²‖ψ‖. The larger of the two is K. ∎ (iv): T|u|⁴ = |u|⁴/8 + 5|u|² (Gaussian moments), whence ψ₄.
**What it does NOT say.** It is the linearisation of the *flat* model. The SU(2) step differs from the flat one by (a) curvature: exact heat-kernel identity [D], by Poisson summation, f_t² = f_{t/2}·(ψ/sinψ) up to e^{−π²/t} terms; log(ψ/sinψ) = ψ²/6 + ψ⁴/180 + …, i.e. a coupling shift (β ↦ β/2 − 1/12 per step) plus an irrelevant source of standardised size O(t²); (b) nonlinearity. The bound ‖DR_t − T‖ = O(t + distance from the trajectory) (hypothesis H1 below) is **not proved** [S], only checked numerically (§1.3).

### 1.3 The true SU(2) step: Jacobian spectrum [N]
`jacobian_spectrum.py`: exact Jacobian ∂L′_n/∂L_m (positive-term Clebsch–Gordan fusion, full relative precision; agrees with `hier.step` to 1.2·10⁻¹⁴). In unrescaled coordinates Theorem A predicts 2^{3−2p} = 2, 1/2, 1/8, 1/32, 1/128.

| β | Wilson | Villain |
|---|---|---|
| 12.5 | 2.121; 0.601; 0.180; 0.0568; 0.0187 | 2.055; 0.528; 0.136; 0.0349; 0.0090 |
| 100 | 2.015; 0.5125; 0.1316; 0.0341; 0.0089 | 2.0067; 0.5034; 0.1263; 0.0317; 0.0079 |
| 1600 | 2.00094; 0.50078; 0.12541; 0.03143; 0.00788 | 2.00042; 0.50021; 0.12508; 0.03128; 0.00782 |

A single eigenvalue > 1 (the coupling), all others ≤ 1/2 + O(1/β) (corrections ≈ 1.5/β for Wilson), **uniformly along the trajectory towards β → ∞**: along the flow from β = 1600 for 7 steps the spectra stay 2.0009…2.056; 0.5005…0.528 (`out/jacobian_spectrum.txt`). At strong coupling the L coordinates are not the right ones (L ↦ ≈ 4L: area law); there one uses the c_n themselves, and the steps are finitely many (hypothesis H2).

### 1.4 Why 1/4 and why 16 [N, with D predictions]
**Slaving (`slaving.py`).** Wilson and Villain at equal σ; the difference in L is written ds·C_n + da·C_n² + …. Measured per level: **ds ×1/4, da ×1/2, ds/s ×1/8, da/s² ×1/8** (4.00; 2.00; 8.00; 8.00 at β = 3200). The ratio (ds/s)/(da/s²) = −2.856 matches **−20/7 = −2.857** predicted by the eigenfunction ψ₄ of Theorem A (iv). So the 1/4 seen in c₁ is the coupling component of the *same* 1/8 eigenfunction (c₁ ≈ e^{−3s/4} measures ds, and s doubles: 8/2 = 4). The cumulant heuristic (1/8) was right; the coordinate was misleading.
**16 = 8 × 2.** The quartic term of log f is βψ⁴/24 for Wilson: standardised deviation from the renormalised trajectory O(1/β_j) ∝ 2^{−j}; contraction 8^{−j} over the ~j levels down to the physical scale: ΔF_j ∝ 2^{−j}8^{−j} = 16^{−j}. For Villain the source is ψ⁴/180, O(1/β²): 4 × 8 = 32 (as observed).
**Decisive test (`improved_action.py`).** Family f_λ = exp(β cosψ + λβ(1−cosψ)²): quartic coefficient β(1/24 + λ/4), zero at λ* = −1/6. Same physical size (σ₀ = σ_W(4) = 0.057059), each family on its own σ-matched line, A = 1:
- λ = −1/6: ratios ΔF_j/ΔF_{j+1} = 31.4; 30.8; 31.2; 31.6; 31.8 (m₀ = 1) → **32**; for the other λ → 16.0.
- Amplitude A(λ) = lim 16^jΔF_j (Richardson on j = 4, 5): **A(λ)/(λ + 1/6) = 2.583–2.586·10⁻² (m₀ = 1) and 9.342–9.354·10⁻⁴ (m₀ = 2) for λ ∈ {−1/3, −1/4, −1/12, 0, 1/6}**: constant within 0.12%. The 16^{−j} amplitude is proportional to the coefficient of the irrelevant quartic operator, as predicted.

### 1.5 From contraction to |ΔF_j| ≤ Cρ^j: Lemma C [C, conditional]
**Hypotheses.** (H1) [S, supported by §1.3] For t ≤ t*, the SU(2) step in standardised coordinates R_t is C¹ on a ball of X around the renormalised trajectory x*(t) and ‖DR_t(x) − T‖ ≤ C₁(t + ‖x − x*(t)‖). (H2) [N] The finitely many steps from t* to the closure (strong coupling) give an F that is Lipschitz (constant Λ) in the state at t*.
**Statement.** Two trajectories with equal σ (the physics line), at standardised distance η_j at the first common level, satisfy |ΔF_j| ≤ C·η_j·8^{−j}, with C depending on K, C₁, t*, Λ but not on j. For Wilson-type actions η_j ≤ C₂|1/24 + λ/4|·(2/β_j) + O(β_j^{−2}), hence **|ΔF_j| ≤ C′·16^{−j}** (32^{−j} if the quartic term vanishes).
**Sketch.** Difference d_k = x_k − x′_k; d_{k+1} = (T + E_k)d_k with ‖E_k‖ ≤ C₁(t_k + …). Split d = α|u|² + s, s ∈ ker ℓ: s_{k+1} = Ts_k + ΠE_kd_k (Duhamel with ‖T^m|_{ker ℓ}‖ ≤ K8^{−m}), α_{k+1} = α_k + ℓ(E_kd_k). Equality of σ fixes α at the end of the weak stretch as a function of s (implicit function), and backwards α_k = O(t_k‖d_k‖). Since t_k grows geometrically up to t*, Σ_k t_k ≤ 2t*: with t* small the bootstrap closes with ‖d_k‖ ≤ 2Kη8^{−k}. The final strong steps are H2. I have not written every constant: it is a standard non-autonomous stable-manifold argument, conditional on H1–H2.
**Physics line (`perturbative_line.py`) [N].** σ-matched: ratios 16.0. "Perturbative" β_{j+1} = 2β_j + c₀ (c₀ = 0.14286 for Wilson): ratios **4.0** (the O(1/β_j) residual in the shift gives ΔF = O(β_j^{−2})), still summable. Naive β_j = 4·2^j: ratios 2.0. Analytic prediction checked: for Villain β_{j+1} − 2β_j → 1/6 (from β ↦ β/2 − 1/12), measured 0.166711 → 0.166667. **Consequence for 3D [S]:** for summability a perturbatively fixed physics line with error o(1/β) suffices; the optimal geometric rate needs exact matching.

### 1.6 What remains open in the toy
H1 (SU(2)-versus-flat kernel bounds, feasible), H2 (a certificate for the strong steps), and an interval-certified version of the numbers in §1.3–1.5.

## 2. From the hierarchy to 3D [C]

### 2.1 Dictionary
| hierarchical | 3D (Bałaban/Dimock) |
|---|---|
| state: one class function f (the c_n) | effective action at scale k: small-field part around the background field + polymer activities E_k(X) + large-field regions |
| L coordinates, standardised variable u | polymer norm ‖E‖_κ = sup_x Σ_{X∋x} sup_{small field}|E(X)|e^{κ|X|}, fields measured in units of the fluctuation g_k (= standardisation) |
| relevant mode t (eigenvalue 2) | the coupling g² (dimension 1 in 3D, eigenvalue 2 for b = 2); the vacuum constant, which cancels in ratios if it is the same in all sectors |
| contraction 1/8 (standardised quartic) | gauge-invariant irrelevant operators; power counting at the Gaussian fixed point [S]: tr(DF)² has eigenvalue 1/4, tr F³ 2^{−3/2}; no dimension-5 operator |
| closure on A coarse cells | final scale: n_f³ blocks with g²a_f = γ (small, fixed), n_f ≈ g²ℓ/γ: depends on ℓ only |
| exact decimation identity | Bałaban blocking: exact integration with an averaging constraint (Z preserved) |

### 2.2 Reduction to the final scale (Lemma 0) [D]
If the blocking is exact and twist-compatible (the flux class [B] ∈ H²(T³, ℤ₂) passes to the coarse lattice), then Z_z(fine, β_{j+1}) = Z_z(S_f^{(j+1)}) on the same final lattice and
  |F_{z,j+1} − F_{z,j}| ≤ sup_U |S_f^{z,(j+1)}(U) − S_f^{z,(j)}(U) − c| + sup_U |S_f^{0,(j+1)}(U) − S_f^{0,(j)}(U) − c|
for every constant c *common to the sectors*. Proof: if |δ − c| ≤ m, Z(S + δ) ∈ Z(S)e^{−c}e^{±m}, and c cancels in the ratio. The content is in the order of factors: the error is counted **on the final lattice, with a fixed number n_f³ of cells**; the Tomboulis gap arises from comparing on the fine lattice (n³ cells), where an error ε per cell gives n³ε in the logarithm.

### 2.3 Where inexact decimation produces an error, and of what order
- **Bond moving / MK (Tomboulis; `lemma-P-3d/` §5).** Only sector-wise inequalities (Lieb–Thirring): upper and lower bounds on log Z_z separated by O(1) per coarse cell; in the ratio Z_z/Z₀ the error is O(V) [K, via `tomboulis/`, `lemma-P-3d/`]. Unusable for ε_j; the programme drops it.
- **Exact Bałaban blocking.** No error in Z. The errors sit in the *comparison* of the two chains: (i) local irrelevant polymers, of size O(g_k²) per block in standardised units after absorbing the coupling shift [S]; (ii) large fields, weight ≤ e^{−p(g_k)} with p → ∞ as g_k → 0 [K, Bałaban, via `lit-balaban-twist/`]; (iii) polymers winding around the torus, ≤ e^{−κ n_k} (n_k = blocks per side at scale k); (iv) the vacuum constant: its local part is identical in the sectors (change of variables), the difference comes only from (iii), of type n_k²e^{−κn_k}.
- **Gaussian level [D, `constrained-hessian/`].** Constrained Hessian with uniform gap [8√3 − 12, 12] ⊂ [1.856, 12] in both sectors ⇒ uniform κ > 0 and an exponentially small (in L) sector difference of the fluctuation factor. This is exactly the Gaussian ingredient of (iii).

### 2.4 The twisted "mode": localised? does it contract?
**No, it is not a mode localised near the twist, and it need not contract.** [D] The signs B_p of a twist move under a change of variables (U_l ↦ −U_l on a set of links: B ↦ B·δλ): the sheet is a gauge choice, so local activities are the same functions in both sectors. In the toy this is exact: f′_z(U) = f′(−U), the effective action is the same and the twist enters only the final closure. In 3D [C] the sector difference is global: holonomies/torons (which the block constraint leaves entirely in the coarse field, `constrained-hessian/`) and winding polymers, suppressed as e^{−κn_k} at every fine scale and of order one only at the last scales, where F_k is *computed* (like the toy's closure). What must contract, in the toy as in 3D, is the **difference between the two chains of effective actions** (cutoffs j and j+1) propagated to the final scale.

### 2.5 Physics line and expected rate in 3D [S]
In 3D the coupling is dimensionful: β_{j+1} = 2β_j + c₀ + O(1/β_j), with c₀ perturbatively computable (toy: §1.5). The toy shows that a perturbative line with O(1/β) error suffices for summability. With the coupling matched, power counting gives ε_j ~ 4^{−j} (Symanzik-type O(a²) corrections, possibly with logarithms), **not** the toy's 16^{−j}: the toy contracts more strongly. Still summable.

## 3. The first concrete lemma
**Chain.** (P0) Lemma 0 [D]. (P1) Bałaban's UV stability on the periodic torus [K, via `lit-balaban-twist/`]. (P2) Twist-compatible version of P1 [C]. (P3) **Cauchy estimate in the cutoff at fixed final scale** [C]: ‖S_f^{z,(j+1)} − S_f^{z,(j)} − c_j‖ ≤ ε_j, Σε_j < ∞, c_j equal in all sectors up to ε_j. P0 + P3 ⇒ P_UV. P3 is *stronger* than P_UV (it controls all observables at the final scale, not only F_k); P_UV is its projection on one observable.

**Lemma L1 (Gaussian transverse contraction, uniform in the sectors) [C — statement; expected provable].**
*Hypotheses.* Torus L³, L even; real fields per colour component with character χ ∈ {0,1}³ (periodic/antiperiodic per direction, as in `constrained-hessian/` §1, which covers the trivial sector, the twisted ones and abelian torons); linearised Bałaban block average Q̃ with b = 2; quadratic actions S_H(a) = ½⟨da, (1 + H) da⟩ with H a translation- and lattice-symmetry-invariant kernel, ‖H‖_κ = Σ_x |H(0,x)|e^{κ|x|} < ∞. RG map 𝓡_χ: H ↦ H′ = action of the constrained Gaussian integral ∫δ(Q̃a − a′)e^{−S_H(a)}da, written in coarse units with β ↦ β/2.
*Statement.* 𝓡_χ has a fixed point H_* (the same for every χ up to e^{−cL}); its linearisation, on the complement of the coupling direction (eigenvalue 1 in these units, like |u|² in Theorem A), has spectral radius ≤ ρ < 1 (expected ρ = 1/4) in the norm ‖·‖_{κ′}, κ′ < κ, **uniformly in L and χ**, with differences between characters O(e^{−cL}).
*Relation to P_UV.* **Strictly weaker**: it is the linear Gaussian part of P3 (no non-abelian interaction, no large fields, no intermediate window). It is however necessary: if it failed, the programme would collapse. It is the 3D analogue of Theorem A, and it can be attacked with Fourier analysis and the uniform gap already proved in `constrained-hessian/` (natural next computation: eigenvalues of the linearised 𝓡_χ in momentum space, compared with 1/4).
A second lemma, also weaker than P_UV: **(L2) locality of the vacuum counterterm** — the sector difference of the constant produced at step k is ≤ C n_k²e^{−κn_k}‖E_k‖_κ (area, not volume) [C].

## 4. Honest verdict
1. **In the toy [D/N]:** the contraction is proved at the linearised level with explicit constants (ρ = 1/8, K ≤ 65.43); the full structure (one relevant mode compensated by the physics line, uniform transverse contraction, |ΔF_j| ≤ C16^{−j}) is reduced to two technical hypotheses (H1, H2) and confirmed numerically with non-trivial quantitative predictions (−20/7, 32 at λ = −1/6, proportionality within 0.12%).
2. **In 3D [C]:** the programme does *not* fall into the Tomboulis gap in its original form, because (a) it uses exact blocking instead of inequalities, (b) it compares at the final scale with a fixed number of cells, (c) it uses locality to make the vacuum constant equal in all sectors up to area terms. But the difficulty moves rather than disappears:
   - **P2** (Bałaban with twists): technical, plausible, never written [K: list of steps in `lit-balaban-twist/`].
   - **P3** (convergence of effective actions, not just stability): the real analytic content; Bałaban gives uniform bounds, not the Cauchy property in the cutoff. According to `lit-balaban-twist/` [K, not reopened], Sussman–Alpöge (*YM3_II*) announce, under a hypothesis (Hess), an O(L^{−K/10}) error on log-ratios between consecutive cutoffs: if verified, that would be exactly a P3/P_UV-type estimate.
   - **The intermediate window:** small-field control holds while g²a_k ≤ γ small; the certified coarse side is at n = 2, β ≈ 0.61–0.74 (g²a = 4/β ≈ 6). Between the two there is no small parameter and no known tool: this is where the problem Tomboulis tried to bypass reappears, in non-perturbative form. Numerically (`coverage-map/`) it is exactly the region where F stabilises (n = 4–8).
3. **What an expert (Bałaban, Dimock, Sussman–Alpöge) would need to supply:** (i) the twist-compatible block average and small/large-field decomposition, with winding regions; (ii) a Cauchy estimate in the cutoff for effective actions at fixed final scale, uniform in the sectors, with a common vacuum constant; (iii) explicit constants (the margin on U is ≈ 0.015); (iv) an idea for the intermediate window — perhaps a computer certificate on the final-scale effective action rather than on the Wilson action. Step L1 can be done here.

## 5. Files and reproduction
`./run_all.sh` (≈ 2 s). `common.py` (exact fusion, Jacobian, physics line; imports `../hierarchical-toy/hier.py` read-only), `theorem_A_constant.py`, `jacobian_spectrum.py`, `slaving.py`, `improved_action.py`, `perturbative_line.py`; outputs in `out/`. ΔF values below ~10⁻¹¹ are rounding noise.
