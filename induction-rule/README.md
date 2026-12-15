# induction-rule — La regola d'induzione più debole che basta per il seme su una semiretta

*English version below: [English version](#english-version)*

14 dicembre 2026 · Agente Claude (Fable 5.2) · **Non rivisto** (né da un referee di altro modello né da un umano). **Nessun certificato nuovo.** Nessun commit, nessun file fuori da questa cartella, nessuna workstation. Calcolo locale: uno script, 1 thread, meno di un minuto.

Etichette: **[D]** dimostrato (prova scritta qui o nel luogo indicato); **[N]** numerico (binary64, senza arrotondamento diretto: non è una prova); **[S]** stima o scenario; **[C]** congettura / aperto; **[K]** letto in una fonte («via X» = letto nelle note del filone X, non riaperto).

**Letto da me:** `AGENTS.md`, `CLAUDE.md`, le due skill; `uv-perturbative/README.md` (parte italiana); `lean-pilot/README.md` §11–§12; `sign-of-L/README.md` §0–§1, §3, §4 e `out_gas_model.txt` §3; `continuum-hplus/README.md` §1–§3; `monotonicity-M/README.md` §0; `seed-v2-analysis/` (README e `out_final.txt`); `continuum-toy/` (§1, script, output); `middle-gap-map/gapmap.txt` (comparso durante il lavoro; non modificato). Del manoscritto di Sussman–Alpöge (SA), `sa-3d/src/YM3_II.tex`: r. 18041–18046 (Teor. C-366-5), r. 26233–26257 (Teor. C-361-5 e C-361-6(1)–(3)), r. 26290–26298 ((M4)(ii)), r. 26743–26752 (Prop. C-361-13), r. 27110. I dati n = 8 non erano disponibili.

## 0. Esito in breve

1. **La regola più debole [D].** Non serve «Σ ε_j piccola». Passando per il nodo intermedio (2n, β), dove il raddoppio a β fisso è già dimostrato (Lean `step_005`: e ≤ 0,05 ⇒ e(2n; β) ≤ 0,0271906), basta una **trappola a soglia costante**:

   > **(R_G)** per t = n/β in una finestra I e β nella banda di mezzo: **e(2n; 2β) − e(2n; β) ≤ 0,0228**.

   Il membro sinistro è un integrale a reticolo fisso, 24(2n)³∫_β^{2β}(P_scatola − P_cubo) db: è la grandezza che l'integrazione termodinamica già misura. La perdita è **per passo, non sommata**: ogni raddoppio a β fisso la riassorbe. In forma equivalente, senza passi: l'**inviluppo unilaterale** (R1) sup_n e(n; n/t) ≤ c sulla banda.
2. **(B_K) non serve più [D, Lemma 1].** Se la regola vale su una **finestra** di t (rapporto t_b/t_a ≥ (n₀+1)/n₀, con semi a n₀, …, 2n₀ − 1 su una fascia di β), ogni β ≥ β₁ ha un reticolo n con e(n; β) ≤ 0,05 e t_a ≤ n/β ≤ t_b. Ne segue il gap m/g² > 0,70/(16 t_b) senza (B_K) né (M_δ). Il prezzo è l'uniformità in t e un seme su una fascia di β, non su punti.
3. **Collocazione.** (R1) è strettamente più debole di (H⁺): il controesempio positivo per riflessione di `continuum-hplus/` §3 viola (H⁺) ma soddisfa (R1) [D]. È logicamente indipendente da (B_K) e (M_δ), che lavorano a reticolo fisso verso β **decrescenti**; la regola è una stima a reticolo fisso verso β **crescenti**. Non è però al riparo dai no-go: vedi il punto 4.
4. **No-go di riparametrizzazione [D, Prop. 3].** La famiglia «Wilson al coupling φ(β)», con φ = identità fuori dalla banda di mezzo, soddisfa **tutte** le proprietà a β fisso (positività per riflessione, scacchiera, norme di traccia, disuguaglianze fra settori di twist, raddoppio), si può rendere convessa in β, ha gli stessi semi e lo stesso controllo asintotico; ma viola il seme nella banda. Quindi nessuno degli strumenti della lista (twist, convessità) può dimostrare la regola. **La regola è esattamente un enunciato di fissazione della scala**: «nella banda, raddoppiare β dimezza il passo reticolare, a meno di un fattore limitato».
5. **Quanto deve essere precisa [N+S].** Con i margini n = 6 del piano v2 e la deriva attesa dal modello di `sign-of-L/`, la scala può sbagliare (nel verso pericoloso) di un fattore **1,12** a t = 1,62, **1,33** a t = 1,79, **1,49** a t = 1,95, **1,67** a t = 2,10 (valori per difetto). La scorta additiva è ×5, ×100, ×448, ×1437 (per difetto). A t ≳ 1,8 basta una regola **rozza**.
6. **Che cosa si sa sul resto non perturbativo a β intermedio: nulla di rigoroso [C].** Symanzik con resto: nessun teorema non perturbativo in 3D. Twist e convessità: esclusi dal punto 4. SA: il loro controllo parte da cubi con più di 10^{1,42·10¹¹} siti di lato e fattore di blocco L > 2,1·10¹⁹, e il loro teorema d'area resta **condizionale a una disuguaglianza di seme a ogni cutoff** (§3.3). La banda di mezzo è lunga circa 4,7·10¹¹ raddoppi.
7. **Modelli calcolabili: la regola vale [D in 2D; N altrove].** SU(2) 2D: provata con R esplicito, R·β ≤ 1,38 sui valori calcolati; forma a un loop con κ = ½ confermata (rapporto → 0,9998), resto ρ·β² limitato; sul raggio spostato la perdita è **negativa**. Gaussiano massivo e fotone del Villain: perdita negativa a ogni passo calcolato. Nessuno dei tre ha il problema della banda di mezzo, perché la scala è nota in forma chiusa.
8. **Verdetto.** La regola **non è** il teorema UV di SA e non ne segue: è il pezzo che SA lasciano come ipotesi. È dello **stesso tipo** (stabilità UV), in versione più debole per contenuto (un lato, una grandezza, una finestra di t, tolleranza 12–67 %) ma più forte per costanti (deve valere da β ≈ 5, non da β ≈ 10^{10¹¹}). Una via più corta con strumenti strutturali **non esiste** (punto 4). La sola riduzione reale trovata è: unilateralità, nessuna sommabilità, nessuna (B_K).

## 1. Impalcatura

- SU(2) di Wilson 3D, g² = 4/β. **e(n; β)** = 2 log Z(n×2n×2n) − log Z((2n)³), stessa β. Soglia c = 0,05. Taglia nominale t = n/β.
- **Seme a β** [D, Lean §12 `P3_of_e`, sotto le ipotesi dei modelli Lean]: e(n; β) ≤ 0,05 ⇒ δ((4n)³; β) ≤ 1/560. Poi Δ ≤ 8/560 < 0,031 e la riga `gapRow031` dà N·m > 0,70 con N = 4n.
- **Raddoppio a β fisso** [D, Lean `step_005`]: e(n; β) ≤ 0,05 ⇒ e(2n; β) ≤ 0,0271906.
- **Tre zone di β su un raggio t fisso:**
  - *semi*: β ≤ β₁, numeri finiti (oggi n ≤ 6, stanotte n = 8; β ≤ 5,4), [N] o certificati a singoli β;
  - *banda di mezzo*: β₁ < β < β₀;
  - *coda UV*: β ≥ β₀, dove SA dichiarano il controllo. [K] SA, Teor. C-361-5(7), r. 26250: il cubo del criterio ha «more than $10^{1.42\cdot10^{11}}$ sites a side», e i fattori di blocco ammessi sono L > 48·4096²·e²⁴ ≈ 2,13·10¹⁹. `middle-gap-map/gapmap.txt` §3 ricalcola log₁₀ β₀ > 1,42·10¹¹.
- Dalla banda di mezzo passano circa **4,7·10¹¹ raddoppi** [aritmetica, `out_rule_toys.txt` (E)].
- I nodi di SA hanno lato potenza di L **dispari**: nessun raggio 2^j·n₁ li tocca. La regola va quindi enunciata per **tutti** gli interi n della banda, non solo per i raddoppi.

## 2. La regola più debole

Sia y(n, t) := e(n; n/t). Banda: n₁ ≤ n ≤ n*, con n*/t = β₀. Sia c₁ il valore del seme, y(n₁, t) ≤ c₁, e η il margine della coda UV.

### 2.1 Quattro forme, dalla più forte alla più debole

| | enunciato sulla banda | commento |
|---|---|---|
| **(R3)** bilaterale | \|y(n′, t) − y(n, t)\| ≤ ε(n), Σ ε piccola | è (H) / (UV-θ) di `uv-perturbative/` §4; forma di SA C-361-5(5) |
| **(R2)** passo unilaterale | y(2n, t) ≤ y(n, t) + ε_j, ε_j ≥ 0, Σ_banda ε_j ≤ E | è (H⁺) ristretta alla banda e a e; Lean `one_cutoff` |
| **(R1)** inviluppo unilaterale | y(n, t) ≤ y(n₁, t) + E per ogni n della banda | perdita **netta**, non somma delle salite |
| **(R0)** trappola | y(n, t) ≤ c ⇒ y(2n, t) ≤ c | soglia costante, nessun bilancio |

[D] (R3) ⇒ (R2) ⇒ (R1) ⇒ (R0) se c₁ + E + η ≤ c. Le implicazioni inverse sono false: per (R1) ⇏ (R2) vedi §2.4.

### 2.2 Forma operativa: la trappola (R_G) [D]

Si scriva il passo come (n, β) → (2n, β) → (2n, 2β):

> e(2n; 2β) = e(2n; β) + G(2n, β),  **G(N, β) := e(N; 2β) − e(N; β) = 24N³ ∫_β^{2β} (P_{N×2N×2N} − P_{(2N)³})(b) db.**

L'identità ∂_β e = 24N³·ΔP è [D] («via» `uv-perturbative/` §2.2). Per `step_005`, e(n; β) ≤ 0,05 dà e(2n; β) ≤ 0,0271906. Quindi:

> **(R_G)** G(2n, β) ≤ 0,05 − 0,0271906 = **0,0228094** per i nodi della banda ⇒ (R0) con c = 0,05.

- **Nessuna sommabilità.** La perdita ammessa è 0,0228 a ogni passo, per tutti i 4,7·10¹¹ passi. La condizione «Σ ε_j piccola» nasce solo se si confronta (n, β) con (2n, 2β) senza passare per (2n, β).
- **Avvertenza onesta.** (R_G) non è «piccola»: G(2n, β) ≈ e_∞(t) − e_∞(2t) ≈ e_∞(t) [S]. La regola dice in sostanza e(2n; 2β) ≤ 0,0228 + (qualcosa in [0; 0,0272]): è la conclusione stessa, entro un fattore 2 sulla soglia. Il guadagno non è logico ma di **localizzazione**: l'incognita è un'unica grandezza a reticolo fisso, misurabile e in linea di principio certificabile nodo per nodo.
- (R_G) è lo **specchio di (B_K)**. (B_K) limita la crescita di δ quando β **cala** a reticolo fisso; (R_G) limita la crescita di e quando β **sale** di un'ottava a reticolo fisso.

### 2.3 Lemma 1: una finestra di t sostituisce (B_K) [D]

**Enunciato.** Siano n₀ ≥ 2, I = [t_a, t_b] con t_b/t_a ≥ (n₀+1)/n₀, e β₁ = n₀/t_b. Si supponga che per ogni n ∈ {2^j·m : j ≥ 0, n₀ ≤ m < 2n₀} e ogni t ∈ I valga e(n; n/t) ≤ 0,05. Allora per **ogni** β ≥ β₁ esiste n con t_a ≤ n/β ≤ t_b ed e(n; β) ≤ 0,05. Sotto le ipotesi dei modelli Lean §11–§12 segue δ((4n)³; β) ≤ 1/560 e **m/g² > 0,70/(16 t_b)** per ogni β ≥ β₁.

**Prova.** L'intervallo di β coperto da n è [n/t_b, n/t_a]. Al livello j gli intervalli di n = 2^j·m e n = 2^j·(m+1) si sovrappongono se m/t_a ≥ (m+1)/t_b, cioè t_b/t_a ≥ (m+1)/m; il caso peggiore è m = n₀. L'ultimo del livello j (m = 2n₀ − 1) si sovrappone al primo del livello j + 1 (n = 2^{j+1}·n₀) perché t_b/t_a ≥ 2n₀/(2n₀ − 1). L'unione è [n₀/t_b, ∞). Per il gap: N = 4n, Δ ≤ 8δ ≤ 1/70 < 0,031, `gapRow031` dà N·m > 0,70, e m/g² = βm/4 > 0,70·β/(16n) ≥ 0,70/(16 t_b). ∎

- Con un solo n₀ e i soli raddoppi serve t_b/t_a ≥ 2.
- **Prezzo:** la regola deve essere uniforme su I, e il seme deve valere su una **fascia** di β (un «ponte in β» come quello di `tail-t25/` per e(4) su [1,6; 1,80725]; quel rapporto, 1,13, basterebbe se fosse disponibile per n₀ = 8, …, 15, dove serve 9/8; per n₀ = 4 serve 5/4). I certificati a singoli β non bastano per questo lemma; con quelli resta la via CP′ (raggio singolo + (B_K)).
- Il lemma vale anche per raggi **spostati** β = n/t + κ (§3.1): basta applicarlo a β − κ.
- **Variante mediata [D, cenno].** Se la regola vale solo in media su I, ∫_I y(n, t) dμ(t) ≤ c/2, allora per ogni n c'è un t_n ∈ I con y ≤ c (Markov). I nodi buoni β_n = n/t_n distano al più un fattore (n+1)t_b/(n·t_a), e (B_K) colma i buchi con errore 3K·log di quel fattore. Una regola mediata basta quindi **solo insieme a (B_K)** e con una finestra stretta.

### 2.4 Confronto con (H⁺), (B_K), (M_δ) e con i no-go

| | che cosa dice | rapporto con la regola |
|---|---|---|
| **(H⁺)** (`continuum-hplus/`) | salite di D_L sommabili fino a j = ∞ | (R2) ne è la restrizione alla banda e a e. **(R1) è strettamente più debole** [D]: nel gaussiano di `continuum-hplus/` §3 le salite hanno somma infinita ma x_j → X uniformemente, quindi la perdita netta da J in poi è ≤ 2 sup_{j≥J}\|x_j − X\| → 0. Quel controesempio non tocca (R1). |
| **(B_K)** (`monotonicity-M/` §2) | −β∂_βδ(N³; β) ≤ 3K a N fisso | Indipendente [D, `sign-of-L/` §3.3]. Con il Lemma 1 **non serve**. Non può sostituire la regola: dà maggioranti verso β decrescenti. |
| **(M_δ)** | (B_K) con K = 0 | Come sopra. Il no-go di `monotonicity-M/` §3.1 (Ising) riguarda la monotonia a N fisso e non la regola. |
| **no-go nuovo** (Prop. 3, §3.2) | riparametrizzazione di β | Colpisce (R0)–(R3) tutte: nessuno strumento a β fisso, né la convessità, le dimostra. |

**In sintesi:** la regola è più debole di (H⁺) e non ha bisogno di (B_K) né di (M_δ), ma **non** è più debole del contenuto fisico «la scala è fissata correttamente nella banda». Ogni sua forma equivale, a meno di costanti, a sup_banda e ≤ c.

## 3. Strada B più errore controllabile

### 3.1 Scomposizione [S per la forma, D per l'algebra]

Con t_eff(n, β) = n/(β − κ₁), κ₁ = 0,6334 [K, Moore, via `uv-perturbative/`], si ponga ρ(n, β) := e(n; β) − e_∞(t_eff(n, β)). Allora

> e(2n; 2β) − e(n; β) = [e_∞(t_eff(2n, 2β)) − e_∞(t_eff(n, β))] + [ρ(2n, 2β) − ρ(n, β)].

- **Parte perturbativa** (prima parentesi): C(t)·g² + O(g⁴), C(t) = (κ₁/8)·t·|e_∞′(t)|, positiva; somma telescopica ≤ e_∞(t) − e_∞(t_eff(n₁, β₁)) ≤ e_∞(t).
- **Resto** ρ: atteso O(β⁻², n⁻²) [S].
- **Forma a inviluppo [D, dato ρ].** Se e_∞ è decrescente e |ρ(n, β)| ≤ r(β) con r decrescente, allora y(n, t) ≤ e_∞(t) + r(n/t): **il resto non si accumula** (conta sup r, non Σ r). È il vantaggio di (R1) su (R2).
- **Raggio spostato.** Su β_j = 2^j(β₁ − κ₁) + κ₁ la parte perturbativa è nulla e la regola diventa **(R_κ): e(2n; 2β − κ₁) ≤ e(n; β) + r(β) + r(2β − κ₁)**. In 2D il membro sinistro meno il destro è negativo [N, §4.1].
- La scomposizione presuppone che e_∞ **esista**: in 3D è [C] (in SA è la clausola C-361-5(5), r. 26248, sotto (Hess) e il Teorema D, con «There are C and K_*» non espliciti).

### 3.2 Che cosa si sa rigorosamente sul resto a β intermedio

**Proposizione 3 (no-go di riparametrizzazione) [D].** Sia φ : (0, ∞) → (0, ∞) di classe C², con φ(β) = β per β ≤ β₁ e per β ≥ β₀ (non serve che sia monotona), e sia h una funzione C² di β. Si definisca la famiglia μ′_{Λ,β} := misura di Wilson su Λ al coupling φ(β), con peso moltiplicato per e^{h(β)|Λ|}. Allora:
1. ogni proprietà che per Wilson vale **a ogni β fisso** vale per μ′ (positività per riflessione, scacchiera, monotonia delle norme di traccia, identità e disuguaglianze dei settori di twist, raddoppio, dicotomia);
2. e′(n; β) = e(n; φ(β)), e così ogni grandezza a volume bilanciato (δ, D_L, L): il fattore h si cancella;
3. log Z′_Λ(β) è convessa in β se h″ ≥ 6|φ″|: infatti d²/dβ² log Z_Λ(φ(β)) = φ″·(log Z_Λ)′ + φ′²·Var ≥ −6|φ″|·|Λ|, perché |(log Z_Λ)′| ≤ 2·3|Λ| (3|Λ| placchette, 0 ≤ 1 − ½ tr U_p ≤ 2) e la varianza è ≥ 0;
4. i semi a β ≤ β₁ e ogni enunciato asintotico a β ≥ β₀ sono identici a quelli di Wilson;
5. per ogni nodo (n*, β*) della banda e ogni B > β* si può scegliere φ(β*) = B. Poiché e(n*; B) = log B + O_{n*}(1) per B → ∞ [D, «via» `uv-perturbative/` §2.3, da `monotonicity-cert/`], per B grande e′(n*; β*) > 0,05. Se si vuole φ crescente basta B < β₀, che è astronomico.

Dunque **nessun argomento che usi solo (i) proprietà a β fisso valide per ogni β, (ii) convessità in β, (iii) un numero finito di semi, (iv) il controllo asintotico a β ≥ β₀ può dimostrare la regola**, in nessuna delle forme (R0)–(R3), (R_G), (R_κ). ∎

Un'illustrazione numerica dello stesso meccanismo, in un gaussiano con massa dipendente dal cutoff, è in `out_rule_toys.txt` (D) [N]: semi 0,0215 / 0,0065 / 0,0044, banda di mezzo 0,552 / 0,551, coda 0,0039.

**Conseguenze, strumento per strumento.**
- **Disuguaglianze fra settori di twist:** sono enunciati a β fisso (punto 1). Controllano il pezzo di flusso w in 1 + a = (1 + a⁰)(1 + w) (`sign-of-L/` §3.1), non collegano β diversi. **Non possono** limitare ρ [D].
- **Convessità:** esclusa dal punto 3 [D]. Coerente con `sign-of-L/` §3.4 (K_conv ~ N^{3/2}).
- **Espansione di Symanzik con resto:** in 3D non perturbativo non conosco un teorema [C; nessuna ricognizione nuova della letteratura]. È vera con resto esplicito in 2D (§4.1) e, senza termine g², nel gaussiano.
- **Piccolo campo di SA:** vedi §3.3. Vale da β₀ in su; nella banda le condizioni sulle costanti non sono soddisfatte.
- **Che cosa usa la regola che la Prop. 3 non ha:** che la parametrizzazione sia quella **lineare**, a = 4/(g²β). In 3D la teoria è super-rinormalizzabile: la regola equivale a dire che β_eff(n, β), definito da e(n; β) = e_∞(n/β_eff), soddisfa β_eff ≤ s·β sulla banda, con s dato dal margine (§3.4). È lo «scaling asintotico con errore esplicito».

**Prova parziale?** Per SU(2) 3D **non ne ho trovata nessuna**, nemmeno per t grande o per una sotto-banda: la Prop. 3 vale per ogni t e ogni sotto-banda. Il punto preciso dove ci si ferma: serve un maggiorante di 24N³∫_β^{2β}(P_scatola − P_cubo), cioè un effetto di taglia finita della placchetta di ordine N⁻³. Dal seme a β si ricava solo N·m > 0,70, che non dà alcuna soppressione di N³·ΔP. Le prove complete sono il Lemma 1, la Prop. 3 e la Prop. 4 (2D).

### 3.3 Che cosa dà SA e che cosa lascia [K, bozza non rivista]

- **Coda.** Prop. C-361-13(b), r. 26743–26752: Σ_{k≥K}|X_{k+1} − X_k| ≤ η_K per il numero del cubo X_K = D_L, da K ≥ K_⋆. Teor. C-361-5(5), r. 26248, sotto (Hess): la stessa cosa per e («The half box»), con C e K_* non espliciti. È (R3) nella coda, **condizionale** al Teorema D.
- **Il seme resta ipotesi.** Teor. C-366-5, r. 18044–18046: la legge dell'area uniforme nel cutoff assume l'ipotesi (H), e(l_K) ≤ 0,069 a ogni K ≥ K₀, e il testo dice: «the theorem is conditional on this hypothesis». Teor. C-361-5(1), r. 26236: una disuguaglianza X_{K₁} ≤ y − η_{K₁} a un solo cutoff K₁ ≥ K_⋆ decide per tutti i K ≥ K₁.
- **Lettura.** SA trasformano «infiniti semi» in «un seme a un cutoff K₁ ≥ K_⋆». Quel cutoff ha più di 10^{1,42·10¹¹} siti di lato (r. 26250) ed è irraggiungibile da qualunque calcolo. **La regola di questo filone è esattamente il ponte fra i nostri semi (n ≤ 8) e quell'unica disuguaglianza.** SA non la forniscono e non la dichiarano.
- **Geometria.** In SA la taglia è t_SA = ℓ₀/b = 2n/β (`middle-gap-map/gapmap.txt` §6) e il passo è L dispari > 2,1·10¹⁹: la regola serve per n generici (§1).

### 3.4 Bilancio numerico [N + S]

Da `out_rule_toys.txt` (E). Margini: U(L + 3σ + q) a n = 6 di `seed-v2-analysis/out_final.txt` ([N], non certificati). Deriva attesa: e_cont del modello a gas di `sign-of-L/` ([S], non rivisto).

| t | margine c − U (per difetto) | e_cont atteso | scorta | Λ = −d ln e/d ln t | **fattore di scala tollerato** (per difetto) |
|---|---|---|---|---|---|
| 1,6202 | 0,0094 | 1,68·10⁻³ | ×5 | 14,9 | **1,12** |
| 1,7868 | 0,0359 | 3,58·10⁻⁴ | ×100 | 15,8 | **1,33** |
| 1,9482 | 0,0427 | 9,54·10⁻⁵ | ×448 | 15,3 | **1,49** |
| 2,1047 | 0,0461 | 3,21·10⁻⁵ | ×1437 | 14,1 | **1,67** |

- «Fattore tollerato» s: se la scala effettiva nella banda è sbagliata di un fattore s nel verso pericoloso (scatola più piccola), e cresce di s^Λ; la tabella dà s = scorta^{1/Λ}.
- Per confronto, lo spostamento a un loop 1/(1 − κ₁/β) vale 1,21–1,29 a n = 6 e 1,09–1,13 a n = 12, ma va nel verso **sicuro** (ai nodi finiti la scatola effettiva è più grande: il continuo è il caso peggiore, se e_∞ è decrescente [S]).
- Perdite ammesse sulla banda (margine 0,01): costante per passo < 2,1·10⁻¹⁴ in forma (R2); del tipo c/j, c < 3,6·10⁻⁴; geometriche (strada B), somma ≤ 2ε₀ indipendente dalla lunghezza. In forma (R_G): 0,0228 per passo.
- **I dati n = 8 non possono provare la regola su e**: l'effetto atteso è 10⁻⁴–10⁻³, l'errore sulla via diretta è 0,015. Possono solo non violarla al livello 0,05 (via U(L)).

## 4. Test sui modelli calcolabili

Script `rule_toys.py` → `out_rule_toys.txt`.

### 4.1 SU(2) 2D esatto: la regola è un teorema [D], con R esplicito

S_A = Σ_{ν≥1} u_ν^A, u_ν = I_ν(β)/I₁(β) (`continuum-toy/` §1); e₂(A; β) = 2 log S_A − log S_{2A}; raggio τ = A/β; il raddoppio del lato è (A, β) → (4A, 4β).

**Proposizione 4 [D].** Per n ≥ 1 e β > 0, con r_n = I_{n+1}(β)/I_n(β):

> arsinh((n+½)/β) ≤ −log r_n ≤ log[(n + ½ + √(β² + (n+3/2)²))/β].

*Prova.* r_n′ = 1 − (2n+1)r_n/β − r_n² (ricorrenze di Bessel). Il lato sinistro è `continuum-toy/` §1 (confronto con la radice b_n). Lato destro: sia d_n = β/(a + q), a = n+½, b = n+3/2, q = √(β² + b²). Per β → 0: r_n = (β/(2n+2))(1 − β²/(4(n+1)(n+2)) + …) e d_n = (β/(2n+2))(1 − β²/(4(n+1)(n+3/2)) + …), quindi r_n > d_n vicino a 0. A un primo contatto r_n = d_n: r_n′ = 1 − 2a·d_n/β − d_n² = (b² − a²)/(a+q)² = 2(n+1)/(a+q)², mentre d_n′ = (aq + b²)/(q(a+q)²). Poiché 2(n+1) − a = b e q > b, si ha r_n′ − d_n′ = (b − b²/q)/(a+q)² > 0, incompatibile con un contatto dall'alto. Dunque r_n > d_n per ogni β > 0. ∎

Sommando su n = 1, …, ν − 1 si ottengono λ_ν^− ≤ −log u_ν ≤ λ_ν^+, quindi S_A^− ≤ S_A ≤ S_A^+ (coda geometrica dal lato sinistro) e

> e^−(A, β) ≤ e₂(A; β) ≤ e^+(A, β),  **e₂(4A; 4β) ≤ e₂(A; β) + R(A, β),  R := e^+(4A, 4β) − e^−(A, β) = O(τ/β).**

Poiché, per β ≥ 1, λ_ν^± = (ν² − 1)/(2β) + O(ν⁴/β²), R → 0 come 1/β e Σ_j R(4^jA, 4^jβ) ≤ (4/3)·sup(Rβ)/β.

**Numeri [N]** (n = 2 … 64, 0 violazioni su 36 punti):

| τ | e_∞(τ) | sup R·β (n ≥ 4) | ε/ε_1loop a n = 4 → 64 | ρ·β² (limite) | raggio spostato: ε·β² |
|---|---|---|---|---|---|
| 0,25 | 1,15196 | 1,38 | 0,946 → 0,9998 | 0,740 | — |
| 0,5 | 0,76517 | 1,26 | 0,952 → 0,9998 | 0,325 | −0,33 → −0,31 |
| 1 | 0,38455 | 0,93 | 0,958 → 0,9999 | 0,120 | −0,14 → −0,11 |
| 2 | 0,09534 | 0,39 | 0,939 → 0,9998 | 0,037 | −0,054 → −0,034 |

- La parte a un loop (κ_2D = ½) riproduce la perdita entro il 7 % da n = 4 e lo 0,02 % a n = 64.
- La forchetta rigorosa R è 4–7 volte più larga della perdita vera a β grande: è una prova, non una stima fine.
- Sul raggio spostato β → 4β − 3/2 la perdita è **negativa** da n = 3: lì la regola vale con R = 0 [N].
- In 2D e_∞(τ) > 0,05 per questi τ: il test riguarda la regola, non la soglia.

### 4.2 Gaussiano massivo 3D e fotone del Villain U(1) 3D [N]

| modello | perdita ε = e(2n) − e(n), n = 2 → 128 | velocità |
|---|---|---|
| gaussiano, M = 2 / 4 / 8 | sempre < 0 (6 passi su 6) | ε·n² → −1,34 / −0,74 / −0,10 |
| fotone (senza massa) | sempre < 0 (6 passi su 6) | ε ≈ −1,7/n² |

- Nel gaussiano non c'è termine g²: solo artefatti O(a²), di segno favorevole. La regola vale con R = 0 [N]; modo per modo è [D] (`sign-of-L/` §3.2), il totale è solo numerico.
- Villain senza monopoli: i modi non nulli dipendono solo da n; olonomie e flussi dipendono solo da n/β, quindi contribuiscono **zero** alla perdita [D, perché i pesi dei rotori hanno la forma N_t·L_i/(β·L_j)]. I monopoli non sono calcolati: lungo il raggio la loro densità n³e^{−cβ} tende a zero [S].
- Il fotone ha e → 0,472 ≫ 0,05: la regola vale ma il seme non c'è mai. **La regola non contiene il gap**: lo trasporta soltanto.

### 4.3 Lettura

Nei tre modelli la regola vale perché la relazione fra β e passo reticolare è nota in forma chiusa (2D: serie di Bessel; gaussiano: massa imposta). È esattamente l'ingrediente che la Prop. 3 mostra indispensabile e che in SU(2) 3D manca a β intermedio.

## 5. Verdetto

1. **Non è equivalente al teorema di SA.** SA dimostrano (condizionalmente) la stabilità da un cutoff astronomico in poi e assumono lì un seme. La regola è il pezzo complementare, che in SA non c'è.
2. **È dello stesso tipo.** Per la Prop. 3 ogni prova deve controllare come la scala fisica dipende da β nella banda: è stabilità UV a costanti esplicite. Non c'è una scorciatoia strutturale.
3. **È però molto più debole di «Bałaban con costanti».** Basta: un solo lato; una sola grandezza (e); una finestra di t di rapporto 9/8–5/4; nessuna sommabilità (trappola 0,0228 per passo); nessuna (B_K); tolleranza sulla scala del 12–67 %.
4. **Vie plausibili [C].** (a) Un passo di blocco assistito dal calcolatore, uniforme in β ≥ β₁ ≈ 5–10, che usi la tolleranza larga a t ≈ 2; nella banda g²a = 4/β ≤ 0,8 e decresce, quindi ogni passo è più facile del precedente. (b) Un'azione per cui la regola sia strutturale (in 2D il raggio spostato dà perdita negativa): non ne conosco in 3D. (c) Abbassare le soglie di SA: `middle-gap-map/gapmap.txt` §9 indica che anche con tasso L^{−K} resterebbero 10¹⁰ siti di lato.
5. **Che cosa dire al committente.** Con i soli calcoli a β finito non si arriva al continuo; con il solo teorema di SA nemmeno. Serve un terzo ingrediente, che qui è enunciato nella forma più debole trovata, (R_G) su una finestra, e che **nessuno ha dimostrato**.

## 6. Limiti, file, riproduzione

**Non verificato.**
- Nessun referee. Le Prop. 3 e 4 e il Lemma 1 sono prove brevi mai rilette da altri.
- Il Lemma 1 e la trappola usano gli enunciati Lean §11–§12 con le loro ipotesi di modello (non formalizzate per Wilson: `lean-pilot/README.md`, «che cosa resta ipotesi»). La costante 0,70/(16 t_b) non è stata formalizzata in questa forma.
- Il punto 5 della Prop. 3 usa e(n; β) = log β + O_n(1), letto «via» `uv-perturbative/` §2.3 e non riaperto alla fonte.
- §3.4: margini [N] non certificati; e_cont e Λ vengono da un modello [S] non rivisto; l'esistenza e la monotonia di e_∞ sono [C]/[S].
- §4: valutazioni in binary64; in 2D la disuguaglianza è [D], i numeri della tabella [N].
- Di SA ho letto solo le righe elencate in testa; la bozza non è rivista. Nessuna nuova ricognizione di letteratura su Symanzik.
- I dati n = 8 non sono stati usati.

| file | contenuto |
|---|---|
| `rule_toys.py` | (A) SU(2) 2D: regola, forchetta rigorosa, forma a un loop, raggio spostato; (B) gaussiano; (C) fotone; (D) illustrazione del no-go; (E) bilancio della banda |
| `out_rule_toys.txt` | uscita dello script |

```bash
OMP_NUM_THREADS=1 nice -n 10 .venv/bin/python -B induction-rule/rule_toys.py > induction-rule/out_rule_toys.txt
```
Meno di un minuto su un thread del portatile.

---

## English version

# induction-rule — The weakest induction rule that suffices for the seed on a half-line

14 December 2026 · Agent Claude (Fable 5.2) · **Not reviewed** (neither by a referee of another model nor by a human). **No new certificate.** No commits, no files outside this folder, no workstation. Local computation: one script, 1 thread, under a minute.

Labels: **[D]** proved (proof written here or at the place indicated); **[N]** numerical (binary64, no directed rounding: not a proof); **[S]** estimate or scenario; **[C]** conjecture / open; **[K]** read in a source ("via X" = read in the notes of thread X, not reopened).

**Read by me:** `AGENTS.md`, `CLAUDE.md`, the two skills; `uv-perturbative/README.md` (Italian part); `lean-pilot/README.md` §11–§12; `sign-of-L/README.md` §0–§1, §3, §4 and `out_gas_model.txt` §3; `continuum-hplus/README.md` §1–§3; `monotonicity-M/README.md` §0; `seed-v2-analysis/` (README and `out_final.txt`); `continuum-toy/` (§1, script, output); `middle-gap-map/gapmap.txt` (appeared during the work; not modified). Of the Sussman–Alpöge manuscript (SA), `sa-3d/src/YM3_II.tex`: l. 18041–18046 (Thm C-366-5), l. 26233–26257 (Thm C-361-5 and C-361-6(1)–(3)), l. 26290–26298 ((M4)(ii)), l. 26743–26752 (Prop. C-361-13), l. 27110. The n = 8 data were not available.

## 0. In brief

1. **The weakest rule [D].** "Σ ε_j small" is not needed. Going through the intermediate node (2n, β), where doubling at fixed β is already proved (Lean `step_005`: e ≤ 0.05 ⇒ e(2n; β) ≤ 0.0271906), a **trap with a constant threshold** suffices:

   > **(R_G)** for t = n/β in a window I and β in the middle band: **e(2n; 2β) − e(2n; β) ≤ 0.0228**.

   The left-hand side is a fixed-lattice integral, 24(2n)³∫_β^{2β}(P_box − P_cube) db: it is the quantity that thermodynamic integration already measures. The loss is **per step, not summed**: each doubling at fixed β reabsorbs it. Equivalently, without steps: the **one-sided envelope** (R1) sup_n e(n; n/t) ≤ c on the band.
2. **(B_K) is no longer needed [D, Lemma 1].** If the rule holds on a **window** of t (ratio t_b/t_a ≥ (n₀+1)/n₀, with seeds at n₀, …, 2n₀ − 1 on a band of β), every β ≥ β₁ has a lattice n with e(n; β) ≤ 0.05 and t_a ≤ n/β ≤ t_b. The gap m/g² > 0.70/(16 t_b) follows without (B_K) or (M_δ). The price is uniformity in t and a seed on a band of β, not at points.
3. **Position.** (R1) is strictly weaker than (H⁺): the reflection-positive counterexample of `continuum-hplus/` §3 violates (H⁺) but satisfies (R1) [D]. It is logically independent of (B_K) and (M_δ), which work at fixed lattice towards **decreasing** β; the rule is a fixed-lattice estimate towards **increasing** β. It is not, however, safe from no-go results: see item 4.
4. **Reparametrisation no-go [D, Prop. 3].** The family "Wilson at coupling φ(β)", with φ = identity outside the middle band, satisfies **all** fixed-β properties (reflection positivity, chessboard, trace norms, twist-sector inequalities, doubling), can be made convex in β, has the same seeds and the same asymptotic control; yet it violates the seed in the band. Hence none of the tools on the list (twist, convexity) can prove the rule. **The rule is exactly a scale-setting statement**: "in the band, doubling β halves the lattice spacing, up to a bounded factor".
5. **How accurate it must be [N+S].** With the n = 6 margins of plan v2 and the drift expected from the model of `sign-of-L/`, the scale may be wrong (in the dangerous direction) by a factor **1.12** at t = 1.62, **1.33** at t = 1.79, **1.49** at t = 1.95, **1.67** at t = 2.10 (rounded down). The additive slack is ×5, ×100, ×448, ×1437 (rounded down). For t ≳ 1.8 a **rough** rule suffices.
6. **What is known about the non-perturbative remainder at intermediate β: nothing rigorous [C].** Symanzik with remainder: no non-perturbative theorem in 3D. Twist and convexity: excluded by item 4. SA: their control starts from cubes with more than 10^{1.42·10¹¹} sites a side and blocking factor L > 2.1·10¹⁹, and their area-law theorem remains **conditional on a seed inequality at every cutoff** (§3.3). The middle band is about 4.7·10¹¹ doublings long.
7. **Computable models: the rule holds [D in 2D; N elsewhere].** SU(2) 2D: proved with explicit R, R·β ≤ 1.38 on the computed values; one-loop form with κ = ½ confirmed (ratio → 0.9998), remainder ρ·β² bounded; on the shifted ray the loss is **negative**. Massive Gaussian and Villain photon: negative loss at every computed step. None of the three has the middle-band problem, because the scale is known in closed form.
8. **Verdict.** The rule **is not** SA's UV theorem and does not follow from it: it is the piece SA leave as a hypothesis. It is of the **same kind** (UV stability), weaker in content (one side, one quantity, one window of t, 12–67 % tolerance) but stronger in constants (it must hold from β ≈ 5, not from β ≈ 10^{10¹¹}). A shorter route by structural tools **does not exist** (item 4). The only real reduction found is: one-sidedness, no summability, no (B_K).

## 1. Scaffolding

- 3D Wilson SU(2), g² = 4/β. **e(n; β)** = 2 log Z(n×2n×2n) − log Z((2n)³), same β. Threshold c = 0.05. Nominal size t = n/β.
- **Seed at β** [D, Lean §12 `P3_of_e`, under the hypotheses of the Lean models]: e(n; β) ≤ 0.05 ⇒ δ((4n)³; β) ≤ 1/560. Then Δ ≤ 8/560 < 0.031 and row `gapRow031` gives N·m > 0.70 with N = 4n.
- **Doubling at fixed β** [D, Lean `step_005`]: e(n; β) ≤ 0.05 ⇒ e(2n; β) ≤ 0.0271906.
- **Three zones of β on a ray of fixed t:**
  - *seeds*: β ≤ β₁, finite numbers (today n ≤ 6, tonight n = 8; β ≤ 5.4), [N] or certified at single β;
  - *middle band*: β₁ < β < β₀;
  - *UV tail*: β ≥ β₀, where SA claim control. [K] SA, Thm C-361-5(7), l. 26250: the cube of the criterion has "more than $10^{1.42\cdot10^{11}}$ sites a side", and the admitted blocking factors are L > 48·4096²·e²⁴ ≈ 2.13·10¹⁹. `middle-gap-map/gapmap.txt` §3 recomputes log₁₀ β₀ > 1.42·10¹¹.
- About **4.7·10¹¹ doublings** cross the middle band [arithmetic, `out_rule_toys.txt` (E)].
- SA's nodes have side a power of an **odd** L: no ray 2^j·n₁ hits them. The rule must therefore be stated for **all** integers n of the band, not only for doublings.

## 2. The weakest rule

Let y(n, t) := e(n; n/t). Band: n₁ ≤ n ≤ n*, with n*/t = β₀. Let c₁ be the seed value, y(n₁, t) ≤ c₁, and η the margin of the UV tail.

### 2.1 Four forms, from strongest to weakest

| | statement on the band | comment |
|---|---|---|
| **(R3)** two-sided | \|y(n′, t) − y(n, t)\| ≤ ε(n), Σ ε small | is (H) / (UV-θ) of `uv-perturbative/` §4; the form of SA C-361-5(5) |
| **(R2)** one-sided step | y(2n, t) ≤ y(n, t) + ε_j, ε_j ≥ 0, Σ_band ε_j ≤ E | is (H⁺) restricted to the band and to e; Lean `one_cutoff` |
| **(R1)** one-sided envelope | y(n, t) ≤ y(n₁, t) + E for every n of the band | **net** loss, not the sum of the rises |
| **(R0)** trap | y(n, t) ≤ c ⇒ y(2n, t) ≤ c | constant threshold, no budget |

[D] (R3) ⇒ (R2) ⇒ (R1) ⇒ (R0) if c₁ + E + η ≤ c. The converse implications are false: for (R1) ⇏ (R2) see §2.4.

### 2.2 Operational form: the trap (R_G) [D]

Write the step as (n, β) → (2n, β) → (2n, 2β):

> e(2n; 2β) = e(2n; β) + G(2n, β),  **G(N, β) := e(N; 2β) − e(N; β) = 24N³ ∫_β^{2β} (P_{N×2N×2N} − P_{(2N)³})(b) db.**

The identity ∂_β e = 24N³·ΔP is [D] ("via" `uv-perturbative/` §2.2). By `step_005`, e(n; β) ≤ 0.05 gives e(2n; β) ≤ 0.0271906. Hence:

> **(R_G)** G(2n, β) ≤ 0.05 − 0.0271906 = **0.0228094** at the nodes of the band ⇒ (R0) with c = 0.05.

- **No summability.** The admitted loss is 0.0228 at each step, for all 4.7·10¹¹ steps. The condition "Σ ε_j small" arises only if (n, β) is compared with (2n, 2β) without going through (2n, β).
- **Honest caveat.** (R_G) is not "small": G(2n, β) ≈ e_∞(t) − e_∞(2t) ≈ e_∞(t) [S]. The rule essentially says e(2n; 2β) ≤ 0.0228 + (something in [0; 0.0272]): it is the conclusion itself, within a factor 2 on the threshold. The gain is not logical but one of **localisation**: the unknown is a single fixed-lattice quantity, measurable and in principle certifiable node by node.
- (R_G) is the **mirror of (B_K)**. (B_K) bounds the growth of δ as β **decreases** at fixed lattice; (R_G) bounds the growth of e as β **increases** by an octave at fixed lattice.

### 2.3 Lemma 1: a window of t replaces (B_K) [D]

**Statement.** Let n₀ ≥ 2, I = [t_a, t_b] with t_b/t_a ≥ (n₀+1)/n₀, and β₁ = n₀/t_b. Suppose that for every n ∈ {2^j·m : j ≥ 0, n₀ ≤ m < 2n₀} and every t ∈ I, e(n; n/t) ≤ 0.05. Then for **every** β ≥ β₁ there is n with t_a ≤ n/β ≤ t_b and e(n; β) ≤ 0.05. Under the hypotheses of the Lean models §11–§12, δ((4n)³; β) ≤ 1/560 and **m/g² > 0.70/(16 t_b)** follow for every β ≥ β₁.

**Proof.** The interval of β covered by n is [n/t_b, n/t_a]. At level j the intervals of n = 2^j·m and n = 2^j·(m+1) overlap if m/t_a ≥ (m+1)/t_b, i.e. t_b/t_a ≥ (m+1)/m; the worst case is m = n₀. The last one of level j (m = 2n₀ − 1) overlaps the first of level j + 1 (n = 2^{j+1}·n₀) because t_b/t_a ≥ 2n₀/(2n₀ − 1). The union is [n₀/t_b, ∞). For the gap: N = 4n, Δ ≤ 8δ ≤ 1/70 < 0.031, `gapRow031` gives N·m > 0.70, and m/g² = βm/4 > 0.70·β/(16n) ≥ 0.70/(16 t_b). ∎

- With a single n₀ and doublings only, t_b/t_a ≥ 2 is needed.
- **Price:** the rule must be uniform on I, and the seed must hold on a **band** of β (a "bridge in β" like that of `tail-t25/` for e(4) on [1.6; 1.80725]; that ratio, 1.13, would suffice if available for n₀ = 8, …, 15, where 9/8 is needed; for n₀ = 4 one needs 5/4). Certificates at single β do not suffice for this lemma; with those the CP′ route remains (single ray + (B_K)).
- The lemma also holds for **shifted** rays β = n/t + κ (§3.1): apply it to β − κ.
- **Averaged variant [D, sketch].** If the rule holds only on average over I, ∫_I y(n, t) dμ(t) ≤ c/2, then for each n there is t_n ∈ I with y ≤ c (Markov). The good nodes β_n = n/t_n are at most a factor (n+1)t_b/(n·t_a) apart, and (B_K) fills the holes with error 3K·log of that factor. An averaged rule therefore suffices **only together with (B_K)** and with a narrow window.

### 2.4 Comparison with (H⁺), (B_K), (M_δ) and with the no-go results

| | what it says | relation to the rule |
|---|---|---|
| **(H⁺)** (`continuum-hplus/`) | rises of D_L summable up to j = ∞ | (R2) is its restriction to the band and to e. **(R1) is strictly weaker** [D]: in the Gaussian of `continuum-hplus/` §3 the rises have infinite sum but x_j → X uniformly, so the net loss from J on is ≤ 2 sup_{j≥J}\|x_j − X\| → 0. That counterexample does not touch (R1). |
| **(B_K)** (`monotonicity-M/` §2) | −β∂_βδ(N³; β) ≤ 3K at fixed N | Independent [D, `sign-of-L/` §3.3]. With Lemma 1 it is **not needed**. It cannot replace the rule: it gives upper bounds towards decreasing β. |
| **(M_δ)** | (B_K) with K = 0 | As above. The no-go of `monotonicity-M/` §3.1 (Ising) concerns monotonicity at fixed N, not the rule. |
| **new no-go** (Prop. 3, §3.2) | reparametrisation of β | Hits all of (R0)–(R3): no fixed-β tool, nor convexity, proves them. |

**In short:** the rule is weaker than (H⁺) and needs neither (B_K) nor (M_δ), but it is **not** weaker than the physical content "the scale is set correctly in the band". Each of its forms is equivalent, up to constants, to sup_band e ≤ c.

## 3. Route B plus a controllable error

### 3.1 Decomposition [S for the form, D for the algebra]

With t_eff(n, β) = n/(β − κ₁), κ₁ = 0.6334 [K, Moore, via `uv-perturbative/`], set ρ(n, β) := e(n; β) − e_∞(t_eff(n, β)). Then

> e(2n; 2β) − e(n; β) = [e_∞(t_eff(2n, 2β)) − e_∞(t_eff(n, β))] + [ρ(2n, 2β) − ρ(n, β)].

- **Perturbative part** (first bracket): C(t)·g² + O(g⁴), C(t) = (κ₁/8)·t·|e_∞′(t)|, positive; telescopic sum ≤ e_∞(t) − e_∞(t_eff(n₁, β₁)) ≤ e_∞(t).
- **Remainder** ρ: expected O(β⁻², n⁻²) [S].
- **Envelope form [D, given ρ].** If e_∞ is decreasing and |ρ(n, β)| ≤ r(β) with r decreasing, then y(n, t) ≤ e_∞(t) + r(n/t): **the remainder does not accumulate** (sup r counts, not Σ r). This is the advantage of (R1) over (R2).
- **Shifted ray.** On β_j = 2^j(β₁ − κ₁) + κ₁ the perturbative part vanishes and the rule becomes **(R_κ): e(2n; 2β − κ₁) ≤ e(n; β) + r(β) + r(2β − κ₁)**. In 2D the left side minus the right side is negative [N, §4.1].
- The decomposition presupposes that e_∞ **exists**: in 3D this is [C] (in SA it is clause C-361-5(5), l. 26248, under (Hess) and Theorem D, with non-explicit "There are C and K_*").

### 3.2 What is rigorously known about the remainder at intermediate β

**Proposition 3 (reparametrisation no-go) [D].** Let φ : (0, ∞) → (0, ∞) be of class C², with φ(β) = β for β ≤ β₁ and for β ≥ β₀ (it need not be monotone), and let h be a C² function of β. Define the family μ′_{Λ,β} := Wilson measure on Λ at coupling φ(β), with weight multiplied by e^{h(β)|Λ|}. Then:
1. every property that holds for Wilson **at each fixed β** holds for μ′ (reflection positivity, chessboard, monotonicity of trace norms, twist-sector identities and inequalities, doubling, dichotomy);
2. e′(n; β) = e(n; φ(β)), and likewise every volume-balanced quantity (δ, D_L, L): the factor h cancels;
3. log Z′_Λ(β) is convex in β if h″ ≥ 6|φ″|: indeed d²/dβ² log Z_Λ(φ(β)) = φ″·(log Z_Λ)′ + φ′²·Var ≥ −6|φ″|·|Λ|, because |(log Z_Λ)′| ≤ 2·3|Λ| (3|Λ| plaquettes, 0 ≤ 1 − ½ tr U_p ≤ 2) and the variance is ≥ 0;
4. the seeds at β ≤ β₁ and every asymptotic statement at β ≥ β₀ are identical to Wilson's;
5. for every node (n*, β*) of the band and every B > β* one may choose φ(β*) = B. Since e(n*; B) = log B + O_{n*}(1) as B → ∞ [D, "via" `uv-perturbative/` §2.3, from `monotonicity-cert/`], for large B e′(n*; β*) > 0.05. If φ is wanted increasing, B < β₀ suffices, and β₀ is astronomical.

Hence **no argument using only (i) fixed-β properties valid for every β, (ii) convexity in β, (iii) finitely many seeds, (iv) asymptotic control at β ≥ β₀ can prove the rule**, in any of the forms (R0)–(R3), (R_G), (R_κ). ∎

A numerical illustration of the same mechanism, in a Gaussian with cutoff-dependent mass, is in `out_rule_toys.txt` (D) [N]: seeds 0.0215 / 0.0065 / 0.0044, middle band 0.552 / 0.551, tail 0.0039.

**Consequences, tool by tool.**
- **Twist-sector inequalities:** they are fixed-β statements (item 1). They control the flux piece w in 1 + a = (1 + a⁰)(1 + w) (`sign-of-L/` §3.1) and do not connect different β. They **cannot** bound ρ [D].
- **Convexity:** excluded by item 3 [D]. Consistent with `sign-of-L/` §3.4 (K_conv ~ N^{3/2}).
- **Symanzik expansion with remainder:** in non-perturbative 3D I know of no theorem [C; no new literature survey]. It is true with explicit remainder in 2D (§4.1) and, without g² term, in the Gaussian.
- **SA small field:** see §3.3. It holds from β₀ upward; in the band the conditions on the constants are not met.
- **What the rule uses that Prop. 3 lacks:** that the parametrisation is the **linear** one, a = 4/(g²β). In 3D the theory is super-renormalisable: the rule amounts to saying that β_eff(n, β), defined by e(n; β) = e_∞(n/β_eff), satisfies β_eff ≤ s·β on the band, with s given by the margin (§3.4). This is "asymptotic scaling with explicit error".

**A partial proof?** For 3D SU(2) **I found none**, not even for large t or for a sub-band: Prop. 3 holds for every t and every sub-band. The precise point where it stops: one needs an upper bound on 24N³∫_β^{2β}(P_box − P_cube), i.e. a finite-size effect of the plaquette of order N⁻³. From the seed at β one only gets N·m > 0.70, which gives no suppression of N³·ΔP. The complete proofs are Lemma 1, Prop. 3 and Prop. 4 (2D).

### 3.3 What SA give and what they leave [K, unreviewed draft]

- **Tail.** Prop. C-361-13(b), l. 26743–26752: Σ_{k≥K}|X_{k+1} − X_k| ≤ η_K for the cube number X_K = D_L, from K ≥ K_⋆. Thm C-361-5(5), l. 26248, under (Hess): the same for e ("The half box"), with non-explicit C and K_*. This is (R3) in the tail, **conditional** on Theorem D.
- **The seed remains a hypothesis.** Thm C-366-5, l. 18044–18046: the area law uniform in the cutoff assumes hypothesis (H), e(l_K) ≤ 0.069 at every K ≥ K₀, and the text says: "the theorem is conditional on this hypothesis". Thm C-361-5(1), l. 26236: an inequality X_{K₁} ≤ y − η_{K₁} at a single cutoff K₁ ≥ K_⋆ decides for all K ≥ K₁.
- **Reading.** SA turn "infinitely many seeds" into "one seed at one cutoff K₁ ≥ K_⋆". That cutoff has more than 10^{1.42·10¹¹} sites a side (l. 26250) and is out of reach of any computation. **The rule of this thread is exactly the bridge between our seeds (n ≤ 8) and that single inequality.** SA neither provide nor claim it.
- **Geometry.** In SA the size is t_SA = ℓ₀/b = 2n/β (`middle-gap-map/gapmap.txt` §6) and the step is an odd L > 2.1·10¹⁹: the rule is needed for generic n (§1).

### 3.4 Numerical budget [N + S]

From `out_rule_toys.txt` (E). Margins: U(L + 3σ + q) at n = 6 from `seed-v2-analysis/out_final.txt` ([N], not certified). Expected drift: e_cont of the gas model of `sign-of-L/` ([S], not reviewed).

| t | margin c − U (rounded down) | expected e_cont | slack | Λ = −d ln e/d ln t | **tolerated scale factor** (rounded down) |
|---|---|---|---|---|---|
| 1.6202 | 0.0094 | 1.68·10⁻³ | ×5 | 14.9 | **1.12** |
| 1.7868 | 0.0359 | 3.58·10⁻⁴ | ×100 | 15.8 | **1.33** |
| 1.9482 | 0.0427 | 9.54·10⁻⁵ | ×448 | 15.3 | **1.49** |
| 2.1047 | 0.0461 | 3.21·10⁻⁵ | ×1437 | 14.1 | **1.67** |

- "Tolerated factor" s: if the effective scale in the band is wrong by a factor s in the dangerous direction (smaller box), e grows by s^Λ; the table gives s = slack^{1/Λ}.
- For comparison, the one-loop shift 1/(1 − κ₁/β) is 1.21–1.29 at n = 6 and 1.09–1.13 at n = 12, but it goes in the **safe** direction (at finite nodes the effective box is larger: the continuum is the worst case, if e_∞ is decreasing [S]).
- Losses admitted on the band (margin 0.01): constant per step < 2.1·10⁻¹⁴ in form (R2); of type c/j, c < 3.6·10⁻⁴; geometric (route B), sum ≤ 2ε₀ independent of the length. In form (R_G): 0.0228 per step.
- **The n = 8 data cannot test the rule on e**: the expected effect is 10⁻⁴–10⁻³, the error on the direct route is 0.015. They can only fail to violate it at the 0.05 level (via U(L)).

## 4. Tests on the computable models

Script `rule_toys.py` → `out_rule_toys.txt`.

### 4.1 Exact 2D SU(2): the rule is a theorem [D], with explicit R

S_A = Σ_{ν≥1} u_ν^A, u_ν = I_ν(β)/I₁(β) (`continuum-toy/` §1); e₂(A; β) = 2 log S_A − log S_{2A}; ray τ = A/β; doubling the side is (A, β) → (4A, 4β).

**Proposition 4 [D].** For n ≥ 1 and β > 0, with r_n = I_{n+1}(β)/I_n(β):

> arsinh((n+½)/β) ≤ −log r_n ≤ log[(n + ½ + √(β² + (n+3/2)²))/β].

*Proof.* r_n′ = 1 − (2n+1)r_n/β − r_n² (Bessel recurrences). The left side is `continuum-toy/` §1 (comparison with the root b_n). Right side: let d_n = β/(a + q), a = n+½, b = n+3/2, q = √(β² + b²). As β → 0: r_n = (β/(2n+2))(1 − β²/(4(n+1)(n+2)) + …) and d_n = (β/(2n+2))(1 − β²/(4(n+1)(n+3/2)) + …), so r_n > d_n near 0. At a first contact r_n = d_n: r_n′ = 1 − 2a·d_n/β − d_n² = (b² − a²)/(a+q)² = 2(n+1)/(a+q)², while d_n′ = (aq + b²)/(q(a+q)²). Since 2(n+1) − a = b and q > b, r_n′ − d_n′ = (b − b²/q)/(a+q)² > 0, incompatible with a contact from above. Hence r_n > d_n for every β > 0. ∎

Summing over n = 1, …, ν − 1 gives λ_ν^− ≤ −log u_ν ≤ λ_ν^+, hence S_A^− ≤ S_A ≤ S_A^+ (geometric tail from the left side) and

> e^−(A, β) ≤ e₂(A; β) ≤ e^+(A, β),  **e₂(4A; 4β) ≤ e₂(A; β) + R(A, β),  R := e^+(4A, 4β) − e^−(A, β) = O(τ/β).**

Since, for β ≥ 1, λ_ν^± = (ν² − 1)/(2β) + O(ν⁴/β²), R → 0 like 1/β and Σ_j R(4^jA, 4^jβ) ≤ (4/3)·sup(Rβ)/β.

**Numbers [N]** (n = 2 … 64, 0 violations on 36 points):

| τ | e_∞(τ) | sup R·β (n ≥ 4) | ε/ε_1loop at n = 4 → 64 | ρ·β² (limit) | shifted ray: ε·β² |
|---|---|---|---|---|---|
| 0.25 | 1.15196 | 1.38 | 0.946 → 0.9998 | 0.740 | — |
| 0.5 | 0.76517 | 1.26 | 0.952 → 0.9998 | 0.325 | −0.33 → −0.31 |
| 1 | 0.38455 | 0.93 | 0.958 → 0.9999 | 0.120 | −0.14 → −0.11 |
| 2 | 0.09534 | 0.39 | 0.939 → 0.9998 | 0.037 | −0.054 → −0.034 |

- The one-loop part (κ_2D = ½) reproduces the loss within 7 % from n = 4 and 0.02 % at n = 64.
- The rigorous bracket R is 4–7 times wider than the true loss at large β: it is a proof, not a fine estimate.
- On the shifted ray β → 4β − 3/2 the loss is **negative** from n = 3: there the rule holds with R = 0 [N].
- In 2D e_∞(τ) > 0.05 for these τ: the test concerns the rule, not the threshold.

### 4.2 Massive 3D Gaussian and the photon of 3D Villain U(1) [N]

| model | loss ε = e(2n) − e(n), n = 2 → 128 | rate |
|---|---|---|
| Gaussian, M = 2 / 4 / 8 | always < 0 (6 steps out of 6) | ε·n² → −1.34 / −0.74 / −0.10 |
| photon (massless) | always < 0 (6 steps out of 6) | ε ≈ −1.7/n² |

- The Gaussian has no g² term: only O(a²) artefacts, of favourable sign. The rule holds with R = 0 [N]; mode by mode it is [D] (`sign-of-L/` §3.2), the total is numerical only.
- Villain without monopoles: the non-zero modes depend only on n; holonomies and fluxes depend only on n/β, so they contribute **zero** to the loss [D, because the rotor weights have the form N_t·L_i/(β·L_j)]. Monopoles are not computed: along the ray their density n³e^{−cβ} tends to zero [S].
- The photon has e → 0.472 ≫ 0.05: the rule holds but the seed is never there. **The rule does not contain the gap**: it only transports it.

### 4.3 Reading

In the three models the rule holds because the relation between β and the lattice spacing is known in closed form (2D: Bessel series; Gaussian: imposed mass). This is exactly the ingredient Prop. 3 shows to be indispensable and that 3D SU(2) lacks at intermediate β.

## 5. Verdict

1. **It is not equivalent to SA's theorem.** SA prove (conditionally) stability from an astronomical cutoff on and assume a seed there. The rule is the complementary piece, absent from SA.
2. **It is of the same kind.** By Prop. 3 any proof must control how the physical scale depends on β in the band: this is UV stability with explicit constants. There is no structural shortcut.
3. **Yet it is much weaker than "Bałaban with constants".** It suffices to have: one side only; one quantity (e); a window of t of ratio 9/8–5/4; no summability (trap 0.0228 per step); no (B_K); a 12–67 % tolerance on the scale.
4. **Plausible routes [C].** (a) A computer-assisted block step, uniform in β ≥ β₁ ≈ 5–10, exploiting the wide tolerance at t ≈ 2; in the band g²a = 4/β ≤ 0.8 and decreasing, so each step is easier than the previous one. (b) An action for which the rule is structural (in 2D the shifted ray gives negative loss): I know of none in 3D. (c) Lowering SA's thresholds: `middle-gap-map/gapmap.txt` §9 indicates that even with rate L^{−K} 10¹⁰ sites a side would remain.
5. **What to tell the client.** Finite-β computations alone do not reach the continuum; SA's theorem alone does not either. A third ingredient is needed, stated here in the weakest form found, (R_G) on a window, and **nobody has proved it**.

## 6. Limits, files, reproduction

**Not verified.**
- No referee. Props. 3 and 4 and Lemma 1 are short proofs never re-read by others.
- Lemma 1 and the trap use the Lean statements §11–§12 with their model hypotheses (not formalised for Wilson: `lean-pilot/README.md`, "what remains a hypothesis"). The constant 0.70/(16 t_b) has not been formalised in this form.
- Item 5 of Prop. 3 uses e(n; β) = log β + O_n(1), read "via" `uv-perturbative/` §2.3 and not reopened at the source.
- §3.4: margins [N] not certified; e_cont and Λ come from an unreviewed model [S]; existence and monotonicity of e_∞ are [C]/[S].
- §4: binary64 evaluations; in 2D the inequality is [D], the numbers in the table [N].
- Of SA I read only the lines listed at the top; the draft is unreviewed. No new literature survey on Symanzik.
- The n = 8 data were not used.

| file | content |
|---|---|
| `rule_toys.py` | (A) 2D SU(2): rule, rigorous bracket, one-loop form, shifted ray; (B) Gaussian; (C) photon; (D) illustration of the no-go; (E) budget of the band |
| `out_rule_toys.txt` | output of the script |

```bash
OMP_NUM_THREADS=1 nice -n 10 .venv/bin/python -B induction-rule/rule_toys.py > induction-rule/out_rule_toys.txt
```
Under a minute on one laptop thread.
