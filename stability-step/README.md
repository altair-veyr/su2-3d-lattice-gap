# STB — Il «lemma di stabilità a un passo»: formula esatta, che cosa si cancella davvero, che cosa resta

> **Nota del referee (RSS, GPT, 11 dic): corretto con correzioni** (`review-stability-step/`; `verify.py` rieseguito dal coordinatore: identico). Identità di interpolazione ed equidistribuzione delle attese dimostrate con le ipotesi precisate; la covarianza elimina il collare per le ATTESE, ma la perdita di volume nei limiti di Bogoliubov richiede una stima separata della varianza. n²R_singolo = −1,32169 (n = 32), −1,31440 (n = 64); scarto da −log 2 ≤ 5,4·10⁻¹²; in SU(2) 2D scarto dell'identità ≤ 1,9·10⁻⁸. La stima di Lipschitz a taglia fissa è una riformulazione sensata; la sensibilità uniforme e sommabile per Wilson 3D resta aperta.

> **Referee note (RSS, GPT, 11 Dec): correct with corrections** (`verify.py` rerun: identical). Interpolation identity and equidistribution of expectations proved; covariance removes the collar for expectations, the Bogoliubov volume loss needs a separate variance estimate. Lipschitz reformulation sensible; uniform summable sensitivity for 3D Wilson open.


*English version below: [English version](#english-version).*

Agente: Claude (Fable), 11 dic 2026. Scritto solo in `stability-step/`; portatile, ≤ 3 thread, `.venv/bin/python`; niente workstation, commit, installazioni. **Stato di review: non rivisto.**
Etichette: **[D]** dimostrato qui (prova scritta sotto) · **[C]** aperto o ipotesi · **[N]** numerico in double, senza intervalli · **[S]** euristica · **[K]** fonte. Fonti: ho letto solo file del repository (`cross-field/`, `constrained-hessian/`, `hierarchical-toy/`, `uv-twist-bound/`, `nucleus-state/`); **non ho riaperto** le fonti Ising citate in `cross-field/` (le uso solo attraverso quel riassunto). Nessun nuovo certificato; U resta aperto.

## 0. Esito, in parole semplici

Il lemma proposto in `cross-field/` dice: passando da un reticolo al successivo, l'energia libera del twist cambia di una quantità che si scrive come differenza di due medie (settore twistato meno settore normale); se si cancellano i pezzi locali comuni, dovrebbe restare solo qualcosa di concentrato «vicino al twist», quindi un errore proporzionale a un'area.

1. **La formula è esatta [D]** (§1), con ipotesi minime sul kernel di blocco.
2. **L'immagine «resta solo un collare vicino al twist» è sbagliata [D]** (§2). Il twist non sta in nessun posto: la sua posizione è una scelta di gauge. Per questo **ogni blocco del reticolo contribuisce esattamente lo stesso** alla differenza. Non c'è un termine d'area: la differenza è (volume) × (sensibilità di un'osservabile locale al settore). La cancellazione per coniugazione locale è vera ma riguarda le *funzioni* (le attività), non le *medie*; tutta la difficoltà finisce nel resto R che il lemma metteva fra le ipotesi.
3. **Il termine che resta non è esponenzialmente piccolo, è una potenza [N]** (§4). Nel prototipo gaussiano 3D il pezzo «che avvolge il toro» è ~10⁻¹⁰ a n = 16, ma la risposta dei modi lunghi è −1,32/n² (twist singolo): 5·10⁻³ in modulo a n = 16, sopra la soglia di U (3,28·10⁻³) fino a n ≈ 20. Nel caso 2D esatto (non perturbativo) l'incremento è ≈ c/β_j.
4. **Sommabilità [S, N nei modelli]** (§3): l'ordine atteso in 3D è ε_j = O(1/β_j) (rapporto 2 per raddoppio), oppure O(1/n_j²) (rapporto 4) se si assorbe lo spostamento O(1) di β; in entrambi i casi la serie converge. Ma «area × errore per blocco» **non** è la stima giusta: l'errore per blocco di D è O(1) in unità reticolari [N], e area × O(1) = n² diverge.
5. **Verdetto** (§5): il lemma, così com'è, **ricade nell'ostacolo**: la sua ipotesi R ≤ C n^{−ω} è esattamente la stabilità infrarossa non estensiva (H2 di `constrained-hessian/` §4, cioè P_UV). Però l'ostacolo cambia forma, in modo utile: non «errore d'area contro errore di volume», ma **«volume × sensibilità al settore»**, e la sensibilità è una derivata di F_k rispetto agli accoppiamenti. Sono dimostrati: l'identità, i limiti di concavità, l'equidistribuzione, la formula di risposta. Non è dimostrato nessun maggiorante di ε_j per Wilson 3D.

## 1. La formula esatta [D]

**Impostazione.** Toro fine Λ_{j+1} (lati doppi), toro grosso Λ_j. Settori nella formulazione con i segni: B è una 2-cocatena chiusa a valori ±1 (B = 1: settore 0; B con pairing dispari su un 2-toro coordinato: settore k), S^W_B(U) = β Σ_p (1 − ½ B_p tr U_p). Lo spazio delle configurazioni (i link) è **lo stesso** nei due settori, la misura di riferimento è Haar: questa è la normalizzazione comune.

**Kernel.** K(V, U) ≥ 0 misurabile, V sui link grossi, con (K1) ∫ dV K(V, U) = 1 per ogni U; (K2) K > 0 e continuo (per esempio un nucleo del calore attorno alla media di Bałaban), così che S^eff è finita e continua; (K3) covarianza di centro: per ogni scelta di segni η sui link grossi esiste η̂ sui link fini con K(ηV, η̂U) = K(V, U) (per la media di Bałaban: cambiare segno al link grosso (y, μ) = cambiare segno ai 4 link fini che attraversano la faccia fra i blocchi B(y) e B(y + 2e_μ); quei link non entrano in nessun'altra media); (K4) covarianza per traslazioni del reticolo grosso.

**Definizioni.** e^{−S^eff_{j,B}(V)} := ∫ dU K(V, U) e^{−S^W_{j+1,B̂}(U)}, con B̂ il sollevamento di B (un rappresentante della stessa classe; per (K3) la scelta non conta, vedi §2). D_B := S^eff_{j,B} − S^W_{j,B}, S_{s,B} := S^W_{j,B} + s D_B, Z_B(s) := ∫ dV e^{−S_{s,B}}, ⟨·⟩_{s,B} la media corrispondente, F(s) := −log Z_k(s)/Z_0(s).

**Proposizione 1 (interpolazione) [D].** Sotto (K1)–(K2): F(0) = F_{k,j}, F(1) = F_{k,j+1}, e
F_{k,j+1} − F_{k,j} = ∫₀¹ (⟨D_k⟩_{s,k} − ⟨D_0⟩_{s,0}) ds.
*Prova.* Z_B(1) = ∫dV∫dU K e^{−S^W_{j+1}} = Z_{B̂,j+1} per Fubini e (K1); Z_B(0) = Z_{B,j}. D_B è continua su un compatto, quindi si deriva sotto il segno d'integrale: d/ds(−log Z_B(s)) = ⟨D_B⟩_{s,B}. ∎
Nota: D_B contiene una costante estensiva (energia di vuoto) che nella differenza conta solo se è diversa nei due settori; non serve separarla.

**Proposizione 2 (concavità; i limiti agli estremi perdono un volume) [D].** d/ds ⟨D_B⟩_{s,B} = −Var_{s,B}(D_B) ≤ 0. Quindi
⟨D_k⟩_{1,k} − ⟨D_0⟩_{0,0} ≤ F_{k,j+1} − F_{k,j} ≤ ⟨D_k⟩_{0,k} − ⟨D_0⟩_{1,0},
e il maggiorante di destra vale [⟨D_k⟩_{0,k} − ⟨D_0⟩_{0,0}] + ∫₀¹ Var_{s,0}(D_0) ds. Il secondo addendo è una varianza di una quantità estensiva: cresce col volume. **La cancellazione fra i settori richiede lo stesso s**; i limiti di Gibbs–Bogoliubov agli estremi non servono. [N]: nel prototipo gaussiano ⟨d⟩_{s=0} − ⟨d⟩_{s=1} = 0,687 per blocco e per componente (Tabella 5): perdita ≈ 0,69·n³.

## 2. Che cosa si cancella [D] e che cosa no

**Proposizione 3 (covarianza ed equidistribuzione) [D].** Sotto (K1)–(K4):
(a) S^W_B(ηV) = S^W_{B·dη}(V) e S^eff_B(ηV) = S^eff_{B·dη}(V); quindi Z_B(s) e ⟨D_B⟩_{s,B} dipendono solo dalla classe [B].
(b) Sia D_B = Σ_x d_x(·; B) una qualsiasi decomposizione covariante (d_x(V; B) = d_0(τ_{−x}V; τ_{−x}B), d_0(ηV; B) = d_0(V; B·dη)). Allora ⟨d_x(·; B)⟩_{s,B} **non dipende da x**, e
⟨D_k⟩_{s,k} − ⟨D_0⟩_{s,0} = |Λ_j| · δ(s), δ(s) := ⟨d_0(·; B)⟩_{s,B} − ⟨d_0(·; 1)⟩_{s,1},
dove B è un rappresentante qualsiasi; in particolare si può scegliere B = 1 su tutto il supporto di d_0 se questo non contiene un 2-ciclo con pairing dispari (cioè non avvolge il toro nel piano del twist).
*Prova.* (a) Per Wilson è il calcolo diretto tr((ηV)_p) = (dη)_p tr V_p. Per S^eff: cambio di variabili U → η̂U, (K3), e S^W_{B̂}(η̂U) = S^W_{B̂·dη̂}(U); B̂·dη̂ è un sollevamento di B·dη. Il cambio V → ηV conserva Haar. (b) τ_{−x}B è coomologo a B (la traslazione agisce banalmente su H²(T³; Z₂)), quindi τ_{−x}B = B·dη; per (K4) e (a), ⟨d_x(·; B)⟩_{s,B} = ⟨d_0(·; τ_{−x}B)⟩_{s,τ_{−x}B} = ⟨d_0(·; B)⟩_{s,B}. ∎

**Conseguenze.**
- **Non esiste un collare [D].** In un rappresentante fissato le *funzioni* d_x(·; B) e d_x(·; 1) differiscono solo per x vicino alla pila dei segni; ma la differenza delle *medie* è la stessa per ogni x, anche lontanissimo dalla pila. L'ipotesi del lemma «le differenze di attività si annullano fuori da un collare e sui supporti contrattili» è vera (per ogni espansione covariante) ma non localizza nulla: vale per *tutti* i supporti che non avvolgono, collare compreso (basta spostare la pila). Ciò che resta è (i) i supporti che avvolgono il toro e (ii) il termine δ(s) per ognuno dei |Λ_j| = n³ blocchi.
- **Forma equivalente di un limite d'area [D].** «|differenza| ≤ C · area · e» con area = n² equivale a |δ(s)| ≤ C e/n: una stima sulla **sensibilità al settore di un'osservabile locale**, non una proprietà di località.
- **Proposizione 4 (risposta = derivata negli accoppiamenti) [D].** Se D_B = Σ_i δλ_i O_{i,B} con O_i covarianti e invarianti per traslazione, allora dF/ds = Σ_i δλ_i ∂F_k/∂λ_i (derivate di F_k calcolate sull'azione interpolata). Per il termine di Wilson a s = 0: ∂F_k/∂β = ⟨E⟩_k − ⟨E⟩_0 = −(ℓ/β) ∂_ℓ F_k(n, ℓ) a n fisso. Quindi il resto R del lemma **è** la dipendenza di F_k dai termini (irrilevanti e di accoppiamento) dell'azione: è l'ipotesi H2 di `constrained-hessian/` §4, riscritta.

**L'ipotesi minima, e la domanda sulla circolarità.**
- (H_sens) [C]: per i termini locali di D, |δ(s)| ≤ e_j / n_j³ uniformemente in s ∈ [0, 1], con Σ_j e_j piccola. Allora ε_j ≤ e_j + (supporti che avvolgono) [D, da Prop. 1 e 3].
- **Il decadimento esponenziale delle correlazioni non basta, a nessuna scala [D per il conteggio, S per le scale].** Con lunghezza di correlazione ξ in unità reticolari si ottiene al più |δ| ≲ ‖d‖ e^{−n/(2ξ)}, da moltiplicare per n³ blocchi. A scala reticolare (ξ = O(1) uniforme) l'ipotesi è falsa sulla traiettoria UV: vorrebbe dire massa fisica infinita. A scala fisica (ξ ≈ n/(mℓ)) il fattore e^{−mℓ/2} non decresce con j e resta n³‖d‖ con ‖d‖ = O(1) (Tabella 5): divergente; inoltre quell'ipotesi è il gap di massa uniforme, cioè la tesi (**circolare**).
- Ciò che rende piccola δ(s) è di altra natura: **conteggio delle dimensioni** (D è fatta di operatori irrilevanti, la cui sensibilità al settore è soppressa da potenze di 1/n) più la regolarità di F_k in ℓ. (H_sens) non segue da U e, con un ingresso, implica U: non è circolare, ma non è nemmeno più debole di ciò che vogliamo; è l'enunciato P_UV in forma differenziale.
- **Perché in Ising funziona e qui no [S].** Nelle fonti Ising di `cross-field/` (non riaperte) l'eccesso di energia è sommato lungo la normale a un'interfaccia che esiste fisicamente, a temperatura fissa, con lunghezza di correlazione O(1) in passi reticolari. Il twist SU(2) sulla traiettoria di scala non ha un'interfaccia localizzata: il vortice è spesso quanto la scatola.

## 3. Errore per blocco e sommabilità

- **Errore per blocco di D: O(1), non O(1/β) [N, gaussiano].** In unità reticolari S^eff differisce da Wilson per fattori fino a 4 al bordo della zona di Brillouin (max |g/w − 1| = 3,000) e ⟨d⟩ per blocco e componente vale 1,185 (s = 0) e 0,497 (s = 1). Il nucleo di D decade esponenzialmente (Tabella 4: fattore ≈ 6 per passo lungo gli assi), quindi D è locale, ma non piccola. «Area × errore per blocco» darebbe ≈ n²: non sommabile, e comunque non è un maggiorante dimostrato.
- **La differenza fra settori [N, gaussiano].** δ per blocco ≈ −0,28/n⁵ per componente con una direzione antiperiodica (rapporto δ/⟨d⟩ = 2,3·10⁻⁷ in modulo a n = 16). Totale: R_j(n) ≈ −C_j/n², con n²R_j(32) = −0,2759; −0,7698; −1,2036 per j = 1, 2, 3 direzioni antiperiodiche (limite non estrapolato). È una potenza, non un'esponenziale [S: il rapporto dei simboli è omogeneo di grado 2 ma non liscio in φ = 0, quindi i suoi coefficienti di Fourier decadono come |x|^{−5}; n³ · n^{−5} = n^{−2}].
- **Teoria interagente [S].** In più c'è lo spostamento dell'accoppiamento: β_eff = β_{j+1}/2 + c₀ + O(1/β), che per la Prop. 4 dà ε_j ≈ −c₀ ℓ ∂_ℓF_k / β_j = **O(1/β_j) = O(g²a_j)**, segno di c₀·(−∂_ℓF_k), non universale. Lungo n_j = 2^j n₀ a ℓ fisso: rapporto 2, Σ_{j≥J} ε_j ≈ 2ε_J. Se si assorbe c₀ nella scelta di β_j (linea «appaiata»), resta O(1/n_j²): rapporto 4. In entrambi i casi **sommabile, se vera**; non dimostrata.
- **Confronto con i modelli.** Gerarchico (`hierarchical-toy/`): linea non appaiata 2^{−j}, appaiata 16^{−j} [N]; il 16 è specifico della chiusura esatta. 2D esatto (qui, §4): ε_j β_j → costante, rapporto → 4 = β_{j+1}/β_j [N], cioè di nuovo O(1/β_j). Gaussiano 3D (qui): 4^{−j} [N] (non c'è accoppiamento da appaiare). Tutti coerenti con ε_j = O(1/β_j) + O(1/n_j²).
- **Avvertenza sulle costanti [S].** Alla soglia di U (F_k ≈ 3·10⁻³, ℓ ≈ 8, quindi β_j = n_j/2) il termine c₀ℓ|∂_ℓF_k|/β_j non è piccolo rispetto a F_k per n ≤ 8 se c₀ è di ordine 1; e la sola parte gaussiana è 2,3·10⁻² in modulo a n = 8 (negativa). La sommabilità asintotica non dà quindi, da sola, un ingresso con margine a n accessibili.

## 4. Verifiche numeriche [N] (double, nessun intervallo)

**A. Prototipo gaussiano 3D con vincolo di blocco (`gauss3d.py` → `out_gauss3d.txt`).** Stesso modello di `constrained-hessian/` (una componente di colore, carattere χ, blocco b = 2, vincolo Qa = A), riscritto da zero in forma di Bloch. Per ogni momento grosso φ calcolo la forma quadratica esatta G(φ) dell'azione effettiva (3×3, rango 2; residuo di gauge ≤ 3·10⁻¹⁴) e la confronto con Wilson grosso W(φ)/2 (β_j = β_{j+1}/2). Qui e^{−S^eff} = e^{Φ_χ} e^{−½AGA}, quindi l'incremento è ε^G = R − ΔΦ: ΔΦ = Φ_χ − Φ_0 è la costante di vuoto (i termini che avvolgono, già tabulati in `constrained-hessian/output_decay.txt`), R = ½[Σ_{griglia χ} − Σ′_{griglia 0}] log(det_T G / det_T(W/2)) è la risposta dei modi conservati (toroni esclusi: lì D = 0).

- *Controllo indipendente a tre vie.* Per esattezza del blocco, F^{nv}_χ(2n) − F^{nv}_χ(n) − R(n) + ΔΦ(2n) deve essere una costante (F^{nv} = differenza dei log-determinanti non vincolati, calcolata direttamente). Risultato: −0,693147181 = −log 2 a 9 cifre per n = 8…16 e per i tre tipi di carattere (a n = 4: scarto ≤ 5·10⁻⁷, compatibile con le cifre tabulate di ΔΦ). Questo conferma insieme la Prop. 1, il mio G e i ΔΦ di `constrained-hessian/`.

| n (grosso) | R, twist singolo | −ΔΦ, twist singolo | ε^G twist singolo | ε^G \|m\| = 2 | ε^G \|m\| = 3 | R per blocco |
|---|---|---|---|---|---|---|
| 4 | −2,722·10⁻¹ | +1,352·10⁻¹ | −1,370·10⁻¹ | −2,179·10⁻¹ | −2,229·10⁻¹ | −4,3·10⁻³ |
| 8 | −2,377·10⁻² | +3,99·10⁻⁴ | −2,337·10⁻² | −3,897·10⁻² | −3,999·10⁻² | −4,6·10⁻⁵ |
| 16 | −5,281·10⁻³ | +1,06·10⁻⁹ | −5,281·10⁻³ | −8,950·10⁻³ | −9,189·10⁻³ | −1,3·10⁻⁶ |
| 32 | −1,291·10⁻³ | (< 3·10⁻¹⁰, non tabulato) | −1,291·10⁻³ | −2,197·10⁻³ | −2,255·10⁻³ | −3,9·10⁻⁸ |

  Lettura: da n ≥ 6 l'incremento gaussiano è tutto risposta dei modi lunghi; n²·ε^G(32) = −1,32 (twist singolo). Il segno è negativo (favorevole a U) **a livello gaussiano soltanto**; l'integrando in s ha lo stesso segno e varia poco (n = 16: −1,136·10⁻³; −1,109·10⁻³; −1,083·10⁻³ a s = 0; ½; 1, per componente). Il modello gaussiano non è F_k vero (toroni e olonomie non sono gaussiani): la tabella misura la *struttura* del passo, non ε_j.

**B. SU(2) 2D esatto, non perturbativo (`step2d.py` → `out_step2d.txt`).** Toro n×n, decimazione esatta (kernel = delta sui link conservati, normalizzato), azione effettiva a una placchetta con coefficienti c_m(β′)⁴; taglia fisica fissa in 2D: β′ = 4β, n′ = 2n. Tutto è calcolabile: F, ⟨D⟩_{s,b}, δ per placchetta.

| linea | j | n | β | ε_j = F_{j+1} − F_j | ∫₀¹ dF/ds ds − ε_j | ε_j β_j | ε_{j−1}/ε_j | maggiorante di Bogoliubov |
|---|---|---|---|---|---|---|---|---|
| n²/β = 2 | 2 | 8 | 32 | +3,4330·10⁻³ | 2,9·10⁻⁹ | 0,1099 | 3,68 | 2,79·10⁻² |
| n²/β = 2 | 4 | 32 | 512 | +2,1880·10⁻⁴ | 5,8·10⁻¹¹ | 0,1120 | 3,99 | 1,76·10⁻³ |
| n²/β = 4 | 4 | 32 | 256 | +4,3306·10⁻⁵ | 1,2·10⁻¹¹ | 0,0111 | 3,93 | 6,20·10⁻³ |
| n²/β = 1 | 3 | 16 | 256 | +9,7509·10⁻⁴ | 2,7·10⁻¹⁰ | 0,2496 | 3,99 | 2,51·10⁻³ |

  Lettura: (i) identità di interpolazione verificata (scarto ≤ 4·10⁻⁷, dato dalla quadratura); (ii) ogni placchetta contribuisce lo stesso δ ≈ ε/n² (Prop. 3; qui non ci sono affatto supporti che avvolgono, eppure ε ≠ 0); (iii) ε_j ≈ c(ℓ)/β_j; (iv) il segno qui è positivo, e a n = 2 → 4 su una linea cambia: nessun segno universale (come nel gerarchico); (v) il maggiorante di Bogoliubov è corretto ma 8–140 volte più grande; (vi) la deviazione standard di d per placchetta è ≈ 0,63/β, e (volume) × sd resta O(1): la piccolezza di ε viene dalla sensibilità al settore (≈ 0,18/n² in rapporto a sd, sulla linea n²/β = 2), non dalla piccolezza di D.

Non ho usato il modello a fette 2×2 di `coarse-cert/`: lì l'azione effettiva di un blocco vero non è calcolabile in forma chiusa.

## 5. Verdetto

- **Dimostrato [D] (non rivisto):** Prop. 1 (identità, con le ipotesi K1–K2); Prop. 2 (concavità, limiti a due lati, perdita di volume agli estremi); Prop. 3 (covarianza, equidistribuzione, assenza del collare); Prop. 4 (resto = derivata di F_k negli accoppiamenti); l'implicazione (H_sens) ⇒ ε_j ≤ e_j + termini che avvolgono.
- **Numerico [N]:** struttura ε^G = R − ΔΦ nel gaussiano 3D con controllo a tre vie (costante −log 2 a 9 cifre); R ≈ −C/n²; D per blocco O(1); caso 2D esatto con ε_j β_j → costante.
- **Euristico [S]:** ε_j = O(1/β_j) per Wilson 3D; rapporto 2 (o 4 con β appaiato); la prova della legge n^{−2} gaussiana per somma di Poisson è solo abbozzata.
- **Aperto [C]:** (H_sens) per Wilson 3D, cioè un maggiorante della sensibilità al settore degli operatori di D lungo l'interpolazione; il controllo dei supporti che avvolgono oltre il livello gaussiano (punti 1–4 di `constrained-hessian/` §4); ingresso con margine, copertura, N. **U resta aperto.**
- **Il lemma dà un passo vero?** In tre regimi sì, ma nessuno è quello che serve: (1) 2D, dove tutto è esatto; (2) livello gaussiano, dove ε^G = O(n^{−2}) si può dimostrare con costanti (primo lemma naturale: la legge di potenza di R per somma di Poisson, più il Teorema 3 di `constrained-hessian/` per ΔΦ); (3) accoppiamento forte / scatola grande in unità reticolari, dove ξ = O(1) e δ è esponenzialmente piccola — ma è il lato grosso, già coperto. Sulla traiettoria UV a ℓ fisso il lemma **ricade nell'ostacolo**: il suo contenuto è il resto R, e R è P_UV.
- **Che cosa cambia per il programma.** (a) Abbandonare la formulazione «errore d'area»: l'invariante è volume × sensibilità, e la sensibilità per blocco deve essere o(n^{−3}). (b) Il bersaglio giusto è una **stima di Lipschitz di F_k negli accoppiamenti irrilevanti**, a taglia fisica fissa: |∂F_k/∂λ_i| ≤ C_i n^{−(Δ_i − 3)} per un operatore di dimensione Δ_i > 3 (e |∂F_k/∂β| ≤ C/β). (c) Il termine dominante atteso, c₀ℓ∂_ℓF_k/β_j, è misurabile con Monte Carlo (∂F_k/∂β a n fisso) e c₀ è calcolabile a un loop: un controllo [N] economico dell'ordine di grandezza di ε_j a n = 4…8, prima di ogni tentativo di prova.
- **Limiti.** Non rivisto; fonti esterne non riaperte; (K3) verificata solo per la media di Bałaban lineare descritta sopra; il gaussiano ignora toroni, Jacobiani non lineari e grandi campi; le costanti c₀ e ∂_ℓF_k non sono state stimate.

## File e riproduzione

- `gauss3d.py` → `out_gauss3d.txt` (≈ 35 s): Tabelle 1–5 (risposta R, controllo a tre vie, ε^G per settore, località del nucleo di D, taglia di D per blocco). Legge `../constrained-hessian/output_decay.txt`.
- `step2d.py` → `out_step2d.txt` (≈ 5 s): quattro linee a taglia fisica fissa in 2D.
- `run_all.sh`: esegue entrambi (3 thread).

```sh
cd stability-step && ./run_all.sh
```

---

## English version

# STB — The "one-step stability lemma": exact formula, what really cancels, what remains

Agent: Claude (Fable), 11 Dec 2026. Written only in `stability-step/`; laptop, ≤ 3 threads, `.venv/bin/python`; no workstation, commits or installs. **Review status: not reviewed.**
Labels: **[D]** proved here (proof written below) · **[C]** open or assumed · **[N]** numerical, double precision, no intervals · **[S]** heuristic · **[K]** source. Sources: I read repository files only (`cross-field/`, `constrained-hessian/`, `hierarchical-toy/`, `uv-twist-bound/`, `nucleus-state/`); I **did not reopen** the Ising sources cited in `cross-field/` (used only through that summary). No new certificate; U remains open.

## 0. Outcome, in plain words

The lemma proposed in `cross-field/` says: going from one lattice to the next, the twist free energy changes by a quantity that is a difference of two expectations (twisted sector minus normal sector); once the common local pieces cancel, only something concentrated "near the twist" should remain, hence an error proportional to an area.

1. **The formula is exact [D]** (§1), under minimal hypotheses on the blocking kernel.
2. **The picture "only a collar near the twist remains" is wrong [D]** (§2). The twist sits nowhere: its position is a gauge choice. Therefore **every block of the lattice contributes exactly the same amount** to the difference. There is no area term: the difference is (volume) × (sector sensitivity of a local observable). The cancellation by local conjugation is true but concerns the *functions* (activities), not the *expectations*; the whole difficulty ends up in the remainder R that the lemma placed among its hypotheses.
3. **The remaining term is not exponentially small, it is a power [N]** (§4). In the 3D Gaussian prototype the "wrapping" piece is ~10⁻¹⁰ at n = 16, but the long-mode response is −1.32/n² (single twist): 5·10⁻³ in modulus at n = 16, above the U threshold (3.28·10⁻³) up to n ≈ 20. In the exact (non-perturbative) 2D case the increment is ≈ c/β_j.
4. **Summability [S, N in the models]** (§3): the expected order in 3D is ε_j = O(1/β_j) (ratio 2 per doubling), or O(1/n_j²) (ratio 4) if the O(1) shift of β is absorbed; in both cases the series converges. But "area × per-block error" is **not** the right estimate: the per-block error of D is O(1) in lattice units [N], and area × O(1) = n² diverges.
5. **Verdict** (§5): the lemma, as stated, **falls back into the obstacle**: its hypothesis R ≤ C n^{−ω} is exactly the non-extensive infrared stability (H2 of `constrained-hessian/` §4, i.e. P_UV). But the obstacle changes shape in a useful way: not "area error versus volume error" but **"volume × sector sensitivity"**, and the sensitivity is a derivative of F_k with respect to couplings. Proved: the identity, the concavity bounds, equidistribution, the response formula. No upper bound on ε_j for 3D Wilson is proved.

## 1. The exact formula [D]

**Setting.** Fine torus Λ_{j+1} (doubled sides), coarse torus Λ_j. Sectors in the sign formulation: B is a closed ±1-valued 2-cochain (B = 1: sector 0; B with odd pairing on a coordinate 2-torus: sector k), S^W_B(U) = β Σ_p (1 − ½ B_p tr U_p). The configuration space (the links) is **the same** in both sectors and the reference measure is Haar: this is the common normalization.

**Kernel.** K(V, U) ≥ 0 measurable, V on coarse links, with (K1) ∫ dV K(V, U) = 1 for every U; (K2) K > 0 and continuous (e.g. a heat kernel around the Bałaban average), so that S^eff is finite and continuous; (K3) centre covariance: for every choice of signs η on coarse links there is η̂ on fine links with K(ηV, η̂U) = K(V, U) (for the Bałaban average: flipping the coarse link (y, μ) = flipping the 4 fine links crossing the face between blocks B(y) and B(y + 2e_μ); those links enter no other average); (K4) covariance under coarse-lattice translations.

**Definitions.** e^{−S^eff_{j,B}(V)} := ∫ dU K(V, U) e^{−S^W_{j+1,B̂}(U)}, with B̂ the lift of B (a representative of the same class; by (K3) the choice is immaterial, see §2). D_B := S^eff_{j,B} − S^W_{j,B}, S_{s,B} := S^W_{j,B} + s D_B, Z_B(s) := ∫ dV e^{−S_{s,B}}, ⟨·⟩_{s,B} the corresponding expectation, F(s) := −log Z_k(s)/Z_0(s).

**Proposition 1 (interpolation) [D].** Under (K1)–(K2): F(0) = F_{k,j}, F(1) = F_{k,j+1}, and
F_{k,j+1} − F_{k,j} = ∫₀¹ (⟨D_k⟩_{s,k} − ⟨D_0⟩_{s,0}) ds.
*Proof.* Z_B(1) = ∫dV∫dU K e^{−S^W_{j+1}} = Z_{B̂,j+1} by Fubini and (K1); Z_B(0) = Z_{B,j}. D_B is continuous on a compact set, so one differentiates under the integral: d/ds(−log Z_B(s)) = ⟨D_B⟩_{s,B}. ∎
Note: D_B contains an extensive constant (vacuum energy), which matters in the difference only if it differs between sectors; it need not be separated.

**Proposition 2 (concavity; endpoint bounds lose a volume) [D].** d/ds ⟨D_B⟩_{s,B} = −Var_{s,B}(D_B) ≤ 0. Hence
⟨D_k⟩_{1,k} − ⟨D_0⟩_{0,0} ≤ F_{k,j+1} − F_{k,j} ≤ ⟨D_k⟩_{0,k} − ⟨D_0⟩_{1,0},
and the right-hand bound equals [⟨D_k⟩_{0,k} − ⟨D_0⟩_{0,0}] + ∫₀¹ Var_{s,0}(D_0) ds. The second term is the variance of an extensive quantity: it grows with the volume. **The cancellation between sectors needs the same s**; endpoint Gibbs–Bogoliubov bounds are useless. [N]: in the Gaussian prototype ⟨d⟩_{s=0} − ⟨d⟩_{s=1} = 0.687 per block and component (Table 5): loss ≈ 0.69·n³.

## 2. What cancels [D] and what does not

**Proposition 3 (covariance and equidistribution) [D].** Under (K1)–(K4):
(a) S^W_B(ηV) = S^W_{B·dη}(V) and S^eff_B(ηV) = S^eff_{B·dη}(V); hence Z_B(s) and ⟨D_B⟩_{s,B} depend only on the class [B].
(b) Let D_B = Σ_x d_x(·; B) be any covariant decomposition (d_x(V; B) = d_0(τ_{−x}V; τ_{−x}B), d_0(ηV; B) = d_0(V; B·dη)). Then ⟨d_x(·; B)⟩_{s,B} **does not depend on x**, and
⟨D_k⟩_{s,k} − ⟨D_0⟩_{s,0} = |Λ_j| · δ(s), δ(s) := ⟨d_0(·; B)⟩_{s,B} − ⟨d_0(·; 1)⟩_{s,1},
where B is any representative; in particular one may take B = 1 on the whole support of d_0 if that support contains no 2-cycle with odd pairing (i.e. does not wrap the torus in the twist plane).
*Proof.* (a) For Wilson it is the direct computation tr((ηV)_p) = (dη)_p tr V_p. For S^eff: change variables U → η̂U, use (K3) and S^W_{B̂}(η̂U) = S^W_{B̂·dη̂}(U); B̂·dη̂ is a lift of B·dη. The change V → ηV preserves Haar. (b) τ_{−x}B is cohomologous to B (translations act trivially on H²(T³; Z₂)), so τ_{−x}B = B·dη; by (K4) and (a), ⟨d_x(·; B)⟩_{s,B} = ⟨d_0(·; τ_{−x}B)⟩_{s,τ_{−x}B} = ⟨d_0(·; B)⟩_{s,B}. ∎

**Consequences.**
- **There is no collar [D].** In a fixed representative the *functions* d_x(·; B) and d_x(·; 1) differ only for x near the sign stack; but the difference of *expectations* is the same for every x, however far from the stack. The lemma's hypothesis "activity differences vanish off a collar and on contractible supports" is true (for any covariant expansion) but localizes nothing: it holds for *all* non-wrapping supports, collar included (just move the stack). What remains is (i) supports wrapping the torus and (ii) the term δ(s) for each of the |Λ_j| = n³ blocks.
- **Equivalent form of an area bound [D].** "|difference| ≤ C · area · e" with area = n² is equivalent to |δ(s)| ≤ C e/n: a bound on the **sector sensitivity of a local observable**, not a locality property.
- **Proposition 4 (response = coupling derivative) [D].** If D_B = Σ_i δλ_i O_{i,B} with covariant, translation-invariant O_i, then dF/ds = Σ_i δλ_i ∂F_k/∂λ_i (derivatives of F_k evaluated on the interpolated action). For the Wilson term at s = 0: ∂F_k/∂β = ⟨E⟩_k − ⟨E⟩_0 = −(ℓ/β) ∂_ℓ F_k(n, ℓ) at fixed n. So the lemma's remainder R **is** the dependence of F_k on the (irrelevant and coupling) terms of the action: it is hypothesis H2 of `constrained-hessian/` §4, rewritten.

**The minimal hypothesis, and the circularity question.**
- (H_sens) [C]: for the local terms of D, |δ(s)| ≤ e_j / n_j³ uniformly in s ∈ [0, 1], with Σ_j e_j small. Then ε_j ≤ e_j + (wrapping supports) [D, from Props. 1 and 3].
- **Exponential decay of correlations is not enough, at any scale [D for the counting, S for the scales].** With correlation length ξ in lattice units one gets at best |δ| ≲ ‖d‖ e^{−n/(2ξ)}, to be multiplied by n³ blocks. At lattice scale (uniform ξ = O(1)) the hypothesis is false on the UV trajectory: it would mean infinite physical mass. At physical scale (ξ ≈ n/(mℓ)) the factor e^{−mℓ/2} does not decrease with j and one is left with n³‖d‖, ‖d‖ = O(1) (Table 5): divergent; moreover that hypothesis is the uniform mass gap, i.e. the thesis (**circular**).
- What makes δ(s) small is of a different nature: **dimension counting** (D consists of irrelevant operators, whose sector sensitivity is suppressed by powers of 1/n) plus regularity of F_k in ℓ. (H_sens) does not follow from U and, with an entry point, implies U: it is not circular, but it is not weaker than what we want either; it is P_UV in differential form.
- **Why it works for Ising and not here [S].** In the Ising sources of `cross-field/` (not reopened) the excess energy is summed along the normal to an interface that physically exists, at fixed temperature, with correlation length O(1) in lattice spacings. The SU(2) twist on the scaling trajectory has no localized interface: the vortex is as thick as the box.

## 3. Per-block error and summability

- **Per-block error of D: O(1), not O(1/β) [N, Gaussian].** In lattice units S^eff differs from Wilson by factors up to 4 at the Brillouin-zone edge (max |g/w − 1| = 3.000) and ⟨d⟩ per block and component is 1.185 (s = 0) and 0.497 (s = 1). The kernel of D decays exponentially (Table 4: factor ≈ 6 per step along the axes), so D is local, but not small. "Area × per-block error" would give ≈ n²: not summable, and in any case not a proved bound.
- **The difference between sectors [N, Gaussian].** δ per block ≈ −0.28/n⁵ per component with one antiperiodic direction (ratio δ/⟨d⟩ = 2.3·10⁻⁷ in modulus at n = 16). Total: R_j(n) ≈ −C_j/n², with n²R_j(32) = −0.2759; −0.7698; −1.2036 for j = 1, 2, 3 antiperiodic directions (limit not extrapolated). It is a power, not an exponential [S: the symbol ratio is homogeneous of degree 2 but not smooth at φ = 0, so its Fourier coefficients decay as |x|^{−5}; n³ · n^{−5} = n^{−2}].
- **Interacting theory [S].** In addition there is the coupling shift: β_eff = β_{j+1}/2 + c₀ + O(1/β), which by Prop. 4 gives ε_j ≈ −c₀ ℓ ∂_ℓF_k / β_j = **O(1/β_j) = O(g²a_j)**, with the sign of c₀·(−∂_ℓF_k), not universal. Along n_j = 2^j n₀ at fixed ℓ: ratio 2, Σ_{j≥J} ε_j ≈ 2ε_J. If c₀ is absorbed in the choice of β_j ("matched" line), O(1/n_j²) remains: ratio 4. In both cases **summable, if true**; not proved.
- **Comparison with the models.** Hierarchical (`hierarchical-toy/`): unmatched line 2^{−j}, matched 16^{−j} [N]; the 16 is specific to the exact closure. Exact 2D (here, §4): ε_j β_j → constant, ratio → 4 = β_{j+1}/β_j [N], i.e. again O(1/β_j). 3D Gaussian (here): 4^{−j} [N] (no coupling to match). All consistent with ε_j = O(1/β_j) + O(1/n_j²).
- **Caveat on constants [S].** At the U threshold (F_k ≈ 3·10⁻³, ℓ ≈ 8, hence β_j = n_j/2) the term c₀ℓ|∂_ℓF_k|/β_j is not small compared with F_k for n ≤ 8 if c₀ is of order 1; and the Gaussian part alone is 2.3·10⁻² in modulus at n = 8 (negative). Asymptotic summability therefore does not, by itself, give an entry point with margin at accessible n.

## 4. Numerical checks [N] (double precision, no intervals)

**A. 3D Gaussian prototype with block constraint (`gauss3d.py` → `out_gauss3d.txt`).** Same model as `constrained-hessian/` (one colour component, character χ, block b = 2, constraint Qa = A), rewritten from scratch in Bloch form. For each coarse momentum φ I compute the exact quadratic form G(φ) of the effective action (3×3, rank 2; gauge residual ≤ 3·10⁻¹⁴) and compare it with coarse Wilson W(φ)/2 (β_j = β_{j+1}/2). Here e^{−S^eff} = e^{Φ_χ} e^{−½AGA}, so the increment is ε^G = R − ΔΦ: ΔΦ = Φ_χ − Φ_0 is the vacuum constant (the wrapping terms, already tabulated in `constrained-hessian/output_decay.txt`), R = ½[Σ_{grid χ} − Σ′_{grid 0}] log(det_T G / det_T(W/2)) is the response of the retained modes (torons excluded: D = 0 there).

- *Independent three-way check.* By exactness of blocking, F^{unc}_χ(2n) − F^{unc}_χ(n) − R(n) + ΔΦ(2n) must be a constant (F^{unc} = difference of unconstrained log-determinants, computed directly). Result: −0.693147181 = −log 2 to 9 digits for n = 8…16 and for the three character types (at n = 4: deviation ≤ 5·10⁻⁷, compatible with the tabulated digits of ΔΦ). This confirms at once Prop. 1, my G, and the ΔΦ of `constrained-hessian/`.

| n (coarse) | R, single twist | −ΔΦ, single twist | ε^G single twist | ε^G \|m\| = 2 | ε^G \|m\| = 3 | R per block |
|---|---|---|---|---|---|---|
| 4 | −2.722·10⁻¹ | +1.352·10⁻¹ | −1.370·10⁻¹ | −2.179·10⁻¹ | −2.229·10⁻¹ | −4.3·10⁻³ |
| 8 | −2.377·10⁻² | +3.99·10⁻⁴ | −2.337·10⁻² | −3.897·10⁻² | −3.999·10⁻² | −4.6·10⁻⁵ |
| 16 | −5.281·10⁻³ | +1.06·10⁻⁹ | −5.281·10⁻³ | −8.950·10⁻³ | −9.189·10⁻³ | −1.3·10⁻⁶ |
| 32 | −1.291·10⁻³ | (< 3·10⁻¹⁰, not tabulated) | −1.291·10⁻³ | −2.197·10⁻³ | −2.255·10⁻³ | −3.9·10⁻⁸ |

  Reading: from n ≥ 6 the Gaussian increment is all long-mode response; n²·ε^G(32) = −1.32 (single twist). The sign is negative (favourable to U) **at the Gaussian level only**; the s-integrand has the same sign and varies little (n = 16: −1.136·10⁻³; −1.109·10⁻³; −1.083·10⁻³ at s = 0; ½; 1, per component). The Gaussian model is not the true F_k (torons and holonomies are not Gaussian): the table measures the *structure* of the step, not ε_j.

**B. Exact, non-perturbative 2D SU(2) (`step2d.py` → `out_step2d.txt`).** n×n torus, exact decimation (kernel = delta on retained links, normalized), one-plaquette effective action with coefficients c_m(β′)⁴; fixed physical size in 2D: β′ = 4β, n′ = 2n. Everything is computable: F, ⟨D⟩_{s,b}, δ per plaquette.

| line | j | n | β | ε_j = F_{j+1} − F_j | ∫₀¹ dF/ds ds − ε_j | ε_j β_j | ε_{j−1}/ε_j | Bogoliubov upper bound |
|---|---|---|---|---|---|---|---|---|
| n²/β = 2 | 2 | 8 | 32 | +3.4330·10⁻³ | 2.9·10⁻⁹ | 0.1099 | 3.68 | 2.79·10⁻² |
| n²/β = 2 | 4 | 32 | 512 | +2.1880·10⁻⁴ | 5.8·10⁻¹¹ | 0.1120 | 3.99 | 1.76·10⁻³ |
| n²/β = 4 | 4 | 32 | 256 | +4.3306·10⁻⁵ | 1.2·10⁻¹¹ | 0.0111 | 3.93 | 6.20·10⁻³ |
| n²/β = 1 | 3 | 16 | 256 | +9.7509·10⁻⁴ | 2.7·10⁻¹⁰ | 0.2496 | 3.99 | 2.51·10⁻³ |

  Reading: (i) interpolation identity verified (deviation ≤ 4·10⁻⁷, set by the quadrature); (ii) every plaquette contributes the same δ ≈ ε/n² (Prop. 3; here there are no wrapping supports at all, yet ε ≠ 0); (iii) ε_j ≈ c(ℓ)/β_j; (iv) the sign here is positive, and at n = 2 → 4 on one line it changes: no universal sign (as in the hierarchical model); (v) the Bogoliubov bound is correct but 8–140 times larger; (vi) the standard deviation of d per plaquette is ≈ 0.63/β, and (volume) × sd stays O(1): the smallness of ε comes from sector sensitivity (≈ 0.18/n² relative to sd, on the line n²/β = 2), not from smallness of D.

I did not use the 2×2 slice model of `coarse-cert/`: there the effective action of a genuine block is not computable in closed form.

## 5. Verdict

- **Proved [D] (not reviewed):** Prop. 1 (identity, under K1–K2); Prop. 2 (concavity, two-sided bounds, volume loss at the endpoints); Prop. 3 (covariance, equidistribution, absence of a collar); Prop. 4 (remainder = derivative of F_k in the couplings); the implication (H_sens) ⇒ ε_j ≤ e_j + wrapping terms.
- **Numerical [N]:** structure ε^G = R − ΔΦ in the 3D Gaussian model with three-way check (constant −log 2 to 9 digits); R ≈ −C/n²; D per block O(1); exact 2D case with ε_j β_j → constant.
- **Heuristic [S]:** ε_j = O(1/β_j) for 3D Wilson; ratio 2 (or 4 with matched β); the proof of the Gaussian n^{−2} law by Poisson summation is only sketched.
- **Open [C]:** (H_sens) for 3D Wilson, i.e. an upper bound on the sector sensitivity of the operators in D along the interpolation; control of wrapping supports beyond the Gaussian level (items 1–4 of `constrained-hessian/` §4); entry with margin, coverage, N. **U remains open.**
- **Does the lemma give a true step?** In three regimes yes, but none is the one needed: (1) 2D, where everything is exact; (2) Gaussian level, where ε^G = O(n^{−2}) can be proved with constants (natural first lemma: the power law of R by Poisson summation, plus Theorem 3 of `constrained-hessian/` for ΔΦ); (3) strong coupling / large box in lattice units, where ξ = O(1) and δ is exponentially small — but that is the coarse side, already covered. On the UV trajectory at fixed ℓ the lemma **falls back into the obstacle**: its content is the remainder R, and R is P_UV.
- **What changes for the programme.** (a) Drop the "area error" formulation: the invariant is volume × sensitivity, and the per-block sensitivity must be o(n^{−3}). (b) The right target is a **Lipschitz bound for F_k in the irrelevant couplings** at fixed physical size: |∂F_k/∂λ_i| ≤ C_i n^{−(Δ_i − 3)} for an operator of dimension Δ_i > 3 (and |∂F_k/∂β| ≤ C/β). (c) The expected leading term, c₀ℓ∂_ℓF_k/β_j, can be measured by Monte Carlo (∂F_k/∂β at fixed n) and c₀ can be computed at one loop: a cheap [N] check of the order of magnitude of ε_j at n = 4…8, before any attempt at a proof.
- **Limits.** Not reviewed; external sources not reopened; (K3) verified only for the linear Bałaban average described above; the Gaussian model ignores torons, non-linear Jacobians and large fields; the constants c₀ and ∂_ℓF_k were not estimated.

## Files and reproduction

- `gauss3d.py` → `out_gauss3d.txt` (≈ 35 s): Tables 1–5 (response R, three-way check, ε^G per sector, locality of the kernel of D, size of D per block). Reads `../constrained-hessian/output_decay.txt`.
- `step2d.py` → `out_step2d.txt` (≈ 5 s): four lines at fixed physical size in 2D.
- `run_all.sh`: runs both (3 threads).

```sh
cd stability-step && ./run_all.sh
```
