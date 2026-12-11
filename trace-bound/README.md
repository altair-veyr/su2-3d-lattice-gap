# TRB — Il maggiorante uniforme delle tracce termiche (pezzo (a) dell'argomento di compattezza)

> **Nota del referee (RTB, GPT, 11 dic): corretto con correzioni** (`review-trace-bound/`; `check_free.py` rieseguito dal coordinatore: identico). Confermati [D] la compattezza sotto (TB), i pesi 4/2/1, il nuovo minorante neutro, la formula per B sotto (Bal). **Dal testo di Bałaban (CMP 1985):** il controllo della partizione rinormalizzata è bilaterale; restano da dimostrare il controllo del difetto del controtermine e l'applicabilità ai tori anisotropi per tutti i passi. Numerica riprodotta (0,720 / 2,608 / 6,067; ordine 2,001). La finitezza di B lascia P3 aperto.

> **Referee note (RTB, GPT, 11 Dec): correct with corrections** (`check_free.py` rerun: identical). Bałaban (CMP 1985) controls the renormalised partition function two-sidedly; the counterterm defect and anisotropic tori for all spacings remain to be shown. P3 open.


*English version below: [English version](#english-version).* Claude Opus 5.5, 11 dic 2026. **Non rivisto.**
Etichette: **[D]** dimostrato qui (deduzione locale, non rivista); **[C]** aperto / condizionale; **[N]** numerico (double);
**[S]** stima o modello; **[K]** letteratura (qui solo tramite i riassunti di `lit-balaban-twist/`, `lemma-N/`: le fonti **non** sono state
riaperte in questa sessione). File: `free_trace.py` → `out_free_trace.txt` (< 1 s, 1 thread:
`.venv/bin/python trace-bound/free_trace.py > trace-bound/out_free_trace.txt`).

## 0. In breve
1. **Enunciato [D].** Per ogni fetta S (n×n, 2n×n, 2n×2n in unità di passo; lati fisici ℓ, 2ℓ; telescopio di durata t = na = ℓ) e ogni
   tempo fisico u < t: **(TB)** sup_a Q_a^S(u) ≤ B, Q_a^S(u) = Tr(T_a^{u/a})/λ_max^{u/a} = Tr e^{−uH_a}. Ogni settore elettrico e ha
   Tr(P_e e^{−uH_a}) ≤ Q_a(u), quindi basta il maggiorante sulla traccia **totale**, cioè sul toro **periodico** S×u.
2. **Deduzione di compattezza [D].** Verificata: code, sottolimiti su [0,∞], recupero delle tracce a t e 2t, W ≤ Σw_iA_i^ch, Δ⁰ ≤ 2Σw⁰_iA_i^0.
   Due precisazioni minori (tempo reticolare u_a, pesi di Δ⁰), §1.
3. **Riformulazione senza λ_max [D].** log Q_a(u) ≤ D_a(u) ≤ 2 log Q_a(u), con D_a(u) = 2 log Z_a(S×u) − log Z_a(S×2u) (difetto di Rényi-2
   temporale del toro periodico). **(TB) ⇔ sup_a D_a(u) < ∞.** Il termine di vuoto estensivo si cancella esattamente (S×2u ha il doppio dei siti).
4. **È vero? [N, S].** Gluoni liberi su reticolo: Q_a(u) converge al continuo (dall'alto, circa O(a²)); a u = t/2: log Q = 0,72 / 2,61 / 6,07 sulle
   tre fette (Q ≈ 433 nel continuo); con massa mℓ = 12: log Q ≤ 0,133. Nella teoria confinante (scatola ℓ√σ ≈ 2,6, u > 1/T_c) B dovrebbe essere ≈ 1 [S].
5. **Strada [D sotto (Bal)].** Se la stabilità UV di Bałaban dà |log Z_a(Λ) + E_a·N_a(Λ)| ≤ K(Λ) uniformemente nel passo sul toro periodico Λ,
   allora **B = exp(2K(S×u) + K(S×2u))**. Basta un errore **O(volume) = O(1)** a volume fisico fisso: niente cancellazione fra settori,
   niente twist magnetici, nessuna precisione.
6. **Verdetto.** Il pezzo (a) è **davvero separato** dall'ostacolo comune ed è a distanza di *verifica di letteratura* (geometria dei tori,
   tutti i passi a, forma del controtermine in Bałaban). Ma **non avvicina (C)**: dà struttura spettrale ai punti limite, non piccolezza; P3
   resta interamente l'ostacolo comune.

## 1. Enunciato preciso e verifica della deduzione [D]

**Impostazione.** Fetta S periodica di N_x×N_y siti (passo a, lati fisici ℓ_x = N_x a, ℓ_y = N_y a). T_a = matrice di trasferimento di Wilson
sullo spazio gauge-invariante L²(SU(2)^{link})^{G}; T_a > 0 e di classe traccia (Tr T_a^m = Z_a(S × ma) < ∞). Il nucleo è continuo e
strettamente positivo, quindi T_a migliora la positività: **λ_max è semplice**, l'autovettore è positivo, dunque invariante per il centro, nel
settore e = 0 (Perron–Frobenius). H_a = −a⁻¹ log(T_a/λ_max) ≥ 0, autovalore 0 semplice (il vuoto). I quattro settori elettrici e ∈ ℤ₂²
(autovalori delle trasformazioni di centro Ω^k) hanno proiettori P_e = ¼Σ_k χ_e(k)Ω^k che commutano con T_a; un twist temporale k del
telescopio è Z_k = Tr(Ω^k T^n) ('t Hooft). Per u ∈ aℕ:

  Q_a^e(u) := Tr(P_e e^{−uH_a}) = Tr(P_e T_a^{u/a}) / λ_max^{u/a},  Q_a(u) = Σ_e Q_a^e(u) = Z_a(S×u)/λ_max^{u/a},

con λ_max^{m} = lim_M Z_a(S×Ma)^{m/M} («Z del vuoto»). Per u generico si usa u_a := a⌊u/a⌋ ≤ u.

**Enunciato (TB).** *Per la fetta S a taglia fisica fissa e un tempo fisico u < t esiste B < ∞ con Q_a(u_a) ≤ B per ogni passo a ammesso.*
Poiché 0 ≤ Q_a^e ≤ Q_a, (TB) dà lo stesso B per ogni settore, e viceversa la versione per settori dà 4B per la totale. Q_a è decrescente
nel tempo (H_a ≥ 0), quindi Q_a(v) ≤ B per ogni v ≥ u_a.

**Code [D].** Misura spettrale pesata μ_a^e := Σ_{j ∈ settore e} e^{−u_a E_j} δ_{E_j} su [0,∞), massa Q_a^e(u_a) ≤ B. Allora
Σ_{E_j>R} e^{−t_a E_j} = ∫_{(R,∞)} e^{−(t_a−u_a)E} dμ_a^e ≤ B e^{−(t_a−u_a)R} ≤ B e^{−(t_a−u)R}. Precisazione: la formula del README di
`compactness-argument/` con u al posto di u_a è corretta perché u_a ≤ u (serve t_a > u, vero per a piccolo).

**Sottolimiti [D].** Le μ_a^e, prolungate a misure su [0,∞] compatto con massa ≤ B, sono relativamente compatte per la topologia debole*
(Banach–Alaoglu / Prokhorov su compatto); con un'estrazione diagonale si estraggono insieme i 4 settori, le 3 fette e una lista numerabile di
taglie.

**Recupero delle tracce a t e 2t [D].** f_a(E) = e^{−(t_a−u_a)E}, prolungata con f_a(∞) = 0, converge **uniformemente** su [0,∞] a
f(E) = e^{−(t−u)E} perché t_a − u_a → t − u > 0 (|e^{−cE} − e^{−c′E}| ≤ |c − c′|/(e·min(c,c′))). Quindi ∫f_a dμ_a → ∫f dμ; la massa
eventualmente finita in ∞ non conta (f(∞) = 0). Idem con 2t_a − u_a. Il vuoto: μ_a^0 ≥ δ_0 per ogni a, quindi μ^0 − δ_0 ≥ 0 e le tracce
eccitate A^0(t) = ∫e^{−(t−u)E} d(μ^0 − δ_0), A^ch(t) = Σ_{e≠0}∫e^{−(t−u)E}dμ^e sono limiti delle corrispondenti quantità al passo a (anche se
livelli eccitati tendono a 0: allora finiscono in A^0, non nel vuoto).

**U e N [D].** Con p₀ = Tr(P₀T^n)/Tr(T^n) = (1 + A^0)/(1 + A^0 + A^ch): −log p₀ = log(1 + A^ch/(1+A^0)) ≤ A^ch, dunque **W ≤ Σ_i w_i A_i^ch**
(w = 8, 4, 2). Per il neutro, d⁰ = 2 log(1+A^0(t)) − log(1+A^0(2t)) ≤ 2A^0(t), dunque **Δ⁰ ≤ 2Σ_i w⁰_i A_i^0** con i pesi di Δ⁰,
w⁰ = (4, 2, 1) (`coarse-cert/` §4.1). Precisazione: se in `compactness-argument/` w indica (8, 4, 2), la disuguaglianza scritta lì è vera ma
lasca di un fattore 2 (la forma ottimale è Δ⁰ ≤ Σ_i w_i A_i^0).

**Che cosa aggiunge (TB) [D].** P1–P2 per i dati scalari W, e^{−Δ⁰} sono automatiche anche senza B. (TB) aggiunge: (i) tracce A(t) finite e
uniformemente limitate (senza B, A^0 potrebbe esplodere); (ii) i punti limite sono **trasformate di Laplace di misure positive** in ogni settore
(log-convessità, monotonia nel tempo, Rényi-2 come funzionale continuo), utilizzabili in un argomento per assurdo sul limite. **Non** dà alcuna
piccolezza: P3 non è toccato.

**Riformulazione senza λ_max [D].** Poiché e^{−2uE} ≤ e^{−uE} e il vuoto pesa 1: 1 ≤ Q(2u) ≤ Q(u). Quindi
  log Q_a(u) ≤ D_a(u) := 2 log Q_a(u) − log Q_a(2u) = 2 log Z_a(S×u) − log Z_a(S×2u) ≤ 2 log Q_a(u)
(λ_max si cancella: 2·(u/a) − 2u/a = 0). **(TB) ⇔ sup_a D_a(u) < ∞** (con B = e^{sup D}). È l'osservazione di `compactness-argument/`
(«difetto temporale pieno»), qui resa come equivalenza. Lo stesso trucco nel settore neutro migliora il minorante di `lemma-N/`:
**log(1 + A^0(t)) ≤ d⁰** (oltre a log(1 + 2A/(1+A²)) ≤ d⁰, che per A > 1 non è monotono).

## 2. È vero? [N, S]

**Densità degli stati [S].** In 2+1 dimensioni, un gas di gluoni liberi in area A ha entropia ~ A T² ed energia ~ A T³, quindi
log ρ(E) ≈ c (A E²)^{1/3} e log Tr e^{−uH} ≈ N_c ζ(3) A /(2π u²) (Stefan–Boltzmann, N_c = 3 colori, una polarizzazione): **finita per ogni
u > 0**, ma grande se u ≪ ℓ. Il controllo `SB check` di `out_free_trace.txt` (u = 0,1: 51,9 contro 57,4; u = 0,05: 222 contro 230) lo
conferma [N]. In volume infinito una teoria confinante ha crescita di Hagedorn ρ ~ e^{E/T_H} e la traccia divergerebbe per u < 1/T_H; in
volume finito la crescita satura sul gas di gluoni, quindi la traccia resta finita, ma è piccola solo per u ≳ 1/T_c [S].

**Costante di vuoto [N].** E₀·ℓ = (3/2)Σω cresce come (ℓ/a)³ (158 → 4,2·10⁷ da N = 4 a 256 sulla fetta 1×1): senza la normalizzazione con
λ_max la traccia tenderebbe a 0. Con λ_max resta solo lo spettro delle differenze di energia.

**Modello gaussiano (gluoni liberi su reticolo) [N]** (`free_trace.py`; dispersione della matrice di trasferimento cosh(aω) = 1 + a²(ŝ² + m²)/2,
3 colori × 1 polarizzazione trasversa, k = 0 escluso per m = 0; ℓ = 1, t = 1):

| fetta | log Q a u = t/2, N = 4 → 16 → 256 → continuo | u = 3t/4 (continuo) | u = t (continuo) | m ℓ = 12, u = t/2 (continuo) |
|---|---|---|---|---|
| n×n | 1,658 → 0,778 → 0,7203 → 0,7201 | 0,1252 | 0,02415 | 0,03317 |
| 2n×n | 4,499 → 2,725 → 2,6081 → 2,6077 | 0,7932 | 0,3005 | 0,06633 |
| 2n×2n | 9,834 → 6,300 → 6,0679 → 6,0670 | 1,912 | 0,7201 | 0,1326 |

Q_a(u) **converge al continuo dall'alto** (le energie reticolari sono minori: arccosh(1 + x²/2) ≤ x), circa come a²: il sup sul passo è
raggiunto al reticolo più grosso. Nel modello (TB) vale con B = Q_{a più grosso}. I modi k = 0 (olonomie, «toroni») sono compatti in SU(2):
nel continuo a taglia fissa formano un problema quantistico finito-dimensionale indipendente da a, con contributo finito [S].

**Dati del progetto [cert derivato / N].** Dai certificati di `coarse-cert/` §§3–4 (n = 2, β = 0,6129, u = t = 2a) con A^0 ≤ min(e^{d⁰} − 1,
radice piccola) e A^ch = (1 + A^0)(1/p₀ − 1), arrotondati per eccesso: Q − 1 ≤ 2,125·10⁻³ (2×2), 2,125·10⁻³ (2×4), 4,162·10⁻⁴ (4×4).
È un solo passo e u = t (non u < t): **nulla sull'uniformità**. Sull'uniformità a u = t c'è solo l'indizio [N] che i pesi dei twist a taglia
fisica fissa si stabilizzano per n = 4, 6, 8 (κ ≈ 1, `nucleus-state/` §4): A^ch(t) sembra convergere. Per u < t e per gli stati UV nessun
dato Monte Carlo esistente è informativo (le energie di flusso di `coverage-map/` sono poche e rumorose). Nella teoria confinante, a
ℓ√σ ≈ 2,6 e u ∈ (1/T_c, t) (T_c ≈ 1,1√σ, valore riportato a memoria in `lemma-N/`), ci si aspetta B ≈ 1 + O(10⁻²) [S].

**Il limite esiste? [C].** Nel modello libero sì. Nella teoria interagente l'esistenza del limite di Q_a(u) equivale (con dominazione) alla
convergenza dello spettro della hamiltoniana in volume finito: aperta. (TB) è più debole e basta per i sottolimiti.

## 3. Strade per dimostrarlo [C/K] e primo lemma

**Che cosa serve davvero.** Per D_a(u) servono un **maggiorante** di Z_a(S×u) e un **minorante** di Z_a(S×2u), entrambi su tori **periodici**,
a volume fisico fisso, con errore **O(1)** dopo aver tolto un controtermine che si cancella fra i due tori. Un minorante elementare
(Z(S×2u) ≥ λ_max^{2u/a}) riporta a Q stesso: circolare. Un vuoto variazionale (λ_max ≥ ⟨ψ,Tψ⟩) richiederebbe la densità di energia del vuoto
con errore O(1) dopo i termini divergenti a⁻³, g²a⁻², g⁴a⁻¹, g⁶ log a [S, conteggio dimensionale]: è esattamente stabilità UV.

**Bałaban [K, tramite `lit-balaban-twist/`, non riaperto].** *Ultraviolet stability of three-dimensional lattice pure gauge field theories*,
CMP 102 (1985), Teor. 1, pp. 256–257, (5)–(6): stabilità delle densità rinormalizzate lungo la successione a blocchi fino a una scala
fisica finale fissata, costanti uniformi nel passo; maggiorante globale, minorante sul dominio regolare; (6) stabilità delle masse
rinormalizzate; toro periodico, azione di Wilson **senza** segni di placchetta; termine di vuoto (62), p. 271, con un integrale gaussiano su
tutto il toro.

**Ipotesi (Bal) [C].** *Per ogni toro periodico fisico Λ in una famiglia compatta di forme (ℓ₁ × ℓ₂ × v, v in un intervallo compatto) esistono
K(Λ) < ∞ e numeri E_a (indipendenti da Λ) tali che, per ogni passo a ammesso, |log Z_a(Λ) + E_a·N_a(Λ)| ≤ K(Λ)*, con N_a(Λ) = numero di siti.
Variante ammessa: controtermine E_a N_a + G_a(Λ), con G_a = log-determinante gaussiano esplicito del toro; allora nella formula sotto si
aggiunge il D del modello libero, che è limitato (§2).

**Lemma TB (primo lemma dimostrabile) [D sotto (Bal)].** *Sotto (Bal) per Λ₁ = S×u e Λ₂ = S×2u: sup_a Q_a(u) ≤ exp(2K(Λ₁) + K(Λ₂)) =: B,
e Tr(P_e e^{−uH_a}) ≤ B per ogni settore e.* Dimostrazione: N_a(Λ₂) = 2N_a(Λ₁) esattamente (u/a intero), quindi
D_a(u) = 2[log Z(Λ₁) + E_aN(Λ₁)] − [log Z(Λ₂) + E_aN(Λ₂)] ≤ 2K(Λ₁) + K(Λ₂), e log Q ≤ D (§1). □
Si noti che il **minorante** di (Bal) su Λ₂ serve: con il solo maggiorante globale non basta. Il minorante si ottiene integrando il minorante
della densità sul dominio regolare alla scala finale, che ha misura di Haar positiva indipendente da a (reticolo finale fisso).

**È lo stesso ostacolo estensivo? No [D/S].** L'ostacolo comune (nucleo §5) chiede di confrontare log Z_k e log Z₀ (o scale vicine) con errore
≪ 3·10⁻³, cioè **precisione**; le stime RG danno errori e^{±K·volume} con K grande e ignoto. Qui il volume è fisso, quindi O(volume) = O(1), e
**qualsiasi** K basta: B = e^{1000} va bene quanto B = 2. Inoltre servono solo tori **periodici** (le classi w₂ ≠ 0, il punto debole per
Bałaban segnalato in `lit-balaban-twist/`, non intervengono: i twist temporali sono proiettori elettrici dentro la traccia periodica), e la
cancellazione del vuoto è esatta perché si raddoppia solo il tempo.

**Che cosa resta da verificare per (Bal) [C].** (1) Che il Teor. 1 di Bałaban dia proprio il controllo **bilaterale** di log Z con controtermine
locale invariante per traslazioni (o più il determinante gaussiano (62)), non solo delle densità. (2) La geometria: tori rettangolari
anisotropi ℓ×ℓ×u, 2ℓ×ℓ×u, …, con lati multipli della scala finale. (3) **Tutti** i passi a, non solo a_N = L^{−N}a₀: occorre uniformità di K
su un intervallo compatto di scale finali [η, Lη). (4) La piccolezza dell'accoppiamento alla scala finale (g²η ≪ 1), che fa dipendere K da
ℓg² ≈ 8–13 attraverso il numero di link finali: innocuo, ma da scrivere. Nessuno dei quattro richiede matematica nuova, se Bałaban è corretto
come enunciato; un'eventuale verifica indipendente di Bałaban (lavoro lungo, poco riletto) è un'altra questione.

## 4. Verdetto [C/S]
- **Separato? Sì.** (TB) è un limite superiore O(1) su tracce periodiche normalizzate col vuoto; equivale a sup_a D_a(u) < ∞ e segue da
  una stabilità UV di tipo Bałaban senza cancellazioni fra settori. L'ostacolo comune (errore d'area e non di volume) non compare.
- **Distanza da una prova:** *verifica di letteratura* (punti (1)–(4) del §3), più la fiducia in Bałaban 1985. Stima: un compito Opus/Fable
  mirato con il PDF aperto.
- **Valore per (C): basso.** (TB) produce sottolimiti con struttura spettrale; P1–P2 scalari erano già automatiche, e **P3 (W < 0,0459 e
  Δ⁰ < 0,004 a qualche taglia in ogni punto limite) resta interamente l'ostacolo comune**: nessuna stima di B, per quanto buona, decide P3
  senza un confronto quantitativo fra passi o col seme. Il pezzo (a) non va venduto come progresso su (C), solo come regolarità del quadro.

---

## English version

# TRB — The uniform bound on thermal traces (piece (a) of the compactness argument)

Claude Opus 5.5, 11 Dec 2026. **Not reviewed.** Labels: **[D]** proved here (local deduction, unreviewed); **[C]** open / conditional;
**[N]** numerical (double); **[S]** estimate or model; **[K]** literature (here only via the summaries in `lit-balaban-twist/`, `lemma-N/`:
the sources were **not** reopened in this session). Files: `free_trace.py` → `out_free_trace.txt` (< 1 s, 1 thread:
`.venv/bin/python trace-bound/free_trace.py > trace-bound/out_free_trace.txt`).

## 0. Summary
1. **Statement [D].** For each slice S (n×n, 2n×n, 2n×2n in lattice units; physical sides ℓ, 2ℓ; telescope time t = na = ℓ) and each physical
   time u < t: **(TB)** sup_a Q_a^S(u) ≤ B, Q_a^S(u) = Tr(T_a^{u/a})/λ_max^{u/a} = Tr e^{−uH_a}. Every electric sector e has
   Tr(P_e e^{−uH_a}) ≤ Q_a(u), so the bound on the **total** trace, i.e. on the **periodic** torus S×u, suffices.
2. **Compactness deduction [D].** Checked: tails, subsequential limits on [0,∞], recovery of the traces at t and 2t, W ≤ Σw_iA_i^ch,
   Δ⁰ ≤ 2Σw⁰_iA_i^0. Two minor precisions (lattice time u_a, weights of Δ⁰), §1.
3. **Reformulation without λ_max [D].** log Q_a(u) ≤ D_a(u) ≤ 2 log Q_a(u), with D_a(u) = 2 log Z_a(S×u) − log Z_a(S×2u) (temporal Rényi-2
   defect of the periodic torus). **(TB) ⇔ sup_a D_a(u) < ∞.** The extensive vacuum term cancels exactly (S×2u has twice the sites).
4. **Is it true? [N, S].** Free lattice gluons: Q_a(u) converges to the continuum (from above, roughly O(a²)); at u = t/2: log Q = 0.72 / 2.61 /
   6.07 on the three slices (Q ≈ 433 in the continuum); with mass mℓ = 12: log Q ≤ 0.133. In the confining theory (box ℓ√σ ≈ 2.6, u > 1/T_c) B should be ≈ 1 [S].
5. **Route [D under (Bal)].** If Bałaban's UV stability gives |log Z_a(Λ) + E_a·N_a(Λ)| ≤ K(Λ) uniformly in the spacing on the periodic torus Λ,
   then **B = exp(2K(S×u) + K(S×2u))**. An **O(volume) = O(1)** error at fixed physical volume suffices: no cancellation between sectors, no
   magnetic twists, no precision.
6. **Verdict.** Piece (a) is **genuinely separate** from the common obstacle and is at the distance of a *literature check* (torus geometry,
   all spacings a, form of the counterterm in Bałaban). But it **does not bring (C) closer**: it gives spectral structure to limit points, not
   smallness; P3 remains entirely the common obstacle.

## 1. Precise statement and check of the deduction [D]

**Setting.** Periodic slice S with N_x×N_y sites (spacing a, physical sides ℓ_x = N_x a, ℓ_y = N_y a). T_a = Wilson transfer matrix on the
gauge-invariant space L²(SU(2)^{links})^{G}; T_a > 0 and trace class (Tr T_a^m = Z_a(S × ma) < ∞). Its kernel is continuous and strictly
positive, so T_a is positivity improving: **λ_max is simple**, its eigenvector is positive, hence centre-invariant, in sector e = 0
(Perron–Frobenius). H_a = −a⁻¹ log(T_a/λ_max) ≥ 0 with simple eigenvalue 0 (the vacuum). The four electric sectors e ∈ ℤ₂² (eigenvalues of
the centre transformations Ω^k) have projectors P_e = ¼Σ_k χ_e(k)Ω^k commuting with T_a; a temporal twist k of the telescope is
Z_k = Tr(Ω^k T^n) ('t Hooft). For u ∈ aℕ:

  Q_a^e(u) := Tr(P_e e^{−uH_a}) = Tr(P_e T_a^{u/a}) / λ_max^{u/a},  Q_a(u) = Σ_e Q_a^e(u) = Z_a(S×u)/λ_max^{u/a},

with λ_max^{m} = lim_M Z_a(S×Ma)^{m/M} ("vacuum Z"). For general u use u_a := a⌊u/a⌋ ≤ u.

**Statement (TB).** *For the slice S at fixed physical size and a physical time u < t there is B < ∞ with Q_a(u_a) ≤ B for every admitted
spacing a.* Since 0 ≤ Q_a^e ≤ Q_a, (TB) gives the same B for every sector, and conversely the sector-wise version gives 4B for the total. Q_a
decreases in time (H_a ≥ 0), so Q_a(v) ≤ B for every v ≥ u_a.

**Tails [D].** Weighted spectral measure μ_a^e := Σ_{j ∈ sector e} e^{−u_a E_j} δ_{E_j} on [0,∞), mass Q_a^e(u_a) ≤ B. Then
Σ_{E_j>R} e^{−t_a E_j} = ∫_{(R,∞)} e^{−(t_a−u_a)E} dμ_a^e ≤ B e^{−(t_a−u_a)R} ≤ B e^{−(t_a−u)R}. Precision: the formula in
`compactness-argument/` with u in place of u_a is correct because u_a ≤ u (it needs t_a > u, true for small a).

**Subsequential limits [D].** The μ_a^e, extended to measures on the compact [0,∞] with mass ≤ B, are relatively weak*-compact
(Banach–Alaoglu / Prokhorov on a compact space); a diagonal extraction handles jointly the 4 sectors, the 3 slices and a countable list of sizes.

**Recovery of the traces at t and 2t [D].** f_a(E) = e^{−(t_a−u_a)E}, extended by f_a(∞) = 0, converges **uniformly** on [0,∞] to
f(E) = e^{−(t−u)E} because t_a − u_a → t − u > 0 (|e^{−cE} − e^{−c′E}| ≤ |c − c′|/(e·min(c,c′))). Hence ∫f_a dμ_a → ∫f dμ; any mass ending at
∞ does not count (f(∞) = 0). Likewise with 2t_a − u_a. The vacuum: μ_a^0 ≥ δ_0 for every a, so μ^0 − δ_0 ≥ 0 and the excited traces
A^0(t) = ∫e^{−(t−u)E} d(μ^0 − δ_0), A^ch(t) = Σ_{e≠0}∫e^{−(t−u)E}dμ^e are limits of the corresponding lattice quantities (even if excited
levels tend to 0: they then end up in A^0, not in the vacuum).

**U and N [D].** With p₀ = Tr(P₀T^n)/Tr(T^n) = (1 + A^0)/(1 + A^0 + A^ch): −log p₀ = log(1 + A^ch/(1+A^0)) ≤ A^ch, hence **W ≤ Σ_i w_i A_i^ch**
(w = 8, 4, 2). For the neutral part, d⁰ = 2 log(1+A^0(t)) − log(1+A^0(2t)) ≤ 2A^0(t), hence **Δ⁰ ≤ 2Σ_i w⁰_i A_i^0** with the Δ⁰ weights
w⁰ = (4, 2, 1) (`coarse-cert/` §4.1). Precision: if w in `compactness-argument/` denotes (8, 4, 2), the inequality written there is true but loose
by a factor 2 (the sharp form is Δ⁰ ≤ Σ_i w_i A_i^0).

**What (TB) adds [D].** P1–P2 for the scalar data W, e^{−Δ⁰} are automatic even without B. (TB) adds: (i) finite traces A(t), uniformly bounded
(without B, A^0 could blow up); (ii) limit points are **Laplace transforms of positive measures** in each sector (log-convexity, monotonicity
in time, Rényi-2 as a continuous functional), usable in a contradiction argument on the limit. It gives **no** smallness: P3 is untouched.

**Reformulation without λ_max [D].** Since e^{−2uE} ≤ e^{−uE} and the vacuum has weight 1: 1 ≤ Q(2u) ≤ Q(u). Hence
  log Q_a(u) ≤ D_a(u) := 2 log Q_a(u) − log Q_a(2u) = 2 log Z_a(S×u) − log Z_a(S×2u) ≤ 2 log Q_a(u)
(λ_max cancels: 2·(u/a) − 2u/a = 0). **(TB) ⇔ sup_a D_a(u) < ∞** (with B = e^{sup D}). This is the observation of `compactness-argument/`
("full temporal defect"), here stated as an equivalence. The same trick in the neutral sector improves the lower bound of `lemma-N/`:
**log(1 + A^0(t)) ≤ d⁰** (in addition to log(1 + 2A/(1+A²)) ≤ d⁰, which is not monotone for A > 1).

## 2. Is it true? [N, S]

**Density of states [S].** In 2+1 dimensions a free gluon gas in area A has entropy ~ A T² and energy ~ A T³, so log ρ(E) ≈ c (A E²)^{1/3} and
log Tr e^{−uH} ≈ N_c ζ(3) A /(2π u²) (Stefan–Boltzmann, N_c = 3 colours, one polarisation): **finite for every u > 0**, but large if u ≪ ℓ.
The `SB check` in `out_free_trace.txt` (u = 0.1: 51.9 vs 57.4; u = 0.05: 222 vs 230) confirms it [N]. In infinite volume a confining theory has
Hagedorn growth ρ ~ e^{E/T_H} and the trace would diverge for u < 1/T_H; in finite volume the growth saturates to the gluon gas, so the trace
stays finite, but it is small only for u ≳ 1/T_c [S].

**Vacuum constant [N].** E₀·ℓ = (3/2)Σω grows like (ℓ/a)³ (158 → 4.2·10⁷ from N = 4 to 256 on the 1×1 slice): without the λ_max normalisation
the trace would tend to 0. With λ_max only the spectrum of energy differences remains.

**Gaussian model (free lattice gluons) [N]** (`free_trace.py`; transfer-matrix dispersion cosh(aω) = 1 + a²(ŝ² + m²)/2, 3 colours × 1
transverse polarisation, k = 0 excluded for m = 0; ℓ = 1, t = 1):

| slice | log Q at u = t/2, N = 4 → 16 → 256 → continuum | u = 3t/4 (continuum) | u = t (continuum) | m ℓ = 12, u = t/2 (continuum) |
|---|---|---|---|---|
| n×n | 1.658 → 0.778 → 0.7203 → 0.7201 | 0.1252 | 0.02415 | 0.03317 |
| 2n×n | 4.499 → 2.725 → 2.6081 → 2.6077 | 0.7932 | 0.3005 | 0.06633 |
| 2n×2n | 9.834 → 6.300 → 6.0679 → 6.0670 | 1.912 | 0.7201 | 0.1326 |

Q_a(u) **converges to the continuum from above** (lattice energies are lower: arccosh(1 + x²/2) ≤ x), roughly like a²: the sup over the
spacing is attained on the coarsest lattice. In the model (TB) holds with B = Q_{coarsest a}. The k = 0 modes (holonomies, "torons") are compact in
SU(2): in the continuum at fixed size they form a finite-dimensional quantum problem independent of a, with finite contribution [S].

**Project data [derived cert / N].** From the certificates of `coarse-cert/` §§3–4 (n = 2, β = 0.6129, u = t = 2a) with A^0 ≤ min(e^{d⁰} − 1,
small root) and A^ch = (1 + A^0)(1/p₀ − 1), rounded up: Q − 1 ≤ 2.125·10⁻³ (2×2), 2.125·10⁻³ (2×4), 4.162·10⁻⁴ (4×4). This is a single spacing
and u = t (not u < t): **nothing about uniformity**. On uniformity at u = t there is only the [N] indication that twist weights at fixed physical
size stabilise for n = 4, 6, 8 (κ ≈ 1, `nucleus-state/` §4): A^ch(t) seems to converge. For u < t and for UV states no existing Monte Carlo data
are informative (the flux energies of `coverage-map/` are few and noisy). In the confining theory, at ℓ√σ ≈ 2.6 and u ∈ (1/T_c, t)
(T_c ≈ 1.1√σ, value quoted from memory in `lemma-N/`), one expects B ≈ 1 + O(10⁻²) [S].

**Does the limit exist? [C].** In the free model yes. In the interacting theory the existence of the limit of Q_a(u) is equivalent (with
domination) to convergence of the finite-volume Hamiltonian spectrum: open. (TB) is weaker and suffices for subsequential limits.

## 3. Routes to a proof [C/K] and first lemma

**What is really needed.** For D_a(u) one needs an **upper** bound on Z_a(S×u) and a **lower** bound on Z_a(S×2u), both on **periodic** tori,
at fixed physical volume, with an **O(1)** error after removing a counterterm that cancels between the two tori. An elementary lower bound
(Z(S×2u) ≥ λ_max^{2u/a}) leads back to Q itself: circular. A variational vacuum (λ_max ≥ ⟨ψ,Tψ⟩) would require the vacuum energy density with
O(1) error after the divergent terms a⁻³, g²a⁻², g⁴a⁻¹, g⁶ log a [S, power counting]: that is exactly UV stability.

**Bałaban [K, via `lit-balaban-twist/`, not reopened].** *Ultraviolet stability of three-dimensional lattice pure gauge field theories*, CMP 102
(1985), Thm. 1, pp. 256–257, (5)–(6): stability of the renormalised densities along the block sequence up to a fixed final physical scale,
constants uniform in the spacing; global upper bound, lower bound on the regular domain; (6) stability of the renormalised masses; periodic
torus, Wilson action **without** plaquette signs; vacuum term (62), p. 271, with a Gaussian integral over the whole torus.

**Hypothesis (Bal) [C].** *For every physical periodic torus Λ in a compact family of shapes (ℓ₁ × ℓ₂ × v, v in a compact interval) there are
K(Λ) < ∞ and numbers E_a (independent of Λ) such that, for every admitted spacing a, |log Z_a(Λ) + E_a·N_a(Λ)| ≤ K(Λ)*, with N_a(Λ) = number of
sites. Admitted variant: counterterm E_a N_a + G_a(Λ), with G_a the explicit Gaussian log-determinant of the torus; then the free-model D, which is
bounded (§2), is added in the formula below.

**Lemma TB (first provable lemma) [D under (Bal)].** *Under (Bal) for Λ₁ = S×u and Λ₂ = S×2u: sup_a Q_a(u) ≤ exp(2K(Λ₁) + K(Λ₂)) =: B, and
Tr(P_e e^{−uH_a}) ≤ B for every sector e.* Proof: N_a(Λ₂) = 2N_a(Λ₁) exactly (u/a integer), so
D_a(u) = 2[log Z(Λ₁) + E_aN(Λ₁)] − [log Z(Λ₂) + E_aN(Λ₂)] ≤ 2K(Λ₁) + K(Λ₂), and log Q ≤ D (§1). □
Note that the **lower** bound of (Bal) on Λ₂ is needed: the global upper bound alone does not suffice. The lower bound comes from integrating
the density lower bound over the regular domain at the final scale, which has positive Haar measure independent of a (fixed final lattice).

**Is it the same extensive obstacle? No [D/S].** The common obstacle (nucleus §5) asks to compare log Z_k and log Z₀ (or nearby scales) with
error ≪ 3·10⁻³, i.e. **precision**; RG bounds give errors e^{±K·volume} with K large and unknown. Here the volume is fixed, so O(volume) = O(1),
and **any** K suffices: B = e^{1000} is as good as B = 2. Moreover only **periodic** tori are needed (the w₂ ≠ 0 classes, the weak point for
Bałaban flagged in `lit-balaban-twist/`, do not enter: temporal twists are electric projectors inside the periodic trace), and the vacuum
cancellation is exact because only time is doubled.

**What remains to check for (Bal) [C].** (1) That Bałaban's Thm. 1 gives exactly the **two-sided** control of log Z with a local
translation-invariant counterterm (or plus the Gaussian determinant (62)), not only of the densities. (2) Geometry: anisotropic rectangular tori
ℓ×ℓ×u, 2ℓ×ℓ×u, …, with sides multiple of the final scale. (3) **All** spacings a, not only a_N = L^{−N}a₀: K must be uniform over a compact
interval of final scales [η, Lη). (4) Smallness of the coupling at the final scale (g²η ≪ 1), which makes K depend on ℓg² ≈ 8–13 through the
number of final links: harmless, but to be written. None of the four requires new mathematics if Bałaban is correct as stated; an
independent verification of Bałaban (long, little re-read work) is a separate matter.

## 4. Verdict [C/S]
- **Separate? Yes.** (TB) is an O(1) upper bound on periodic traces normalised by the vacuum; it is equivalent to sup_a D_a(u) < ∞ and follows
  from a Bałaban-type UV stability without cancellations between sectors. The common obstacle (area rather than volume error) does not appear.
- **Distance from a proof:** a *literature check* (points (1)–(4) of §3), plus trust in Bałaban 1985. Estimate: one targeted Opus/Fable task
  with the PDF open.
- **Value for (C): low.** (TB) yields subsequential limits with spectral structure; scalar P1–P2 were already automatic, and **P3 (W < 0.0459
  and Δ⁰ < 0.004 at some size in every limit point) remains entirely the common obstacle**: no bound on B, however good, decides P3 without a
  quantitative comparison between spacings or with the seed. Piece (a) should not be presented as progress on (C), only as regularity of the
  framework.
