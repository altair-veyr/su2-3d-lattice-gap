# HT — Modello gerarchico (Migdal–Kadanoff esatto) per l'enunciato UV «a senso unico» del twist

> **Nota del referee (RHT, GPT, 11 dic): corretto con correzioni** (`review-hierarchical-toy/`; `check_fusion.py` rieseguito dal coordinatore: identico). Dimostrate propagazione del twist, positività e identità di decimazione con chiusura 2D. Il passo gaussiano β → β/2 predice l'esponente della tensione di stringa, la cui legge asintotica in SU(2) resta aperta. Sette uscite riprodotte byte per byte; controllo indipendente ΔF₀ = +1,67·10⁻⁴ (Wilson), −9,0·10⁻⁸ (Villain), rapporti ≈ 16 e 32; scarto massimo in F al variare del taglio 4,6·10⁻¹⁹. Le 140/300 violazioni di monotonia riprodotte, con un controesempio esatto a pesi positivi. Convergenza, contrazione trasversa e maggiorante UV in 3D restano da dimostrare.

> **Referee note (RHT, GPT, 11 Dec): correct with corrections** (`check_fusion.py` rerun: identical). Twist propagation, positivity and decimation identity with 2D closure proved; all outputs reproduced; non-monotonicity confirmed with an exact counterexample. Convergence, transverse contraction and a 3D UV bound remain open.


*English version below: [English version](#english-version).*

Agente: Claude, 11 dic 2026. Scritto solo in `hierarchical-toy/`; portatile, 1 thread, `nice -n 10`, `.venv/bin/python`; niente workstation, commit o installazioni. Stato di review: **non rivisto**.
Etichette: **[D]** dimostrato (qui); **[N]** numerico in virgola mobile (double), non certificato, nessun intervallo; **[S]** euristica/spiegazione non dimostrata; **[K]** noto da letteratura *non riaperta* qui (a memoria o tramite `tomboulis/`, `mk-test/`).

## 0. Esito in breve
- **[N]** Nel modello gerarchico SU(2), d = 3, b = 2, a taglia fisica fissa (linea a σ_lat costante) l'energia libera del twist F_j **converge** verso il continuo per tutti i β₀ provati (1,5–20) e per tutte le taglie e chiusure provate. Per il peso di Wilson F_j cresce, con ΔF_j = F_{j+1} − F_j ≈ C·16^{−j} (rapporto → 16,0). Quindi F_{j+1} − F_j ≤ ε_j con Σε_j finita vale numericamente, con ε_j geometrica.
- **[N]** Il segno **non** è strutturale: con la famiglia iniziale di Villain ΔF_j < 0 (rapporto ≈ 32). Quindi non c'è «F può solo crescere/solo calare»; vale |ΔF_j| ≤ C·ρ^j.
- **[N]** La mappa ricorsiva **non** è ordine-preservante sul cono normalizzato (controesempi in 140/300 prove): la monotonia della ricorsione non è il meccanismo.
- **[D]** Identità esatta di decimazione (nessuna disuguaglianza): Z_{m+1}[A/4] = Z[f_m²; A]. Positività: c_n ≥ 0, f_m ≥ 0, Z[z] > 0, F ≥ 0 ad ogni livello. Nel limite piatto R³: β → β/2 esattamente.
- **Verdetto [S]:** il meccanismo è «un solo modo rilevante (l'accoppiamento) compensato dalla linea di fisica costante + contrazione geometrica dei modi irrilevanti», reso possibile dalla *chiusura esatta* (l'azione efficace resta una sola funzione di classe e il twist ne vede solo i coefficienti). Nel 3D vero la chiusura è esattamente ciò che manca (lacuna di Tomboulis). Idea trasportabile solo in forma debole (§5).

## 1. Il modello [D, definizione]
Peso di plaquette normalizzato f = 1 + Σ_{n≥1} (n+1) c_n χ_n, n = 2j, c₀ = 1; Wilson: c_n = I_{n+1}(β)/I₁(β). Un livello (b = 2, d = 3, ζ = b^{d−2} = 2, b² = 4 plaquette sulla faccia):
c̃ = coefficienti normalizzati di f²  (bond moving),  c′_n = (c̃_n)⁴  (convoluzione di 4 plaquette, perché χ_n * χ_m = δ_{nm} χ_n/(n+1)).
Come in `tomboulis/README.md` §2 e `mk-test/` §1 (lì ζ = 2, b²r = 3 per il limite superiore; qui r = 1, MK standard, a cui si riferisce il risultato gerarchico di Ito [K]).
**Twist.** Una pila di plaquette con peso f(−U) ( = (−1)^n c_n ). Nel bond moving le 2 plaquette (due strati) della pila sotto la stessa faccia danno f(−U)², e la convoluzione di 3 pesi f² e uno f(−U)² dà c̃_n⁴(−1)^n: la ricorsione preserva il twist, f′_z(U) = f′(−U) [D]. Il rapporto sul «toro» dipende allora solo da f_m.
**Chiusura (scelta del modello).** Toro 2D di A placchette grossolane: Z = Σ_n c_n^A, Z[z] = Σ_n (−1)^n c_n^A, **F = −log(Z[z]/Z) = −log(1 − 2u)**, u = Σ_{n dispari} c_n^A / Σ_n c_n^A. Per A = 1: Z = ∫dU dV f([U,V]). F piccolo = twist quasi gratuito. In questa chiusura il twist magnetico e il taglio elettrico (sezione dei semi-interi) coincidono. Non è il toro 3D 1×1×1 (3 placchette non abeliane), che non ho calcolato: è un limite del modello.
**Proprietà [D].** (i) CG ≥ 0 e convoluzione di funzioni ≥ 0 ⇒ c_n ≥ 0, f_m ≥ 0 puntualmente. (ii) Z[z] = ∫ f(−[U,V]) ≥ 0, Z − Z[z] = 2Σ_dispari ≥ 0 ⇒ 0 ≤ F < ∞. (iii) **Identità di decimazione:** Σ_n (c′_n)^{A/4} = Σ_n (c̃_n)^A (e con (−1)^n), cioè **F_{m+1}[A/4] = F^{2D}[f_m²; A]**: un livello di coarse-graining della scatola è un'uguaglianza, non una disuguaglianza. (iv) Limite piatto: gaussiana e^{−β|x|²/2} su R³ → quadrato e^{−β|x|²} → convoluzione di 4: varianza 4·(1/2β) = 2/β ⇒ β′ = β/2 esatto; quindi σ_lat ∝ β^{−2}, a ≈ 1/β come in YM₃.

## 2. Numerica [N] (`hier.py`, `run_line.py`, `run_checks.py`, `run_irrelevant.py`, `run_all.sh`; output in `out/`)
Griglia a punto medio in ψ (esatta per gradi < 2·NG), NMAX = 400 (n), NG = 1600; passo calcolato su h = f − 1 per avere precisione relativa anche per c molto piccoli. **Controllo della coda:** NMAX = 250/NG = 1000 e NMAX = 700/NG = 2400 danno F_j identici alle cifre stampate (`out/checks_NMAX*.txt`); la coda iniziale c_n ~ e^{−n²/2β} a β ≤ 800 e n = 400 è < e^{−100}. Valori ΔF sotto ≈ 10⁻¹² sono dominati dall'arrotondamento (non da usare).
**Scala fisica:** σ_lat(β) = −lim 4^{−k} log c₁^{(k)} (per c piccolo c̃₁ = 2c₁ esatto, log c₁ + (4/3)log 2 si moltiplica per 4). σ·β² → ≈ 0,97 (β = 32: 0,9689). **Linea di fisica costante:** β_j da σ_lat(β_j) = σ₀/4^j, scatola di m_j = m₀ + j livelli (taglia fisica ℓ√σ₀ = 2^{m₀}√σ₀ fissa). β_{j+1}/β_j = 2,034; 2,017; 2,009; 2,004; … → 2 (β₀ = 4).
Esempi (A = 1; tutte le tabelle in `out/line.txt`):

| β₀ | m₀ | ℓ√σ | F_0 | F_1 | F_2 | F_∞ (j=7) | ΔF_j rapporti |
|---|---|---|---|---|---|---|---|
| 4 | 1 | 0,48 | 0,8928 | 0,8974 | 0,8977 | 0,897734 | ≈16 |
| 4 | 2 | 0,96 | 0,3477 | 0,3479 | 0,34790 | 0,347903 | 16,6→16,03 |
| 4 | 3 | 1,91 | 0,02060 | = | = | 0,0206013 | (rumore ≲10⁻¹¹) |
| 6 | 2 | 0,64 | 0,6615 | 0,6618 | 0,66181 | 0,661807 | ≈16 |
| 10 | 2 | (da 10) | 1,04874 | 1,04897 | 1,04898 | 1,048981 | 16,2→16,0 |
| 20 | 2 | (da 20) | 1,51060 | 1,51070 | 1,510705 | 1,510706 | 16,1→16,0 |

Con A = 2, 4 le stesse convergenze e rapporti (`out/line.txt`). F è piccolo solo per ℓ√σ ≳ 2 (A = 1: 0,021 a ℓ√σ = 1,9; A = 4: 2·10⁻⁸): in ogni caso F è **limitato uniformemente nel continuo a ℓ fissa**, non uniformemente piccolo per ℓ → 0.
**Controlli (`out/checks_*.txt`, `out/irrelevant.txt`):**
- Taglia *reticolare* fissa (non fisica), β → ∞: F_m(β) cresce senza limite (~ log β; es. m = 1: 0,89; 1,37; 1,80; 2,20; 2,58 per β = 4…64; F_m(2β) ≈ F_{m−1}(β)). L'enunciato UV è davvero a taglia fisica fissa.
- Linea **non appaiata** β_j = 4·2^j: ΔF_j ∝ 2^{−j} (rapporto 2,00): converge comunque, ma lentamente; il modo rilevante va compensato per avere 16^{−j}.
- Famiglia iniziale Villain (c_n = e^{−n(n+2)/2β}): ΔF_j < 0, rapporto ≈ 32 (non universale).
- Wilson vs Villain appaiati in σ a β = 200–3200: c₁^W − c₁^V ∝ β^{−2} iniziale e cala di un fattore ≈ 4 per livello a debole accoppiamento. Quindi ε_j ∝ β_j^{−2}·4^{−m_j} ∝ 4^{−j}4^{−j} = 16^{−j} (il fattore 1/β al primo ordine è assorbito dal modo rilevante) [N, coerente con i dati; **l'esponente 1/4 per livello non l'ho derivato analiticamente**: l'euristica sui cumulanti (quartico, autovalore 1/8) non lo riproduce, quindi il contenuto di operatori irrilevanti è aperto].
- Ordine: sul cono normalizzato (c₀ = 1) c ≤ c′ non implica R(c) ≤ R(c′) (140/300 violazioni). Senza normalizzare R è un polinomio a coefficienti ≥ 0 e quindi monotono [D], ma F dipende dal rapporto fra parte dispari e pari, non monotono.

## 3. Meccanismo: che cosa è dimostrato e che cosa no
**[D]** Positività, F ≥ 0, identità di decimazione, limite piatto β/2 (§1). Non provo né ε_j né la convergenza della linea di fisica; non provo il rapporto 16. **[S]** Un'eventuale dimostrazione nel toy è dinamica: (a) compensare l'unico modo rilevante con la linea σ-appaiata; (b) mostrare che lungo la traiettoria rinormalizzata R contrae le deviazioni trasverse con tasso uniforme (computer-assisted, a dimensione finita dopo troncamento); (c) F è una funzione liscia di c^{(m)} e A è fisso (numero di celle del livello più grosso), quindi l'errore in F è ≲ A·‖δc‖. Proprietà che **rende possibile** tutto ciò: la chiusura esatta: i coefficienti c_n sono *il* dato sufficiente, e gli errori sono misurati per cella grossolana, non per placchetta fine (nessun errore estensivo nel log).
**Analogo nel reticolo vero:** non c'è. Lì il bond moving è solo una disuguaglianza (Lieb–Thirring settore per settore, `lemma-P-3d/` §5) e l'azione efficace non resta a una placchetta; il confronto con Wilson al passo successivo ha errore che cresce col volume fine (Tomboulis, `tomboulis/`; `mk-test/`: un passo MK confrontato numericamente, qui non ripetuto). Il toy non produce un nuovo strumento per quel confronto.

## 4. Verdetto onesto
1. Il toy conferma che l'enunciato UV a senso unico è **vero (numericamente) in un modello a rinormalizzazione esatta**, con perdita sommabile geometrica ε_j ~ 16^{−j}; non è però una proprietà di segno: è controllo dei moduli |ΔF_j|.
2. Il meccanismo non è né la monotonia della ricorsione (falsa sul cono normalizzato) né una convessità, ma «fine tuning di un modo rilevante + contrazione dei modi irrilevanti» sotto chiusura esatta.
3. Trasporto in 3D: **solo come programma**, non come lemma. Cosa si può trasportare: (i) lavorare a coppie (taglia fisica fissa, β_j appaiato sulla scala fisica) invece che a β fisso; (ii) cercare una norma sugli azioni efficaci in cui l'errore del passo di confronto sia per cella *grossolana* e contratto per livello (tipo Bałaban); (iii) provare ε_j ∝ ρ^j con ρ < 1 uniforme come proprietà della *differenza* di due traiettorie, non di una singola F. Cosa non si trasporta: l'identità di decimazione e la chiusura a una funzione; è proprio la lacuna di Tomboulis. Il toy dice anche che il segno del termine dominante dipende dalla discretizzazione (Wilson vs Villain), quindi nessuna prova può usare un segno universale.
4. Limiti del toy: chiusura 2D, non il toro 3D; Ito [K, non riaperto: link in `tomboulis/README.md`] dimostra confinamento gerarchico, non il confronto uniforme di F; numerica double senza certificato.

---
<a id="english-version"></a>
# HT — Hierarchical (exact Migdal–Kadanoff) model for the one-sided UV twist statement

Agent: Claude, 11 Dec 2026. Written only in `hierarchical-toy/`; laptop, 1 thread, `nice -n 10`; no workstation, commits or installs. Review status: **not reviewed**. Labels: **[D]** proved here; **[N]** floating-point (double) numerics, uncertified; **[S]** heuristic, unproved; **[K]** literature not reopened here.

## 0. Summary
- **[N]** In hierarchical SU(2), d = 3, b = 2, at fixed physical size (constant-σ_lat line) the twist free energy F_j **converges** towards the continuum for all tried β₀ (1.5–20), sizes and closures. For Wilson, F_j increases with ΔF_j ≈ C·16^{−j} (ratio → 16.0). So F_{j+1} − F_j ≤ ε_j with summable ε_j holds numerically, geometrically.
- **[N]** The sign is **not** structural: with the Villain initial family ΔF_j < 0 (ratio ≈ 32). One only has |ΔF_j| ≤ Cρ^j.
- **[N]** The recursion is **not** order-preserving on the normalized cone (violations in 140/300 trials): monotonicity of the recursion is not the mechanism.
- **[D]** Exact decimation identity Z_{m+1}[A/4] = Z[f_m²; A]; positivity c_n ≥ 0, f_m ≥ 0, Z[z] > 0, F ≥ 0 at each level; flat limit β → β/2 exactly.
- **Verdict [S]:** the mechanism is one relevant mode (the coupling) compensated by the constant-physics line plus geometric contraction of irrelevant modes, made possible by *exact closure* (the effective action stays one class function and the twist sees only its coefficients). In true 3D this closure is precisely what is missing (Tomboulis gap). The idea transports only in a weak, programmatic form.

## 1. Model [D, definition]
Normalized plaquette weight f = 1 + Σ(n+1)c_nχ_n, n = 2j, c₀ = 1; Wilson c_n = I_{n+1}(β)/I₁(β). One level (b = 2, d = 3, ζ = 2, 4 plaquettes per face): c̃ = normalized coefficients of f² (bond moving), c′_n = c̃_n⁴ (convolution of 4 plaquettes, since χ_n*χ_m = δ_{nm}χ_n/(n+1)). Same as `tomboulis/README.md` §2 and `mk-test/` (there ζ = 2, b²r = 3; here r = 1, standard MK, the setting of Ito's hierarchical result [K]).
**Twist.** A stack of plaquettes with weight f(−U) (= (−1)^n c_n). The two layers under one face give f(−U)², and convolving three f² with one f(−U)² gives (−1)^n c̃_n⁴: the recursion preserves the twist, f′_z(U) = f′(−U) [D].
**Closure (modelling choice).** 2D torus of A coarse plaquettes: Z = Σc_n^A, Z[z] = Σ(−1)^n c_n^A, **F = −log(Z[z]/Z) = −log(1−2u)**, u = odd-n weight fraction. F small = twist nearly free. Here magnetic twist and electric cut coincide. This is not the 3D 1×1×1 torus (three non-abelian plaquettes), not computed: a limit of the model.
**Properties [D].** (i) CG ≥ 0 and convolution of nonnegative functions ⇒ c_n ≥ 0, f_m ≥ 0 pointwise. (ii) Z[z] = ∫f(−[U,V]) ≥ 0 and Z − Z[z] = 2Σ_odd ≥ 0 ⇒ 0 ≤ F < ∞. (iii) **Decimation identity:** Σ(c′_n)^{A/4} = Σ(c̃_n)^A (also with (−1)^n), i.e. **F_{m+1}[A/4] = F^{2D}[f_m²; A]**: one coarse-graining level of the box is an equality, not an inequality. (iv) Flat limit: Gaussian e^{−β|x|²/2} on R³ → square → convolve 4: variance 2/β ⇒ β′ = β/2 exactly; hence σ_lat ∝ β^{−2}, a ≈ 1/β as in YM₃.

## 2. Numerics [N]
Midpoint grid in ψ, NMAX = 400, NG = 1600; step computed on h = f − 1 for relative precision at tiny c. **Tail control:** NMAX = 250/NG = 1000 and NMAX = 700/NG = 2400 reproduce the printed F_j (`out/checks_NMAX*.txt`); initial tail < e^{−100}. ΔF below ≈ 10⁻¹² is rounding noise.
**Physical scale:** σ_lat(β) = −lim 4^{−k}log c₁^{(k)}; σβ² → ≈ 0.97. **Constant-physics line:** σ_lat(β_j) = σ₀/4^j, box m_j = m₀ + j levels (fixed ℓ√σ₀). β_{j+1}/β_j = 2.034, 2.017, 2.009, … → 2 (β₀ = 4). See the table above and `out/line.txt` (A = 1, 2, 4 behave alike). F is small only for ℓ√σ ≳ 2 (A = 1: 0.021 at ℓ√σ = 1.9): F is **uniformly bounded in the continuum limit at fixed ℓ**, not uniformly small as ℓ → 0.
**Checks:** fixed *lattice* size, β → ∞: F_m(β) grows without bound (~log β), so the statement is truly at fixed physical size. Unmatched line β_j = 4·2^j: ΔF ∝ 2^{−j} (relevant mode uncompensated). Villain start: ΔF < 0, ratio ≈ 32. Wilson vs Villain matched in σ (β = 200–3200): c₁ difference ∝ β^{−2} initially and shrinks ≈ 4× per weak-coupling level, so ε_j ∝ β_j^{−2}4^{−m_j} ∝ 16^{−j} [N; the 1/4 per level is **not derived**: the quartic-cumulant heuristic (eigenvalue 1/8) does not reproduce it, so the irrelevant-operator content is open]. Order: on the normalized cone c ≤ c′ does not give R(c) ≤ R(c′) (140/300); unnormalized R is a nonnegative-coefficient polynomial hence monotone [D], but F depends on the odd/even ratio.

## 3. Mechanism: what is and is not proved
**[D]** positivity, F ≥ 0, decimation identity, flat limit. Not proved: ε_j, convergence of the physics line, the ratio 16. **[S]** A proof in the toy would be dynamical: (a) tune the single relevant mode with the σ-matched line; (b) show R contracts transverse deviations uniformly along the renormalized trajectory (computer-assisted after truncation); (c) F is a smooth function of c^{(m)} with A fixed (number of cells at the coarsest level), so the error in F is ≲ A‖δc‖. What makes this possible is exact closure: the c_n are a sufficient datum and errors are counted per coarse cell, not per fine plaquette (no extensive error in the log).
**Analogue in the real lattice:** none. There bond moving is only an inequality (Lieb–Thirring sector by sector, `lemma-P-3d/` §5) and the effective action does not stay single-plaquette; the comparison with Wilson at the next step has an error growing with fine volume (Tomboulis; `mk-test/`). The toy provides no new tool for that comparison.

## 4. Honest verdict
1. The toy confirms that the one-sided UV statement is **true (numerically) in an exactly renormalizable model**, with geometrically summable loss ε_j ~ 16^{−j}; it is control of moduli |ΔF_j|, not of a sign.
2. The mechanism is neither monotonicity of the recursion (false on the normalized cone) nor convexity, but relevant-mode fine tuning plus irrelevant-mode contraction under exact closure.
3. Transport to 3D: **as a programme, not a lemma.** Transportable: (i) work along pairs (fixed physical size, β_j matched on the physical scale) rather than at fixed β; (ii) look for a norm on effective actions in which the comparison error is per *coarse* cell and contracts per level (Bałaban style); (iii) prove ε_j ∝ ρ^j, ρ < 1, as a property of the *difference* of two trajectories. Not transportable: the decimation identity and single-function closure, which is exactly the Tomboulis gap. The sign of the leading term depends on the discretization (Wilson vs Villain), so no proof may use a universal sign.
4. Limits: 2D closure, not the 3D torus; Ito [K, not reopened; link in `tomboulis/README.md`] proves hierarchical confinement, not a uniform comparison of F; double-precision numerics, no certificate.
