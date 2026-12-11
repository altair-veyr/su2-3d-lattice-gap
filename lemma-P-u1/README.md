# lemma-P-u1 — Il Lemma P nel primo caso tridimensionale: U(1) in 3D, e il controesempio ℤ₂
*English version below: [English version](#english-version)*

> **Referee GPT Sol (10 dic, `review-lemma-P-u1/`): corretto con correzioni.** Le tre forme di P in U(1) reggono dopo due correzioni (il minorante Villain e il peso del gas di monopoli nella somma sul terzo avvolgimento). Dimostrato dal referee: in Villain κ > 1/n₀ fallisce su ogni semiretta in ℓ; in ℤ₂ Peierls esclude P per ogni κ > 0 e C finito; 1 − p₀ = 0,708009691493… a (n, ℓ) = (2, 8) con enumerazione razionale indipendente. In D2 a β = 0,5 lo scarto numerico è 2,5·10⁻⁶, sopra il 10⁻⁸ dichiarato. Script del referee rieseguito dal coordinatore: output identico.

Claude Fable 5.2, 10 dic 2026. **Non rivisto.** Etichette: **[D]** dimostrato qui (dimostrazione scritta sotto; le costanti sono formule
esplicite valutate in double e arrotondate verso l'esterno, non con aritmetica a intervalli); **[C]** congettura / aperto; **[N]** numerico
(double; somme sulle altezze troncate, convergenza controllata); **[S]** stima; **[K]** noto, citato **a memoria** salvo «via X» (letto nel
filone X). Nessuna fonte nuova aperta. Script (dalla radice del progetto, ≤ 4 thread):
`.venv/bin/python lemma-P-u1/check_u1.py > lemma-P-u1/out_check_u1.txt` (≈ 2 min) e
`.venv/bin/python lemma-P-u1/check_z2.py > lemma-P-u1/out_check_z2.txt` (≈ 10 s).

## 0. Esito
- **[D] In U(1) 3D il Lemma U si dimostra direttamente, a ogni passo e a ogni β** (Villain e Wilson): 1 − p₀ ≤ ≈ 4e^{−ℓ/2} sul cubo,
  ℓ = n/β = g²L. Il budget 0,0459 è rispettato per **ℓ ≥ 20,74** (Villain) e **ℓ ≥ 20,86** (Wilson, βn ≥ 4). Non serve né il confinamento
  né la legge dell'area (Tomar, Göpfert–Mack): è il meccanismo coulombiano, e usa solo che il twist è un parametro **continuo**.
- **[D] Lemma P, tre forme.** (a) Villain, da qualunque reticolo grosso n₀: κ = 1/n₀, C ≤ 1,086 (ℓ ≥ 4). (b) Wilson: κ = 0,497/n₀,
  C ≤ 1,076 (ℓ ≥ 8, βn ≥ 4). (c) **P_UV**, Villain: **κ = 1**, C = 1/(1 − 2ε) → 1, con ε esplicito (C ≤ 1,01 da β₀ ≥ 12,4 a ℓ = 26).
- **[N] Niente κ uniforme in n₀.** La perdita di taglia ottima è κ*(n₀) ≈ 1/n₀ ad accoppiamento forte (0,52 per n₀ = 2; 0,35 per n₀ = 3) e
  sale a 1 solo per β₀ ≳ 1,5: il reticolo grosso confina con legge dell'area, il continuo a ℓ fissa è coulombiano. Diverso dal 2D (κ* = 0,88).
- **[D] ℤ₂ 3D:** lungo K = 4n/ℓ il twist diventa del tutto visibile (1 − p₀ → 3/4) e P è falso per ogni (κ, C) non banale.
- **Lemma N è falso in U(1) a ℓ fissa [S]** (fotone senza massa in unità g²): U(1) soddisfa U, non (A).

## 1. L'analogo giusto
Toro L_x×L_y×L_t (tempo = asse del telescopio), peso per placchetta Σ_m e^{−(β/2)(θ_p−2πm)²} (Villain) o e^{β cos θ_p} (Wilson),
β = 1/(g²a). **Twist:** fase φ ∈ U(1) su una pila di placchette (classe in H²(T³,U(1))); twist elettrici φ = (φ_x, φ_y) nei piani che
contengono il tempo. **Settori di flusso [K]:** Z_φ = Σ_w Ẑ(w)e^{iw·φ}, w ∈ ℤ², Ẑ ≥ 0; **p₀ = ∫dφ/(2π)² Z_φ/Z₀ = Ẑ(0)/Σ_wẐ(w)**,
δ = 1 − p₀ (stessa definizione di p₀ = ¼Σ_k Z_k/Z₀ con ℤ₂ → U(1)). **Duale [K]:** Ẑ(w) = Σ_h Π_link f((∇h + ŵ)_link), altezze intere h sui
cubi, ŵ = w_μ sui link che attraversano una cucitura (h salta di w_μ facendo il giro), f(n) = e^{−n²/2β} (Villain) o I_n(β)/I₀(β) (Wilson);
la somma sul terzo avvolgimento w_t è inclusa. **Taglia fisica:** ℓ = n/β; le precisioni dei due flussi sono τ_x = L_yL_t/(βL_x),
τ_y = L_xL_t/(βL_y): (ℓ, ℓ) sul cubo e su (2n,2n,n), (2ℓ, ℓ/2) su (n,2n,n). **U** = stessa disuguaglianza di bilancio sui tre tori;
**N** = Δ⁰ ≤ 0,004 nel settore w = 0. Le due scale di U(1) 3D: g² (dove vive U) e la massa di Debye m_D ~ e^{−cβ}/a (dove vivrebbe N).

## 2. Enunciati e dimostrazioni
Notazione: ϑ(τ) = Σ_{w∈ℤ} e^{−τw²/2}; R(w) = Σ_{w_t}Ẑ(w,w_t)/Σ_{w_t}Ẑ(0,w_t), quindi 1/p₀ = Σ_w R(w).

**Teorema 1 (Villain: i monopoli aiutano soltanto) [D].** Per ogni toro e ogni β:
**e^{−(w_x²L_yL_t+w_y²L_xL_t)/(2β)} ≤ R(w) = e^{−(τ_xw_x²+τ_yw_y²)/2}·M(w) ≤ e^{−(τ_xw_x²+τ_yw_y²)/2}**, con
**M(w) = ⟨exp(2πi Σ_μ w_μD_μ/L_μ)⟩_gas ∈ (0,1]**, D = Σ_x q(x)x il momento di dipolo del gas di Coulomb neutro dei monopoli q
(peso e^{−2π²β(q,(−Δ)^{−1}q)}, positivo). Quindi 1/p₀ ≤ ϑ(τ_x)ϑ(τ_y): è il valore gaussiano di `nucleus-twist/` (2), ora come maggiorante.
*Dim.* I gradienti ∇h (più le classi w_t) formano un reticolo 𝓛; ŵ = w_arm − ∇g, con w_arm = w_μ/L_μ costante (ortogonale a span 𝓛) e
g = Σ_μ w_μx_μ/L_μ. Dunque |∇h + ŵ|² = |w_arm|² + |∇(h − g)|² e |w_arm|²/β = τ_xw_x² + τ_yw_y². Poisson sulle h intere dà la somma sul gas
con fase e^{2πi(q,g)}: M è la funzione caratteristica di una misura positiva, quindi ≤ 1. Minorante: ρ(𝓛+v) ≥ e^{−|v|²/2β}ρ(𝓛) (accoppiare
x e −x, cosh ≥ 1) con v = ŵ. ∎ Verifica [N]: `out_check_u1.txt` (D1), (D2) (gas e altezze coincidono a 10⁻⁸).

**Teorema 2 (Wilson: twist complesso) [D].** Per ogni toro, β e ψ reale: **Σ_w p(w_x)cosh(w_xψ) ≤ exp[βV(cosh(ψ/A_x) − 1)]**,
V = L_xL_yL_t, A_x = L_yL_t; quindi P(w_x ≠ 0) ≤ inf_ψ (e^{βV(cosh(ψ/A_x)−1)} − 1)/(cosh ψ − 1) ≈ 2e^{−τ_x/2}. *Dim.* Il twist φ si
distribuisce in parti uguali φ/A_x su tutte le V placchette di quel piano (stessa classe; cambio di variabili θ → θ + λ). Z_φ è intera
in φ; in φ = iψ, |e^{β cos(θ+iψ/A)}| = e^{β cos θ cosh(ψ/A)} ≤ e^{β cos θ}e^{β(cosh(ψ/A)−1)}, mentre Z_{iψ}/Z₀ = Σ_w p_w cosh(wψ). Poi
Chebyshev. ∎ È l'argomento di McBryan–Spencer [K] applicato al twist. Vale in ogni dimensione: l'esponente è ψ²βV/(2A²), che a taglia fissa
è ψ²/(2ℓ) in d = 3 e ψ²β/2 in d = 4 (lì non dà nulla a β grande: fase di Coulomb). Stesso conto per un U(1) centrale in U(N) [S].
Con il twist reale (Jensen) si ottiene solo 1 − Z_φ/Z₀ ≤ φ²/(2τ) [D]. Verifica [N]: (D3).

**Corollario U [D].** Bilancio 8log(1/p₀(n³)) + 4log(1/p₀(n,2n,n)) + 2log(1/p₀(2n,2n,n)) ≤ 0,0459 per **ℓ ≥ 20,74** (Villain, ogni n e β) e
per ℓ ≥ 20,86 / 21,16 / 22,20 (Wilson, βn ≥ 4 / 2 / 1). Domina il toro (n,2n,n), con τ_y = ℓ/2.

**Teorema 3 (minorante sul grosso, Wilson) [D | K].** R(1,0) ≥ (I₁(β)/I₀(β))^{L_yL_t} ≥ e^{−L_yL_t/β}. *Dim.* I_n/I₀ = ∫e^{−n²t/2}η_β(dt)
(Hartman–Watson [K, via `lit-tomar/`]): Wilson è una miscela prodotto di modelli di Villain con precisioni t_link. A t fissato vale il
minorante del Teorema 1; e^{−½Σ_{foglio}t} e Ẑ_t(0) sono entrambe decrescenti in t, quindi correlate positivamente (Harris [K]). L'ultima
disuguaglianza è il limite di Amos I₁/I₀(b) ≥ b/(1+√(1+b²)) [K; controllato su griglia, N]. ∎ Verifica [N]: (D3).

**Teorema P (cubo; fine = qualunque (n, β) con n/β = ℓ; grosso = n₀ a taglia κℓ) [D].**
(a) *Villain, κ = 1/n₀:* (1 − p₀)_fine(ℓ) ≤ C·(1 − p₀)_{n₀}(ℓ/n₀), C ≤ 1,146 (ℓ ≥ 2); 1,086 (4); 1,018 (8); 1,001 (14). Dai Teoremi 1:
fine ≤ gaussiano; grosso ≥ 4e^{−n₀²/(2β₀)} = 4e^{−ℓ/2} (un foglio piatto di n₀² link). Sui tori con lato 2n₀: κ = 1/(2n₀).
(b) *Wilson, βn ≥ b₀, κ = ρ(b₀)/n₀,* ρ = b₀asinh(1/b₀) − b₀²(√(1+b₀⁻²) − 1) ≥ 0,4974 (b₀ = 4): C ≤ (1+4e^{−ρℓ₁})/(1−2e^{−sℓ₁}),
s = b₀asinh(1/b₀): 1,609 (ℓ₁ = 4); 1,076 (8); 1,004 (14). Con sup_b[−b·log(I₁/I₀)] = 0,8068 [N] al posto di Amos: κ = 0,617/n₀.
(c) ***P_UV*, Villain, κ = 1:** per due tori della stessa forma alla stessa ℓ, (1 − p₀)_fine ≤ (1 − 2ε)⁻¹(1 − p₀)_grosso,
ε = (1+s)^V − 1 − Vs, s = Σ_{q≠0}e^{−π²β₀q²/6}, V = numero di cubi del grosso. *Dim.* M ≥ 1 − 2·Prob(q ≠ 0); (q,(−Δ)⁻¹q) ≥ |q|²/12 e la
neutralità impone almeno due siti carichi. ∎ C ≤ 1,01 da β₀ ≥ 11,1 (ℓ = 14), 12,4–13,4 (ℓ = 26; n₀ ≳ 330). La soglia vera è molto più
bassa: su 2³, M = 0,99983 a β₀ = 2 [N]. **Corollario [D]:** a ℓ fissa il limite continuo di 1 − p₀ esiste ed è il valore gaussiano
1 − 1/(ϑ(τ_x)ϑ(τ_y)): i monopoli spariscono (ε → 0), il confinamento agisce solo a L ≳ 1/m_D, cioè ℓ → ∞.
**Dove si blocca.** (i) Un κ uniforme in n₀ non esiste [N]: (D4) κ_eff = 0,52–0,56 (n₀ = 2, β₀ ≤ 0,3), 0,35–0,36 (n₀ = 3), → 0,94 (β₀ = 1),
0,9997 (β₀ = 2); (D5) con n₀ = 2 il rapporto resta ≤ 0,70 per κ = 0,5 e cresce senza limite per κ ≥ 0,6. (ii) P_UV per Wilson [C]: manca
un minorante del grosso vicino al gaussiano (coda inferiore della conduttanza efficace nella miscela, la stessa difficoltà dell'insieme
congelato di Tomar). (iii) N: falso a ℓ fissa [S, banco gaussiano Δ⁰ = 0,93].

## 3. Il controesempio ℤ₂ 3D
Gauge ℤ₂, peso e^{Kσ_p}, sulla linea K = 4n/ℓ (convenzione di SU(2) ristretta al centro). **[D]** Z_k/Z₀ = G_c/G₀, G_c = somma sui
cicli duali (placchette frustrate) nella classe c con peso e^{−2K|γ|} (= grafi ad alta temperatura dell'Ising duale, tanh K* = e^{−2K});
G_c ≤ G₀; Peierls: **δ_k ≥ 1 − (6n³/25)xⁿ/(1 − x), x = 5e^{−2K} < 1**. Lungo K = 4n/ℓ: δ_k → 1, 1 − p₀ → 3/4 per ogni ℓ, mentre
(1 − p₀)_{n₀}(κℓ) → 0 per ℓ → ∞: **P è falso** su ogni finestra in cui C·(1 − p₀)_grosso < 3/4. **[N esatto]** (`out_check_z2.txt`,
convalidato su `center-twist/`): ℓ = 8: 1 − p₀ = 0,708 (n = 2), 0,7494 (n = 3), δ ≥ 0,9988 (n = 4); rapporto fine/grosso (n₀ = 3, κ = 0,75):
18 (ℓ = 30), 462 (40), 2·10⁴ (60). **Ipotesi violata:** entrambe le prove del §2 usano che la classe del twist ha un rappresentante
**diffuso** di costo totale O(1/ℓ) (forma armonica reale, o twist complesso): serve un gruppo di twist connesso. In ℤ₂ il rappresentante
minimo è una linea di vortice sottile di costo 2Kn → ∞. Positività, riflessione e dualità valgono identiche in ℤ₂ e non bastano.
**Non è un'ipotesi di confinamento:** U(1) 4D la soddisfa e deconfina; e a K < K_c fisso ℤ₂ diventa cieco al twist ((3): 1 − p₀ = 0,031 →
10⁻⁴ a K = 0,3). Per un centro discreto non conosco ipotesi più debole di U stesso (energia libera del vortice spesso → 0) [C].

## 4. Che cosa insegna per SU(2) 3D
- **Con analogo:** la forma di P (maggiorante sul fine, minorante sul grosso; κ = rapporto dei costi di flusso); il **segno** della
  correzione di reticolo, qui un teorema (δ_n(ℓ) ≤ δ_continuo(ℓ) perché M ≤ 1), come F2 in 2D e come ℓ_c(n) crescente nei dati 3D:
  **congettura verificabile [C]: δ_n(ℓ) ≤ δ_∞(ℓ)(1 + o(1)) in SU(2) 3D**; il minorante sul grosso (foglio piatto = ordine dominante di forte
  accoppiamento, qui rigoroso) è l'analogo del certificato sul seme.
- **Senza analogo:** (i) una rappresentazione duale positiva in cui il twist è una traslazione reale (Poisson); (ii) la continuazione
  complessa del twist: il centro ℤ₂ non la ammette. Il vortice spesso classico esiste (flusso π nel Cartan, costo 2π²/ℓ) ma non nasce da
  un cambio di variabili additivo sulle placchette: mediando sulle orbite di gauge, Jensen perde un fattore estensivo [S]. (iii) L'identità
  «continuo = gaussiano».
- **Confronto [S].** La stima abeliana nel Cartan (ℓ_U(1) = ℓ/4) darebbe U per SU(2) solo da ℓ ≈ 83; i dati lo danno a ℓ ≈ 8–9: lì conta
  la legge dell'area (e^{−σL²}, √σ ≈ 0,335g²), non il costo coulombiano. In SU(2) fine e grosso confinano con lo stesso meccanismo, quindi
  ci si aspetta κ stabile in n₀ (0,75–0,8 [S], 0,88 in 2D), non κ ≈ 1/n₀ come in U(1).
- **Che cosa può misurare il Monte Carlo dei twist:** κ_eff(n₀, ℓ) = ℓ*/ℓ con δ_{n₀}(ℓ*) = δ_n(ℓ). Se si stabilizza al crescere di n₀:
  scenario 2D. Se scende come 1/n₀: scenario U(1) (due meccanismi). Più il segno di δ_{2n}(ℓ) − δ_n(ℓ) a ℓ fissa.

## 5. Non verificato
Nessun referee. Citazioni a memoria: McBryan–Spencer (CMP 53, 1977), Banks–Myerson–Kogut (NPB 129, 1977), Amos (Math. Comp. 28, 1974),
Yor (1980, Hartman–Watson), Harris (1960). Costanti in double. Ottimalità di κ ≈ 1/n₀ solo [N] (n₀ = 2, 3; n₀ = 3 con altezze troncate a ±1).
Nessun calcolo per n₀ ≥ 4, nessun Monte Carlo. La convergenza di Δ⁰ al valore gaussiano non è dimostrata.

---

## English version

# lemma-P-u1 — Lemma P in the first three-dimensional case: U(1) in 3D, and the ℤ₂ counterexample

> **GPT Sol referee (10 Dec, `review-lemma-P-u1/`): correct with corrections.** The three forms of P in U(1) hold after two corrections (the Villain lower bound and the monopole-gas weight in the sum over the third winding). Proved by the referee: in Villain κ > 1/n₀ fails on every half-line in ℓ; in ℤ₂ Peierls excludes P for every κ > 0 and finite C; 1 − p₀ = 0.708009691493… at (n, ℓ) = (2, 8) by independent rational enumeration. In D2 at β = 0.5 the numerical gap is 2.5·10⁻⁶, above the declared 10⁻⁸. Referee script rerun by the coordinator: identical output.


Claude Fable 5.2, 10 Dec 2026. **Not reviewed.** Labels: **[D]** proved here (written proof below; constants are explicit formulas
evaluated in double and rounded outward, not interval arithmetic); **[C]** conjecture / open; **[N]** numerical (double; truncated height
sums, convergence checked); **[S]** estimate; **[K]** known, cited **from memory** unless "via X" (read in thread X). No new source opened.
Scripts (from the project root, ≤ 4 threads): `.venv/bin/python lemma-P-u1/check_u1.py > lemma-P-u1/out_check_u1.txt` (≈ 2 min) and
`.venv/bin/python lemma-P-u1/check_z2.py > lemma-P-u1/out_check_z2.txt` (≈ 10 s).

## 0. Outcome
- **[D] In 3D U(1), Lemma U is proved directly, at every lattice spacing and every β** (Villain and Wilson): 1 − p₀ ≤ ≈ 4e^{−ℓ/2} on the
  cube, ℓ = n/β = g²L. The budget 0.0459 is met for **ℓ ≥ 20.74** (Villain) and **ℓ ≥ 20.86** (Wilson, βn ≥ 4). Neither confinement nor the
  area law (Tomar, Göpfert–Mack) is needed: it is the Coulomb mechanism, and it uses only that the twist is a **continuous** parameter.
- **[D] Lemma P, three forms.** (a) Villain, from any coarse lattice n₀: κ = 1/n₀, C ≤ 1.086 (ℓ ≥ 4). (b) Wilson: κ = 0.497/n₀,
  C ≤ 1.076 (ℓ ≥ 8, βn ≥ 4). (c) **P_UV**, Villain: **κ = 1**, C = 1/(1 − 2ε) → 1, with explicit ε (C ≤ 1.01 from β₀ ≥ 12.4 at ℓ = 26).
- **[N] No κ uniform in n₀.** The optimal size loss is κ*(n₀) ≈ 1/n₀ at strong coupling (0.52 for n₀ = 2; 0.35 for n₀ = 3) and rises to 1
  only for β₀ ≳ 1.5: the coarse lattice confines with an area law, the continuum at fixed ℓ is Coulombic. Unlike 2D (κ* = 0.88).
- **[D] 3D ℤ₂:** along K = 4n/ℓ the twist becomes fully visible (1 − p₀ → 3/4) and P is false for every non-trivial (κ, C).
- **Lemma N is false in U(1) at fixed ℓ [S]** (massless photon in units of g²): U(1) satisfies U, not (A).

## 1. The right analogue
Torus L_x×L_y×L_t (time = telescope axis), plaquette weight Σ_m e^{−(β/2)(θ_p−2πm)²} (Villain) or e^{β cos θ_p} (Wilson), β = 1/(g²a).
**Twist:** a phase φ ∈ U(1) on a stack of plaquettes (a class in H²(T³,U(1))); electric twists φ = (φ_x, φ_y) in the planes containing
time. **Flux sectors [K]:** Z_φ = Σ_w Ẑ(w)e^{iw·φ}, w ∈ ℤ², Ẑ ≥ 0; **p₀ = ∫dφ/(2π)² Z_φ/Z₀ = Ẑ(0)/Σ_wẐ(w)**, δ = 1 − p₀ (the same
definition as p₀ = ¼Σ_k Z_k/Z₀ with ℤ₂ → U(1)). **Dual [K]:** Ẑ(w) = Σ_h Π_link f((∇h + ŵ)_link), integer heights h on cubes, ŵ = w_μ on
the links crossing a seam (h jumps by w_μ around the cycle), f(n) = e^{−n²/2β} (Villain) or I_n(β)/I₀(β) (Wilson); the sum over the third
winding w_t is included. **Physical size:** ℓ = n/β; the precisions of the two fluxes are τ_x = L_yL_t/(βL_x), τ_y = L_xL_t/(βL_y):
(ℓ, ℓ) on the cube and on (2n,2n,n), (2ℓ, ℓ/2) on (n,2n,n). **U** = the same budget inequality on the three tori; **N** = Δ⁰ ≤ 0.004 in
the sector w = 0. The two scales of 3D U(1): g² (where U lives) and the Debye mass m_D ~ e^{−cβ}/a (where N would live).

## 2. Statements and proofs
Notation: ϑ(τ) = Σ_{w∈ℤ} e^{−τw²/2}; R(w) = Σ_{w_t}Ẑ(w,w_t)/Σ_{w_t}Ẑ(0,w_t), so 1/p₀ = Σ_w R(w).

**Theorem 1 (Villain: monopoles only help) [D].** For every torus and every β:
**e^{−(w_x²L_yL_t+w_y²L_xL_t)/(2β)} ≤ R(w) = e^{−(τ_xw_x²+τ_yw_y²)/2}·M(w) ≤ e^{−(τ_xw_x²+τ_yw_y²)/2}**, with
**M(w) = ⟨exp(2πi Σ_μ w_μD_μ/L_μ)⟩_gas ∈ (0,1]**, D = Σ_x q(x)x the dipole moment of the neutral Coulomb gas of monopoles q
(weight e^{−2π²β(q,(−Δ)^{−1}q)}, positive). Hence 1/p₀ ≤ ϑ(τ_x)ϑ(τ_y): the Gaussian value of `nucleus-twist/` (2), now as an upper bound.
*Proof.* The gradients ∇h (plus the classes w_t) form a lattice 𝓛; ŵ = w_harm − ∇g, with w_harm = w_μ/L_μ constant (orthogonal to span 𝓛)
and g = Σ_μ w_μx_μ/L_μ. So |∇h + ŵ|² = |w_harm|² + |∇(h − g)|² and |w_harm|²/β = τ_xw_x² + τ_yw_y². Poisson summation over the integer h
gives the gas sum with phase e^{2πi(q,g)}: M is the characteristic function of a positive measure, hence ≤ 1. Lower bound:
ρ(𝓛+v) ≥ e^{−|v|²/2β}ρ(𝓛) (pair x with −x, cosh ≥ 1) with v = ŵ. ∎ Check [N]: `out_check_u1.txt` (D1), (D2) (gas and heights agree to 10⁻⁸).

**Theorem 2 (Wilson: complex twist) [D].** For every torus, β and real ψ: **Σ_w p(w_x)cosh(w_xψ) ≤ exp[βV(cosh(ψ/A_x) − 1)]**,
V = L_xL_yL_t, A_x = L_yL_t; hence P(w_x ≠ 0) ≤ inf_ψ (e^{βV(cosh(ψ/A_x)−1)} − 1)/(cosh ψ − 1) ≈ 2e^{−τ_x/2}. *Proof.* The twist φ is
spread in equal parts φ/A_x over all V plaquettes of that plane (same class; change of variables θ → θ + λ). Z_φ is entire in φ; at
φ = iψ, |e^{β cos(θ+iψ/A)}| = e^{β cos θ cosh(ψ/A)} ≤ e^{β cos θ}e^{β(cosh(ψ/A)−1)}, while Z_{iψ}/Z₀ = Σ_w p_w cosh(wψ). Then Chebyshev. ∎
This is the McBryan–Spencer argument [K] applied to the twist. It holds in every dimension: the exponent is ψ²βV/(2A²), which at fixed
size is ψ²/(2ℓ) in d = 3 and ψ²β/2 in d = 4 (where it gives nothing at large β: Coulomb phase). Same computation for a central U(1) in
U(N) [S]. With the real twist (Jensen) one only gets 1 − Z_φ/Z₀ ≤ φ²/(2τ) [D]. Check [N]: (D3).

**Corollary U [D].** Budget 8log(1/p₀(n³)) + 4log(1/p₀(n,2n,n)) + 2log(1/p₀(2n,2n,n)) ≤ 0.0459 for **ℓ ≥ 20.74** (Villain, every n and β)
and for ℓ ≥ 20.86 / 21.16 / 22.20 (Wilson, βn ≥ 4 / 2 / 1). The torus (n,2n,n) dominates, with τ_y = ℓ/2.

**Theorem 3 (lower bound on the coarse lattice, Wilson) [D | K].** R(1,0) ≥ (I₁(β)/I₀(β))^{L_yL_t} ≥ e^{−L_yL_t/β}. *Proof.*
I_n/I₀ = ∫e^{−n²t/2}η_β(dt) (Hartman–Watson [K, via `lit-tomar/`]): Wilson is a product mixture of Villain models with link precisions
t_link. At fixed t the lower bound of Theorem 1 holds; e^{−½Σ_{sheet}t} and Ẑ_t(0) are both decreasing in t, hence positively correlated
(Harris [K]). The last inequality is Amos's bound I₁/I₀(b) ≥ b/(1+√(1+b²)) [K; checked on a grid, N]. ∎ Check [N]: (D3).

**Theorem P (cube; fine = any (n, β) with n/β = ℓ; coarse = n₀ at size κℓ) [D].**
(a) *Villain, κ = 1/n₀:* (1 − p₀)_fine(ℓ) ≤ C·(1 − p₀)_{n₀}(ℓ/n₀), C ≤ 1.146 (ℓ ≥ 2); 1.086 (4); 1.018 (8); 1.001 (14). From Theorem 1:
fine ≤ Gaussian; coarse ≥ 4e^{−n₀²/(2β₀)} = 4e^{−ℓ/2} (a flat sheet of n₀² links). On the tori with a side 2n₀: κ = 1/(2n₀).
(b) *Wilson, βn ≥ b₀, κ = ρ(b₀)/n₀,* ρ = b₀asinh(1/b₀) − b₀²(√(1+b₀⁻²) − 1) ≥ 0.4974 (b₀ = 4): C ≤ (1+4e^{−ρℓ₁})/(1−2e^{−sℓ₁}),
s = b₀asinh(1/b₀): 1.609 (ℓ₁ = 4); 1.076 (8); 1.004 (14). With sup_b[−b·log(I₁/I₀)] = 0.8068 [N] instead of Amos: κ = 0.617/n₀.
(c) ***P_UV*, Villain, κ = 1:** for two tori of the same shape at the same ℓ, (1 − p₀)_fine ≤ (1 − 2ε)⁻¹(1 − p₀)_coarse,
ε = (1+s)^V − 1 − Vs, s = Σ_{q≠0}e^{−π²β₀q²/6}, V = number of cubes of the coarse torus. *Proof.* M ≥ 1 − 2·Prob(q ≠ 0);
(q,(−Δ)⁻¹q) ≥ |q|²/12 and neutrality forces at least two charged sites. ∎ C ≤ 1.01 from β₀ ≥ 11.1 (ℓ = 14), 12.4–13.4 (ℓ = 26;
n₀ ≳ 330). The true threshold is much lower: on 2³, M = 0.99983 at β₀ = 2 [N]. **Corollary [D]:** at fixed ℓ the continuum limit of
1 − p₀ exists and is the Gaussian value 1 − 1/(ϑ(τ_x)ϑ(τ_y)): monopoles disappear (ε → 0), confinement acts only at L ≳ 1/m_D, i.e. ℓ → ∞.
**Where it stops.** (i) A κ uniform in n₀ does not exist [N]: (D4) κ_eff = 0.52–0.56 (n₀ = 2, β₀ ≤ 0.3), 0.35–0.36 (n₀ = 3), → 0.94
(β₀ = 1), 0.9997 (β₀ = 2); (D5) with n₀ = 2 the ratio stays ≤ 0.70 for κ = 0.5 and grows without bound for κ ≥ 0.6. (ii) P_UV for
Wilson [C]: a lower bound on the coarse lattice close to the Gaussian is missing (lower tail of the effective conductance in the mixture,
the same difficulty as Tomar's frozen set). (iii) N: false at fixed ℓ [S, Gaussian benchmark Δ⁰ = 0.93].

## 3. The 3D ℤ₂ counterexample
ℤ₂ gauge theory, weight e^{Kσ_p}, on the line K = 4n/ℓ (the SU(2) convention restricted to the centre). **[D]** Z_k/Z₀ = G_c/G₀,
G_c = sum over dual cycles (frustrated plaquettes) in class c with weight e^{−2K|γ|} (= high-temperature graphs of the dual Ising model,
tanh K* = e^{−2K}); G_c ≤ G₀; Peierls: **δ_k ≥ 1 − (6n³/25)xⁿ/(1 − x), x = 5e^{−2K} < 1**. Along K = 4n/ℓ: δ_k → 1, 1 − p₀ → 3/4 for
every ℓ, while (1 − p₀)_{n₀}(κℓ) → 0 as ℓ → ∞: **P is false** on every window where C·(1 − p₀)_coarse < 3/4. **[N exact]**
(`out_check_z2.txt`, validated against `center-twist/`): ℓ = 8: 1 − p₀ = 0.708 (n = 2), 0.7494 (n = 3), δ ≥ 0.9988 (n = 4); fine/coarse
ratio (n₀ = 3, κ = 0.75): 18 (ℓ = 30), 462 (40), 2·10⁴ (60). **Violated hypothesis:** both proofs of §2 use that the twist class has a
**spread** representative of total cost O(1/ℓ) (real harmonic form, or complex twist): a connected twist group is needed. In ℤ₂ the
minimal representative is a thin vortex line of cost 2Kn → ∞. Positivity, reflection and duality hold identically in ℤ₂ and do not suffice.
**It is not a confinement hypothesis:** 4D U(1) satisfies it and deconfines; and at fixed K < K_c ℤ₂ becomes twist-blind ((3):
1 − p₀ = 0.031 → 10⁻⁴ at K = 0.3). For a discrete centre I know no hypothesis weaker than U itself (thick-vortex free energy → 0) [C].

## 4. What it teaches for 3D SU(2)
- **With an analogue:** the form of P (upper bound on the fine side, lower bound on the coarse side; κ = ratio of flux costs); the **sign**
  of the lattice correction, here a theorem (δ_n(ℓ) ≤ δ_continuum(ℓ) because M ≤ 1), like F2 in 2D and like the increasing ℓ_c(n) in the
  3D data: **testable conjecture [C]: δ_n(ℓ) ≤ δ_∞(ℓ)(1 + o(1)) in 3D SU(2)**; the lower bound on the coarse lattice (flat sheet = leading
  strong-coupling order, rigorous here) is the analogue of the certificate on the seed.
- **Without an analogue:** (i) a positive dual representation in which the twist is a real translation (Poisson); (ii) the complex
  continuation of the twist: the centre ℤ₂ does not admit it. The classical thick vortex exists (flux π in the Cartan, cost 2π²/ℓ) but
  does not come from an additive change of variables on plaquettes: averaging over gauge orbits, Jensen loses an extensive factor [S].
  (iii) The identity "continuum = Gaussian".
- **Comparison [S].** The abelian Cartan estimate (ℓ_U(1) = ℓ/4) would give U for SU(2) only from ℓ ≈ 83; the data give it at ℓ ≈ 8–9:
  there the area law matters (e^{−σL²}, √σ ≈ 0.335g²), not the Coulomb cost. In SU(2) fine and coarse confine by the same mechanism, so
  one expects κ stable in n₀ (0.75–0.8 [S], 0.88 in 2D), not κ ≈ 1/n₀ as in U(1).
- **What the twist Monte Carlo can measure:** κ_eff(n₀, ℓ) = ℓ*/ℓ with δ_{n₀}(ℓ*) = δ_n(ℓ). If it stabilises as n₀ grows: the 2D
  scenario. If it falls like 1/n₀: the U(1) scenario (two mechanisms). Plus the sign of δ_{2n}(ℓ) − δ_n(ℓ) at fixed ℓ.

## 5. Not verified
No referee. Citations from memory: McBryan–Spencer (CMP 53, 1977), Banks–Myerson–Kogut (NPB 129, 1977), Amos (Math. Comp. 28, 1974),
Yor (1980, Hartman–Watson), Harris (1960). Constants in double. Optimality of κ ≈ 1/n₀ only [N] (n₀ = 2, 3; n₀ = 3 with heights truncated
at ±1). No computation for n₀ ≥ 4, no Monte Carlo. Convergence of Δ⁰ to the Gaussian value is not proved.
