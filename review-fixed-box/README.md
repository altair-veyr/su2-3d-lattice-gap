# RFB — Referee della riduzione «scatola di grandezza fisica fissa» (`fixed-box/`)
*English version below.*

Referee: Claude Opus 5.5, 7 dic 2026, su `prompts/RFB-referee-fixed-box-opus.md`. Letti: `fixed-box/README.md`, `crossings.py/.txt`,
`delta-map/out/delta_table.csv`, `architecture/README.md` rr. 77–172, `sa-3d/summary.md`, `paper-ff/paper.tex` (solo enunciato del
Lemma «Ordinary seed»). Calcolo nuovo: `twoD_fixed_area.py` → `twoD_fixed_area.txt` (SU(2) 2D esatto, < 1 s). **Verdetto: corretto con correzioni.**

**1. Proposizione R [D | ip] — corretta, con due ritocchi.** Per β > β₁′: n = ⌈ℓ₀β/4⌉ ⇒ ℓ₀ ≤ 4n/β < ℓ₀ + 4/β < ℓ₀ + δ (serve
β > 4/δ, da qui β₁′); (B)+(A) ⇒ Δ ≤ 1/20 − η; lemma ordinario (fette quadrate M ≥ n, stesso β: ipotesi rispettate) ⇒ m > 0,3060/n;
4n/β ≤ ℓ₀ + δ ≤ ℓ_max ⇒ m/g² > 0,306/ℓ_max. Finestra: idem con (C). Correzioni: (a) la catena «m_M > c(0,050)/n(β) ≥ (4/β)·min{0,0336; …}»
è **falsa su [1,50; 1,757)** (0,306/4 = 0,0765 < 0,0896 = (4/1,5)·0,0336): lì va usato c(0,031) = 0,612 (seme sotto 0,031 su
[1,50; 1,76]), come nel Teorema 1; la conclusione m/g² > min{…} resta vera. (b) Scrivere (C) direttamente su (1,80; β₁′].
(c) Osservazione: R usa solo (AB) «∃ ℓ₀, δ, β₁: Δ(n;β) < 1/20 per β ≥ β₁ e 4n/β ∈ [ℓ₀, ℓ₀+δ]»; l'esistenza di Δ∞ non serve, e
(A)+(B) è una scomposizione euristica di (AB). R coincide con il Teorema 1 di `architecture/` (BI_Λ con ε₀ = 0,050, Λ_M = ℓ_max;
lì BI_Λ chiede ε₀ ≤ 0,031, ma il lemma copre 0,050): nessun contenuto matematico nuovo, come dice l'oss. (i).
(d) §0.5 «m/g² ≈ 0,04» [stima]: ℓ_max deve coprire anche la finestra (a β ≳ 1,80 il primo n plausibile è 4, ℓ ≈ 8,9) e il min
include 0,0336: realisticamente m/g² ≳ 0,034, circa 1/45 del valore fisico 1,586.

**2. Esistenza di Δ∞(ℓ) [C] — argomento giusto ma incompleto.** Le divergenze di vuoto (a⁻³, g²a⁻², g⁴a⁻¹, g⁶ log a, per V) si
cancellano esattamente (stesso β, 8n³ = (2n)³). Haar normalizzata per link e per sito, nessun modo zero non compatto, settori di
centro, toreleoni: tutto finito o funzione di ℓ. Il punto non coperto da «solo estensive» è la **combinazione delle potenze non
estensive di β e n** (misura dei modi zero / moduli piatti, log det′ ∝ log n²): devono comporsi in funzione di 4n/β; è l'enunciato
«reticolo = continuo + controtermini locali + O(a)» anche per i modi zero, atteso ma [C]. **Controllo 2D esatto [N, formula esatta]**
(SU(2), Z(N) = Σ_d (2I_d(β)/β)^N, α = g²A = 4n²/β): a α fissato Δ₂D(n) → Δ∞(α) **senza log n**, con errore ∝ n⁻² (esponente
fittato 1,99–2,00 per α = 0,5…20; per esempio α = 10: Δ∞ = 0,09316, n = 4: 0,06956, n = 128: 0,09313). Convergenza dal basso, come
Δ(4) < Δ(6) in 3D. Analogo di §4: α_c(4)/α_c(6) = 0,959 (3D: 5,93/6,32 = 0,938); Δ(6)/Δ(4) = 1,24 alla soglia, 1,56 nella coda.
Limite: il 2D non ha gluoni propaganti, quindi non verifica i determinanti 3D; inoltre in 3D le correzioni attese sono O(g²a) ∝ 1/n
[a memoria], più lente.

**3. Dati (§4) — etichette adeguate, lettura da ammorbidire.** (a) «Δ(6) ≈ 2Δ(4)» non implica effetti di reticolo O(1): in una
quantità esponenzialmente piccola uno spostamento di soglia del 6 % raddoppia Δ (anche in 2D il rapporto cresce nella coda). La
grandezza giusta da confrontare è ℓ_c(n). (b) Fit a due punti: A + B/n dà 7,10, A + B/n² dà 6,63; propagando gli intervalli 1σ,
A ∈ [6,4; 7,9]. In 2D il fit di forma sbagliata sbaglia del 4 %. Scrivere «ℓ_c(∞) ≈ 6,6–7,1, 1σ 6,4–7,9 [stima]». (c) n = 8:
l'intervallo 1σ è [1,3; >5] in β, quindi **non è informativo**; non va presentato come «6,8, rumoroso» né confrontato con la
previsione 6,5. (d) Errori: Δ è un integrale in β da 0, quindi gli errori sono cumulativi e correlati lungo β (lo spostamento
rigido d ± σ è la scelta giusta); la differenza fra regola d'integrazione (Delta vs Delta_trap, ≈ 0,006 a n = 4, β = 2,75) è un
sistematico ≈ 0,5σ non incluso. Suggerimento: ancorare l'integrale a β ≈ 1,5 (seme certificato, forte accoppiamento) riduce σ.
(e) I β di n = 4, 6 (2,7–3,8, a√σ ≈ 0,35–0,5) non sono in regime di scaling.

**4. Priorità.** Attribuzione corretta (schema, δ∞(t), log(1/t) + 2,09, «box inequality… additional input»). Due correzioni:
(a) §5 punto (1) «la forma con Δ cubico e soglia 1/20» è **anche di Sussman–Alpöge** (criterio cubico alternativo X(l₀) ≤ 1/20,
`sa-3d/summary.md`): l'apporto del progetto è il legame con seme certificato e lemma ordinario a β singolo. (b) «Una sola scatola
decide» ha il precedente del loro Teor. BM («one cutoff decides», costanti enormi): citarlo. Minori: §5 tabella (C) «n fino a
≈ 100» → ≈ 90–260 per β₁ = 50–150; (Q2) «equivale» → «è implicata da» (monotonia in β per ogni n grande ⇒ monotonia di Δ∞).

---

## English version

Referee: Claude Opus 5.5, 7 Dec 2026. Read: `fixed-box/` README, crossings, `delta_table.csv`, `architecture/` ll. 77–172,
`sa-3d/summary.md`, the Ordinary-seed lemma statement. New: `twoD_fixed_area.py` → `.txt` (exact 2D SU(2)). **Verdict: correct with corrections.**

**1. Proposition R [proved | hyp.] — correct.** Ceiling choice gives 4n/β ∈ [ℓ₀, ℓ₀ + 4/β) ⊂ [ℓ₀, ℓ₀ + δ) for β > 4/δ; (A)+(B) give
Δ ≤ 1/20 − η; the ordinary lemma's hypotheses (square slices M ≥ n, same β) hold. Fixes: (a) the chain "m > c(0.050)/n ≥
(4/β)min{0.0336, …}" is **false on [1.50, 1.757)**; use c(0.031) = 0.612 there (as in Theorem 1); the conclusion stands. (b) State (C)
on (1.80, β₁′]. (c) R only needs (AB): Δ(n;β) < 1/20 for β ≥ β₁, 4n/β ∈ [ℓ₀, ℓ₀+δ]; existence of Δ∞ is not needed; R = Theorem 1 of
`architecture/` with ε₀ = 0.050, Λ_M = ℓ_max. (d) "m/g² ≈ 0.04" is optimistic: ℓ_max must also cover the window (ℓ ≈ 8.9 at β ≳ 1.80)
and the min includes 0.0336; realistically ≳ 0.034, ~1/45 of 1.586.

**2. Existence of Δ∞ [conjecture] — right but incomplete.** Vacuum divergences cancel exactly; Haar normalisation, centre sectors,
torelons are fine. Not covered: non-extensive powers of β and n (zero-mode measure, log det′ ∝ log n²) must combine into 4n/β — the
"lattice = continuum + local counterterms + O(a)" statement including zero modes [conjecture]. **Exact 2D check [numerical, exact
formula]:** at fixed α = g²A = 4n²/β, Δ₂D(n) → Δ∞(α) with **no log n**, error ∝ n⁻² (fitted exponent 1.99–2.00, α = 0.5…20), from
below. Analog of §4: α_c(4)/α_c(6) = 0.959 (3D: 0.938); Δ(6)/Δ(4) = 1.24 at threshold. 2D has no propagating gluons; 3D corrections
expected O(g²a) ∝ 1/n [from memory].

**3. Data — labels adequate, reading to soften.** "Δ(6) ≈ 2Δ(4)" does not mean O(1) lattice effects: a 6 % threshold shift doubles an
exponentially small Δ; compare ℓ_c(n). Two-point fits: 7.10 (1/n), 6.63 (1/n²), 1σ range 6.4–7.9. n = 8 is **uninformative** (1σ
[1.3, >5] in β). Errors are cumulative/correlated in β (rigid shift is appropriate); integration-rule systematic ≈ 0.5σ not included;
anchoring at β ≈ 1.5 would shrink σ. β = 2.7–3.8 is not in the scaling regime.

**4. Priority.** Correct overall. Fix: the cubic-Δ/1/20 form is **also in Sussman–Alpöge** (alternative cubic criterion X(l₀) ≤ 1/20);
cite their Theorem BM ("one cutoff decides") as precedent of "one box decides". Minor: (C) n up to ≈ 90–260, not ≈ 100; (Q2)
"equivalent" → "implied by".

Files: `twoD_fixed_area.py`, `twoD_fixed_area.txt` (`.venv/bin/python review-fixed-box/twoD_fixed_area.py > review-fixed-box/twoD_fixed_area.txt`).
