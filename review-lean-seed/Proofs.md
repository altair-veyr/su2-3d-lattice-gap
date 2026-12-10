# Verifiche e prove del referee

## Ipotesi degli enunciati

Scriviamo **P** per tipo finito con uguaglianza decidibile, T reale PSD e indice i₀ con λ₀ > 0. **M** aggiunge che λ₀ è massimo. Tutti i tempi e gli indici di scala sono naturali. I teoremi del telescopio ereditano M su ogni fetta. H2 è il raddoppio scalare lungo la catena diadica, H3 il vincolo sul seme.

| Teorema | Ipotesi oltre ai parametri |
| --- | --- |
| `trace_pow_eq`, `defect_spectral` | P |
| `defect_nonneg` | M |
| `ratio_le_of_defect` | M, d ≤ ε, i ≠ i₀ |
| `ratio_le_gSharp` | Le precedenti e ε < log 2 |
| `gap_of_defect` | Le precedenti e λᵢ > 0 |
| `TransferTelescope.Δ_nonneg`, `defect_le_Δ` | M su ogni fetta |
| `decay` | H2, K ≥ 0 |
| `decay16` | H2 con K = 16, Δ(n₀) ≤ 0,031 |
| `criterion` / `criterion_gap` | H2, K ≥ 2, KΔ(n₀) ≤ q < 1, i ≠ i₀ sulla fetta diadica scelta. `criterion_gap` richiede anche λᵢ > 0 |
| `criterion16_gap` | H2 con K = 16, Δ(n₀) ≤ 0,031, i ≠ i₀ e λᵢ > 0 sulla fetta scelta |
| `lemmaA` / `lemmaA_matrix` | 0 ≤ y ≤ a ≤ 1, y² ≤ b / P, a ≤ 1, j ≠ i₀ |

[Sorgente Lean](../lean-pilot/LeanPilot/SeedCriterion.lean)

**Casi limite [dimostrato].** `Matrix.trace` somma la diagonale di T^t, con T^0 = I. `nu` somma le potenze naturali scalari su `univ.erase i₀`, quindi b = Σyᵢ². Anche 0^0 = 1. I massimi ripetuti contribuiscono con yᵢ = 1 e danno d ≥ log 2. Gli zeri contribuiscono con yᵢ = 0 per t > 0 e sono esclusi dal gap logaritmico. `Real.log 0 = 0` e `Real.log (-x) = Real.log x` sono irrilevanti sulle tracce positive, ma rendono `defect` un'estensione totale fuori da P. Per esempio T = 0 e t > 0 dà in Lean d = 0. λ₀ > 0 e le ipotesi della forma logaritmica rendono lecite le divisioni, compreso 1/q (oppure 1/g) grazie al rapporto strettamente positivo. La sola definizione `gSharp` ammette denominatori nulli fuori dal dominio usato. Le differenze significative avvengono in ℝ, la catena è 2^(k+1) senza sottrazione in ℕ, e nessun enunciato usa `rpow`. `lemmaA_matrix` formalizza il segno dei coefficienti di §Q2, senza derivata rispetto a β o ottimalità della soglia. [Mathlib locale, log](../lean-pilot/.lake/packages/mathlib/Mathlib/Analysis/SpecialFunctions/Log/Basic.lean#L102) · [Mathlib locale, trace](../lean-pilot/.lake/packages/mathlib/Mathlib/LinearAlgebra/Matrix/Trace.lean#L42) · [`nu`](../lean-pilot/LeanPilot/SpectralV.lean#L31) · §Q2 (`study-monotonicity/README.md` §Q2, not in this repository)

**Forza delle ipotesi [dimostrato].** Per d ≥ 0 basta che i pesi siano non negativi, perché (Σᵢ λᵢ^t)² ≥ Σᵢ λᵢ^(2t). La massimalità è superflua lì e nella sola formula spettrale. Per la sola fattorizzazione della traccia bastano simmetria e λ₀ ≠ 0. K ≥ 2 è sufficiente per la stima lineare usata. Già K ≥ 1/log 2 basta, perché convessità dà exp(D)−1 ≤ KD su 0 ≤ D ≤ 1/K. Per un k fissato bastano i primi k passi di H2. Da sola `decay` è una maggiorazione iterata e descrive contrazione quando KΔ(n₀) < 1. Se c'è un indice concorrente, q < 1 (o il seme specializzato) esclude n₀ = 0 perché il suo rapporto alla potenza zero vale 1. La scrittura log(1/q)/n₀ va comunque accompagnata da n₀ ≥ 1. Il contenuto geometrico sta nell'identità fra il telescopio definito in Lean e il difetto cubico, nel raddoppio e nell'interpolazione. H2 e il seme sono ingressi dichiarati. Nel commento introduttivo Lean la forma logaritmica va qualificata con λᵢ > 0, e il maggiorante g con ε < log 2.

**Istanza [dimostrato a mano].** Prendi n₀ = 1 e su ogni fetta T = diag(1,1/1000). A tempo t ≥ 1 poni x = 1000^(−t). Allora log(1+x) ≤ d(x) = 2 log(1+x)−log(1+x²) ≤ 2x e log(1+x) ≥ x/(1+x) ≥ x/2. Quindi 7x/2 ≤ Δ(t) ≤ 14x, Δ(1) ≤ 0,014 e Δ(2t) ≤ 14x² ≤ 16(7x/2)² ≤ 16Δ(t)². Il secondo autovalore è positivo e distinto a ogni scala. Gli stessi dati e q = 0,496 danno un'istanza del criterio generale. A t = 1 ed ε = 0,031 verificano anche le ipotesi locali di gap e Lemma A.

## Costanti e passaggio dalla mappa stretta

**Stima locale [dimostrato].** Da (1+y)² ≤ (1+u)(1+y²), y ≤ u e 0 ≤ u < 1 segue 2y ≤ u+uy² ≤ u+u²y. Dividendo si ottiene g = u/(2−u²). La radice piccola esatta è u/(1+√(1−u²)), con valore 0 a u = 0. È raggiunta con un solo livello eccitato e 0 < u < 1. g è maggiore in quell'intervallo. Il guadagno rispetto a eq. (gap) con d ≤ ε è log(2−u²). Gli intervalli razionali nel [calcolo](check_constants.py) includono anche ε = 0,050, con minoranti 2,970 → 3,662. [Eq. (gap)](../paper-2026/paper.tex#L252)

**Raccordo [dimostrato, sul dominio di `lem:map`].** Per 0 ≤ θ ≤ 1, la convessità di exp dà exp(θv)−1 ≤ θ(exp(v)−1). La convessità di −log(1−w), che si annulla a w = 0, dà F(θv) ≤ θ²F(v). Poniamo A(x) = F(x), B(x) = F(2x+A(x)), D(x) = F(4x+2A(x)+B(x)), H = 4A+2B+D. L'argomento di ogni F si riduce almeno del fattore θ quando x diventa θx, perciò H(θx) ≤ θ²H(x). A e = 0,031, le maggioranti razionali di A, B, D sono rispettivamente 0,000496, 0,002082, 0,009224. I tre argomenti appartengono al dominio e H(e) ≤ 0,015372 < 16e² = 0,015376. Per monotonia e z ≤ Δ(n), si ha Δ(2n) ≤ H(Δ(n)) ≤ 16Δ(n)² quando Δ(n) ≤ e, e 16e < 1 chiude l'induzione. Con l'interpolazione del paper, d₁(n,M,M) ≤ Δ(n) per n ≤ M ≤ 2n. Per n = 2^k n₀, eq. (gap) e exp(d)−1 ≤ 2d danno exp(−nm_M) ≤ (0,496)^(2^k)/8 < (0,496)^(2^k). Ne segue anche m_M > log(1/0,496)/n₀ per tutti i quadrati M ≥ n₀, assumendo il seme e i lemmi analitici del paper. Questa deduzione è del referee GPT e attende un secondo referee. [Mappa e interpolazione](../paper-2026/paper.tex#L219) · [Verifica razionale](check_constants.py)

## Riproduzione

Dalla radice del repository eseguire il calcolo razionale con `.venv/bin/python review-lean-seed/check_constants.py`. Da `lean-pilot/` eseguire il comando originale. Per gli assiomi concatenare il sorgente invariato e il frammento di comandi in una copia nella cartella della revisione. Aggiungere `$HOME/.elan/bin` al PATH se necessario. La revisione ha eseguito i due controlli in sequenza con `nice`, quattro thread e misura RSS via `/usr/bin/time`.

```bash
LEAN_NUM_THREADS=4 lake env lean LeanPilot/SeedCriterion.lean
cat LeanPilot/SeedCriterion.lean ../review-lean-seed/Axioms.lean.inc > ../review-lean-seed/SeedCriterionAxioms.lean
LEAN_NUM_THREADS=4 lake env lean ../review-lean-seed/SeedCriterionAxioms.lean
rg -n 'sorry|admit|\baxioms?\b|native_decide|\bunsafe\b|implemented_by' \
  LeanPilot/{SeedCriterion,SpectralMatrix,SpectralV,Doubling}.lean
```

## English version

### Statement hypotheses

**P** denotes a finite type with decidable equality, real PSD T, and an index i₀ with λ₀ > 0. **M** adds that λ₀ is maximal. Times and scale indices are natural numbers. Telescope theorems inherit M on each slice. H2 is scalar doubling along the dyadic chain, and H3 is the bound on the seed.

| Theorem | Hypotheses beyond the parameters |
| --- | --- |
| `trace_pow_eq`, `defect_spectral` | P |
| `defect_nonneg` | M |
| `ratio_le_of_defect` | M, d ≤ ε, i ≠ i₀ |
| `ratio_le_gSharp` | The preceding hypotheses and ε < log 2 |
| `gap_of_defect` | The preceding hypotheses and λᵢ > 0 |
| `TransferTelescope.Δ_nonneg`, `defect_le_Δ` | M on each slice |
| `decay` | H2, K ≥ 0 |
| `decay16` | H2 with K = 16, Δ(n₀) ≤ 0.031 |
| `criterion` / `criterion_gap` | H2, K ≥ 2, KΔ(n₀) ≤ q < 1, i ≠ i₀ on the chosen dyadic slice. `criterion_gap` also requires λᵢ > 0 |
| `criterion16_gap` | H2 with K = 16, Δ(n₀) ≤ 0.031, i ≠ i₀ and λᵢ > 0 on the chosen slice |
| `lemmaA` / `lemmaA_matrix` | 0 ≤ y ≤ a ≤ 1, y² ≤ b / P, a ≤ 1, j ≠ i₀ |

[Lean source](../lean-pilot/LeanPilot/SeedCriterion.lean)

**Edge cases [proved].** `Matrix.trace` sums the diagonal of T^t, with T^0 = I. `nu` sums natural scalar powers over `univ.erase i₀`, so b = Σyᵢ². Also 0^0 = 1. Repeated maxima contribute yᵢ = 1 and give d ≥ log 2. Zero eigenvalues contribute yᵢ = 0 for t > 0 and are excluded from the logarithmic gap. `Real.log 0 = 0` and `Real.log (-x) = Real.log x` have no effect on positive traces, but make `defect` a total extension outside P. For example T = 0 and t > 0 give d = 0 in Lean. λ₀ > 0 and the logarithmic hypotheses justify the divisions, including 1/q (or 1/g) by positivity of the ratio. The definition of `gSharp` alone permits zero denominators outside the domain used. All relevant differences are real, the chain uses 2^(k+1) with no natural subtraction, and no statement uses `rpow`. `lemmaA_matrix` formalizes the sign of the coefficients in §Q2. The β derivative and optimality of the threshold lie outside its scope. [Local Mathlib, log](../lean-pilot/.lake/packages/mathlib/Mathlib/Analysis/SpecialFunctions/Log/Basic.lean#L102) · [Local Mathlib, trace](../lean-pilot/.lake/packages/mathlib/Mathlib/LinearAlgebra/Matrix/Trace.lean#L42) · [`nu`](../lean-pilot/LeanPilot/SpectralV.lean#L31) · §Q2 (`study-monotonicity/README.md` §Q2, not in this repository)

**Strength of the hypotheses [proved].** For d ≥ 0, nonnegative weights suffice since (Σᵢ λᵢ^t)² ≥ Σᵢ λᵢ^(2t). Maximality is redundant there and for the spectral formula alone. For trace factorization alone, symmetry and λ₀ ≠ 0 suffice. K ≥ 2 suffices for the linear estimate used. Already K ≥ 1/log 2 is sufficient, since convexity gives exp(D)−1 ≤ KD on 0 ≤ D ≤ 1/K. For a fixed k the first k steps of H2 suffice. On its own, `decay` gives an iterated upper bound and describes contraction when KΔ(n₀) < 1. Given a competing index, q < 1 (or the specialized seed) excludes n₀ = 0 because the ratio to the zero power is 1. The expression log(1/q)/n₀ should still be stated with n₀ ≥ 1. The geometric content lies in identifying the Lean telescope with the cubic defect, in doubling, and in interpolation. H2 and the seed are explicit inputs. The opening Lean comment should qualify the logarithmic form with λᵢ > 0 and the upper bound g with ε < log 2.

**Instance [proved by hand].** Take n₀ = 1 and T = diag(1,1/1000) on every slice. At time t ≥ 1 put x = 1000^(−t). Then log(1+x) ≤ d(x) = 2 log(1+x)−log(1+x²) ≤ 2x and log(1+x) ≥ x/(1+x) ≥ x/2. Thus 7x/2 ≤ Δ(t) ≤ 14x, Δ(1) ≤ 0.014 and Δ(2t) ≤ 14x² ≤ 16(7x/2)² ≤ 16Δ(t)². The second eigenvalue is positive and distinct at every scale. The same data and q = 0.496 instantiate the general criterion. At t = 1 and ε = 0.031 they also meet the local gap and Lemma A hypotheses.

### Constants and inference from the tight map

**Local estimate [proved].** From (1+y)² ≤ (1+u)(1+y²), y ≤ u, and 0 ≤ u < 1, we get 2y ≤ u+uy² ≤ u+u²y. Dividing gives g = u/(2−u²). The exact smaller root is u/(1+√(1−u²)), with value 0 at u = 0. It is attained with a single excited level for 0 < u < 1. g is larger on that interval. The gain over eq. (gap) with d ≤ ε is log(2−u²). The rational intervals in the [calculation](check_constants.py) also cover ε = 0.050, with lower bounds 2.970 → 3.662. [Eq. (gap)](../paper-2026/paper.tex#L252)

**Connection [proved on the domain of `lem:map`].** For 0 ≤ θ ≤ 1, convexity of exp gives exp(θv)−1 ≤ θ(exp(v)−1). Convexity of −log(1−w), which vanishes at w = 0, gives F(θv) ≤ θ²F(v). Define A(x) = F(x), B(x) = F(2x+A(x)), D(x) = F(4x+2A(x)+B(x)), H = 4A+2B+D. Each F input shrinks by at least the factor θ when x becomes θx, hence H(θx) ≤ θ²H(x). At e = 0.031 the rational upper bounds for A, B, D are respectively 0.000496, 0.002082, 0.009224. All three inputs lie in the domain and H(e) ≤ 0.015372 < 16e² = 0.015376. By monotonicity and z ≤ Δ(n), we have Δ(2n) ≤ H(Δ(n)) ≤ 16Δ(n)² whenever Δ(n) ≤ e, and 16e < 1 closes the induction. With the paper's interpolation, d₁(n,M,M) ≤ Δ(n) for n ≤ M ≤ 2n. For n = 2^k n₀, eq. (gap) and exp(d)−1 ≤ 2d give exp(−nm_M) ≤ (0.496)^(2^k)/8 < (0.496)^(2^k). Thus m_M > log(1/0.496)/n₀ for every square M ≥ n₀, assuming the seed and the paper's analytic lemmas. This deduction is by the GPT referee and awaits a second referee. [Map and interpolation](../paper-2026/paper.tex#L219) · [Rational check](check_constants.py)

### Reproduction

From the repository root run the rational calculation with `.venv/bin/python review-lean-seed/check_constants.py`. Run the original Lean command from `lean-pilot/`. For axioms, concatenate the original source and the command fragment in a copy in the review directory. Add `$HOME/.elan/bin` to PATH if needed. The review ran the two checks sequentially with `nice`, four threads, and RSS measured by `/usr/bin/time`. [Commands above](#riproduzione)
