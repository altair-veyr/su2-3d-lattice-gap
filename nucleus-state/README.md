# Stato del nucleo — 3D SU(2) Wilson, gap uniforme nel passo (11 dic 2026)

*Riassunto italiano; la nota completa, pensata per lettori esperti, è in inglese più sotto: [English note](#english-note).*

**Stato di revisione.** Ogni voce riporta il proprio stato; tutti gli studi citati hanno un referee GPT, salvo le sezioni 2–3 di `coverage-map/` (rianalisi numeriche della sezione 1, rivista).
Tutto il lavoro è stato prodotto con modelli linguistici sotto la direzione del committente e controllato solo da referee-modello.

**In breve.**
- Il gap uniforme nel passo reticolare (cioè verso il continuo) segue da **un solo enunciato**: per ogni β grande esiste una scatola periodica di
  taglia fisica limitata, ℓ = 4n/β ≤ Λ, in cui il peso dei settori twistati del centro (budget W ≤ 0,0459) e la parte neutra (Δ⁰ ≤ 0,004) sono
  entrambi sotto soglia. Allora m/g² > 0,306/Λ. [D, rivisto]
- **Dal lato del reticolo grosso tutto è certificato:** a n = 2 l'enunciato vale a ℓ_m = 28 e 32 (U e N insieme) e fallisce a ℓ_m = 24. [cert, rivisto]
- **Numericamente** la soglia di U in taglia fisica è piatta (ℓ_m ≈ 8) per n = 4, 6, 8 e il peso dei twist a taglia fissa si stabilizza fra n = 4 e 6.
  [N]
- **Manca** la parte verso il continuo: una stima a senso unico, uniforme nel passo, che a taglia fissa l'energia libera del twist resti piccola (e la
  parte neutra sotto soglia). Dieci strade dimostrative si fermano tutte sullo stesso punto: confrontare l'azione effettiva con quella di Wilson al
  passo successivo con un errore d'area e non di volume (la lacuna nota della decimazione di Tomboulis).

---

## English note

# The core of the uniform mass-gap problem for 3D SU(2) Wilson lattice gauge theory: a status note

*Alberto Francescato, independent researcher (altair_veyr@proton.me). 11 December 2026. Draft for expert readers.*

**Disclosure.** The proofs, certificates, code and reviews summarised here were produced with language models (Claude, GPT) under my
direction and have been checked by model referees only; no human expert has read them yet. Labels: **[D]** proved (in the cited folder),
**[cert]** computer-certified under stated hypotheses (outward-rounded rational/interval arithmetic; BLAS DGEMM error model), **[N]** numerical
(Monte Carlo, statistical errors), **[S]** model estimate, **[C]** open. Folder names refer to the project repository; reviewed items have the
referee report in a `review-*` folder.

## 1. Setting and what is already established

SU(2) Wilson action in d = 3, β = 4/(g²a). For an n×n×n periodic box the *doubling defect* is Δ(n;β) = 8 log Z(n³) − log Z((2n)³).

- **Seed + doubling ⇒ gap [D, cert].** If Δ(n;β) < 1/20 at one n, a tight three-step doubling map gives Δ(2n) ≤ 16Δ(n)² and a transfer-matrix gap
  uniform in the volume (m n₀ > 0.701 for seeds ≤ 0.031; seeds up to 0.0554 suffice). The seed is certified on the band β ∈ [1.50, 1.80]
  (paper hexagon:2612.00919). The abstract criterion is formalised in Lean 4 for finite transfer matrices (`lean-pilot/`, no `sorry`, standard
  axioms).
- **What the continuum needs [D, reviewed].** For a gap uniform in the lattice spacing it suffices that **for every large β there is n with
  ℓ := 4n/β ≤ Λ and Δ(n;β) < 1/20**; then m/g² > 0.306/Λ. No monotonicity in n is required; β ∝ n at fixed physical size (`scale-question/`).

## 2. The reduction to twist sectors (Lemmas U and N)

Write the defect through the three tori of the telescope (n³, n×2n×n, 2n×2n×n, weights 8, 4, 2). With centre-twist partition functions Z_k and
p₀ = ¼Σ_k Z_k/Z₀ on each torus:

  Δ ≤ W + Δ⁰,  W = Σ_i w_i (−log p_{0,i}),  Δ⁰ = neutral-sector part (a Rényi-2 entropy of the neutral Gibbs state) [D, reviewed].

So **W ≤ 0.0459 (Lemma U) and Δ⁰ ≤ 0.004 (Lemma N) at the same (n, β)** give Δ < 1/20 (`nucleus-twist/`, `lemma-N/`). Direction: U asks the
twist to be almost free, F_k = −log(Z_k/Z₀) ≤ 459/140000 per mode and torus — the 't Hooft confinement criterion — i.e. an **upper** bound on
the twist free energy. N does not follow from U (explicit counterexample), but follows from U exactly in 2D [D].

**The core statement (C).** *There are Λ < ∞ and β\* such that for every β ≥ β\* some n ≤ Λβ/4 satisfies W ≤ 0.0459 and Δ⁰ ≤ 0.004.*

## 3. The coarse side is certified

- **Strong coupling [D, reviewed].** Two-sided bounds δ ∈ [δ_LO/c, c·δ_LO] at every β; certified δ ≤ 0.0032 on 2×4×2 for β ≤ 0.32 and
  δ ≤ 0.000256 on 4×4×2 for β ≤ 0.46 (`lemma-P-3d/`).
- **Transfer matrix on 2×2 slices [cert, reviewed].** δ = 1 − Z_k/Z₀ on the 2×4×2 torus for β ∈ [0.61, 1.56] with tight intervals, e.g.
  [0.004150, 0.004174] at β = 0.6129 (`coarse-cert/`, section 2).
- **Both halves at n = 2 [cert, reviewed].** At β = 0.6129 (ℓ_m = 32, ℓ = 13.1): W ∈ [0.02505, 0.02510], Δ⁰ ≤ 6.6·10⁻⁴; at β = 0.6667 (ℓ_m = 28,
  ℓ = 12.0): W ≤ 0.0349, Δ⁰ ≤ 1.3·10⁻³; at β = 0.7359 (ℓ_m = 24): W ≥ 0.0510. So (C) holds on the coarsest lattice at these two couplings and
  fails at the third (`coarse-cert/`, sections 3–4).

## 4. Numerical evidence that (C) is true

- **U-edge in physical size [N].** Using a physical scale ℓ_m fitted to the string tension, the smallest ℓ_m where W ≤ 0.0459 is 25.0, 9.5, 8.16,
  7.92 and 8.24 [8.09, 8.41] for n = 2, 3, 4, 6, 8 (in ℓ = 4n/β: 11.2, 6.4, 6.1, 6.4, 6.9): flat from n = 4 on, drift 4 → 8 of
  +0.08 ± 0.17 per two doublings (`coverage-map/`, section 3). At n = 6, ℓ_m = 8, with all
  geometries measured, W ≈ 0.031 (upper estimate 0.041 < 0.0459, with little margin).
- **Twist weights at fixed physical size stabilise [N].** δ_4(ℓ) ≈ δ_6(ℓ) ≈ δ_8(ℓ): effective κ(4→6) = 0.996, 1.023; κ(6→8) = 0.998, 0.986;
  κ(4→8) = 0.994, 1.009 at ℓ_m = 7, 8 (`center-twist/kappa46/`, `coverage-map/`).
- **N** is not measured directly (errors 4–18× the threshold). With the glueball and torelon energies measured on the full flux queue
  (torelons match the string model to 0.994), the state-counting model gives Δ⁰ at ℓ_m = 8 of 4.8·10⁻⁴ (n = 4) and 1.8·10⁻⁴ (n = 6), margins ×8 and
  ×23 (×5 and ×12 with measured twists); the N-edge lies ≥ 0.7 below the U-edge [S]. Caveat: the measured n_S(n/2) exceeds the model by 1.6–4×
  (decreasing with ℓ_m and n), so the state count is not complete (`coverage-map/`, section 4).

## 5. What is missing, and why the routes we tried stop (ten routes)

The missing piece is a **one-sided ultraviolet statement**: at fixed physical size, as β → ∞, the twist free energy stays small (and the
neutral part below threshold), with summable losses per doubling F_{k,j+1} − F_{k,j} ≤ ε_j. Every route we tried (ten so far) stops at the same point —
comparing an effective (blocked) action with the Wilson action at the next cutoff with an error of the order of the **area** of the twist, not
of the **volume**:

1. **Fine–coarse comparison (Lemma P).** Proved in SU(2) 2D (κ = 3/4); in U(1) 3D only with κ ∝ 1/n₀; false for ℤ₂; in SU(2) 3D only at
   strong coupling and not uniformly. Calibrating the scale on W makes P tautological and moves the whole difficulty to (C)
   (`lemma-P-*/`, `scale-question/`).
2. **Decimation à la Migdal–Kadanoff–Tomboulis.** Numerator and denominator of Z_k/Z₀ are controlled separately, with an extensive error in the
   logarithm: the gap of Tomboulis (0707.2179, (5.14)/(5.23)). Sector-wise decimation inequalities hold (Lieb–Thirring), but only one way
   (`lemma-P-3d/`, `tomboulis/`).
3. **Semiclassics.** On the lattice the elementary twist has a flat configuration of zero action: everything is in the fluctuations
   (`uv-twist-bound/`).
4. **Gaussian level [D, reviewed].** For the b = 2 blocking with the linearised Bałaban average, the constrained Hessian has a uniform gap
   (spectrum in [8√3−12, 12]) and the sector difference of the Gaussian effective action decays exponentially in L. But blocking preserves F_k
   exactly, so this controls the structure of the effective action, not ε_j (`constrained-hessian/`).
5. **Dual variables / tube lemma [D, reviewed].** Conditioning outside a tube of fixed physical radius gives r = E₀[R_D]; the hypothesis needed
   is already confinement at the tube scale, and in SU(2) (unlike U(1) Villain) the UV problem moves inside the tube (`tube-lemma/`).
6. **Exact-RG toy [N, reviewed].** On a Migdal–Kadanoff hierarchical model F_j at fixed physical size converges (ΔF_j ≈ C·16^{−j}): (C) holds
   there, by **contraction** along the RG trajectory, not by monotonicity or a sign (`hierarchical-toy/`).
7. **One-step stability by interpolation [D, reviewed].** An exact interpolation identity for F_{k,j+1} − F_{k,j}; but the position of the
   twist is a gauge choice, so every block contributes equally: the sector difference is volume × per-block sensitivity, with no area
   "collar". The target becomes a Lipschitz bound of F_k in the irrelevant couplings at fixed ℓ (`stability-step/`).
8. **Contraction programme [D in the toy, reviewed].** Theorem A: the linearised hierarchical RG has one marginal mode and contracts the rest
   by 8^{−k} (constant K ≤ 65.42, rational arithmetic); the observed 16 = 2 × 8. In 3D the sector difference is global (holonomies, winding
   polymers); a first Gaussian lemma L1 is proposed (`contraction-programme/`).
9. **Gradient flow [D, reviewed].** The Wilson flow preserves the twist and, with its Jacobian, conserves Z_k/Z₀ exactly; a stationary
   configuration expands by ≥ e^{4t/a²}, so there is no global contraction (`gradient-flow/`).
10. **Compactness [D, reviewed].** (C) follows if every subsequential limit has one size in the list with W < 0.0459 and Δ⁰ < 0.004 (P3); a
   uniform heat-trace bound gives the compactness and is close to Bałaban's two-sided UV stability (`compactness-argument/`, `trace-bound/`).
   P3 — the joint smallness in the limit objects — is the common obstacle again.

## 6. The question

*Is there a known way to control, uniformly in the lattice spacing, the ratio Z_k/Z₀ of centre-twisted to untwisted partition functions of
lattice SU(2) at fixed physical size — equivalently, to compare an effective action with the Wilson action at the next cutoff with an error of
the order of the twist's area rather than of the volume — or is this generally regarded as open?* Pointers to small-field/large-field
frameworks (Bałaban, Dimock), to contraction estimates on effective actions with twisted boundary conditions, or to results in other models
(interface free energies, random-current methods) that could transfer would be very welcome.

Material: paper hexagon:2612.00919, note hexagon:2612.01028, repository https://github.com/altair-veyr/su2-3d-lattice-gap (all studies cited
here are in that repository).
