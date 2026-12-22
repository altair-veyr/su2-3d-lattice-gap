# Index of the repository

All folders stay where they are (the paper and the note cite them by path); this page groups them by topic. Each line gives the folder,
what it contains, its status label and the folder of its referee report. Labels: **[D]** proved, **[cert]** computer-certified under stated
hypotheses, **[N]** numerical, **[lit]** literature reading, **[Lean]** formal proof. All referees so far are language models; no human
expert has checked the material. Many working notes are in Italian first, with an English part in the same file.

*Sintesi in italiano in fondo.*

## 0. Start here

| Folder / file | Content | Status | Review |
|---|---|---|---|
| `README.md` | overview, what is claimed and what is not, how to reproduce | — | — |
| `nucleus-state/` | **status note (Dec 2026)**: the gap uniform in the lattice spacing reduced to one statement; what is certified, numerical, open | summary | per study, below |
| `paper-2026/` | **paper** (hexagon:2612.00919): gap and uniqueness for 3D SU(2) on β ∈ [1.50, 1.80] | [D] given [cert] | `review-paper-astra/`, `review-paper-final/`, `review-opus/` |
| `note-scaling/` | **note** (hexagon:2612.01028): the doubling defect at fixed physical size | [D] reduction, [N] maps | `review-note-scaling/`, `review-note-scaling-2/` |
| `RELEASE-CHECKLIST.md`, `SOURCE_COMMIT`, `SHA256SUMS` | release record, privacy pass, checksums | — | — |

## 1. The certified band β ∈ [1.50, 1.80] (paper)

| Folder | Content | Status | Review |
|---|---|---|---|
| `archive-2026/` | reproducibility archive of the paper, manifests, environment | — | — |
| `certify-ff/` | strict FF seed at n = 2 | [cert] | `review-cff4/` |
| `band-grid/`, `band-grid-2/` | continuous band for hypothesis H1 (cells on [1.50, 1.80]) | [cert] | `review-band-grid-2/`, `review-band-grid-2-full/`, `review-cfb/`, `review-e10/` |
| `seed-reimpl/` | independent re-implementation of the FF seed at β = 1.5 (2×2 slice library) | [cert] | `review-opus/` |
| `insertion-proof/` | proof of the 2D insertion formula used by `seed-reimpl/` | [D] | `review-insertion/` |
| `lemma-M/` | β-monotonicity of the twist ratios (Lemma M) | [D]/[cert] | `review-lemma-M/` |
| `su2-traces/`, `su2-final/`, `su2-tail/`, `su2-magnetic/` | SU(2) transfer-matrix traces, the L = 4 seed, the 3³ tail, the cubic magnetic moment | [cert] | `review-twist/`, `review-day2/` |
| `full-band/` | **gap and unique periodic limit for EVERY β ∈ (0, 1.80]** (Theorem FB): certified seeds at n₀ = 2 on (0, 0.70] and n₀ = 4 on [0.50, 1.50], plus the paper's band | [cert] | `review-full-band/`, `review-seed-reimpl/` (also covers `seed-reimpl/`) |
| `lemma-u1/` | U(1) Wilson seed at β = 0.5 (control case) | [cert] | — |
| `paper-ff/` | earlier draft: doubling criteria and the cost of electric flux | [D] | `review-fluxfree/`, `review-gpt-ff/` |
| — | Lemma V and the main theorem | [D] | `review-lemmaV/`, `review-lemmaV-gpt/` |
| `sa-3d/` | interface between our seed and the Sussman–Alpöge construction (their manuscripts are not republished) | reading | `review-sa-bh/`, `review-sa-bh-gpt/` (their Theorem BH: area law on the band) |
| `architecture/`, `complete-theory/` | three-floor architecture and interfaces; towards a complete theory | plan | — |
| `lit-2026/`, `biblio-2026/` | literature survey and novelty check | [lit] | — |

## 2. Fixed physical size (note)

| Folder | Content | Status | Review |
|---|---|---|---|
| `fixed-box/` | the middle band as one statement in a box of fixed physical size (Proposition R) | [D] | `review-fixed-box/` |
| `delta-map/` | Monte Carlo map of the doubling defect Δ(n;β) | [N] | (in the note's reviews) |

## 3. The core of the continuum problem (Dec 2026)

Read `nucleus-state/README.md` first.

| Folder | Content | Status | Review |
|---|---|---|---|
| `nucleus-twist/` | reduction of (A) to Lemmas U (twist sectors) and N (neutral part); what exists in the literature | [D] | `review-nucleus/` |
| `center-twist/` | (A) as "the box does not feel the centre twists": measurement code for δ = 1 − Z_k/Z₀, κ(4→6) in `kappa46/` | [N] | (via `review-kappa-coarse/`, `review-coverage-map/`) |
| `lemma-N/` | the neutral part Δ⁰: spectral form, N does not follow from U, string model | [D]/[S] | `review-lemma-N/` |
| `scale-question/` | which physical scale; calibrating on the twist budget makes Lemma P tautological; the residual statement (C) | [D] | `review-scale-question/` |
| `lemma-P-2d/` | Lemma P in SU(2) 2D (κ = 3/4) | [D] | `review-lemma-P-2d/` |
| `lemma-P-u1/` | Lemma P in U(1) 3D (κ ∝ 1/n₀) and the ℤ₂ counterexample | [D] | `review-lemma-P-u1/` |
| `lemma-P-3d/` | Lemma P in SU(2) 3D at strong coupling; Theorems L and U | [D] | `review-lemma-P-3d/` |
| `kappa-coarse/` | κ_eff on coarse lattices n = 2, 3 | [N] | `review-kappa-coarse/` |
| `coarse-cert/` | **certified** twist budget W and neutral part Δ⁰ on the coarsest lattice n = 2 (U and N hold together at two couplings) | [cert] | `review-coarse-cert/`, `review-coarse-cert-2/` |
| `mk-test/` | a Migdal–Kadanoff decimation step à la Tomboulis; 2×2-slice code used by `coarse-cert/` | [cert]/[N] | — |
| `coverage-map/` | numerical map of the core: the U-edge is flat at ℓ_m ≈ 8 for n = 4, 6, 8; flux energies and the N model (section 4) | [N]/[S] | `review-coverage-map/` (section 1) |
| `uv-twist-bound/` | the one-sided UV bound on the twist free energy: direction, literature, routes | [D]/[lit] | `review-uv-twist-bound/` |
| `constrained-hessian/` | uniform gap of the constrained Gaussian Hessian for one blocking step | [D] | `review-constrained-hessian/` |
| `tube-lemma/` | localising the twist in a tube: correct, but the UV problem moves inside the tube | [D] | `review-tube-lemma/` |
| `hierarchical-toy/` | exact Migdal–Kadanoff model: the UV statement holds there by contraction | [D]/[N] | `review-hierarchical-toy/` |
| `tomboulis/` | the gap in Tomboulis's decimation argument, and a 3D test | [lit] | — |
| `stability-step/` | one-step stability by interpolation: exact identity, but no area "collar" (equidistribution); Lipschitz reformulation | [D]/[N] | `review-stability-step/` |
| `contraction-programme/` | Theorem A (contraction 8^{−k} of the linearised hierarchical RG) and a contraction programme for 3D | [D]/[C] | `review-contraction-programme/` |
| `gradient-flow/` | Wilson flow: preserves the twist and conserves Z_k/Z₀ exactly; no global contraction | [D]/[lit] | `review-gradient-flow/` |
| `compactness-argument/` | compactness: (C) reduces to a condition P3 on limit points | [D]/[lit] | `review-compactness-argument/` |
| `trace-bound/` | uniform heat-trace bound, close to Bałaban's UV stability, but without smallness | [D]/[N] | `review-trace-bound/` |
| `alt-formulations/` | stochastic quantisation and dual (vortex) variables; the tube-lemma proposal | [lit] | not reviewed (see `tube-lemma/`) |
| `cross-field/` | results from neighbouring fields (interfaces, random currents) with area-order errors | [lit] | not reviewed (see `stability-step/`) |
| `flux-box/` | Monte Carlo code for torelon/glueball energies and n_S(τ) on anisotropic tori (analysis in `coverage-map/` section 4) | [N] | via `review-coverage-map/` |

## 4. Formalisation

| Folder | Content | Status | Review |
|---|---|---|---|
| `lean-pilot/` | Lean 4 + Mathlib: seed + doubling ⇒ gap for finite transfer matrices; tight map; seed threshold 0.0554 (no `sorry`) | [Lean] | `review-lean-seed/`, `review-lean-doubling/`, `review-lean-threshold/` |

## 5. Update of 15 December 2026 (working material; many folders not reviewed)

| Folder | Content | Status | Review |
|---|---|---|---|
| `seed-certified/`, `seed-certified-t22/` | first certified seeds at fixed physical size (rays t = 30/17 and t = 5/2; criterion by spectral purity) | [cert] | `review-seed-certified/`, `review-seed-certified-t22/` |
| `tail-t25/` | bridge in β, size-change criterion, one-sided bound; no net gain beyond β ≈ 1.807 | [cert]/[D] | `review-tail-t25/` |
| `seed-3x3/` | certified code for 3×3 slices; **β = 2 node closed** (e(3) ≤ 0.0551, e(5) ≤ 0.0339); large raw files omitted | [cert] | `review-seed-3x3/` |
| `cells-to-2/` | code and plan for cells up to β = 2; state of 15 Dec: cell [1.80, 1.81] closed, rest not finished (superseded: see section 6, COVERED) | [cert], partial | not reviewed |
| `osare-astra/` … `osare-astra-6/`, `-12/`, `-13/`, `-14/` | exploratory proof attempts (propagation, uniqueness criteria, flux theorem, spectral criterion: gap > 0.391 for sides ≥ 8 on (0, 1.80]) | [D]/[N]/[cert] | `review-osare-astra/`, `-2/`, `-3/`, `-4/`, `-13/`, `-14/` (none for `-5/`, `-6/`, `-12/`) |
| `continuum-push/`, `monotonicity-M/`, `monotonicity-cert/` | Theorems CP, CP′; monotonicity in the middle band open; no-go for Ising | [D given hypotheses] | `review-monotonicity-M/` (continuum-push: not reviewed) |
| `continuum-toy/`, `continuum-hplus/` | toy models (SU(2) 2D, U(1) 3D); (H⁺) open for SU(2) 3D | [D]/[C] | `review-continuum-dic14/` |
| `uv-perturbative/`, `sign-of-L/` | one-loop and Symanzik reading of the seed growth; sign of the trend of L | [D]/[N]/[S] | not reviewed |
| `induction-rule/`, `middle-gap-map/` | weakest induction rule; size of the gap to Sussman–Alpöge thresholds | [D]/[K] | `review-middle-induction/` |
| `sa-bridge/`, `sa-bridge-routes/` | bridge to the Sussman–Alpöge YM3 draft as a conditional implication; routes without (Hess) | [D] conditional | `review-sa-bridge/`, `review-sa-bridge-routes/`, `review-sa-bridge-routes-2/` |
| `coverage-map/` (§5–§7), `seed-v2-analysis/`, `seed-n8/`, `center-twist/` | numerical analyses at fixed physical size; scripts and outputs only, no raw data | [N] | `review-seed-v2/` |
| `bh-foundation/` | area law from the short self-contained part of the SA argument (Theorem AL) | [D given the seed] | `review-bh-foundation/` |
| `full-band-corrected/`, `area-law-band/`, `area-law-band-opus/` | Theorem FB recomputed with corrected code; area law on (0, 1.80], two independent derivations | [cert] | `review-area-law-band/` |
| `paper-2026-v3/` | source of the published version 2 (hexagon:2612.00919v2) | paper | `review-paper-v3/` |
| `note-continuum-2026/`, `note-flux-2026/` | **drafts**: continuum programme; flux theorem (σ > 0.1278) | draft | `review-note-continuum/`, `review-note-flux/` |
| `lit-novelty-fb-al/`, `lit-stato-dic14/` | novelty check of FB/AL; state of the literature on 14 Dec | [lit] | — |
| `lean-pilot/` | new modules (CP, CP′, seed criteria, area law); see `README-2026-12-15.md` | [Lean] | — |

## 6. Update of 17 December 2026 (release 1.2.0)

| Folder | Content | Status | Review |
|---|---|---|---|
| `paper-2026-v4/` | source of the published **version 3** (hexagon:2612.00919v3); only date, abstract sentence, attributions, pointers, bibliography change | paper | `review-priority-purity/` (priority), `review-paper-v3/` (version 2 text) |
| `paper-new-2026/` | **new article, version 1** (27 pp.; spectral criterion, rectangles, all tori, tensions, β ≤ 2); not yet deposited | draft, [D given the seed] | `review-paper-new/`, `review-paper-new-2/` (GPT Sol) |
| `cells-to-2/` | cells on (1.80, 2] finished: **COVERED**, e(3) ≤ 0.061199; verdict `out/SUMMARY_final2.txt`; raw `.jsonl` not included | [cert] | `review-cells-to-2/` (Claude Opus: COVERED confirmed) |
| `review-sigma-small-beta/` | small β: gap > 1.038376 / 0.918745 / 0.651140 for sides ≥ 4, σ > 0.228103 on (0, 0.70] | [D given the seed] | itself a referee folder (GPT Sol) |
| `review-priority-purity/` | priority check: Grover, rStation, Sussman–Alpöge §18, OpenAI | [lit]/[D] | itself a referee folder (GPT Sol) |
| `lit-scoperte-dic16/` | literature survey of 16 Dec (13 entries, announcements not verified) | [lit] | — |
| `coverage-map/` (§8), `seed-n8/` | n = 12 torus twist at ℓ_m = 9 (no growth of δ; anomaly G3/G4 undecided); final n = 8 analysis; raw data omitted | [N] | not reviewed |
| `note-continuum-2026/`, `note-flux-2026/` | both **published** (hexagon:2612.02333, hexagon:2612.02790) | notes | `review-note-continuum/`, `review-note-flux/` |
| `lean-pilot/` | `SpectralGap*.lean` (spectral criterion, instance m ≥ 0.42791 for sides ≥ 6 at β = 2); see `README-2026-12-17.md` | [Lean] | — |


## 7. Update of 21 December 2026 (not a release)

| Folder | What | Status | Referee |
|---|---|---|---|
| `osare-astra-15/` | strengthened no-go for the induction rule (R_G): a reparametrisation of β, identity outside (2, 5·10^28000), breaks (R_G) at the step from the seed (n = 4, β ∈ (1.76, 1.80]); narrow | [D], [D given the seed] | `review-osare-astra-15/` (Claude Opus: correct with corrections, applied) |
| `note-continuum-2026/` | now **version 2** (hexagon:2612.02333v2, published 18 Dec 2026); version 1 in the git history | note | `review-note-continuum/` |


## 8. Update of 22 December 2026 (release 1.3.0)

| Folder | What | Status | Referee |
|---|---|---|---|
| `cells-to-2/out_n1810/`, `cells-to-2/out_near2/` | node 1.81 recomputed; last cell split at 1.9945, 1.9990: e(3) ≤ 0.055126704135 on [1.80, 2] | [cert] | `review-tension-to-2/`, `review-near2/` (GPT Sol: confirmed) |
| `tension-to-2/` | string tension on (1.80, 2]: σ > 0.101379 (tubes of side 6), gap > 0.427831 for sides ≥ 6 | [D given the seed] | as above |
| `paper-new-2026-v2/`, `paper-new-2026-v3/` | new article: version 2 (hexagon:2612.03348v2); version 3 prepared | paper | `review-tension-to-2/`, `review-near2/` |
| `note-continuum-2026-v3/` | continuum note, version 3 prepared: two no-go results added | note | `review-note-continuum-v3/` (GPT Sol: ready with corrections, applied) |
| `osare-astra-17/` | no-go with a linear action: SU(2) × (Z/32)³ violates (R_G) by a factor > 19 | [D] | `review-osare-astra-17/` (Claude Opus: correct with corrections, applied) |
| `osare-astra-16/` | one step of (R_G) using a seed at arrival; variance bound from linearity | [cert] | not reviewed |

---

## Sintesi in italiano

Le cartelle restano dove sono, perché l'articolo e la nota le citano con il loro percorso; questa pagina le raggruppa per tema.
**0** da dove cominciare (README, nota sullo stato del nucleo, articolo, nota sulla taglia fissa); **1** la fascia certificata
β ∈ [1,50; 1,80] (articolo e certificati); **2** la taglia fisica fissa (nota); **3** il nucleo verso il continuo (dicembre 2026: riduzione
ai Lemmi U e N, certificati sul reticolo grosso, mappa numerica, strade dimostrative e dove si fermano); **4** la formalizzazione in Lean.
Per ogni cartella: contenuto, etichetta (dimostrato, certificato, numerico, letteratura, Lean) e cartella del referee. Tutti i referee
finora sono modelli linguistici.
**5** (15 dicembre 2026): materiale di lavoro aggiunto: programma verso il continuo, semi a taglia fisica fissa e nodo β = 2, criterio spettrale, bozze di note, Lean; molte cartelle non sono riviste.

**Aggiornamento del 17 dic 2026 (release 1.2.0):** v3 dell'articolo pubblicato (`paper-2026-v4/`), articolo nuovo versione 1 (`paper-new-2026/`, non ancora depositato), celle fino a β = 2 (`cells-to-2/`, COVERED, rivedute da Opus in `review-cells-to-2/`), tensione su piccolo β, controllo di priorità, n = 12 (`coverage-map/` §8): vedi la sezione 6.

**Aggiornamento del 22 dic 2026 (release 1.3.0):** tensione di stringa σ > 0,101379 su tutto (0; 2] e gap > 0,427831 (lati ≥ 6) su (1,80; 2], certificati con ipotesi e confermati da GPT Sol; articolo nuovo v2 e v3; nota sul continuo v3; no-go con azione lineare (`osare-astra-17/`): vedi la sezione 8.

**Aggiornamento del 21 dic 2026 (non è una release):** no-go rafforzato sulla regola d'induzione (`osare-astra-15/`, GPT Astra; referee Opus in `review-osare-astra-15/`, corretto con correzioni, applicate): stretto, vale solo per soglie ultraviolette ≥ 5·10^28000; `note-continuum-2026/` portata alla versione 2 (hexagon:2612.02333v2): vedi la sezione 7.
