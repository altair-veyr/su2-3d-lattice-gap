# su2-3d-lattice-gap — Vega / mass_gap_YM public release

**Author:** Alberto Francescato, independent researcher (ORCID [0009-0002-5126-9256](https://orcid.org/0009-0002-5126-9256); contact: altair_veyr@proton.me).
**DOI (Zenodo):** [10.5281/zenodo.25188355](https://doi.org/10.5281/zenodo.25188355) (all versions; release v1.1.0: [10.5281/zenodo.25230302](https://doi.org/10.5281/zenodo.25230302); v1.0.0: [10.5281/zenodo.25188356](https://doi.org/10.5281/zenodo.25188356)).
**Repository:** https://github.com/altair-veyr/su2-3d-lattice-gap — a curated snapshot of the private working repository (9 December 2026; updated 11, 13, 14, 15 and 16 December 2026).
Licences: MIT for code, CC BY 4.0 for text and data (confirmed by the author, 14 December 2026).

## Reading path
1. **What is new (Dec 2026):** `nucleus-state/README.md` — two pages on the core of the continuum problem: what is proved, certified,
   numerical, and the one statement that is still open.
2. **The certified band:** `paper-2026/` (paper) and the folders it cites.
3. **Fixed physical size:** `note-scaling/` (note), `fixed-box/`, `delta-map/`.
4. **Formal proofs:** `lean-pilot/`.
5. **Everything else:** [`INDEX.md`](INDEX.md) lists all folders by topic, with a status label and the matching referee report.

## What this is
Two documents (plus, since Dec 2026, a status note on the continuum problem) and everything needed to check them:

1. **`paper-2026/`** — preprint **hexagon:2612.00919v1** (https://hexagonmath.org/2612.00919; published 9 Dec 2026) — *A volume-uniform transfer-matrix gap and a unique periodic infinite-volume limit for three-dimensional Wilson
   SU(2) lattice gauge theory at every coupling β ∈ [1.50, 1.80]: a computer-assisted proof.* A certified "seed" (the doubling defect
   Δ(4;β) < 1/20 on the whole band, certified with stated hypotheses) plus a doubling recursion and an ordinary lemma give a
   volume-uniform transfer-matrix gap and uniqueness of the periodic infinite-volume limit on that band; an area law follows via a
   theorem of Sussman–Alpöge checked by model referees.
2. **`note-scaling/`** — preprint **hexagon:2612.01028** (https://hexagonmath.org/2612.01028; published 10 Dec 2026) — *The doubling defect of three-dimensional SU(2) Wilson theory at fixed physical box size: a reduction of the
   gap problem and numerical evidence* (companion note). It reduces the gap at every β to a statement about **one periodic box of fixed
   physical size** (the project form of the Sussman–Alpöge *box inequality*, whose priority is theirs) and maps Δ numerically: with a
   physical scale the threshold Δ = 1/20 sits at L·m ≈ 12 (L√σ ≈ 2.6), consistent across lattice sizes n = 4…12 [numerical].

## What is proved, certified, numerical (read this first)
- **Proved** (given the certificate): the doubling recursion, the ordinary lemma, the assembly (Proposition R of the note).
- **Certified with hypotheses**: Δ(4;β) < 1/20 on [1.50, 1.80] (interval/rational layers re-run; the floating-point kernels and the
  hypotheses H2–H5 are listed in the paper's tables).
- **Numerical / estimates**: the map of Δ, the scaling at fixed physical size, the flux-tube reading. These are *not* proofs.
- **Not claimed**: a mass gap at every β, in the continuum, or in 4D. The middle band (β above 1.80) is reduced to one open
  non-perturbative statement, (A) in the note.

## Update, 15 December 2026: continuum programme, seeds at fixed physical size, β = 2 node, new spectral criterion
This update adds the exploratory work of 12–15 December, each folder with its status label and (where it exists) its model-referee folder.
It is a **working archive**: several items are *not reviewed*, and nothing here is a mass gap in the continuum or in 4D. The stable,
reviewed results (Theorems FB and AL for 0 < β ≤ 1.80) remain in the clean repository https://github.com/altair-veyr/su2-3d-gap-area-law ; cite that one for them.
- **Seeds at fixed physical size** (`seed-certified/`, `seed-certified-t22/`, `tail-t25/`, `seed-3x3/`, `cells-to-2/`; reviews `review-seed-certified/`,
  `review-seed-certified-t22/`, `review-tail-t25/`, `review-seed-3x3/`). [cert with hypotheses] first certified seeds along fixed rays N/β = t;
  a 3×3-slice code (β = 1.81: e(3) ≤ 0.050654). **β = 2 node:** e(3; 2) ≤ 0.055111 and e(5; 2) ≤ 0.033877 ([cert], confirmed by a model referee in
  exact rationals; thin margins 0.00045 on the variance and 0.012 on e(3)). `cells-to-2/` closes the cell [1.80, 1.81] (not reviewed); the remaining cells up to β = 2 were
  queued but are **not finished**, so continuous coverage stops at β ≤ 1.81.
- **New spectral criterion** (`osare-astra-13/`, `osare-astra-14/` with `review-osare-astra-13/`, `review-osare-astra-14/`). [D given the seeds] from a defect
  e(s) ≤ 0.1301 one gets a gap on every square slice M ≥ 2s; at β = 2 gap > 0.4279 for sides ≥ 6; on 0 < β ≤ 1.80 gap > 0.391 for sides ≥ 8 (versus
  0.0765 in Theorem FB). The Opus referee found the proofs correct. A uniform seed towards the continuum is **still open** (no-go results stand).
- **Continuum programme** (`continuum-push/`, `monotonicity-M/`, `monotonicity-cert/`, `continuum-toy/`, `continuum-hplus/`, `uv-perturbative/`, `sign-of-L/`,
  `induction-rule/`, `middle-gap-map/`, `sa-bridge/`, `sa-bridge-routes/`, and `review-*` folders). Theorems CP and CP′ [D given hypotheses]: one fixed ray with a good seed plus a
  one-sided bound would give the gap uniform in the lattice spacing; the hypotheses are open. The Sussman–Alpöge bridge holds as a conditional implication; the
  gap to their thresholds is astronomically large (`middle-gap-map/`, [K]). Several folders are not reviewed.
- **Numerics** (`coverage-map/` §5–§7, `seed-v2-analysis/`, `seed-n8/`, `center-twist/`) [N]. The n = 8 plan was still running when this archive was prepared:
  `seed-n8/` contains plan and scripts only, no data. Raw Monte Carlo data are not included (regenerate with the scripts and job lists).
- **Notes and drafts:** `bh-foundation/` (area law from a short self-contained part of the Sussman–Alpöge argument, [D given the seed], reviewed), `full-band-corrected/`
  (Theorem FB recomputed with the referee-corrected code; same upper bounds to 12 digits; the `ray44_*.json` files, identical to those of `full-band/out/`, are not repeated),
  `area-law-band/`, `area-law-band-opus/`, `paper-2026-v3/` (source of the published version 2), `note-continuum-2026/` (source of the preprint **hexagon:2612.02333**) and `note-flux-2026/` (source of the preprint **hexagon:2612.02790**), with
  `review-note-continuum/`, `review-note-flux/`, `lit-novelty-fb-al/`, `lit-stato-dic14/` (literature checks).
- **Lean** (`lean-pilot/`): new files for Theorems CP and CP′, the seed criteria and the area-law model (no `sorry`, standard axioms only, as checked by the author's
  coordinator at the time). `lean-pilot/README.md` and `LeanPilot.lean` are hashed in `archive-2026/MANIFEST.sha256` and are left unchanged; the current versions are
  `lean-pilot/README-2026-12-15.md` and `lean-pilot/LeanPilot-2026-12-15.lean.txt` (rename them to build the new modules).
- All referee work is by language models; no human expert has checked this material. Files were privacy-filtered (paths, workstation name, links to
  non-public folders); `sa-3d/src`, outreach material and logs are not included.

## Update, 16 December 2026: two companion preprints

- **hexagon:2612.02333** (https://hexagonmath.org/2612.02333) — *Uniform lattice bounds towards the continuum for three-dimensional Wilson SU(2)
  gauge theory: a single seed statement at fixed physical size — conditional theorems, reductions, no-go results and numerical evidence.*
  Source: `note-continuum-2026/` (version 1, with the n = 8 data, not reviewed). The continuum statement is **not** proved.
- **hexagon:2612.02790** (https://hexagonmath.org/2612.02790; deposited 16 December 2026) — *The flux cost and a strengthened area law for
  three-dimensional Wilson SU(2) lattice gauge theory at 0 ≤ β ≤ 1.80.* Given the certified seed Δ(4) ≤ 0.0449 of version 2, an area law with
  string tension σ > 0.127823 uniformly on 0 < β ≤ 1.80 (version 2: σ > 0.0170 at worst). Source: `note-flux-2026/`; proof `osare-astra-3/`,
  referees `review-osare-astra-3/` and `review-note-flux/`.

Both are complements to hexagon:2612.00919v2, AI-assisted and reviewed by language models only. The `note.tex` and `note.pdf` files in the two
folders are the deposited versions; the folder READMEs describe the drafting history.

## Update, 14 December 2026: version 2 published; clean repository

Version 2 of the paper is published as **hexagon:2612.00919v2** (gap and area law for every 0 ≤ β ≤ 1.80). The stable, reviewed and reproducible material behind it (certificates, code, Lean files, referee reports, one-command check) is collected in the clean repository https://github.com/altair-veyr/su2-3d-gap-area-law ; cite that one for the results. This repository remains the full working archive (including closed routes and the continuum programme as of 11–13 December).

## Update, 13 December 2026: the lattice gap for every β ∈ (0, 1.80]
`full-band/` closes the gap between strong coupling and the certified band of the paper: every β ∈ (0, 1.80] now has a certified seed
(18 cells at n₀ = 2 on (0, 0.70], 40 cells at n₀ = 4 on [0.50, 1.50], the paper's 33 cells on [1.50, 1.80]). By the doubling lemma and the
results of the paper this gives, for SU(2) Wilson in 3D, a transfer-matrix gap uniform in the volume (m_M > 0.0765 for every square slice
M ≥ 4; > 0.3144 on [0.50, 1.425]), a unique periodic infinite-volume limit and a unique OS vacuum, for every β ∈ (0, 1.80] — *certified with
stated hypotheses*. Two GPT model referees: `review-full-band/` and `review-seed-reimpl/` (the base 2×2-slice code, reviewed here for the
first time; both "correct with corrections"). No human expert has checked it yet.

## Update, 11 December 2026: the core of the continuum problem
`nucleus-state/README.md` is a two-page status note (English, with an Italian summary). In short: the gap uniform in the lattice spacing
reduces to one statement (C) — for every large β a periodic box of bounded physical size where the centre-twist budget W ≤ 0.0459 and the
neutral part Δ⁰ ≤ 0.004 (Lemmas U and N). On the coarsest lattice (n = 2) both are **certified** at two couplings (`coarse-cert/`);
numerically the U-edge is flat at ℓ_m ≈ 8 for n = 4, 6, 8 and the twist weights at fixed physical size are stable (κ ≈ 1;
`coverage-map/`, `center-twist/kappa46/`). The missing step is a one-sided ultraviolet bound; ten routes we tried and where they stop are
in the note (`nucleus-twist/`, `lemma-N/`, `lemma-P-2d/`, `lemma-P-u1/`, `lemma-P-3d/`, `scale-question/`, `uv-twist-bound/`,
`constrained-hessian/`, `tube-lemma/`, `hierarchical-toy/`, `tomboulis/`, `kappa-coarse/`, `mk-test/`). Each study has a GPT model referee
in the matching `review-*` folder, except sections 2–3 of `coverage-map/` (numerical re-analyses). Raw Monte Carlo data are not included
(size); the analysis outputs are. Links to folders that are not public were turned into plain text.

## AI assistance and review (important)
The proofs, code, computations and reviews were produced with language models from three families (Anthropic Claude, OpenAI GPT,
DeepSeek), directed by the author. **All referee work so far has been done by
language models** (reports in the `review-*` folders). **No human expert has yet checked the proofs.** Please read the results with this in mind;
corrections and expert comments are very welcome.

## Reproducing
- Paper: `archive-2026/REPRODUCE.md` (commands and expected outputs), `archive-2026/ENVIRONMENT.md` (software), `archive-2026/MANIFEST.sha256`
  (`sha256sum -c archive-2026/MANIFEST.sha256` from this folder). Some heavy kernels were run on a 32-thread workstation; their logs are included.
- Note: `note-scaling/` appendix and `note-scaling/MANIFEST.sha256` (`sha256sum -c note-scaling/MANIFEST.sha256` from this folder);
  Monte Carlo code in `delta-map/`, analyses in `fixed-box/`.
- Whole folder: `SHA256SUMS`.
- Lean (`lean-pilot/`, Lean 4 + Mathlib, no `sorry`, standard axioms only; `lake build` from `lean-pilot/`): spectral form of the slice defect
  and the seed + doubling criterion (`SeedCriterion.lean`). Lean checks the three-step map and the first row of Lemma 3.3 in a finite transfer
  model (`OrdinaryDoubling.lean`). The tight map gives Δ(2n) ≤ 16Δ(n)² if Δ(n) ≤ 0.031; with n₀ ≥ 1 and seed Δ(n₀) ≤ 0.031 the model gives
  n₀(log λ₀ − log λᵢ) > log(1/0.496) ≈ 0.701 for every M ≥ n₀ and i ≠ i₀ with λᵢ > 0 of the M×M slice (`Doubling16.lean`; the paper's
  bound for this row is 0.612). The model assumes a representation by traces of finite real PSD matrices, side symmetry and ℓᵖ monotonicity;
  the infinite-dimensional Wilson transfer stays out. The seed threshold rises from 0.050 to 0.05542, the fixed point of the tight map
  (`SeedThreshold.lean`; seed ≤ 0.055 gives n₀·m > 0.018 on every square slice M ≥ n₀). Statements reviewed by GPT model referees
  (`review-lean-seed/`, `review-lean-doubling/`, `review-lean-threshold/`).

## Layout
Folders are not moved (the paper and the note cite them by path). [`INDEX.md`](INDEX.md) groups them: 0 start here · 1 the certified
band (paper) · 2 fixed physical size (note) · 3 the core of the continuum problem · 4 Lean. `review-*` folders are model-referee reports;
working notes are partly in Italian (each README has an English part).

## Licence
Code: MIT (`LICENSE`). Text, data, logs and certificates: CC BY 4.0 (`LICENSE-DATA`). Third-party manuscripts are **not** included and are
cited instead.

---

## Sintesi in italiano
**Aggiornamento del 15 dicembre 2026 (versione 1.1.0):** aggiunti il programma verso il continuo, i semi a taglia fisica fissa (nodo β = 2 certificato e rivisto da un modello), il nuovo criterio spettrale (gap > 0,391 per lati ≥ 8 su (0; 1,80]), le note in bozza e i file Lean nuovi. Molte cartelle non sono ancora riviste; il continuo resta aperto. Risultati stabili: repository pulito.
**Aggiornamento del 13 dicembre 2026:** `full-band/` estende il gap reticolare (gap uniforme nel volume, limite periodico e vuoto unici) a **ogni β ∈ (0; 1,80]**, certificato con ipotesi e rivisto da due referee-modello.
**Come orientarsi:** `nucleus-state/README.md` per lo stato attuale del nucleo; `INDEX.md` per l'elenco di tutte le cartelle per tema.
**Aggiornamento dell'11 dicembre 2026:** la nota `nucleus-state/README.md` riassume lo stato del nucleo verso il continuo: il gap uniforme
nel passo si riduce a un solo enunciato (C) sulle funzioni di partizione con twist del centro in una scatola di taglia fisica limitata; il lato
del reticolo grosso è certificato (n = 2), l'evidenza numerica è forte (n = 4, 6, 8), manca una stima ultravioletta a senso unico.

Cartella pronta per un eventuale repository pubblico, **non ancora pubblicata**: articolo (gap e unicità certificati su β ∈ [1,50; 1,80]),
nota sullo scaling (riduzione della fascia a una scatola di grandezza fisica fissa, priorità dello schema a Sussman–Alpöge) e tutto ciò che
serve a ricontrollarli. Tutti i referee finora sono modelli linguistici; nessun esperto umano ha ancora controllato le dimostrazioni.
Licenze e lista di controllo (`RELEASE-CHECKLIST.md`) sono proposte da confermare.
