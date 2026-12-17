# Release checklist (to be decided by the author; nothing has been done)

- [x] Confirm licences (`LICENSE` MIT for code, `LICENSE-DATA` CC BY 4.0) and remove the "PROPOSED" lines (14 Dec 2026).
- [x] Quotation length check (9 Dec 2026): verbatim word-run comparison against the Sussman–Alpöge manuscripts (script kept in the private
      repository, `archive-2026/quote_overlap.py`): longest shared run 16 words (definitions/formulas, attributed); `complete-theory/`: none;
      paper ≤ 14 words; note ≤ 10 words. No long quotations; the earlier alarm was a false positive of a quote-mark scan.
- [x] Paper published on Hexagon on 9 Dec 2026: hexagon:2612.00919v1 (published paper.tex byte-identical to this repository's source); the note was published on 10 Dec 2026: hexagon:2612.01028v1 (published note.tex and tables byte-identical to the uploaded source; the repository copy of note.tex keeps the bibliography in note.bib).
- [ ] (was) Decide where the preprints go (arXiv needs an endorser for a new submitter; Hexagon accepts AI-assisted works with disclosure) and
      put the identifiers in `README.md` and `CITATION.cff`.
- [ ] Ideally: one reading by a human expert before wide announcement.
- [ ] Push this folder to https://github.com/altair-veyr/su2-3d-lattice-gap (repository created by the author on 9 Dec 2026, empty).
- [ ] Optional: archive on Zenodo for a DOI.
Prepared 9 Dec 2026 from the private repository at commit shown in `SOURCE_COMMIT`.

- [x] Privacy pass (9 Dec 2026): no .env/password/key/token files; no AI session traces; local home paths and the workstation hostname
      redacted in 11 files (logs and scripts; scripts now use relative paths). Because of this, the hashes of those files in
      `archive-2026/MANIFEST.sha256` and `note-scaling/MANIFEST.sha256` were regenerated in this public copy and differ from the private archive.
- [x] The name of the computing workstation was replaced by "workstation" everywhere (35 files; one file renamed to
      `su2-tail/L4/upstream-workstation.sha256`); the paper PDF was rebuilt; the old referee build `review-paper-final/paper.pdf` was removed.
      Manifests in this public copy regenerated accordingly.

- [x] 11 Dec 2026: added the studies on the core of the continuum problem (`nucleus-state/` and 30 folders with their referee reports). Privacy pass on the added files: local paths and the workstation name redacted in 28 files (job lists and scripts now use project-relative paths), 56 links to non-public folders or third-party manuscripts turned into plain text, compiled binaries and raw Monte Carlo data omitted. These files therefore differ from the private copies.
- [x] 11 Dec 2026 (evening): added `stability-step/`, `contraction-programme/`, `gradient-flow/`, `compactness-argument/`, `trace-bound/` with their referee reports, `alt-formulations/`, `cross-field/` (not reviewed), `flux-box/` (code; raw data omitted); updated `nucleus-state/`, `coverage-map/` (sections 2–4), `center-twist/`. Same privacy pass (paths and workstation name redacted, links to non-public folders made plain text, binaries omitted).
- [x] 13 Dec 2026: added `full-band/` (Theorem FB), `review-full-band/` (copies of the large data files omitted; they are in `full-band/out/`), `review-seed-reimpl/`; `seed-reimpl/` itself left unchanged (it belongs to the paper archive manifest; the referee note is in `review-seed-reimpl/`). Same privacy pass.
- [x] 15 Dec 2026 (version 1.1.0, prepared locally, not pushed): added the continuum programme, seeds at fixed physical size, the Astra explorations, notes, reviews and new Lean files (see README, section of 15 December). Same privacy pass (local paths, workstation name, links to non-public folders); excluded: `sa-3d/src`, `outreach/`, the task-brief and log folders, raw `.jsonl` data, `out/` of `cells-to-2/`, `ray44_*.json` of `full-band-corrected/`. `lean-pilot/README.md` and `LeanPilot.lean` unchanged (manifest); new versions stored beside them.
- [x] 17 Dec 2026 (version 1.2.0, prepared locally, not pushed; DOI of release 1.2 to be added): added `paper-2026-v4/` (source of version 3), `paper-new-2026/`, the cells up to β = 2 (`cells-to-2/` with `out/*/*.json` and `out/SUMMARY_final2.txt`), `review-cells-to-2/`, `review-paper-new/`, `review-paper-new-2/`, `review-priority-purity/`, `review-sigma-small-beta/`, `lit-scoperte-dic16/`, `coverage-map/` section 8, `seed-n8/` outputs, updated notes and Lean files (`lean-pilot/README.md` and `LeanPilot.lean` unchanged (manifest); new versions stored beside them with the date). Same privacy pass as in the clean repository (`privacy.py`, extended to lower-case host names); excluded: `sa-3d/src`, `outreach/`, task briefs, logs, raw `.jsonl` and `*.partial`, `out/logs`, `out/*/*.ok` and `test/` of `cells-to-2/`, `data*_out_prod/` of `coverage-map/`, the 231 MB of `center-twist/out_prod_17dic/`. Files under `archive-2026/` and those listed in `archive-2026/MANIFEST.sha256` untouched. The README of `note-flux-2026/` was left as in the 15 Dec release.
