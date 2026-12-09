# LICENSE PROPOSAL (to be decided by the principal investigator; nothing is published)

**Proposal.** Code (Python, C++, shell, Lean): **MIT** (or Apache-2.0 if a patent grant is wanted). Data, logs, certificates and text
(JSON/log files, READMEs, paper): **CC BY 4.0**. Put the chosen texts in `LICENSE` (code) and `LICENSE-DATA` at the archive root, with
a `CITATION.cff` naming the author as in the paper and a note that the work was produced with substantial language-model assistance
and has been checked by model referees only. The licence of Lean/Mathlib (Apache-2.0) applies to those tools and is not redistributed here.

**Do NOT include in the archive** (and do not relicense):
- `sa-3d/src/` (the Sussman-Alpoge manuscripts `YM3_*.tex`, `YMM2.pdf`/`YMM2.txt`, `s19.txt`, ... third-party; cite them by arXiv/DOI instead). Our own notes `sa-3d/summary.md`, `sa-3d/interface.md` are included.
- Any PDF of a third-party article (the folders `literature*`, `lit-continuum`, `repo-study`, ... are excluded; `lit-2026/` and `biblio-2026/` contain only our own surveys and bib entries; check before release that they do not quote long passages).
- OpenAI manuscripts: `ym-lean/src/OpenAI-YM-20261028`, `literature-ym/openai-ym-4d.md` and `literature-ym/repos/` (not in the archive).
- Cloned third-party repositories (`literature-ym/repos/`, `continuum-o3/src/`, `ym-lean/src/`).

**Check before release.** (i) Files that are ours but mention third-party text: `review-sa-bh/README.md` (may quote Sussman-Alpoge section 18) and
`complete-theory/README.md` should be read for length of quotation. (ii) `paper-2026/paper.pdf`, `paper-ff/paper.pdf`,
`review-paper-final/paper.pdf` are our own builds. (iii) Authorship statements and the model-assistance disclosure must match the journal's policy.
