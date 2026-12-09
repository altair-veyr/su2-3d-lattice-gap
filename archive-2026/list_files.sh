#!/usr/bin/env bash
# Prints, one per line and in C-locale sorted order, the project-relative paths that belong to the archive
# (the files hashed in MANIFEST.sha256). Read-only. Run from anywhere.
set -euo pipefail
export LC_ALL=C
cd "$(dirname "$0")/.."
DIRS="paper-2026 paper-ff review-fluxfree review-gpt-ff review-day2 lemma-u1 certify-ff review-cff4 review-cfb review-e10
band-grid band-grid-2 review-band-grid-2 review-band-grid-2-full insertion-proof review-insertion seed-reimpl review-opus
lemma-M review-lemma-M su2-traces complete-theory review-lemmaV review-lemmaV-gpt review-sa-bh review-sa-bh-gpt
review-paper-astra review-paper-final lit-2026 biblio-2026 review-twist architecture su2-final su2-tail su2-magnetic"
{
  # pruned: caches, compiled objects, ELF binaries (rebuildable from sources), Lean build tree
  find $DIRS -type f \
     -not -path '*/__pycache__/*' -not -name '*.pyc' \
     -not -path 'seed-reimpl/cache/*' \
     -not -path 'lemma-M/out/*.pkl' \
     -not -path 'review-day2/ising' \
     -not -name '.gitignore' \
     -not -path 'paper-2026/paper.aux' -not -path 'paper-2026/paper.toc' -not -path 'paper-2026/paper.out' \
     -not -path 'paper-2026/paper.blg' -not -path 'paper-2026/paper.log'
  # lean-pilot: sources only (no .lake, no .github)
  ls lean-pilot/lakefile.toml lean-pilot/lake-manifest.json lean-pilot/lean-toolchain lean-pilot/LeanPilot.lean \
     lean-pilot/README.md lean-pilot/LeanPilot/*.lean
  # sa-3d: only our own notes, NOT sa-3d/src/ (third-party manuscripts)
  ls sa-3d/summary.md sa-3d/interface.md
} | sort -u
