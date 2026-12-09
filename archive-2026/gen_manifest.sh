#!/usr/bin/env bash
# Rebuilds MANIFEST.sha256 (SHA-256 of every archived file, paths relative to the project root mass_gap_YM/).
# Read-only on the project; writes only archive-2026/MANIFEST.sha256. Verify with:  cd mass_gap_YM && sha256sum -c archive-2026/MANIFEST.sha256
set -euo pipefail
export LC_ALL=C
here="$(cd "$(dirname "$0")" && pwd)"
cd "$here/.."
"$here/list_files.sh" | xargs -d '\n' sha256sum > "$here/MANIFEST.sha256"
wc -l < "$here/MANIFEST.sha256"
