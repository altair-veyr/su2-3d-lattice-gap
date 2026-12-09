#!/usr/bin/env bash
# Builds a deterministic tar.gz of exactly the files in MANIFEST.sha256 plus the documents of archive-2026/.
# Nothing is uploaded or published. Usage:
#   archive-2026/make_archive.sh --list            dry run: print the file list and total size (default)
#   archive-2026/make_archive.sh --build [OUT]     write OUT (default: archive-2026/out/mass_gap_YM-archive.tar.gz, ~5 MB)
# Determinism: files sorted in C locale, mtime fixed, owner 0:0, numeric ids, gzip -n.
set -euo pipefail
export LC_ALL=C
here="$(cd "$(dirname "$0")" && pwd)"
cd "$here/.."
mode="${1:---list}"
MTIME="2026-12-05 00:00:00 UTC"
DOCS="archive-2026/README.md archive-2026/MANIFEST.md archive-2026/MANIFEST.sha256 archive-2026/ENVIRONMENT.md archive-2026/REPRODUCE.md archive-2026/LICENSE-PROPOSAL.md archive-2026/MISSING_LOCAL.txt archive-2026/LICENSE-PROPOSAL.md archive-2026/list_files.sh archive-2026/gen_manifest.sh archive-2026/make_archive.sh"
list="$(mktemp)"; trap 'rm -f "$list"' EXIT
{ awk '{ sub(/^[0-9a-f]+  /, ""); print }' archive-2026/MANIFEST.sha256; for f in $DOCS; do echo "$f"; done; } | sort -u > "$list"
# consistency: the manifest must match what list_files.sh would select now
if ! diff -q <(awk '{ sub(/^[0-9a-f]+  /, ""); print }' archive-2026/MANIFEST.sha256) <(archive-2026/list_files.sh) >/dev/null; then
  echo "WARNING: MANIFEST.sha256 does not match list_files.sh; rerun archive-2026/gen_manifest.sh" >&2
fi
case "$mode" in
  --list)
    n=$(wc -l < "$list"); bytes=$(xargs -d '\n' stat -c %s < "$list" | awk '{s+=$1} END{print s}')
    cat "$list"; echo "# $n files, $bytes bytes (uncompressed). Dry run: nothing written." >&2 ;;
  --build)
    out="${2:-archive-2026/out/mass_gap_YM-archive.tar.gz}"; mkdir -p "$(dirname "$out")"
    # refuse if any hashed file no longer matches the manifest
    sha256sum -c --quiet archive-2026/MANIFEST.sha256
    tar --sort=name --mtime="$MTIME" --owner=0 --group=0 --numeric-owner --format=gnu \
        --transform 's,^,mass_gap_YM/,' -cf - -T "$list" | gzip -n -9 > "$out"
    sha256sum "$out" ;;
  *) echo "usage: $0 [--list | --build [OUT]]" >&2; exit 2 ;;
esac
