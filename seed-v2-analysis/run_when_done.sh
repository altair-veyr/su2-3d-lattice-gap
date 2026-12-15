#!/bin/bash
# Copia i dati del piano v2 da workstation quando esiste out/DONE e lancia analyze.py -> out_final.txt.
# Uso (dalla radice del progetto o da qui):  bash seed-v2-analysis/run_when_done.sh [--wait]
#   senza --wait: se DONE non c'e' esce con codice 2 (nessuna analisi "finale"); con --wait controlla ogni 10 minuti.
# Solo lettura sulla workstation (ssh/rsync), niente lanci li'. Calcolo locale a 1 thread.
set -u
cd "$(dirname "$0")/.." || exit 1
REMOTE=workstation:mass_gap_YM/osare-astra-6/out
DEST=seed-v2-analysis/data_final
while ! ssh workstation 'test -e mass_gap_YM/osare-astra-6/out/DONE'; do
  [ "${1:-}" = "--wait" ] || { echo "out/DONE non ancora presente: niente analisi finale" >&2; exit 2; }
  sleep 600
done
mkdir -p "$DEST"
rsync -a --exclude ckpt "$REMOTE"/ "$DEST"/ || exit 1
rsync -a "$REMOTE"/DONE "$DEST"/DONE
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 nice -n 10 .venv/bin/python seed-v2-analysis/analyze.py "$DEST" --list-missing > seed-v2-analysis/out_final.txt 2>&1
echo "scritto seed-v2-analysis/out_final.txt"; tail -n 14 seed-v2-analysis/out_final.txt
