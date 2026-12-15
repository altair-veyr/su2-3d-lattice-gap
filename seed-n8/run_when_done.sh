#!/bin/bash
# Copia i dati del piano n=8 da workstation quando esiste seed-n8/out/DONE e lancia analyze.py -> seed-n8/out_final.txt.
# Uso (dalla radice o da qui):  bash seed-n8/run_when_done.sh [--wait]
#   senza --wait: se DONE non c'e' esce con codice 2; con --wait controlla ogni 10 minuti.
# Solo lettura sulla workstation (ssh/rsync). Calcolo locale a 1 thread. Richiede seed-v2-analysis/data_final (L(4), L(6)).
set -u
cd "$(dirname "$0")/.." || exit 1
REMOTE=workstation:mass_gap_YM/seed-n8/out
DEST=seed-n8/data_final
while ! ssh workstation 'test -e mass_gap_YM/seed-n8/out/DONE'; do
  [ "${1:-}" = "--wait" ] || { echo "seed-n8/out/DONE non ancora presente: niente analisi finale" >&2; exit 2; }
  sleep 600
done
mkdir -p "$DEST"
rsync -a --exclude ckpt "$REMOTE"/ "$DEST"/ || exit 1
rsync -a "$REMOTE"/DONE "$DEST"/DONE
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 nice -n 10 .venv/bin/python seed-v2-analysis/analyze.py "$DEST" \
  --jobs seed-n8/jobs_n8.txt --prediction sign-of-L/prediction_n8.json --list-missing > seed-n8/out_final.txt 2>&1
echo "scritto seed-n8/out_final.txt"; tail -n 22 seed-n8/out_final.txt
