#!/bin/bash
cd "$(dirname "$0")"
for b in 6129/10000 7359/10000 9614/10000; do t=${b//\//_}; ./run_g.sh A222_b${t}_EP8 2 2 $b 2 8 14 10; ./run_g.sh B242_b${t}_EP8 2 2 $b 4 8 14 10; done
