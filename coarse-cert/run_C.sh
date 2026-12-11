#!/bin/bash
cd "$(dirname "$0")"
while pgrep -f run_B.sh >/dev/null; do sleep 20; done
for b in 6667/10000 699/1000; do t=${b//\//_}
  ./run_g.sh B242_b${t}_EP8 2 2 $b 4 8 14 10
  ./run_g.sh A222_b${t}_EP10 2 2 $b 2 10 16 10
  ./run_g.sh C442_b${t}_EP6 4 2 $b 4 6 12 6
done
./run_g.sh B242_b11709_10000_EP10 2 2 11709/10000 4 10 16 10
./run_g.sh B242_b15644_10000_EP10 2 2 15644/10000 4 10 16 10
