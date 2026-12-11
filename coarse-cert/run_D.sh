#!/bin/bash
cd "$(dirname "$0")"
while pgrep -f run_C.sh >/dev/null; do sleep 20; done
./run_g.sh B242_b32_100_EP6 2 2 8/25 4 6 14 10
./run_g.sh A222_b3_10_EP6 2 2 3/10 2 6 14 10
./run_g.sh C442_b46_100_EP6 4 2 23/50 4 6 12 6
./run_g.sh A222_b11709_10000_EP10 2 2 11709/10000 2 10 16 10
