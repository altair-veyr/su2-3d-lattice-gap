#!/bin/bash
# Completamento dei tre run del round 5 interrotti il 13 dic (semi nuovi, 1200 bin; file raw/e_<N>_<beta>_b.txt, uniti da analyze.py).
cd "$(dirname "$0")"
printf '%s\n' "12 3.75 20000 1200 825 20261401 raw/e_12_3.75_b.txt" "4 1.6 20000 1300 22500 20261402 raw/e_4_1.6_b.txt" "8 1.6 20000 1300 2850 20261403 raw/e_8_1.6_b.txt" > tasks2.txt
nice -n 10 xargs -P 3 -L 1 timeout 1180 ./su2hb < tasks2.txt
date > raw/DONE2
