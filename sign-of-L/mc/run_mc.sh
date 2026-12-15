#!/bin/bash
# [N] Prova di estensivita': placchetta su tori corti con fetta 4 volte piu' grande, stessi beta dei nodi del piano v2.
# 3 processi, 1 thread ciascuno, < 15 min. Uso: cd sign-of-L/mc && bash run_mc.sh
nice ./hb3d_aniso 3.75 24 24 3 9101 600 1000 2000 1 0 fx_24x24x3_b3.7500.jsonl c1.ckpt &
nice ./hb3d_aniso 2.50 16 16 2 9102 1000 1000 2000 1 0 fx_16x16x2_b2.5000.jsonl c2.ckpt &
nice ./hb3d_aniso 2.75 16 16 2 9103 1000 1000 2000 1 0 fx_16x16x2_b2.7500.jsonl c3.ckpt &
wait; rm -f c1.ckpt c2.ckpt c3.ckpt; touch DONE
