#!/usr/bin/env python3
"""Plan of the sweeps for KC: sigma_target(delta) per (n, l_m) -> nblocks per node (B = 2000, 17 uniform nodes).  [stima di costo]
K = 0.6 beta^2 n_stack (conservative, pilot: K/n_stack = 0.2-0.7 beta^2), N_total = K/sigma^2, per node N/17; cost 1.0 us/site-sweep."""
import math, json, sys
from kc_run import beta_of
B = 2000
SIG = {2: {**{4: 6e-3, 5: 6e-3, 6: 5e-3, 7: 4e-3, 8: 3e-3, 9: 2e-3, 10: 1.5e-3, 11: 1e-3, 12: 8e-4}, **{l: 3e-4 for l in range(14, 34, 2)}},
       3: {4: 1e-2, 5: 1e-2, 6: 5e-3, 7: 2e-3, 8: 6e-4, **{l: 5e-4 for l in range(9, 13)}, **{l: 8e-4 for l in range(13, 17)}}}
if __name__ == "__main__":
    per, tot = {}, 0.0
    for n, d in SIG.items():
        for lm, s in d.items():
            b = beta_of(n, lm); nst = 2 * n; K = 0.6 * b * b * nst
            N = K / s ** 2; nb = max(10, math.ceil(N / 17 / B)); per[f"{n},{lm}"] = nb
            c = (nb * B * 17 + 17 * 500) * n * 2 * n * n * 1e-6 / 3600; tot += c
            print(f"n={n} l={lm:>3} beta={b:.4f} sigma={s:.1e} nblocks={nb:>6} core-h={c:.2f}")
    print("total core-h", round(tot, 2)); json.dump(per, open("plan_nblocks.json", "w"))
