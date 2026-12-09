"""Validation: strand engine versus every closed formula of su2-beta (double).

All pairs of states of P (and the charged loop shells) are evaluated; entries
with a closed formula must agree to 1e-11, entries that su2-beta only bounds
(Cauchy-Schwarz) must lie inside the bound."""
import sys
import time
sys.path.insert(0, ".")
from extended import Arithmetic, Spatial, small_geometry, complement_shell
import strand_states as SS

beta = float(sys.argv[1]) if len(sys.argv) > 1 else 1.5
ar = Arithmetic(False)
lat, chosen, *_ = small_geometry(12, "loops")
ref = Spatial(lat, beta, ar)
sp = SS.install(Spatial(lat, beta, ar))
t = time.time()
pairs = []
for c in range(4):
    states = [s for s in chosen if s.center == c]
    if c in (1, 2):
        states += [s for s in complement_shell(lat, tuple(chosen), c, 7) if s.loop]
    pairs += [(a, b) for i, a in enumerate(states) for b in states[:i+1]]
processes = int(sys.argv[2]) if len(sys.argv) > 2 else 12
assert 1 <= processes <= 16
SS.prefill(sp, pairs, processes)
worst = exact = bounded = 0
ratio = []
for a, b in pairs:
    r = ref.pair(a, b)
    v = sp.pair(a, b)
    if isinstance(r, tuple):
        bounded += 1
        assert abs(v) <= r[1]*(1+1e-9), (a, b, v, r)
        ratio.append(abs(v)/r[1] if r[1] else 0)
    else:
        exact += 1
        d = abs(v-r)
        assert d <= 1e-11*max(1, abs(r)), (a, b, v, r)
        worst = max(worst, d)
print(f"beta={beta}: {exact} closed-form entries agree (max diff {worst:.1e}); "
      f"{bounded} bounded entries inside the Cauchy-Schwarz bound "
      f"(mean |exact|/bound {sum(ratio)/max(1,len(ratio)):.3f}); "
      f"{len(sp.engine.memo)} canonical keys, {time.time()-t:.0f}s")
errs = [e for (v, e) in sp.engine.memo.values()]
print(f"max rigorous binary64 radius over all keys: {max(errs):.3e}")
