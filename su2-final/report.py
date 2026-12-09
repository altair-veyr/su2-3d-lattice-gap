"""Propagate the local loss budget to all three seams."""
import json
import math
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent


def upper2(a, b, off):
    return (a + b)/2 + math.hypot((a - b)/2, off)


def tail_bounds(mb, p4):
    ell = min(mb["ell"], p4**.25)
    a, t = mb["a"], mb["trY"]
    terms = mb["terms"]
    c4 = min(mb["c4_new"], terms["trh4"] + terms["A2Y"] + terms["Y2"]
             + terms["cross"]*ell/mb["ell"] + 4*ell**2*t + min(p4, ell*mb["P3"]))
    return min(mb["rho_new"], c4**.25, upper2(a, ell, math.sqrt(t))), c4


def mixed(h2y, y2, hy, t, rho, c4):
    xc2 = min(rho**2*t, math.sqrt(c4*y2))
    hxc = min(rho*hy, math.sqrt(h2y*xc2))
    return np.array([4*h2y, 2*y2, 4*hxc, 4*xc2, c4])


def main():
    mb = [json.loads(line) for line in (ROOT / "su2-magnetic/denominator.log").read_text().splitlines()
          if line.startswith("{")]
    rows, direction = {}, math.inf
    budgets = sys.argv[1:] or ["budget.log", "budget_dominant.log", "budget_filter.log"]
    for name in budgets:
        budget = (HERE / name).read_text().splitlines()
        assert any("Exit status: 0" in line for line in budget), name
        seen = set()
        for line in budget:
            if line.startswith("sector "):
                c = int(line.split()[1])
                values = np.array(json.loads(line[line.rindex("["):]))
                rows[c] = np.minimum(rows.get(c, values), values)
                seen.add(c)
            if line.startswith("vacuum "):
                direction = min(direction, float(line.split()[-1]))
        assert seen == {0, 1, 2}
    p4 = json.JSONDecoder().raw_decode((HERE / "moment4.log").read_text())[0]["P4"]
    correction = np.zeros(5)
    excited = np.zeros(5)
    finite_exc = 0.
    with np.load(ROOT / "su2-interp/dump_beta1.5.npz") as dump:
        eta, finite = float(dump["eta"]), float(dump["finite"])
        for c, row in enumerate(mb):
            rho, c4 = tail_bounds(row, p4[c])
            print("tail", c, rho, c4)
            n = row["nP"]
            if not n:
                correction[4] += c4
                excited[4] += c4
                continue
            h = dump[f"Hhi_{c}"]
            h2y, y2, hy, t, _ = rows[c] / np.array(
                [4, 2, 4*row["rho_new"], 4*row["rho_new"]**2, 1])
            sector = mixed(h2y, y2, hy, t, rho, c4)
            correction += sector
            if c:
                finite_exc += np.trace(np.linalg.matrix_power(h, 4))
                excited += sector
                continue
            mid = dump[f"BM_{c}"][:n, :n]
            rad = dump[f"BMerr_{c}"][:n, :n]
            values, vectors = np.linalg.eigh(mid)
            u = vectors[:, -1]
            hu = np.abs(u)
            a = values[-1]
            e = hu @ rad @ hu
            error = np.max(np.sum(rad, axis=1))
            b = max(0., values[-2] + error)
            lam_lo = a-e
            finite_exc += np.sum(np.maximum(0., values[:-1]+error)**4)
            excited += mixed(b*b*t, y2, b*t, t, rho, c4)
            w = np.abs(np.linalg.eigh(h)[1][:, -1])
            direction += 2*t*min(np.linalg.norm(u-w), np.linalg.norm(u+w))
            gamma = upper2(b, rho, math.sqrt(t))
            lam_hi = upper2(a+e, gamma, math.sqrt(direction+np.linalg.norm(rad @ hu)**2))
    large = json.loads((ROOT / "su2-tail/L4/summary.json").read_text())[0]["large_lo"]
    for name in ("rayleigh_base.log", "rayleigh.log", "rayleigh_extra.log"):
        for line in (HERE / name).read_text().splitlines():
            if " large_lo " in line:
                large = max(large, float(line.split()[-1]))
    shift = -16*math.log1p(-eta)
    s = float(finite_exc + sum(excited))
    direct = math.log(finite + sum(correction)) + 4*shift
    log_z0 = min(direct, math.log(lam_hi**4+s)+4*shift)
    log_z1 = min(2*log_z0, math.log(lam_hi**8+s*s)+8*shift)
    d1 = 2*math.log1p(s/lam_lo**4) + 8*(shift+16*math.log1p(eta))
    d2, d3 = 2*log_z1-large/2, 4*log_z1-large
    joint = min(8*log_z0-large, 4*d1+2*d2+d3)
    maximum = math.exp((.05+large)/8-4*shift)-finite
    print(json.dumps(dict(finite=finite, large_lo=large, correction=correction.tolist(), total=float(sum(correction)),
                          direction=direction, excited=excited.tolist(), finite_exc=finite_exc,
                          excited4=s, lambda_lo=lam_lo, lambda_hi=lam_hi,
                          direct=8*direct-large, d1=d1, d2=d2, d3=d3, sum_hi=4*d1+2*d2+d3,
                          joint=joint, budget=maximum,
                          residual_correction=sum(correction)/maximum,
                          residual_dominant=correction[0]/(maximum-sum(correction[1:]))), indent=2))


if __name__ == "__main__":
    main()
