"""Combine the outward-rounded trace and Rayleigh evaluations."""
from fractions import Fraction
import json
from pathlib import Path

here = Path(__file__).resolve().parent
small = (here / "certify_small.log").read_text().splitlines()
large = (here / "rayleigh_interval.log").read_text().splitlines()
assert all(any("Exit status: 0" in line for line in log) for log in (small, large))
log_z0 = next(json.loads(line)["log_Z0_upper"] for line in small
              if line.startswith('{"trace_upper"'))
log_z3 = next(line.split()[-2:] for line in large if " large_lo " in line)
joint = 8*Fraction(log_z0[1]) - Fraction(log_z3[0])
scale = 10**10
digits = -((-joint.numerator*scale)//joint.denominator)
print("log Z0 upper", log_z0[1])
print("log Z3 lower", log_z3[0])
print(f"Delta upper <= {digits//scale}.{digits%scale:010d}")
print("below 0.050", joint < Fraction(1, 20))
print("margin at least 10%", joint <= Fraction(45, 1000))
