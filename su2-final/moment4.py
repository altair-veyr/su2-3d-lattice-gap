"""Reuse the MB tree and electric tail with the fourth ALT moment."""
from pathlib import Path
import re

here = Path(__file__).resolve().parent
path = here.parent / "su2-magnetic/magnetic.py"
source = path.read_text()
source = source.replace("HERE / 'electric4.so'", "ROOT / 'workstation_backup/su2-magnetic/electric4.so'")
source = re.sub(r"\b3\*beta", "4*beta", source)
source = source.replace("normal(beta)**3", "normal(beta)**4")
source = source.replace("weight(n, beta)**3", "weight(n, beta)**4")
source = source.replace("geometric(beta, 9, 3, 3)", "geometric(beta, 9, 3, 4)")
source = source.replace("P3", "P4")
source = source.replace("if RIG else 0)", "if RIG else float(Fraction(geometric(4*beta, 21, 0, 16).hi, S)))")
exec(compile(source, str(path), "exec"), dict(__name__="__main__", __file__=str(path)))
