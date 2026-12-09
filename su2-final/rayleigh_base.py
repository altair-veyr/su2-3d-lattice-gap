"""Recover a positive lower bound on the omitted disk-disk block."""
from pathlib import Path
import sys

sys.dont_write_bytecode = True
root = Path(__file__).resolve().parent.parent
code = root / 'su2-trc4' / 'code'
sys.path[:0] = [str(code), str(root / 'su2-beta')]
path = code / 'double8.py'
source = path.read_text()
old = '    ray = (v @ mat @ v)/denom'
assert source.count(old) == 1
new = '''    disk_ids = [i for i, name in enumerate(names) if disk[name]]
    cross_vac = sum(v[i]*mat[i, 0] for i in disk_ids)
    ray = (v @ mat @ v + cross_vac**2 / mat[0, 0])/denom'''
# certify.I supports multiplication but need not implement exponentiation of
# arbitrary interval expressions through NumPy, so use a scalar product here.
new = new.replace('cross_vac**2', '(cross_vac*cross_vac)')
exec(compile(source.replace(old, new), str(path), 'exec'),
     dict(__file__=str(path), __name__='__main__'))
