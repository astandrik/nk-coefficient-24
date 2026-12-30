"""Gaussian checks by quadrature, plus rational controls of projection trace."""
from pathlib import Path
import json,runpy
from fractions import Fraction as F
from math import ceil
if not __debug__:raise SystemExit
root=Path(__file__).resolve().parents[1]
cases=json.loads((root/'checks/normal-cases.json').read_bytes())
expected=json.loads((root/'results/normal.json').read_bytes())
solve=runpy.run_path(str(root/'checks/normal_columns.py'))['solve']
rows=[solve(z) for z in cases]
assert len(rows)==len(expected)==14
for a,b in zip(rows,expected):
    assert (a['n'],a['order'])==(b['n'],b['order'])
    assert a['max_error']<1e-9 and b['max_error']<1e-9 and a['no_centering_error']>.01
    for k in ['p','sigma','tied_residual','no_centering_error']:
        assert abs(a[k]-b[k])<1e-10
for i in range(7):
    assert abs(rows[i]['p']-rows[i+7]['p'])<1e-11
tests=bad=0
for r in range(2,45):
    for d in sorted(set([1,2,r//2,r-1,r])):
        lengths=[(i+1)*r//d-i*r//d for i in range(d)]
        for shift in range(-r+1,r):
            start=0
            losses=[]
            for size in lengths:
                q=max(0,min(start+size,shift+r)-max(start,shift))
                residual=F(q,r)-F(q*q,r*size)
                if residual:losses.append(residual)
                start+=size
            assert len(losses)<=2 and sum(losses)<=F(2*ceil(r/d),r)
            bad+=int(bool(losses))
            tests+=1
assert bad>0
print(json.dumps(dict(quadratures=len(rows),max_error=max(r['max_error'] for r in rows),
      projection_cases=tests,nonzero_losses=bad,unsubtracted_min=min(t['no_centering_error']for t in rows))))
