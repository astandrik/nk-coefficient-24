"""Threshold orientation, compact shifts and an exact Taylor control."""
from fractions import Fraction as Q
from pathlib import Path
import json,runpy
if not __debug__:raise SystemExit
root=Path(__file__).resolve().parents[1]
# Work with L(z-L), for z_c=L-c loglog(r)/L. At loglog(r)>4, z_11.5
# violates the old inequality. The good and bad tests have opposite sides.
tests=0
for a in range(5,160):
    z=lambda c:-Q(c)*a
    assert z(11)>z('11.5')>z(12)+2
    for shift in [Q(1),Q('1/2'),Q(0),Q(-1)]:
        assert z(11)+shift>=z(12)
        assert z(11)+shift<=z(10)
        assert z(11)+shift+2<=z(10)+2
        tests+=1
# On [-sqrt 3,sqrt 3] take G(x)=x^3/6-x/2, so E G'=0.
moment=lambda d:Q(3**(d//2),d+1) if d%2==0 else Q(0)
assert moment(2)/2-Q(1,2)==0
assert moment(4)/6-moment(2)/2==-Q(1,5)
cases=json.loads((root/'checks/uniform-cases.json').read_bytes())
records=json.loads((root/'results/uniform.json').read_bytes())
solve=runpy.run_path(str(root/'checks/uniform_columns.py'))['solve']
assert [solve(i)for i in cases]==records
assert all(Q(v['uniform_ibp_defect'])!=0 for v in records)
print(json.dumps(dict(threshold_checks=tests,raw_derivative_zero=True,cubic_moment='-1/5',
    exact_uniform_sums=len(cases),range=[min(cases),max(cases)],wrong_gaussian_rule_rejected=len(records))))
