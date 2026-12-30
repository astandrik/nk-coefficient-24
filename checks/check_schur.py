"""Independent analytic exponent and numerical integral controls for the addenda."""
from fractions import Fraction as Q
from pathlib import Path
import json
import math
import runpy

if not __debug__:
    raise SystemExit("enable assertions")
base = Path(__file__).resolve().parents[1]
cases = json.loads((base / "checks/schur-cases.json").read_bytes())
rows = json.loads((base / "results/schur.json").read_bytes())
module = runpy.run_path(str(base / "checks/schur.py"))
solve = module["solve"]
assert len(cases) == len(rows) == 16
keys = ["mass","schur_ratio","half_ratio","quarter_ratio"]
measured = [solve(case) for case in cases]
for row, target in zip(measured,rows):
    assert row["j"] == target["j"] and row["steps"] == target["steps"]
    assert all(abs(row[k]-target[k])<1e-10 for k in keys)
for row, high in zip(measured[::2],measured[1::2]):
    assert row["j"]==high["j"]
    assert all(abs(row[k]-high[k])<1e-6 for k in keys)
last = measured[-1]
assert .998 < last["quarter_ratio"] < last["half_ratio"] < 1
assert abs(last["schur_ratio"]-1)<1e-8
assert abs(last["schur_ratio"]/math.sqrt(2)-1)>.29
for x in [12,13,20,25,30]:
    direct=math.erfc(x/math.sqrt(2))*math.exp(x*x/2)*math.sqrt(math.pi/2)
    assert abs(module["mills"](x)/direct-1)<3e-13
# Exponent ledger for (L, log L) in the trace, derivative and squared energy.
D=(Q(4,3),-Q(2,3))
a=(D[0]/2,D[1]/2+1)
b=(2-D[0],-D[1])
assert a==b==(Q(2,3),Q(2,3))
third=(1+a[0],a[1])
squared=(2*third[0]-4,2*third[1])
assert squared==(-Q(2,3),Q(4,3))
assert 1+Q(3,4)>third[0]   # old split would not give the refined rate
# A wrongly included leading/pure cross term would lower the exponent.
assert third[0]-2 > squared[0]
# Direct comparison with the two intervals after orthogonal reflection.
relations = 0
for c,s in [(Q(3,5), Q(4,5)),(Q(5,13),Q(12,13)),(Q(15,17),Q(8,17))]:
    assert -c*c-s*s == -1
    for eta in [Q(1),Q(1,3),Q(2,5)]:
        for j in range(-100,101):
            z = Q(j,50)
            center1,center2 = -c*z/s,s*z/c
            lo,hi = max(center1,center2)-eta,min(center1,center2)+eta
            assert max(0,hi-lo)==max(0,2*eta-abs(z)/(c*s))
            if lo < hi:
                assert -eta<=lo and hi<=eta
            relations += 1
print(json.dumps(dict(rectangles=relations,integrals=len(rows),max_mass_error=max(abs(r["mass"]-1) for r in measured),
                      largest_j=last["j"],quarter=last["quarter_ratio"],half=last["half_ratio"],
                      upper=last["schur_ratio"],rate=[str(t) for t in squared])))
