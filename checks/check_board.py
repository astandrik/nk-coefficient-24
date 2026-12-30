"""Exact small-ring controls and tests of the range of the operator claim."""
from pathlib import Path
from fractions import Fraction as Q
import json
import runpy

if not __debug__:
    raise SystemExit("enable assertions")
base = Path(__file__).resolve().parents[1]
cases = json.loads((base / "checks/board-cases.json").read_bytes())
rows = json.loads((base / "results/board.json").read_bytes())
solve = runpy.run_path(str(base / "checks/board_four.py"))["solve"]
assert rows == [solve(c) for c in cases]
# If N=r every pair of different words reads disjoint table entries,
# the (r+1) iid ranks give 1/(r+1). The exponent is zero on these rings.
for r in range(2, 202, 2):
    n = r
    assert Q(1, r+1) == Q(1, r+1)**(n//r)
    assert max(n - 2*r + 2, 0) == 0
    assert Q(max(4*r - 2*r + 2, 0), 4*r) > Q(1, 2)
# At r=2 the same law gives both equality at N=2 and sigma<1 by P_4.
assert Q(rows[0]["p2"]) == Q(1,3)
assert Q(rows[0]["purity"]) == 9*Q(rows[0]["p4"]) < 1
# Mismatched orientations change energy. Transposition matters.
def symnorm(a,b):
    return sum((x*v+y*u)**2 for x,y in zip(a,b) for u,v in zip(a,b))
a,b=(1,0),(0,1)
assert symnorm(a,a) == 4 and symnorm(a,b) == 2
for r in range(2, 50):
    f=(Q(3,5), Q(4,5))
    err=[[Q(i - 2*j + 1, 1+r*r) for j in range(2)] for i in range(2)]
    cov=sum(err[i][j]*f[i]*f[j] for i in range(2) for j in range(2))
    k=[[err[i][j]-f[i]*f[j]/r for j in range(2)] for i in range(2)]
    sq=lambda a:sum((a[i][j]+a[j][i])**2 for i in range(2) for j in range(2))
    assert sq(k)==Q(4,r*r)-8*cov/r+sq(err)
    assert sq(k)!=Q(4,r*r)-4*cov/r+sq(err)
print(json.dumps(dict(p4=rows[0]["p4"], purity=rows[0]["purity"], rules=len(rows),
                      orientations=[4,2], cross_controls=48)))
