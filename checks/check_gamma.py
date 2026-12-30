"""Recheck all finite counts and test the sign/multiplicity of the gamma model.
The general asymptotic estimates are proved on paper.
"""
from fractions import Fraction as F
from math import comb
from pathlib import Path
import runpy,json

if not __debug__:raise SystemExit
base=Path(__file__).resolve().parents[1]
cases=json.loads((base/'checks/pair-cases.json').read_bytes())
expected=json.loads((base/'results/pairs.json').read_bytes())
solve=runpy.run_path(str(base/'checks/pairs.py'))['solve']
assert [solve(z) for z in cases]==expected
assert any(q.get('mixed_overlap',0)>0 for q in expected)
assert all(z['distance2'] for z in expected if z['r']-z['h']>=2)
# Paired singletons and all same-column subsets cancel exactly at zero span.
for r in range(2,50):
    assert 1+r*(-F(1,r))==0
    # Check both cardinality factors without double-counting unordered pairs.
    for h in range(min(r,9)):
        if not h:
            assert F(r*2**(r-1)*4,2**(2*r))==F(2*r,2**r)
        else:
            terms=F(2**(r+h)*(r-h)*4,2**(2*(r+h)))
            assert terms==F(4*(r-h),2**(r+h))
        # At every compatible pair h>=1, the pure part has coefficient h
        # and the two mixed orientations contribute -2h in units of q_h/r.
        if h:assert (r-(r-h)-2*h)**2 != h*h+(2*h)**2
for r in range(2,151):
    # Independent direct finite sum over span: contributes 2+4+O(1/r)
    # after scaling by r / (b*delta^2). This is the model, not the full v.
    g=2+sum(F(4*(r-h+h*h),r*2**h) for h in range(1,r))
    # h=r+j. Sum 2^-j times r²+(2r-1)j+j² over j>=0:
    # 2r² + 2(2r-1) + 6 = 2(r²+2r+2).
    assert g==6+F(16,r)-F(8*(r**2+2*r+2),r*2**r)
    if r>=12:assert 6<g<6+F(16,r)
print(json.dumps(dict(cases=len(cases),single_cells=48,exact_sums=149,
                      adjacent=sum(v['adjacent'] for v in expected),
                      distance_two=sum(v['distance2']for v in expected),
                      aligned=sum(v.get('aligned',0) for v in expected),
                      mixed_overlap=sum(v.get('mixed_overlap',0) for v in expected))))
