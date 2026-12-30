"""Exact span weights of the leading mixed-pair model.
The uniform approximation of actual NK energies by this model is analytic.
"""
from fractions import Fraction as Q
import json
from pathlib import Path

base=Path(__file__).resolve().parents[1]


def actual_pair_term(row):
    r,h=row['r'],row['h']
    # Physical unordered pairs and the two oriented contributions for each.
    number=row['adjacent']
    probability=Q(1,2**(r+h))
    return number*(2*probability/r)**2


def leading(h,r):
    if h==0:
        return Q(2,r*2**r)
    return Q(4*(r-h),r*r*2**(r+h))


def omega(h):
    return Q(1,3) if h==0 else Q(2,3*2**h)


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('enable assertions')
    rows=json.loads((base/'results/pairs.json').read_bytes())
    assert len(rows)==31
    for item in rows:
        r,h=item['r'],item['h']
        assert actual_pair_term(item)==leading(h,r)
    ratios=0
    tail_checks=0
    for r in range(2,129):
        # Ratios in the leading approximation have a missing-core factor 1-h/r.
        weights=[leading(h,r)*r*2**r/6 for h in range(r)]
        tail=Q(4,3*2**r)
        error=sum(abs(v-omega(h)) for h,v in enumerate(weights))+tail
        assert error==Q(4,3*r)*(1-Q(1,2**r))
        # The all-span error bounds every tail error. The tail starting
        # at the first omitted span has relative error exactly one.
        partial=Q(0)
        for k in range(r,0,-1):
            if k<r:
                partial+=weights[k]
            reference=Q(4,3*2**k)
            assert abs(partial/reference-1)<=error/reference
            if k==r:
                assert partial==0 and reference==tail>0
            if r==4**k:
                assert error/reference<=Q(1,2**k)
            tail_checks+=1
        # Squaring the two orientations separately halves every leading term.
        assert sum(abs(v/2-omega(h))for h,v in enumerate(weights))+tail>Q(1,2)
        ratios+=1
    assert sum(omega(h) for h in range(5))+Q(1,24)==1
    slices=[24*omega(h)for h in range(5)]+[Q(1)]
    assert slices==[8,8,4,2,1,1]
    assert sum(slices)==24 and sum(slices[1:])==16
    print(json.dumps(dict(widths=ratios,actual_counts=len(rows),tail_checks=tail_checks,
                          figure3=list(map(int,slices)))))
