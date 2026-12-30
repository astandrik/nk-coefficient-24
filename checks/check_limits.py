"""Boundary controls for the hypotheses and for projections at a single span."""
from fractions import Fraction as F
from itertools import product
import json


def count(table):
    def height(x):
        return sum(row[(x[i],x[(i+1)%4])]for i,row in enumerate(table))
    result=[]
    gap=F(10)
    for bits in product([0,1],repeat=4):
        h=height(bits)
        changes=[h-height(bits[:i]+(1-b,)+bits[i+1:]) for i,b in enumerate(bits)]
        gap=min(gap,*(abs(t)for t in changes))
        if min(changes)>0:
            result.append(bits)
    return result,gap


def boundary():
    # Controls inside the support of iid U[0,1]. Only table 3 is changed.
    # Values can vary by 1/40 without changing any edge sign, since changes
    # of one edge read four table entries.
    addresses=list(product([0,1],repeat=2))
    row={(a,b): F(2-a,5) for a,b in addresses}
    fixed=[row]*3
    ends=[{(a,b):F(4 if cond(a,b) else 1,5) for a,b in addresses}
          for cond in (lambda a,b:a==0,lambda a,b:a==b)]
    counts=[]
    for end in ends:
        peaks,gap=count(fixed+[end])
        assert gap>=F(1,5)>4*F(1,40)
        counts.append(len(peaks))
    assert counts==[1,2]
    # Consequently E Var(T | first N-1 tables)>0, so saturating Z at
    # N gives a strictly negative second difference at h=N.
    # Second boundary: atomless independent entries whose law varies
    # with the address. Endpoints of support show a deterministic sign.
    for address in addresses:
        for i,bit in enumerate(address):
            if not bit:
                continue
            flipped=address[:i]+(0,)+address[i+1:]
            assert -2*sum(flipped) > -2*sum(address)+1
    return counts


def orthogonal():
    # Two centered orthonormal functions f,g on three equally likely values
    # would require division by square roots. Use independent signs instead.
    pairs=list(product(product([-1,1],repeat=2),repeat=2))
    equal=sum((x[0]*y[0]+x[0]*y[0])**2 for x,y in pairs)
    unequal=sum((x[0]*y[1]+x[1]*y[0])**2 for x,y in pairs)
    assert (F(equal,len(pairs)),F(unequal,len(pairs)))==(4,2)
    # A cancellation across spans is insufficient for the l1 conclusion.
    D=[F(1,3)]*3
    E=[F(1,3)+F(1,30),F(1,3)-F(1,30),F(1,3)]
    assert sum(D)==sum(E) and sum(abs(a-b)for a,b in zip(D,E))==F(1,15)


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('enable assertions')
    counts=boundary()
    orthogonal()
    print(json.dumps(dict(last_table_peak_counts=counts,heterogeneous_peak_count=1,
                          orientations=[4,2],equal_totals_distance='1/15')))
