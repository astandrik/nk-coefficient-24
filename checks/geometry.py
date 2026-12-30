"""Exhaustive checks of the observed-table conflict component lemma."""
from itertools import product,combinations
from fractions import Fraction as F
from math import comb


def windows(n,r):
    return [sum(1<<((i+j)%n) for j in range(r)) for i in range(n)]


def solve(case):
    n,r=case
    assert 2<=r and 2*r<=n<=14
    W=windows(n,r)
    full=(1<<n)-1
    ball=[{0}|{1<<i for i in range(n) if u>>i&1} for u in W]
    touch=[sum(1<<j for j,v in enumerate(W) if u&v) for u in W]
    outcomes={}
    pairs=[0]*r
    for y in range(1<<n):
        C=0
        for i,w in enumerate(W):
            d=w&y
            shared=ball[i].intersection({a^d for a in ball[i]})
            assert bool(shared)==(d.bit_count()<=2)
            if shared:C|=1<<i
        for h in range(r):pairs[h]+=int(bool(C&1) and bool(C&(1<<h)))
        outcomes[C]=outcomes.get(C,0)+1
    q=F(1+r+comb(r,2),2**r)
    assert pairs[0]==2**n*q
    for h in range(r):
        assert pairs[h]<=2**n*q*F(1+h+comb(h,2),2**h)
    configurations=spanning=crossing=wrapped=bad_cover=0
    distinct=set()
    # By rotation take forced conflict start t=0.
    for C,multiplicity in outcomes.items():
        if not C&1:continue
        for mask in range(1,full+1,2):
            starts=mask&C
            selected=1
            changed=True
            while changed:
                changed=False
                for i in range(n):
                    if starts>>i&1 and not (selected>>i)&1 and touch[i]&selected:
                        selected|=1<<i
                        changed=True
            U=0
            for i in range(n):
                if (selected>>i)&1:U|=W[i]
            # Maximal packing through zero, not merely the components' first table.
            pack=W[0]
            J=1
            for i in range(1,n):
                if selected>>i&1 and not pack&W[i]:
                    J+=1
                    pack|=W[i]
            assert U.bit_count()<=3*r*J and pack & ~U==0
            outside=full^U
            if U!=full:
                assert sum(1 for i in range(n) if U>>i&1 and not U>>((i+1)%n)&1)==1
            shared_after=sum(1<<i for i in range(n) if mask>>i&1 and not U&W[i])
            assert all(not U&W[i] for i in range(n) if shared_after>>i&1)
            for i in range(n):
                if mask>>i&1 and not shared_after>>i&1:
                    assert W[i]&U
                    # A crossing table can still be used. Its two used sets
                    # are disjoint and no shared cell remains on both sides.
                    assert not (W[i]&outside) or not C>>i&1
            configurations+=multiplicity
            crossing+=multiplicity*int(any(W[i]&U and W[i]&outside and mask>>i&1 for i in range(n)))
            wrapped+=multiplicity*int(bool(U&1 and U>>(n-1)&1 and U!=full))
            spanning+=multiplicity*int(U==full)
            bad_cover+=multiplicity*int(any(W[i]&~W[0] and W[i]&W[0] and starts>>i&1 for i in range(1,n)))
            distinct.add(U)
    assert spanning and bad_cover and configurations==pairs[0]*2**(n-1)
    return dict(n=n,r=r,configurations=configurations,full=spanning,crossing=crossing,
                wrapped=wrapped,arcs=len(distinct),wrong_single_window=bad_cover,pairs=pairs)
