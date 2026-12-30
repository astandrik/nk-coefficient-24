"""Exact rank-two contraction for the adjacent width-two model with -Exp(1) entries.

The table variables are positive COSTS; smaller is better.  In each observed table
we sort the four costs and integrate their three nontrivial gaps.  The common
comparison, when present, cuts the gap orthant by one linear inequality per
replica.  No sampling or floating-point operations enter the integration.
Only public integer case parameters are required.  See finite-check.md.
"""
from collections import defaultdict
from fractions import Fraction as Q
from itertools import permutations, product
from math import gcd, lcm, prod, factorial


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def basis(n):
    return tuple(tuple(int(i==j) for i in range(n)) for j in range(n))


def cones(rays, conditions, jacobian=1):
    """Decompose by a positive/negative coefficient pair. Boundaries have zero mass."""
    if not conditions:
        yield rays, jacobian
        return
    row=conditions[0]
    a=[dot(row, r) for r in rays]
    i=max(range(len(a)), key=a.__getitem__)
    j=min(range(len(a)), key=a.__getitem__)
    if a[i] <= 0:
        return
    if a[j] >= 0:
        yield from cones(rays, conditions[1:], jacobian)
        return
    g=gcd(a[i], -a[j])
    u,v=-a[j]//g, a[i]//g
    shared=tuple(u*x+v*y for x,y in zip(rays[i],rays[j]))
    assert dot(row,shared)==0
    for index,factor in ((i,u),(j,v)):
        new=rays[:index]+(shared,)+rays[index+1:]
        yield from cones(new, conditions, jacobian*factor)


def cost_vectors(order, side, dimension):
    # order lists the addresses from the lowest cost to the highest.
    ans={}
    for position,cell in enumerate(order):
        ans[cell]=tuple(int(3*side<=k<3*side+position) for k in range(dimension))
    return ans


def diff(row, center, mask):
    return tuple(x-y for x,y in zip(row[center],row[center^mask]))


def components(d):
    """Terms of 36*v(d). Each term has an exponential rate and two affine coordinates.
    The slope vector, if present, is added to the second coordinate only.
    """
    if min(d)>=0:
        return [(d,(12,4),None)]
    assert max(d)<=0
    return [((0,)*len(d),(18,9),None),
            (tuple(-2*x for x in d),(-6,-5),tuple(6*x for x in d))]


def moments(slopes, rays, rates):
    # Unit exponential coordinates. Common denominator D clears all rates.
    # out[mask] = E product_{i in mask} (D*slope_i . gap).
    D=lcm(*rates)
    out={0:1}
    for ray,rate in zip(rays,rates):
        add={0:1}
        for i,slope in slopes:
            v=dot(slope,ray)*(D//rate)
            if v:
                add.update({m|(1<<i):a*v for m,a in list(add.items())})
        if len(add)==1:
            continue
        nxt=defaultdict(int)
        for m,a in out.items():
            for k,z in add.items():
                if not (m&k):
                    nxt[m|k]+=a*z*factorial(k.bit_count())
        out=nxt
    return D,out


def add_integral(acc, rates0, regions, ds):
    """Add the tensor of endpoint vectors, in bit-mask order."""
    count=len(ds)
    for factors in product(*(components(d) for d in ds)):
        raw=tuple(t+sum(f[0][j] for f in factors) for j,t in enumerate(rates0))
        slopes=[(i,f[2]) for i,f in enumerate(factors) if f[2] is not None]
        # For each subset of linear terms, other slots take a constant entry.
        coefficients={0:[(0,1)]}
        for i,(_,ab,slope) in enumerate(factors):
            updated={}
            for mask,items in coefficients.items():
                updated[mask]=[(m+(bit<<i),z*ab[bit]) for m,z in items for bit in (0,1)]
                if slope is not None:
                    updated[mask+(1<<i)]=[(m+(1<<i),z) for m,z in items]
            coefficients=updated
        for rays,jac in regions:
            rates=tuple(dot(raw,ray) for ray in rays)
            D,terms=moments(slopes,rays,rates)
            denom=prod(rates)*(D**len(slopes))
            values=acc[denom]
            for mask,v in terms.items():
                mult=jac*v*(D**(len(slopes)-mask.bit_count()))
                for m,z in coefficients[mask]:
                    values[m]+=mult*z


def solve(case):
    """m,n in {1,2} are numbers of visible tables of the two replicas.
    n=0 requests a first moment.  word is the bit mask of the second replica.
    The interval [start,stop) selects the left-table permutations.
    """
    # Both tables use the low bit for the private position.
    return _integrate(case, lambda w: ((w>>2)&1) | (w&2))


def _integrate(case, right_address):
    m,n,word,start,stop=case
    assert 1<=m<=2 and 0<=n<=m and 0<=word<(2**(n+1) if n else 1)
    assert 0<=start<stop<=24
    dim=3*m
    size=4 if n==0 else 16
    acc=defaultdict(lambda:[0]*size)
    perms=list(permutations(range(4)))
    rates=(3,2,1)*m
    orthant=basis(dim)
    mass=Q(0)
    region_count=0
    for left_order in perms[start:stop]:
        left=cost_vectors(left_order,0,dim)
        for right_order in (perms if m==2 else [None]):
            right=cost_vectors(right_order,1,dim) if m==2 else left
            ds=[]
            rows=[]
            for visible,w in ((m,0),(n,word)):
                if visible==0:
                    continue
                a=w&3
                ds.append(diff(left,a,1))
                if visible==1:
                    ds.append(diff(left,a,2))
                else:
                    # The right table is labelled (private,common).
                    b=right_address(w)
                    ds.append(diff(right,b,1))
                    # Alternative costs minus central costs at the common site.
                    rows.append(tuple(-x-y for x,y in zip(diff(left,a,2),diff(right,b,2))))
            regions=list(cones(orthant,tuple(rows)))
            region_count+=len(regions)
            if not regions:
                continue
            for rays,jac in regions:
                mass+=Q(jac,prod(dot(rates,v) for v in rays))
            add_integral(acc,rates,regions,ds)
    # Each ordering has probability 1/24; gap density normalization is 3*2*1.
    norm=Q(1,4**m)
    out=[sum((Q(a[j],d)for d,a in acc.items()),Q(0))*norm/36**(2 if not n else 4)
         for j in range(size)]
    assert all(z>=0 for z in out)
    return dict(case=case,regions=region_count,mass=str(mass*norm),
                entries=[str(z) for z in out])
