"""A dense-in-sites check of the 6-site case. No cyclic transfer and no IBP."""
from collections import defaultdict
from itertools import combinations
from fractions import Fraction
from math import factorial, prod


def feasible_exponents():
    """Enumerate the support from window capacities, without polynomial products."""
    # A seventh slack variable converts total degree <=12 to equality.
    # Choose six bars among eighteen positions.
    selected = set()
    seed = excluded = pair_hits = pair_twice = triple_hits = 0
    for bars in combinations(range(18),6):
        seed+=1
        limits=(-1,)+bars
        d=tuple(limits[i+1]-limits[i]-1 for i in range(6))
        if max(d)>6:
            excluded+=1
            continue
        wrap=d+d[:2]
        pairs=sum(wrap[i]+wrap[i+1]>8 for i in range(6))
        if pairs:
            assert pairs<=2
            pair_hits+=pairs
            pair_twice+=int(pairs==2)
            continue
        triples=sum(sum(wrap[i:i+3])>10 for i in range(6))
        assert triples<=1
        if triples:
            triple_hits+=1
        else:
            selected.add(d)
    assert (seed,excluded,pair_hits,pair_twice,triple_hits)==(18564,6*462,6*196,6,6*69)
    assert len(selected)==seed-excluded-pair_hits+pair_twice-triple_hits==14208
    # Omitting the inequalities at the cyclic seam would accept these.
    assert (5,0,0,0,0,4) not in selected and (4,4,0,0,0,3) not in selected
    return selected


def check(expected):
    assert [expected['n'],expected['shape']]==[6,1]
    n=6
    origin=(0,)*n

    def shift(u,i,k):
        return u[:i]+(u[i]+k,)+u[i+1:]

    def times_sum(p,start):
        out=defaultdict(int)
        for u,c in p.items():
            for j in range(start,start+3):
                out[shift(u,j%n,1)] += c
        return out

    def column(p,start,q):
        # 2 times the four success polynomials, with the exponential stripped.
        out=defaultdict(int)
        for coef in [(2,2,1),(0,0,1),(0,-2,1),(2,-4,1)][q]:
            for u,c in p.items():
                out[u] += coef*c
            p=times_sum(p,start)
        return {k:v for k,v in out.items() if v}

    def center_shift(p,i):
        # Every site enters three exponentials. Differentiate the full product.
        out=defaultdict(int)
        for u,c in p.items():
            out[u]+=3*c
            if u[i]:
                out[shift(u,i,-1)]-=u[i]*c
        return out

    def mass(p):
        return sum(c*prod(factorial(j)for j in u)*4**(12-sum(u))
                   for u,c in p.items())

    other={origin:1}
    for j in range(1,6):
        other=column(other,j,0)
    base=column(other,0,0)
    support=feasible_exponents()
    assert set(base)==support and all(c>0 for c in base.values())
    # A support of the same size with one infeasible monomial must fail.
    wrong=(set(base)-{origin})|{(5,0,0,0,0,4)}
    assert len(wrong)==len(base) and wrong!=support
    marked=column(other,0,1)
    Z=mass(base)
    m1=mass(marked)
    m2,m3=[mass(column(other,0,j))for j in (2,3)]
    ds=center_shift(base,0)
    assert mass(ds)==3*m1
    d2=center_shift(ds,0)
    d3=center_shift(d2,0)
    t1=[mass(center_shift(marked,i))for i in range(3)]
    t2=[mass(center_shift(center_shift(marked,i),i))for i in range(3)]
    assert sum(t1)==mass(d2) and sum(t2)==mass(d3)
    assert sum(t2)!=3*t2[0]
    trace=sum(x*x-m1*y for x,y in zip(t1,t2))
    ans={'normalizer':Fraction(Z,2**6*4**18),'marked':Fraction(m1,Z),
         'third':Fraction(mass(d3),Z),
         'raw_second_difference':Fraction(mass(d2)+3*m2,Z),
         'raw_third_difference':Fraction(mass(d3)-3*m3,Z),
         'standardized_trace':Fraction(trace,m1*m1)}
    for key,v in ans.items():
        assert str(v)==expected[key],(key,v,expected[key])
    return dict(monomials=len(base),compared=len(ans),raw_marked_second=[str(Fraction(x,m1))for x in t2],
                exact={k:str(v)for k,v in ans.items()})
