"""Exact finite checks of the signed gap decomposition and of the replica criterion."""
from itertools import combinations, product
from fractions import Fraction as F
from math import comb,prod


def subsets(a):
    return [frozenset(b) for n in range(len(a)+1) for b in combinations(sorted(a),n)]


def neighbors(J,n):
    return frozenset(y for i in J for y in (i,(i+1)%n))


def coefficients(n):
    # Formal monomial records products of maximal connected marginal densities.
    # A present edge means the whole gap is observed.
    ids=frozenset(range(n))
    def components(A,J):
        pool=set(A)
        ans=[]
        while pool:
            part={pool.pop()}
            while True:
                adj={v for j in J if j in part or (j+1)%n in part for v in (j,(j+1)%n)}
                new=pool & adj
                if not new:break
                part.update(new)
                pool-=new
            ans.append((tuple(sorted(part)),tuple(j for j in sorted(J) if j in part)))
        return tuple(sorted(ans))
    def signed_terms(include_both):
        out={}
        for S in subsets(ids):
            A=neighbors(S,n) if include_both else S
            for J in subsets(S):
                # Isolated factors are fixed independent of the selected subset.
                key=tuple(sorted(components(A,J)+components(ids-A,[])))
                out[key]=out.get(key,0)+(-1)**(len(S)-len(J))
        return {k:v for k,v in out.items() if v!=0}
    ideal={components(ids,ids):1}
    assert signed_terms(True)==ideal
    # The simplistic one-sided choice drops the next vertex of a selected
    # gap when it is not itself active. The cut terms would be invalid.
    omitted=sum(bool(neighbors(S,n)-S) for S in subsets(ids))
    return (3**n,omitted)


def replica(k):
    # Each replica may keep or forget one gap. Shared-cell equivalence
    # classes are determined by the retained replicas for that gap.
    reps=frozenset(range(k))
    cases=zero=nonzero=wrong=0
    for labels in product(range(3),repeat=k):
        if labels[0]!=0:continue
        coeff={}
        for use in subsets(reps):
            groups=[tuple(i for i in sorted(use) if labels[i]==a) for a in range(3)]
            mask=tuple(g for g in groups if len(g)>=2)
            coeff[mask]=coeff.get(mask,0)+(-1)**(k-len(use))
        cases+=1
        has_single=any(labels.count(i)==1 for i in labels)
        if has_single:
            assert not any(coeff.values())
            zero+=1
            wrong+=int(len(set(labels))<k)
        else:
            assert any(coeff.values())
            nonzero+=1
    return [cases,zero,nonzero,wrong]


def projection(n):
    # Cross check exactly on a correlated joint density (uniform spins as base).
    # A factor local to each edge and its two adjacent sites. Its mean over
    # the gap variable is one. Dropping a gap thus cuts the joint law.
    ids=frozenset(range(n))
    fields=[F(i+1,2*n+3) for i in range(n)]
    def factor(x,g,i):
        return 1+F(g[i]*(x[i]+2*x[(i+1)%n]),5)
    count=0
    gap2=F()
    for x in product((-1,1),repeat=n):
        local=[1+v*a for a,v in zip(x,fields)]
        U=prod(local)
        for g in product((-1,1),repeat=n):
            joint=U*prod(factor(x,g,i) for i in ids)
            total=F()
            for S in subsets(ids):
                touched=neighbors(S,n)
                limited=sum((-1)**(len(S)-len(J))*prod(factor(x,g,i) for i in J)
                            for J in subsets(S))*prod(local[i]for i in touched)
                total+=prod(local[i]for i in ids-touched)*limited
            assert total==joint
            count+=1
            gap2+=(total-U)**2
    assert gap2>0
    return [count,str(gap2/count)]


def solve(case):
    name,n=case
    if name=='order':
        return {'order':n,'terms':list(coefficients(n))}
    if name=='replica':return {'k':n,'counts':replica(n)}
    if name=='projection':return {'n':n,'joint':projection(n)}
    raise ValueError(case)
