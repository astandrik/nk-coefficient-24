"""Count actual planted configurations, including overlaps of model terms."""
from collections import Counter,defaultdict
from itertools import combinations


def solve(case):
    r,h=case
    assert 0<=h<r and r>=2
    mask=(1<<r)-1
    cell=lambda word,i:(word>>i)&mask
    C=Counter();Y=Counter();M=Counter();R=Counter()
    for x in range(1<<(r+h)):
        left,right=cell(x,0),cell(x,h)
        if h:
            C[left,right]+=1
            for j in range(h,r):Y[left^(1<<j),right^(1<<(j-h))]+=1
            for j in range(r):
                M[left^(1<<j),right]+=1
                M[left,right^(1<<j)]+=1
                for k in range(r):
                    if j!=k+h:R[left^(1<<j),right^(1<<k)]+=1
        else:
            for i in range(r):
                M[tuple(sorted((left,left^(1<<i))))]+=1
                for j in range(i):
                    R[tuple(sorted((left^(1<<i),left^(1<<j))))]+=1
    if not h:
        assert set(M.values())=={2} and len(M)==r*2**(r-1)
        assert all((x^y).bit_count()==2 for x,y in R)
        assert len(R)==r*(r-1)//2*2**(r-1) and not set(R)&set(M)
        return dict(r=r,h=h,adjacent=len(M),distance2=len(R),
                    energy=sum(v*v for v in M.values()),orientations=2)
    assert set(C)==set(Y) and set(C.values())=={1} and set(Y.values())=={r-h}
    count=Counter()
    for x,y in set(C)|set(Y)|set(M)|set(R):
        core=((x>>h)^(y&((1<<(r-h))-1))).bit_count()
        count[core]+=1
        pure=r*C[x,y]-Y[x,y]
        if core==0:
            assert M[x,y]==2*h and pure==h
            assert pure-M[x,y]==-h  # not a sum of the two squared energies
        elif core==1:
            assert M[x,y]==2 and not pure
        else:
            assert core==2 and R[x,y]==2 and not M[x,y] and not pure
    assert count[0]==2**(r+h) and count[1]==(r-h)*2**(r+h)
    assert count[2]==(r-h)*(r-h-1)*2**(r+h-1)
    assert sum(v*v for v in M.values())==4*2**(r+h)*(r-h+h*h)
    return dict(r=r,h=h,adjacent=count[1],aligned=count[0],distance2=count[2],
        mixed_overlap=len(set(R)&set(M)),energy=sum(v*v for v in M.values()))
