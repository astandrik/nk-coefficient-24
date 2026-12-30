"""Bivariate rational control of the integrated identity in Appendix A.3."""
from fractions import Fraction as Q
from collections import defaultdict


def add(*parts):
    out=defaultdict(int)
    for p in parts:
        for key,c in p.items():
            out[key]+=c
    return {k:c for k,c in out.items() if c}


def scale(a,p):
    return {k:a*v for k,v in p.items() if a*v}


def mul(p,q):
    out=defaultdict(int)
    for (i,j),v in p.items():
        for (k,l),w in q.items():
            out[i+k,j+l]+=v*w
    return dict(out)


def derivative(p,axis):
    return {(i-int(axis==0),j-int(axis==1)):v*(i,j)[axis]
            for (i,j),v in p.items() if (i,j)[axis]}


def integral(p):
    return sum(Q(c,(i+1)*(j+1)) for (i,j),c in p.items())


def solve(case):
    m,a,b=case
    assert 2<=m<=4 and min(a,b)>=1
    q={(0,0):1,(1,0):a,(0,1):b}
    # The unnormalized density q^m has convex potential -m log(q).
    w=[{(0,0):1}]
    for _ in range(m):
        w.append(mul(w[-1],q))

    def norm(p,power):
        return integral(mul(w[power],mul(p,p)))

    def identity(u,neumann):
        dx=derivative(u,0)
        dy=derivative(u,1)
        dxx=derivative(dx,0)
        dyy=derivative(dy,1)
        dxy=derivative(dx,1)
        for axis,d in enumerate([dx,dy]):
            zero=add({k:v for k,v in d.items() if k[axis]==0})
            one=defaultdict(int)
            for k,v in d.items():
                one[k[1-axis]]+=v
            if neumann:
                assert not zero and not any(one.values())
        lap=add(dxx,dyy)
        drift=add(scale(a,dx),scale(b,dy))
        lhs=norm(add(mul(q,lap),scale(m,drift)),m-2)
        pure=norm(dxx,m)+norm(dyy,m)
        mixed=2*norm(dxy,m)
        convex=m*norm(drift,m-2)
        rhs=pure+mixed+convex
        if not neumann:
            assert lhs!=rhs and lhs-rhs==m*(m-1)*a*a*integral(w[m-2])
            return None
        assert lhs==rhs and mixed>0 and convex>0
        assert lhs!=rhs-mixed and lhs!=rhs-convex
        # The conditional comparison only uses one-coordinate oscillations.
        energy=norm(dx,m)+norm(dy,m)
        assert energy>0 and pure*(1+max(a,b))**m>=9*energy
        assert norm(add(mul(q,lap),scale(-m,drift)),m-2)!=rhs
        return lhs/energy

    def factor(i,axis):
        # Its derivative is (i+1)(i+2) t^i (1-t).
        return {((j,0) if axis==0 else (0,j)):v for j,v in [(i+1,i+2),(i+2,-i-1)]}

    ratios=[]
    for j,k in ((1,1),(1,3),(3,2),(4,5)):
        u=mul(factor(j,0),factor(k,1))
        ratios.append(identity(u,True))
    identity({(1,0):1},False)
    return dict(case=case,identities=len(ratios),minimum_ratio=str(min(ratios)),
                failed_wrong_drift=len(ratios),failed_without_mixed=len(ratios),
                failed_without_curvature=len(ratios),failed_free_boundary=1)
