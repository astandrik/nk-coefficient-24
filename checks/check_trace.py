"""Controls for the trace identity in Section 7.4 and Neumann comparison in Appendix A.3."""
from fractions import Fraction as F
from itertools import product


def check():
    modes=0
    mixed=0
    for k in product(range(7),repeat=3):
        z=[F(t*t,b*b) for t,b in zip(k,(2,5,7))]
        # pi^4 is common to both sides.
        assert sum(x*y for x in z for y in z)==sum(z)**2
        if sum(t>0 for t in k)>1:
            assert sum(t*t for t in z)<sum(z)**2
            mixed+=1
        modes+=1
    identities=0
    for n in range(2,61):
        # Arbitrary deterministic moments of a finite vector. This tests
        # the algebra for the tilted mean decomposition only.
        mu=[F((i*i+1)%11-4,7) for i in range(n)]
        v=[F((i*3)%7-2,9) for i in range(n)]
        assert sum(v)!=0 or sum(x*x for x in v)>0
        g=[x+F(i+1,3*n*n)for i,x in enumerate(mu)]
        norm=lambda z:sum(x*x for x in z)
        average=sum(mu)/n
        orth=norm([x-average for x in mu])
        z2=((sum(mu)+sum(v))**2+(sum(mu)-sum(v))**2)/(2*n)
        varz=sum(v)**2/n
        trace=F(7,n)
        curvature=F(19,11)
        lhs=norm(g)-trace-curvature
        rhs=-trace+orth+1-varz+norm(g)-norm(mu)+z2-1-curvature
        assert lhs==rhs and lhs!=rhs-1
        identities+=1
    # A single surviving entry of a 64-long moving window. A piece of
    # size 4 contains it. Do not renormalize the restricted row.
    b,r,d=4,64,16
    x=[1,0,0,0]
    err=sum((a-F(1,b))**2 for a in x)
    assert err/r==F(3,256)<=F(1,2*d)<err==F(3,4)
    return dict(modes=modes,mixed_required=mixed,trace_identities=identities,
                correct_restriction=str(err/r),unit_renormalized=str(err))

if __name__=='__main__':
    import json
    if not __debug__:
        raise SystemExit('Assertions required')
    result=check()
    assert result==dict(correct_restriction='3/256',unit_renormalized='3/4',
                        mixed_required=324,modes=343,trace_identities=59)
    print(json.dumps(result,sort_keys=True))
