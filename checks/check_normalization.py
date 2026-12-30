"""Exact checks of the two changes of conditional measure in the box argument."""
from fractions import Fraction as Q
from math import comb


def uniform(p):
    return sum(Q(c,i+1) for i,c in enumerate(p))


def integral(p,j,scale):
    # Integral of p(x)*scale*(1+x)^j over [0,1].
    return scale*sum(Q(c*comb(j,k),i+k+1)
                     for k in range(j+1)for i,c in enumerate(p))


def check():
    # u'=x(1-x) obeys both Neumann boundary conditions. h=0.
    q=(1,-4,4)                # (u'')^2
    g=(0,0,1,-2,1)            # (u')^2
    tq,tg=uniform(q),uniform(g)
    assert tq==Q(1,3) and tg==Q(1,30)
    # 9 is a rational lower bound on the Neumann gap pi^2.
    assert tq>=9*tg>0
    bad_first=bad_last=0
    checked=0
    for j in range(7):
        same=None
        for a in [Q(1,8),Q(1,2),Q(1),Q(2),Q(8)]:
            # A(x)=-log(a)-j*log(1+x) is smooth convex on the box.
            lo,hi=a,a*2**j
            Z=integral([1],j,a)
            eq=integral(q,j,a)/Z
            eg=integral(g,j,a)/Z
            assert lo<=Z<=hi
            assert eq>=lo/Z*tq>=lo/Z*9*tg>=lo/hi*9*eg
            invariant=(eq,eg,lo/Z,lo/hi)
            if same is None:
                same=invariant
            assert same==invariant
            # The two contested comparisons do not involve the gap:
            # remove its common positive factor in the last one.
            first=eq>=lo*tq
            last=lo*tg>=lo/hi*eg
            bad_first+=int(not first)
            bad_last+=int(not last)
            if j==0:
                assert eq==tq and eg==tg
                assert first==(a<=1) and last==(a>=1)
            checked+=1
    assert bad_first and bad_last
    return dict(corrected=checked,failed_first_without_normalizer=bad_first,
                failed_last_without_normalizer=bad_last,
                constant_weights=['1/2','2'],distinct_potentials_up_to_shift=7)


if __name__=='__main__':
    import json
    if not __debug__:
        raise SystemExit('Assertions must be enabled')
    print(json.dumps(check(),sort_keys=True))
