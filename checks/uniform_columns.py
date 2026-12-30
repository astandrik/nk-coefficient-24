"""Rational endpoint check on complete windows. Costs U[0,1], no approximation.
The test of shifts is local. No extrapolation to growing adjacent windows.
"""
from fractions import Fraction as Q
from math import comb,factorial as fac
from functools import reduce


def mul(x,y):
    c=[0]*(len(x)+len(y)-1)
    for i,a in enumerate(x):
        if a:
            for j,b in enumerate(y):
                c[i+j]+=a*b
    return c


def power(x,n):
    z=[1]
    for _ in range(n):
        z=mul(z,x)
    return z


def der(x,k=1):
    return [x[i]*comb(i,k)*fac(k) for i in range(k,len(x))]


def integrate(k,*args):
    p=reduce(mul,args)
    return sum(Q(a*((k+1)**(j+1)-k**(j+1)),j+1)for j,a in enumerate(p))


def solve(r):
    assert r>=5
    # On [k,k+1] the cdf of sum of r uniforms is H/r! .
    norm=fac(r)**(r+1)
    central=[Q(0)]*4
    competitor=[Q(0)]*4
    price=tr=mean_score=curvature=Q(0)
    for k in range(r):
        H=[sum((-1)**u*comb(r,u)*comb(r,j)*(-u)**(r-j) for u in range(k+1)) for j in range(r+1)]
        f=der(H)
        Hm=power(H,r-1)
        Hr=mul(H,Hm)
        for degree in range(4):
            central[degree]+=integrate(k,f,der(Hr,degree))
            competitor[degree]+=(-1)**degree*integrate(k,f,Hm,der(H,degree))
        # E X rho'(X), with a centered coordinate in raw (unstandardized) units.
        mean_score+=integrate(k,f,f,Hm,[-r,2])/2
        curvature+=integrate(k,f,f,f,power(H,r-2))-integrate(k,f,der(f),Hm)
        price+=integrate(k,f,f,Hm)
        tr+=integrate(k,f,der(mul(f,Hm),2))
    assert central[0]==competitor[0]==Q(norm,r+1)
    assert all(central[k]+r*competitor[k]==0 for k in range(1,4))
    assert central[3]==r*tr and tr==-competitor[3]
    assert price>0 and curvature>0
    # Negative control: treating a uniform as a Gaussian of variance 1/12
    # does not give an exact integration-by-parts identity for all r.
    residual=(central[2]/12-mean_score)/central[0]
    assert residual!=0
    return dict(r=r,one_peak=str(central[0]/norm),single_shift=str(central[1]/central[0]),
                third_tie=str(tr/price),uniform_ibp_defect=str(residual),
                curvature=str(curvature/central[0]))
