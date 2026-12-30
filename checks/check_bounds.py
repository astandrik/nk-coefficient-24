"""Exact boundary, sign, rank and support-count checks for the review.
These are controls on individual steps. They do not verify any limit in r.
"""
from fractions import Fraction as Q
from math import factorial


def projection():
    total,rows,worst=0,0,Q(0)
    for r in range(2,67):
        for d in range(1,r+1):
            b=[(i*r//d,(i+1)*r//d) for i in range(d)]
            sizes=[hi-lo for lo,hi in b]
            assert sum(sizes)==r and min(sizes)>0 and max(sizes)-min(sizes)<=1
            # Sum of absolute entries of P and trace of P.
            assert sum(Q(s*s,s)for s in sizes)==r
            assert sum(Q(s,s) for s in sizes)==d
            ss=Q(0)
            for off in range(1-r,r):
                lo,hi=max(0,off),min(r,r+off)
                # Directly project an indicator over each constant piece.
                err=Q(0)
                for a,z in b:
                    count=max(0,min(z,hi)-max(a,lo))
                    if 0<count<z-a:
                        t=Q(count,z-a)
                        err+=count*(1-t)**2+(z-a-count)*t*t
                assert err/r<=Q(1,2*d)
                worst=max(worst,d*err/r)
                ss+=err/r
                rows+=1
            assert ss==Q(sum(s*s-1 for s in sizes),3*r)
            total+=1
    # Small rank alone is insufficient if the blocks do not respect order.
    # Residue classes modulo 16, cut at the midpoint.
    r,d=64,16
    groups=[list(range(k,r,d)) for k in range(d)]
    avgs=[Q(sum(i<r//2 for i in g),len(g)) for g in groups]
    bad=sum((int(i<r//2)-avgs[k])**2 for k,g in enumerate(groups) for i in g)/r
    assert bad==Q(1,4)
    assert bad>Q(1,2*d)
    return dict(partitions=total,restricted_rows=rows,max_d_times_error=str(worst),
                unordered_residues=str(bad))


def gamma_and_taylor():
    tested=0
    # X = sign*(V-a)/sqrt(a), V ~ Gamma(a,1), with r and a squares.
    # The score from the elementary density is evaluated before expansion.
    for root_r in (4,8,17,36,80,512,1000):
        r=root_r**2
        for root_a in (1,2,3,root_r,root_r**2):
            a=root_a**2
            R=root_a*root_r
            for sign in (-1,1):
                kappa=Q(sign*2,root_a)
                for z in (Q(-3,2),Q(-1,3),Q(0),Q(5,4),Q(2)):
                    cost=R*R+sign*R*z
                    direct=sign*R*((r*a-1)/cost-1)
                    exact=-z+sign*(z*z-1)/(R+sign*z)
                    correction=kappa*(z*z-1)/(2*root_r)
                    assert direct==exact
                    assert direct-(-z+correction)==-z*(z*z-1)/(R*(R+sign*z))
                    assert abs(direct+z-correction)<=2*abs(z*(z*z-1))/(r*a)
                    if z==0:
                        assert abs(direct+z+correction)==Q(2,R)
                    tested+=1

                # For p(x)=c_0+c_1*x+c_2*x^2/2+c_3*x^3/6.
                mu=[Q(1),Q(0),Q(1),kappa,3+Q(6,a)]
                c=[Q(19),Q(3),Q(7),Q(-6)]
                ep1=sum(c[j+1]*mu[j]/factorial(j) for j in range(3))
                exp1=sum(c[j+1]*mu[j+1]/factorial(j) for j in range(3))
                ep2=c[2]+c[3]*mu[1]
                assert ep1==0 and exp1-ep2==kappa*c[3]/2
                assert exp1-ep2!=-kappa*c[3]/2
                ex_p=sum(c[j]*mu[j+1]/factorial(j) for j in range(4))
                assert ex_p==kappa*c[2]/2+(mu[4]/6-Q(1,2))*c[3]
    # For the uniform input, a cubic still affects a linear projection.
    assert Q(9,5)-3==-Q(6,5)
    return dict(slope_cases=tested,cubic_cases=tested//5,uniform_linear="-6/5")


def edge():
    # Near zero for a sum of r iid uniform inputs:
    # f(x)=x^(r-1)/(r-1)!, H(x)=x^r/r!.
    checked=0
    for j in range(5):
        for p in range(2,10):
            for extra in (0,1):
                cutoff=(j+extra)*p
                if cutoff<=j:
                    continue
                for r in (cutoff,cutoff+1):
                    assert r>j
                    power_f=r-1
                    derivative_power=power_f-j
                    denom_power=power_f+extra
                    exp=power_f+p*(derivative_power-denom_power)
                    assert exp==(-1 if r==cutoff else 0)
                    checked+=1
    # Exact counts of tuples that change after moving one center.
    patterns=0
    for r in range(3,52):
        for v in range(1,4):
            for h in range(0,r):
                x=2*(r**v-(r-h)**v)
                assert x<=2*v*h*r**(v-1)
                patterns+=1
    return dict(endpoint_cases=checked,displacement_bounds=patterns)


def check():
    return dict(projection=projection(),signs=gamma_and_taylor(),edge=edge())

if __name__=='__main__':
    import json
    if not __debug__:
        raise SystemExit('Assertions must be enabled')
    from pathlib import Path
    actual = check()
    path = Path(__file__).resolve().parents[1]/'results/bounds-values.json'
    assert actual==json.loads(path.read_bytes())
    print(json.dumps(actual,sort_keys=True))
