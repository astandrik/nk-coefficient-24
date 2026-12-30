"""Geometry and independent finite check for the three-edge comparison."""
from pathlib import Path
import json,runpy
from fractions import Fraction as F
from itertools import product
if not __debug__:raise SystemExit('enable assertions')
base=Path(__file__).resolve().parents[1]
def validate():
    items=json.loads((base/'checks/geometry.json').read_text())
    rows=json.loads((base/'results/geometry.json').read_text())
    solve=runpy.run_path(str(base/'checks/geometry.py'))['solve']
    for a,b in zip(items,rows,strict=True):
        assert solve(a)==b
    totals={k:sum(v[k] for v in rows) for k in ('configurations','crossing','wrapped','full','wrong_single_window')}
    assert all(v>0 for v in totals.values())
    return totals

def chains():
    # A finite product test of the inequality, not an NK probability simulation.
    # The measure on a block is tilted by a positive increasing function. It
    # need not itself have positive association. Check using exact rationals.
    space=list(product([0,1],repeat=2))
    tests=0
    for top in [2,5,10]:
        weights=[F(1+top*max(a,b)) for a,b in space]
        nu=[v/sum(weights) for v in weights]
        assert nu[3]<(nu[2]+nu[3])*(nu[1]+nu[3])
        for d in [2,4,13]:
            # H is asymmetric and coordinatewise increasing.
            H=[[F(1+i[0]+2*i[1]+3*j[0]+j[1]+d*i[0]*j[1],d+8) for j in space] for i in space]
            h=sum(map(sum,H))/16
            L=[sum(x*y for x,y in zip(row,nu))for row in H]
            R=[sum(x*y for x,y in zip(col,nu))for col in zip(*H)]
            def mul(M,N):
                return [[sum(x*z*y for x,y,z in zip(row,col,nu))for col in zip(*N)]for row in M]
            K=mul(mul(H,H),H)
            assert all(h*L[i]*R[j]<=K[i][j]<=L[i]*R[j] for i in range(4)for j in range(4))
            M=K
            for step in range(4):
                N=mul(M,K)
                for a,b in product(range(4),repeat=2):
                    g=[x/y for x,y in zip(M[a],M[b])]
                    z=[x/y for x,y in zip(N[a],N[b])]
                    assert min(g)<=min(z)<=max(z)<=max(g)
                    assert max(z)-min(z)<=(1-h)*(max(g)-min(g))
                    tests+=1
                M=N
    return tests

if __name__=='__main__':
    print(json.dumps(dict(geometry=validate(),oscillation=chains()),sort_keys=True))
