"""Contract exact endpoint tensors and check the conditional expectation identities."""
from pathlib import Path
from fractions import Fraction as F
from collections import defaultdict
import json
import runpy

ROOT=Path(__file__).resolve().parents[1]
J=((1,1),(1,0))
D=((F(1,3),F(1,9)),(F(1,9),F(2,27)))
ID=((1,0),(0,1))


def mul(a,b):
    return tuple(tuple(sum(x*y for x,y in zip(row,col))for col in zip(*b))for row in a)


def power(a,n):
    assert n>=0
    x=ID
    while n:
        if n&1:
            x=mul(x,a)
        n//=2
        a=mul(a,a)
    return x


def chain(q):
    assert q>=2
    return mul(J,power(mul(D,J),q-2))


def trace_probability(n):
    p=power(mul(J,D),n)
    assert (p[0][0]+p[1][1])>0
    # The eigenvalues of JD are (5 +/- sqrt(29))/18.
    # a_n = 9^n p_n satisfies an integer recurrence.
    past,now=2,5
    for _ in range(2,n+1):
        past,now=now,5*now+past
    assert p[0][0]+p[1][1]==F(now,9**n)
    return F(now,9**n)


def group(rows):
    res={}
    coverage=defaultdict(list)
    for row in rows:
        m,n,w,a,b=row['case']
        key=m,n,w
        coverage[key].extend(range(a,b))
        coeff=[F(t) for t in row['entries']]+[F(row['mass'])]
        if key not in res:
            res[key]=[F(0)]*len(coeff)
        res[key]=[u+v for u,v in zip(res[key],coeff,strict=True)]
    assert all(sorted(t)==list(range(24)) for t in coverage.values())
    for key,t in res.items():
        m,n,w=key
        # The joint probability for the internal comparison alone.
        # When one private bit differs the two inequalities use the
        # same difference on one side and independent differences on
        # the other, giving 1/3 or 1/6 depending on the common bit.
        if m==1:
            mass=F(1)
        elif n<2:
            mass=F(1,2)
        elif (w&5)==0:
            mass=F(0) if w==2 else F(1,2)
        elif (w&5)==5:
            mass=F(1,4)
        else:
            mass=F(1,6) if w&2 else F(1,3)
        assert t.pop()==mass,key
    assert len(res)==18
    return res


def evaluate(res,N):
    assert N>=4
    p=trace_probability(N)
    matrices={m:chain(N-m) for m in (1,2)}

    def joint(m,n,w):
        a,b=matrices[m],matrices.get(n)
        value=F(0)
        for index,entry in enumerate(res[m,n,w]):
            t=entry*a[index&1][(index>>1)&1]
            if b is not None:
                t*=b[(index>>2)&1][(index>>3)&1]
            value+=t
        return value

    assert joint(1,0,0)==joint(2,0,0)==p
    one=[joint(1,1,w)for w in range(4)]
    both=[joint(2,2,w)for w in range(8)]
    # Contracting one of the two right tables against an independent
    # one-table law must recover the smaller conditional second moment.
    assert [joint(2,1,w)for w in range(4)]==one
    assert both[2]==0 and all(both[k]>0 for k in range(8)if k!=2)
    assert one[1]==one[2] and both[1]==both[4] and both[3]==both[6]
    z1=sum(one)/(4*p*p)
    z2=sum(both)/(8*p*p)
    e0=z1-1
    e1=z2-2*z1+1
    v=z2-z1
    assert e0>0 and e1>0 and v==e0+e1
    assert z2!=z1*z1
    assert v!=z2-1 and v!=e1
    return dict(N=N,p=str(p),Z1=str(z1),Z2=str(z2),e0=str(e0),e1=str(e1),increment=str(v))


def compare_intervals(rows, replay):
    for item, exact in zip(rows, replay, strict=True):
        assert item == exact, exact['case']


def require_rejection(check, *args):
    try:
        check(*args)
    except AssertionError:
        return
    raise AssertionError(f'{check.__name__} accepted the negative control')


def negative_controls(rows, replay, full, integrate):
    # Preserve aggregate values, all case labels and even all cone counts.
    # A check on sums alone cannot detect the exchanged tensors.
    i, j = [next(i for i, row in enumerate(rows)
                 if row['case'] == [2,2,0,start,start+6]) for start in (0,6)]
    swapped = [dict(row) for row in rows]
    assert rows[i]['entries'] != rows[j]['entries']
    swapped[i]['entries'], swapped[j]['entries'] = rows[j]['entries'], rows[i]['entries']
    assert group(swapped) == group(rows)
    require_rejection(compare_intervals, swapped, replay)
    overlap = [dict(row) for row in rows]
    overlap[j]['case'] = rows[i]['case']
    require_rejection(group, overlap)

    # Reverse the roles of the private and common bits on the right only.
    index = next(i for i, row in enumerate(full) if row['case'][:3] == [2,2,2])
    assert F(full[index]['mass']) == 0
    bad = integrate(full[index]['case'], lambda w: (w >> 1) & 3)
    assert F(bad['mass']) == F(1,6) and F(bad['entries'][0]) > 0
    mutated = full.copy()
    mutated[index] = bad
    require_rejection(group, mutated)


def validate():
    cases=json.loads((ROOT/'checks/exp-cases.json').read_bytes())
    rows=json.loads((ROOT/'results/exp-tensors.json').read_bytes())
    assert len(cases)==len(rows)==42
    assert [z['case']for z in rows]==cases
    program=runpy.run_path(str(ROOT/'checks/exp_cells.py'))
    solve=program['solve']
    groups=group(rows)
    replay=[solve(case)for case in cases]
    compare_intervals(rows, replay)
    # Recompute each complete word case without subdividing the permutations.
    full=[solve([m,n,w,0,24])for m,n,w in sorted(groups)]
    assert group(full)==groups
    for ref in full:
        assert ref['regions']==sum(row['regions']for row in rows
                                   if row['case'][:3]==ref['case'][:3])
    negative_controls(rows, replay, full, program['_integrate'])
    values=[evaluate(groups,N) for N in (4,5,7,9,16,32,128)]
    expected=json.loads((ROOT/'results/exp-exact.json').read_bytes())
    assert values==expected
    assert F(values[0]['increment'])==F(1415680448481,58011343040000)
    assert 24374055647<10**12*F(values[-1]['increment'])<24374055648
    return dict(rings=len(values),regions=sum(row['regions']for row in rows),
                tower_checks=4*len(values),v2=float(F(values[-1]['increment'])),
                auxiliary_N=values[-1]['N'],opposite_tests='disjoint',
                intervals=len(replay),full_cases=len(full),rejected=['swap','overlap','wrong_bit'])


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('enable assertions')
    print(json.dumps(validate(),sort_keys=True))
