"""Direct paired enumeration versus exact local moments. No transfer kernels here."""
from pathlib import Path
from math import sqrt
from fractions import Fraction as Q
import json
import runpy

ROOT=Path(__file__).resolve().parents[1]


def summarize(rows):
    reference=json.loads((ROOT/'results/exp-exact.json').read_text())[0]
    assert reference['N']==4
    mean=float(16*Q(reference['p']))
    N=sum(a['samples']for a in rows)
    names=['EM','Z0','Z1','Z2','e0','e1','increment']
    truth=[mean,1.]+[float(Q(reference[k])) for k in names[2:]]
    out={}
    for j,(key,target) in enumerate(zip(names,truth)):
        scale=64 if j==0 else 64*mean*mean
        total=sum(z['total'][j] for z in rows)
        square=sum(z['second'][j] for z in rows)
        value=total/N/scale
        # One observation is the full set of paired selectors, not a word or a mask.
        se=sqrt((square*N-total**2)/(N*N*(N-1)))/scale
        assert 0<se and abs(value-target)<6*se,(key,value,se,target)
        out[key]=dict(estimate=value,se=se,exact_rounded=target,
                      standardized_error=(value-target)/se)
    # Incorrect independence of adjacent observed tables predicts Z2=Z1^2.
    wrong=abs(out['Z2']['estimate']-truth[2]**2)/out['Z2']['se']
    assert wrong>6
    return dict(independent_sets=N,stats=out,incorrect_product_distance=wrong)


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('enable assertions')
    cases=json.loads((ROOT/'checks/direct-cases.json').read_bytes())
    data=json.loads((ROOT/'results/direct.json').read_bytes())
    solve=runpy.run_path(str(ROOT/'checks/exp_direct.py'))['solve']
    assert [solve(case) for case in cases]==data
    report=summarize(data)
    print(json.dumps(dict(samples=report['independent_sets'],
       increment=report['stats']['increment'],
       max_standardized_error=max(abs(q['standardized_error'])for q in report['stats'].values()),
       reject_product_sigma=report['incorrect_product_distance']),sort_keys=True))
