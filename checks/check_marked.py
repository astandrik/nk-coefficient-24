"""Reproduce the exact marked derivative identity and its six-site witness."""
from fractions import Fraction as Q
from pathlib import Path
import json
import runpy


def matches(sites, reference):
    return all(abs(float(x)-y)<1e-14 if isinstance(y,float) else x==Q(y)
               for x,y in zip(sites,reference,strict=True))


def verify():
    root = Path(__file__).resolve().parents[1]
    cases = json.loads((root/'checks/marked-cases.json').read_bytes())
    expected = json.loads((root/'results/marked-values.json').read_bytes())
    position_data = json.loads((root/'results/sites.json').read_bytes())
    assert len(cases)==len(expected)==len(set(map(tuple,cases)))==12
    assert [item['case'] for item in position_data]==cases
    calculate = runpy.run_path(str(root/'checks/marked.py'))['with_site_derivatives']
    rows = []
    for pair, target, positions in zip(cases,expected,position_data,strict=True):
        actual, sites = calculate(pair)
        assert set(target)==set(actual)
        for key in target:
            if isinstance(target[key],float):
                # Only rounded summary fields for the larger rings use a tolerance.
                assert abs(target[key]-actual[key])<1e-14, (pair,key)
            else:
                assert target[key]==actual[key], (pair,key)
        assert sites[0]==sites[-1] and sites[0]!=sites[1]
        assert matches(sites,positions['sites'])
        swapped = sites[1],sites[0],sites[2]
        assert sum(swapped)==sum(sites) and not matches(swapped,positions['sites'])
        if pair==[1,6]:
            witness = actual, sites
        rows.append(actual)
    assert [1,6] in cases and [1,2187] in cases
    row, sites = witness
    direct = runpy.run_path(str(root/'checks/direct.py'))['check'](row)
    assert tuple(map(Q,direct['raw_marked_second'])) == sites
    numerators = (27518255,25299350,27518255)
    assert sites == tuple(Q(-x,37573708) for x in numerators)
    assert sites[1]-sites[0]==Q(2218905,37573708)
    weight = Q(row['marked'])
    assert weight==Q(37573708,132671711)
    assert weight*sum(sites)==Q(row['third'])==Q(-80335860,132671711)
    assert weight*3*sites[0]!=Q(row['third'])
    assert direct['compared']==6 and direct['monomials']==14208
    assert all(len(r['controls'])==4 for r in rows)
    return dict(cases=len(rows),rejected_swaps=len(rows),controls=sum(len(r['controls'])for r in rows),
                minors=sum(r['nonnegative_minors'] for r in rows),
                direct_terms=direct['monomials'],sites=list(map(str,sites)),
                weight=str(weight),third=row['third'])


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Assertions required')
    print(json.dumps(verify(),sort_keys=True))
