from pathlib import Path
from math import comb
import json,runpy
if not __debug__:raise SystemExit
root=Path(__file__).resolve().parents[1]
cases=json.loads((root/'checks/gap-cases.json').read_bytes())
expected=json.loads((root/'results/gap.json').read_bytes())
solve=runpy.run_path(str(root/'checks/gap_identity.py'))['solve']
assert [solve(case)for case in cases]==expected
terms=sum(row['terms'][0]for row in expected if 'terms'in row)
bad=sum(row['counts'][3]for row in expected if 'counts'in row)
points=sum(row['joint'][0]for row in expected if 'joint'in row)
assert terms==sum(3**i for i in range(2,9)) and bad>0 and points==336
# For N>=2r-1 each interior coordinate belongs to exactly two windows
# of each phase pair. An interior factor meets no other interior neighbors.
cut_count=0
for r in range(2,16):
    for n in range(2*r-1,4*r+1):
        for a in range(1,r):
            full=0
            for b in range(r):
                seq=[x for x in range(1-r,n-r+1)if x%r in (b,(b+a)%r)]
                ranks=[max(0,min(x+r,n-r+1)-max(0,x)) for x in seq]
                for j in range(n-r+1):
                    assert sum(x<=j<x+r for x in seq)==2
                for i,x in enumerate(seq):
                    if ranks[i]==r:
                        full+=1
                        assert i and i<len(seq)-1
                        assert sorted([x-seq[i-1],seq[i+1]-x])==sorted([a,r-a])
                    if i>=2: assert seq[i-2]+r==x
            assert full==2*(n-2*r+2)
            cut_count+=1
print(json.dumps(dict(gap_terms=terms,toy_points=points,isolated_among_conflicts=bad,phase_cuts=cut_count)))
