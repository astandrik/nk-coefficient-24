"""Validate the coupled box identity and the boundary counterexample."""
import json
from pathlib import Path
import runpy


def verify():
    root = Path(__file__).resolve().parents[1]
    cases = json.loads((root/'checks/box-cases.json').read_bytes())
    expected = json.loads((root/'results/box-results.json').read_bytes())
    assert cases == [[m,a,b] for m in (2,3,4) for a,b in ((1,1),(1,2),(3,1),(2,3))]
    solve = runpy.run_path(str(root/'checks/box_control.py'))['solve']
    rows = [solve(c) for c in cases]
    assert rows == expected
    keys = ('identities','failed_wrong_drift','failed_without_mixed',
            'failed_without_curvature','failed_free_boundary')
    totals = {k:sum(r[k] for r in rows) for k in keys}
    assert all(totals[k] == 48 for k in keys[:-1]) and totals[keys[-1]] == 12
    return dict(weights=len(rows), **totals)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Assertions required')
    print(json.dumps(verify(),sort_keys=True))
