"""Discriminate the skew corrections and verify the good-event change of law."""
from fractions import Fraction as Q
from pathlib import Path
import json
import runpy

if not __debug__:
    raise SystemExit("enable assertions")
base = Path(__file__).resolve().parents[1]
cases = json.loads((base / "checks/skew-cases.json").read_bytes())
rows = json.loads((base / "results/skew.json").read_bytes())
solve = runpy.run_path(str(base / "checks/skew_adjacent.py"))["solve"]
assert len(rows)==14 and rows == [solve(c) for c in cases]
assert all(Q(row["gamma_cubic"]) != 0 for row in rows)
assert all(Q(row["distortion"]) * row["sign"] < 0 for row in rows)
assert all(Q(row["distortion"]) == Q(row["gamma_cubic"])+Q(row["residual"]) for row in rows)
# The two unnormalized weights agree on the good event. Normalize first
# and keep the exceptional contribution out of the integrated tail bound.
for k in range(2, 120):
    first = [Q(1), Q(3), Q(1, k*k)]
    second = [Q(1), Q(3), Q(1, k)]
    p = [x/sum(first) for x in first]
    s = [x/sum(second) for x in second]
    assert sum(second)/sum(first) == (1-p[-1])/(1-s[-1]) <= 1+Q(1,k)
    assert all(p[i]<=s[i]*(1+Q(1,k)) for i in [0,1])
    assert p[1] > s[1]  # omitting the normalization correction fails
print(json.dumps(dict(adjacent_rings=len(rows),score_identities=len({r["sign"] for r in rows})*rows[0]["score_cases"],
                      reflected_pairs=len(rows)//2,normalized_controls=118)))
