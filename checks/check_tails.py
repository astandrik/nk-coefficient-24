"""One real-moment versus relative-tail diagnostic. Standalone, offline.
Analytic sign, constants and the limit are derived in technical.md.
This is a counterexample for general probability laws, not a simulated NK model.
"""
from fractions import Fraction as Q
import json
import math


def halfline(w):
    """Three integrals with the common exp(-w/8)/sqrt(2*pi*w) removed."""
    n = 40000
    h = 80 / n
    base, sine, cosine = 0., 0., 0.
    for k in range(n + 1):
        x = h*k
        factor = h/3 * (1 if k in (0,n) else (4 if k%2 else 2))
        density = factor*math.exp(-x/2-x*x/(2*w))
        base += density
        sine += density*math.sin(x/2)
        cosine += density*math.cos(x/2)
    return base,sine,cosine


def checks():
    # At w=8*pi*r, the Fourier factor has phase 2*pi*r*(2s-1).
    # For integer and half-integer s, this phase is an exact integer turn.
    r=32
    w=8*math.pi*r
    delta=.5
    bound=math.exp(-w/8)
    assert bound<1e-40
    for s in (Q(0),Q(1,2),Q(1),Q(5,2),Q(10)):
        turns=r*(2*s-1)
        assert turns.denominator==1
    # The integer-moment coincidence requires the appropriate lattice
    # of frequencies: this specific change breaks it at orders zero and two.
    assert not math.isclose(math.cos(-math.pi/4), math.cos(3*math.pi/4))
    a,b,c=halfline(w)
    # 1-exp(-x*x/(2*w)) <= x*x/(2*w) bounds each integral error by 8/w.
    assert abs(a-2)<8/w and abs(b-1)<8/w and abs(c-1)<8/w
    plus=1+delta*b/a
    minus=1-delta*b/a
    sym=(1+delta*c/a)/(1+delta*bound)
    assert abs(plus-1.25)<.005 and abs(minus-.75)<.005
    assert abs((plus+minus)/2-1)<1e-14
    assert abs(sym-1.25)<.005 and abs(sym-1)>.24
    # Independent denominator check using the exact normal tail.
    true=math.erfc(math.sqrt(w/8))/2
    assert abs(a*bound/math.sqrt(2*math.pi*w)/true - 1)<1e-11
    return dict(r=r,epsilon=delta,moment_factor_bound=bound,
                sine_plus=plus,sine_minus=minus,cosine_both=sym)


if __name__=='__main__':
    if not __debug__:raise SystemExit('enable assertions')
    print(json.dumps(checks(),sort_keys=True))
