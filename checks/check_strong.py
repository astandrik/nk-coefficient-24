"""Exact exponent bookkeeping and a diagnostic of the two half-line transforms."""
from fractions import Fraction as F
from math import sqrt, exp, pi, erfc, ceil
import json

if not __debug__:raise SystemExit
def slopes(s):
    k=max(4,2*ceil(s/2))
    eta=min(1,s)/F(80*k)
    assert 0<eta<min(1,s)/F(40*k) and eta<F(1,4)
    assert F(1,3*k)<F(3,8*k)
    assert eta-min(s,1)*F(1,3*k)<0
    assert F(3,2)*eta-eta>0
    assert min(F(5,4)*eta,F(3*k,8)*eta)-eta>0
    a=eta/40
    assert 3*a+eta-F(5,4)*eta<0 and 4*a-eta<0 and 2*a-eta<0
    return eta

def simpson(f,end,n):
    h=end/n
    return h*(f(0)+f(end)+sum((4 if i%2 else 2)*f(i*h)for i in range(1,n)))/3
def check_integral(w):
    # x=√w z on the positive half-line.  Completed square vs direct integral.
    f=lambda z:exp(-z*z/2-z*sqrt(w)/2)/sqrt(2*pi)
    l=simpson(f,12,60000)
    r=exp(w/8)*erfc(sqrt(w/8))/2
    return abs(l/r-1)
orders=[F(1,100),F(1,2),F(999,1000),F(1),F(2),F(37,10),F(8),F(110)]
all_eta=[slopes(s) for s in orders]
ws=[F(1,10000),F(1,100),F(1,2),F(1),F(4),F(20),F(300),F(2000)]
errs=[check_integral(float(w))for w in ws]
assert max(errs)<2e-10
# Relative parameter control alone is unsafe for a diverging parameter.
ratio=erfc(sqrt(2001/8))/erfc(sqrt(2000/8))
assert abs(ratio-exp(-1/8))<.0003 and abs(ratio-1)>.11
print(json.dumps({'orders':len(orders),'max_relative_error':max(errs),
                  'offset_one_ratio':ratio,'frequencies':'small-positive'}))
