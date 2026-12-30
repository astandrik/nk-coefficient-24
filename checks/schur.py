"""Numerical checks of the two analytic bounds on a Gaussian section.

The change of variables is y=b(t-b), with b the 1-1/(r+1) normal quantile.
Width r=2^j is encoded by j. This tests integrals without building a table.
It is not a direct computation of a singular value for large r.
"""
from math import exp, sqrt, pi, log, log1p, erfc


def mills(x):
    """Survival / density, using the asymptotic series only for x >= 12."""
    if x < 12:
        return erfc(x / sqrt(2)) * exp(x * x / 2) * sqrt(pi / 2)
    a = 1
    s = 1
    for j in range(1, 18):
        a *= -(2*j-1) / (x*x)
        s += a
    return s / x


def quantile(logn):
    a, b = 1.0, sqrt(2 * logn) + 1
    for _ in range(90):
        x = (a + b) / 2
        if x*x/2 + log(2*pi)/2 - log(mills(x)) < logn:
            a = x
        else:
            b = x
    return (a + b) / 2


def solve(case):
    j, steps = case
    assert j >= 32 and steps % 2 == 0
    logr = j * log(2)
    n_inv = exp(-logr) / (1 + exp(-logr))
    b = quantile(logr + log1p(exp(-logr)))
    mb = mills(b)
    L = sqrt(2*logr)
    width = 1 / sqrt(L)
    step = 64 / steps
    mass, scale = 0., 0.
    # theta=1/2 and 1/4. A lower bound on the rectangle integral uses
    # inf_{|u|<=width} sqrt(phi(u)/phi(0)) = exp(-width^2/4).
    low = [0., 0.]
    for i in range(steps+1):
        y = i*step - 8
        t = b + y/b
        a = exp(-y - (y/b)**2/2)
        v = a*mills(t)/mb
        # r * log(1-v/n), n=r+1. For tiny 1/n use the first term.
        exponent = -v if n_inv < 1e-30 else (1/n_inv - 1)*log1p(-v*n_inv)
        g = a/mb * exp(exponent)
        w = (1 if i in (0, steps) else 4 if i%2 else 2)*step/(3*b)
        mass += w*g
        value = w*sqrt(g)*sqrt(L/(2*pi))
        scale += value
        for k, ratio in enumerate([1., sqrt(3)/2]):
            low[k] += value*max(0., 1-abs(y)/(b*width*ratio))*exp(-width*width/4)
    # Small amount of truncated integration on the two tails.
    assert abs(mass - 1) < 1e-10, (j, mass)
    assert 0 < low[1] < low[0] < scale < 1.15
    # For a balanced split the formula for the upper bound becomes
    # (4*pi/logr)^.25 times 'scale'. Omitting sqrt(2) fails this check.
    factor = (2*pi)**(-.25)*sqrt(2)*sqrt(2*pi/L)
    assert abs(factor/(4*pi/logr)**.25 - 1)<1e-14
    return dict(j=j, steps=steps, mass=mass, schur_ratio=scale,
                half_ratio=low[0], quarter_ratio=low[1])
