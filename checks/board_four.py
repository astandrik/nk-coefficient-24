"""Exact check of HANDOFF 22896 on an adjacent ring of four uniform windows of width two.

For 0<=x<=z<=1 the squared kernel integral has breaks at 1-z and 1-x.
Within each subinterval both cdfs are quadratic.  The integral K^2(x,z)
has total degree at most five on the triangle.  Squaring and substituting
x=u*z yields degrees at most 10 in u and 11 in z including the Jacobian.
All quadrature weights below integrate the corresponding polynomials exactly.
"""
from fractions import Fraction as Q


def weights(d):
    xs = [Q(i, d) for i in range(d + 1)]
    rule = []
    for x in xs:
        p = [Q(1)]
        for y in xs:
            if x == y:
                continue
            p = [(a - y * b) / (x - y) for a, b in zip([0] + p, p + [0])]
        rule.append((x, sum(a / (i + 1) for i, a in enumerate(p))))
    for j in range(d + 1):
        assert sum(w * x**j for x, w in rule) == Q(1, j + 1)
    return rule


def cdf(s):
    return s * s / 2 if s <= 1 else 1 - (2 - s)**2 / 2


def solve(order):
    assert order in (11, 12, 13, 14)
    inner = weights(4)
    outer = weights(order)
    p4 = p2 = Q(0)
    for z, wz in outer:
        for u, wu in outer:
            x = u * z
            cuts = (0, 1 - z, 1 - x, 1)
            k2 = Q(0)
            for lo, hi in zip(cuts, cuts[1:]):
                k2 += (hi - lo) * sum(
                    w * cdf(x + y) * cdf(z + y)
                    for t, w in inner for y in [lo + (hi - lo) * t]
                )
            p4 += 2 * z * wz * wu * k2**2
        # Independent endpoint control from integrating a squared cdf.
        p2 += wz * (z * cdf(z)**2 + (1 - z) * cdf(1 + z)**2)
    assert p2 == Q(1, 3)
    assert p4 == Q(1066199, 9979200)
    # For normalized symmetric kernel u=sqrt(3)*K the HS norm is 1.
    # Hence tr(u^4) <= sigma^2 <= sqrt(tr(u^4)).
    assert 0 < 9 * p4 < 1
    assert p4 != p2**2
    return dict(order=order, p2=str(p2), p4=str(p4), purity=str(9 * p4))
