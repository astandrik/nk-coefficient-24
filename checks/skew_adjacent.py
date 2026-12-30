"""Exact adjacent-ring controls for nonsymmetric log-concave entries.

The original variable is sign*(Gamma(4,1)-4)/2; its third moment is sign.
At r=2 use the finite-rank kernel H(x+y) on unstandardized gamma inputs.
The basis is 1, exp(-x) x^j / j!, j = 0,...,7. Matrix entries and moments
are rational.  Differentiation shifts an original variable in standardized units.

These are finite tests, independent of the limiting approximation.
"""
from fractions import Fraction as Q
from math import factorial as fac, comb


def multiply(a, b):
    return [[sum(x * y for x, y in zip(r, c) if x and y) for c in zip(*b)] for r in a]


def trace_pair(a, b):
    return sum(sum(x * y for x, y in zip(r, c)) for r, c in zip(a, zip(*b)))


def gram(sgn, moment):
    """E[phi_i phi_j] or E[X phi_i phi_j] with X standardized."""
    def cell(i, j):
        l, h = max(i - 1, 0), max(j - 1, 0)
        m = 4 + l + h
        rate = 1 + int(i > 0) + int(j > 0)
        a = Q(fac(m - 1), fac(3) * fac(l) * fac(h) * rate**m)
        return a * sgn * (Q(m, rate) - 4) / 2 if moment else a
    return [[cell(i, j) for j in range(9)] for i in range(9)]


def kernel(sgn, d):
    # g(s) = 1 - exp(-s) * (1 + ... + s^7/7!) at sign +1.
    # At sign -1 take the survival function. D = 2 sign * d/ds.
    coeff = [-sgn] * 8
    for _ in range(d):
        coeff = [2 * sgn * (b - a) for a, b in zip(coeff, coeff[1:] + [0])]
    k = [[0] * 9 for _ in range(9)]
    k[0][0] = int(d == 0 and sgn == 1)
    for i in range(8):
        for j in range(8 - i):
            k[1 + i][1 + j] = coeff[i + j]
    return k


def solve(case):
    n, sgn = case
    assert n >= 3 and sgn in (-1, 1)
    g, gx = gram(sgn, False), gram(sgn, True)
    h = [kernel(sgn, j) for j in range(5)]
    gh = [multiply(g, v) for v in h]
    powers = [[[int(i == j) for i in range(9)] for j in range(9)]]
    for _ in range(n - 1):
        powers.append(multiply(powers[-1], gh[0]))
    p = trace_pair(powers[n - 1], gh[0])
    assert 0 < p < 1 and p*p <= Q(1, 3**n)
    # Two incident factors differentiated at a shared coordinate.
    # The first and last factors have G or GX inserted between them.
    pieces = [multiply(powers[n - 2], v) for v in gh]
    def derivatives(gram0):
        left = [multiply(gram0, k) for k in h]
        return [sum(comb(d, j) * trace_pair(left[j], pieces[d-j]) for j in range(d + 1)) / p
                for d in range(5)]
    center, weighted = derivatives(g), derivatives(gx)
    other = [(-1)**j * trace_pair(powers[n - 1], gh[j]) / p for j in range(5)]
    eta = Q(sgn, 2)  # kappa/2
    assert center[0] == other[0] == 1 and center[1] + 2*other[1] == 0
    # Exact gamma Stein identity. Even after conditioning, derivatives
    # are integrated under the original law on the entire half-line.
    for d in range(4):
        assert weighted[d] == center[d+1] + eta*weighted[d+1]
    distortion = weighted[1] - center[2]
    assert distortion == eta*center[3] + eta**2*weighted[3]
    assert distortion and center[3] and weighted[3]
    assert distortion != -eta*center[3] + eta**2*weighted[3]
    # The score identity for a normalized gamma sum, including reflection,
    # gives a second independent check of the sign of the skew correction.
    score_cases = 0
    for root in (4, 12, 50, 100, 256):
        for b in (1, 2, 3, 8):
            # Sum of r=root^2 inputs of shape b^2 has shape B^2.
            B = b * root
            for z in (Q(-3,2), Q(-1,3), Q(0), Q(7,4), Q(2)):
                exact = sgn * B * (Q(B*B - 1, B*B + sgn*B*z) - 1)
                first = -z + sgn * (z*z - 1) / B
                remainder = -z * (z*z-1) / (B * (B + sgn*z))
                assert exact == first + remainder
                assert abs(remainder) <= 2*abs(z*(z*z - 1)) / B**2
                assert exact != -z - sgn * (z*z - 1) / B + remainder
                score_cases += 1
    return dict(n=n, sign=sgn, p=str(p), distortion=str(distortion),
                gamma_cubic=str(eta*center[3]), residual=str(eta**2*weighted[3]),
                score_cases=score_cases)
