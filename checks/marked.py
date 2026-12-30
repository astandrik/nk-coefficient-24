"""Exact tests for width-three adjacent NK peak likelihood derivatives.

Costs x have Gamma(a,1) laws for positive integer a. Fitness is proportional
to a-x. Use raw shifts of a-x, before multiplication by sqrt(a) per derivative.
The only inputs are integers a and n. All comparisons before display are exact.
"""
from fractions import Fraction as Q
from functools import lru_cache
from math import factorial as fac, comb, prod
from itertools import product


def mul(x, y):
    cols = list(zip(*y))
    return [[sum(a*b for a,b in zip(row,col) if a and b) for col in cols] for row in x]


def power(x, k):
    assert k >= 1
    if k == 1:
        return x
    y = power(x, k//2)
    z = mul(y,y)
    return mul(z,x) if k%2 else z


def solve(case):
    return with_site_derivatives(case)[0]


def with_site_derivatives(case):
    a,n = case
    assert 1 <= a <= 2 and 6 <= n <= 2187
    r = 3
    m = r*a - 1
    rate = 1+r
    # A state stores the two polynomial degrees not yet integrated.
    states = [(p,q) for q in range(m+1) for p in range(2*m-q+1)]
    index = {pair:i for i,pair in enumerate(states)}
    size = len(index)
    integral_scale = fac(a-1)*rate**(a+r*m+2)
    scale = fac(m)*integral_scale

    @lru_cache(None)
    def moment(d, order, with_boundary=True):
        # Integral of the signed derivatives of x^d exp(-r*x) against
        # x^(a-1) exp(-x)/(a-1)!. Transfer derivatives onto the prior.
        bulk = sum((-1)**(order-j)*comb(order,j) * fac(d+a-1-j)
                   * (integral_scale//(fac(a-1-j)*rate**(d+a-j)))
                   for j in range(min(order,a-1)+1))
        boundary = 0
        for i in range(a-1,order):
            k = order-1-i
            if k >= d:
                g0 = comb(i,a-1)*(-1)**(i-a+1)
                h0 = comb(k,d)*(-1)**d*fac(d)*r**(k-d)
                boundary += g0*h0*integral_scale
        # Independent direct Leibniz expansion before integration.
        direct = sum(comb(order,j)*r**(order-j)*(-1)**j*(fac(d)//fac(d-j))
                     * fac(d-j+a-1)*(integral_scale//(fac(a-1)*rate**(d-j+a)))
                     for j in range(min(d,order)+1))
        assert direct == bulk+boundary
        return bulk+(boundary if with_boundary else 0)

    tuples = [(i,j,k,fac(m)//(fac(i)*fac(j)*fac(k)))
              for i,j,k in product(range(m+1),repeat=3) if i+j+k <= m]

    @lru_cache(None)
    def mat(mark=0, deriv=0, arg='plain'):
        # mark differentiates one specified comparison. deriv differentiates
        # the likelihood in the current center, by integration by parts.
        out = [[0]*size for _ in states]
        for i,j,k,multi in tuples:
            coeff = multi * sum((-1)**t*comb(mark,t)
                                for t in range(min(mark,m-i-j-k)+1))
            if not coeff:
                continue
            for left,(p,q) in enumerate(states):
                d = i+p
                v = moment(d,deriv,arg!='omit_edge')
                if arg=='center':
                    v = a*moment(d,0)-moment(d+1,0)
                elif arg=='center_times_derivative':
                    # x*(-h') = -(x*h)' + h
                    assert deriv == 1
                    v = a*v - moment(d+1,1)-moment(d,0)
                out[left][index[q+j,k]] += coeff*v
        return out

    rest = power(mat(),n-3)
    @lru_cache(None)
    def suffix(key):
        return mul(mat(*key),rest)

    @lru_cache(None)
    def evaluate(keys):
        first,second,third=keys
        ab = mul(mat(*first),mat(*second))
        tail = suffix(third)
        return sum(v*tail[j][i] for i,row in enumerate(ab) for j,v in enumerate(row) if v)

    def total(marks=(0,0,0), deriv=(0,0,0), action=None):
        return evaluate(tuple((m,k,action[1] if action and action[0]==i else 'plain')
                              for i,(m,k) in enumerate(zip(marks,deriv))))

    def single(i,k):
        return tuple(k if j==i else 0 for j in range(r))

    Z = total()
    assert 0 < Z < scale**n
    A = [total(deriv=single(0,k))for k in range(4)]
    B = [total(marks=single(0,k))for k in range(4)]
    for k in range(4):
        expanded = 0
        for u in product(range(k+1),repeat=r):
            if sum(u)!=k:
                continue
            expanded += (fac(k)//prod(fac(t)for t in u))*total(marks=u)
        assert expanded==A[k]
    assert B[1]>0 and A[1]==r*B[1] and A[1]**2-A[2]*Z>=0
    mark = (1,0,0)
    U1 = [total(mark,single(i,1)) for i in range(r)]
    U2 = [total(mark,single(i,2)) for i in range(r)]
    assert A[3] == sum(U2)
    assert A[2] == sum(U1)
    # Prior times a one-coordinate derivative equals a threshold score moment.
    lhs = total(deriv=(1,0,0),action=(0,'center_times_derivative'))
    rhs = sum(total(mark,action=(i,'center'))for i in range(r))
    assert lhs == rhs
    # Hessian of the negative log normalizer after replacing H by f.
    # Check PSD through all principal minors, without any tolerance.
    J = []
    for i in range(r):
        row = []
        for j in range(r):
            k = tuple(int(i==l)+int(j==l) for l in range(r))
            row.append(U1[i]*U1[j]-B[1]*total(mark,k))
        J.append(row)
    trace = sum(J[i][i]for i in range(r))
    assert all(J[i][i]>=0 for i in range(r))
    assert all(J[i][i]*J[j][j] >= J[i][j]**2 for i in range(r) for j in range(r))
    det = sum(J[0][j]*(J[1][(j+1)%3]*J[2][(j+2)%3]-
                        J[1][(j+2)%3]*J[2][(j+1)%3])for j in range(3))
    assert det >= 0
    assert trace == sum(z*z for z in U1)-B[1]*A[3]
    # These integers are unnormalized. To obtain the discrepancies for X,
    # multiply R2/Z by a and R3/Z by a**(3/2). Output fields are raw shifts.
    R2 = A[2]+r*B[2]
    R3 = A[3]-r*B[3]
    assert R3 == sum(U2)-r*B[3]
    # Negative controls. A misplaced mark, a sign change, missing boundary
    # terms and counting just one of the three sites must be detectable.
    misplaced = total((0,1,0),(2,0,0))
    assert U2[0]!=misplaced
    assert sum(U2)!=U2[0] and B[3] and B[2]
    edge_dropped = total(deriv=(3,0,0),action=(0,'omit_edge'))
    assert edge_dropped!=A[3]
    assert A[3]+r*B[3]!=R3
    def show(p,q):
        t = Q(p,q)
        return str(t) if n<=15 else float(t)
    row = dict(shape=a, n=n, states=size, integer_bits=Z.bit_length(),
                normalizer=show(Z,scale**n) if n<=15 else 'positive, exact test', marked=show(B[1],Z),
                third=show(A[3],Z), raw_second_difference=show(R2,Z),
                raw_third_difference=show(R3,Z), standardized_trace=show(a*trace,B[1]**2),
                controls=['omitted_endpoint','wrong_sign','one_site','misplaced_mark'],
                degrees=[0,1,2,3], nonnegative_minors=7)
    return row, tuple(Q(a*x,B[1]) for x in U2)
