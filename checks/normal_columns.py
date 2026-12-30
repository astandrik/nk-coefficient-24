"""Floating-point diagnostics for r=2. They do not estimate the critical limit."""
import math
import numpy as np


def solve(case):
    n,order=case
    assert 3<=n<=20 and 16<=order<=120
    x,p=np.polynomial.hermite.hermgauss(order)
    x=x*math.sqrt(2)
    p=p/math.sqrt(math.pi)
    z=(x[:,None]+x[None,:])/math.sqrt(2)
    weights=np.sqrt(p[:,None]*p[None,:])
    cdf=np.vectorize(lambda a:math.erfc(-a/math.sqrt(2))/2)(z)
    matrix=weights*cdf
    deriv=weights*np.exp(-z*z/2)/math.sqrt(2*math.pi)
    seq=[np.eye(order)]
    for _ in range(n):
        seq.append(seq[-1]@matrix)
    norm=float(np.trace(seq[n]))
    diag=np.diag(seq[n])/norm
    m=float(x@diag)
    second=float((x*x-1)@diag)
    third=float((x**3-3*x)@diag)
    cross=deriv*seq[n-1].T/norm
    alpha=float(cross.sum())
    A=float((cross*z).sum())
    a=A+float((cross*deriv/matrix).sum())
    E3y=-float((cross*(z*z-1)).sum())/math.sqrt(8)
    # Third-degree identity at a tied comparison.
    ortho2=(x[:,None]-x[None,:])**2/2
    residual=float((cross*(ortho2-1)).sum())/math.sqrt(2)
    distorted=float((cross*ortho2).sum())/math.sqrt(2)
    cov_x=np.empty(n)
    cov_x[0]=1+second-m**2
    D=np.empty(n)
    D[0]=A+alpha**2
    for j in range(1,n):
        cov_x[j]=np.sum(x[:,None]*x[None,:]*seq[j]*seq[n-j].T)/norm-m*m
        D[j]=alpha**2-np.trace(deriv@seq[j-1]@deriv@seq[n-j-1])/norm
    cov=np.stack([np.roll(cov_x,j)for j in range(n)])
    Dmat=np.stack([np.roll(D,j)for j in range(n)])
    W=(np.eye(n)+np.roll(np.eye(n),1,axis=0))/math.sqrt(2)
    errors=[abs(m-math.sqrt(2)*alpha),abs(second-A),
            abs(third+2*E3y-residual),np.max(abs(np.eye(n)-cov-W.T@Dmat@W)),
            max(0,-float(np.linalg.eigvalsh(Dmat)[0])),max(0,float(np.linalg.eigvalsh(Dmat)[-1])-a)]
    # For a specified competitor, convolution with the other entries leaves
    # the edge derivative. Compare two computations of B_{0j}.
    direct=[]
    for j in range(n):
        P=seq[(j-1)%n]@deriv@seq[n-1-((j-1)%n)]
        direct.append(-float(x@np.diag(P))/norm/math.sqrt(2))
    linear=2*alpha**2-np.sum(Dmat[[0,1],:],axis=0)
    errors.append(float(np.max(np.abs(linear+2*np.array(direct)))))
    errors.append(max(0,float(np.sum((linear-2*alpha**2)**2))-2*a*(m*m-second)))
    bound=3**(-n/2)
    # Operator bound p <= q^n ||u||^{2(n-2)/2} for uniform standard normal cdf of the sum.
    sigma=float(math.sqrt(3)*np.linalg.eigvalsh(matrix)[-1])
    assert norm<=bound*sigma**(n-2)+1e-11 and sigma<1
    if order>=48:assert max(errors)<1e-9,(n,order,errors)
    assert abs(third+2*E3y-distorted)>0.01
    return dict(n=n,order=order,p=round(norm,14),sigma=round(sigma,14),
        max_error=float(max(errors)),tied_residual=round(residual,12),
        no_centering_error=round(abs(third+2*E3y-distorted),12))
