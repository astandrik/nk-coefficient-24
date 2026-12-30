# An exact local second moment at width two

This companion to Section 10 derives the finite quantity used in the check of (2.3). Take $r=2$ and $N\ge4$. Every fitness entry is the negative of an independent rate-one exponential variable. We work with **costs**, so a peak has strictly smaller cost than every one-flip neighbor. This is a fixed log-concave distribution. It differs from the exceptional shape-$1/r$ gamma family.

## Integrating the unobserved chain

For a fixed word let $x_i$ be the selected cost in table $i$. At a bit shared by two tables, the two competitor costs have sum distributed as $\Gamma(2,1)$. After integrating them out the comparison contributes
$$
 K(x,y)=(1+x+y)e^{-x-y}=u(x)^\top J u(y),
 \qquad u(x)=e^{-x}(1,x)^\top,\qquad
 J=\begin{pmatrix}1&1\\1&0\end{pmatrix}.
$$
The matrix of second moments of $u(X)$ under $X\sim{\rm Exp}(1)$ is
$$
 D=\begin{pmatrix}1/3&1/9\\1/9&2/27\end{pmatrix}.
$$
Integration around the ring gives $p_N={\rm tr}((JD)^N)$. An independent arithmetic check uses $a_N=9^Np_N$ and the recurrence $a_N=5a_{N-1}+a_{N-2}$ with formal initial values $a_0=2,a_1=5$ from the characteristic polynomial. The initial values are algebraic seeds only.

Observe $m=1$ or $2$ adjacent full tables. The unobserved chain has $q=N-m\ge2$ centers. At its left boundary let $d$ be the observed center cost minus the observed competitor cost for the bit touching the chain. Define $e$ likewise at the right. Given the neighboring hidden center $x$, the probability the test passes there is $\exp(-(x+d)_+)$, from the remaining exponential competitor. The endpoint vector is
$$
 v(d)=\int_0^\infty u(x)e^{-x}e^{-(x+d)_+}\,dx.
$$
In convenient integer units,
$$
 36v(d)=
 \begin{cases}
 e^{-d}(12,4)^\top,&d\ge0,\\
 (18,9)^\top+e^{2d}(-6,-5+6d)^\top,&d<0 .
 \end{cases}
$$
For the second case split at $x=-d$. For a given word the conditional peak probability is
$$
 g_m=\mathbf 1_{\{\text{all internal tests pass}\}}\ v(d)^\top J(DJ)^{q-2}v(e).
$$
There is no internal comparison for one table. For two tables there is exactly one. Its indicator is one precisely when the competitor cost minus center cost, summed across the shared bit, is positive. The private bit is the first bit of the left address and the last of the right. The program reverses the bit order in the right table so that both tables can be indexed as (private, common).

## Averaging two words

The projected likelihood on these tables equals the uniform word average of $g_m/p_N$. By simultaneous translation of addresses the first word in a product may be fixed at zero. For the second word $w$, only the $m+1$ bits in the observed windows are needed. In particular
$$
 Z_N(m)=\frac1{2^{m+1}p_N^2}
       \sum_{w=0}^{2^{m+1}-1}\mathbb E[g_m(0)g_m(w)].
$$
With the two different mask lengths $2$ and $1$, integrating the additional table gives the stronger per-word identity
$$
 \mathbb E[g_2(0)g_1(w)]=\mathbb E[g_1(0)g_1(w)].
$$
This follows by the tower property and uses the first table in common. The code derives the two sides by different integrations. It also checks $\mathbb E g_m(0)=p_N$ for both lengths and tests that two opposite comparisons of the same internal edge give probability zero.

## Exact polyhedral integration

In each observed table fix one of the $24$ equally likely orderings of its four costs. Subtract their minimum, which cancels in every difference. By the exponential spacing law, the three remaining gaps are independent exponentials with rates $3,2,1$. This follows directly by transforming the product density to the minimum and the three gaps, then integrating the minimum. For each ordering the unnormalized integral on the gaps has prefactor $3\cdot2\cdot1/24=1/4$.

For every difference $d$, its sign is fixed on this ordering. Each entry of $36v(d)$ is a sum of terms of the form $(a+\lambda\cdot z)\exp(-b\cdot z)$ in the gap coordinates $z$, with $b\ge0$. At most two homogeneous inequalities remain from the internal comparisons. The following splitting rule decomposes the nonnegative orthant into cones, up to sets of measure zero.

For current rays $R_i,R_j$ on which an inequality takes values $a_i>0>a_j$, insert the common ray $(-a_j R_i+a_i R_j)/\gcd(a_i,-a_j)$. Form two children by replacing $R_i$ or $R_j$ by the common ray. Their interiors are disjoint and the determinant is multiplied by the corresponding replacement coefficient. One nonzero value of the current inequality disappears in each child. If all its values are nonpositive there is no feasible interior. If all are nonnegative with a positive value the inequality can be dropped. These rules give termination and preserve all earlier inequalities. The calculation in the code is entirely over integers and rational numbers.

On each resulting cone use its rays as a change of variables. Add the rates in the exponent to the original rates and rescale each ray coordinate to a unit exponential. The Jacobian and the reciprocal rates give the integral of the exponential. The remaining integrand is a product of affine forms. A gap can occur to higher powers. We accumulate moments indexed by subsets of the factors. An assignment of $k$ distinct factors to the same unit exponential contributes $k!$. This integrates the full tensor, including the products between representations of the same physical cells. Each tensor is independent of $N$. Contract it with the short matrices above to obtain a rational result for any $N\ge4$.

## What the tests establish

- The verifier checks complete, nonoverlapping coverage of the permutation intervals. It recomputes all 42 stored pieces by label, including each tensor, mass and cone count. It then recomputes 18 complete cases without subdivision and compares each with the corresponding sums. Both passes use the same integration algorithm. There are 10,040 terminal cones. Cases of zero feasible mass are retained.
- Three deliberate errors test the verifier. Exchanging unequal partial tensors leaves their sum unchanged and fails the per-interval comparison. Repeating one interval in place of another fails the coverage test. Interchanging the common and private positions on the right while keeping the flip masks fixed changes the mass of the two opposite internal comparisons from $0$ to $1/6$ and fails the mass test.
- Results for $N=4,5,7,9,16,32,128$ give 28 exact unequal-mask checks, in addition to the first moments. At $N=4$, $p_4=727/6561$ and $Z_4(2)-Z_4(1)=1415680448481/58011343040000$. At $N=128=2^7$, the value in (2.3) satisfies $24374055647<10^{12} v_2<24374055648$.
- A separate seeded numerical diagnostic for $N=4$ uses 262,144 independent sets of two landscapes each. It computes all 16 possible table selections from a set and counts peaks by comparing all 16 genotypes to their four neighbors. For a shared mask $A$, pair a selector with the selector obtained by toggling the tables outside $A$. Each pair has the required joint law. The standard error is computed across independent sets after averaging over the correlated selectors and the cyclic positions. The exact mean normalizes the estimates and is checked separately against the raw empirical mean. The estimate of $Z_4(2)-Z_4(1)$ is 0.024318 with estimated standard error 0.000051. The exact value is about 0.024404.
- Consider the size-biased mixture $dQ=T\,dP$, where $T=M/\mathbb E M$ and $P$ is the original product law. Independence of adjacent full tables under $Q$ would factor their joint likelihood and imply $Z_N(2)=Z_N(1)^2$. All seven exact tests violate this equality. Under $P$ the tables are independent by construction. Conditioning on a peak at one fixed word gives a different law from the mixture over words. The width-two computations check a definition at a fixed size and yield no estimate of the limiting coefficient 24.

Run the package verifier as described in the README. The full rational values are in results/exp-exact.json. The two methods are in checks/exp_cells.py, checks/check_exp.py and checks/exp_direct.py, checks/check_direct.py respectively.
