# Checks for the marked comparison in Section 7

These computations illustrate the differentiation identity used in (7.12), the signs in (7.17) and two bounds on the way to (9.2). The analytic estimates as the window width grows are proved in the article. This note uses width three and gamma **costs** of integer shape. The exceptional family in Section 8 has a different shape.

## A finite ring

Write $x_i$ for a cost with law $\Gamma(a,1)$, $a=1,2$, and use the standardized entry $X_i=(a-x_i)/\sqrt a$. At width $r=3$ let $s_j$ be the sum of the three center costs in a comparison, with $j$ indexing the start of the three-site interval. This reindexing only translates the labels. The conditional probability of success is the survival function of the sum of three independent competitor costs. For $s\ge0$ it is
$$
 H(Z)=e^{-s}P_m(s),\qquad
 Z=\frac{3a-s}{\sqrt{3a}},\qquad
 P_m(s)=\sum_{k=0}^m\frac{s^k}{k!},\qquad m=3a-1 .
$$
The survival function is one to the left of zero. At $a=1$ its second derivative is Lipschitz across zero. All needed third derivatives exist except possibly at zero, an event of probability zero. Bounded difference quotients suffice for the finite expectations below.

Let $\mathcal Z$ be the integral of the product over the center costs, so $\mathcal Z=p$. Each cost occurs in three comparisons and in its original density. The combined exponential is $\exp(-4\sum_i x_i)$. For a shift of $a-x_i$ by $u$, the sum $s_j$ changes to $s_j-u$ in each affected comparison. A derivative of order $k$ on a single affected factor replaces $P_m$ by
$$
 D_k(s)=(1-\partial_s)^kP_m(s).
$$
A derivative in the standardized center contributes a further $\sqrt a$ per order. A derivative in the threshold $Z$ contributes $\sqrt{3a}$ per order. Write $B_k$ for the integral with one marked $D_k$ and $A_k$ for the integral of the full $k$th derivative at one center in the raw shift variable. Thus $A_0=B_0=\mathcal Z$, $\alpha=\sqrt{3a}B_1/\mathcal Z$ and $\mathbb E\rho_i'''=a^{3/2}A_3/\mathcal Z$.

For $i$ in the marked window let $U_{2,i}$ be the integral with a marked $D_1$ and two further raw center derivatives at $i$. Stationarity and differentiation give
$$
 A_3=\sum_{i=1}^3 U_{2,i},\qquad
 \mathbb E(\rho_i^\nu)''=a U_{2,i}/B_1,\qquad
 R_3=a^{3/2}(A_3-3B_3)/\mathcal Z .
$$
The quantities called raw differences in the data are $(A_2+3B_2)/\mathcal Z$ and $(A_3-3B_3)/\mathcal Z$. Multiply by $a$ and $a^{3/2}$, respectively, to use standardized entries. This tests the exact step preceding the estimate of $R_3$. It also tests the term $-\mathrm{tr}\,J_\nu$ by computing both first and second marked derivatives. All seven nonempty principal minors of the three-coordinate negative log Hessian are checked with integers.

## Independent arithmetic

In a product of shifted factors the coefficient of $x_i^p x_{i+1}^q x_{i+2}^s$ in $D_k$ for $p+q+s\le m$ equals
$$
 \frac{1}{p!q!s!}\sum_{j=0}^{\min(k,m-p-q-s)}(-1)^j\binom{k}{j}.
$$
The transfer in **marked.py** stores the exponents of the next two costs from previous factors. A state $(b,c)$ has $0\le c\le m$ and $b+c\le2m$. A monomial $(p,q,s)$ moves it to $(c+q,s)$ after integrating the exponent $d=b+p$ of the current cost. Its ordinary moment with the combined exponential weight is $(d+a-1)!/((a-1)!4^{d+a})$. Closing the product by a trace includes all windows across the seam. The program clears a common integer scale and uses integer matrix products.

For an independent way to place the derivatives on the center, let $g=x^{a-1}e^{-x}/(a-1)!$ and $h=x^d e^{-3x}$. The moment is obtained by integration by parts, retaining the endpoint values
$$
 \int_0^\infty g(-\partial_x)^k h\,dx
 =\int_0^\infty g^{(k)}h\,dx+
   \sum_{j=0}^{k-1}g^{(j)}(0)(-\partial_x)^{k-1-j}h(0).
$$
The code compares the result with both the direct Leibniz expansion of this moment and the full product rule at the affected comparisons. Four deliberate alterations per ring omit a boundary contribution, change a sign, use one position or misplace the marked comparison.

For $a=1$, $N=6$, **direct.py** independently expands the whole polynomial on six variables and differentiates it before integration. There are 14,208 monomials in the base product. Its six scalar results and the three marked second derivatives must agree separately with the transfer calculation. In lowest terms the derivatives are
$$
 -\frac{27518255}{37573708},\qquad
 -\frac{12649675}{18786854},\qquad
 -\frac{27518255}{37573708}.
$$
Thus the middle derivative exceeds an end derivative by $2218905/37573708$. Their sum times $37573708/132671711$ equals $-80335860/132671711$. The discrepancy $R_3$ is $-22126584/132671711$ in this example. Nothing requires it to vanish at fixed width.

### Independent count of the monomials

There is a second check on the set of exponents in the six-site calculation. Each of the six consecutive triples contributes a polynomial with positive coefficients on every monomial of degree at most two in its three variables. A nonnegative degree vector occurs precisely when its total is at most 12, each degree is at most 6, each neighboring pair sums to at most 8 and each consecutive triple sums to at most 10. Indices here are cyclic.

To prove sufficiency, give each factor two slots and each requested power of a variable one demand unit. Match each unit to a slot in a factor containing its variable. Hall's condition need only be checked for all demand units of a set of sites because units at the same site have identical neighbors. A set meeting all factors has capacity 12. Otherwise it lies in the complement of a missing triple, hence inside three consecutive sites. Within these three the capacities are 6 for one site, 8 for neighbors and 10 for two sites at distance two or for all three sites. A successful matching assigns one allowed monomial to each factor.

The initial count with a slack variable is $\binom{18}{6}=18564$. Single-site violations remove $6\binom{11}{6}=6\cdot462$ vectors. For a specified adjacent pair the remaining violations with sums 9 through 12 number $4\cdot35+3\cdot15+2\cdot5+1=196$. Two such violations must share a site of degree 6, with adjacent degrees 3 and 3, leaving six doubly counted vectors. Once the pair conditions hold, violations on two triples cannot coexist. For one triple of total 11 the side degrees range from 3 to 6, excluding the pair $(6,6)$. This gives 15 choices and four allocations outside. A total of 12 gives nine choices with both sides between 4 and 6. Thus the answer is
$$
 18564-6\cdot462-6\cdot196+6-6(15\cdot4+9)=14208 .
$$
The verifier compares the complete exponent sets. A substitution that preserves their cardinality fails the comparison.

## Other controls

- **check_bounds.py** tests the slope correction for gamma inputs and their reflections, cubic polynomials, compact support edges, the index displacement bound and projections onto consecutive pieces. The checks include 193,830 restricted rows for 2,210 partitions.
- **check_normalization.py** compares both density changes in Appendix A.3 on $[0,1]$ with $e^{-U}=c(1+x)^j$ and $v'=x(1-x)$. The value 9 is a rational lower bound for the uniform Neumann spectral gap $\pi^2$. Adding a constant to $U$ must leave the normalized comparison unchanged.
- **check_trace.py** checks the mixed frequencies in the Neumann argument and the mean decomposition used for $R_3$. For a single remaining site, $r=64$ and a piece of length four, the correct residual is $3/256$. Renormalizing the restricted vector to unit length would give $3/4$.
- **check_marked.py** runs 12 shape and ring-size pairs, including $N=3^7=2187$. The identities are checked exactly. For the larger rings, only the compact floating-point summaries in the reference data use a tolerance of $10^{-14}$.

Run the main verification driver as described in README.md. All five checks use the Python standard library. The references in **sites.json** retain all three positions separately. Exchanging the first two unequal derivatives leaves the sum unchanged. The per-position test rejects such an exchange in every case.

## A coupled test for the box identity

The program **check_box.py** uses **box_control.py** to test the integrated identity of Appendix A.3 with two nonindependent coordinates. Let $D=(0,1)^2$, $q=1+ax+by$ and $A=-m\log q$. Use weight $q^m$ with $m=2,3,4$ and $(a,b)$ in $\{(1,1),(1,2),(3,1),(2,3)\}$. The one-dimensional reference laws are uniform. For $B=a\partial_x+b\partial_y$ we have $q\mathcal G u=q\Delta u+mBu$ and $\langle\nabla u,\nabla^2 A\nabla u\rangle=m(Bu)^2/q^2$. The common normalizing constant cancels. Both sides of
$$
 \int_D q^{m-2}(q\Delta u+mBu)^2
 =\int_D \left[q^m(u_{xx}^2+2u_{xy}^2+u_{yy}^2)
                     +m q^{m-2}(Bu)^2\right]
$$
are integrated exactly as polynomials.

The four test functions for each weight are $u=p_i(x)p_j(y)$, where $p_i(t)=(i+2)t^{i+1}-(i+1)t^{i+2}$ and $(i,j)=(1,1),(1,3),(3,2),(4,5)$. They satisfy the Neumann conditions. All 48 identities hold. The diagonal second derivatives alone give at least $9(1+\max(a,b))^{-m}$ times the weighted gradient energy, as required by the one-coordinate comparison. In each case changing the drift sign, dropping the mixed derivatives or omitting the curvature term breaks the identity. For the deliberate boundary violation $u=x$, the left side exceeds the right side by $m(m-1)a^2\int_D q^{m-2}$. This last check distinguishes the Neumann identity from an incorrect version for unrestricted smooth test functions.
