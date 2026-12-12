# Recovering all near-minimum vectors from a Gram matrix in a known free basis

Let $R=\mathbb Z[X]/(X^n+1)$, where $n$ is a power of two, and let $K$ be its fraction field. Write $|v|^2$ for the squared coefficient norm in its power basis. The input is a positive definite rational Gram matrix $G$ on $R^r$ in a **known free basis**, together with the parameters of the promise below. Write $G[x]$ for the squared energy and $\mu(G)=\min_{x\ne0}G[x]$. Neither the rows nor their scalar factors are required as input.

The cofactor bound and the comparison method for finding one shortest vector with supplied rows were proved in [Choosing independent rows after a shortest-vector comparison](KERNEL_ROW_SEARCH.md). The following result covers an entire near-minimum shell. It allows different dense factors on different rows, a bounded distortion of the metric, and search directly from the Gram matrix.

## Theorem

Suppose there is a positive definite form
$$
 Q_0(x)=\sum_i w_i |g_i a_i x|^2,\qquad w_i>0,
 \qquad a_i\in R^{1\times r},\qquad
 \sum_{j=1}^r\|(a_i)_j\|_1\le s,
$$
where $s\ge1$ is integral. Each scalar $g_i\in K^\times$ has a coefficient of absolute value $A_i$ at least the sum of the absolute values of its other coefficients in the power basis. Coefficients and shifts may differ between rows and equality is allowed. Assume $cQ_0\preceq G\preceq c\kappa Q_0$ for some $c>0$ and known bound $\kappa\ge1$. For a prescribed energy factor $\Gamma\ge1$, set $T=\kappa\Gamma$.

The algorithm outputs all nonzero $x\in R^r$ with $G[x]\le\Gamma\mu(G)$, including ties. With $\beta$ the encoded input length, its bit cost is at most
$$
  (2rn+1)^{rS}(2n+1)^{r\lfloor J\rfloor}\,
     \operatorname{poly}(\beta,r,n,S,\log(2+J)).
$$

| Promise | Row bound $S$| Squared output bound $J$|
| --- | ---: | ---: |
| Every $g_i=1$, allowing scalar and signed-monomial multiples via the weights and shifts | $s$| $T s^{2r}$|
| Each $g_i$ has the dominant coefficient specified above | $4s$| $16T s^{2r}$|

Thus the cost is polynomial at fixed $r,s,T$, and quasipolynomial in input length at fixed $r$ when $s,T$ are polylogarithmic in the input length. There is no bound on scalar coefficient height, weight ratios, or the condition number of $G$.

## Independent rows with short outputs

Fix nonzero $x$ with $Q_0(x)\le T\mu(Q_0)$. All vectors in the desired shell satisfy this inequality, since $cQ_0(x)\le G[x]\le\Gamma\mu(G)\le c\Gamma\kappa\mu(Q_0)$.

First suppose every $g_i=1$. Mark all rows with $|a_i x|^2\le T s^{2r}$. If their span has rank $t<r$ over $K$, take $t$ independent marked rows, choose $t$ pivot columns and one extra column, and form the signed vector $y$ of their $t$-row minors, zero on the other columns. At $t=0$ take a coordinate vector. Then $y\ne0$ and every marked row annihilates it. Each minor has coefficient $\ell_1$ norm at most $s^t$ because the determinant terms are bounded by the corresponding products of entry norms and their sum is at most the product of the row sums. In particular $|a_i y|\le\|a_i y\|_1\le s^{t+1}\le s^r$. On every unmarked row the cost of $y$ is strictly smaller than the cost of $x$ divided by $T$. There is an unmarked row by positive definiteness. Summing gives $Q_0(y)<Q_0(x)/T\le\mu(Q_0)$, a contradiction.

For the second promise use the scalar [two-filter inequality](../manuscripts/dyadic-decoding/dominant-svp.tex), whose proof is included here. Normalize $g_i$ by a signed root and $A_i$, preserving the norm up to the scalar. The normalized polynomial is $h=1-\sum_j p_j U_j$ where $U_j$ are nonconstant signed monomials, $p_j\ge0$, and $\delta=1-\sum p_j\ge0$. Choose $F=1$ with probability $\delta$ and $F=1-U_j$ with probability $p_j$. Each possible $F$ is nonzero in $K$. At every complex embedding,
$$
  \mathbf E|F|^2=2\operatorname{Re}(h)-\delta\le 2|h|.
$$
For independent choices $F,F'$, multiplying the second moments pointwise and averaging over embeddings gives
$$
  \mathbf E\, |FF'v|^2 \le 4 |g_iv|^2/A_i^2.
$$
The power-basis squared norm is the normalized sum of squared embedding norms by orthogonality of the signed rotations.

Mark $a_i$ if some such pair has $|FF'a_ix|^2\le16T s^{2r}$. An unmarked row then has $|g_i a_i x|^2>4T A_i^2 s^{2r}$. If the marked span is proper, the same cofactor $y$ kills it and satisfies $|g_ia_i y|^2\le4 A_i^2 s^{2r}$ on every row by convolution and $\|g_i\|_1\le2A_i$. The preceding weighted comparison again contradicts minimality. Choose $r$ independent marked rows and for each take successful filters. The integral probes $FF'a_i$ retain independence over $K$, have total coefficient $\ell_1$ norm at most $4s$, and give outputs within $J$.

## Search and recognition

Enumerate integral rows of total coefficient $\ell_1$ norm at most $S$ and integral outputs of squared norm at most $J$. Every row is a sum of at most $S$ signed coordinate units, and every output a sum of at most $\lfloor J\rfloor$ since integral $|v_j|\le v_j^2$. Select $r$ independent rows and one output per row, solve the resulting system over $K$, and retain nonzero solutions in $R^r$. Exact rational elimination on the expanded $rn$-dimensional systems gives polynomial bit cost per tuple. Evaluate all candidates in $G$, take the least energy, and retain the shell through $\Gamma$ times that value. The independent-row proof ensures inclusion of every member of the shell. Repeated candidates can be removed by sorting, absorbing its logarithmic overhead in the polynomial factor. Enumeration of the coefficient balls by prefixes gives polynomial overhead per distinct word.

When $G=Q_0$ and all factors are one, eligibility in the given basis can itself be checked by enumerating the sparse rows and solving a rational linear program for nonnegative weights expressing $G$ as the sum of their row Gram matrices. Zero weights can be discarded. For the general promise, exhaustive probes need only the bounds, and their output guarantee is conditional on the stated comparison in the given basis.

For a full additive sublattice one may instead supply a bound $B\ge1$ such that each cofactor vector $y$ used above has a nonzero scalar multiple $\xi y$ in that lattice with $|\xi|^2\le B$. Replace $J$ by $BJ$ and check lattice membership at the leaves. Indeed $|a_i(\xi y)|\le\|a_i y\|_1 |\xi|\le s^r\sqrt B$. This extension includes the sufficient condition $\xi R^r\subseteq L$ for a single such scalar. The earlier comparison algorithm also gives ways to obtain useful scalar bounds when the rows are supplied.

## Finite exact replay

In degree four take $x=(a,b)$ and
$$
 Q_0(x)=|(2-X+X^3)a|^2+49|(3+X-X^2+X^3)(b-Xa)|^2,
 \qquad G_1[x]=16Q_0(x)+|a+b|^2 .
$$
Both scalars attain equality in coefficient dominance. The replay verifies $16Q_0\preceq G_1\prec32Q_0$ by exact arithmetic. It constructs 960 nonzero tuples using the metric-independent subset of probes $FF'a=v,\ b-Ua=0$, for all signed monomials $U$ and $|v|^2\le4$. It compares every tuple recovered inside the indicated shell against an independent rational LDL enumeration of the whole ellipsoid. This smaller probe subset is used only in the finite replay.

| Form | Squared minimum | Minimizers | Number of nonzero tuples through twice the minimum |
| --- | ---: | ---: | ---: |
| $Q_0$| 2 | 8 | 32 |
| $G_1$| 42 | 8 | 24 |

Run `python3 experiments/filtered_row_shell.py` from the repository root. [Exact replay](../code/experiments/filtered_row_shell.py)
