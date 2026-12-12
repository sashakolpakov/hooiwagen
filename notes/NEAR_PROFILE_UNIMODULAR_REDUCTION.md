# Exact search with a low-dimensional cluster of orbit profiles

Let $L$ be an integral positive lattice of integer dimension $d=nr$ with a specified isometry $J$ giving the scalar action of $\mathbb Z[\zeta_{2n}]$. Here $n$ is a power of two and the ring rank $r$ is fixed. Write $G[x]$ for squared length, $\mu=\min_{0\ne x\in L}G[x]$, and $S$ for the input bit length. No free module basis or bound on the numerical value of $\mu$ is required.

For $x$ in any integral basis of $L$, define the symmetric matrix
$$
   P(x)=\sum_{j=0}^{n-1}(J^jx)(J^jx)^{\mathsf T}.
$$
For $0<\eta\le1$ define $\mathcal P_\eta$ to be the profiles $P(x)$ with $0<G[x]\le(1+\eta)\mu$. A change of linear coordinates acts invertibly on symmetric matrices, so the affine dimension of this set is independent of the basis.

**Theorem.** Suppose $\dim\operatorname{aff}(\mathcal P_\eta)\le k$. Given $\eta$ and an upper bound $k$, exact shortest-vector search reduces to exact search on integral dyadic lattices of the same ring rank and quasipolynomial numerical minimum. The preparation uses the zero-error quantum approximate SIVP algorithm for dyadic modules. For $k\le(\log(2S))^{O(1)}$ and $\log(1/\eta)\le(\log(2S))^{O(1)}$, the preparation, all exact arithmetic, the number of queries, and the size of every query are quasipolynomial in $S$. The bounded-minimum reduction can then take each query to an even unimodular lattice of fixed ring rank. The adaptive algorithm uses at most $1+(k+1)(1+2p)$ exact oracle calls, where $p=d(d+1)/2$. It returns a genuine original minimizer and recomputes its energy in the original Gram. Arbitrarily small gaps within the cluster are allowed. [Galactic, Theorem B(b)](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/PaperDefs/P01/PartTwo.lean#L423) · [Bounded-minimum reduction](manuscript/src/dyadic-decoding/unimodular-cap.tex)

A gap to the next distinct energy by a factor greater than $1+\eta$ gives a simpler conclusion regardless of how many profiles attain the minimum. The single rounded query constructed below already suffices, since every vector in the cluster is then shortest.

## Integer measurements and the scale of a rounding error

Set $F=(d+7)^2$. Obtain a primal incumbent $B$ with $\mu\le B\le F^2\mu$. Use approximate SIVP on the Euclidean dual to obtain $d$ real-linearly independent vectors $w_i\in L^\#$, each of length at most $F\lambda_d(L^\#)$. Banaszczyk's transference bound gives $\lambda_d(L^\#)\lambda_1(L)\le d$. Thus every $w_i$ has length at most $Fd/\sqrt\mu$. The module algorithm can operate on a rational Gram after multiplying it by a common denominator; rescaling its length guarantee gives the same conclusions. No numerical lower bound for $\mu$ is used. [Banaszczyk, *New bounds in some transference theorems in the geometry of numbers*](https://doi.org/10.1007/BF01445125)

In an integral basis define $z(x)=(\langle w_i,x\rangle)_i=Vx$. The integer matrix $V$ is nonsingular over the rationals; its determinant can have arbitrarily large absolute value. Let $u(x)$ consist of the $p=d(d+1)/2$ entries on and above the diagonal of $VP(x)V^{\mathsf T}$. This is an integral invariant because $J^n=-I$. Writing $A=V^{-\mathsf T}GV^{-1}$, the coefficient for $u_{ii}$ in $G[x]$ is $A_{ii}/n$, and the coefficient for $u_{ij}$ with $i<j$ is $2A_{ij}/n$. The integer measurements satisfy on *every* vector
$$
    |u_{ij}(x)|\le W\,G[x]/\mu,\qquad W=n(Fd)^2 .
$$
This follows term by term from Cauchy--Schwarz applied to $w_i,w_j$ and the isometric translates of $x$. In particular all cluster entries are bounded by $U=2W$.

## Sparse corrections to a coarse objective

We can take $0\le k\le p$. Choose the following integers, computable before searching:
$$
 C_0=1+pU(1+2kU)^k,\qquad D_0=(1+(k+1)(2U+1))^{k+1},
 \qquad C=\left\lceil8F^2W(p+kC_0)/\eta\right\rceil .
$$
In the exact feature representation of $CG[x]/B$, round every coefficient to a nearest integer. Write $H$ for the resulting integer coefficient vector and $b$ for the discarded vector, with $\|b\|_\infty\le1/2$. For every integral denominator $1\le q\le D_0$, every subset $I$ of at most $k$ features, and every vector $c$ on $I$ with $qc$ integral and $\|c\|_\infty\le C_0$, query the form
$$
            Q_{I,c,q}[x]=2q\big(H\cdot u(x)+c\cdot u_I(x)\big).
$$
The factor two makes the **bilinear Gram** integral even when a product $z_i z_j$ occurs with odd coefficient. Each form has the given scalar isometry and is represented in the original integer basis. By the bound on each feature,
$$
  \left|Q_{I,c,q}[x]/(2q)-CG[x]/B\right|
  \le W(p/2+kC_0)\,G[x]/\mu
  \le (\eta/8)\,CG[x]/B .
$$
This proves positive definiteness globally, including on real vectors by homogeneity and continuity. Every minimizer has original energy at most
$\mu(1+\eta/8)/(1-\eta/8)<(1+\eta)\mu$. Also every query has numerical minimum at most $3CD_0$. The gap-only conclusion uses $c=0$ and $q=1$, with $C$ chosen at $k=0$.

## Why at least one query is exact

Fix any minimizing profile $u_*=u(x_*)$. Form a matrix $M$ whose rows are $u-u_*$ for the distinct profiles in the cluster. This matrix is only used in the proof. It is integral with entries bounded by $2U$ and rank $l\le k$. Choose $l$ independent columns $I$ spanning its column space. There is $c_*$ with $M_Ic_*=Mb$. On $l$ independent rows Cramer's rule gives $\|c_*\|_\infty\le C_0$: each selected right-hand coordinate is at most $pU$, each cofactor is at most $(l-1)!(2U)^{l-1}$, and a nonzero integer determinant has absolute value at least one. At $l=0$ use the empty correction. Thus $H+c_*$ has exactly the same energy differences as the target on the cluster.

Keep the unknown support $I$ fixed. Maximize $e$ subject to $0\le e\le1$, $\|c\|_\infty\le C_0$, and
$$
       H\cdot(u-u_*)+c\cdot(u_I-u_{*I})\ge e
$$
for all cluster profiles having energy *strictly greater* than $\mu$. The finite system permits $e>0$ by the previous paragraph, even if its actual target gap is arbitrarily small. With no nonminimum profiles take $e=1$. At an optimal vertex, $l+1$ independent tight equations determine $(c,e)$. The entries of the constraint matrix are integers of size at most $2U+1$; their right sides are integers and need no magnitude bound. By Hadamard and Cramer's rule every coordinate shares a positive denominator at most $D_0$. Enumerating the bounded corrections therefore includes this vertex. On the corresponding query every nonminimum in the cluster is more expensive than $u_*$, while all query minimizers belong to the cluster. Scoring the answers of all queries in $G$ gives the exact minimum.

There are at most $D_0(1+p(2C_0D_0+1))^k$ queries, or $\exp(O((k+1)^2\log(2d(k+1))))$. Their minimum has logarithm $O((k+1)\log(2d(k+1))+\log(1/\eta))$. The entries of the primal and dual vectors have polynomial bit length in $S$: they have bounded rational-metric energy of polynomial bit length, and a lower eigenvalue bound follows from the determinant and entries of their rational Gram. Rational inversion of $V$, rounding, the $n$ root powers, multiplication by the denominators and assembly of every query Gram have polynomial cost per query in the written lengths and $\log C,\log D_0$. Root powers can also be bounded from the condition number of the supplied Gram because $J$ is its isometry. These estimates concern quantity and precision separately.

## Learning directions with a certified stopping test

There is also an adaptive reduction using at most $O((k+1)p)$ exact oracle calls. It can certify an optimum while the affine hull of all near profiles is still unknown. Keep the preceding bounds $C_0,D_0,U,W$. For this algorithm use
$$
 E_0=(1+2kU)^k,\qquad A_0=1+2U(p+kC_0),\qquad
 C=\left\lceil 8F^2W\big(p+kC_0+A_0(k+1)E_0\big)/\eta\right\rceil.
$$
Round at this scale to obtain $H,b$. Start with a minimizer of $2H\cdot u$. At each stage let $\mathcal W=u_0+W_0$ be the affine span of the profiles found so far. Maintain a matrix $T$ whose $s\le k$ rows are independent differences from $u_0$. Pick $s$ pivot columns $I$ by rational elimination. All entries of $T$ have absolute value at most $2U$ because all oracle calls described below stay in the original cluster.

**Matching the known comparisons.** Compute $c_*=(T_I)^{-1}Tb$ exactly in these $s$ columns, with the empty vector at $s=0$. The bound $\|c_*\|_\infty\le C_0$ follows from the preceding minor argument. For differences of points in $\mathcal W$ we have $\Delta u\cdot b=\Delta u_I\cdot c_*$. We need comparisons preserved even if $c_*$ has a large denominator.

List all $v\in[-2U,2U]^s\cap\mathbb Z^s$ and all integers $z$ of absolute value at most $2sC_0U$. Compute the exact sign of $z+c_*\cdot v$. On the variables $\|c\|_\infty\le C_0$ and $0\le e\le1$ impose equality to zero for the zero signs, and $\operatorname{sign}(z+c_*\cdot v)(z+c\cdot v)\ge e$ for each nonzero sign. Maximize $e$. A positive margin is feasible by finiteness and the known $c_*$. An optimal vertex gives a common denominator $q\le D_0$, by the same integer-minor bound. If $|z|>2sC_0U$ then $z$ alone fixes both signs. Thus
$$
       Q'(x)=H\cdot u(x)+c\cdot u_I(x)
$$
preserves all original energy comparisons on the cluster profiles in $\mathcal W$: take $v=\Delta u_I$ and $z=H\cdot\Delta u$. The sign list and linear program have $\exp(O((k+1)\log(2d(k+1))))$ size, independently of the bit precision of the true near-ties. Query the integral form $2qQ'$. If a returned profile lies outside $\mathcal W$, enlarge the span and repeat. Otherwise call its vector $x_W$. It minimizes $Q'$ among all vectors, and its true energy is least among the cluster vectors with profiles in $\mathcal W$.

**Testing all missing directions without guessing their supports.** For $j\notin I$ set $D=\det(T_I)$ and compute the integral vector $a_j=D(T_I)^{-1}T_j$. At $s=0$ take $D=1$. The functional
$$
       f_j(u)=D u_j-a_j\cdot u_I
$$
is constant on $\mathcal W$. Its coefficients have magnitude at most $E_0$ by the minor bound. The joint level sets at $u_0$ of all these functionals are exactly $\mathcal W$, as the pivot coordinates parametrize its directions. Query the two integral forms $2q(Q'\pm A_0 f_j)$ for each $j\notin I$. Add the first outside profile returned and restart. The correction to $H$ has coefficient $\ell_1$ norm at most $sC_0+A_0(s+1)E_0$. Our choice of $C$ therefore gives the same global relative error $\eta/8$ as before, so every returned profile lies in the cluster and every numerical queried minimum is at most $3CD_0$.

If all queries stay in $\mathcal W$, return $x_W$. To prove this stopping rule, suppose $x_*$ has strictly smaller original energy. We can take $x_*$ to be shortest, so its profile belongs to the cluster. It must be outside $\mathcal W$ by the exact comparison on $\mathcal W$. On both these vectors the maximum feature magnitude is $U$, so
$$
  Q'(x_*)-Q'(x_W)
  =C(G[x_*]-G[x_W])/B+(c-b)\cdot(u(x_*)-u(x_W))
  < A_0
$$
where $c$ is extended by zero. Some $f_j$ has different integer values on the two profiles. Choose the sign for which their difference after multiplying by $\pm A_0$ is at most $-A_0$. The perturbed query makes $x_*$ strictly cheaper than $x_W$ and every vector with profile in $\mathcal W$, since $x_W$ minimizes $Q'$ globally and $f_j$ is constant there. Every possible oracle answer must then be outside, a contradiction.

There are at most $k$ strict rank increases under the affine-dimension promise. The count of exact search calls is at most $1+(k+1)(1+2p)$. Precision remains $\log(CD_0)=O((k+1)\log(2d(k+1))+\log(1/\eta))$. Even without an input bound on dimension one can start with budget zero and double the budget (starting at one) whenever the observed dimension exceeds it, recomputing the coarse scale. A completed scan always certifies the answer. If the actual cluster dimension is $h$, a budget at least $h$ suffices. Earlier termination is possible when all cheaper unseen directions have already been excluded.

## Which directions need correction?

The argument only uses that the single vector of residual differences $Mb$ lies in the span of at most $k$ columns of $M$. This can hold when the full affine dimension is large. Choose independent columns within that support, then the same Cramer and vertex bounds apply. This version is a sufficient promise for the specified coarse scale and frame. The affine-dimension version holds for every frame and every coarse scale.

Known coefficients that are exactly integral at the chosen scale have $b_j=0$. Restricting $M$ to the remaining columns suffices. A common small denominator for any subset may likewise be cleared in the entire rounded objective. Equivalently, one may absorb those coefficients exactly before rounding the others and multiply every subsequent query by that denominator. In the vertex argument this multiplies the common denominator bound by the same factor, since the resulting inequality right sides have that common denominator. When its logarithm is polylogarithmic, all size estimates are still quasipolynomial. If the cluster is supplied by a separate enumeration one can compute these ranks directly. A list of observed profiles gives only a lower bound on the affine rank. The preceding signed test certifies an optimum without having to certify that the list spans every cluster direction.

The bounded-minimum search oracle remains an actual hypothesis. Approximate SIVP supplies the short dual frame and incumbent; it does not optimize the rounded forms exactly. One can alternatively prune the original $L$ once using the incumbent and the dual test of the bounded-minimum reduction. This retains the exact minimum, can only remove profiles, and on the surviving space gives $\mu(L^\#)\ge1/(BF^2)$. The dual frame and features are then constructed on that space. Near-shell affine dimension does not increase because extending a quadratic test from the invariant subspace to the original rational space extends each profile linearly. The uniform comparison above gives
$\mu(Q_{I,c,q}^\#)\ge 1/(3qCF^2)$ and $\mu(Q_{I,c,q})\le3qC$ for every query. All queries can then use the general even-unimodular lift with a common numerical ratio bound $9D_0^2C^2F^2$, without a separate dual pruning for each. [General even unimodular lift](manuscript/src/dyadic-decoding/unimodular-general.tex)

## Limits and examples

A requirement to embed the original shortest orbit isometrically up to a common scale can force exponential dimension even in free ring rank one. In the power basis take $G=M I+J+J^{\mathsf T}$ with $M=2^n$ and $n\ge4$. A nonmonomial costs at least $2(M-2)>M$, so the signed coordinate axes form the shortest shell; adjacent axes pair to one. If a common squared scale $s$ embeds just these vectors into an integral unimodular lattice as shortest vectors, the adjacent pairing implies $s\in\mathbb Z_{>0}$. Minkowski's bound on the minimum of a unimodular lattice forces target dimension at least $sM\ge2^n$. This input itself admits the gap rounding above.

Affine dimension can grow even at an exactly tied minimum. In $(1-X)R$, the even-sum coefficient lattice, each $\pm e_i\pm e_j$ with $i\ne j$ has the minimum squared length two. Its power-basis orbit correlations include the independent directions $X^h+X^{-h}$ for $1\le h<n/2$. An arbitrarily narrow near-shell can thus have dimension at least $n/2-1$. If the ties have a gap above them, the gap-only result still applies.

The [finite exact replay](../code/experiments/near_profile_rounding.py) uses two tracks in degree four, an integral primitive Gram with a 2049-bit minimum, and a skew integral basis. The adjacent energy level differs from the minimum by one. The coarse query ties all 16 cluster vectors. Adding one feature recovers all eight true minimizers. Starting from a deliberately unfavorable tie, the adaptive version increases its observed dimension once and certifies the optimum after 74 separate rational LDL oracle calls; its coarse scale has 152 bits.
