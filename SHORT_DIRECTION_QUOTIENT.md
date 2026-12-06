# Exact shortest vectors using a chart on the quotient by short directions

Let $L$ have rational positive definite Gram matrix $G$ in an integer basis, and write $q(x)=x^tGx$ and $\mu=\min_{0\ne x\in L}q(x)$. Take a primitive sublattice $A$ of rank $k$ with supplied basis $a_1,\ldots,a_k$ satisfying $q(a_j)\le C\mu$. Write $\pi$ for orthogonal projection away from $\operatorname{span}_{\mathbb R} A$ and $\bar q$ for the induced squared norm. Primitivity gives $\ker(\pi|_L)=A$. Suppose a supplied lattice $E'\supseteq\pi L$ has finite index $M=[E':\pi L]$, with a rational form $Q\ge\bar q$ and one of the following exact presentations.

- An obtuse superbase for $(E',Q)$, with $s$ its number of vertices.
- A totally unimodular integer kernel with $s$ coordinates and positive rational diagonal weights, isometric to $(E',Q)$.

The coordinate maps, basis checks and index computations are included in the input cost. The two presentations give deterministic enumeration of a $Q$-ball in time polynomial in its cardinality and the input bit length $S$. Both satisfy $N_Q(4T)\le[(2+s)N_Q(T)]^{O(1)}$, where $N_Q(T)$ counts all points of $E'$ through squared energy $T$. [Graph counting and listing](MIDPOINT_FACET_SEARCH.md#polynomial-growth-from-binary-code-shortening) · [TU counting and listing](REGULAR_LATTICE_SEARCH.md)

**Single-minimum coverage.** Allow a supplied finite family of these charts, each with its own $A_i,k_i,C_i,M_i,s_i$. For a known $c\ge1$, suppose some global minimum $f$ satisfies $Q_i(\pi_i f)\le c\mu$ in at least one chart. Then the search below returns a shortest vector of $L$. With
$$
       H_i=M_i\left\lceil4\sqrt{k_i C_i}\right\rceil^{k_i},
$$
taking the power factor to be one when $k_i=0$, the total cost is bounded by
$$
 \operatorname{poly}(S)\,[1+\log(2c\max_i H_i^2)]
 \sum_i 2^{O(k_i\log(k_i+2))}
       [(2+s_i)H_i]^{(1+c)^{O(1)}}.                                      \tag{1}
$$
For fixed $c,k_i$ this is polynomial in the indices, the basis-length ratios $C_i$, the chart sizes and the number of charts. Equality $Q=\bar q$ is a checkable single-chart case with $c=1$, since orthogonal projection decreases the squared norm of every original point. The algorithm can run using the actual short basis without knowing $C$ or $\mu$. Any certified lower bound for $\mu$ gives an input-known upper bound for $C$.

## Counting the small projected ball

Fix a chart and a coset of $\pi L$ in $E'$ with representative $u_0$. For each $u$ of that coset choose an original lift of $u-u_0$. Its component in $\operatorname{span}_{\mathbb R} A$ gives a point modulo $A$. For $k>0$ put $m=\lceil4\sqrt{kC}\rceil$. Write that component in the basis $a_j$, and round each coefficient independently to an adjacent multiple of $1/m$ with matching expectation. Cross terms of the rounding error have zero mean, so
$$
       \mathbb E\|\mathrm{error}\|_G^2
        \le \frac{1}{4m^2}\sum_j q(a_j)\le\mu/64 .
$$
Assign $u$ any grid class it reaches modulo $A$ with error at most $\sqrt\mu/8$. Such a class exists, and there are $m^k$ choices. This random rounding proves a deterministic count.

If distinct $u,v$ of $Q$-energy at most $\mu/16$ share a class and a coset, subtract their chosen lifts and adjust by $A$. The resulting nonzero $L$-word has orthogonal components of lengths at most $\sqrt\mu/2$ and $\sqrt\mu/4$, respectively. Its energy is at most $5\mu/16$, contradicting minimality. Thus $N_Q(\mu/16)\le H$. When $k=0$ the component in $A$ vanishes and the same argument uses one class. For a positive-rank quotient, let $\lambda=\min_{0\ne u\in E'}Q(u)$. The $H+1$ multiples $0,u,\ldots,Hu$ of a minimizing $u$ also give $\mu<16 H^2\lambda$.

## Exact lifting and stopping

In coordinates let $D$ have the $a_j$ as columns. The rational projection for $k>0$ is
$$
        \pi=I-D(D^tGD)^{-1}D^tG .
$$
Smith or Hermite normal form after clearing denominators tests $u\in\pi L$ and supplies one integral lift $x_u$. The full fiber is $x_u+D\mathbb Z^k$. For $u\ne0$, minimize the original positive quadratic $q(x_u+Dz)$ over $z\in\mathbb Z^k$. For $u=0$ use an exact shortest nonzero word of $A$, or skip the fiber when $k=0$. One can enforce nonzero in $A$ by trying the $2k$ constraints $z_j\ge1$ or $z_j\le-1$ separately. A zero-dimensional quotient has $A=L$ and its fiber search solves the input directly.

Each fiber costs $2^{O(k\log(k+2))}\operatorname{poly}(S)$ by bounded convex quadratic integer minimization. For $u\ne0$ one may bound the search by the value at $z=0$. For the zero fiber a signed basis candidate bounds each corresponding branch. Inverse-Gram coordinate bounds on these ellipsoids have polynomial encoding length. The listed $u$ likewise have polynomial coordinate bit length from their chart Gram inverse and budget. Clearing denominators gives exact integer comparisons. [Hildebrand and Köppe, bounded quasiconvex integer minimization](https://arxiv.org/abs/1006.4661)

For each positive-rank quotient compute $\lambda_i$ by minimum cut or the signed-coordinate TU program. Start the common original budget $B$ at the least of all $\lambda_i/c$ and all nonempty $\mu(A_i)$. Coverage ensures $B\le\mu$, including when the covered minimum projects to zero. At each stage list $Q_i(u)\le cB$ in every chart and perform the fiber tests. Double $B$ until a verified nonzero original word has energy at most $B$. Complete the successful stage and return the least original energy found. The covered minimum is present as soon as $B\ge\mu$, so the final budget is less than $2\mu$. The preceding bound on $\mu/\lambda_i$ gives the stage factor in (1).

Each chart lists points only through $Q$-energy $2c\mu$. From the counted ball at $\mu/16$, at most $\lceil\log_4(32c)\rceil$ applications of the factor-four estimate pay for this larger ball. The resulting exponent is $(1+c)^{O(1)}$ as in (1). In a graph chart the direct energy-ratio bound gives $O(c)$. The fiber optimization retains the exact integral constraints at every listed projection, regardless of the distance from its orthogonal lift to the nearest original word.

For example, in $L=\mathbb Z^3$ with
$$
 q(x,y,z)=9\bigl(x+(y+z)/2\bigr)^2+y^2+z^2,
$$
take $A=\mathbb Z(1,0,0)$. The quotient norm $y^2+z^2$ has a two-edge star chart of index one. Its four unit vectors have least lift energy $13/4$. The projection $(1,1)$ has energy two and lifts at $x=-1$ to energy two. This is the original minimum, since the zero fiber has minimum nine and each remaining nonzero projection has energy at least two.

The distinction between covering one minimum and covering a complete shell persists under this projection. In each fiber the original words through $b=1.99\mu$ are separated by $\sqrt\mu$ in an affine space of dimension $k$. There are at most $(1+2\sqrt{1.99})^k$ by disjoint-ball packing. If a family covers every word in this shell with $Q_i(\pi_i x)\le c b$, their number is therefore at most
$$
        \sum_i (1+2\sqrt{1.99})^{k_i}
                 [(2+s_i)H_i]^{(1+c)^{O(1)}} .
$$
On the dense native prime family the shell contains exponentially many words in the field degree. In particular, quasipolynomially many charts with quasipolynomial total bound (1) cannot cover this shell on polynomial-height inputs. The theorem only needs a chart covering a single original minimum. [Native shell count](RELEVANT_AGREEMENT_CLOSURE.md#exponentially-many-relevant-vectors-below-twice-the-native-minimum)
