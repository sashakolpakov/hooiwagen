# Choosing independent rows after a shortest-vector comparison

Let $R=\mathbb Z[X]/(X^n+1)$ for dyadic $n$, let $K$ be its fraction field, and let $L\subset R^r$ be a full additive sublattice given by integer generators. In particular, $L$ can be a nonfree $R$-module or carry several coupled congruences. Write $|z|^2$ for the sum of squares of the integer coefficients of $z\in R$.

Suppose the original metric has a supplied, checkable decomposition
$$
              q(x)=\sum_{j=1}^t w_j |A_j x|^2,
              \qquad w_j\in\mathbb Q_{>0},\quad A_j\in R^{1\times r}.
$$
Expanding the rows on a power basis verifies the full Gram identity. Rows may have different weights, arbitrary shifts and coefficients of either sign. Positive definiteness implies that they span $K^r$. Charge construction of the presentation. The coefficient reduction always gives one using coordinate rows on a full submodule. Enforcing its congruences can be expensive. [Coefficient reduction](COEFFICIENT_REDUCTION.md)

## The comparison that supplies the next row

For each proper span $V$ of a subset of the rows, construct a nonzero $z_V\in L$ annihilated by the rows in $V$. There are at most $\sum_{h<r}\binom{t}{h}$ spans. Independent row subsets suffice even if a span occurs several times.

Retain the $z_V$ as feasible candidates. Start with no constraints. At a node the known equations are $A_i x=y_i$ on an independent set spanning $V$. For every $A_j\notin V$, branch on each $y\in R$ with
$$
                      |y|^2<|A_jz_V|^2 .
$$
Append $A_jx=y$. At rank $r$ solve the linear system over $K$ and check the result for membership in $L$, nonzeroness and original energy. Return the least energy among the comparison vectors and the verified leaves.

**This returns an actual shortest vector.** If a shortest vector $x$ already has the energy of a comparison vector, a witness is in hand. Otherwise $q(x)<q(z_V)$ at every span. The positive weighted sum forces $|A_jx|^2<|A_jz_V|^2$ on at least one row. On $V$ the right side is zero, so this row is new. One branch keeps its exact value. Repeating reaches $x$ in at most $r$ comparisons. The earlier equations constrain $x$. The comparison vector only has to lie in their homogeneous kernel, so all nodes with the same independent row set can reuse it.

Write $\mathcal B_n(u)=\{a\in R:|a|^2\le u\}$. Let $N_*$ be the largest $|\mathcal B_n(|A_jz_V|^2-1)|$ that occurs, taking zero for empty balls. Given the comparison vectors, the cost is $(1+t(1+N_*))^{O(r)}\operatorname{poly}(S)$, where $S$ includes their encoded lengths. Traverse each integer ball by coefficient prefixes. Every prefix within the cap extends by zeros, so polynomial work per output suffices. Field solves and membership tests use exact rational linear algebra.

On a rank-two example over the degree-four ring with the constraint $a+b\in 2R$, the search improved the squared energy from 32 to 24 and then 16. An independent exhaustive check found eight minimizers, all of squared energy 16. The search examined 54,128 row outputs and rejected 4,784 full-rank solutions at the original membership test. The replay also includes an additive lattice that is unstable under the root action. [Exact replay](../code/experiments/row_comparison_search.py)

## Constructing the comparison vectors with all congruences retained

Let $H=\max(1,\max_j\sum_i\|A_{ji}\|_1)$, using coefficient $\ell_1$ norm. Given $h<r$ independent rows, select $h$ pivot columns and one other column. Their signed $h$-row minors give a nonzero kernel vector $v_V\in R^r$, with all other entries zero. At $h=0$ use a coordinate vector. Each minor has coefficient $\ell_1$ norm at most $H^h$, by the determinant expansion and the product of row sums. Thus $\|A_jv_V\|_1\le H^{h+1}\le H^r$. Any other integral kernel direction with a better verified bound can be used.

Compute $T_V=\{u\in R:uv_V\in L\}$ and $M_V=[R:T_V]$ by integer linear algebra on multiplication by $v_V$ followed by reduction modulo $L$. In particular $M_V\le[R^r:L]$. This also works when $L$ is only additive. A nonzero $u\in T_V$ gives $z_V=uv_V$. Negacyclic convolution gives $|A_jz_V|^2\le H^{2r}|u|^2$.

**Small scalar multiples.** Suppose each $T_V$ used contains a nonzero vector of squared coefficient length at most $s$. Enumerate integer balls in increasing squared radius and test their elements in the computed kernel. Since $\sum |a_i|\le |a|^2$ for integer coefficients, every vector in $\mathcal B_n(b)$ is a sum of at most $\lfloor b\rfloor$ signed unit steps. Padding by zeros gives $|\mathcal B_n(b)|\le(2n+1)^{\lfloor b\rfloor}$. Including construction, the cost is
$$
              (1+t)^{O(r)}(2n+1)^{O(r H^{2r}s)}\operatorname{poly}(S).
$$
Here $S$ is the supplied instance length. At fixed $r,H$ and polynomially many rows in $n$, $s=O(\log^*n)$ gives $n^{O_r(\log^*n)}\operatorname{poly}(S)$, allowing arbitrary input weights and exponentially large subgroup indices. One sufficient condition is $\xi R^r\subseteq L$ with nonzero $|\xi|^2\le s$. The algorithm can use different scalars for different kernels and needs no supplied $s$.

**Finite image size.** A separate bound is polynomial in the largest numerical $M_V$ at fixed $r,H$. Take the least positive integer $a$ with $|\mathcal B_n(a)|>M_V$. Two distinct elements have the same image modulo $T_V$, and their difference is an eligible multiplier of squared length at most $4a$. Find it by sorting the images. Increasing the radius with enumeration capped at $M_V+1$ finds $a$ in polynomial cost in $n,M_V$ because the multiples of $1$ alone give $a\le(M_V+1)^2$.

For integers $a\ge1,c\ge1$, every vector in $\mathcal B_n(ca)$ is a sum of at most $10c+2$ vectors in $\mathcal B_n(a)$. Split coordinates of magnitude larger than $b=\lfloor\sqrt a\rfloor$ into single-coordinate chunks of magnitude at most $b$. They use at most $2\sum x_i^2/b^2\le8c$ chunks. Pack the remaining coordinates in order into groups of energy at most $a$, starting a group when the next coordinate would overflow. Two adjacent groups together have energy greater than $a$, so at most $2c+1$ groups suffice. Padding with zero bounds the cardinalities of the balls. If $a\ge2$, use $a\le2(a-1)$ and $|\mathcal B_n(a-1)|\le M_V$. At $a=1$ the ball has $2n+1$ points. Applying the bound again at squared radius $4H^{2r}a$ gives total cost
$$
        \bigl((1+t)(2n+1+\max_V M_V)\bigr)^{O(r H^{2r})}
                    \operatorname{poly}(S).
$$
This permits quasipolynomial index at bounded row size, with the dense metric left intact.

## A single root class for a free graph metric

For $L=R^r$, suppose every row is a coordinate or $x_i-\rho x_j$, $\rho\in\{\pm X^k\}$. Every nonzero tuple has a replacement $y$ with coordinates in $\{0\}\cup\{\pm X^k\}$ that costs no more on **each row**. Pick a nonzero class of coordinates of the form $x_i=\rho_i f$ for a common $f$, where equality up to a signed rotation defines the class. Set $y_i=\rho_i$ there and zero elsewhere. A row crossing the class used to have a nonzero integral output and now costs one. Inside the class, two signed roots at different slots differ by an element of even coefficient sum. Multiplying by $f$ preserves this parity and gives a nonzero output, so the old cost is at least two, the new cost. Opposite signs in the same slot give old cost $4|f|^2$ and new cost four. Equal roots give cost zero. Coordinate rows satisfy the comparison directly. Thus $(1+2n)^r$ tuples suffice. A free Gram matrix with nonnegative diagonal slack after subtracting the absolute off-diagonal row sum admits this decomposition in signed-rotation coordinates, by grouping signed edge squares and remaining unary terms over root orbits.

For a coupled $L$ the replacement can violate the congruences. The independent-row algorithm retains them. In the graph case each $v_V$ can have only signed roots and zeros. The homogeneous row equations pin vertices to zero or identify two coordinates up to a root. A component with inconsistent cycle products must vanish. Since $V$ is proper, some unpinned consistent component remains, and a root assignment on it gives $v_V$. Then $\|A_jv_V\|_1\le2$ for every row, so $H^{2r}$ can be replaced by four in both construction bounds.

## A dense optimizer with an exponential index

For dyadic $n\ge4$ put $L=(2-X)R$, $h=1+X+X^2$ and $q(f)=16n|hf|^2+|f|^2$. The index is $2^n+1$. A comparison vector at the only proper row span is $2-X$, of squared length five in the identity row and seven in the $h$ row. Thus only row outputs of squared length at most six are needed, at every degree.

Let $s$ be the inverse of $3$ modulo $2n$, chosen in $[1,2n-1]$. Then $h^{-1}=\sum_{j<s}X^{3j}$, since $(1-X^3)h^{-1}=1-X$. If $s>n$ use the negative complementary sum through $2n-1$. This represents $h^{-1}$ using $b=\min(s,2n-s)=(2n\pm1)/3$ nonzero coefficients, all of magnitude one. The vector $f_*=h^{-1}(2-X)$ retains at least these $b$ nonzero slots, and $|f_*|^2\le9b<16n$.

Multiplication by $h$ permutes $L$. For $z\ne0$,
$$
       |(2-X)z|^2=|z|^2+2|(1-X)z|^2\ge |z|^2+4 .
$$
The second output is nonzero and has even coefficient sum. Hence five is the least coefficient energy in $L$, with equality precisely on the signed shifts of $2-X$. The weight $16n$ makes every $f$ with $|hf|^2\ge6$ more expensive than $f_*$. The optimum is $80n+|f_*|^2$, attained only by signed rotations of $f_*$. Searching the smaller row outputs recovers an optimizer with linear coefficient support. [Exact row-search replay](../code/experiments/row_comparison_search.py)

On the native ideal $P=\{f:f(\omega)=0\bmod p\}$ with the identity row, the only kernel at the root allows any nonzero comparison vector in $P$. On a dense native prime family all such vectors have squared coefficient length greater than $n/64$. The resulting row ball has exponentially many words. The comparison guarantees a new independent row at every strict improvement. Obtaining sufficiently short row outputs on the unrestricted input remains open. [Native prime bound](RAMIFIED_BLOCK_TRANSFER.md)

In rank one a separate recognition algorithm can construct the comparisons from the Gram matrix and root action. [Hidden sparse-row metrics](HIDDEN_DIAGONAL_DOMINANCE.md)
