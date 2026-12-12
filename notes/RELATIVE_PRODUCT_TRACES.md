# Pricing relative traces of a native product

One can price a specified tuple of relative traces of $h=uv$ without listing the compatible product values. On the complete balanced ternary native grid, the two reciprocal evaluations $(u,v)$ range bijectively over $k^2$. The same Fourier normals used for [a single prescribed product](TERNARY_PRODUCT_FIBERS.md) consequently give physical moments on the whole tuple fiber. The cost depends on the number of specified subfield coordinates and on the bit lengths of the fields.

## Character sum on the tuple fiber

Write $k_0=\mathbb F_q\subseteq k=\mathbb F_Q$, where $q=3^a$, $Q=q^d$, and $T=\operatorname{Tr}_{k/k_0}$. Use explicit field bases and inclusion. Write $\psi_0(x)=\exp(2\pi i\operatorname{Tr}_{k_0/\mathbb F_3}(x)/3)$ and $\psi=\psi_0\circ T$. Let $\beta_1,\ldots,\beta_l\in k$ be independent over $k_0$. For a requested $s\in k_0^l$, impose $T(\beta_iuv)=s_i$ for every $i$. Linear algebra first removes dependent rows or detects an inconsistent target.

For an additive Fourier normal $(A,B)\in k^2$ let $S_s(A,B)$ denote the sum of $\psi(Au+Bv)$ over these pairs. Put $w(t)=\sum_i t_i\beta_i$. Orthogonality gives

$$
 q^l S_s(A,B)
 =Q^2{\bf1}_{A=B=0}
 +Q\sum_{0\ne t\in k_0^l}
       \psi_0\!\left(-t\cdot s-T\!\left(\frac{AB}{w(t)}\right)\right).
$$

Indeed, multiplying the tuple indicator by $q^l$ gives the sum of the characters indexed by $t$. At $t=0$, the sums over $u,v$ are independent. At nonzero $t$, independence of the $\beta_i$ gives $w(t)\ne0$. Summing over $v$ forces $u=-B/w(t)$ and gives a factor $Q$. This proves the formula, including the cases in which $A$ or $B$ vanishes. For no constraints, only the $t=0$ term remains.

For $l=1$, put $b=T(AB/\beta_1)$. When $b,s_1$ are both nonzero the remaining sum is the ordinary Kloosterman sum $\operatorname{Kl}_{q}(b s_1)$, by an invertible scalar change of $t$. If exactly one vanishes it is $-1$, and if both vanish it is $q-1$. The point count for this case can therefore take place in the smaller field.

The tuple with $s=0$ includes $uv=0$. If the desired price excludes this product, subtract $Q({\bf1}_{A=0}+{\bf1}_{B=0})-1$ from $S_0(A,B)$. This is the sum over the two coordinate axes, with their common origin counted once.

## One hypersurface over the smaller field

Write $M_z$ for the $d$-dimensional multiplication matrix of $z\in k$ over $k_0$. Form

$$
 N(t)=\det M_{w(t)},\qquad
 C(t)=\operatorname{tr}\big(M_{AB}\operatorname{adj}M_{w(t)}\big).
$$

Here $\operatorname{tr}$ is the ordinary matrix trace. At $t\ne0$, $C(t)/N(t)=T(AB/w(t))$. The degrees of $N,C$ are at most $d,d-1$, respectively. Both can be constructed by a division-free polynomial determinant, with $C(t)$ obtained as the coefficient of $Z$ in $\det(M_{w(t)}+Z M_{AB})$. The dense coefficient arrays have at most $\binom{d+l+1}{l+1}$ entries.

Count the $k_0$-points of the single affine hypersurface in $(t,y)$

$$
 N(t)(y^3-y+t\cdot s)+C(t)=0 .
$$

Subtract $q$ from this count if $C(0)=0$, removing the spurious points at $t=0$. When $C(0)$ is nonzero the hypersurface has no points at $t=0$. Denote the result by $P$. For each remaining $t$, the map $y\mapsto y^3-y$ has three preimages of a value precisely when its absolute trace is zero. The phase $-t\cdot s-C(t)/N(t)$ is odd in $t$, so the two nonzero absolute trace values occur equally often. Consequently the sum of its characters is exactly $(P-(q^l-1))/2$. Substitution in the first formula recovers the integer price without iterating over $q^l$ characters or $Q$ product labels.

For a degree-$D$ hypersurface in $m$ variables over $\mathbb F_{3^a}$, the one-field point count uses at most $2^m$ torus strata. Taking extension index one in Proposition 36 gives a soft bit bound

$$
 O\!\left(2^m a^{3m+7}m^{3m+5}\max(1,D)^{3m}3^{2m+4}\right)
$$

up to logarithmic factors. Identically zero and constant strata are counted directly. The present equation has $m=l+1$, $D\le d+3$. This gives quasipolynomial total cost for a polylogarithmic $l$, polynomial written field data, and a quasipolynomial list of Fourier normals. It only requires the number of points over $k_0$. [Lauder and Wan, Proposition 36 and §6.4](https://people.maths.ox.ac.uk/lauder/papers/LWZetaOct26MSRI.pdf)

For equations over several subfields, expand every equation over a common subfield. Pairing each original equation with a trace-dual basis over the common field gives scalar equations of the displayed type by trace transitivity. The effective number $l$ is the rank *after* this expansion. A collection of individually short tuples may have large effective rank.

## Exact checks

For $k/k_0=\mathbb F_{81}/\mathbb F_9$, the replay uses $\beta=(1)$ and $\beta=(1,\eta)$, where $\eta$ has order 16. It checks all $9+81$ possible target tuples and three types of Fourier normal, including a normal on one axis and the zero normal. On every one of the 270 tests, counting the cleared hypersurface and removing its $t=0$ points agrees with the direct character sum on all pairs in $k^2$. The parent replay independently verifies the native basis change and the physical moments on the degree-eight grid. Run it with the optional large flag to include the complete degree-64 named-product table. [Native and relative-trace replay](../code/experiments/native_kloosterman_moments.py)

Choosing a target tuple that retains a shortest vector and yields sufficient physical information remains a separate requirement for an unrestricted solver.
