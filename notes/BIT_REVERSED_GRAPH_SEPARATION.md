# A split graph family separated from every small-subfield comparison

Let \(n=2^t\ge4\), let \(p\equiv1\bmod 2n\) be prime and put \(R=\mathbb Z[X]/(X^n+1)\). Fix a primitive \(2n\)-th root \(\omega\) modulo \(p\). Write \(r_i=\omega^{2i+1}\) and let \(\operatorname{rev}_t(i)\) reverse the \(t\) binary digits of \(i\). For distinct \(A,B\in\mathbb F_p^\times\), define the unit multiplier \(h\in R/pR\) by interpolation:
\[
 M=\lfloor n/3\rfloor,\qquad
 h(r_i)=
 \begin{cases}
 A,&\operatorname{rev}_t(i)<M,\\
 B,&\operatorname{rev}_t(i)\ge M.
 \end{cases}
\]
Use the graph lattice \(\Gamma_h=\{(x,y)\in R^2:y=hx\bmod pR\}\) with squared length equal to the sum of the two coefficient squared lengths.

**Theorem.** Every cut in the tree that splits a coefficient residue class into its two children has at most \(p^2\) states. Deterministic exact SVP and arbitrary rational-target CVP therefore take \(p^{O(1)}\operatorname{poly}(\beta)\) bit operations on this family, where \(\beta\) is the written input length. For the standard subfield of degree \(d\mid n\), the *optimal* number of evaluation disagreements with a subfield multiplier is
\[
 s_d=\operatorname{dist}\bigl(M,(n/d)\mathbb Z\bigr).
\]
Every multiplier from any degree-\(d\) subfield has at least this many disagreements. For \(p\) polynomial in \(n\),
\[
 \min_{d\mid n}(d+s_d\log p)=\Theta(\sqrt{n\log p}).
\]
This separates the two algorithmic parameters. The older bound is \(2^{O(d)}H^{O(1)}\operatorname{poly}(\beta)\), with \(H=p^{s_d}\) after optimizing the comparator. It gives no quasipolynomial guarantee on the example. [Earlier graph proposition and cost](../manuscripts/dyadic-decoding/graphs.tex)

**Tree cuts.** Let \(b\mid n\). For the coordinate block \(j\bmod b\), all its words evaluate as \(r^j u(r^b)\). Put \(C_r=\{(v,h(r)v):v\in\mathbb F_p\}\), the permitted line at \(r\). Projecting a valid graph word to the block gives at \(s\) the value
\[
 u(s)=b^{-1}\sum_{r^b=s}r^{-j}c_r,\qquad c_r\in C_r.
\]
Consequently its possible values span \(\sum_{r^b=s}C_r\); the choices at distinct \(s\) are independent by CRT. Requiring the graph word to vanish outside the block instead permits exactly \(\bigcap_{r^b=s}C_r\). The quotient of the projection by these supported words is the product of the local quotients. A fibre of equal lines contributes dimension zero. A mixed fibre contributes dimension two.

Write \(d=n/b\). Each fibre of \(r\mapsto r^b\) fixes \(i\bmod d\). Under \(\operatorname{rev}_t\) this fixes the leading \(\log_2d\) bits, giving one aligned interval of \(b\) consecutive positions. At most one interval crosses \(M\). The largest quotient thus has at most \(p^2\) labels. At each node, test the pairs of child labels by linear algebra over \(\mathbb F_p\), retaining the least compatible sum of costs and a witness for each parent label. Replacing a representative by a word supported in its child preserves feasibility and the parent label. At the leaves minimize in each attainable residue pair by nearest-integer rounding. For SVP record whether a nonzero coefficient pair has occurred, including the least nonzero lift of a zero residue pair. The full graph condition is imposed at the root. This gives the stated time with \(O(n)\) nodes and at most \(p^4\) child-label pairs per node, in addition to \(p^{O(1)}\operatorname{poly}(\beta)\) leaf and linear algebra costs. Taking the least prime \(p\equiv1\bmod 2n\) gives a growing polynomial-\(p\) family by Linnik's theorem. The width is computable from the supplied chart. No promise about a cryptographic key distribution enters.

**Subfield lower bound.** In the split transform an element of any degree-\(d\) subfield reduces to a constant on each fibre of restriction to that subfield. All fibres have \(k=n/d\) positions. This holds for the reduction of its ring of integers, since \(p\) splits completely and is unramified. For a comparator \(g\) the total number of slots with \(g=A\) is a multiple of \(k\). Each discrepancy changes this count by at most one, giving the lower bound even for any partition into equal blocks of size \(k\). For the standard field \(\mathbb Q(X^{n/d})\) only one block can be mixed. Independent majority choices interpolate to a comparator, attaining the distance.

As \(d\bmod 3\) is either one or two, the residue of \(M\) modulo \(k\) is \(\lfloor k/3\rfloor\) or \(\lfloor2k/3\rfloor\). Thus \(\lfloor k/3\rfloor\le s_d\le\lceil k/3\rceil\). For all dyadic \(d\) this gives
\[
 d+s_d\log p\ \ge\ d+\frac{n\log p}{3d}-\log p
 \ \ge\ 2\sqrt{n\log p/3}-\log p.
\]
A dyadic \(d\) within a factor two of \(\sqrt{n\log p}\) gives the matching upper order in the stated polynomial-\(p\) regime.

The threshold fraction \(1/3\) is optimal for a single step across consecutive dyadic scales, up to rounding. For any real \(x\), at least one of \(\operatorname{dist}(x,\mathbb Z)\) and \(\operatorname{dist}(2x,\mathbb Z)\) is at most \(1/3\). Indeed if the first distance is \(u>1/3\), the second is \(1-2u<1/3\). Taking \(x=M/k\) compares the normalized disagreements at block sizes \(k\) and \(k/2\). The fractions \(1/3\) and \(2/3\) alternate and attain equality at both scales. The threshold above gives \(s_d/k=1/3+O(1/k)\) simultaneously.

**Changes of coordinates and ordering.** A different choice of primitive transform root permutes the fibres at every degree, so the width stays the same when the underlying \(h\) is held fixed. If a different multiplier is defined by applying the threshold in *ordinary* order \(i<M\), then at \(b=2\) the pairs \(i,i+n/2\) have exactly \(M\) mixed fibres and quotient dimension \(2M\). A step in an arbitrary transform ordering need not have small width.

For resistance also to independent signed rotations of the two coefficient tracks and their interchange, choose \(p\equiv1\bmod4n\) and \(A/B\notin\mu_{2n}(\mathbb F_p)\). These choices remain possible with \(p\) polynomial in \(n\). After these changes, up to common Galois reindexing, the slope has values \(u\,r^j h(r)^{\pm1}\) with fixed \(u\ne0\). On fibres over any one subfield the phases \(r^j\) take a common number \(v\) of distinct values, each equally often, because they are orbits under the same subgroup of the abelian Galois group. If \(v=1\), each comparator reduces to selecting one of the two original slope labels, or neither, on each fibre. The lower bound by the total number of \(A\)-labels still applies. If \(v\ge2\), the sets \(uA^{\pm1}\mu_{2n}\) and \(uB^{\pm1}\mu_{2n}\) are disjoint. Each constant comparator value matches at most \(k/v\) slots per fibre, so there are at least \(n/2\) disagreements. This covers these marked coordinate symmetries and leaves other graph decoding algorithms outside the comparison.

## A self-dual ideal far from every designated Jacobi half-set

Take \(n\ge8\) and an odd \(k\) within one of \(n/3\). In bit-reversal positions use the half-set
\[
 \mathcal S=[0,k)\ \cup\ [n/2,n-k).
\]
Let \(I\) be the product of the primes \((p,X-r_i)\) at these positions. Inversion of a root sends \(i\) to \(n-1-i\), which sends its bit-reversal position \(u\) to \(n-1-u\). This interchanges \(\mathcal S\) and its complement, so \(I\bar I=pR\). The normalized coefficient metric \(q_0/p\) on \(I\) is integral and unimodular. At each tree scale, only the two boundaries \(k,n-k\) can cut the interior of an aligned frequency cell, since \(n/2\) is already a cell boundary at every proper scale. A mixed fibre contributes dimension one for this rank-one code. At the single-cell scale there is only one contribution, hence all tree quotients have order at most \(p^2\).

Negating a root sends \(i\) to \(i+n/2\bmod n\). In the displayed order it exchanges the two elements of each adjacent pair. The odd boundaries \(k,n-k\) split exactly two such pairs. Since \(|\mathcal S|=n/2\), there are \(n/4-1\) full pairs and the same number of empty pairs. The designated Jacobi half-set chooses one position from each pair of opposite roots, a property preserved under every Galois automorphism. Any such half-set therefore differs from \(\mathcal S\) in at least \(n/2-2\) positions. A conjugate-pair switch replaces one chosen root by its inverse and changes two positions. At least \(n/4-1\) switches are required. [Jacobi baseline and permitted switches](HALF_RATE_CONJUGATE_SWITCHES.md)

For the top conductor involution \(\sigma(X)=-X\), the ideals \(I,\sigma(I)\) differ at the two split pairs. The reduced denominator of \(I/\sigma(I)\) thus has norm exactly \(p^2\). Suppose the lattice of \(I\) has a nontrivial ordinary orthogonal decomposition. Multiplication by \(X\) permutes its indecomposable summands in one cycle by rational irreducibility. The number of summands divides \(n\), since \(X^n=-1\) fixes each summand. It is therefore even. Alternating signs around the cycle gives an isometry \(T\) with \(TX=-XT\). It has the form \(T(x)=v\sigma(x)\) on \(K\), with \(v\bar v=1\) by nondegeneracy of the polarized trace form. Consequently \((v)=I/\sigma(I)\). Its nontrivial odd denominator and squared coefficient length one force \(p^2\ge(123/100)^n\). Thus for \(p^2<(123/100)^n\) this lattice is ordinarily indecomposable. This holds eventually on the polynomial-prime family. [Orthogonal summands](INDECOMPOSABLE_REDUCTION.md) · [Odd-denominator shell theorem](DENOMINATOR_SHELL_REFINEMENT.md)

## Comparison with the earlier measured linear cut width

List coefficient blocks by depth-first traversal of the residue-class tree. Any proper prefix is the disjoint union of at most \(\log_2 n\) complete tree blocks. For such a union \(U=\bigsqcup B_i\), projection of the full code to \(U\) followed by the block quotient maps has kernel containing only vectors already supported in \(U\): if the image vanishes in every block quotient, each restriction is a supported codeword, and their sum is supported in \(U\). It follows that the state count at the linear cut is at most the product of the block state counts. Splitting a final two-coordinate graph block into scalar coordinates costs at most one extra factor \(p\). Hence the older measured-width path decoder, using the tree bound, already gives \(\exp(O(\log n\log p))\) here. The tree recurrence gives polynomial dependence on \(p\) and \(n\). The growing lower bound above applies to the earlier subfield-comparison parameter, and no lower bound for the measured linear width is asserted. [Measured basis-trellis algorithm](../manuscripts/dyadic-decoding/basis-trellis.tex) · [Ideal basis version](../manuscripts/dyadic-decoding/block-profile.tex)
