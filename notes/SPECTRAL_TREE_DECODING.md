# Exact lattice decoding from the order of the Fourier checks

Let \(n\) be a power of two, \(p\equiv1\bmod 2n\) a prime and \(R=\mathbb Z[X]/(X^n+1)\). At each root \(r^n=-1\) in \(\mathbb F_p\), choose a subspace \(C_r\subseteq\mathbb F_p^k\). The lattice consists of the \(k\) integer polynomials \(x\in R^k\) with \(x(r)\in C_r\) at every root. Squared length is the sum of squares of all \(kn\) coefficients. A closest-vector target can be any rational point in these coordinates.

For every power of two \(b\mid n\), group the roots by \(s=r^b\). Write
\[
 w_b=\sum_{s^{n/b}=-1}
 \left(\dim\sum_{r^b=s} C_r-\dim\bigcap_{r^b=s} C_r\right),
 \qquad w=\max_{b\mid n}w_b .
\]

**Theorem.** From the frequency subspaces, deterministic exact shortest-vector search and exact closest-vector search take \(2^{O(k)}p^{2w}\operatorname{poly}(S)\) bit operations, where \(S\) includes the input and target. Both return a vector attaining the optimum. At fixed rank and polynomial \(p\), bounded \(w\) gives polynomial time and \(w=O(\log n)\) gives \(n^{O(\log n)}\) time. The width can be computed before solving. The bound also applies to a lattice given by its integer basis in coefficient coordinates, using integer linear algebra to obtain the state groups.

In a scalar check code each \(C_r\) is either zero or the whole line. A group contributes one precisely when it contains both a checked and an unchecked frequency. In the NTRU graph \(y=h x\bmod pR\), the constituent at \(r\) is the line through \((1,h(r))\). A group contributes two precisely when two slopes in it differ. This is the public lattice form used in Falcon. The guarantees here concern multipliers meeting the stated width condition. [Falcon specification, §3](https://falcon-sign.info/falcon.pdf)

## Why this is the exact state space

Put \(d=n/b\). A coefficient block consists of all \(k\) entries at positions \(j\bmod b\). Write \(x(X)=\sum_{j=0}^{b-1}X^j x_j(X^b)\), with each \(x_j\) of degree below \(d\). Fourier inversion modulo \(p\) on the \(b\) lifts of \(s\) gives
\[
 x_j(s)=b^{-1}\sum_{r^b=s}r^{-j}x(r).
\]
Distinct Fourier constituents can be chosen independently. Hence the projection onto this block has value space \(\sum_{r^b=s} C_r\) at \(s\). A codeword supported just on the block has evaluations \(r^j x_j(s)\), so its value space at \(s\) is \(\bigcap_{r^b=s}C_r\). Different \(s\) are independent in both statements. Passing to integer lifts preserves the projection and shortening quotients since the lattice contains \(p\mathbb Z^{kn}\). The quotient of possible block restrictions by the restrictions possible with zero exterior has order \(p^{w_b}\).

Form a parity-check map \(H\) over \(\mathbb F_p\) with kernel the code. The same quotient at a block \(B\) is the syndrome space \(\operatorname{im}H_B\cap\operatorname{im}H_{B^c}\). For each syndrome store a least-cost partial vector. Split \(j\bmod b\) into \(j\bmod 2b\) and \(j+b\bmod 2b\). Add the child syndromes and costs, retain sums in the parent state space, and minimize there. Every extendable partial vector appears by restriction, and every retained sum can be completed. At the root the sole state is zero. A separate flag records whether a nonzero entry has occurred for SVP.

At a leaf solve a closest-vector problem in a translate of a full lattice of dimension \(k\). For zero-target SVP also compute a shortest nonzero vector in the zero-syndrome leaf. The single-exponential exact algorithms suffice. There are fewer than \(2n\) nodes and at most \(p^{2w}\) pairs at any join. All finite groups, membership tests and leaf bases have polynomial bit length. For the basis version, the projection and supported sublattices follow by kernels and Hermite form, and their quotients by Smith form. [Repository coefficient-tree recurrence](COEFFICIENT_TREE.md) · [Micciancio and Voulgaris, exact SVP and CVP](https://cseweb.ucsd.edu/~daniele/papers/Voronoi.pdf)

Tree decoding and its projection/shortening states are classical. For scalar cyclic codes Krishnan, Puranik, Kumar, Tamo and Barg give the two frequency formulas explicitly. The negacyclic convention amounts to a diagonal coordinate twist over the finite field. Two distinct slopes \(A,B\) can also be separated over the finite field by the coordinate map \((x,y)\mapsto(y-Ax,y-Bx)\). This preserves the state dimensions. The decoder uses the original integer coefficient costs at the leaves. The result here evaluates the repository tree algorithm's parameter for arbitrary constituent subspaces. At cuts between complete coefficient sites, the earlier bit-reversed path algorithm alone already gives width at most \(p^{w\lceil\log_2 n\rceil}\), since any proper prefix is a disjoint union of at most \(\log_2 n\) tree blocks and their states determine its completion class. A scalar cut within a site adds a factor at most \(p^k\). Using the tree removes the extra logarithm in the exponent. [Scalar formulas, Lemmas II.1–II.2 and §IV](https://arxiv.org/pdf/1702.03786#page=3) · [Kashyap, minimal tree realizations](https://arxiv.org/abs/0711.1383) · [Repository basis trellis](manuscript/src/dyadic-decoding/basis-trellis.tex)

### Binary column matroids for scalar split checks

At a single prime, the column matroid of the scalar evaluation check is binary-representable precisely when its mixed groups all lie on one path in the tree. To see this, consider a node of \(m\) roots of \(X^m=\rho\), of check rank \(s\). Cyclic column shift preserves its circuits, since the wrap scales a column by \(\rho\). In a binary representation the circuits determine the cycle space, which is therefore the cyclic ideal \(((X+1)^s)\) in \(\mathbb F_2[X]/(X^m-1)\). For \(0<s\le m/2\), columns \(j,j+m/2\) are parallel. Their ratio in the actual check is \(u^{m/2}\) at each selected root \(u\), so all selected roots lie in one child. For \(m/2<s<m\), apply the same argument to the dual check on the inverses of the omitted roots, by Fourier orthogonality. Conversely confinement to a child doubles its columns in parallel, and confinement of the complement gives series doubling. Starting from the empty and full checks proves the criterion and gives a graphic and cographic matroid. There are \(n/2^{v_2(s)}\) such masks at rank \(0<s<n\), by complementing and choosing a child recursively. The resulting modular column gains can be large. For certain primes an independent ideal certificate gives exact shortest shells and fixed-relative affine balls for all \(2^n\) masks. [Repeated-root cyclic codes](https://doi.org/10.1109/18.75250) · [All-mask ideal certificate](research-audits/dyadic-single-row/STOPPING_THE_SCALAR_SEARCH_ON_AN_INVERSE_SPLIT_PRIME.md#all-masks-above-one-prepared-prime)

## Changes of slope in Fourier order

Fix a root \(\omega\) of order \(2n\). Label \(\omega^{2u+1}\) by the integer \(t\) obtained by reversing the \(\log_2 n\) binary digits of \(u\), including leading zeros. The groups with a common \(r^b\) are the aligned intervals of length \(b\) in this order. Each change between adjacent frequency subspaces can therefore cause at most one mixed group at any level. With \(h\) changes one has \(w\le kh\), irrespective of the interval lengths.

For example take two distinct NTRU slopes and change from one to the other at \(a=\lfloor n/3\rfloor\). Then \(w=2\) for \(n\ge4\), giving deterministic polynomial time for every rational target when \(p\) is polynomial in \(n\). A three-slope version uses three distinct values on \([0,a),[a,2a),[2a,n)\), with \(w\le4\). A single invertible linear change on the two tracks preserves the three distinct lines.

Compare the earlier algorithm that uses one multiplier from the degree-\(d\) dyadic subfield and pays for every differing frequency. Put \(e=n/d\). The lower-field multiplier is constant on aligned \(e\)-intervals. In the two-slope example the best such approximation makes exactly \(\operatorname{dist}(a,e\mathbb Z)\ge e/3-1\) errors for \(e\ge2\). Only the interval containing the threshold matters, and its majority choice attains the distance formula. Since \(d\) is a power of two, \(d/3\) has fractional part \(1/3\) or \(2/3\), giving the inequality. The charged image has order \(p^{\operatorname{dist}(a,e\mathbb Z)}\). Thus every \(d=O(\log^2 n)\) in that comparison incurs a superquasipolynomial charge. This compares the certified parameters of the two procedures. [Earlier graph decoder](CYCLOTOMIC_IDEAL_DECODING.md#an-ntru-graph-specialization) · [Comparison with all subfields](BIT_REVERSED_GRAPH_SEPARATION.md)

## An indecomposable self-dual code

For large \(n\) choose an odd \(a\) within one of \(n/3\). Impose scalar checks at the labels
\[
                     [0,a)\ \cup\ [n/2,n-a).
\]
Inversion sends \(t\) to \(n-1-t\). Thus exactly one root from each reciprocal pair is checked, and the code is Euclidean self-dual by Fourier inversion. At most two groups are mixed at each level because the cut at \(n/2\) is aligned from the second level onward. The lattice has covolume \(p^{n/2}\), while the tree uses at most \(p^2\) states per block.

The top involution \(\sigma(X)=-X\) toggles the last bit of \(t\). Exactly two such pairs of labels are mixed, at \(a\) and \(n-a\). In the consecutive Jacobi half-set and all its Galois reindexings, every such pair is mixed. On each of the other \(n/2-2\) pairs the descriptions must disagree at least once. Thus at least \(n/4-1\) reciprocal-pair switches separate this example from each of those Jacobi half-sets.

The ordinary Euclidean lattice is indecomposable when \(p^2<1.23^n\). If it decomposed, multiplication by \(X\) would act transitively on the canonical orthogonal indecomposable components, since its rational action is irreducible. Their number would be a power of two greater than one. Alternating signs around the orbit would then give an integral isometry anticommuting with \(X\). On the coefficient ideal \(I\) this map has the form \(v\mapsto z\,\sigma(v)\), and preservation of the trace metric forces \(z\bar z=1\) by nondegeneracy of the trace pairing. In particular \((z)=I/\sigma I\). This quotient differs from the unit ideal and has denominator of norm \(p^2\) by the two mixed pairs. The odd-denominator shell theorem forces \(z\) to be a root of unity, a contradiction. [Orthogonal component argument](INDECOMPOSABLE_REDUCTION.md) · [Odd-denominator bound](DENOMINATOR_SHELL_REFINEMENT.md)

## Recognition from a Gram matrix

For scalar codes, suppose the input gives the Gram matrix and multiplication by \(X\) in an arbitrary integral basis. Suppose some coefficient description uses at most \(h\) mixed groups at every level. Record the two children of each mixed group using the alphabet checked, unchecked and mixed. A uniform group requires no descendants. There are at most \(h\log_2 n\) mixed internal groups. Thus there are \(n^{O(1+h)}\) candidate descriptions. Depth-first enumeration prunes on exceeding the count at any level or proposing a mixed leaf.

For each candidate form the integral coefficient ideal from the checks. Compare the input with this ideal in its coefficient metric. Rank-one comparison takes deterministic polynomial bit time. Explicitly the marked modules can be written as ideals \(I,J\) with positive Hermitian coefficients \(\alpha,\beta\). An isometry is multiplication by a generator \(z\) of \(J/I\) with \(z\bar z=\alpha/\beta\). Check the necessary ideal equality first, then apply the prescribed-generator algorithm. Transport the target along the isometry and a minimizing vector back through its inverse. A permitted rational scale is determined by the positive \(n\)-th root of the ratio of Gram determinants and can be checked exactly. For polynomial \(p\) one may also try every prime under the promised numerical bound and the possible primitive roots. Consequently hidden scalar codes admit **deterministic classical polynomial time** for fixed \(h\), and \(n^{O(\log n)}\operatorname{poly}(S)\) for \(h=O(\log n)\). This includes the indecomposable family above. [Rank-one model](TRACE_BOUND_EXACT_SVP.md) · [Lenstra and Silverberg, Theorem 1.3](https://arxiv.org/abs/1706.07373)

For fixed module rank and a fixed number of possible constituent subspaces, guess their bases over \(\mathbb F_p\) in \(p^{O_k(1)}\) trials, with the palette size fixed in the constant. Use that finite alphabet in the same tree enumeration. On each candidate apply the fixed-rank quantum marked-isometry algorithm and check any returned matrix for integrality, intertwining, isometry and determinant \(\pm1\). On a promised input, success on one correct candidate suffices. For \(p\le n^L\) and \(h=O(\log n)\) mixed groups per level this gives bounded-error quantum \(n^{O(\log n)}\operatorname{poly}(S)\) exact CVP and SVP. It includes the case of two unknown graph slopes. For arbitrary public slopes the directly computed width formula always applies. [Marked module isometry, Theorem 31.5](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/PaperDefs/P01/PartFive.lean#L338)

## Exact checks

At \(n=8,p=17\), the replay solves SVP, a nonzero rational-target CVP and a midpoint CVP on the two-slope graph and the self-dual ideal. Direct rational ellipsoid enumeration in an independently built integer basis agrees on all six optima and their multiplicities.

| Lattice | Squared minimum (count) | Rational-target squared distance (count) | Midpoint squared distance (count) |
| --- | ---: | ---: | ---: |
| Graph with slopes 2 and 5 | 29 (16) | 790/49 (1) | 29/4 (2) |
| Self-dual ideal, cut at 3 | 17 (16) | 353/49 (1) | 17/4 (2) |

At degree 64 and \(p=257\), a width-only calculation gives maximum dimension two for both bit-reversed examples. Assigning the intervals to roots in natural exponent order defines two different instances, whose maxima are 42 and 16 respectively. [Exact replay](../code/experiments/spectral_tree_decoding.py)
