# Selecting an artificial conjugation symmetry from input vectors

A shortest vector \(f\) determines a reflection \(x\mapsto(f/\bar f)\bar x\). Its phase \(f/\bar f\) is unknown. The following search lists phases from a specified space of input vectors and gives exact integral cuts in half the original dimension.

## The phase selector

Let \(K=\mathbb Q(\zeta_{2n})\) for dyadic \(n\ge2\), \(R=O_K\), and let \(I\) be a fractional ideal. Use the metric
\[
 q(x)=\operatorname{Tr}_{K/\mathbb Q}(\alpha x\bar x)/n,\qquad
 g_I=N(\alpha)^{1/n}(NI)^{2/n},\qquad \alpha\in K^+\text{ totally positive}.
\]
Every nonzero word has squared length at least \(g_I\) by AM–GM and ideal norm divisibility. The squared normalized determinant is \(g_I\), so the Hermite bound gives \(\mu(I)\le ng_I\).

Supply nonzero \(a_1,\ldots,a_k\in I\) with \(q(a_j)\le Gg_I\), \(G\ge1\). Let \(E\subseteq K\) be a dyadic cyclotomic field with power basis \(1,\eta,\ldots,\eta^{m-1}\), or take \(E=\mathbb Q\), \(m=1\). Write \(V=\sum_j E a_j\), \(D=km\), and \(S\) for input bit length. The coverage hypothesis for a word \(f\) of energy \(0<q(f)\le ng_I\) is
\[
             \exists\,g\in V\setminus\{0\}\qquad (g/f)=\overline{(g/f)}.       \tag{1}
\]
The parentheses denote fractional principal ideals.

**Theorem.** In \((2Dnk\lceil G\rceil)^{O(D^2)}\operatorname{poly}(S)\) bit operations, one can list phases \(h\in K\) with \(h\bar h=1\) and compute the lattices \(I_h=I\cap\{x:x=h\bar x\}\). For every covered \(f\) the list contains \(f/\bar f\). If (1) holds for a shortest vector, at least one listed lattice has the original minimum. The algorithm uses only the given lattice, metric and source space. In particular the coefficients of \(g\) can be arbitrarily large.

For each phase form \(M_h=I\cap h\bar I\) by HNF. The isometric involution \(S_h(x)=h\bar x\) interchanges \(I\) and \(h\bar I\), hence preserves \(M_h\). Every fixed vector in \(I\) belongs to \(M_h\). The fixed subspace is a line over \(K^+\): any two nonzero fixed vectors have real ratio, and \(1+h\) is fixed and nonzero if \(h\ne-1\), while \(i\) works for \(h=-1\). Thus \(I_h\) has integer rank \(n/2\). At the true phase, put \(A=(f)I^{-1}\). Direct ideal arithmetic gives
\[
 M_h=(f)(A+\bar A)^{-1},\qquad
 [I:M_h]=N\big(A(A+\bar A)^{-1}\big),\qquad I_h=I\cap fK^+ .
\]
The algorithm pays for HNF on the written bases. It does not enumerate this index.

## A bounded representative of the hidden phase

Write \(H\) for absolute multiplicative projective height, with coordinate maximum at every place. On a tuple \(b_j\in I\), not all zero, its \(n\)-th power is the product of the embedding maxima divided by \(N((b_1,\ldots,b_s))\). Multiplying each squared embedding maximum by the corresponding conjugate of \(\alpha\) and using AM–GM gives
\[
              H([b_1:\cdots:b_s])\le\left(\sum_j q(b_j)/g_I\right)^{1/2}.
\]
This uses \(N((b_1,\ldots,b_s))\ge NI\), also for fractional ideals.

Index the \(D\) words \(v_{jt}=\eta^t a_j/a_1\) by \(\ell\). One equals \(1\), so \(H([1:v_1:\cdots:v_D])\le\sqrt{kG}\) since roots of unity have absolute value one at every place. Put \(\beta=f/a_1\); then \(H(\beta)=H([1:\beta])\le\sqrt{n+G}\). Under (1) the element \((g/f)/\overline{(g/f)}\) is a unit with every conjugate of modulus one. Its powers have monic minimal polynomials of bounded degree and bounded integer coefficients, so it is a root of unity. Hence
\[
 \gamma=(g/a_1)/\overline{(g/a_1)}=\xi\beta/\bar\beta,\qquad H(\gamma)\le n+G
\]
for some \(2n\)-th root of unity \(\xi\).

For the proof only, impose \(\sum_\ell t_\ell c_\ell=0\) on rational \(t\), with \(c_\ell=v_\ell-\gamma\bar v_\ell\). If the row vanishes, the coordinate giving \(v_\ell=1\) already supplies a nonzero word. Otherwise give this projective row the Euclidean norm at embeddings and the maximum norm at finite places. Its multiplicative height is at most \(C=2\sqrt D\,kG(n+G)\). Indeed its local maximum is bounded by the product of the local maxima for \([1:\gamma],[1:v],[1:\bar v]\), times two only at infinity. Conversion to Euclidean norm costs \(\sqrt D\).

The span of all Galois conjugates of the row is rational. Expand the row in a rational basis of \(K\); the resulting rational coordinate rows have the same span over \(K\), by invertibility of the embedding matrix. Take \(s\) independent conjugate rows. Their wedge is proportional to the vector of primitive integer Plücker coordinates. The Euclidean length of that vector equals its absolute projective height under the preceding convention. Hadamard's inequality at infinity and the ultrametric minor bound at finite places give a bound \(C^s\). Choose one nonzero pivot minor. For each free variable set it to that primitive minor, set the other free variables to zero and use signed replacement minors in pivot positions. These integer vectors span the rational kernel, with every entry at most \(C^s\) in absolute value. Some basis vector maps to a nonzero word because the unknown \(g\) is a rational combination in the kernel and is nonzero.

Enumerate all integer tuples of radius \(\lceil C\rceil^D\) in maximum norm, using an integer upper bound for \(C\). For each nonzero \(g'=a_1\sum t_\ell v_\ell\), list \(h=\xi g'/\bar g'\) for every \(\xi^{2n}=1\). The preceding argument includes a word with the same phase as \(g\), proving coverage and the cost bound. All computations on a branch have bit cost polynomial in the input length and the bit length of the radius.

## Correcting unmatched primes

For an integer budget \(b\ge0\), put \(\delta=(g/f)/\overline{(g/f)}\). Let \(A\) denote the integral ideal given by the positive part of the divisor of \(\delta\). Relax (1) to \(NA\le 2^b\). One has \((\delta)=A/\bar A\) and \(H(\delta)=(NA)^{1/n}\), since every conjugate has modulus one. In the box proof replace \(C\) by \(C\,2^{b/n}\).

Enumerate possible \(A\). For each, form \(J=A/\bar A\) and list the norm-one vectors in its coefficient metric \(q_0(x)=\operatorname{Tr}(x\bar x)/n\). Its Gram matrix is integral since \(J\bar J=R\). For \(u\in J\) of energy one, AM–GM on the totally positive algebraic integer \(u\bar u\) gives \(u\bar u=1\); then \((u)=J\) by containment and equality of ideal norms. Conversely the true \(\delta\) occurs in this list. List \(\xi(g'/\bar g')/u\) for each \(u\). Charge the released integral norm-one algorithm and divide the desired completeness-error budget among its calls. [Integral norm-one reconstruction](POLARIZATION_DECODING.md)

For the finite list, enumerate rational primes through \(2^b\), factor the cyclotomic polynomial modulo the odd primes, and use the unique prime above 2. Generate products of at most \(b\) prime ideals, pruning at norm \(2^b\), including the empty product. For length \(j\le b\), the number of ordered rational prime tuples of product at most \(2^b\) is at most \(2^{2b}\zeta(2)^j\) by summing the reciprocal squares of their products. There are at most \(n^j\) lifts of any tuple. Generating candidate ideals costs \((2n)^{O(1+b)}\operatorname{poly}(S)\), with finite-field factoring amplified to a common error budget. One may instead use a given list covering \(A\), paying its size and using its maximum \(b/n\) in the box bound. With \(D,b,\log(2G)=\operatorname{polylog}(2+S)\) the extended cut construction is quasipolynomial even when the unmatched primes occur in none of the source words.

## When several cuts finish the search

Suppose the same physical lattice has several given rational rank-one CM realizations with metric-preserving identifications, satisfying the theorem's input hypotheses. Construct each list, pull its fixed subspaces back to the original coordinates and intersect one choice from each list. If a minimum is simultaneously covered, its true tuple retains it. If that intersection has dimension at most \(d\), solve each nonzero intersection of dimension at most \(d\) through the original threshold \(ng_I\), retaining the best verified word. In a \(3/4\)-LLL basis in rank \(d'\le d\) each squared Gram–Schmidt length is at least \(2^{-(d'-1)}g_I\). The first word has squared length at least \(g_I\), and each successive squared length is at least half the previous one. Sphere enumeration costs \(2^{O(d^2)}(n+1)^{O(d)}\operatorname{poly}(S)\) per tuple. The threshold can be rounded upwards to a dyadic rational between \(ng_I\) and \(2ng_I\); verification uses the original metric. The product of all list sizes is charged. Polylogarithmically many quasipolynomial lists and \(d=\operatorname{polylog}(2+S)\) suffice for quasipolynomial total cost under these joint hypotheses.

A single \(K^+\) child has degree \(n/2\) and is totally real. The next construction gives further cuts using this real field itself. Failure of a source space to return a witness gives no emptiness certificate.

## Iteration down the real conductor tower

A single original CM realization suffices to construct a fresh phase list at every real edge. This gives a total bound with a coverage condition at each node and no separate real-child SVP oracle.

Let \(F\) be the maximal real subfield of a dyadic cyclotomic field of degree \(2m\). A node is a physical line \(wF\subset K\) with lattice \(L=I\cap wF=wI_F\), where \(I_F\) is a fractional \(O_F\)-ideal. In field coordinates the original metric is \(q_F(x)=\operatorname{Tr}_F(\alpha_F x^2)/m\) with \(\alpha_F=\operatorname{Tr}_{K/F}(\alpha w\bar w)/[K:F]\). Put \(e_F=N_F(\alpha_F)^{1/m}(N_F I_F)^{2/m}\).

**Short input vectors.** Use \(K_c=F(i)\), the degree-\(2m\) dyadic cyclotomic field, and \(J=I_F O_{K_c}\) with the normalized trace metric of weight \(\alpha_F\). Its squared normalized determinant is \(e_F\), by the coefficient normalization on \(O_{K_c}\) and the norm of an extended ideal. The first vector of Theorem B(b) supplies a nonzero \(z\in J\) of squared length at most \((32m)^2e_F\). Rational scaling of the Gram matrix to integrality cancels from this inequality. Products of an ideal basis with \(1,\zeta\) give a basis of \(J\), since \(O_{K_c}=O_F\oplus\zeta O_F\). [Released short-vector bound and cost](BINARY_FORM_DESCENT.md)

The traces \(a_j=\operatorname{Tr}_{K_c/F}(\zeta^jz)\), \(0\le j<2m\), belong to \(I_F\) and span \(F\) over \(\mathbb Q\). Each has \(q_F(a_j)\le4(32m)^2 e_F\). Drop zeros and take one remaining vector as anchor \(a\). Every minimum \(wy\) of the node has \(q_F(y)\le4(32m)^2 e_F\), since \(a\) is available. The joint height estimate over \(F\) gives \(H(y/a)\le\sqrt8(32m)\), also valid for \(H(a_j/a)\). These bounds start afresh at each node. At the original complex root use the rotations of a single B(b) vector directly.

**The next reflection.** If \(m\ge2\), let \(F_0\) be the maximal real subfield one conductor down. Set \(\theta=\zeta+\zeta^{-1}\) in \(K_c\) and let \(\tau\) be the nonidentity automorphism of \(F/F_0\); then \(\tau\theta=-\theta\). Define the \(F_0\)-linear isomorphism
\[
 T:F\longrightarrow F_0(i),\qquad T(x)=\frac{x+\tau x}{2}+i\frac{x-\tau x}{2\theta}.
\]
The auxiliary CM field \(F_0(i)\) has degree \(m\). One has \(H(Tx)\le8H(x)^2\): use denominator \(2\theta\) and numerator \((\theta+i)x+(\theta-i)\tau x\). The coefficient elements are integral and have absolute value at most four at all embeddings. The local bounds give \(8H([1:x:\tau x])\le8H(x)^2\).

Set \(Y=T(y/a)\) for the unknown minimum; the written pool consists of \(v_j=T(a_j/a)\). All these heights are polynomial in \(n\). Try every subset of at most \(k\) pool members. Suppose for one subset some nonzero \(g\) in its rational span has \((g/Y)=\overline{(g/Y)}\) in \(F_0(i)\). Then \(\gamma=g/\bar g\) differs from \(Y/\bar Y\) by torsion and has polynomial height. Apply the rational-kernel argument to \(v_j-\gamma\bar v_j\); it only uses heights, and \(H([1:v_1:\cdots:v_k])\le\prod H(v_j)\le(2n)^{O(k)}\). Each subset yields \((2n)^{O(k^3)}\) candidate phases including the torsion multiples. The finite correction of positive numerator norm at most \(2^b\) works as above with \(m\) in the exponent \(b/m\).

Each phase \(h\) defines a physical involution \(S(wa x)=wa\,T^{-1}(h\,\overline{T(x)})\). On \(M=L\cap SL\) the average of \(q\) and \(q\circ S\) is invariant. Its nonzero minimum is at least \(\mu(L)\), since both \(x,Sx\) lie in \(L\). A fixed shortest vector realizes equality. On the fixed subspace the averaged form equals the original \(q\). Compute \(L\cap\operatorname{Fix}(S)\) in original coordinates and recurse with the original metric. This child is \(I\) intersected with a physical \(F_0\)-line. At the correct phase that line is \(wyF_0\). At \(F=\mathbb Q\) a primitive generator of the saturated intersection gives its minimum.

**Total accounting.** Assume a single original minimum has the stated phase witness at the root and at each of its successive true nodes, with subset size at most \(k\) and correction budget at most \(b\). This concerns the actual prepared pools. A promise independent of algorithmic randomness can require the condition for every valid short-anchor output. A polynomial-size extra menu of short input vectors can be included and its subsets charged. B(b) prepares the basic pool at every node. There are at most \(\log_2 n\) edges per path, so the node count is at most the per-node branching bound raised to \(\log_2 n+1\).

For bit complexity on unsuccessful branches, work in the original integer basis. Let \(U\) be a basis-word energy upper bound, \(G_0\) the original Gram, and \(B_0=\lceil\max_i\sqrt{4U(G_0^{-1})_{ii}}\rceil\). A true physical line \(fF\) is spanned by the original integral vectors \(f\) and \(f(\zeta'^j+\zeta'^{-j})\), \(1\le j<[F:\mathbb Q]\), for the appropriate root \(\zeta'\). The real power sums, together with 1, are a field basis by the monic Chebyshev recurrence. Each word has energy at most \(4U\), so its original coordinates have absolute value at most \(B_0\). By Cramer's rule and Hadamard, all numerators and denominators in the canonical reduced echelon description of that line are at most \((1+nB_0)^n\). Discard larger descriptions. Recompute each retained lattice and its coordinates from this canonical subspace and the original input: take a nonzero canonical column for \(w\), saturate the subspace in the original basis, and divide that lattice basis by \(w\). True lines pass, all retained nodes start with polynomial-bit data, and the one-step box arithmetic adds only polynomially many bits in the stated parameter range. Allocate completeness error across an a priori upper bound on all calls in the tree.

For \(k,b=\operatorname{polylog}(2+S)\) the total cost is quasipolynomial under coverage. The tree reaches actual one-dimensional lattices. The remaining uniform question is whether some original minimum always has sufficiently sparse phase witnesses or affordable corrections along a complete path. Spanning alone gives a witness using up to the entire current dimension.

## Native replay with a reflection that fails the original symmetry test

For \(n=16,p=1889,\omega=31\), the replay constructs all native signed words on eight sites, up to signed rotation. Its 823,680 pinned trials give 53 source orbits. For 35 of them \(p\,g/\bar g\) has a nonintegral coefficient. Since \(p\) belongs to the native lattice, these reflections fail to preserve it. Rotating a candidate changes the torsion exponent by an even number, so two exponents per orbit suffice. The 70 fixed-subspace searches use exact rational elimination, integral lifts and native modular verification. Eleven improve on source energy 8; the best gives 5. Independent energy/residue dynamic programming on the original lattice certifies 5 as the global minimum. For the winning chart the denominator of the reflected \(p\) is 97.

The fixture and source weight were chosen with prior shell information. Its execution uses only the degree, prime and evaluation root. At this fixed degree the source enumeration is affordable; its growing-degree cost is exponential. After selection the replay checks \(g=X^{28}(1+X^7)f\), so binomial division would also recover this particular word once its source is available. [Reproduce the exact computation](../code/experiments/cm_reflection_targets.py)

A second replay starts from all 70 first-level candidates and defers selection to binary leaves. At the real edges it tries the lines over the next subfield generated by individual LLL basis rows strictly longer than the shortest displayed row. It yields 324 quartic children and prices 792 binary lattices by Gauss reduction. Three initial candidates attain the independently certified global minimum of 5. The selected path uses two different guides of energy 10. The \(8\to4\) reflection changes the parent metric and the \(4\to2\) reflection preserves it. LLL already displayed an energy-5 row in both winning parents, and the direction menu excluded these rows. Three quartic nodes had no eligible direction. [Reproduce the complete tower run](../code/experiments/cm_reflection_tower.py)

One can also acquire a phase from the product of a normalized target with an odd Galois translate. The residual scalar ambiguity can be priced in a fixed imaginary quadratic field. [Product-phase descent](PRODUCT_PHASE_DESCENT.md)

Coordinatewise cuts extend the total cost calculation to arbitrary fixed module rank. A separate arithmetic list can select a first reflection from small-field cofactor ideals without an input vector containing their primes. [Fixed-rank tower cuts](FIXED_RANK_REFLECTION_CUTS.md) · [Small-field cofactor selector and replay](SMALL_FIELD_COFACTOR_CUTS.md)
